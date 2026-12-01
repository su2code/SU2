#!/usr/bin/env python3
"""Axial rotor-stator SECTOR without blades: two zones of an annular duct, rotationally periodic about x.

  make_sector_mesh.py out.su2 [--inlet inlet_0.dat] [--sectors 18] [--sectors2 N] [--n1 8 5 8] [--n2 8 4 10]

Duct: x in [0, L1 + L2], radius in [rh, rc], angle theta in [-pi/N, pi/N] (y = r cos(theta), z = r sin(theta)).
zone 1 (stator side, static):   x in [0, L1],       n1 = (nx, nr, ntheta) hexahedra
zone 2 (rotor side, rotating):  x in [L1, L1 + L2], n2 = (nx, nr, ntheta) hexahedra (non-matching radially and
                                 in theta)
Markers: zone 1 inlet, hub_1, casing_1, per_1a (theta = -pi/N), per_1b (theta = +pi/N), interface_1 (x = L1)
         zone 2 interface_2, hub_2, casing_2, per_2a, per_2b, outlet
Periodicity: rotation about the x axis by 360/N degrees maps per_?a onto per_?b.
With --inlet, also writes an inlet profile for the zone-1 inlet (compressible total conditions: x y z T0 P0 nx ny nz):
a hot streak off the sector centre plus a uniform swirl angle, both rotationally periodic.
"""
import argparse
import math

HEXA, QUAD = 12, 9


def zone(x0, x1, rh, rc, half, nx, nr, nt):
    pts = []
    for k in range(nt + 1):
        t = -half + 2.0 * half * k / nt
        for j in range(nr + 1):
            r = rh + (rc - rh) * j / nr
            for i in range(nx + 1):
                x = x0 + (x1 - x0) * i / nx
                pts.append((x, r * math.cos(t), r * math.sin(t)))

    def p(i, j, k):
        return (k * (nr + 1) + j) * (nx + 1) + i

    hexa = [[p(i, j, k), p(i + 1, j, k), p(i + 1, j + 1, k), p(i, j + 1, k),
             p(i, j, k + 1), p(i + 1, j, k + 1), p(i + 1, j + 1, k + 1), p(i, j + 1, k + 1)]
            for k in range(nt) for j in range(nr) for i in range(nx)]
    # boundary quads, ordered so that the right-hand normal points out of the zone
    faces = dict(
        xmin=[[p(0, j, k), p(0, j, k + 1), p(0, j + 1, k + 1), p(0, j + 1, k)] for k in range(nt) for j in range(nr)],
        xmax=[[p(nx, j, k), p(nx, j + 1, k), p(nx, j + 1, k + 1), p(nx, j, k + 1)] for k in range(nt) for j in range(nr)],
        rmin=[[p(i, 0, k), p(i + 1, 0, k), p(i + 1, 0, k + 1), p(i, 0, k + 1)] for k in range(nt) for i in range(nx)],
        rmax=[[p(i, nr, k), p(i, nr, k + 1), p(i + 1, nr, k + 1), p(i + 1, nr, k)] for k in range(nt) for i in range(nx)],
        tmin=[[p(i, j, 0), p(i, j + 1, 0), p(i + 1, j + 1, 0), p(i + 1, j, 0)] for j in range(nr) for i in range(nx)],
        tmax=[[p(i, j, nt), p(i + 1, j, nt), p(i + 1, j + 1, nt), p(i, j + 1, nt)] for j in range(nr) for i in range(nx)],
    )
    return pts, hexa, faces


def volume_sign_ok(pts, hexa):
    """All hexahedra have a positive volume (tetra split from node 0)."""
    def tet(a, b, c, d):
        u = [b[i] - a[i] for i in range(3)]
        v = [c[i] - a[i] for i in range(3)]
        w = [d[i] - a[i] for i in range(3)]
        return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) +
                u[2] * (v[0] * w[1] - v[1] * w[0]))
    for h in hexa:
        q = [pts[n] for n in h]
        if tet(q[0], q[1], q[3], q[4]) <= 0.0:
            return False
    return True


def write_zone(f, pts, hexa, markers):
    f.write("NDIME= 3\n")
    f.write(f"NELEM= {len(hexa)}\n")
    for e, h in enumerate(hexa):
        f.write(f"{HEXA}\t" + "\t".join(map(str, h)) + f"\t{e}\n")
    f.write(f"NPOIN= {len(pts)}\n")
    for i, (x, y, z) in enumerate(pts):
        f.write(f"{x:.13g}\t{y:.13g}\t{z:.13g}\t{i}\n")
    f.write(f"NMARK= {len(markers)}\n")
    for tag, quads in markers.items():
        f.write(f"MARKER_TAG= {tag}\nMARKER_ELEMS= {len(quads)}\n")
        for q in quads:
            f.write(f"{QUAD}\t" + "\t".join(map(str, q)) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--inlet", default=None, help="also write the zone-1 inlet profile to this file")
    ap.add_argument("--sectors", type=int, default=18)
    ap.add_argument("--sectors2", type=int, default=None,
                    help="sectors of zone 2 if different (unequal pitch: SU2 stops with an error, phase-lag missing)")
    ap.add_argument("--n1", type=int, nargs=3, default=[8, 5, 8], metavar=("NX", "NR", "NT"))
    ap.add_argument("--n2", type=int, nargs=3, default=[8, 4, 10], metavar=("NX", "NR", "NT"))
    ap.add_argument("--L1", type=float, default=0.5)
    ap.add_argument("--L2", type=float, default=0.5)
    ap.add_argument("--rh", type=float, default=0.6)
    ap.add_argument("--rc", type=float, default=1.0)
    # inlet profile (dimensional, air): total conditions of Mach 0.3 at 101325 Pa / 288.15 K, hot streak, swirl
    ap.add_argument("--T0", type=float, default=293.337)
    ap.add_argument("--P0", type=float, default=107857.0)
    ap.add_argument("--streak", type=float, default=0.15, help="relative total-temperature excess of the streak")
    ap.add_argument("--swirl-deg", type=float, default=15.0)
    a = ap.parse_args()
    half = math.pi / a.sectors
    p1, h1, f1 = zone(0.0, a.L1, a.rh, a.rc, half, *a.n1)
    half2 = math.pi / a.sectors2 if a.sectors2 else half
    p2, h2, f2 = zone(a.L1, a.L1 + a.L2, a.rh, a.rc, half2, *a.n2)
    assert volume_sign_ok(p1, h1) and volume_sign_ok(p2, h2), "negative volume"
    with open(a.out, "w") as f:
        f.write("NZONE= 2\nIZONE= 1\n")
        write_zone(f, p1, h1, dict(inlet=f1["xmin"], hub_1=f1["rmin"], casing_1=f1["rmax"], per_1a=f1["tmin"],
                                   per_1b=f1["tmax"], interface_1=f1["xmax"]))
        f.write("IZONE= 2\n")
        write_zone(f, p2, h2, dict(interface_2=f2["xmin"], hub_2=f2["rmin"], casing_2=f2["rmax"], per_2a=f2["tmin"],
                                   per_2b=f2["tmax"], outlet=f2["xmax"]))
    print(f"zone 1: {len(p1)} points, {len(h1)} hexahedra; zone 2: {len(p2)} points, {len(h2)} hexahedra; "
          f"sector {360.0 / a.sectors:g} deg")
    if a.inlet:
        nx, nr, nt = a.n1
        rows = []
        tc, wt = 0.5 * half, 0.4 * half  # streak centre (off the sector centre) and width in theta
        rm, wr = 0.5 * (a.rh + a.rc), 0.25 * (a.rc - a.rh)
        sb, cb = math.sin(math.radians(a.swirl_deg)), math.cos(math.radians(a.swirl_deg))
        for k in range(nt + 1):
            t = -half + 2.0 * half * k / nt
            for j in range(nr + 1):
                r = a.rh + (a.rc - a.rh) * j / nr
                T0 = a.T0 * (1.0 + a.streak * math.exp(-((t - tc) / wt) ** 2 - ((r - rm) / wr) ** 2))
                rows.append((0.0, r * math.cos(t), r * math.sin(t), T0, a.P0, cb, -sb * math.sin(t), sb * math.cos(t)))
        with open(a.inlet, "w") as f:
            f.write(f"NMARK= 1\nMARKER_TAG= inlet\nNROW={len(rows)}\nNCOL=8\n")
            for row in rows:
                f.write("\t".join(f"{v:.13g}" for v in row) + "\n")
        print(f"inlet profile: {len(rows)} rows -> {a.inlet}")


if __name__ == "__main__":
    main()
