#!/usr/bin/env python3
"""Light CLOSED annulus box for conservation tests: two concentric rings with a curved, non-matching sliding interface,
in 2D or extruded in z (3D, two layers by default, quadrilateral interface faces). Structured polar grids.

  make_annulus_mesh.py out.su2 [--dim 2|3] [--r0 0.3 --r1 0.5 --r2 0.8] [--nr 3 4] [--nt 48 64] [--dz 0.05] [--layers 2]

zone 1 (static outer ring):    r in [r1, r2], nr[1] x nt[1] cells; markers interface_outer (r = r1), wall_outer (r = r2)
zone 2 (rotating inner ring):  r in [r0, r1], nr[0] x nt[0] cells; markers interface_inner (r = r1), wall_inner (r = r0)
3D: plus sym_1 / sym_2 (z = 0 and z = dz) on each zone. The two sides of the interface are polygons of different
resolution inscribed in the same circle (curved, non-matching).
"""
import argparse
import math

QUAD, LINE, HEXA = 9, 3, 12


def ring(ra, rb, nr, nt, dim, dz, layers):
    nk = layers + 1 if dim == 3 else 1
    pts = []
    for k in range(nk):
        for j in range(nt):
            t = 2.0 * math.pi * j / nt
            for i in range(nr + 1):
                r = ra + (rb - ra) * i / nr
                pts.append((r * math.cos(t), r * math.sin(t)) + ((k * dz / layers,) if dim == 3 else ()))

    def p(i, j, k=0):
        return (k * nt + (j % nt)) * (nr + 1) + i

    if dim == 2:
        elems = [(QUAD, [p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1)]) for j in range(nt) for i in range(nr)]
        inner = [(LINE, [p(0, j + 1), p(0, j)]) for j in range(nt)]
        outer = [(LINE, [p(nr, j), p(nr, j + 1)]) for j in range(nt)]
        return pts, elems, inner, outer, []
    L = layers
    elems = [(HEXA, [p(i, j, k), p(i + 1, j, k), p(i + 1, j + 1, k), p(i, j + 1, k),
                     p(i, j, k + 1), p(i + 1, j, k + 1), p(i + 1, j + 1, k + 1), p(i, j + 1, k + 1)])
             for k in range(L) for j in range(nt) for i in range(nr)]
    inner = [(QUAD, [p(0, j, k), p(0, j, k + 1), p(0, j + 1, k + 1), p(0, j + 1, k)]) for k in range(L) for j in range(nt)]
    outer = [(QUAD, [p(nr, j, k), p(nr, j + 1, k), p(nr, j + 1, k + 1), p(nr, j, k + 1)]) for k in range(L) for j in range(nt)]
    sym = ([(QUAD, [p(i, j, 0), p(i, j + 1, 0), p(i + 1, j + 1, 0), p(i + 1, j, 0)]) for j in range(nt) for i in range(nr)] +
           [(QUAD, [p(i, j, L), p(i + 1, j, L), p(i + 1, j + 1, L), p(i, j + 1, L)]) for j in range(nt) for i in range(nr)])
    return pts, elems, inner, outer, sym


def write_zone(f, dim, pts, elems, markers):
    f.write(f"NDIME= {dim}\nNELEM= {len(elems)}\n")
    for e, (kind, nodes) in enumerate(elems):
        f.write(f"{kind}\t" + "\t".join(map(str, nodes)) + f"\t{e}\n")
    f.write(f"NPOIN= {len(pts)}\n")
    for i, q in enumerate(pts):
        f.write("\t".join(f"{v:.13g}" for v in q) + f"\t{i}\n")
    f.write(f"NMARK= {len(markers)}\n")
    for tag, items in markers.items():
        f.write(f"MARKER_TAG= {tag}\nMARKER_ELEMS= {len(items)}\n")
        for kind, nodes in items:
            f.write(f"{kind}\t" + "\t".join(map(str, nodes)) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--dim", type=int, default=2, choices=(2, 3))
    ap.add_argument("--r0", type=float, default=0.3)
    ap.add_argument("--r1", type=float, default=0.5)
    ap.add_argument("--r2", type=float, default=0.8)
    ap.add_argument("--nr", type=int, nargs=2, default=[3, 4], metavar=("INNER", "OUTER"))
    ap.add_argument("--nt", type=int, nargs=2, default=[48, 64], metavar=("INNER", "OUTER"))
    ap.add_argument("--dz", type=float, default=0.05, help="3D: thickness")
    ap.add_argument("--layers", type=int, default=2, help="3D: layers in z (2: interface vertices off the symmetry planes too)")
    a = ap.parse_args()
    po, eo, io, oo, so = ring(a.r1, a.r2, a.nr[1], a.nt[1], a.dim, a.dz, a.layers)
    pi, ei, ii, oi, si = ring(a.r0, a.r1, a.nr[0], a.nt[0], a.dim, a.dz, a.layers)
    with open(a.out, "w") as f:
        f.write("NZONE= 2\nIZONE= 1\n")
        m1 = {"interface_outer": io, "wall_outer": oo}
        if a.dim == 3:
            m1["sym_1"] = so
        write_zone(f, a.dim, po, eo, m1)
        f.write("IZONE= 2\n")
        m2 = {"interface_inner": oi, "wall_inner": ii}
        if a.dim == 3:
            m2["sym_2"] = si
        write_zone(f, a.dim, pi, ei, m2)
    print(f"{a.dim}D: zone 1 {len(po)} points, zone 2 {len(pi)} points; interface {a.nt[1]} / {a.nt[0]} edges")


if __name__ == "__main__":
    main()
