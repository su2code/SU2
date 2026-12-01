#!/usr/bin/env python3
"""Two-zone 2D mesh "disk in a square" for sliding-interface verification (quads only).

  make_disk_mesh.py out.su2 --n 16 [--n-outer 24] [--R 0.4] [--L 1.0] [--merged]

zone 1 (outer): square [-L, L]^2 minus the disk, structured O-grid from the circle (4*n_outer edges)
                to the square, geometric growth away from the circle; markers outer_interface,
                farfield.
zone 2 (inner): disk of radius R = square core [-R/2, R/2]^2 (tan-spaced nodes, so that its grid
                lines meet the rays exactly) + O-grid ring; 4*n edges on the circle; marker
                inner_interface.
Interface nodes of both zones sit at the angles theta_k = -pi/4 + k*(pi/2)/n_side, so n_outer == n
gives a conformal interface. --merged (requires n_outer == n) writes a single-zone mesh with the
interface nodes merged (reference without interface).
"""
import argparse
import math

QUAD, LINE = 9, 3


def ray_square(theta, half):
    c, s = math.cos(theta), math.sin(theta)
    f = half / max(abs(c), abs(s))
    return (f * c, f * s)


def inner_zone(n, R):
    a = 0.5 * R
    phi = [-math.pi / 4 + i * (math.pi / 2) / n for i in range(n + 1)]
    xs = [a * math.tan(p) for p in phi]
    pts, idx = [], {}
    for j in range(n + 1):
        for i in range(n + 1):
            idx[("c", i, j)] = len(pts)
            pts.append((xs[i], xs[j]))
    quads = []
    for j in range(n):
        for i in range(n):
            quads.append([idx[("c", i, j)], idx[("c", i + 1, j)], idx[("c", i + 1, j + 1)], idx[("c", i, j + 1)]])

    # core boundary nodes, CCW, starting at angle -pi/4 (corner (a, -a))
    def core_boundary(k):
        side, r = divmod(k, n)
        if side == 0:
            return idx[("c", n, r)]          # right side, going up
        if side == 1:
            return idx[("c", n - r, n)]      # top side, going left
        if side == 2:
            return idx[("c", 0, n - r)]      # left side, going down
        return idx[("c", r, 0)]              # bottom side, going right

    K = 4 * n
    theta = [-math.pi / 4 + k * (math.pi / 2) / n for k in range(K)]
    width = R - a * math.sqrt(2.0) * 0.85
    h = 2 * math.pi * R / K
    m = max(2, round(width / h))
    ring = {}
    for k in range(K):
        ring[(k, 0)] = core_boundary(k)
        ps = pts[ring[(k, 0)]]
        pc = (R * math.cos(theta[k]), R * math.sin(theta[k]))
        for jr in range(1, m + 1):
            s = jr / m
            ring[(k, jr)] = len(pts)
            pts.append((ps[0] + s * (pc[0] - ps[0]), ps[1] + s * (pc[1] - ps[1])))
    for k in range(K):
        k1 = (k + 1) % K
        for jr in range(m):
            quads.append([ring[(k, jr)], ring[(k1, jr)], ring[(k1, jr + 1)], ring[(k, jr + 1)]])
    circle = [ring[(k, m)] for k in range(K)]
    edges = [[circle[k], circle[(k + 1) % K]] for k in range(K)]
    return pts, quads, dict(inner_interface=edges), circle


def outer_zone(n, R, L, growth=1.06):
    K = 4 * n
    theta = [-math.pi / 4 + k * (math.pi / 2) / n for k in range(K)]
    h = 2 * math.pi * R / K
    dmax = max(math.dist((R * math.cos(t), R * math.sin(t)), ray_square(t, L)) for t in theta)
    m = math.ceil(math.log(1 + dmax * (growth - 1) / h) / math.log(growth))
    s = [(growth ** jr - 1) / (growth ** m - 1) for jr in range(m + 1)]
    pts, grid = [], {}
    for k in range(K):
        pc = (R * math.cos(theta[k]), R * math.sin(theta[k]))
        pq = ray_square(theta[k], L)
        for jr in range(m + 1):
            grid[(k, jr)] = len(pts)
            pts.append((pc[0] + s[jr] * (pq[0] - pc[0]), pc[1] + s[jr] * (pq[1] - pc[1])))
    quads = []
    for k in range(K):
        k1 = (k + 1) % K
        for jr in range(m):
            quads.append([grid[(k, jr)], grid[(k1, jr)], grid[(k1, jr + 1)], grid[(k, jr + 1)]])
    circle = [grid[(k, 0)] for k in range(K)]
    far = [grid[(k, m)] for k in range(K)]
    markers = dict(outer_interface=[[circle[k], circle[(k + 1) % K]] for k in range(K)],
                   farfield=[[far[k], far[(k + 1) % K]] for k in range(K)])
    return pts, quads, markers, circle


def ccw(pts, q):
    a = sum(pts[q[i]][0] * pts[q[(i + 1) % 4]][1] - pts[q[(i + 1) % 4]][0] * pts[q[i]][1] for i in range(4))
    return q if a > 0 else q[::-1]


def write_zone(f, pts, quads, markers):
    f.write("NDIME= 2\n")
    f.write(f"NELEM= {len(quads)}\n")
    for e, q in enumerate(quads):
        q = ccw(pts, q)
        f.write(f"{QUAD}\t{q[0]}\t{q[1]}\t{q[2]}\t{q[3]}\t{e}\n")
    f.write(f"NPOIN= {len(pts)}\n")
    for i, (x, y) in enumerate(pts):
        f.write(f"{x:.15e}\t{y:.15e}\t{i}\n")
    f.write(f"NMARK= {len(markers)}\n")
    for tag, edges in markers.items():
        f.write(f"MARKER_TAG= {tag}\nMARKER_ELEMS= {len(edges)}\n")
        for a, b in edges:
            f.write(f"{LINE}\t{a}\t{b}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--n", type=int, required=True, help="inner-circle edges per quarter")
    ap.add_argument("--n-outer", type=int, default=None, help="outer-circle edges per quarter (default n)")
    ap.add_argument("--R", type=float, default=0.4)
    ap.add_argument("--L", type=float, default=1.0)
    ap.add_argument("--merged", action="store_true")
    a = ap.parse_args()
    no = a.n_outer or a.n
    pi_, qi, mi, ci = inner_zone(a.n, a.R)
    po, qo, mo, co = outer_zone(no, a.R, a.L)
    with open(a.out, "w") as f:
        if a.merged:
            if no != a.n:
                raise SystemExit("--merged requires n_outer == n")
            # outer zone first; inner nodes appended, circle nodes of the inner zone mapped onto the outer ones
            remap, pts = {}, list(po)
            circle_map = dict(zip(ci, co))
            for i, p in enumerate(pi_):
                if i in circle_map:
                    assert math.dist(p, po[circle_map[i]]) < 1e-12
                    remap[i] = circle_map[i]
                else:
                    remap[i] = len(pts)
                    pts.append(p)
            quads = qo + [[remap[j] for j in q] for q in qi]
            write_zone(f, pts, quads, dict(farfield=mo["farfield"]))
            print(f"merged single zone: {len(pts)} points, {len(quads)} quads")
        else:
            f.write("NZONE= 2\nIZONE= 1\n")
            write_zone(f, po, qo, mo)
            f.write("IZONE= 2\n")
            write_zone(f, pi_, qi, mi)
            print(f"zone 1 (outer): {len(po)} points, {len(qo)} quads, {4 * no} interface edges; "
                  f"zone 2 (inner): {len(pi_)} points, {len(qi)} quads, {4 * a.n} interface edges")


if __name__ == "__main__":
    main()
