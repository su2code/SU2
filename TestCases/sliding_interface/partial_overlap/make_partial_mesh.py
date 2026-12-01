#!/usr/bin/env python3
"""Two-zone 2D mesh with a PARTIALLY overlapping zone interface (quads).

  make_partial_mesh.py out.su2 [--n1 12] [--n2 9] [--y0 0.2]

zone 1: [0, 1] x [0, 1],  n1 x n1 cells; markers inlet (x=0), bottom (y=0), top (y=1), interface_1 (x=1)
zone 2: [1, 2] x [y0, 1], n2 x round(n2*(1-y0)) cells; markers interface_2 (x=1), bottom_2 (y=y0), top_2 (y=1),
        outlet (x=2)
The interface of zone 2 covers only y in [y0, 1] of the interface of zone 1 (non-matching resolutions too):
zone-1 interface vertices below y0 have no overlap at all, the one around y0 is partially covered.
"""
import argparse

QUAD, LINE = 9, 3


def block(x0, x1, y0, y1, nx, ny):
    pts = [(x0 + (x1 - x0) * i / nx, y0 + (y1 - y0) * j / ny) for j in range(ny + 1) for i in range(nx + 1)]

    def idx(i, j):
        return j * (nx + 1) + i

    quads = [[idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)] for j in range(ny) for i in range(nx)]
    edges = dict(
        left=[[idx(0, j + 1), idx(0, j)] for j in range(ny)],
        right=[[idx(nx, j), idx(nx, j + 1)] for j in range(ny)],
        bottom=[[idx(i, 0), idx(i + 1, 0)] for i in range(nx)],
        top=[[idx(i + 1, ny), idx(i, ny)] for i in range(nx)],
    )
    return pts, quads, edges


def write_zone(f, pts, quads, markers):
    f.write("NDIME= 2\n")
    f.write(f"NELEM= {len(quads)}\n")
    for e, q in enumerate(quads):
        f.write(f"{QUAD}\t" + "\t".join(map(str, q)) + f"\t{e}\n")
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
    ap.add_argument("--n1", type=int, default=12)
    ap.add_argument("--n2", type=int, default=9)
    ap.add_argument("--y0", type=float, default=0.2)
    a = ap.parse_args()
    p1, q1, e1 = block(0.0, 1.0, 0.0, 1.0, a.n1, a.n1)
    ny2 = max(2, round(a.n2 * (1.0 - a.y0)))
    p2, q2, e2 = block(1.0, 2.0, a.y0, 1.0, a.n2, ny2)
    with open(a.out, "w") as f:
        f.write("NZONE= 2\nIZONE= 1\n")
        write_zone(f, p1, q1, dict(inlet=e1["left"], bottom=e1["bottom"], top=e1["top"], interface_1=e1["right"]))
        f.write("IZONE= 2\n")
        write_zone(f, p2, q2, dict(interface_2=e2["left"], bottom_2=e2["bottom"], top_2=e2["top"], outlet=e2["right"]))
    print(f"zone 1: {len(p1)} points, interface edges {a.n1} over y in [0, 1]; "
          f"zone 2: {len(p2)} points, interface edges {ny2} over y in [{a.y0}, 1]")


if __name__ == "__main__":
    main()
