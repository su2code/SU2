#!/usr/bin/env python3
"""Extrude a (multizone) 2D SU2 mesh along z.

  triangles -> prisms, quadrilaterals -> hexahedra, boundary lines -> quadrilaterals,
  plus two new markers per zone: <zmin_tag> (z = 0) and <zmax_tag> (z = Lz).

Usage:
  extrude_su2.py in.su2 out.su2 --dz 0.015 --layers 2 [--layers-per-zone 2,3,2]
                 [--zmin-tag z_min] [--zmax-tag z_max]

Each zone spans z in [0, Lz] with Lz = dz * layers (of the first zone, unless
--lz is given); with --layers-per-zone the zones keep the same Lz but different
layer counts, so the interface quads do not match in z.

Orientation follows VTK (prism base (0,1,2) normal pointing away from (3,4,5);
hexahedron base normal pointing towards (4,5,6,7)); boundary faces have outward
normals for z_min/z_max. SU2 re-orients anything it finds inverted anyway.
"""

import argparse

LINE, TRI, QUAD, HEXA, PRISM = 3, 5, 9, 12, 13


def strip(line):
    return line.split("%")[0].strip()


def read_su2(path):
    with open(path) as f:
        lines = f.read().split("\n")
    zones, i = [], 0
    nzone = 1
    cur = None

    def new_zone():
        z = dict(elems=[], points=[], markers=[])
        zones.append(z)
        return z

    while i < len(lines):
        t = strip(lines[i])
        if not t:
            i += 1
            continue
        key, _, val = t.partition("=")
        key, val = key.strip(), val.strip()
        if key == "NZONE":
            nzone = int(val)
        elif key == "IZONE":
            cur = new_zone()
        elif key == "NDIME":
            if cur is None:
                cur = new_zone()
            if int(val) != 2:
                raise SystemExit("input mesh must be 2D")
        elif key == "NELEM":
            n = int(val)
            for k in range(n):
                f = lines[i + 1 + k].split()
                typ = int(f[0])
                nn = {TRI: 3, QUAD: 4}[typ]
                cur["elems"].append((typ, [int(x) for x in f[1:1 + nn]]))
            i += n
        elif key == "NPOIN":
            n = int(val.split()[0])
            for k in range(n):
                f = lines[i + 1 + k].split()
                cur["points"].append((float(f[0]), float(f[1])))
            i += n
        elif key == "MARKER_TAG":
            tag = val
            n = int(strip(lines[i + 1]).split("=")[1])
            el = []
            for k in range(n):
                f = lines[i + 2 + k].split()
                if int(f[0]) != LINE:
                    raise SystemExit(f"unexpected boundary element type {f[0]} in marker {tag}")
                el.append((int(f[1]), int(f[2])))
            cur["markers"].append((tag, el))
            i += n + 1
        i += 1
    if len(zones) != nzone:
        raise SystemExit(f"read {len(zones)} zones, header says {nzone}")
    return zones


def signed_area(pts, nodes):
    a = 0.0
    for k in range(len(nodes)):
        x0, y0 = pts[nodes[k]]
        x1, y1 = pts[nodes[(k + 1) % len(nodes)]]
        a += x0 * y1 - x1 * y0
    return 0.5 * a


def extrude_zone(z, layers, lz, zmin_tag, zmax_tag):
    pts2, n2 = z["points"], len(z["points"])

    def pid(p, k):  # point p of layer k
        return k * n2 + p

    points = [(x, y, lz * k / layers) for k in range(layers + 1) for (x, y) in pts2]

    vol, bot, top = [], [], []
    for typ, nodes in z["elems"]:
        ccw = nodes if signed_area(pts2, nodes) > 0 else nodes[::-1]
        if typ == TRI:
            a, b, c = ccw
            for k in range(layers):
                vol.append((PRISM, [pid(a, k), pid(c, k), pid(b, k), pid(a, k + 1), pid(c, k + 1), pid(b, k + 1)]))
            bot.append((TRI, [pid(a, 0), pid(c, 0), pid(b, 0)]))
            top.append((TRI, [pid(a, layers), pid(b, layers), pid(c, layers)]))
        else:
            a, b, c, d = ccw
            for k in range(layers):
                vol.append((HEXA, [pid(a, k), pid(b, k), pid(c, k), pid(d, k),
                                   pid(a, k + 1), pid(b, k + 1), pid(c, k + 1), pid(d, k + 1)]))
            bot.append((QUAD, [pid(a, 0), pid(d, 0), pid(c, 0), pid(b, 0)]))
            top.append((QUAD, [pid(a, layers), pid(b, layers), pid(c, layers), pid(d, layers)]))

    markers = []
    for tag, edges in z["markers"]:
        quads = [(QUAD, [pid(a, k), pid(b, k), pid(b, k + 1), pid(a, k + 1)]) for (a, b) in edges for k in range(layers)]
        markers.append((tag, quads))
    markers.append((zmin_tag, bot))
    markers.append((zmax_tag, top))
    return dict(points=points, elems=vol, markers=markers)


def write_su2(path, zones):
    with open(path, "w") as f:
        f.write(f"NZONE= {len(zones)}\n")
        for iz, z in enumerate(zones, 1):
            f.write(f"IZONE= {iz}\n\nNDIME= 3\n")
            f.write(f"NELEM= {len(z['elems'])}\n")
            for ie, (typ, nodes) in enumerate(z["elems"]):
                f.write(f"{typ}\t" + "\t".join(map(str, nodes)) + f"\t{ie}\n")
            f.write(f"NPOIN= {len(z['points'])}\n")
            for ip, (x, y, zz) in enumerate(z["points"]):
                f.write(f"{x:.15e}\t{y:.15e}\t{zz:.15e}\t{ip}\n")
            f.write(f"NMARK= {len(z['markers'])}\n")
            for tag, el in z["markers"]:
                f.write(f"MARKER_TAG= {tag}\nMARKER_ELEMS= {len(el)}\n")
                for typ, nodes in el:
                    f.write(f"{typ}\t" + "\t".join(map(str, nodes)) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--dz", type=float, required=True)
    ap.add_argument("--layers", type=int, default=2)
    ap.add_argument("--layers-per-zone", default=None)
    ap.add_argument("--lz", type=float, default=None)
    ap.add_argument("--zmin-tag", default="z_min")
    ap.add_argument("--zmax-tag", default="z_max")
    a = ap.parse_args()

    zones = read_su2(a.inp)
    lpz = [int(x) for x in a.layers_per_zone.split(",")] if a.layers_per_zone else [a.layers] * len(zones)
    if len(lpz) != len(zones):
        raise SystemExit("--layers-per-zone must list one value per zone")
    lz = a.lz if a.lz is not None else a.dz * lpz[0]
    out = [extrude_zone(z, l, lz, a.zmin_tag, a.zmax_tag) for z, l in zip(zones, lpz)]
    write_su2(a.out, out)
    for iz, (z, l) in enumerate(zip(out, lpz), 1):
        nq = sum(len(e) for t, e in z["markers"] if "interface" in t)
        print(f"zone {iz}: layers {l}, Lz {lz:g}, points {len(z['points'])}, volume elems {len(z['elems'])}, "
              f"interface quads {nq}, markers {[t for t, _ in z['markers']]}")


if __name__ == "__main__":
    main()
