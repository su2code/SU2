"""Mixed-out total temperature along the axisymmetric pipe, equal to that of the inlet streams for an adiabatic wall."""
import argparse
import math
from collections import defaultdict

import cantera as ct

from nusselt import read_tecplot


def fluxes(data, gas, species, idx):
    """Mass flow, species mass flow and total enthalpy flux of one cross section, linear profiles between nodes."""
    names = ("mass", "species", "enthalpy")
    total = dict.fromkeys(names, 0.0)
    values = []
    for i in idx:
        y = data[f"Species_{species[0]}"][i]
        gas.TPY = data["Temperature"][i], data["Pressure"][i], {species[0]: y, species[1]: 1.0 - y}
        mflux = data["Density"][i] * data["Velocity_x"][i]
        h0 = gas.enthalpy_mass + 0.5 * (data["Velocity_x"][i] ** 2 + data["Velocity_y"][i] ** 2)
        values.append((mflux, mflux * y, mflux * h0))
    for a, b, fa, fb in zip(idx[:-1], idx[1:], values[:-1], values[1:]):
        ra, rb = data["y"][a], data["y"][b]
        for name, va, vb in zip(names, fa, fb):
            total[name] += 2.0 * math.pi * (rb - ra) * (va * (2 * ra + rb) + vb * (ra + 2 * rb)) / 6.0
    return total


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("volume", nargs="?", default="flow.dat")
    p.add_argument("--mechanism", default="h2o2.yaml")
    p.add_argument("--species", nargs=2, default=("H2", "N2"))
    a = p.parse_args()

    data = read_tecplot(a.volume)
    gas = ct.Solution(a.mechanism)
    columns = defaultdict(list)
    for i, x in enumerate(data["x"]):
        columns[round(x, 12)].append(i)
    sections = sorted(columns)
    print(f"x [m]  mass flow [kg/s]  {a.species[0]} flow [kg/s]  total temperature [K]  {a.species[0]} axis/wall")
    for x in sections[:: max(1, len(sections) // 20)]:
        idx = sorted(columns[x], key=lambda i: data["y"][i])
        f = fluxes(data, gas, a.species, idx)
        y = f["species"] / f["mass"]
        gas.Y = {a.species[0]: y, a.species[1]: 1.0 - y}
        gas.HP = f["enthalpy"] / f["mass"], data["Pressure"][idx[0]]
        ends = [data[f"Species_{a.species[0]}"][i] for i in (idx[0], idx[-1])]
        print(f"{x:.5f}  {f['mass']:.6e}  {f['species']:.6e}  {gas.T:.3f}  {ends[0]:.2e} {ends[1]:.2e}")


if __name__ == "__main__":
    main()
