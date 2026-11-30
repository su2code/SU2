# periodic_sector

Sliding interface with ROTATIONAL periodicity: an axial rotor-stator sector without blades. Two zones of an
annular duct (axis x, hub radius 0.6, casing radius 1, 20 degree sector), both rotationally periodic about x.

- zone 1 (stator side, static): x in [0, 0.5], 8 x 5 x 8 hexahedra (x, r, theta);
- zone 2 (rotor side, `RIGID_MOTION` about x, 62.5 rad/s = 2.5 degrees per time step): x in [0.5, 1],
  8 x 4 x 10 hexahedra. The interface faces (quadrilaterals) do not match radially or in theta.

As the rotor turns, its interface slides along the periodic direction. Part of each interface then faces
the periodic image of the other zone (wrap-around across the periodic boundary). WEIGHTED_AVERAGE finds
those donors in periodic images of the donor interface (F1), and rotates the velocity of image donors.
Before F1 these targets took the nearest donor, and the interface mass imbalance grew to ~1% as the rotor
turned. With F1 it stays at the aligned level (~1e-4 with converged coupling).

Flow: inviscid, Mach 0.3 axial. The inlet profile (`inlet_0.dat`) is rotationally periodic: a 15 degree
swirl and a hot streak (+15% total temperature) off the sector centre, which crosses the interface. Hub
and casing are slip walls, and the outlet is at static pressure.

```
python3 make_sector_mesh.py sector.su2 --inlet inlet_0.dat
```

With `--sectors2 N` the rotor zone gets a different pitch (unequal pitch). SU2 then stops with an error,
because a phase-lag treatment for unequal pitch is not implemented yet. A common sector with the same
periodic angle on both sides (multi-passage) is needed instead.

Configs: `sector_WA.cfg` (WEIGHTED_AVERAGE, in the regression) and `sector_NN.cfg` (NEAREST_NEIGHBOR).
The zone configs `zone_stator.cfg` and `zone_rotor.cfg` also write the conserved totals and the interface
fluxes to the history, to measure the interface imbalance. The mesh and the inlet profile are in the TestCases
repository (`sliding_interface/periodic_sector/`); the command above regenerates both.

The translational counterpart is `../bars_SST_2D/bars_translating_{WA,NN}.cfg`: the bars_SST_2D mesh
(pitch 0.105 in y), inviscid, with the channel zone translating along the periodic direction at
0.01 per time step.

`conservation_sector_{WA,NN}.cfg` are the conservation regression variants: 200 coupling iterations per step and
the INTERFACE_BALANCE fields on screen. `IMBALANCE_MASS[0]` = |F_A + F_B| / max(|F_A|, |F_B|) of the mass fluxes
exchanged on the two sides; WA gives about 1.1e-4, from the hub and casing arcs; NN gives about 7e-4 to 1e-2.
