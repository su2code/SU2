# closed_rotating_cylinders

Global conservation test for the sliding interface. `rotating_cylinders` with the inlet and the outlet
turned into Euler walls, zone 2 static, zone 3 rotating (-300 rad/s, dt = 2e-4 s: about one
interface cell per time step), Mach 0.3 initial uniform flow. All walls are static, so in inviscid
flow total **mass and energy** are conserved exactly by a conservative scheme (up to the dual-time
convergence level); any drift comes from the interfaces.

Uses the meshes of `../rotating_cylinders` and `../rotating_cylinders_3D` (see its README).
Restart files are written as ASCII every time step; per-zone histories (`WRT_ZONE_HIST= YES`) contain
the mass flow through each interface marker (`MARKER_ANALYZE` in the zone configs).
Total mass/energy per step = sum over nodes of (conservative variable x median-dual volume).

`conservation_closed_{WA,NN}.cfg` are the conservation regression variants: 100 coupling iterations per step and
the INTERFACE_BALANCE fields on screen (imbalance of both interfaces and the global mass drift since the end of
the first step). WA has geometric floors of 4.6e-3 and 6.6e-4 on the curved non-matching circles, and a drift of
about 6e-8 per step; NN has 1.6e-1, 1.6e-2 and 2e-6.

Light closed annulus box (own meshes, committed): an outer static ring and an inner rotating ring with walls at
r = 0.3 and 0.8, and a curved non-matching circular interface (64 / 48 cells around). The 3D mesh is the same box
extruded in z, with two layers and quadrilateral interface faces.
```
python3 make_annulus_mesh.py closed_annulus_2D.su2 --dim 2
python3 make_annulus_mesh.py closed_annulus_3D.su2 --dim 3
```
- `conservation_annulus_{2D,3D}_WA.cfg` (regression): 12 steps, 100 coupling iterations, INTERFACE_BALANCE on screen.
  - Imbalance floor about 1e-3, global mass drift 3.4e-5 (coarse curved interface).
  - With matching resolution (64/64) the imbalance at the aligned first step is 3e-14 in 2D and 3D.
  - 2D and 3D differ by about 1%, also with matching interfaces: a 2D/3D difference of the volume discretisation
    on this coarse mesh, not of the interface.
