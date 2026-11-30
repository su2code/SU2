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
