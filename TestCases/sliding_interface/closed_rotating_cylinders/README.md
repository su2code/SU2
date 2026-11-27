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
