# partial_overlap

Consistency test for a PARTIALLY overlapping sliding interface: uniform flow (Mach 0.3 along x, Euler)
through two static zones whose interface markers do not cover each other.

- zone 1: [0, 1] x [0, 1], 20 x 20 quads, interface `interface_1` at x = 1, y in [0, 1];
- zone 2: [1, 2] x [0.2, 1], 14 x 11 quads, interface `interface_2` at x = 1, y in [0.2, 1].

Zone-1 interface points below y = 0.2 overlap nothing on the donor side. The point at y = 0.2 is
partially covered. The resolutions do not match either. Walls are slip walls parallel to the flow
(`MARKER_EULER`), so with the free stream as initial condition any coupling that does not reproduce a
uniform state shows up immediately as a departure from it.

```
python3 make_partial_mesh.py partial_2D.su2
python3 ../rotating_cylinders_3D/extrude_su2.py partial_2D.su2 partial_3D.su2 --dz 0.05 --layers 2   # hexahedra, quad interface faces
```

Configs: `partial_{2D,3D}_{WA,NN}.cfg` (WEIGHTED_AVERAGE / NEAREST_NEIGHBOR, steady, 40 outer iterations;
the 3D ones add symmetry on `z_min`, `z_max`). Metric: the maximum over all nodes of
|q - median(q)| / |median(q)| for q = rho, rho*u, and max |rho*v| / |rho*u| (round-off level when the
coupling is consistent).

How each version behaves on this case:
- Before the fix: in 2D the donor march bounced back at the open end of the donor chain and counted a
  donor twice (coverage up to 1.77). The weights were not normalised and points without any overlap had
  no donor, so the uniform flow was destroyed. In 3D the 0/0 weights stopped the run (non-finite weights).
- After the fix: in 2D and 3D the weights are normalised by the covered length or area. A point that
  overlaps no donor takes the nearest donor, and the solver log reports how many points did so.
