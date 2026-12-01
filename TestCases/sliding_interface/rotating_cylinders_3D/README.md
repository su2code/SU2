# rotating_cylinders_3D

`rotating_cylinders` extruded along z (prisms; the sliding-interface faces are **quadrilaterals**),
with symmetry on the new `z_min` / `z_max` planes, so the solution must reproduce the 2D case
plane by plane.

Meshes (not versioned): `../rotating_cylinders/rotating_cylinders.su2` extruded in z with dz = 0.015 per layer,
2 layers in every zone (`rotating_cylinders_3D.su2`) or 2/3/2 layers over Lz = 0.03 (`rotating_cylinders_3D_zshift.su2`).

`_zshift`: zone 2 has 3 layers instead of 2, so its interface quads do not match the neighbours in z
either. Configs: `rot_cylinders_3D[_zshift]_{WA,NN}.cfg` (WEIGHTED_AVERAGE / NEAREST_NEIGHBOR).
