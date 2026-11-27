# vortex_disk

Accuracy test with an exact solution: SU2's `INVISCID_VORTEX` (centre (-0.5, 0), radius 0.1,
Mach 0.5) convected across a rotating disk (radius 0.4, 0.75 rad per time unit) up to t = 1/U,
so it crosses the sliding interface twice. Quadrilateral meshes from `make_disk_mesh.py`:

```
for n in 16 32 64; do
  python3 make_disk_mesh.py disk_L$((n/16))_match.su2    --n $n                      # conformal at t = 0
  python3 make_disk_mesh.py disk_L$((n/16))_nonmatch.su2 --n $n --n-outer $((n*3/2)) # outer side 1.5x finer
  python3 make_disk_mesh.py disk_L$((n/16))_single.su2   --n $n --merged             # single zone, no interface
done
# 3D extrusion (hexahedra, quadrilateral interface faces, z symmetry):
python3 ../rotating_cylinders_3D/extrude_su2.py disk_L1_nonmatch.su2 disk3D_L1_nonmatch.su2 --dz 0.04 --layers 2
python3 ../rotating_cylinders_3D/extrude_su2.py disk_L1_match.su2    disk3D_L1_match.su2    --dz 0.04 --layers 2
```

Configs: `vortex_mz.cfg` (two zones), `vortex_mz_3D.cfg`, `vortex_single.cfg` (reference without
interface). Per level the time step is T/N with N = 76 / 152 / 304 (L1 / L2 / L4), set together with the
mesh and the interpolation method by the driver script. The static outer zone uses `RIGID_MOTION` at
zero rate (with `GRID_MOVEMENT= NONE` the outer->inner coupling was not updated before the B8 fix).
