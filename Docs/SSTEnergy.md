# SST turbulent kinetic energy in the compressible solver

The compressible SST solver stores total energy per unit mass as
`E = e + |u|²/2 + k`. Thermodynamic pressure and temperature use `e`;
total enthalpy and its convective flux include `k`. Flow Jacobians hold `k`
fixed because it is advanced by the separate turbulence solver.

With SST, `CONV_NUM_METHOD_FLOW= JST_MAT`, `TURKEL_PREC` and
`LOW_MACH_PREC= YES` recover `rho*k` from the total energy with the ideal-gas
equation of state, so they require `FLUID_MODEL= STANDARD_AIR` or `IDEAL_GAS`.

This convention does not change the SST model terms (turbulent stress,
production of `k`, transport of `k` in the energy flux).
