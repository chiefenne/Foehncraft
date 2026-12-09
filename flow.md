# Flow case `afterburner_plume_mach2`

## Limitations (11)

Read these before using the result (D199, [verification status](https://github.com/chiefenne/Foehncraft/blob/main/docs/verification/status.md)):

- **LIM001** Coupled pressure–velocity algorithm with pseudo-time steps is graded partial: one exact solution run with the coupled algorithm itself (the gas film of step 33); the incompressible cases are checked by giving the SIMPLEC result (docs/verification/status.md)
- **LIM001** Total-pressure inlet is graded partial: no exact solution with a total-pressure inlet (for example Poiseuille flow driven by p₀) (docs/verification/status.md)
- **LIM001** All-speed pressure equation: PISO, SIMPLEC (stage AS1); restart (stage AS4c); several ranks (stage AS4d); pressure solves chosen by the solver, GPU backends (stage AS5) is graded partial: no reference-data case; above Mach 0.3 the evidence is the steady nozzle of compressible.boundaries (to Mach 3.3, exact) and the shock tubes of compressible.hybrid_flux (exact) (docs/verification/status.md)
- **LIM001** Conservative total energy of the all-speed form (stage AS2) is graded partial: across a steady normal shock the total enthalpy is kept (the nozzle of compressible.boundaries) and a closed shock tube keeps its total energy (compressible.hybrid_flux); across the oblique shock of the wedge (V5, stage AS3c) the total enthalpy is not measured (docs/verification/status.md)
- **LIM001** All-speed form with the coupled algorithm (stage AS1b) is graded partial: what the all-speed form itself does not have yet (compressible.all_speed): turbulence, the GPU (docs/verification/status.md)
- **LIM001** Boundaries of the all-speed form: total state, mass flow, supersonic inflow and outlets, non-reflecting ends; upwind-biased face density (stages AS3, AS3c) is graded partial: with the default flux the cells next to a shock ring: the pressure of the first cell behind it is up to 15 % too high, eight cells later the ringing is gone; [compressible] flux = "hybrid" removes it (compressible.hybrid_flux) (docs/verification/status.md)
- **LIM001** Hybrid flux of the all-speed form: a central shock flux in the cells of a shock (stage AS3b) is graded partial: a time step with a shock must be converged with a tolerance (13 to 17 outer iterations per step in the tubes); above an acoustic Courant number of about 3 the iterations also need [solver.momentum] relaxation = 0.7 (docs/verification/status.md)
- **LIM003** steady solve not converged to its tolerance on the mesh of 363500 cells (450 iterations): the result may still change with more iterations
- **LIM004** one mesh only: the discretisation uncertainty is not estimated (a level sweep with `[verification] levels` gives the GCI)
- **CMP004** the limiter (venkatakrishnan) held the density back on 32 of the 19316 faces above Mach 0.9 (0.0 % of all interior faces): the face density is first order there
- **CMP008** the shock flux of the hybrid form acted on 114 of the 725515 interior faces at the end of the run (0.0 %; at most 1067 during the run): the fluxes of mass, momentum and total energy are first order there

Boundary-condition check:

- note BC018: no prescribed inflow: the flow rate follows from the pressure boundaries
- warning THM005: walls without [boundary.<name>.energy] are adiabatic: nozzle_wall

| Mesh | Iterations | Converged | Largest residual | ns/cell/iteration | L2 error | Linf error | p error | Reference deviation |
|---|---|---|---|---|---|---|---|---|
| examples/cases/flow/../../meshes/jet_plume.su2 (SU2 2D ASCII): 363500 cells | 450 | no | 2.41e-3 | 10039 | – | – | – | – |

363500 cells, conservation ledger of the final state:

| Term | Value |
|---|---|
| mass imbalance | +2.059324e-4 kg/s |
| largest relative mass imbalance (-) | +1.894330e-7  |
| power into the fluid through nozzle_inlet | +1.141446e5 W |
| power into the fluid through nozzle_wall | +1.134222e-12 W |
| power into the fluid through ambient_left | -5.573802e3 W |
| power into the fluid through outlet | -1.862226e1 W |
| power into the fluid through ambient_bottom | -1.406705e3 W |
| power into the fluid through ambient_top | -1.415538e3 W |
| power into the fluid through zmin | +4.907334e-27 W |
| power into the fluid through zmax | -3.688005e-27 W |
| viscous dissipation | +5.754698e-3 W |
| storage (change of kinetic energy) | +0.000000e0 W |
| numerical dissipation | +2.079233e5 W |
| numerical dissipation, relative (-) | +1.016707e0  |
| of it pressure (momentum interpolation) | +6.964153e2 W |
| of it convection and time schemes | +2.072269e5 W |

First law, domain (total energy, enthalpy + kinetic − p V): Balance = E_in − E_out + E_source + E_work − dE/dt

| Term | Value |
|---|---|
| **E_in** | +2.021891e5 W |
| nozzle_inlet convected enthalpy | +1.966777e5 W |
| nozzle_inlet kinetic energy convected | +3.788834e3 W |
| ambient_left kinetic energy convected | +1.722576e3 W |
| **E_out** | +2.308907e5 W |
| ambient_left conduction | +1.886945e-5 W |
| ambient_left convected enthalpy | +2.435066e4 W |
| outlet convected enthalpy | +2.294704e4 W |
| ambient_bottom conduction | +1.691820e-4 W |
| ambient_bottom convected enthalpy | +9.031907e4 W |
| ambient_top conduction | +1.699674e-4 W |
| ambient_top convected enthalpy | +9.043309e4 W |
| outlet kinetic energy convected | +1.862226e1 W |
| ambient_bottom kinetic energy convected | +1.406705e3 W |
| ambient_top kinetic energy convected | +1.415538e3 W |
| **E_source** | +0.000000e0 W |
| **E_work** | -2.471759e-3 W |
| nozzle_wall viscous work | -3.763169e-4 W |
| ambient_left viscous work | -3.904603e-6 W |
| zmin viscous work | -1.045632e-3 W |
| zmax viscous work | -1.045632e-3 W |
| **dE/dt** | +0.000000e0 W |
| **Balance** | -2.870164e4 W |
| relative (-) | -6.276e-2 |
| inside, not summed: exchange between the parts, Σ |q| V | +4.572919e5 W |
| inside, not summed: viscous dissipation, kinetic to heat | -5.754698e-3 W |
| inside, not summed: numerical dissipation, kinetic to heat | +2.079233e5 W |

| Boundary | Type | Mass flow (kg/s) | Mean pressure (Pa) | Force (N) | Torque (N m) |
|---|---|---|---|---|---|
| nozzle_inlet | total-pressure-inlet | -8.247640e-1 | 7.884993e5 | [-1.2216e3, 0.0000e0, 0.0000e0] | - |
| nozzle_wall | slip-wall | -2.253415e-18 | 4.753883e5 | [6.9797e2, 1.4028e0, 0.0000e0] | - |
| ambient_left | static-pressure-outlet | 2.445761e-2 | 9.532022e4 | [3.6029e1, 0.0000e0, 0.0000e0] | - |
| outlet | static-pressure-outlet | 9.183568e-2 | 1.013250e5 | [0.0000e0, 0.0000e0, 0.0000e0] | - |
| ambient_bottom | static-pressure-outlet | 3.540280e-1 | 1.013250e5 | [0.0000e0, 2.1685e-5, 0.0000e0] | - |
| ambient_top | static-pressure-outlet | 3.546486e-1 | 1.013250e5 | [0.0000e0, -2.2305e-5, 0.0000e0] | - |
| zmin | symmetry | -1.017142e-32 | 1.121962e5 | [0.0000e0, 0.0000e0, -1.5504e4] | - |
| zmax | symmetry | 1.619585e-32 | 1.121962e5 | [0.0000e0, 0.0000e0, 1.5504e4] | - |

Seconds per phase (R6): gradients 2.81, momentum assembly 14.37, momentum solve 2.61, pressure assembly 427.04, pressure solve 41.92, multigrid setup 18.84 (48 setups, 78 of the momentum sweeps), scalars 39.81

All checks passed (561.7 s).
