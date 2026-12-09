# Flow case `afterburner_plume_mach2`

## Limitations (19)

Read these before using the result (D199, [verification status](https://github.com/chiefenne/Foehncraft/blob/main/docs/verification/status.md)):

- **LIM001** Coupled pressure–velocity algorithm with pseudo-time steps is graded partial: one exact solution run with the coupled algorithm itself (the gas film of step 33); the incompressible cases are checked by giving the SIMPLEC result (docs/verification/status.md)
- **LIM001** Total-pressure inlet is graded partial: no exact solution with a total-pressure inlet (for example Poiseuille flow driven by p₀) (docs/verification/status.md)
- **LIM001** k-ω SST (2003) is graded partial: asymmetric diffuser (gallery 199): not compared with the measurements of Buice & Eaton (pending); the separation point converges at order 1.6 only (GCI 4 %), and the steady solver needs about three times the iterations per halving of the mesh (4 909 on 111 360 cells) while the jet moves slowly to the upper wall; with sharp corners the finest mesh ends at the 8 000-iteration cap with residuals of 4e-7 and the separation point converges at order 0.6 (GCI 9 %) (docs/verification/status.md)
- **LIM001** automatic (SST, any y⁺) is graded partial: buffer layer: C_f +15.6 % and +14.8 % at first-cell y⁺ 4.6 and 9.3 (band ±2 %; TURB001 warns there) (docs/verification/status.md)
- **LIM001** Energy with a turbulence model (thermal wall function, Pr_t) is graded partial: no reference-data case of the energy equation with turbulence (the passive-scalar path has them; the energy path is checked against it) (docs/verification/status.md)
- **LIM001** All-speed pressure equation: PISO, SIMPLEC (stage AS1); restart (stage AS4c); several ranks (stage AS4d); pressure solves chosen by the solver, GPU backends (stage AS5) is graded partial: no reference-data case; above Mach 0.3 the evidence is the steady nozzle of compressible.boundaries (to Mach 3.3, exact) and the shock tubes of compressible.hybrid_flux (exact) (docs/verification/status.md)
- **LIM001** Conservative total energy of the all-speed form (stage AS2) is graded partial: across a steady normal shock the total enthalpy is kept (the nozzle of compressible.boundaries) and a closed shock tube keeps its total energy (compressible.hybrid_flux); across the oblique shock of the wedge (V5, stage AS3c) the total enthalpy is not measured (docs/verification/status.md)
- **LIM001** All-speed form with the coupled algorithm (stage AS1b) is graded partial: what the all-speed form itself does not have yet (compressible.all_speed): turbulence, the GPU (docs/verification/status.md)
- **LIM001** Boundaries of the all-speed form: total state, mass flow, supersonic inflow and outlets, non-reflecting ends; upwind-biased face density (stages AS3, AS3c) is graded partial: with the default flux the cells next to a shock ring: the pressure of the first cell behind it is up to 15 % too high, eight cells later the ringing is gone; [compressible] flux = "hybrid" removes it (compressible.hybrid_flux) (docs/verification/status.md)
- **LIM001** Hybrid flux of the all-speed form: a central shock flux in the cells of a shock (stage AS3b) is graded partial: a time step with a shock must be converged with a tolerance (13 to 17 outer iterations per step in the tubes); above an acoustic Courant number of about 3 the iterations also need [solver.momentum] relaxation = 0.7 (docs/verification/status.md)
- **LIM001** RANS turbulence models in the all-speed form: the static pressure, the viscous heating of the turbulent layer (stage AS8) is graded partial: the comparison of the diffuser with the measured wall pressures and shock positions of Bogar, Sajben & Kroutil was not made: the data stay out of the repository and the comparison waits for the maintainer's decision (A10 of the step page) (docs/verification/status.md)
- **LIM002** largest Mach number 3.1454 is outside the validated range 0 to 2.1 of All-speed form with the coupled algorithm (stage AS1b)
- **LIM002** largest Mach number 3.1454 is outside the validated range 0 to 2.5 of Hybrid flux of the all-speed form: a central shock flux in the cells of a shock (stage AS3b)
- **LIM002** largest Mach number 3.1454 is outside the validated range 0 to 1.4 of RANS turbulence models in the all-speed form: the static pressure, the viscous heating of the turbulent layer (stage AS8)
- **LIM003** steady solve not converged to its tolerance on the mesh of 171400 cells (3000 iterations): the result may still change with more iterations
- **LIM004** one mesh only: the discretisation uncertainty is not estimated (a level sweep with `[verification] levels` gives the GCI)
- **CMP004** the limiter (venkatakrishnan) held the density back on 74 of the 85433 faces above Mach 0.9 (0.0 % of all interior faces): the face density is first order there
- **CMP008** the shock flux of the hybrid form acted on 367 of the 341792 interior faces at the end of the run (0.1 %; at most 19635 during the run): the fluxes of mass, momentum and total energy are first order there
- **CMP006** the outflow through 98 of the 240 faces of `outlet` is supersonic: the given pressure is not imposed there, the pressure of those faces is extrapolated from the cells

Boundary-condition check:

- note BC018: no prescribed inflow: the flow rate follows from the pressure boundaries
- note TURB005: no wall boundary: the wall distance is infinite (F₁ = 0, F₂ = 0)
- warning THM005: walls without [boundary.<name>.energy] are adiabatic: nozzle_wall

| Mesh | Iterations | Converged | Largest residual | ns/cell/iteration | L2 error | Linf error | p error | Reference deviation |
|---|---|---|---|---|---|---|---|---|
| examples/cases/flow/../../meshes/jet_plume.su2 (SU2 2D ASCII): 171400 cells | 3000 | no | 3.96e-4 | 5300 | – | – | – | – |

171400 cells, conservation ledger of the final state:

| Term | Value |
|---|---|
| mass imbalance | +4.505886e-2 kg/s |
| largest relative mass imbalance (-) | +6.302099e-6  |
| power into the fluid through nozzle_inlet | +3.764012e5 W |
| power into the fluid through nozzle_wall | -1.911141e-13 W |
| power into the fluid through ambient_left | +3.633659e3 W |
| power into the fluid through outlet | -2.682871e5 W |
| power into the fluid through ambient_bottom | -8.221098e1 W |
| power into the fluid through ambient_top | -8.534525e1 W |
| power into the fluid through zmin | -1.306809e-27 W |
| power into the fluid through zmax | +1.465074e-27 W |
| viscous dissipation | +2.273742e5 W |
| storage (change of kinetic energy) | +0.000000e0 W |
| numerical dissipation | +2.355395e5 W |
| numerical dissipation, relative (-) | +3.255259e-1  |
| of it pressure (momentum interpolation) | +3.067958e3 W |
| of it convection and time schemes | +2.324715e5 W |

First law, domain (total energy, enthalpy + kinetic − p V): Balance = E_in − E_out + E_source + E_work − dE/dt

| Term | Value |
|---|---|
| **E_in** | +1.156180e6 W |
| nozzle_inlet conduction | +1.835450e-2 W |
| nozzle_inlet convected enthalpy | +1.135482e6 W |
| nozzle_inlet kinetic energy convected | +1.203787e4 W |
| ambient_left kinetic energy convected | +8.659869e3 W |
| **E_out** | +1.382951e6 W |
| ambient_left conduction | +4.863210e3 W |
| ambient_left convected enthalpy | +1.681061e3 W |
| outlet conduction | +2.595934e2 W |
| outlet convected enthalpy | +1.090756e6 W |
| ambient_bottom conduction | +1.507028e1 W |
| ambient_bottom convected enthalpy | +4.974973e2 W |
| ambient_top conduction | +1.571202e1 W |
| ambient_top convected enthalpy | +4.996435e2 W |
| outlet kinetic energy convected | +2.841984e5 W |
| ambient_bottom kinetic energy convected | +8.116434e1 W |
| ambient_top kinetic energy convected | +8.430592e1 W |
| **E_source** | +0.000000e0 W |
| **E_work** | -3.022187e4 W |
| nozzle_wall viscous work | -8.448337e-4 W |
| outlet viscous work | -1.648233e1 W |
| ambient_bottom viscous work | -2.756315e-2 W |
| ambient_top viscous work | -2.942868e-2 W |
| zmin viscous work | -1.510266e4 W |
| zmax viscous work | -1.510266e4 W |
| **dE/dt** | +2.025565e4 W |
| kinetic energy | +2.025565e4 W |
| **Balance** | -2.772492e5 W |
| relative (-) | -1.236e-1 |
| inside, not summed: exchange between the parts, Σ |q| V | +2.244004e6 W |
| inside, not summed: viscous dissipation, kinetic to heat | -2.273742e5 W |
| inside, not summed: numerical dissipation, kinetic to heat | +2.355395e5 W |

| Boundary | Type | Mass flow (kg/s) | Mean pressure (Pa) | Force (N) | Torque (N m) |
|---|---|---|---|---|---|
| nozzle_inlet | total-pressure-inlet | -8.089056e-1 | 1.369355e6 | [-2.2543e3, 0.0000e0, 0.0000e0] | - |
| nozzle_wall | slip-wall | -1.311992e-17 | 7.628446e5 | [1.3159e3, 1.2227e-4, 0.0000e0] | - |
| ambient_left | static-pressure-outlet | -6.120929e-1 | 1.003168e5 | [1.9156e1, 0.0000e0, 0.0000e0] | - |
| outlet | static-pressure-outlet | 1.133442e0 | 1.004505e5 | [-1.7489e1, 0.0000e0, 0.0000e0] | - |
| ambient_bottom | static-pressure-outlet | 1.654919e-1 | 1.013138e5 | [0.0000e0, 2.2368e-1, 0.0000e0] | - |
| ambient_top | static-pressure-outlet | 1.671232e-1 | 1.013138e5 | [0.0000e0, -2.2381e-1, 0.0000e0] | - |
| zmin | symmetry | 3.068043e-33 | 1.043402e5 | [0.0000e0, 0.0000e0, -1.2140e4] | - |
| zmax | symmetry | -4.126004e-33 | 1.043402e5 | [0.0000e0, 0.0000e0, 1.2140e4] | - |

Seconds per phase (R6): gradients 51.31, momentum assembly 81.27, momentum solve 33.72, pressure assembly 244.67, pressure solve 77.86, multigrid setup 178.25 (890 setups, 660 of the momentum sweeps), turbulence model 483.37, scalars 212.07

Failed checks:

- examples/cases/flow/../../meshes/jet_plume.su2 (SU2 2D ASCII): 171400 cells: net mass flow out of the domain 6.30e-6 of the largest boundary flow
