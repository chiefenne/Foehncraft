# Example gallery

What Foehncraft computes, one picture per case, with the commands that
reproduce it. Command sequences for everyday tasks are in
[Recipes](recipes.md); all case files are listed in the
[Case catalogue](cases.md).

All commands run from the repository root. Case files are in
`examples/cases/`.

The gallery is split by topic; each page has its own table of contents. The numbers are global and stay the same, so "gallery 12" always means the same entry.

| Page | What it covers | Examples |
|---|---|---|
| [Kernel benchmarks and GPU runs](gallery/benchmarks.md) | gate G1 on CPUs and GPUs, on box, polyhedral and tetrahedral meshes, and the flow loop on a GPU | 1, 2, 7, 16, 393b, 416, 418, 423, 431, 434, 435, 438, 440, 442, 448, 464, 457, 444, 447, 446, 449, 445, 451, 455, 460, 461, 490, 493 |
| [Meshes](gallery/meshes.md) | the built-in test mesher in 2D and 3D, partitioning, the Gmsh, SU2, OpenFOAM, CGNS, Fluent `.msh` and VTK readers, flow on poor Gmsh meshes with remediation, the operator exactness check, the canonical local mesh and exact reductions over ranks | 3, 4, 5, 6, 26, 127, 129, 134, 138, 189, 200, 219, 230, 231, 234, 244, 262, 279, 290, 301, 303, 304, 305, 557 |
| [Scalar transport and the pressure solver](gallery/scalar-pressure.md) | convection–diffusion order of accuracy, convection schemes and limiters, the pressure multigrid | 8, 9, 10, 11 |
| [Incompressible flow](gallery/flow.md) | steady and transient laminar verification and benchmarks (cavity, Poiseuille, Taylor–Green, cylinder, time-step control), the coupled algorithm and its multigrids, heat transfer in turbulent flow, rotating machinery (moving reference frame, sliding mesh, stirred vessels, several rotors) and the T-junction mixing study | 12, 13, 14, 15, 20, 78, 80, 81, 83, 85, 86, 87, 94, 95, 96, 98, 99, 100, 101, 102, 225, 103, 196 |
| [Passive scalars and the wall distance](gallery/scalars.md) | passive scalars carried by the flow, the bounded BDF2, the exact wall distance, the MLP vertex limiter | 63, 211 |
| [Energy equation and heat transfer](gallery/energy.md) | the energy equation of the fluid with temperature-dependent properties, viscous heating and thermal walls: a heated cavity, conduction with k(T), Couette flow heated by friction, conjugate heat transfer with solid regions, laminar and turbulent (a finned heat sink), transient, contact resistances, thermal acceleration, the cycle-averaged loop and the frozen-flow march, two fluids in one case, start values per region, gravity with Boussinesq buoyancy and the low-Mach variable density | 154, 156, 158, 159, 160, 511, 180, 190, 202, 208, 206, 534, 541, 543, 548, 396, 396b, 396f, 396g, 396h, 396i, 379, 186, 195, 397c, 397d, 397e, 397g, 397h, 397i, 397j, 397k, 397l, 397m, 397n, 403a, 403b, 403d, 403g, 524, 552, 601, 539, 536, 403h, 272, 221, 238, 387c, 387d, 387e, 406h, 346, 509, 528 |
| [Thermal radiation](gallery/radiation.md) | Monte Carlo radiation of grey gas and grey walls on a prescribed temperature field: the box furnace with cooled tubes, the cases with exact solutions, scrambled Sobol against pseudo-random emission | 259, 281, 380, 384, 384a, 383, 385, 386, 387, 387a, 387f, 393c, 406r, 406s, 525 |
| [Turbulence models](gallery/turbulence.md) | the RANS turbulence models with their wall treatments (k-ω SST, the k-ε family, k-ε-ζ-f, k-ε-ζ-f₀, elliptic-blending k-ε) on the flat plate, the channel, the backward-facing step and the impinging jet; curvature correction and QCR; manufactured solutions; the internal flows of D45 (pipe, plane diffuser, U-bend) with GCI | 68, 71, 73, 74, 88, 89, 90, 113, 115, 141, 140, 184, 194, 197, 193, 199, 388b, 388d, 204 |
| [Boundary conditions](gallery/boundary-conditions.md) | slip walls, axisymmetric wedges, inlet profiles from tables, backflow at pressure outlets, convective outlets, periodic modules, absolute pressure values (D239) | 21, 67, 425, 426, 220 |
| [Lagrangian sprays](gallery/sprays.md) | droplets as Lagrangian parcels in the gas flow: injectors, drag, gravity, wall behaviour, the mass book | 242, 265, 280, 283, 285, 292, 306, 306b, 318, 314, 319, 320, 321, 325, 324, 323, 326, 333, 335, 341, 343, 338, 344, 363, 369, 390a, 396c, 396d, 527, 545, 549 |
| [Porous regions](gallery/porous.md) | flow through porous matrices with a direction-dependent Darcy–Forchheimer resistance: a ceramic honeycomb, the exact pressure drop of a block | 273, 275, 407p, 392d |
| [Two fluids (volume of fluid)](gallery/multiphase.md) | water and air with a sharp interface: a water column collapsing against Martin & Moyce, Zalesak's disk, a static drop | 317, 358, 368, 373, 375, 375a, 375b, 375c, 407b, 407c, 407m, 407n, 454, 470, 472, 479, 480, 481, 482, 483, 484, 492, 502, 526, 558, 554, 551, 561, 678 |
| [Particles without a mesh](gallery/particles.md) | liquids that splash and break up as particles (smoothed particle hydrodynamics): a collapsing column, a stirred drum, water on a block | 471, 497, 499a, 499b, 521, 553, 556, 571, 576, 580, 596, 666, 671, 672, 670, 674, 687, 679, 695 |
| [Melting and solidification](gallery/melting.md) | materials that melt and freeze: the exact freezing front, wax between aluminium fins | 508, 510, 512, 514, 516, 584, 592, 594, 597, 598, 605 |
| [Plastics: melts and moulding](gallery/plastics.md) | melts whose viscosity follows the shear rate, the temperature and the pressure: a slit die, exact power-law profiles | 519, 544, 547, 555, 560, 562, 564, 566, 568, 572, 590, 599, 600, 602, 603, 604, 676, 685 |
| [Structures](gallery/structure.md) | the linear structural solver for reeds and other parts the flow moves: beams, MITC shells and quadratic solids, clamp springs and their fit to a measured frequency, contact with a seat and a stop, static, modal and transient analyses, thermal loads, temperatures mapped from a flow case (MS5, MS6) | 295, 297, 299, 300, 302, 308, 515, 532 |
| [Immersed bodies](gallery/immersed.md) | bodies in the flow without a body-fitted mesh: Brinkman penalisation of primitive bodies (L13 stage 1) | 270, 291, 313, 310, 589, 315, 322, 595, 357, 359, 360, 361, 639, 640, 643, 656, 392a, 392b, 392c |
| [Moving meshes and solids](gallery/moving-solids.md) | meshes whose nodes move in time: the deforming mesh with swept volumes, a piston compressing a closed gas volume, free-stream preservation (stage MS0, L22) | 296, 307, 593, 606, 610, 611, 417, 419, 421, 424, 430, 453, 529, 530, 531, 533, 588 |
| [Large-eddy simulation](gallery/les.md) | the numerics of scale-resolving simulation: kinetic-energy-preserving convection, the transient Rhie–Chow form, the ledger as the measure of numerical dissipation | 479a, 479b, 479c, 479d, 479e, 479f, 479g, 479h, 479i, 479j, 479k, 479l, 479m, 479n, 479o, 479p, 507, 522 |
| [Species and reacting flows](gallery/species.md) | species transport of ideal-gas mixtures on the variable density: mixture properties from kinetic theory, the closure species, the element ledger (steam furnace path, SF1) | 278, 289, 298, 351, 406d, 406e, 406g, 406k, 406o, 406t, 406u, 540, 538 |
| [Fog in the gas](gallery/fog.md) | water droplets that nucleate and grow in a supersaturated gas, carried by the moments of their sizes (QMOM): fog where warm humid gas mixes with cold air | 390d, 407x, 407y, 407z, 450, 504, 523, 569 |
| [Water and steam circuits](gallery/circuits.md) | one-dimensional water and steam tube circuits of a boiler on IAPWS-IF97: flow boiling in an evaporator tube, the natural circulation of a drum loop, two-phase pressure drop, wall temperatures and the CHF margin (steam furnace path, SF7b); the circuit behind the walls of a 3D flow, coupled implicitly (SF7c) | 312, 356 |
| [Expressions and materials](gallery/properties.md) | boundary values, body forces and viscosities as expressions, the material database, regions, walls with a mass flux | 23, 277 |
| [Python](gallery/python.md) | cases built, run and studied from Python: expressions with Python operators, callbacks, study tables | 24, 388a, 388c |
| [Adjoint](gallery/adjoint.md) | derivatives of a result by the numbers of its case, and maps of what a force, an obstacle or a wall flow at each point changes: the pressure drop of a laminar bend | 537 |
| [Verification](gallery/verification.md) | the discretisation uncertainty of mesh sweeps (grid convergence index) and the generated verification manual | 25, 170, 271 |
| [Post-processing](gallery/post-processing.md) | derived fields: vorticity, Q, λ₂, wall shear stress, y⁺, from the run or a restart file | 22, 108, 110 |
| [Run control, health and adjoint readiness](gallery/runs.md) | adjoint-ready kernels, runs that a program drives, balances and the divergence report, the log, the table columns, scheduled changes, iteration budgets, the tool registry and journal, the MCP server, the control port and an assistant's study | 17, 18, 19, 27, 28, 29, 166, 171, 172, 175, 177, 181, 316, 402, 633, 550, 698, 535 |

## All examples by number

| # | Example | Page |
|---|---|---|
| <a id="g1-cpu"></a>1 | [Kernel benchmark G1 on the CPU](gallery/benchmarks.md#g1-cpu) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="g1-gpu"></a>2 | [Kernel benchmark G1 on a Tesla T4](gallery/benchmarks.md#g1-gpu) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="mesh-types-3d"></a>3 | [The four test-mesh types in 3D](gallery/meshes.md#mesh-types-3d) | [Meshes](gallery/meshes.md) |
| <a id="poly-partition"></a>4 | [A polyhedral mesh in four parts](gallery/meshes.md#poly-partition) | [Meshes](gallery/meshes.md) |
| <a id="mesh-types-2d"></a>5 | [The four test-mesh types in 2D](gallery/meshes.md#mesh-types-2d) | [Meshes](gallery/meshes.md) |
| <a id="tjunction"></a>6 | [T-junction from Gmsh](gallery/meshes.md#tjunction) | [Meshes](gallery/meshes.md) |
| <a id="g1-stage1"></a>7 | [G1 on polyhedral and tetrahedral meshes](gallery/benchmarks.md#g1-stage1) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="scalar-mms"></a>8 | [Convection–diffusion, manufactured solution](gallery/scalar-pressure.md#scalar-mms) | [Scalar transport and the pressure solver](gallery/scalar-pressure.md) |
| <a id="oblique-step"></a>9 | [Oblique step: five convection schemes](gallery/scalar-pressure.md#oblique-step) | [Scalar transport and the pressure solver](gallery/scalar-pressure.md) |
| <a id="poisson-iterations"></a>10 | [Pressure solver: iterations over the mesh size](gallery/scalar-pressure.md#poisson-iterations) | [Scalar transport and the pressure solver](gallery/scalar-pressure.md) |
| <a id="poisson-amg-mms"></a>11 | [Poisson manufactured solution with the multigrid](gallery/scalar-pressure.md#poisson-amg-mms) | [Scalar transport and the pressure solver](gallery/scalar-pressure.md) |
| <a id="cavity"></a>12 | [Lid-driven cavity against Ghia et al.](gallery/flow.md#cavity) | [Incompressible flow](gallery/flow.md) |
| <a id="poiseuille"></a>13 | [Poiseuille flow: order of accuracy of the flow solver](gallery/flow.md#poiseuille) | [Incompressible flow](gallery/flow.md) |
| <a id="taylor-green"></a>14 | [Taylor–Green vortex: second order in time and space](gallery/flow.md#taylor-green) | [Incompressible flow](gallery/flow.md) |
| <a id="cylinder"></a>15 | [Cylinder in a channel: the Schäfer & Turek benchmark](gallery/flow.md#cylinder) | [Incompressible flow](gallery/flow.md) |
| <a id="gpu-flow"></a>16 | [The flow loop on a GPU](gallery/benchmarks.md#gpu-flow) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="adjoint-ready"></a>17 | [Adjoint-ready kernels: derivatives and checkpointing](gallery/runs.md#adjoint-ready) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="run-contract"></a>18 | [A run that a program can drive](gallery/runs.md#run-contract) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="health"></a>19 | [Balances and the divergence report](gallery/runs.md#health) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="time-control"></a>20 | [Time step from the error, output at exact times, potential-flow start](gallery/flow.md#time-control) | [Incompressible flow](gallery/flow.md) |
| <a id="boundary-conditions"></a>21 | [Boundary conditions: slip walls, wedges, tables, backflow, convective outlets](gallery/boundary-conditions.md#boundary-conditions) | [Boundary conditions](gallery/boundary-conditions.md) |
| <a id="derived-fields"></a>22 | [Derived fields: vorticity, Q, λ₂, wall shear stress and y⁺](gallery/post-processing.md#derived-fields) | [Post-processing](gallery/post-processing.md) |
| <a id="expressions-materials"></a>23 | [Expressions and materials: variable viscosity, blowing and suction, water from the database](gallery/properties.md#expressions-materials) | [Expressions and materials](gallery/properties.md) |
| <a id="python-study"></a>24 | [A parametric study from Python: Couette flow with a viscosity gradient](gallery/python.md#python-study) | [Python](gallery/python.md) |
| <a id="gci"></a>25 | [Grid convergence index: Couette flow and the cylinder at Re = 20](gallery/verification.md#gci) | [Verification](gallery/verification.md) |
| <a id="skewed-tets"></a>26 | [Flow on raw Gmsh tetrahedra: the cell-quality remediation](gallery/meshes.md#skewed-tets) | [Meshes](gallery/meshes.md) |
| <a id="log"></a>27 | [A log that can be circulated](gallery/runs.md#log) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="log-columns"></a>28 | [A table with the columns you choose](gallery/runs.md#log-columns) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="schedule"></a>29 | [Settings that change during the run](gallery/runs.md#schedule) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="passive-scalars"></a>63 | [A heated channel and a bounded front](gallery/scalars.md#passive-scalars) | [Passive scalars and the wall distance](gallery/scalars.md) |
| <a id="periodic"></a>67 | [Periodic modules: a channel and a short heated pipe](gallery/boundary-conditions.md#periodic) | [Boundary conditions](gallery/boundary-conditions.md) |
| <a id="sst"></a>68 | [k-ω SST on the TMR flat plate and in a channel](gallery/turbulence.md#sst) | [Turbulence models](gallery/turbulence.md) |
| <a id="k-epsilon"></a>71 | [k-ε family with wall functions: flat plate, channel, Moody chart](gallery/turbulence.md#k-epsilon) | [Turbulence models](gallery/turbulence.md) |
| <a id="zeta-f"></a>73 | [k-ε-ζ-f to the wall: channel and flat plate](gallery/turbulence.md#zeta-f) | [Turbulence models](gallery/turbulence.md) |
| <a id="zeta-f0"></a>74 | [k-ε-ζ-f₀ at any y⁺: channel, flat plate, backward-facing step](gallery/turbulence.md#zeta-f0) | [Turbulence models](gallery/turbulence.md) |
| <a id="coupled"></a>78 | [Coupled algorithm and pseudo-time steps: the step case in 65 iterations](gallery/flow.md#coupled) | [Incompressible flow](gallery/flow.md) |
| <a id="momentum-multigrid"></a>80 | [A multigrid for the momentum sweep of the coupled algorithm](gallery/flow.md#momentum-multigrid) | [Incompressible flow](gallery/flow.md) |
| <a id="turbulence-multigrid"></a>81 | [A multigrid for the turbulence equations: the step settles in 40 and 65 iterations](gallery/flow.md#turbulence-multigrid) | [Incompressible flow](gallery/flow.md) |
| <a id="pressure-hierarchy"></a>83 | [The pressure hierarchy follows its matrix: the fine step 6 times faster than SIMPLEC](gallery/flow.md#pressure-hierarchy) | [Incompressible flow](gallery/flow.md) |
| <a id="thermal-wall-function"></a>85 | [Heat transfer in turbulent flow: the heated pipe and the heated flat plate](gallery/flow.md#thermal-wall-function) | [Incompressible flow](gallery/flow.md) |
| <a id="heated-channel-dns"></a>86 | [The heated channel against DNS: Nu at Re_τ = 395](gallery/flow.md#heated-channel-dns) | [Incompressible flow](gallery/flow.md) |
| <a id="channel-dns-reynolds"></a>87 | [The heated channel at every DNS point: Re_τ 180 to 1020, Pr 0.71 and 0.025](gallery/flow.md#channel-dns-reynolds) | [Incompressible flow](gallery/flow.md) |
| <a id="elliptic-blending"></a>88 | [Elliptic-blending k-ε: channel at three Re_τ, flat plate, backward-facing step](gallery/turbulence.md#elliptic-blending) | [Turbulence models](gallery/turbulence.md) |
| <a id="step-validation"></a>89 | [Backward-facing step against the experiment: six models, three meshes](gallery/turbulence.md#step-validation) | [Turbulence models](gallery/turbulence.md) |
| <a id="impinging-jet"></a>90 | [Impinging jet at H/D = 2: a pipe profile as the inlet, Nusselt number, the stagnation-point anomaly](gallery/turbulence.md#impinging-jet) | [Turbulence models](gallery/turbulence.md) |
| <a id="mrf"></a>94 | [Rotating machinery, steady: the moving reference frame on Taylor–Couette flow](gallery/flow.md#mrf) | [Incompressible flow](gallery/flow.md) |
| <a id="sliding-mesh"></a>95 | [Rotating machinery, transient: the sliding mesh on Taylor–Couette flow](gallery/flow.md#sliding-mesh) | [Incompressible flow](gallery/flow.md) |
| <a id="sliding-mesh-imprint"></a>96 | [The sliding mesh with a pitch ratio that is not one: the interface imprinted in every step](gallery/flow.md#sliding-mesh-imprint) | [Incompressible flow](gallery/flow.md) |
| <a id="stirred-vessel"></a>98 | [A stirred vessel: blades and baffles with the moving reference frame and the sliding mesh](gallery/flow.md#stirred-vessel) | [Incompressible flow](gallery/flow.md) |
| <a id="rotor-fields"></a>99 | [The flow a blade sees: relative and frame velocity, flow angles and rothalpy](gallery/flow.md#rotor-fields) | [Incompressible flow](gallery/flow.md) |
| <a id="turbulent-rotor"></a>100 | [A turbulent rotor: the stirred vessel with water, in the frame and on the sliding mesh](gallery/flow.md#turbulent-rotor) | [Incompressible flow](gallery/flow.md) |
| <a id="torque-power"></a>101 | [Torque, shaft power and the performance of a machine: the rotor of the stirred vessel](gallery/flow.md#torque-power) | [Incompressible flow](gallery/flow.md) |
| <a id="several-rotors"></a>102 | [Several rotors at their own speeds, and the transient frozen rotor](gallery/flow.md#several-rotors) | [Incompressible flow](gallery/flow.md) |
| <a id="revolved-interfaces"></a>103 | [Interfaces of any rotationally symmetric shape: a disc impeller in a pot, a turning duct section between cones](gallery/flow.md#revolved-interfaces) | [Incompressible flow](gallery/flow.md) |
| <a id="turbulence-derived-fields"></a>108 | [Derived fields of the turbulence models: Reynolds stress, scales, wall values](gallery/post-processing.md#turbulence-derived-fields) | [Post-processing](gallery/post-processing.md) |
| <a id="transient-statistics"></a>110 | [Statistics of a transient run: the mean and the fluctuations of a vortex street](gallery/post-processing.md#transient-statistics) | [Post-processing](gallery/post-processing.md) |
| <a id="curvature-correction"></a>113 | [Curvature and rotation correction of SST: channel in spanwise rotation, backward-facing step](gallery/turbulence.md#curvature-correction) | [Turbulence models](gallery/turbulence.md) |
| <a id="qcr"></a>115 | [Quadratic constitutive relation of SST: secondary flow in a square duct](gallery/turbulence.md#qcr) | [Turbulence models](gallery/turbulence.md) |
| <a id="su2-airfoil"></a>127 | [A PyAero airfoil mesh from an SU2 file](gallery/meshes.md#su2-airfoil) | [Meshes](gallery/meshes.md) |
| <a id="foam-cgns-polyhedra"></a>129 | [A polyhedral mesh from OpenFOAM and CGNS](gallery/meshes.md#foam-cgns-polyhedra) | [Meshes](gallery/meshes.md) |
| <a id="five-formats"></a>134 | [One polyhedral mesh through five formats](gallery/meshes.md#five-formats) | [Meshes](gallery/meshes.md) |
| <a id="su2-zones"></a>138 | [Taylor–Couette sliding case from a two-zone SU2 file](gallery/meshes.md#su2-zones) | [Meshes](gallery/meshes.md) |
| <a id="outlet-backflow"></a>140 | [Turbulence of the backflow at a pressure outlet: an outlet inside the recirculation](gallery/turbulence.md#outlet-backflow) | [Turbulence models](gallery/turbulence.md) |
| <a id="k-sink"></a>141 | [The sink of k near walls of the ζ-f models: grid convergence at the wall](gallery/turbulence.md#k-sink) | [Turbulence models](gallery/turbulence.md) |
| <a id="energy-fluid"></a>154 | [A heated cavity, conduction with k(T) and a Couette flow heated by its friction](gallery/energy.md#energy-fluid) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="cht-solids"></a>156 | [A heated wall cooled by a channel flow, and a composite wall](gallery/energy.md#cht-solids) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="cht-turbulent"></a>158 | [A finned heat sink in a turbulent air channel, and a turbulent channel over a conducting wall](gallery/energy.md#cht-turbulent) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="cht-transient"></a>159 | [A heated wall switched on, and two bodies brought into contact](gallery/energy.md#cht-transient) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="cht-contact"></a>160 | [A chip on a circuit board with a thermal pad, and an orthotropic patch test](gallery/energy.md#cht-contact) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="budgets"></a>166 | [Iteration budget, diagnosis and study budgets](gallery/runs.md#budgets) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="limitations"></a>170 | [Verification grades and the limitations of a run: the raw Gmsh pipe](gallery/verification.md#limitations) | [Verification](gallery/verification.md) |
| <a id="tool-registry"></a>171 | [Every function as a tool: the catalogue an agent reads](gallery/runs.md#tool-registry) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="journal"></a>172 | [A session that can be replayed: the journal of tool calls](gallery/runs.md#journal) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="mcp"></a>175 | [An assistant at the controls: the MCP server](gallery/runs.md#mcp) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="control-port"></a>177 | [An assistant steers a running case: the control port](gallery/runs.md#control-port) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="cht-acceleration"></a>180 | [A heated wall brought to its steady and periodic state with thermal acceleration](gallery/energy.md#cht-acceleration) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="heat-sink-study"></a>181 | [An assistant runs a study: the fin pitch of a heat sink](gallery/runs.md#heat-sink-study) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="mms-turbulence"></a>184 | [Manufactured solutions of k-ε-ζ-f₀, the curvature correction and the QCR: orders and two findings](gallery/turbulence.md#mms-turbulence) | [Turbulence models](gallery/turbulence.md) |
| <a id="buoyancy"></a>186 | [A warm strip in a closed air enclosure, and a stratified box that stays at rest](gallery/energy.md#buoyancy) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="operator-check"></a>189 | [Which cells can the curvature correction and the QCR trust? The operator check](gallery/meshes.md#operator-check) | [Meshes](gallery/meshes.md) |
| <a id="cht-cycle"></a>190 | [A pulsating channel over a heated wall, coupled by the cycle-averaged loop](gallery/energy.md#cht-cycle) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="pipe-turbulent"></a>193 | [Turbulent pipe flow at Re_b 5300: friction against the DNS, three meshes with GCI](gallery/turbulence.md#pipe-turbulent) | [Turbulence models](gallery/turbulence.md) |
| <a id="qcr-consistency"></a>194 | [The QCR stress on tetrahedra and perturbed meshes: a consistent divergence](gallery/turbulence.md#qcr-consistency) | [Turbulence models](gallery/turbulence.md) |
| <a id="variable-density"></a>195 | [Air between walls at 960 K and 240 K, a heated duct and two closed boxes](gallery/energy.md#variable-density) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="tjunction-mixing"></a>196 | [T-junction mixing on polyhedra: three meshes with grid convergence](gallery/flow.md#tjunction-mixing) | [Incompressible flow](gallery/flow.md) |
| <a id="curvature-consistency"></a>197 | [The curvature correction on tetrahedra and perturbed meshes: a consistent DS/Dt](gallery/turbulence.md#curvature-consistency) | [Turbulence models](gallery/turbulence.md) |
| <a id="diffuser"></a>199 | [Asymmetric plane diffuser: separation on one wall, rounded corners and three meshes with GCI](gallery/turbulence.md#diffuser) | [Turbulence models](gallery/turbulence.md) |
| <a id="canonical-ranks"></a>200 | [Three ranks, the bits of one: the canonical local mesh](gallery/meshes.md#canonical-ranks) | [Meshes](gallery/meshes.md) |
| <a id="cht-cycle-skin"></a>202 | [A thin-skin wall under a pulsating channel: the skin swing, fully coupled cycles at the end and the CHT restart](gallery/energy.md#cht-cycle-skin) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="ubend"></a>204 | [U-bend of Rc/H = 1: separation behind a 180° turn, three meshes with GCI, sharp edges](gallery/turbulence.md#ubend) | [Turbulence models](gallery/turbulence.md) |
| <a id="two-fluids"></a>206 | [Water and oil in counterflow across a steel plate: two fluids in one conjugate case](gallery/energy.md#two-fluids) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="cht-frozen-flow"></a>208 | [A heated wall warmed up with the flow held, and a pulsating channel warmed up by the cycle loop](gallery/energy.md#cht-frozen-flow) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="mlp-limiter"></a>211 | [A step that stays a step: the MLP vertex limiter](gallery/scalars.md#mlp-limiter) | [Passive scalars and the wall distance](gallery/scalars.md) |
| <a id="exact-reductions"></a>219 | [Sums that do not care how many ranks there are: exact reductions](gallery/meshes.md#exact-reductions) | [Meshes](gallery/meshes.md) |
| <a id="absolute-pressure"></a>220 | [Absolute pressures: two fluids at 1 bar and 1.5 bar](gallery/boundary-conditions.md#absolute-pressure) | [Boundary conditions](gallery/boundary-conditions.md) |
| <a id="start-values"></a>221 | [Start values per region and per fluid part: every domain of an exchanger starts on its own](gallery/energy.md#start-values) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="curved-blades"></a>225 | [Three stirrers, one with seven curved blades: circular-arc blades of constant thickness from Gmsh](gallery/flow.md#curved-blades) | [Incompressible flow](gallery/flow.md) |
| <a id="scalar-ranks"></a>230 | [Five ranks, one solution: the scalar solver on ranks](gallery/meshes.md#scalar-ranks) | [Meshes](gallery/meshes.md) |
| <a id="multigrid-ranks"></a>231 | [Five ranks, one hierarchy: multigrid on ranks](gallery/meshes.md#multigrid-ranks) | [Meshes](gallery/meshes.md) |
| <a id="flow-ranks"></a>234 | [Five ranks, one flow: SIMPLEC on ranks](gallery/meshes.md#flow-ranks) | [Meshes](gallery/meshes.md) |
| <a id="ledger"></a>238 | [The conservation ledger as data: a heated cavity's mass, kinetic and thermal accounts](gallery/energy.md#ledger) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="spray-duct"></a>242 | [Water droplets sprayed into an air duct](gallery/sprays.md#spray-duct) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="flow-models-ranks"></a>244 | [Five ranks, one turbulent heated flow: models on ranks](gallery/meshes.md#flow-models-ranks) | [Meshes](gallery/meshes.md) |
| <a id="furnace"></a>259 | [A box furnace with cooled tubes, and the cases with exact solutions](gallery/radiation.md#furnace) | [Thermal radiation](gallery/radiation.md) |
| <a id="restart-ranks"></a>262 | [Written on five ranks, read on any: restart files on ranks](gallery/meshes.md#restart-ranks) | [Meshes](gallery/meshes.md) |
| <a id="spray-datums"></a>265 | [Where the liquid goes: datums and droplet statistics](gallery/sprays.md#spray-datums) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="penalised-cylinder"></a>270 | [A cylinder put into a box mesh by Brinkman penalisation](gallery/immersed.md#penalised-cylinder) | [Immersed bodies](gallery/immersed.md) |
| <a id="adjoint-a0"></a>271 | [Adjoint stage A0: one steady residual for SIMPLEC and the coupled solver](gallery/verification.md#adjoint-a0) | [Verification](gallery/verification.md) |
| <a id="natural-convection"></a>272 | [Natural convection benchmarks: a heated square cavity at Ra 10³ to 10⁶, a vertical plate and mixed convection with flow reversal](gallery/energy.md#natural-convection) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="porous-flow"></a>273 | [A ceramic honeycomb in an air channel, and a porous block against the exact pressure drop](gallery/porous.md#porous-flow) | [Porous regions](gallery/porous.md) |
| <a id="porous-two-temperatures"></a>275 | [Charging a honeycomb heat store, and Schumann's bed against the exact solution](gallery/porous.md#porous-two-temperatures) | [Porous regions](gallery/porous.md) |
| <a id="steam-if97"></a>277 | [Water and steam of IAPWS-IF97: the pressure-enthalpy chart, steam heated in a duct and superheated between hot plates](gallery/properties.md#steam-if97) | [Expressions and materials](gallery/properties.md) |
| <a id="species-transport"></a>278 | [A methane jet in a coflow of air, and binary diffusion against the exact solution](gallery/species.md#species-transport) | [Species and reacting flows](gallery/species.md) |
| <a id="run-ranks"></a>279 | [Solved on five ranks, written by one: a run on ranks](gallery/meshes.md#run-ranks) | [Meshes](gallery/meshes.md) |
| <a id="spray-two-way"></a>280 | [A water spray that drives the air](gallery/sprays.md#spray-two-way) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="furnace-paths"></a>281 | [Paths of energy bundles in the box furnace, and the net flux into every wall](gallery/radiation.md#furnace-paths) | [Thermal radiation](gallery/radiation.md) |
| <a id="spray-cooling"></a>283 | [Water droplets cool a hot air stream](gallery/sprays.md#spray-cooling) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-dispersion"></a>285 | [Droplets spread by the turbulence of a duct](gallery/sprays.md#spray-dispersion) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="gas-chemistry"></a>289 | [Methane ignites in a constant-pressure reactor and ends at its chemical equilibrium](gallery/species.md#gas-chemistry) | [Species and reacting flows](gallery/species.md) |
| <a id="run-ranks-physics"></a>290 | [Five ranks, one turbulent heated transient: the physics of a run on ranks](gallery/meshes.md#run-ranks-physics) | [Meshes](gallery/meshes.md) |
| <a id="topology-bend"></a>291 | [Topology search of a pipe bend, and how accurate the penalised wall is](gallery/immersed.md#topology-bend) | [Immersed bodies](gallery/immersed.md) |
| <a id="spray-steady"></a>292 | [The spray-cooled duct as a steady state](gallery/sprays.md#spray-steady) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="reed-beam"></a>295 | [A reed valve as a beam: modes, and the clamp spring against the frequency equation](gallery/structure.md#reed-beam) | [Structures](gallery/structure.md) |
| <a id="deforming-mesh"></a>296 | [A piston compresses a closed gas volume on a deforming mesh](gallery/moving-solids.md#deforming-mesh) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="reed-plate"></a>297 | [A reed petal as a shell: bending and twist on clamp springs](gallery/structure.md#reed-plate) | [Structures](gallery/structure.md) |
| <a id="reacting-flow-cells"></a>298 | [A laminar methane–air flame burns at the measured speed with GRI-Mech 3.0](gallery/species.md#reacting-flow-cells) | [Species and reacting flows](gallery/species.md) |
| <a id="reed-dynamics"></a>299 | [A reed struck by a pressure pulse, and a hot reed](gallery/structure.md#reed-dynamics) | [Structures](gallery/structure.md) |
| <a id="reed-stop"></a>300 | [A curved reed stop as a solid, read from Gmsh](gallery/structure.md#reed-stop) | [Structures](gallery/structure.md) |
| <a id="run-ranks-mrf"></a>301 | [A stirred vessel on five ranks: rotating zones of MRF on ranks](gallery/meshes.md#run-ranks-mrf) | [Meshes](gallery/meshes.md) |
| <a id="reed-valve-contact"></a>302 | [A reed valve between its seat and its stop](gallery/structure.md#reed-valve-contact) | [Structures](gallery/structure.md) |
| <a id="run-ranks-species"></a>303 | [Four ranks, one vortex street with methane: species and statistics on ranks](gallery/meshes.md#run-ranks-species) | [Meshes](gallery/meshes.md) |
| <a id="run-ranks-sliding"></a>304 | [A sliding rotor on five ranks: conformal stepping on ranks](gallery/meshes.md#run-ranks-sliding) | [Meshes](gallery/meshes.md) |
| <a id="run-ranks-imprint"></a>305 | [A five-blade mixer on five ranks: the sliding mesh by imprinting on ranks](gallery/meshes.md#run-ranks-imprint) | [Meshes](gallery/meshes.md) |
| <a id="spray-evaporation"></a>306 | [Water droplets evaporating in hot air](gallery/sprays.md#spray-evaporation) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-saturation"></a>306b | [More water than the air can take, steady](gallery/sprays.md#spray-saturation) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="deforming-mesh-ranks"></a>307 | [A breathing channel on three ranks, continued from a restart file](gallery/moving-solids.md#deforming-mesh-ranks) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="heat-sink-hot"></a>308 | [A heat sink warmed by its chip: the flow case's temperatures as the load](gallery/structure.md#heat-sink-hot) | [Structures](gallery/structure.md) |
| <a id="dirty-stl-winding"></a>310 | [A dirty STL body: surface check, winding number and signed distance](gallery/immersed.md#dirty-stl-winding) | [Immersed bodies](gallery/immersed.md) |
| <a id="water-steam-circuits"></a>312 | [Flow boiling in an evaporator tube, and the natural circulation of a drum boiler](gallery/circuits.md#water-steam-circuits) | [Water and steam circuits](gallery/circuits.md) |
| <a id="cut-cylinder"></a>313 | [A cylinder cut out of a box mesh: sharp walls on cut cells](gallery/immersed.md#cut-cylinder) | [Immersed bodies](gallery/immersed.md) |
| <a id="spray-a-surface"></a>314 | [A fuel droplet's surface at diesel pressure](gallery/sprays.md#spray-a-surface) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="sdf-benchmark-cut"></a>315 | [Signed distance by three methods, and a sphere cut exactly out of a mesh](gallery/immersed.md#sdf-benchmark-cut) | [Immersed bodies](gallery/immersed.md) |
| <a id="spray-cooler-chat"></a>316 | [An assistant sizes a spray cooler from one question](gallery/runs.md#spray-cooler-chat) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="vof-dam-break"></a>317 | [A water column collapses in air, against Martin & Moyce](gallery/multiphase.md#vof-dam-break) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="spray-breakup"></a>318 | [A fuel spray breaks up in dense nitrogen](gallery/sprays.md#spray-breakup) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-ecn"></a>319 | [Liquid length and vapour penetration as the ECN defines them](gallery/sprays.md#spray-ecn) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-a-mixing-line"></a>320 | [Where the last liquid evaporates: the Spray A mixing line](gallery/sprays.md#spray-a-mixing-line) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-liquid-library"></a>321 | [Fuel droplets with real liquid properties and the 1/3-rule film](gallery/sprays.md#spray-liquid-library) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="stl-cut"></a>322 | [STL bodies cut out of a mesh: sharp edges, face points and the Stokes sphere array](gallery/immersed.md#stl-cut) | [Immersed bodies](gallery/immersed.md) |
| <a id="spray-g"></a>323 | [ECN Spray G: a gasoline injector against the measurements](gallery/sprays.md#spray-g) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-a-film"></a>324 | [The gas film of a fuel droplet at diesel pressure](gallery/sprays.md#spray-a-film) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-brno"></a>325 | [A measured water spray, continued from its first plane](gallery/sprays.md#spray-brno) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-a-distortion"></a>326 | [Flattened drops in ECN Spray A: the Corrected Distortion model](gallery/sprays.md#spray-a-distortion) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-turbulence"></a>333 | [The drops take turbulence energy from the gas](gallery/sprays.md#spray-turbulence) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-collisions"></a>335 | [Colliding drops in ECN Spray G](gallery/sprays.md#spray-collisions) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-g-grid"></a>338 | [Grid orientation in ECN Spray G](gallery/sprays.md#spray-g-grid) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-device"></a>341 | [A five-hole nozzle described by its device](gallery/sprays.md#spray-device) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-device-surface"></a>343 | [Spray G under its injector tip](gallery/sprays.md#spray-device-surface) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="spray-child-size"></a>344 | [KH-ACT children of the right size in ECN Spray G](gallery/sprays.md#spray-child-size) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="wall-heat"></a>346 | [Wall heat flux, heat transfer coefficient and Nusselt number on a laminar flat plate](gallery/energy.md#wall-heat) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="turbulent-flames"></a>351 | [A piloted turbulent jet flame with the eddy dissipation concept and model](gallery/species.md#turbulent-flames) | [Species and reacting flows](gallery/species.md) |
| <a id="circuit-walls"></a>356 | [A convective evaporator pass on a drum loop: the circuit behind the 3D walls](gallery/circuits.md#circuit-walls) | [Water and steam circuits](gallery/circuits.md) |
| <a id="cut-plate"></a>357 | [A turbulent plate tilted against the mesh: wall functions on cut cells](gallery/immersed.md#cut-plate) | [Immersed bodies](gallery/immersed.md) |
| <a id="vof-phase-change"></a>358 | [Water evaporates and a vapour film boils, against exact solutions and Berenson](gallery/multiphase.md#vof-phase-change) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="cut-cht"></a>359 | [A heated pin cut out of a box mesh: conjugate heat transfer through cut cells](gallery/immersed.md#cut-cht) | [Immersed bodies](gallery/immersed.md) |
| <a id="cut-patches"></a>360 | [A cylinder that blows through a slot, and Taylor–Couette flow cut out of a box: conditions on cut bodies](gallery/immersed.md#cut-patches) | [Immersed bodies](gallery/immersed.md) |
| <a id="refine"></a>361 | [A cylinder on a box mesh refined near it: hanging-node faces](gallery/immersed.md#refine) | [Immersed bodies](gallery/immersed.md) |
| <a id="spray-collision-post"></a>363 | [Bouncing drops in ECN Spray G (Post collision outcomes)](gallery/sprays.md#spray-collision-post) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="two-fluid-pipe"></a>368 | [Bubbly up-flow in a pipe with the two-fluid model, against Wang et al. (1987)](gallery/multiphase.md#two-fluid-pipe) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="spray-collision-cells"></a>369 | [Collision cells of their own in ECN Spray G](gallery/sprays.md#spray-collision-cells) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="wall-boiling"></a>373 | [Subcooled boiling in a heated tube, against Bartolomei et al. (1982)](gallery/multiphase.md#wall-boiling) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="n-phase-two-fluid"></a>375 | [Several dispersed phases in the two-fluid model: gas, oil, two bubble sizes, air and steam](gallery/multiphase.md#n-phase-two-fluid) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="two-fluid-numerics-base"></a>375a | [Numerics base of the two-fluid model: fractions that keep the sum 1, virtual mass, restart](gallery/multiphase.md#two-fluid-numerics-base) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="two-fluid-blending"></a>375b | [Blending of the continuous phase: packed steam carries water drops, oil and water separate](gallery/multiphase.md#two-fluid-blending) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="two-fluid-phase-turbulence"></a>375c | [Turbulence of the phases: the bubbles stir the water, the air has its own k, against Wang et al.](gallery/multiphase.md#two-fluid-phase-turbulence) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="periodic-cht"></a>379 | [Two concentric pipes with an air gap, one periodic module: three fluids and three solids](gallery/energy.md#periodic-cht) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="radiation-gaps"></a>380 | [Radiation across the air gap of two concentric pipes, transparent and participating](gallery/radiation.md#radiation-gaps) | [Thermal radiation](gallery/radiation.md) |
| <a id="line-by-line"></a>383 | [Line by line: the spectrum of a hot gas, a non-isothermal slab and a box with a hot zone](gallery/radiation.md#line-by-line) | [Thermal radiation](gallery/radiation.md) |
| <a id="radiation-honeycomb"></a>384 | [A honeycomb store channel charged with hot air, radiation between its walls at a controlled cost](gallery/radiation.md#radiation-honeycomb) | [Thermal radiation](gallery/radiation.md) |
| <a id="radiation-wsgg"></a>384a | [A flue-gas pass of a boiler: the gas radiates by the weighted sum of grey gases](gallery/radiation.md#radiation-wsgg) | [Thermal radiation](gallery/radiation.md) |
| <a id="fsck-wsgg"></a>385 | [k-distributions, the FSCK slab and our own WSGG fit from the line-by-line spectra](gallery/radiation.md#fsck-wsgg) | [Thermal radiation](gallery/radiation.md) |
| <a id="slw-albdf"></a>386 | [SLW and the ALBDF tables from the line-by-line spectra](gallery/radiation.md#slw-albdf) | [Thermal radiation](gallery/radiation.md) |
| <a id="kdist-tables"></a>387 | [FSCK and SLW look-up tables from the line-by-line spectra](gallery/radiation.md#kdist-tables) | [Thermal radiation](gallery/radiation.md) |
| <a id="kdist-flow"></a>387a | [A flue-gas duct whose gas radiates by FSCK and SLW look-up tables](gallery/radiation.md#kdist-flow) | [Thermal radiation](gallery/radiation.md) |
| <a id="first-law"></a>387c | [The first law of a conjugate case: energy in, out, sources, work and storage, per region and over the run](gallery/energy.md#first-law) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="reaction-heat"></a>387d | [The heat the reactions release, on a row of its own: a piloted jet flame](gallery/energy.md#reaction-heat) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="mixture-enthalpy"></a>387e | [The energy equation of a mixture in its sensible enthalpy: the jet flame closes its balance and burns hotter](gallery/energy.md#mixture-enthalpy) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="kdist-hitemp"></a>387f | [The flue-gas duct with real spectra: FSCK and SLW tables built from HITEMP](gallery/radiation.md#kdist-hitemp) | [Thermal radiation](gallery/radiation.md) |
| <a id="solver-as-teacher"></a>388a | [The solver as teacher: a flow session held in memory](gallery/python.md#solver-as-teacher) | [Python](gallery/python.md) |
| <a id="correction-fields"></a>388b | [Model-correction fields: β on the production of k in the diffuser](gallery/turbulence.md#correction-fields) | [Turbulence models](gallery/turbulence.md) |
| <a id="dataset-export"></a>388c | [A study as a learning dataset: fields, face graph and manifest](gallery/python.md#dataset-export) | [Python](gallery/python.md) |
| <a id="field-inversion"></a>388d | [Field inversion without an adjoint: β of SST on the backward-facing step from measurements](gallery/turbulence.md#field-inversion) | [Turbulence models](gallery/turbulence.md) |
| <a id="spray-condensation"></a>390a | [Humid air dried by a cold water spray](gallery/sprays.md#spray-condensation) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="fog-mixing"></a>390d | [Fog where warm humid gas mixes with cold air](gallery/fog.md#fog-mixing) | [Fog in the gas](gallery/fog.md) |
| <a id="topology-filters"></a>392a | [Topology filters, and a bend around an obstacle (step 30, T1a)](gallery/immersed.md#topology-filters) | [Immersed bodies](gallery/immersed.md) |
| <a id="topology-mma"></a>392b | [Topology search with MMA (step 30, T1b)](gallery/immersed.md#topology-mma) | [Immersed bodies](gallery/immersed.md) |
| <a id="topology-extrusion"></a>392c | [Topology search of an extruded part (step 30, T1c)](gallery/immersed.md#topology-extrusion) | [Immersed bodies](gallery/immersed.md) |
| <a id="porous-moisture"></a>392d | [Sugar drying: a conditioning silo and a batch of wet sugar](gallery/porous.md#porous-moisture) | [Porous regions](gallery/porous.md) |
| <a id="bench-suite"></a>393b | [The benchmark suite and its results table](gallery/benchmarks.md#bench-suite) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="kdist-multigroup"></a>393c | [Multi-group FSCK: a hot core radiating through cold layers, within 1 to 2 % of line by line](gallery/radiation.md#kdist-multigroup) | [Thermal radiation](gallery/radiation.md) |
| <a id="heat-pipe"></a>396 | [A flat heat pipe: wall, wick and vapour with evaporation and condensation at the wick surface](gallery/energy.md#heat-pipe) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="laptop-heat-pipe"></a>396b | [A flattened laptop heat pipe in 3D: two-layer wick, a CPU, a GPU and a fin stack](gallery/energy.md#laptop-heat-pipe) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="sugar-flash-dryer"></a>396c | [Wet sugar crystals in a flash dryer](gallery/sprays.md#sugar-flash-dryer) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="sugar-spray-dryer"></a>396d | [Sugar solution in a spray dryer](gallery/sprays.md#sugar-spray-dryer) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="heat-pipe-report"></a>396f | [The heat pipe report: thermal resistance, equivalent conductivity, wall uniformity and the heat transport limits](gallery/energy.md#heat-pipe-report) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="heat-pipe-tilt"></a>396g | [A heat pipe against gravity: the tilted laptop pipe, the hydrostatic head in the wick and the capillary limit over the tilt](gallery/energy.md#heat-pipe-tilt) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="heat-pipe-dryout"></a>396h | [A heat pipe that dries out: the tilted pipe with coarse pores, a drained wick and a hot CPU](gallery/energy.md#heat-pipe-dryout) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="heat-pipe-boiling"></a>396i | [The boiling limit of a heat pipe: the wall superheat under the chips against the superheat at which bubbles grow](gallery/energy.md#heat-pipe-boiling) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-compressible"></a>397c | [Sound waves in a gas: a tone burst from a membrane in a closed box, and a pulse on the exact solution](gallery/energy.md#all-speed-compressible) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-coupled"></a>397d | [A gas creeping through a gap from 2 bar to 1 bar: the all-speed form with the coupled algorithm](gallery/energy.md#all-speed-coupled) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-total-energy"></a>397e | [Compression heats a gas: sound at its true speed, a tube pumped up and the work of a lid (the total energy)](gallery/energy.md#all-speed-total-energy) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-boundaries"></a>397g | [A nozzle with a normal shock: total conditions at the inlet, a supersonic outlet, and open ends that let sound out](gallery/energy.md#all-speed-boundaries) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-shock-flux"></a>397h | [Shocks without ringing: the hybrid flux in a nozzle and in four shock tubes](gallery/energy.md#all-speed-shock-flux) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-supersonic-inflow"></a>397i | [A wedge and an expansion corner at Mach 2: the supersonic inflow against the oblique shock and the Prandtl–Meyer fan](gallery/energy.md#all-speed-supersonic-inflow) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-moving-mesh"></a>397j | [Pistons in a gas: a shock, an expansion wave and a closed cylinder on a moving mesh, with the work of the piston in the first law](gallery/energy.md#all-speed-moving-mesh) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-vessel"></a>397k | [A vessel empties through a choked nozzle: the pressure on its exact law, a shock that walks to the throat, and runs that continue bit for bit from a restart file](gallery/energy.md#all-speed-vessel) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-ranks"></a>397l | [A wedge at Mach 2 on three ranks: the all-speed form on several ranks, every output file byte for byte that of one rank](gallery/energy.md#all-speed-ranks) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-real-gas"></a>397m | [Carbon dioxide at 100 bar as a real gas: the equations of Peng–Robinson and Soave–Redlich–Kwong in a shock tube and a nozzle](gallery/energy.md#all-speed-real-gas) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-own-pressure-solves"></a>397n | [Pressure solves the solver sets itself: a plane nozzle at Mach 2 that converges from every start, and the all-speed form on the GPU](gallery/energy.md#all-speed-own-pressure-solves) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="monitors"></a>402 | [Monitors a viewer can read: torque, flows and heat as tables that grow](gallery/runs.md#monitors) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="all-speed-species"></a>403a | [Hydrogen and air in the all-speed form: a shock rolls up a cylinder of hydrogen, a hydrogen-driven shock tube, and a closed vessel that burns to its exact equilibrium](gallery/energy.md#all-speed-species) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-turbulence"></a>403b | [A transonic diffuser with k-ω SST: a weak and a strong shock, and the layer that separates behind the strong one](gallery/energy.md#all-speed-turbulence) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="all-speed-jet-start"></a>403d | [An under-expanded jet started from still air in a steady run: a pseudo-time step per cell, and limits that keep the pressure and the temperature positive](gallery/energy.md#all-speed-jet-start) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="low-mach-contact"></a>403g | [Hydrogen pushes hot air along a tube in the low-Mach form: the contact keeps its temperatures and its speed](gallery/energy.md#low-mach-contact) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="start-from-coarse"></a>403h | [A fine mesh started from a run on a coarser one: the conservative hand-over of the fields, and a strong jet on 171 400 and 381 500 cells](gallery/energy.md#start-from-coarse) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="fuel-surrogate"></a>406d | [A solid fuel as a gas: the surrogate of a generic refuse-derived fuel and the gas at the bed surface](gallery/species.md#fuel-surrogate) | [Species and reacting flows](gallery/species.md) |
| <a id="fuel-gas-mechanisms"></a>406e | [Global mechanisms for the gas of a solid fuel against GRI-Mech 3.0](gallery/species.md#fuel-gas-mechanisms) | [Species and reacting flows](gallery/species.md) |
| <a id="furnace-reacting"></a>406g | [A staged furnace burns the gas of a solid fuel](gallery/species.md#furnace-reacting) | [Species and reacting flows](gallery/species.md) |
| <a id="volume-sources"></a>406h | [Volume sources: a duct takes hot gas, a draw-off, a fan and a cooler, and a furnace releases its bed volatiles over the splash zone](gallery/energy.md#volume-sources) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="fuel-particle"></a>406k | [One solid fuel particle dries, releases its volatiles and burns its char](gallery/species.md#fuel-particle) | [Species and reacting flows](gallery/species.md) |
| <a id="bed-reduced"></a>406o | [A reduced fluidized bed holds its preset temperature under a radiating freeboard](gallery/species.md#bed-reduced) | [Species and reacting flows](gallery/species.md) |
| <a id="radiation-single-fluid"></a>406r | [The flue-gas pass without a solid region: the wall a boundary condition that carries the radiation](gallery/radiation.md#radiation-single-fluid) | [Thermal radiation](gallery/radiation.md) |
| <a id="radiation-local-wsgg"></a>406s | [A staged pass: WSGG of the local H₂O and CO₂, flue gas beside air](gallery/radiation.md#radiation-local-wsgg) | [Thermal radiation](gallery/radiation.md) |
| <a id="furnace-radiation"></a>406t | [The reacting furnace radiates to its membrane walls](gallery/species.md#furnace-radiation) | [Species and reacting flows](gallery/species.md) |
| <a id="fuel-gas-refit"></a>406u | [Our own fit of the CO burnout to GRI-Mech 3.0](gallery/species.md#fuel-gas-refit) | [Species and reacting flows](gallery/species.md) |
| <a id="two-fluid-energy"></a>407b | [Heat of every phase: gas that expands as it rises, superheated water that flashes](gallery/multiphase.md#two-fluid-energy) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="two-fluid-cavitation"></a>407c | [Cavitation: bubbles that grow at the Rayleigh–Plesset speed, a slot orifice that chokes](gallery/multiphase.md#two-fluid-cavitation) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="two-fluid-cavitation-venturi"></a>407m | [Cavitation in a venturi: a vapour sheet behind the throat, against X-ray void fractions](gallery/multiphase.md#two-fluid-cavitation-venturi) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="two-fluid-cavitation-cryogen"></a>407n | [Cavitation in liquid nitrogen on Hord's ogive, dense vapour clouds that keep running, the bubbly shock of the venturi](gallery/multiphase.md#two-fluid-cavitation-cryogen) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="porous-storage-3d"></a>407p | [A 3D honeycomb heat store: developing flow per brick, thermocline, housing](gallery/porous.md#porous-storage-3d) | [Porous regions](gallery/porous.md) |
| <a id="fog-nuclei"></a>407x | [Fog on condensation nuclei](gallery/fog.md#fog-nuclei) | [Fog in the gas](gallery/fog.md) |
| <a id="fog-turbulence"></a>407y | [Fog nucleating in the fluctuations of turbulent mixing](gallery/fog.md#fog-turbulence) | [Fog in the gas](gallery/fog.md) |
| <a id="fog-optics"></a>407z | [Fog that absorbs and scatters thermal radiation](gallery/fog.md#fog-optics) | [Fog in the gas](gallery/fog.md) |
| <a id="multigrid-setup-a0"></a>416 | [A faster multigrid setup with the same bits](gallery/benchmarks.md#multigrid-setup-a0) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="relief-valve-body"></a>417 | [A relief plate on a spring law pops off at its preload, strikes the stop and reseats](gallery/moving-solids.md#relief-valve-body) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="multigrid-refresh-a"></a>418 | [Keep the structure, refresh the values: multigrid setup stage A](gallery/benchmarks.md#multigrid-refresh-a) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="relief-valve-flow"></a>419 | [The gas of a box lifts a relief plate off its seat, the mesh follows, the seal closes again](gallery/moving-solids.md#relief-valve-flow) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="relief-valve-deflagration"></a>421 | [Lean hydrogen burns in a container and blows a spring plate off its roof vent](gallery/moving-solids.md#relief-valve-deflagration) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="gpu-multigrid-refresh"></a>423 | [The multigrid refresh on kernel entries: the matrix stays on the GPU](gallery/benchmarks.md#gpu-multigrid-refresh) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="relief-valve-block-mesh"></a>424 | [A relief plate lifts on a block grid of one topology that a variational smoother keeps valid during the run](gallery/moving-solids.md#relief-valve-block-mesh) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="periodic-sector"></a>425 | [A sector with turned periodic sides: Taylor–Couette flow in 45°](gallery/boundary-conditions.md#periodic-sector) | [Boundary conditions](gallery/boundary-conditions.md) |
| <a id="periodic-sector-axis"></a>426 | [A sector that reaches its axis: a turning drum in 45°](gallery/boundary-conditions.md#periodic-sector-axis) | [Boundary conditions](gallery/boundary-conditions.md) |
| <a id="relief-valve-gpu"></a>430 | [The relief valve runs on a GPU: the flow on the device, the body and the mesh motion on the host](gallery/moving-solids.md#relief-valve-gpu) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="gpu-sweep"></a>431 | [Where a GPU run goes through the host: the parity and profile sweep](gallery/benchmarks.md#gpu-sweep) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g1a"></a>434 | [Fewer host copies: gather on the device, one state copy per step](gallery/benchmarks.md#gpu-g1a) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g1b"></a>435 | [The all-speed pressure terms on the device](gallery/benchmarks.md#gpu-g1b) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g1c"></a>438 | [The all-speed density refresh on the device](gallery/benchmarks.md#gpu-g1c) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g1d"></a>440 | [The all-speed total-energy source on the device](gallery/benchmarks.md#gpu-g1d) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g2"></a>442 | [The energy assembly on the device](gallery/benchmarks.md#gpu-g2) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g9"></a>444 | [A porous matrix of its own temperature and turned periodic pairs on the GPU](gallery/benchmarks.md#gpu-g9) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g7"></a>445 | [The chemistry of the cells on the GPU: a pressure and a forcing per cell](gallery/benchmarks.md#gpu-g7) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g3"></a>446 | [Moving meshes on the device: the all-speed terms and no kernel reload](gallery/benchmarks.md#gpu-g3) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g5"></a>447 | [Coupled radiation on the device](gallery/benchmarks.md#gpu-g5) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-multigrid-staged"></a>448 | [The multigrid full setup on the GPU, kept structure](gallery/benchmarks.md#gpu-multigrid-staged) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g6"></a>449 | [The LES add-ons on the device](gallery/benchmarks.md#gpu-g6) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="fog-compressible"></a>450 | [Wet steam and humid air condensing in a supersonic nozzle](gallery/fog.md#fog-compressible) | [Fog in the gas](gallery/fog.md) |
| <a id="gpu-g8"></a>451 | [The copies of a spray run: gas for the parcels, values at spray cells](gallery/benchmarks.md#gpu-g8) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="piston-first-law"></a>453 | [The work of a piston in the first law of a closed gas: internal energy, heat to the walls and the open p–V loop](gallery/moving-solids.md#piston-first-law) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="two-fluid-cavitation-thermal"></a>454 | [Thermal cavitation in liquid hydrogen and nitrogen on Hord's ogive](gallery/multiphase.md#two-fluid-cavitation-thermal) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="gpu-g8-parcels"></a>455 | [The parcels of a spray tracked by a kernel on the flow device](gallery/benchmarks.md#gpu-g8-parcels) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g5-emission"></a>457 | [Bundles emitted on the device](gallery/benchmarks.md#gpu-g5-emission) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g8-dispersion"></a>460 | [Turbulent dispersion of the parcels in the kernel on the flow device](gallery/benchmarks.md#gpu-g8-dispersion) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-g8-evaporation"></a>461 | [Evaporating drops in the parcel kernel on the flow device](gallery/benchmarks.md#gpu-g8-evaporation) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="gpu-heat-pipe-loops"></a>464 | [The host loops of the heat pipe on the device](gallery/benchmarks.md#gpu-heat-pipe-loops) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="vof-rayleigh-taylor"></a>470 | [Plumes across a periodic pair: the Rayleigh-Taylor instability, stopped and continued](gallery/multiphase.md#vof-rayleigh-taylor) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="sph-splashing"></a>471 | [Liquids that splash: a collapsing column, a drum with three bars, water on a block](gallery/particles.md#sph-splashing) | [Particles without a mesh](gallery/particles.md) |
| <a id="vof-ranks"></a>472 | [A water column collapses in the corner of a tank, in 3D on four ranks](gallery/multiphase.md#vof-ranks) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="vof-wave-maker"></a>479 | [A piston drives a solitary wave onto a beach](gallery/multiphase.md#vof-wave-maker) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="les-numerics"></a>479a | [Where the kinetic energy goes in an inviscid vortex](gallery/les.md#les-numerics) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-subgrid"></a>479b | [Four subgrid models on the Taylor–Green vortex at Re 1 600](gallery/les.md#les-subgrid) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-statistics"></a>479c | [A wall-resolved channel LES and its statistics over the homogeneous planes](gallery/les.md#les-statistics) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-hybrid"></a>479d | [Hybrid RANS-LES of a channel at Re_τ 1 000: DDES and IDDES](gallery/les.md#les-hybrid) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-inflow"></a>479e | [Synthetic turbulence at a velocity inlet](gallery/les.md#les-inflow) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-wall-model"></a>479f | [Wall-modelled LES of a channel at Re_τ 1 000](gallery/les.md#les-wall-model) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-time"></a>479g | [Explicit Runge–Kutta steps against Crank–Nicolson](gallery/les.md#les-time) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-tjunction"></a>479h | [Thermal mixing in a T-junction](gallery/les.md#les-tjunction) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-blend"></a>479i | [Kinetic-energy-preserving LES on polyhedra: where the energy came from](gallery/les.md#les-blend) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-thermal-wall"></a>479j | [The wall heat flux of a wall-modelled LES, also at high Pr](gallery/les.md#les-thermal-wall) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-ranks"></a>479k | [LES on ranks, and the subgrid model as a device kernel](gallery/les.md#les-ranks) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-imex"></a>479l | [Runge–Kutta steps past the diffusion limit of a wall-resolved mesh](gallery/les.md#les-imex) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-jet"></a>479m | [A free jet fed by synthetic turbulence](gallery/les.md#les-jet) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-ranks-periodic"></a>479n | [A periodic channel LES on three ranks](gallery/les.md#les-ranks-periodic) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-dynamic"></a>479o | [The subgrid model finds its own coefficient](gallery/les.md#les-dynamic) | [Large-eddy simulation](gallery/les.md) |
| <a id="les-grey-area"></a>479p | [The grey area of DDES behind a backward-facing step](gallery/les.md#les-grey-area) | [Large-eddy simulation](gallery/les.md) |
| <a id="vof-hydraulic-jump"></a>480 | [A hydraulic jump: a fast sheet of water becomes slow and deep](gallery/multiphase.md#vof-hydraulic-jump) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="vof-drop-impact"></a>481 | [A drop on a wall that water wets and on one that repels it](gallery/multiphase.md#vof-drop-impact) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="vof-cylinder-impact"></a>482 | [Water runs against a cylinder that is cut out of the mesh](gallery/multiphase.md#vof-cylinder-impact) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="vof-dye"></a>483 | [Dyed water collapses into clear water](gallery/multiphase.md#vof-dye) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="vof-oil-water"></a>484 | [Oil and water in a vessel with three stirrers](gallery/multiphase.md#vof-oil-water) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="vof-gpu"></a>490 | [The volume of fluid on a GPU](gallery/benchmarks.md#vof-gpu) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="two-fluid-closed-faces"></a>492 | [Bubbles in a pipe without a false swirl](gallery/multiphase.md#two-fluid-closed-faces) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="host-work-threads"></a>493 | [Host work of a time step on all threads, fewer copies of a VOF step](gallery/benchmarks.md#host-work-threads) | [Kernel benchmarks and GPU runs](gallery/benchmarks.md) |
| <a id="sph-fine-zones"></a>497 | [Fine particles that move with the bars](gallery/particles.md#sph-fine-zones) | [Particles without a mesh](gallery/particles.md) |
| <a id="sph-gear"></a>499a | [A gear churns in an oil bath](gallery/particles.md#sph-gear) | [Particles without a mesh](gallery/particles.md) |
| <a id="sph-in-a-flow"></a>499b | [A drop falls into a pool, particles inside a finite-volume flow](gallery/particles.md#sph-in-a-flow) | [Particles without a mesh](gallery/particles.md) |
| <a id="injector-nozzle-handover"></a>502 | [Cavitation in injector nozzles, handed over to the spray](gallery/multiphase.md#injector-nozzle-handover) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="fog-drift"></a>504 | [Fog droplets that merge, settle and deposit on the walls](gallery/fog.md#fog-drift) | [Fog in the gas](gallery/fog.md) |
| <a id="les-vof"></a>507 | [Two fluids that mix, a dam that breaks onto a box, a jet that plunges into a pool](gallery/les.md#les-vof) | [Large-eddy simulation](gallery/les.md) |
| <a id="latent-heat"></a>508 | [A freezing front with an exact solution, and wax melting between fins](gallery/melting.md#latent-heat) | [Melting and solidification](gallery/melting.md) |
| <a id="finned-tube-gap"></a>509 | [Finned tubes in a heated gap: what straight and branched fins capture, at which pressure drop, and what radiation adds](gallery/energy.md#finned-tube-gap) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="melting-flow"></a>510 | [Octadecane that melts beside a warm wall, and water past growing ice](gallery/melting.md#melting-flow) | [Melting and solidification](gallery/melting.md) |
| <a id="printed-heat-sink"></a>511 | [Two printed heat sinks against their measurement: a pin array and topology-optimised fins in an air duct](gallery/energy.md#printed-heat-sink) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="melting-sharp-front"></a>512 | [A sharp front inside the cell, against the enthalpy method](gallery/melting.md#melting-sharp-front) | [Melting and solidification](gallery/melting.md) |
| <a id="melting-surface"></a>514 | [Ice that needs more room than its water](gallery/melting.md#melting-surface) | [Melting and solidification](gallery/melting.md) |
| <a id="residual-stress"></a>515 | [A cast stress lattice: residual stress of a part that freezes](gallery/structure.md#residual-stress) | [Structures](gallery/structure.md) |
| <a id="ice-water"></a>516 | [Ice in tanks, pipes and stores: water that is densest at 4 °C](gallery/melting.md#ice-water) | [Melting and solidification](gallery/melting.md) |
| <a id="melt-viscosity"></a>519 | [A melt through a slit die, and power-law fluids on their exact profiles](gallery/plastics.md#melt-viscosity) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="sph-disc"></a>521 | [A disc turns in a housing: the friction of walls that turn](gallery/particles.md#sph-disc) | [Particles without a mesh](gallery/particles.md) |
| <a id="les-vof-closures"></a>522 | [Which closure for two fluids, on meshes two to six times too coarse](gallery/les.md#les-vof-closures) | [Large-eddy simulation](gallery/les.md) |
| <a id="fog-vapours"></a>523 | [Fog of another vapour, and fog in a gas that still reacts](gallery/fog.md#fog-vapours) | [Fog in the gas](gallery/fog.md) |
| <a id="mach-disk"></a>524 | [The Mach disk of a round under-expanded jet against its measured place](gallery/energy.md#mach-disk) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="gas-benchmarks"></a>525 | [Benchmark enclosures: WSGG, FSCK and SLW against published narrow-band results](gallery/radiation.md#gas-benchmarks) | [Thermal radiation](gallery/radiation.md) |
| <a id="two-fluid-face-force"></a>526 | [Layers at rest stay at rest, and a water surface sloshes at the right period](gallery/multiphase.md#two-fluid-face-force) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="spray-dense"></a>527 | [A dense fuel spray: liquid volume, exchange over a sphere, collisions](gallery/sprays.md#spray-dense) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="quickstart-t-junction"></a>528 | [Quick start: hot water from a branch mixes into cold water in a pipe](gallery/energy.md#quickstart-t-junction) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="structure-coupling"></a>529 | [Water bends a steel reed open and lets it close, and an elastic flag behind a cylinder](gallery/moving-solids.md#structure-coupling) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="relief-valve-detonation"></a>530 | [A detonation crosses the container before the relief plate has opened](gallery/moving-solids.md#relief-valve-detonation) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="relief-valve-flame-to-detonation"></a>531 | [A flame between stacks of cargo turns into a detonation](gallery/moving-solids.md#relief-valve-flame-to-detonation) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="coil-spring"></a>532 | [The coil spring of the relief plate: coils that land one after another](gallery/structure.md#coil-spring) | [Structures](gallery/structure.md) |
| <a id="relief-valve-3d"></a>533 | [A container in 3D: a detonation under a plate on four coil springs](gallery/moving-solids.md#relief-valve-3d) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="region-models"></a>534 | [Laminar air in a narrow gap beside turbulent water: a turbulence model per fluid region](gallery/energy.md#region-models) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="settings-search"></a>535 | [A search of the solver settings: the fastest settings with the same answer](gallery/runs.md#settings-search) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="far-field"></a>536 | [A far field: an airfoil at Mach 2, and a sound pulse that leaves without an echo](gallery/energy.md#far-field) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="adjoint-bend"></a>537 | [Laminar bend: what changes the pressure drop](gallery/adjoint.md#adjoint-bend) | [Adjoint](gallery/adjoint.md) |
| <a id="reacting-afterburner"></a>538 | [A reacting afterburner: from Mach 0.2 in the flame to Mach 3 in the plume in one run](gallery/species.md#reacting-afterburner) | [Species and reacting flows](gallery/species.md) |
| <a id="water-hammer"></a>539 | [Water hammer, and a vessel that is not meshed](gallery/energy.md#water-hammer) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="real-gas-mixture"></a>540 | [A jet of supercritical fuel is twice as dense and colder than both streams: the Peng-Robinson mixture](gallery/species.md#real-gas-mixture) | [Species and reacting flows](gallery/species.md) |
| <a id="closed-parts"></a>541 | [A triple-glazed window in winter: argon and krypton sealed between the panes, each with its own pressure](gallery/energy.md#closed-parts) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="exchanger"></a>543 | [Heat recovery between six air channels: corrugated foils as thin walls, and the numbers of the exchanger](gallery/energy.md#exchanger) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="mould-filling"></a>544 | [A melt fills a mould: the frozen layer, two fronts that meet, and the exact pressure](gallery/plastics.md#mould-filling) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="spray-a-validation"></a>545 | [ECN Spray A against its measurements](gallery/sprays.md#spray-a-validation) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="weld-lines-short-shots"></a>547 | [Weld lines, trapped air and short shots: a mould filled at a given pressure](gallery/plastics.md#weld-lines-short-shots) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="tube-fin-cell"></a>548 | [Tube-and-fin heat exchanger: water, air, copper and aluminium in one cell](gallery/energy.md#tube-fin-cell) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="sugar-fluid-bed"></a>549 | [A sugar fluid bed dryer-cooler: dense particle flow (MP-PIC)](gallery/sprays.md#sugar-fluid-bed) | [Lagrangian sprays](gallery/sprays.md) |
| <a id="run-timing"></a>550 | [Where the time goes: a run that says why it is slow](gallery/runs.md#run-timing) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="two-fluid-rotating-zone"></a>551 | [Bubbles in a rotating zone: a stirred vessel with air, and one blade in place of all](gallery/multiphase.md#two-fluid-rotating-zone) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="exhaust-valve"></a>552 | [An exhaust valve: choked in its gap, supersonic in the port, and opening while the cylinder empties](gallery/energy.md#exhaust-valve) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="sph-gear-second-rig"></a>553 | [A second measured gear rig: one wheel and a pair of gears](gallery/particles.md#sph-gear-second-rig) | [Particles without a mesh](gallery/particles.md) |
| <a id="cavitation-erosion"></a>554 | [Where a cavitating flow erodes its walls](gallery/multiphase.md#cavitation-erosion) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="packing-holding"></a>555 | [Packing and holding: a melt that can be compressed](gallery/plastics.md#packing-holding) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="sph-two-fluids"></a>556 | [Two fluids as particles: water under air, and a gear in oil and air](gallery/particles.md#sph-two-fluids) | [Particles without a mesh](gallery/particles.md) |
| <a id="refine-by-result"></a>557 | [Cells where the last run asks for them: a block mesh refined by pressure gradient and turbulent kinetic energy](gallery/meshes.md#refine-by-result) | [Meshes](gallery/meshes.md) |
| <a id="cavitation-nuclei"></a>558 | [The nuclei decide which water cavitates](gallery/multiphase.md#cavitation-nuclei) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="crystallisation"></a>560 | [Crystallisation by cooling rate: a crystalline skin, a core kept warm by its own heat](gallery/plastics.md#crystallisation) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="cavitating-propeller"></a>561 | [A propeller that cavitates](gallery/multiphase.md#cavitating-propeller) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="mould-cycle"></a>562 | [A whole moulding cycle: steel, coolant, and a mould that warms up to its periodic state](gallery/plastics.md#mould-cycle) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="moulding-stress"></a>564 | [The stress a moulding keeps: frozen-in pressure, shrinkage and the bow of a strip](gallery/plastics.md#moulding-stress) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="fibre-orientation"></a>566 | [Short fibres: turned along the flow by shear, across it where the melt spreads](gallery/plastics.md#fibre-orientation) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="fibre-warpage"></a>568 | [A plate that buckles from the shrinkage of its own fibre pattern](gallery/plastics.md#fibre-warpage) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="fog-towers"></a>569 | [The plumes of two cooling towers against photographs](gallery/fog.md#fog-towers) | [Fog in the gas](gallery/fog.md) |
| <a id="sph-surface-tension"></a>571 | [Surface tension: a drop swings, and drops take the contact angle of a wall](gallery/particles.md#sph-surface-tension) | [Particles without a mesh](gallery/particles.md) |
| <a id="cure"></a>572 | [A resin that cures in a hot mould: cured skins, then a core hotter than the mould](gallery/plastics.md#cure) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="sph-speed"></a>576 | [The same numbers in less time: where the time of a particle run goes](gallery/particles.md#sph-speed) | [Particles without a mesh](gallery/particles.md) |
| <a id="sph-reference-density"></a>580 | [A wave under a heavy gas keeps its height: a reference density for full containers](gallery/particles.md#sph-reference-density) | [Particles without a mesh](gallery/particles.md) |
| <a id="casting"></a>584 | [Which part of a casting does the feeder reach?](gallery/melting.md#casting) | [Melting and solidification](gallery/melting.md) |
| <a id="container-hero-video"></a>588 | [The loaded container as a rendered video: flame, detonation and relief plate](gallery/moving-solids.md#container-hero-video) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="surface-heal"></a>589 | [A dirty STL body repaired](gallery/immersed.md#surface-heal) | [Immersed bodies](gallery/immersed.md) |
| <a id="measured-moulding"></a>590 | [A moulded strip against its measured pressures and its measured stress](gallery/plastics.md#measured-moulding) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="segregation"></a>592 | [Where does the tin go when lead freezes?](gallery/melting.md#segregation) | [Melting and solidification](gallery/melting.md) |
| <a id="engine-valve-closure"></a>593 | [A valve closes, the cylinder is compressed on its own, the valve opens again](gallery/moving-solids.md#engine-valve-closure) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="microstructure"></a>594 | [How fine is the metal, and where does it tear?](gallery/melting.md#microstructure) | [Melting and solidification](gallery/melting.md) |
| <a id="step-body"></a>595 | [A bored sphere straight from its STEP file](gallery/immersed.md#step-body) | [Immersed bodies](gallery/immersed.md) |
| <a id="sph-gas-surface"></a>596 | [Surface tension against a gas: a drop in air, water on walls, water in a tube](gallery/particles.md#sph-gas-surface) | [Particles without a mesh](gallery/particles.md) |
| <a id="melt-pool"></a>597 | [How big is the melt pool below a laser?](gallery/melting.md#melt-pool) | [Melting and solidification](gallery/melting.md) |
| <a id="continuous-casting"></a>598 | [How deep is the melt in a strand?](gallery/melting.md#continuous-casting) | [Melting and solidification](gallery/melting.md) |
| <a id="gas-assist"></a>599 | [How thick is the skin that the gas leaves?](gallery/plastics.md#gas-assist) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="resin-infusion"></a>600 | [Resin that runs ahead along a gap in the fibres](gallery/plastics.md#resin-infusion) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="sharp-edged-orifice"></a>601 | [A sharp-edged orifice: the narrowed jet against an exact solution and against measurements](gallery/energy.md#sharp-edged-orifice) | [Energy equation and heat transfer](gallery/energy.md) |
| <a id="two-melts"></a>602 | [A core melt inside a skin melt](gallery/plastics.md#two-melts) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="compression-moulding"></a>603 | [How hard must the press push?](gallery/plastics.md#compression-moulding) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="foam-moulding"></a>604 | [How does gas fill a mould?](gallery/plastics.md#foam-moulding) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="casting-stress"></a>605 | [What stress does a casting keep?](gallery/melting.md#casting-stress) | [Melting and solidification](gallery/melting.md) |
| <a id="engine-crank-angle"></a>606 | [Five cycles of an engine, planned, run and compared in degrees of crank angle](gallery/moving-solids.md#engine-crank-angle) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="engine-blowdown"></a>610 | [A cylinder at 5 bar blows down through its opening valve](gallery/moving-solids.md#engine-blowdown) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="engine-measurements"></a>611 | [Two engine flows against measurements: a tumbling vortex and the jet around a valve](gallery/moving-solids.md#engine-measurements) | [Moving meshes and solids](gallery/moving-solids.md) |
| <a id="dye-mixing"></a>633 | [How long until a dye is mixed: the standard deviation of a scalar](gallery/runs.md#dye-mixing) | [Run control, health and adjoint readiness](gallery/runs.md) |
| <a id="immersed-layers"></a>639 | [An airfoil, a plate and a cylinder in boundary-fitted layers: the cut away from the wall](gallery/immersed.md#immersed-layers) | [Immersed bodies](gallery/immersed.md) |
| <a id="immersed-layers-y-plus"></a>640 | [One case file, three Reynolds numbers: the first layer height found from y⁺](gallery/immersed.md#immersed-layers-y-plus) | [Immersed bodies](gallery/immersed.md) |
| <a id="immersed-layers-solid"></a>643 | [A heat sink and a hot block in boundary-fitted layers: heat through the wall of an immersed solid](gallery/immersed.md#immersed-layers-solid) | [Immersed bodies](gallery/immersed.md) |
| <a id="graded-box"></a>656 | [A cylinder on a graded box mesh: fine cells only where the body is](gallery/immersed.md#graded-box) | [Immersed bodies](gallery/immersed.md) |
| <a id="sph-nozzles"></a>666 | [Nozzles that pour: a falling jet, and a row of nozzles over a plate](gallery/particles.md#sph-nozzles) | [Particles without a mesh](gallery/particles.md) |
| <a id="pour-both-solvers"></a>670 | [One pour file for particles and for the volume of fluid: syrup out of two nozzles and out of a slot](gallery/particles.md#pour-both-solvers) | [Particles without a mesh](gallery/particles.md) |
| <a id="sph-wall-loads"></a>671 | [What a wall feels: push, suction and friction on its parts, the empty spaces, the angular momentum](gallery/particles.md#sph-wall-loads) | [Particles without a mesh](gallery/particles.md) |
| <a id="sph-flow-laws"></a>672 | [A paste with a yield stress: between two cylinders, and a block that slumps to a heap](gallery/particles.md#sph-flow-laws) | [Particles without a mesh](gallery/particles.md) |
| <a id="sph-temperature"></a>674 | [Warm honey stiffens on a cold plate, and oil that heats itself](gallery/particles.md#sph-temperature) | [Particles without a mesh](gallery/particles.md) |
| <a id="paste-laws"></a>676 | [How hard must a heat sink press on its paste?](gallery/plastics.md#paste-laws) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="vof-nozzles"></a>678 | [Nozzles that stand in the mesh: a falling sheet and a layer laid by a moving slot](gallery/multiphase.md#vof-nozzles) | [Two fluids (volume of fluid)](gallery/multiphase.md) |
| <a id="pour-honey-paste"></a>679 | [Honey and cement paste, poured onto a plate and over two hills](gallery/particles.md#pour-honey-paste) | [Particles without a mesh](gallery/particles.md) |
| <a id="paste-slip"></a>685 | [Does the paste stick or slide?](gallery/plastics.md#paste-slip) | [Plastics: melts and moulding](gallery/plastics.md) |
| <a id="sph-wall-slip"></a>687 | [Thick liquids slide along walls: oil between two cylinders, and a block of paste on a slope](gallery/particles.md#sph-wall-slip) | [Particles without a mesh](gallery/particles.md) |
| <a id="particle-film"></a>695 | [Four liquids in one film: gear oil, honey, molten plastic, thermal paste](gallery/particles.md#particle-film) | [Particles without a mesh](gallery/particles.md) |
| <a id="vane-row"></a>698 | [Where should the vanes stand: even flow against pressure loss](gallery/runs.md#vane-row) | [Run control, health and adjoint readiness](gallery/runs.md) |

## Adding a feature

Every feature ships with a gallery example, case files and a recipe (D18,
as in PyAeroFlow); see [CONTRIBUTING.md](../CONTRIBUTING.md). Put the example on the topic page that fits, or start a new page when a new physics or topic begins (energy, turbulence, reacting flows, sprays, ...). Number it with its pull request (a second example of the same pull request gets a letter: 54b), give it an `<a id>` anchor and a row in that page's table of contents. The two tables above are regenerated after the merge (`python -m tools.docs.indexes`); pull requests leave them alone. A new topic page also needs a row in the first table.
