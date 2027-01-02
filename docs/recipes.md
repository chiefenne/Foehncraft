# Recipes

Short command sequences for everyday tasks. Each recipe names the case-file
keys it uses; the keys of the benchmark cases are listed in the
[Case catalogue](cases.md#case-file-keys). Pictures of complete cases are in
the [Example gallery](gallery.md).

The recipes are split by topic; each page has its own table of contents. The numbers are global and stay the same, so "recipe 12" always means the same entry.

| Page | What it covers | Recipes |
|---|---|---|
| [Kernel benchmark G1](recipes/benchmarks.md) | build and run gate G1 on a CPU, on Windows and on an NVIDIA GPU, and rerun it on unstructured meshes | 1, 2, 3, 10, 393b |
| [Development: tests, CI and releases](recipes/development.md) | MPI tests, checking a change the way CI does, releases, derivative checks of the kernels, manufactured solutions of the turbulence models | 4, 5, 6, 25, 184, 350 |
| [Meshes](recipes/meshes.md) | generate, read, convert and partition meshes, update the mesher's golden values, run flows on poor Gmsh meshes, the operator exactness check, the canonical local mesh and exact reductions | 7, 8, 9, 11, 36, 127, 129, 134, 138, 189, 200, 219, 230, 231, 234, 244, 262, 279, 290, 301, 303, 304, 305, 557, 636 |
| [Scalar transport and the pressure solver](recipes/scalar-pressure.md) | order of accuracy of the scalar operators, convection schemes, pressure-solver studies, hypre | 12, 13, 15, 17 |
| [GPU runs](recipes/gpu.md) | scalar operators, pressure solver and flow cases on an NVIDIA GPU (also a free Colab T4) | 14, 16, 24, 416, 418, 423, 431, 434, 435, 438, 440, 442, 448, 464, 444, 457, 447, 446, 449, 445, 451, 455, 460, 461 |
| [Incompressible flow](recipes/flow.md) | Couette, Poiseuille, cavity and cylinder runs, boundary conditions, transient runs, time-step control, the coupled algorithm, heat transfer in turbulent flow, rotating machinery, the T-junction mixing study | 18, 19, 20, 21, 23, 28, 78, 80, 81, 83, 85, 86, 87, 94, 95, 96, 98, 99, 100, 101, 102, 225, 103, 196 |
| [Passive scalars and the wall distance](recipes/scalars.md) | passive scalars with their boundary conditions, bounds, exact solutions, the Nusselt number of a heated channel, the wall distance | 63, 211 |
| [Energy equation and heat transfer](recipes/energy.md) | the temperature of a flow: properties of T, thermal wall conditions, viscous heating, the heat balance, solid regions and conjugate heat transfer, laminar, turbulent and transient, thermal acceleration, the cycle loop and the frozen-flow march, several fluids, start values per region, buoyancy and variable density | 154, 156, 158, 159, 160, 180, 190, 202, 208, 206, 534, 541, 543, 548, 186, 195, 397c, 397d, 397e, 397g, 397h, 397i, 397j, 397k, 397l, 397m, 397n, 403a, 403b, 403d, 403g, 524, 552, 601, 539, 536, 403h, 272, 221, 396, 396f, 396g, 396h, 396i, 379, 509, 238, 387c, 387d, 387e, 406h, 346, 511, 528 |
| [Thermal radiation](recipes/radiation.md) | the radiation of a prescribed temperature field by Monte Carlo bundles: walls, noise, threads, ranks and the GPU, the checks against exact solutions | 259, 281, 380, 384, 384a, 383, 385, 386, 387, 387a, 387f, 393c, 406r, 406s, 406t, 525 |
| [Turbulence models](recipes/turbulence.md) | RANS turbulence models: the model, the wall treatment by the mesh, inlet turbulence, roughness, the near-wall checks, curvature correction and QCR on any mesh, the internal flows of D45 (pipe, diffuser, U-bend) | 68, 71, 73, 74, 88, 89, 90, 113, 115, 141, 140, 194, 193, 199, 197, 388b, 388d, 204 |
| [Boundary conditions](recipes/boundary-conditions.md) | slip walls, wedges for axisymmetric flow, inlet profiles from tables, backflow at pressure outlets, convective outlets, periodic modules, absolute or gauge pressure values (D239) | 29, 67, 425, 426, 220 |
| [Lagrangian sprays](recipes/sprays.md) | spray droplets into a flow with an injector file, wall behaviour, the mass book | 242, 265, 280, 283, 285, 292, 306, 318, 314, 320, 319, 321, 325, 324, 326, 323, 333, 335, 341, 343, 338, 344, 363, 369, 390a, 396c, 396d, 527, 545, 549 |
| [Porous regions](recipes/porous.md) | porous blocks and honeycombs in a flow: resistances, axes, the honeycomb shorthand | 273, 275, 407p |
| [Two fluids (volume of fluid)](recipes/multiphase.md) | water and air in one case: phases, start regions, inflow, `vof.csv` | 317, 358, 368, 373, 375, 375a, 375b, 375c, 407b, 407c, 407m, 407n, 454, 470, 472, 479, 480, 481, 482, 483, 484, 502, 526, 558, 554, 551, 561, 678 |
| [Water and steam circuits](recipes/circuits.md) | a boiler circuit of tubes, headers and a drum: natural circulation, boiling wall temperatures, the CHF margin, the profiles; the circuit behind the walls of a flow case | 312, 356 |
| [Particles without a mesh](recipes/particles.md) | run a liquid as particles: shapes, walls that turn, the particle start, the results | 471, 497, 499a, 499b, 501, 553, 521, 556, 571, 576, 580, 596, 666, 671, 672, 670, 674, 687, 679, 695 |
| [Melting and solidification](recipes/melting.md) | let a material melt or freeze: the melting table, the start, the output | 508, 510, 512, 514, 516, 584, 592, 594, 597, 598, 605 |
| [Plastics: melts and moulding](recipes/plastics.md) | give a melt its viscosity law: the laws, temperature and pressure, shear heating | 519, 544, 547, 555, 560, 562, 564, 566, 568, 572, 590, 599, 600, 602, 603, 604, 676, 685 |
| [Structures](recipes/structure.md) | a structural case of beams, plates, solids and clamp springs: static and modal analyses, the clamp spring fitted to a measured frequency, runs in time with damping and temperatures, contact with a seat and a stop, temperatures from a flow case, the results | 295, 297, 299, 300, 302, 308, 515, 532 |
| [Immersed bodies](recipes/immersed.md) | put a body in the flow without meshing it: `[immersed]`, the permeability, forces | 270, 291, 313, 310, 589, 315, 322, 595, 357, 359, 360, 361, 392a, 392b, 392c, 639, 640, 643, 656 |
| [Moving meshes and solids](recipes/moving-solids.md) | move the mesh with a prescribed displacement: `[mesh_motion]`, moving walls, a piston on a closed volume | 296, 307, 593, 606, 610, 611, 417, 419, 421, 424, 430, 453, 529, 530, 531, 533, 588 |
| [Large-eddy simulation](recipes/les.md) | low-dissipation transient flow: `kinetic_energy_preserving`, `rhie_chow = "transient"`, reading the numerical dissipation from the ledger | 479a, 479b, 479c, 479d, 479e, 479f, 479g, 479h, 479i, 479j, 479k, 479l, 479m, 479n, 479o, 479p, 507, 522 |
| [Species and reacting flows](recipes/species.md) | species of an ideal-gas mixture: names, compositions in mole or mass fractions, diffusion by Schmidt or Lewis numbers, mixture properties, the element ledger | 278, 289, 298, 351, 406d, 406e, 406g, 406k, 406o, 406u, 540, 538 |
| [Fog in the gas](recipes/fog.md) | fog that nucleates in a supersaturated gas: `[fog]`, the liquid species, the moments, `fog.csv` | 390d, 407x, 407y, 407z, 450, 504, 523, 569 |
| [Expressions and materials](recipes/properties.md) | values as expressions of x, y, z and t, constants and tables, wall mass flux, the material database, regions | 31, 32, 277 |
| [Python](recipes/python.md) | the `foehncraft` package: cases, expressions, runs with callbacks, results, materials, studies | 33, 388a, 388c |
| [Adjoint](recipes/adjoint.md) | derivatives of a pressure drop, a force or another monitor by the inputs of the case; check them | 537 |
| [Verification](recipes/verification.md) | the discretisation uncertainty of a sweep (GCI), the generated verification manual | 34, 35, 165, 170, 271 |
| [Post-processing](recipes/post-processing.md) | derived fields with the output and from restart files (`foehn post derive`) | 30, 108, 110 |
| [Engineering gallery](recipes/applications.md) | run an application of the Engineering Gallery and compare it with published data | 203, 396e |
| [Run control and health](recipes/runs.md) | restart, stop and steer runs, drive runs from a script or an agent, balances and divergence reports, the log, scheduled changes and case upgrades, iteration budgets, the tool registry, journals, the MCP server and the control port | 22, 26, 27, 37, 38, 39, 166, 171, 172, 175, 177, 181, 316, 402, 633, 550, 698, 535 |

## All recipes by number

| # | Recipe | Page |
|---|---|---|
| <a id="g1-cpu"></a>1 | [Build, test and run the G1 benchmark on your CPU](recipes/benchmarks.md#g1-cpu) | [Kernel benchmark G1](recipes/benchmarks.md) |
| <a id="g1-windows"></a>2 | [Run G1 on Windows: CPU verdict and the CUDA reference](recipes/benchmarks.md#g1-windows) | [Kernel benchmark G1](recipes/benchmarks.md) |
| <a id="g1-gpu"></a>3 | [Run gate G1 on an NVIDIA GPU](recipes/benchmarks.md#g1-gpu) | [Kernel benchmark G1](recipes/benchmarks.md) |
| <a id="mpi"></a>4 | [Run the MPI test with several ranks on one machine](recipes/development.md#mpi) | [Development: tests, CI and releases](recipes/development.md) |
| <a id="ci-local"></a>5 | [Check a change the way CI does](recipes/development.md#ci-local) | [Development: tests, CI and releases](recipes/development.md) |
| <a id="release"></a>6 | [Make a release (tag and GitHub release)](recipes/development.md#release) | [Development: tests, CI and releases](recipes/development.md) |
| <a id="mesh-generate"></a>7 | [Generate a test mesh and check its quality](recipes/meshes.md#mesh-generate) | [Meshes](recipes/meshes.md) |
| <a id="mesh-gmsh"></a>8 | [Read a Gmsh mesh and convert it into polyhedra](recipes/meshes.md#mesh-gmsh) | [Meshes](recipes/meshes.md) |
| <a id="mesh-partition"></a>9 | [Partition a mesh and test the halo exchange](recipes/meshes.md#mesh-partition) | [Meshes](recipes/meshes.md) |
| <a id="g1-stage1"></a>10 | [Rerun G1 on polyhedral and tetrahedral meshes](recipes/benchmarks.md#g1-stage1) | [Kernel benchmark G1](recipes/benchmarks.md) |
| <a id="golden"></a>11 | [Update the golden values of the mesher](recipes/meshes.md#golden) | [Meshes](recipes/meshes.md) |
| <a id="scalar-mms"></a>12 | [Check the order of accuracy of the scalar operators](recipes/scalar-pressure.md#scalar-mms) | [Scalar transport and the pressure solver](recipes/scalar-pressure.md) |
| <a id="scalar-schemes"></a>13 | [Compare convection schemes and limiters](recipes/scalar-pressure.md#scalar-schemes) | [Scalar transport and the pressure solver](recipes/scalar-pressure.md) |
| <a id="scalar-gpu"></a>14 | [Run the scalar operators on an NVIDIA GPU](recipes/gpu.md#scalar-gpu) | [GPU runs](recipes/gpu.md) |
| <a id="poisson-study"></a>15 | [Study the pressure solver on a Poisson problem](recipes/scalar-pressure.md#poisson-study) | [Scalar transport and the pressure solver](recipes/scalar-pressure.md) |
| <a id="poisson-gpu"></a>16 | [Run the pressure solver on an NVIDIA GPU against hypre](recipes/gpu.md#poisson-gpu) | [GPU runs](recipes/gpu.md) |
| <a id="hypre"></a>17 | [Build hypre and compare with it](recipes/scalar-pressure.md#hypre) | [Scalar transport and the pressure solver](recipes/scalar-pressure.md) |
| <a id="flow-verification"></a>18 | [Verify the flow solver on Couette and Poiseuille flow](recipes/flow.md#flow-verification) | [Incompressible flow](recipes/flow.md) |
| <a id="flow-cavity"></a>19 | [Run the lid-driven cavity and compare with Ghia et al.](recipes/flow.md#flow-cavity) | [Incompressible flow](recipes/flow.md) |
| <a id="flow-boundaries"></a>20 | [Set up the boundary conditions of a flow case](recipes/flow.md#flow-boundaries) | [Incompressible flow](recipes/flow.md) |
| <a id="transient-flow"></a>21 | [Run a transient flow case and check its time order](recipes/flow.md#transient-flow) | [Incompressible flow](recipes/flow.md) |
| <a id="restart"></a>22 | [Restart a run, stop it and steer it while it runs](recipes/runs.md#restart) | [Run control and health](recipes/runs.md) |
| <a id="cylinder"></a>23 | [Run the cylinder benchmark of Schäfer & Turek](recipes/flow.md#cylinder) | [Incompressible flow](recipes/flow.md) |
| <a id="flow-gpu"></a>24 | [Run a flow case on an NVIDIA GPU and compare it with the CPU](recipes/gpu.md#flow-gpu) | [GPU runs](recipes/gpu.md) |
| <a id="adjoint-ready"></a>25 | [Check the derivatives of the kernels (adjoint readiness)](recipes/development.md#adjoint-ready) | [Development: tests, CI and releases](recipes/development.md) |
| <a id="run-contract"></a>26 | [Drive runs from a script or an agent](recipes/runs.md#run-contract) | [Run control and health](recipes/runs.md) |
| <a id="health"></a>27 | [Check the balances and read a divergence report](recipes/runs.md#health) | [Run control and health](recipes/runs.md) |
| <a id="time-control"></a>28 | [Let the error choose the time step, write output at exact times, start from potential flow](recipes/flow.md#time-control) | [Incompressible flow](recipes/flow.md) |
| <a id="boundary-conditions"></a>29 | [Use slip walls, wedges, table profiles, backflow treatment and convective outlets](recipes/boundary-conditions.md#boundary-conditions) | [Boundary conditions](recipes/boundary-conditions.md) |
| <a id="derived-fields"></a>30 | [Write vorticity, Q, λ₂, wall shear stress and other derived fields](recipes/post-processing.md#derived-fields) | [Post-processing](recipes/post-processing.md) |
| <a id="expressions"></a>31 | [Write boundary values, body forces and the viscosity as expressions](recipes/properties.md#expressions) | [Expressions and materials](recipes/properties.md) |
| <a id="materials"></a>32 | [Take the fluid properties from the material database](recipes/properties.md#materials) | [Expressions and materials](recipes/properties.md) |
| <a id="python-api"></a>33 | [Build, run and study cases from Python](recipes/python.md#python-api) | [Python](recipes/python.md) |
| <a id="gci"></a>34 | [Estimate the discretisation uncertainty of a mesh or time-step sweep](recipes/verification.md#gci) | [Verification](recipes/verification.md) |
| <a id="manual"></a>35 | [Regenerate the verification manual](recipes/verification.md#manual) | [Verification](recipes/verification.md) |
| <a id="skewed-tets"></a>36 | [Run a flow on raw Gmsh tetrahedra (skewed faces)](recipes/meshes.md#skewed-tets) | [Meshes](recipes/meshes.md) |
| <a id="log"></a>37 | [Read the log and upgrade a case file](recipes/runs.md#log) | [Run control and health](recipes/runs.md) |
| <a id="log-columns"></a>38 | [Choose the columns of the log table](recipes/runs.md#log-columns) | [Run control and health](recipes/runs.md) |
| <a id="schedule"></a>39 | [Prepare changes of settings before the run](recipes/runs.md#schedule) | [Run control and health](recipes/runs.md) |
| <a id="passive-scalars"></a>63 | [Carry a passive scalar and compute a Nusselt number](recipes/scalars.md#passive-scalars) | [Passive scalars and the wall distance](recipes/scalars.md) |
| <a id="periodic"></a>67 | [Compute a fully developed flow on one periodic module](recipes/boundary-conditions.md#periodic) | [Boundary conditions](recipes/boundary-conditions.md) |
| <a id="sst"></a>68 | [Run a case with the k-ω SST model](recipes/turbulence.md#sst) | [Turbulence models](recipes/turbulence.md) |
| <a id="k-epsilon"></a>71 | [Run a case with the k-ε family and wall functions](recipes/turbulence.md#k-epsilon) | [Turbulence models](recipes/turbulence.md) |
| <a id="zeta-f"></a>73 | [Run a case with k-ε-ζ-f and resolved walls](recipes/turbulence.md#zeta-f) | [Turbulence models](recipes/turbulence.md) |
| <a id="zeta-f0"></a>74 | [Run a case with k-ε-ζ-f₀ at any first-cell y⁺](recipes/turbulence.md#zeta-f0) | [Turbulence models](recipes/turbulence.md) |
| <a id="coupled"></a>78 | [Converge a steady case in fewer iterations with the coupled algorithm](recipes/flow.md#coupled) | [Incompressible flow](recipes/flow.md) |
| <a id="momentum-multigrid"></a>80 | [Choose and tune the momentum sweep of the coupled algorithm](recipes/flow.md#momentum-multigrid) | [Incompressible flow](recipes/flow.md) |
| <a id="turbulence-multigrid"></a>81 | [Use the multigrid of the turbulence equations and its larger steps](recipes/flow.md#turbulence-multigrid) | [Incompressible flow](recipes/flow.md) |
| <a id="pressure-hierarchy"></a>83 | [See and tune the pressure hierarchy of the coupled preconditioner](recipes/flow.md#pressure-hierarchy) | [Incompressible flow](recipes/flow.md) |
| <a id="thermal-wall-function"></a>85 | [Add heat transfer to a turbulent flow: wall function and turbulent Prandtl number](recipes/flow.md#thermal-wall-function) | [Incompressible flow](recipes/flow.md) |
| <a id="heated-channel-dns"></a>86 | [Compare the heated channel with the DNS Nusselt numbers](recipes/flow.md#heated-channel-dns) | [Incompressible flow](recipes/flow.md) |
| <a id="channel-dns-reynolds"></a>87 | [Run the heated channel at another Re_τ or Pr](recipes/flow.md#channel-dns-reynolds) | [Incompressible flow](recipes/flow.md) |
| <a id="elliptic-blending"></a>88 | [Run a case with the elliptic-blending k-ε](recipes/turbulence.md#elliptic-blending) | [Turbulence models](recipes/turbulence.md) |
| <a id="step-validation"></a>89 | [Validate the turbulence models on the backward-facing step](recipes/turbulence.md#step-validation) | [Turbulence models](recipes/turbulence.md) |
| <a id="impinging-jet"></a>90 | [Feed a jet with a developed pipe profile and compute the Nusselt number](recipes/turbulence.md#impinging-jet) | [Turbulence models](recipes/turbulence.md) |
| <a id="mrf"></a>94 | [Run a rotating zone in a fixed frame (pump, fan, mixer, rotor)](recipes/flow.md#mrf) | [Incompressible flow](recipes/flow.md) |
| <a id="sliding-mesh"></a>95 | [Turn a rotor through the mesh in time (sliding mesh, conformal stepping)](recipes/flow.md#sliding-mesh) | [Incompressible flow](recipes/flow.md) |
| <a id="sliding-mesh-imprint"></a>96 | [Turn a rotor against a stator with a different pitch (sliding mesh by imprinting)](recipes/flow.md#sliding-mesh-imprint) | [Incompressible flow](recipes/flow.md) |
| <a id="stirred-vessel"></a>98 | [Mesh and run a rotor with blades from Gmsh, and draw its relative flow](recipes/flow.md#stirred-vessel) | [Incompressible flow](recipes/flow.md) |
| <a id="rotor-fields"></a>99 | [Write the relative flow of a rotor: relative and frame velocity, flow angles, rothalpy](recipes/flow.md#rotor-fields) | [Incompressible flow](recipes/flow.md) |
| <a id="turbulent-rotor"></a>100 | [Run a turbulent rotor: the frame or the sliding mesh with a turbulence model](recipes/flow.md#turbulent-rotor) | [Incompressible flow](recipes/flow.md) |
| <a id="torque-power"></a>101 | [Read the torque and power of a rotor, and the head and efficiency of a machine](recipes/flow.md#torque-power) | [Incompressible flow](recipes/flow.md) |
| <a id="several-rotors"></a>102 | [Run several rotors at their own speeds, and a transient frozen rotor](recipes/flow.md#several-rotors) | [Incompressible flow](recipes/flow.md) |
| <a id="revolved-interfaces"></a>103 | [Give a rotor an interface of any rotationally symmetric shape: discs, cones, pots](recipes/flow.md#revolved-interfaces) | [Incompressible flow](recipes/flow.md) |
| <a id="turbulence-derived-fields"></a>108 | [Write the Reynolds stress, the scales and the wall values of a turbulence model](recipes/post-processing.md#turbulence-derived-fields) | [Post-processing](recipes/post-processing.md) |
| <a id="transient-statistics"></a>110 | [Average a transient run: mean, RMS, covariance, confidence interval](recipes/post-processing.md#transient-statistics) | [Post-processing](recipes/post-processing.md) |
| <a id="curvature-correction"></a>113 | [Make SST sensitive to curvature and system rotation](recipes/turbulence.md#curvature-correction) | [Turbulence models](recipes/turbulence.md) |
| <a id="qcr"></a>115 | [Get the secondary flow of non-circular ducts with SST](recipes/turbulence.md#qcr) | [Turbulence models](recipes/turbulence.md) |
| <a id="mesh-su2"></a>127 | [Read an SU2 mesh and map its markers to boundary conditions](recipes/meshes.md#mesh-su2) | [Meshes](recipes/meshes.md) |
| <a id="mesh-cgns-openfoam"></a>129 | [Read a CGNS or OpenFOAM mesh](recipes/meshes.md#mesh-cgns-openfoam) | [Meshes](recipes/meshes.md) |
| <a id="mesh-msh-vtk"></a>134 | [Read a Fluent `.msh`, VTK or VTKHDF mesh, write a VTU](recipes/meshes.md#mesh-msh-vtk) | [Meshes](recipes/meshes.md) |
| <a id="mesh-multizone"></a>138 | [Run a rotor/stator sliding case from a multi-zone SU2 or CGNS file](recipes/meshes.md#mesh-multizone) | [Meshes](recipes/meshes.md) |
| <a id="outlet-backflow"></a>140 | [Say what turbulence enters through an outlet](recipes/turbulence.md#outlet-backflow) | [Turbulence models](recipes/turbulence.md) |
| <a id="k-sink"></a>141 | [Choose the sink of k of the ζ-f models](recipes/turbulence.md#k-sink) | [Turbulence models](recipes/turbulence.md) |
| <a id="energy-fluid"></a>154 | [Solve the temperature of a flow with temperature-dependent properties](recipes/energy.md#energy-fluid) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="cht-solids"></a>156 | [Couple the temperature of a fluid and a solid (conjugate heat transfer)](recipes/energy.md#cht-solids) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="cht-turbulent"></a>158 | [Couple a turbulent flow with a solid (turbulent conjugate heat transfer)](recipes/energy.md#cht-turbulent) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="cht-transient"></a>159 | [Follow how a solid and a fluid heat up together (transient conjugate heat transfer)](recipes/energy.md#cht-transient) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="cht-contact"></a>160 | [Put a contact resistance between two parts, orient an orthotropic solid, heat a component](recipes/energy.md#cht-contact) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="status"></a>165 | [Grade a feature on the verification status page](recipes/verification.md#status) | [Verification](recipes/verification.md) |
| <a id="budgets"></a>166 | [Set an iteration budget and a budget per study](recipes/runs.md#budgets) | [Run control and health](recipes/runs.md) |
| <a id="limitations"></a>170 | [Read and act on the limitations of a run](recipes/verification.md#limitations) | [Verification](recipes/verification.md) |
| <a id="tools"></a>171 | [Call any tool from a script or an agent](recipes/runs.md#tools) | [Run control and health](recipes/runs.md) |
| <a id="journal"></a>172 | [Record a session and replay it](recipes/runs.md#journal) | [Run control and health](recipes/runs.md) |
| <a id="mcp"></a>175 | [Connect an assistant through the MCP server](recipes/runs.md#mcp) | [Run control and health](recipes/runs.md) |
| <a id="control-port"></a>177 | [Watch and steer a running case](recipes/runs.md#control-port) | [Run control and health](recipes/runs.md) |
| <a id="cht-acceleration"></a>180 | [Bring the solids of a transient conjugate run to their state sooner (thermal acceleration)](recipes/energy.md#cht-acceleration) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="heat-sink-study"></a>181 | [Let an assistant run a parameter study](recipes/runs.md#heat-sink-study) | [Run control and health](recipes/runs.md) |
| <a id="mms-turbulence"></a>184 | [Check a turbulence model with a manufactured solution](recipes/development.md#mms-turbulence) | [Development: tests, CI and releases](recipes/development.md) |
| <a id="buoyancy"></a>186 | [Switch on gravity and buoyancy; which pressure do my boundary values mean](recipes/energy.md#buoyancy) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="operator-check"></a>189 | [Check which cells the velocity gradient and Hessian are exact on](recipes/meshes.md#operator-check) | [Meshes](recipes/meshes.md) |
| <a id="cht-cycle"></a>190 | [Couple a periodic flow with slow solids by cycle averages (exhaust manifolds, pulsating flows)](recipes/energy.md#cht-cycle) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="pipe-turbulent"></a>193 | [Run a turbulent pipe and check its friction](recipes/turbulence.md#pipe-turbulent) | [Turbulence models](recipes/turbulence.md) |
| <a id="qcr-consistency"></a>194 | [Run the QCR on tetrahedra and perturbed meshes](recipes/turbulence.md#qcr-consistency) | [Turbulence models](recipes/turbulence.md) |
| <a id="variable-density"></a>195 | [Let the density of a gas follow its temperature (low-Mach variable density)](recipes/energy.md#variable-density) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="tjunction-mixing"></a>196 | [Mix two streams in a T-junction and check the mesh](recipes/flow.md#tjunction-mixing) | [Incompressible flow](recipes/flow.md) |
| <a id="curvature-consistency"></a>197 | [Run the curvature correction on tetrahedra and perturbed meshes](recipes/turbulence.md#curvature-consistency) | [Turbulence models](recipes/turbulence.md) |
| <a id="diffuser"></a>199 | [Run an asymmetric diffuser, its grid study and a transient run from the steady state](recipes/turbulence.md#diffuser) | [Turbulence models](recipes/turbulence.md) |
| <a id="canonical-ranks"></a>200 | [Check that every rank has the bits of one rank (canonical local mesh)](recipes/meshes.md#canonical-ranks) | [Meshes](recipes/meshes.md) |
| <a id="cht-cycle-skin"></a>202 | [Get the swing of the wall temperature from the cycle loop, and restart a conjugate run](recipes/energy.md#cht-cycle-skin) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="shell-tube-hx-recipe"></a>203 | [Mesh and run a multi-region heat exchanger from a STEP assembly](recipes/applications.md#shell-tube-hx-recipe) | [Engineering gallery](recipes/applications.md) |
| <a id="ubend"></a>204 | [Run a U-bend, its grid study and the sharp-edged variant](recipes/turbulence.md#ubend) | [Turbulence models](recipes/turbulence.md) |
| <a id="two-fluids"></a>206 | [Put several fluids in one conjugate case (water and air in a heat exchanger)](recipes/energy.md#two-fluids) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="cht-frozen-flow"></a>208 | [Warm up a conjugate run with the flow held, or the warm-up history of a periodic flow](recipes/energy.md#cht-frozen-flow) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="mlp-limiter"></a>211 | [Keep a scalar or the temperature within its bounds on tetrahedra and polyhedra](recipes/scalars.md#mlp-limiter) | [Passive scalars and the wall distance](recipes/scalars.md) |
| <a id="exact-reductions"></a>219 | [Sum over ranks exactly (and check it)](recipes/meshes.md#exact-reductions) | [Meshes](recipes/meshes.md) |
| <a id="absolute-pressure"></a>220 | [Give pressures as absolute values, or keep gauge values](recipes/boundary-conditions.md#absolute-pressure) | [Boundary conditions](recipes/boundary-conditions.md) |
| <a id="start-values"></a>221 | [Start every region and fluid part on its own](recipes/energy.md#start-values) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="curved-blades"></a>225 | [Mesh a rotor with curved blades of constant thickness in Gmsh](recipes/flow.md#curved-blades) | [Incompressible flow](recipes/flow.md) |
| <a id="scalar-ranks"></a>230 | [Solve a scalar on ranks (and check it against one rank)](recipes/meshes.md#scalar-ranks) | [Meshes](recipes/meshes.md) |
| <a id="multigrid-ranks"></a>231 | [Use the multigrid preconditioner on ranks](recipes/meshes.md#multigrid-ranks) | [Meshes](recipes/meshes.md) |
| <a id="flow-ranks"></a>234 | [Solve a flow on ranks (and check it against one rank)](recipes/meshes.md#flow-ranks) | [Meshes](recipes/meshes.md) |
| <a id="ledger"></a>238 | [Read the conservation ledger of a run as data, and book a module's rows on it](recipes/energy.md#ledger) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="spray-duct"></a>242 | [Spray droplets into a flow](recipes/sprays.md#spray-duct) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="flow-models-ranks"></a>244 | [Check a turbulent, heated or transient flow on ranks](recipes/meshes.md#flow-models-ranks) | [Meshes](recipes/meshes.md) |
| <a id="radiation-call"></a>259 | [Compute the radiation of a prescribed temperature field, and check it](recipes/radiation.md#radiation-call) | [Thermal radiation](recipes/radiation.md) |
| <a id="restart-ranks"></a>262 | [Write a restart on ranks and continue on another rank count](recipes/meshes.md#restart-ranks) | [Meshes](recipes/meshes.md) |
| <a id="spray-datums"></a>265 | [Measure the liquid and the droplet sizes at datums](recipes/sprays.md#spray-datums) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="penalised-body"></a>270 | [Put a body in the flow without meshing it](recipes/immersed.md#penalised-body) | [Immersed bodies](recipes/immersed.md) |
| <a id="adjoint-a0"></a>271 | [Evaluate the steady residual and check the reverse sweep of the adjoint](recipes/verification.md#adjoint-a0) | [Verification](recipes/verification.md) |
| <a id="natural-convection"></a>272 | [Set up a natural convection case and check it: a closed cavity, an open plate, a channel with a net flow](recipes/energy.md#natural-convection) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="porous-flow"></a>273 | [Put a porous block or a honeycomb into a flow](recipes/porous.md#porous-flow) | [Porous regions](recipes/porous.md) |
| <a id="porous-two-temperatures"></a>275 | [Give the matrix a temperature of its own: a packed bed or a heat store](recipes/porous.md#porous-two-temperatures) | [Porous regions](recipes/porous.md) |
| <a id="steam-if97"></a>277 | [Use water and steam of IAPWS-IF97: states, saturation lines and the `if97` material form](recipes/properties.md#steam-if97) | [Expressions and materials](recipes/properties.md) |
| <a id="species-transport"></a>278 | [Carry the species of a gas mixture with the flow](recipes/species.md#species-transport) | [Species and reacting flows](recipes/species.md) |
| <a id="run-ranks"></a>279 | [Run a case on ranks](recipes/meshes.md#run-ranks) | [Meshes](recipes/meshes.md) |
| <a id="spray-two-way"></a>280 | [Let the spray push the gas (two-way coupling)](recipes/sprays.md#spray-two-way) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="radiation-paths"></a>281 | [Follow chosen bundles of a radiation call](recipes/radiation.md#radiation-paths) | [Thermal radiation](recipes/radiation.md) |
| <a id="spray-cooling"></a>283 | [Cool a gas with droplets (two-way heat)](recipes/sprays.md#spray-cooling) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-dispersion"></a>285 | [Let the turbulence spread the droplets](recipes/sprays.md#spray-dispersion) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="gas-chemistry"></a>289 | [Run a mechanism in a constant-pressure reactor and find the equilibrium](recipes/species.md#gas-chemistry) | [Species and reacting flows](recipes/species.md) |
| <a id="run-ranks-physics"></a>290 | [Run a turbulent, heated or transient case on ranks](recipes/meshes.md#run-ranks-physics) | [Meshes](recipes/meshes.md) |
| <a id="topology-search"></a>291 | [Search the shape of a duct with a density field](recipes/immersed.md#topology-search) | [Immersed bodies](recipes/immersed.md) |
| <a id="spray-steady"></a>292 | [Solve a spray in a steady flow (steady spray mode)](recipes/sprays.md#spray-steady) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="structure-case"></a>295 | [Run a structural case of beams and clamp springs, and fit the clamp to a measured frequency](recipes/structure.md#structure-case) | [Structures](recipes/structure.md) |
| <a id="deforming-mesh"></a>296 | [Move the mesh with a prescribed displacement (a piston)](recipes/moving-solids.md#deforming-mesh) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="structure-plate"></a>297 | [Model a flat reed as a shell clamped along an edge](recipes/structure.md#structure-plate) | [Structures](recipes/structure.md) |
| <a id="reacting-flow-cells"></a>298 | [Let the species react in the cells of a laminar flow](recipes/species.md#reacting-flow-cells) | [Species and reacting flows](recipes/species.md) |
| <a id="structure-transient"></a>299 | [Run a structure in time, with damping, load histories and temperatures](recipes/structure.md#structure-transient) | [Structures](recipes/structure.md) |
| <a id="structure-solid"></a>300 | [Model a thick part as a solid, from Gmsh or as a block](recipes/structure.md#structure-solid) | [Structures](recipes/structure.md) |
| <a id="run-ranks-mrf"></a>301 | [Run a case with rotating zones (MRF) or a closed domain on ranks](recipes/meshes.md#run-ranks-mrf) | [Meshes](recipes/meshes.md) |
| <a id="structure-contact"></a>302 | [Let a reed touch its seat and its stop](recipes/structure.md#structure-contact) | [Structures](recipes/structure.md) |
| <a id="run-ranks-species"></a>303 | [Run species, a variable density or statistics on ranks](recipes/meshes.md#run-ranks-species) | [Meshes](recipes/meshes.md) |
| <a id="run-ranks-sliding"></a>304 | [Run a sliding rotor in conformal stepping on ranks](recipes/meshes.md#run-ranks-sliding) | [Meshes](recipes/meshes.md) |
| <a id="run-ranks-imprint"></a>305 | [Run a sliding rotor by imprinting on ranks](recipes/meshes.md#run-ranks-imprint) | [Meshes](recipes/meshes.md) |
| <a id="spray-evaporation"></a>306 | [Let the droplets evaporate](recipes/sprays.md#spray-evaporation) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="deforming-mesh-ranks"></a>307 | [Run a deforming mesh on ranks and continue it from a restart file](recipes/moving-solids.md#deforming-mesh-ranks) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="structure-temperature-field"></a>308 | [Load a structure with the temperatures of a flow case](recipes/structure.md#structure-temperature-field) | [Structures](recipes/structure.md) |
| <a id="surface-check"></a>310 | [Check an STL surface before it becomes a body](recipes/immersed.md#surface-check) | [Immersed bodies](recipes/immersed.md) |
| <a id="water-steam-circuits"></a>312 | [Solve a boiler circuit: an evaporator tube and a drum loop with natural circulation](recipes/circuits.md#water-steam-circuits) | [Water and steam circuits](recipes/circuits.md) |
| <a id="cut-body"></a>313 | [Cut a body out of a mesh](recipes/immersed.md#cut-body) | [Immersed bodies](recipes/immersed.md) |
| <a id="spray-a-surface"></a>314 | [Evaporate fuel droplets at high ambient pressure](recipes/sprays.md#spray-a-surface) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="cut-moments"></a>315 | [Cut a mesh exactly by an STL surface](recipes/immersed.md#cut-moments) | [Immersed bodies](recipes/immersed.md) |
| <a id="spray-cooler-chat"></a>316 | [Ask an assistant an engineering question: size a spray cooler](recipes/runs.md#spray-cooler-chat) | [Run control and health](recipes/runs.md) |
| <a id="vof-two-fluids"></a>317 | [Put water and air into one case](recipes/multiphase.md#vof-two-fluids) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="spray-breakup"></a>318 | [Break a fuel jet up into drops (KH-ACT, KH-RT)](recipes/sprays.md#spray-breakup) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-ecn"></a>319 | [Report the liquid length and the vapour penetration (ECN)](recipes/sprays.md#spray-ecn) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-a-mixing-line"></a>320 | [Check the thermodynamics of a high-pressure spray before the CFD](recipes/sprays.md#spray-a-mixing-line) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-liquid-library"></a>321 | [Evaporate a fuel: take a liquid of the library](recipes/sprays.md#spray-liquid-library) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="stl-body"></a>322 | [Put an STL body into the flow](recipes/immersed.md#stl-body) | [Immersed bodies](recipes/immersed.md) |
| <a id="spray-g-sector"></a>323 | [Model a multi-hole injector on a sector (ECN Spray G)](recipes/sprays.md#spray-g-sector) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-a-film"></a>324 | [Give the droplet film real-fluid properties at high pressure](recipes/sprays.md#spray-a-film) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-brno"></a>325 | [Start a spray from measured droplets](recipes/sprays.md#spray-brno) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-a-distortion"></a>326 | [Let distorted drops drag and evaporate as spheroids](recipes/sprays.md#spray-a-distortion) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-turbulence"></a>333 | [Let the drops damp the gas turbulence (two-way turbulence)](recipes/sprays.md#spray-turbulence) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-collisions"></a>335 | [Let the drops collide](recipes/sprays.md#spray-collisions) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-g-grid"></a>338 | [Turn the grid against a jet](recipes/sprays.md#spray-g-grid) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-device"></a>341 | [Describe a multi-hole injector by its holes](recipes/sprays.md#spray-device) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-device-surface"></a>343 | [Show your own injector STL](recipes/sprays.md#spray-device-surface) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="spray-child-size"></a>344 | [Pick the time step of a spray that atomizes at the nozzle](recipes/sprays.md#spray-child-size) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="wall-heat"></a>346 | [Write the wall heat flux, the heat transfer coefficient and the Nusselt number on the walls](recipes/energy.md#wall-heat) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="shared-install"></a>350 | [Install for all users of a Linux machine, several versions side by side](recipes/development.md#shared-install) | [Development: tests, CI and releases](recipes/development.md) |
| <a id="turbulent-flames"></a>351 | [Model a turbulent flame with the eddy dissipation concept or model](recipes/species.md#turbulent-flames) | [Species and reacting flows](recipes/species.md) |
| <a id="circuit-walls"></a>356 | [Put a circuit behind the walls of a flow case](recipes/circuits.md#circuit-walls) | [Water and steam circuits](recipes/circuits.md) |
| <a id="cut-wall-functions"></a>357 | [Run a turbulent flow with wall functions on a cut body](recipes/immersed.md#cut-wall-functions) | [Immersed bodies](recipes/immersed.md) |
| <a id="vof-phase-change"></a>358 | [Let a liquid evaporate or boil](recipes/multiphase.md#vof-phase-change) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="cut-cht"></a>359 | [Keep a cut body as a solid region (conjugate heat transfer)](recipes/immersed.md#cut-cht) | [Immersed bodies](recipes/immersed.md) |
| <a id="cut-patches"></a>360 | [Give a cut body inlets, outlets and a turning wall](recipes/immersed.md#cut-patches) | [Immersed bodies](recipes/immersed.md) |
| <a id="refine"></a>361 | [Refine the mesh near a body](recipes/immersed.md#refine) | [Immersed bodies](recipes/immersed.md) |
| <a id="spray-collision-post"></a>363 | [Let colliding drops bounce (Post outcomes)](recipes/sprays.md#spray-collision-post) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="two-fluid"></a>368 | [Put dispersed bubbles into a liquid (two-fluid model)](recipes/multiphase.md#two-fluid) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="spray-collision-cells"></a>369 | [Let the drops meet in collision cells of their own](recipes/sprays.md#spray-collision-cells) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="wall-boiling"></a>373 | [Boil a liquid at a heated wall (two-fluid wall boiling)](recipes/multiphase.md#wall-boiling) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="n-phase-two-fluid"></a>375 | [Bubbles of several sizes or kinds (N dispersed phases)](recipes/multiphase.md#n-phase-two-fluid) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="two-fluid-numerics-base"></a>375a | [Sharper fractions, virtual mass and restart in the two-fluid model](recipes/multiphase.md#two-fluid-numerics-base) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="two-fluid-blending"></a>375b | [Let a packed phase become the continuous one (blending)](recipes/multiphase.md#two-fluid-blending) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="two-fluid-phase-turbulence"></a>375c | [Give the bubbles their turbulence and every phase its own k](recipes/multiphase.md#two-fluid-phase-turbulence) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="periodic-cht"></a>379 | [Model one periodic module of a long exchanger: periodic pairs through fluids and solids, a developed temperature per fluid](recipes/energy.md#periodic-cht) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="radiation-gaps"></a>380 | [Couple radiation across gas gaps to a conjugate case (concentric pipes, enclosures, transparent or participating gas)](recipes/radiation.md#radiation-gaps) | [Thermal radiation](recipes/radiation.md) |
| <a id="line-by-line"></a>383 | [Compute a line-by-line reference: gas spectra, an exact slab, spectral Monte Carlo in a box](recipes/radiation.md#line-by-line) | [Thermal radiation](recipes/radiation.md) |
| <a id="radiation-cost"></a>384 | [Keep the cost of coupled radiation down: bundles from a target error, calls when the temperatures move](recipes/radiation.md#radiation-cost) | [Thermal radiation](recipes/radiation.md) |
| <a id="radiation-wsgg"></a>384a | [Let a gas of H₂O and CO₂ radiate by the weighted sum of grey gases](recipes/radiation.md#radiation-wsgg) | [Thermal radiation](recipes/radiation.md) |
| <a id="fsck-wsgg"></a>385 | [Make k-distribution tables, check FSCK in a slab and fit WSGG coefficients from line-by-line spectra](recipes/radiation.md#fsck-wsgg) | [Thermal radiation](recipes/radiation.md) |
| <a id="slw-albdf"></a>386 | [Make SLW tables (ALBDF) and check the SLW model in a slab from line-by-line spectra](recipes/radiation.md#slw-albdf) | [Thermal radiation](recipes/radiation.md) |
| <a id="kdist-tables"></a>387 | [Make FSCK and SLW look-up tables from line-by-line spectra](recipes/radiation.md#kdist-tables) | [Thermal radiation](recipes/radiation.md) |
| <a id="kdist-flow"></a>387a | [Let a gas radiate by an FSCK or SLW look-up table in a conjugate case](recipes/radiation.md#kdist-flow) | [Thermal radiation](recipes/radiation.md) |
| <a id="first-law"></a>387c | [Check the energy of a run in first-law form, per region and over the run](recipes/energy.md#first-law) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="reaction-heat"></a>387d | [See how much heat the reactions release, apart from heaters and radiation](recipes/energy.md#reaction-heat) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="mixture-enthalpy"></a>387e | [Close the energy balance of a reacting mixture, or get the old temperature form back](recipes/energy.md#mixture-enthalpy) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="kdist-hitemp"></a>387f | [Build FSCK and SLW tables of real flue gas from HITEMP and use them in a flow](recipes/radiation.md#kdist-hitemp) | [Thermal radiation](recipes/radiation.md) |
| <a id="stepping-api"></a>388a | [Drive the solver step by step from Python (stepping API)](recipes/python.md#stepping-api) | [Python](recipes/python.md) |
| <a id="correction-fields"></a>388b | [Give a turbulence model a correction field](recipes/turbulence.md#correction-fields) | [Turbulence models](recipes/turbulence.md) |
| <a id="dataset-export"></a>388c | [Export runs and studies as a learning dataset](recipes/python.md#dataset-export) | [Python](recipes/python.md) |
| <a id="field-inversion"></a>388d | [Find a correction field from measurements (ensemble Kalman inversion)](recipes/turbulence.md#field-inversion) | [Turbulence models](recipes/turbulence.md) |
| <a id="spray-condensation"></a>390a | [Dry humid air with a cold spray (condensation)](recipes/sprays.md#spray-condensation) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="fog-mixing"></a>390d | [Let fog form where humid gas meets cold air](recipes/fog.md#fog-mixing) | [Fog in the gas](recipes/fog.md) |
| <a id="topology-filters-recipe"></a>392a | [Make a topology search mesh-independent with a filter and projection](recipes/immersed.md#topology-filters-recipe) | [Immersed bodies](recipes/immersed.md) |
| <a id="topology-mma-recipe"></a>392b | [Use MMA in a topology search, or minimise the fluid volume at a pressure-drop limit](recipes/immersed.md#topology-mma-recipe) | [Immersed bodies](recipes/immersed.md) |
| <a id="topology-extrusion-recipe"></a>392c | [Design an extruded part, the same cross-section along an axis](recipes/immersed.md#topology-extrusion-recipe) | [Immersed bodies](recipes/immersed.md) |
| <a id="bench-suite"></a>393b | [Run the benchmark suite and send in your results](recipes/benchmarks.md#bench-suite) | [Kernel benchmark G1](recipes/benchmarks.md) |
| <a id="kdist-multigroup"></a>393c | [Use spectral groups when a hot gas radiates through cold gas (multi-group FSCK)](recipes/radiation.md#kdist-multigroup) | [Thermal radiation](recipes/radiation.md) |
| <a id="heat-pipe"></a>396 | [Model a heat pipe or a vapour chamber: wall, wick, vapour and the phase change between them](recipes/energy.md#heat-pipe) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="sugar-flash-dryer"></a>396c | [Dry wet solid particles: sugar crystals in a flash dryer](recipes/sprays.md#sugar-flash-dryer) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="sugar-spray-dryer"></a>396d | [Spray dry a sugar solution: shrinking shells and sticky wall deposits](recipes/sprays.md#sugar-spray-dryer) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="sugar-dryer-cooler-recipe"></a>396e | [Run the sugar dryer-cooler and draw its cutaway](recipes/applications.md#sugar-dryer-cooler-recipe) | [Engineering gallery](recipes/applications.md) |
| <a id="heat-pipe-report"></a>396f | [Read the heat pipe report: thermal resistance, equivalent conductivity, uniformity and the heat transport limits](recipes/energy.md#heat-pipe-report) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="heat-pipe-tilt"></a>396g | [Tilt a heat pipe: gravity on the wick, the hydrostatic head and the capillary limit against gravity](recipes/energy.md#heat-pipe-tilt) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="heat-pipe-dryout"></a>396h | [Let a heat pipe dry out: a drained wick, the dry share of the wick surface and the saturation field](recipes/energy.md#heat-pipe-dryout) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="heat-pipe-boiling"></a>396i | [Check the boiling limit of a heat pipe: the nucleation radius, the wall superheat and the face that decides it](recipes/energy.md#heat-pipe-boiling) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-compressible"></a>397c | [Let the density of a gas follow the local pressure: sound waves and a gas that stores an inflow (all-speed compressible form)](recipes/energy.md#all-speed-compressible) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-coupled"></a>397d | [Run a steady compressible flow with the coupled algorithm (a gas with a large pressure ratio at low speed)](recipes/energy.md#all-speed-coupled) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-total-energy"></a>397e | [Let compression heat a gas: what the total energy of the all-speed form does, and how to check it](recipes/energy.md#all-speed-total-energy) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-boundaries"></a>397g | [Set the boundaries of a compressible flow: a total state at the inlet, a mass flow, a back pressure, open ends that let sound out](recipes/energy.md#all-speed-boundaries) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-shock-flux"></a>397h | [Compute a flow with shocks: the hybrid flux, a shock tube against its exact solution, and time steps that converge](recipes/energy.md#all-speed-shock-flux) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-supersonic-inflow"></a>397i | [Set up a supersonic inflow: a wedge and an expansion corner against their exact solutions, and the pressure solve at supersonic speed](recipes/energy.md#all-speed-supersonic-inflow) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-moving-mesh"></a>397j | [Run a compressible gas on a moving mesh: pistons, the work of a moving wall in the first law, and what a piston that starts at once leaves behind](recipes/energy.md#all-speed-moving-mesh) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-vessel"></a>397k | [Continue a compressible run from a restart file, start time steps from a steady solution, and check a blow-down against its exact law](recipes/energy.md#all-speed-vessel) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-ranks"></a>397l | [Run a compressible flow on several ranks, continue it on another number of ranks, and check that it gives the bits of one rank](recipes/energy.md#all-speed-ranks) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-real-gas"></a>397m | [Compute a gas at high pressure as a real gas: a cubic equation of state in the all-speed form, and how to check it against its exact solutions](recipes/energy.md#all-speed-real-gas) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-own-pressure-solves"></a>397n | [Leave the pressure solve of a compressible flow to the solver, read what it chose, and compare a GPU run with the CPU](recipes/energy.md#all-speed-own-pressure-solves) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="monitors"></a>402 | [Follow quantities of your own while a run goes](recipes/runs.md#monitors) | [Run control and health](recipes/runs.md) |
| <a id="all-speed-species"></a>403a | [Compute a compressible flow of several gases, or one that reacts: hydrogen and air in the all-speed form, and how to check it](recipes/energy.md#all-speed-species) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-turbulence"></a>403b | [Compute a turbulent flow with sound speed and shocks: a RANS model in the all-speed form, and the mesh a curved wall needs](recipes/energy.md#all-speed-turbulence) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="all-speed-jet-start"></a>403d | [Start a strong jet or any steady compressible flow from rest: the pseudo-time step per cell, the limits, start fields as expressions, and what to do when a run still fails](recipes/energy.md#all-speed-jet-start) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="low-mach-contact"></a>403g | [Check that a species mixture of variable density carries a contact cleanly: a moving hydrogen–air contact in the low-Mach form](recipes/energy.md#low-mach-contact) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="start-from-coarse"></a>403h | [Start a fine mesh from a run on a coarser one: the conservative hand-over of the fields, and the start of a strong jet on a fine mesh](recipes/energy.md#start-from-coarse) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="fuel-surrogate"></a>406d | [Write a solid fuel as a gas and the gas at the surface of a bed](recipes/species.md#fuel-surrogate) | [Species and reacting flows](recipes/species.md) |
| <a id="fuel-gas-mechanisms"></a>406e | [Compare global mechanisms with a detailed one over furnace conditions](recipes/species.md#fuel-gas-mechanisms) | [Species and reacting flows](recipes/species.md) |
| <a id="furnace-reacting"></a>406g | [Burn the gas of a solid fuel in a staged furnace](recipes/species.md#furnace-reacting) | [Species and reacting flows](recipes/species.md) |
| <a id="volume-sources"></a>406h | [Put mass, species, heat and momentum into a part of the domain, and book every part of it](recipes/energy.md#volume-sources) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="fuel-particle"></a>406k | [Follow one solid fuel particle as it dries, releases its volatiles and burns its char](recipes/species.md#fuel-particle) | [Species and reacting flows](recipes/species.md) |
| <a id="bed-reduced"></a>406o | [Hold a fluidized bed at its preset temperature and couple it to the freeboard](recipes/species.md#bed-reduced) | [Species and reacting flows](recipes/species.md) |
| <a id="radiation-single-fluid"></a>406r | [Let the gas of a case without solid regions radiate: walls with their emissivity and thermal condition](recipes/radiation.md#radiation-single-fluid) | [Thermal radiation](recipes/radiation.md) |
| <a id="radiation-local-wsgg"></a>406s | [Let WSGG follow the local H₂O and CO₂ of every cell](recipes/radiation.md#radiation-local-wsgg) | [Thermal radiation](recipes/radiation.md) |
| <a id="furnace-radiation"></a>406t | [Let a reacting furnace radiate to its walls](recipes/radiation.md#furnace-radiation) | [Thermal radiation](recipes/radiation.md) |
| <a id="fuel-gas-refit"></a>406u | [Use our CO burnout fit, or fit a global mechanism to a detailed one](recipes/species.md#fuel-gas-refit) | [Species and reacting flows](recipes/species.md) |
| <a id="two-fluid-energy"></a>407b | [Give every phase its temperature, let gas expand and water flash](recipes/multiphase.md#two-fluid-energy) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="two-fluid-cavitation"></a>407c | [Let a liquid cavitate (two-fluid model)](recipes/multiphase.md#two-fluid-cavitation) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="two-fluid-cavitation-venturi"></a>407m | [Cavitate a venturi and compare the void with X-ray data](recipes/multiphase.md#two-fluid-cavitation-venturi) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="two-fluid-cavitation-cryogen"></a>407n | [Cavitate liquid nitrogen, and keep dense vapour clouds running](recipes/multiphase.md#two-fluid-cavitation-cryogen) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="porous-storage-3d"></a>407p | [Charge a honeycomb heat store: developing flow per brick, storage outputs, housing, frozen flow](recipes/porous.md#porous-storage-3d) | [Porous regions](recipes/porous.md) |
| <a id="fog-nuclei"></a>407x | [Let fog form on condensation nuclei](recipes/fog.md#fog-nuclei) | [Fog in the gas](recipes/fog.md) |
| <a id="fog-turbulence"></a>407y | [Let fog nucleate in the fluctuations of turbulent mixing](recipes/fog.md#fog-turbulence) | [Fog in the gas](recipes/fog.md) |
| <a id="fog-optics"></a>407z | [Let fog absorb and scatter thermal radiation, and see its visibility](recipes/fog.md#fog-optics) | [Fog in the gas](recipes/fog.md) |
| <a id="multigrid-setup-check"></a>416 | [Check the multigrid setup against main: same bits, setup time](recipes/gpu.md#multigrid-setup-check) | [GPU runs](recipes/gpu.md) |
| <a id="relief-valve-body"></a>417 | [Put a body on a spring law and run it under a load, without flow](recipes/moving-solids.md#relief-valve-body) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="multigrid-refresh-check"></a>418 | [Refresh the multigrid values instead of a full setup, and check it](recipes/gpu.md#multigrid-refresh-check) | [GPU runs](recipes/gpu.md) |
| <a id="relief-valve-flow"></a>419 | [Let the flow move a body on its spring: morphing, seal and the plate's force](recipes/moving-solids.md#relief-valve-flow) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="relief-valve-deflagration"></a>421 | [Burn hydrogen in a vented container: the flame-speed deflagration and a plate with its spring's mass](recipes/moving-solids.md#relief-valve-deflagration) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="gpu-multigrid-refresh-check"></a>423 | [Check the multigrid refresh on the GPU: device = host, time per cell](recipes/gpu.md#gpu-multigrid-refresh-check) | [GPU runs](recipes/gpu.md) |
| <a id="relief-valve-block-mesh"></a>424 | [Move a relief plate on a block grid: one topology, the smoother during the run, sliding walls](recipes/moving-solids.md#relief-valve-block-mesh) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="periodic-sector"></a>425 | [Compute one sector of a part that repeats round an axis](recipes/boundary-conditions.md#periodic-sector) | [Boundary conditions](recipes/boundary-conditions.md) |
| <a id="periodic-sector-axis"></a>426 | [Compute a sector that reaches its axis](recipes/boundary-conditions.md#periodic-sector-axis) | [Boundary conditions](recipes/boundary-conditions.md) |
| <a id="relief-valve-gpu"></a>430 | [Run a body that moves the mesh on a GPU, and see where the time goes](recipes/moving-solids.md#relief-valve-gpu) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="gpu-sweep"></a>431 | [Find where a run goes through the host, and sweep every model on CPU and GPU](recipes/gpu.md#gpu-sweep) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g1a-check"></a>434 | [Compare the host copies before and after a change](recipes/gpu.md#gpu-g1a-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g1b-check"></a>435 | [Check the all-speed solver on the GPU: same bits, fewer copies](recipes/gpu.md#gpu-g1b-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g1c-check"></a>438 | [Compare a GPU run before and after a change on one card](recipes/gpu.md#gpu-g1c-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g1d-check"></a>440 | [Check the total-energy source on the GPU: same bits, fewer copies](recipes/gpu.md#gpu-g1d-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g2-check"></a>442 | [Check the energy assembly on the GPU: same bits, fewer copies](recipes/gpu.md#gpu-g2-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g9-check"></a>444 | [Run a porous matrix of its own temperature or a turned periodic pair on the GPU](recipes/gpu.md#gpu-g9-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g7-check"></a>445 | [Run stiff chemistry on the GPU: all-speed reactors and balanced splitting](recipes/gpu.md#gpu-g7-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g3-check"></a>446 | [Check a moving mesh on the GPU: same bits, fewer copies, no kernel reload](recipes/gpu.md#gpu-g3-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g5-check"></a>447 | [Run coupled radiation on the GPU, and check it: same bits, time of the calls](recipes/gpu.md#gpu-g5-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-multigrid-staged-check"></a>448 | [Check the multigrid full setup on the GPU: before and after, device = host](recipes/gpu.md#gpu-multigrid-staged-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g6-check"></a>449 | [Check the LES add-ons on the GPU: same bits, fewer copies](recipes/gpu.md#gpu-g6-check) | [GPU runs](recipes/gpu.md) |
| <a id="fog-compressible"></a>450 | [Let steam or humid air condense in a supersonic nozzle](recipes/fog.md#fog-compressible) | [Fog in the gas](recipes/fog.md) |
| <a id="gpu-g8-check"></a>451 | [Check a spray run on the GPU: same bits, fewer copies, the host share of the parcels](recipes/gpu.md#gpu-g8-check) | [GPU runs](recipes/gpu.md) |
| <a id="piston-first-law"></a>453 | [Read the work of a piston and the internal energy in the first law of a closed gas](recipes/moving-solids.md#piston-first-law) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="two-fluid-cavitation-thermal"></a>454 | [Cavitate liquid hydrogen, and set up a cryogenic cavity run](recipes/multiphase.md#two-fluid-cavitation-thermal) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="gpu-g8-parcels-check"></a>455 | [Check the parcel kernel of a spray: same bits as the host tracker, the parcels on the device](recipes/gpu.md#gpu-g8-parcels-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g5-emission-check"></a>457 | [Compare the emission of the radiation bundles on the device and on the host](recipes/gpu.md#gpu-g5-emission-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g8-dispersion-check"></a>460 | [Check the dispersion of the parcels in the kernel: same bits, the eddies on the device](recipes/gpu.md#gpu-g8-dispersion-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-g8-evaporation-check"></a>461 | [Check evaporating drops in the parcel kernel: same bits, the tracks on the device](recipes/gpu.md#gpu-g8-evaporation-check) | [GPU runs](recipes/gpu.md) |
| <a id="gpu-heat-pipe-loops-check"></a>464 | [Check the host loops of a heat pipe on the GPU: before and after](recipes/gpu.md#gpu-heat-pipe-loops-check) | [GPU runs](recipes/gpu.md) |
| <a id="vof-restart-periodic"></a>470 | [Make a two-fluid layer periodic, stop the run and go on](recipes/multiphase.md#vof-restart-periodic) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="sph-run"></a>471 | [Run a liquid as particles](recipes/particles.md#sph-run) | [Particles without a mesh](recipes/particles.md) |
| <a id="vof-ranks"></a>472 | [Run two fluids and buoyant flows on several ranks](recipes/multiphase.md#vof-ranks) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="vof-moving-mesh"></a>479 | [Move the walls of a two-fluid case: a piston, a wave maker, a shaken tank](recipes/multiphase.md#vof-moving-mesh) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="les-numerics"></a>479a | [Run a transient flow with low numerical dissipation](recipes/les.md#les-numerics) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-subgrid"></a>479b | [Run a large-eddy simulation with a subgrid model](recipes/les.md#les-subgrid) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-statistics"></a>479c | [Average an LES over its homogeneous directions](recipes/les.md#les-statistics) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-hybrid"></a>479d | [Run a hybrid RANS-LES on k-ω SST](recipes/les.md#les-hybrid) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-inflow"></a>479e | [Feed turbulence into an LES through a velocity inlet](recipes/les.md#les-inflow) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-wall-model"></a>479f | [Run a wall-modelled LES on a mesh that does not resolve the wall layer](recipes/les.md#les-wall-model) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-time"></a>479g | [Take explicit Runge–Kutta steps instead of Crank–Nicolson](recipes/les.md#les-time) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-tjunction"></a>479h | [Run an LES of thermal mixing in a pipe junction](recipes/les.md#les-tjunction) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-blend"></a>479i | [Keep an LES on polyhedra stable without damping it everywhere](recipes/les.md#les-blend) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-thermal-wall"></a>479j | [Get the wall heat flux of a wall-modelled LES right, also at high Pr](recipes/les.md#les-thermal-wall) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-ranks"></a>479k | [Run an LES on ranks](recipes/les.md#les-ranks) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-imex"></a>479l | [Take Runge–Kutta steps on a wall-resolved mesh](recipes/les.md#les-imex) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-jet"></a>479m | [Run an LES of a free jet fed by synthetic turbulence](recipes/les.md#les-jet) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-ranks-periodic"></a>479n | [Run a periodic channel on ranks](recipes/les.md#les-ranks-periodic) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-dynamic"></a>479o | [Let the subgrid model find its own coefficient](recipes/les.md#les-dynamic) | [Large-eddy simulation](recipes/les.md) |
| <a id="les-grey-area"></a>479p | [Let a DDES shear layer become turbulent early](recipes/les.md#les-grey-area) | [Large-eddy simulation](recipes/les.md) |
| <a id="vof-turbulence"></a>480 | [Give a two-fluid case a turbulence model](recipes/multiphase.md#vof-turbulence) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="vof-contact-angle"></a>481 | [Give a wall a contact angle: a drop that spreads or jumps off](recipes/multiphase.md#vof-contact-angle) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="vof-immersed-bodies"></a>482 | [Put a body into a two-fluid case without a body-fitted mesh](recipes/multiphase.md#vof-immersed-bodies) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="vof-scalars"></a>483 | [Carry a dye or another scalar with two fluids](recipes/multiphase.md#vof-scalars) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="vof-rotating-zones"></a>484 | [Stir two fluids: rotating zones and sliding meshes](recipes/multiphase.md#vof-rotating-zones) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="sph-refine"></a>497 | [Put fine particles where they are needed](recipes/particles.md#sph-refine) | [Particles without a mesh](recipes/particles.md) |
| <a id="sph-gear"></a>499a | [Get the churning torque of a gear](recipes/particles.md#sph-gear) | [Particles without a mesh](recipes/particles.md) |
| <a id="sph-in-a-flow"></a>499b | [Put particles into a finite-volume flow](recipes/particles.md#sph-in-a-flow) | [Particles without a mesh](recipes/particles.md) |
| <a id="sph-gear-check"></a>501 | [Check the torque of a gear against a measured one, on a GPU](recipes/particles.md#sph-gear-check) | [Particles without a mesh](recipes/particles.md) |
| <a id="injector-nozzle-handover"></a>502 | [From the hole of an injector to its spray](recipes/multiphase.md#injector-nozzle-handover) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="fog-drift"></a>504 | [Let fog droplets merge, settle and deposit on the walls](recipes/fog.md#fog-drift) | [Fog in the gas](recipes/fog.md) |
| <a id="les-vof"></a>507 | [Run a large-eddy simulation of two fluids](recipes/les.md#les-vof) | [Large-eddy simulation](recipes/les.md) |
| <a id="latent-heat"></a>508 | [Let a material melt or freeze](recipes/melting.md#latent-heat) | [Melting and solidification](recipes/melting.md) |
| <a id="finned-tube-gap"></a>509 | [Compare finned tubes in a heated gap: heat captured, plate temperature and pressure drop of one unit of a row](recipes/energy.md#finned-tube-gap) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="melting-flow"></a>510 | [Melt that flows past its solid](recipes/melting.md#melting-flow) | [Melting and solidification](recipes/melting.md) |
| <a id="printed-heat-sink"></a>511 | [Set a heat sink against a measured thermal resistance](recipes/energy.md#printed-heat-sink) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="melting-sharp-front"></a>512 | [A sharper front for water and other pure substances](recipes/melting.md#melting-sharp-front) | [Melting and solidification](recipes/melting.md) |
| <a id="melting-surface"></a>514 | [Freezing that lifts the surface](recipes/melting.md#melting-surface) | [Melting and solidification](recipes/melting.md) |
| <a id="structure-solidification"></a>515 | [Compute the residual stress of a part that freezes](recipes/structure.md#structure-solidification) | [Structures](recipes/structure.md) |
| <a id="ice-water"></a>516 | [Ice and water near 4 °C: tanks, pipes, stores](recipes/melting.md#ice-water) | [Melting and solidification](recipes/melting.md) |
| <a id="melt-viscosity"></a>519 | [Give a melt its viscosity law](recipes/plastics.md#melt-viscosity) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="sph-disc"></a>521 | [Get the friction of a turning wall](recipes/particles.md#sph-disc) | [Particles without a mesh](recipes/particles.md) |
| <a id="les-vof-closures"></a>522 | [Choose the closures of two fluids for your mesh, and prove the choice](recipes/les.md#les-vof-closures) | [Large-eddy simulation](recipes/les.md) |
| <a id="fog-vapours"></a>523 | [Let another vapour condense, or make fog in a reacting gas](recipes/fog.md#fog-vapours) | [Fog in the gas](recipes/fog.md) |
| <a id="mach-disk"></a>524 | [Compute an under-expanded jet with its Mach disk: mesh, still air around it, shock sensor](recipes/energy.md#mach-disk) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="gas-benchmarks"></a>525 | [Compare the gas models on an enclosure with prescribed temperature and H₂O/CO₂](recipes/radiation.md#gas-benchmarks) | [Thermal radiation](recipes/radiation.md) |
| <a id="two-fluid-face-force"></a>526 | [Keep the layers of two phases still (face-based pressure force)](recipes/multiphase.md#two-fluid-face-force) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="spray-dense"></a>527 | [Let a dense spray take its room and spread its exchange](recipes/sprays.md#spray-dense) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="quickstart-t-junction"></a>528 | [Take a pipe junction from its STL to a turbulent flow with heat](recipes/energy.md#quickstart-t-junction) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="structure-coupling"></a>529 | [Let the flow bend an elastic structure: a reed, a flag, a flexible wall](recipes/moving-solids.md#structure-coupling) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="relief-valve-detonation"></a>530 | [Run a detonation or a blast wave on the explicit path](recipes/moving-solids.md#relief-valve-detonation) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="relief-valve-flame-to-detonation"></a>531 | [Let a flame turn into a detonation](recipes/moving-solids.md#relief-valve-flame-to-detonation) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="coil-spring"></a>532 | [Get the force curve of a coil spring from its wire](recipes/structure.md#coil-spring) | [Structures](recipes/structure.md) |
| <a id="relief-valve-3d"></a>533 | [Take a relief valve to three dimensions](recipes/moving-solids.md#relief-valve-3d) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="region-models"></a>534 | [Make one fluid region laminar beside a turbulent one, and give a region its own turbulent Prandtl number](recipes/energy.md#region-models) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="settings-search"></a>535 | [Search the solver settings of a case](recipes/runs.md#settings-search) | [Run control and health](recipes/runs.md) |
| <a id="far-field"></a>536 | [Close a box in the open air with a far field](recipes/energy.md#far-field) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="adjoint-derivatives"></a>537 | [Get the derivatives of a pressure drop or a force](recipes/adjoint.md#adjoint-derivatives) | [Adjoint](recipes/adjoint.md) |
| <a id="reacting-afterburner"></a>538 | [Burn fuel in a duct with a supersonic nozzle: an afterburner, a ramjet, a burner with a choked exit](recipes/species.md#reacting-afterburner) | [Species and reacting flows](recipes/species.md) |
| <a id="water-hammer"></a>539 | [Run a water hammer, and put a vessel behind an outlet](recipes/energy.md#water-hammer) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="real-gas-mixture"></a>540 | [Give a species mixture a real-gas equation of state](recipes/species.md#real-gas-mixture) | [Species and reacting flows](recipes/species.md) |
| <a id="closed-parts"></a>541 | [Seal a gas or a liquid between solids beside other fluids, with its own gravity and pressure](recipes/energy.md#closed-parts) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="exchanger"></a>543 | [Part two fluids by a thin wall without cells, and get duty, effectiveness, NTU and UA](recipes/energy.md#exchanger) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="mould-filling"></a>544 | [Fill a mould with a melt](recipes/plastics.md#mould-filling) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="spray-a-validation"></a>545 | [Set up a diesel spray and compare it with measurements](recipes/sprays.md#spray-a-validation) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="weld-lines-short-shots"></a>547 | [Fill at a given pressure; find weld lines, air traps and short shots](recipes/plastics.md#weld-lines-short-shots) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="tube-fin-cell"></a>548 | [Model one cell of a tube-and-fin exchanger, and get the fin efficiency](recipes/energy.md#tube-fin-cell) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="sugar-fluid-bed"></a>549 | [Fluidise a bed of particles: a sugar dryer-cooler (MP-PIC)](recipes/sprays.md#sugar-fluid-bed) | [Lagrangian sprays](recipes/sprays.md) |
| <a id="run-timing"></a>550 | [Find out why a run is slow, and make it faster](recipes/runs.md#run-timing) | [Run control and health](recipes/runs.md) |
| <a id="two-fluid-rotating-zone"></a>551 | [Bubbles in a rotating zone](recipes/multiphase.md#two-fluid-rotating-zone) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="exhaust-valve"></a>552 | [Compute the flow through a poppet valve, at a fixed lift and while it opens](recipes/energy.md#exhaust-valve) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="sph-gear-second-rig"></a>553 | [Check a wheel and a pair of gears against a second measured rig](recipes/particles.md#sph-gear-second-rig) | [Particles without a mesh](recipes/particles.md) |
| <a id="cavitation-erosion"></a>554 | [Where a cavitating flow erodes its walls](recipes/multiphase.md#cavitation-erosion) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="packing-holding"></a>555 | [Pack and hold: give the melt its pvT law](recipes/plastics.md#packing-holding) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="sph-two-fluids"></a>556 | [Put air or a second liquid into a particle run](recipes/particles.md#sph-two-fluids) | [Particles without a mesh](recipes/particles.md) |
| <a id="refine-by-result"></a>557 | [Refine a hexahedral mesh where a finished run asks for it](recipes/meshes.md#refine-by-result) | [Meshes](recipes/meshes.md) |
| <a id="cavitation-nuclei"></a>558 | [Follow the nuclei of cavitation one by one](recipes/multiphase.md#cavitation-nuclei) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="crystallisation"></a>560 | [Let the melt crystallise](recipes/plastics.md#crystallisation) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="cavitating-propeller"></a>561 | [Let a propeller cavitate](recipes/multiphase.md#cavitating-propeller) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="mould-cycle"></a>562 | [Run whole cycles: the mould, its coolant, the ejection](recipes/plastics.md#mould-cycle) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="moulding-stress"></a>564 | [Get the stress, the shrinkage and the warpage of the part](recipes/plastics.md#moulding-stress) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="fibre-orientation"></a>566 | [Follow the orientation of short fibres](recipes/plastics.md#fibre-orientation) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="fibre-warpage"></a>568 | [Find out whether a fibre-filled part buckles when it cools](recipes/plastics.md#fibre-warpage) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="fog-towers"></a>569 | [Predict the visible plume of a cooling tower or stack](recipes/fog.md#fog-towers) | [Fog in the gas](recipes/fog.md) |
| <a id="sph-surface-tension"></a>571 | [Give a liquid its surface tension and a wall its contact angle](recipes/particles.md#sph-surface-tension) | [Particles without a mesh](recipes/particles.md) |
| <a id="cure"></a>572 | [Cure a thermoset, a rubber or a casting resin in its mould](recipes/plastics.md#cure) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="sph-speed"></a>576 | [See where the time of a particle run goes, and keep its numbers when you make it faster](recipes/particles.md#sph-speed) | [Particles without a mesh](recipes/particles.md) |
| <a id="sph-reference-density"></a>580 | [Keep the waves in a full tank of two fluids: a reference density and a shaken start](recipes/particles.md#sph-reference-density) | [Particles without a mesh](recipes/particles.md) |
| <a id="casting"></a>584 | [Freeze a casting: alloy, mould gap, hot spots](recipes/melting.md#casting) | [Melting and solidification](recipes/melting.md) |
| <a id="container-hero-video"></a>588 | [Render a run of the loaded container as a video](recipes/moving-solids.md#container-hero-video) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="surface-repair"></a>589 | [Repair a broken STL surface](recipes/immersed.md#surface-repair) | [Immersed bodies](recipes/immersed.md) |
| <a id="measured-moulding"></a>590 | [Compare a moulding with cavity transducers and measured stress](recipes/plastics.md#measured-moulding) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="segregation"></a>592 | [Let the melt carry the solute: segregation](recipes/melting.md#segregation) | [Melting and solidification](recipes/melting.md) |
| <a id="engine-valve-closure"></a>593 | [Close and open a valve during a run](recipes/moving-solids.md#engine-valve-closure) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="microstructure"></a>594 | [Get arm spacing, grain size and the risk of hot tears](recipes/melting.md#microstructure) | [Melting and solidification](recipes/melting.md) |
| <a id="step-body"></a>595 | [Put a STEP part or a MurmelCraft surface file into the flow](recipes/immersed.md#step-body) | [Immersed bodies](recipes/immersed.md) |
| <a id="sph-gas-surface"></a>596 | [Give a liquid its surface tension against a gas](recipes/particles.md#sph-gas-surface) | [Particles without a mesh](recipes/particles.md) |
| <a id="melt-pool"></a>597 | [Size the melt pool of a laser track](recipes/melting.md#melt-pool) | [Melting and solidification](recipes/melting.md) |
| <a id="continuous-casting"></a>598 | [Draw a strand: continuous casting](recipes/melting.md#continuous-casting) | [Melting and solidification](recipes/melting.md) |
| <a id="gas-assist"></a>599 | [Blow gas into a melt and read the skin](recipes/plastics.md#gas-assist) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="resin-infusion"></a>600 | [Find where the resin leaves dry fibres](recipes/plastics.md#resin-infusion) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="sharp-edged-orifice"></a>601 | [Compute the flow through a sharp-edged orifice or slot](recipes/energy.md#sharp-edged-orifice) | [Energy equation and heat transfer](recipes/energy.md) |
| <a id="two-melts"></a>602 | [See how far a core melt runs](recipes/plastics.md#two-melts) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="compression-moulding"></a>603 | [Press a charge and read the force](recipes/plastics.md#compression-moulding) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="foam-moulding"></a>604 | [Let a melt foam](recipes/plastics.md#foam-moulding) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="casting-stress"></a>605 | [Get the stress of a cast strand](recipes/melting.md#casting-stress) | [Melting and solidification](recipes/melting.md) |
| <a id="engine-crank-angle"></a>606 | [Run, estimate and report an engine in degrees of crank angle](recipes/moving-solids.md#engine-crank-angle) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="engine-blowdown"></a>610 | [Blow a cylinder down through an opening valve, and run a gas of any speed through mesh changes](recipes/moving-solids.md#engine-blowdown) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="engine-measurements"></a>611 | [Hold an engine flow against a measurement: tumble in a square chamber, jet around a fixed valve](recipes/moving-solids.md#engine-measurements) | [Moving meshes and solids](recipes/moving-solids.md) |
| <a id="dye-mixing"></a>633 | [Measure how long it takes to mix something](recipes/runs.md#dye-mixing) | [Run control and health](recipes/runs.md) |
| <a id="first-mesh"></a>636 | [Build from source, make a small mesh and check it with VTK](recipes/meshes.md#first-mesh) | [Meshes](recipes/meshes.md) |
| <a id="immersed-layers"></a>639 | [Grow boundary-fitted layers on a body](recipes/immersed.md#immersed-layers) | [Immersed bodies](recipes/immersed.md) |
| <a id="immersed-layers-y-plus"></a>640 | [Let the solver find the first layer height from y⁺](recipes/immersed.md#immersed-layers-y-plus) | [Immersed bodies](recipes/immersed.md) |
| <a id="immersed-layers-solid"></a>643 | [Cool a solid body in boundary-fitted layers (conjugate heat transfer)](recipes/immersed.md#immersed-layers-solid) | [Immersed bodies](recipes/immersed.md) |
| <a id="graded-box"></a>656 | [Make the box mesh fine at the body without splitting cells](recipes/immersed.md#graded-box) | [Immersed bodies](recipes/immersed.md) |
| <a id="sph-nozzles"></a>666 | [Pour a liquid out of nozzles](recipes/particles.md#sph-nozzles) | [Particles without a mesh](recipes/particles.md) |
| <a id="pour-both-solvers"></a>670 | [Pour a liquid onto a surface with both solvers](recipes/particles.md#pour-both-solvers) | [Particles without a mesh](recipes/particles.md) |
| <a id="sph-wall-loads"></a>671 | [See what a wall feels: push, suction and friction on its parts, the empty spaces, the angular momentum](recipes/particles.md#sph-wall-loads) | [Particles without a mesh](recipes/particles.md) |
| <a id="sph-flow-laws"></a>672 | [Give particles a flow law: pastes, and liquids that thin](recipes/particles.md#sph-flow-laws) | [Particles without a mesh](recipes/particles.md) |
| <a id="sph-temperature"></a>674 | [Give particles a temperature: a cold plate, air, friction](recipes/particles.md#sph-temperature) | [Particles without a mesh](recipes/particles.md) |
| <a id="paste-laws"></a>676 | [Set up a paste with a yield stress, and press it](recipes/plastics.md#paste-laws) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="vof-nozzles"></a>678 | [Pour a thick liquid out of a nozzle that stands in the mesh](recipes/multiphase.md#vof-nozzles) | [Two fluids (volume of fluid)](recipes/multiphase.md) |
| <a id="pour-honey-paste"></a>679 | [Pour honey or cement paste onto a surface of your own](recipes/particles.md#pour-honey-paste) | [Particles without a mesh](recipes/particles.md) |
| <a id="paste-slip"></a>685 | [Let a paste slide along a wall](recipes/plastics.md#paste-slip) | [Plastics: melts and moulding](recipes/plastics.md) |
| <a id="sph-wall-slip"></a>687 | [Let a thick liquid slide along a wall](recipes/particles.md#sph-wall-slip) | [Particles without a mesh](recipes/particles.md) |
| <a id="particle-film"></a>695 | [Choose the settings of a particle run for a film](recipes/particles.md#particle-film) | [Particles without a mesh](recipes/particles.md) |
| <a id="vane-row"></a>698 | [Optimise a shape or a position with your own mesher](recipes/runs.md#vane-row) | [Run control and health](recipes/runs.md) |

## Adding a feature

Every feature ships with a gallery example, case files and a recipe (D18,
as in PyAeroFlow); see [CONTRIBUTING.md](../CONTRIBUTING.md). Put the recipe on the topic page that fits, or start a new page when a new physics or topic begins. Number it with its pull request (a second recipe of the same pull request gets a letter: 54b), give it an `<a id>` anchor and a line in that page's table of contents, and name the case-file keys it uses. The two tables above are regenerated after the merge (`python -m tools.docs.indexes`); pull requests leave them alone. A new topic page also needs a row in the first table.
