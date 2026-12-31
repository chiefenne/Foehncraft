# Changelog

## Unreleased

- **Liquids as particles: the gear case is a measured rig, with a check for a GPU.** `gear_in_oil.toml` is now the rig of Changenet & Velex (2008) itself, so the fit of its measured churning torques holds for the case as it is: 0.28 N m at 1000 rpm and 0.74 N m at 3000 rpm. `python3 tools/check/sph_gear.py` runs it on a GPU with particles of 2, 1 and 0.5 mm at the teeth for up to a second, goes on from the restart file of a run that was stopped, and judges the torque against the fit. **The check is not met yet:** with 1 mm the torque is 56 % low at 1000 rpm and 45 % low at 3000 rpm. The start with fine zones no longer makes every wall twice as fine when `[sph] growth` is above 0.1. A particle that gets into a wall can no longer build up pressure without end: it is moved out, and no longer leaves at more than the speed of sound, which stopped the 1 mm run at 1000 rpm after 0.43 s. The forces no longer see more tension than `[fluid] tension` allows, which hurled single particles away and stopped the run at 3000 rpm after 0.27 s. Recipe 501.
- **Liquids as particles: a second measured gear rig, with a wheel and a pair of gears.** `gear_fzg_wheel.toml` and `gear_fzg_pair.toml` are the no-load loss rig of the FZG in Munich with its type C gears, as H. Liu measured it (TU München 2025): a wheel of 24 teeth and the pair with its pinion of 16 teeth in a housing of 268 x 180 x 56 mm (D515). `python3 tools/check/sph_gear_fzg.py` runs the wheel at 10 to 40 m/s and the pair at 10 to 30 m/s on a GPU, goes on from the restart file of a run that was stopped, and passes when the loss torque lies within 0.1 N m of the measured churning torque, the accuracy of the rig's torque sensor, and rises with the speed. `tools/mesh/spur_gear_stl.py` writes gears with a profile shift and shortened tips, turned, moved and scaled, so that the two gears of a pair mesh with a gap for the particles. The rig is not met: on a GPU with 2 mm at the teeth the torque is too high by 0.08 to 0.41 N m, and 1 mm does not cure it (the wheel at 20 m/s 0.249 N m against 0.040 N m measured). Do not take the losses of gears from the particle solver. Gallery 553, recipe 553.
- **Liquids as particles: several fluids, air among them.** A particle case can name further fluids (`[fluids.<name>]` with density and viscosity) and say which fluid a `[[fill]]` holds; where two fills overlap, the later one holds its fluid. Every particle carries its fluid, all with the speed of sound of the run, and two fluids meet with the pressure and the velocity that their densities weigh (Rezavand, Zhang & Hu 2020), on the CPU and with the GPU kernels, with several sizes and in restart files (D516). Water under air and under oil stays at rest within 0.33 and 0.96 % of the hydrostatic pressure, water sloshes under air within 1.4 % of the period of the linear theory and keeps 88 % of its height over a period (89 % without the air), and the gear in oil with air around it (219 000 particles instead of 72 000) has 12 % more torque over its second turn than with the oil alone. Limits: a gas has to lie on top of the liquid, because under a pressure of more than about a tenth of its ρ c₀² its particles are hurled about; a gas bears no tension and leaves a gap where it is stretched; air that a body shuts in against the liquid breaks out at many times the speed of the body (single particles at 49 m/s in two turns of the gear, where the run stops at 130 m/s); under a second fluid of similar weight the waves lose height (28 % in a period under a gas a fifth as heavy as the water), which a later stage cures. A flow case with particles of several fluids is refused. No GPU has run several fluids yet. New cases `two_layers.toml`, `sloshing_two_fluids.toml`, `gear_in_oil_and_air.toml`, check command `python3 tools/check/sph_fluids.py`. Gallery 556, recipe 556.
- **Liquids as particles: surface tension and wetting.** A liquid of the particle solver has a surface tension (`surface_tension` of `[fluid]`, N/m): the pressure of the tension times the curvature on its free surface (continuum surface force, Brackbill, Kothe & Zemach 1992; with particles Morris 2000), with the curvature from a least-squares fit over the first row of particles, on the CPU and with the GPU kernels (D517). A `[[wall]]` has a `contact_angle` and a `contact_hysteresis`: the surface meets the wall at the advancing or the receding angle by the motion of its edge, which holds a drop in its place, and pulls at the wall with the tension along itself. `stretch` of a `[[fill]]` sets a drop swinging. A drop of water of 1 mm radius at rest has 71.3 Pa inside where 72.0 are exact and swings with a period 0.8 % longer than that of Rayleigh (1879) with 40 particles over its radius (4.1 % with 20; a ball in 3D 6.4 % with 10 and 2.5 % with 32); drops set down on walls of 60°, 90° and 120° come to rest at 60.8°, 87.3° and 122.5° in 2D and at 62.1° and 122.6° in 3D. One check command, `python3 tools/check/sph_tension.py` (13 steps, 5 minutes), cases `drop_swings.toml`, `drop_swings_3d.toml`, `drop_on_wall.toml`, `drop_on_wall_3d.toml`, pictures `swing` and `wetting` of `tools.plot.sph`. Limits: the surface tension goes with one liquid (a case with `[fluids]`, and particles inside a finite-volume flow, are refused with it); period and angle are right to the first order of the spacing; a free drop in no gravity wanders slowly, as the forces of its surface add up to zero only within about 1 %; a drop on a wall needs a liquid about ten times as viscous as water at this size of the particles, and on walls of 75° to 90° single particles leave its edge after 0.1 to 0.25 s; a meniscus in a tube is not formed; the load on the wall under a drop holds the pull of the surface only within 0.3 of it. No GPU has run it yet ([gallery 571](docs/gallery/particles.md#sph-surface-tension), [recipe 571](docs/## Unreleased

Nothing yet.

## Summary

| Version | Stage | Highlights |
|---|---|---|
| 2.5.0 (2027-01-01) | 8 (part), particle liquids, immersed layers | Liquids as particles with several fluids, air among them, surface tension and wetting, waves under a heavy fluid; boundary-fitted layers on bodies that are in no mesh, with the first height from y⁺ and on solids that conduct heat; thick liquids and the volume of fluid stable on bent and slanted cells; the standard deviation of a field as a monitor; the quick start on one page with KoflCraft 1.2.0. **The torque of gears in oil from particles is not met on either measured rig.** |
| 2.4.5 (2026-12-31) | results that were off | The quick start junction has the right pressure drop on meshes with a few skewed cells (velocity limiter near those faces only); melt pools whose surface tension depends on temperature and sulphur, within 6 % of two of three measured laser tracks; the continuous casting explained; `[mesh.refine]` and `[immersed.refine]` for hexahedra are back; a new verification manual |
| 2.4.4 (2026-12-30) | mesh refinement | Refinement makes a new mesh instead of splitting cells: `[mesh.refine]` and `[immersed.refine]` are removed; replaces 2.4.0 to 2.4.3 |
| 2.4.3 (2026-12-30) | fixes, GPU check | Melting, casting, plastics, two-fluid, cavitation and moving-structure models ran on a graphics card for the first time and agree with the CPU; parcels and radiation bundles stay in the right cell on refined meshes; a spray that diverges stops with a message; weld lines between two cells that fill together are found; no false energy warning on turned periodic pairs |
| 2.4.2 (2026-12-28) | fixes for large runs | A run starts from rest at a high Reynolds number with SIMPLE, SIMPLEC and PISO; a diverged run keeps its good restart file and stops when speeds become absurd; a sliding mesh by imprinting continues from its restart files bit for bit; the pressure multigrid follows a sudden change |
| 2.4.1 (2026-12-27) | fixes for 2.4.0 | Heat and scalars pass correctly between two fluids on cells of unequal size; two fluids at rest no longer fail the mass balance check; eleven hidden entries of the gallery and the recipes show again; broken links and old statements repaired, with a docs check in CI; subreleases from a release branch |
| 2.4.0 (2026-12-27) | 8 (part), melting, metals, plastics, engines, adjoint | Released with KoflCraft 1.1.0 and MurmelCraft 1.1.0. Melting and freezing, castings, weld pools and continuous casting; plastics moulding from filling to warpage, with five special processes; engine cylinders with closing valves over the crank angle; the first adjoint solver and a settings search; two-way coupled structures; detonations on an explicit path; far field, reacting afterburner, water hammer; Spray A validated, dense and real-gas sprays, fluid beds; LES with two fluids, rotating zones, propeller, nuclei and erosion in the two-fluid model; bodies from STEP, healing, STL in millimetres (case format 0.8); faster on many cores. Gallery and recipes 502 to 611 |
| 2.3.0 (2026-12-24) | 8 (part), particle liquids, volume of fluid, GPU, security | HDF5 security fix (RUSTSEC-2026-0719); liquids as particles (SPH) on CPU and GPU and inside a finite-volume flow; volume of fluid with restart, ranks, moving and rotating meshes, turbulence and contact angles; all-speed, chemistry, moving mesh, radiation, LES and spray parts on the GPU; relief valve on spring laws; compressible fog and wet steam, droplet merging and deposition; cavitation in liquid hydrogen; bills of materials with every release. Gallery and recipes 415 to 504 |
| 2.2.0 (2026-12-14) | 8 (part), large-eddy simulation, heat pipe limits, fog, cavitation validation | Large-eddy simulation (step 37, LES0 to LES8 and item 7): σ, WALE, Vreman and AMD subgrid models with the dynamic procedure, hybrid RANS–LES (DDES/IDDES on SST), synthetic inflow, wall-modelled LES with a thermal wall model, explicit RK3 and IMEX steps, LES on ranks and GPUs, periodic meshes on ranks; heat pipe limits, gravity, dry-out, boiling limit and GPU (HP4 to HP9); fog nuclei, fog in turbulence and in the radiation (C5 to C9); cavitation sheets, cryogens and dense clouds (CV2, CV2b); honeycomb heat stores (PM3); flamelet heat loss and ammonia (F1, F2); the reduced bed at a preset temperature (BFB-6a). **Channel Re_τ 180 LES within its log-law band; grey-area step reattachment within 4 % (DDES).** Gallery and recipes 396f to 396j, 404u, 406o, 407m to 407z, 479a to 479p |
| 2.1.0 (2026-12-11) | 8 (part), hydrogen, solid fuels, two-fluid, cavitation | Hydrogen flames H0 to H7 (mechanisms, flamelet tables, PaSR jets, NO transport, premixed and swirl burners, supersonic combustion, flashback); species, chemistry and RANS in the all-speed form, jet start and fine-mesh start; solid fuels and a reacting, radiating staged furnace (fuel surrogate, GRI refits, volume sources, particle kernel); two-fluid bounded transport, blending, phase turbulence, full enthalpy and cavitation; the Gauss gradient on thin wall cells (D478). |
| 2.0.0 (2026-12-08) | 8 (part), all-speed compressible flow, engines, AMD GPUs, run tables | Compressible flow at any speed in the pressure-based solver (conservative total energy, high-speed boundaries, hybrid shock flux, supersonic inflow, deforming meshes, restart, ranks, real gas, GPU pressure solves); engine meshes and motion from KoflCraft motion bundles with hand-over at epoch events (EN0, EN1); an AMD GPU backend through HIP (built, not yet run on AMD hardware); readable CSV tables with TOML headers, user monitors, streamed tables; the benchmark suite. **Nozzle normal shock within a third of a cell of the exact place; shock tubes within 0.06 cells with 0.16 to 1.35 % mean error; piston box isentrope to 0.105 %.** Breaking for outside readers of the CSV tables (header format 2). Gallery and recipes 397a to 397n |
| 1.7.0 (2026-12-05) | 8 (part), heat pipes, fog, radiation, downloads | Heat pipes: a phase-change interface between a wick and its vapour, a flattened laptop heat pipe in 3D, a first-law ledger that counts the heat carried by the phase-change mass, and porous regions with one temperature; variable density for every fluid of a case of several fluids; wet solid parcels for sugar drying; multi-group FSCK gas radiation (the wall fluxes of a hot slab within 1 to 2 %); the fog handover no longer makes giant parcels from nearly empty cells; the first benchmark result format; hero images for five applications; the Mac programs signed with an Apple Developer ID and notarized by Apple. Gallery and recipes 393c, 396 |
| 1.6.0 (2026-12-02) | 8 (part), fog, topology, sprays, moisture | Fog in the gas (QMOM, classical nucleation, handover to spray parcels), spray condensation with its first law, topology optimisation (Helmholtz filter, MMA and GCMMA, extrusion constraint), moist porous beds (sugar drying baseline), derived `humidity`, mixture energy fixes. **Fog box first law 2.2 % to 7·10⁻⁴ (10⁻¹⁰ with two outer iterations); condensation duct first law from 2·10⁻³ to 5·10⁻⁷.** Gallery and recipes 390a to 392f |
| 1.5.0 (2026-12-01) | 8 (part), multiphase, radiation, learning doorway, downloads | N dispersed phases in the two-fluid model; periodic conjugate heat transfer through solids and with several fluids, radiation across gas gaps; line-by-line gas radiation with k-distribution, FSCK and SLW tables and error-controlled cost; the stepping API, model-correction fields, training-data export and field inversion; the shared Linux install into `/opt/foehncraft` with chosen permissions. |
| 1.4.0 (2026-11-28) | 8 (part), multiphase, sprays, downloads | Two-fluid (Euler–Euler) bubbly flow with Ishii–Zuber drag, Tomiyama lift, wall lubrication, turbulent dispersion and bubble-induced viscosity (MP3); subcooled wall boiling after Kurul & Podowski (MP4); evaporation and condensation in the volume of fluid (MP2); drop bouncing and separation (Post and Abraham, D378) and collision cells of their own (D379); radiation walk about 2.3 times faster on tetrahedral furnaces (RA0); Linux ARM programs and Kraxn, the installer of all three programs, on every release, with "Quick install with Kraxn" in the README. **ECN Spray G G1 drops 15 mm from the tip 10.8 µm (was 14.5; measured 7 to 10).** Gallery and recipes 358, 363, 368, 369, 373 |
| 1.3.0 (2026-11-28) | 8 (part), sprays, reacting flows, immersed walls, downloads | Turbulent flames with the eddy dissipation concept and model (SF3); water and steam circuits behind the walls of a flow (SF7c); cut bodies with wall functions, conjugate heat transfer, conditions on STL patches and turning walls, and near-body refinement with hanging nodes (L13 2c to 2f); injector devices with standard tips or the user's STL drawn with the spray (ID1 to ID3); KH-ACT children with the Kelvin–Helmholtz size (D348); wall heat flux, heat transfer coefficient and Nusselt number as derived fields; inlet conditions kept through re-read, schedule and `run.set`; ready-to-run programs for macOS, Linux (glibc 2.28) and Windows on every release, and a shared install under `/opt`; reacting flow model choices (D360 to D365). **ECN Spray G G1 liquid lead at 1.2 ms from +25 % to +8 %; concentric cylinders through cut cells second order (1.97 to 2.17); Taylor–Couette torque within 0.23 % on cut cylinders; refined cylinder reaches the lift of the uniform fine mesh with a seventh of the cells; laminar flat plate Nu_x within 1 % of Pohlhausen.** Gallery and recipes 341–361 |
| 1.2.0 (2026-11-27) | 8 (part), sprays | Drop collisions (NTC + O'Rourke, D331) and the turbulence the drops take from the gas (D330, off by default); ECN Spray G G1 with collisions and a grid orientation test (`grid_angle`); turbulence start-up into gas at rest bounded for all models; SST and k-ε constant overrides reach the run; plan for injector and nozzle devices (D340 to D347). **Collisions cut the G1 liquid lead at 0.8 ms from 19 % to 12 % and the vapour lead from 17 % to 10 %; the grid orientation moves the penetration by about 6 %.** Gallery and recipes 333, 335, 338 |
| 1.1.0 (2026-11-26) | 7 and 8 (parts), first multiphysics modules | Runs on several MPI ranks with every output file byte for byte that of one rank (W5 to W7, with species, statistics, MRF and sliding meshes); Lagrangian sprays from injection to breakup and evaporation with the ECN Spray A and Spray G cases; species, gas-phase chemistry and laminar reacting flows; IAPWS-IF97 water and steam and 1D boiler circuits; Monte Carlo radiation on CPU and GPU; two fluids by the volume of fluid; porous regions with two temperatures; laminar natural convection benchmarks; deforming meshes; a structural solver (beams, shells, solids, contact, dynamics, thermal loads); immersed walls by penalisation and cut cells on STL bodies; adjoint stage A0; blocked VTKHDF, binary Fluent `.msh`, BLAKE3 hashes. **Ranks bitwise one rank on 1 to 4 ranks; radiation GPU bitwise the CPU; laminar methane flame 0.348 m/s against the measured 0.360 ± 0.017; diesel-like spray within 1 % of Hiroyasu–Arai; STL sphere array within 0.9 % of the series; heated cavity GCI ≤ 0.12 %; dam break within 5 to 17 % of Martin & Moyce.** Gallery and recipes 242–329 |
| 1.0.1 (2026-11-24) | 8 (part) Milestone 1, patch | From one sentence to a moving rotor: a vessel with three stirrers (seven curved blades, gallery 225) built and turned through `foehn mcp`, the movie script for several rotors and vector fields, and the README section that shows it; renderings of the shell-and-tube heat exchanger (application 203); multi-rank MPI steps W3 and W4 (scalar solver and multigrid on ranks, bitwise equal to one rank; groundwork for 1.1, inert on a normal run); a faster point search by a bounding volume hierarchy (D108) and exact orientation predicates (D225); the ledger as data with module rows and the thermal account in `result.json` (D119); specification of the Lagrangian sprays, the spray prerequisites and the graphics-algorithms assessment. **No change to the results of a single-process run.** Gallery 225, 230, 231 and 238, recipes 225, 230, 231 and 238 |
| 1.0.0 (2026-11-23) | 8 (part) Milestone 1 | The internal-flow cases of D45 (pipe, plane diffuser, U-bend, T-junction on polyhedra) with grid convergence, several fluids in one conjugate case (D194), gravity, Boussinesq buoyancy and the low-Mach variable density (7b1, 7c), absolute pressure values and per-region start values (D239, D238; case format 0.7 stable), the cycle-averaged loop and the frozen-flow march for slow thermal transients (D204, D118), the operator exactness check with quadratic fits (D236), the MLP vertex limiter (D237), exact CPU reductions (MPI W1, W2). **Pipe u_τ +4.5 % from DNS (GCI 0.2 %); diffuser reattachment GCI 0.36 %; U-bend separation GCI 0.19 %; stratified box at rest to 10⁻¹⁵ m/s; closed box p₀(t) exact; warm-ups in a tenth of the steps within 0.06 K.** Gallery 186–221, recipes up to 221 |
| 0.7 (2026-11-22) | 7 (part) Energy, conjugate heat transfer, agents | Energy equation of the fluid with temperature-dependent properties, conjugate heat transfer with solid regions (steady and transient, laminar and turbulent, contact resistances, orthotropic solids, heat sources, thermal acceleration of solids), the tool registry, journal and replay, the MCP server `foehn mcp`, run limits and budgets, the live control port, run limitations from the verification status page, manufactured solutions of every turbulence model, the clean-room rework of the reference numbers. **CHT checks exact to round-off (V7.4, V7.6 to 10⁻¹² K, V7.36 to 10⁻⁴); heat balance closes to 10⁻¹¹ in every step; thermal acceleration ends within 0.2 % of the steady solution.** Gallery 131–184, recipes up to 184 |
| 0.6 (2026-11-20) | 6 RANS turbulence, heat transfer, rotating machinery | Six RANS models: k-ω SST 2003 (with the curvature and rotation correction and QCR2000/QCR2013), standard and realizable k-ε, k-ε-ζ-f, k-ε-ζ-f₀ and the elliptic-blending k-ε; wall treatments `low-re`, `automatic`, `scalable`, `standard`, `compound`, `compound-2023` and rough walls; passive scalars with turbulent diffusivity and thermal wall functions (also for high Prandtl numbers); periodic boundaries; rotating machinery with the moving reference frame, sliding meshes (conformal stepping and imprinted interfaces of any shape of revolution, several rotors), torque, shaft power and machine performance; the coupled pressure–velocity algorithm with pseudo-time steps and multigrid for momentum and turbulence; SU2, OpenFOAM, CGNS, industry `.msh` and VTK mesh readers; derived turbulence fields, transient statistics, the grid convergence study of the models; the new log, case format 0.6 and `[[schedule]]`. **TMR flat plate C_f +0.37 % (SST) and within −2.6 to +2.4 % for first-cell y⁺ 0.24 to 85; channel at Re_τ 395 U_b⁺ −0.7 % (SST) and EB C_f 97.8–99.1 % of DNS; backward-facing step x_r/H +0.5 % (k-ε against the published k-ε) and +0.6 % (k-ε-ζ-f₀ against the experiment); impinging jet Nu₀ −0.2 % (SST); heated channel Nu within −2.6 to +1.0 % of DNS; GPU bitwise equal to the CPU for 14 turbulence cases on a Tesla T4; the coupled algorithm settles the step in about 70 instead of 600 iterations.** Gallery 26–134, recipes 36–134 |
| 0.5 (2026-11-16) | 5 Transient flow, run control, Python | Transient incompressible flow: PISO with variable-step BDF2 and Crank–Nicolson, outer correctors for large time steps, a time step from the integration error, output at exact times, restart files and control files; the whole flow loop on NVIDIA GPUs; adjoint-ready kernels (dual numbers, transposed matrices, checkpointing); the run contract for scripts and agents (`--json`, `--set`, `result.json`, run record, exit codes and signals, case schema, diagnostic codes, estimate, limits, provenance); the conservation ledger and the divergence report; the bounded central scheme and the boundary conditions of D29 (slip, wedge, tables, backflow, convective outlet); derived fields; expressions, the material database and regions; the Python package `foehncraft` with studies; the grid convergence index of every sweep and a generated verification manual; all scripts in Python. **Taylor–Green time order 2.0–2.4 and space order 2.1; Schäfer & Turek 2D-1 inside all reference ranges, C_D extrapolated to 5.5797 ± 0.0004 from three meshes; GPU flow loop bitwise equal to the CPU on a Tesla T4 (722 ns per cell and iteration on 970 225 polyhedra); a case built in Python is bitwise its TOML file.** Commands `foehn materials`, `foehn post derive`, `foehn schema`; gallery 14–25, recipes 21–35 |
| 0.4 (2026-11-15) | 4 Laminar steady flow | First flow solver: steady incompressible laminar flow with SIMPLEC (and SIMPLE) on polyhedral meshes, relaxation-independent Rhie–Chow interpolation (Majumdar 1988), CG + AMG for the pressure correction, boundary conditions of D29 (walls also moving, velocity and mass-flow inlets, static and total pressure inlets and outlets, symmetry) with a check of their combination and guidance (D30), TOML case file with "did you mean" (D39), log, CSV, wall and line output (D43). **Couette exact to the iteration tolerance on all mesh types; Poiseuille observed order 1.80–2.00; lid-driven cavity within 0.4–1.4 % of Ghia et al. at Re 100 and 1000 in 2D and within 2.5 % on 3D tetrahedra and polyhedra.** New crate `cfdcraft-flow`, command `cfdcraft flow`, thirteen case files, gallery 12–13, recipes 18–20. CPU only; the GPU flow loop follows with stage 5 |
| 0.3 (2026-11-14) | 3 Pressure solver | Pressure linear solver: smoothed-aggregation algebraic multigrid as the preconditioner of CG (Vaněk, Mandel, Brezina 1996), symmetric V-cycle with Chebyshev or Jacobi smoothing, float32 hierarchy with float64 Krylov iteration (mixed precision, D37), one kernel source for the CPU and the NVIDIA GPU, optional hypre 3.2.1 reference (BoomerAMG-PCG, built from source). **10–13 iterations from 512 to 274 625 cells on all mesh types; same solution as hypre to 1.6e-9; on a Tesla T4 6.5 ns per cell and iteration against 10.5 for hypre at 912 673 cells, all GPU results bitwise equal to the CPU.** New command `cfdcraft poisson`, four Poisson case files, gallery 10–11, recipes 15–17 |
| 0.2 (2026-11-14) | 2 Operators on a scalar equation | Finite-volume operators on a scalar transport equation, one source for the CPU and the NVIDIA GPU: least-squares gradients (exact for linear fields, error 6e-15 on all mesh types), linear upwind with Venkatakrishnan and Venkatakrishnan–Wang limiters (no new extrema at K = 0), over-relaxed non-orthogonal diffusion, reproducible gather-based assembly into sliced ELL, BiCGStab. Observed order 1.87–2.08 on hex, tet, poly and mixed meshes in 2D and 3D. **GPU and CPU results bitwise equal on a Tesla T4** (912 673 polyhedra, 311 ns per cell and iteration). New command `cfdcraft scalar`, seven case files, gallery 8–9, recipes 12–14 |
| 0.1 (2026-11-14) | 1 Mesh | Polyhedral face-based mesh with exact geometry (every cell closed to 1e-15, volumes exact), Gmsh 4.1 reader, built-in test mesher (hex, tet, poly, mixed; 2D and 3D; graded, refined, perturbed), quality report, VTKHDF output for ParaView, METIS and RCB partitioning with a solver-ready halo layout and multi-field halo exchange (tested over MPI on 2–4 ranks), particle point location on all mesh types, golden-value test matrix, `cfdcraft mesh` command. G1 rerun on polyhedral and shuffled meshes: bitwise equal; quiet-machine verdict open (O15) |
| 0.0 (2026-11-14) | 0 Foundations and gate G1 | Cargo workspace, CI on Linux, macOS and Windows with MPI runs on 4 ranks, the G1 kernel benchmark. **G1 GPU verdict passed on a Tesla T4: single-source Rust kernels within 1.0 % of hand-written CUDA C, bitwise equal results**; **CPU verdict passed on an i9-9900K: single-source bodies within 1.8 % of hand-written loops, in two runs** |

Release 1.3.0 adds turbulent flames (EDC and EDM), boiler circuits behind
the walls of a flow, wall functions, conjugate heat transfer, conditions and
refinement on cut bodies, injector devices and the KH-ACT drop size to the
modules of 1.1 and 1.2, and attaches ready-to-run programs to every release.
Case files and machine formats of 1.2 read unchanged. The Cargo version of
the crates and of the Python package is now 1.3.0; the release is the Git
tag `v1.3.0` (D46).

Release 1.2.0 adds drop collisions and the turbulence the drops take from
the gas to the sprays of 1.1.0, and fixes the start-up of turbulence into
gas at rest for all models. Case files and machine formats of 1.1 read
unchanged. The Cargo version of the crates and of the Python package is now
1.2.0; the release is the Git tag `v1.2.0` (D46).

Release 1.1.0 is the first feature release after milestone 1: runs on
several MPI ranks with the output of one rank, and the first version of
each multiphysics module (sprays, species and laminar reacting flows,
water and steam with boiler circuits, radiation, the volume of fluid,
porous regions, deforming meshes, structures and immersed walls). Machine
formats such as `result.json` are version 2.0 (BLAKE3 hashes); case files
of 1.0 read unchanged. The Cargo version of the crates and of the Python
package is now 1.1.0; the release is the Git tag `v1.1.0` (D46).

Release 1.0.1 is a patch release on 1.0.0: the three-rotor example of the
chat and agent route in the README, the heat exchanger renderings, the
first two steps of multi-rank MPI (scalar solver and multigrid on ranks), a
faster point search, exact geometric predicates, the ledger in
`result.json` and documents (sprays, graphics algorithms). A run on one
process gives the results of 1.0.0 (`result.json` gains the ledger
accounts); multi-rank MPI is still release 1.1. The Cargo version of the crates and of the Python
package is now 1.0.1; the release is the Git tag `v1.0.1` (D46).

Release 1.0.0 is milestone 1: incompressible and low-Mach flow, steady
and transient, laminar and RANS, with the energy equation, conjugate heat
transfer with several fluids and solids, buoyancy and rotating machinery,
on CPUs and NVIDIA GPUs in one process, verified case by case on the
[verification status](docs/verification/status.md) page. Multi-rank MPI,
natural-convection benchmarks and the rest of stage 7 follow in 1.1
(requirements section 7a). The Cargo version of the crates and of the
Python package is now 1.0.0; the release is the Git tag `v1.0.0` (D46).

Release 0.7 is the first part of stage 7: the energy equation of the
fluid, conjugate heat transfer with solid regions and the tools for agents
(registry, MCP server, live control port). Buoyancy and variable density
follow in later releases. The Cargo version of the crates is now 0.7.0;
the release is the Git tag `v0.7` (D46).

Release 0.6 closes stage 6: all six turbulence models, the wall
treatments, passive scalars with thermal wall functions and rotating
machinery are verified on the cases of the stage plan (TMR flat plate,
channel against DNS, heated channel and pipe, backward-facing step of
Driver & Seegmiller, impinging jet of the ERCOFTAC database,
Taylor–Couette flow, stirred vessels), with the findings and the open
points listed under "Known limits" of the 0.6 section and in the
[stage 6 verification notes](docs/verification/stage6.md). The generated
[verification manual](docs/verification/manual.md) lists every case with
its pass bands. The Cargo version of the crates is now 0.6.0; the release
is the Git tag `v0.6` (D46).

Release 0.5 closes stage 5: the acceptance checks of the stage plan pass
(Taylor–Green time and space order 2, also at Courant number 9 with outer
correctors; the cylinder benchmark of Schäfer & Turek, at Re 20 inside all
reference ranges, at Re 100 with C_L,max 0.5 % below its range on 24 576
cells; restart bit-identical; expressions from TOML and from Python
give the same run; the energy budget of the cavity closes; the GPU flow
loop gives bitwise the CPU results). The generated
[verification manual](docs/verification/manual.md) lists every case with
its pass bands. The Cargo version of the crates is now 0.5.0; the release
is the Git tag `v0.5` (D46).

Release 0.4 closes stage 4: all acceptance tests of the stage plan pass
(Couette at round-off, that is at the iteration tolerance; Poiseuille order
1.8–2.2 on all mesh types; lid-driven cavity in 2D and 3D at Re 100 and 1000
against Ghia et al.). The Cargo version of the crates is now 0.4.0; the
release is the Git tag `v0.4` (D46).

Release 0.3 closes stage 3: all acceptance tests of the stage plan pass
(iteration count nearly independent of the mesh size, same converged result
as hypre, GPU time per cell compared with hypre and reported). The Cargo
version of the crates is now 0.3.0; the release is the Git tag `v0.3` (D46).

Release 0.2 closes stage 2: all acceptance tests of the stage plan pass
(exact gradients, no new extrema, observed order 1.8–2.2 on all mesh types,
bitwise reproducible results, GPU and CPU bitwise equal on a Tesla T4). The
Cargo version of the crates is now 0.2.0; the release is the Git tag `v0.2`
(D46).

Release 0.1 closes stage 1: all acceptance tests of the stage plan pass
(closed cells, exact volumes, Gmsh files from Gmsh load, VTKHDF files load
with VTK's reader, point location on all mesh types). The Cargo version of
the crates is now 0.1.0; the release is the Git tag `v0.1` (D46).

Release 0.0 closes stage 0: both verdicts of gate G1 are in (GPU: Tesla T4,
CPU: i9-9900K, 2026-11-14, both PASS; O13 closed). The Cargo version of the
crates stays 0.0.0; the release is the Git tag `v0.0` (D46).

---

## 2.5.0 (2027-01-01) – particles of several fluids, layers on immersed bodies

**In one paragraph.** FoehnCraft 2.5.0 completes the **liquids as
particles** (SPH): several fluids with air among them, surface tension and
wetting, waves under a heavy second fluid, and runs that are faster with
several particle sizes. Bodies that are in no mesh get **boundary-fitted
layers**, with the first height found from the y⁺ you want, also on fins and
other solids that conduct heat. **Thick liquids** and the volume of fluid
stay stable on meshes with slanted, bent or flat cells. The quick start
covers the whole way from naming the openings to the picture and uses the
new layers at the openings of KoflCraft 1.2.0. **Do not take the torque of
gears from the particles yet:** it misses the measurements of both rigs it
was checked against.

### Highlights

- **Several fluids as particles**, on the CPU and with the GPU kernels: water
  under air or oil, a gear in oil with the air around it.
- **Surface tension and wetting of particles**: drops at rest, swinging and on
  walls, against a free surface or against a gas as particles.
- **Waves under a heavy fluid** keep 87.6 % of their height over a period
  (72.5 % before), with a reference density.
- **Liquid that splashes no longer swells**, stays on fast walls and is no
  longer damped by a wall that passes it.
- **Boundary-fitted layers on immersed bodies** (`[immersed] method =
  "layered"`): prisms that follow the surface, y⁺ below 1 included. The skin
  friction of a tilted plate scatters by 0.2 % from face to face (cut cells: 8 %).
- **The first layer height from y⁺** (`[immersed.layers] y_plus`).
- **Layers on solids that conduct heat**, on fins and in the gaps between them.
- **Thick liquids** stay stable on polyhedra with bent cells and no longer run
  ahead beside their free surface.
- **How well is it mixed?** The standard deviation of a field as a monitor.
- **One way in for beginners**: the [quick start](docs/quickstart.md) covers
  the whole process on one page.

### Upgrading from 2.4

- The mesh settings of the quick start need **KoflCraft 1.2.0** or newer.
- Two-fluid runs (`[vof]`) on tetrahedral, polyhedral or perturbed meshes
  change slightly; box grids keep their results. With a `rheology` law of
  tens of Pa s the pressures of filled moulds change by about 1 to 2 %.
- A solid with fins cut out of the mesh (`method = "cut"`) passes more heat into a
  turbulent flow than before: a heat sink in the wind comes out about 3 K colder.
- Particle runs with walls that move fast change: oil stays nearer to them,
  and liquid that falls back closes its gaps.
- `gear_in_oil.toml` is now the measured rig itself, with a larger housing
  than before, so its torque cannot be compared with earlier runs.

### Known limits

- **Gears in oil with particles: the torque is not met.** On the rig of
  Changenet & Velex it is 39 % low at 1000 rpm and 24 % high at 3000 rpm with
  particles of 1 mm (band 15 %). On the second rig, a wheel and a pair of
  gears, it is 0.08 to 0.41 N m too high with 2 mm, where 0.1 N m is allowed,
  and finer particles do not cure it. The cause is searched after this release.
- Surface tension, the reference density and several fluids of the particles
  have run on the CPU only, not yet on a graphics card. They are refused for
  particles inside a finite-volume flow, which runs on the CPU, on one rank
  and without restart.
- A gas as particles has to lie on top of the liquid, and contact angles above
  120° come out too wetting.
- Boundary-fitted layers are for steady bodies on one rank.
- The block meshes of the quick start junction stay about 2 K off the
  polyhedral reference near the branch; the cause is open.
- The known limits of 2.4.0 for plastics, the adjoint, melt pools, engines and
  the exhaust valve stand where 2.4.1 to 2.4.5 do not say otherwise.
- The AMD backend (`backend.hip`) is still unverified on AMD hardware.

### All changes

- **Liquids as particles: the gear case is a measured rig, with a check for a GPU.** `gear_in_oil.toml` is now the rig of Changenet & Velex (2008) itself, so the fit of its measured churning torques holds for the case as it is: 0.28 N m at 1000 rpm and 0.74 N m at 3000 rpm. `python3 tools/check/sph_gear.py` runs it on a GPU with particles of 2, 1 and 0.5 mm at the teeth for up to a second, goes on from the restart file of a run that was stopped, and judges the torque against the fit. The start with fine zones no longer makes every wall twice as fine when `[sph] growth` is above 0.1. A particle that gets into a wall can no longer build up pressure without end: it is moved out, and no longer leaves at more than the speed of sound, which stopped the 1 mm run at 1000 rpm after 0.43 s. The forces no longer see more tension than `[fluid] tension` allows, which hurled single particles away and stopped the run at 3000 rpm after 0.27 s. Recipe 501.
- **Liquids as particles: a second measured gear rig, with a wheel and a pair of gears.** `gear_fzg_wheel.toml` and `gear_fzg_pair.toml` are the no-load loss rig of the FZG in Munich with its type C gears, as H. Liu measured it (TU München 2025): a wheel of 24 teeth and the pair with its pinion of 16 teeth in a housing of 268 x 180 x 56 mm (D515). `python3 tools/check/sph_gear_fzg.py` runs the wheel at 10 to 40 m/s and the pair at 10 to 30 m/s on a GPU, goes on from the restart file of a run that was stopped, and passes when the loss torque lies within 0.1 N m of the measured churning torque, the accuracy of the rig's torque sensor, and rises with the speed. `tools/mesh/spur_gear_stl.py` writes gears with a profile shift and shortened tips, turned, moved and scaled, so that the two gears of a pair mesh with a gap for the particles. The rig is not met: on a GPU with 2 mm at the teeth the torque is too high by 0.08 to 0.41 N m, and 1 mm does not cure it (the wheel at 20 m/s 0.249 N m against 0.040 N m measured). Do not take the losses of gears from the particle solver. Gallery 553, recipe 553.
- **Liquids as particles: several fluids, air among them.** A particle case can name further fluids (`[fluids.<name>]` with density and viscosity) and say which fluid a `[[fill]]` holds; where two fills overlap, the later one holds its fluid. Every particle carries its fluid, all with the speed of sound of the run, and two fluids meet with the pressure and the velocity that their densities weigh (Rezavand, Zhang & Hu 2020), on the CPU and with the GPU kernels, with several sizes and in restart files (D516). Water under air and under oil stays at rest within 0.33 and 0.96 % of the hydrostatic pressure, water sloshes under air within 1.4 % of the period of the linear theory and keeps 88 % of its height over a period (89 % without the air), and the gear in oil with air around it (219 000 particles instead of 72 000) has 12 % more torque over its second turn than with the oil alone. Limits: a gas has to lie on top of the liquid, because under a pressure of more than about a tenth of its ρ c₀² its particles are hurled about; a gas bears no tension and leaves a gap where it is stretched; air that a body shuts in against the liquid breaks out at many times the speed of the body (single particles at 49 m/s in two turns of the gear, where the run stops at 130 m/s); under a second fluid of similar weight the waves lose height (28 % in a period under a gas a fifth as heavy as the water), which a later stage cures. A flow case with particles of several fluids is refused. No GPU has run several fluids yet. New cases `two_layers.toml`, `sloshing_two_fluids.toml`, `gear_in_oil_and_air.toml`, check command `python3 tools/check/sph_fluids.py`. Gallery 556, recipe 556.
- **Liquids as particles: surface tension and wetting.** A liquid of the particle solver has a surface tension (`surface_tension` of `[fluid]`, N/m): the pressure of the tension times the curvature on its free surface (continuum surface force, Brackbill, Kothe & Zemach 1992; with particles Morris 2000), with the curvature from a least-squares fit over the first row of particles, on the CPU and with the GPU kernels (D517). A `[[wall]]` has a `contact_angle` and a `contact_hysteresis`: the surface meets the wall at the advancing or the receding angle by the motion of its edge, which holds a drop in its place, and pulls at the wall with the tension along itself. `stretch` of a `[[fill]]` sets a drop swinging. A drop of water of 1 mm radius at rest has 71.3 Pa inside where 72.0 are exact and swings with a period 0.8 % longer than that of Rayleigh (1879) with 40 particles over its radius (4.1 % with 20; a ball in 3D 6.4 % with 10 and 2.5 % with 32); drops set down on walls of 60°, 90° and 120° come to rest at 60.8°, 87.3° and 122.5° in 2D and at 62.1° and 122.6° in 3D. One check command, `python3 tools/check/sph_tension.py` (13 steps, 5 minutes), cases `drop_swings.toml`, `drop_swings_3d.toml`, `drop_on_wall.toml`, `drop_on_wall_3d.toml`, pictures `swing` and `wetting` of `tools.plot.sph`. Limits: the surface tension goes with one liquid (a case with `[fluids]`, and particles inside a finite-volume flow, are refused with it); period and angle are right to the first order of the spacing; a free drop in no gravity wanders slowly, as the forces of its surface add up to zero only within about 1 %; a drop on a wall needs a liquid about ten times as viscous as water at this size of the particles, and on walls of 75° to 90° single particles leave its edge after 0.1 to 0.25 s; a meniscus in a tube is not formed; the load on the wall under a drop holds the pull of the surface only within 0.3 of it. No GPU has run it yet ([gallery 571](docs/gallery/particles.md#sph-surface-tension), [recipe 571](docs/recipes/particles.md#sph-surface-tension), [step 40](docs/requirements/step40-sph.md#findings-of-s9)).
- **Liquids as particles: the same results in less time.** With particles of several sizes (`[[refine]]`) the search for the neighbour lists leaves out the bins of the search cells that a particle cannot reach in one direction, instead of testing every bin of the 27 cells around it: with 1 mm at the teeth of the gear in its oil bath the lists are built 3.0 times as fast on the CPU threads and the run steps 1.35 times as fast (115.9 s instead of 156.1 s for its first 355 steps on four cores). The loads on the walls come with the accelerations in the steps that sample them, not from a second pass over the particles beside a wall. Every number of a run is the same as before, bit by bit, on the CPU threads and with the GPU kernels (D518). The summary of a run (`result.json`, `summary.passes`) has the seconds of its passes, and `sph.run` prints where the time of the steps went. A run of the GPU kernels that goes on from a restart file takes the mean density of a full container from the sums of the device, as its steps do. `python3 tools/check/sph_speed.py --before REF` runs the gear with the solver of an older commit and with the present one on the same machine and device: the same bytes, less time ([gallery 576](docs/gallery/particles.md#sph-speed), [recipe 576](docs/recipes/particles.md#sph-speed)).
- **Liquids as particles: waves under a heavy second fluid keep their height.** A container full of fluids takes a reference density (`[sph] reference_density`, the density of the lightest fluid): the pressure of the particles counts from the weight of that fluid, so that every fluid feels only what it weighs more, and two fluids that slide along each other do so under the start pressure of the container instead of the weight above. The loads on the walls still hold the whole weight and the particle files the whole pressure. A third way to start, `[sph] start = "shaken"`, moves the particles off the rows of the lattice before they are packed. Water that sloshes under a gas a fifth as heavy keeps 87.6 % of its wave height over a period with both (72.5 % before, 84.2 % with the reference density alone), with the period within 1.0 % of the linear theory; fluids at rest over a reference density have the hydrostatic pressure within 0.4 % and load their tank within 0.5 % of their weight (D580, `python3 tools/check/sph_reference.py`, `examples/cases/sph/sloshing_heavy_gas.toml`). The key is refused with a free surface, with a surface tension, inside a finite-volume flow, and without a start pressure when the lightest fluid bears tension; without the key every number of a run is as before. No GPU has run it yet.
- **Liquids as particles: surface tension against a gas as particles.** A case with `[fluids]` (water and air, both particles) takes `surface_tension` and the contact angle of the walls: the surface between the two fluids is a stress of the particles, as pair forces that keep the momentum, with Young's force where the surface meets a wall. A drop of water at rest in air has the pressure of its surface tension within 6 % with 20 particles over its radius and 2 % with 40, and swings within 1.5 % of the period of the exact solution (D596, `python3 tools/check/sph_gas_surface.py`, `examples/cases/sph/drop_in_air.toml`). Walls take contact angles of 45 to 120 degrees within 10 degrees; above 120 they come out too wetting (135 gives 122). A closed container with a wetting wall needs a start pressure and a high enough speed of sound. The free surface of one liquid is unchanged. Also fixed: in a run with several fluids, a fill that lies inside another one lost its start velocity and its rate of strain. No GPU has run it yet.
- **Liquids as particles: oil stays nearer to the teeth of a gear.** A wall that passes the liquid fast no longer damps it, a push that only ever went outwards and kept the oil away from turning teeth. On a flat gear at 1000 rpm the torque with 1 mm particles is twice as high as before, and 1 and 0.5 mm agree.
- **How well is it mixed? The standard deviation of a field as a monitor.** `[[monitor]] quantity = "volume_deviation"` gives the volume-weighted standard deviation of a scalar, the temperature, the pressure or a velocity; over the mean it says how unmixed a dye is, in `monitors.csv`, the log and `result.json`. New beside it: `volume_min` and `volume_max`, volume quantities over the whole domain without a `zone`, and `phase = "water"` to take them over one phase of a `[vof]` case; `volume_integral` with `phase` alone is the volume of that phase. Example: `cavity_dye_mixing.toml`.
- **Volume of fluid on meshes with slanted faces no longer runs away.** The pressure force of a cell came from the slope across each face, which has no bound where a face stands almost edge-on to the line between the two cell centres. Such cells now use the least-squares weights of the pressure gradient, as a single fluid does. Box grids keep their results; cases on tetrahedral, polyhedral or perturbed meshes change slightly.
- **One way in for beginners: the quick start.** The README shows it in one line under the title and first in the link row. The separate "Tutorial: your first mesh" is gone from the menus; its steps (build from source, make a small mesh, check it with VTK) are now [recipe 636](docs/recipes/meshes.md#first-mesh), and `docs/tutorial.md` points to both.
- **Thick liquids stay stable on polyhedral meshes with bent or flat cells.** Where the centre of a cell lies beyond the plane of its own face, the face value was extrapolated with a negative weight, and at high viscosity the velocity grew from step to step around such cells. The weight now stays between 0 and 1. Where all neighbours of a cell lie almost in one plane, the least-squares gradient across that plane is damped instead of being arbitrary, and such a mesh is no longer refused. All other cells keep their results bit for bit.
- **Liquids as particles: oil stays on the flat ends of a gear.** Liquid beside a flat wall that slides fast along itself is no longer taken for a free surface, so no gap opens between them.
- **Boundary-fitted layers on immersed bodies: the cut away from the wall.** `[immersed] method = "layered"` with `[immersed.layers] first_height` cuts the background mesh one stack of layers away from a body and fills the space down to its surface with prisms that follow it, so a body that is in no mesh gets first cells of any height, y⁺ below 1 included. The columns fan out at sharp edges and get thinner in gaps; where there is no room the wall is cut as before. The skin friction of a turbulent plate tilted against the mesh scatters by 0.2 % from face to face (cut cells: 8 %), and resolved to the wall it agrees with a mesh made for the plate to 0.3 %; the torque of Taylor–Couette flow is within 0.05 % on 44 cells across (5 %). Also a NACA 0012 airfoil at Re 6·10⁶. Turbulent runs with layers take a gradient limiter by themselves unless the case sets one. Steady bodies on one rank.
- **The first layer height from the y⁺ you want.** `[immersed.layers] y_plus = 1` in place of `first_height`: short trial runs before the run find the height at which 95 % of the wall stays at or below that y⁺, and the run goes on from the last one. One case file serves every Reynolds number: on the NACA 0012 at 10° the first cells come out 30, 12 and 6.8 µm high at Re 1, 3 and 6 million. The log and `result.json` (`layer_height`) hold every look, `case.resolved.toml` the height found; IMM209 warns when the finished run ends elsewhere. The y⁺ line of every wall now also gives the value that 95 % of its area stays below.
- **The quick start gives the right pressure drop when the openings were named in MurmelCraft.** KoflCraft writes such a mesh in metres and the case file scaled it by 0.001 again. The mesh settings of the quick start now say `"units": "mm"` and `t_junction.toml` has no `scale`. If you have an older copy of the input files, download them again.
- **The quick start covers the whole process on one page.** [It](docs/quickstart.md) goes from naming the openings to looking at the result and getting to know the MurmelCraft window.
- **Boundary-fitted layers on a body that stays in the mesh as a solid.** `[immersed] method = "layered"` takes a body named in `[regions.<name>] zones`: the layers stand on its wall, the solid cells inside share their faces, and the heat that leaves the solid enters the fluid to round-off. `[immersed.layers] solid_first_height` and `solid_count` add layers inside the solid for thin temperature fronts: hot plastic in contact with cold water stays within 3 % of the exact heat flow on cells three times wider than the front, where the cut at the wall is 27 % off. The gallery shows a plate-fin heat sink with layers in the gaps between its fins.
- **Layers on fins and other corners keep their full height.** The solid cells between a fin and its base were folded on their way to the wall, and the layers above them had to give way. Their points are now moved without folding (after Garanzha et al. 2021), cells that wrap round an inner edge are cut in two there, corners and edges of the body stay in the mesh, and where a column still fails the mesh is first made again without the optional changes before the stack gets thinner. A plate-fin heat sink has the full stack on 100 % of its metal, on 1 mm and on 0.5 mm cells; a fin on a plate in a box mesh, straight or turned, has it on 93 to 100 % (before: 44 to 91 %).
- **Clearer messages.** A wall face behind the centre of its cell is reported with its position, and a `[[monitor]]` that names a solid region of a flow case says so (MON003).
- **The plain cut of a finned solid no longer leaves faces the solver refuses.** With `method = "cut"` a body kept as a solid region was checked for the whole mesh only; along the sharp edges of fins some walls lay behind the centre of a cell on one side, and the run stopped with GEN001. The cut now looks at its walls from both sides and takes simpler wall faces in those cells, as it already did for bodies that are cut out. A small solid cell that a later pass of the merge joins to a neighbour no longer counts as one without a neighbour, for which the whole body was refused as too thin (IMM205).
- **Turbulent heat transfer through a bent interface.** Where a solid cell and a fluid cell share a wall of several pieces, the resistance of the turbulent fluid side was scaled with a distance along the normal of each piece. For a piece turned far from the line between the two centres it was wrong, and could be negative, which stopped the run with MAT005. It is now the wall distance over the conductance of the thermal wall function, whatever the piece. Cells that wrap round the edge of a fin let only about half the heat through before; with `method = "cut"` a heat sink in the wind therefore comes out colder now (30.3 K above the wind in place of 33.2 K on 1 mm cells). The heat flow through the pieces of such a wall is exact for linear temperatures now; it was measured from points slightly beside the right ones. A heated cylinder cut out of a box mesh lies a third closer to the exact solution than before when it conducts better than the fluid (0.0046 K in place of 0.0071 K on 80 cells across); at half the conductivity of the fluid it lies further off (0.0067 K in place of 0.0045 K). Both keep second order.
- **Heat conduction next to walls on several sides stays stable.** The temperature gradient of a cell at a region interface took the face temperatures from its own last value. In an air cell in the corner between metal walls that value grew from iteration to iteration, and a long run could break down. The face temperature is now part of the least squares, and it stays exact for linear temperatures. The mesh builder also joins the tiny cells whose shape alone lets a diffusion equation grow.
- **Liquids as particles: liquid that splashes no longer swells.** What was flung out and fell back kept gaps between its particles, and in long violent runs the liquid took up more and more space: the oil at a gear at 3000 rpm twice its volume. Such foam now closes its gaps, and a thin layer on a fast wall no longer bears more tension than the friction of the wall. The torque of the gear in an oil bath still misses its band of 15 %: with 1 mm it is 39 % low at 1000 rpm and 24 % high at 3000 rpm.
- **Thick liquids no longer run ahead in the cells beside their free surface.** In a `[vof]` run with a `rheology` law of tens of Pa s, thin cells that hold liquid and gas could reach several times the speed of the liquid, and with `[energy]` the false shear heated it. The pressure correction now knows the friction of such a liquid up to its surface, and the viscosity between two cells follows from the fractions in both. A syrup pushed into a channel at 1 m/s stays at the exact 1.5 m/s in its middle; it had up to 4.2 m/s beside its surface. Pressures of filled moulds change by about 1 to 2 %.
- **The quick start has the new layers at the openings.** The mesh settings of [the quick start](docs/quickstart.md) have `format_version` 3, so every polyhedron at an inlet or outlet goes on as three layer cells that grow towards the opening. The coarse mesh has 21 966 cells in place of 27 198 and the finer one 70 838 in place of 87 644, with the same outlet temperature and a pressure drop within 1 Pa. It needs KoflCraft 1.2.0; an older one stops with `this build reads 1 to 2`.
- **The quick start shows how to set the layers for each opening** ([quick start](docs/quickstart.md#2-make-the-mesh-koflcraft)).

## 2.4.5 (2026-12-31) – three results that were off

**In one paragraph.** Foehncraft 2.4.5 finds the cause of three results that
did not fit their reference or measurement, and repairs two of them in the
solver. The pressure drop of the quick start junction no longer depends on a
few skewed cells, a laser melt pool knows what traces of sulphur do to its
surface, and the third, the continuous casting, turns out to be no fault of
the solver. Hexahedra can be split again where a mesh needs to be finer. The
verification manual is new, from a run of the whole catalogue with this
version. Results change on meshes with a few skewed cells, and nowhere else;
case files are unchanged.

- **A few skewed faces no longer change the whole flow (D609).** The
  automatic mesh remediation limited the velocities in every cell when a
  mesh had a few faces with a skewness above 0.9. On polyhedra that lowered
  the pressure drop of the quick start junction by up to 10 % and moved its
  temperatures by up to 4 K, on fine meshes too. The limiter now acts near
  those faces only; tetrahedra, pyramids and prisms run as before. The log
  names the number of limited cells. The quick start has new numbers and
  pictures: 314 to 320 Pa on all its meshes.
- **Continuous casting: why the slow ingot is off (docs).** The measured
  values of the alloy do not explain the pool that is too shallow at 50
  mm/min. At 60 mm/min a thermocouple of the same group puts the front near
  415 mm where their table says 480 mm; with the values of the alloy
  Foehncraft gives 409 mm.
- **Melt pools: sulphur turns the pull of the surface (D610).**
  `[energy.melting.pool.surface_active]` lets the slope of the surface
  tension depend on the temperature through traces of sulphur or oxygen
  (Sahoo, DebRoy & McNallan 1988). On three laser tracks that NIST measured,
  the slowest pool is now 14 % too deep in place of 27 %, and the fastest is
  within 4 % in length, width and depth. The width of the slowest pool is
  12 % too small and misses its limit of 10 %.
- **Hexahedra can be split again.** `[mesh.refine]` and `[immersed.refine]`,
  removed in 2.4.4, are back as they were in 2.4.3, and the example cases
  that use them with them. `keep_height` of `[mesh.refine]` stays removed; a
  case file that holds it is refused with a hint. To leave the cells on a
  wall whole for wall functions, name the wall in `keep` with a distance that
  covers as many cells as `levels`
  ([recipe 557](docs/recipes/meshes.md#refine-by-result)): with split wall
  cells the steady run of the quick start junction did not converge. The
  quick start does so where it splits the hexahedra and has new numbers there.
  Against its
  reference mesh the split block meshes come no closer than the blocks
  themselves; the page says what is open. The two ways of 2.4.4 stay: a
  new KoflCraft mesh from a finished run (quick start, "Refine only where it
  matters") and a box
  mesh that is fine at the body from the start
  ([recipe 656](docs/recipes/immersed.md#graded-box), case
  `immersed_graded_cylinder_re20.toml`).

## 2.4.4 (2026-12-30) – refinement by a new mesh

**In one paragraph.** Foehncraft 2.4.4 is 2.4.3 with one change: the solver no
longer splits cells to refine a mesh. Where a mesh needs to be finer you make
a new one, from a finished run with KoflCraft or as a graded box mesh. It
replaces the versions 2.4.0 to 2.4.3, which are withdrawn; please update.
A case file with `[mesh.refine]` or `[immersed.refine]` is refused and the
message says what to do. All other case files are unchanged.

- **Refinement makes a new mesh; cells are no longer split.** `[mesh.refine]` (with `keep_height`) and `[immersed.refine]` are removed. A case file that holds one of the tables is refused with a hint. Two ways take their place: `examples/quickstart/refine.py` reads a finished run and asks KoflCraft for a new mesh with small cells where the pressure gradient or the turbulence intensity is largest ([recipe 557](docs/recipes/meshes.md#refine-by-result)), and `[mesh.generate.segments]` makes a box mesh that is fine at a body from the start ([recipe 361](docs/recipes/immersed.md#refine)). The cylinder at Re 20 keeps its drag and lift on a graded mesh.

## 2.4.3 (2026-12-30) – first runs of many models on a graphics card

**In one paragraph.** Foehncraft 2.4.3 holds fixes and a large check. The
models whose kernels had only run on the CPU so far (melting, casting,
plastics, most of the two-fluid model, cavitation, moving structures) ran on
an NVIDIA RTX 2080 and agree with the CPU to rounding in 54 of 55 short
cases. They are small cases: the graphics card pays off from about 5,000
cells on, and no AMD card has run them. Parcels and radiation bundles no
longer end in the wrong cell on meshes with refined parts, a spray that
diverges stops with a message, and the energy check and the weld lines of a
filling are right in two cases where they were not. Case files are
unchanged.

- **No false energy warning on sectors and wheel passages.** With cut faces that are a turned periodic pair the energy check read the velocity across the pair without turning it and warned (BAL003) that the schemes add energy, up to 31 % of the largest term. It turns the velocity now; on the sector of `taylor_couette_sector.toml` the schemes account for 0.02 %. No solution changes.
- **Parcels and radiation bundles stay in the right cell on refined meshes.** A cell beside smaller ones has a side cut up between several neighbours. Particles and bundles that left through such a side went on in an arbitrary one of them, so a bundle gave a piece of its path to the wrong cell and a parcel could end in a cell that does not hold it; `foehn mesh` could stop with "point location found the wrong cell". They now leave through the face that holds the exit point. Results on meshes without such sides do not change; on meshes from `[mesh.refine]` and from KoflCraft, sprays and radiation by bundles can change slightly.
- **A spray that diverges stops with a message.** When gas and drops drove each other to absurd speeds within a time step, every parcel spent its 100,000 sub-steps first and the run seemed to hang. A two-way pass now gives up once 100 parcels have used up `[spray] max_substeps`, and the run ends with `RUN014`, the report `divergence.md` and the last valid state.
- **Square roots on NVIDIA cards take the card's own instruction.** The GPU kernels worked out every square root with an integer routine to get the same last bit as the CPU. The instruction of the card rounds correctly too, so the results stay the same bit for bit and turbulence, species and particle kernels have less to do. AMD cards keep the routine.
- **A check for the models no graphics card had run.** `python3 tools/check/gpu_sweep.py --first-runs` compares CPU and GPU for 55 cases (melting, casting, polymers, two fluids, cavitation, moving structures and more), the motion of an engine mesh and the radiation bundles, with one PASS or FAIL line per step. On an RTX 2080 CPU and GPU agree to rounding in 54 of them; the start of a jet with a local time step differs more than two CPU runs one bit apart and is printed only.
- **Weld lines between two cells that fill at the same moment.** The field `weld_angle` left out a weld line on the face between two such cells, or marked only one of them, whichever the rounding put first. Both are marked now, and `air_trap` likewise.

## 2.4.2 (2026-12-28) – large runs start, stop and continue safely

**In one paragraph.** Foehncraft 2.4.2 holds fixes only, for large
industrial runs. A flow that starts from rest at a high Reynolds number no
longer blows up behind its inlet in the first iterations. When a run does
diverge, the last good `restart.h5` stays, and the state before the failure
goes to a file of its own. A sliding mesh by imprinting can be continued
from its restart files and gives the same digits as a run in one piece. The
cause was found and the cure checked on small cases (plain boxes up to
38,400 cells with a rotating zone); it has not yet been run on a mesh of
millions of cells. A sliding run still cannot start from a steady run with a
rotating frame. Case files are unchanged.

- **A run starts from rest at a high Reynolds number.** The first cells behind an inlet took in its momentum before any outflow was counted, and their velocity came out up to a hundred thousand times too large: SIMPLE and SIMPLEC diverged within five iterations, and the first PISO step gave speeds that make no sense. The net inflow of a cell is now balanced in its momentum equation. Runs whose fluxes are balanced give the same digits as before.
- **The multigrid of the pressure follows a sudden change.** When a pressure solve runs into its iteration limit on a hierarchy of an earlier iteration, the next solve sets up a new one instead of waiting for `solver.amg_rebuild`.
- **A diverged run keeps its good restart file.** The state just before the failure now goes to `last_valid_restart.h5`. Before, it replaced `restart.h5`, although such a state is often already useless. `--restart latest` never takes the new file.
- **A sliding mesh by imprinting continues from its restart files.** Such a run wrote none before, so a stop after days meant a new start. A continued run gives the same digits as one in a single piece: one or several rotors, laminar or turbulent, one fluid or two, on one rank or more.
- **A run whose speeds have become absurd stops.** A velocity above the speed of light now ends a run as diverged (`RUN014`) with its report, also when all values are still finite.
- **The round under-expanded jet settles better.** Whether this example passed its mass balance was chance. It now takes smaller steps and a more sensitive shock sensor. Its residuals can still jump back once in a run, which stays open.

## 2.4.1 (2026-12-27) – two fixes for two fluids, docs repaired

**In one paragraph.** Foehncraft 2.4.1 is 2.4.0 with fixes only. Two of
them concern two fluids (volume of fluid). Heat and scalars that pass from
one into the other now use the right half of each cell where the cells at
the interface have different sizes; runs on cells of equal size and runs
with one fluid give the same results as 2.4.0. And a run whose fluids have
come to rest in a closed cavity no longer ends as failed because of the
rounding in the mass balance check. The rest repairs the docs, where eleven
entries of the gallery and the recipes were hidden, and adds a check that
keeps it that way. Case files and result files are unchanged.

- **Two fluids: conduction between cells of unequal size.** Heat and scalars that pass from one phase into the other through a face between cells of different size used each cell's conductivity with the length of the other cell. A steady test with cells ten times as high in the air as in the water was 14 % off and is now exact to 1e-6. Cells of equal size give the same results as before.
- **Two fluids at rest: no false failure of the mass balance.** In a closed cavity whose melt has come to rest the check divided rounding by rounding and could end a good run as failed (about one run in six of a cooled cavity). A flow that moves less than the rounding of the domain volume in a step now counts as none.
- **Hidden entries of the gallery and the recipes show again.** A missing closing line of a code block hid gallery entries 304, 305, 535, 551, 554 and 557 and recipes 445, 451, 455, 460 and 461; recipes 446 and 449 had their text mixed. Broken links are repaired, statements about old versions are gone, and 12 flow cases joined the case catalogue.
- **The docs are checked in CI.** `python3 -m tools.docs.links` finds links and anchors that lead nowhere and code blocks that are not closed.
- **Subreleases from a release branch.** The Release workflow takes the input `branch` (`release-2-4` for 2.4.x) besides `main`.
- **Tests without a profile.** Test threads get a 16 MiB stack in unoptimised builds (`.cargo/config.toml`), so `cargo test` does not overflow in the buoyant restart. The CI case sets are dealt out by the times of 2026-12-27 (long sets about 75 minutes each, 100 before).

## 2.4.0 (2026-12-27) – plastics, castings and melting, engine cylinders, adjoint, surfaces from CAD

**In one paragraph.** Foehncraft 2.4.0 comes out together with KoflCraft
1.1.0 and MurmelCraft 1.1.0. It opens three fields: **melting and freezing**
with ice, castings, weld pools and continuous casting; **plastics moulding**
from the filling through packing, cooling and cure to the stress and the
warpage of the part; and **engine cylinders** whose valves open and close on
a moving mesh. The first **adjoint** solver gives the derivatives of a
monitor by the numbers of a case. Structures bend with the flow in both
directions, detonations run on an explicit path, fluid beds are computed
with dense particles, and large-eddy simulation works with two fluids. Bodies
come straight from STEP, broken STLs can be healed, and **an STL is in
millimetres** in all three programs. Runs are faster on many CPU cores and
say why they are slow. The particle liquids (SPH) get the friction of turning
walls and their GPU speed back; their next stages come with 2.5.0.

### Highlights

- **Melting and solidification**: enthalpy method or a sharp front, melt that
  flows, change of volume, residual stress; ice in pipes, tanks and heat stores.
- **Castings and metals**: freezing alloys, gap to the mould, feeding and hot
  spots, segregation, arm spacing and grain size, melt pools of welding and
  metal printing, continuous casting, the stress a casting keeps.
- **Plastics**: viscosity laws, mould filling with vents, weld lines and short
  shots, packing, mould cycles, crystallisation, fibres, cure, shrinkage and
  warpage; gas assist, resin infusion, two melts, compression and foam.
- **Engine cylinders**: valves that close and open, runs over the crank angle
  with a report per cycle, blow-down in the all-speed form, two published
  experiments.
- **Adjoint** of steady laminar cases (`foehn adjoint`), and a search of the
  solver settings for the same answer at less cost (`foehn study settings`).
- **Structures that the flow bends**, two-way inside every time step.
- **Compressible flow**: a far field, a reacting afterburner, liquids that
  carry sound, vessels behind an outlet, Mach disks, an exhaust valve;
  detonations and the change from flame to detonation under a relief plate, in 3D.
- **Sprays and particles**: ECN Spray A against its measurements, dense sprays,
  real-gas mixtures, fluid beds (MP-PIC).
- **Two fluids**: LES with the volume of fluid; layers that stay at rest,
  rotating zones, a cavitating propeller, nuclei and erosion in the two-fluid model.
- **Heat exchangers**: a turbulence model per fluid, closed fluid parts, thin
  walls between fluids, a tube-and-fin cell.
- **Fog** of other vapours and in reacting gas; the plumes of two cooling towers.
- **Surfaces**: STEP and MurmelCraft's surface file as bodies, `mesh.heal`,
  hexahedral meshes refined where a finished run asks for it.
- **Curved walls of KoflCraft meshes**: the pieces of one wall face share one
  distance, so wall heat fluxes and y⁺ under a thin first layer are right.
- **Speed and memory**: multigrid on all cores (a 1M-cell duct in 11.5 s instead of
  15.0 s), a timing diagnosis in every run and sliding meshes free the old solver before they build the next one.
- **[Quick start](docs/quickstart.md)** from an STL to a picture of the flow.

### Upgrading from 2.3

- **An STL is in millimetres** from case format 0.8 (`sph-0.2`) on. Older case
  files keep metres and say so in the log. Set `scale = 1` for a file in
  metres. The tool `mesh.surface` has the new default at once.
- Wall heat fluxes, y⁺ and wall functions change on meshes whose curved wall
  faces come in pieces (KoflCraft): each piece used its own distance before.
- Fillings with two fluids keep their heat, so their results move a little.
- Sprays with n-heptane, n-dodecane and water move by 1 to 4 % in droplet size:
  the viscosity of the cold liquids was too low.
- Particle cases with `walls = "wall-function"` change.
- The eddy dissipation model with `kinetic_limit = false` no longer runs a
  reaction backwards.
- A cavity wound like the outside is refused as IMM008; it counted as solid before.

### Known limits

- **Liquids as particles (SPH)**: a gear in oil with particles of 1 mm can stop
  with SPH003 (a particle becomes too fast); it is being traced and comes with
  2.5.0. The gear of gallery 499a gives about a third to a quarter of the
  measured torque. SPH inside a finite-volume flow runs on the CPU, on one
  rank, without restart.
- Plastics on the GPU: the kernels are built, but no run on a GPU has been made
  yet. Segregation has no GPU kernel.
- The adjoint covers steady laminar cases without energy, turbulence and
  periodic boundaries; others are refused with the reason.
- Melt pools have a flat surface (no keyhole). The slowest of the three measured tracks
  misses its limit in depth (27 % off for 20 %).
- The measured moulding has its lowest stress at the face and not just below it.
- Engine: species, real gases and the explicit method are refused across a mesh
  event. In the tumble case two intake positions stay 15 and 23 mm off the
  measured vortex centre.
- The exhaust valve passes 29 % more than measured at a lift of 1 mm (3 to 7 %
  from 2 mm on).
- The AMD backend (`backend.hip`) is still unverified on AMD hardware.

### All changes

- **Injector nozzles: the hole gives the spray its start (step 36, CV4).**
  `[[output.nozzle]]` writes the discharge, velocity and area coefficients,
  the exit velocity, the vapour fraction and the turbulence at the exit of a
  hole into `nozzle.json` (and `nozzle.csv` over time). `nozzle_file` of an
  injector reads them, so a spray leaves with the mass and the momentum flux
  of the nozzle run. New mesh script for injector holes and cases for the
  Winklhofer throttle and the ECN nozzles Spray C and Spray A, compared with
  their measurements.
- **GPU numbers of the cheaper wall model solve** (#498) on an RTX 2080: the wall-modelled channel runs 6.63x as fast as on the CPU (4.61x before), heated 5.83x (4.40x), with 262k cells 8.07x (7.07x). `gpu_before_after.py` skips the chart instead of failing when no model's copies changed. Gallery 449.
- **Liquids as particles on a GPU: fast again.** In 2.3.0 the particle solver on a GPU is 1.7 to 6 times as slow as before it, with the same results: the loads on the walls, sampled every fourth step, were computed by threads that each worked through 64 particles one after the other. They now run one thread for each particle.
- **Topology optimisation: requirements settled before the thermal stages.** The step 30 page has an update of 2026-12-24: the best published method families and what each is for (density with an adjoint as the backbone, multifidelity design as the first path for turbulent flows, graded pin and lattice fields on the porous model, bionic layouts as starts and as primitive families), a finned tube in a heated gap as the second preset next to the chip heat sink, the robust length scale and the manufacturing rules of extrusion, casting, milling and additive manufacturing before the first thermal search, Pareto fronts by constraint sweeps over several operating points, the cluster scale as the 3D target, and the order of the stages. Decisions D520 to D533. Docs only.
- **Large-eddy simulation of two fluids (step 38, LM3)**: `[les]` works with `[vof]`, with every subgrid model of the single fluid. `[les.interface]` adds the terms that only an interface has, each behind its own switch: the subgrid flux of the volume fraction (scale similarity or bimodal), the subgrid surface tension, a damping of the subgrid viscosity and a cap on the central convection where the density jumps. On ranks and from a restart file it gives the same bits; the kernels are shared by CPU and GPU. New cases `les_vof_rayleigh_taylor.toml`, `les_vof_dam_break_obstacle.toml` (against the experiment of Kleefsman et al. 2005) and `les_vof_plunging_jet.toml`. Gallery 507, recipe 507.
- **`[les] model = "k-equation"`**: one transport equation for the subgrid kinetic energy, for one fluid and for two.
- **`foehn call post.apriori`** filters the fields of a fine run and compares the closures with the exact subgrid terms.
- **`[[vof.gauge]]`** writes the height of the water on a vertical wire to `vof.csv`; **`[vof.inflow]`** takes an expression of the place, for a jet that enters through a part of a side.
- `balance.csv` of a large-eddy simulation with two fluids has the subgrid dissipation of the mixed cells apart (`subgrid_dissipation_interface`), and the new limitation LIM012 names the subgrid terms that a case leaves out.
- **Faster start**: start fields and regions given by expressions are computed on all threads.
- **Fixed: a false warning BC031** for closed cases that only gravity drives.
- **Melting and solidification, first stage.** A material with a `[materials.<name>.melting]` table (melting temperature or solidus and liquidus, latent heat, properties of the solid) melts and freezes, as the fluid at rest or as a solid region. The ice that grows on a cold wall is 20.361 mm thick after an hour against 20.363 mm of Neumann's exact solution on 200 cells, and the heat balance closes in every step. `melting.csv` has the solid and liquid volumes, the fields `liquid_fraction`; `water-ice` and `gallium` are in the material database. New cases `freezing_front_neumann.toml` and `wax_fins_melting.toml`. The flow of the melt, the change of volume and the residual stress are the next stages. Gallery 508, recipe 508.
- **Finned tube in a heated gap: the baselines of the topology
  optimisation (stage F0).** A mesh script for a bare tube, straight fins
  and a family of branched fins with the same aluminium mass, four cases
  (`flow/finned_tube_gap*.toml`) and a study over 0.1, 1 and 2 m/s without
  and with radiation, a two-tube unit and a finite row
  (`examples/studies/finned_tube_gap.py`); check
  `tools/check/finned_tube_gap.py`. Gallery and recipe 509.
- **Fix: a periodic unit driven by its mass flow with a body across the
  flow.** The drive now solves the pressure its force raises; before, the
  force pushed the flow through the walls of a rib, a tube or a fin and the
  run could diverge within ten iterations. Straight channels run as before.
- **Fix: `[[schedule]]` in a steady case with solid regions.** An entry
  stopped the run with THM010 or THM001 when a heated or cooled boundary
  belonged to a solid alone.
- **`heat.csv` lists the heated and cooled walls of a conjugate case.** One
  column `<boundary>_heat` per wall with a `[boundary.<name>.energy]` table,
  next to those of the interfaces.
- **Melting and solidification, second stage: the melt flows.** A melting `[fluid]` can have inlets, moving walls, body forces and buoyancy; the solid holds the velocity by a drag that is implicit in the momentum equations, on the CPU and the GPU (`drag` or `dendrite_spacing` of `[materials.<name>.melting]`). New cases `freezing_channel.toml` (water that flows past growing ice, exact) and `octadecane_melting.toml` (octadecane that melts beside a warm wall: 41, 75 and 94 % liquid at a quarter, a half and three quarters of the melting time against the measured 44, 76 and 94 % of Vogel & Bauer 2018). Gallery 510, recipe 510.
- **Two printed heat sinks against their measurement (step 30, stage V1).** The air-cooled sinks of Park et al. (2025, CC BY 4.0) are rebuilt as conjugate cases: an array of rectangular pins from its dimensions and a topology-optimised sink whose fins are traced from the published layout, both in the 7 mm duct of the rig from 6 to 30 Pa. On the medium meshes the computed thermal resistance is 3 to 4 % (pins) and 1 to 3 % (optimised) above the measured one, and the gain of the optimised sink at 12 Pa is 34.6 % against 33.4 % measured; mesh refinement, properties that follow the temperature and the tolerance of the tracing each raise the computed value by 1 to 8 %, so the supported claim is an agreement within about 10 % and a gain within 2 to 3 points. New: `examples/meshes/printed_heat_sink.py` with the traced layout, the cases `cht_printed_heat_sink_pins.toml` and `cht_printed_heat_sink_optimised.toml`, the measured values and `compare.py` in `examples/studies/printed_heat_sink/`, `tools/plot/printed_heat_sink.py`, the check command `python3 tools/check/printed_heat_sink.py`, gallery and recipe 511. No solver code changes.
- **Melting and solidification, third stage: a sharp front.** `[energy.melting] front = "sharp"` places the front of a pure substance as a plane inside the cell that melts or freezes, for the heat and for the friction of the melt beside it. On Neumann's freezing front the error of the temperature is two to eight times smaller on the same mesh, the flow past growing ice is right within 0.9 % on 40 cells (3.6 % before). The enthalpy method stays the default and the only one for alloys. Gallery 512, recipe 512.
- **A continued run with buoyancy starts with the right body force.** A transient case with `[buoyancy]` that was continued from `restart.h5` took its first step with the body force of the start temperature instead of the loaded one, and jumped. A continued run now equals an uninterrupted one bit for bit.
- **Melting and solidification, fourth stage: the change of volume.** A phase of `[vof]` can melt and freeze (`[[vof.phase]] melting`) with a solid of its own density: ice takes 9 % more room than its water and lifts the surface, a metal or a wax draws it down. New cases `freezing_column.toml` (water that freezes from below, exact: 10.616 mm of ice, the surface 0.714 mm higher) and `ice_cup.toml` (water in an open mould that ends with a hump). Gallery 514, recipe 514.
- **Residual stress of a part that freezes.** A structural case with `[solidification]` marches through the temperatures of a transient flow run: metal that falls through its solidus starts without stress, shrinks, and yields with E(T) and a yield stress over the temperature. The solidifying slab of Weiner & Boley is met within 0.13 % of the yield stress. New cases `stress_lattice_cooling.toml` and `structure/stress_lattice.toml`: a cast lattice whose thick bar ends in tension and whose thin bars end in compression. Large parts are solved by conjugate gradients. Gallery 515, recipe 515.
- **Ice in pipes, tanks and heat stores.** `[buoyancy] expansion = "curve"` takes the density curve of the fluid in the body force, so that water is densest at 4 °C and ice grows where it does in a real tank. New cases `ice_store.toml` (ice around five cold pipes), `freezing_pipe.toml` (the steady ice in a cold pipe, against Graetz's heat transfer) and `ice_front_convection.toml` (ice on a cold wall beside warm water, against the measurement of Wang et al. 2020). Gallery 516, recipe 516.
- **Rust 1.101.** The sources pass the clippy of the new stable release again; no result changes.
- **Mesh quality: the pieces of a wall face count as one face.** A polyhedral mesher that keeps a curved wall exact writes the wall face of a thin wall-layer cell as small faces round the wall point in its middle. Taken one by one, nearly every such face read above 70 degrees non-orthogonality, although the cells sit squarely on their walls: 86,527 of 87,873 boundary faces on a KoflCraft mesh of two tubes, 379,419 on a heat exchanger. The quality report (`foehn mesh`, the start of a run) now judges the boundary faces of one cell that lie side by side on a smooth wall as one face (11 and 1,231 on those meshes) and says how many pieces it joined. The solver's coefficients are unchanged. The largest and mean non-orthogonality of the built-in polygon test meshes read lower for the same reason (65.5 to 36.9 degrees on the plain one).
- **Melts and other fluids whose viscosity follows the flow (plastics, first stage).** A material with a `[materials.<name>.rheology]` table has a viscosity by the shear rate, and with a shift by the temperature and the pressure too: `power_law`, `cross`, `carreau_yasuda`, `herschel_bulkley` (pastes with a yield stress) and `cross_wlf` (thermoplastic melts). `[energy] viscous_heating` heats the melt with the viscosity of the law. A power-law fluid in a slit lies on its exact profile at second order for the indices 0.3 to 1.5, its friction heat on the exact temperature; a melt pressed through a slit die is seventeen times thinner at the wall than in the middle and warms by 3 K there. New fields `viscosity` and `shear_rate`, new cases `power_law_slit.toml`, `power_law_slit_heating.toml` and `melt_slit_die.toml`, one check command `python3 tools/check/rheology.py`. Laminar single-phase flows in this stage; mould filling is the next one. Gallery 519, recipe 519.
- **LES with two fluids on a GPU** (#507): the dam break runs 5.2 times as fast on a Quadro RTX 4000 as on the CPU of that machine, with the same fields to 1.6·10⁻¹⁰ of their range. Gallery 507.
- **Liquids as particles: the friction of walls that turn.** With `walls = "wall-function"` a turning wall, and a wall under a turning liquid, gets the stress of its own boundary layer, which is thinner than that of a flat plate: laminar from the similarity solutions between von Kármán's disc and Bödewadt's turning liquid, turbulent from von Kármán's momentum integrals with a turning core (D514). A disc in a closed housing had a third too little torque; it is now 4 % (Re = 10⁶) and 8 % (Re = 10⁵) below the measurements of Daily & Nece, and laminar discs lie within 3 % of the exact solutions, with boundary layers a fifth of a particle thick. The gear in oil of gallery 499a has 0.14 and 0.32 N m at 1000 and 3000 rpm, where it had 0.09 and 0.19 (measured: about 0.41 and 1.4). Along a wall with the wall function the pressure now follows the acceleration of the liquid, not of the wall. The law of the wall also costs less: it takes the fast root of the pair sums and is worked out once per flat wall, so the disc runs 30 % and the gear in oil 14 % faster than before. Results of cases with the wall function change. New case `disc_in_housing.toml`, check command `python3 tools/check/sph_disc.py`. Gallery 521, recipe 521.
- **The closures of a large-eddy simulation of two fluids, compared on meshes 2 to 6 times too coarse (step 38, LM5)**: 84 coarse runs against two fine ones, in Rayleigh–Taylor mixing and in turbulence that decays around two flat interfaces. The k equation holds the energy of the turbulence at every mesh ratio; the flux of the volume fraction pays where gravity mixes the fluids, best with twice its constant on coarse meshes; the subgrid surface tension, the damping and the upwind cap at the interface do not. The defaults stay as they were. Gallery 522, recipe 522, new case `les_vof_decaying_turbulence.toml`, check command `python3 tools/check/les_vof_closures.py`.
- **`foehn call post.aposteriori`** filters a fine run of two fluids to the mesh of coarse ones and compares energy, spectra, interface area, thickness of the mixed layer and drops at every common time.
- **Faster start** of cases whose volume fraction or body is given by an expression: cells are sampled densely only where the expression changes, with the same bits as before. A wavy interface on 746 496 cells was ready after 4 minutes on two busy cores; before, 25 minutes were not enough.
- **Fog of other vapours (fog track C11).** `[fog] vapour` condenses n-heptane, n-dodecane, iso-octane, methanol or ammonia as well as water, or any other species whose liquid `[fog.liquid_properties]` describes (Antoine equation, surface tension, critical temperature, specific heat, latent heat). n-Heptane in a small supersonic nozzle condenses at 167 K, measured 165 K, with twice the measured number of droplets and nothing fitted.
- **Fog in a reacting gas.** `[fog]` runs with `[chemistry]` (laminar rates, `edm`, `edc`, `pasr`): reactions and condensation act in the same time step. The exhaust of a hydrogen burner that burns on in winter air makes its white plume at −35 °C and stays clear at −20 °C, on the exact mixing line of Schmidt and Appleman within 0.3 %. New cases `fog_hydrogen_exhaust.toml` and `fog_heptane_nozzle.toml`, check `tools/check/fog_vapours.py`. Gallery 523, recipe 523.
- **`output.derived = ["fog-saturation"]`** writes the saturation ratio and the dew point of whatever vapour condenses. The liquid library has methanol and ammonia, also for sprays and cavitation.
- **Under-expanded round jets with their Mach disk.** The all-speed solver now computes the free jet of a round nozzle at 10 and 15 times the ambient pressure to a fully converged steady state, with the Mach disk 2 to 4 % downstream from its measured place (Ashkenas & Sherman 1966). Fixed on the way: false friction heat on symmetry and wedge planes, which broke the axis of axisymmetric turbulent flows, an ω of k-ω SST that stuck at its lower limit where outside air enters, and wedges of meshes of several blocks that were refused. The older case of a jet started from still air (gallery 403d) now converges to 10⁻⁷ in 1226 outer iterations; it had not settled after 3000. Gallery 524, recipe 524.
- **Gas radiation models against published enclosures (RA4).** The new tool `radiation.enclosure` solves a 2D or 3D box with prescribed temperature and H₂O/CO₂ fields with several gas models side by side: the WSGG sets, FSCK and SLW look-up tables, a grey gas. It solves by Monte Carlo and, between black walls, also along rays without noise. On the eight enclosures of Goutière et al. (2000) and Coelho (2002), FSCK and SLW give the wall flux within about 5 % of the published narrow-band results, FSCK with spectral groups within 2.5 % in the long flame; WSGG is 7 to 23 % high in the flames. For water vapour or CO₂ alone use the one-gas WSGG sets, not the mixture sets (gallery 525).
- **FSCK and SLW tables of steam and CO₂ at 1000 K** from the open HITRAN2020 lines, with the case that builds them (`lbl_hitran_1000k_tables.toml`).
- **Monte Carlo radiation on a GPU confirmed.** On a Tesla T4 every tally is bitwise the CPU's in four cases, 5.4 to 15.4 times faster than two CPU threads.
- **Layers at rest stay at rest in the two-fluid model.** With `[two_fluid] pressure_force = "face"` the false currents at a sharp interface are gone: air on water lies still to 1.3·10⁻⁵ m/s (12 m/s before), oil and water that separated calm down to 0.75 mm/s (9 cm/s before). Air over water sloshes at the period of linear theory within 0.4 %. `initial` of a phase now takes an expression, so a run can start from layers. New cases `two_fluid_oil_water_layers.toml` and `two_fluid_sloshing_layers.toml`. The default force is unchanged. Gallery 526, recipe 526.
- **Dense sprays: the liquid takes its room from the gas, and the exchange
  spreads over a sphere (Spray A, SA4 part 2, D316).** `[spray.coupling]
  spreading_radius` averages the gas a parcel sees and spreads its momentum,
  heat and vapour over the cells within a fixed radius, so the coupling does
  not follow the cell size; `liquid_volume = "displaces-gas"` solves the gas
  equations for the gas share of each cell. New case `spray_a_dense.toml`
  with both and with drop collisions, one check command
  (`tools/check/spray_dense.py`).
- **Fixed: the gas stayed too hot with the Peng-Robinson droplet surface.**
  With `[spray.evaporation] equilibrium = "peng-robinson"` the gas booked the
  enthalpy of its vapour with the latent heat of the surface at the gas
  temperature, zero above the critical mixing temperature (651 K at 6 MPa).
  A box where all of the fuel evaporates ended at 847.5 K, now at 828.4 K as
  with Raoult's law. Runs with that surface change: cooler gas, slower
  evaporation, longer liquid lengths.
- **Fixed: a mass source in a gas at rest was reported as a divergence**
  when nothing flows in the first step (the continuity residual overflowed).
- **Quick start: from an STL to a picture of the flow** ([docs/quickstart.md](docs/quickstart.md)).
  Hot water from a side branch mixes into cold water in a pipe: name the
  openings in MurmelCraft, mesh in KoflCraft, compute in Foehncraft, look at
  the result in MurmelCraft, first on a coarse mesh (40 s) and then on a
  finer one, once by hand and once with an AI assistant, with help for the
  usual setup problems. The input files are in `examples/quickstart/`;
  `check.sh` there runs the whole chain and prints PASS or FAIL per step.
- **Elastic structures that the flow bends** (#529, stage MS6, L53): `[[structures]]` in a flow case couples beams, shells or solids with the flow in both directions, inside every time step. A steel reed valve opens and closes in water; an elastic bottom under a liquid with 29 times its mass follows the exact motion to 0.6 % of the amplitude, and FSI1 of Turek and Hron gives a drag of 14.28 (14.29) and a tip lift of 0.81 mm (0.82 mm). New keys `[mesh_motion] structure` and `stiffness`; new codes MOV012 to MOV014. Gallery 529.
- Contact of a structure in time (`[[contacts]]`): the search for the touching nodes no longer goes in circles when many nodes land at once; a line search on the energy of the step ends it. Before, the run stopped with STR001 and asked for a smaller time step.
- **Detonations and blast waves on an explicit path, and a detonation in the container with the relief plate (relief valve stage RV6, D560, D561, #530).** `[compressible] method = "explicit"` solves the Euler equations of a mixture by a Godunov scheme (HLLC and HLL fluxes, limited linear reconstruction, two-stage Runge–Kutta, Courant number `courant`) beside the all-speed form, on the same case file and with the moving plate, its mesh and its seal; about one microsecond per cell and step, mass and energy closed to round-off, bitwise restart and thread counts. `[chemistry.detonation]` ignites shocked hydrogen-air after the induction time of `konnov-h2` (a shipped table) and burns it to its equilibrium with dissociation. A shock at Mach 4.8 lies within 0.42 % of the exact solution, a detonation runs at 1993 m/s against the exact 1986 m/s of its gas. In the 6 m container the wave reaches the far wall at 2.9 ms, when the plate has lifted less than half of its way. Refused with a named key: turbulence, gravity, radiation, sprays, two phases, ranks, a GPU. New: cases `shock_tube_mach5.toml`, `detonation_tube.toml`, `hydrogen_container_detonation.toml`, `tools/plot/detonation.py`, the check command `python3 tools/check/relief_valve_detonation.py`, gallery and recipe 530. D414 is opened for this path only.
- **A flame between stacks of cargo turns into a detonation while the relief plate opens (relief valve stage RV7, #531).** On the explicit path the flame-speed closure and the ignition by induction time run in the same gas: a burnt kernel of 8 cm lights 30 vol% hydrogen in the loaded container, the flame speeds up over the stacks and opens the plate at 21 ms, gas ahead of it ignites by itself at 25.2 ms, and a detonation that settles at 1979 m/s (exact Chapman–Jouguet speed 1991 m/s) strikes the far wall at 26.8 ms with 43 bar. The wrinkling factor of the burning speed is a set value, so the case shows the mechanism and does not predict a transition. The report now counts the burnt hydrogen net of what the equilibrium of the hot gas sets free again, by the way its gas ignited. New: case `hydrogen_container_ddt.toml`, `tools/plot/detonation.py ddt`, a step of `tools/check/relief_valve_detonation.py`, gallery and recipe 531.
- **Coil springs from their wire, with coils that land one after another (relief valve stage RV9, #532).** `helix` winds a `[[beams]]` line into a cylindrical or conical coil, and the new tool `structure.coilcurve` presses it between two rigid plates: the solver steps exactly from one contact to the next and gives the force curve, the spring as a `table` for a body or a flow case with its mass, and the shape of the wire at every deflection for pictures. The stiffness converges at second order to the exact solution of the curved wire (0.4 % with 48 beams per turn), a nesting cone lies within 3 % of the closed law. Small rotations, no contact between coils. New: case `relief_valve_coil.toml`, `tools/plot/coil_spring.py`, the check command `python3 tools/check/relief_valve_spring.py`, gallery and recipe 532.
- **The loaded container in three dimensions under a plate on four coil springs (relief valve stage RV8, #533).** Half of a 20 ft container with 378 000 cells, a square vent and plate and six blocks of cargo: a flame of 30 vol% hydrogen lifts the plate off at 24 ms, gas ignites by itself at 27.7 ms, and a detonation strikes the far wall at 29.9 ms with 39 bar while the plate has lifted 50 of its 100 mm. The springs push with the table that `structure.coilcurve` computed from their wire, and the pictures draw the wire at the lift of the plate. New: `[mesh_motion] morphing = "column"` for a plate that lifts far off a flat seat (every column of cells shares the lift evenly), case `hydrogen_container_3d.toml`, `tools/plot/container_3d.py`, `tools/check/relief_valve_3d.py`, gallery and recipe 533. A continued run of the explicit path now reports the highest pressure and the first ignition of the whole run. A demonstration, not validated.
- **A turbulence model per fluid region** (D194, stage MF-C). `[regions.<name>] turbulence = "laminar"` switches the model of `[turbulence]` off in one fluid: laminar gas or oil in narrow passages beside a turbulent stream in one conjugate case. `turbulent_prandtl` gives a region its own Pr_t. New case `flow/cht_laminar_gas_turbulent_water.toml`: the air within 0.12 K of the exact laminar solution, where one model for both fluids is 16 % off in the heat. REG011 refuses what cannot run; the log names the model of every fluid part. Gallery and recipe 534.
- **Conjugate cases write the turbulence fields** (k, ω or ε, the eddy viscosity and the derived turbulence fields); before, they were missing from the output of every case with solid regions.
- **Fix: the largest eddy viscosity ratio of a case with several fluids** in the log and the report is now the maximum of the ratio of every cell; it used the largest eddy viscosity over the viscosity of that one cell.
- **A search of the solver settings (D566).** `foehn study settings FILE` (tool `study.settings`) looks for solver settings of a flow case that give the same answer at less cost. It runs the case with tight tolerances as the reference, then as it is, then candidates over case keys (your own `parameters`, or the usual settings of a steady segregated, steady coupled or transient case): one setting at a time, the best single changes together, then generations bred from the Pareto front, under a required budget of `evaluations`. Every candidate is read as a case before it runs and stops at `cap` times the cost of the case as it is. The answer is judged by the deviation of boundary pressures, mass flows and forces, the kinetic energy and the heat flows from the reference, or by the `[[monitor]]` entries of the case. The result (`settings.json`, `settings.md`, `front.csv`, `front.svg`) holds the Pareto front of cost (wall time, outer or linear iterations) against deviation, the effect of every setting alone, the fastest settings with the same answer ready for `--set`, the gain at the stopping test of the case where those settings stop earlier, and with `transfer` their check on a finer mesh, with the verdicts `defaults-stay`, `faster-settings`, `confirmed`, `weaker-on-finer-mesh` and `not-confirmed`. Wall times are repeated in turn and a gain has to exceed the measured spread of the case as it is; a candidate that fails a check or raises a warning the case does not have is out; when the case as it is does not hold on the finer mesh, nothing is confirmed. Diagnostic `TOOL008` for a search that cannot start. Three searches of the catalogue (gallery 535): the channel with a heated solid wall runs 81 % faster with the same answer (80 % on the finer mesh), mostly because its case file asks for a tighter energy solve than the answer needs; the start of the transient cavity gains 23 % that shrink to 8 % on the finer mesh; the coupled backward-facing step keeps its settings. New in `foehncraft-opt`: non-dominated sorting, crowding distance and offspring over discrete levels. Check command `python3 tools/check/settings_search.py`, chart `tools/plot/settings_front.py`, recipe 535.
- **A far field for the all-speed solver.** `type = "far-field"` closes a box in the open air: it takes the stream far away, and every face finds out by itself whether gas enters or leaves, below or above the speed of sound. A diamond airfoil at Mach 2 in a box of it has the exact lift to 0.2 % and the exact wave drag to 0.4 %; a round sound pulse leaves the box of Tam & Webb (1993) within 4 % of its exact solution. Pressure outlets now also take the composition of the gas that enters through them. Gallery 536, recipe 536.
- **A scalar that grows without bound no longer passes as converged.** The scale of its residual overflowed, the residual read zero and every check passed. The run now ends as a divergence (`RUN014`).
- **What changes my pressure drop? The first adjoint solver (L17, stage A1).** `foehn adjoint case.toml` gives the derivatives of any monitor of a steady laminar case (pressure drop, force, torque, mean value, an expression of them) by any numbers of its case file, such as the inlet speed, the outlet pressure or the viscosity. One linear solve per monitor is enough for all of them. It also writes maps of what a force, an obstacle or a flow through a wall at each point would change, the gradient that a topology optimisation follows. `--check` compares every derivative with three other ways to compute it. New `[adjoint]` table, tools `adjoint.solve`, `gradient.check` and `adjoint.estimate`, case `adjoint_bend.toml`. Turbulence, energy, periodic boundaries and the derivative by the shape are later stages; such a case is refused with the reason. Gallery 537, recipe 537.
- `foehn mcp` gives the threads that run tools 8 MB of stack: in a build without optimisation the start of a run overflowed the 2 MB of a default thread and ended the server.
- **A reacting afterburner on the all-speed solver.** Methane burns behind two flame holders in the exhaust gas of a turbine at Mach 0.2, and the hot gas leaves through a converging-diverging nozzle as an under-expanded plume in flight at Mach 0.8, in one steady run: 48 % more thrust than with the afterburner off at the same air flow. Fixed on the way: the eddy dissipation model without its Arrhenius cap (`edm = { kinetic_limit = false }`) also ran the reverse of a reaction and so took CO₂ apart; it now runs the first reaction of a pair only. Gallery 538, recipe 538.
- **Liquids that carry sound, and vessels behind an outlet.** `density = { form = "compressible-liquid" }` gives a liquid its speed of sound in the all-speed solver: the pressure rise and the period of a water hammer are exact to 0.1 %. `plenum` on a pressure outlet puts a vessel behind it that fills and empties with the flow, without a mesh, with an optional nozzle; a tube with a vessel at its end keeps its exact tone. A liquid that falls below zero pressure is named (CMP014). Gallery 539, recipe 539.
- **Real-gas mixtures in the low-Mach solver (Spray A, SA5, D317).**
  `[species] equation_of_state = "peng-robinson"` takes the density, the
  enthalpy and the c_p of a mixture of N2, O2, CO2, H2O, AR and n-dodecane
  from the Peng-Robinson equation of state at the operating pressure, the
  equation the droplet surface already uses (`k_ij` sets the interaction
  parameters). A species that diffuses carries its partial enthalpy. Liquid
  n-dodecane that evaporates in a box lies on the adiabatic mixing line of
  the same equation. A steady jet of
  supercritical n-dodecane is twice as dense as the ideal gas says and
  cools to 683 K, below both streams. New case `fuel_jet_supercritical.toml`, one check
  command (`tools/check/real_gas_mixture.py`).
- **Closed fluid parts beside other fluids** (D194, stage MF-B completed, check V7.34). A gas or a liquid sealed between solids no longer needs a pressure boundary: it gets a reference cell of its own. Every fluid has its own buoyancy (`[regions.<name>.buoyancy]`: reference density and temperature, β, or none), and with `[energy] thermodynamic_pressure = "closed-volume"` every closed gas keeps its mass and finds its own pressure p₀, in steady runs, in time and through a restart. New case `flow/cht_triple_glazing.toml`: a window with argon and krypton gaps, 27 and 74 mbar below the outside at −10 °C, heat through the gaps within 2.2 % of theory. The log and `flow.json` list the closed parts. Gallery and recipe 541.
- **Fix: a restart of a conjugate case with variable density** took the density of the start temperature instead of the saved temperature for its first step.
- The start pressure of every fluid part comes from its own pressure boundaries also with gravity.
- **Quick start: a mesh of blocks and local refinement**
  ([docs/quickstart.md](docs/quickstart.md)). The heated T-junction on an
  automatic mesh of 27 blocks, and on meshes refined where the pressure
  gradient or the turbulence intensity of a finished run is largest
  (`examples/quickstart/refine.py`). `judge.py` compares them all with a
  reference mesh: refinement halves the temperature error near the branch,
  only the mesh that is finer everywhere also helps further downstream.
- **Thin walls between two fluids** (D194, stage MF-D, check V7.33). `[interfaces.<name>] thin_wall` may now part two fluid regions whose cells touch: every face between them is a no-slip wall of each stream (with its own y⁺ and thermal wall function) and carries t/k in the energy equation, so plates, foils and thin tubes need no cells. The counterflow exchanger of gallery 206 with its plate as a thin wall gives the duty of the meshed plate within 0.07 %, two turbulent air streams on a plastic plate within 0.01 %.
- **Heat exchanger numbers**: `[[output.exchangers]] hot = …, cold = …` gives duty, effectiveness, NTU, UA, capacity rates and bulk temperatures between two streams of any conjugate case, in the log, in `flow.json` and as log columns `exchanger.<name>.*`. A run whose two streams disagree by more than 2 % warns (EXC002).
- New case `flow/cht_plate_stack.toml`: heat recovery between six air channels in counterflow, parted by corrugated plastic foils. Gallery and recipe 543.
- **Mould filling (plastics, second stage, part one).** A melt with a viscosity law fills a cavity that holds air: `[[vof.phase]] rheology` gives one phase of a volume-of-fluid run its law, `[vof.venting]` lets the air out through the walls as the vents of a mould do, and the new field `fill_time` holds the time at which the melt reached each cell (its lines are the fronts, a notch in them a weld line). A power-law melt fills a slit with the exact pressure gradient behind the front (−0.8 % on 16 cells across), the front where the mean speed puts it and the volume of the melt exact; a hot melt in a cold slit leaves a frozen layer at the walls and needs half again the gate pressure; in a thin 3D cavity two fronts meet behind a core pin. For a fluid ten million times thicker than the air beside it the pressure corrector now takes the density of the new time in a cell the melt has just entered. New cases `mould_filling_slit.toml`, `mould_filling_cold_slit.toml` and `mould_filling_pin.toml`, one check command `python3 tools/check/mould_filling.py`. Not yet: a weld-line field, trapped air, short shots, the transposed stress at the front, a measured case. Gallery 544, recipe 544.
- **ECN Spray A against its measurements (SA6).** New case `spray_a.toml`:
  the inert diesel reference spray (n-dodecane at 150 MPa into gas at 900 K
  and 22.8 kg/m³) for 1.4 ms with everything built for it: the
  Peng-Robinson droplet surface, distorted drops, drop collisions, the
  liquid that takes its room from the gas and the exchange over a sphere.
  Liquid length 10.4 mm (measured 10.0 and 11.1 mm by two methods), vapour
  penetration 54.1 mm at 1.4 ms (measured 55.1 and 53.8 mm); the fuel on the
  axis is right at 20 mm and 15 to 24 % too lean from 25 mm on.
  `python3 -m tools.plot.spray_a` downloads the measured data and draws the
  comparison; one check command (`tools/check/spray_a.py`).
- **Faster runs on many CPU cores.** The coarse multigrid levels and the rebuild of the multigrid now use all cores, and the square root is the one of the processor. On 4 cores a 1M-cell duct takes 11.5 s instead of 15.0 s, a strongly stretched mesh 12.1 s instead of 21.9 s. The results are bit for bit the same as before, for any number of threads.
- **Weld lines, trapped air and short shots (plastics, second stage, part two).** A mould can now be filled at a given gate pressure and closed like a real one: with `[vof.venting] open = true` the air leaves through the vents alone, so the filling takes the time the melt allows and stops where the melt freezes faster than the pressure can push it. `[output] derived = ["filling"]` writes the angle at which two fronts met (`weld_angle`: below about 135° a weld line, above it a meld line) and the cells that fill last (`air_trap`, where a vent belongs). Behind a core pin the fronts meet at 34° and open to 136° within 4 mm; two gates fill a closed slit to its last cell and leave a weld line one cell wide; a cold slit 1 mm high takes 10.5, 18.5 and 29.4 mm of its 40 mm at 15, 40 and 80 bar. The front at a given pressure follows its exact law within 1 mm. The fill time is now taken within the time step. New cases `mould_filling_two_gates.toml` and `mould_filling_short_shot.toml`; `python3 tools/check/mould_filling.py` checks both parts. Not yet: air that is compressed in a pocket, the temperature of a weld, a measured case; after a cavity is full the pressure levels out slowly (the packing stage follows). Gallery 547, recipe 547.
- New case `flow/cht_tube_fin_cell.toml`: one cell of a **tube-and-fin heat exchanger** with laminar air between aluminium fins and turbulent water in copper tubes, two fluids and two solids in one run (check V7.35). Fin efficiency within 1.9 % of Schmidt's formula, grid uncertainty of the heat 0.4 %. Mesh script `examples/meshes/tube_fin_cell.py`, step `fins` in `tools/check/heat_exchanger.py`, gallery and recipe 548.
- **Dense particle flow: fluid beds (MP-PIC; sugar drying, variant B).**
  `[spray.dense]` lets the parcels of a spray fill a good part of the room:
  the gas flows through what they leave, with the drag (Gidaspow, Wen-Yu,
  Beetstra, Ergun) and the heat and vapour transfer (Gunn) of a crowd; a
  particle stress keeps them below close packing and collisions damp their
  velocities. `[[spray.fill]]` lays a bed in at the start. New cases
  `spray_fluidisation.toml` (pressure drop of a bed of glass beads) and
  `spray_sugar_fluid_bed.toml` (a sugar fluid bed dryer-cooler), one check
  command (`tools/check/sugar_fluid_bed.py`).
- **Fixed: `t_mean_k` in `spray.csv` of wet solids** divided their enthalpy
  by the specific heat of the liquid (98 K for sugar at 330 K); it is now
  the mean temperature of the parcels.
- **A slow or diverging run says why.** Every run writes the seconds of its phases per iteration (`timing.csv`), names each iteration that took much longer than the others with the reason (`RUN029`), and says what costs time and which setting helps, also while it runs (`foehn post timing DIR`, tool `post.timing`). Slow runs show a row of the log at least every half minute. A diverged SIMPLEC run whose pressure solver stood at its limit names SIMPLE as the fix (`DIV007`). Gallery 550, recipe 550.
- **Rotating zones and blade sectors for the two-fluid model (step 36, part of CV5).**
  `[[mrf]]` works with `[two_fluid]`: every phase has its own flux relative to
  the turning zone and its own Coriolis force, and the added mass takes the
  acceleration of the turning frame into account. Turned periodic pairs
  (`rotation_angle`) also run in time, with k-ω SST, in rotating zones and
  with the two-fluid model, so a pump or a propeller needs the mesh of one
  blade passage. Checked against the drift of bubbles in turning water and
  against the whole ring. New study: air in a stirred vessel with three
  blades.
- **An exhaust valve on the all-speed solver.** A valve of 41 mm at fixed lifts of 1 to 6 mm, and opening while a cylinder of 2 litres at 5 bar empties, against the bench of Winroth, Ford & Alfredsson (2018): choked in the gap, Mach 2 to 3 behind it. From a lift of 2 mm the fixed valve passes 3 to 7 % more than measured, at 1 mm 29 %. While it opens it passes what it passes at a fixed lift, within 2 %; the bench found 23 to 30 % less, which stays open. `examples/meshes/poppet_valve.py` makes the mesh for any lift from 1 to 8 mm. Gallery 552, recipe 552.
- **Where cavitation erodes a wall (step 36, CV6).**
  `[two_fluid.cavitation.erosion]` adds up the energy that collapsing vapour
  gives up and sends it to the walls by the solid angle of every face:
  `erosion.csv` over time, `erosion_<wall>.csv` with energy, mean power,
  aggressiveness and largest pressure per face, and three fields. Run on the
  erosion rig of LEGI Grenoble: the model finds the ring on the plate, 7 to
  8 mm closer to the inlet than the deepest measured damage.
- **Packing and holding (plastics, third stage).** A melt can now be compressed: `[vof.phase.pvt]` gives the melt of a filling its specific volume by pressure and temperature, as the two-domain Tait law of the data sheets or as a constant compressibility and expansion. A holding pressure then presses more melt into the full cavity while it cools, the pressure at the end of the flow path falls behind that at the gate as the part freezes, melt runs back when the gate lets go too early, and a part that cools without pressure leaves voids. `[output] derived = ["packing"]` writes `melt_density` and `volumetric_shrinkage`; the column `pvt_mass` of `vof.csv` is the weight of the part. A slit held at 400 bar for 2.7 s gains 5.8 % of its weight (4.7 % at 200 bar, 6.7 % at 600 bar). Behind a gate 0.6 mm high the gate freezes after 0.7 s: the weight of the part stops rising with the holding time (78.7, 80.8 and 80.9 mg for 0.45, 0.9 and 3 s), and the cavity pressure falls from 385 bar to that of the air in 1.7 s while the machine still pushes. Exact checks: a pressure spreads through a compressible melt between two walls like heat, within 1.5 % of the exact curve; a melt heated in a closed cavity builds β ΔT/κ to four digits; cooled, it leaves the exact void. The pressure equation of such a melt now moves it as a melt between walls moves (the momentum rows answer a unit pressure gradient), so the pressure of a full cavity settles at once; fillings without a `pvt` table are unchanged. New cases `mould_packing_slit.toml`, `mould_packing_gate.toml`, `melt_pressure_diffusion.toml`, `melt_heated_cavity.toml`; `python3 tools/check/mould_packing.py` checks the stage. Not yet: a no-flow temperature (frozen is the cap of the viscosity), stress in the frozen layer, a GPU run, a measured cavity pressure curve. Gallery 555, recipe 555.
- **Hexahedral meshes refined where a finished run asks for it**
  (`[mesh.refine]`, first step of L14). The cells with the largest pressure
  gradient, turbulent kinetic energy or any other field of a result file are
  halved, several quantities together within one share of the volume; wall
  cells can keep their height and with it y⁺
  ([gallery 557](docs/gallery/meshes.md#refine-by-result)). The
  [quick start](docs/quickstart.md#8-split-the-hexahedra) has a new step
  with it on the block mesh of the T-junction.
- **Cavitation nuclei as parcels, and the hybrid with the vapour (step 36, CV7).**
  `[nuclei]` carries the gas nuclei of a liquid through a transient flow.
  Each follows the equation of Keller and Miksis, so small nuclei pass a low
  pressure that lets large ones cavitate (Blake's threshold). With
  `[nuclei.hybrid]` a bubble that outgrows a tenth of its cell becomes vapour
  of the two-fluid model, and vapour that shrinks comes back as a parcel.
- **Crystallisation by cooling rate (plastics, fourth stage).** A melt can now crystallise: `[vof.phase.crystallisation]` carries the model of Nakamura with the melt (the transported scalar `nakamura`, θ = ∫ K(T) dt; relative crystallinity 1 − exp(−θⁿ)), with the rate K(T) after Hoffman and Lauritzen (optionally with nuclei that grow in number with the undercooling) or as a bell curve. The crystals set their heat of fusion free in the energy equation and thicken the melt (a viscosity factor by crystallinity). `[output] derived = ["crystallinity"]` writes the mass share of crystal, and every probe has it as a column. A viscosity law also takes a `no_flow_temperature`, below which the melt has set. In the packing slit a melt of which half can crystallise sets at the wall after 2.4 s; its core holds at 117 °C for three seconds while it crystallises and is done at 9.5 s, 2.3 s later than without the heat; the pressure still in the cavity then stays locked in after the gate lets go. Exact checks: the Avrami curve at a constant temperature to round-off, the temperature rise of an insulated melt (25.00005 K of 25 K), and cooling at 5, 20 and 600 K/min against the integral of the rate (peak within 0.05 K). Against measurements: with the published kinetics of a polypropylene the peak lies 3.6 and 2.2 K above measured calorimeter peaks at 5 and 20 K/min (band 10 K, set beforehand) and 14 K below at 600 K/min, outside the band: fast cooling is an open gap. New cases `mould_crystallisation_slit.toml`, `crystallisation_isothermal.toml`, `crystallisation_insulated.toml`, `crystallisation_cooling.toml`; `python3 tools/check/crystallisation.py` checks the stage. Not yet: flow-induced crystallisation, a rate that follows the pressure, a specific volume that follows the crystallinity, a GPU run. Gallery 560, recipe 560.
- **A cavitating propeller (step 36, CV5).** The Potsdam propeller VP1304,
  one blade passage in the frame of the blade, with and without cavitation.
  New on the way: the flux of a turning frame closes in cells with warped
  faces, and a two-fluid run can start from the restart file of a steady run
  of the liquid. `examples/meshes/pptc_propeller.py` writes the mesh from the
  CAD file that SVA Potsdam offers for download.
- **Whole moulding cycles with the mould and its coolant (plastics, fifth stage).** The cavity walls of a moulding can now be a mould: `[mould]` puts steel with its heat capacity behind the named walls (a plate per wall face, cut into layers) and a coolant with its heat transfer coefficient behind the steel. A run is one cycle; the next starts from the steel of the one before (`start_from`, the file `mould_walls.csv`), after a pause with the mould open (`open_time`), so that a few runs warm the mould up to its periodic state. The new table `mould.csv` is the heat account of a cycle: the heat through the gate, into the mould, to the coolant, held by the steel and left in the part, and `ejection_temperature` with `ejection_share` names the time from which the part can come out. In the crystallising slit behind 10 mm of steel and a coolant of 40 °C the cavity wall peaks at 51.5 °C in the first cycle and at 58.2 °C from the fourth on; the coolant then takes the 33.9 J per cycle that the part gives the steel, and the part is ready to eject at 11.5 s in place of 10.9 s in the cold mould. Exact checks: the wall temperature of a steady heat flow through melt, steel and coolant film (to 10⁻⁹), and the books of a closed mould (part + mould, mould = held + coolant, to round-off). The mould side of the account is exact in every cycle; the cavity side misses 1.3 % of the heat that comes in, lost during the filling, and with a compressible melt the heat of the volume it gives up leaves the books of the energy equation (5.6 %, shown as `shrinkage_heat`). New cases `mould_cycle_slit.toml`, `mould_wall_steady.toml`, `mould_cooled_box.toml`; `python3 tools/check/mould_cycle.py` checks the stage. Not yet: heat along the steel, cooling channels as geometry, ejector forces, a measured mould to compare with, a GPU run. Gallery 562, recipe 562.
- **The stress, the shrinkage and the warpage of a moulded part (plastics, stage R2).** The stress march of the structure solver (`[solidification]`) now takes the melt pressure of a moulding run (`pressure`, `pressure_reference`): the melt carries its pressure, and every layer starts from the pressure at which it set, the frozen-in pressure. `set_field` and `set_above` let a field such as the crystallinity decide where the part is solid, `held` names the surfaces the mould holds, `release` the time it lets go of all of them at once, and a material can relax its stress with a `relaxation_time` over the temperature. The results gain the fields `frozen_pressure` and `set_temperature`. Two cases: the strip of the moulding cycle (7.0 MPa of compression at the skin, 2.9 MPa of tension in the core, 0.22 % shorter than the cavity) and the same strip moulded between a cold and a warm wall, which bows by 0.16 mm over its 40 mm. Checked against exact layer formulas for the stress, the shrinkage and the curvature. Ejector pins, ejection forces and friction are not part of this stage. Check command `python3 tools/check/moulding_stress.py`, gallery and recipe 564.
- **The orientation of short fibres (plastics, stage P6).** `[fibres]` carries the orientation tensor of short fibres with the flow and turns it by the law of Folgar and Tucker: `interaction` (the coefficient C_I), `aspect_ratio`, `closure` (`hybrid`, `quadratic` or `linear`) and `initial`. The six components are the new fields `fibre_xx` to `fibre_zx`; in a filling the law acts in the melt. Three cases: a uniform shear flow in which every cell lies within 0.007 of the law along its streamline, a flow that spreads behind a narrow gate (0.91 of the fibres across the flow in the middle, 0.90 along it at the sides) and a slit that fills (two skins with 0.89 of the fibres along the flow around a core that keeps other directions). The law is exact for aligned fibres in a shear and in a stretch. The orientation does not act back on the flow, and the slowed kinetics of concentrated compounds are not part of this stage. Diagnostics FIB001 and FIB002, check command `python3 tools/check/fibre_orientation.py`, gallery and recipe 566.
- **Large deflection, buckling and stiffness by fibre direction (plastics, stage R4).** The structural solver takes a plastic with short fibres: `[materials.<name>.fibres]` (modulus, Poisson's ratio, expansion, `volume_fraction`, `aspect_ratio`) with the orientation of a flow run (`[[fibre_fields]]`) or of the whole part (`orientation`) gives every solid element its own stiffness and expansion. Two new analyses for solids: `[analysis] buckling` gives the multiples of the loads at which the part buckles, `large_deflection` (with `load_steps` and `imperfection`) solves for displacements of any size. Example: a plate with the fibre pattern of a spreading flow, cooled by 100 K, buckles at 77 K and ends twisted by 5.6 mm; a strip shrinks 0.17 % along the flow and 0.85 % across. Static results of solids gain `stress_xx`, `stress_yy`, `stress_zz` in `structure.vtk`. New diagnostics STR006 and STR007. [Gallery 568](docs/gallery/plastics.md#fibre-warpage), [recipe 568](docs/recipes/plastics.md#fibre-warpage).
- **The visible plumes of two cooling towers against photographs (fog track C12).** Lünen (1972) and Gardanne (1975), computed in the air measured that day with nothing fitted: the upper edge of the plume lies 22 m too high at Lünen and right on average at Gardanne (28 m r.m.s.); the plume of Lünen ends at 174 m where the photographs show 226 m, that of Gardanne, in air at 90 % humidity, stays visible far beyond the 330 m seen. New cases `fog_tower_luenen.toml` and `fog_tower_gardanne.toml`, mesh `examples/meshes/cooling_tower.py`, check `tools/check/fog_towers.py`. Gallery 569, recipe 569.
- **Rising air cools.** `[energy] pressure_work = "hydrostatic"` adds the work of the hydrostatic pressure to the energy equation of an open domain: gas that rises cools by g/c_p, 9.8 K per km. For plumes, stacks and tall buildings in real air.
- **The solver says when it caps the eddy viscosity.** TURB008 was documented but never raised. Now a run whose ν_t still sits on `turbulence.max_viscosity_ratio` at its end warns; wind over the ground needs a far higher cap than the default 10⁵.
- **Cold liquids: viscosity fixed.** The viscosity of n-heptane, n-dodecane and water at low temperature was too low: by 49 % for n-heptane at 200 K, 39 % for n-dodecane near 300 K and 6 % for water at 296 K. The fits came from NIST tables with steps in the pressure, which have almost no rows at low temperature. They are refitted from the 1 K saturation tables, and a test pins them to the tables. Sprays with these liquids move by 1 to 4 % in droplet size.
- **Resins that cure (plastics, stage P7).** `[vof.phase.cure]` gives a phase of a filling a chemical cure, for thermosets, rubber and casting resins: the rate of Kamal and Sourour (`rate`, `activation_energy`, `autocatalytic_rate`, `autocatalytic_energy`, `exponent_m`, `exponent_n`), an induction time for rubber (`induction_time`, `induction_energy`), the heat of the cure (`heat`) and a viscosity that rises to the gel point (`gel`, `viscosity_c1`, `viscosity_c2`), where the resin stops flowing. The degree of cure is the new field `cure` and the probe column `<name>_cure`. Four cases: the exact cure curve at a constant temperature (followed to 10⁻¹⁰), an insulated resin that warms by its heat of cure and runs away, a rubber that waits its induction time, and a hot mould filled with cool resin in which the walls gel after 9 s and the core overshoots the mould by 39 K. Check: `python3 tools/check/cure.py`. Not yet: a measured case, the early stop at the glass transition, cure shrinkage, GPU. Diagnostics CUR001, CUR002 ([gallery 572](docs/gallery/plastics.md#cure), [recipe 572](docs/recipes/plastics.md#cure)).
- **A melt filling keeps its heat (plastics, repair).** In a run with two fluids the surface moved with the flux of one step and the temperature with the flux of the next: melt that entered a cell full of air came out too cold, and a filling lost about 1.3 % of its heat. Both now move with the same flux. A mould cycle misses 0.1 % of its heat in place of 1.3 %, and the heat balance of a filling (`heat.csv`) closes to round-off, where it lacked about half of the heat flows in a cold cavity before. `heat.csv` also books the heat that crystals and curing resins set free (new column `released`) and the heat of the volume a compressible melt gives up (new column `volume_heat`). Results of fillings change a little: the short shot at 80 bar runs 30.2 mm in place of 29.4 mm, the hot slit with a curing resin is full after 0.50 s in place of 0.47 s. Cases with `[vof.phase_change]` or with ice below a free surface are unchanged.
- **Plastics on the GPU.** The laws of the plastics stages P1 to P7 run in device kernels in place of host loops: the viscosity by shear rate, temperature and pressure, the crystals, the cure of resins, the orientation of short fibres, the specific volume of the packing stage, the vents and the mobility of the melt. CPU and GPU use the same functions, and the states come to the host only when they are written. Nine mould cases give the numbers of before. The energy rows of two fluids and the mould plates still run on the host, and no run on a GPU has been made yet.
- **Castings: freezing alloys, the gap to the mould and feeding (metals, first stage).** An alloy freezes on the lever rule, on Scheil's curve or on a table of your own (`path` of `[materials.<name>.melting]`), with the melt that is left at the solidus as eutectic. `[interfaces.<name>] casting_gap` gives the heat transfer between metal and mould while the metal is liquid, when it has set, and through the gap that opens as it shrinks. `[energy.melting.casting]` keeps for every place when it froze, how long that took, the cooling rate and the criterion of Niyama; `casting.csv` counts the pools of melt that do not touch, and the log names the hot spots, where pores are to be expected. New cases `casting_eutectic_front.toml` (an exact solution) and `casting_boss_mould.toml` (a boss that its feeder reaches only through a thicker plate). Gallery 584, recipe 584.
- **A rendered video of the loaded hydrogen container** (gallery and recipe
  588): the flame, the detonation and the relief plate of the 3D case on its
  four coil springs, in the README. `tools/render/container_hero/` turns the
  fields of a run into frames and renders them with Blender 4.5 LTS, and
  `tools/check/container_hero.py` checks the tools. A demonstration, not a
  validated blast.
- **Broken STL bodies can be repaired.** `mesh.heal` writes a repaired copy of
  a surface: near points joined, duplicates out, every piece wound the right
  way; with `all` also holes filled, fins and small loose pieces removed and
  crossings cut. The solids of the file stay, a hole closed flat becomes a
  solid of its own. A run still repairs nothing by itself. `mesh.surface`
  lists what can be repaired, with the same codes as KoflCraft's `kofl heal`
  and MurmelCraft's Heal step.
- **Fixed: a cavity wound like the outside passed the surface check** and
  counted as solid in the flow. It is IMM008 now.
- The search tree, exact tests, winding number, signed distance and STL reader
  are the crate `mesh-query`, shared with KoflCraft and MurmelCraft. Results
  are the same bit for bit.
- **A measured moulding (plastics, stages P3 and R2).** The strip of ABS that Zoetelief, Douven and Ingen Housz (1996) moulded, with its pressures in the cavity and the stress left in it: the computed pressures are 2.4 and 5.2 MPa off at two transducers over 2 to 12 s, the stress 1.1 MPa over the thickness, all within limits set before the first run. One limit is not met: the lowest stress lies at the face and not just below it. New: `mould_compliance` in `[vof.phase.pvt]`, the give of the mould under pressure. Repaired: melt at the cap of its viscosity makes no heat of friction any more (long holding times broke down), the stress march takes the right temperatures from flat cells, and the direct solver no longer slows down by orders of magnitude when a face stays plane. Cases `mould_abs_strip.toml` and `structure/mould_abs_slab.toml`, check `python3 tools/check/moulding_measured.py`. Gallery 590, recipe 590.
- **Fixed: `spray_a_dense.toml` closes its gas mass.** The case did three
  outer iterations per time step and ended with a failed mass check (3.5·10⁻⁴
  of the largest boundary flow). With `outer_iterations = 12` the account
  closes to 10⁻⁸ and the liquid lengths of gallery 527 become 2 to 3 % longer
  (9.1 and 8.6 mm at 0.1 ms).
- **Segregation: the solute that the melt of a freezing alloy carries (metals, second stage).** `[materials.<name>.melting.solute]` (`initial`, `expansion`, `diffusivity`) gives an alloy with the path `lever` or `scheil` its solute. Only the melt carries it; a cell that gets richer melts at a lower temperature, and rich melt rises or sinks by `expansion`. New fields `solute` and `solute_melt`, new file `segregation.csv`. New cases `segregation_lead_tin.toml` (the ingot of Hebditch & Hunt, 3.6 percentage points off the tin measured at 24 places) and `segregation_feeding.toml` (a closed solution, copper within 0.1 %). Check: `python3 tools/check/segregation.py`. One density, no moving grains, no GPU kernel yet. Gallery 592, recipe 592.
- **Engine in-cylinder flow, stage EN2: valves close and open during a run (#593, L55, D404).** While a valve is closed the mesh of its epoch is cut along the seat line, so nothing leaks, and the gas behind it has a mass and a thermodynamic pressure of its own: a cylinder closed from 200° to 540° keeps its mass to 2·10⁻¹⁶ and follows the isentrope of its volume to 0.028 % up to 15.42 bar. In a channel at most 5·10⁻¹⁹ kg/s pass the closed valve, 7·10⁻⁵ kg/s the open one. The reader takes the bundle formats 0.2 to 0.4 (seals, regions, transfers with negative sub-volumes); `history.csv` has `p0_<region>`, `events.csv` the seals. An opening valve equalises the pressures of its two sides within the event; more than `[engine] max_pressure_jump` (0.1) is refused (MOV016), because a blow-down is a compressible flow. `foehn motion example --valve` writes a chamber or a channel with a plate valve. One command checks all of it: `python3 tools/check/engine_valve_closure.py`. Gallery 593, recipe 593.
- **The mass ledger books the change of the domain volume with a constant density** (#593): a fluid pushed out by a piston no longer ends with BAL001 and BAL002, and the storage of a variable density on a deforming mesh takes the weights of the time scheme.
- **The structure of castings (metals, third stage).** New keys of `[energy.melting.casting]`: `dendrite_arm_spacing` (the secondary arms by their ripening time), `grain_size` (by growth restriction and cooling rate) and `hot_tear_index` (Clyne and Davies), each a field per cell. New cases `casting_directional_al_cu.toml` (arms against the measured law of Quaresma, Santos & Garcia: 8 to 24 % smaller) and `casting_hot_tear_index.toml` (a closed form, peak at 0.7 % copper). Laws over the cooling curve, no resolved grains, no strain in the tear index. Check: `python3 tools/check/microstructure.py`. Gallery 594, recipe 594.
- **Bodies straight from CAD.** `[[immersed.body]] shape = "surface"` reads
  STEP and MurmelCraft's surface file besides STL (`"stl"` stays as a name),
  and so do surface data, injector drawings, SPH shapes and `mesh.surface`.
  Named faces and painted patches can carry their own conditions. The log says
  what was read, in which unit and how large it is (IMM010). A surface file that
  states its unit (`length_unit`) is read in it.
- **An STL is in millimetres by default** from case format 0.8 (`sph-0.2` for
  SPH) on. **Older case files keep metres** and say so in the log; set `scale = 1` for a file in metres.
  The tools `mesh.surface` and the Rust function `surface::file::read` have the
  new default at once; `Surface::read_stl` is gone.
- **Melt pools of welding and metal printing (metals, fourth stage).** `[energy.melting.pool]`: a moving Gaussian laser beam, radiation and evaporation of the surface, and the flow that the surface tension drives, on a surface that stays flat (no keyhole). New cases `melt_pool_conduction.toml` (0.3 % from the exact temperature), `melt_pool_layer.toml` (0.2 % from the exact flow) and `melt_pool_in625.toml` (three tracks that NIST measured: two numbers fitted on one track; the other two within 10 % in length and width, the depth 12 % off on one and 27 % on the slowest, which misses its limit of 20 %). Check: `python3 tools/check/melt_pool.py`. Gallery 597, recipe 597.
- **Continuous casting (metals, fifth stage).** `[energy.melting] strand_velocity`: the solid of a melting metal is drawn away at a given speed through a fixed mesh. New cases `strand_front_exact.toml` (exact place of the front to 0.2 to 0.6 mm) and `dc_cast_ingot.toml` (the melt pool of an aluminium sheet ingot at three casting speeds: 3 and 9 % off the measured depth at the two higher speeds, 17 % at the lowest). Check: `python3 tools/check/continuous_casting.py`. Gallery 598, recipe 598.
- **Restart with heat transfer coefficients repaired.** A run that continues takes over the wall temperature of walls with a `heat_transfer_coefficient`; with a conductivity that follows the temperature it differed in the twelfth digit from the run without a stop.
- **Gas assisted moulding (plastics, first special process).** `[vof] full_stress = true` takes the whole viscous stress of two phases, both parts of it, which a thick melt beside a gas needs. New cases `gas_assist_slit.toml` and `gas_assist_tube.toml`: the skin that a finger of gas leaves (0.5 to 8 % off theory and measurement). Check: `python3 tools/check/gas_assist.py`. Gallery 599, recipe 599.
- **Resin infusion (plastics, special process).** `[vof.preform]` fills the mesh with dry fibres of a porosity and a permeability (a number or an expression): the fibres hold resin and air by Darcy's law, and the front runs faster by the room they take up. New cases `infusion_strip.toml`, `infusion_radial.toml` and `infusion_plate.toml`: the front in a strip of 300 mm within 1.0 mm of the exact one, around a round gate within 1.3 mm, and a plate in which the resin runs ahead along a gap. Check: `python3 tools/check/infusion.py`. Gallery 600, recipe 600.
- **Separation at a sharp edge, checked by itself.** A gas jet out of a slot meets the exact solution of Chaplygin (1902) within 0.4 % up to Mach 1, and a round sharp-edged orifice the measurements of Callaghan & Bowden (NACA TN 1947, accurate to 2 %) within 0.9 % at pressure ratios of 1.5 to 3. Two settings matter and are in the recipe: a `blending_threshold` of 0.05, so that the shock flux stays off at the edge, and `[solver.energy] relaxation = 1.0`, so that the energy balance closes. The page of the exhaust valve now says what its bench can prove: the difference is within a plausible error of the lift at fixed lifts, and the data for the opening valve contradict each other. `examples/meshes/orifice.py` makes the meshes. Gallery 601, recipe 601.
- **Two melts in one mould (plastics, special process).** Both phases of `[vof]` may have a viscosity law (`[vof.phase.rheology]`), as in co-injection: a core melt behind a skin melt. New cases `two_melts_layers.toml` (exact profile of two power-law melts: 0.4 % off on 80 cells) and `two_melts_core.toml` (a core pushed into a slit full of skin melt; with like melts the boundary is 0.004 mm off the exact one after 9 mm). Check: `python3 tools/check/two_melts.py`. Gallery 602, recipe 602.
- **Compression moulding (plastics, special process).** A charge of melt that is pressed flat: `[mesh_motion]` closes the mould, `[vof]` moves the melt. New case `compression_disc.toml`: the force of the press within 5.5 % of the exact one, for a melt of constant viscosity and for one that thins. Check: `python3 tools/check/compression.py`. Gallery 603, recipe 603.
- **Foam moulding (plastics, special process).** `[vof.phase.foam]` gives a melt dissolved gas: it comes out into bubbles, the bubbles grow against the thick melt and push it into the rest of the mould. New fields `foam` (bubbles over melt) and `foam_gas`. New cases `foam_rise.toml`, `foam_mould.toml` and `foam_bubble.toml` (a bubble in polystyrene against the film of Han & Yoo 1981: at most 10 % off from 1.7 s on). Check: `python3 tools/check/foam.py`. Gallery 604, recipe 604.
- **The stress that a casting keeps (metals, stage R3).** A slice of a strand travels through the steady result of a continuous casting (`[solidification.strand]`), and the hot metal creeps (`creep`: Norton, Garofalo) or follows one law of strain and rate (`ludwik`); expansion and hardening may follow the temperature. A round billet of AA6063 keeps the stress that neutrons measured within 14 to 24 MPa, and the faces of a sheet ingot come in by 17.1 and 22.7 mm (measured 19.2 and 23.5 mm). New result field `displacement_since_set`. Cases `dc_cast_billet.toml`, `structure/billet_residual_stress.toml`, `structure/ingot_pull_in.toml`; check `python3 tools/check/casting_stress.py`. Gallery 605, recipe 605.
- **Engine in-cylinder flow, stage EN3: engine runs over the crank angle (#606, L55).** `[engine] cycles`, `end_angle`, `step_angle`, `fields_angles` and `fields_angle_interval` say a run in degrees; every table of the run has the column `crank_angle`. `[engine.cylinder]` writes `engine.csv`: volume, pressure, mass, temperature, kinetic energy, swirl and tumble ratio of the gas in the cylinder. `foehn engine estimate` gives steps, memory and wall time over every epoch mesh and holds the flow through the valves against the low-Mach form (ENG002). `foehn engine report` gives indicated work, mean effective pressure, strokes, trapped mass, polytropic exponents, swirl and tumble per cycle, their statistics, the mean cycle, charts, and phase averages of the fields over the cycles. One command checks all of it: `python3 tools/check/engine_crank_angle.py`. Gallery 606, recipe 606.
- **A closing valve leaves no pressure on top of the closed cylinder** (#606): the pressure difference of the last gap (4 kPa in the example) stayed as a constant in the pressure field and the wall forces of the cylinder until the valve opened again. p₀, mass and temperature were not affected.
- **`monitors.csv` keeps its last rows at an event of a motion bundle** (#606): rows still in the buffer were lost when `output.log_every` was larger than one.
- **The hero video in 4K on an NVIDIA GPU** (recipe 588):
  `tools/render/container_hero/gpu_remote.py` renders it on another machine
  with one command and brings back the finished video. The video in the README
  is now that render, at 1920 x 1080.
- **Older jet cases checked again.** The jet start from still air sat on the default cap of the eddy viscosity in 14 % of its cells; with a higher cap its peak Mach number is 2.92 (was 2.89) and its lowest pressure 43.1 kPa (was 44.9). The round jet and the afterburner keep their results with either energy relaxation, and their check now demands a closed energy balance.
- **Engine in-cylinder flow: the all-speed form runs through the events of a motion bundle, and a cylinder blows down through its opening valve (#610, L55, D404, D407).** With `[energy] density = "compressible"` an event keeps mass, momentum and total energy (`total_energy_before`, `total_energy_after` in `events.csv`), both time levels go over, and an opening valve equalises nothing: a cylinder at 5 bar empties through the opening gap in a supersonic jet, the gas left in it at most 0.32 % off its isentrope. Layer events run on ranks and across restarts. Species, real gases and the explicit method are refused across an event (MOV007). One command checks all of it: `python3 tools/check/engine_blowdown.py`. Gallery 610, recipe 610.
- **Engine in-cylinder flow against measurements: a tumbling vortex and the jet around a valve (#611, L55, D404, stage EN4).** Two published experiments run on meshes that change their layers with the piston, as large-eddy simulations averaged over the cycles. In the square compression machine of Borée, Maurel & Bazile the vortex centre lies 2 to 23 mm from the measured one in a chamber of 100 mm, 10 mm on average; two positions of the intake stay 15 and 23 mm off on every mesh tried. In the cylinder with a fixed valve of Morse, Whitelaw & Yianneskis the mean velocity is 1.0 mean piston speeds off on average, with a jet of 8.7. `foehn motion example` writes both meshes (`--gate`, `--fixed-valve`). A first cycle from still air is wrong in kind and has to be left out. One command checks it: `python3 tools/check/engine_measurements.py`. Gallery 611, recipe 611.
- **Sliding mesh: a time step no longer holds two solvers.** The solver of the old rotor angle (or of the old shape of a deforming mesh without fluid-structure coupling) is freed before the next one is built, on the CPU. On an imprinted 3D annulus the memory peak of a step fell from 1.8 to 1.1 times the level while it solves; results are unchanged.
- **Right wall heat and friction on curved walls written in pieces (#616).** Meshers that keep a curved wall exact, such as KoflCraft, write the wall face of a cell as several small triangles. Each took its own distance to the cell centre, which under a thin first layer differs by many times from piece to piece. The pieces of one wall face now share one distance, in the diffusion coefficient and in the wall treatment of the turbulence models. In a ring gap with an exact answer the wall tables now give 1.02 of the exact heat on both walls, before 4.74 times on the inner and 0.64 times on the outer one, and a finer mesh that diverged now converges. Results on such meshes change; meshes with one flat face per wall cell stay the same to the last bit.

## 2.3.0 (2026-12-24) – liquids as particles, volume of fluid, GPU build-out, HDF5 security fix

**In one paragraph.** Foehncraft 2.3.0 follows 2.2.0 of 14 December. It closes
a security hole in the HDF5 library (RUSTSEC-2026-0719), so users of 2.2.0 and
earlier should update. It adds liquids as particles without a mesh (SPH),
also on a GPU and inside a finite-volume flow, extends the volume of fluid to
restarts, several ranks, deforming and rotating meshes, turbulence and contact
angles, moves large parts of the solver onto the GPU, adds a relief valve on
spring laws, compressible fog and wet steam, fog droplets that merge, settle
and deposit (with a correction of the droplet numbers), more cavitation validation,
and ships a software bill of materials with every release.

### Highlights

- **Security**: `hdf5-metno` 0.15.5 (RUSTSEC-2026-0719). A prepared HDF5 file
  could overwrite memory when it was read (#487).
- **Liquids as particles (SPH)**: 2D and 3D, restart, fine particles where
  needed, CPU and GPU, coupled to the volume of fluid, gears in an oil bath.
- **Volume of fluid**: periodic pairs, restart, gravity on ranks, open top,
  moving meshes, turbulence, contact angles, immersed bodies, scalars,
  rotating zones.
- **GPU**: all-speed terms, energy assembly, chemistry, moving meshes,
  coupled radiation, LES add-ons, sprays, porous matrices, staged multigrid
  setup.
- **Relief valve** on spring laws, coupled to the flow and to deflagration.
- **Fog and wet steam** in the compressible form (C10); fog droplets merge,
  settle and deposit on walls (C8); the fog step no longer makes up to 200
  times too many droplets.
- **Cavitation** in liquid hydrogen (CV3).
- **Supply chain**: a bill of materials per program and target, and a daily
  check against known vulnerabilities (#469).

### Upgrading from 2.2

- Results of volume-of-fluid and two-fluid cases with wedge or symmetry planes
  can change: a false swirl is gone.
- Runs with `[les.wall_model]` are no longer bit for bit those of 2.2
  (u_τ changes by at most 1e-12).
- The wall pressure of two-fluid cases and velocity jumps at open boundaries
  are fixed, so such results differ from 2.2.
- Volume-of-fluid runs with BDF2 (the default) or Crank–Nicolson give
  different results: a false drift of the velocity is fixed.
- Fog cases give different droplet numbers and sizes: the fog step is
  corrected and the spread of sizes is kept.
- Sprays in a GPU run track their parcels on the host by default;
  `[spray] tracker = "kernel"` selects the GPU kernel.

### Known limits

- SPH inside a finite-volume flow runs on the CPU, on one rank, without
  restart.
- The SPH gear in oil gives only about a fifth to a seventh of the torque of the
  fit of measured ones; finer particles at the teeth are the next step.
- The AMD backend (`backend.hip`) is still unverified on AMD hardware.
- SPH particle runs on a GPU are slower than before #499 (same results).
- Fog droplets do not drift on several ranks, in the compressible form or on a
  deforming mesh.
- The condensing steam nozzle gives 5.8e15 droplets per kg against about 1e17
  measured (limit of the classical nucleation rate).
- The quick cases did not run on macOS for this release: GitHub had no free
  macOS machine.

### All changes

- **README hero section rebuilt.** Six full-width rows: the laptop heat
  pipe (chip cooling), the Spray G cutaway, the shell and tube heat
  exchanger, the sugar fluid bed dryer-cooler, the boiling tube and the
  Spray G fly-by animation. The afterburner plume, stirred tank, furnace,
  heat exchanger rendering and single Spray G plume left the hero table;
  their four unused README copies were removed (the images stay on their
  gallery pages).
- **Faster multigrid setup on the host, the same bits (stage A0 of the
  GPU multigrid setup plan).** The hierarchies of the aggregation and the
  reduction multigrid are built in parallel where 2.2.0 built them row by
  row: the eigenvalue estimate of the smoother with exact dot products, the
  strength, prolongator and coarse matrices as flat rows, the SELL-C-σ copy
  of each level. Every hierarchy, and so every result, is bit for bit that
  of 2.2.0 (a unit test builds three hierarchies both ways and compares
  them; the cavity, cylinder and heat pipe runs compare equal in every
  output file). On 4 CPU threads the setup of a run takes 1.42 times less
  time on the cavity of 970 k polyhedra, 2.10 times less on the cylinder
  and 1.27 times less on the laptop heat pipe. The setup now uses the
  run's own threads (`--threads`); before, it used every core. The GPU
  backends copy the matrix from the device once per setup instead of
  twice. Check: `python3 tools/check/multigrid_setup_speed.py` (`--gpu`
  on a machine with an NVIDIA GPU). Gallery 416, recipe 416, D498.
- **Bodies on spring laws (relief valve stage RV1).** A rigid body with
  one degree of freedom, a plate that lifts or a flap on a hinge, moves
  between its seat and its stop under a load, gravity and a spring law
  built in the case file from named elements: linear (preload or lengths,
  block length), progressive, an analytic conical spring whose coils close
  one after another, measured tables (linear or monotone cubic),
  expressions of lift, velocity and time, viscous dampers and Coulomb
  friction that sticks, combined in series and in parallel. Impacts with
  restitution, a latch, events located inside the sub-step (the pop-off
  comes when the force passes the preload, to 10⁻¹² s), a work ledger
  that closes the kinetic energy, CSV, `result.json` and a bitwise
  restart. New tools `body.run` and `body.springcurve` (`foehn body run`,
  `foehn body spring-curve`), diagnostic `BOD001`, case page
  `docs/cases/bodies.md`, gallery and recipe 417, check
  `tools/check/relief_valve_body.py`. The flow's force on the body comes
  with RV2.
- **Multigrid setup: keep the structure, refresh the values (stage A of
  the GPU multigrid setup plan).** With `[solver] multigrid_refresh =
  "values"` a multigrid setup of a matrix with the same pattern keeps the
  strong connections, the aggregates or the C/F splitting and the patterns
  of every product of the last full setup, and recomputes only the values
  (prolongator, restriction, Galerkin products on known patterns, λ_max
  from warm-started power iterations, the coarsest inverse). A full setup
  follows a new pattern, a drift of the strong connections beyond 5 % or a
  failed coarsest level. The default `"full"` gives bit for bit what 2.2.0
  gives. On 4 CPU threads the setup of a run takes 1.42 times less time on
  the cavity of 970 k polyhedra, 1.82 times less on the cylinder and 1.48
  times less on the laptop heat pipe, whose energy setups are now booked
  in the "Multigrid setup" row (before: "Passive scalars"); the report
  says how many setups were refreshes. Run to convergence, the heat pipe
  needs the same 405 outer iterations and gives the same thermal
  resistance with its setup 1.6 times shorter, but the coupled solver's
  pressure needs about 16 % more CG iterations with the kept aggregates,
  so on 4 CPU threads the whole run is about even (−5 % and +11 % in two
  pairs of runs); the GPU run decides the default. With `values`
  results agree with a full setup to the solver tolerance, and a restart
  does not continue bit for bit. Check: `python3 tools/check/multigrid_value_refresh.py`
  (`--gpu`, which now, like `multigrid_setup_speed.py`, names the GPU
  that CUDA_VISIBLE_DEVICES selects). Gallery 418, recipe 418, D498.
- **A body moved by the flow (relief valve stage RV2, L52; MS1 and MS3 in
  part).** The body of RV1 (seat, stop, spring law, impacts) goes into a
  flow case: `[[bodies]] boundary` names its wall, `[mesh_motion] body`
  lets it move the mesh. The pressure and shear of the gas on its faces
  drive it, coupled explicitly (the force of the step before; a body
  lighter than the fluid it moves is refused, MOV010, and warned about,
  MOV011). The mesh follows by morphing with a rigid zone (`morphing =
  "harmonic"`, `"distance"` or `"idw"`, `rigid`), compared on the blowdown
  mesh at the stop; walls hold their nodes, symmetry planes let them slide.
  `[[mesh_motion.seal]]` makes interior faces walls while the body sits on
  its seat (no flux, the cells across left out of each other's
  least-squares gradients, exact for linear fields). New
  `body_<name>.csv`, the body's summary in `result.json`, its events in
  the log, its state in the restart file (a run continues bit for bit).
  Case `flow/relief_valve_cold_blowdown.toml`: a 1.8 bar box vents through
  a relief plate that lifts 27 mm, reseats at 28.8 ms and simmers at its
  set pressure, inside the band of an own 0D model
  (`tools/plot/relief_valve_0d.py`); a demonstration, not validated.
  Gallery and recipe 419, check `tools/check/relief_valve_flow.py`. One
  body that translates, one rank, the CPU.
- **Lint findings of the newest Rust fixed** in tests of the radiation and
  particle crates (needless range loops).
- **A real mass-spring-damper (relief valve plan).** An elastic spring
  element takes its own `mass` and `mass_share`: the body is accelerated
  by its mass plus the moving share of its springs (1/3 by Rayleigh for
  evenly deflecting coils; a conical spring computes its share from its
  coils, about 0.42 for a 2:1 cone on its large end), and half of the
  springs' weight rests on it under gravity. Refused, with BOD001, for a
  spring with a gap, inside a series stack and on a hinged body.
- **Hydrogen deflagrations on coarse meshes (relief valve stage RV4).**
  `[chemistry] interaction = "flame-speed"` with
  `[chemistry.deflagration]`: H2 + ½ O2 → H2O at the rate
  ρ_u S |∇c| (Y_F,u − Y_F,b) of the burning speed S, the laminar speed of
  the fresh gas (heated and compressed by the pressure rise) times the
  leading-point factor of lean hydrogen and a Darrieus–Landau wrinkling
  that grows with the flame radius, or Zimont's turbulent speed with a
  turbulence model; transient, checked on the all-speed form.
  New built-in mechanism `hydrogen-global-1` (H2, O2, H2O, N2); fields
  `burning_speed`, `reaction_progress`. Case
  `flow/hydrogen_deflagration_closed_box.toml` ends at the exact
  adiabatic isochoric complete combustion pressure
  (6.646 against 6.649 bar, `tools/plot/deflagration_vessel_exact.py`);
  its species and temperature use bounded Barth–Jespersen transport, without
  which linear upwind undershoots the fuel of the burnt gas below zero.
- **A vented hydrogen deflagration in a container (stage RV5).** Case
  `flow/hydrogen_container_relief_valve.toml`: a 2D 20 ft container
  section with 20 vol% hydrogen, a spring relief plate with its spring's
  mass, a damper and gravity on a roof vent, the flame venting to the
  open air above: lift-off at 64 ms, the 15 cm stop at 110 ms, a peak of
  96 kPa over the outside; a demonstration (hero), not validated. Gallery and
  recipe 421, check `tools/check/relief_valve_deflagration.py`.
- **Fixed: a start pressure given as an expression was dropped by the
  all-speed solver in a closed volume** (it started at the operating
  pressure), found by the closed-box check.
- **Multigrid value refresh is the default; restarts continue bit for bit
  with it (D498 stage A).** `[solver] multigrid_refresh` now defaults to
  `"values"`: a setup of a matrix with the same pattern keeps the
  structure of the last full setup and refreshes the values; `"full"`
  gives the results of 2.2. On an RTX 2080 the laptop heat pipe to
  convergence runs 32 % faster per cell (multigrid setup 159 → 85 s, the
  same 405 outer iterations), the cylinder 16 % and the cavity 5 %. A
  refresh now depends only on the last full setup and the new matrix, so
  restart files (datasets `multigrid_seeds`, `multigrid_<device>_<slot>_*`),
  session snapshots and adjoint checkpoints keep each slot's settings and
  full-setup matrix, and a restart continues bit for bit, on one rank or
  on ranks (a restart mapped to another cell order rebuilds the
  structure). Check: `python3 tools/check/multigrid_value_refresh.py`, which
  now also restarts a conjugate case and the cylinder. Gallery 418, recipe
  418, D498.
- **The multigrid value refresh runs as GPU kernels; the matrix stays on
  the device (D498 stage B).** The refresh of `[solver] multigrid_refresh
  = "values"` (the default) is now 18 single-source kernel entries in
  `foehncraft_kernels::amg_refresh` (row gathers on the known product
  patterns, Gershgorin bound, power iterations with fixed block sums), run
  by the CPU on the host and by CUDA and HIP on the GPU. A GPU executor
  uploads each slot's refresh plan once, gathers the fine values from the
  assembled matrix and fills the stored hierarchy in place; only the
  coarsest inverse is formed on the host. The refresh on the device gives
  the bits of the same refresh on the host; against 2.2 with `values` the
  λ_max estimates now sum in blocks instead of exactly, so runs differ at
  rounding (`full` still gives the results of 2.2). The run report counts
  the refreshes made on the device. Check:
  `python3 tools/check/gpu_multigrid_refresh.py` (`--gpu` on an NVIDIA
  GPU). Gallery 423, recipe 423, D498.
- **The relief valve on a block grid (relief valve block-mesh plan,
  stages BV2 and BV3).** `[mesh.block]` builds the 2D block grid of
  KoflCraft's shared crate `block-smoother` (template `valve-section`:
  a container section with a relief plate on a roof vent, 20 blocks,
  graded conforming cells of 0.5 mm at the four gap corners), extruded
  into one layer. With `[mesh_motion] grid = "block"` the grid follows
  the plate with one topology for the whole run, without remeshing: the
  transfinite interpolation every step and the variational smoother
  (Garanzha et al. 2021) every `smooth_lift` of lift (default 0.5 mm), or
  at once when a cell corner gets poor; with `slide` (default) the roof
  top, the vent's side walls and the plate's underside slide, and the
  walls keep their physical velocity. Restart files carry the smoothed
  grid; a restart goes on bit for bit. Cases
  `flow/relief_valve_block_blowdown.toml` and
  `flow/hydrogen_container_relief_valve_block.toml`, check
  `tools/check/relief_valve_block_mesh.py`.
- **Fix: a closed seal with the Gauss pressure gradient.** The
  cell-quality remediation switches the pressure gradient to Gauss on
  skewed faces; its weights still saw the pressure across a closed relief
  valve seal and drove a jet of Mach 1.2 along the closed gap. The Gauss
  gradient now leaves the seal faces out as the least squares do, and
  `MOV010` no longer refuses the Gauss gradient with a seal.
- **Relief valve gap mesh and log columns (relief valve plan).** Flow: new `[[mesh_motion.pin]]` key (box of nodes that never move) for the morphing of a body in a flow; the container relief valve case pins its vent plane and uses a six-cell gap with graded layers and `rigid = 0`.
  Flow: `[log] columns` takes `mass_imbalance` (net mass flow out of a cell) and `k` with `min.` and `max.` (value and cell). The VTKHDF result files carry the 3-component array `velocity` next to `velocity_x`, `_y`, `_z` and `speed`, so ParaView shows the vector and its magnitude.
- **Fix: the training-data export with the velocity vector.** The field
  list of a VTKHDF file (`post.dataset`, start-from fields, corrections)
  skips arrays of several components per cell, such as the new
  3-component `velocity`; their `_x`, `_y`, `_z` arrays stay.
- **Turned periodic pairs: one sector of a part that repeats round an
  axis (D29).** `[boundary.<name>] type = "periodic"` takes
  `rotation_angle` (degrees, right-handed), `rotation_axis` (default z)
  and `rotation_origin` (a point on the axis) on one side of the pair: the
  partner is that side turned. The faces are matched face for face after
  the turn, and the face kernels see the neighbour across the pair turned
  into the frame of the face: its velocity, velocity gradient, pressure
  gradient and scalar gradients, in the momentum fluxes, the Rhie–Chow
  flux, the least-squares gradients and the scalar fluxes; the velocity
  couples per component in the matrix with the turned rest deferred.
  Laminar Taylor–Couette flow in a 45° sector (`taylor_couette_sector`)
  converges at order 2.30 and 2.22, a passive scalar at 2.00 and 2.00;
  with the turn switched off the velocity error stalls at 9 to 12 %. Steady
  laminar incompressible flow and passive scalars on the CPU; turbulence
  models, transient runs, energy, rotating zones, ranks and the GPU
  backends are refused with BC030 by name, and a turned pair takes no
  driving. The keys are the ones KoflCraft's case skeleton writes for the
  cut faces of a sector. Check: `python3 tools/check/rotated_periodic.py`.
  Gallery 425, recipe 425.
- **Turned periodic pairs: sectors that reach their axis (D29).** A cell
  may be its own neighbour across a turned pair (the wedge cell at the
  axis of a sector; KoflCraft's blocked sectors always have one), where
  the pairing refused it with BC030 "a cell touches both sides". The
  three velocity components of a mesh with turned pairs are now solved in
  one system, so that the turned neighbour velocity couples in the matrix:
  with the turn as a deferred source the iteration diverged near the axis,
  where the coefficients across the angle outweigh those along the radius.
  The velocity limiter takes the turned neighbour velocity, and the
  bounded face velocity uses one limiter for the three components on a
  turned face, so the two faces of a pair carry equal and opposite fluxes
  (with the automatic mesh remediation the run stalled before). A turning
  drum as a 45° sector to the axis (`rotating_drum_sector`) converges at
  order 2.57 and 2.06; the Taylor–Couette sector of #425 gives the same
  numbers as before. Check: `python3 tools/check/rotated_periodic.py`.
  Gallery 426, recipe 426.
- **New FoehnCraft logo**: an engraved peregrine falcon head with -∇p on the wing (`assets/logo/foehncraft.png`, 512 px; master `assets/logo/foehncraft-1024.png`). The old `assets/logo/foehncraft.svg` is gone.
- **Deforming mesh on a GPU, one check command**: `python3 tools/check/motion_gpu.py` runs the moving-mesh cases on the CPU and the GPU, compares the fields, continues a restart on the GPU and records that a valve body is still refused on a GPU (MOV010). First step of the GPU path of moving-mesh bodies.
- **`motion_gpu.py` check runs on machines with a managed Python**: it makes its own virtual environment when h5py or numpy are missing, and the step that records the refusal of a valve body on a GPU matches the message of the refusal.
- **Relief valve on a GPU (stage RV2g, hybrid)**: a body that moves the mesh runs with `[run] backend = "cuda"` or `"hip"`; the flow runs on the device, the body, the morphing or the block smoother and the geometry stay on the host. The all-speed form takes `[chemistry]` interactions without a stiff reactor (`flame-speed`, `edm`, `table`) on a GPU, so the hydrogen container hero runs there. `flow.json` gives the seconds of the mesh motion (`transient.mesh_motion.host_seconds`). `tools/check/motion_gpu.py` compares the three valve cases on CPU and GPU; gallery and recipe 430.
- **GPU parity and profile sweep (GPU plan G0)**: every copy between the flow device and the host is booked by the source file that asked for it, in `flow.json` (`timings.host_transfers`: downloads, uploads, bytes, seconds) and as a "Host transfers" line in the run-time table; the counts are the same on every device, so a CPU run shows where a GPU run goes through the host. `tools/check/gpu_sweep.py` runs 32 models (LES, VOF, two-fluid, cavitation, boiling, IF97, rotating zones, CHT, porous, heat pipe, all-speed, species, chemistry, fog, sprays) on the CPU and on a GPU, compares the fields and gives the speed-up and the host share of each, plus four meshes of 10^5 to 10^6 cells; chart `tools/plot/gpu_sweep.py`. Gallery and recipe 431.
- **GPU sweep on an RTX 2080 (GPU plan G0)**: `tools/check/gpu_sweep.py` judges ten sensitive models (unconverged or chaotic in the shortened runs: SST channel, periodic heat transfer, IF97, swirl wedge, two-fluid, fog) against a noise floor of their own, a third CPU run with one input one bit larger; CPU = GPU passes within five times that difference. Gallery 431 shows the RTX 2080 speed-ups: 2.7x to 7.4x on meshes of 240k to 970k cells, up to 10.6x for LES, slower than the CPU below a few hundred cells.
- **Host transfer book on Windows**: the book keys use `/` on every system (the paths of `#[track_caller]` carry `\` on Windows), which fixes the Windows test of #431.
- **Faster CI, case sets dealt by measured time**: the case catalogue has two Linux pools in `tools/check/ci_cases.py`, `linux` (every pull request) and `long` (main, nightly, full-ci); the script deals each pool to its CI jobs (`linux-1` to `linux-3`, `long-1` to `long-4`) by the measured case times in `tools/check/ci_case_times.json`, the longest first into the lightest job, and keeps a flow with the table it reads. Each PR job now has about 31 minutes of cases (`linux-3` had 70, the pull-request checks took 60 to 75 minutes), and the long cases run in four jobs of about 69 minutes instead of one of 277, well within GitHub's 6-hour job limit. `--check` prints the minutes per job and refuses a job list in `ci.yml` that does not match; `--record-times` refreshes the times from CI logs. The Linux test job finds its build cache again (it set `CARGO_BUILD_JOBS` before the cache step, which changed the cache key), and gets the 8 GB of swap it was meant to have beside the runner image's 3 GB, without which the release-profile test build lost its runner in every nightly since 12-17. Recipe 5.
- **Fewer host copies on the GPU (GPU plan G1a)**: a device gather (kernel entry `pick`) copies only the few values a run needs of a field (the planes of a periodic heat-flux pair, the inlet faces of a wedge, the boundary faces of the two-fluid outflow), and a transient step takes one host copy of the fields for the ledger, the monitors and the output instead of two. Up to 4 times fewer copies (periodic heat transfer 16 times), results bit for bit the same. `python3 -m tools.plot.gpu_sweep OUT after.json --before before.json` draws the copies before and after. Gallery and recipe 434.
- **All-speed pressure terms on the GPU (GPU plan G1b)**: the all-speed solver builds the compressibility terms of each pressure correction on the device: the rows of the pressure matrix (upwind ψ fluxes, time or pseudo-time storage, shock terms, supersonic outflow faces), the compressibility fluxes of the face correction, the shock-flux memory and the momentum density factor (four new kernel entries, `all_speed_*`). The boundaries read only the cells and faces of their edges, and the energy boundary temperature only the boundary cells. 11 to 28 % fewer host copies on the all-speed models of the sweep (wedge Mach 2: 213 to 155 cell fields per iteration, Sod: 6918 to 5135 per step), results bit for bit the same on 49 cases (CPU dry run). Ranks and moving meshes keep the host loops. Gallery and recipe 435.
- **CI case times re-recorded**: `tools/check/ci_case_times.json` now holds the case times of the full run of #433 (the first times came from the old single long job). The old deal, evaluated on them, reproduces the part times that run measured (pull-request parts 26, 35 and 30 minutes; long parts 85, 48, 80 and 64), so the new deal gives 30.0 minutes for each of the three pull-request parts and 69.5 minutes for each of the four long parts. Recipe 5.
- **G1b on the GPU**: the all-speed sweep on a Quadro RTX 4000 passes all 29 steps; 5.5x on the Sajben diffuser (29k cells), 1.9x on the 262k cavity; the copies still take 10 to 17 % of the GPU run. Gallery 435.
- **The all-speed density refresh on the GPU (GPU plan G1c)**: the density refresh of the all-speed solver, which runs several times per outer iteration, now takes from the device only what it needs: the temperature of the boundary faces is computed there (new kernel entry `all_speed_density`), the Mach test of the upwind-biased face density runs there so a subsonic run no longer downloads the mass flux, the pressure crosses once per refresh instead of twice, and the shock-flux parts of the face coefficients (mass, energy, mass fractions) are added on the device instead of downloading and uploading both coefficient arrays. 7 to 31 % fewer host copies on the six all-speed models of the sweep (wedge Mach 2: 155 to 116 cell fields per iteration, Sod: 5135 to 3557 per step), results bit for bit the same on 49 cases (CPU dry run). Ranks and moving meshes keep the host loops; the total-energy source stays on the host (G1d). Gallery and recipe 438.
- **The all-speed total-energy source on the GPU (GPU plan G1d)**: the face loop of the source that makes the energy equation conserve the total energy (the kinetic energy and its limited reconstruction, the viscous work, the kinetic energy carried by the flux, and their sum per cell) now runs on the device as the new kernel entry `all_speed_energy`. Each outer iteration no longer downloads the velocity, its nine gradients, the pressure, the boundary velocity and pressure, the mass flux and the face viscosity: only the source per cell, its ledger parts per boundary face and, where the time terms, the step per cell or the shock flux need them, the kinetic energy, the pressure and the temperature cross to the host. 3 to 30 % fewer host copies on the all-speed cases (subsonic cavity: 84 to 59 cell fields per iteration, Sod: 3702 to 3001 per step), results bit for bit the same on 49 cases (CPU dry run). Ranks, moving meshes, conjugate cases and real gases keep the host loop. Gallery and recipe 440.
- **G1d on an RTX 2080 (same card before and after)**: the 262k all-speed cavity runs 2.08x to 2.74x faster than the CPU (copies 82.7 to 57.7 cell fields per iteration), the sound burst 2.05x to 2.60x, the Sajben diffuser 5.73x to 6.26x; all 29 steps pass in both builds. Gallery 440.
- **The energy assembly on the GPU (GPU plan G2)**: the refresh of the energy equation before each solve (heat capacity, heat capacity flux, face conductivity, thermal boundary conditions, heat source) no longer downloads the mass flux, the temperature and the boundary coefficients when the gas has a c_p and a conductivity that do not follow the temperature: ṁ c_p (and μ c_p of a turbulence model) is a product on the device, the face conductivity and ρ c_p are uploaded only when they change, and the outflow faces gather their flux and cell temperature. A viscosity that follows T (Sutherland) still reads T, not the mass flux. 5 to 51 % fewer host copies (all-speed cavity −36 %, Sajben diffuser −29 %, Mach 2 wedge −22 %, Sod −24 %, natural convection −48 %), results bit for bit the same on 53 cases (CPU dry run). Ranks, conjugate cases, porous matrices, species mixtures, real gases, convection walls and properties that follow T keep the host loop. `tools/check/gpu_before_after.py` skips its chart step when matplotlib is missing. Gallery and recipe 442.
- **G2 on an RTX 2080 (same card before and after)**: the 262k all-speed cavity runs 2.73x to 2.80x faster than the CPU (copies 57.7 to 36.7 cell fields per iteration, 13.8 to 10.1 % of the GPU run), the Sajben diffuser 6.32x to 6.43x, natural convection 3.41x to 3.48x; all 18 steps pass, both sweeps 46 of 46. Gallery 442.
- **Porous matrices and turned periodic pairs on the GPU (GPU plan G9)**: a porous region whose matrix has a temperature of its own (POR002) and a turned periodic pair, the sides of a sector (BC030), are no longer refused on a GPU backend. Their code was already the code of every device: the face kernels that turn the neighbour's velocity and gradients across a pair are device kernels, and the two host solves (the extended gas and matrix system, the coupled momentum system of a turned pair) read their rows from the device's buffers and write the solution back. Both run as hybrids, one download of the rows and one upload of the solution per outer iteration; ranks stay refused. `tools/check/gpu_niche_g9.py` checks the case checks on any machine and, with `--gpu`, compares five cases on the CPU and the GPU and times two larger ones. Gallery and recipe 444.
- **Stiff chemistry on the GPU (GPU plan G7)**: the reactor kernel `chemistry_react` takes a pressure per cell and a forcing per cell, in the one kernel body of the CPU threads, so the reactors give the CPU's bits on the GPU also there. A stiff reactor of the all-speed form (`interaction = "laminar"`, `"pasr"`, `"edc"` with `density = "compressible"`) is no longer refused on a GPU (was CMP001), nor is balanced splitting (`splitting = "balanced"`, was CHM003). Flamelet tables keep their lookup on the host: in a turbulent table flame it is 8 % of the host copies, the species mixture assembly 61 %. Check `tools/check/chemistry_gpu.py` (`--gpu` on an NVIDIA machine); the example `chemistry_gpu` compares 8 rows bit for bit (interval, interval per cell, pressure per cell, forcing). Gallery and recipe 445.
- **Moving meshes on the GPU (GPU plan G3)**: on a deforming mesh (pistons, engine motion bundles, the relief valve) the all-speed terms of the pressure correction, the total-energy source and the density refresh now take the device path of a mesh at rest on one rank: the rows and the upwind cell of the flux correction use the flux relative to the moving faces, formed on the device from the grid mass flux; the grid mass flux of each density refresh is a device product of the volume rates (uploaded once per step) and the face densities; the Mach test of the face densities takes the relative flux. Before, any moving mesh sent each pressure matrix, the fluxes and the velocity through the host. The CUDA and HIP backends load their kernel module once per run, so the flow device that a moving mesh builds again in every step no longer reads and JIT-compiles the PTX file (twice per step before). Results bit for bit the same on the CPU. `tools/check/gpu_sweep.py` has four moving-mesh rows and a 250k moving piston (`--only moving`). Gallery and recipe 446.
- **Coupled radiation on the device (GPU plan G5).** With `[run] backend = "cuda"` or `"hip"` the Monte Carlo bundles of every radiation call of a flow now move on that GPU: the coupling keeps one device for its radiation mesh (the walk mesh uploaded once) and lends it to every call, for a grey gas, the grey gases of WSGG, the g points of FSCK and SLW tables, in conjugate cases and on the flow's own mesh. Before, a GPU run moved the bundles on the CPU threads beside the GPU flow. Scattering particles (the fog droplets of C9) now run on a device too: the transport kernel takes the scattering coefficient and the asymmetry factor, and the refusal is gone. New key `[radiation] device` (`auto`, the default: the GPU of the flow; `cpu`: the CPU threads beside a GPU flow; `cpu-device-path`: the data path of the GPU on the CPU threads, the check without a GPU); `result.json` gains `radiation.device` (name, launches, bundles, seconds, bytes up and down). The tallies are whole numbers of quanta, so a run gives the same bits wherever its bundles moved: seven cases (grey, WSGG, FSCK, the controlled honeycomb march, walls of the mesh, local WSGG with species, the scattering fog) agree bit for bit between the threads and the device data path. The bundles are still emitted on the host (4 to 15 % of a call in the CPU dry run). No GPU timing yet: `python3 tools/check/gpu_radiation.py` on a machine with an NVIDIA GPU (gallery and recipe 447). Cases on a CPU backend run bitwise as before; the PTX module must be rebuilt (`python3 gpu/ptx-kernels/build.py`).
- **The multigrid full setup runs on the GPU in the kept-structure form
  (D498 stage C).** On `--backend cuda` or `hip` the host finds the
  structure of each level (strong connections, greedy aggregates or the
  C/F split, symbolic patterns of P, R and R A P) and the device computes
  its values with the refresh entries of stage B; a refresh that drifts
  on a coarse level keeps the levels above it and rebuilds only the ones
  below (partial rebuild), and restart files keep the partial rebuilds.
  Hierarchies equal the host setup up to rounding; the CPU keeps the bits
  of main. The GPU setup timer now waits for the queue, and the run
  report and `flow.json` give the setup seconds per equation.
  `FOEHNCRAFT_MULTIGRID_SETUP_ON_HOST=1` restores stage B setups. Check:
  `python3 tools/check/gpu_multigrid_staged.py` (`--gpu` on an NVIDIA
  GPU). Gallery 448, recipe 448, D498.
- **The LES add-ons on the GPU (GPU plan G6)**: the parts of a scale-resolving run that went through the host every step are kernel entries now, one body for the CPU, NVIDIA and AMD. Hybrid RANS-LES: the shear-layer-adapted length Δ_SLA (vortex-tilting measure, F_KH) and the shielded blend of the σ model with the RANS eddy viscosity no longer download the velocity gradient and the eddy viscosity. Synthetic inflow (divergence-free and SEM): the sum over the eddies runs per inlet face on the device; the host sends the eddies and takes back the inlet faces instead of uploading the boundary velocity of the whole mesh. Wall model: exchange layer, time filter, wall law and the TSSC correction run per wall face, the velocity and the subgrid viscosity stay on the device; the thermal wall model gathers and scatters its wall faces by index (new `FlowDevice::scatter`). Cell fields copied per step (CPU dry run): wall model 50.5 to 29.6, heated wall model 119.8 to 60.3, DDES with Δ_SLA 72.8 to 42.2, shielded σ 112.4 to 42.2; results bit for bit the same on 13 runs. The wall model on several ranks, TSSC where two columns share a cell, the first update of a synthetic inflow and deforming meshes keep the host loop. `tools/check/gpu_sweep.py` has rows for these paths (`case@variant` rows are settings of a case), and `tools/check/gpu_before_after.py` runs the rows of the current checkout on both sides. Gallery and recipe 449.
- **Compressible fog and wet steam (fog track C10, D499)**: `[fog]` runs in the all-speed form (`[energy] density = "compressible"`). Each cell's fog step takes its local pressure, the latent heat goes into the total energy, and a pure vapour (`names = ["H2O(L)", "H2O"]`) condenses towards the saturation temperature of its pressure. New keys `fog.growth` (`auto`, `mason`, `droplet-temperature`: the droplet temperature solved per droplet, Young/Gyarmathy conduction in pure steam, Stefan flow through a carrier gas) and `fog.non_isothermal` (Kantrowitz's correction of the classical rate, on by default in a pure vapour). The derived field `humidity` takes the local pressure and pure steam. New cases `fog_steam_nozzle_barschdorff` (the ITSM/Barschdorff arc nozzle at 783.9 mbar and 107.4 °C: first droplets 43 mm behind the throat against 45 mm measured, 36 K of subcooling, a condensation shock of 0.09 p0) and `fog_humid_air_nozzle`, both started from rest with a back-pressure ramp; the mesh script `examples/meshes/arc_nozzle.py`, the plot `tools.plot.fog_nozzles` and the check `tools/check/fog_compressible.py`. The all-speed form still refuses sprays and the fog handover to parcels (CMP001). Gallery and recipe 450.
- **Sprays in a GPU run, first part (GPU plan G8)**: measured where a spray run goes through the host, then removed the copies that are not the spray's own. The parcel passes take velocity, its gradient and the turbulence variables only (not the whole host state of the flow, which was built twice per pass and once per step without a reader); the coupling lag and the closing step gather velocity, temperature and vapour fraction at the cells that hold sources; the momentum, species and turbulence rows of the spray are gathered and scattered at those cells (`gather_many`, `scatter_many` with the new kernel entries `pick_at` and `put_at`). 44 to 79 % fewer host copies per step (two-way jet 470 to 97 cell fields, KH-RT breakup 313 to 76, two-way heat 820 to 232, ECN Spray G 973 to 489, evaporating spray 2381 to 1053), results bit for bit the same on 15 spray and fog cases (CPU dry run). The run-time table and `timings.spray` in `flow.json` now show the time of the spray (gas for the parcels, parcel passes, sources and lag, closing step): 2 to 55 % of a CPU run. The GPU sweep has seven more spray models (two with many parcels per cell, where the parcel passes are 18 to 45 % of a CPU run) and two spray sizes and prints the host share of the parcel passes; `tools/check/gpu_before_after.py` measures the commit before with the sweep script of the current checkout. The parcels themselves (tracking, evaporation, breakup, collisions) still run on the CPU threads beside a GPU flow; one-way sprays are unchanged. Gallery and recipe 451.
- **The work of a piston in the first law of a closed gas (low-Mach form, energy ledger).** A closed volume of the low-Mach variable density (`[energy] thermodynamic_pressure = "closed-volume"`) is heated by the pressure work V dp₀/dt alone; until now it sat inside the row `heat sources`, and the work of the piston did not show. In every time step the first-law summary now takes it apart, exactly for the discrete time scheme, as V dp₀/dt = d(p₀V)/dt + Σ_b W_b, where W_b = −((a₁ p₀ⁿ + a₂ p₀ⁿ⁻¹) δV_bⁿ⁺¹ + a₂ p₀ⁿ⁻¹ δV_bⁿ)/Δt is the work of p₀ on a moving boundary, worked out from the volumes its faces sweep (−p₀ Ḟ_b when p₀ is constant). The domain table of such a case becomes the first law of the internal energy U = H − p₀V plus the kinetic energy: E_source holds the heat sources less V dp₀/dt, E_work holds a row `work on the moving wall` per boundary, and dE/dt holds `enthalpy` and `pressure, −p₀ V`. It closes as the heat balance did. `flow.json`/`result.json` mark the table `internal_energy`, the ledger's thermal account carries the parts `of the heat sources: pressure work V dp₀/dt`, `of the pressure work: storage of p₀ V` and `work on the moving wall`, and the heat balance has the new block `compression`. The columns `E_source`, `E_work` and `dE_dt` of `balance.csv` change their meaning for these cases (before: the pressure work inside E_source and the enthalpy as content). Over the compression to a quarter of the volume, the L22 piston (`motion_piston_adiabatic.toml`) does 0.30022 J on the gas, against (p₂V₂ − p₁V₁)/(γ − 1) = 0.30033 J of the isentrope. The gas stores this as internal energy to 10⁻⁶, and the walls at rest do no work. A rigid closed box that is heated gets the same table without wall rows (Q = ΔU). One rank; on ranks, and for open domains on a deforming mesh (where the work of p₀ is in the enthalpy of the open boundaries), the summary stays as before. The all-speed form keeps its total-energy table. New test `piston_work_is_the_change_of_internal_energy`, one check command `python3 tools/check/piston_first_law.py`, picture `tools/plot/piston_first_law.py`. [Gallery 453](docs/gallery/moving-solids.md#piston-first-law), [recipe 453](docs/recipes/moving-solids.md#piston-first-law).
- **Cavitation in liquid hydrogen, and all of Hord's ogive runs (step 36, CV3)**: a new case `two_fluid_cavitation_hord_ogive_hydrogen.toml` runs saturated parahydrogen at 21.33 K and 63.9 m/s past Hord's ogive (run 349B of NASA CR-2242). The wall temperatures under the cavity match the measurement: 20.84 and 20.84 K at the first two thermocouples against 20.84 and 20.74 K. The nitrogen runs 312B and 312C are added to `examples/studies/hord_ogive/compare.py` and to `tools/check/two_fluid_cavitation.py --cryogens`.
- **Cavitation runs pass the onset of the sheet**: both ogive cases switch on a momentum relaxation of 0.85 just before the sheet forms (`[[schedule]]`). Before, the first steps of the sheet diverged in 312B, 312C, in hydrogen and on the mesh twice as fine. In the cavity the relaxation saves outer iterations.
- **Diagnosed: nitrogen's thermal delay is about half of Hord's**: the liquid under the cavity sits at the saturation temperature of the cavity pressure, and the cells of the model mix the thin cooled layer at the cavity surface with the liquid around it. Turbulent heat diffusion is ruled out, and a mesh twice as fine changes the wall temperature by 0.01 to 0.04 K. The outlet pressure of these cases moves the closure of the cavity, not the inlet pressure. Gallery 454, recipe 454.
- **Sprays in a GPU run, second part (GPU plan G8)**: the parcels of a spray with sphere drag and heat exchange (no evaporation, breakup, dispersion, wet solids or datum surfaces) are tracked by a single-source kernel (`parcel_track`: drag, gravity, heat, Courant and Reynolds sub-steps, the face walk, stick, escape, rebound and mirror boundaries, the exchange records of the two-way coupling) that runs as an entry of the flow device, where the gas velocity and its gradient are. A pass sends the packed parcels and takes their results; no gas field comes to the host for them, and a one-way spray step builds no host state. The kernel gives the bits of the host tracker (167,400 parcel tracks on hexahedral, tetrahedral and polyhedral cells; 15 spray and fog cases bit for bit as before); a parcel it cannot finish, and every spray it does not cover, takes the unchanged host tracker. Copies per step in the CPU dry run: two-way jet at 288k cells 109 to 73, one-way parcels in a duct 107 to 68; small two-way cases about as before. `timings.spray` and the run-time table count the parcel tracks by the kernel and on the flow device; the GPU sweep prints that share per spray model; `FOEHN_HOST_PARCELS=1` switches the kernel off for comparisons. Not run on a GPU yet. Gallery and recipe 455.
- **Radiation bundles emitted on the device (GPU plan G5, second part).** A radiation launch on a device now sends the records of its emitters (40 bytes each) instead of the records of its bundles (184 bytes each), and the kernel emits every bundle itself before it moves it: the emission is one kernel body for the CPU threads and the device, the shapes the bundles start from go to the device once with the mesh. In the CPU dry run the host part of a call drops from 4 to 24 % to 0 to 6 % and the upload per call from 2 to 42 MB to 0 to 4 MB; a run gives the same bits as before, on the threads and on a device. `FOEHN_HOST_EMISSION=1` emits on the host as before (the reference of a timing), and `tools/check/gpu_radiation.py` runs every case that way too (`--no-host-emission` leaves it out). `result.json` → `radiation.device.bytes_up` counts the emitter records. The PTX module must be rebuilt (`python3 gpu/ptx-kernels/build.py`). No GPU timing yet (gallery and recipe 457).
- **Sugar batch bed case fixed** (`porous_sugar_batch_bed`): the air now enters and leaves through the faces of the layer. The plenum and freeboard of free air next to the bed had false cell velocities of 24 to 34 m/s (at 0.3 m/s) from the jump of the resistance across one face, chaotic from step to step; the drying curve is unchanged.
- **Moist beds book their water in the mass ledger**: the vapour a moist porous matrix gives the gas is the `bed moisture` source of the mass account; before, a drying batch showed it as mass imbalance (BAL002).
- **Honeycomb store case settles its flow** (`porous_storage_charge`): the flow runs with steps of 0.5 s until it has settled, then the temperatures march with steps of 30 s (`[energy.frozen_flow]`); the plenum swirl no longer wanders from step to step, the thermocline is the same within 0.1 K and the run is faster.
- **Sprays in a GPU run: turbulent dispersion in the parcel kernel (GPU plan G8, stage 2)**: the tracking kernel of the parcels (`parcel_track`, 455) now covers the eddy-lifetime dispersion (D243, D330). A parcel enters its eddies on the flow device from k and ω or ε of its cell, read where the turbulence model keeps them; the standard normal numbers of the eddies come packed with the parcel, drawn by the host with the keys of the host tracker, so no random number, logarithm or cosine is formed on the device and every bit of a run stays. A parcel that enters more eddies than it has numbers for runs once more with four times as many, as with the exchange records. 167,400 parcel tracks with dispersion (1.9 million eddies, eddies of all lifetimes, planar and in space) agree with the host tracker in every bit; 15 spray and fog cases bit for bit as before. `spray_dispersion`: all parcel tracks on the flow device (none before); copies per step in the CPU dry run 87.5 to 78.8 at 4500 cells and 87.3 to 62.9 at 162k cells. The GPU sweep has the dispersion case as a model row and a 162k size row; its before/after chart draws bars from zero when the values lie within one decade. Sprays with evaporation, breakup, distortion drag, wet solids or datum surfaces keep the host tracker. Not run on a GPU yet. Gallery and recipe 460.
- **Sprays in a GPU run: evaporating drops in the parcel kernel (GPU plan G8, stage 3)**: the tracking kernel of the parcels (`parcel_track`, 455, 460) now covers drops that evaporate or take up vapour: the d² law of a sub-step (Ranz-Marshall or Abramzon-Sirignano), Raoult's law at the surface with the vapour pressure of water or a library liquid, the gas properties of the film by the 1/3 rule (one source for host and kernel), the sub-step limits of the drop and the vapour in the exchange records. The kernel reads the vapour fraction and the temperature where the species and energy equations keep them. A parcel that needs more exchange records or eddies than a launch gave room for now stops at the start of that sub-step and goes on from there in the next round, instead of starting again: no work twice, less room per parcel. With every parcel tracked on the device the saturation limiter takes only temperature, vapour and face fluxes to the host. 191,123 tracks of evaporating drops agree with the host tracker in every bit, also in rounds with room for two records; 15 spray and fog cases bit for bit as before. `spray_evaporation`, `spray_condensation`, `spray_heptane_evaporation` and `spray_chamber_ecn`: all parcel tracks on the flow device (none before). Copies per step in the CPU dry run: 1147 to 1063 at 162k cells (spray module 122 to 54); on the small cases with as many parcels as cells they rise (heptane case at 2000 cells 373 to 515). The GPU sweep has a heptane model row and a 162k evaporation size row. The Peng-Robinson surface, breakup, distortion drag, wet solids and datum surfaces keep the host tracker. Not run on a GPU yet. Gallery and recipe 461.
- **Colab notebook for coupled radiation.** `tools/notebooks/radiation_coupled_colab.ipynb` runs the GPU check of coupled radiation (`tools/check/gpu_radiation.py`) on a Google Colab GPU and downloads its tables and logs (recipe 447).
- **GPU chemistry check (G7)**: `tools/check/chemistry_gpu.py --gpu` judges fields dominated by rounding in the all-speed cases (heat release at equilibrium, chemical time) against the difference of two CPU runs, and compares the supersonic combustor at 11 iterations. Gallery 445 has the first GPU run (Quadro RTX 4000: 8 of 8 rows bitwise, flames within 5e-10 of the CPU).
- **The host loops of the heat pipe on the device (D498 stage D).** The
  sink of the wicks and the comparison of the coupled solver's matrices
  with those of their multigrid hierarchies run as kernels, the interfaces
  between regions and the phase change copy only their own cells and
  faces, the loops left on the host use all threads, and the nearest wick
  surface is found by a k-d tree. The laptop heat pipe copies 67 instead
  of 151 MB per iteration, and 20 iterations take 41 instead of 60 s on 4
  CPU threads (15 s of it the search at the start); results bit for bit
  the same. Check:
  `python3 tools/check/gpu_heat_pipe_loops.py` (`--gpu` on an NVIDIA GPU).
  Gallery 464, recipe 464, D498.
- **G3 on an RTX 2080 (same card before and after)**: the relief valve runs 1.14x to 1.59x faster than the CPU (copies 4654.7 to 2253.7 cell fields per step), the 250k moving all-speed piston 4.40x to 4.59x; the three pistons and bundles of a few hundred cells stay slower than on the CPU (0.14x to 0.61x). All 10 steps pass, both sweeps 20 of 20. Gallery 446.
- **`gpu_before_after.py` no longer shows the tables of an earlier run**: when a sweep had a failed row, its table was not copied and the copies lines and the chart came from the run before. The script now removes its earlier tables and chart at the start and takes each sweep's table whenever that sweep wrote one, also with a failed row.
- **Sprays in a GPU run are fast again: the host tracks the parcels**: the parcel kernel of GPU plan G8 (455, 460, 461) is slower than the host tracker on the GPU measured (RTX 2080: runs with evaporating drops up to 18 times as long, two-way and dispersed sprays of a few thousand cells up to 1.5 times). The host tracker is the default again on every backend; `[spray] tracker = "kernel"` selects the kernel, with the same numbers bit for bit. `FOEHN_HOST_PARCELS` is gone. The GPU sweep has a kernel row, and judges `spray_evaporation` and `spray_chamber_ecn` against their one-bit CPU noise (their CPU-GPU differences were the same before G8).
- **`gpu_before_after.py` runs again on commits before `[spray] tracker`**: the GPU sweep's parcel-kernel row is left out for a build that does not know the key, instead of failing the "before" sweep.
- **Bills of materials with every release.** `tools/sbom.sh` writes a
  CycloneDX 1.6 file for each program and release target; Executables
  attaches them to the release and lists them in `SHA256SUMS.txt`.
- **Known vulnerabilities stop a release.** `tools/vulncheck.sh` checks the
  lock file against the RustSec advisories, in CI on every push and pull
  request, once a day, and before each release.
- **Updated dependencies:** `serde_json` 1.0.157 (RUSTSEC-2026-0649, -0650,
  -0659: deeply nested JSON could end the MCP server) and, in the Python
  package, `pyo3` 0.29 (RUSTSEC-2026-0176, -0177).
- **Volume of fluid: periodic pairs (L3)**: `[vof]` cases take `type = "periodic"` sides. The interface, its normal and its curvature go through the pair, so a drop or a plume crosses it unchanged. A Rayleigh-Taylor wave across a pair grows at the viscous rate of Chandrasekhar to 0.5 %. A pair driven by a `mass_flow` is refused; use `pressure_gradient`. New case `vof_rayleigh_taylor.toml`. Gallery 470, recipe 470.
- **Volume of fluid: restart**: a `[vof]` run continues from its restart file bit for bit, with BDF1, BDF2 and a phase change, and `vof.csv` keeps its volume account. A file that does not fit is refused with VOF004.
- **One check command for the volume of fluid**: `python3 tools/check/vof.py` runs the tests, two restarts and the gallery case with one PASS or FAIL line each.
- **Liquids as particles, without a mesh.** Smoothed particle hydrodynamics in 2D and 3D on the CPU: `sph.run` runs a liquid with a free surface against walls that stand, slide or turn and reports their force and torque, `sph.fill` builds the particles at the start; particle files for MurmelCraft and ParaView (step 40 stage S1, gallery and recipe 471).
- **Gravity and the volume of fluid on several ranks (L3, LM2)**: `[gravity]` and `[vof]` cases run with `--ranks N` or MPI, also with surface tension, a phase change, periodic pairs and restarts. Every output file is byte for byte that of one rank. Refused on ranks as before: the two-fluid model, sprays, and gravity in a closed volume of a variable density. New case `vof_dam_break_3d.toml`. Gallery 472, recipe 472.
- **G6 on an RTX 2080 (same card before and after)**: the wall-modelled LES channel runs 1.57x to 4.43x faster than the CPU (copies 50.5 to 29.6 cell fields per step), heated 1.53x to 4.29x, DDES with the shear-layer length 8.91x to 10.82x, the shielded σ blend 6.75x to 10.86x; the synthetic inflow shows no gain on its small box (4.70x to 4.86x). All 16 steps pass, both sweeps 38 of 38. Open: the heated wall model books 46.6 % of its GPU run as copy time. Gallery 449.
- **The heat pipe host loops on an RTX 2080 (same card before and after)**: the laptop heat pipe takes 2112 to 1633 ns per cell and iteration to convergence, the whole run 133 to 95 s with the same 405 iterations and thermal resistance; over 60 iterations 2509 to 2015 ns with files bit for bit the same. All 18 steps pass. The target of 1300 ns is not met. Gallery 464.
- **Sprays on a GPU: the confirming run** (RTX 2080): with the host tracker as the default the spray sweep passes all 52 steps and takes the time of the runs before GPU plan G8 or less (evaporation 119,400 ns per cell and step, 1,479,071 with the parcel kernel). Gallery 461.
- **Two-fluid runs no longer stop with "CG breakdown".** With the kept multigrid structure (`[solver] multigrid_refresh = "values"`, the default since D498) a pressure solve could break down where water takes the place of air within a few steps. The solve is now repeated with a full multigrid setup. Runs that did not break down give the same bits as before.
- **Liquids as particles on a GPU.** `[run] backend = "cuda"` or `"hip"` runs `sph.run` with all particles in the GPU memory, from the cells to the wall loads; one kernel source for the CPU, NVIDIA and AMD, checked on CPU threads against the CPU solver. `tools/check/sph_gpu.py` and a Colab notebook compare a GPU with the CPU and print the speeds (step 40 stage S2).
- **Fixed: velocity jumps of two-fluid runs at an open boundary**. Where water at an open top fell back and air followed it, the air speed could rise a hundredfold within one time step; an adaptive run then crawled and a run with a fixed step could hang.
- **The volume of fluid on deforming meshes (L3)**: `[vof]` works with `[mesh_motion]`: pistons, wave makers, shaken tanks, also with a phase change, on ranks and from a restart file. The volume of each phase stays to round-off. A solitary wave from a piston has the height and the speed of the theory within 2.5 % and 1 %. The mass check of a two-fluid run is now its volume balance, so a run where water enters and air leaves no longer fails it, and BC017 no longer warns for flows that gravity or a moving mesh drives. New case `vof_wave_maker.toml`. Gallery 479, recipe 479.
- **Turbulence in two-fluid flows (L3, LM6)**: `[vof]` works with k-ω SST, k-ε and realizable k-ε. Both fluids share one k and one ω (or ε), with the density and the viscosity of the mixture. The damping of Egorov et al. (2004) at the interface is on by default (`[vof] interface_damping = 10`): the gas over a liquid layer then flows as over a wall (1.1 % from the plain channel, 8.9 % without it). Works on deforming meshes, on ranks, with a phase change and from a restart file. New case `vof_hydraulic_jump.toml`. Gallery 480, recipe 480.
- **Fixed: turbulent runs on several ranks** no longer stop when one rank has no wall face.
- **Fixed: a two-fluid run with an inflow into fluid at rest** no longer loses a little water in its first step.
- **Contact angles in the volume of fluid (L3)**: `[vof.contact_angle]` gives a wall the static angle of the interface with surface tension. Drops on a wall take the height and width of the circular cap within 2.3 % from 60° to 135°, bit for bit the same on several ranks. New cases `vof_drop_spread.toml` and `vof_drop_rebound.toml`: a water drop spreads on a wall it wets and jumps off a wall that repels it. Gallery 481, recipe 481.
- **Immersed bodies in the volume of fluid (L3, L13)**: `[vof]` works with `[immersed] method = "cut"`: a body given by its shape or an STL file stands in the water without a mesh around it and has its own force. A cylinder under still water feels the weight of the displaced water within 0.35 %. Penalised bodies stay refused. New case `vof_cylinder_impact.toml`. Gallery 482, recipe 482.
- **Fixed: the wall pressure of two-fluid cases** now includes the weight of the fluid between the cell centre and the wall. Forces and wall pressures on floors and bodies under water missed half a cell of depth before; the flow itself does not change.
- **Passive scalars in the volume of fluid (L3)**: `[scalars.<name>]` works with `[vof]`. A scalar moves with the mass of the mixture; `[vof.scalar_diffusivity]` gives it one diffusivity per phase, and with 0 in one phase it stays in the other (a dye in water). New case `vof_dye.toml`. Gallery 483, recipe 483.
- **Stirred two-fluid flows (L3)**: `[vof]` works with rotating frames (`[[mrf]]`) and with sliding meshes by imprinting (`[[sliding]]` with `rotor_interface` and `stator_interface`), also on several ranks. The volume of each fluid stays while the faces of the interface are made anew. Conformal stepping stays refused. New study `examples/studies/three_mixer/oil_water.toml`: oil and water in a vessel with three stirrers. Gallery 484, recipe 484.
- **Volume of fluid in the GPU sweep**: `tools/check/gpu_sweep.py` runs nine VOF models (dam break, periodic pair, contact angle, k-omega SST, moving mesh, cut body, dye, sliding mesh, film boiling) and a dam break with 356k cells on the CPU and the GPU and compares fields, speed and copies: `python3 tools/check/gpu_sweep.py --only vof`.
- **Nightly test runs fixed**: the nightly and full CI tier compile the test programs with the `ci` profile, as pull requests do. In the `release` profile the test programs of the flow solver needed up to 10 GB of memory each to compile, and GitHub lost its 16 GB Ubuntu runners in the December nightlies. The nightly case jobs still build and run the shipped `release` program. Recipe 5.
- **CI jobs that never got a machine start again by themselves**: when GitHub has no free macOS runner, a new workflow runs those jobs again, at most five times, and only when no other job of the run failed. Recipe 5.
- **HDF5 library updated for a security hole:** `hdf5-metno` 0.15.5 (RUSTSEC-2026-0719: a prepared HDF5 file with an unusual enum type could overwrite memory when it was read).
- **Liquids as particles, first run on a GPU.** On a Tesla T4 `sph.run` gives the flow of the CPU solver at 25 million particle steps per second (348,480 particles); the table is in gallery 471.
- **Liquids as particles: right friction at walls.** The viscous force now comes from corrected velocity gradients (`[sph] viscous = "stress"`, default with no-slip walls), on the CPU and the GPU: the torque of rotating cylinders is right within 2 % (before: up to 6 % low) and the velocity within 0.001 m/s. The default kernel in 2D is a little wider (h = 1.45 Δx), and water above an edge no longer hangs on the wall under strong tension.
- **Volume of fluid on a wedge: no false swirl.** On wedge and symmetry planes the solver took the fluid of the face by the sign of a flux that is only round-off, so a water cell could get the viscosity of air on one side. A drop then began to turn around the axis, and results depended on the last bit of the input. Faces that no fluid can cross now take the fluid of their cell. Results of VOF cases with wedge or symmetry planes can change: the bouncing drop of the gallery leaves the wall at the same time but has another shape in flight.
- **Volume of fluid measured on a GPU:** 2.2 to 5.9 times the CPU on an RTX 2080 from 7,000 cells on, for nine models with every feature (gallery 490).
- **Liquids as particles: restart.** `sph.run` writes `restart.sph` (at the end and every `[output] restart_every` seconds) and goes on from it with `restart`: the continued run has the bits of one that never stopped, on the CPU and with the GPU kernels. A file of another case is refused (SPH006).
- **Two-fluid model on a wedge: no false swirl.** As in the volume of fluid, the sign of a round-off flux chose the phase fractions on wedge planes, symmetry planes and walls. Bubbles in a pipe got a velocity around the axis of up to 9 mm/s. These faces now take the fractions of their cell. Two runs one bit apart now agree to 1e-11 after 40 steps in all five two-fluid cases of the GPU sweep, so the sweep holds them to its normal limit again (gallery 492).
- **Host work of a time step on all threads.** The energy balance of a transient run and the forces of gravity and surface tension of a VOF run were computed on one thread while the GPU waited. On meshes with more than about 65,000 faces they now use all threads (42 % less time on four), with the same bits for any number of threads. A VOF step also copies 15 to 28 % less between CPU and GPU. Results are bit for bit the same in 20 cases; on an RTX 2080 a dam break of 356,400 cells takes 17 % less time per step. All 50 steps of the GPU sweep for VOF, two-fluid, cavitation and boiling passed (gallery 493).
- **Coupled radiation measured on a GPU.** On an RTX 2080 nine meshes give the
  same bits as the bundles on the CPU threads; the radiation calls are 2.6 to
  3.3x faster on 256 000 cells and mostly slower below 10 000 cells, where
  `[radiation] device = "cpu"` is the better choice.
- **GPU chemistry check (G7)**: the supersonic hydrogen combustor is compared after 1 iteration; later iterations of CPU and GPU part through the loose linear solves of the coupled flow, without chemistry too.
- **Liquids as particles: fine particles where they are needed.** `[[refine]]` gives a wall or a shape its own spacing, down to an eighth of the coarsest; the zone moves with its wall, particles split and merge on the way in and out, and mass and momentum stay exact. In a drum with three bars the torque comes within 7 % of the run with fine particles everywhere, with a fifth of the particles. On the CPU and with the GPU kernels, also from a restart file. New case `drum_with_fine_bars.toml`. Gallery 497, recipe 497.
- **Wall-modelled LES: a cheaper solve for the friction velocity**: the wall model takes one integral per Newton step and stops at the converged root, 6 integrals per wall face instead of 10.5 on average and 6 instead of 42 for the slowest in the channel at Re_τ 1000 (never more than 13 for h⁺ from 10⁻³ to 10⁶). The channel runs in 6.4 s instead of 9.1 s per 10 steps on four CPU cores; on an RTX 2080 the old solve took 44 to 49 % of the run. u_τ changes by at most 1e-12, so runs with `[les.wall_model]` are no longer bit for bit those of an earlier version; Re_τ 1015 before and 1013 after (Dean: 1016). The GPU sweep gets a wall-modelled channel of 262k cells. Gallery 479f, 449.
- **Liquids as particles inside a finite-volume flow.** `[sph]` in a volume-of-fluid case makes all of the liquid, or that of a box, particles: they push the air and feel its pressure, and liquid crosses the sides of the box both ways and keeps its volume. A drop that falls into a pool, with the splash as particles and the calm water and the air on the mesh; the period of sloshing water within 2.2 % of the exact one. On the CPU, on one rank, without restart. New cases `sph_drop_into_pool.toml` and `sph_sloshing.toml`. Gallery 499b, recipe 499b.
- **Liquids as particles: gears and other fast walls.** `walls = "wall-function"` takes the stress of the law of the wall where the boundary layer is thinner than a particle, `turbulence = "sigma"` adds the small eddies, and a wall comes up to its speed over `ramp`. Smooth round walls no longer brake a liquid that slides along them, containers full of liquid keep their mean pressure, and `sph.csv` has the mean loads between its rows. A gear runs through two turns in an oil bath, but its torque is only about a fifth to a seventh of the fit of measured ones: the oil leaves the teeth. `tools/mesh/spur_gear_stl.py` writes spur gears. New case `gear_in_oil.toml`. Gallery 499a, recipe 499a.
Nothing yet.
- **Volume of fluid with second-order time schemes: a moving interface no longer disturbs the velocity.** With second-order backward differences (the default) and with Crank–Nicolson, the time term of the momentum equation did not match the mass that the fluxes move across an interface. Two fluids that move together at 0.8 m/s with a density ratio of 10 came out between 0.787 and 0.811 m/s after ten steps; now they keep their velocity to round-off. First-order steps were exact before and do not change. Results of VOF cases with the second-order schemes change slightly.

---
- **Fog droplets merge, settle and deposit on the walls (fog track C8, D513).** `[fog.coagulation]` lets the droplets meet by Brownian motion (Fuchs), in the eddies of a RANS model (Saffman and Turner) and by their different fall speeds (with Long's collision efficiency); the liquid is kept exactly, the number falls. `[fog.drift]` lets every droplet size fall at its own speed against the gas and stick to the walls it reaches, from a turbulent flow at the deposition velocity of Wood (1981). The liquid on the walls leaves the gas with ledger rows of its own (`fog deposition`, `fog deposition enthalpy`), and `fog_deposition.csv` lists it per wall. `fog.initial` and `fog.boundary` give a fog its droplet size at the start and at the inlets, so fog can now enter with an inlet. New cell fields `fog_merging_rate`, `fog_fall_speed`, `fog_deposition_rate`, `fog_deposited`, new columns in `fog.csv`, warning FOG003. Merging meets Smoluchowski's equation solved on size classes within 0.5 %, the settling the exact rate, the deposition in a pipe Wood's fit to the measurements within 6 to 16 %. Not yet: impaction in bends, thermophoresis, the drift on ranks and in the all-speed form. Cases `fog_settling_box`, `fog_merging_box`, `fog_deposition_pipe` and `fog_settling_chamber`, check `tools/check/fog_coagulation.py`, gallery and recipe 504.
- **Fog nucleates the right number of droplets, whatever the time step.** The fog step made up to 200 times too many droplets in a burst when the time step of the flow was large (its first sub-step was not limited and newborn droplets did not grow within it), and in warm fog the temperature swung about saturation because the step limit left out the latent heat. Droplet sizes now move along the radius, newborns grow from their birth and the gas answers within the sub-step. Against droplets followed one by one through a burst the number is within 40 %, the liquid within 2 % and the temperature within 0.1 K. Number and size of the droplets change in every fog case with nucleation.
- **Fog keeps its spread of droplet sizes.** Where the transport had limited the moments and the liquid of a cell apart, the fog step reset the third moment alone; the set broke, fell back to droplets of one size and kept only part of the liquid, and everything downstream stayed so. Now all radii are scaled together, so number, liquid and spread stay. This changes the droplet sizes of every fog case.
- **Condensed species no longer diffuse like a gas.** Species such as `H2O(L)` take a Schmidt number of 1.5·10⁴ unless `[species]` names one; before, the fog liquid ran ahead of its droplets by molecular diffusion.
- **Fog droplets that evaporate near saturation** no longer use up the sub-steps of the fog step (FOG002): its step length now counts the Kelvin term. The mass account of a closed box at rest no longer warns about round-off (BAL001).

## 2.2.0 (2026-12-14) – large-eddy simulation, heat pipe limits, fog in turbulence and radiation, cavitation validation

**In one paragraph.** Foehncraft 2.2.0 follows 2.1.0 of 11 December and adds
capability without breaking case files or output formats. Its main addition
is large-eddy simulation (step 37): subgrid models (σ by default, WALE,
Vreman, AMD, Smagorinsky) with a dynamic procedure, hybrid RANS–LES on k-ω
SST (DDES, IDDES) checked in the grey area behind a backward-facing step,
synthetic inflow turbulence, wall-modelled LES with a thermal wall model,
explicit RK3 and IMEX Runge–Kutta steps, a per-face convection blend,
statistics over homogeneous directions, and LES on MPI ranks and GPUs, with
periodic meshes now on ranks too. Heat pipes report their limits and run
against gravity, dry out, reach their boiling limit and run on the GPU
(HP4 to HP9). Fog forms on condensation nuclei, mixes in turbulence and
takes part in the radiation (C5 to C9). Two-fluid cavitation is checked on
sheet cavities, cryogenic flow and dense vapour clouds (CV2, CV2b).
Honeycomb heat stores (PM3), flamelet tables with heat loss and ammonia
(F1, F2) and the reduced fluidized bed at a preset temperature (BFB-6a)
complete the release.

### Highlights

- **Large-eddy simulation, step 37** (LES0 to LES8, item 7; D480 to D487,
  D172 to D175): subgrid models and the dynamic procedure, hybrid RANS–LES,
  synthetic inflow, wall models, RK3/IMEX, ranks and GPU kernels; show cases
  channel Re_τ 180, T-junction thermal mixing, square jet, grey-area step.
- **Periodic meshes on MPI ranks** (W10).
- **Heat pipes HP4 to HP9**: report and limits, gravity and tilt, dry-out,
  boiling limit, GPU backend.
- **Fog C5 to C9**: numerics, condensation nuclei, turbulent mixing,
  visibility and scattering in the Monte Carlo radiation.
- **Cavitation validation** (CV2, CV2b): Delft venturi sheet and bubbly
  shock, liquid nitrogen on Hord's ogive, dense clouds.
- **Honeycomb heat stores** (PM3), **flamelet heat loss and ammonia** (F1,
  F2), **reduced bed** (BFB-6a).
- **Fixed**: `foehn bench suite` on a fresh install (#411).

### Upgrading from 2.1

- Case files and output formats of 2.1 read unchanged; every new model is
  opt-in by its own key (`[les]`, `[les.dynamic]`, `[[synthetic_inflow]]`,
  `[table] heat_loss`, `storage`, ...).
- Fog cases give slightly different droplet numbers: μ₃ now follows the
  species `H2O(L)`, and the fog fields step in first order in time also in
  BDF2 cases.
- `kinetic_energy_preserving` on meshes with skewed faces now takes the Gauss
  pressure gradient (a note in the log); hexahedral cases are unchanged.

### Known limits

- LES: no data-driven wall model (no licensed weights published); statistics
  and the wall-model state are not in `restart.h5` (a continued run starts
  new statistics); LES with the volume of fluid or the two-fluid model is a
  plan only (step 38).
- Solid fuels: the bed temperature is preset (BFB-6a); a computed bed and
  reacting fuel parcels follow.
- The AMD backend (`backend.hip`) is still unverified on AMD hardware.

### All changes

- **Heat pipe report and limits (step 31, stage HP4, D403).** Every run with a `phase_change` interface ends with the block `solves[].heat_pipe` in `result.json` and `flow.json` and the frame "Heat pipe" in the log: the heat load and where it enters and leaves (`phase_change` keys `evaporator`, `condenser`, or found from the sign of the heat), the thermal resistance R_th split at the saturation temperature into its evaporator and condenser parts, the effective length, the equivalent conductivity k_eq, the spread and standard deviation of the wall temperature, the largest Mach number of the vapour and the largest Weber number at the wick surface, and the heat transport limits: capillary (from the resolved pressure drops), sonic (Levy), entrainment (Cotter) and viscous (Busse, from the resolved vapour pressure drop), with the limiting one. A load above a limit other than the capillary one warns with CHT006. Keys `cross_section` and `vapour_cross_section` replace the sections the report measures. Gallery and recipe 396f, with a map of the limits over the operating temperature; `tools/plot/heat_pipe_report.py`.
- **Heat pipes against gravity (step 31, stage HP6).** `[gravity]` now works with a `phase_change` interface: each closed fluid part (the liquid in the wick, the vapour) takes its own reference density, so its reduced pressure needs no hydrostatic gradient, and the interface adds the hydrostatic parts back to get the static pressures that set the saturation temperature and the capillary pressure. The `phase_change` block reports the hydrostatic head along the interface (`gravity_head`), the capillary limit of the heat pipe report treats the head as a part that does not scale with the load (0 when the wick cannot lift the liquid at all), and every run writes the faces of each interface to `phase_<name>.csv`. Gravity with several fluids stays refused outside a heat pipe, and the Boussinesq model with several fluids is refused (REG006). New case `heat_pipe_flat_3d_tilted.toml`; gallery and recipe 396g with a tilt sweep and unrolled maps of the wick surface; `tools/plot/heat_pipe_tilt.py`.
- **Heat pipes that dry out (step 31, stage HP7).** A `phase_change` interface with a `pore_radius` now lets its wick drain where it cannot hold the capillary pressure: every wick cell takes the capillary pressure p_v − p_l it has to hold, the saturation follows the Brooks–Corey curve above the entry pressure 2σ/r, the liquid permeability falls with it (Burdine), and the part of the wick surface the wick no longer wets stops evaporating and only conducts, so the heated wall runs hotter. On by default with a pore radius (`dry_out = false` keeps the wick wet); keys `pore_size_index`, `residual_saturation`, `saturation_relaxation`, `permeability_floor`. The `phase_change` block reports `dry_fraction` and `saturation_min`, `phase_<name>.csv` a `wetness` column, `fields.vtkhdf` a `saturation` field, and CHT005 says how much of the surface is dry. Below the capillary limit nothing changes. New case `heat_pipe_flat_3d_dryout.toml` (60° with the chips up, 100 µm pores: 22.5 % dry, the evaporator 24 K hotter than with a wet wick); gallery and recipe 396h with a tilt sweep; `tools/plot/heat_pipe_dryout.py`.
- **The boiling limit of a heat pipe (step 31, stage HP8).** The heat pipe report now gives the boiling limit from the resolved fields: over the faces between the wall and the wet wick, the superheat of the wall against the superheat at which the vapour nuclei of its cavities grow, T_sat(p_l + 2σ/r_n) − T₀ (new key `nucleation_radius`, default 2.54·10⁻⁷ m), with the face that decides it (`boiling`: position, wall temperature, liquid pressure, 2σ/r_n and the two superheats), the largest nucleation use, a log line and CHT006 above the limit. New case `heat_pipe_flat_3d_boiling.toml` (10 µm nuclei: the wall under the GPU runs 12.2 K above saturation, bubbles grow at 11.8 K, limit 19.4 W below the 20 W load); gallery and recipe 396i with a sweep over the nucleation radius; `tools/plot/heat_pipe_boiling.py`.
- **Heat pipes on the GPU backend (step 31, stage HP9).** Heat pipes, porous regions of one temperature (`effective_conductivity`) and porous regions without the energy equation now pass the case checks with `[run] backend = "cuda"` or `"hip"` (`--backend cuda`): the porous resistance, the rows of the phase-change interface, the saturation level, the wick saturation and the heat pipe report read the device fields and write their rows back once per outer iteration, the same code the CPU device runs. POR002 refuses the GPU only for a matrix with a temperature of its own (stage PM5 of the porous plan). `python3 tools/check/heat_pipe_gpu.py --gpu` (Colab: `tools/notebooks/heat_pipe_gpu_colab.ipynb`) compares the five heat pipe cases and two porous cases between the CPU and the GPU; it passed on a Colab GPU; without `--gpu` the check runs the case checks on the cuda backend and its comparison against itself.
- **Flamelet tables with heat-loss levels, and ammonia flamelets and tables (reacting flows, stages F1 and F2; D360, D364, D435).** `[table] heat_loss = [0.0, …, 1.0]` gives a premixed table a sixth axis, the heat-loss level η: the share of the sensible enthalpy above `floor_temperature` (default the colder stream) that a state has lost, h = h_ad − η (h_ad − h(Y_ad, T_floor)). The states come from burner-stabilised flamelets of each equivalence ratio at fractions of its free mass flux ρ_u S_L (`burner_flux_ratios`, default 0.7, 0.45, 0.3, 0.2, 0.12, 0.07), linear in η between them at each progress; past the coolest one the composition freezes and the sources fade linearly to zero at η = 1 (diffusion tables get only that). A first version that kept the adiabatic composition at every level and took the mechanism's rates at the cooled state made the rates rise with the loss (hot radicals at low temperature) and was dropped. The table header goes to version 2; version-1 tables load with η = [0]. `[chemistry] enthalpy_deficit = "<scalar>"` carries the enthalpy deficit ψ (diffusivity λ/c_p) with the heat the walls of the energy equation take from their cells as its source; each cell reads the table at the level whose enthalpy lies ψ below the adiabatic one (exact inversion), field `heat_loss_level`, and the chemistry line of the log reports the walls' heat, the levels and the cells past the last level. Without the key a table with levels reads as η = 0, bit for bit the table without levels. New cases: `flamelet_ammonia_air_konnov.toml` (7.38 cm/s against the measured 6 to 7), `flamelet_ammonia_hydrogen_air_konnov.toml` (60/40 by volume, 28.1 cm/s against about 35), `table_hydrogen_heat_loss_konnov.toml` (88 s), `table_ammonia_hydrogen_heat_loss_konnov.toml` (with NO, 31 minutes, not built in CI), `slot_flame_hydrogen_cooled_wall.toml` (the walls' heat in ψ equals the ledger's conduction to 2e-4, ψ out matches walls and inlets within 2.0 %, held cells −5.0 % of the reaction heat, shown: the mixture-averaged table holds about −4 % with adiabatic walls already) and `slot_flame_ammonia_hydrogen_cooled_wall.toml` (walls' heat to 4e-4, ψ out within 3.7 %, held −1.8 %, fuel NO about 11 000 ppm dry; NO near the cooled walls falls to the level of the cooled flamelets, shown); `tools/plot/flamelet_heat_loss.py`, `python3 tools/check/flamelet_heat_loss.py`. Not yet: the turbulent flame speed closure ignores the levels, radiation and conjugate interfaces do not feed ψ, no non-adiabatic diffusion flamelets. [Gallery flamelet-heat-loss-f1](docs/gallery/species.md#flamelet-heat-loss-f1), [recipe flamelet-heat-loss-f1](docs/recipes/species.md#flamelet-heat-loss-f1).
- **A reduced fluidized bed at its preset temperature, coupled to the freeboard (step 35, Level 3A, BFB-6a, D463).** New tool `fuel.bed` (`foehn fuel bed <case> [--incident W/m2] [--toml FILE]`, Python `fc.call("fuel.bed", …)`, MCP): a 0D well-stirred bed held at the preset bed temperature (plant practice) that solves the share of its combustible volatiles burnt in the bed and splash zone so that its energy balance closes, fuel + fluidising gas − gas out − ash = radiation to the freeboard + immersed tubes + walls + a declared rest (`[bed.heat]` in the surrogate case format: `surface_area`, `emissivity`, `incident_radiation`, `tubes`, `walls`, `other`). At a fixed temperature the balance is affine in the share, so the solve is exact (two surrogate evaluations and one at the answer); the share is bounded by the oxygen of the fluidising gas, and a bed that cannot hold its temperature is reported as too hot (the char alone heats it) or oxygen-limited, with the surplus or shortfall (FUE004). New `[bed]` table of a steady flow case (`file`, `boundary`, `every`, `tolerance`, `relaxation`): every `every` outer iterations the bed reads the emission and the absorbed running mean the Monte Carlo radiation computes on its boundary, solves again and puts the composition of the relaxed share on the bed inlet (the mass flow and temperature do not change); the run converges when the heat the bed would be out of balance by is below `tolerance` of the fuel heat input (FUE005 otherwise). The bed books its own thermal account (region `bed`) whose radiation row is an exchange pair with the freeboard's `thermal radiation` row of the bed boundary; `result.json` `bed`, `bed.csv`. Refused with transient cases, regions, ranks, multiphase and the all-speed form (FUE003). The surrogate's bed stream now reports its enthalpy flows and the oxygen all volatiles would take. Case `examples/cases/fuel/bed_generic_rdf.toml` and `examples/cases/flow/furnace_staged_bed_coupled.toml` (the BFB-3 furnace on the bed: converged in 4000 iterations, 5 min 20 s on 4 threads, share 0.246 against the 0.25 BFB-3 assumed, coupling residual 4·10⁻⁵, radiation pair 2·10⁻¹¹ W, first law 5·10⁻⁴); check `tools/check/bed_reduced_bfb6.py`, plot `tools/plot/bed_reduced.py`, gallery and recipe 406o.
- **Two-fluid cavitation: closed volume account, sheet cavities, the Delft venturi (step 36, CV2).** After the pressure solve the cavitation rate and the volume sources of compressible phases are corrected with the pressure correction, so the fractions carry the volume of the corrected fluxes: the volume account of a cavitating slot closes to 7e-12 (CV1: 4.9e-4) and the outer iterations converge in about 6 per step (CV1: at the cap of 10). The rate takes the chord through the vapour pressure as its pressure slope where that is steeper than the tangent, vapour above its saturation pressure is an ideal gas (IF97 has no vapour there), and the bubbles of the cavitation phase hold saturated vapour at their temperature, ρ_v = ρ''(T), as in the Rayleigh–Plesset model. With the blending of MP5e a cell may hold up to 99 % vapour (`vapour_max`, 90 % without blending). The slot orifice now runs at 20 kPa (CV1 diverged at 2 ms) and chokes at the same upstream pressure as at 12 kPa; bubbles that collapse condense what was there. New case `two_fluid_cavitation_venturi.toml`: partial cavitation in the converging-diverging nozzle of Jahangir et al. at σ = 1.0, with the X-ray void fractions of Jahangir et al. 2019 (CC0) in `examples/studies/venturi_delft/data` and `compare.py`, which compares the time-averaged void profiles at the six measured stations. Open: with k-ω SST the dense vapour clouds of a slot at 8 kPa still diverge after about 3 ms (without turbulence it runs on); Rouse–McNown, NACA 66 and Hord's cryogenic ogive move to CV2b. Check: `python3 tools/check/two_fluid_cavitation.py`.
- **Two-fluid cavitation: liquid nitrogen on Hord's ogive, dense vapour clouds that keep running, the bubbly shock of the Delft venturi (step 36, CV2b).** Nitrogen and parahydrogen join the liquid library (fits to the NIST WebBook saturation tables; parahydrogen's surface tension takes its own exponent), and `[two_fluid.cavitation] vapour_pressure = { liquid = "nitrogen" }` takes the vapour pressure and latent heat of any library liquid at the liquid's temperature, with `density = "saturated"` for the saturated vapour in its bubbles (Clausius–Clapeyron from the fits). A thermal bound keeps the latent heat of one step from taking the liquid of a cell past the saturation temperature of its pressure, with the bound's own slope on the pressure diagonal: in a cryogen this is the thermal delay of cavitation, and without it condensation in sheet cells with 1 % liquid heated that liquid past the critical point; water at room temperature runs bit for bit as before. Where the interface sits at the liquid's temperature, the vapour's heat exchange with it is implicit in the liquid temperature (explicit, cells with a few per cent liquid swung by hundreds of kelvin). New case `two_fluid_cavitation_hord_ogive.toml` (mesh `examples/meshes/hord_ogive.py`, data of NASA CR-2242 run 312D in `examples/studies/hord_ogive` with `compare.py`): liquid nitrogen at 83 K and 23.5 m/s, inlet 289.6 kPa (Hord 287.5), the liquid under the cavity 0.67 K colder than the free stream (Hord 1.60 K) and the cavity pressure 13.4 kPa below the free stream's vapour pressure (Hord 24.8 kPa), cavity 1.86 cm (1.52): the thermal delay in sign, about half its size. The dense cloud of the slot orifice at 8 kPa, which broke after 2.8 ms in CV2, was not a k-ω SST effect: the drops of 0.1 mm in its vapour-continuous cells held the light vapour too loosely; with drops of 10 µm (`[two_fluid.blending] liquid_diameter = 1.0e-5`, now in the case) it runs through 4 ms and the slot still chokes at 12, 8 and 20 kPa (C_d/√K 0.643). The Delft venturi at σ = 0.40 runs 20 ms (`tools.plot.two_fluid venturi OUT RUN 0.01 0.4`); its sheet is still growing, the shedding cycle needs a longer run. Rouse–McNown (V4) and NACA 66 (V7) are deferred (their sources are not reachable or not reusable here). Check: `python3 tools/check/two_fluid_cavitation.py` (`--long` adds the venturi and the ogive).
- **Honeycomb heat stores, porous plan stage PM3 (D273 to D275).** A `honeycomb` with `length` and without `nusselt` now takes the mean Nusselt number of the developing laminar flow over one brick, per cell from its channel Reynolds and Prandtl numbers (Muzychka & Yovanovich 2004; `development = "simultaneous"` or `"thermal"`; 2.98 remains the long-brick limit), or reads `table = "<file>.toml"` with Nu_m(Re[, T]) (held at the ends of its range with warning POR004). The matrix of a porous region conducts into the solid regions it touches (a housing, D274), the frozen-flow march (`[energy.frozen_flow]`) works with porous matrices also without solid regions, and a conjugate restart carries the matrix temperature. `storage = { hot, cold }` writes `storage.csv` and the `storage` figures in `result.json`: stored heat, utilisation, thermocline depth and thickness. New gallery example 407p: a 3D store of 2 × 2 × 5 ceramic bricks in a refractory housing charged at 873 K (`porous_storage_stack_3d.toml`). `porous_storage_charge.toml` keeps `nusselt = 2.98`; other honeycomb cases with `length` and `[energy]` now take the developing flow.
- **Fog on condensation nuclei (fog track C6).** `[[fog.nuclei]]` adds populations of particles to the fog: soluble ones (hygroscopicity κ) activate after κ-Köhler theory, insoluble ones (κ = 0) after Fletcher's heterogeneous rate by their contact angle, with log-normal dry radii, carried as two scalars per population (all and free nuclei) plus the dry volume and solute of the nuclei in the droplets. The droplets grow with the water activity of their nucleus and give it back when they shrink below their critical radius. Fog now forms at the small supersaturations of real plumes: exhaust at 40 °C and 95 % into air at 0 °C gives about 10³ droplets per cm³ of 2 to 10 µm where homogeneous nucleation gives none (gallery and recipe 407x, case `fog_nuclei_plume`, `python3 tools/check/fog_nuclei.py`). `fog.csv` gains `activated_s` and `removed_s`.
- **Fog numerics (fog track C5).** The fog liquid is carried once: μ₃ follows the species `H2O(L)`, so they no longer drift apart. Nodes that shrink below their critical size in sub-saturated gas leave the fog and free their nuclei (QMOM has no flux through r = 0). The implicit sinks of the nuclei take exactly the change of the step, so a population is never activated twice. The fog fields are integrated to first order in time also in BDF2 cases, because BDF2 carried a nucleation burst on as a trend (half as many droplets again); flow, energy and species keep BDF2.
- **Fog in turbulent mixing (fog track C7, D488).** `[fog.turbulence] model = "beta-pdf"` lets fog nucleate and activate nuclei in the fluctuations of a turbulent mixing layer instead of at the cell mean: the fog carries the mixture fraction of its two streams (`stream` names the inlets of stream 1) and its variance (algebraic from k, ε and ν_t, or transported), and averages the nucleation rate and the activation of nuclei over a presumed β-PDF of it, with the state at each mixture fraction on the mixing line through the cell mean; the droplets grow and evaporate at the cell mean (growth averaged over the PDF overheated a closed test cell by 56 K). The output gets `fog_segregation`, `fog_pdf_saturation`, `fog_pdf_nucleation` and `fog_mean_nucleation`, `fog.csv` gains `pdf_cells`, `max_pdf_saturation`, `pdf_nucleation_s` and `mean_nucleation_s` (gallery and recipe 407y, case `fog_pdf_plume`, `python3 tools/check/fog_turbulence_pdf.py`). Cases without `[fog.turbulence]` run as before.
- **Fog in the radiation, fog visibility, scattering in the Monte Carlo radiation (fog track C9, D497).** `[fog.optics]` gives the fog droplets optical properties from Lorenz-Mie theory: a built-in table of liquid water (refractive index of Hale & Querry 1973) holds the Planck-mean absorption and scattering efficiencies and the asymmetry factor over radius and temperature and the extinction of green light; each cell sums them over its QMOM nodes, with the number of droplets scaled to the conserved fog liquid (`model = "geometric"` for large droplets). With `[radiation]` the droplets add their absorption to every grey gas (grey, WSGG, FSCK, SLW tables) and scatter the bundles: the Monte Carlo radiation now carries a scattering optical depth per bundle and turns it by the Henyey-Greenstein phase function, checked against the exact solution of an isotropically scattering slab, bitwise across ranks, CPU threads only. The derived field `fog-optics` writes the droplet number, liquid content, Sauter diameter, visible extinction, visibility (Koschmieder), absorption, scattering and asymmetry; the tool `radiation.mie` writes tables of other liquids from a CSV of n and k; `result.json` gains `radiation.fog` (gallery and recipe 407z, case `fog_optics_duct`, `python3 tools/check/fog_optics.py`). Cases without `[fog.optics]` and radiation without particles run bitwise as before.
- **Fixed: `foehn bench suite` failed on every fresh install (#411).** The
  reference table `benchmarks/references.json` was missing; it is now in the
  repository (0.1M, 0.4M and 1.6M cells, all four cases) and built into the
  program, so an installed `foehn` needs no source tree. A run without a
  reference gets the new status `no_reference`: it is timed and not ranked, it
  is no failed check, and the larger sizes still run; its result file no
  longer carries its own check value as the reference. A table named with
  `--references` that is missing or cannot be read is an error, and a mismatch
  now says by how much.
- **Changed: CI skips the long-running macOS jobs (#413).** The macOS test
  halves, the macOS MPI job and the macOS debug-assertion job no longer run in
  the PR gate, on main or in the full tier; their last runs hit GitHub's 6 h
  job limit while compiling (the xtask dev tool is also left out of the test
  build). The macOS quick cases still run. Linux and Windows are unchanged,
  and the Linux test shards cap cargo at two build jobs with a swap file.
- **LES plan and its numerics foundation (step 37, LES0a).** Requirements page for scale-resolving simulation (stages LES0 to LES8, D480 to D487): σ model as default with WALE, Vreman and AMD, DDES/IDDES with a shielded stress blend, wall-modelled LES with an exchange point and the total-shear-stress-conserved correction, converged Crank–Nicolson first and Runge–Kutta later. First code: `[solver.momentum] kinetic_energy_preserving` (arithmetic face mean, skew-symmetric convection) and `[solver] rhie_chow = "transient"` (the pressure smoothing scales with the time step). On an inviscid 3D Taylor–Green vortex the numerical dissipation of the convection falls by 54 times against bounded central, and the pressure-coupling loss falls from 0.52 W to 0.08 W and 0.04 W at halved steps (gallery and recipe 479a, `tools/check/les0_numerics.py`). Both keys are off by default; no existing result changes.
- **Large-eddy simulation with a subgrid model (step 37, LES1).** `[les]` adds the subgrid viscosity of the σ model (default), WALE, Vreman or AMD, or runs without a model (implicit LES), with the filter width `cube-root`, `max-extent` or `face-distance`; output fields `nu_sgs`, `filter_width` and `sgs_viscosity_ratio`, and the column `subgrid_dissipation` in `balance.csv` and `result.json`. On the Taylor–Green vortex at Re 1 600 on 32³ cells all four models reach the DNS peak dissipation within 12 %, with the subgrid dissipation four to seven times the numerical one at the peak (gallery and recipe 479b, `tools/check/les_subgrid.py`). Energy, species and scalars are refused with `[les]` for now (LES001).
- **The Re_τ 180 channel LES meets its log-law band (step 37, LES2).** `les_channel_re180.toml` now runs on 48 × 48 × 48 cells (Δx⁺ ≈ 22, Δz⁺ ≈ 11) with the explicit Runge–Kutta step: Re_τ 170 against Dean's 182, the mean profile within 1.26 of the log law for 30 < y⁺ < 100 (band 2; 32 × 48 × 32 cells left it 2.24 high with Crank–Nicolson and 1.91 with the explicit step) and the peak of u_rms⁺ 2.87 against 2.6 in the DNS. The run takes 3 000 steps. `tools/check/les_statistics.py` follows the times of the case file and draws a second run into the chart with `--compare DIR` (gallery 479c).
- **LES statistics over homogeneous directions (step 37, LES2).** `[output.statistics] homogeneous = ["x", "z"]` also averages the time statistics over the planes of cells and writes `statistics_profile.csv`; `spectra = true` adds the energy spectra (`statistics_spectra_<axis>.csv`) and two-point correlations (`statistics_correlation_<axis>.csv`) along each homogeneous direction. A wall-resolved channel LES at Re_τ ≈ 180 (`les_channel_re180.toml`, σ model) gives Re_τ 163 against Dean's 182 and the total shear stress within 2 % of its exact line; the profile sits up to 2.2 above the log law, the known shift of a coarse LES (gallery and recipe 479c, `tools/check/les_statistics.py`).
- **Hybrid RANS-LES on k-ω SST (step 37, LES3).** `[turbulence.hybrid]` with `model = "ddes"` (SST-DDES, Gritskevich et al. 2012), `"iddes"` (Shur et al. 2008, with the wall-modelled LES branch) or `"shielded-sigma"` (the DDES shield blends the SST and σ-model stresses), and `length = "sla"` for the shear-layer-adapted length; fields `les_region` and `hybrid_length`. In a channel at Re_τ ≈ 1 000 on 32 × 48 × 24 cells IDDES resolves the outer layer, gives Re_τ 965 against Dean's 1 016 and follows the log law within 0.9; DDES keeps the attached layer shielded (gallery and recipe 479d, `tools/check/les_hybrid.py`).
- **Synthetic inflow turbulence (step 37, LES4).** `[[synthetic_inflow]]` lays fluctuations with set Reynolds stresses and eddy size on a velocity inlet every time step: divergence-free eddies (the curl of a vector potential, default) or the synthetic-eddy method of Jarrin et al. (2006). The eddies are a function of the time alone, so repeated steps and restarts see the same ones. In a box at 10 % intensity both methods reach the set rms at the inlet within 10 %; the synthetic-eddy method puts 3.6 times more pressure noise into the box (gallery and recipe 479e, `tools/check/les_inflow.py`, LES002).
- **LES on ranks, and with energy and passive scalars (step 37, LES6).** `[les]` and its subgrid models now run on several ranks, bitwise equal to one rank and through a restart. Energy and passive scalars now work with `[les]`: their subgrid flux is a gradient diffusion at the turbulent Prandtl number of the scalar, and walls conduct molecularly. Species are still refused with `[les]`. The wall model, the hybrid models and synthetic inflow still run on one rank only (LES001, LES002).
- **Wall-modelled LES (step 37, LES5).** `[les.wall_model]` gives the wall stress of a coarse LES from the equilibrium wall model (mixing-length ODE with van Driest damping), with the velocity taken at an exchange point a few cells from the wall, an optional time filter, and `tssc = true`, our form of the total-shear-stress-conserved correction of Liu, Xu & Huang (2024). On a channel at Re_tau 1000 with 85 wall units per cell, Re_tau comes out at 1016 (1004 with TSSC) against Dean's 1016, and U+ stays within 0.7 of the log law. Without the wall model the same mesh gives 623 (gallery and recipe 479f, `tools/check/les_wall_model.py`).
- **Explicit Runge–Kutta time step (step 37, LES7, D483).** `[time] scheme = "rk3"` takes the three-stage, third-order strong-stability-preserving Runge–Kutta scheme of Shu & Osher. Every stage is projected by its own pressure, and the momentum matrix holds only the time term. On an advected shear wave the step is third order (Crank–Nicolson: second order). On the Taylor–Green vortex at Re 1600 it gives the peak dissipation of Crank–Nicolson at the same step (0.01186 against 0.01190) in 83 s instead of 142 s. At twice the step it takes 42 s and the peak moves by 4 % (gallery and recipe 479g, `tools/check/les_time.py`, LES003).
- **LES show case: thermal mixing in a T-junction (step 37, LES8).** Hot fluid from a branch mixes into a cold main pipe. The case runs on 46 000 polyhedra made from Gmsh tetrahedra and combines the σ model with its subgrid heat flux, synthetic inflow eddies, the explicit Runge–Kutta step and time statistics of the temperature. The rms of the temperature, up to 9.4 K in the shear layer of the jet and 5.6 K near the bottom wall, marks where the pipe wall sees the largest swings (gallery and recipe 479h, `tools/check/les_tjunction.py`, which also makes the mesh). It runs with the kinetic-energy-preserving convection and no linear upwind (see 479i).
- **Kinetic-energy-preserving LES on polyhedra, and the per-face convection blend (D174, step 37).** The central fraction of the momentum convection can now vary per face: `[solver.momentum] blending = "mesh-quality"` adds linear upwind on faces of poor skewness or non-orthogonality, `"wiggle"` only where the velocity zigzags from cell to cell (an odd–even sensor recomputed in every momentum assembly, on CPU and GPU), `"mesh-quality-wiggle"` both; `"constant"` stays the default and gives the same bits. The energy ledger showed that the divergence of the kinetic-energy-preserving form on polyhedra made from tetrahedra came from the pressure, not the convection: the least-squares pressure gradient did work on the cell velocities. The solver therefore gives `kinetic_energy_preserving` the Gauss pressure gradient on meshes with skewed faces (a note in the log; hexahedral cases keep their results), and the T-junction show case now runs without any linear upwind (gallery and recipe 479i, `tools/check/les_blend.py`).
- **Thermal wall model of wall-modelled LES, integrated wall layer and high-Pr turbulent Prandtl number (step 37 with D172/D173).** The walls of `[les.wall_model]` now take the heat flux of the energy equation and the passive scalars from the exchange point (q_w = ρ c_p u_τ (T_w − T_e)/T⁺(h⁺) with the scalar's `wall_function`); before, they conducted heat molecularly, which on the LES5 channel mesh carried only about 40 % of the heat. New `wall_function = "integrated"` / `"integrated-van-driest"` (the wall layer of Steiner & Irrenfried integrated from the wall, constant properties) and `turbulent_prandtl_model = "kays-crawford-hp"` / `"kays-crawford-hp-2016"`, in RANS and LES: the step 21 tables are met as unit tests, the RANS heated pipe at Re 10⁵ gives Nu within 3.2 % of Gnielinski at Pr 0.71, 7 and 50 (gallery and recipe 479j, `tools/check/les_thermal_wall.py`).
- **LES on ranks and the subgrid model as a device kernel (step 37, LES6).** An LES with `[run] rank_count` or `foehn flow --ranks N` now writes its output: the subgrid fields (`nu_sgs`, `filter_width`, `sgs_viscosity_ratio`, the subgrid row of the ledger) and the hybrid fields are gathered like the others; before, the first field file stopped with an index error. Synthetic inflow (the eddies of the whole inlet on every rank) and DDES, IDDES and shielded σ (the shear-layer-adapted length now reads the halo cells) run on ranks; every table, field and restart file is bitwise one rank (`tools/check/les_ranks.py`, gallery and recipe 479k, case `les_inflow_box_ranks.toml`). The subgrid viscosity and the face viscosity are the kernel entries `sgs_cells` and `sgs_faces`, one body for CPU and GPU, bitwise the former host path on the CPU. Fixed: the D174 sensor entry `blend_faces` was missing from the entries the CUDA backend loads (a test now checks every entry). The wall model, with TSSC, the time filter and the thermal wall model, runs on ranks: every rank updates the columns of all wall faces from gathered cell values, so a column may cross the cuts and the result is bitwise one rank (case `les_wmles_channel_inflow_ranks.toml`, a heated channel entrance on four ranks). Fixed: the k and ω floors of a rank came from the largest inlet k of its own part, so transient k-ω runs (SST, DDES, IDDES) on ranks left the one-rank result where ω reached its floor. Periodic meshes on ranks are refused with a clear message instead of an index error.
- **IMEX Runge–Kutta step for wall-resolved meshes (step 37, LES7).** `[time] scheme = "rk3-imex"` takes the convection with the explicit RK3 of Wray and the compact molecular and subgrid diffusion implicitly in every stage (Spalart, Moser & Rogers 1991, written in Butcher form so that every stage starts from uⁿ and is projected as in `rk3`). The diffusion number of the wall cells no longer limits the step: a suddenly forced channel whose first cell is 0.0048 high runs at Δt = 0.4, 250 times the explicit limit (`rk3` diverges above Δt ≈ 0.0016), within 0.08 % of the analytic Fourier series, and the step is second order with diffusion (third order on a convection-dominated wave). The gradient corrections of graded and skewed meshes and the transposed stress stay explicit, so no lagged term carries an implicit weight. A step costs about 10 % more than an `rk3` step, so `rk3` stays the choice where diffusion does not limit the step (`tools/check/les_imex.py`, gallery and recipe 479l, case `les_imex_channel_startup.toml`).
- **LES show case: a free jet fed by synthetic turbulence (step 37, LES8).** `examples/cases/flow/les_square_jet.toml` cuts a square duct out of a generated hex box with four `remove` boxes of one name, feeds it with divergence-free synthetic eddies and lets the jet draw in air through pressure openings. On 75 000 hexahedra (σ model, `rk3`, the wiggle sensor of D174 against the zigzag of the thin lip shear layer, 56 minutes on four cores) the mean jet, judged as a round jet of the same exit area over x/D_e = 8 to 16, decays with B = 6.59 and spreads with S = 0.085 (12 % slower than the far field of round jets) and entrains 0.314 ṁ₀/D_e (Ricou & Spalding 0.32). `tools/check/les_jet.py` checks a 50-step run in the cloud and judges a full run with `--output` (gallery and recipe 479m).
- **Periodic meshes on ranks (MPI step W10).** A mesh with periodic pairs now runs with `[run] rank_count` or `foehn flow --ranks N`: the decomposition puts every periodic face on the rank of its owner cell and brings the cell behind its partner into the halo, so a pair may cross the cuts (hexahedra, polyhedra and tetrahedra; the geometry of every part is bitwise that of the whole mesh). The pressure-gradient and mass-flow driving run on ranks, the start velocity of the mass flow summed exactly over the ranks. The plane channels and the Taylor–Green vortex of step 37 run on ranks with every output file, the statistics and spectra over the homogeneous planes included, bitwise that of one rank (gallery and recipe 479n, case `les_channel_ranks.toml`, `tools/check/ranks_periodic.py`). Still refused on ranks, with a message: a pair in the heat-flux mode (D109), the MLP limiter of scalars or energy on a periodic mesh, several fluid parts joined by periodic pairs. The mass-flow start of periodic runs is now an exact sum, which may change the last bits of such runs on one rank.
- **Dynamic procedure for the subgrid models (step 37, item 7).** `[les.dynamic]` computes the model coefficient from the resolved field with the Germano identity and Lilly's least squares, for every eddy-viscosity model (`sigma`, `wale`, `vreman`, `amd` and the new static `smagorinsky`, C_s = 0.17). The test filter is the volume-weighted mean over a cell and its face neighbours, on any polyhedra and across periodic pairs; its width comes from the second moment of that stencil (ratio 2.10 on hexahedra) or from `filter_ratio`. The averages are `lagrangian` (default; Meneveau, Lund and Cabot 1996, along the resolved path lines, bounded for any Courant number), `volume` (one coefficient), `planes` (over the planes of the `homogeneous` directions, exact sums) and `local` (over the stencil); the coefficient is clipped to [0, `max_coefficient`]. New output field `sgs_dynamic_coefficient`; the Lagrangian averages travel in the restart file (`les_dynamic_lm`, `les_dynamic_mm`). Runs on ranks and through a restart bitwise like one rank, as device kernels (`sgs_dyn_*`). On the Taylor–Green vortex at Re 1 600 (32³) the dynamic Smagorinsky model finds C_s 0.09 to 0.13 by itself and moves the peak of the dissipation to t 8.55 (DNS 9, static 6.2); in the Re_τ 180 channel it takes C_s to 0.002 at the wall without a damping function, with U⁺ within 0.94 of the log law (gallery and recipe 479o, cases `les_taylor_green_dynamic.toml` and `les_channel_dynamic_re180.toml`, `tools/check/les_dynamic.py`). LES001 now also covers an invalid `[les.dynamic]`.
- **The grey area of hybrid RANS-LES behind a backward-facing step (step 37, item 7).** New cases `les_backstep_ddes.toml` and `les_backstep_ddes_precursor.toml`: SST-DDES of the step of Driver & Seegmiller (1985) at Re_H 36 000 on 116 480 cells, the inflow at x = −4 H a table of u, k and ω per cell (`profile = "table"`) from a 2D SST run of the same model, statistics over the periodic span and 50 H/U. With the shear-layer-adapted length (`length = "sla"`) the shear layer leaving the edge is turbulent within half a step height (resolved −1000 u'v'/U² at x/H 1: 7.2 against the measured 7.05) and reattaches at x_r/H 6.00 against 6.26; with the largest cell extent the roll-up comes late, the bubble grows to 7.47 (+19 %), worse than the 2D SST run it starts from (6.53). A first mesh with y⁺ ≈ 1 at the step top carried 0.001 H cells through the wake at y = H, and the `max-extent` run went unstable once eddies crossed them at Courant numbers above 100; the case now has 0.01 H cells there with the automatic wall treatment (gallery and recipe 479p, `tools/check/les_grey_area.py`; `--output` joins the statistics of a run and its continuations from the restart file).
- **Plan for LES with the volume-of-fluid and the Euler–Euler models (step 38, D489 to D496), docs only.** Assessment of the state of the art (resolved-interface LES with the eddy viscosity damped at the interface and the interface subgrid terms neglected or closed by scale similarity; Euler–Euler LES of bubble columns with a filter wider than the bubbles and bubble sources in the subgrid model; LES of the morphology-adaptive hybrid) and of what the code refuses today (`[les]` with `[vof]` or `[two_fluid]`, VOF with any turbulence model, the two-fluid model with time schemes other than BDF1, multiphase on ranks). Stages LM0 to LM7, the validation set and the proposed decisions are on the new [step 38 page](docs/requirements/step38-les-multiphase.md) and in the [assessment](docs/assessments/les-multiphase.md); the maintainer answered the five cards on 2026-12-13 (Euler–Euler LES first; interface closures and the one-equation subgrid energy from the first stages; DDES with the two-fluid model refused until validated; core validation set of four). Found on the way: `[turbulence.hybrid]` with `[two_fluid]` is accepted but was never run or checked (D494 refuses it in stage LM0). Nothing is built.

## 2.1.0 (2026-12-11) – hydrogen flames, solid fuel furnaces, two-fluid turbulence, enthalpy and cavitation

**In one paragraph.** Foehncraft 2.1.0 follows 2.0.0 of 8 December and adds
capability without breaking case files or output formats. Hydrogen comes
first in reacting flows (stages H0 to H7): hydrogen and ammonia mechanisms
with the thermal diffusion of hydrogen, cellular lean flames, balanced
splitting of transport and chemistry, flamelet tables and a flamelet
solver, turbulent jet flames with the partially stirred reactor, NO by its
own transport equation, lean premixed flames with stretch, a swirl burner in
axisymmetric wedges with swirl, supersonic combustion and a flashback
indicator at walls. The all-speed compressible form now runs species,
chemistry and RANS turbulence, starts strong jets from still air and starts
a fine mesh from a coarser run. Solid fuels start (step 35): a gas surrogate
tool, global mechanisms refitted against GRI-Mech 3.0 (our own CO burnout
fit), a staged furnace that burns and radiates to its walls without solid
regions and with the WSGG of the local composition, generic volume sources,
residence time and exposure scalars, and the kernel of one solid fuel
particle. The two-fluid (Euler–Euler) model gains a bounded numerics base,
blending of the continuous phase, the turbulence of the phases, the full
enthalpy of every phase and cavitation with a Rayleigh–Plesset rate (step
36).

### Highlights

- **Hydrogen flames, stages H0 to H7** (D430 to D438, D469): mechanisms,
  flamelet tables, PaSR jets, NO transport, premixed and swirl burners,
  supersonic combustion, flashback.
- **All-speed form with species, chemistry and turbulence** (AS7, AS8,
  AS8b/c), jet start (AS9a) and fine-mesh start from a coarse run (AS9b).
- **Solid fuels and fluidized bed furnaces** (step 35, BFB-1 to BFB-5):
  fuel surrogate tool, refitted mechanisms, a reacting and radiating staged
  furnace, volume sources, the solid fuel particle kernel.
- **Two-fluid model** (MP5a, MP5b, MP5c, MP5e): bounded transport,
  blending and N × N drag, turbulence of the phases, full enthalpy.
- **Cavitation in the two-fluid model** (step 36, CV0, CV1).
- **Fixed**: virtual mass in turbulent pipes, mass-flow inlets with a
  variable density, species accounts, the Gauss pressure gradient on thin
  wall cells of poor polyhedral meshes (D478).

### Upgrading from 2.0

- Case files and output formats of 2.0 read unchanged; every new model is
  opt-in by its own key.
- Species mixtures (reacting flows, sprays, fog) give slightly different
  results: the face density takes the molar mass of the composition the
  species convect (AS8c). Their tests and catalogue cases keep their bands.
- Mass-flow inlets with the low-Mach variable density now hold their mass
  flow; such cases change.
- The Gauss pressure gradient of the cell-quality remediation changes only in
  wall cells whose wall feedback is 0.8 or more (thin, folded or merged
  polyhedra); hexahedra, prisms and tetrahedra are unchanged.
- MCP runs ask first only above 20 million cells, 32 GB of memory or 20 GB
  of output.

### Known limits

- Solid fuels: the bed model (BFB-6) and reacting fuel parcels (BFB-7) are
  not built yet; the furnace takes the bed as an inlet stream of the fuel's
  surrogate gas.
- Cavitation: water only, at most 90 % vapour per cell; sheet cavities and
  Hord's cryogenic ogive follow in CV2.
- The AMD backend (`backend.hip`) is still unverified on AMD hardware.
- Kraxn on Windows gets the KRX008 fix with MurmelCraft 0.11.0 (Kraxn
  0.2.1), which this release attaches.

### All changes

#### All-speed compressible flow

- **Species mixtures and reacting flows in the all-speed compressible form, with hydrogen first (step 33, stage AS7).** `[species]` with `properties = "mixture"` and `[chemistry]` now run with `[energy] density = "compressible"` (CMP001 before). The gas constant R/M, c_p(T), γ, the sensible enthalpy h_s(T, Y) and the entropy of every cell and boundary face follow its mass fractions (NASA-7 polynomials of the GRI-Mech 3.0 data), so the speed of sound, the Mach number, the Courant numbers, the shock sensor and flux, the total-pressure inlets and the outlets take the gas of the composition: hydrogen at 300 K has γ = 1.41 and 1 320 m/s. The total energy of a mixture stores h_s(T, Y) with the composition of each time level, and the heat of reaction enters through the chemistry sub-step, whose reactor now runs at the absolute pressure of each cell. At shock faces the hybrid flux carries the mass fractions with an implicit part k ρ̄ (Y_P − Y_N), which keeps them within [0, 1]. Refused with CMP001 and the key: `[species] properties = "fluid"`, `[energy] mixture_enthalpy = false`, `[chemistry]` on a GPU backend, sprays and fog; turbulence stays refused until stage AS8. `[analytic] type = "shock-tube"` takes another gas on the right (`right_gas_constant`, `right_heat_capacity_ratio`, the exact Riemann problem of two gases), `type = "sound-pulse"` a `density`. New cases: `hydrogen_shock_tube.toml` (check V16: hydrogen at 10 bar drives a shock into air; mean errors 0.26 % in pressure, 0.28 % in velocity, 0.62 % in temperature against the exact solution with c_p(T), the shock within 0.07 cells, mass fractions in [−3·10⁻¹³, 1]), `hydrogen_closed_vessel.toml` (check V12: lean hydrogen and air burn to the exact equilibrium, 2 532.947 K and 2.316 bar, to 10⁻⁴ K and 4·10⁻⁸), `sound_pulse_hydrogen_air.toml` (a pulse at the 408.8 m/s of stoichiometric hydrogen and air) and `hydrogen_bubble_shock.toml` (a shock of Mach 1.22 rolls up a cylinder of hydrogen, the gallery case). New tools: `tools/plot/two_gas_tube_exact.py`, `tools/plot/closed_vessel_exact.py`, `tools/plot/hydrogen_bubble.py`. The species rows of the all-speed form now store ρY conservatively (the form of the low-Mach stages lost 6·10⁻⁵ of the hydrogen of the tube where the shock met the contact; now 4·10⁻¹⁰). Fixed on the way: a closed domain of the all-speed form starts at its `[initial] pressure` (it started at the reference pressure), and the continuity of a vessel at rest is no longer scaled with zero (the run failed with "net mass flow"). [Gallery 403a](docs/gallery/energy.md#all-speed-species), [recipe 403a](docs/recipes/energy.md#all-speed-species), [step page](docs/requirements/step33-all-speed-compressible.md) section 9.12.
- **RANS turbulence in the all-speed compressible form (step 33, stage AS8).** `[turbulence] model = "k-omega-sst"`, `"k-epsilon"` and `"k-epsilon-zeta-f"` now run with `[energy] density = "compressible"` (CMP001 before). The all-speed form solves the static pressure, which the equation of state, the boundaries and the shock flux need, and leaves the term ⅔ρk of the Boussinesq relation out of momentum and energy (the low-Mach forms keep their modified pressure p + ⅔ρk; `Turbulence::modified_pressure_factor`); the viscous work of the total energy takes μ + μ_t, so the friction heats the turbulent layer. New cases: `tmr_plate_sst_compressible.toml` (the TMR flat plate in air at Mach 0.2: C_f within 0.4 % of the incompressible plate; at Mach 0.8 in the tests the adiabatic wall takes the recovery factor 0.876 against Pr^⅓ = 0.896 and C_f/C_f,inc = 0.9419 against 0.9418 of van Driest II) and `sajben_diffuser.toml` (check V4, the transonic diffuser of Bogar, Sajben & Kroutil with k-ω SST: normal shocks at x/h* = 1.68 and 2.43 with Mach 1.22 and 1.37 ahead for exit pressures of 0.82 and 0.72 p₀, the strong one separating the upper boundary layer from x/h* 2.17 to 6.59; not compared with the measurements yet). New tools: `examples/meshes/sajben.py` (the diffuser mesh from the 81 upper-wall points of the NASA NPARC archive, lines normal to the curved wall and cells along it shortened by its curvature: the first meshes with vertical lines diverged in their first iteration) and `tools/plot/sajben_diffuser.py` (the shock on the middle line against the normal-shock relations, Mach and eddy-viscosity pictures). Wall functions with the compressible log law and compressibility corrections of the k equation are later stages. [Gallery 403b](docs/gallery/energy.md#all-speed-turbulence), [recipe 403b](docs/recipes/energy.md#all-speed-turbulence), [step page](docs/requirements/step33-all-speed-compressible.md) section 9.13.
- **No hot rim where hydrogen and air mix in the all-speed form (step 33, stage AS8b).** The energy equation of a species mixture convected the enthalpy of the upwind composition while the species convected their second-order face values, so it booked a different enthalpy than the species carried; hydrogen carries 14 times the enthalpy of air at 560 K, and the first version of stage AS7 made a hydrogen–air mixing layer up to about 50 K too hot. The energy of the all-speed form now convects h_s(T_U, Y_f) with the face values of the species' own convection (their scheme and limiter). A hydrogen–air contact moved at 100 m/s keeps 560.5 K for 560 K (608 K before), the contact of the two-gas tube is 1.4 K above the shocked air (52 K), and the mixing layer of the hydrogen cylinder is at most 0.7 K above the pure gases (32 K), at the same number of outer iterations. The low-Mach forms of a mixture are unchanged. New test `hydrogen_air_contact_keeps_its_temperatures`; the tube's test and check step judge the rim of the contact, and `python3 -m tools.plot.two_gas_tube_exact <run>` prints it. [Gallery 403a](docs/gallery/energy.md#all-speed-species), [step page](docs/requirements/step33-all-speed-compressible.md) section 9.14.
- **Contacts of two gases stay clean, in the all-speed and the low-Mach forms (step 33, stage AS8c).** The density of a face now takes the molar mass of the composition the species convect through it (their face values), not a density interpolated between the light and the heavy gas: a hydrogen–air contact at 300 K moved at 100 m/s in the all-speed form keeps 99.6 to 100.0 m/s and its pressure within 40 Pa (±15 % and ±1.7 kPa before). The low-Mach forms of a species mixture get the two terms the all-speed form had: the energy convects the enthalpy of the species' face composition (stage AS8b), and the species rows store ρY conservatively in a time step (stage AS7). In the low-Mach form a contact of hydrogen at 300 K and air at 560 K carried at 10 m/s keeps both temperatures exactly (587 K before), and with both gases at 300 K the air behind the contact stays within 0.2 % of 10 m/s (it jumped between 3 and 19 m/s from step to step). These change the results of every species mixture a little (reacting flows, sprays, fog); their tests and catalogue cases keep their bands. A transient species mixture of variable density is judged by the mass account of the ledger (the boundary flows alone do not close while the mass in the domain changes). New case `hydrogen_air_contact.toml` with `tools/plot/hydrogen_air_contact.py`, new tests `hydrogen_air_contact_at_one_temperature_keeps_its_speed` and `low_mach_hydrogen_air_contact_stays_sharp`. [Gallery 403g](docs/gallery/energy.md#low-mach-contact), [recipe 403g](docs/recipes/energy.md#low-mach-contact), [step page](docs/requirements/step33-all-speed-compressible.md) section 9.16.
- **A strong jet starts from still air in a steady all-speed run (step 33, stage AS9a, D450 to D452).** A steady run of the all-speed form with the coupled algorithm now marches every cell at its own Courant number: a pseudo-time step per cell from the convective and acoustic rates of its faces, with the reference speed of low-Mach preconditioning (at least 0.3 times the largest flow speed of the run, or the speed of the pressure jump across the face), `[solver.pseudo_time] courant` 200 where the flow is slow and `courant_acoustic` 20 where the sound sets the step, ramped from `courant_start` 2 as the residuals fall. Momentum, continuity, energy (the total enthalpy is stored in pseudo time, so an accelerated gas cools at once; with h alone the jet reached three times its total temperature) and turbulence (the convective share) take the step; `courant = 0` gives the global step back. SIMPLEC and SIMPLE keep their relaxation, which is a step per cell of its own. Every steady all-speed run cuts a fall of the absolute pressure or the temperature of a cell beyond `[solver.limits] positivity_rate` (0.2) per outer iteration, clips to `pressure_min`, `temperature_min` and `temperature_max`, halves that cell's step and reports it (CMP013, `flow.json` `density.compressible.local_step`); a run that still limits at its end is not converged. `[initial] velocity` and `pressure` take expressions of x, y and z; steady runs write `fields_every` and `fields_at`; CMP003 checks the temperature too, names the lowest cell, counts the cells and leaves the last valid fields and the divergence report. New case `underexpanded_jet_start.toml` (a plane nozzle at 13.9 times the ambient pressure and 1709.7 K, k-ω SST, 31 284 cells; it stopped with a negative pressure in its second outer iteration before) with its mesh script `examples/meshes/jet_plume.py` and pictures `tools/plot/jet_start.py`. The gas film now takes 36 coupled iterations (27 before) and the plate at Mach 0.8 848 (906). [Gallery 403d](docs/gallery/energy.md#all-speed-jet-start), [recipe 403d](docs/recipes/energy.md#all-speed-jet-start), [step page](docs/requirements/step33-all-speed-compressible.md) section 9.15.
- **A steady case starts on a fine mesh from a run on a coarser one; a jet start on fine meshes (step 33, stage AS9b, D453 to D456).** `[initial.from]` names the mesh, the `fields.vtkhdf` and the overlaps (`kofl motion transfer OLD NEW OUT`, KoflCraft) of a run on another mesh of the same domain, and the fields are handed over by the conservative transfer of the engine hand-over: the density with its limited second-order reconstruction, velocity, k and ω per unit mass, the temperature from ρT and the absolute pressure as the volume mean, so mass and momentum are kept and every new cell of an ideal gas keeps its equation of state; `closure` (0.05) bounds the share of a cell the other mesh leaves uncovered (curved walls cut with other chords); transient cases, restarts, ranks, moving meshes and the potential-flow start are refused (RUN027), the start is logged (RUN028) and listed with the start values of `flow.json`. The gas film on 200 × 32 cells started from its 100 × 16 run converges in 57 outer iterations instead of 98. With `[solver.pseudo_time] courant_acoustic_start` (for example 5) the acoustic Courant number of the step per cell grows to `courant_acoustic` (20) over `courant_acoustic_ramp` (500) outer iterations; it is off by default, since a ramp as the default cost the supersonic nozzle 322 outer iterations instead of 178. The check jet runs 3000 outer iterations (its net mass flow swung by 10⁻⁶ at 2000). On finer meshes the shock sensor of the hybrid flux can miss the crossings of oblique shocks on an axis (pitfall; `blending_threshold = 0.001` holds the plume). ω no longer runs away in still air: the pseudo step of the turbulence equations is bounded by 0.3 times the largest flow speed across the cell's longest side, and in steady all-speed runs the positive cross diffusion of k-ω SST is linearised by its tangent (Patankar), the same converged result. [Gallery 403h](docs/gallery/energy.md#start-from-coarse), [recipe 403h](docs/recipes/energy.md#start-from-coarse), [step page](docs/requirements/step33-all-speed-compressible.md) section 9.17.

#### Hydrogen and reacting flows

- **Hydrogen chemistry base: hydrogen and ammonia mechanisms, mixture-averaged diffusion with the thermal diffusion of hydrogen (reacting flows, stage H0; D430–D432).** Two built-in mechanisms adapted from the detailed NH₃ model of Lund University (Padhi & Konnov, Zenodo, CC BY 4.0; excited species and He left out, no number changed): `konnov-h2` (11 species, 39 reactions) and `konnov-nh3` (35 species, 346 reactions). Pressure-dependent rates in the PLOG form (`type: pressure-dependent-Arrhenius`) are read and integrated with their derivatives in the analytic Jacobian (13 reactions of the ammonia set). The species of a reacting flow take the thermo and transport data of their mechanism (GRI-Mech cases unchanged). `[species] diffusion = "mixture-averaged"`: each species its own ρ D_km from the Chapman–Enskog binary coefficients, with the ∇ln W̄ term and a correction velocity as an explicit source of the last iterate and their enthalpy in the h-form of the energy equation; `soret = true` adds the thermal diffusion of H and H₂. The flame speed of `[chemistry.flame_speed]` is now the consumption speed with the fuel left in the burnt gas taken off, S_c = −ṁ_F/(ρ_u (Y_F,u − Y_F,b) A): hydrogen near stoichiometry leaves about 9 % of its fuel unburnt, which had read as a 10 % slow flame; the methane flames are unchanged. A stoichiometric hydrogen–air flame (`flame_hydrogen_air_konnov.toml`, 3 minutes) burns at 2.093 m/s against the measured 2.11 ± 0.11 m/s (2.098 m/s with half the time step); a lean flame at φ = 0.5 settles at 0.452 m/s with 5 µs steps (0.475 m/s extrapolated to a zero step: the chemistry is split from the transport to first order in the step), and reactors of hydrogen–air and of a 60/40 ammonia–hydrogen blend at 10 atm that end at their Gibbs equilibrium. New tests: PLOG interpolation and derivatives, the mechanisms' Jacobians at 1 and 20 atm, detailed balance at the equilibrium, the adiabatic flame temperature of hydrogen and air, the mixture-averaged coefficients against Fick's law and the binary values. New tools: `tools/data/konnov_mechanisms.py`, `tools/plot/hydrogen_flames.py`, `python3 tools/check/hydrogen_h0.py`. The plan of the hydrogen-first reacting flows (H0 to H9, D430 to D437) is in `docs/requirements/hydrogen-first-reacting-flows.md`. [Gallery hydrogen-flames-h0](docs/gallery/species.md#hydrogen-flames-h0), [recipe hydrogen-flames-h0](docs/recipes/species.md#hydrogen-flames-h0).
- **A lean hydrogen flame breaks into cells (reacting flows, stage H1; D430).** No new model: `flame_hydrogen_cellular_konnov.toml` runs a lean hydrogen–air front at φ = 0.4 in a 16 × 12 mm channel on 0.1 mm cells with 0.5 m/s inflow and periodic sides, seeded with three small sine waves, with `konnov-h2` in every cell, mixture-averaged diffusion with the thermal diffusion of H and H₂ and balanced splitting (two reactor passes) with 20 µs steps, 40 ms. The thermodiffusive instability grows cells within 2 ms: over 12 to 40 ms the front consumes fuel at 0.556 m/s, 2.72 times its planar flame (between 2.3 and 3.1 times as cells split and merge), it is 1.5 to 2.2 times as long as the channel is wide, and the burnt gas behind the bulges reaches 1580 K against the adiabatic 1427 K. Its planar reference with the same cells, step and solver settings, `flame_hydrogen_air_phi04_konnov.toml`, burns at 0.2043 m/s and ends at its adiabatic temperature. Both cases take the strictly bounded vertex limiter, `[solver.scalar] limiter_epsilon = 0`: with the default ε of 1 % of a field's range the water tail in the cold gas ahead of the cellular front dipped to −1.4·10⁻⁵ by 40 ms; strictly bounded it stays at zero at the same cost and burning speed. New tools: `tools/plot/hydrogen_cellular.py`, `python3 tools/check/hydrogen_h1.py` (`--full` for the whole run and the pictures). [Gallery hydrogen-cellular-flame-h1](docs/gallery/species.md#hydrogen-cellular-flame-h1), [recipe hydrogen-cellular-flame-h1](docs/recipes/species.md#hydrogen-cellular-flame-h1).
- **Balanced splitting of transport and chemistry (reacting flows, D438).** `[chemistry] splitting = "balanced"` gives the stiff reactor of each cell of a laminar flame the transport rate as a constant forcing, c = (z^n − z^{n−1})/Δt − S, and the flow takes the reactor's change less that transport (the idea of balanced splitting, Speth, Green, MacNamara & Strang 2013): a steady flame balances transport and reaction exactly, whatever the time step. With one pass, the transport of the step before, a front that moves across the mesh is off by the change of its transport within a step: a planar flame front moving at 0.15 m/s burns 3.7 % slow receding and 4.2 % fast advancing with 40 µs steps. So the reactors run a second time in each step, from the same start, with the transport of this step as the first outer iteration found it: `[chemistry] passes` (1 to 3, default 2 with balanced, about 20 % more run time; maintainer decision 2026-12-09, "Two passes as the default"), and the moving front is off by 0.6 % receding and 0.7 % advancing (0.04 % with a quarter of the step). The forced reactor starts from the mass fractions as the flow holds them, unclipped, so that the reactions repay a species the transport overdrew (a clipped start left atomic hydrogen below zero ahead of receding fronts), and a forced reactor that fails or ends with a mass fraction below −1e-6 takes the reactor alone from clipped values in that pass and is counted (CHM002, now without the first ten steps of a run or restart). The planar lean hydrogen–air flame at φ = 0.4 (0.1 mm cells) burns at 0.2043 m/s with 40, 20 and 10 µs steps, where the default Lie splitting (the reactor alone, first order in the step; old cases unchanged) gives 0.169, 0.187 and 0.196 m/s. The lean flame at φ = 0.5 of stage H0 burns at 0.4733, 0.4734 and 0.4734 m/s with 20, 10 and 5 µs (Lie: 0.429, 0.452, 0.464 m/s with 10, 5, 2.5 µs; that case keeps Lie, as built). The H1 cases run with balanced splitting and 20 µs steps: with 40 µs about 15 cells of every step of the cellular flame overdrew a radical late in the run and took the reactor alone (8·10⁻⁴ of the cell steps, CHM002), with 20 µs none (maintainer decision 2026-12-09, "20 µs steps for the cellular case"). CPU threads and laminar flames only (CHM003 with a GPU backend, a turbulence–chemistry interaction or the all-speed solver); the first pass of the first step of a new run runs the reactor alone and the first step after a restart takes the transport that balances the reactions of the restart state, c = −R(z^n) (the planar flame continued from a restart stays within 0.1 % of the run without one). New tests: the forced reactor against its exact solution (also from a start below zero), the forcing records through repeated steps, the range check, the refusals, a restarted flame, fronts that recede and advance. New tools: `python3 tools/check/chemistry_splitting.py` (`--full`: the step study), `tools/plot/chemistry_splitting.py`. [Gallery balanced-splitting](docs/gallery/species.md#balanced-splitting), [recipe balanced-splitting](docs/recipes/species.md#balanced-splitting).
- **Periodic sides for flows with a variable density, species and chemistry (reacting flows, stage H1).** A periodic pair without a driving, such as the sides of a channel beside an inlet and an outlet, now runs with `density = "variable"`, a mixture and chemistry. The sides of the cellular hydrogen flame are such a pair: the channel is one period of an endless row of cells, and no wall or mirror plane holds the front (between slip walls the longest wave they allow, twice the width, tilted the front across the channel after 20 ms). The host loops that add to both cells of a face count a periodic face once (the explicit part of the mixture-averaged species flux, the enthalpy-form correction and the viscous heating, the face means of the chemistry, the pressure dilatation of the kinetic energy account), and the MLP limiter takes at a vertex on the pair the cells of the twin vertex too. A driven pair, the heat-flux mode of a pair and the all-speed form stay refused with the variable density (ENE006). `python3 tools/check/periodic_sides.py` shifts the start fields of the flame by a quarter of the period, so that the pair lies in the flank of a wave: the fields shifted back equal the unshifted run to 3.5·10⁻⁷ K after 20 steps.
- **Hydrogen flamelet tables and their use in a flow (reacting flows, stage H2; D360, D364, D365, D433).** Three new pieces. (1) A one-dimensional flamelet solver, `foehn chemistry flamelet` (`[flamelet]`): freely propagating premixed flames, premixed counterflow flames at a given strain rate and counterflow diffusion flames, with mixture-averaged diffusion and Soret or unity Lewis number, damped Newton on a block-tridiagonal Jacobian with a pseudo-time fallback and grid refinement on slope and curvature; the stoichiometric hydrogen–air flame burns at 2.098 m/s (measured 2.11 ± 0.11). (2) A table generator, `foehn chemistry table` (`[table]`): premixed tables (flamelet-generated manifolds over the mixture fraction from a list of equivalence ratios, progress variable C = Y_H2O on a clustered axis), diffusion tables (strain continuation with similarity scaling up to extinction, found by bisection), an optional stretch axis (Karlovitz numbers a δ_L/S_L of premixed counterflow flamelets), beta-PDF integrals over the segregations of Z and of the progress, dense `table.json` + `table.bin` files. Each premixed table checks itself: a flame of C alone with the table burns at the speed of its detailed flamelet, within 0.09 % from φ 0.4 to 3. (3) `[chemistry] interaction = "table"` with `table`, `mixture_fraction`, `progress`: the flow transports Z and C (rows that store ρφ), reads the source and diffusivity ρD_C of C, the temperature (held rows of the energy equation), the species (a stiff relaxation) and the density from the table, laminar or with a turbulence model (segregations from the algebraic balance of the variances); the progress variable is held at the burnt bound of its Z, and the start fields are put on the table. The planar lean flame at φ 0.4 with the premixed table burns at 0.2035 m/s against 0.2046 m/s of its flamelet (−0.6 %) in 5 s instead of minutes; the held table temperatures add 4·10⁻⁴ of its heat release over the run. The turbulent DLR H3 hydrogen–nitrogen jet flame runs steady RANS with a unity-Lewis diffusion table, 3000 iterations in 5 minutes: the axis peaks at 1894 K at x/D 46 and the flame closes at x/D 48; the enthalpy that leaves it (48.0 W) is the heat its fuel releases (47.4 W, 98.7 % of its lower heating value) and what the held temperatures add (0.45 W, 0.9 %). Mixture-averaged diffusion flamelets of this fuel burn 420 K hotter and extinguish at a 1.7 times higher strain rate than unity-Lewis ones; read in a turbulent flow that mixes Z with unity Lewis number they carried 60 % more heat out of the flame than its fuel releases, so the jet's table has unity Lewis number. Not yet: unsteady igniting flamelets, an enthalpy-deficit axis (heat loss), the cross-diffusion of the H radical, the Karlovitz number of the cells (the stretch axis is read at Ka = 0 until H5), tables on the GPU and on ranks. New tools: `tools/plot/hydrogen_tables.py`, `python3 tools/check/hydrogen_tables.py` (`--full` with the stretched table). [Gallery hydrogen-flamelet-tables-h2](docs/gallery/species.md#hydrogen-flamelet-tables-h2), [recipe hydrogen-flamelet-tables-h2](docs/recipes/species.md#hydrogen-flamelet-tables-h2).
- **Turbulent hydrogen jet flames with finite-rate chemistry (reacting flows, stage H3; D361, D434).** `[chemistry] interaction = "pasr"`: the partially stirred reactor, each cell reacting in the fraction κ = τ_c/(τ_c + τ_mix) of its mass over the residence time τ* = min(τ_c, τ_mix) (`[chemistry.pasr] residence = "shorter"`, default) or τ_mix (`"mixing"`, Li, Cuoci & Parente 2018), τ_mix = C_mix k/ε (`c_mix`, default 0.5), τ_c the slowest active species, Y/|dY/dt| (Ferrarotti et al. 2018; `species` names them). `[chemistry.edc] constants = "local"`: the constants of the eddy dissipation concept from the local Damköhler and turbulent Reynolds numbers of each cell (C_τ = min(c₁/√(Da (Re_t + 1)), 2.1377), C_γ = c₂ √(Da (Re_t + 1)) within [0.4082, 5]; the closed form of the Sandia Fuego theory manual of Parente et al. 2016). New fields `chemical_time`, `reacting_fraction`, `mixing_time`, `residence_time`. **Two fixes of the energy of steady reacting mixtures (they move the methane jet flame `jet_flame_edc_jl4.toml` too):** a steady run with finite-rate chemistry now solves its species before the energy, so that the reaction heat and the species of one iteration belong together; and the h-form correction of the mixture energy (D150) now carries the enthalpy of the turbulent diffusion of the species (it read the molecular diffusivities only): a cold hydrogen–nitrogen jet into hot air without reactions (`jet_hydrogen_hot_air_mixing.toml`) keeps every mixed cell on the mixing line of its inflows within 9 K (1.4 K on average; 40 K off before), and the EDC jet flame no longer burns above the equilibrium temperature of its fuel (2111 K before, 2026 K the bound). Numbers, DLR H3 jet flame (Re 10 000, one mesh, one turbulence model, four closures): axis peaks 1894 K (flamelet table), 1957 K (EDC), 1962 K (EDC with local constants, chemistry relaxation 0.1) and 1935 K (PaSR with C_mix 0.1), the finite-rate runs releasing 100.1 to 100.3 % of the fuel's lower heating value and closing their hydrogen atoms to 0.4 % or better; with the default C_mix 0.5 the PaSR rate where the chemistry is fast is the mixing rate 2 ε/k (Y* − Y), half the eddy dissipation model's, and the jet flame goes out (the case sets 0.1). Cabra lifted flame in a vitiated coflow (PaSR, C_mix 0.5): the flame base stands at 5.7 jet diameters from iteration 500 on against the measured about 10. Not yet: measured DLR H3 profiles (terms not stated), transported PDF or CMC, unsteady flamelets. New tools: `tools/plot/hydrogen_jets.py`, `python3 tools/check/hydrogen_jets.py`. [Gallery hydrogen-turbulent-jets-h3](docs/gallery/species.md#hydrogen-turbulent-jets-h3), [recipe hydrogen-turbulent-jets-h3](docs/recipes/species.md#hydrogen-turbulent-jets-h3).
- **NO of hydrogen flames by its own transport equation (reacting flows, stage H4; D435).** A flamelet table built with `[table] transported_species = ["NO"]` holds the production and the destruction of NO of every flamelet point (the reactions of the mechanism that make and use NO at that state, Favre-integrated over the PDFs like the source of C); a flow carries NO with `[chemistry] transported = { NO = "nitric_oxide" }`: the production as it is and the destruction scaled by the ratio of the carried to the table's NO (Ihme & Pitsch 2008), implicit, with the diffusivity of Z and rows that store ρY (the variable density now takes these scalars as it takes Z and C). The hydrogen–ammonia mechanism `konnov-nh3` brings the thermal, N₂O and NNH routes; its diffusion table of the DLR H3 fuel has the flamelets of konnov-h2 (1898.2 K at 10 1/s). The DLR H3 jet flame keeps its flame (axis peak 1894 K at x/D 46) and gets an emission index of 0.66 g NO per kg H₂; the carried NO rises to 33 ppm at the tip of the flame against 26 ppm read from the table and lies below the table's near the nozzle and downstream. Not yet: fuel NO of ammonia (needs a non-adiabatic table), the routes told apart, NO after a converged flow (D118), a comparison with measured NO (the terms of the DLR data are not stated). New tools: `tools/plot/hydrogen_nox.py`, `python3 tools/check/hydrogen_nox.py`. [Gallery hydrogen-nitric-oxide-h4](docs/gallery/species.md#hydrogen-nitric-oxide-h4), [recipe hydrogen-nitric-oxide-h4](docs/recipes/species.md#hydrogen-nitric-oxide-h4).
- **Turbulent lean premixed hydrogen with a stretched flamelet table (reacting flows, stage H5 part 1; D433).** `[chemistry] karlovitz = "turbulent"` reads a premixed table with a stretch axis at the Karlovitz number of the turbulence of each cell, Ka = Γ_K (ε/k) δ_L/S_L with the efficiency function of the intermittent turbulent net flame stretch model (Meneveau & Poinsot 1991), or a number reads the whole flow at one stretch. `progress_source = "flame-speed"` gives the progress variable the source of the turbulent flame speed closure of Zimont, ρ_u S_T |∇c̃| (C_b − C_u) with S_T = A u'^¾ S_L^½ α_u^−¼ l_t^¼ (`[chemistry.turbulent_flame_speed] a`, default 0.52), and `laminar_speed = "leading-point"` takes as S_L the largest consumption speed of the stretched flamelets at the cell's mixture (Lipatnikov & Chomiak 2005): the thermodiffusive correction of lean hydrogen. The heat of the closure is the flamelets' formation enthalpy per unit of C. New fields `karlovitz`, `turbulent_flame_speed`, `heat_release_rate`. A plane turbulent slot flame at φ = 0.5 (10 m/s, 10 % turbulence) closes 38 mm downstream with the leading-point speed and burns at a global 1.30 m/s, 5.7 % below the closure's S_T along its mean front, 1.28 times as fast as with the unstretched speed (the closure's √(S_L,max/S_L) = 1.231); reaction heat within 0.5 % of the hydrogen's heating value. Not yet: the swirl burner with measured fields, a heat-loss axis, the cross-diffusion of H. New tools: `tools/plot/hydrogen_premixed.py`, `python3 tools/check/hydrogen_premixed.py`. [Gallery hydrogen-lean-premixed-h5](docs/gallery/species.md#hydrogen-lean-premixed-h5), [recipe hydrogen-lean-premixed-h5](docs/recipes/species.md#hydrogen-lean-premixed-h5).
- **Swirl in axisymmetric wedges and the TU Delft swirl burner on hydrogen (reacting flows, stage H5 part 2; D469).** The wedge planes now carry swirl: with a velocity along e_θ (an inlet, a moving wall, a turning frame or the start field) they take the image of the cell turned by the wedge angle, u_g = M_n(M_P u_P), for the gradients and the viscous stress, and the cells get the centrifugal and Coriolis terms ρ w/r (w e_r − u_r e_θ) (Coriolis implicit where the flow moves outwards); the planes carry no mass, and the continuity residual counts the swirl through them. A wedge without swirl gives the same numbers as before, bit for bit (pipe_wedge, the H4 NO jet). New key `[mesh] wedge = <degrees>` revolves a 2D file mesh of the (x, r) half plane about the x axis (planes `zmin`, `zmax`); new analytic type `swirling-outflow` (w = A/r + B r³) and an `axis` for `taylor-couette`. Verification: `rotating_pipe_wedge` (5°, orders 2.54, 2.51), `taylor_couette_wedge` (1°, 2.52, 2.38), `swirling_outflow_wedge` (1°, 1.92, 1.99; a 5° wedge leaves an error of order θ² of 1e-3 of the swirl). The curvature correction and the QCR of SST stop with an error in a wedge with swirl (their tensor gradients are not turned at the planes yet). The burner: the 4TU.ResearchData set of the TU Delft partially premixed swirl burner (Link, de Domenico, Gangoli Rao, Eitelberg; CC BY 4.0) on pure hydrogen, PIV case Sw11_AAI20_P12_H2_100 (φ 0.62, 11.1 kW, swirl number 1.1, 20 % axial air): mesh generator `examples/meshes/tud_swirl_burner.py` (13 236 cells), the derived PIV, OH-PLIF and NO data `tools/data/tud_swirl_burner.py`, the table `table_hydrogen_swirl_burner_konnov.toml` (konnov-nh3, φ 0.4 to 1, Ka 1 and 3, NO; about 65 minutes), the case `swirl_burner_hydrogen_tud.toml` (5° wedge, k-ω SST, flame speed closure with the leading-point speed; about 27 minutes on four threads), `tools/plot/swirl_burner_hydrogen.py` and `python3 tools/check/hydrogen_swirl_burner.py`. Judged: the net heat of the first-law ledger (reaction plus held cells) 152.8 W of the 154.7 W of the hydrogen (−1.2 %, band 5 %), the hydrogen atoms through the exit −0.7 % (band 2 %), the exit mixing-cup temperature 1873 K against the φ 0.62 flamelet's 1874 K (band 1 %); these were chosen after the first run, whose booked reaction heat of 191.5 W includes the water excess of the stretched flamelets that the held cells give back (−38.7 W, 20 %). Shown: the flame anchors at the lip of the tube like the measured OH-PLIF but opens wider; the axial velocity misses the PIV (RMS 7.76 m/s, 63 % of the bulk velocity; the 30 % band drafted before the run is missed, the comparison is shown, not judged, the owner's choice): steady SST mixes the axial air jet away in the swirling tube and opens an inner recirculation zone 26 mm after the dump that the measurement does not have (the set's cold tube PIV keeps 15.2 to 16.5 m/s on the axis); NO 8.9 ppm dry at 15 % O₂ against the measured 6.28 (adiabatic table, shown). [Gallery hydrogen-swirl-burner-h5](docs/gallery/species.md#hydrogen-swirl-burner-h5), [recipe hydrogen-swirl-burner-h5](docs/recipes/species.md#hydrogen-swirl-burner-h5).
- **Supersonic hydrogen reacting flow (reacting flows, stage H6; D437).** No new model: the all-speed solver (step 33) with the coupled algorithm and the hybrid flux, k-ω SST, konnov-h2 on the compressible density of the mixture and the partially stirred reactor of stage H3 in every cell run the combustor of Burrows & Kurkov (1973): hydrogen at Mach 1 from a slot under a lip into vitiated air at Mach 2.44 and 1270 K, from the geometry, the inflow states and the measured exit profiles of the NASA NPARC Alliance Validation Archive (a work of the United States government). New: the mesh generator `examples/meshes/burrows_kurkov.py` (13 992 cells, `--scale` for finer ones), the measured profiles `tools/data/burrows_kurkov.py`, the case `supersonic_hydrogen_burrows_kurkov.toml`, `tools/plot/supersonic_hydrogen.py` and `python3 tools/check/supersonic_hydrogen.py`. The fuel enters through a total-pressure inlet at its plenum state: a velocity inlet at Mach 1 is no boundary condition (with its pressure from the cells the choked slot pumped itself up to 146 bar; with the pressure given, CMP011). Numbers (3000 iterations, C_mix 0.1): ignition (first cell above 1944 K, the archive's criterion) at 7.5 cm against the measured 18 cm; at the exit the peak total temperature 2684 K at 1.8 cm against 2984 K at 1.9 cm (10 % low), the H2O peak 0.47 against 0.53, the profiles below 1.5 cm on the measurements; hydrogen atoms to 0.1 %, first law to 5e-4; with C_mix 0.5 no cell reaches 1944 K and the exit peak is 18 % low. The peak band is 15 % (the run is 10 % low; the first draft of 10 % was set before any run). The case starts with hydrogen along the whole lower wall: hot air left under the hydrogen layer burnt at once and its water stayed in the wall's slow boundary layer. A finer mesh (28 926 cells) gives the same (ignition 7.8 cm, exit peak 2697 K, −9.6 %): the shortfall is the model's. Not yet: the supersonic lifted flame of Cheng et al. (1994) and a hydrogen explosion in a closed vessel. [Gallery hydrogen-supersonic-h6](docs/gallery/species.md#hydrogen-supersonic-h6), [recipe hydrogen-supersonic-h6](docs/recipes/species.md#hydrogen-supersonic-h6).
- **Boundary layer flashback of lean hydrogen (reacting flows, stage H7; D436).** The derived field `flashback` (`[output] derived = ["flashback"]`) writes on every wall the velocity gradient of the flow at the wall, g_w = |τ_w|/μ (`wall_velocity_gradient`, 1/s; u_τ²/ν of the viscous sublayer under a wall function), and its margin g_w/g_c to the critical gradient of the criterion of Lewis & von Elbe (`flashback_margin`): g_c = S_L²/(Pe_p α) with Pe_p = 10 (the tube burner correlation Pe_flow = Pe_flame²/80 of Kalantari & McDonell 2017), given in `[output.flashback]` as `critical_gradient` or as `laminar_speed` and `thermal_diffusivity` (optional `penetration_peclet`); a missing or doubly given g_c ends in CASE005, a value not above zero in CASE004. `foehn chemistry flamelet` prints the fresh gas diffusivity and g_c of a freely propagating flame (new output fields `fresh_thermal_diffusivity`, `flashback_gradient`). New cases: `chemistry/flamelet_hydrogen_air_phi05_konnov.toml` (S_L 0.474 m/s, α 31.9 mm²/s, g_c 705 1/s) and `flow/flashback_hydrogen_tube_konnov.toml`, a lean hydrogen–air flame (φ 0.5) in a cold 4 mm tube with chemistry in every cell: the derived gradient is 8 U/D of the parabolic inflow within 0.03 %; at the criterion's critical bulk velocity (0.35 m/s) the flame runs upstream at 0.42 m/s, its edge near the wall burning at 1.5 to 1.8 S_L and above the adiabatic temperature (Lewis number about 0.3); at 1.4 m/s it is carried downstream at 0.85 m/s; at 0.7 m/s its front stands still (within one cell over 5 ms), so the resolved critical velocity is about 0.7 m/s, twice the criterion's (Pe_p ≈ 5 in place of 10), and the criterion with the planar S_L is not conservative for lean hydrogen. Not yet: turbulent flashback (LES), a stretch-aware criterion, measured limits. New tools: `tools/plot/hydrogen_flashback.py`, `python3 tools/check/hydrogen_flashback.py`. [Gallery hydrogen-flashback-h7](docs/gallery/species.md#hydrogen-flashback-h7), [recipe hydrogen-flashback-h7](docs/recipes/species.md#hydrogen-flashback-h7).

#### Solid fuels and fluidized bed furnaces (step 35)

- **Solid fuels and fluidized bed furnaces: requirements (step 35, D457 to D468).** A requirements page for a general solid fuel capability (drying, devolatilisation, char, ash, reduced-order beds, reacting solid parcels, particle radiation), first applied to a staged bubbling fluidized bed furnace with generic geometry. The page maps the new stages onto the steam furnace, radiation, hydrogen, L28 and L31 stages, lists the refused model combinations found in the code today (radiation without solid regions, species with regions, scalars on the variable density, chemistry with parcels, runs on ranks), and sets the acceptance criteria before any code. No code changes.
- **Passive scalars with the variable density (step 35, BFB-1a).** Passive scalars such as the mean age of the gas now run with the low-Mach variable density of one fluid region (before: ENE006). Their molecular diffusion takes ρ_f Γ of each density refresh, and their transient rows store ρφ with the density of each time level, as the species already do. Checked on the heated duct of V7c.1: the mean age at the outlet is 0.8725 s against the exact ∫ dx/u = 0.8726 s of the expanding gas (1 s with a constant density). Still refused with solid regions and with the all-speed form.
- **Scalar sources read the solution fields (step 35, BFB-1b).** The source of a `[scalars.<name>]` table may read the temperature `T` (with `[energy]`) and every scalar by name (species as `Y_<species>`), renewed every outer iteration; before, sources took only x, y, z and t. A furnace exposure scalar, the time a gas parcel spends above 850 °C, is `source = "if(T > 1123.15, 1, 0)"`. Checked on the heated duct: the exposure above 350 K at the outlet equals ρV/ṁ summed over the hot cells (3·10⁻⁴). Energy sources still take x, y, z and t only.
- **Residence time of a staged furnace (step 35, Level 1, BFB-1).** New key `[boundary.<name>.scalar.<scalar>] convective_only = true`: with `value` on an inlet, the scalar enters by convection only and does not diffuse across the faces (the Danckwerts inlet). Without it, the turbulence over a bed carried the mean age back out through the inlet, and the exit age fell 0.2 % short. New example `furnace_staged_freeboard_age.toml`: a generic 6 × 20 m freeboard with gas from the bed at 850 °C, secondary and tertiary air, and a prescribed 10 MW/m heat release. It carries the mean age, the time above 850 °C and the share of staged air. The exit age is 2.3595 s against the exact 2.3596 s, and the air share matches ṁ_air/ṁ to 4·10⁻⁵. Gallery and recipe `furnace-age-bfb1`, plot `tools/plot/furnace_age.py`, check `tools/check/furnace_age.py`.
- **Gas surrogate of a solid fuel (step 35, BFB-2a, D464).** New tool `fuel.surrogate` (`foehn fuel surrogate`, Python `fc.call("fuel.surrogate", …)`, MCP): it writes a solid fuel as an equivalent gas over the species of a mechanism. From the ultimate and proximate analysis and the heating value (`[fuel.measured]`, dry or as received, lower or higher) it splits the volatiles over CH4, CO, CO2, H2 and H2O (or the species named in `[fuel.assumed] volatiles`) so that C, H and O close to round-off and the heating value is recovered exactly (the method of Thunman et al. 2001): the formation enthalpy of the fuel follows from its lower heating value, the char is the fixed carbon as pure carbon, sulphur and chlorine (as HCl) are not carried and are reported, the fuel nitrogen leaves as N2. One assumed molar ratio per species beyond four closes the split; without it the tool names the range in which it can lie, and a heating value outside what the species can carry is refused with that band (FUE001). With `[bed]` it also writes the gas stream at the surface of a bubbling bed at its preset temperature (fluidising gas less the oxygen to the char and to the burnt share of the volatiles, the volatiles, the moisture, the CO and CO2 of the char) as a mass-flow inlet fragment (`--toml`), and the heat the bed must give off. Measured and assumed inputs are kept apart in the input and the report, and every default is marked. Example `examples/cases/fuel/surrogate_generic_rdf.toml` (a generic refuse-derived fuel: elements closed to 2·10⁻¹⁶, 9.79 MW per 0.6 kg/s, 0.39 MW to the bed), gallery and recipe 406d.
- **Global mechanisms for the gas of a solid fuel against GRI-Mech 3.0 (step 35, BFB-2b, D461).** New built-in mechanisms `westbrook-dryer-oxy` and `jones-lindstedt-oxy`, the refits of Andersen et al. (2009) for diluted, CO2- and H2O-rich gas, and `westbrook-dryer-oxy-h2` (the first with the hydrogen step of the second, all steps one-way for the eddy dissipation model). The printed hydrogen pair of the refit is not in the equilibrium of H2 + ½O2 = H2O (k_f/k_r is 152, 29 and 12 times K_c at 1000, 1500 and 2000 K, and a 0D reactor overshot its equilibrium temperature by up to 170 K): by the maintainer's choice the forward step stays as printed and the reverse rate comes from K_c (in the one-way copy an activation energy of 87.9 instead of 97.9 kcal/mol holds K_c within 5 %). New tool `chemistry.compare` (`foehn chemistry compare`) runs mechanisms against a detailed reference over a matrix of 0D reactors (start temperature, O2 of the oxidiser, equivalence ratio, flue gas recirculation) and reports the equilibrium temperatures, the ignition delays and the CO burnout times from the CO peak, with the states outside the bands (CSV and JSON). On the gas surrogate of a generic RDF (216 states, 22 s): the equilibrium temperature stays within 20 K up to 5 % O2 and is up to 92 K high in air (no dissociation); none of the global mechanisms holds the CO burnout time within a factor 1.5 of GRI-Mech 3.0 over the matrix (Jones–Lindstedt 20 to 50 times too fast at φ = 1, Westbrook–Dryer oxy closest there and 4 to 6 times too slow lean), so the gap stays open and reported. New 0D case `reactor_fuel_surrogate_gri30.toml` (the surrogate with air at 850 °C: the end state equals the equilibrium within 4·10⁻⁵ K, elements to 10⁻¹³). Gallery and recipe 406e.
- **Our own fit of the CO burnout to GRI-Mech 3.0 (step 35, BFB-2d, D461).** New built-in mechanism `fuel-gas-gri-refit` for the gas of a solid fuel, all steps one-way for the eddy dissipation model: the methane step of Westbrook & Dryer, a refitted CO oxidation (1.98·10¹⁰ e^(−4.6 kcal/mol/RT) [CO][O2]^0.98, no H2O order) with its CO2 dissociation from K_c, the hydrogen pair of `westbrook-dryer-oxy-h2`, a fitted water-gas shift pair and the steam reforming step of Jones & Lindstedt (reverse steps from K_c within 0.4 % from 1000 to 2500 K). Against GRI-Mech 3.0 the CO burnout time (from the CO peak to 95 %) now holds the factor 1.5 in 55 of the 96 lean and stoichiometric states of the BFB-2b matrix from 1100 K (westbrook-dryer-oxy-h2: 19; median ratio 1.15 against 2.49) and in 25 of 36 hold-out states between the fit points (6), and rich gas ends within 12 K of where GRI-Mech 3.0 stands at 5 s (up to 105 K off without the shift and reforming steps). In the staged furnace of gallery 406g with the eddy dissipation model it burns the same 6.89 MW and leaves 2.0·10⁻⁴ CO at the exit (1.1·10⁻⁴ with `westbrook-dryer-oxy-h2`), with chemistry relaxation 0.05 (0.1 made the heat release swing by ±4.6 %). The band still misses lean gas at 2 to 5 % O2 (1.3 to 3.4 times slow) and some states at 1100 K (3 to 8 times fast): reported, not hidden. New fit script `tools/data/fuel_gas_refit.py` (Nelder–Mead over `foehn chemistry compare` runs), cases `compare_fuel_gas_refit.toml` and `compare_fuel_gas_refit_holdout.toml`, picture mode `refit` of `tools/plot/fuel_gas.py`, check `tools/check/fuel_gas_refit.py`. Gallery and recipe 406u.
- **Mass-flow inlets with the low-Mach variable density (fix, BFB-2c).** A `mass-flow-inlet` now holds its mass flow when the density varies: every density refresh sets the inlet velocity to the mass flux over the density of the inlet's own temperature and composition, as the all-speed form already did. Before, the velocity came from the density of the start state, so a cold inlet into a hot domain took ρ_inlet/ρ_start times its mass flow (air at 200 °C into a furnace started at 850 °C: 2.4 times). No shipped case was affected: the cases with mass-flow inlets were the all-speed tube (its own path) and the variable-density duct test, which starts at its inlet temperature. New test `a_mass_flow_inlet_holds_its_mass_flow_with_variable_density`.
- **A staged furnace burns the gas of a solid fuel (step 35, BFB-2c, D461).** New case `examples/cases/flow/furnace_staged_reacting.toml`: the generic freeboard of BFB-1 (6 m × 20 m, 2D, 1 m deep) with the bed stream of `foehn fuel surrogate --toml` at 850 °C as its bed inlet (2.738 kg/s, 6.87 MW of heating value), secondary and tertiary air at 200 °C, the eddy dissipation model over the one-way steps of `westbrook-dryer-oxy-h2` (`min_temperature = 300`, `relaxation = 0.1`), gravity, k-ε, mean age and time above 850 °C. In about four minutes on four cores: heat release 6.89 MW, first-law balance 0.2 %, exit CO 1.1·10⁻⁴ and O2 0.069 (mass fractions), mean age 6.0 s, 4.0 s above 850 °C. Reference runs of the same case with finite-rate chemistry over `jones-lindstedt-4` (`--set` overrides, the recipe; not part of the check): the eddy dissipation concept (6.925 MW, exit 1520 °C, CO 1.0·10⁻⁴) and the partially stirred reactor with C_mix 0.1 (6.934 MW, 1521 °C, 1.1·10⁻⁴) agree with the eddy dissipation model at the exit; the eddy dissipation model burns the premixed bed gas at the mixing rate of the assumed bed turbulence instead of its kinetics (a known flaw of the model), which moves 2 to 5 % of the heat release above the secondary air. With the default C_mix 0.5 the partially stirred reactor does not go out but leaves 15 times the CO at the exit (1.6·10⁻³): the constant moves the burnout more than the choice of closure, and no measurement here sets it. New plot mode `models` (`furnace_reacting_models.png`). No radiation yet. New check `tools/check/fuel_gas_bfb2.py` (surrogate, 0D reactor, mechanism comparison, furnace), plot script `tools/plot/fuel_gas.py` (`surrogate`, `mechanisms`, `furnace`), gallery and recipe 406g.
- **Generic conservative volume sources `[[sources]]` (step 35, BFB-4a).** A source puts mass, species, passive scalars, momentum and heat into a set of cells (`zone` and/or `box`), shared out by the cell volumes times a `profile` expression of x, y, z. `mass` (kg/s, an expression of t in a transient run; negative takes gas out at the state of its cells) with its `temperature`, `composition` and `velocity` and the `scalars` it carries; `power` (W, an expression of t), `conductance` with `ambient` (implicit in T); `force` and a linear `drag` (implicit in the velocity). Mass put in brings its sensible enthalpy h_s(T, Y); its chemical enthalpy is reported apart and released only where the gas reacts. The mass enters the continuity of the variable-density and the constant-density forms, the scalar and energy rows take S_m (φ_s − φ) in their non-conservative form, the momentum rows S_m u_s + F − β u. Every part is a `volume sources` row of the ledger (mass, kinetic energy with the pressure dilatation of a constant-density mass source, thermal, species, elements) and of the first law; `result.json` and the log report per source its cells, volume, mass, sensible and chemical enthalpy, heat and force (`sources`). New codes SRC001 (place: name twice, zone or box), SRC002 (parts), SRC003 (refused with ranks, regions, VOF, two-fluid, the all-speed form, the coupled algorithm and a moving mesh), SRC004 (no cell). Results: a duct with c_p linear in T leaves at the temperature of its heat balance to 1.3·10⁻⁴ of the rise; a mixture duct with a draw-off, flue gas, a fan and a cooler mixes its species and tracer to 10⁻⁹ with ledgers to 2·10⁻¹¹ and the first law to 4·10⁻⁹; a plug flow takes the momentum of a jet, a fan and a screen within 4·10⁻⁵; a ramped transient source closes its mass in every step to 10⁻¹⁰. New cases `duct_volume_sources.toml`, `duct_volume_sources_momentum.toml` and `furnace_staged_bed_sources.toml` (the BFB-2c furnace with its fuel gas released over the splash zone: the same 6.90 MW and exit, 28 % of the heat below the secondary air against 33 % through the bed surface). New check `tools/check/volume_sources.py`, plot `tools/plot/volume_sources.py`, gallery and recipe 406h.
- **Species inlets without back-diffusion, and the ledger books the turbulent diffusion of species at the boundaries (step 35, BFB-4a).** New key `[boundary.<name>.species] convective_only = true`: the Danckwerts inlet of `convective_only` for scalars (BFB-1) for all species of an inlet, so that turbulent diffusion does not carry the gas next to the inlet back out through it (2.8 % of the volatiles released over a bed's air distributor). Fixed: the species ledger booked the diffusion across boundary faces with the molecular diffusivity alone, because the mixture refresh at the end of every species solve put it back into the field; it now books the diffusivity the rows used, laminar and turbulent. A turbulent duct with a source at its inlet lost 1.2 % of its carbon unbooked and now closes to 6·10⁻¹¹; every species case with a turbulent inlet whose neighbouring gas differs from the inlet gas reported a false element imbalance before.
- **One solid fuel particle: drying, devolatilisation and char on a shared kernel (step 35, BFB-5, D462, D467).** New `no_std` kernel `foehncraft_kernels::solid_fuel` (fixed-size arrays, no allocation, one call per particle and step, ready for the bed model BFB-6, the fuel parcels BFB-7 and a GPU port): a particle of liquid water, up to six volatile fractions, char and ash with absolute enthalpies, so the heats of drying, pyrolysis and the char reactions follow from the NASA-7 enthalpies of the gas and are booked once (D92). Drying `thermal` (heat-transfer limit at the boiling point), `kinetic` (first order) or `diffusion` (mass transfer from a wet surface); devolatilisation in one step, in parallel first-order fractions (TGA pseudo-components) or by two competing routes with their own char yield and products (Kobayashi et al. 1977), integrated exactly as exp(−∫k dt) along the temperature path; char oxidation with kinetic and film resistances in series and the CO/CO₂ split of Arthur (1951), optional gasification by CO₂ and H₂O, a burning mode from constant diameter to shrinking at constant density; Ranz–Marshall convection and grey radiation, the temperature by exact exponential relaxation per internal step, the convective heat booked as the residual of the enthalpy balance. New tool `fuel.particle` (`foehn fuel particle <case> [--csv FILE]`, Python `fc.call("fuel.particle", …)`, MCP): the particle from the `[fuel]` of the surrogate tool (BFB-2a), its volatile matter released as the surrogate gas so that the particle at 298.15 K holds exactly the formation enthalpy of the fuel; a frozen gas with mixture properties at the film temperature; prescribed temperature ramps for thermogravimetric runs; the event times, the gas released and the closures of mass, elements and energy (FUE002 for bad input). Eleven exact single-particle tests in the kernel and ten exact cases through the CLI (`tools/check/fuel_particle_bfb5.py`): inert heating 1e-6, drying time against the heat-transfer limit, isothermal release 1e-8, a TGA ramp against quadrature 1e-5, char burnout in the kinetic limit and the d² law in the diffusion limit, competing routes 1e-10, the convection–radiation balance; the generic refuse-derived fuel particle closes mass, elements and energy to 10⁻¹⁵. Examples `examples/cases/fuel/particle_generic_rdf.toml` and `particle_tga_three_components.toml`, gallery and recipe 406k.
- **Radiation without solid regions (step 35, BFB-3a, D460).** `[radiation]` no longer needs a solid region (RAD001 lifted): in a case without solids the Monte Carlo radiation runs on the flow's own mesh, so a furnace or a flue-gas pass needs no artificial solid walls. Each wall that bounds the gas takes `emissivity.<boundary>`; its net radiative flux, linearised about the wall temperature of the last call, joins the wall's own thermal condition implicitly: a fixed temperature takes it out of the domain, an adiabatic or flux wall heats up until its surface balances, a convection condition or a circuit passes its share to the outside. Before, any wall that was not at a fixed temperature put the absorbed radiation into the gas cell at the gas temperature; no shipped case had such a wall. Radiation is refused on ranks and with moving or sliding meshes and a second phase. New exact tests (grey slab Ψ, conduction–radiation slab, a convection wall and a flux wall against their surface balance), case `radiation_flue_gas_channel_walls.toml` (the pass of gallery 384a with its steel wall as a condition, within 3 % of the steel as cells), gallery and recipe 406r, check command `python3 tools/check/radiation_single_fluid.py`.
- **WSGG of the local composition (step 35, BFB-3c).** `[radiation.gas] composition = "local"` lets a WSGG gas radiate by the H₂O and CO₂ of every cell, taken from the species fields at each radiation call: κ_j = K_j(M_r) p_a and a_j(M_r, T) of each cell from its own molar ratio (the form of Bordbar, Węcel & Hyppänen 2014; any WSGG set), a wall's weights at its temperature with the mixture of the gas in front of it. The molar ratio is held in the range of the set and the temperature in its range; mass fractions outside [0, 1] are held; a cell without H₂O and CO₂ is transparent. `result.json` → `radiation.spectral.local` gives the ranges and the counters. `composition = "uniform"` stays the default and unchanged to the bit. Exact tests (a slab of two layers of different molar ratio, fresh air, local against uniform), case `radiation_staged_channel_local_wsgg.toml`, gallery and recipe 406s, check command `python3 tools/check/radiation_local_wsgg.py`.
- **A reacting furnace radiates to its walls (step 35, BFB-3, D460).** New case `examples/cases/flow/furnace_staged_reacting_radiation.toml`: the staged furnace of BFB-2c (eddy dissipation model, `westbrook-dryer-oxy-h2`) with Monte Carlo radiation on the flow's own mesh and the weighted sum of grey gases of the local H₂O and CO₂ (Bordbar 2014), membrane walls at 300 °C with emissivity 0.8, the bed surface a black opening at the bed temperature of 850 °C, the air slots at 200 °C and the exit at 500 °C; monitors of the exit temperature and of the convection of each side wall. The first case that joins reacting flows and radiation. Against the same furnace without radiation: the exit gas 439 K cooler (1072 °C against 1511 °C), the membrane walls take 2.80 MW, 41 % of the heat release, 95 % of it by radiation (0.21 MW by convection alone), the exit 0.44 MW; the heat release is unchanged (6.893 MW). New key `[radiation] conserve` (off by default, existing cases unchanged bit for bit): the running mean of the absorbed powers with the emission linearised about the call temperatures did not conserve energy while the temperatures move (with the swinging eddy dissipation model the gas gave off 0.9 % more than the gas and surfaces took, averaged over the iterations; 4.4 % with the eddy dissipation concept); `conserve = true` scales the mean absorbed powers by one factor before every energy solve so that they add up to the emission at the temperatures of the last solve: 0.18 % in the furnace. New output `radiation_walls.csv` in every case with `[radiation]`: per surface face the gas sees, the absorbed, emitted and net radiation (W/m²) and the temperature; summed over a boundary the net is its `thermal radiation` row of the ledger. New in `result.json` → `radiation`: `rest_mean` and `out_mean` (the volume row `thermal radiation` of the ledger and what the walls and openings take out, averaged over the energy solves), `scale` and `scale_spread` (the factor of `conserve`). Found: the plume between the opposed slots is bistable (it tips to either side after about 1500 iterations, the side walls then differ by 20 %, the totals by 0.3 %; a lopsided start tips the case without radiation too); EDC with radiation oscillates slowly (±0.25 MW over about 175 iterations). New check `tools/check/furnace_radiation.py`, plot `tools/plot/furnace_radiation.py`, gallery and recipe 406t.
- **The reacting furnace with the eddy dissipation concept and `[radiation] conserve` (step 35, BFB-3).** The EDC reference of the staged furnace with radiation (gallery 406t), run again with `conserve = true`: the radiation the gas gives off and what the surfaces take now differ by 0.40 % averaged over the energy solves of 2000 iterations and 0.15 % over 3000 (band 0.5 %; 4.4 % before), the heat release settles at 6.95 MW instead of swinging by ±0.25 MW, the walls take 2.99 MW of radiation (2.47 before) and the gas leaves at 1051 °C after 2000 iterations, close to the 1072 °C of the eddy dissipation model (910 °C before: energy the unconserved coupling lost). The EDC run is still not steady after 3000 iterations: its exit wanders between 1010 and 1068 °C, more fine-structure reactors fail, and at the last iteration the energy equation takes 6.55 MW from the reactions against the 6.93 MW of the last renewal; listed as open. Documentation only; no code change.

#### Two-fluid model and cavitation

- **Two-fluid model: numerics base (L3, MP5a).** `[two_fluid] transport = "bounded"` moves all phases together in the mixture form with second-order limited face fractions: the fractions of a cell keep the sum 1 (`alpha_sum_error` at most 6e-10 in the water, air and steam pipe, against 0.006 to 0.07) and fronts are much narrower (2 rows of cells in place of 9 in the column test). `virtual_mass = 0.5` adds the virtual mass force between each dispersed phase and the liquid (exact for a bubble released at rest; the turbulent gallery pipe does not run with it yet). Two-fluid runs can be restarted (`--restart`, a file that does not fit is refused with TWF003), and the log ends with the seconds of each part of the model. Without the new keys the results are unchanged. One check command: `python3 tools/check/two_fluid_numerics_base.py`.
- **Two-fluid model: virtual mass in turbulent pipes (MP5a fix).** With `virtual_mass` the turbulent water, air and steam pipe no longer diverges after 0.51 s. Three changes, all only with virtual mass: the momentum carried through a face takes the fraction upwind of the current flux, so an empty cell beside the gas front no longer loses momentum at its full neighbour's fraction; the face fluxes count the added mass in their time-step weight, so they no longer drift from the cell velocities in nearly empty cells; and the coupling of the two phases' time terms is solved together with the drag. The pipe now runs to 0.77 s (1.0 s at half the time step) and stops where the steam packs to 98-99 %, which waits for the continuous-phase blending of MP5e. Without `virtual_mass` the results are unchanged. Check: `python3 tools/check/two_fluid_numerics_base.py`.
- **Two-fluid model: blending of the continuous phase and drag between any two phases (MP5e).** With `[two_fluid.blending]` each phase counts as the continuous one by its own fraction (fully from 70 %, not at all below 30 %, both adjustable): where steam packs, the water becomes drops of `liquid_diameter` in steam, and where oil collects, water drops in oil. The drag of every pair of phases blends the law of one in the other (Ishii & Zuber for the lighter phase, Schiller & Naumann for drops), the lift, wall force, turbulent dispersion, bubble-induced viscosity and virtual mass fade with the liquid's share, and the drag between two dispersed phases is solved with the others in one N × N system per cell. The water, air and steam pipe with virtual mass now runs its full 2.5 s (it stopped at 0.77 s where the steam packed), and oil and water in a closed box separate into two layers. In cells at a wall across gravity the pressure gradient now carries the weight of the mixture, so a layer at rest stays at rest (the oil under the lid of the box was pushed into it at 0.24 m/s); runs whose walls are parallel to gravity, and runs without `[two_fluid.blending]`, are unchanged bit for bit. New field `liquid_continuous_share`, new `two_fluid.csv` columns `liquid_dispersed_volume` and `liquid_share_min`. Check: `python3 tools/check/two_fluid_blending.py`.
- **Two-fluid model: turbulence of the phases (MP5b).** With `[two_fluid.turbulence]` the bubbles stir the liquid: the drag work of every dispersed phase feeds the liquid's k, S_k = min(0.18 Re_b^0.23, 1) F_D · u_r, with the dissipation time scale of the bubble, S_ε = 0.3 C_D S_k/(d/u_r) (Ma et al. 2017; for k-ω the form of Rzehak & Krepper 2013), and Sato's viscosity is off by default then. Every dispersed phase gets its own k and ε (or ω), convected with its own mass flux and relaxed to the liquid's turbulence by the response of a particle with added mass (Tchen), so the air's eddy viscosity enters its own momentum equation; `dispersed = "liquid"` keeps the liquid's viscosity for the gas, `bubble_induced = "none"` the old Sato viscosity, `added_mass` the coefficient of the response (0.5). In the Wang et al. (1987) pipes the wall peaks of the void fall from 0.32 to 0.14 at j_G = 0.1 m/s (measured 0.16) and from 0.93 to 0.32 at j_G = 0.4 m/s (measured 0.42); the core at 0.4 m/s rises to 0.22 (measured 0.12). The own k of the air changes the bubbly pipe by nothing measurable and costs about 25 % more run time; there is little data for the exchange of turbulence between the phases. New fields `bubble_turbulence_source`, `k_<phase>`, `nu_t_<phase>`; restart keeps them. Cases without the table are unchanged bit for bit. Fix: a restart of a turbulent two-fluid run now continues identically (the face coefficients of the turbulent dispersion were not in `restart.h5`, so the first step after a restart differed by up to 0.3 % in the void). Check: `python3 tools/check/two_fluid_turbulence.py`.
- **Two-fluid model: full enthalpy of every phase (MP5c).** With `[two_fluid.energy]` every phase carries its own temperature: the liquid and each dispersed phase exchange heat through the bubble surface, 6α/d, with Ranz–Marshall outside and a Nusselt number inside in series, solved implicitly per cell so the heat is kept exactly. The density of each phase can be constant, an ideal gas (`molar_mass`) or IF97 water and steam at the local absolute pressure (operating pressure plus the solver pressure plus the liquid head); its change enters the volume fractions and, through an implicit storage term, the pressure equation, so a gas expands as it rises and the gas mass flux stays constant. `phase_change = "<phase>"` lets water flash or condense at the saturation temperature of the local pressure, with the latent heat in the heat ledger. In a 5 m column of air bubbles to 0.5 bar the gas volume flux grows 1.918 times against the pressure ratio 1.898 while the mass flux holds to 1 % (0.64 % on a mesh twice as fine); two phases at rest relax on the closed form to 1e-13; water superheated at 10 bar flashes to 453.036 K with the heat balance closed to 1.7e-4 (first order in the step). New fields `<phase>_temperature`, `<phase>_density`, `vapour_generation`; new history columns `heat`, `wall_heat`, `enthalpy_out`, `heat_imbalance_relative`, `volume_source_max` and the temperature and density ranges per phase; restart keeps them. Cases without the table are unchanged bit for bit. Cavitation builds on this next. Check: `python3 tools/check/two_fluid_energy.py`.
- **Cavitation plan (step 36, D470 to D477), docs only.** The model for pressure-driven vapour formation and collapse is planned as the Euler–Euler two-fluid model with a Rayleigh–Plesset mass transfer and a transported bubble number density, after MP5b (per-phase turbulence, merged) and MP5c (full enthalpy), with a one-way hand-over of nozzle coefficients to the spray and a core set of open validation cases. New [step 36 page](docs/requirements/step36-cavitation.md) and [assessment](docs/assessments/cavitation-model.md); L3 row and D470 to D477 in `docs/requirements.md`. Nothing is built; every stage waits for the maintainer's go.
- **Two-fluid model: cavitation (step 36, CV1).** `[two_fluid.cavitation]` makes a dispersed phase of IF97 steam the vapour of a cavitating liquid on the full enthalpy of MP5c. Bubbles grow below the vapour pressure and collapse above it at the Rayleigh–Plesset speed √(2/3 |p_v − p|/ρ_l), integrated exactly over each step so that a long step does not overshoot; the bubble number density is transported with the vapour (nuclei enter with `nuclei_density`, bubbles above `maximum_diameter` break up) and sets the bubble size d = (6α/(πn))^⅓, which drag, lift and wall force now use cell by cell. The mass transfer enters the volume continuity with its pressure derivative on the diagonal of the pressure matrix and is recomputed in every outer iteration; the liquid gives the latent heat and the heat ledger stays closed. `vapour_pressure` is a number or `{ liquid = "water" }` (p_sat of the liquid's temperature). A box opened at 1000 Pa grows its bubbles on the Rayleigh–Plesset curve to 4.3e-4; bubbles above the vapour pressure collapse and condense what was there; restart is identical; a slot orifice chokes: the upstream pressure stays within 0.24 % when the outlet drops from 12 to 8 kPa, C_d/√K = 0.649 (0.611 for a sharp slot). New fields `vapour_fraction`, `bubble_number`, `bubble_diameter`, `mass_transfer`, `pressure_above_vapour`, new file `cavitation.csv`, diagnostics CAV001 to CAV003. Water only (Hord's cryogenic ogive moved to CV2), at most 90 % vapour per cell until the blending reaches sheet cavities (CV2). Check: `python3 tools/check/two_fluid_cavitation.py`.

#### Numerics and fixes

- **Gauss pressure gradient: no feedback of the wall pressure (D478).** The Gauss pressure gradient of the cell-quality remediation takes the wall and inlet pressure extrapolated with the last gradient; in thin, folded or merged polyhedra on a wall that feeds back on the gradient by a factor of 1 or more, so the gradient grew by itself and a steady run diverged after a few dozen iterations (a confidential industrial polyhedral mesh: 12 % growth per iteration from iteration 23). In the cells where the feedback is 0.8 or more the gradient now takes the cell value as the wall pressure; the log and `flow.md` name the number of such cells (3 on that mesh, which now converges; 11 on the raw Gmsh pipe of gallery 26, which still converges). Hexahedra, prisms and tetrahedra with one wall face (feedback 1/2 and 3/4) are unchanged.
- **Fixed: the species accounts of cells that fall back to first order in time (bounded BDF2, D28).** The species ledger booked the storage of every cell with BDF2, also where the row of a cell had fallen back to first order to stay bounded. The element accounts of a step of a two-dimensional flame front then looked open by up to 2·10⁻² of the element flow although nothing was lost. The ledger now books the storage the row took (`scalar::bounded_difference`): the accounts of that front close to 10⁻⁵ with eight outer iterations and to 5·10⁻¹² with 24. New test: `the_accounts_close_where_cells_fall_back_to_first_order`.
- **Fixed: the column names of `history.csv` of a transient mixture.** The header listed the energy before the species although the species are solved first, so every column after `cg` carried the wrong name; the names now follow the solve order.
- **Fixed: the species accounts of a flow with a variable density.** Since the species rows store ρY conservatively (stages AS7 and AS8c), a row also stores Σ_k b_k (ρ_k − ρ)(Y_k − Y)/Δt besides ρ Σ_k a_k Y_k/Δt; the species ledger booked only the second, so the element accounts of a laminar hydrogen flame looked open by 2·10⁻⁹ of the inflow and those of a methane flame by 2·10⁻⁷ although nothing was lost. The ledger now books the storage the rows take, with the coefficients of first order where a cell fell back to them.

#### Agents, downloads and docs

- **The MCP estimate caps are sized for CFD runs.** A run now asks first only above 20 million cells, 32 GB of host memory or 20 GB of output (was 2 million, 8 GB and 5 GB). A project can still set its own caps in the policy file.
- **Kraxn files once, without the version in the name.** The release attaches Kraxn as `kraxn-macos-universal.dmg`, `kraxn-windows-x86_64.exe`, `kraxn-linux-x86_64.tar.gz` and `kraxn-linux-aarch64.tar.gz` only, no longer also as identical `kraxn-<v>-…` copies. The download links (`releases/latest/download/…`) stay the same.
- **READMEs use neutral hardware names.** CPU and GPU instead of vendor brand names; vendor names remain only in build flags, crate names, macOS signing steps and other places where an instruction needs them.

## 2.0.0 (2026-12-08) – all-speed compressible flow, engine meshes from motion bundles, AMD GPUs, readable run tables

**In one paragraph.** Foehncraft 2.0.0 follows 1.7.0 of 5 December. The
solver now covers compressible flow at any speed: `[energy] density =
"compressible"` turns the pressure-based solver into an all-speed form with
the conservative total energy, boundaries for high-speed flow, a hybrid shock
flux, supersonic inflow, deforming meshes with the work of a moving wall,
restart, several ranks, real gases (Peng–Robinson, Soave–Redlich–Kwong) and
GPU pressure solves. It is checked against exact solutions: sound pulses,
shock tubes, a nozzle with a normal shock, a wedge, an expansion corner,
pistons and a vessel that empties through a choked nozzle. Engine
in-cylinder flow starts: a run takes its mesh and motion from a KoflCraft
motion bundle and moves through the epoch events of the bundle (EN0, EN1).
An AMD GPU backend through HIP is built and checked, but not yet run on AMD
hardware. Run output is easier to read: every CSV table has a TOML header
with units and labels, user monitors, tables that grow while a run goes,
and table rows on the control port. The benchmark suite (`foehn bench
suite`) is complete. The major version marks the new CSV header, which
outside readers must take into account (see "Upgrading").

### Highlights

- **All-speed compressible flow** (step 33, stages AS0 to AS5): from Mach 0
  to supersonic, shocks, real gas, moving walls, ranks, GPU (gallery and
  recipes 397c to 397n).
- **Engine in-cylinder flow, EN0 and EN1**: meshes and motion from motion
  bundles, hand-over between epoch meshes at events.
- **AMD GPUs through HIP** (L16): built and checked, not yet run on AMD
  hardware.
- **Readable run tables** (D425): TOML headers in every CSV table, user
  monitors, streamed tables, a log layout a program can read.
- **Benchmark suite**: `foehn bench suite`, results table, Colab GPU runs,
  CHT, radiation and ray-cost cases.
- **Fixed**: the pressure at walls that accelerate, the wall ε of the
  standard wall functions in the viscous sublayer, the mass of a variable
  density in restart files written on several ranks.

### Upgrading from 1.7

- **Breaking for outside readers of the CSV tables:** every table now starts
  with a TOML block in `#` lines (format version 2). A program that checks
  line 1 for `# format foehncraft-<kind> 1` or skips exactly two lines must
  read the `#` lines instead. Python `foehncraft.read_header` and
  `Result.header` read both. A line table of several dispersed phases names
  its second `alpha_gas` column `alpha_dispersed`.
- Case files of 1.7 read unchanged; the all-speed form, motion bundles,
  monitors and the HIP backend are opt-in.
- Cases with walls that accelerate along their normal (the deforming-mesh
  pistons of stage MS0) give different, more accurate results; every other
  case keeps its results bit for bit.
- k-ε cases with standard wall functions and cells in the viscous sublayer
  change (the wall ε is no longer 10⁻³⁰⁰).
- HDF5 files are opened without HDF5's file lock.

### Known limits

- The AMD backend (`backend.hip`) is unverified: no run on AMD hardware yet.
- All-speed form: turbulence, gravity, regions, species and sprays are not yet
  combined with it (later stages of step 33); see the step page.
- Engine runs: one bundle per run; field statistics, volume of fluid,
  two-fluid, chemistry in the cells and fog are not carried across an epoch
  event (MOV007).

### All changes

#### All-speed compressible flow

- **Plan for all-speed compressible flow (step 33, L10, D414 to D420; docs only).** New requirements page `docs/requirements/step33-all-speed-compressible.md`: a pressure-based all-speed form of the present solver (ρ(p, T) with the local pressure, a pressure correction with a storage and a convection term that is today's equation when the compressibility is zero), a conservative total energy solved for the temperature increment, PISO, SIMPLEC and the coupled algorithm from the start, a hybrid central shock flux, total-condition, supersonic and non-reflecting boundaries, deforming meshes with the wall work in the ledger, and real gas (cubic equations of state, (p, T) tables). Opt-in by `[energy] density = "compressible"`; every other case stays bit for bit as it is. The page fixes the planned case keys, the diagnostics `CMP001` to `CMP010`, the feature rows, the stages AS0 to AS10 and the checks V1 to V15 (exact solutions and measurements only). Nothing is built yet.
- **All-speed compressible flow, first stage: the pressure equation (step 33, stage AS1; D414, D416, D418).** `[energy] density = "compressible"` makes the density of an ideal gas follow the local pressure, ρ = (p_op + p) M/(R T), and gives the pressure-correction equation the storage and the upwind convection of the density (Karki & Patankar 1989; Demirdžić, Lilek & Perić 1993), with the matching term in the flux correction. With ψ = ∂ρ/∂p = 0 it is the equation of every other case, and cases without the key run bit for bit as before. The matrix is no longer symmetric: BiCGStab, with the Jacobi preconditioner while the storage term dominates (a small acoustic Courant number) and the aggregation multigrid of the symmetric part otherwise. SIMPLEC (steady) and PISO (`bdf1`, `bdf2`), laminar, on the CPU. A transient closed domain needs no reference cell and stores an inflow without an outlet (the incompressible form refuses it, BC014); a steady closed domain keeps the mass of its start state, and its pressure level is a result. New: the exact solution `[analytic] type = "sound-pulse"` (d'Alembert), the diagnostics `CMP001` (not yet with …), `CMP002` (density without a pressure dependence), `CMP003` (pressure not positive) and `CMP010` (acoustic Courant number above one: listed as a limitation, not a warning), `density.compressible` in `flow.json`, the flow category "compressible (all-speed)" in the log, the feature row `compressible.all_speed` (validated to Mach 0.3). Checks: a sound pulse in a tube against the exact solution (relative L2 velocity error 8 × 10⁻⁴, second order; `sound_pulse_tube.toml`), a tube filled through an inlet against e^(u t/L) (`compressible_tube_filling.toml`), the lid cavity at Mach 0.003 against the low-Mach form (4 × 10⁻⁷ of the lid velocity, same iterations; `cavity_re100_compressible.toml`), and a tone burst from a membrane in a closed box as the gallery picture (`sound_burst_box.toml`). **Limits of this stage:** the energy equation is still the temperature form, so sound travels at the isothermal speed √(R T/M) (293.5 instead of 347.2 m/s in air at 300 K) until the total energy of stage AS2; turbulence, gravity, regions, species, sprays, deforming meshes, the coupled algorithm (AS1b), GPU backends and real gas are refused; with `bdf2` and a boundary flow that changes in time the mass ledger of a step differs from the discrete continuity by a few 10⁻³ of the flow (the mass account of the whole run closes to round-off; ledger rows come with AS4). Gallery 397c, recipe 397c, `docs/requirements/step33-all-speed-compressible.md` §9.1.
- **All-speed compressible flow with the coupled algorithm (step 33, stage AS1b; D416).** With `[energy] density = "compressible"` and `[solver] algorithm = "coupled"` the continuity row of the coupled system becomes D δu + (L + C) δp, with C the upwind convection of the density of stage AS1, and the pressure block of the SIMPLE-type preconditioner Ŝ + C (BiCGStab with the multigrid of its symmetric part, set up again when the block has changed by more than `pressure_reuse`). The fluxes take the density part of the increment, the pressure correction at the end of the outer iteration is the one of SIMPLEC with its density terms, and the density follows the new pressure. The residuals are those of SIMPLEC, so both give the same discrete solution (the lid cavity at Mach 0.003 to 2 × 10⁻¹¹ of the lid velocity). Without the compressible density the coupled algorithm is bit for bit as before. New check V6b, `gas_film_gap.toml` with the exact solution `[analytic] type = "gas-film"`: an ideal gas creeping through a gap from 2 bar to 1 bar, its density falling to half at Mach 0.004; the pressure follows the square-root law of a gas film to 1 Pa away from the ends, the mass flow has observed order 2.02 and its extrapolated value is within 3 × 10⁻⁵ of h³ (p₁² − p₂²)/(24 μ R T L). The coupled algorithm takes 27 outer iterations on the first mesh, SIMPLEC 385 for the same flow, and the low-Mach form gives two thirds of the mass flow. The case is also the first exact check of the static-pressure inlet and of the coupled algorithm itself. **Found and open:** on cells several hundred times longer than high (air in a gap of 10 µm over 20 mm) the non-symmetric pressure solve of the all-speed form does not converge, with SIMPLEC and with the coupled algorithm, and the run stops with `CMP003`; the check uses a model gas on cells of 16 to 1, and the preconditioner is settled with stage AS5. Gallery 397d, recipe 397d, `docs/requirements/step33-all-speed-compressible.md` §9.2.
- **All-speed compressible flow: the conservative total energy (step 33, stage AS2; D415).** With `[energy] density = "compressible"` the residual of the energy equation is now that of the specific total energy E = h − p/ρ + ½|u|² in conservative form. The matrix stays the one of the temperature equation; the change of the pressure, the storage and convection of the kinetic energy, the work of the viscous stress on the cell faces (with the work of a moving wall) and the products of the density change over the time levels enter as a source per cell. A compressed gas warms along its isentrope, kinetic energy that friction or the scheme takes becomes heat in the same cell, and the sum over the cells changes only by what crosses the boundaries; `viscous_heating` is not read with the all-speed form. Sound now travels at the isentropic speed √(γ R T/M) (347.2 m/s for air at 300 K; stage AS1 alone gave the isothermal 293.5 m/s): in a time step the pressure equation takes the isentropic compressibility 1/a², and the temperature is moved along the isentrope after every pressure correction, so three outer iterations per step are enough below an acoustic Courant number of one (eight to twelve above it). `flow.json` reports the total energy of the domain at the start and at the end of a transient run (`density.compressible.total_energy`, `total_energy_start`). Checks: the sound pulse V1 at the isentropic speed (velocity error 1.0 × 10⁻³, order 1.99, the pulses 42 mK warm, the total energy of the closed tube kept to 2 × 10⁻¹⁴ J of 0.62 J, to 4 × 10⁻¹⁵ J with a pulse of 20 kPa); the filled tube V1b on the adiabatic law p/p₀ = e^(γ u t/L) (1.150254 to 1.150257 against 1.150254, the gas of the start at 312.24 K), its total energy without conduction rising by the enthalpy and kinetic energy carried in to 7 × 10⁻¹¹; the heat source over the lid cavity equal to the work of the lid (3.507 mW, to 3 × 10⁻⁶); the low-Mach cavity and the coupled algorithm unchanged. The gas film case `gas_film_gap.toml` now has a model gas with the Prandtl number of air (it stays within 10⁻³ K of the walls) and solves its temperature without under-relaxation, so its heat balance closes to 10⁻¹⁰ W. The case files `sound_pulse_tube.toml` (end time 0.84 ms, `sound_speed = 347.20075`), `sound_burst_box.toml` (end time 2.2 ms) and `compressible_tube_filling.toml` (twelve outer iterations) changed with the speed of sound. Moved: the shock tubes V2 and the wedge V5 to stage AS3b, the ledger rows of the total energy, the first-law check of a time step and the restart to stage AS4. Gallery 397e, recipe 397e, feature row `compressible.total_energy` (partial, Mach 0 to 0.3). One command checks the all-speed stages on a machine, `python3 tools/check/all_speed.py`: the build, the tests, the five cases against their exact solutions and the pictures, one PASS or FAIL line per step and `ALL 10 STEPS PASSED` at the end (the pattern for the check command of every feature, AGENTS.md).
- **All-speed compressible flow: boundaries for high-speed flow, the upwind-biased face density and a nozzle with a normal shock (step 33, stage AS3; D419).** With `[energy] density = "compressible"`: a `total-pressure-inlet` takes `total_temperature` beside `total_pressure` (required, CMP005) and sets the static pressure, the static temperature and the velocity of each face from the isentropic relations at the Mach number of its mass flux, up to the choked flux; a `mass-flow-inlet` holds the mass flux and takes the density of the local pressure; a pressure outlet does not impose its pressure on faces where the gas leaves supersonic (their pressure comes from the cells; listed as CMP006), and `total_temperature` is there the total temperature of a backflow; `non_reflecting = true` on a static-pressure inlet or outlet of a transient run lets the boundary pressure follow the outgoing wave and relax to the given value over `relaxation_length` (Poinsot & Lele 1992; Rudy & Strikwerda 1980), and a transient run with a fixed-pressure boundary without it says that it reflects waves (CMP007). Above a face Mach number of 0.9 the density of a face moves to the upwind side, reconstructed linearly and limited (`[compressible] limiter = "venkatakrishnan"` (default), `"barth-jespersen"` or `"none"`); `flow.json` counts those faces and the limited ones (`density.compressible.upwind_faces`, `limited_faces`, `interior_faces`, `supersonic_outflow`, `choked_inflow`, `reflecting`; CMP004). Below Mach 0.9 the face densities are unchanged. The kinetic energy on the faces of the total-energy source is now reconstructed like the enthalpy, so the total enthalpy of a steady flow is uniform to 2 × 10⁻⁵ where it was 6 × 10⁻³. `[time] max_acoustic_cfl` bounds the adaptive time step by the Courant number of the sound speed. `fields.vtkhdf` holds `mach`, `sound_speed`, `compressibility`, `total_energy`, `total_enthalpy` and `entropy` with the all-speed form. Check V3, a slender converging-diverging nozzle (A/A* = 1 + 2.2 (x/l − 1.5)², Anderson 1995) on one row of 120 cells against the exact quasi-one-dimensional flow, steady in 0.3 s: the choked mass flow to 3.1 × 10⁻⁵; the normal shock at 2.107 l against 2.099 l at a back pressure of 0.6784 of the total pressure, and within 0.009 l (a third of a cell) for nine back pressures from 0.5 to 0.98 (shock Mach numbers 1.25 to 2.46); the total pressure behind the shock 0.6879 against 0.6882; a supersonic outlet at Mach 3.359 against 3.344 that ignores the back pressure. The coupled algorithm finds the same shock in a quarter of the iterations at back pressures of 0.68 and 0.85. A closed tube filled through a mass-flow inlet gains ṁ t to 10⁻¹⁰ and reaches 115 507.5 Pa against the exact 115 508.6 Pa. A sound pulse leaves a tube through non-reflecting ends with 2.4 % coming back (10.6 % with a relaxation length of a tenth of the tube; all of it, inverted, with fixed pressures). The mass ledger of a time step now takes the storage of the mass with the weights of the time scheme, as the continuity does: with BDF2 and open boundaries it closes to 2 × 10⁻⁹ where it showed 10⁻⁴ to 10⁻³ (BAL001), and `sound_burst_box.toml` lost its raised `[balance] tolerance_step`; the check for a negative numerical dissipation (BAL003) is off for the all-speed form until the ledger rows of stage AS4. A restart with the all-speed form is refused by a message of its own (CMP001) until stage AS4: a restart file of a transient run holds the density levels of the low-Mach form (engine stage EN1), not the pressure and the kinetic energy of the old time level. Known and listed: the cells next to a shock ring (the pressure of the first cell behind it up to 15 % too high, gone after eight cells; the hybrid flux of stage AS3b), a steady run does not start from a gas at rest (the cases start with 20 m/s and a pressure relaxation of 0.3), a shock in the last cells before the outlet does not converge, the coupled algorithm fails on the strongest shock and on a supersonic outlet. Moved: the flux study to stage AS3b, turbulence with the all-speed form and the transonic diffuser V4 to stage AS8. New cases `nozzle_shock.toml`, `nozzle_plane.toml`, `compressible_tube_mass_inflow.toml`, `sound_pulse_open_tube.toml`, the mesh script `examples/meshes/nozzle.py` with its two meshes, the plot tools `tools/plot/nozzle_shock.py` and `tools/plot/open_tube.py`. Gallery 397g, recipe 397g, feature row `compressible.boundaries` (partial, Mach 0 to 3.3; the three earlier rows now reach to Mach 3.3, the coupled one to 2.1). The check command `python3 tools/check/all_speed.py` has ten more steps: `ALL 20 STEPS PASSED`.
- **All-speed compressible flow: the hybrid flux takes the ringing out of shocks, and shock tubes meet the exact Riemann solution (step 33, stage AS3b; D414).** `[compressible] flux = "hybrid"` (default `"pressure-based"`) adds the dissipative part of a central scheme (Kurganov & Tadmor 2000) to the fluxes of mass, momentum and total energy on the faces of shock cells: one coefficient per face for all three, implicit in the momentum, the pressure-correction and the temperature equation, conservative. A sensor marks the cells: the pressure switch of Jameson, Schmidt & Turkel (1981) above `[compressible] blending_threshold` (default 0.005, full at twice the value) times a gate that opens where the gas is compressed; a face takes the larger value of its two cells. In a steady run the blending is relaxed between iterations, within a time step it only grows. Where the sensor is silent the flux is the pressure-based one bit for bit (a lid cavity at Mach 0.003 gives the same numbers with the key set). The cell field `flux_blending`, the numbers `density.compressible.flux`, `blending_threshold`, `shock_faces` and `shock_faces_max` of `flow.json` and the note CMP008 in the limitations of a run say where the flux acted. New exact solution `[analytic] type = "shock-tube"` (the Riemann problem of an ideal gas, Toro 2009): start field for pressure, velocity and temperature (`[initial] from_analytic = true`) and reference of the error norms; `python3 -m tools.plot.shock_tube_exact RUN` prints the errors, the shock position and the overshoot of a run. Results: in the nozzle of stage AS3 the overshoot behind the shock falls from 15 to 22 % of the jump to 0.8 to 2.5 % for back pressures of 0.5 to 0.95 of the total pressure, the shock stands within 0.2 cells of its exact place, the mass flow is unchanged (6 × 10⁻⁶); four shock tubes on 400 cells (`shock_tube_sod.toml`, `shock_tube_lax.toml`, `shock_tube_two_rarefactions.toml`, `shock_tube_strong.toml`): mean errors of density, velocity and pressure 0.16 to 1.35 %, shocks within 0.06 cells (0.24 to 0.54 cells behind with the pressure-based flux), overshoot 1.7 % (Sod), 6.5 % (Lax) and 6.2 % (pressure ratio 30) against 27 to 34 %; the closed Sod tube keeps its mass to 3 × 10⁻¹⁰ and its total energy to 5 × 10⁻¹⁰ J, the mass account of every step closes to 3 × 10⁻⁹. Limits: a time step with a shock needs under-relaxed outer iterations until it has converged (`[solver.momentum] relaxation = 0.7`, up to 25); two rarefactions towards a vacuum, a pressure ratio of 100 000 and a ratio of 100 at one temperature fail at the start with a negative pressure (CMP003); the supersonic wedge (check V5) needs a supersonic inflow and moved to a stage of its own (AS3c). `tools/check/all_speed.py` has the steps of the stage. Gallery and recipe 397h, [step page](docs/requirements/step33-all-speed-compressible.md) section 9.5.
- **All-speed compressible flow: a supersonic inflow, with a wedge and an expansion corner against their exact solutions (step 33, stage AS3c; D419).** A `velocity-inlet` of the all-speed form takes the static pressure of the gas that enters, `pressure`: velocity, temperature and pressure are then all given, as a supersonic inflow needs (no wave runs back to the boundary). The run computes the Mach number of the inflow normal to every face; an inlet with `pressure` and a subsonic face stops the run (CMP011, with the number of faces and the lowest Mach number), an inlet without `pressure` and a supersonic inflow is listed in the limitations (CMP012). The value is an absolute pressure like the others of the file (D239) and gives the operating pressure where no other pressure boundary does. Steady runs with the hybrid flux: when the largest residual has made no progress for 200 outer iterations while the marked faces stay largely the same, the blending of the shock flux is held and the run converges with it (a weak oblique shock across the mesh otherwise cycles with its sensor); CMP008 and `flow.json` `blending_held` say since which iteration. Pressure solves that stop at `[solver.pressure] max_iter` are counted (`pressure_solves_at_limit`), and the error of a run that then fails (CMP003) names the count and the settings for supersonic flow (`preconditioner = "jacobi"`, a `max_iter` above the number of cells along the flow). New cases on 90 × 60 cells: `wedge_mach2.toml` (a wedge of 10° at Mach 2 against the exact oblique shock: the pressure behind the shock 1.7062 against 1.7065, Mach 1.6403 against 1.6406, the shock within 0.35 cells of its place, the wave drag +0.6 %; 9.3 % of the jump as an overshoot with the hybrid flux, 32 % with the pressure-based one) and `expansion_corner_mach2.toml` (a corner that turns away by 10° against the fan of Prandtl and Meyer: the pressure behind the fan 0.5421 against 0.5480, Mach 2.3910 against 2.3848, the force on the wall +1.2 %). New tools: `examples/meshes/wedge.py` (the meshes), `python3 -m tools.plot.wedge_exact RUN` (the exact flows and the errors of a run), `tools.plot.wedge_flow` (the pictures); `flow.json` lists `supersonic_inflow` and `inflow_without_pressure` beside `supersonic_outflow`. Limits: at 60 cells across the expansion fan is wider than the exact one and the pressure behind it has ripples of −4 to +2 % of the inflow pressure; one row of cells behind the corner of the wedge keeps Mach 1.72 instead of 1.64; the pressure preconditioner for supersonic flow is set by hand; no profile, no time-dependent run and no detached shock are checked. One command checks the stages built so far, now with 37 steps: `python3 tools/check/all_speed.py` (gallery and recipe 397i).
- **All-speed compressible flow on deforming meshes, with the work of a moving wall in the first law (step 33, stage AS4; D415, D420).** `[energy] density = "compressible"` now runs with `[mesh_motion]` (a displacement, or a motion bundle of one epoch): the continuity, the pressure equation, the upwind-biased face density with its limiter and the sensor of the shock flux take the flux relative to the moving faces, and the total energy takes the work of the pressure on them, which at a wall that moves with the mesh is the work of the wall. The first-law table of an all-speed case (`balance.first_law`, `first_law_run`, the log, `flow.md`, `balance.csv`) is now that of the conserved total energy, enthalpy + kinetic energy − pV (`conservative: true`): E_work has the rows `work on the moving wall` and `viscous work` per boundary, E_in and E_out the `kinetic energy convected` beside the enthalpy, dE/dt the rows `enthalpy`, `kinetic energy` and `pressure, −p V`, and the kinetic energy that friction and a shock turn into heat is listed inside; its check of every time step (BAL004) is on for the all-speed form, measured against the largest row and against what the cells exchange between the three parts (the row `exchange between the parts, Σ |q| V`, without which a weak sound pulse gave a false warning). Check V7 against exact solutions: a uniform stream stays uniform to round-off on a mesh that swings faster than sound (`compressible_moving_mesh_free_stream.toml`); a closed cylinder compressed to a quarter follows the isentrope to 1.7 × 10⁻⁴ with 100 steps per period, at second order in the time step (`compressible_piston_adiabatic.toml`); a piston pushed in at 200 m/s drives its shock of Mach 1.40 to 0.06 cells of the exact place with the pressure behind it to 10⁻⁴ (`compressible_piston_shock.toml`); a piston pulled away at 150 m/s leaves the exact simple wave to 1.3 × 10⁻⁴ of the pressure in the mean (`compressible_piston_expansion.toml`); the work of each piston is the change of the total energy of the gas to 10⁻⁸. Fixed, a defect of stage MS0: with a variable density (the low-Mach form too) the first outer iteration of a time step on a deforming mesh convected with the flux relative to a mesh at rest, so a uniform stream did not stay uniform; closed cases and cases with a constant density were not affected. A motion bundle of several epochs is refused with the all-speed form (CMP001). A piston that starts at once leaves its first cells 9 to 13 K too warm (listed with the feature). Restart, several ranks and the vessel that empties through a choked nozzle (V8) moved to a stage AS4c. Tools `tools/plot/piston_exact.py` (the exact shock, simple wave and isentrope; the errors of a run) and `tools/plot/piston_flow.py` (pictures); `python3 tools/check/all_speed.py` has 43 steps. [Gallery 397j](docs/gallery/energy.md#all-speed-moving-mesh), [recipe 397j](docs/recipes/energy.md#all-speed-moving-mesh), [step page](docs/requirements/step33-all-speed-compressible.md) section 9.7.
- **All-speed compressible flow: restart, time steps with shocks in supersonic flow, and a vessel that empties through a choked nozzle (step 33, stage AS4c; D420).** A run with `[energy] density = "compressible"` continues from a restart file (`[run] restart`, `restart_at`) and ends as the run without the interruption in every byte of `restart.h5` and `fields.vtkhdf`, time-dependent and steady, with SIMPLEC, PISO and the coupled algorithm: the file has a section `all_speed_*` with the pressure and the kinetic energy of the step before, the shock flux of the faces, the blending of a steady run with the hybrid flux, the Mach numbers of total-pressure inlets, the start mass and the pressure matrix of the last multigrid setup (docs/interfaces.md). Time steps start from a steady file; a file that the all-speed form did not write is refused (CMP001). Fixed, a defect of the stages before: after a pressure correction the density of a cell changed and its velocity did not follow, so that for one outer iteration the cell had a momentum and a kinetic energy it does not have; in a time step with a shock in supersonic flow the outer iterations diverged (above Mach 1.12; the wedge at Mach 2 continued in time steps, a nozzle started in time steps). The velocity now keeps the momentum of the cell. Converged time steps are unchanged; the shock tubes and the pushed piston converge without a momentum relaxation in 13 to 17 outer iterations per step instead of 22 to 30 with it (the cases keep their settings), and the pressure ratio of 30 no longer needs one; above an acoustic Courant number of about 3 a relaxation of 0.7 is still needed. Fixed, a false alarm: a closed steady flow that went on in time steps failed with "net mass flow out of the domain", because the mass error of the report was measured against boundary flows and a storage that such a flow does not have; a domain without a pressure boundary is now measured against the mass flow that circulates in it too. Several ranks (`--ranks`, `[run] rank_count`) are refused before the run (CMP001); they started and failed at their output. Check V8: `vessel_emptying_nozzle.toml`, a vessel of air at 2 atm in front of the nozzle of check V3 (`examples/meshes/nozzle.py --vessel`), opened to 1 atm: over 20 ms the pressure of the vessel follows the exact law of an isentropic vessel within 1.3 × 10⁻³ (the ringing of the sudden opening; 2 × 10⁻⁴ at the end), the shock in the nozzle walks towards the throat within half a cell of the quasi-steady exact flow, the mass account closes to 2 × 10⁻¹⁰. Tools `tools/plot/vessel_exact.py` (the law, the volume of a mesh in front of its throat, the comparison of a probe), `tools/plot/vessel_emptying.py` (pictures) and `tools/check/restart_continues.py` (runs a case to its end and again from a restart file, compares the bytes); `python3 tools/check/all_speed.py` has 48 steps. Several ranks moved to a stage AS4d. [Gallery 397k](docs/gallery/energy.md#all-speed-vessel), [recipe 397k](docs/recipes/energy.md#all-speed-vessel), [step page](docs/requirements/step33-all-speed-compressible.md) section 9.8.
- **All-speed compressible flow on several ranks (step 33, stage AS4d; D420).** A run with `[energy] density = "compressible"` runs on several ranks (`[run] rank_count`, `--ranks N`) and in the check built into the solver (`[run] ranks`), and every rank computes the bits of its cells in the run on one rank: every output file (history or residuals, `balance.csv` with the first-law table of the total energy, `heat.csv`, `boundaries.csv`, `forces.csv`, the lines, `fields.vtkhdf`, `restart.h5`) is byte for byte that of one rank, also on a deforming mesh. The sums over the faces of a cell (the reconstruction of the face density and of the kinetic energy, the source of the total energy, the shock energy, the pressure switch and the squeeze of the shock sensor) run per cell in the face order of the whole mesh; a face between two ranks takes the gradient and the limited value of the other cell from a halo; the sums of the ledger, the energy source and the run record are exact sums over all ranks; every decision that changes the run or comes before a collective call (the upwind-biased density, the shock flux kept in the restart, the change of the pressure matrix of the coupled algorithm, the hold of the blending, CMP011) is taken on the values of all ranks. The restart section of the all-speed form is gathered into the order of the whole mesh, so a file written on any number of ranks continues on any other to the bytes of the run that was not interrupted. Fixed on the way, also for the low-Mach variable density on ranks: the mass storage of the balance was the sum of one rank (−6.7 × 10⁻³ instead of −3 × 10⁻⁹), and the swept volume per cell of a deforming mesh indexed cells of other ranks (a variable density on a deforming mesh had never run on ranks). Fixed: a restart file kept "no multigrid" for a failed setup only on one rank. The refusal of several ranks (CMP001) is gone. Checked with the built-in rank check on 2 and 4 ranks for fourteen cases of stages AS1 to AS4c, and with runs on 2, 3 and 4 ranks; on small meshes ranks are slower than one rank (about ten more halo exchanges per outer iteration, not tuned). New case `ranks_run_wedge_mach2.toml` (the wedge at Mach 2 on three ranks), tools `tools/check/ranks_same.py` (runs a case on one rank and on others, compares every file, continues a restart file on another count) and `tools/plot/wedge_ranks.py`; `python3 tools/check/all_speed.py` has 53 steps. [Gallery 397l](docs/gallery/energy.md#all-speed-ranks), [recipe 397l](docs/recipes/energy.md#all-speed-ranks), [step page](docs/requirements/step33-all-speed-compressible.md) section 9.9.
- **A real gas in the all-speed compressible form (step 33, stage AS4b; D417, D420).** A gas of a run with `[energy] density = "compressible"` can follow a cubic equation of state: `density = { form = "peng-robinson", critical_temperature, critical_pressure, acentric_factor }` or `form = "soave-redlich-kwong"` on its material, the material's `specific_heat` being the ideal-gas part c_p^ig(T); one gas, no mixture. The new kernel `foehncraft_kernels::cubic` takes the root of the lower Gibbs energy and gives the density, its derivatives, the departure functions of the enthalpy, the entropy and the heat capacities, the speed of sound and the Joule–Thomson coefficient, bitwise on CPU and GPU (D93). The solver evaluates the equation in every cell and on every boundary face: ψ and an effective γ = ρc²/p carry the speed of sound of the real gas into the Mach number, the acoustic Courant number, the shock sensor and the shock flux; inlets with a total pressure find their static state on the isentrope of the real gas, outlets compute their total pressure with its isentropic exponent; the temperature equation stores and convects with the c_p of the real gas, and the departure h − h^ig is explicit in the source of the total energy. The first-law table of the total energy has the rows `real-gas enthalpy departure` and `real-gas enthalpy departure convected` and is checked in every step (BAL004); `flow.json` lists the equation and the range of the compressibility factor (`density.compressible.real_gas`), the new field `compressibility_factor` joins the outputs. A state where the equation has no gas, or where its stable root is the liquid (the gas would condense), stops the run with CMP009, which names the liquid. Checked (V15 (a) to (c)): the kernel against the NIST Chemistry WebBook for nitrogen, carbon dioxide and n-dodecane (`docs/verification/DATA_SOURCES.md` section 3o); a CO₂ shock tube from 10 MPa against the exact Riemann solution of the same equation (mean differences 0.2 to 0.4 %, mass 2·10⁻¹¹, total energy 3·10⁻¹⁰ J); the nozzle with CO₂ from 10 MPa and 500 K (the mass flow 1·10⁻⁵ above the exact choked one, 5 % above an ideal gas; the shock 0.03 cells from its exact place); Soave–Redlich–Kwong likewise; the tube on 2 and 4 ranks and from a restart file byte for byte. Fixed on the way: the shock energy of a real gas took the secant c_p of the two cells, which kept the steps of a real-gas tube from converging (BAL001); the face rows of the departure were not gathered on ranks; the two plane nozzles (`nozzle_plane.toml`, `real_gas_nozzle_plane_co2.toml`) let a third of their pressure solves stop at the limit of 100 iterations, which made the start chaotic (the hybrid flux stopped with CMP003 on another machine, or here from a start velocity of 19.999 m/s): they set `[solver.pressure] max_iter = 1000`, and the check script fails a plane nozzle whose pressure solves reach their limit. Tables of p and T, transport at high pressure, mixtures and the n-dodecane check against a reference equation (V15 (d)) are a later stage (the build's split, not a decision of D417). New cases `real_gas_shock_tube_co2.toml`, `real_gas_nozzle_co2.toml`, `real_gas_nozzle_plane_co2.toml`, tools `tools/plot/real_gas_exact.py` (the exact tube and nozzle of a cubic equation, Python only) and `tools/plot/real_gas.py`; `python3 tools/check/all_speed.py` has 64 steps. [Gallery 397m](docs/gallery/energy.md#all-speed-real-gas), [recipe 397m](docs/recipes/energy.md#all-speed-real-gas), [step page](docs/requirements/step33-all-speed-compressible.md) section 9.10.
- **The all-speed compressible form chooses its pressure solve itself and runs on a GPU (step 33, stage AS5; D416, D420).** With `[energy] density = "compressible"` and the default `[solver.pressure] preconditioner = "amg"` the solver tries the Jacobi preconditioner at every rebuild of the multigrid (`[solver] amg_rebuild`), with a budget of four times the multigrid iterations per solve it measured since the last rebuild, keeps Jacobi to the next rebuild when it converges within that budget, and otherwise sets the multigrid up and goes on from the Jacobi iterate. A BiCGStab solve that reaches `max_iter` goes on from where it stopped, in rounds of `max_iter` up to ten times that number; a Jacobi solve at its limit tries the multigrid once, a multigrid that stalls gives way to Jacobi until the next rebuild, and a solve keeps its best iterate. `pressure_solves_at_limit` now counts the solves that have not converged after ten rounds, and CMP003 names them; `flow.json` (`density.compressible`) gains `multigrid_solves`, `jacobi_trials`, `jacobi_cheaper`, `multigrid_stalls` and `pressure_solves_continued`. The coupled algorithm goes on the same way in its final pressure correction. Every decision is taken on iteration counts and residuals, never on seconds, so runs are reproducible, ranks decide alike, and the restart file carries the state of the hierarchy and the measured count (`all_speed_multigrid`, the new attribute `all_speed_multigrid_record`), so a continued run stays bit-identical. The hand settings of six cases (`preconditioner = "jacobi"`, `max_iter = 300` or `1000` in the wedge, the expansion corner, the wedge on ranks, the emptying vessel and both plane nozzles) are removed with the same results and run times within a few seconds; the plane nozzle with the hybrid flux and the default `max_iter = 100` converges from the starts 20, 19.999 and 20.1 m/s to the same mass flow to eight digits (two of them stopped with CMP003 before). `run.backend = "cuda"` and `"hip"` are accepted for the all-speed form on one rank (CMP001 before): the device solves momentum, pressure and energy, the compressible terms are assembled on the host, and the results agree with the CPU to rounding (the GPU keeps its block sums). New tools: `tools/check/gpu_same.py` (a case on the CPU and on a GPU, every cell field compared relative to its range), `python3 tools/check/all_speed.py --gpu` (eleven cases against the CPU, a restart and a timing on 86 400 cells, 16 steps), the Colab notebook `tools/notebooks/all_speed_colab.ipynb`, and `tools/plot/pressure_solves.py`; `python3 tools/check/all_speed.py` has 67 steps (the plane nozzle from two perturbed starts and the picture of the pressure solves). `gpu/ptx-kernels/build.py sm_XY` now sets the PTX ISA version that GPUs of sm_86 and newer need (an L4, sm_89, stopped with "PTX version 7.0 does not support target 'sm_89'"), and a failed build step of the check script shows its first error on its line and the end of its log before the summary. On a Colab L4 the GPU check passed 14 of 16 steps: nine cases agree with the CPU to 10⁻¹² to 10⁻⁷ of the range of every field; in the wedge and the pushed piston the switch of the shock flux flips in a few cells, as it does between two CPU runs whose inputs differ in the last bit, so `gpu_same.py` counts those cells and such runs are judged by their exact solutions; the pushed piston (`compressible_piston_shock.toml`) now allows 40 outer iterations per step, because with 30 the mass account of a step ended at 3 to 9·10⁻⁹ depending on the last bits and the GPU run warned BAL001. A second Colab run passed all 16 steps (the switch flipped in 545 cells of the wedge and 12 of the piston, both within the bands of their exact solutions; the wedge on 86 400 cells 47 s on the GPU against 249 s on the CPU). [Gallery 397n](docs/gallery/energy.md#all-speed-own-pressure-solves), [recipe 397n](docs/recipes/energy.md#all-speed-own-pressure-solves), [step page](docs/requirements/step33-all-speed-compressible.md) section 9.11.

#### Engine in-cylinder flow and deforming meshes

- **Motion bundles move the mesh: the first stage of engine in-cylinder flow (EN0; L55, D404, D405).** `[mesh_motion] bundle` with `[engine] speed`, `start_angle` takes the mesh and its motion from a motion bundle written by the mesher (KoflCraft, format `koflcraft.motion-bundle` 0.2): every node follows the bodies (piston, valves) by fixed weights, x = x₀ + Σ w_b (s_b(θ) − s_b(rest)) a_b, with crank-slider, harmonic and tabulated laws (linear, periodic cubic, monotone cubic). The node positions, the geometry and the swept volumes come from a new motion device with one set of kernel bodies for CPU threads, CUDA and HIP (on the CPU the bits of the host's reference geometry on every cell type; not yet run on a GPU); walls of a body move with the velocity of its law, sliding walls keep the velocity of the case: a liner is a wall at rest whose nodes slide (a test holds it at zero while the piston wall has the piston's velocity), and the step 32 page records what this means for wall films later (a film belongs to the wall, not to the sliding faces). New tools `motion.replay` (`foehn motion replay`: moves a bundle through its cycle without flow and checks the space conservation law, the limits, the mesher's certificate, epoch changes and the device against the host; `replay.json`, `replay.csv`, VTKHDF frames) and `motion.example` (`foehn motion example`: a piston box as a fixture). All five test bundles of KoflCraft's stage KE0 pass the replay, the certificate numbers agree to 10⁻¹³. On the piston box a closed gas volume at compression 10 and 1200 rev/min follows the isentrope to 0.105 % with an error that falls as Δt², and the run agrees with the same motion written as an expression to 10⁻¹⁰ (7·10⁻¹⁵ while the gas moves). The reader refuses what it cannot carry out or compare instead of ignoring it (MOV005), and about 2100 damaged index files of the broken-input corpus end in a code, none in a crash; the crank-slider law is exactly 0 at the top dead centre and a monotone-cubic table is flat to the last bit where its values are flat, as the mesher evaluates them (a lift of exactly 0 stays exactly 0). One epoch per run (MOV007 at its end); the hand-over between epochs is stage EN1. New diagnostics MOV005 to MOV008 and ENG001; requirement rows L55 and D404 to D413 with the [step 32 page](docs/requirements/step32-engine-in-cylinder.md); gallery and recipe `engine-motion-bundle`; cases `engine_piston_bundle.toml`, `engine_piston_expression.toml`, bundle `examples/bundles/piston_box`. Found on the way: the pressure gradient of the cells at a wall that accelerates along its normal (a defect of stage MS0), fixed in its own change.
- **Fixed: the pressure at walls that accelerate (deforming mesh, stage MS0; D154, D91).** The fluid at a wall has the acceleration of the wall, so at a wall that accelerates along its normal the pressure has the normal gradient ∂p/∂n = −ρ a_w·n. The least-squares pressure gradient of the wall cells took zero there, as at a wall at rest: at a piston the gradient of the cell layer at the wall was about half of the true one and so was the gas velocity in it. The row of the wall face now takes its value through the balanced-force arrays (also in cases without gravity), the acceleration is the second difference of the wall's position over the time step (for a motion bundle from the law of the body), and the pressure on the wall face, which the forces and the kinetic-energy book take, has the same normal gradient. On the piston box at 1200 rev/min and 270° the velocity of the cell layer at the piston is 5.176 m/s against 5.178 exact (before 2.72), the largest deviation of a layer from the even compression 0.05 % (before 47 %), the kinetic energy of the gas 4.041 mJ against 4.040 (before 3.435), and the kinetic-energy book of the compression closes to 0.23 % of the piston's work (before 4.3 %). p₀, mass and density are the same to 10⁻⁹. Cases without a wall that accelerates keep their results bit for bit (walls at rest, sliding walls such as a liner, every case on a fixed mesh); cases with one change (both piston cases of stage MS0, slightly at their slow speed). The wall rows also run on several ranks (the cells at rank borders take their values from the owning rank): a channel with a swinging wall writes the files of one rank byte for byte on 2 and 3 ranks. Not covered: volume-of-fluid and two-fluid cases keep the zero row, and the centripetal part at a curved wall that turns in its own surface. Over a full revolution of the piston box BAL003 still appears, at 1.3 % of the small net work of the closed cycle (−1.3 µJ, before −1.25 mJ); it falls with the time step and the mesh. New picture `engine_piston_layers.png` in the gallery entry `engine-motion-bundle`.
- **Engine in-cylinder flow, stage EN1: a run goes through the events of a motion bundle (L55, D404).** At an event the run leaves the mesh of one epoch and enters the mesh of the next one. The transfer file of the bundle (`koflcraft.motion-transfer` 0.2: overlap volumes and centroids; held against both meshes before the run, MOV009) carries every field and the time level before to the new cells: conservative, second order, with a limiter that creates no new extremum; with a variable density per unit mass and by ρT, so the mass and the thermodynamic pressure are unchanged to round-off. Cells that both meshes share keep their values and fluxes, and one pressure correction gives every other cell the net outflow its old cells had. New: `events.csv` and `transient.mesh_motion.events` in `result.json`, replay check 13 `transfer_closure`, `foehn motion example --layers, --keep, --period, --ramp`, the attribute `motion_epoch` of restart files, the case `engine_piston_layer_events.toml` with the bundle `examples/bundles/piston_box_layers`, gallery and recipe `engine-epoch-handover`, and the check command `python3 tools/check/engine_epoch_handover.py`. Checked on a uniform stream through two events (6·10⁻¹⁴ m/s), on a closed gas volume compressed by ten through five events (mass and p₀ to 2·10⁻¹⁶ per event) and on the mesher's bundles with ten layer events and with a valve in a pipe. MOV007 now means that a case has something the hand-over does not carry (field statistics, volume of fluid, two-fluid, chemistry in the cells, fog). Also: restart files hold the state of a variable density, so a time-dependent run with a variable density can be restarted (it was refused, ENE006); the final restart file of a run on a deforming mesh holds the node positions; wall pressure rows of accelerating walls are decided the same on every rank (a piston on one rank only stopped the run); the energy ledger starts the first step after a restart on a deforming mesh from walls that are tight.

#### GPUs

- **AMD GPUs through HIP (L16).** `--features hip` and `run.backend = "hip"` (also `--backend hip`): the same Rust kernel bodies as the CPU and NVIDIA paths, built as AMD code objects by `python3 gpu/ptx-kernels/build.py --amd` for Instinct MI200 (gfx90a), MI300 (gfx942), MI350 (gfx950) and Radeon RX 6000, 7000 and 9000 (LLVM generic targets). New crate `foehncraft-hip` mirrors `foehncraft-cuda` for the flow loop, scalar operators and multigrid, radiation, chemistry, steam and gate G1 (`hip-reference`, the CUDA C reference compiled by HIPRTC, against `hip-rust`); the HIP runtime is loaded at run time, so a build needs no ROCm. `python3 -m tools.check.kernels --amd` applies R10 to the AMD code (no contraction or fast math in the IR, denormals kept, integer atomics only in the radiation). Case `scalar/mms_poly_amd_gpu`, bench case `g1_amd_gpu_10m`, recipe "amd-gpu". Built and checked; not yet run on AMD hardware (`backend.hip` unverified).
- The GPU kernel wrappers use the `gpu-kernel` ABI for both vendors (the NVIDIA PTX is byte for byte unchanged), and a build may register several GPU backends (`cuda` and `hip`).
- CI: a job builds the AMD code objects and checks R10 on them; clippy covers the `hip` feature; the D60 check also keeps HIP calls in `foehncraft-hip`.

#### Run output, tables and files

- **HDF5 files are opened without HDF5's file lock.** A program started while a file is open inherits the open file, and with it the lock, which it keeps after the run has closed the file; a file written and opened again at once then failed with "unable to lock file" (errno 35 on macOS, 11 on Linux). On macOS every run started the `hostname` program for its log header, so tests that write a file and read it back at once failed now and then on a Mac (the engine-bundle tests). All HDF5 files (results, restart, transfer and bundle files, CGNS and VTKHDF meshes, datasets) are now opened through `foehncraft_mesh::vtkhdf::hdf5_file()`, and the host name is looked up once per process. The test `file_written_and_read_again_while_a_started_program_holds_it` writes and reads a file while a started program holds it.
- **Readable table files (D425 part 1).** Every CSV table of a run (`residuals.csv`, `history.csv`, `forces.csv`, `probes.csv`, `balance.csv`, `heat.csv`, `datums.csv`, `boundaries.csv`, `wall_*.csv`, `line_*.csv` and all others) starts with a TOML block in `#` lines: format, version 2, the Foehncraft version, the case, steady or transient, the index column, and `[columns]` with the unit, a plain label, a group and a log-scale hint for every column. Take the `# ` off and it is TOML; the rest is plain CSV for Excel, pandas and gnuplot. `events.csv`, `circuit.csv` and `topology.csv` follow the same layout. Python `foehncraft.read_header` and `Result.header` read the new and the old header. **Breaking for other readers:** a program that checks line 1 for `# format foehncraft-<kind> 1` or skips exactly two lines must read the `#` lines instead. A line table of several dispersed phases names its second `alpha_gas` column `alpha_dispersed`.
- **User monitors (D425).** `[[monitor]]` tables name a quantity to follow: `force` (with `parts = true` its pressure and viscous parts), `torque` and `power` about an axis, `heat_flow`, `heat_flux`, `mass_flow`, `volume_flow`, `area_average`, `mass_average`, `min`, `max` over boundaries, `volume_average` and `volume_integral` over a zone or region, a `coefficient` of a force or torque monitor, or an `expression` of other monitors and `[constants]`. Every outer iteration (steady) or every `output.monitor_every` steps (transient; `[monitors] every` sets both) a row goes to `monitors.csv`, with the unit and label of every column in its header. `[log] columns = ["monitor.<name>"]` puts a monitor in the log table; the last values are in `result.json` (`solves[].monitors`) and at the end of the log; `foehn flow --check` lists the monitors and the size of the file. Errors are MON001 to MON007. Python: `Result.monitors()`.
- **Tables that grow while the run goes (D425).** Steady `residuals.csv`, `balance.csv`, `chemistry.csv` and `spray.csv` and every transient table reach the disk with every log line, so a viewer can follow a run and a killed run keeps its rows. A restart keeps the rows up to its first iteration or step and does not repeat the header.
- **A log a program can read (D425).** `flow.log` says ` %FOEHN-I-LOG, table layout 1` after the banner; docs/interfaces.md ("Reading flow.log") says how to take its tables apart.
- **Table rows through the control port (D425).** A run with `--control-port` answers `{"op": "tables"}` with its tables and row counts and `{"op": "rows", "table": ..., "after": N}` with the rows after the first N, as they are in the file. RUN026: a table the run does not write.
- Fixtures of a steady and a transient run directory for readers of the output: `tests/fixtures/run-output/` (written by `tools/fixtures/run_output.py`).
- **VTKHDF: compressed files and clearer Type errors.** Deflate-compressed VTKHDF meshes (h5py `compression="gzip"`, VTK's compressed output) now read: HDF5 is built with zlib. A missing or non-string `/VTKHDF` `Type` attribute is named as such in the error. Tested on 19 files written by h5py in every string form and chunk layout it uses.

#### Benchmark suite

- **G1 key `run.timing_gate`** (default `true`): a failed G1 timing verdict fails `foehn bench g1` and the tool `study.g1`; the CI smoke case `g1_ci_small.toml` sets it to `false`, so a slow shared runner does not fail CI while wrong results still do.
- **Benchmark suite, step B2: `foehn bench suite` (tool `bench.suite`).** Runs the suite cases (steady k-omega SST channel and transient lid-driven cavity, both generated 3D boxes, `examples/cases/bench/suite_*.toml`) on a size ladder of 0.1M to 100M cells with a fixed iteration count, reads the time per iteration from the run record, checks the total kinetic energy against `benchmarks/references.json`, stops a case at the first size whose memory estimate exceeds the limit, and writes one `bench.json` per run. `--record-reference` fills the reference table on the reference machine. Also available to agents as the tool `bench.suite`.
- **Benchmark suite, step B4: results table and peak memory.** `python -m tools.bench.results_table` builds `docs/benchmarks/results.md` from the `bench.json` files in `benchmarks/results/` (ranked runs per case and machine, size limits, `--check`, `--validate`); gallery and recipe 393b describe running the suite and sending in results; the two suite case files are in the case catalogue. `foehn bench suite` now measures peak memory on macOS (sampled every 100 ms) and Windows (`PeakWorkingSet64`) as well as Linux.
  The notebook `tools/notebooks/bench_suite_colab.ipynb` (and `python3 -m tools.bench.suite_cloud`) runs the suite on a Colab GPU: CPU references, the GPU against them, then the GPU size ladder.
- **Benchmark suite, step B7: conjugate heat transfer and radiation cases.** `foehn bench suite` gets the cases `cht-pipes` (concentric pipes of gallery 379, three fluids and three solids) and `cht-pipes-radiation` (the same with Monte Carlo radiation across the air gap, gallery 380), both generated meshes resized by a cell factor (`examples/cases/bench/suite_cht_pipes*.toml`). The check of `cht-pipes` is the norm of the first-law terms of the domain, that of `cht-pipes-radiation` the radiation term alone (zero means no radiation ran). Option `--gpu-name` records the GPU name.
- **Benchmark suite: what the rays cost.** `foehn bench suite --bundles 100000,1000000,...` sweeps the Monte Carlo ray count of the radiation case; the result files record `bundles` and `radiation_interval`, and the generated results page has a "Radiation cost" table (overhead against the run without radiation, microseconds per bundle).
- **Benchmark suite on a Colab GPU: all four cases and the ray sweep.** The notebook and `tools.bench.suite_cloud` now run the pipe cases too, add a radiation ray sweep on the GPU, and record the memory type of known NVIDIA GPUs (A100 HBM2e, H100 HBM3, V100 HBM2, T4 and L4 GDDR6).

#### Fixes, gallery and README

- **Fixed: the mass of a variable density in a restart file written on several ranks.** Since engine stage EN1 a transient restart file keeps the variable density (`density_mass`, p₀ and the density levels). On ranks the stored mass was that of the cells of rank 0 only, so `restart.h5` of a low-Mach variable-density run on ranks was not byte for byte that of one rank (the fields and the logs were). The mass of the start state is now the exact sum over all ranks, as the all-speed form had it since AS4d. No result changed: an open domain does not use this mass, and a closed volume is refused on ranks. Check: `python3 tools/check/species_ranks_restart.py`.
- **Fixed:** the standard wall functions of the k-ε family set the wall ε of cells in the viscous sublayer (y* < 11.06) to 10⁻³⁰⁰; the turbulent viscosity of those cells became huge and the ε solve failed in the whole field on some iterations (ε floored in every cell). The sublayer now takes the viscous value ε = 2νk/y², as the compound treatment does. Found on the Lugo-Hinojosa stirred tank.
- **Fyfe 2 L tank entry removed.** Application 161 (the 2 L lab tank of Fyfe et al.), its recipe, case files, scripts and figure are gone; the stirred-tank benchmark moves to a tank with measured PIV velocities, torque and mixing time. The 1 m industrial tank (application 131) stays.
- **README: old hero tiles removed.** The rotor with seven curved blades, the furnace with Monte Carlo paths and the finned heat sink tiles gave way to the newer 3D hero images; their files and crop entries in `tools/plot/readme_hero.py` are gone. The gallery pages keep their own figures.

---

## 1.7.0 (2026-12-05) – heat pipes, several fluids with variable density, multi-group radiation, signed Mac programs

**In one paragraph.** Foehncraft 1.7.0 follows 1.6.0 of 2 December. Heat
pipes arrive: a phase-change interface holds the surface of a wick at the
saturation temperature of the vapour next to it and turns the conducted heat
into evaporation or condensation, porous regions can have one temperature
for fluid and matrix, and a flattened laptop heat pipe runs in 3D with its
first-law ledger closed to 10⁻⁶. Every fluid of a case of several fluids
can follow its own density curve. Sugar drying gets wet solid parcels with
a water film. Gas radiation gets multi-group FSCK, which brings the wall
fluxes of a hot slab to within 1 to 2 % where one group is 6 to 11 % low.
A fog handover bug that made giant parcels is fixed. The README shows five
hero images, the benchmark suite has its first result format, and the Mac
programs are signed with an Apple Developer ID and notarized by Apple, so
they start with a normal double click.

### Highlights

- **Heat pipes**: phase-change interface, 3D laptop heat pipe, ledger that
  closes, porous regions with one temperature.
- **Variable density with several fluids** (stage MF-B of D194).
- **Multi-group FSCK** (RA4 part 3) for gas radiation.
- **Wet solid parcels** for sugar drying (gallery and recipe 396c).
- **Signed and notarized Mac programs.**

### Upgrading from 1.6

- Case files of 1.6 read unchanged; the new keys are opt-in.
- `[fog] factor` now scales the nucleation rate before its cut-off, so a
  large factor can make fog where the theory gives none; cases with factor
  1 run as before.
- Parcel files have a new point field `parcel_number`.

### Known limits

- Heat pipes: the heat balance counts the sensible heat that crosses the
  wick; a fixed saturation level is needed for a pipe cooled by a flux only.
- Releases up to 1.6.0 stay unsigned (System Settings ▸ Privacy & Security
  ▸ Open Anyway); Windows SmartScreen still asks once.

### All changes

#### Fog and sprays

- **Fix: the fog handover (C3) made giant parcels from nearly empty fog cells.** The quadrature of a near-empty moment set can put a node far outside the fog's radii (10⁸ m with 10⁻⁵⁰ droplets); the handover took it as it was, and the parcels broke the flow solve within a few steps (found with a pulsed humid jet into air at −10 °C). The handover now clamps the node radius as the realisable set does, and a node with less liquid than 10⁻¹² of the gas mass stays in the fog.
- **`[fog] factor` now scales the nucleation rate before its cut-off** (one droplet per m³ and hour), so a large factor can make fog where the theory gives none (a calibration, not physics). Cases with factor 1 run as before; `nucleation = "none"` still switches nucleation off.
- **Parcel files have a new point field `parcel_number`**, the running number of the parcel within its injector (the low 48 bits of its identity), exact as a double; `parcel_id` of the fog slot 65535 is not.

- **Wet solid parcels (sugar drying, variant A).** `[spray.wet_solid]` turns the parcels of a spray into wet solid particles: a solid core (a sugar crystal) with a film of water and dissolved sugar. The film's water activity (Norrish) sets the surface vapour pressure, so the falling-rate period follows from the film physics; the supersaturated film crystallises onto the core at a rate that drops near the film's glass transition (Gordon-Taylor, WLF mobility), and what cannot crystallise in time stays as an amorphous layer that holds water. `kinetics = "cdc"` (characteristic drying curve, van Meel) and `"rea"` (reaction engineering approach, Chen and Xie) serve other materials. A dry core stays in the flow. Two-way coupling of momentum, heat and vapour with the closing step on the film water; water and energy close to round-off in a closed box. Parcel files carry `moisture`, `film_solids`, `glass_transition`, `stickiness` and `sticky`; `result.json` `spray.wet_solids` gives per boundary the product moisture, temperature and sticky share and the share of sticky wall hits (deposit risk).
- **Stickiness of a sugar silo.** The porous `sucrose-film` isotherm writes `matrix_stickiness` (T − T_g − ΔT_sticky of the film, key `sticky_temperature_difference`).
- **Gallery and recipe 396c**: wet sugar crystals in a pneumatic riser of hot air (`examples/cases/flow/spray_sugar_flash_dryer.toml`).
- **Sugar-solution droplets and wall capture.** `[spray.wet_solid] film = "solution"` feeds droplets of solution without a core (`solids`: the dissolved mass fraction); they dry to amorphous particles. `shrinkage_curve` (D/D₀ over the dry-basis moisture) holds the outer diameter once a shell forms, so the particles turn hollow; the transfer, the drag and the density take that diameter. `capture_sticky` keeps sticky particles at the `rebound` walls they reach, `capture_speed` the slow ones; `spray.wet_solids` gains `deposited_kg` per wall. Parcel files gain `solid_mass` and `shrinkage`.
- **Gallery and recipe 396d**: a 30 % sucrose solution in a co-current spray dryer, sticky amorphous particles deposited at the walls (`examples/cases/flow/spray_sugar_spray_dryer.toml`).

#### Heat pipes and porous regions

- **Heat pipes: a phase-change interface between a wick and its vapour (step 31, D401, D403).** `[interfaces.<name>] phase_change` between a liquid-filled porous region and a vapour region holds the surface of the wick at the saturation temperature of the local vapour pressure; the conducted heat evaporates or condenses mass, which both flows see as blowing and suction, and the saturation temperature and pressure of the closed pipe follow from the heat load and the cooling. Water by IAPWS-IF97 or another fluid by `saturation_point` and `latent_heat`; `accommodation` adds the kinetic resistance of Schrage. The log block "Phase-change interfaces" and `flow.json` give the saturation state, the latent heat flow, the pressure drops of liquid and vapour and the capillary pressure against 2σ/r (`pore_radius`), with the warning CHT005 when the wick would dry out. Case `heat_pipe_flat_slab` (1 W: 99.99 % as latent heat, heat balance to 10⁻⁸, liquid pressure drop within 0.2 % of Darcy's law), gallery and recipe "heat pipe". Steady, laminar, no gravity, a saturated wick, CPU, one process.
- **Heat pipes: residual columns and a consistent coupling.** The residual table of a case with a phase-change interface shows `dTsat` (change of the saturation level, K) and `NetMass` (net mass flow at the interface over the evaporating one), the two numbers of its stop test beside the flow residuals (`[log] columns`: `residual.phase_change`). The mass fluxes are taken from the energy solution with the interface temperatures it was solved with: the flat pipe converges in 57 instead of 291 iterations without relaxation, and finer meshes (cases `heat_pipe_flat_slab_medium`, `_fine`) run with the same settings.
- **Heat pipes with the coupled solver, and a multigrid preconditioner for the temperature.** Phase-change interfaces run with `[solver] algorithm = "coupled"`: the flat pipe needs 42, 45 and 66 iterations on 100 × 18, 200 × 36 and 400 × 72 cells (SIMPLEC: about 60, 190, 660). `[solver.energy] preconditioner = "reduction"` (also `[solver.scalars]`) preconditions the scalar solves with the reduction multigrid: 4 instead of more than 500 BiCGStab iterations on the thin layers of the pipe; the fine case runs in 24 s instead of about 9 minutes.

- **Heat pipes in 3D: a flattened laptop heat pipe (step 31).** Phase-change interfaces run in 3D with several wick layers. Case `heat_pipe_flat_3d` (a closed box pipe on the generated hex mesh: wall, sintered powder, screen, vapour; a CPU of 15 W and a GPU of 25 W, a cooled condenser; 15 s) and the application `examples/applications/laptop_heat_pipe/` (the same pipe with rounded edges on a Gmsh hex mesh of 35 k to 1.1 M cells, `mesh.py`, `case.toml`, and `hero.py`, which renders the cutaway picture of the gallery). Gallery "laptop heat pipe".
- **`phase_change.saturation_temperature`**: a fixed saturation level for a heat pipe whose heat leaves through a given flux only, where the heat balance leaves the level open.

- **Heat pipes: the first-law ledger closes.** The heat balance of a case with a phase-change interface now counts the sensible heat that crosses the wick surface with the mass (ṁ h(T) out of the liquid and into the vapour, in the line "phase change"). The flat pipe closes to 10⁻⁶ instead of 8·10⁻⁵ (its wick and vapour to 10⁻¹³), the 3D box pipe to 2·10⁻⁵ instead of 0.8 % and the laptop heat pipe to 10⁻⁵ instead of 0.5 %. The solution is unchanged.
- **`phase_change.saturation_temperature` with a flux-cooled pipe.** A fixed saturation level counts as the temperature level of a steady case, so a pipe with heat-flux boundaries only is accepted (THM002 no longer refuses it).

- **Porous regions with one temperature (local thermal equilibrium).** `[regions.<name>.porous] effective_conductivity` gives a porous region one temperature for fluid and matrix, the model of a heat pipe wick saturated with liquid: a number (W/(m K)) or a model from the conductivities of the fluid and of `solid` (`parallel`, `series`, `maxwell`, `sintered` for sintered powder and fibre wicks, `halpin-tsai` with a shape factor). The region conducts with k_eff, also into a solid wall it touches, and stores heat with ε ρ_f c_f + (1 − ε) ρ_s c_s. Case `porous_equilibrium_wick_wall` (copper plate and wick in series, exact). Such a region also works beside a variable density.

#### Several fluids

- **Variable density with several fluids (D194, stage MF-B).** With `[energy] density = "variable"` every fluid of a case of several fluids follows its own density curve ρ(T) at its own operating pressure (`[regions.<name>] operating_pressure`): an ideal gas beside a liquid, a liquid of one number beside a liquid with a density form. `result.json` lists the density range of each fluid (`density.fluids`). A closed volume of a variable density with several fluids is still refused (REG006); it comes with the heat pipe stage.

#### Radiation

- **Multi-group FSCK (RA4, part 3).** One full-spectrum k-distribution treats the lines that only a hot gas has as if cold gas absorbed them: on a 1 m slab with a core of 1782 K between cold layers the wall fluxes came out 5.8 and 10.7 % low with real H₂O/CO₂ from HITEMP (FSCK, 32 g points; SLW and WSGG alike). New key `groups` in `[lbl.slab] fsck` and `[[lbl.table]]` of the tool `radiation.lbl`: the spectrum is split into spectral groups by the ratio of the absorption coefficient in a hot and a cold state (after Zhang & Modest 2003), with an FSCK solution in each. 4 groups of 8 g points, the same 32 grey solutions, give −1.0 and −2.0 % on the HITEMP slab and −1.2 % on the synthetic slab. A multi-group table is stored in the existing table format (`foehncraft-kdist-table-1`), so `[radiation.gas] table` reads it unchanged; in the flue-gas duct of gallery 387f it gives 100.1 kW/m (100.3 with one group: a thin gas layer does not show the difference). Also new in `[lbl.slab]`: `correlation = "reference"` (as before), `"local"` (the emission-preserving scheme of Cai & Modest 2014) and `"rank"` (Solovjov et al. 2017); neither removes the error with one group. Cases `radiation/lbl_synthetic_multigroup.toml`, `lbl_hitemp_slab.toml`, `lbl_hitemp_tables_groups.toml`; gallery and recipe 393c, plot script `tools/plot/lbl_multigroup.py`.

#### Benchmark suite

- **Benchmark suite, step B1: the `bench.json` result format.** New module `foehncraft_bench::result` defines one result file per benchmark run (code version and commit, hardware and OS, case, size, ranks and threads, time per iteration, million cell-iterations per second, peak memory, optional energy, check value against its reference, status `ok`/`invalid`/`out_of_memory`/`failed`) with validation rules. Users will submit these files by pull request into `benchmarks/results/`; the table is generated from them. Plan: `benchmark-suite-plan`.

#### Gallery and hero images

- **Hero images at the top of the README.** The laptop heat pipe, the shell and tube heat exchanger, the boiling tube (Bartolomei B-7), the stirred tank and the radiation furnace, each linked to its entry. The furnace hero image and its commands are now in gallery 281.

- **Hero image of the shell and tube heat exchanger.** `examples/applications/shell_tube_hx/hero.py` draws a stepped cutaway from one run (pyvista): air, water and steel temperature on the mid-plane section of the front half, whole tubes and baffles with air stream lines in the rear half, labels and three colour bars. Shown at the top of the heat exchanger application page.

- **Spray G hero image.** New script `tools/plot/spray_g_hero.py` draws the 8 plumes of the Spray G G1 run (with the injector device of `spray_g_device_injectors.toml`) in 3D, cut open along the plane of plumes 1 and 5: fuel vapour on one half of the plane, the gas cooled by evaporation on the other, the drops coloured and sized by their diameter under the injector tip, with labels and colour bars. Image `assets/readme/hero_spray_g_cutaway.jpg` (0.4 ms).

- **Stirred tank hero image.** `examples/applications/stirred_tank/hero.py` draws a cutaway of the baffled stirred tank from one run: the tip vortices of the three hydrofoil blades (Q criterion on a smoothed regular grid), the pressure on the impeller, turbulent kinetic energy and speed on the two faces of a wedge cut, and the speed below the impeller, with labels and colour bars (image in the Engineering Gallery entry of the stirred tank).

- **Tube boiling hero image.** `examples/applications/tube_boiling/hero.py` draws the subcooled boiling tube (Bartolomei B-7) like a technical illustration from one run: a glass tube with the liquid speed on the plane through the axis, the liquid temperature on sections across, stream tubes of the water, the steam as bubbles of the local bubble diameter filling the local void fraction, and arrows for the flow and the wall heat (image in gallery entry 373).

- **Engineering Gallery: sugar fluid bed dryer-cooler.** `examples/applications/sugar_dryer_cooler/` (structured hex mesh script, case, cutaway script `hero.py`): a 3D trough with dryer and cooler parts, hot (80 °C) and cool (20 °C) air through a bed of wet sugar crystals (porous moisture, `sucrose-film`), the first minute of a batch. New page `docs/applications/process-engineering.md`, recipe and case catalogue row. Graded resistance layers around the bed work around a false velocity next to a porous bed in free air (open).

#### Downloads

- Docs: for the first start on macOS the README now gives System Settings ▸ Privacy & Security ▸ Security ▸ **Open Anyway** (the way Apple describes it) as the first option and the `xattr` command in the Terminal as the second.

- Release files: the Mac programs are now signed with an Apple Developer ID and notarized by Apple, so they start without **Open Anyway** and without the `xattr` command. The Executables workflow signs them with the hardened runtime and sends them to Apple's notary service; without the repository secrets (a fork) they stay ad hoc signed.

## 1.6.0 (2026-12-02) – fog in the gas, topology optimisation, moist porous beds

**In one paragraph.** Foehncraft 1.6.0 follows 1.5.0 of 1 December. Spray condensation is checked end to end: vapour condenses on cold droplets, the latent heat is booked, and the first law of gas and liquid together closes. Fog arrives in the gas: water droplets nucleate in supersaturated air (classical theory with the Girshick–Chiu correction), grow and evaporate, carried as quadrature moments (QMOM) of a condensed species, and the large droplets hand over to the spray parcels. Topology optimisation of immersed bodies gets a Helmholtz filter with projection, its own MMA and GCMMA optimiser and an extrusion constraint for 3D designs. Porous beds can hold and exchange moisture, the baseline for sugar drying. The mixture energy books and the species-before-energy order are corrected; some results change slightly (see Upgrading).

### Highlights

- **Spray condensation** checked on its own, and the first law of gas and liquid together.
- **Fog in the gas** (QMOM moments, classical nucleation, handover to parcels) with two gallery examples.
- **Topology optimisation**: Helmholtz filter and projection, MMA and GCMMA, extrusion constraint, and a plan for the general case.
- **Moist porous beds**: drying and wetting by humid air with GAB and sucrose-film isotherms.
- **Derived field `humidity`**: relative humidity, saturation ratio, dew point and humidity ratio.

### Upgrading from 1.5

- Case files of 1.5 read unchanged; the fog, topology and moisture keys are opt-in.
- Mixture cases with gas below 300 K change slightly: N2 and Ar data now continue with the c_p of their lower end.
- Transient cases with species and energy now solve the species first in each outer iteration. With one outer iteration per step the first law of the fog test box went from 2.2 % open to 7·10⁻⁴; two outer iterations give 10⁻¹⁰.

### Known limits

- Fog nucleates on the plain homogeneous rate. Nucleation on condensation nuclei (CCN, kappa-Köhler) is the next fog step.
- The mixture first law closes on one rank only: on two ranks it closes to 16 % against 0.5 % on one.
- Rank-correlated SLW radiation (RA4) is parked: its wall heat flux is 7 to 12 % below the baseline and it is not in this release.

### Checks

- Condensation duct: first law from 2.1·10⁻³ to 5·10⁻⁷ with mixture properties; cold droplets never take the gas below its saturation.
- Fog: 4000 cold parcels in one saturated cell give the same bits on one and four threads; the moments stay realisable at the edge of a fog.
- Topology: MMA checked on Svanberg's cantilever beam and analytic problems; the extrusion constraint gives the same design in every section.

### Gallery and recipes

Radiation tables and WSGG (384a, 387a, 387f), spray condensation (390a), fog examples `fog_humid_plume` and `fog_quench_duct` (390d), topology (392a to 392c), sugar drying baseline (392d), topology plan (392e). Gallery, recipe and changelog numbers are final from this release.

### All changes

#### Radiation (RA2 to RA4 tables, since 1.5.0)

- **Weighted sum of grey gases in coupled radiation (RA2, R1f).** New table `[radiation.gas]`: `model = "wsgg"` lets a radiating gas of H₂O and CO₂ (`x_h2o`, `x_co2`, `pressure`) radiate as grey gases and a window instead of one grey `absorption_coefficient`. `coefficients = "bordbar2014"` (the default) is Table 1 of Bordbar, Węcel & Hyppänen, Combust. Flame 161 (2014): four grey gases, molar ratios 0.01 to 4, 300 to 2400 K, 1 atm, transcribed and sign-checked against the paper; `coefficients = "bordbar2021"` takes the pressure-dependent sets of Bordbar, Coelho, Fraga, França & Hostikka, Int. J. Heat Mass Transfer 173 (2021) (ten total pressures from 0.1 to 80 atm, up to 3000 K; the set at the pressure of the case, others refused), `"ehlme2025"` the set of Ehlmé, Gunnarsson, Normann & Andersson, ACS Omega 10 (2025) up to 5000 K, and `"ehlme2025_h2o"`, `"ehlme2025_co2"` its sets for one gas alone; `coefficients = "table"` takes an own set (`k`, `b`, `reference_temperature`, `temperature_range`). Each grey gas is one Monte Carlo call with its share of the bundles (stratified by power, summed exactly over ranks); emission and linearisation use the Planck mean Σ a_j κ_j. `result.json` `radiation.spectral` records the set, its source, the molar ratio, the partial pressure and the κ_j. New module `foehncraft_radiation::wsgg` (`Model`, `Mixture`, `solve_grey_sum`, `Domain::emitted_power`). New case `cht_flue_gas_channel_wsgg` (a flue-gas pass of a boiler: WSGG against grey gases and no radiation). A WSGG case refuses a material `absorption_coefficient` above zero (RAD001). Grey cases run as before.

- **FSCK and SLW look-up tables in coupled radiation (RA4, part 2).** `[radiation.gas]` takes `model = "fsck"` or `"slw"` with `table = "<file>.json"`, a look-up table of `radiation.lbl` `[[lbl.table]]` (relative to the case file). Every radiation call is one grey Monte Carlo call per g point of the table on the RA2 engine: κ_j of every cell looked up at its temperature and the mole fractions `x_h2o`, `x_co2`; cells and grey walls emit the shares w_j·a_j·f of σT⁴, the rest of a wall's emission goes to a transparent window gas; emission and linearisation use Σ κ_j·share_j. `foehn flow --check` reads the table and refuses (RAD001) a missing or broken file, a table of the other model, another pressure (1 %), an unknown species, a mole fraction the table has no axis for, and a material `absorption_coefficient` beside it. `result.json` `radiation.spectral` records the model, the table file, its provenance and the look-ups clamped to the table so far. The table reader joins the broken-input corpus (D202). New cases `flow/cht_flue_gas_duct_fsck.toml` (a flue-gas duct of synthetic gas, FSCK against SLW, a grey gas of the Planck mean and no radiation) and `radiation/lbl_flue_gas_tables.toml` with its tools input; new plot script `tools/plot/flue_gas_duct_kdist.py`. `tools.release.changelog` accepts a letter after the number of a fragment (`387a-...`) for features of the integration branch.

- **Real flue-gas tables from HITEMP (RA4).** `examples/cases/flow/hitemp_fsck.json` (16 g points) and `hitemp_slw.json` (10 grey gases): FSCK and SLW look-up tables of H₂O/CO₂ over 300 to 1700 K, x_H₂O 0.05 to 0.15, x_CO₂ 0.03 to 0.09 at 1 atm, built by `radiation.lbl` from HITEMP 2010 (H₂O) and HITEMP 2024 (CO₂), 62.3 million lines; the line lists stay outside the repository. New tool `tools/data/extract_hitemp.py` cuts a HITEMP/HITRAN list (plain, `.bz2` or the `.zip` pieces) to a wavenumber window and an intensity; new case `radiation/lbl_hitemp_tables.toml` with its tools input. In the flue-gas duct FSCK and SLW agree within 0.4 % (100.3 and 100.7 kW/m into the walls), WSGG of Bordbar 2014 lands 2 % above, a grey gas of the Planck mean 5 % above; gallery and recipe 387f, plot script `tools/plot/flue_gas_duct_hitemp.py`.
- **Radiation calls in an optically thick gas and in transients.** The controller of RA1 summed the change of the emission cell by cell; in a thick gas the noise of a call moves every cell at random, so it called at every `interval`, restarted the running mean at every call, and a steady run with the HITEMP tables never stopped (600 calls in 3000 iterations). The change is now summed with its sign within blocks of about √n neighbouring cells (faces of a wall group); the running mean restarts when the emission has drifted by more than the noise of one call since its first call (not only since the last call); the default threshold of a call (`change = 0`) is a third of the mean error. `result.json` `radiation` also records `in_mean`, `change`, `imbalance` and `settled`. The synthetic duct of 387a stops after 533 instead of 717 iterations with the same results, the WSGG channel of 384a runs as before, the honeycomb charge of 384 takes 248 calls (was 268) and stays within 1.3 K / 2.2 K of its dense fixed schedule.

#### Energy books and the first law

- **Energy ledger of conjugate cases fixed; `wall_csv` heat flux in W/m².** The thermal account of the ledger booked every fluid–solid and solid–solid interface as a boundary of the domain, from one side only, so a conjugate case showed its interface heat as a false imbalance (3.4 % on the flue-gas channel, 16 % on the FSCK duct, almost nothing on the concentric pipes, whose interfaces happened to cancel). Interfaces are now internal exchange pairs (new term kind `internal`, pair ids from 3001, both sides booked and cancelling to the bit; `pairs` in `flow.json` shows them), and only true boundaries, sources, work and storage close the account, for any number of fluids and solids. The streams of periodic pairs in the heat-flux mode are now rows of the account (`convected enthalpy` on `<a>–<b>`), the latent heat of a volume-of-fluid case is its `phase change` source, and the kinetic-energy account books the work of periodic drives that act on their own fluid part, which removes the false BAL003 of every multi-part periodic case. `wall_<boundary>.csv` and the wall probes wrote the heat flux of the temperature divided by the density (3.4 times too high in a gas of 0.29 kg/m³): the temperature's `_flux` is now the heat flux in W/m², `_h` the heat transfer coefficient in W/(m² K) and `_t_plus` uses ρ c_p of the wall cell; passive scalars are unchanged. New tests in `tests/cht.rs` and `tests/cht_periodic.rs`.

- **Energy balance in first-law form.** Every run with the energy equation now reports, on top of the ledger, `Balance = E_in − E_out + E_source + E_work − dE/dt`: for the whole domain in total energy (thermal plus kinetic) and, in a conjugate case, for every fluid and solid region in thermal energy, each region closing on its own with its interfaces as boundaries. E_in and E_out list every boundary and term (conduction, enthalpy and kinetic energy carried by the flow, radiation, periodic streams), E_source the volume terms (heat sources, radiation, latent heat, spray and circuit exchange, the viscous dissipation that leaves the kinetic energy), E_work the pressure and viscous work, shafts, body forces and periodic drives, dE/dt the stored energy; interfaces and the numerical dissipation are listed, not summed. Steady runs report the final state (W), transient runs the last step (W) and the run (J). New: a log block per region (`[log] detail = "summary"` keeps the totals), `balance.first_law` and `first_law_run` in `result.json` and `flow.json`, tables in `flow.md`, the columns `E_in,E_out,E_source,E_work,dE_dt,first_law_balance,first_law_relative` appended to `balance.csv`, the warning `BAL004` above `[balance] tolerance_energy`, and `tools/plot/first_law_chart.py` (waterfalls per region). Gallery and recipe 387c.

- **Reaction heat release as its own row of the energy balance.** In a reacting flow the heat that the reactions release was booked together with the heaters of the case as one `heat sources` row, so the total was right but the share of the chemistry was not visible. The energy solve now keeps the heat release per cell (the eddy dissipation concept and model of SF3 with the mass fractions of each refresh, the laminar chemistry of SF2b as integrated), and the thermal account of the ledger, the first-law summary of the domain and of every region list it as the E_source row `reaction heat release`; `heat sources` keeps q''' of the case, Φ with `viscous_heating` and dp₀/dt of a closed volume. **Mixture cases (`properties = "mixture"`) now book their energy consistently:** the enthalpy that crosses the boundaries is the sensible enthalpy h_s(T, Y) of the mixture with the mass fractions of each face (it was the material's fixed c_p), and the reaction row is the standard heat of reaction −Σ h°_f,i ω_i V, which those flows balance; the heat release the energy rows take, −Σ h_i(T) ω_i V, is listed inside the summary (`reaction_energy_rows`). On the piloted jet flame with the eddy dissipation model this cuts the first-law gap from 18.0 W (19 %) to 5.2 W (5.7 %) of 92 W; the rest is in the temperature form of the energy equation of a mixture and is open. Cases without species are unchanged. New: `e_reaction` and `e_radiation` (the parts of `e_source`) in `balance.first_law` and `first_law_run` of `result.json` and `flow.json`, `reaction` in the energy balance of the scalar summary and of each region, the columns `E_source_reaction,E_source_radiation` appended to `balance.csv`, and `tools/plot/first_law_chart.py` splits the E_source bar into reactions, radiation and the other sources. Gallery and recipe 387d; test `tests/reaction_heat.rs` on the piloted jet flame with the eddy dissipation model.

- **The energy equation of a species mixture conserves its sensible enthalpy.** With `[species] properties = "mixture"` (the default) the temperature equation was solved with the local c_p, ṁ c_p (T_f − T_P), and the reaction heat −Σ h_i(T) ω_i: right in the limit of fine cells, but not conservative, so the first-law balance of the piloted jet flame with the eddy dissipation model missed 5.2 W of 92 W (5.7 %). The h-form correction of D150 now covers mixtures as well. The matrix stays in T. On the right-hand side the convection and the storage take the sensible enthalpy of the mixture h_s(T, Y) = Σ Y_i h_s,i(T), the enthalpy that the diffusing species carry, Σ h_s,i J_i, enters, and the source becomes the standard heat of reaction −Σ h°_f,i ω_i. At convergence the residual is that of the h_s equation, and the ledger books the species' diffusive enthalpy at the boundaries, and the storage of a transient mixture in h_s(T, Y). Results: the EDM jet flame closes to 0.2 % (5.7 % before), the transient laminar flame with Jones & Lindstedt to 10⁻⁵ (0.85 % before). **Temperatures change:** the EDM jet flame peaks at 2483 K on the axis instead of 2313 K, the laminar flame burns at 0.420 m/s instead of 0.430 m/s. Steady runs switch the correction on at the outer iteration `[energy] mixture_enthalpy_start` (default 500) and ramp it to full effect over 100 iterations; from a start state far from the species balance, the full correction lets the first iterations diverge. `[energy] mixture_enthalpy = false` gives the temperature form alone. It is not applied yet with sprays or phase change, which keep the temperature form. Gallery and recipe 387e, gallery 351 rerun; test `laminar_flame_closes_its_first_law_balance_in_h_s`.

#### Spray condensation and the first law

- **Spray condensation, checked.** Vapour condenses on droplets colder than the dew point of the gas (the negative branch of the evaporation law, B_M < 0): the droplets grow, the latent heat warms them, and the gas loses vapour and its enthalpy. New checks: the kernel (the exact d² law with K < 0, warming without overshoot), 4000 cold parcels in one saturated cell (the gas never falls below the saturation of the coldest droplet surface or below zero, water to round-off, the same bits on 1 and 4 threads), and a closed box of humid air with cold droplets that ends at the saturation state of the enthalpy balance, water and energy to round-off. Finding: at a long step (Δt/τ_p ≈ 0.4) the humid box swings around its end state from step to step (liquid ±0.5 K, gas ±0.03 K) while its books stay exact; at a quarter of the step it settles exactly.
- **First law of gas and liquid together.** A case with a spray and the energy equation gets a third first-law summary, `gas + liquid`: the domain of the gas and the enthalpy account of the liquid, with the heat they exchange listed inside (it cancels), the liquid injected and leaving as E_in and E_out, and the liquid's enthalpy change in the storage. The latent heat of the vapour (evaporation positive, condensation negative) is a new row listed inside the gas account and both summaries (`of the spray heat: latent heat`).
- **Mixture enthalpy with evaporating sprays.** The mixture's h-form correction of the energy equation (`[energy] mixture_enthalpy`, D150 for mixtures) now also runs with an evaporating spray: the vapour the spray adds or takes away is corrected from the vapour's enthalpy to the mixture's, S_v (h_s,v − h_s)(T), and the ledger books the added mass with the vapour's sensible enthalpy. A spray in a gas with `properties = "mixture"` (the default, as in Spray G) now closes its first law (the condensation duct: from 2.1·10⁻³ to 5·10⁻⁷); its results change slightly.
- **Fix: species enthalpy below the data range.** Below the lower end of a species' NASA data (N2 and Ar of GRI start at 300 K) the enthalpy now continues with the c_p of that end, which is held there; before, h/RT was held, so h was almost flat (a c_p of nearly zero in the energy books) while the c_p of the mixture kept its value. Mixture cases with gas below 300 K change slightly (reacting flows with cold inlets, humid air).
- **Fix: mixture without heat sources.** A case with `properties = "mixture"` and no heat source skipped the mixture's h-form correction (D150 for mixtures) and ran in plain T-form; it now always takes it (a heated duct of humid air: first law from 1·10⁻⁴ to 6·10⁻⁷).
- **Derived field `humidity`:** `relative_humidity`, `saturation_ratio`, `dew_point` and `humidity_ratio` of the water vapour in the gas (`[output] derived = ["humidity"]`, needs `[energy]` and the species H2O), from a new humid-gas kernel.
- **Example `spray_condensation.toml`** (gallery and recipe 390a): humid air at 45 °C dried by a cold water spray (a spray dehumidifier), with the mixture properties; the cold plume reaches 117 % relative humidity, where fog would form (the next stage).
- **Fog kernel (first part of the fog work):** classical nucleation with the Girshick-Chiu correction and a factor on the rate, the Kelvin effect, Fuchs-Sutugin growth of small droplets and a QMOM quadrature with a realisability fallback, as kernel functions with unit tests; not yet in the solver.

#### Fog in the gas

- **Fog in the gas (QMOM, fog track C2).** New table `[fog]`: water droplets nucleate in a supersaturated gas (classical theory with the Girshick-Chiu correction by default, a factor on the rate) and grow or evaporate (Kelvin effect, Fuchs-Sutugin transition regime). The fog liquid is the new condensed species `H2O(L)` of the gas mixture (a dusty gas: it has mass, c_p and enthalpy but no moles and no transport properties); its size spread is carried by 2N transported moments `fog_m0` … (QMOM, 2 nodes by default). Each time step every cell takes a sub-stepped fog step before the flow; the vapour goes to the liquid like a reaction H2O → H2O(L), so water and energy are kept exactly, and the latent heat is the row `reaction heat release` of the first law. The fog takes at most the supersaturated excess of the vapour, which shares it safely with a spray. History in `fog.csv`; checks FOG001 (settings) and FOG002 (sub-steps used up). Nuclei are born at 1.05 times the critical radius (at r* itself the latent heat of the fog, which lifts r*, sent them back), and droplets whose liquid has all evaporated are removed. A fog case needs `[solver] outer_iterations` of at least 2: the mixture's h-form correction is deferred, and with one outer iteration per step it lags a step (a fog box missed 1.5 % of its first law; with outer iterations it closes to 10⁻¹⁴). Check: a closed box of humid air at S = 3 forms fog until S ≈ 1.01, energy and elements to round-off, with BDF1 and BDF2 (`tests/fog.rs`).
- **Condensed species** (`geometry = "condensed"` in the species data, new file `species-condensed.toml` with `H2O(L)`): counted in the mass, c_p and enthalpy of a mixture, not in its molar mass, mole fractions or transport properties.

- **Species before energy in transient mixtures.** A transient case with `[energy]` and transported species now solves the species first in each outer iteration and renews the mixture before the energy equation. The mixture's h-form correction (D150) then uses the mass fractions of this iteration instead of those of the step before. With one outer iteration per step this lag left 2.2 % of the first law open in the fog box of `tests/fog.rs`; now 7·10⁻⁴, and 10⁻¹⁰ with two outer iterations (was 2·10⁻⁷). No extra cost; the default `[solver] outer_iterations = 1` stays. Steady cases and cases without species are unchanged. Results of transient mixture cases change slightly (jl4 flame S_L 0.4205 → 0.4203 m/s with one outer iteration; the gallery cases with 20 outer iterations converge to the same state). The first-law gap of a transient flame at few outer iterations is whole-step convergence (variable density and chemistry), not this lag: keep `outer_iterations = 20` with `outer_tolerance` there.

- **Fog examples (fog track C4, gallery and recipe 390d, new gallery and recipe page "Fog in the gas").** `fog_humid_plume.toml`: a humid jet at 90 °C into air at −5 °C; `fog_quench_duct.toml`: a humid exhaust duct diluted with cold air through a wall slot. Neither stream is saturated, their mixtures are (S up to about 8), and fog nucleates homogeneously at the plain rate in the mixing layers. Plot script `tools/plot/fog_fields.py` (temperature, saturation ratio, fog liquid, mean droplet diameter d10, `fog.csv` history). A cold spray in steam-rich air reaches only S ≈ 2 in the cell mean and forms no fog: that needs condensation nuclei (not modelled).
- **Fix: fog moments that drift apart.** Each moment is transported and limited on its own, so a cell's moments need not stay a realisable set; at the edge of a fog (μ₀ near zero, μ₁ not) the one-node fallback gave μ₂ = μ₁²/μ₀ without bound (10²⁰ in the plume, wrong mean sizes). The fog step now starts from the nearest realisable set (no fog without droplets or liquid, node radii held between 0.1 nm and 50 µm, `fog::realisable`), and the sinks of the moments go on the diagonal, so they cannot drive a moment below zero. Fog cases should use BDF1: BDF2 undershoots the moments at a nucleation front by up to a tenth of the fog (BDF1: below 10⁻³).

- **Fog handed over to spray parcels (fog track C3, D400).** New key `[fog] handover_radius` (m, off by default) makes the fog a hybrid: after each cell's fog step every quadrature node whose radius exceeds it leaves the fog whole and becomes one Lagrangian parcel per cell and node (at the cell centre, with the gas velocity and temperature; its diameter follows from the mass, so the parcel carries exactly the liquid the gas gave up). The gas loses the liquid as a sink of `H2O(L)` at its own state (continuity, species and the mixture's h-form), so its temperature is not disturbed. Parcel identities come from a reserved injector slot and a running number, so runs repeat bit for bit. The ledger has new pairs `fog to parcels` for the mass and for the enthalpy in the parcels' reference, a gas row `fog to parcels enthalpy` for the change of reference, and the `gas + liquid` first law moves the exchange inside. Needs a two-way water `[spray]` that evaporates into `H2O`; injectors are not needed (FOG001). `fog.csv` gains `handover_kg_s`, `handover_parcels` and `water_kg`. Check: the fog box with handover and one pressure outlet, BDF1 and BDF2 (`tests/fog.rs`): all pairs and accounts close below 1e-9, the gas + liquid first law to 5e-12 (BDF1) and 9e-13 (BDF2). A closed domain cannot give up the mass (its sink went into the continuity defect), so a handover case needs an opening. The spray's end-of-run mass book (SPR005) counts the fog's liquid as released.

#### Topology optimisation

- **Helmholtz filter, projection and continuation for the topology search (step 30, T1a, D384, D385).** `[immersed.topology]` takes `filter = "helmholtz"` (a PDE filter with an exact transpose), `projection_beta`, `projection_threshold` and `[[immersed.topology.stage]]` tables; the gradient runs through the projection and the filter. `topology.csv` gets a `stage` column. New cases `immersed_topology_bend_helmholtz.toml` and `immersed_topology_bend_obstacle.toml` (a fixed solid cylinder the channel must go around), plots `tools/plot/topology_filters.py` and `topology_obstacle.py`. Gallery and recipe `392a` (renumbered with the pull request).

- **MMA and GCMMA optimisers (step 30, T1b, D386).** New crate `foehncraft-opt` with the method of moving asymptotes (Svanberg 1987) and its globally convergent variant (Svanberg 2002), written from the papers, checked on Svanberg's cantilever beam and other analytic problems. `[immersed.topology]` takes `optimiser = "mma"`, `objective = "volume"` and `power_limit`: the bend is designed with MMA, and the smallest fluid volume for a given pressure drop is a new problem the optimality criteria cannot solve. New cases `immersed_topology_bend_mma.toml` and `immersed_topology_bend_min_volume.toml`, plot `tools/plot/topology_mma.py`. Gallery and recipe `392b` (renumbered with the pull request).

- **Extrusion constraint for the topology search (step 30, T1c, D392).** `[immersed.topology] extrusion_axis = "x" | "y" | "z"`: one design variable per column of cells along the axis, sensitivities summed along it, the filtered field averaged over each column, so the design is the same in every cross-section exactly. New cases `immersed_topology_bend_extruded.toml` and `immersed_topology_bend_3d.toml`, plot `tools/plot/topology_extrusion.py`. Gallery and recipe `392c` (renumbered with the pull request).

- **Plan for general topology and design optimisation (step 30, L54).** New requirements page `docs/requirements/step30-topology-design-optimisation.md` and assessment `docs/assessments/topology-design-optimisation-assessment.md`, after a review of the heat-sink topology paper of Haertel, Engelbrecht, Lazarov and Sigmund (2015) and its references. Decisions D384 to D396: Helmholtz filter and projection with continuation, own MMA/GCMMA, penalisation on every equation present, pseudo-3D two-layer model, a registry of objectives and constraints, a mandatory re-check on cut cells, diagnostics for agents, the extrusion constraint, primitives by geometry projection with fitting and the price of manufacturability, one general `optimise` tool, and a tolerance schedule for primal and adjoint solves. The adjoint plan (L17) now builds field parameters before geometry: A1, then a one-way scalar and energy adjoint, then A2. Docs only, no code.

#### Moist porous beds

- **Moist porous beds: drying and wetting by humid air (sugar drying baseline).** A porous region with two temperatures can now carry the moisture of its matrix, `[regions.<name>.porous.moisture]`: the liquid held per kg of dry solid, evaporating into the gas or taking up its vapour at the rate G (Y_s − Y), with Y_s from a sorption isotherm. The isotherms are GAB, a table of a_w(X), or `sucrose-film` for crystalline sugar carrying a film of saturated sucrose solution (Vavrinecz solubility, Norrish activity, a_w ≈ 0.85, falling below a critical moisture). The mass transfer comes from h by the heat-mass analogy, or from a given β. The liquid is water by default, or a liquid of the library. The latent heat is implicit in the matrix rows, and the matrix stores the sensible heat of its liquid. The gas receives the vapour, the mass and the vapour's heat on the channels of an evaporating spray, booked as `bed moisture` in the species and heat ledgers and the first-law summary. The first-law summary has a block per porous matrix, `<region> matrix` in thermal energy (the heat from the gas, the latent heat, the storage of matrix and liquid), for dry beds too. Transient runs advance the moisture by backward Euler, never below zero, with the new moisture eliminated locally in the rate and the gas sources taken from the rate the vapour solve realised, so fine beds (gas at equilibrium within 10⁻⁴ s) run with steps of a minute; steady runs keep it at its start value and give the drying rate of that state. New outputs: the fields `matrix_moisture` (also in the restart), `matrix_water_activity` and `matrix_drying_rate`, the history `moisture.csv` (the drying curve per region), and `dryer` in the energy balance (evaporation in kg/h, latent heat, the heat the air gives up, specific energy in kJ/kg and thermal efficiency while the bed dries, and the outlet air with its relative humidity, dew point and wet bulb). The kernel `humid` gains `water_wet_bulb` (adiabatic saturation temperature) and `derived = ["humidity"]` the field `wet_bulb`. A moist matrix starts each BDF2 step from the values of the last instead of the extrapolated ones. Species are now allowed with porous regions when `properties = "fluid"`. The new code POR003 checks the moisture section. New cases `flow/porous_sugar_silo.toml` (a conditioning silo, 48 h) and `flow/porous_sugar_batch_bed.toml` (a batch of wet sugar dried by hot air), the plot script `tools/plot/porous_moisture_fields.py`, and the tests `a_moist_bed_in_a_closed_box_reaches_sorption_equilibrium` and `a_dry_bed_takes_up_vapour`. Gallery and recipe entry `392d` (numbered with the batch PR).

#### Reacting flows and CI

- **Fix: steady EDC flames that cool below the ignition limit.** A cell below `[chemistry] min_temperature` now drops the reaction rates it held at once. Before, it relaxed them away and went on releasing heat while it cooled. With the species enthalpy now continued correctly below 300 K, that heat swung the start of `jet_flame_edc_jl4` to negative temperatures. Converged flames do not change. CI: the nightly slow-test shard no longer fails when it has no tests.

#### Install, docs and assessments

- Install docs: the Linux start command for Kraxn now matches the version-free download file, the Linux ARM wording is no longer "from the next release", and `docs/install.md` points to the Kraxn quick install.

- **DiFVM assessment, D397-D399 recorded (docs only).** Assessment of the DiFVM paper (differentiable unstructured finite volume in JAX) in `docs/assessments/`. New requirements: D397 differentiable Python layer over the adjoint (JAX `custom_vjp`, PyTorch `autograd.Function`, after L17 A1), D398 twin-experiment rung and adjoint inversion engine beside EKI (part of A1), D399 lumped 0D boundary condition (later). No code change.

## 1.5.0 (2026-12-01) – N-phase two-fluid flow, periodic conjugate heat transfer, line-by-line radiation tables, learning doorway

**In one paragraph.** Foehncraft 1.5.0 follows 1.4.0 of 28 November. The two-fluid model takes any number of dispersed phases (air and steam bubbles, bubbles of two sizes, oil droplets). Periodic conjugate heat transfer works through solid regions and with several fluids, thermal radiation crosses gas gaps in conjugate cases, and an energy outlet with backflow no longer runs away. Radiation gets its own line-by-line reference: absorption by H2O and CO2 summed line by line, k-distributions, SLW and FSCK look-up tables built from our own spectra, and a cost control that sets the Monte Carlo bundles from a target error. A learning doorway opens the solver to data: a stepping API (`foehncraft.Session`), model-correction fields in the turbulence models, a training-data export and field inversion by ensemble Kalman inversion. The shared Linux install goes to `/opt/foehncraft/Foehncraft` and sets who may read it.

### Highlights

- **N dispersed phases** in the two-fluid model, each with its own momentum equation, size, slip and closures.
- **Periodic conjugate heat transfer** through solids and with several fluids; **radiation across gas gaps** in conjugate cases.
- **Line-by-line gas radiation** (`radiation.lbl`), k-distribution, FSCK and SLW tables from our own spectra, and error-controlled radiation cost.
- **Learning doorway**: `foehncraft.Session`, `[corrections]`, `post.dataset`, `foehncraft.inversion`.
- **Shared Linux install** into `/opt/foehncraft/<Title>` with chosen permissions.

### Upgrading from 1.4

- Case files of 1.4 read unchanged; the new tables (`[[two_fluid.phase]]`, `[corrections]`, `[lbl]`, `[radiation] regions`) and keys are opt-in.
- The shared install script now defaults to `/opt/foehncraft/<Title>`; installs below `/opt/<Title>` keep working with `--prefix /opt/<Title>`.
- The known limits of 1.1.0 stand. The verification manual was not regenerated for this release; the status page is current.

### All changes

### Multiphase

- **N dispersed phases in the two-fluid model (L3 stage MP5, D380 to D383).** `[[two_fluid.phase]]` gives the two-fluid model any number of dispersed phases (up to 8) against the liquid: air and steam bubbles, bubbles of two sizes, oil droplets. Each phase has its own momentum equation, size, slip and closures (drag, lift, wall lubrication, turbulent dispersion, bubble-induced viscosity, each optionally per phase); the liquid is the remainder, one pressure comes from the volume continuity of all phases, and the swarm correction of the drag and the dispersion see the total dispersed fraction. The drag of a cell is eliminated exactly by a Schur complement of the liquid in O(N); a check advects the liquid with its own flux and books |α_l + Σα − 1|. With one phase the model is bit for bit that of MP3 and MP4 (tables, histories, lines and field files of the bubble column, a boiling case and a turbulent pipe identical to the MP4 binary), and `[two_fluid.gas]` stays as the shorthand. A gas–oil–water column holds the drag balance of each phase to 0.3 %; two velocity groups of air bubbles (3 and 7 mm) in the Wang pipe put the small bubbles at the wall and the large ones in the core, and a pipe with water, air and steam bubbles runs isothermal ([gallery 375](docs/gallery/multiphase.md#n-phase-two-fluid), [recipe 375](docs/recipes/multiphase.md#n-phase-two-fluid)). Drag between dispersed phases, a second liquid and boiling with a second dispersed phase are later cards.

### Conjugate heat transfer and meshes

- **Intermediate results of conjugate cases.** A `.result_N` request in a steady run with solid regions aborted the run with CASE005 when `output.derived` asked for the wall heat flux: it wrote the fluid view, without the temperature. It now writes the full mesh with the temperature, as the final output.
- **Inverted Gmsh elements get a warning.** `foehn mesh` and the case reader turned Gmsh cells whose nodes are in inverted order (a negative volume) outward without a word; they now say how many cells of which kinds were turned, so a wrong element orientation of the mesh generator shows.
- **Periodic conjugate heat transfer.** Periodic pairs may now cut through solid regions: a pair whose faces meet the same solid on both sides carries the temperature across, and a pair between two fluids takes its own mass-flow drive (before: ENE006 and REG006). Several fluids each take their own `mass_flow` and their own pressure level. A fluid's pair takes `[boundary.<name>.energy] periodic = "heat-flux"` with `bulk_temperature`: the temperature rises by Δ = Q/(ṁ c_p) across the pair, Q the heat the walls and the conduction interfaces put into that fluid, and the bulk temperature on the pair fixes the level (the thermally developed flow of Patankar, Liu and Sparrow 1977, D109 (1)). Two fluids at two bulk temperatures exchange heat through a solid with no inlet or outlet at all. New cases `cht_concentric_pipes_periodic` (two concentric pipes with an air gap on an axisymmetric wedge, three fluids and three solids: 28.733 W/m against the exact 28.73 W/m), `cht_channel_walls_periodic` (Nu 8.26 against 140/17 = 8.24) and `cht_two_fluids_periodic`.
- **Axisymmetric wedge meshes keep their cell zones.** `[mesh.generate] wedge` put every cell in the first zone, so the solid regions of a conjugate case on a wedge were empty; a region whose zones hold no cell is now refused (REG002).
- **Backflow at an energy outlet.** At a static-pressure outlet with backflow, the zero-gradient temperature let the energy equation run away in conjugate cases. The flow that enters now takes the outlet's `temperature` (`[boundary.<outlet>.energy] temperature = ...`), or the lagged cell value without one. Any other energy key at an outlet is refused (THM003).

### Radiation

- **Thermal radiation across gas gaps in conjugate cases (R1b).** `[radiation] regions = [...]` makes any set of fluid regions radiate. The Monte Carlo bundles of R1a run on these regions, and the faces to every other region are grey diffuse walls at the face temperature with the new material key `emissivity`. The gas is transparent or absorbs with the new key `absorption_coefficient` (1/m). Every `interval` energy solves a call goes into a running mean, and the mean enters the energy rows as linearised sources (the emission implicit), with the wall powers in the solid cells behind the walls. The ledger books the term `thermal radiation`, and `result.json` reports the net power of every wall group (`radiation`). A steady run stops only when the mean wall powers have also settled and their balance closes (`[radiation] tolerance`, `balance`); the mean holds the absorbed powers, the emission comes exactly from the temperatures of each solve. Bundles now wrap through periodic faces, so one periodic module radiates like the infinitely long device; before, a bundle that reached a periodic face was lost. New case `cht_concentric_pipes_radiation_periodic` (radiation across the air gap of two concentric pipes: 44.233 W/m against the exact 44.226 W/m, up from 28.73 W/m without radiation). New code RAD001.
- **Line-by-line reference of gas radiation (RA3, part 1).** New tool `radiation.lbl` (`foehn call radiation.lbl --input <file>.json`, case files with `[lbl]`): absorption coefficients summed line by line with Voigt profiles (Weideman's rational Faddeeva function near the centre, the Laplace continued fraction away from it) on a fine wavenumber grid, from line lists in the 160-character HITRAN/HITEMP format with the TIPS partition sums, or from open synthetic line lists. Two grids keep the wings cheap and the line centres exact. On top: the exact line-by-line slab of homogeneous layers between black walls (exponential integrals per wavenumber), and spectral Monte Carlo in slabs and in boxes of cells (one wavenumber per bundle, grey and mirror walls, the Amanatides–Woo voxel walk), bitwise the same on any number of threads. It is the reference of the coming WSGG, FSCK and SLW models and the generator of our own tables; the HITEMP and HITRAN data stay out of the repository. Checked against the Elsasser band, the Ladenburg–Reiche equivalent width, the grey slab and cube, and the exact line-by-line slab (Monte Carlo within 2.5 standard errors). New cases `radiation/lbl_synthetic_slab.toml` and `radiation/lbl_synthetic_box.toml`, code RAD010.
- **Cost control of coupled radiation (RA1).** `[radiation] error` sets the bundles of each radiation call from a target standard error of the running mean (within `min_bundles` and `max_bundles`); `max_interval` makes a call only when the power the cells and walls emit has moved by more than that error since the last call (or by `change`), and after `max_interval` energy solves in any case, with the source frozen and its emission linearised in between; the running mean starts again when the field has moved by more than the noise of one call. New key `surroundings.<boundary>`: an inlet or outlet looks into black surroundings at that temperature (a hot plenum) instead of 0 K. The ledger books what radiation takes out through each opening and fixed-temperature wall as a boundary row `thermal radiation`. `result.json` `radiation` adds `mean_error`, `bundles_total`, `interval`, `seconds` and `share`. New exact solution `foehncraft_radiation::exact::slab_conduction_radiation` (grey slab with conduction and radiation); the coupled slab matches it to 0.15 % with 17 calls. New case `cht_honeycomb_channel_radiation` (one honeycomb store channel charged with hot air for 20 minutes, radiation 2.8 % of the run time). Without the new keys the coupling runs as before.
- **k-distributions, FSCK slab and own WSGG fit (RA3, part 2).** The tool `radiation.lbl` turns line-by-line spectra into the quantities of the band models: `[lbl.kdist]` writes k-distribution tables k(T_p, φ; g) on a two-panel Gauss–Legendre quadrature in g; `[lbl.slab] fsck` solves the slab with the full-spectrum correlated-k method (stretching factors of a reference state) by the same exact solver as the line-by-line slab and reports its error; `[lbl.wsgg]` fits our own WSGG coefficients (grey gases and polynomial weights a_j(T), relative least squares and Nelder–Mead) to line-by-line total emissivities and solves the fitted model in the slab. On the synthetic slab of gallery 383 FSCK is 6 to 10 % and the four-gas fit 16 to 21 % below the exact wall fluxes, the correlation error that RA4 addresses. New case `radiation/lbl_synthetic_fsck_wsgg.toml`.
- **SLW model and ALBDF tables from line-by-line spectra (RA4 groundwork).** The tool `radiation.lbl` has two new options. `[lbl.albdf]` writes the absorption-line blackbody distribution function F(C; φ, T_b) of every state, the SLW tables, from our own spectra. `[lbl.slab] slw` solves the slab with the rank-correlated SLW model (log-spaced supplemental cross sections plus a transparent gas) using the same exact slab solver, reports its error against line by line, and with `convergence` sweeps the number of grey gases. On the synthetic slab of gallery 383, SLW with 10 grey gases is 4.8 % and 9.1 % below the exact wall fluxes, and from 7 gases on it is within 1 % of FSCK. In isothermal slabs it converges to line by line. DATA_SOURCES.md has a new section 3m for the non-grey benchmarks (Bordbar 2014, Goutière 2000, Coelho 2002), with all entries still to verify. New case `radiation/lbl_synthetic_slw.toml`.
- **FSCK and SLW look-up tables from line-by-line spectra (RA4, part 1).** The tool `radiation.lbl` has a new key `[[lbl.table]]`. It builds an FSCK table (two-panel Gauss–Legendre in g) or a rank-correlated SLW table (log-spaced cross sections) over a grid of gas temperatures and mole fractions, from our own spectra. Each table holds the k-distribution at the reference temperature, the stretching factors of the reference spectrum and the band fraction, and is written as JSON in the format `foehncraft-kdist-table-1`. The new module `kdist_table` reads the tables, ending in errors and never in panics, and looks them up: linearly in the mole fractions, log-linearly in the temperature, and with clamped states counted. On the synthetic slab, the tables add 0.14 to 0.18 % to the wall flux error of the direct FSCK and SLW models, with no clamped look-up. New case `radiation/lbl_synthetic_tables.toml`. The use in the flow solver follows with RA2.

### Learning doorway

- **Field inversion without an adjoint (D167, part 1).** The new Python module `foehncraft.inversion` finds a model-correction field (D104) from measurements by ensemble Kalman inversion: `eki` (perturbed observations, the NumPy Philox generator keyed by the seed, the seed and the whole history in the result) and `RandomField` (Karhunen–Loève modes of a squared-exponential covariance on the cells of a region, one correlation length per axis, tapered edge). The members run as flow sessions (D105) from a converged snapshot. Example `examples/python/inversion_backstep_sst.py`: β of k-ω SST on the backward-facing step from the C_f, C_p and velocity profiles of Driver & Seegmiller. It uses the conditioning of L37: `condition` shields the wall layer, `bounded_exp` keeps β between 0.4 and 2.5, and `balanced_noise` weighs C_f, C_p and the profiles equally. The misfit of C_f falls from 2.62 to 1.70, that of C_p from 0.98 to 0.58 and that of the profiles from 2.65 to 1.85, and reattachment moves from 6.76 H to 6.01 H (experiment 6.26 H). β is about 2 in the separated shear layer. `--no-condition` gives the plain inversion: its β runs from 0.08 to 4.5 in a thin wall layer.
- **Model-correction fields (D104, part 1).** The new table `[corrections]` takes `production`, a per-cell multiplier β on the production of k (k-ω SST and the k-ε family; in k-ε-ζ-f and the elliptic-blending model also the P_k/k term of the ζ equation; the production that a wall treatment blends in is multiplied as a whole). It also takes added sources `k`, `omega` or `epsilon` per unit mass, split by sign into the rows, and `momentum` in N/m³, added to the body force. Each is a number or an expression of x, y, z, or a cell field (`beta`, `source_k`, `source_omega` or `source_epsilon`, `source_momentum_x`, `_y`, `_z`) of a VTKHDF file given by `file`. A flow session (D105) reads and sets the same fields as arrays. The correction acts inside the step as right-hand-side terms; no model runs inside the solver. β = 1 changes no bit, an expression and the same array set through a session give the same bits, and a momentum correction is the same as a body force expression (tests). New code COR001. New case `flow/diffuser_sst_corrected.toml`: the Buice–Eaton diffuser with β lowered by up to 30 % in the widening.
- **The stepping API (D105, part 1).** A flow session holds the solver of a case in memory between calls, with its mesh, models and multigrid built once. New tools `session.open`, `info`, `advance`, `get`, `set`, `snapshot`, `restore`, `close` and `list`, and the Python class `foehncraft.Session` on top of them. `advance` takes n outer iterations (steady) or n time steps (transient, with an optional Δt per call). `get` and `set` read and write the cell fields as arrays: velocity, pressure, k and ω or ε, the scalars and the temperature (ν_t, cell centres and volumes read-only). A new velocity gets the face fluxes of its interpolation. Snapshots hold what a restart file holds, so advancing again from a restored snapshot gives bit-identical fields, which a contract test checks. Sessions write no files and live on the thread that opened them. Cases with sweeps, ranks, solid regions, sprays, chemistry, radiation, two-phase models, moving meshes, schedules, analytic solutions, restart files or an adaptive time step are refused for now with the new code SES001 (SES002 to SES004 for unknown sessions, fields and snapshots). New case `flow/session_cavity_teacher.toml`, the example `examples/python/session_solver_as_teacher.py` (the solver as teacher of a stand-in surrogate) and the call script `tools/session_cavity_stepping.jsonl`.
- **Training-data export (D106, part 1).** The new tool `post.dataset` writes a run as one learning sample, an HDF5 file in the format `foehncraft.dataset`: cell centres and volumes, the cell fields (vectors as (cells, 3)), the face graph (owner and neighbour of the interior faces, area vectors, face centres, centre distances), the boundary faces with their patch, and the provenance of the run and its fidelity (the mesh level) as attributes. The Python module `foehncraft.dataset` exports a single run (`export_run`) or every finished variant of a study (`export_study`) with the manifest `dataset.json` and the table `dataset.parquet` (`dataset.csv` without pyarrow), optionally with the invariant features and derived fields of `post.derive` first, and reads a sample back as NumPy arrays (`read`, needs h5py). New code DATA001 and the example `examples/python/dataset_cavity_study.py`.

### Downloads, install and documents

- **A hero picture for the design-number README case.** The spray-cooler example of the README and of gallery 316 shows the air temperature as colour contours with the droplet streams, and a magnified view of the start of the upper spray with the single droplets; the plot script `tools/plot/spray_cooler.py` draws both figures. No engine change.
- Shared install on Linux (`tools/install-shared.sh`): the default folder is the suite folder `/opt/foehncraft/<Title>` (earlier installs below `/opt/<Title>` stay usable with `--prefix`), and the script sets who may read the install itself, whatever the umask of the one who runs it: every user (folders 755, files 644, the default), one group (`--group`, 750/640) or your own octal modes (`--dir-mode`, `--file-mode`). Modes any user could write are refused.

## 1.4.0 (2026-11-28) – two-fluid bubbly flow and wall boiling, phase change in the VOF, Kraxn

**In one paragraph.** Foehncraft 1.4.0 follows 1.3.0 of the same morning. Multiphase flow takes three steps of L3: the two-fluid (Euler–Euler) model of a dispersed gas in a liquid with Ishii–Zuber drag, Tomiyama lift, wall lubrication, turbulent dispersion and bubble-induced viscosity (MP3), subcooled wall boiling on top of it after Kurul & Podowski (MP4), and evaporation and condensation at the interface of the volume of fluid with the energy equation (MP2). Drops in a spray can bounce and separate (Post and Abraham) and meet in collision cells of their own, which brings the ECN Spray G G1 drop size 15 mm from the tip to 10.8 µm (measured 7 to 10). The radiation walk is about 2.3 times faster per bundle on tetrahedral furnace meshes. Every release now carries a Linux ARM build and Kraxn, the installer of FoehnCraft, MurmelCraft and KoflCraft, and the README starts its Install section with "Quick install with Kraxn".

### Upgrading from 1.3

- Case files of 1.3 read unchanged; the new tables (`[two_fluid]`, `[two_fluid.boiling]`, `[vof.phase_change]`, energy keys of the `[vof]` phases, `outcomes` and `cell` of `[spray.collision]`) are optional.
- Spray runs that use `[spray.collision]` keep their 1.3 behaviour unless they set `outcomes` or `cell`; ECN Spray G G1 now uses both, so its numbers change.
- The known limits of 1.1.0 stand. The verification manual was not regenerated for this release; the status page is current.

### All changes

### Multiphase

- **Two-fluid (Euler–Euler) model for bubbly flow (L3 stage MP3, D352 to D356).** `[two_fluid]` adds a dispersed gas of one bubble size to the liquid of `[fluid]`: one momentum equation per phase, one pressure from the volume continuity of both, in the shared CPU/GPU kernels. Forces: Ishii–Zuber drag, implicit between the phases by partial elimination; Tomiyama lift with near-wall damping (Shaver & Podowski); Hosokawa wall lubrication; Burns turbulent dispersion, implicit in the gas fraction, with a grid-scale limit in nearly empty cells; Sato bubble-induced viscosity. Fields `volume_fraction` (α_g) and `gas_velocity_x/y/z`; line files gain `alpha_gas`, `u_gas`, `v_gas`, `w_gas`. A uniform bubble column gives the drag-balance slip to four digits and converges in two outer iterations per step; bubbly up-flow in a 57 mm pipe puts the wall peak where Wang et al. (1987) measured it and the core within 3 % at j_G = 0.4 m/s (39 % low at 0.1), with peaks about twice as high as measured. The mass check of a two-fluid run is the boundary volume account of both phases. New cases `two_fluid_column`, `bubbly_pipe_wang_jg01`, `bubbly_pipe_wang_jg04`, study `examples/studies/bubbly_pipe`, tool `tools/plot/two_fluid.py`. Gallery and recipe 368.
- **Subcooled wall boiling in the two-fluid model (L3 stage MP4, D357 to D359).** `[two_fluid.boiling]` heats walls with a given flux and splits it after Kurul & Podowski (1991) into convection, quenching and evaporation, the wall temperature of each face the root of the split (Lemmert–Chawla sites, Tolubinsky–Kostanchuk departure diameter, Cole frequency, Del Valle–Kenning quenching, the liquid temperature at y⁺ = 250). The liquid and the vapour each solve an energy equation, so the vapour can superheat; above a near-wall void of 0.9 a growing dry part of the wall heats the vapour (Yoon et al. 2017). In the bulk the bubbles condense or grow through two interface resistances (Ranz–Marshall, Nu = 2 inside), all exchange terms implicit, with the bubble size following the subcooling. Saturation state and steam by IAPWS-IF97. Against the void of Bartolomei et al. (1982), 12 mm tube heated over 1.5 m, the 14.7 MPa cases lie within the measured ±0.04 (mean deviations 0.021 to 0.039) and B-5 at 6.8 MPa too (0.034); B-7 boils at the measured onset but its void is low before saturation (0.071); B-9 (2 MW/m²) leaves the bubbly regime and diverges, so it has no case file. The enthalpy leaving the tube matches the wall heat within 1.3 %. A vapour fraction above 0.95 condenses at once (no annular regime yet). New fields `liquid_temperature`, `vapour_temperature`, `bubble_diameter`, `vapour_generation`, new `two_fluid.csv` columns of the wall heat, the vapour made and the enthalpy out, which is now flushed with every row. New cases `boiling_pipe_bartolomei_b5`, `_b7`, `_b11`, `_b12`, `_b13`, study `examples/studies/boiling_pipe` with the measured points, `tools/plot/two_fluid.py boiling`. Gallery and recipe 373.
- **Evaporation and boiling in the volume of fluid (L3 stage MP2, D351).** A `[vof]` case now takes `[energy]`: each phase gives `specific_heat` and `conductivity`, and the mixture enters the energy equation (ρ c_p per cell, the conductivity in series). `[vof.phase_change]` adds evaporation and condensation by the energy of the interface: the interface cells are held at T_sat, the heat they take gives the rate, and the continuity takes the volume the vapour needs (T_sat and h_lv given, or IAPWS-IF97 at `pressure` for water). Water at 1 atm against exact solutions: the Stefan problem within 1.1 %, the sucking problem within 1.8 %, Scriven's bubble on the new sphere-sector mesh within 3.2 %; film boiling on a hot wall 14 % below Berenson's Nusselt number. `vof.csv` gains `evaporated`, `phase_rate` and `interface_cells`, the field output `phase_change_rate`. The volume account of the run checks the boundary volume flow against the volume made, and BC017 no longer warns when a phase change drives the flow. New cases `vof_stefan`, `vof_sucking`, `vof_scriven`, `vof_film_boiling`, tool `tools/plot/vof_phase_change.py`. Gallery and recipe 358.
- **General multiphase: plan for any number of phases and several bubble sizes per phase (no code).** New page `docs/assessments/general-multiphase-n-phases.md`: phase-field DNS of drops and bubbles (Roccon and co-workers), N-phase interface-resolving and Euler-Euler methods, size groups and moment methods, with sources. The maintainer's decisions D373 to D376 set the order: an N-phase core (MP5) after MP3 and MP4 with the two-phase rows unchanged, size groups with velocity groups as phases (MP6), moments (MP7), free surfaces and dispersed phases in one model (MP8). Recorded under L3 in `docs/requirements.md`.
- **General multiphase plan checked against MP3 (docs).** `docs/assessments/general-multiphase-n-phases.md` section 4.2 now follows the MP3 two-fluid code. The N-phase core widens MP3's exact 2 × 2 drag elimination per cell to N × N. The continuous phase stays the remainder of the phase fractions so that two phases stay bit for bit (D373), and its own advection becomes a check.

### Lagrangian sprays

- **Drops can bounce (D378).** `[spray.collision] outcomes = "post"` adds the outcomes of Post and Abraham (2002) to the drop collisions: bouncing below the Weber number of Estrade et al. (1999) and reflexive separation above that of Ashgriz and Poo (1990), in front of O'Rourke's coalescence and grazing. ECN Spray G G1 uses it: drops 15 mm from the tip 13.0 µm (was 14.5; measured 7 to 10), liquid lead +4 % at 0.8 ms (was +9 %). Gallery and recipe 363.
- **Collision cells of their own (D379).** `[spray.collision] cell = <edge in m>` lets the drops meet in cubes turned and shifted at random every step (Hou and Schmidt 2006) instead of the gas cells. ECN Spray G G1 uses cubes of 0.6 mm: drops 15 mm from the tip 10.8 µm (was 13.0; measured 7 to 10), liquid at 0.3 ms -1 % (was +20 %), at 0.8 ms +10 % (was +4 %). Smaller cubes merge more; the size dependence is an open gap. The Post outcomes are now D378 (were D349, a number already taken). Gallery and recipe 369.

### Radiation

- **Radiation walk about 2.3 times faster per bundle on tetrahedral furnace meshes (RA0).** Two steps. (1) The tetrahedron walk of `foehncraft_kernels::walk` evaluates the distance of the current point only for the faces the target lies behind (new `walk::side`) and wraps edge indices without integer division: bitwise the same results, 16 % faster. (2) A cell that is convex with planar faces is now crossed by the planes of its faces, with no tetrahedra: `Locator` stores the plane of every face and a convex flag per cell (checked to 1e-9 of the cell size, the apex inside every plane also checks the orientation), the walk uses them through `WalkMesh::plane` and `convex`, and cells that are warped or not convex keep the tetrahedron walk (the two meet at the faces, so every mixed mesh works). The tetrahedron state of a walk is found only when a tetrahedron step or the end of a walk needs it. On the box furnace the time per bundle on 4 threads falls from 25.3 to 10.7 µs (112k tetrahedra) and from 80 to 37 µs (858k tetrahedra); the tallies differ from the tetrahedron walk by round-off (29 of 20 412 wall faces, at most 3e-6 W), the energy account still closes. The plane arrays go to the GPU with the other walk arrays (`TransportArgs::plane`, `convex`), so CPU and GPU use the same walk. `Locator::set_plane_walk(false)` or the environment variable `FOEHN_NO_PLANE_WALK` returns to the tetrahedron walk for checks. New test `the_plane_walk_gives_the_chords_of_the_tetrahedron_walk` on tetrahedral, hexahedral, polyhedral and mixed meshes.
- **Advanced radiation models: upgrade path for accuracy and speed (plan, no code).** New page `docs/assessments/radiation-advanced-models-path.md` with stages RA0 to RA11 after the grey Monte Carlo kernel of R1a: speed on real meshes first (the layered 2.1 M-cell furnace costs about 100 times more per bundle than the coarse mesh), coupling with cost control, WSGG with current coefficient sets, an own line-by-line reference from HITEMP, FSCK and SLW, scattering, soot and particles, non-grey and specular walls, variance reduction, P1 and FV-DOM as options, GPU wavefront scheduling with graphics benchmarks, and turbulence–radiation interaction; gains per stage, validation cases with open data and questions D366 to D372.

### Downloads, install and documents

- **Quick install with Kraxn in the README.** The Install section starts with downloading and starting Kraxn, the installer of FoehnCraft, MurmelCraft and KoflCraft (one file per system that needs nothing else on the computer, with the macOS and Windows first-start steps for unsigned programs), and choosing what to install: the programs, FoehnCraft's Python with Gmsh, the examples, the AI assistants' MCP servers and, if you want, the build environment.
- **Linux ARM programs and Kraxn in each release.** Releases now carry a Linux aarch64 (64-bit ARM) build for glibc 2.28 or newer. Beside it they carry the `kraxn-*` files from MurmelCraft's latest release: Kraxn installs FoehnCraft, MurmelCraft and KoflCraft from a window or in text mode.
- **Shared Linux install: ARM archives and a safer PATH switch.** `tools/install-shared.sh` now downloads the archive for the machine it runs on: `linux-x86_64`, or `linux-aarch64` on 64-bit ARM. The `env.sh` it writes takes the other versions off PATH by looping over PATH's parts, as Kraxn's does. Before, it used a glob, which zsh stopped at when no version had a venv, and it read a PATH folder with `*`, `?` or `[` in its name as a pattern.
- **Connect an AI assistant in the README.** How to connect Claude Code,
  ChatGPT (through Codex), Gemini CLI, Claude Desktop and other MCP hosts
  to `foehn mcp`, with the project folder, the roots and the action table;
  the full guide stays in docs/agents.md.

## 1.3.0 (2026-11-28) – turbulent flames, boiler circuits at the walls, cut bodies in full, injector devices, release downloads

**In one paragraph.** Foehncraft 1.3.0 takes several modules of 1.1 a stage further. Reacting flows become turbulent: the eddy dissipation concept burns the fine structures of each cell with the stiff chemistry of SF2, and the eddy dissipation model is the fallback for global mechanisms (SF3). The water and steam circuits of SF7b now sit behind the walls of a steady flow and exchange heat with it until both agree (SF7c). Immersed cut bodies get wall functions with the exact wall distance, conjugate heat transfer into a solid region, boundary conditions on the patches of an STL and turning walls, and refinement near the body with hanging-node faces (L13 stages 2c to 2f). A multi-hole injector is described the way it is mounted and drawn with the spray, and the KH-ACT children have the Kelvin–Helmholtz size, which brings the ECN Spray G liquid penetration from 25 % to 8 % above the measurement at 1.2 ms. With the energy equation the wall heat flux, the heat transfer coefficient and the Nusselt number are derived fields. A re-read, a schedule entry or `run.set` no longer drops inlet conditions. Every release now carries programs for macOS, Linux (glibc 2.28 or newer) and Windows, with a script for a shared install under `/opt`. The maintainer's choices on the reacting flow survey (D360 to D365) set the next steps.

### Upgrading from 1.2

- Case files of 1.2 read unchanged; the new keys (`[chemistry] interaction`, `[circuits]`, `[immersed.cut] wall_sample`, `[immersed.refine]`, body `patches`, `omega`, `invert`, shape `plane`, `[[spray.device]]`, `device` and `hole` of an `[[injector]]`, `[output.reference] length`) are optional.
- Spray runs with the KH-ACT breakup give smaller drops than in 1.2; `spray_g_g1.toml` and its grid variants run at 1 µs during the injection (2 µs after 0.9 ms), `spray_a_distortion.toml` at 0.5 µs.
- Turbulent cases on cut bodies take the wall distance and the wall function sample from the body now (`wall_sample` on by default), so their results change.
- Restart files keep the wall coefficients of the scalars (format version unchanged); `foehn post derive` refuses an older restart file with a hint to run one more iteration. `foehn post derive` without `--fields`, and an empty `[output] derived`, write every field the case allows.
- The Linux programs of 1.3.0 need glibc 2.28 (those of 1.2.0 needed 2.39).
- The known limits of 1.1.0 stand. The verification manual was not regenerated for this release; the status page is current.

### All changes

### Lagrangian sprays and injector devices

- **Injector devices: multi-hole injectors described by their mounting and holes (ID1, D340 to D342, D346).** `[[spray.device]]` (also in the injector file as `[[device]]`) gives an injector as mounted: `mount` (the tip), `axis`, a `reference` for the zero of the azimuth and `clocking`; its holes are `[[device.hole]]` (polar angle from the axis, azimuth, exit radius, setback) or rings of equal holes, `[[device.pattern]]`. An `[[injector]]` may name `device` and `hole` instead of giving `position` and `direction`; `hole = "all"` makes one injector per hole (`<name>/<hole>`), `offset` nudges the start. Injector files without a device read exactly as before; an injector that names a hole and keeps its own position and direction is checked against the hole (warning SPR010). New tool `spray.devices` prints the frame, the holes and the injectors without a run. Case `spray_multihole_device` (a five-hole nozzle tilted 20°), gallery and recipe 341.
- **Injector devices drawn with the spray (ID2, ID3, D343 to D345).** A `[[spray.device]]` may carry a surface: `geometry = "standard-gasoline"` or `"standard-diesel"` (two tips of our own, drawn from published sizes by `tools/data/injector_standard.py`, in `assets/injectors/` with a README; a standard tip without holes of its own brings its default holes, 8 at 37° and 7 at 77.5°) or `"stl"` with `file`, `scale` and, for a file drawn in another frame, `stl_origin`, `stl_axis`, `stl_reference`. Each run with a device writes `spray/devices.vtu` once (the placed surface, one line per hole along its axis, the cone of each injector) and lists it in `series.json` under the new key `static` (format version unchanged); `result.json` gets `spray.devices` with the frame and every hole. A user STL is checked (turned-over, degenerate, duplicate triangles: SPR010, not repaired). New tool `spray.place` writes the placed device without a run. The device is a picture, not a wall (D344). `spray_g_device_injectors.toml` gives the Spray G injector as a device on the standard gasoline tip; gallery and recipe 343.
- **KH-ACT children have the Kelvin-Helmholtz size (D348).** The children that the nozzle turbulence or the cavitation strips off a blob now have the KH radius B₀Λ, like the aerodynamic ones (Som and Aggarwal 2010, eq. 1); before they had the turbulence length scale or the cavity radius (49 µm on Spray G). ECN Spray G G1: liquid penetration +8 % and vapour −1 % at 1.2 ms (was +25 % and +17 %), Sauter mean diameter at 15 mm 14.5 µm (was 18; measured 7 to 10), a new early lead of +23 % at 0.3 ms. The finer drops need a smaller time step: `spray_g_g1.toml` and its grid variants run at 1 µs, `spray_a_distortion.toml` at 0.5 µs (both diverged at 2 µs). Gallery and recipe 344; gallery 318 rerun (50.3 mm, 1.7 µm).
- **Spray G G1 steps up the time step after the injection.** `spray_g_g1.toml` runs at 1 µs while the injector delivers and at 2 µs from 0.9 ms on (`[[schedule]]`; the injection ends at 0.787 ms), and writes `restart_000900.h5` there, so the late spray can be rerun from it in about 2 minutes. From that restart the 2 µs run gives the same penetrations as the run at 1 µs throughout and the liquid mass within 0.2 % (gallery and recipe 344).
- **Injector devices stay a picture.** The wall stage ID4 of the device
  plan (D344 `role = "wall"`) is dropped by the maintainer: a user models
  the tip in the geometry when it must be a wall. MurmelCraft draws
  `static.devices` under the parcels (MurmelCraft PR #130, ID2m).

### Reacting flows and the steam furnace

- **Survey of reacting flow models after ECFM-3Z (D360 to D365 proposed).** New page `docs/assessments/reacting-flow-models-survey.md`: tabulated flamelets, detailed chemistry per cell with clustering, EDC and PaSR, transported PDF and CMC, premixed-front models and machine learning, with published evidence (ECN Spray A ignition delay and lift-off, Sandia flames, jet in hot coflow, a MILD furnace, hydrogen and ammonia), cost and fuel flexibility, compared with SF2 and SF3 and the steam furnace plan. Model choices are asked one at a time; coding waits for the maintainer's go.
- **Turbulent flames with the eddy dissipation concept and the eddy dissipation model (steam furnace stage SF3, D349).** `[chemistry] interaction = "edc"` gives every hot cell of a RANS flow its fine structures (γ* = (C_γ (ν ε/k²)^¼)², τ* = C_τ (ν/ε)^½, Magnussen 2005 constants 2.1377 and 0.4083; `edc.version = "1981"` takes γ_λ³) and burns them over τ* with the stiff integrator of SF2; the mean rate is ρ κ (Y* − Y), κ = γ*/(τ* (1 − γ*)), γ* held at `edc.max_fine_fraction` (0.75). `interaction = "edm"` is the eddy dissipation model of Magnussen & Hjertager (1977) as the fallback (A = 4, B = 0.5, capped by the Arrhenius rate; mechanisms whose reactions run one way; a reaction and its exact reverse, such as the CO oxidation and CO₂ dissociation of Westbrook & Dryer, are capped by mixing as a pair). Steady and transient: transient steps take the exact increment (1 − e^(−κΔt))(Y* − Y), which conserves every element; steady runs renew the rates every `update_every` outer iterations, relax the rate at the current state with `relaxation`, put the sinks on the diagonal of the species rows and give the energy a heat release linear in the species, taken with the mass fractions of each energy refresh. The chemistry kernel and its GPU entry take a residence time per cell. New fields `heat_release_rate`, `fine_structure_fraction`, `fine_structure_time`; `chemistry.csv` gains the failed cells, the cells at the guard and the range of τ*; new warning CHM004 (fine-structure reactor failed in some cells); CHM003 now refuses a turbulence model without an interaction, an interaction without one, and steady laminar cases. New cases `jet_flame_edc_jl4.toml` and `jet_flame_edm_wd2.toml` (the piloted methane jet flame with the geometry and inlets of Sandia Flame D, Barlow & Frank 1998), plot `tools/plot/jet_flame_fields.py`; gallery and recipe 351.
- **Reacting flow model choices (D360 to D365).** The maintainer's answers on the reacting flow survey: flamelet tables (FGM/FPV) next after SF3 EDC, with hydrogen and ammonia from the start and dense storage first; PaSR, local EDC constants and cell clustering as SF3 additions; reacting ECN Spray A with detailed chemistry per cell and UFPV side by side; stochastic fields and then CMC as reference models. Coding of each stage waits for the maintainer's go.
- **Water and steam circuits behind the walls (steam furnace SF7c, D350).** `[circuits]` couples a boiler circuit of SF7b to the wall boundaries of a steady flow with the energy equation. Each face takes the water side of its tube segment as an implicit Robin condition (U from the inner heat transfer coefficient, the tube metal and fouling). The circuit is solved again every few outer iterations from the wall heats until both agree, and the ledger pairs the wall heat with the circuit's own account. Outputs `circuit.csv` and `circuit/` (result, profiles, every mapped face). A slab on a water tube matches an independent march of the heat balance to 1.2·10⁻⁴ K. In a convective evaporator pass, two water walls share one drum loop (steam 0.142 kg/s, the hotter bank takes 125 kW and 11.2 kg/s). Codes CIR005, CIR006. Gallery and recipe 356.

### Immersed walls: cut bodies

- **Wall functions on cut bodies (L13 stage 2c).** A turbulent case with wall functions now runs on cut bodies: every cut and merged wall cell takes the exact distance of its centroid to the body, the wall function takes its velocity from the cell one layer out along the wall normal (`[immersed.cut] wall_sample`, default on), the cut wall faces carry the wall shear stress without a non-orthogonal correction, and LIM011 lists the y⁺ range of every body. New body shape `plane` (a half-space with `centre` and `normal`). The wall distance of the turbulence models takes the exact distance to cut bodies too. A plate tilted by 2° against the mesh gets C_f within 7 % of White's correlation from s = 0.5 on (gallery 357).
- **Conjugate heat transfer through cut cells (L13 stage 2d).** A cut body named as the zone of a solid region (`[regions.<name>] kind = "solid", zones = ["<body>"]`) keeps the inside of every cut cell as a cell of the solid region; the cut faces between the two parts become the region interface with the series conductance of the energy equation. Concentric-cylinder conduction converges at second order (1.97 to 2.17) for conductivity ratios 9, 90 and 900, and the heat balance closes to round-off (gallery 359). A solid thinner than about two cells is refused with IMM205, which points to the thin wall of D189.
- **Conditions on cut bodies (L13 stage 2e).** `patches` on an STL body turns the solids of an ASCII file, or the attribute tags of a binary file, into boundaries `<body>-<patch>` with any condition (inlets, outlets, walls). `omega` turns the wall of a cut body about its axis and reports the torque in the boundary summary. `invert` keeps the fluid inside a cylinder, sphere or box. Taylor–Couette flow with both cylinders cut out of a box mesh converges at second order in the velocity, with the torque within 0.23 % on 176 cells across; a cylinder blows through a slot in the Re 20 channel (gallery 360).
- **Near-body refinement with hanging-node faces (L13 stage 2f).** `[immersed.refine]` halves the hexahedra near the immersed bodies up to `levels` times before the cut (`layers` cells per level, or `distance` in metres), 2:1 balanced across faces, edges and corners, deterministic and serial; the faces between levels carry the hanging nodes, planar meshes are refined in their plane, other cell types are kept whole, and the IMM206 note gives the cells per level and the quality. Volume and boundary area are kept to round-off, also on perturbed meshes; a manufactured conduction solution stays second order across the hanging faces, and the Schäfer–Turek cylinder on a D/10 box mesh refined to D/40 near it reaches the lift of the uniform D/40 mesh with a seventh of its cells (gallery 361).

### Energy and heat transfer

- **Wall heat flux, heat transfer coefficient and Nusselt number as derived fields (stage 7, D72).** Three new names for `[output] derived` and `foehn post derive` with the energy equation, on the boundary blocks: `wall-heat-flux` writes `wall_heat_flux` q_w (W/m², the heat conducted from the wall into the fluid, the sign of `heat_flux` in `[boundary.<name>.energy]`, with the thermal wall function of a turbulent flow) and `wall_temperature`; `heat-transfer-coefficient` writes `heat_transfer_coefficient` h = q_w/(T_w − T_P) with the temperature of the wall cell as the reference (k/d_n on a laminar wall, the wall-function coefficient on a turbulent one); `nusselt-number` writes `nusselt_number` = h L/k(T_w) with the new key `[output.reference] length`. `WallExchange::heat` is now filled. Restart files keep the boundary coefficients of the scalars (`scalar_wall_a_<name>`, `scalar_wall_b_<name>`, `scalar_wall_gamma_<name>`, format version unchanged), so post derive writes the run's file byte for byte; an older restart file is refused with a hint to run one more iteration. `foehn post derive` without `--fields` and an empty `[output] derived` now writes every field the case allows (before, a laminar case failed on the turbulence fields). New case `plate_heated_laminar.toml` (laminar flat plate, Nu_x within 1 % of the similarity solution of Pohlhausen 1921, `tools/verification/pohlhausen.py`), plot `tools/plot/wall_heat.py`; gallery and recipe 346.

### Case files and run control

- **Setting changes keep the inlet conditions.** A re-read of the case file, a `[[schedule]]` entry and `run.set` of the control port now all keep the energy, scalar and species conditions of the boundaries through one shared step that the compiler checks for completeness; before, species inlet compositions (all three) and the energy and scalar conditions (`run.set`) were dropped and the inlet failed its validation. A changed species composition in a re-read file is reported as not applied.

### Downloads and install

- **Release downloads.** The new workflow Executables builds `foehn` (default features: HDF5, METIS, BLAKE3) for macOS (one universal build for Apple silicon and Intel, each half on its own runner), Linux x86-64 and Windows x86-64 and attaches them with `SHA256SUMS.txt` to the release; the Release workflow starts it after each release (D46), and it can be run by hand for an existing tag. A pull request that changes the workflow builds without uploading. The README's "Download a release" says which file to take and how to start the unsigned Mac program the first time.
- **Shared install on Linux.** `tools/install-shared.sh` installs a release (or, with `--build`, a source build) once for all users under `/opt/Foehncraft/<version>/`, with a Python virtual environment per version (gmsh, numpy, matplotlib, h5py; or the distribution's packages with `--python system`, never pip into the system Python), `env.sh`/`env.csh`, a module file for Environment Modules and Lmod, and the `current` default. Several versions stay side by side: users switch with `foehncraft-use 1.1.0` or `module load foehncraft/1.1.0`, the administrator moves the default with `--activate`. `--install-rust` puts a system-wide Rust under `/opt/Foehncraft/rust` for source builds, `--native` tunes them to the CPU. The install guide has the new section "Shared install on Linux", with a complete source build for Debian 13, and three more first-build problems (PEP 668 `externally-managed-environment`, Rust installed as root, `GLIBC not found`).
- **Linux release programs on older systems.** The Linux release build now runs in the manylinux_2_28 container and checks the glibc floor: the programs run on glibc 2.28 or newer (RHEL, Rocky and Alma 8 and 9, Debian 11 to 13, Ubuntu 20.04 and newer) instead of 2.39.

---

## 1.2.0 (2026-11-27) – spray collisions, turbulence taken by the drops, turbulence start-up fix

**In one paragraph.** Foehncraft 1.2.0 extends the Lagrangian sprays of 1.1.0: drops of two parcels now collide and coalesce or separate (NTC with O'Rourke, D331), and the drops can take their dispersion work out of the gas turbulence (D330, off by default). The ECN Spray G case G1 runs with collisions and has a grid orientation test. Two fixes reach every turbulent run: the extrapolated start of a BDF2 step no longer drives k, ε, ω or ζ towards zero (a ζ-f₀ jet into gas at rest diverged before), and the SST and k-ε constant overrides of `[turbulence.constants]` are accepted. The plan for injector and nozzle devices (D340 to D347) is written down; its coding follows.

### Upgrading from 1.1

- Case files of 1.1 read unchanged; the new keys `[spray.collision]`, `[spray.coupling] turbulence` and `[mesh.generate] grid_angle` are optional, and only the ECN Spray G case G1 switches collisions on.
- Transient turbulent runs whose extrapolated start dropped k, ε, ω or ζ below a tenth of the last value can give slightly different results; all other runs are unchanged.
- The known limits of 1.1.0 stand. The verification manual was not regenerated for this release; the status page is current.

### All changes

### Lagrangian sprays

- **Drop collisions.** `[spray.collision] model = "ntc"`: the drops of two parcels in one cell collide, sampled by the no-time-counter method of Schmidt and Rutland with O'Rourke's coalescence and grazing separation; counts in `spray.csv`. The ECN Spray G case G1 uses it: the liquid lead at 0.8 ms falls from 19 % to 12 %, the vapour lead from 17 % to 10 %.
- **The drops damp the gas turbulence (D330).** `[spray.coupling] turbulence = "dispersion-work"` takes the work the eddies of the dispersion do on the drops out of k, with the ε (or ω) term of KIVA-II (c_s = 1.5). Only the part of the drop's motion that follows its eddy is booked, so the term is never positive and free of the noise of the mean slip, which broke the first runs. `spray.csv` gets `gas_turbulence_w`, `result.json` `gas_turbulence_work`. Checks: drops born in turbulent gas take 0.88 of −2k times their mass from their first eddies; in a lumped cell k loses the booked work over ρV within 3 %. On ECN Spray G, measured before the collision model, it removes nearly all of the plume turbulence and the liquid runs further ahead of the measurement (33 % at 1.1 ms instead of 15 % on SST, 52 % instead of 30 % on k-ε), so it is off by default and in the case. Gallery 333, recipe 333.
- **At most 32 eddies per parcel and step.** Where k is nearly zero the eddies of the dispersion become so short that every eddy ended a sub-step and the parcels filled the memory. Beyond `MAX_EDDIES_PER_STEP` the eddy now lasts to the end of the step, counted as `held_eddies` in `result.json`; runs in developed turbulence never reach it.
- **Grid orientation test of ECN Spray G.** `[mesh.generate] grid_angle` turns the cell lines of a generated hex box (also a 22.5° sector) so a jet can run along or across them. G1 on a uniform 0.6 mm grid with the lines along the plume gives a liquid lead of 27 % at 1.2 ms, with the lines at 45° to it 20 % (vapour 17 % and 9 %): the grid orientation moves the penetration by about 6 %. Cases `spray_g_g1_grid_aligned` and `spray_g_g1_grid_turned`, plot `tools.plot.spray_g_grid`, gallery and recipe 338.

### Turbulence

- **Turbulence start-up into gas at rest.** The extrapolated start of a BDF2 step may no longer drop k, ε, ω or ζ below a tenth of the last value (all models, the same bound as after a solve), and the f/f₀ equation of the ζ-f models takes its ζ dependence implicitly. A zeta-f0 jet started into gas at rest no longer diverges within ten steps.
- **SST and k-ε constant overrides.** `[turbulence.constants]` of the SST model (for example `gamma2`) and of k-ε (`a0`) were refused at the start of the run because they were checked against the ζ-f names; they now reach the run.

### Documentation

- **Plan for injector and nozzle devices (D340 to D347).** New page `docs/requirements/step28-injector-devices.md`: a device frame (mounting point, axis, azimuth reference) with its holes given by angle from the axis and azimuth, injectors that may name a hole instead of absolute coordinates, standard gasoline and diesel STLs and the user's own STL placed by that frame, shown in a new `spray/devices.vtkhdf` file, and the device as a wall later. Existing injector files are unchanged. Stages ID1 to ID4; coding waits for the maintainer's go.
- **README hero image of ECN Spray G.** The spray picture of the README is now one plume of the ECN Spray G injector, its drops drawn as spheres sized by their diameter; the same render joins gallery 323.
- **README and feature list.** The crate table lists `foehncraft-particles`, and the feature list has the injection from measured droplets and the Brno spray.

---

## 1.1.0 (2026-11-26) – multi-rank MPI, sprays, reacting flows, radiation, two fluids, structures and immersed walls

**In one paragraph.** Foehncraft 1.1.0 is the first feature release after
milestone 1. Runs go onto several MPI ranks (or threads acting as ranks)
and write every output file byte for byte as one rank does. The solver
gains its first multiphysics modules: Lagrangian sprays from injection to
breakup and evaporation, validated on the ECN Spray A and Spray G
conditions; species, gas-phase chemistry and laminar reacting flows; water
and steam of IAPWS-IF97 with one-dimensional boiler circuits; Monte Carlo
thermal radiation on CPUs and GPUs; two immiscible fluids by the volume of
fluid; porous regions with two temperatures; deforming meshes; a small
structural finite element solver for parts the flow moves; and immersed
bodies, from penalisation to sharp cut cells on STL surfaces. Every module
has its gallery entry with field images, its cases and its recipe, and its
grade and gaps on the [verification status](docs/verification/status.md)
page. A gap is listed as a gap.

### Highlights

- **Multi-rank MPI (W5 to W7, turning zones).** `foehn flow case.toml
  --ranks N`, `[run] rank_count = N` or `mpirun -n N foehn flow` run steady
  and transient cases on ranks: SIMPLEC, PISO and the coupled solver,
  k-ω SST and k-ε, passive scalars, the energy equation, species, the
  variable density and statistics, rotating frames,
  MRF zones and sliding meshes (conformal stepping and imprinting), closed
  vessels, deforming meshes, restarts gathered from the ranks and read on
  any rank count. **Every output file is byte for byte that of one rank on
  1 to 4 ranks.** CPU ranks only; GPU-aware MPI is later.
- **Lagrangian sprays (SP1 to SP6, Spray A, Spray G).** Parcels with exact
  drag and gravity, datums and droplet statistics, two-way coupling of
  momentum and heat with a ledger pair that cancels to the bit, eddy-lifetime
  dispersion, a steady spray mode, evaporation (Ranz–Marshall,
  Abramzon–Sirignano) with a liquid library and the 1/3-rule film,
  KH-ACT and KH-RT breakup from the nozzle hole with TAB distortion, the
  Peng–Robinson droplet surface and mixing line of high-pressure sprays,
  a real-fluid droplet film (Chung and Riazi–Whitson factors), the
  Corrected Distortion drag and evaporation of distorted drops, and the ECN
  liquid length and vapour penetration, and injection from measured
  droplets with the Brno phase Doppler spray. **Bitwise equal on any
  thread count; a 60 MPa diesel-like spray within 1 % of the Hiroyasu–Arai
  penetration at 1 ms.** Recorded gaps: on ECN Spray G (G1) the untuned
  model runs 33 % ahead in liquid penetration at 1.2 ms, and the
  mixing-limited liquid lengths of Spray A are below the measurements.
- **Species and reacting flows (steam furnace SF1, SF2a, SF2b).** Gas
  mixtures of the 53 GRI-Mech 3.0 species, mechanisms in YAML (GRI-Mech 3.0,
  Westbrook–Dryer, Jones–Lindstedt), a stiff RODAS3 reactor and Gibbs
  equilibrium, and chemistry in the cells of a transient laminar flow on
  CPU and GPU. **A laminar methane–air flame burns at 0.348 m/s against the
  measured 0.360 ± 0.017 m/s; the adiabatic flame temperature is 2224.9 K.**
- **Water, steam and boiler circuits (SF7a, SF7b).** IAPWS-IF97 regions 1
  to 5 as materials and as a GPU kernel (the verification tables to the last
  printed digit), and the new crate `foehncraft-circuits`: tubes, headers,
  drums and the natural circulation of a drum loop with flow boiling,
  two-phase friction, void and the critical heat flux margin.
- **Thermal radiation (R1a).** Monte Carlo energy bundles in a grey gas
  with grey diffuse walls (new crate `foehncraft-radiation`), an energy
  account that closes exactly, **the GPU bitwise equal to the CPU**, six
  exact verification cases, and the box furnace on KoflCraft's 2.11 million
  cell mesh with 18 million bundles and traced bundle paths.
- **Two fluids by the volume of fluid (MP1).** THINC or CICSAM advection,
  balanced gravity and surface tension, the volume kept to round-off; the
  collapsing water column follows Martin & Moyce within 5 to 17 %.
- **Porous regions (PM0 to PM2) and natural convection (7b2).**
  Darcy–Forchheimer resistance with the honeycomb shorthand, separate gas and
  matrix temperatures (Schumann's bed exact to second order); the heated
  cavity at Ra 10³ to 10⁶ with a GCI of at most 0.12 %, the Ostrach plate
  within 0.4 %, mixed convection against its exact profile.
- **Moving solids: deforming meshes and structures (MS0, MS5, MS6 part 1).**
  `[mesh_motion]` with the space conservation law closed to round-off (a
  piston follows p₀V^γ with an error that falls as Δt²); the new crate
  `foehncraft-structure` with beams, MITC4 and MITC3+ shells, quadratic
  solids, contact with seats and stops, dynamics, thermal strains and the
  temperatures of a flow case's solid region as loads, checked against the
  classic patch tests and analytic solutions.
- **Immersed walls (L13 stages 0 to 2).** An exact geometry kernel (surface
  check, winding numbers, signed distance), Brinkman penalisation with a
  topology search, and conservative cut cells for primitive and STL bodies
  with sharp edges by dual contouring; merged cut cells keep exact volumes,
  with several faces per cell pair at a bend. **Stokes flow through an
  array of STL spheres within 0.9 % of the series on 48³ hexahedra, second
  order, and the wall carries the driving force to 0.4 %.**
- **Adjoint, first stage (L17 A0)**, the steady residual and the reverse
  sweep of the momentum face kernel.
- **Meshes, files and logs.** VTKHDF meshes read (KoflCraft's blocked
  hand-off included), `fields.vtkhdf` in the blocked layout shared with
  MurmelCraft, binary Fluent `.msh` files, a streaming VTK reader, exact
  watertight ray casting, BLAKE3 hashes, log detail levels, and colour maps
  shared with KoflCraft and MurmelCraft.

### Upgrading from 1.0

- `result.json` and the other machine formats are version 2.0: each output
  file carries `blake3` instead of `sha256` (D84). Python's `Result.files()`
  reads both.
- `fields.vtkhdf` is written in the blocked layout 1 (partitions along a
  Hilbert curve with ghost cells). ParaView opens it as one data set; a
  script that reads the arrays itself gets the single-piece grid from
  `foehncraft.vtkhdf.internal`.
- Field pictures default to Rainbow Desaturated, Rainbow Uniform for signed
  fields (D261).
- Case files of 1.0 (format 0.7) read unchanged.

### Known limits

- Not yet on ranks: GPUs; turbulence models other than k-ω SST and k-ε,
  the curvature correction and the QCR; gravity; chemistry in the cells
  and the thermodynamic pressure of a closed volume; regions (conjugate
  heat transfer and porous); sprays, immersed bodies and the volume of
  fluid; `[[schedule]]` and level sweeps. Each is refused with its reason.
  Strong scaling is not measured yet (W9).
- A transient variable-density run in an open domain reports RUN007, on
  one rank as well as on ranks.
- Reacting flows are laminar and transient; turbulent reacting flows (EDC,
  SF3) and the coupling of radiation to the energy equation (R1b) follow.
- The volume of fluid is isothermal and runs on one process; phase change
  and boiling are MP2 onward.
- Fluid–structure coupling (the rest of MS6) and the mesh-motion solver
  (MS1) are not built; immersed walls are laminar and isothermal, and on
  tetrahedra the drag of the STL sphere array is still 1.7 to 4.8 % high.
- The verification manual was generated for this release (185 of 185
  catalogue cases pass); the status page is current.
- No prebuilt binaries (D203): build from source ([install](docs/install.md)).

### Also in this release: changes already in the 1.0.1 code

Three pull requests were in the code of the 1.0.1 tag but missing from its
notes: MPI step W5 part 1 (#234), the streaming VTK reader (#245) and the
face centroid on twisted faces (#246). They are listed below with the rest.

### All changes

### Multi-rank MPI

- **Multi-rank MPI, step W5 part 1: steady SIMPLEC on ranks, bitwise one rank.** The CPU flow device runs on a rank's local mesh: cell fields carry own and halo cells, the halo is exchanged after every kernel that writes cells (gradients, limiters, momentum and pressure rows, the velocity correction), residuals and norms sum the own cells exactly over all ranks, and the linear solves use the scalar backend on ranks (W3, W4). Decisions every rank must take alike (the pressure reference, the mesh skewness, the kind of every buffer) are taken globally, and the potential-flow start reads halo gradients. Steady SIMPLEC gives bitwise the velocity, pressure, pressure gradient, limiter and residual history of one rank on 1 to 4 ranks for polyhedra, mixed cells and tetrahedra (threads and MPI processes, example `mpi_flow` in the MPI job of CI). New: `[run] ranks` of `foehn flow` (solves the case again on these rank counts in one process and fails unless bitwise equal; writes `ranks.vtkhdf` with the cell field `rank`), `Target::ranks`, `foehncraft_flow::ranks`. Turbulence, scalars, energy, transient runs, turning zones and the coupled solver on ranks follow in W5 part 2; a case with one of them and `[run] ranks` stops with an error. Gallery 234, recipe 234, case `flow/ranks_channel_poly.toml`.
- **Multi-rank MPI, step W5 part 2: turbulence, energy, scalars, transient runs and the coupled solver on ranks, bitwise one rank.** The k-ω SST and the k-ε models (standard and realizable, wall functions included), passive scalars, the energy equation of one fluid, transient PISO and the coupled solver run on a rank's local mesh and give bitwise the velocity, pressure, temperature, scalars, k, ω or ε, ν_t and residual history of one rank on 1 to 4 ranks (threads and MPI processes, `mpi_flow` in CI, nine cases). The turbulence cell kernels and the wall functions exchange ν_t, F1 and the wall values; the wall distance is computed on the whole mesh (a rank's part may hold no wall); the energy refresh reads the halo temperatures; the pseudo-time length and speed of the coupled solver and the reuse decisions of its multigrid hierarchies are exact sums or maxima over all ranks (on one rank the pseudo-time length is now an exact sum, a change in the last bits). `[run] ranks` of `foehn flow` now checks these cases and transient runs too (over their fixed time steps) and writes the scalars and turbulence fields to `ranks.vtkhdf`. Still refused on ranks with an error: ζ-f and elliptic blending, curvature correction and QCR, the MLP limiter, gravity, turning zones, solid regions, schedules, level sweeps and restarts. Gallery 244, recipe 244, case `flow/ranks_heated_channel_sst.toml`.
- **Multi-rank MPI, step W6: restart files on ranks, byte for byte the one-rank file, read on any rank count.** The ranks gather their restart into the order of the global mesh, and the file has the bytes of the restart that one rank writes at the same iteration or step (D84); a restart in any cell and face order is read on any number of ranks, every rank taking its cells, faces and boundary faces by global identity and the multigrid matrices (pressure, turbulence, the momentum hierarchies of the coupled solver) row by row, so the continuation is bitwise the run of one rank without the interruption. Tested on nine cases (steady SIMPLEC on three cell types, PISO with BDF2, a passive scalar, energy, k-ω SST, k-ε, the coupled solver): written on 4 ranks and continued on 2, written on 2 and continued on 3. `[run] ranks` of `foehn flow` now accepts `[run] restart` and writes `ranks.restart.h5`, the restart gathered from the largest rank count, failing unless it has the bytes of the one-rank restart. Restarts of conjugate cases and moving meshes stay refused on ranks. Gallery 262, recipe 262, case `flow/ranks_restart_channel.toml`.
- **Multi-rank MPI, step W7 part 1: steady runs on ranks, with the output of one rank.** `[run] rank_count = N`, `foehn flow case.toml --ranks N` and the input `ranks` of `flow.run` solve the run on N ranks: threads of this process by default, or the processes of an MPI launcher (`mpirun -n N foehn flow case.toml`, a build with the `mpi` feature). Every rank runs the loop of the case. Rank 0 reads the control files, signals and limits and decides for all ranks, and it alone writes the log, the run record, the journal and the output. The log columns, probes, boundary summaries, wall values, the ledger, `fields.vtkhdf` and `restart.h5` are computed on the fields gathered into the order of the whole mesh, with the discretisation of the whole mesh. So every output file is byte for byte that of one rank (tested on 2, 3 and 4 ranks, and 5 in the case; only timings, the rank count in the provenance and the extra `ranks.vtkhdf` with the rank of every cell differ). Steady laminar cases so far, including restarts, potential-flow starts, expression body forces and the divergence report. Passive scalars, energy, turbulence models and transient runs follow in W7 part 2. Settings through the control port are refused on ranks. Gallery 279, recipe 279, case `flow/ranks_run_channel.toml`.
- **Multi-rank MPI, step W7 part 2: scalars, energy, turbulence, transient runs and rotating frames on ranks.** `foehn flow case.toml --ranks N` (and `[run] rank_count`, `mpirun -n N foehn flow`) now also runs cases with passive scalars, the energy equation of one fluid, k-ω SST and the k-ε models, a rotating frame of the whole domain (`flow.frame_rotation`) and transient runs (tested with BDF2 at a fixed and an adaptive time step), with every output file byte for byte that of one rank. The scalar summaries with the heat balance and the turbulence summary (first-cell y⁺ per wall, largest ν_t/ν) gather the arrays of all ranks into the order of the whole mesh and sum them there; the heat balance of every time step (`heat.csv`), the history, the probes, the wall forces, the ledger, the field and restart files of a transient run come from the gathered fields, and rank 0 decides control requests and stops for all ranks. Fixed on the way: the floor statistics of the turbulence model (TURB001) counted the floored cells of all ranks against the cells of one rank. Still refused on ranks: species transport, `[output.statistics]`, the thermal acceleration, cycle loop and frozen-flow march, sweeps over time steps, and what `[run] ranks` refuses (turning zones, solid regions, gravity, ζ-f and EB). Gallery 290, recipe 290, case `flow/ranks_run_transient_sst.toml`.
- **Multi-rank MPI, turning zones part 1: MRF zones and closed domains on ranks.** `foehn flow case.toml --ranks N` (and `[run] rank_count`, `mpirun -n N foehn flow`) now runs the rotating zones of `[[mrf]]`, steady and as the transient frozen rotor, with every output file byte for byte that of one rank, rotor torque and shaft power included. The frame flux of a face between two ranks takes the zone of the halo cell from its owner. Closed domains run on ranks too: the rank that owns the reference cell of the pressure hands its value to all (SIMPLEC, PISO and the coupled solver). Fixed: a transient run ignored `flow.frame_rotation`; the start pressure of a run on ranks no longer depends on whether a rank's own part has a pressure boundary. Gallery and recipe 301, case `flow/ranks_run_mrf_couette.toml`, study `examples/studies/mixer/mrf_turbulent_ranks.toml`. The sliding mesh follows.
- **Multi-rank MPI, turning zones part 2: the sliding mesh in conformal stepping on ranks.** A `[[sliding]]` rotor that turns by whole sectors per time step (D182) now runs with `foehn flow --ranks N` (and `[run] rank_count`, `mpirun -n N foehn flow`), laminar or turbulent, with passive scalars, every output file byte for byte that of one rank. A rotor cell lands on a cell of another rank, so the old levels of its time terms (velocity, scalars, turbulence variables) are gathered from all ranks into the order of the whole mesh and each rank takes the moved values of its own cells. The sliding mesh by imprinting follows; the `[run] ranks` check of `foehn flow` refuses a sliding mesh. Gallery and recipe 304, case `flow/ranks_run_sliding_couette.toml`.
- **Multi-rank MPI, turning zones part 3: the sliding mesh by imprinting on ranks.** A `[[sliding]]` rotor whose mesh meets the stator mesh at a non-matching interface (`rotor_interface`, `stator_interface`, D182 variant B) now runs with `foehn flow --ranks N` (and `[run] rank_count`, `mpirun -n N foehn flow`), laminar or turbulent, with passive scalars, every output file byte for byte that of one rank. In every step every rank imprints the interface at the rotor angle on the whole mesh; the partition of the start stays (the cells keep their numbers), each rank takes its part with the geometry of the rigid turn, and the state and old time levels are carried onto the faces of the new mesh in the order of the whole mesh and handed back to the ranks. With this, MRF zones, conformal stepping and imprinting all run on ranks. Gallery and recipe 305, case `flow/ranks_run_imprint_couette.toml`.
- **Multi-rank MPI, step W7: species, the variable density and statistics on ranks.** `foehn flow case.toml --ranks N` (and `[run] rank_count`, `mpirun -n N foehn flow`) now also runs species transport (stage SF1, with the mixture properties), the variable density of stage 7c (an ideal gas or a liquid whose density follows the temperature and the mixture) and `[output.statistics]` (field moments, probe and coefficient statistics, phase averages), steady and transient, with every output file byte for byte that of one rank. The MLP vertex limiter (D237, the default of species) runs on ranks: each rank bounds the vertices of its own cells and the ranks that share a vertex combine their bounds (a minimum and a maximum, the same in any order); its ε scaling by cell volume sums the domain volume over all ranks. The species summary and element accounts, the density summary (mass, extremes, Mach number) and the history columns of the variable density are computed over all ranks. Fixed on the way: the field statistics (`[output.statistics] fields = true`) of a run with passive scalars, species or the energy equation stopped with an index error on one rank as well (the moments were named after the passive scalars only); they now cover every transported field (scalars, species, temperature). Fixed for every run on ranks: a parabolic or other profile inlet split between ranks took the extent of each rank's own part of the boundary, so its profile differed from one rank (gallery 279 and 290 had their inlets on one rank); the extent of the whole boundary is now taken from the global mesh. Still refused on ranks: a closed volume (p₀ from the mass), the thermal acceleration, cycle loop and frozen-flow march of conjugate runs, chemistry in the cells, and what `[run] ranks` refuses (solid and fluid regions, gravity, ζ-f and EB). Gallery 303, recipe 303, case `flow/ranks_cylinder_species_statistics.toml`.

### Lagrangian sprays

- **Lagrangian sprays, version 1 (L12, SP1).** Droplets are parcels in a transient flow run: `[spray]` with an included injector file (`[[injector]]`, `[liquid]`), exact exponential integration of drag (Schiller and Naumann) and gravity, tracking on the mesh locator for hexahedral, tetrahedral, polyhedral and mixed cells, wall behaviour stick, rebound, escape or mirror, a mass book that stops the run when it does not close (SPR001 to SPR005), `spray.csv`, parcel files in VTKHDF and parcels in the restart file. Results are bitwise equal on 1 to 4 threads and after a restart. The parcel kernel is single-source for CPU and GPU, with a PTX entry. One way, one process, constant droplet size; coupling to the gas is SP2. Example `spray_duct` (gallery and recipe 242).
- **Spray validation matrix, datum and statistics reports, viewer plan (D261 to D268).** Documentation only. A new page next to the spray specification names the checks V28.12 to V28.21 with their stage, the measured anchor (an open evaporating-spray set, read first) and the exact and own ODE references; a generic `[[datum]]` for gas and spray with liquid mass flow, size statistics, penetration and time-averaged fields as structured output; the new stage SP1b; and the first MurmelCraft milestone (parcel viewer and time-series player).
- **Datums and spray statistics (SP1b, D262 to D268).** `[[datum]]` names places in a case: planes (cut through the cells or moved to the faces, discs and rectangles), STL surfaces, boundaries, zone interfaces, boxes, cylinders and zones. Every transient run with datums writes `datums.csv` (gas mass, volume and momentum flow, area and mass-flow averages, the cut error of a cut plane; with sprays the cumulative liquid each way, rates, D10, D32, Dv50) and `spray_hist_<datum>.csv`, and `result.json` holds the totals with D20 to D43, Dv10/50/90, span, velocity statistics, a Rosin-Rammler fit and the mean rate with its error. The liquid through a datum is summed from sorted crossing records, the same bits on any thread count and after a restart. Injectors take Rosin-Rammler and log-normal size distributions (`size = { distribution = ... }`); `spray.csv` adds the penetration per injector, the centre of mass and D32 of the liquid in the flow. New tools `post.datums`, `post.droplets` and `post.penetration`, Python `Result.datums`, `spray`, `spray_histogram`, `series`, `parcels`; `series.json` lists the field and parcel files of a run for viewers; parcel files carry the injector of each parcel. New codes DAT001, DAT002. The STL reader (ASCII and binary) joins the broken-input corpus. Gallery and recipe 265.
- **Two-way coupling of the sprays, momentum (SP2a, D247 to D252).** `[spray.coupling] mode = "two-way"` makes the drag on the parcels a source of the gas momentum. A parcel pass is a pure function of the old-level parcels and one frozen gas state, so it gives the same bits for any parcel order and thread count; sub-steps end at every cell face; the exchange records are sorted by (cell, parcel, sub-step) and summed per cell; the gas takes them in value-plus-slope form (implicit, stable and without overshoot at any step); the passes run inside the PISO outer iterations until the coupling lag is below `tolerance` (default `passes = "converged"`, `max_passes = 3`); the closing step gives the parcels what the gas received, so the ledger pair cancels to the bit. The ledger books the gas side, the power of the source on the kinetic energy and accounts `parcel momentum x/y/z` that close to round-off. `spray.csv` adds the passes, the coupling lag, the force on the gas and the health numbers (Δt/τ, liquid volume fraction, parcels per cell); `result.json` has the run totals. New warning SPR006 (passes ended above the tolerance). Not yet with the energy equation (SP2b), solid regions, the frozen-flow march or algorithms other than PISO (SPR003). Gallery and recipe 280.
- **Two-way coupling of the sprays, sensible heat (SP2b, D247 to D252).** With `[energy]`, every parcel carries a temperature (`[liquid] specific_heat` and `temperature`, `[[injector]] temperature`) that relaxes exactly towards the gas of its cell with the Nusselt number of Ranz and Marshall; two-way, the heat is a source of the gas energy in value-plus-slope form, the passes also wait for the temperature lag, and the closing step gives the parcels the heat the gas lost, so the ledger pair 2804 (`spray heat` on the thermal account, `parcel enthalpy`) cancels to the bit. Accounts of the same quantity and region booked by two modules are now one account. `spray.csv` adds `t_mean_k`, `gas_heat_w` and `coupling_heat_max`, the parcel files a `temperature` field. Two-way coupling no longer refuses the energy equation (SPR003); solid regions and algorithms other than PISO still are. No evaporation yet (SP5). Gallery and recipe 283.
- **Turbulent dispersion of the sprays (SP2c, D243).** `[spray] dispersion = "eddy-lifetime"` (Gosman and Ioannides 1983): a parcel sees the mean gas velocity plus a Gaussian fluctuation of variance 2k/3 per component, kept for the eddy lifetime or the time it needs to cross the eddy; sub-steps end at the end of an eddy. The random numbers (stream `SPRAY_DISPERSION`) are keyed by the parcel and its eddy count, so one-way and two-way runs give the same bits on any number of threads. ε comes from the k-ε family or as β* k ω from SST; 2D cases get eddies in the x-y plane. A laminar case is refused (SPR001); `"random-walk"` is refused until it is built. Restart files keep the eddies (older files start new ones). Gallery and recipe 285.
- **Steady spray mode (SP2s, D260).** A steady case with `[spray.steady]` runs the spray as streams (droplets per second) through the frozen steady gas: every `every` outer iterations a stream pass gives new momentum and heat sources, which the gas holds in value-plus-slope form relaxed by `relaxation`. The source residual (held sources against those of the last pass) is part of the convergence test; a run that ends above `tolerance` is not converged (SPR008), streams still in the flow at `max_time` are counted (SPR007). Random numbers are keyed by the seed and the stream, so every pass follows the same streams and runs give the same bits on any number of threads (V28.10), with and without dispersion. The ledger pairs 2801 to 2804 close to the bit on the final pass, with the difference to the held sources as a term of its own. New outputs: one `spray.csv` row per pass, `spray_steady` in `result.json`, the stream paths in `spray/streams.vtkhdf`. `parcels_per_second` is optional in the steady mode; `[spray.steady]` with `[time]` or injectors that start or end are refused (SPR002), the steady mode with solid regions or two-way with the coupled algorithm too (SPR003). The spray-cooling duct converges in 526 iterations and takes 6.39 kW from the air, 2.9 % less than the time mean of the transient run (V28.9 not met strictly, written as a gap). No evaporation yet (SP5). Gallery and recipe 292, case `spray_cooling_steady`.
- **Fix:** the flow test program compiles the species tests again (`mod species;` in `tests/main.rs`, missing since #278).
- **Evaporating sprays (SP4, SP5).** The liquid of a spray names the species it evaporates into (`[liquid] vapour`), and `[spray.evaporation] model = "ranz-marshall"` or `"abramzon-sirignano"` evaporates water droplets: the vapour goes into the continuity, species and energy equations as value-plus-slope sources with a closing step (D250), new sub-step limits for the diameter and the temperature (D251), and a saturation limiter (D253, warning `SPR009`) that keeps a cell below the droplet saturation. Condensing records go on the diagonal so the vapour stays non-negative. The ledger pair 2805 (vapour) is zero to the bit. Works in transient two-way runs and in the steady spray mode. Checks: d² law and wet-bulb temperature of a single droplet, a closed box at the exact adiabatic saturation (0.003 K), 4000 parcels in one cell near saturation (no oversaturation, no negative vapour, the same bits on 1 and 4 threads), the books of an evaporating duct and V28.1. V28.11 (a duct with more water than the air can take) is partly met: the air saturates and stays flat, the outlet is 0.8 K from the exact adiabatic saturation, but the steady source residual stalls near 0.1. Gallery 306 and 306b, recipe 306, cases `spray_evaporation` and `spray_saturation_steady`.
- **Liquid property library and the 1/3-rule film for evaporating sprays (D320, D321).** `[spray.liquid] library = "water" | "n-heptane" | "n-dodecane" | "iso-octane"` sets the vapour pressure (Wagner form), density, specific heat, latent heat, surface tension and viscosity of the liquid from our fits to the NIST WebBook saturation tables (SRD 69; iso-octane from published correlations), new module `foehncraft_kernels::liquids`; the vapour species `NC7H16` and `IC8H18` join the species data. The evaporation now takes the gas properties of the droplet film by the 1/3 rule (default `[spray.evaporation] film = "one-third"`: kinetic-theory mixture of vapour and carrier at T_m, Y_m; `"far-field"` keeps the first version), which halves the error against measured n-heptane droplets (Chauveau et al. 2019): +16 to +59 % instead of +93 to +99 %, a gap shared by this model class and recorded. The water duct of gallery 306 now evaporates 1.2 g/s instead of 1.25 g/s. New case `spray_heptane_evaporation`, gallery and recipe 321.
- **Spray breakup (SP6, D300 to D308).** `[spray.breakup] model = "kh-act"` or `"kh-rt"` breaks fuel jets into drops. Injectors can describe the nozzle instead of the drops: `hole_diameter` and `area_contraction` give blobs of √C_a d_hole at U = ṁ/(ρ_l C_a A_hole), a `rate` table [t, ṁ] gives each parcel its exact share of a measured rate of injection, and `flow_share` cuts a quarter or sector model of the jet. Kelvin-Helmholtz waves (Reitz 1987) strip child parcels off the blobs, with the radius relaxing exactly in each sub-step, and Rayleigh-Taylor waves break the drops beyond the breakup length (Beale and Reitz 1999). With `kh-act` (the owner's choice; Som and Aggarwal 2010) the turbulence and the cavities the nozzle leaves in the liquid strip the blobs too, and the fastest mechanism wins. The turbulence decays exactly as in the k-ε model without production, from `nozzle_k` and `nozzle_epsilon` or from the hole (`hole_length`, `discharge_coefficient`; Huh and Gosman 1991). `drag = "dynamic"` gives every parcel the TAB distortion and the drag of a distorted drop (Liu, Mather and Reitz 1993). A child's identity comes from its blob, so results are the same bits on any thread count and parcel order, the liquid is kept to round-off at every split, and the breakup state is in the restart file. `spray.csv` counts `child_parcels`, `rt_breakups` and `act_children`. **Fix:** at symmetry planes and slip walls the parcel's turbulent eddy is now mirrored with it (D308). Before, small drops on the corner of two symmetry planes bounced millions of times; that run is now 8 times faster with the same result. Gallery 318, recipe 318, case `spray_breakup`: 97 % of the liquid of a 60 MPa diesel-like spray reaches 50.6 mm at 1 ms (KH-ACT, k-ε), against 51.1 mm from the correlation of Hiroyasu and Arai. In the still chamber the SST model does not build up the turbulence of the thin gas jet, so the case uses k-ε.
- **ECN Spray G, condition G1 (D309).** `[mesh.generate] wedge` now also takes `dimension = 3`: it revolves a 3D box of hexahedra about the x axis into a sector, with the z intervals as the angular cells and `zmin`, `zmax` as ordinary side planes (tetrahedra and `perturb` are refused). The new case `spray_g_g1` computes one eighth of the 8-hole Spray G injector on a 22.5° sector: iso-octane at 363 K and 20 MPa into nitrogen at 573 K and 3.5 kg/m³, with the injector from the ECN measurements (rate of injection, plume direction 33°, cone 25°, C_a 0.65) and KH-ACT with its default constants. A thin slip core of 0.3 mm on the axis replaces the prisms that meet there; their faces have a skewness of 5, and they made the first runs unstable at 0.13 ms. `tools/plot/spray_g_metrics.py` measures the spray as the ECN does: the projected liquid volume of all 8 plumes along the line of sight of the extinction imaging, above 0.2e-3 and 2e-3 mm³/mm², and the vapour above 0.1 %. Against the measurements the liquid is on the measured curve to 0.4 ms and then runs ahead, 33 % at 1.2 ms (51.7 against 38.9 mm); the vapour is 21 % ahead at 1.2 ms. The gas the plumes draw towards the injector along its axis matches the PIV of the ECN within about 1.5 m/s. KH-ACT makes drops of 17 µm at 15 mm against the measured 9 µm (its cavitation and turbulence children are large for the short Spray G hole); KH-RT makes 7.4 µm, yet penetrates as far, so the late lead does not come from the breakup. Its cause is open and recorded as a gap. Gallery 323, recipe 323.
- **High-pressure droplet surface for ECN Spray A (SA1, D310 to D319).** `[spray.evaporation] equilibrium = "peng-robinson"` replaces Raoult's law at the droplet surface by the Peng-Robinson phase equilibrium of the fuel with the ambient gases (`[spray.evaporation.peng_robinson]`: built-in n-dodecane, or the critical point, acentric factor and molar mass of any liquid; ambient gas mole fractions; k_ij). The surface is tabulated over the droplet temperature at p₀ up to the critical mixing temperature or the boiling point; the latent heat follows the same equation (D312) and falls to zero at the critical mixing state, where parcels are counted (D314, `critical_parcels`, `critical_mass` in the tally). New kernel `foehncraft_kernels::realfluid` (Peng-Robinson with the Mathias-Copeman α, mixtures, fugacity, departure enthalpies, surface flash, bubble pressure). Checks against measurements: the n-dodecane vapour pressure within 1 % of Ambrose and Walton (1989) from 300 to 655 K, the bubble points of N₂ + n-dodecane of García-Córdova et al. (2011) with a mean deviation of 2.7 % (k_ij = 0.205 fitted by us), the low-pressure limit. At 6 MPa the surface holds 1.5 to 1.9 times the fuel vapour of Raoult's law and the two-phase surface ends at 651.3 K. Spray A plan in `docs/requirements/step28-spray-a.md`. Gallery 314.
- **The Spray A mixing line and the liquid length of Siebers (SA1 part 2, D319, VA.4, VA.5).** The real-fluid kernel gets the tangent-plane stability test of Michelsen (1982), the isothermal flash (Rachford-Rice, successive substitution, Newton) and `realfluid::Streams`, the adiabatic mixing line of a fuel and an ambient gas at one pressure: frozen (one phase of the equation of state), equilibrium (Peng-Robinson flash) or ideal (ideal gas, Raoult's law), with the saturation mixture fraction Z_sat where the last liquid evaporates. `foehncraft_particles::siebers_liquid_length` gives the mixing-limited liquid length from it, `ideal_gas_species` reads a species of the flow's species data, and n-dodecane has its ideal gas (c_p of Scott 1974 by the CH₂ increment, within 0.11 % of Lemmon and Huber 2004), also as the vapour species `NC12H26` of the flow's species data. For 363 K n-dodecane into 900 K nitrogen at 6 MPa the energy balance holds to 7e-16 and Z_sat is 0.357 (equilibrium) against 0.320 (ideal). Siebers' liquid length with these values is 20 to 48 % below the measured Spray A lengths, the real fluid 5 to 14 % shorter than the ideal one (VA.5 not met, recorded as a gap). Gallery 320.
- **ECN liquid length and vapour penetration (Spray A, SA3, D315).** `[spray.ecn]` reports per injector and step, in `spray.csv` and `result.json`, the two numbers of the Engine Combustion Network modelling standard: the liquid length, the farthest axial position where the projected liquid volume across the spray (∫ LVF dy along a line of sight) falls to each threshold (default 0.2·10⁻³ and 2·10⁻³ mm³/mm² on 0.25 mm bins), and the vapour penetration, the farthest axial position of a cell with 0.1 % fuel vapour. The sums run in the order of the parcel identities, so the lengths are the same bits on any thread count. New example `spray_chamber_ecn.toml`: water sprayed into still air at 300 °C. Gallery 319.
- **A recorded chat: an assistant sizes a spray cooler.** One question ("How much water do I need to spray to cool 300 °C air to 150 °C before the filter?") answered through `foehn mcp`: the assistant writes the case and nozzle files, runs three water flows, reads the outlet with `post.datums` and answers 3.54 to 3.56 g/s per 0.1 m of duct depth (two meshes), with the hot wall layers at the outlet and the limitations. Gallery and recipe 316, `examples/cases/tools/mcp/spray_cooler/`, a new README section, `tools/plot/spray_cooler.py`.
- **Real-fluid droplet film at high pressure (Spray A, SA2, D313).** With `[spray.evaporation] equilibrium = "peng-robinson"` the gas film of each droplet (1/3 rule) now takes the Peng-Robinson density and c_p, the dense-fluid viscosity and conductivity factors of Chung et al. (1988) on the kinetic-theory values, and the high-pressure diffusivity factor of Riazi and Whitson (1993). New keys `[spray.evaporation.peng_robinson] film` (`"real-fluid"`, default, or `"ideal-gas"`) and `critical_volume`. Against the NIST nitrogen tables the factors are within 1.3 % (viscosity) and 4.8 % (conductivity) up to 15 MPa. At Spray A conditions the film moves by 1 to 7 % and a 10 µm droplet lives 3 % shorter. Also fixed: from a cold start the surface table could end near 260 K as "critical" (Newton stalled at round-off), so droplets above it took no latent heat; it now reaches the critical mixing state (651 K at 6 MPa) from any start. Gallery and recipe 324.
- The Corrected Distortion model of Nguyen, Dahms, Pickett and Tagliante (2022) for distorted spray drops (ECN Spray A, SA4, D316): `[spray.breakup] drag = "corrected-distortion"`. A drop of TAB distortion y drags, heats and evaporates as an oblate or prolate spheroid, with the internal circulation of a viscous drop (Feng and Michaelides 2001) and the shape corrections of Richter and Nikrityuk (2012). A fully flattened drop drags 1.0 to 1.9 times a sphere instead of the 3.6 times of the dynamic drag, and evaporates 2 to 5 times faster. New case `spray_a_distortion.toml` (ECN Spray A, a quarter domain), gallery 326, recipe 326.
- With the Peng-Robinson surface, the saturation limiter of D253 gave gas above the critical mixing temperature (651 K at 6 MPa) no room for vapour, so it held back all the evaporation in the hot gas of a Spray A run. Drops then heated to 900 K without evaporating, and the liquid length grew with the vapour tip. Gas above the critical mixing temperature now takes vapour up to the critical surface fraction.
- `[spray.ecn]` liquid lengths of a half or quarter domain counted only the liquid inside the domain, so a line of sight across a symmetry plane saw half the spray. The projection now adds the mirror images of the parcels across the symmetry planes (and slip walls) that contain the injector axis. A sector whose images do not tile the whole spray is refused.
- **Spray injection from measured droplets (D322) and the Brno spray against its phase Doppler data.** `[[spray.injector]] samples = "table.csv"` starts every parcel or steady stream from one measured droplet of a plane (radius, diameter, axial, radial and optional tangential velocity, optional mass weight), drawn by mass and placed on a random azimuth, so the measured link of size, velocity and place is kept; `sector` with `flow_share` = sector/360 models part of a round spray between symmetry planes. New case `spray_brno`: the air-blast water spray of Rácz et al. (Brno University of Technology, Zenodo 17935932, CC BY 4.0) from its measured plane z = 20 mm, compared with the measured planes at 40 and 60 mm per size class by `examples/studies/brno_spray/compare.py`; gallery and recipe 325.

### Species, reacting flows, water and steam (steam furnace path)

- **Development path to an industrial steam furnace (D280 to D285).** Documentation only. Gas-fired steam generator: species and gas-phase chemistry with the eddy dissipation concept, Monte Carlo radiation with WSGG, water walls as CHT walls, IAPWS-IF97 and a 1D tube-circuit model of the water and steam side coupled to the 3D walls, tube banks as porous zones, NOx post-step, later 3D two-fluid boiling and soot; stages SF0 to SF14 with sizing, validation list and maintainer decisions.
- **Species transport of an ideal-gas mixture (steam furnace stage SF1).** `[species]` names the species of a mixture from the 53 of GRI-Mech 3.0; N − 1 mass fractions are transported as fields `Y_<name>` with the flow's density, the closure species is 1 − Σ of them, so Σ Y = 1 in every cell. Diffusion by Schmidt or Lewis numbers and a turbulent Schmidt number; bounded convection by the MLP limiter, no clipping. Compositions in mole or mass fractions per inlet (`[boundary.<name>.species]`). With `[energy] density = "variable"` the density follows the mixture's molar mass, and with `properties = "mixture"` the energy equation and the flow take the mixture's c_p (NASA-7), λ (Eucken, Mathur) and μ (Chapman–Enskog, Wilke). The ledger gets an account per species and per element (C, H, O, N, Ar). New single-source kernel module `foehncraft_kernels::species`; codes SPE001 to SPE003. Examples `species_binary_diffusion` (exact decay, L2 error 9.5·10⁻⁶) and `species_coaxial_jet` (a methane jet in air, element accounts closed to 6.4·10⁻⁹), gallery and recipe 278. No chemistry yet (SF2, SF3); no mixture-averaged diffusion (SF2h); one fluid region. On ranks the variable density (7c) is now refused with a clear message (it failed there before).
- **Gas-phase chemistry (steam furnace stage SF2a, L2, D120).** Reaction mechanisms are read from the YAML format of D103: built in are GRI-Mech 3.0 (53 species, 325 reactions with three-body, Lindemann and Troe falloff reactions), the 2-step mechanism of Westbrook & Dryer (1981) and the 4-step mechanism of Jones & Lindstedt (1988); a case can also name a mechanism file of its own. The reaction rates (mass action, non-integer orders, reverse rates from the equilibrium constants) and their analytic Jacobian are one `no_std` kernel, like the flow kernels, with a stiff Rosenbrock integrator (RODAS3, LU in a fixed pivot order). The chemical equilibrium is found by Gibbs minimisation at fixed temperature or fixed enthalpy and pressure. `foehn chemistry reactor CASE` integrates the constant-pressure adiabatic reactor and compares its end state with the equilibrium; `foehn chemistry equilibrium CASE` gives the equilibrium alone (tools `chemistry.reactor`, `chemistry.equilibrium`). Stoichiometric methane and air from 1400 K: GRI-Mech 3.0 ignites after 3.43 ms and ends 4e-5 K from its equilibrium (2697.7 K); the adiabatic flame temperature from 298 K is 2224.9 K. Gallery and recipe 289, cases `examples/cases/chemistry`. Chemistry in the flow cells and the 1D laminar flame follow in SF2b.
- **Chemistry in the cells of a flow (steam furnace stage SF2b, L2, D120).** `[chemistry]` lets the species of a transient laminar flow react: each time step integrates every cell as a constant-pressure reactor with the stiff RODAS3 kernel of SF2a (Lie splitting), and the changes of the mass fractions and the heat release become sources of the species and energy equations on the variable density. `[chemistry.flame_speed]` reports the burning velocity of a premixed flame from the fuel consumption and can check it against a band; `chemistry.csv` has the heat release and the net production of every species per step. A laminar stoichiometric methane–air flame with GRI-Mech 3.0 and species Lewis numbers burns at 0.348 m/s, against the measured 0.360 ± 0.017 m/s; the 4-step mechanism of Jones & Lindstedt at 0.430 m/s. The cell body is one function for the CPU threads and the GPU: `[run] backend = "cuda"` integrates the cells with the PTX entry `chemistry_react`, and the example `chemistry_gpu` of foehncraft-cuda compares the two bit for bit; `python3 -m tools.bench.chemistry_cloud` and `tools/notebooks/sf2_chemistry_colab.ipynb` run it on a cloud GPU: on a Tesla T4 both mechanisms give the bits of the CPU (GRI-Mech 3.0 1.7×, Jones & Lindstedt 8.5× faster per cell than two CPU cores). Also fixed in the species of SF1: nitric oxide was missing from the GRI-Mech species data (a YAML 1.1 reader had turned `NO` into false), species with brackets such as `CH2(S)` now give valid field names (`Y_CH2_S`), and the mixture viscosity computes its pair factors once (a time step of 53 species went from 10 s to 0.5 s). Steady and turbulent reacting flows follow with SF3. Gallery and recipe 298.
- **Water and steam of IAPWS-IF97 (stage SF7a of the steam-furnace path).** A single-source kernel (CPU and the GPU entry `steam_state`) for IAPWS-IF97 regions 1 to 5, the boundary B23 and the saturation line; states from (p, T), (p, h), (p, s), (p, x) and (T, x) with the equilibrium quality, homogeneous void fraction and density and the mixture viscosities of McAdams, Cicchitti and Dukler; the viscosity of IAPWS R12-08, the conductivity of IAPWS R15-11 with its critical enhancement and the surface tension of IAPWS R1-76. Every verification point of the releases is met to the rounding of their tables. New: `foehn steam` and the tool `materials.steam` (MAT010), the material form `if97` and the database materials `steam` and `water-if97` evaluated at the operating pressure. Examples `steam_heated_duct` (exact IF97 enthalpy balance), `steam_superheater_channel` and `ranks_water_if97_channel` (gallery and recipe 277). Fixed: a temperature-dependent c_p crashed on ranks (it now runs bitwise one rank); the variable density, which also crashed on ranks, is refused there until it is ported.
- **Water and steam tube circuits of a boiler (stage SF7b of the steam-furnace path).** New crate `foehncraft-circuits`: one-dimensional circuits of tubes, headers, pressure nodes and steam drums on the IAPWS-IF97 states of SF7a, with flows, pressures and enthalpies solved together by a damped Newton method, so the natural circulation of a drum loop (drum separation, feedwater mixing, circulation ratio) comes out of the solve. Two-phase friction by Friedel (1979) or the homogeneous model, void by the Zuber–Findlay drift flux with Rouhani–Axelsson (1970), acceleration with the momentum density, wall temperatures by Gnielinski in single phase and Chen (1966) or Gungor–Winterton (1986) in flow boiling, subcooled void from the Saha–Zuber point with the Levy profile, critical heat flux margin by Bowring (1972) or a look-up table in the layout of the 2006 table read from a CSV file, post-CHF wall by Dougall–Rohsenow. New tool `circuits.run` (`result.json`, `profiles.csv`), codes `CIR001` to `CIR004`, examples in `examples/cases/circuits/` (gallery and recipe 312). Exact checks: Hagen–Poiseuille split of parallel tubes, heat and momentum balances of a riser, closed mass, energy and pressure balances of a drum loop.

### Thermal radiation

- **Cell walk with exact path lengths, handed over between ranks** (radiation R1a, part 1; D257, D258). The particle tracker's steps are now one walk body for the CPU and the GPU (`foehncraft_kernels::walk`), with bitwise the former tracking results. A walk reports every cell it passes with the interval of the segment inside it, so the exact path length per cell, and stops at a processor face with its whole state; `foehncraft_mesh::handover` sends it to the rank behind the face, where it goes on bitwise as on one rank. Checked on 2 to 4 ranks in the tests and with MPI in the CI job (`examples/mpi_walk.rs`).
- **Radiation by Monte Carlo energy bundles (step 29, R1a part 2).** The new crate `foehncraft-radiation` computes the radiative source per cell and the flux per wall face for a grey gas, with grey diffuse walls, symmetry planes and open boundaries. Bundles start from Owen-scrambled Sobol points, follow the cell walk with the exact path length per cell, and carry whole quanta of energy, so the energy account closes exactly. The result is bitwise the same on any number of threads and ranks. Verified against the grey slab (τ from 0.01 to 10), the isothermal enclosure and the configuration factor of parallel plates, and with MPI on 1 to 4 ranks in CI. The bundle kernel is one source for the CPU and the GPU.
- **Radiation on the GPU (step 29, R1a part 3).** The transport of the energy bundles runs as a single-source kernel on NVIDIA GPUs (`Domain::on_gpu`, one GPU thread per bundle), with the tallies as whole numbers of quanta added by integer atomics, so the GPU gives bitwise the result of the CPU. The same data path runs on the CPU in the tests; `python3 -m tools.bench.radiation_cloud` and `tools/notebooks/radiation_colab.ipynb` compare CPU and GPU on a cloud GPU.
- **Radiation output, the cube and Sobol cases, and the furnace (step 29, R1a part 4).** A radiation call writes its source and wall fluxes as VTKHDF (`output::write_vtkhdf`) and CSV. Two new verification cases: a cube of grey gas between cold black walls, checked face by face against an exact solution computed by quadrature, and scrambled Sobol against pseudo-random emission (`Settings::points`), where Sobol is 8 to 13 times more accurate at 512 000 bundles. Wall emission is now one stratified four-dimensional point per bundle, and an opening reports the flux that leaves through it. New gallery topic "Thermal radiation" (gallery and recipe 259): a box furnace with seven cooled tubes (`examples/meshes/furnace.py`, example `furnace`).
- **Paths of radiation bundles (step 29, R1a part 5).** `Domain::trace` follows chosen bundles of a radiation call: the same emitters, weights and Sobol points as `Domain::solve`, moved by the same kernel, with every cell exit, wall reflection and end of the path and the energy the bundle still carries. The quanta of the traced bundles are their exact share of the call's result (tested to the quantum). The example `furnace` takes a number of paths to draw in proportion to the emitted power; gallery and recipe 281 show 60 bundles of the 16-million-bundle furnace call over the net flux into the walls and over the flame, and the net flux into all six walls.
- **Box furnace on a fine mesh**: gallery 259 and 281 now run KoflCraft's furnace mesh with wall layers on every wall (2.11 million cells, side walls' layers yielding to the tube layers) and 18 million bundles. The side walls the tubes pass through are a patch `sides` that the example accepts as grey refractory wall.
- **Smooth radiation plots**: the furnace figures average the Monte Carlo fluxes over about 10 cm of wall and the gas over a volume band, so the contours no longer show single-face and single-cell noise.

### Two fluids by the volume of fluid

- **Two fluids by the volume of fluid (L3, MP1).** `[vof]` with two `[[vof.phase]]` tables puts water and air, or any two immiscible fluids, into a transient laminar case. The volume fraction α is advected by THINC (default), CICSAM or upwind, with sub-steps at an outflow Courant number of at most `max_courant` and a conservative update. The mixture density and viscosity follow α per cell and per face. The pressure rows are the continuity of the volume, and the momentum time term is the conservative one. Gravity and the surface tension (continuum surface force) act as balanced face offsets, and the pressure force is a face-based reconstruction (D293). It all runs inside the shared CPU/GPU device kernels, and single-phase runs are unchanged bit for bit. New: the output `vof.csv`, the field `volume_fraction`, and the codes `VOF001` to `VOF003`. Checks: Zalesak's disk (THINC 0.048, CICSAM 0.19, upwind 1.10, a semi-Lagrangian level set 0.27 as the graphics benchmark), the dam break of Martin & Moyce 1952 (front 5 to 17 % ahead, mesh-converged) and a static drop (Laplace jump 32.2 Pa of 35 Pa). Gallery and recipe 317, cases `vof_dam_break` and `vof_static_drop`.

### Porous regions and natural convection

- **Plan of the two-temperature porous module (D270 to D279).** Documentation only. Porous regions for honeycomb thermal storage: directional Darcy–Forchheimer flow, separate gas and solid temperatures in the one energy matrix, effective honeycomb conductivity with a radiative part, Shah–London defaults or tables from resolved unit-channel runs, storage outputs (thermocline, stored heat), verification list and stages PM0 to PM5.
- **Porous plan: the maintainer's answers (D273, D277 to D279).** Documentation only. Developing-flow Nusselt number per brick by default, serial first with ranks and GPU in PM5, literature ceramic values until a datasheet arrives, a three-dimensional first gallery case, and the go for PM0 to PM3 before radiation.
- **Re-read keeps the energy boundary conditions; mass-flow inlets with the variable density (porous PM0).** A re-read of the case file during a run no longer drops the energy and scalar conditions of the boundaries (an energy case with an inlet failed after any re-read); a changed condition is reported as not applied. The variable density now accepts a mass-flow inlet, as needed to charge a thermal storage.
- **Porous regions (D270, porous plan PM1).** `kind = "porous"` with `[regions.<name>.porous]`: a Darcy–Forchheimer resistance (`viscous`, `inertial`, one value or three principal values along the axes of the region) in the superficial velocity, implicit in the momentum diagonal and in the Rhie–Chow factor, and the `honeycomb` shorthand for square channels (laminar duct flow, f_D Re = 56.9, entrance loss K(∞) = 1.43 after Shah & London 1978, a blocking ratio across the channels). A duct filled with the matrix gives the exact pressure drop; a block in a duct reaches it with second order in the cell size. Checks POR001 and POR002. This stage refuses axes turned against the mesh axes, energy, scalars, turbulence, rotating zones and the GPU in porous cases. Examples `porous_darcy_block` and `porous_honeycomb_channel` (gallery and recipe 273).
- **Gas and matrix temperatures in porous regions (D271, D272, porous plan PM2).** With `[energy]` and `[regions.<name>.porous] solid = "<material>"`, a porous region carries a gas and a matrix temperature in every cell, coupled by h·a (`heat_transfer_coefficient`, `specific_area`, or from a `honeycomb`: Nu = 2.98, a = 4 ε / d_h) in one energy matrix, with the conductivity of the matrix (`solid_conductivity`; honeycomb walls (1 − ε) k_s along, (1 − √ε) k_s across the channels) and its start (`solid_initial`). New field `matrix_temperature` in the output and the restart; the matrix is an account of its own in the heat balance. Schumann's bed is matched to second order. Examples `porous_schumann` and `porous_storage_charge` (gallery and recipe 275). The matrix is adiabatic at the region faces; constant gas properties.
- **Laminar natural convection benchmarks (stage 7b2).** Three new verification cases for the Boussinesq buoyancy. `natural_convection_cavity_ra1e5.toml`: the differentially heated square cavity of air, Ra 10³ to 10⁶ from the same file, graded on its own grid convergence (mean Nu observed order about 2, GCI at most 0.12 %) and the exact heat balance; the de Vahl Davis and Le Quéré numbers are shown as context only (D201). `natural_convection_plate.toml`: the isothermal vertical plate at Gr_L = 10⁸, local Nu_x within 0.4 % of the Ostrach similarity solution, which the new `tools/verification/ostrach.py` solves by shooting. `mixed_convection_channel.toml`: fully developed mixed convection between a hot and a cold wall with flow reversal (Aung & Worku), against the exact profile, second order with the net flow up and down. The `buoyant-slot` exact solution takes a `mean_velocity`. Gallery and recipe 272, plots in `tools/plot/natural_convection.py`.

### Moving solids: deforming meshes and structures

- **Plan for solids moved by the fluid and reed valves (L52, L53).** Documentation only. Spring-loaded valves as rigid bodies with a user-entered mechanical model (spring, preload, damping, friction, stops, expressions, tables, state space), reed valves with a small linear finite-element structural solver (beams, shells, solids, modal reduction, clamp springs, contact), strong coupling with added-mass stabilisation and quasi-Newton acceleration, mesh motion with a benchmark of classical and computer-graphics methods, valve closure by a minimum gap with sealing faces; stages MS0 to MS9 with sizing, risks and the maintainer's decision cards.
- **Moving solids and reed valves: maintainer decisions D286 to D292.** Documentation only. Mesh motion by morphing with a rigid zone, cell layering and immersed moving bodies; closure by a minimum gap with sealing faces; mechanical models from built-in elements, expressions and state space, then FMI 3.0 units and sandboxed user code; an own linear finite-element structural solver with clamp springs first; liquid and low-speed gas valves first; Turek–Hron values accepted like Schäfer–Turek.
- **Deforming meshes and the piston (stage MS0, D91, L22).** A transient case with `[mesh_motion] displacement` moves the nodes of its mesh by an expression of their place and of time. Every face gets its swept volume, computed so that the space conservation law closes to round-off on any cell type; convection uses the flux relative to the moving faces, the time terms the volume of each time level, and walls move with their nodes. A uniform flow on a swinging mesh stays uniform to 10⁻¹⁵ (BDF1, BDF2, Crank–Nicolson; hex, tet and poly meshes), and a piston that compresses a closed gas volume by four follows the isentrope p₀V^γ with an error that falls as Δt² (6.6·10⁻⁴ at the top dead centre with 100 steps per period). New codes MOV001 to MOV004; `history.csv` has a column `volume`, `result.json` a block `transient.mesh_motion`. Restarts, ranks and the other modules on a moving mesh follow in later stages ([gallery 296](docs/gallery/moving-solids.md#deforming-mesh), [recipe 296](docs/recipes/moving-solids.md#deforming-mesh)).
- **Deforming mesh on ranks, restart and GPU check (stage MS0 part 2, D91).** A case with `[mesh_motion]` runs on ranks (`[run] rank_count`, every file byte for byte that of one rank) and writes restart files with the nodes, the old cell volumes and the swept volumes of the last step; a continued run ends bitwise as the unbroken one on any rank count. New GPU check `tools/notebooks/motion_colab.ipynb`. Gallery and recipe 307.
- **Structural solver, part 1 (L53, MS5): beams, clamp springs, static and modal analyses.** New crate `foehncraft-structure` (pure Rust, on `foehncraft-core` only) with a sparse LDLᵀ solver (reverse Cuthill–McKee, up-looking factorisation, Sturm count from the pivots), Euler–Bernoulli and Timoshenko beams (interdependent interpolation, exact static stiffness), supports, springs, point masses, point and line loads, clamp springs per length of the clamp line (D290) and modes by shift-invert Lanczos with full reorthogonalisation and a Sturm check. New tools `structure.run` (a structural TOML case into `result.json` and `structure.vtk`) and `structure.fitclamp` (the clamp spring that matches a measured natural frequency), codes `STR001` to `STR004`. Checked against cantilever deflections and frequencies, the pinned Timoshenko beam and the frequency equation of a beam on a rotational clamp spring (gallery and recipe 295).
- **Structural solver, part 2 (L53, MS5): MITC4 and MITC3+ shells.** Reissner–Mindlin shells with six unknowns per node: the four-node MITC4 (Dvorkin & Bathe 1984) and the three-node MITC3+ with a condensed bubble (Lee, Lee & Bathe 2014). Structural cases take `[[plates]]` (flat parallelograms of shells), `[[pressures]]`, and supports and clamps `along` an edge, with the clamp springs per length shared over its nodes (D290); `structure.vtk` writes shells as polygons; the reaction force now includes the forces of springs to ground. Checked by the MacNeal–Harder patch tests, the Navier plate, Leissa's cantilever plate modes and the Scordelis–Lo roof (gallery and recipe 297).
- **Structural solver, part 3 (L53, MS5): dynamics and thermal loads.** Generalised-α (Chung & Hulbert 1993) and mode superposition with exact modal steps, Rayleigh damping from factors or from two damping ratios, modal damping ratios, and the Craig–Bampton reduction of a substructure (library). Structural cases take `[transient]`, `[damping]`, `[histories]` (tables and sines that scale loads in time) and `[[temperatures]]` (a temperature change and a difference across the thickness of beams and plates, through the material's `expansion`); `transient.csv` and snapshots in `structure.vtk`. Checked against the damped oscillator (second order, the high-frequency damping ρ∞, exact energy at ρ∞ = 1) and the free thermal expansion and bending of beams and plates (gallery and recipe 299).
- **Structural solver, part 3b (L53, MS5): quadratic solids.** Ten-node tetrahedra and twenty-node hexahedra with consistent mass, thermal strain and the von Mises stress at the nodes. `[[solids]]` reads a Gmsh `.msh` 4.1 file of second order (physical volumes, and physical surfaces for `[[supports]]` and `[[pressures]]`) or generates a block; `structure.vtk` becomes an unstructured grid of quadratic cells when a case has solids. The Gmsh reader keeps second-order elements for the structural solver (`gmsh::parse_raw`); flow meshes still refuse them. Checked by the patch test on distorted meshes, a cantilever against Timoshenko beam theory (0.12 %), the thick-walled cylinder against Lamé (ν = 0.3 and 0.49) and free and held thermal expansion (gallery and recipe 300: a curved reed stop read from Gmsh).
- **Structural solver, part 4 (L53, MS5): contact with a seat and a stop.** `[[contacts]]` are rigid planes that the nodes of a beam line, a plate or a solid's surface may touch but not cross, frictionless, with an `offset` of half the thickness so that the faces touch. A static solution is exact (augmented Lagrangian); in time the penalty force acts at the end of each generalised-α step, α-averaged like the other forces, with an active-set loop per step. `result.json` and `transient.csv` give the force of every plane and the largest penetration. Checked against the propped cantilever with a settled support, a block on rollers at the nodes that touch, and a mass bouncing on a stop against the penalty model in continuous time (gallery and recipe 302: a reed valve lifted against its stop that slams back onto its seat).
- **Structural solver: temperatures from a flow case (L53, MS6).** `[[temperature_fields]]` loads beam lines, plates and solids with the temperature of a solid region of a conjugate heat transfer case: the cell field of the chosen zones is read from the flow result (`.vtkhdf`) and a linear field is fitted to the nearest cell centres at every structural node (exact for linear fields, second order), so the structure keeps its own mesh. Solids take a thermal strain per node, plates per node with the slope across the thickness, beams per element. `result.json` reports the cells, nodes and ranges of each field, `structure.vtk` the mapped `temperature`. Checked by linear fields on hexahedral, tetrahedral and polyhedral cells (a free body stays stress-free to rounding), plates and beams against given temperatures, second-order convergence and 2D cases (gallery and recipe 308: a heat sink warmed by its chip, bonded at its underside).

### Immersed walls, topology search and the adjoint

- **Geometry kernel for immersed bodies, part 1 (L13 stage 0, D225).** New module `foehncraft_mesh::surface`: STL surfaces with exactly welded corners, a surface check with exact predicates (holes, non-manifold and flipped edges, self-intersections, degenerate and duplicate triangles, inward normals, units; codes IMM001 to IMM009, tool `mesh.surface`, no repair), generalised winding numbers (exact, and fast through a three-term far-field expansion on the surface hierarchy, 211 times faster at 4e-3), inside/outside for dirty surfaces, the signed distance (exact closest point, sign from the winding number; narrow band) and the exact crossings of a segment with the surface ([gallery 310](docs/gallery/immersed.md#dirty-stl-winding), [recipe 310](docs/recipes/immersed.md#surface-check)).
- **Geometry kernel for immersed bodies, part 2 (L13 stage 0, D225).** The signed distance benchmarked against fast sweeping with scan conversion and the signed heat method on clean, sharp and dirty surfaces: the closest point with the winding-number sign is exact on clean surfaces and the only method without sign errors on holes and soups, so it stays the default (decision Q11). New `Surface::cut_moments`: the exact cut of any polyhedral mesh by a triangle surface by Gauss–Green in one dimension after the other: inside volume and centroid per cell, inside area and centroid per face (apertures, once per face), wall pieces per cell; totals equal the STL volume and area to 1e-12 on every cell type, every cell closes, ties of surface edges in mesh faces by simulation of simplicity. On a sphere it is 40 to 2500 times more accurate than a linear level-set cut ([gallery 315](docs/gallery/immersed.md#sdf-benchmark-cut), [recipe 315](docs/recipes/immersed.md#cut-moments)).
- **Immersed bodies by Brinkman penalisation (L13 stage 1, D226).** `[immersed]` with `[[immersed.body]]` puts cylinders, spheres and boxes into any mesh without meshing them: every cell gets its solid fraction, the momentum rows an implicit sink μ χ V / K inside the shared kernel (CPU and GPU, SIMPLEC and coupled, Rhie–Chow consistent). The force on each body goes to `result.json`, the `solid-fraction` derived field to the fields, and the Schäfer & Turek check accepts an immersed cylinder. Laminar and isothermal only (IMM102 refuses the rest); the wall is smeared over a cell, so drag and pressure come out well and lift does not ([gallery 270](docs/gallery/immersed.md#penalised-cylinder), [recipe 270](docs/recipes/immersed.md#penalised-body)).
- **Topology search, iso-surface and the penalisation verification (L13 stage 1 complete, D226).** `[immersed.topology]` turns the cells of a box into design variables: a density γ per cell, the Borrvall & Petersson interpolation, a hat density filter with its exact transpose and optimality-criteria updates every few flow iterations (one-shot, D206) minimise the total-pressure power at a given fluid fraction. The self-adjoint Stokes sensitivity needs no adjoint and agrees with central differences to 3e-6 (0.5 % with convection). The design ends as a watertight STL (`topology.stl`, marching tetrahedra on any polyhedral cell, benchmarked against dual contouring) with `topology.csv` and a `topology` block in `result.json`. A `shape = "field"` body takes a solid fraction expression. Verification: the manufactured solution of the penalised equations converges at second order on hexahedra and polygons, a Stokes sphere array approaches the Hasimoto–Sangani–Acrivos drag series, and the K/h sweeps of a Poiseuille channel and the sphere set the advice K ≈ 0.01 h² ([gallery 291](docs/gallery/immersed.md#topology-bend), [recipe 291](docs/recipes/immersed.md#topology-search)).
- **Cut cells: sharp immersed walls (L13 stage 2a and 2b, D227, D228).** `[immersed] method = "cut"` cuts cylinders, spheres, boxes and `field` bodies out of any polyhedral mesh before the run: faces are clipped to their fluid part with crossing points shared along each edge (watertight), every cut cell is closed by wall faces fanned around a point on the surface, cells whose fluid falls apart become one cell per piece, and cut cells below `[immersed.cut] min_volume_fraction` (default 0.3) or with a face the discretisation refuses are merged into a neighbour. Each body becomes a wall boundary with its name, so its forces and wall conditions are the ordinary ones. The cut closes every cell to round-off and is independent of the thread count. Benchmarked against the computer-graphics methods: marching-cubes crossings, exact crossings and the dual-contouring surface point all converge at second order in volume and area on hexahedra, tetrahedra and polyhedra; exact crossings with the surface point are 2 to 4 times closer and are the default. The Schäfer & Turek cylinder at Re 20 on a plain box mesh (h = D/20) gets C_D in the range, C_L 2 % and Δp 1 % below it (penalised: lift 35 % high); Poiseuille flow between cut walls converges at second order. New diagnostics IMM201 to IMM204 ([gallery 313](docs/gallery/immersed.md#cut-cylinder), [recipe 313](docs/recipes/immersed.md#cut-body)).
- **STL bodies for immersed walls (L13 stage 2, D227, D228).** `[[immersed.body]] shape = "stl"` reads a triangle surface (`file`, relative to the case file, ASCII or binary; `scale` for its unit), checks it (IMM001 to IMM009) and makes it a body for the penalisation, with the exact cut volumes as solid fractions, and for the cut: node values from the banded signed distance, crossing points at the exact segment–triangle crossings, and where a sharp edge or corner runs through a cell the wall faces are fanned around the vertex of dual contouring (Ju et al. 2002), so edges and corners stay sharp. New `[immersed.cut] face_point` (default true, every shape) bends the straight cuts across the faces onto the surface. The merge now picks the neighbour whose union the discretisation takes, avoids folded joined faces where it can and reports the rest (IMM203); where a face would still be refused, the cells around it are cut again with fewer points, so no refused face is left in any of the 162 benchmark cuts. Benchmarked against marching cubes, exact crossings and the closest point on an icosphere, a turned box and a torus against the exact moments of the triangles: second order everywhere, and on the sharp box the wall area is second order instead of first (seven to ten times closer than with the closest point on 32³). Stokes flow through an array of STL spheres cut out of the mesh reaches the Hasimoto / Sangani & Acrivos drag within 0.9 % on 48³ cells, second order (penalised: 3.9 % on 32³). The cut cylinder of gallery 313 with face points: C_D 5.588, C_L 1.4 % below the range ([gallery 322](docs/gallery/immersed.md#stl-cut), [recipe 322](docs/recipes/immersed.md#stl-body)).
- **Adjoint stage A0 (L17, D220, D221).** `Flow::steady_residual` evaluates the steady discrete equations R(q) = (R_u, R_c, R_ṁ) at the current fields as one callable for SIMPLEC and the coupled solver; the face fluxes are part of the state, and R_ṁ is divided by the relaxation so it does not depend on it. `foehncraft_kernels::reverse` gives the transposed Jacobian product of the momentum face kernel from local `Dual<26>` Jacobians, gathered over the faces of each cell without atomics: dot-product test 6e-17, central differences 1e-12, bitwise equal on 1 and 4 threads, 4.6 (stored blocks) to 38 (recomputed) primal face evaluations per product. The compiler reverse mode (Enzyme on nightly, a spike outside the workspace) gives the same product at 3.5; option A stays the production route. Measurement note `docs/verification/adjoint-a0.md`, gallery and recipe 271, case `adjoint_residual_cavity`.
- **Merged cut cells keep exact volumes: several faces per cell pair (L13 stage 2, D228).** The faces a merged cut cell shares with a neighbour are joined into one face only where they lie in one plane; at a bend they stay separate faces, so two cells may share several faces (owner decision; `MeshBuilder::allow_shared_pairs`, partitioning and renumbering keep them). Before, the joined face across a bend was fanned about one point and moved up to 11.5 % of a cell's volume into its neighbour (48 such faces on the 32³ sphere array). The solver treats the faces of one cell pair as one face (two-point flux, interpolation weight, least-squares stencil, skewness, d · S check on the summed area vector), and the merge prefers neighbours whose union has no face the solver counts as skewed, so the cell-quality remediation (D50) is not switched on by the cut. On the benchmark the cell-by-cell volume error now equals the error of the total on hexahedra and tetrahedra (up to 4 times it before) and converges on polyhedra (up to 24 times before, order 0.9). Stokes flow through the STL sphere array on 32³ cells: K −1.9 % against the series (−2.3 % before), the wall carries the driving force to 0.4 %; IMM203 counts the cell pairs with several faces ([gallery 322](docs/gallery/immersed.md#stl-cut)).

### Meshes, geometry, files and logs

- **The VTK reader streams large meshes.** Legacy `.vtk` and XML `.vtu` files are read once through a 1 MiB buffer, never whole: numbers go straight from the text, the base64 decoder or the inflated block into compact arrays (node ids as 32-bit integers, the faces of the polyhedra in one flat array, `format::Polyhedra`), and appended data are read array by array at their offsets. The face matching after the read (`CellSoup`) pairs faces in groups of their smallest node instead of a sorted copy of every face, and the builders free their inputs as soon as they are used; the meshes are the same bit for bit. A mesh of 1 M KoflCraft-like polyhedra reads in 8.4 s with a peak of 1.05 GB from ASCII (was 19 s and 5.6 GB), 9.5 s from inline base64 (22 s, 6.3 GB) and 4.9 s from appended raw binary (16.7 s, 5.0 GB), so 10 M cells fit in about 10 GB. The broken-input corpus gets an appended raw fixture.
- **Face centroid stays on twisted ribbon faces.** On ribbon-thin faces that twist along their length (strong grading together with node perturbation), the area-weighted centroid could fall far outside the face, because the fan triangles' projected areas nearly cancel; the cell's tetrahedral decomposition then left the cell and point location could accept far points. Such a face now takes its centroid from the triangle area magnitudes when the usual centroid leaves the box of its nodes. Every other face, including planar non-convex ones, keeps the exact area centroid; the point-location benchmark now finds no different answers on any mesh ([benchmark](docs/benchmarks/point-location.md)).
- **Ray casting on wall surfaces with an exact, watertight test (D108 part 2).** `Bvh::first_hit` (the first face a segment meets, for parcel paths), `Bvh::ray_first_hit` (rays, for radiation and view factors) and `Bvh::occluded` (whether anything lies between two surface points) on the hierarchy of the wall distance. The segment–triangle test is built from the exact orientation predicates (D225): no ray slips through the edge between two triangles, through an edge or a corner the face with the smallest global id wins, and a ray started on a wall never hits that wall, so no offset along the normal is needed. Against the floating-point Möller–Trumbore test, which loses 9 to 13 % of rays aimed at corners and edges, it has no leaks at 1.3 to 2 times the cost per test; a first hit takes 2 to 4 µs per ray on surfaces of up to 100 000 triangles ([benchmark](docs/benchmarks/ray-casting.md)).
- **VTKHDF prisms checked against VTK's node order.** A test pins the node order of the tetrahedra, hexahedra, prisms and pyramids that `fields.vtkhdf` writes to VTK 9.7's own face tables. The prism base `(0, 1, 2)` points towards `(3, 4, 5)`, as FoehnCraft has always written it; older VTK documentation said the opposite (pitfall "Node order of VTK's wedge"). Files are unchanged.
- **VTKHDF meshes read, KoflCraft's blocked hand-off included.** `mesh.file` takes a `.vtkhdf` file (`mesh.format = "vtkhdf"`): an `UnstructuredGrid` or a `PartitionedDataSetCollection` of one or more partitions, with linear cells and polyhedra. A blocked file (layout 1, as KoflCraft writes `foehncraft.vtkhdf` and MurmelCraft reads it) comes back as one mesh: ghost cells are dropped, the blocks are joined by `GlobalPointIds` (or by coordinates), the cells keep the order of `OriginalCellIds`, zones keep their names and every `PolyData` block is a boundary. KoflCraft's fixtures read bit for bit as their `.vtu`; a two-block sweep of 99,160 cells reads in 0.44 s.
- **`fields.vtkhdf` in blocks, written block by block.** The field files use the blocked layout 1 that MurmelCraft reads in parts and KoflCraft writes: the cells in partitions of 65,536 along the Hilbert curve of their centroids, each partition with one layer of ghost cells (the cells of other blocks that share a point, `vtkGhostType` 1, with their values), `GlobalCellIds`, `OriginalCellIds` (the global cell ids), `GlobalPointIds`, a block index under `FieldData` (`BlockOwnedCells`, `BlockBounds`, `BlockRange_<field>`, `zone_names`) and the owner cell of every boundary face (`OwnerCell`). ParaView opens a file as one data set; MurmelCraft reads only the blocks a region needs. The writer creates the datasets at their final size and writes one block at a time: 1 M polyhedra with 6.2 M points take 0.26 GB while they are written (was 1.26 GB) and 5.5 s. Points that no cell uses are no longer written. Scripts that read the arrays themselves get the single-piece grid back from `foehncraft.vtkhdf.internal` (the plot tools and examples use it); for meshes of linear cells its arrays equal those of the files before.
- **Binary Fluent `.msh` files.** The Fluent face-based `.msh` reader now reads binary files too: single-precision (`20xx`) and double-precision (`30xx`) sections for nodes, cells, faces and periodic pairs, mixed freely with ASCII sections; other binary sections are skipped. Written from the public description of the format.
- **BLAKE3 hashes in `result.json`** (D84, the maintainer's choice of 2026-11-24, shared with KoflCraft and MurmelCraft): each output file is listed with `bytes` and `blake3` instead of `sha256`, read in pieces and hashed on every core instead of read whole into memory. The engine's machine formats are version 2.0. Python's `Result.files()` reads both keys.
- **Log: detail levels, columns during a run, limitations and events blocks (D214).** `[log] detail = "full" | "steps" | "summary"` shortens the console and `flow.log` for long transient runs and agents (`steps` drops the outer-iteration table of each logged step, `summary` keeps only the header blocks, messages, summaries and closing frame); `run.jsonl` keeps every row at every level. `log.columns` now changes during a run through `[[schedule]]`, `run.set` of the control port or a re-read, with the header printed again and a `columns` row in `run.jsonl`. A block "Limitations known before the run" follows the settings blocks, and a block "Events" before the closing frame lists every change made during the run (schedule, control port, re-read, stops, diagnosis, thermal acceleration) with iteration or step, wall time and code, so a steered run can be reproduced from its log. Settings changed by a re-read are a new note `RUN025`. `log.style = "box"` falls back to asterisks on a terminal that is not UTF-8. Case `flow/cavity_re100_log_steps.toml`, gallery 27, recipe 38.
- **Colour maps shared with KoflCraft and MurmelCraft (D261).** Field pictures default to Rainbow Desaturated (ParaView's eight control points, `tools/plot/colormaps.py`), with Inferno as the second map and diverging maps for signed fields; the plot scripts and application examples moved from viridis, plasma, magma and turbo to it.
- **Rainbow Uniform for signed fields (D261).** Field pictures of a signed quantity centred on zero (vorticity, flow angles, circumferential velocity, gauge pressure, Reynolds stress) use ParaView's Rainbow Uniform (Colin Ware, `colormaps.UNIFORM`), the same as MurmelCraft, in place of RdBu_r, PuOr_r and coolwarm.

### Documentation and CI

- **README restructured.** A link bar under the badges leads to the feature list, both galleries, the assistant guide, the tutorial and the documentation; the long list "What works today" moved to [docs/features.md](docs/features.md) and the README keeps a six-line summary; new hero tiles of the curved rotor, the radiating furnace, the two-way spray and the finned heat sink next to the heat exchanger renderings (`tools/plot/readme_hero.py`).
- README and heat exchanger application renderings: air streamlines seeded at both the inlet (forward) and outlet (backward) so they cover the whole path.
- **Faster CI.** The integration tests of `foehncraft-flow` and `foehncraft-mesh` are one test program per crate instead of one per file (run one file with `cargo test -p foehncraft-flow --test flow energy::`); the tests without HDF5 and METIS and the debug-assertion tests (new profile `ci-debug`, opt-level 1) run as jobs of their own beside the main test job; the G1 smoke run reuses the binary of the tests. The verification status page and its chart are regenerated on main after each merge, so parallel pull requests no longer conflict on them; pull requests commit `features.toml` and `grades.json` only.
- **Faster CI.** The integration tests of `foehncraft-flow` are two test
  programs, `flow` and `flow2`, that compile side by side (the single
  program compiled for nine minutes on one thread of the compiler front
  end); the tests run with cargo-nextest in one pool, in two halves per
  platform side by side; the three Linux case sets are balanced on their
  run times (the third took 15 minutes, the first 4); the MPI job builds
  its example programs in one build with the `ci` profile instead of eight
  `release` builds.
- **Install section in the README.** How to build Foehncraft from source on
  macOS, Linux and Windows (prerequisites, clone, build, where `foehn` lands,
  `cargo install`, update), with a placeholder for release downloads.
- **Install guide for macOS, Linux and Windows.** `docs/install.md` lists
  every tool with the install commands per system (Homebrew; apt and dnf;
  winget and Chocolatey): Rust, the C and C++ compiler, CMake (needed for
  the HDF5 and METIS builds), Git, Python, the Gmsh pip package for the
  example mesh scripts with the Linux libraries it needs (`libGLU` and X11),
  and Open MPI with libclang for `--features mpi`. The README's install
  section gives the short version per system. A 39 MB Gmsh wheel committed
  by accident in #196 is removed from the repository root.

## 1.0.1 (2026-11-24) – patch: three rotors by one sentence, heat exchanger renderings, MPI step W3

**In one paragraph.** Foehncraft 1.0.1 shows what the assistant route can do (an MCP-driven three-rotor vessel with curved blades as a movie, with the script that renders it), adds the renderings of the heat exchanger and lands the first two steps of multi-rank MPI as groundwork for 1.1. A single-process run is unchanged from 1.0.0. The changes of the 1.0.0 solver, its verification grades and its known limits stand as listed under 1.0.0.

- **Docs and links reviewed after 1.0.0.** Two unclosed code blocks (gallery and recipe 208) hid the headings of entries 206, 221, 186 and 195 and broke 51 links; fixed, and every internal link and anchor of the 91 Markdown pages now resolves. README, install (binaries still open, D203), troubleshooting (PRS001/PRS002 after D239), recipe 6 (tags `v1.0.0`), the index pages and the tools README describe the 1.0.0 state; the changelog summary table now stands at the top.
- **A rotor with curved blades from Gmsh (gallery and recipe 225).** `examples/meshes/three_mixer.py` builds a vessel with three stirrers (three and five straight blades, seven circular-arc blades of constant thickness) and `examples/studies/three_mixer/sliding.toml` turns them as three sliding rotors. The recipe names what breaks in the obvious curved-blade build (a blade root that ends on the hub circle, a 180° tip arc, offset splines) and how the script avoids it.
- **`tools/plot/rotor_movie.py` for several rotors and vector fields.** `--component magnitude|x|y|z` picks a component of a vector (`--field vorticity --component z`, the arrays `NAME_x` ... `NAME_magnitude`); a field that is not in the series stops the script with the list of the cell fields that are; `--range=LO:HI` as one argument, because pvpython turns `-60` into `--60`; a signed field gets a colour range symmetric about zero. The picture fits the domain to its shape, the walls and blades are drawn again (ParaView 5.10 and later select the `boundary` node in the data assembly, not in the block hierarchy), the colour bar shows, and the label gives the revolutions of every rotor.
- **README: from one sentence to a moving rotor.** A new section before "What works today" shows the animation of the three-rotor vessel (gallery 225) with the one-sentence prompt that started it through `foehn mcp`, and links the MP4 and the guide to connect an assistant.
- **Renders of the shell-and-tube heat exchanger (application 203).** The README shows an animated teaser that crossfades the hero cut-away and the air path, and the application page has a new "Renderings" section with four images. `examples/applications/shell_tube_hx/render_images.py` (pvpython) draws them from the level-2 counter-flow result, which is not converged (985k cells, stopped at 2500 iterations, largest residual 6e-3). Recipe 203 gives the render command.
- **Multi-rank MPI, step W3: the scalar solver on ranks, bitwise one rank.** The discretisation and the CPU backend run on a rank's local mesh with halo cells: φ, its gradient and limiter value and the vector of every matrix product are exchanged before they are read across a face, dot products and extrema are exact over all ranks, and the unchanged steady scalar solver (gradient, limiter, face coefficients, assembly, BiCGStab and CG with Jacobi) gives bitwise the solution, gradient, limiter, matrix, right-hand side and residual history of one rank on 1 to 4 ranks, for polyhedra, mixed cells and tetrahedra, linear upwind and bounded central (D93). To get there every face of a rank's part now keeps its global orientation (a processor face may be owned by the halo cell): the flipped faces of W1 kept the geometry exact but not the asymmetric face formulas. New: `CpuBackend::on_ranks`, `decompose::Ranks`, `foehncraft_fv::ranks`, `ThreadComm` (ranks as threads of one process, for tests and tools), `[run] ranks` of `foehn scalar` (solves on several rank counts in one process and fails unless bitwise equal), the example `mpi_scalar` in the MPI job of CI (1 to 4 processes). `MpiComm` now initialises MPI as "funneled" and can be shared. The multigrid preconditioner on ranks is W4. Gallery 230, recipe 230, case `scalar/ranks_oblique_step_2d.toml`.
- **Multi-rank MPI, step W4: multigrid on ranks, bitwise one rank.** The setup is replicated: every rank gathers the matrix in global order (`Backend::amg_matrix`) and builds the whole hierarchy, so the aggregates are those of one rank; `amg::dist::distribute` keeps the rows a rank owns on every level (a coarse row belongs to the owner of the first fine row of its aggregate) and plans the ghost exchange of each level without communication. The V-cycle (Jacobi and Chebyshev smoothers, mixed precision) and the reduction multigrid of the coupled momentum sweep (D179) run on the own rows with a halo exchange per level; the coarsest level is gathered and solved on every rank. CG + multigrid and the reduction multigrid give bitwise the result of one rank on 1 to 4 ranks (threads and MPI processes, `mpi_scalar` in CI), and `[run] ranks` now accepts `preconditioner = "amg"`. Gallery 231, recipe 231, case `scalar/ranks_poisson_amg_poly_box.toml`.
- **Point search by a hierarchy over cell boxes (D108 part 2).** The search for the cell that holds a point (probes, line samples, the pressure reference cell, the fallback of the particle walk) now uses a bounding volume hierarchy over the cell boxes, built with the same binned surface-area heuristic as the wall-distance hierarchy, instead of a uniform grid of boxes sized by the mean cell. It is 5 to 20 times faster per query on the meshes of the repository and on graded test meshes, no longer depends on the size grading, and builds in parallel (about as fast as the grid on large meshes; the same tree on any number of threads). The wall-distance hierarchy shares the faster build ([benchmark](docs/benchmarks/point-location.md)). The answer is the smallest cell index that contains the point, so it does not depend on the tree (D93). The grid stays as `Locator::locate_search_grid`, the reference of the tests and of `examples/locate_bench.rs`.
- **Exact orientation predicates (D225, first piece of the L13 geometry kernel).** `foehncraft_core::predicates::orient2d` and `orient3d` return the sign of the 2D and 3D orientation determinants exactly for any binary64 input: a floating-point evaluation with the a-priori error bound of Shewchuk (1997) decides the common case, an exact expansion evaluation (Two-Sum, Two-Diff, Two-Product, Grow-Expansion; written from the paper) the nearly degenerate rest. Tested against 128-bit integer determinants on 60 000 nearly coplanar and 65 536 nearly collinear point sets, where plain floating point gets 21 % and 18 % of the signs wrong. Used next by the ray casting of D108 part 2.
- **Ledger as data, part 2: module rows, thermal account, ledger in `result.json` (D119, gallery and recipe 238).** A module books its rows on the ledger with `Rates::book`: terms with an exchange-pair id go to the account of the same quantity and region (mass, kinetic energy, thermal energy, momentum x/y/z), or form an account of their own (parcel mass, momentum, enthalpy); the two sides of a pair cancel to the bit and a missing partner shows in the pair residual. Every account now has a storage (content change per step and over a run) and the one closure routine, and the mass view includes booked sources. The heat balance of the energy equation is booked as the thermal account (conduction and convected enthalpy per boundary, sources, held cells, outside heat, storage; closure equal to `EnergyBalance::imbalance`). `result.json` carries `balance.last.ledger` (account, unit, region, content, storage, terms, closure) and `balance.last.pairs`, additive (D80); the numbers of `balance.csv`, the log tables and `flow.md` are unchanged. This is the base of the two-way coupling of the sprays (D244). New plot `tools/plot/ledger_chart.py`. D243 amended: both dispersion models as one case key.
- **Specification of the Lagrangian sprays, version 1 (SP0, D240-D246).** The module, its models, inputs, outputs and verification cases are written down before any code (docs only, #232).
- **What the spray module still needs (L12).** Assessment of the prerequisites in the solver, the mesh and the output (docs only, #228).
- **Computer-graphics and geometry-processing algorithms for the modules.** Assessment: cell-box BVH first, a null-collision benchmark for radiation, the heat method not for wall distance, a patent flag on the watertight ray test (docs only, #233).

## 1.0.0 (2026-11-23) – milestone 1: a general purpose incompressible solver with heat transfer

**Foehncraft 1.0 in one paragraph.** A finite-volume solver for
incompressible and low-Mach flow on arbitrary polyhedral meshes in 2D and
3D, written in Rust, with one kernel source for the CPU and NVIDIA GPUs.
Steady and transient laminar and RANS flow (k-ω SST with curvature
correction and QCR, standard and realizable k-ε, k-ε-ζ-f, k-ε-ζ-f₀,
elliptic-blending k-ε, with every common wall treatment); SIMPLEC, PISO
and a coupled pressure–velocity algorithm with multigrid; the energy
equation with temperature-dependent properties, conjugate heat transfer
with any number of solids and fluids, gravity, Boussinesq buoyancy and the
low-Mach variable density; rotating machinery with the moving reference
frame and sliding meshes; readers for Gmsh, SU2, CGNS, OpenFOAM, Fluent
`.msh` and VTK meshes; restart, schedules, probes, statistics, ledgers and
divergence reports; a Python package, a typed tool registry and an MCP
server for scripts and assistants. Every feature has a verification grade
with its evidence on the [verification status](docs/verification/status.md)
page, and every run lists its limitations.

**Highlights since 0.7.**

- **Internal flows of D45 with grid convergence.** Turbulent pipe flow at
  Re_b 5 300 (u_τ/U_b +4.5 % from the DNS, GCI 0.2 %), the asymmetric
  plane diffuser of Buice & Eaton (reattachment 28.9 H, GCI 0.36 %), the
  U-bend of Monson et al. (separation at 139.8°, GCI 0.19 %), both also
  with sharp edges, and a laminar T-junction mixing a passive scalar on
  polyhedra; gallery 193, 196, 199, 204.
- **Several fluids in one conjugate case (D194).** Any number of fluid
  regions with their own liquids or gases beside any number of solids;
  each fluid part with its own pressure level. A shell and tube heat
  exchanger runs hot air, water and steel in one case on 0.48 M
  tetrahedra (application 203, a demonstration).
- **Gravity, buoyancy and variable density (stages 7b1 and 7c).**
  Boussinesq buoyancy with a balanced force (a stratified box at rest
  stays at rest to 10⁻¹⁵ m/s on any cell type) and the low-Mach density
  ρ(T, p₀) for open and closed domains, steady and transient, turbulent
  and conjugate.
- **Absolute pressures and start values (D239, D238; case format 0.7).**
  Pressure values in a case file are absolute by default (gauge optional,
  older files read as gauge); every region and fluid part starts from its
  own values and its own pressure boundaries. The case format is stable
  from 1.0 on.
- **Slow thermal transients made fast (D204, D118).** The cycle-averaged
  loop for periodic flows over slow solids, with a skin swing and fully
  coupled closing cycles, and the frozen-flow march: warm-ups in a tenth
  of the steps within a fraction of a kelvin of the fully coupled run.
- **Robust numerics on real meshes.** An operator exactness check of every
  mesh (D236) with quadratic fits that make the curvature correction and
  the QCR converge on tetrahedra; the vertex-based MLP limiter for scalars
  and temperature (D237); exact, order-independent sums, dot products and
  norms on the CPU, bitwise the same for any thread count (MPI step W2,
  with the canonical local mesh of W1 as groundwork for ranks).

**Known limits.** Runs use one process (threads, or one GPU): multi-rank
MPI is v1.1 (W1 and W2 are in, D235). Since the exact CPU sums, GPU
results agree with the CPU to rounding, not bitwise (GPU exact sums in
v1.1). No natural-convection benchmark validation yet (7b2 is v1.1), no
turbulent buoyancy closures (7e). The T-junction's branch-inlet pressure
does not converge with the mesh (GCI 29 %) and the D45 cases still lack
measurements, Re 10⁶ and a converged sharp-edged fine U-bend mesh; the
heat exchanger is a demonstration on one mesh. Several fluids do not yet
combine with variable density, gravity, rotating zones or passive scalars
(REG006); periodic meshes with solids are refused (ENE006). The GPU paths
of the stage 7 physics were not run on a device for this release, and the
generated verification manual was last run on 0.6.0.

**Changes.**

- **Gravity and the Boussinesq buoyancy (stage 7b1).** `[gravity]` with
  `vector` and `reference_point`, and `[buoyancy]` with
  `model = "boussinesq"`, `expansion_coefficient` (default from the
  fluid's density at T_ref), `reference_temperature` (default the
  `[fluid] temperature`) and `reference_density`. The solved pressure is
  the reduced pressure p′ = p − ρ_ref g·(x − x_ref); the output has the
  static pressure p as `static_pressure` as well. The values of the
  pressure boundaries are p′ by default; `pressure_kind = "static"` reads
  them as static pressures and converts them per face. Works with SIMPLEC
  and the coupled algorithm (the kernels are shared by CPU and GPU), with
  the energy equation and with solid regions (the fluid temperature drives
  the force).
- **Balanced force (D154).** The buoyancy enters every face as the
  pressure gradient does: the same face differences, the same
  least-squares operator in the cells, the matching Rhie–Chow term and
  boundary pressure. A closed box with a stable stratification along an
  oblique gravity stays at rest to 10⁻¹⁵ m/s on perturbed hex, tet, poly
  and mixed meshes, with SIMPLEC and the coupled algorithm (V7.7 (a)).
- **Buoyancy pseudo-time step.** Steady runs with buoyancy take a
  pseudo-time step 1/N (N the buoyancy frequency, scaled by
  `[solver.pseudo_time] factor`) in SIMPLEC and SIMPLE, and the coupled
  algorithm's automatic step takes the buoyancy velocity as a lower bound.
  Without it a stable stratification on a coarse mesh never settled.
- **Kinetic-energy ledger** counts the work of the buoyancy force.
- **Codes** BUO001 (no gravity), BUO002 (Boussinesq out of range), BUO003
  (no energy equation or no β), BUO004 (gravity with energy but no model),
  BUO006 (a static-kind pressure value over a tall opening); the
  variable-density model is refused with ENE006 until stage 7c.
- **Cases and docs.** `buoyancy_enclosure_plume`, `buoyancy_box_at_rest`,
  `buoyancy_slot` (analytic `buoyant-slot`, observed orders 2.14 and
  2.13), `buoyancy_channel_reduced`, `buoyancy_channel_static`,
  `buoyancy_open_box`; gallery and recipe 186 ("Switch on gravity and
  buoyancy; which pressure do my boundary values mean").
- **Infrastructure features can reach verified (D199).** Restart, logs and
  run record, Python package, command line, tool registry, journal and
  replay and the MCP server are graded through contract evidence: a row
  marked `infrastructure = true` lists its contracts (bitwise, schema,
  equivalence, replay, control, diagnostics, round-trip) and each needs a
  test of kind `contract`. Three new rows (tool registry, journal and
  replay, MCP); 48 of 97 features are verified, up from 41 of 93. New test:
  every row of `run.jsonl` follows its schema.
- **Operator exactness check of the mesh (D236).** Before the solve the
  velocity gradient and its gradient (the velocity Hessian of the
  curvature correction) are applied to linear and quadratic test fields on
  the mesh of the run. Cells where they are not exact are flagged:
  `MESH004` (a broken stencil), `MESH005` (with the curvature correction:
  it does not converge there), `MESH006` (with the QCR: the stress
  divergence does not converge there) and the limitation `LIM008`; the 50
  worst cells per operator go to `flow.json` and the `case.check` report,
  every cell to `operators.csv`. New key `solver.operator_tolerance`
  (0.01). No result changes. Gallery and recipe 189.
- **Cycle-averaged coupling of a periodic flow with its solids (D204).** `[energy.cycle]` runs the loop by itself on one mesh: a fluid phase holds the solids at their wall temperature and averages the heat transfer of every interface face (and the mass flux) over a cycle once the flow is periodic; a solid phase solves the energy equation steady with the fluid convected by the cycle-mean mass flux and the difference between the transient and the mean-flow heat flow added to the solid cells, so the wall answers its own temperature with the response of the flow; the new wall temperatures go back to the fluid phase, with a quasi-Newton (IQN-ILS) update after the first, until the wall temperature and the heat flow settle. On a pulsating channel over a heated wall the loop converges after 4 updates and 10 cycles; heat flow and wall temperatures are within 0.4 % of the rise of the fully coupled periodic state. The classic first-cell Robin solid phase stays as `solid_model = "robin"` for comparison: it converges no sooner than the fully coupled run there. `enabled = false` runs the same case fully coupled. Outputs `cycle_coupling.csv`, `cycle_faces.csv` and `transient.cycle_coupling` of the report; heat balances of every fluid step and solid phase to 10⁻¹³. Codes CYC001, CYC002, CYC004, CYC005 and LIM009; checks V7.39, V7.40; gallery and recipe 190.
- **Minimal path to v1.0.** Requirements section 7a and D235 record what v1.0 contains and what moves to v1.1.
- **Multi-rank MPI sized (spike).** Assessment `docs/assessments/mpi-multi-rank-sizing.md`: what exists, a test that shows two ranks do not yet give the matrix of one rank (local face orientation and face order), the canonical construction that does (bitwise on 1 to 4 ranks, hexahedra and polyhedra, new example `mpi_matrix` in the MPI job of CI), the measured cost of exact reductions and of MPI messages on one machine, and a sized plan of nine to ten pull requests. No solver change.
- **Turbulent pipe flow with grid convergence (D45).** New case
  `pipe_turbulent_sst.toml`: fully developed pipe flow at Re_b = 5 300 on a
  0.5° wedge with k-ω SST (`low-re`); friction velocity u_τ/U_b = 0.0714,
  +4.5 % from the DNS of El Khoury et al. (2013) (0.0683), GCI_fine 0.2 %
  on three meshes (`examples/studies/pipe_gci.py`). Gallery and recipe 193.
- **QCR stress divergence consistent on irregular meshes (D236 step 2).**
  On the cells where the operator check finds the face-neighbour velocity
  gradient first order, the explicit QCR stress takes a quadratic
  least-squares velocity gradient over the neighbours of the neighbours,
  and the face value of the stress is corrected for skewness with cell
  gradients of the stress. The stress force of the manufactured solution
  now converges on meshes with 15 % perturbed vertices (hexahedra 4.6 %,
  1.5 %, 0.65 %; tetrahedra first order) instead of staying at about 5 %.
  `MESH006` is now reported only for cells where the quadratic fit is rank
  deficient. QCR cases on meshes with flagged cells change slightly (the
  square duct, regular hexahedra with 286 flagged wall cells: largest secondary velocity 1.558 % of U_b, before 1.558 %). Gallery and recipe 194.
- **Low-Mach variable density ρ(T, p₀) (stage 7c, D151).** `[energy]
  density = "variable"` (or `[buoyancy] model = "variable-density"`, which
  switches it on) takes the density of the fluid's density form, an ideal
  gas ρ = p₀ M/(R T) or a table or law of the temperature, in every cell
  and face. The thermodynamic pressure p₀ is the operating pressure in a
  domain open to an ambient, or with `thermodynamic_pressure =
  "closed-volume"` follows from the fixed mass of a closed domain, which
  then stays to round-off. Works with SIMPLEC and the coupled algorithm,
  steady and transient, with the turbulence models and on the
  fluid side of conjugate heat transfer; the kernels are shared by CPU and
  GPU. Cases without the switch are bitwise unchanged.
- **The equations of a variable density.** The mass storage V ∂ρ/∂t in
  the pressure equation, the momentum time term with the density of each
  time level, the full viscous stress with −⅔ μ ∇·u, the energy equation
  with ρ per cell and, in a closed volume, the pressure work dp₀/dt
  (`[energy] pressure_work`, default `thermodynamic` there and `none` in
  an open domain), so that a closed gas heats with c_v.
- **Ledgers.** The mass account books the storage of the density, the
  kinetic-energy account the pressure dilatation p ∇·u as a physical term,
  the heat account the storage ρ ∂h/∂t + h ∂ρ/∂t; the report and `history
  .csv` carry p₀, the mass and the density range, and a mesh sweep gives
  the observed order and GCI of p₀ and of the wall heat flows.
- **Checks.** ENE004 warns above Mach 0.3; ENE009 refuses a constant
  density form, a closed volume in an open domain or without the switch,
  and the Boussinesq model with it; BUO005 refuses a closed domain with a
  constant p₀; ENE006 names what does not work with it yet (passive
  scalars, a restart, periodic meshes, convective outlets, mass-flow
  inlets, wall mass fluxes, rotating zones). BUO002 points to the new
  model.
- **Verification.** A heated duct against its exact one-dimensional
  balances (V7c.1), a closed box heated uniformly that warms with c_v and
  p₀(t) exact (V7c.2), a closed box heated on one side that keeps its mass
  (V7c.3), and a manufactured solution with ρ = 1/T in a closed volume
  (V7c.4, generated by `tools/verification/vd_mms.py`), second order for
  velocity and temperature on hexahedra and polygons, SIMPLEC and the
  coupled algorithm on the same discrete solution.
- **T-junction mixing on polyhedra with grid convergence (D45).** New case
  `tjunction_mixing.toml`: laminar T-junction (Re 200 and 100) with a passive
  scalar, Gmsh tetrahedra converted into polyhedra, three meshes of 4 852,
  16 665 and 44 738 cells (`examples/studies/tjunction_gci.py`). The main-inlet
  pressure converges at order 1.77 (GCI 2.4 %); the branch-inlet pressure does
  not (order 0.2, GCI 29 %), and the conversion fails with GEN001 on some
  meshes; both are written as gaps. Validation against measurements is
  pending. Gallery and recipe 196.
- **Curvature correction consistent on irregular meshes (D236 step 3).**
  DS_ij/Dt of the curvature correction of SST takes S_ij from a velocity
  gradient that is second order everywhere (the quadratic least-squares
  fit of the QCR on the cells where the face-neighbour gradient is first
  order), and on the cells where the least-squares gradient of S_ij is not
  consistent, the gradient of S_ij from a quadratic least-squares fit over
  interior cells. The manufactured solution converges at order 2 on
  regular and 15 % perturbed tetrahedra (error of k 0.54 %, 0.14 %,
  0.036 %) instead of staying at about 1.3 %; a channel in pure shear stays
  unchanged to round-off. The operator check reports
  `quadratic_hessian`; `MESH005` remains only where the fit fails, and a
  run whose cells take the fit writes `operators.csv` and the check in
  `flow.json`. Gallery and recipe 197.
- The face-based `.msh` reader is named after its format, Fluent `.msh` (`mesh.format = "fluent_msh"`; the old key `industry_msh` still works). Naming commercial codes is now allowed where appropriate (AGENTS.md).
- **Asymmetric plane diffuser (D45).** New cases `diffuser_sst.toml` and
  `diffuser_sst_sharp.toml`: the diffuser of Buice & Eaton (10°, area ratio
  4.7) at Re_H 20 000 (centreline velocity) with k-ω SST and a developed
  channel profile at the inlet (new case `diffuser_channel_profile.toml`,
  table by `examples/studies/diffuser_inlet_profile.py`), on structured
  meshes from `examples/meshes/diffuser.py` with the corners rounded as in
  the experiment (4.3 H) or sharp (`--sharp`, cells shortened towards the
  corners). With rounded corners the case converges on three meshes (GCI in
  gallery 199, `examples/studies/diffuser_gci.py`): the reattachment point
  (28.94 H on 111 360 cells) has a GCI of 0.36 %, the separation point
  (2.20 H) 4 % and the pressure recovery 0.03 % or less. With sharp corners
  (three meshes, 8 400 to 134 400 cells) the reattachment point (29.03 H)
  has a GCI of 0.51 % and the pressure recovery 0.15 % or less, within
  1.1 % of the rounded ones; the separation point converges at order 0.6
  only (GCI 9 %), since the wall shear stays near zero for 1.5 H behind
  the corner. No comparison with measurements yet (pending). Gallery and
  recipe 199.
- **Why the diffuser did not converge before.** A sharp wall corner makes
  the least-squares gradient of thin wall cells wrong by O(1), and linear
  upwind from the first iteration diverged on it; trapezoidal wall cells
  switched the D50 remediation on, on the coarse levels only; a uniform
  start broke continuity in the widening; and relaxation 0.5 only looked
  like a stall. The case now starts from potential flow with upwind for
  200 iterations, runs at relaxation 0.8, and judges convergence on probes
  in the log (`docs/pitfalls.md`).
- **The momentum scheme may change during a run.** `solver.momentum.scheme`
  may be scheduled (`[[schedule]]`) or re-read (`control.toml`) between
  `"upwind"` and `"linear-upwind"`: a first-order start, then second
  order. A change to or from `"central"` is refused.
- **A transient run may start from a steady restart file.** `--restart`
  with a steady restart file and a transient case starts the transient
  run from the steady fields at `time.start_time` (no older time levels);
  the log says so.
- **Multi-rank MPI, step W1: canonical local mesh.** The local mesh of every rank now has bitwise the geometry of the one-rank mesh, on any number of ranks and any partition (D93 (1), (3)): faces stored flipped are marked (`Mesh::face_flip`) and evaluated in the node order of the global mesh, every cell lists its faces in global face order, halo cells take their geometry from the owner. Checked in tests on 1 to 4 ranks, METIS and RCB, hexahedra, tetrahedra, polyhedra and mixed, 2D and 3D, after renumbering, and across MPI processes in CI (`mpi_matrix`). `foehn mesh` with a partition reports the flipped faces and the differing faces and cells per rank (always 0, the run fails otherwise) in `mesh_report.md` and `mesh_report.json` (`canonical`) and writes the cell field `flipped_faces`. Runs without a decomposition do not change. Gallery 200, recipe 200, case `mesh/canonical_ranks.toml`.
- **Fix: the bounded face velocity without a limiter crashed (D50).**
  `solver.face_velocity = "bounded"` set by hand with no momentum limiter
  read an empty limiter array and ended in a segmentation fault; the
  limiter's per-cell epsilon is now set up whenever the face velocity uses
  it, and an empty array is an error instead of a crash. The automatic
  remediation was not affected.
- **The skin swing, fully coupled cycles at the end and the restart of conjugate runs (D204).** `[energy.cycle] skin = "effusivity"` gives the held wall of the cycle-averaged loop the swing of a thin skin: the harmonics of the face heat flux over the averaged cycle times the surface response of a semi-infinite solid of effusivity √(k ρ c_p), with the swing amplitudes inside the quasi-Newton update; CYC003 warns where the skin depth reaches through the wall. `resolved_cycles` ends the loop with fully coupled cycles, started from the damped and delayed swing of the skin in depth, and reports the exact swing per face (`resolved_t_wall_min`, `resolved_t_wall_max`). On a thin-skin wall the loop ends at 1250 s within 0.016 K and 0.1 % on the swing of the periodic state, which the fully coupled run reaches only after 4400 to 5550 s. Conjugate runs now restart: `restart.h5` holds the temperatures of the solids with their old level and the state of the loop, and continuations are bit-identical in any phase of the loop; a restart with `[energy.acceleration]` is still refused. The heat ledger books what the swinging held cells store. New columns `swing_max`, `swing_change` in `cycle_coupling.csv` and `t_wall_amplitude`, `t_wall_min`, `t_wall_max` in `cycle_faces.csv`; gallery and recipe 202.
- **Engineering gallery: shell and tube heat exchanger mesh (application
  203).** `examples/applications/shell_tube_hx/mesh.py` turns a STEP
  assembly (housing, seven tubes, two tubesheets, three segmental baffles)
  into one conformal multi-region tet mesh with Gmsh: hot air on the shell
  side, water on the tube side and four metal zones, the four nozzles
  closed as named inlet and outlet faces, every interface shared node for
  node (983 249 cells at level 2). A new page of the engineering gallery,
  heat exchangers, holds the entry with a section and a cut-away of the
  mesh; recipe 203 gives the steps for one's own assembly. The flow run
  waits for two fluids with their own materials in one conjugate case
  (ENE006).
- **U-bend (D45).** New cases `ubend_sst.toml` and `ubend_sst_sharp.toml`:
  the two-dimensional U-duct of Monson et al. (1990), Rc/H = 1, at
  Re_b = 10⁵ with k-ω SST and a developed channel profile at the inlet (new
  case `ubend_channel_profile.toml`, table by
  `examples/studies/ubend_inlet_profile.py`), on structured meshes from
  `examples/meshes/ubend.py` with the rounded turn of the experiment or with
  sharp edges (`--sharp`: a square divider end and end wall). The rounded
  case converges on three meshes from a potential-flow start (GCI in
  gallery 204, `examples/studies/ubend_gci.py`): the inner wall separates at
  θ = 139.8° (GCI 0.19 %) and reattaches 2.19 H behind the turn (GCI 2.9 %);
  the wall pressures have a GCI of 0.27 % or less. The curvature correction
  of SST moves the separation to 127.5° and the reattachment to 2.57 H. The
  sharp-edged duct converges on the two coarser meshes with a gentler start
  (relaxation 0.5, linear upwind from iteration 601, relaxation 0.8 from
  1 201). No comparison with measurements yet (pending). Gallery and
  recipe 204.
- **Engineering gallery: flow cases of the shell and tube heat exchanger
  (application 203).** `case_coflow.toml` and `case_counterflow.toml` set
  the owner's conditions on the mesh of application 203: hot air at 300 °C
  and 15 m/s on the shell side against 1.5 bar, water at 20 °C and 5 m/s
  on the tube side against 1 bar, in coflow or counter flow, carbon steel,
  the housing held at 25 °C outside, k-ω SST, everything from rest. They
  run once several fluid materials share one conjugate case (D194).
- **Several fluids in one conjugate case (D194, stage MF-A).** Fluid regions take a material of their own (`[regions.<name>] material`, a liquid or a gas) and the temperature at which it is evaluated (`temperature`); density per cell and face, viscosity per face, c_p, k and μ(T) per fluid in the energy equation, ν and ρ per cell in the turbulence models and wall functions, and the density per face in the boundary conditions. No fixed limit on the number of regions (32-bit region index). Fluid cells that touch only through solids form separate fluid parts: each needs its own pressure boundary (REG003), two different fluids sharing a face are refused as a two-phase interface (REG004), the log lists the parts (REG005), and settings not yet built for several fluids say so (REG006: variable density, gravity, rotating zones, passive scalars, convective and periodic boundaries); the coupled solver takes the density per cell in its pseudo-time term and continuity scale. The heat ledger books each fluid's enthalpy with its own h_s. Check V7.33 (planar form): a water / oil counterflow exchanger across a steel plate gives ε = 0.7756 against ε–NTU 0.7751 (gallery and recipe 206).
- **The frozen-flow march and the warm-up history of the cycle loop (D118, D204).** `[energy.frozen_flow]` speeds up the thermal warm-up of a transient conjugate run: coupled steps until the flow has settled (a window test on the velocity with Aitken's extrapolation), then the temperatures of fluid and solids are marched alone with a longer `time_step` while velocity, pressure, mass flux and turbulence are held. A flow that follows the temperature (a viscosity form of T, buoyancy) is refreshed by coupled steps whenever a fluid temperature has moved by `refresh_change` (or every `refresh_every` frozen steps). A heated wall under a fluid whose viscosity halves over 17 K warms up in 557 steps instead of 6000 (17 s against 155 s), within 0.06 K of the fully coupled run; a flow that does not depend on the temperature is held once and matches to the time error of the long steps. `result.json` reports the phases, refreshes and solves per step; codes FRZ001 to FRZ004 and LIM010. `[energy.cycle] solid = "transient"` (with `march_cycles`, `march_steps`) turns the cycle-averaged loop into a warm-up history: each update marches fluid and solids under the cycle-mean flow and jumps the clock by whole periods; a pulsating channel warms up in 780 steps instead of 6000, within 0.6 % of the rise of the fully coupled cycle means. `cycle_coupling.csv` gains `march_time` and `march_jump`. A conjugate restart now also keeps μ(T) on the faces (a restart in a refresh was not bit-identical without it) and the state of the march; restarts are bit-identical in a frozen phase, in a refresh and after a jump of the clock. Gallery and recipe 208.
- **U-bend with sharp edges: third mesh (gallery 204).** The finest of the
  three sharp-edged meshes (201 600 cells) ran to its limit of 8 000
  iterations without converging (the separated region behind the divider
  end still grows slowly); with it, the reattachment has a GCI of 0.85 %
  and the end-wall pressure below 0.01 %, while the pressure 10 H behind
  the turn moved 4.6 % from the middle mesh. The level-2 values are marked
  provisional.
- **U-bend images drawn as in the literature (gallery 204).** The field
  images of the U-duct now show the flow entering at the upper left and
  leaving at the lower left, with inlet and outlet arrows; the case, the
  mesh and the results are unchanged.
- **Bounded convection of the scalars and the energy equation (D237).** `limiter = "mlp"` in `[solver.scalar]` and `[solver.energy]`: the multi-dimensional limiting process of Park & Kim (2012) bounds the linear-upwind reconstruction at every vertex by all cells that share it, with Nishikawa's R3 function (also R4, R5, Barth–Jespersen and Venkatakrishnan as `limiter_function`) and a threshold in the units of the field, ε = c (φ_max − φ_min) (`limiter_epsilon`, 0.01) or per cell (`limiter_epsilon_scaling = "cell"`); `limiter_relaxation` (0.5) damps the limit cycle of a steady run. Also new: the face limiter `barth-jespersen` (also for the momentum and the `foehn scalar` solver), the face clamp `bounded` and `verification.scalar_range`. On the oblique step on perturbed polyhedra c stays within [0, 1.0021] (Venkatakrishnan [−0.0175, 1.0178]); the air of the shell and tube exchanger stays within 0.6 K of its inlet temperature (Venkatakrishnan 12.6 K above). Venkatakrishnan stays the default; MLP is set in the T-junction (its scalar now converges with the mesh, order 2.1, GCI 11 %, gallery 196), the two heat-exchanger cases and the stirred-tank tracer. Refused for the momentum and turbulence (CASE004). Gallery and recipe 211.
- **Shell and tube heat exchanger with two fluids (application 203, D194).** The exchanger runs hot air (300 °C, 15 m/s, out against 1.5 bar) on the shell side, water (20 °C, 5 m/s, out against 1 bar) on the tube side and carbon steel in one steady conjugate case, coflow and counter flow, on the level 0 mesh (477 921 tetrahedra) with k-ω SST, the coupled solver and the vertex limiter of D237. The air gives up 1.72 kW in both cases and leaves at about 124 °C (ε = 0.63, NTU 0.99); with the water carrying 2 600 times the heat capacity flow of the air (C_r = 3.8·10⁻⁴) the flow arrangement drops out, as ε-NTU says. A demonstration: one mesh, and the water-side heat flows swing by a few percent with the residuals stalled near 10⁻³. New `flow_images.py` draws the temperature and speed sections; recipe 203 gives the run commands; a README teaser.
- **Steel temperatures of the shell and tube exchanger (application 203).** Two new images show the housing, the tubesheets, the tubes and the baffles coloured by temperature (20 to 30 °C), with a table of each part in coflow and counter flow: the steel follows the water, within about 4 K of its 20 °C, and is warmest near the air inlet (the housing at the inlet nozzle 27.7 °C, the rim of the first baffle 27.3 °C). The coflow images and the README teaser are redrawn from the state at iteration 3 250: the earlier ones were drawn one iteration after a restart, which reset the memory of the vertex limiter and let the air in the inlet nozzle overshoot to 360 °C for that iteration. The limits now say that the water in the end chambers falls to 15.7 °C in a few cells, below its 20 °C inlet.
- **Restart with the vertex limiter (D237).** With `limiter = "mlp"` the relaxation (`limiter_relaxation`) carries the limiter value ψ from one outer iteration to the next, so ψ is part of the state: restart.h5 now holds it (`scalar_psi_<name>` for the passive scalars, `cht_psi` for the energy of a conjugate case), and a run continued from it ends bit-identically to one without the interruption. Before, a restart started from ψ = 1 and its first iteration overshot: the air in the heat exchanger's inlet nozzle went up to 360 °C (inlet 300 °C) and settled again within 150 iterations. A file written by an older version still reads and starts from ψ = 1.
- **Start values per region and per fluid part (D238, requirement).** Each domain of a multi-region case gets its own start values (`[regions.<name>.initial]`); by default every fluid part starts at the pressure of its own pressure boundaries (a Laplace solve between several values), with the operating pressure per part from MF-B. Later: start values on volume selections of the mesh (cell zones, named cell sets, the regions of D73). Specified in stage 7 §9c.4 with codes REG007–REG010 and checks V7.45 and V7.46; built in #221 (see below).
- **Pressure values absolute by default, gauge optional (D239, requirement).** From case format 0.7 every pressure value in a case file is an absolute static pressure unless `[fluid] pressure_values = "gauge"`; the solver keeps solving the gauge part against an operating pressure that each fluid part takes from its own boundaries, and older files keep their gauge meaning (and their results) through a new changed-default rule of `foehn case upgrade`. Built in #220 (see below).
- **Roadmap: 7b2 moves to v1.1.** The laminar natural-convection benchmarks (square cavity Ra 1e3 to 1e6, vertical plate, mixed convection) and the heated D45 cases with SGDH are no longer part of v1.0 (maintainer decision 2026-11-23, D235, section 7a). The cavity will be graded on its own GCI and energy balance, because the published cavity values are numbers from other codes (D201).
- **Multi-rank MPI, step W2: exact reductions.** Sums, dot products, residual norms and min/max no longer depend on the order of the terms, the thread count or the number of ranks (D31 (1), D93 (4)). `foehncraft_core::exact::ExactSum` is a long accumulator over the whole binary64 range (Kulisch 1971; Collange et al. 2015), rounded once to nearest even, with NaN and infinities counted apart and a batched path (one integer bin per exponent). `Communicator::sum_exact`, `sum_exact_many` and `all_sum_i64` reduce it across ranks as one all-reduce of 71 integers; `min` and `max` are order-independent (`min_total`, `max_total`). The CPU backend and the flow CPU device compute dot products, norms and min/max exactly, the AMG eigenvalue estimate too, and about 30 sums over cells, faces and patches of the flow crate (balances, torques, mass flows, volumes, sources) are exact. One-rank results change once in the last bits against v0.7; no reference band is affected. **GPU:** the GPU keeps its block sums until v1.1 (owner decision of 2026-11-23), so CPU and GPU runs now agree to rounding, not bitwise. Partitioned `foehn mesh` runs check sums over the ranks against one rank (`reductions` in the report); the example `mpi_reductions` checks the same across 1 to 4 MPI processes in CI. Measured cost (D93, 4-core Xeon of the cloud session, two runs each against main): exact dot product 2.3 to 3.5 ns per value on one thread against 0.6 to 0.9 ns for the block sum, 0.7 to 0.9 against 0.3 to 0.6 ns on 4 threads (`exact_reduction_cost` example); per outer iteration +2 to +7 % on the cavity with 970 225 polyhedra (30 SIMPLEC iterations, 4 threads) and +18 to +25 % on the 64 × 64 cavity (4 096 cells, one thread, where the BiCGStab dot products weigh most); the same iteration counts and results to the printed digits. Gallery 219, recipe 219, case `mesh/exact_reductions.toml`.
- **Pressure values absolute by default, gauge optional (D239, case format 0.7).** Every pressure value of a case file (boundary `pressure` and `total_pressure`, numbers and expressions, `[initial] pressure`, `[pressure] reference_value`) is now an absolute static pressure; `[fluid] pressure_values = "gauge"` keeps values relative to the operating pressure. Each fluid part takes its operating pressure from its own pressure boundaries (static outlets first), or from `[fluid]` / the new `[regions.<name>] operating_pressure`; the reader turns the case into its gauge twin, so the solver is unchanged and an absolute case runs the same bits as its gauge twin, and each gas's density follows the pressure of its own part. The `pressure` field (with the VTKHDF attributes `pressure_values` and `operating_pressure`), probes and the mean pressures of `boundaries.csv` are written in the file's convention; the log (PRS005) and `flow.json` (`pressure_values`) state the convention and the operating pressure of every part. Checks PRS001 (absolute value ≤ 0), PRS002 (a gas below 1 kPa looks like a gauge value), PRS003 (operating pressure from expressions only), PRS004 (one absolute start pressure for parts of different operating pressures). The case-format migration has a second kind of rule, a changed default: files of format 0.6 and older read as gauge values (a note) and keep their results; `foehn case upgrade` writes `pressure_values = "gauge"` into them. New case `cht_two_fluids_absolute.toml` (water at 1 bar, oil at 1.5 bar). Gallery and recipe 220.
- **Start values per region and per fluid part (D238).** `[regions.<name>.initial]` sets `velocity`, `pressure`, `temperature` and `k` with `omega` or `epsilon` of a region (numbers or expressions of x, y, z; a solid takes `temperature` only), before `[initial]` and `[energy] initial`; `temperature = "inlet"` starts a fluid region at the inflow-weighted inlet temperature of its fluid part. Without a start pressure every fluid part now starts from its own pressure boundaries: at their value, or on a Laplace solve between two different values (a total-pressure inlet and an outlet), so a part driven by a pressure difference starts on its pressure line; not with `[initial] pressure`, a reference cell or gravity, so the cases of before keep their start. The log (REG010) and `flow.json` (`start_values`) list every start value and its source; checks REG007 (a key a region table cannot take), REG008 (a value not > 0), REG009 (an `"inlet"` temperature without an inlet). New case `cht_two_fluids_start.toml` (2251 instead of 2616 iterations from a uniform start). Gallery and recipe 221.
- **Docs: multi-rank MPI moves from v1.0 to v1.1 (D235, maintainer decision 2026-11-23).** Section 7a of the requirements, D235, the stage 8 plan and the MPI sizing note say so; W1 (#200) and W2 (#219) stay on `main` as groundwork. The README lists the internal-flow cases of D45 under "What works today", says that GPU results now agree with the CPU to rounding (since W2), and describes v1.0 as runs in one process.

## 0.7 (2026-11-22) – stage 7 (part): energy equation, conjugate heat transfer and agents


**Highlights.**

- **Energy equation of the fluid.** Conservative sensible-enthalpy temperature
  equation with c_p(T), k(T) and μ(T) from the material database (water and
  air tables, NASA-7/9, CHEMKIN reader, user database files), viscous
  heating, volumetric sources, thermal wall conditions (`temperature`,
  `heat_flux`, `heat_flow`, `heat_transfer_coefficient`) and a heat balance
  of every boundary.
- **Conjugate heat transfer.** Solid regions in steady and transient,
  laminar and turbulent flow: one energy matrix over fluid and solids with
  series conductances at material faces, the thermal wall function of the
  flow on the fluid side, contact resistances and thin walls, orthotropic
  solids, region heat sources, per-step `heat.csv` and probes of the
  temperature. Automatic thermal acceleration of solids in transient runs
  (D213) with a conservative restore. Exact checks V7.4, V7.6, V7.36,
  V7.37 and the acceleration checks V7.41 and V7.42.
- **Agents first.** The tool registry (D196): every command of `foehn` and
  every Python function runs through typed tools with schemas, a journal
  with replay (D197), the MCP server `foehn mcp` with read and write roots,
  run limits and study budgets (D198), the live control port with
  `run.status`, `run.stop` and `run.set` (L19), run limitations
  LIM001–LIM007 from the verification status page (D199), and an
  assistant-run heat sink study as gallery 181.
- **Robustness and clean room.** Bounded Rhie–Chow face velocity for
  skewed tetrahedra (D50), `unsafe` only in named modules and a
  broken-input corpus for every reader (D202), the ζ-f and ζ-f₀ wall sink
  that converges with the mesh, manufactured solutions of every
  turbulence model including ζ-f₀, curvature correction and QCR, and the
  clean-room rework of the reference numbers (D201, E1–E10).
- **Engineering gallery.** The stirred tank and the 2 L tank of Fyfe et al.
- **Plans and requirements.** Cycle-averaged CHT (D204), design
  optimisation (step 26), the immersed boundary method (L13, with the
  owner decisions), the adjoint solver (step 27, D220–D224) and the log
  redesign (D214). No code.

**Known limits.** Buoyancy (7b1) and variable density (7c) are not in this
release; periodic meshes with solids are refused (ENE006); the curvature
correction and the explicit QCR stress do not converge at full order on
tetrahedra (see the grades on the verification status page); the GPU path
of the energy equation is covered by host-side changes and was not run on
a device in this release; the generated verification manual was not
regenerated for 0.7.

**Changes.**

- **Engineering Gallery started (application 131).** A new track for industrial cases with complex geometry, next to the feature gallery: the index [docs/applications.md](docs/applications.md) with the check legend and trust levels, the rotating-machinery page, and the first entry, a baffled stirred tank with a three-blade hydrofoil (power number 0.29–0.30, pumping number 0.45 at 2 500 iterations). The entry is a demonstration: the steady frozen rotor does not settle, and the check card says so. The mesh script and the case are in `examples/applications/stirred_tank/`.
- **Mesh grading for the tank.** The tank mesh is graded from the walls, which keeps the blade–hub and sparger corners below skewness 1.1; without it they reach 1.4 and the pressure runs away.
- **Multi-zone SU2 and CGNS meshes for rotor/stator runs (D195, gallery 138,
  recipe 138).** `mesh.file` reads all zones of an SU2 file (`NZONE= n`) or a
  CGNS base into one mesh, each zone a cell zone, the nodes of different zones
  apart, so the interface is two boundaries for `[[sliding]]`. New key
  `mesh.merge_nodes` joins coincident nodes for touching stationary zones.
- **ζ-f and ζ-f₀ converge with the mesh at the wall (stage 6, maintainer
  decision 2026-11-20).** The sink of the k equation is now
  max(k/T_K, 2νk/d²), with d the wall distance and T_K the time scale
  with its Kolmogorov bound. It equals ε at the wall, so k falls like y²,
  and it is k/T_K away from walls, which keeps k positive at a laminar
  leading edge. The sink k/T_K of 6d2 let k fall like y only, and the
  wall value of ε then grew with every refinement: the converged channel
  of ζ-f₀ went from U_b⁺ 17.79 to 18.39 over four meshes. Now it gives
  17.34, 17.54, 17.58, 17.58 (+0.2 % from the DNS on 768 cells across).
  ζ-f₀ takes C_ε1 = 1.4 (1 + 0.009/ζ) in place of the printed
  1.4 (1 + 0.012/√ζ), which gives U_b⁺ −11 % with a consistent sink. The
  flat plate (C_f +1.8, +0.2, −0.2 % from White on three meshes, GCI 0.2 %) and the
  step (x_r/H 6.42) stay in their bands. The impinging jet converges with
  the mesh, but at Nu₀ = 196, +38 % from the experiment (the
  stagnation-point excess of k; finding). The ζ-f plate now converges
  (C_f +0.05 % from White on the middle mesh; before, it stopped at the
  iteration limit at +24 %).
- **New keys:** `turbulence.k_sink` (`"wall"`, the default; `"epsilon"`,
  the papers' −ε; `"kolmogorov"`, the old ζ-f₀ default) and
  `[turbulence.constants] c_epsilon1_power` (1, or ½ for the printed
  C_ε1″/√ζ of Popovac 2023).
- **Fix:** the ambient (sustaining) source of k in ζ-f and ζ-f₀ is the
  sink at the ambient state, so the free stream holds its k for every sink
  form.
- **The channel runs of the GCI study use the coupled algorithm**, at
  most 3 000 iterations each: ζ-f₀ converges to 10⁻⁹ in 436 to 883
  iterations instead of up to 35 000 with SIMPLEC, the k-ε models in
  under 700, ζ-f in under 2 600, with the same U_b⁺. SST on the finest
  mesh and EB on the two finest stop at the limit with a residual near
  10⁻⁷, within 0.3 % of their converged values (finding; the docs keep
  the SIMPLEC values of #128). The plate runs of ζ-f and ζ-f₀ use it too
  (178 to 496 iterations).
- **The channel case files of ζ-f and ζ-f₀ use the coupled algorithm**
  (about 230 and 370 iterations instead of 2 100 and 3 700).
- **The ζ-f plate converges** (`require_convergence = true`): C_f +2.0 %
  from White on 64 × 48 cells, +0.03 % on 128 × 96 (before +5.1 % with
  the k floor of the leading edge).
- **The inlet table of the impinging jet** (`impinging_jet_profile.csv`)
  is made again from the pipe flow with the new sink.
- **Gallery 141 and recipe 141**: the sink of k with two field images
  (the ζ-f plate near its leading edge, the wall layer of the jet).
- **Finding:** in the test of a turbulence patch carried by the rotor
  (`tests/sliding.rs`), the imprinted run of ζ-f₀ at a Courant number of
  1.7 drives ζ to its cap and diverges with any sink of k that is ε at the
  wall (the new default and the papers' −ε); k/T_K held there. The
  imprinted run of the test now takes half the time step (Courant 0.85).
- **Robust on skewed tetrahedra: bounded Rhie–Chow face velocity (D50).** On raw Gmsh tetrahedra, turbulent rotor cases (the stirred tank) still diverged with the cell-quality remediation. The cause was the face velocity of the mass flux, which is moved to the face centroid with the unlimited cell gradients. On skewed faces that feeds a velocity mode back into continuity with a gain above one. The remediation now also sets `solver.face_velocity = "bounded"`, the mean of the two limited extrapolations to the face centroid. It is exact for a linear field and stays between the values of the two cells. Meshes without skewed faces are unchanged. The new opt-in `solver.transposed_stress = "trace-free"` drops the grad-div part of the explicit transposed stress in turbulent flow.
- **Kernels: density per cell and per face (stage 7.0b).** The flux,
  momentum, scalar and turbulence kernels read ρ from cell and face fields
  instead of one number, on the CPU and the GPU. Results are bit for bit
  unchanged; the fields carry the variable density of stage 7.
- **Manufactured solutions of every turbulence model (stage 6
  specification 9.2).** `turbulence::mms` solves the turbulence equations
  of SST, the standard and the realizable k-ε, k-ε-ζ-f and the
  elliptic-blending k-ε alone in a frozen cellular flow with smooth
  manufactured k, ω/ε, ζ/φ, f/α and wall distance and every source term
  active; the L2 errors converge at order 1.8–2.3 on hexahedra, polyhedra
  and triangular prisms. New: `Flow::turbulence_iteration`,
  `Turbulence::set_added_zeta_sources` (with an added right-hand side of
  the f/α equation in the kernel) and `Turbulence::set_zeta_fields`.
- **Fix: realizable k-ε C_μ with the deviatoric strain.** W̃ of Shih et
  al. now comes from the trace-free strain; with the discrete trace it
  jumped across its range where the strain vanishes.
- **Requirements: oriented anisotropic material properties (L48).** Material
  frames for orthotropic conductivity and permeability in laminations,
  windings and magnets of e-motors; recorded with L30. No code.
- **Assessment: the ArtCraft development method.** `docs/assessments/artcraft-development-method.md` compares how the ArtCraft Crafting Apps are built with Foehncraft's practice and lists open questions for the maintainer (tool registry, mandatory roots for agents, `AGENTS.md`, cost gate, verification grades, clean room). No behaviour changes.
- **Materials: thermal data (stage 7.0c).** Every material may carry a
  specific heat c_p and a thermal conductivity k (any property form, or
  orthotropic with two axes). Solids need density, c_p and k (MAT006).
  User material database files (`[materials] include`, `FOEHN_MATERIALS`)
  extend the built-in database; `foehn materials --include FILE` lists them.
  Water and air have c_p and k tables from the IAPWS-95 and IAPWS 2011 (water)
  and Helmholtz-equation (air) formulations, evaluated with CoolProp 8.0 (MIT).
  NASA-7 and NASA-9 specific-heat forms and a CHEMKIN reader are in.
Record the ArtCraft challenge decisions D196-D203 and the L7 GUI rules; docs only.
- **Energy equation of the fluid (stage 7a1).** `[energy]` solves the
  temperature of the fluid, conservative in the sensible enthalpy, with
  c_p(T), k(T) and μ(T) from the material or from `[fluid] specific_heat`
  and `conductivity` (μ(T) reaches the momentum equation;
  `temperature_dependent = false` keeps the reference values). Viscous
  heating, volumetric sources and exact solutions. Walls take
  `temperature`, `heat_flux`, `heat_flow` (W) or
  `heat_transfer_coefficient` with `ambient_temperature` in
  `[boundary.<name>.energy]`; inlets take `temperature`. The report has a
  heat balance and the heat flow of every boundary. The condition follows
  from the keys (no `type` key). The thermal set-up check gives THM001 to THM005 and THM009 to
  THM011 (undetermined temperature level, heat with no way out,
  conditions on the wrong boundary kind, values out of range, adiabatic
  walls listed, tables without `[energy]`, malformed tables, inlets
  without a temperature); ENE006 for settings this version does not
  have. Checks V7.1 and V7.2 at second order (gallery and
  recipe 154).
State in D203 that Python stays the user front end.
- **Solid regions and conjugate heat transfer (stage 7d1).** A region of
  kind `solid` (`[regions.<name>] kind = "solid"`, its cell zones and a
  solid material with density, specific heat and conductivity) now joins
  the energy equation: the flow runs on the fluid cells, where the faces
  against a solid become the no-slip wall `interface-<region>`, and the
  temperature runs on all cells as one matrix, with the series conductance
  of the two half cells at every face between materials. The report gives
  the heat flow and mean temperature of each interface; the heat balance
  of the whole domain closes to round-off. The box generator takes
  `zones = [{ name, lower, upper }]` to mark cell zones by centroid.
  Steady laminar cases only for now: transient runs, turbulence, restart
  and passive scalars together with solids are refused (ENE006), as are a
  solid without a complete material (MAT006), solids without `[energy]`
  (REG001) and unknown zones (REG002). Check V7.4 (a composite wall with
  conductivity ratios 1 : 100 : 10⁴, exact to round-off) and a heated wall
  under a channel flow (gallery and recipe 156).
- **Requirement D204: cycle-averaged conjugate heat transfer for periodic flows** (engine exhaust manifolds), stage 7 page §9d: automated loop of transient fluid cycles with frozen solids, per-face cycle-averaged heat-transfer coefficient and reference temperature, steady solid solve, new wall temperatures until the tolerances are met. Plan: turbulent (7d5) and transient (7d6) CHT before buoyancy; checks V7.36–V7.40.
- **Turbulent conjugate heat transfer (stage 7d5).** Solid regions now
  work with every turbulence model. The fluid side of each fluid–solid
  interface is the thermal wall function of the flow (Kader or
  Jayatilleke, D135), h_w = ρ c_p u*/T⁺, in series with the solid's half
  cell, q = (T_P − T_N)/(1/h_w + δ_N/k_s); y* and μ of the first fluid
  cell are taken in every outer iteration, the fluid conducts with
  k + c_p μ_t/Pr_t, and μ(T) goes back to the laminar viscosity of the
  turbulence model. Check V7.36: a turbulent channel over a conducting
  wall gives the same heat flow as the fluid-only path with the wall
  function in series with a convection condition, to 10⁻⁴ for k-ε and
  SST (`cht_turbulent_channel.toml`). Gallery and recipe 158: a finned
  aluminium heat sink in a turbulent air channel
  (`cht_heat_sink_turbulent.toml`).
- **Fixes.** A `[[schedule]]` entry no longer drops the energy and scalar
  sub-tables of the boundaries (an energy case with an inlet and a
  schedule was refused). A temperature that turns NaN in a diverging run
  is reported as a divergence instead of stopping in the property
  interpolation.
- **Transient conjugate heat transfer (stage 7d6).** Solid regions now
  work with a `[time]` table. The fluid and the solids share one energy
  matrix with the time terms ρ c_p V/Δt of each cell's own material, so
  the interface needs no coupling iteration and has no time lag; the
  temperature's time levels follow those of the flow through adaptive,
  rejected and rewound steps. The heat balance gains the heat stored per
  region, and every transient run with the energy equation writes it per
  step to `heat.csv` (and to the run record), with the heat flow through
  each interface; the report gives the largest relative imbalance of a
  step. Probes give the temperature (`<probe>_T`), in a conjugate case on
  the whole mesh, solids included. Check V7.6: two bodies brought into
  contact keep the exact contact temperature (to 10⁻¹² K at 500 s) and
  follow the erf profiles at second order in space (2.02, 2.00) and time
  (2.05, 2.02) (`cht_contact_transient.toml`); check V7.37: the heated
  wall switched on closes its balance to 2·10⁻¹¹ in every step and ends
  at the steady solution (`cht_heated_wall_transient.toml`). Gallery and
  recipe 159.
- **`erf` and `erfc` in the expression language**, written in-house like
  the other functions (bitwise the same on every backend, within a few
  ulp of the C library), for exact solutions of transient conduction.
- **Sweeps.** A transient sweep over levels now checks the scalars with an
  exact solution (`scalar_max_error`, `scalar_order`) as a steady one
  does; a time sweep of a conjugate case takes the temperature on the
  whole mesh, and a fluid at rest no longer gives a NaN velocity order.
- **Contact resistance, orthotropic solids and region heat sources
  (stage 7d2).** `[interfaces.<name>]` puts a contact resistance
  (`contact_resistance`, m²K/W) or a thin wall (`thin_wall` with
  `thickness` and `conductivity` or `material`, the resistance t/k) into
  the faces between two regions, fluid–solid or solid–solid; the face
  conductance is the series of the two half cells and the resistance, and
  the report gives the heat flow and temperature of every pair of regions
  (`interface-<solid>`, and `interface-<a>-<b>` between two solids). Solid
  materials may now have an orthotropic conductivity (three principal
  values along two axes, each a form of T), oriented per region with
  `[regions.<name>] axes`: the matrix takes the conductivity of the face
  normal, the tangential rest of the flux is a deferred correction.
  `[[energy.sources]]` heats one region with `power` (W, spread by volume)
  or `power_density` (W/m³). Codes CHT004 and ENE008.
- **Exact interface flux on skewed meshes.** The cells next to a region
  interface take one-sided least-squares gradients (the face temperature
  of their own side in place of the cell across), and the interface flux
  uses the face-normal temperatures of both sides (D157 §9.2): a
  piecewise-linear temperature is exact on any mesh and at any
  conductivity ratio. Check: the patch test `cht_orthotropic_patch.toml`
  (a laminate with axes turned by 30°, a fluid at rest and a block behind
  a contact resistance, on a mesh perturbed by 25 %) is exact to
  3·10⁻¹¹ K; V7.4 with a contact resistance and a thin wall matches the
  series formula to 10⁻⁹. Gallery and recipe 160: a 1 W chip on a thermal
  pad on a circuit board with copper planes (`cht_circuit_board.toml`).
- **Heat balance on skewed meshes.** The reported conduction through a
  boundary with a fixed temperature now includes the non-orthogonal part
  of the flux, as the matrix has it, so the balance of the energy equation
  closes on skewed meshes too.
- **Generated meshes.** With `perturb`, nodes on a face plane of a `zones`
  box now move only along the plane, so the interfaces between the zones
  stay planes.
- **Stirred-tank images and the Fyfe 2 L tank.** The engineering-gallery tank (entry 131) now has velocity sections and an impeller picture. New entry 161 builds the 2 L lab tank of Fyfe et al. (OPRD 2024) from the paper's supporting information, runs it with the moving reference frame at 200 rpm and compares velocity planes and profiles with the paper's published CFD (power number about 2.0 against 1.8 from the paper's correlation). `tools.docs.images` also sizes images on the applications pages.
- **Rules and lessons in the repository.** New `AGENTS.md` holds the standing rules for agents and contributors as MUST and SHOULD, with the exact checks to run before pushing; new `docs/pitfalls.md` keeps the lessons of earlier work and the experiments not to repeat (steady-run budget and stopping, coupled-solver variants, skewed tetrahedra, observers, timing, iteration counts in tests) (D200). The pull request template asks what ran and what did not, and why (D203).
- **Stage 7 plan in the repository.** The working plan of stage 7 (pull request cut, lanes, decisions and status per pull request) is now `docs/requirements/stage7-plan.md`, linked from the stage 7 specification (D200).
- **One registry of tools (D196, part 1).** New crate `foehncraft-tools`: every engine function a front end calls becomes a typed tool with a stable id, a contract version, an action kind (read, write files, start a run) and input and output schemas from the same structs. `foehn commands` prints the catalogue as JSON (`docs/tools.md` is generated from it), `foehn call <id> --input file.json` runs any tool from JSON and prints a result envelope with status, exit code and diagnostics. In: the system, case-schema, case-check, case-resolve, diagnostic-code, material and expression tools; `foehn info`, `bench backends`, `schema`, `materials` and `flow --check` now go through them with unchanged text, JSON and exit codes. New commands `foehn case resolve`, `foehn diag codes` and `foehn expression`; new codes `TOOL001` and `TOOL002`.
- **Verification status page (D199, part 1).** Every feature a case file can switch on (91 rows: meshes, numerics, solvers, boundary conditions, turbulence models and wall treatments, heat transfer, energy, conjugate heat transfer, rotating machinery, runs, GPU and Python) has a grade, verified, partial or unverified, on the generated page `docs/verification/status.md`, with the evidence that checks it (cases with the bands of the verification manual, tests, recorded runs) and the known gaps. The grades are computed by `tools/release/verification_status.py` from the hand-written table `docs/verification/features.toml` and the manual, never typed in; CI fails when the table names a case, test or page that does not exist, leaves a catalogue case without a feature, or disagrees with the page. `docs/verification/grades.json` carries the same for the limitations of a run (part 2). First grades: 39 verified, 48 partial, 4 unverified (mass-flow inlet, static-pressure inlet, total-pressure outlet, buoyancy).
- **Iteration budget and diagnosis of steady runs (D198 (d)).** `foehn flow --check`, the log and the run record show the iteration budget and where it comes from. At `[run.limits] diagnose_at` (default 2000) a steady run that has not converged is diagnosed from its residuals: the trend of each equation over the last 500 iterations, the verdict (on track, slow, stalled, rising, oscillating) and advice, as a `diagnosis` row of `run.jsonl` and in the log; `diagnosis = "stop"` stops a run off track (exit code 3, `RUN017`). A budget above 10 000 iterations draws `RUN021` in the check. The diagnosis only reads the residuals: fields and residuals are bitwise those of a run without it.
- **Budgets per study (D198 (c)).** `[run.limits] study_cell_hours`, `study_gpu_hours` and `study_output` bound what all runs of a study spend together, kept in `study_budget.jsonl` next to the variant directories. The `budget` row of `run.jsonl` shows the D81 estimate (now with cell-hours and GPU-hours) beside each budget, the spend so far and what is left; a run that spends the rest stops (`RUN018`), the next one does not start (`RUN019`), an estimate that does not fit warns (`RUN020`). Gallery and recipe 166, case `cylinder_steady_diagnosis.toml`.
- **`unsafe` only in named modules (D202).** The workspace now denies `unsafe_code` and clippy's `undocumented_unsafe_blocks`. Twelve named modules allow unsafe code (the kernel bodies, the CUDA crate, the CPU and SELL-C backends, the host executor, the hypre interface and three tests of the kernel bodies); `python3 -m tools.check.unsafe_modules` lists them with their reasons and fails on `unsafe` anywhere else (CI). Six unsafe blocks got their missing `// SAFETY:` comment; the code is unchanged.
- **Broken-input corpus for every reader (D202).** Truncated files, damaged numbers, dropped and repeated lines, flipped bytes, garbage, the files of other formats and damaged CGNS nodes are fed to the Gmsh, SU2, industry .msh, VTK/VTU, OpenFOAM and CGNS readers, and damaged case files to the flow, mesh, scalar, Poisson and benchmark case readers. Each must end in an error with a diagnostic code, never a panic, an abort or a hang. The corpus found allocation aborts from counts a file declares (a mesh file declaring 10^14 elements aborted the program) and a read past the end of an OpenFOAM file; the readers now check declared counts against the file size and use checked arithmetic on ranges. Valid files read exactly as before.
- **New diagnostic codes `MESH003` and `CASE010`.** A mesh file that cannot be read (missing, unknown format, truncated, damaged) now ends in `MESH003` instead of `GEN001`; a case file that a reader refuses for a reason without a more specific code yet ends in `CASE010`. TOML and read errors of the mesh, scalar, Poisson and benchmark case files get `CASE001` to `CASE009` like the flow case files.
- **Runs and files as tools; the crate layering check (D196 part 2, D203).** New tools `case.estimate`, `case.upgrade`, `mesh.process`, `flow.run` (streams the run record and stops on request), `result.read` and `post.derive`; `foehn mesh`, `flow`, `case upgrade` and `post derive` go through them with unchanged text, JSON, exit codes and bitwise-equal results. Every function of the Python native module is now a wrapper of its tool, and `foehncraft.call(tool, **fields)` and `foehncraft.commands()` reach any tool from Python. `cargo xtask layering` runs in CI: crate dependencies must follow the layers, and the command line and the Python module call the engine only through the registry.
- **Requirements step 26: design optimisation.** Decisions D205–D212, L49 and the immersed-boundary method of L13 (cut cells as a mesh operation, Brinkman topology pre-stage): a differentiable chain of typed tools for outside optimisers, inexact one-shot steps, multi-fidelity trust regions with PyAeroFlow, gradient-enhanced Bayesian optimisation, surrogates from our own runs, optimisation as an agent tool with budgets, and zonal optimisation with adjoint-corrected boundaries ([step 26 page](docs/requirements/step26-design-optimization.md)).
- **Limitations of a run (D199, part 2).** Every result summary (`result.json`, `foehn flow --json`, Python `Result.limitations`) carries a `limitations` list with codes LIM001 to LIM006: a feature in use graded partial or unverified on the verification status page (the grades are compiled into the binary), a feature outside its validated range (first-cell y⁺, Reynolds, Prandtl and Courant numbers, skewness), a steady solve that stopped before its tolerance, one mesh only (no discretisation uncertainty), a GPU that is not verified (Tesla T4 so far), and automatic mesh remediation. The last frame of the log reads "Run finished with N limitations" and lists them, and `flow.md` starts with them. Status and exit code stay as they were (`finished`, 0); no flow result changes. Gallery 170 shows the grades per area and the raw Gmsh pipe with its three limitations; recipe 170 says what to do about each code.
- **Studies as tools; every command through the registry (D196 part 3).** New tools `study.scalar`, `study.poisson` and `study.g1`; `foehn scalar`, `poisson` and `g1` go through them with unchanged text, JSON, exit codes and results, so every command of `foehn` and every Python function now runs through the 19 tools of `docs/tools.md`. The command line depends only on `foehncraft-tools`, `foehncraft-flow` and the build crates, and `cargo xtask layering` rejects direct paths into the mesh, fv, bench, parallel and kernel crates from the front ends. Gallery 171 (the catalogue an agent reads), recipe 171 and the case page `docs/cases/tools.md` with JSON inputs in `examples/cases/tools/`.
- **Journal of tool calls and replay (D197).** `--journal FILE` (or `FOEHN_JOURNAL`, also read by the Python package) appends every tool call with its typed input (defaults filled in), status, exit code and duration to a JSON-lines journal (`foehn.journal`). A run writes the call that started it into `run.jsonl` (`{"type": "call"}` after the header; results unchanged). `foehn run --script FILE` (tool `journal.replay`) replays a journal or a run record without a window, skips calls refused when recorded, and stops at the first call that ends otherwise (`TOOL005`, exit 1) unless `--keep-going`. New codes TOOL003 to TOOL005. Gallery 172, recipe 172, `examples/cases/tools/cavity_session.jsonl`.
- **Requirements: layered distance-field immersed boundary (L13).** L13 target: wall on a thin layer mesh grown from a signed distance field at program start, outermost iso-surface as the smooth cut, imprint join; result of a 2D prototype (finned wall, narrow gap) on the [step 26 page](docs/requirements/step26-design-optimization.md#9-prototype-of-the-layered-distance-field-boundary-2d-2026-11-21).
- **Limitations in the tool-result envelope (D199, D196).** `foehn call` and `foehncraft.call` now copy the `limitations` of a tool's output (`flow.run`, `result.read`: LIM001 to LIM006 of the result summary) into the envelope's `limitations`, so an agent sees them without opening the result. Status, exit codes and results are unchanged.
- **MCP server `foehn mcp` (L18, D198 (a), (b), (e)).** An assistant (an MCP host) reaches every tool of the registry by its id over the Model Context Protocol on standard input and output, through the same call as `foehn call`, with progress notifications and cancellation (a cancelled run stops with a restart file, exit code 3). The server refuses to start without `--read-root` and `--write-root` (`MCP001`). An action table per project (`foehn-mcp.toml`, outside the write roots) sets each kind of action, start a run, exceed the estimate caps, write outside the write roots, overwrite results, publish, to default, allow, ask or refuse; "ask" puts the question to the person through the host (MCP elicitation), answered once or always. A run started through MCP needs `[run.limits] max_wall_time` and `max_output` (`MCP002`, with the fix). Every call is journaled with `"via": "mcp"` and the approval, so `foehn run --script` replays the session (refused calls skipped). New tool `result.page` pages the histories of a run (residuals, monitors, probes, statistics, the run record) by cursor; fields are named by path only. Tools tell what a call would write (`effects`), the approvals live in `foehncraft_tools::approval`. New codes TOOL006, MCP001 to MCP006. Guides [agents.md](docs/agents.md), [troubleshooting](docs/troubleshooting.md) and [install and update](docs/install.md) (D203). Gallery 175, recipe 175, `examples/cases/tools/mcp/`. Flow results unchanged.
- **Clean-room rework of the reference numbers (D201, audit E1 to E10).** No result of another solver is a reference any more. The plate of SST is checked against the Coles–Fernholz fit to measured layers (+1.45 % at Re_θ 7 848, band ±8 %) and White's correlation (−6.1 %, band widened from ±5 % to ±8 % for SST by the maintainer), with our own four-mesh Richardson value (2.7385e-3, GCI 1.76 %); `plate_channel_gci.py` and `tools/plot/sst_chart.py` compute the fit from the run's own profile and the TMR values are gone from the studies, cases, docs and the chart. The wall constants of `automatic` (n = 1.2, y₀ = 5), first fitted to the value of another solver, were rechecked against our own result on a 10-point grid and stay (largest deviation 2.5 %). The step no longer quotes a result of another code; the channel of the elliptic-blending model is judged against the DNS only (the test is `eb_channel_against_the_dns`); the "model in the thesis" column of the planned high-Pr tests and the Manceau entry of `DATA_SOURCES.md` are gone; DNS stays an accepted class (rule 5 of `DATA_SOURCES.md`, D201 and AGENTS.md say that D201 targets code-to-code RANS/CFD numbers). Entry 161 (Fyfe 2 L tank) no longer compares with the paper's CFD planes (script and figures removed); the bottom is rebuilt from the chamfers of the Supporting Information (read as one cone, flat to r = 7.5 mm, 15 mm high), the power-number reference is the measured literature band 1.0 to 1.7 (the earlier run gave 2.0: a finding), and the new `tracer.toml` with `mixing_time.py` sets up the mixing-time check against Table 3 of the paper (18.7 s, 200 rpm baffled) and the Grenville correlation; the runs wait for the maintainer's own mesh. New figure `fyfe_geometry.png`. Gallery 161 and recipe 161 reworked.
- **Live control port (L19, D198 (f)).** A run started with `foehn flow --control-port`, or any `flow.run` through `foehn mcp`, listens on a port of `127.0.0.1` only, with a random token in `control.token` (mode 0600 on Unix) beside `control.json` in its output folder; both disappear when the run ends. New tools `run.status` (the last iteration or step with its residuals, the wall time, what the run did with earlier changes), `run.set` (run-time settings, the keys a re-read may change, never `run.limits.*`) and `run.stop` (restart file, final output, exit code 3); new action kind `control`. Changes are applied after an iteration or step, checked against the case then (`RUN024` for one that does not fit), and written to the run record with the equivalent `[[schedule]]` entry (`RUN022` to `RUN024`, `TOOL007`). `foehn mcp` answers calls of the kinds read and control while a run is going, so an assistant can watch and stop a run it started; a journal replay skips live calls. Gallery 177, recipe 177, `examples/cases/tools/control/`, guide section in [agents.md](docs/agents.md). Flow results unchanged.
- **Requirements: staged plan for the immersed boundary method (L13).** Five stages (geometry kernel, penalisation pre-stage, cut cells, layered distance-field boundary, automatic hand-off to a body-fitted mesh) with verification cases, gallery cases, adjoint and CHT interaction, tool interfaces and open owner decisions; see the [L13 plan](docs/requirements/l13-immersed-boundary-plan.md). Plan only, no code.
- **Requirements step 27: staged plan for the adjoint solver (L17).** Proposal page with discrete against continuous adjoint (literature and computer-graphics benchmarks), a scatter-free reverse sweep on the D59 kernels, stages A0 to A6 (spike, steady laminar, geometry chain and morphing, turbulence, CHT, transient with checkpointing, extras), a gradient verification ladder, the tool and gradient interface, memory and cost relations, proposed entries D213 to D217 and L50, and ten open questions for the maintainer ([step 27 page](docs/requirements/step27-adjoint-solver.md)). Nothing is decided yet.
- **Thermal acceleration of solids in transient conjugate heat transfer (D213).** `[energy.acceleration]` scales ρ c_p of the solid regions by a factor (given, or `"auto"`: measured after the first window from each solid's conductance to the flow and its heat capacity, so that its time constant becomes one window, two periods in a periodic flow) until their temperatures have settled, then restores the true ρ c_p: at once in a steady flow, raised geometrically over `restore_ramp` periods in a periodic flow, where a jump would leave part of the accelerated swing in the deep solid. The steady and cycle-mean states are those of the true solids; the heated wall of gallery 159 gets there five times sooner, and with a periodic inlet the ramp keeps the cycle mean within 0.0025 K where a jump leaves 0.24 K. `heat.csv` books the heat the true solids would have stored as `inertia_scaling`; the report gives the measured conductance, time constant and factor, the restore times and from when the history counts as physical. Codes ACC001–ACC004; checks V7.41, V7.42; gallery and recipe 180.
- **An assistant runs a heat sink study through `foehn mcp`.** The fin-pitch sweep of the finned heat sink (four pitches, 24 to 48 mm) was run by an assistant under run limits and a study budget, with the refusals of the action table shown (no run limits `MCP002`, a folder outside the write root and a mesh over the cell cap `MCP003`), live status of a running case, histories read by page and a closing report with its limitations. The recorded journal replays with `foehn run --script`; a replay gives byte-identical residual histories. New: `tools/agent/stdio_host.py`, a small host that keeps `foehn mcp` open behind a socket for scripts and for assistants without MCP registration; figure tools `tools/plot/heat_sink_study.py` (the fields and the numbers) and `tools/plot/heat_sink_agent.py` (the session timeline with its refusals and budget, the speed fields and the temperature the assistant read). Gallery, recipe, `examples/cases/tools/mcp/heat_sink_study/`, the transcript in [agents.md](docs/agents.md). No engine change.
- **Requirements: log redesign review (D214).** The console log redesign is built (D125 to D128); the maintainer added `[log] detail`, a schedulable `log.columns`, a Limitations block at the start and an Events block at the end; see the [log review](docs/requirements/log-redesign-review.md). Plan only, no code.
- **Requirements: adjoint plan decisions (L17, step 27).** The maintainer's answers to the ten questions: discrete adjoint on the converged residual (D220), scatter-free reverse sweep from local dual Jacobians with a time-boxed spike on a compiler reverse-mode tool (D221), a gradient verification ladder including a whole-solver complex step, which makes the flow solver generic over `Real` (D222, stage A0b), adjoint tools and gradient contract (D223), non-chaotic transient adjoint only (D224), chaotic-flow sensitivities as research item L51; L17 staged A0 to A6, first demonstration a laminar bend pressure drop ([step 27 page](docs/requirements/step27-adjoint-solver.md)).
- **Manufactured solutions of k-ε-ζ-f₀, the curvature correction and the
  QCR (stage 6 specification 9.2).** The harness of PR #148 now covers
  ζ-f₀ (orders 1.85–2.27 on hexahedra, polyhedra, tetrahedra), the
  curvature correction of SST in a second prescribed flow whose strain axes
  turn (1.9–2.1 on hexahedra and polyhedra) and the explicit stress of the
  QCR2000/QCR2013 (order 2 on regular hexahedra and polyhedra). Findings,
  not fixed here: the curvature correction does not converge on tetrahedra
  (DS_ij/Dt from the least-squares gradient of the gradient), and the
  divergence of the explicit QCR stress is first order on tetrahedra and
  does not converge on randomly perturbed meshes. New:
  `Flow::explicit_stress_force`. The grades of the three features list
  the gaps. Gallery and recipe 184.
- **Requirements: L13 plan decisions.** The maintainer's answers to the eleven open questions are recorded in the [L13 plan](docs/requirements/l13-immersed-boundary-plan.md#9-owner-decisions-2026-11-22): tolerant dirty STL with Crane's methods as candidates, merged small cells, own near-body refinement, a 3D Python prototype before Rust, and a new stage 5 for prescribed rigid motion.
- **Requirements: ids D225 to D234 for the immersed boundary stages.** Geometry kernel, penalisation pre-stage, cut cells, layered boundary, hand-off and rigid motion are entered in the requirements table.

## 0.6 (2026-11-20) – stage 6: RANS turbulence, heat transfer and rotating machinery

**Highlights.**

- **RANS turbulence, six models.** k-ω SST 2003 (Menter, Kuntz & Langtry)
  with production limiters, sustaining terms and rough walls; standard and
  realizable k-ε; k-ε-ζ-f (Hanjalić, Popovac & Hadžiabdić 2004);
  k-ε-ζ-f₀ (Popovac 2023); the elliptic-blending k-ε (Billard & Laurence
  2012). One kernel source for the CPU and the GPU, the exact or the
  Poisson wall distance, inlet turbulence from intensity and length scale
  or viscosity ratio.
- **Wall treatments.** `low-re`, the SST `automatic` treatment that holds
  C_f within −2.6 to +2.4 % for first-cell y⁺ from 0.24 to 85,
  `scalable`, `standard`, `compound` and `compound-2023` wall functions,
  rough walls (Aupoix for SST, Cebeci & Bradshaw for the k-ε family).
- **SST options.** The curvature and rotation correction (Smirnov & Menter
  2009), a whole domain in a turning frame (`flow.frame_rotation`), and the
  quadratic constitutive relation QCR2000/QCR2013 for the secondary flow of
  non-circular ducts.
- **Heat and mass transfer in turbulent flow.** Passive scalars with
  ν_t/Pr_t diffusion, the Kader and Jayatilleke thermal wall laws, the
  Kays–Crawford turbulent Prandtl number and a high-Prandtl variant with
  variable properties (P-function); periodic boundaries with a heat-flux
  jump for developed heated channels and pipes.
- **Rotating machinery.** The moving reference frame (steady and
  transient), the sliding mesh by conformal stepping and by imprinting the
  interface at every step, several rotors at their own speeds, interfaces
  of any shape of revolution (cylinders, discs, cones), every turbulence
  model on all of them, speeds as `omega` or `rpm`; torque, shaft power,
  the angular-momentum balance and machine performance (head,
  efficiencies, Euler work); relative and blade velocities as derived
  fields.
- **Faster steady runs.** The coupled pressure–velocity algorithm
  (matrix-free, flexible GMRES with a SIMPLE-type preconditioner) with
  pseudo-time steps and a reduction multigrid for momentum and the
  turbulence equations: the backward-facing step settles in about 70
  outer iterations instead of about 600 with SIMPLEC.
- **Meshes from other tools.** SU2, OpenFOAM polyMesh, CGNS (HDF5), the
  face-based industry `.msh` and VTK (`.vtk`, `.vtu`) readers behind one
  mesh-format interface, besides Gmsh, and meshes written as `.vtu`; removed boxes in
  the built-in mesher (a backward-facing step) and annuli for rotors.
- **Results and verification.** Derived turbulence fields (time and length
  scales, Reynolds stresses, wall fields with the viscous weight), time
  means, RMS and covariances of transient runs, the grid convergence study
  of all models on the plate and the channel, the CPU–GPU parity run of the
  turbulence models (14 cases bitwise equal on a Tesla T4), and the
  published sources of all reference data
  (`docs/verification/DATA_SOURCES.md`).
- **Run experience.** The rewritten log with framed blocks and a
  configurable table, case format 0.6 with `foehn case upgrade`, solver
  settings per equation, settings that change during a run
  (`[[schedule]]`), automatic remediation of skewed tetrahedra (D50).
- **Requirements for what comes next.** Stage 7 (energy, buoyancy,
  conjugate heat transfer, thin walls and the heat of the wall film),
  data-driven models (D165–D169), LES and high-Prandtl flows, the
  elliptic-blending Reynolds-stress model (L47) and an applications track.

**Validation in numbers.** TMR flat plate C_f(0.97) +0.37 % from the TMR
value with SST (GCI 1.87 %), −2.6 to −0.3 % from White with scalable k-ε
for first-cell y⁺ 1 to 100, +0.5 % with EB; channel at Re_τ 395 U_b⁺
−0.7 % from the DNS with SST, EB C_f 97.8 / 99.0 / 99.1 % of the DNS at
Re_τ 180 / 395 / 590; backward-facing step x_r/H 5.372 with k-ε (+0.5 %
from the published k-ε, GCI 1.94 %), 6.296 with k-ε-ζ-f₀ (+0.6 % from the
experiment), 6.747 with SST (+7.8 %); impinging jet Nu₀ −0.2 % (SST) and
+7.2 % (k-ε-ζ-f₀) from the experiment; heated channel Nu within −2.6 to
+1.0 % of the DNS at Pr 0.71 for Re_τ 180 to 1020; heated pipe Nu 182.6
against Gnielinski's 180.2; Taylor–Couette flow in a moving frame at
observed order 2.3–2.4.

**Known limits.**

- **k-ε-ζ-f₀ near the wall.** Below first-cell y⁺ 1 the channel is not
  grid-convergent: U_b⁺ drifts up with refinement (17.79, 17.84, 18.11,
  18.39 on levels 0 to 3 against the DNS 17.55), because the k sink of the
  model is linear in k at the wall. A consistent sink is being worked out
  and will come in a later release; meshes with first-cell y⁺ of about 1
  give the values above.
- **k-ε-ζ-f** does not converge on the finest channel mesh of the GCI study
  in 40 000 iterations, and its plate boundary layer stays laminar from the
  TMR free stream.
- **ζ-f and EB on the step and the jet.** The reattachment length of ζ-f
  (7.74) and EB (7.56) is outside its band on the middle mesh (their
  finest mesh is still to run); Nu₀ of the jet is +22.9 % (ζ-f) and +76 %
  (EB).
- **SST plate order.** The observed order of C_f on the TMR plate is 0.43,
  below the band of the specification (the GCI is 1.87 %).
- **Realizable k-ε** gives 3 to 7 % low friction; the compound treatment
  overpredicts the wall shear below y⁺ 30.
- **Open checks that need the maintainer or data:** the GPU run of the two
  SST options (curvature correction, QCR) on the Colab T4; the GCI levels 1
  to 3 of the corrected study on the maintainer's machine; two DNS values
  (the rotating channel of Kristoffersen & Andersson 1993, the square duct
  of Pinelli et al. 2010); the NASA wall-mounted hump data (host not
  reachable from the build machine); manufactured solutions per
  turbulence model.

The parts in detail, in the order of their pull requests (the first
entries, before the fragments of `changelog.d/`, are at the end):

- **Pull requests no longer conflict on bookkeeping.** Changelog entries
  are fragments in `changelog.d/` that the release collects
  (`tools/release/changelog.py`); new gallery and recipe entries take the
  number of their pull request; the number tables of `docs/gallery.md` and
  `docs/recipes.md` are regenerated after each merge by the workflow
  `docs-index.yml` (`tools/docs/indexes.py`); topic pages merge with git's
  union driver. CI checks the lock file of the Python crate first. Rules in
  CONTRIBUTING.md, "Working in parallel".
- **Stage 6 specified (RANS turbulence and wall treatments).**
  `docs/requirements/stage6-turbulence.md` with decisions D129–D139:
  k-ω SST 2003 with Kato–Launder and Durbin production options, standard
  and realizable k-ε, k-ε-ζ-f, all-y⁺ momentum wall treatments, the
  thermal law of the wall (Kader, Jayatilleke) with constant or
  Kays–Crawford turbulent Prandtl number, turbulence numerics, checks,
  case keys, and a verification suite with GCI pass bands (flat plate,
  channel at Re_τ 180/395/590, backward-facing step, impinging jet). The
  elliptic-blending k-ε is open (O17).
- **Stage 7 specified: energy equation, buoyancy, conjugate heat transfer.**
  Decisions D150–D164 with the full text in
  `docs/requirements/stage7-energy-buoyancy-cht.md`: enthalpy conserved and
  the temperature correction solved, low-Mach variable density, SGDH and
  GGDH, Boussinesq and variable-density buoyancy with a balanced-force
  interpolation, fluid–solid interfaces in one temperature matrix, 25
  verification and validation cases with pass bands. The maintainer
  confirmed the new stage order (O18): energy as stage 7, v1.0 after
  stage 8.
- **Data-driven models assessed (step 20, open step O19).**
  `docs/requirements/step20-data-driven-models.md` reviews the literature of
  2025–2026 on learned RANS closure corrections, learned linear-solver
  components, neural surrogates and flow foundation models, judges them for
  industrial accuracy and proposes, not yet decided, D165–D169 (acceptance
  rules for learned components, invariant features in expressions, ensemble
  inversion, data and model licences, learned components that change only the
  path), L37–L38 and P13–P15. Learned models stay outside the solver and come
  in only as fields or compiled expressions.
- **Passive scalars (stage 6 part 6a).** `[scalars.<name>]` adds a scalar
  carried by the flow (D51), solved with the generic scalar transport
  equation of stage 6 (D116) in its bounded form, steady and transient,
  with single-source kernels for the CPU and the GPU. Boundary conditions per scalar in
  `[boundary.<name>.scalar.<scalar>]` (`value` or `flux`, `SCAL001`),
  sources, an `exact` solution with errors and observed orders, `bounds`
  with the bounded BDF2 (D28 (1)). Scalars appear in `residuals.csv`,
  `history.csv`, the console table (`residual.scalars`), the fields, the
  lines and the restart files. The laminar heated channel gives
  Nu = 8.2398 against 140/17 = 8.2353 and second order (gallery 63,
  recipe 63).
- **Exact wall distance.** A bounding volume hierarchy over the wall faces
  finds the nearest wall of every cell (D48, D108 part 1), deterministic
  for any number of threads; the derived field `wall-distance` writes it.
- **Smooth limits.** Hard and C¹ min, max and abs in
  `foehncraft_core::math` for the turbulence limiters (spec 2.6).
- **Data-driven models decided (O19 closed).** Adopted D165 (acceptance
  rules for learned components: do no harm on the stage-6 suite, improvement
  beyond the validation uncertainty, held-out cases, grid convergence with
  the model on, model card), D166 (invariant features in expressions, stage 6
  pull request 6b), D167 (ensemble inversion as a study type), D168 (data and
  model licences), L37 (closure campaign for SST and ζ-f on the diffuser and
  the U-bend, after v1.0) and P13 (learned smoother as a watch item).
- **Stage 6 specification extended.** The curvature and rotation
  correction of SST (Smirnov & Menter 2009) and the quadratic constitutive
  relation QCR2000/QCR2013 as options (D170, pull request 6h), the explicit
  algebraic Reynolds-stress model of Wallin & Johansson with the k-ω of
  Hellsten as a later item (D171), and the k-ω of Wilcox (2006) as an open
  question.
- **Learned components may change only the path (D169).** A learned solver
  component or a surrogate start reaches the same converged answer with or
  without it; CI checks this in reproducible mode.
- **Periodic boundaries (stage 6 part 6p).** Two boundaries of
  `type = "periodic"` that name each other as `partner` form a
  translational pair (D29): the faces are matched by their centroids, each
  side keeps its own faces, and every face loop, gradient and limiter sees
  the cell behind the partner face shifted by the period. The flow through
  the pair is driven by its `mass_flow` (a uniform body force adjusted
  after every pressure correction) or by a fixed `pressure_gradient`; the
  driving force is in the log, the report and the restart file. Checks
  BC030 (pairs that do not match or name each other) and BC031 (a pair that
  nothing drives). Generated boxes keep their perturbed periodic sides
  translated copies. Results of cases without periodic boundaries are
  unchanged bit for bit.
- **Heat-flux jump of the passive scalars (D109 (1)).**
  `periodic = "heat-flux"` in a scalar table of a periodic boundary carries
  the scalar across the pair with the jump Δ = Q/ṁ of the wall fluxes and
  sources, `bulk` fixes its level; refused with fixed wall or inlet values
  (D109 (4)). The periodic heated channel gives Nu = 8.2460 against
  140/17 = 8.2353 and the short periodic heated pipe, one diameter long,
  Nu = 4.3691 against 48/11 = 4.3636 (D111), both at second order; the
  periodic Poiseuille flow equals the open channel (gallery 67, recipe 67).
- **k-ω SST 2003 (stage 6 part 6b, D130).** `[turbulence] model =
  "k-omega-sst"` adds the SST model of Menter, Kuntz & Langtry (2003) on
  the scalar path of 6a: point-implicit (Newton) destruction, the
  production limiter (`menter`, `kato-launder`, `durbin`, `none`), the
  sustaining terms (`ambient`), the ν_t cap, constant overrides by name
  (TURB007), smooth limits for the adjoint. Wall treatments `low-re`
  (k = 0 and ω = 60ν/(β₁ d₁²) on the wall face) and `automatic` (blended
  viscous and log-law u_τ, ω and production in the first cell, fixed with
  a fractional weight in the row assembly); rough walls after Aupoix
  (`roughness`, BC027). Inlet turbulence from an intensity with a length
  scale or a viscosity ratio, or k and ω directly (BC028, BC029, TURB009).
  The wall distance is exact (6a) or the Poisson distance
  (`turbulence.wall_distance = "pde"`). Log and report: the first-cell y⁺
  per wall, the largest ν_t/ν, floor and cap counts (TURB001, TURB002,
  TURB008); `run.jsonl` rows `turbulence` and `turbulence_floors`.
- **Derived field `turbulence-features` (D166).** The invariant features
  of data-driven corrections (Pope's five invariants of the normalised
  strain and rotation, wall Reynolds number, time-scale and viscosity
  ratios, F₁, Q, the streamwise pressure gradient, the curvature of the
  strain) as datasets of the field files.
- **Verification of SST (gallery 68, recipe 68).** TMR flat plate:
  C_f(0.97) = 2.7007e-3 on 256 × 192 cells, +0.37 % from the TMR value,
  C_D +0.41 %; observed order 0.43 (GCI 1.87 %), below the band of the
  specification, recorded as a finding. Channel at Re_τ = 395:
  U_b⁺ = 17.43, −0.7 % from the DNS of Moser, Kim & Mansour. The
  automatic treatment holds C_f within 2.3 % for first-cell y⁺ of 1.7, 27
  and 92 and overpredicts it by up to 16 % in the buffer layer
  (TURB001 warns there). Decay of k and ω at second order in time; restart
  and 1 against 4 threads bit-identical. Curvature correction and QCR
  (D170) follow in 6h.
- **LES and high-Prandtl assessment (step 21).** Review of the
  scale-resolving and high-Pr prompt against the code and the literature
  (`docs/requirements/step21-les-high-prandtl.md`). Adopted D172 (turbulent
  Prandtl number as a closure field), D173 (variable properties, semi-local
  scaling and an integrated thermal wall function, stage 7), D174 (per-face
  convection blending), D175 (equation-free turbulence-model slot), L39–L43
  (LES numerics, SGS models, wall-modelled LES, divergence-free synthetic
  inlet, LES statistics and a campaign test tier, after v1.0), P16–P17 and
  O20. PANS is dropped altogether (X2, was P7).
- **High-Prandtl wall treatment from the TU Graz P-function paper.** D172
  gains the `kays-crawford-hp` turbulent Prandtl number (modified
  Kays–Crawford model of Irrenfried & Steiner with a Pr-dependent wall
  value), and D173's `"integrated"` thermal wall function is specified as
  the revised P-function (full van Driest mixing length with that Pr_t),
  with reference values checked against the paper's figures.
- **Standard and realizable k-ε (stage 6 part 6c, D131).** `[turbulence]
  model = "k-epsilon"` (Launder & Spalding 1974) or
  `"realizable-k-epsilon"` (Shih et al. 1995, variable C_μ and the
  destruction C₂ε²/(k + √(νε))) in one kernel. The standard model is
  bounded by Durbin's realizability limit by default (`production_limiter`
  also `kato-launder`, `menter` as min(P_k, 10ε), `none`); the ε
  destruction is linearised in the Picard form by default. ε at inlets and
  in `[initial]`, or ω converted with ε = C_μ k ω; sustaining terms with
  `ambient = { k, epsilon }`; a restart file of SST continues with k-ε and
  back. Log, residual and output columns name ε.
- **Wall functions (D134).** `wall_treatment = "scalable"` (default of the
  k-ε family, any y⁺, accurate from y⁺ 30), `"standard"` (30 ≤ y⁺ ≤ 300)
  and `"compound"` (Popovac & Hanjalić blend; with the high-Re k-ε claimed
  from y⁺ 30, owner decision: resolved walls go to ζ-f and EB). Rough walls
  shift the log law by ΔB of Cebeci & Bradshaw (`roughness`,
  `roughness_constant`, default 0.5). TURB001 bands per treatment.
- **Verification (gallery 71, recipe 71).** TMR flat plate with the
  scalable treatment: C_f(0.97) within −2.6 to −0.3 % of White for every
  first-cell y⁺ from 1 to 100. Channel at Re_τ = 395: U_b⁺ +4.3 % from the
  DNS at y⁺ 32. Rough pipe and the Moody study
  (`examples/studies/moody_study.py`): smooth pipes −2 to −5 % from
  Colebrook, fully rough +8 to +11 % with C_s = 0.5 (+1 to +3 % with 0.4).
  Findings: the realizable model gives 3 to 7 % low friction; the compound
  treatment overpredicts the wall shear below y⁺ 30.
- **High-Prandtl wall treatment with variable properties.** D172's
  `kays-crawford-hp` and D173's `"integrated"` thermal wall function now
  default to the variable-property P-function model of Steiner & Irrenfried
  (2019). Our 1D pipe check is within 3.1 % of the published DNS Nusselt
  numbers. The CC BY 4.0 thesis of Irrenfried (2020) supplies the reference
  data for the high-Prandtl checks, which answers O20.
- **k-ε-ζ-f model (stage 6 part 6d, D132).** `[turbulence] model =
  "k-epsilon-zeta-f"` (Hanjalić, Popovac & Hadžiabdić 2004): ζ = v²/k and
  the elliptic relaxation f added to k and ε, ν_t = C_μ ζ k T with the
  realizability and Kolmogorov bounds of T and L. Wall treatments
  `compound` (default, any y⁺: k and ζ by zero gradient, ε, P_k and f_w
  blended between sublayer and log law) and `low-re` (k = ζ = 0,
  ε_w = 2νk₁/d₁², f_w = −2νζ₁/d₁²). `zeta` at inlets (BC028 with another
  model) and in `[initial]`; ζ, f, T and v² in the output, the restart
  file and the log columns; a k-ε restart file continues with ζ = 2/3,
  f = 0. A solve lowers k, ε or ζ by at most a factor 10 per outer
  iteration (positivity safeguard).
- **Multigrid of the turbulence equations (D139).** Hierarchy slots on
  both backends (pressure, f, k, ε or ω, ζ). The elliptic f equation runs
  CG with the multigrid by default (`[solver.elliptic]`); the transport
  equations take it with `solver.turbulence.preconditioner = "amg"`,
  built from the symmetric part ½(A + Aᵀ). All hierarchies rebuild on the
  schedule of the pressure (`solver.amg_rebuild`), and their matrices go
  into the restart file (bit-identical continuation). The run-time table
  shows the turbulence model and the passive scalars.
- **Verification (gallery 73, recipe 73).** Channel at Re_τ = 395 resolved
  to y⁺ 0.27: U_b⁺ +1.9 % (`compound`) and +1.4 % (`low-re`) from the DNS.
  TMR flat plate at y⁺ 1: C_f(0.97) +5.1 % from White (finding, outside
  ±3 %). Findings: from the TMR free stream the boundary layer stays
  laminar (the case starts turbulent); near the leading edge the floor of
  k acts (TURB002).
- **k-ε-ζ-f₀ model (stage 6 part 6d2, D132).** `[turbulence] model =
  "k-epsilon-zeta-f0"` after Popovac (2023): f₀ = f + (N_ζ − 1)ζ/T takes
  the place of f and is zero at the wall, ν_t = (C_μ/ζ_eq) ζ k T with the
  constants of the paper. No code of the author is available; the default
  deviates from the printed model where the validation asked for it
  (specification 3.3.1): the sign of the (N_ζ − 1) term of the f₀
  equation, ε/k in the (N_ζ − 1) terms, the k sink k/T_K with the
  Kolmogorov-bounded k/ε, and the realizability coefficient a = 0.6 √2
  of T (with 0.6 the bound halves ν_t in separated shear layers). New
  constants `n_zeta` (ζ-f₀), `c_epsilon1_zeta` and `a` (both ζ-f
  models).
- **Compound wall treatment of 2023.** `wall_treatment = "compound-2023"`
  (default of ζ-f₀, option of ζ-f): the blend
  u⁺ = [y*^{−10/3} + u⁺_log^{−10/3}]^{−3/10} with the non-equilibrium
  factor ψ of the log law from convection and pressure gradient, ε and
  P_k of the first cell from the slope of the blend, f₀,w = 0.
- **Removed boxes in the built-in mesher.** `mesh.generate.remove =
  [{ lower, upper, name }]` cuts boxes out of the hex, tet and mixed
  meshes; the exposed faces form a new boundary (a backward-facing step).
- **Verification (gallery 74, recipe 74).** Channel at Re_τ = 395:
  U_b⁺ +2.7 / +1.4 / −4.2 / −1.5 % at first-cell y⁺ 0.3 / 1 / 10 / 30.
  TMR flat plate: C_f(0.97) −2.5 / +0.9 / −2.0 % from White's correlation
  at y⁺ 1 / 10 / 30, every field converged without a floor, and the
  boundary layer turns turbulent from the TMR free stream (ζ-f stays
  laminar). Backward-facing step of Driver & Seegmiller (new case
  `backstep_zeta_f0`): x_r/H = 6.38, +2 % from the experiment (ζ-f +25 %,
  SST +9 %).
- **Sayings**: two new entries in `docs/sayings.md`, *Deemed prudent* and *Residuals got stuck*.
- **Backward-facing step: three models, two field pictures (gallery 74).**
  `examples/studies/backstep/{keps,zf0,sst}.toml` run the step of Driver &
  Seegmiller on 32 800 cells with k-ε and scalable wall functions,
  k-ε-ζ-f₀ and k-ω SST: x_r/H = 5.36, 6.35 and 6.80 against the
  experiment's 6.26. The gallery shows the velocity with streamlines and
  the turbulent kinetic energy, one panel per model.
- **Figure scripts for 2D fields.** `tools/plot/backstep_paraview.py` makes
  the two pictures in ParaView's Python (`pvpython`; run in ParaView 5.11
  and 6.2), `tools/plot/backstep_chart.py` with matplotlib and h5py
  (recipe 74).
- **Backward-facing step: settled results and half the iterations.** The
  step cases start with the momentum under-relaxation 0.5 and switch to
  0.8 at iteration 100 (`[[schedule]]`), which halves the iterations to a
  settled reattachment length: about 600 on 8 200 cells and 1 750 on
  32 800 cells for k-ε, k-ε-ζ-f₀ and SST. The fine study cases run 3 000
  iterations, `backstep_zeta_f0` 1 500 instead of 4 000. Run to the end,
  SST reattaches at x_r/H = 6.80 (+9 %), not 5.79; k-ε at 5.36 and
  ζ-f₀ at 6.35 on the fine mesh. The figures of gallery 74 are redrawn
  from the settled runs; recipe 74 shows how to check when a result
  has settled.
- **Coupled pressure–velocity algorithm (D176, L11).** `[solver] algorithm
  = "coupled"` solves the momentum equations and the continuity equation
  of a steady outer iteration as one linear system for the increments of
  velocity and pressure: matrix-free with the kernels of the segregated
  solver (no block matrix), flexible GMRES with a SIMPLE-type
  preconditioner, `[solver.coupled]`. The discrete equations and the
  converged result are those of SIMPLEC, and the face fluxes satisfy
  continuity after every outer iteration; the kinetic-energy ledger of
  the cavity at Re = 1000 is the same with both algorithms. CPU and GPU
  from one source (two new kernels).
- **Pseudo-time steps for steady runs (D177, D178).** With the coupled
  algorithm the momentum equations take one pseudo-time step for all
  cells (automatic: the volume of the domain over its boundary area, over
  a velocity scale; `[solver.pseudo_time]`) and the relaxation (default
  0.98) only caps the local Courant number; the turbulence equations take
  the step min(Δτ, 0.5 T) with the time scale T of the model. The
  backward-facing step settles in 65 (k-ε-ζ-f₀), 75 (k-ε) and 80 (SST)
  iterations instead of 525 to 675, on 32 800 cells in 175 instead
  of 1 600; the channel with k-ε-ζ-f₀ converges in 323 instead of about
  2 100, the cavity at Re = 1000 in 452 instead of 1 397 (counts good to
  about 10 %: they react to the last digit of the step). In run time the
  step gains a factor of 1.4 to 1.5 so far, because a coupled iteration
  costs five to seven SIMPLEC iterations; small laminar cases do not gain
  yet (L44, a multigrid for the momentum sweep, is the next step). The
  turbulence step is available with SIMPLEC too
  (`solver.pseudo_time.turbulence = 0.5`, off by default: 230 iterations
  on the step). New cases
  `backstep_zeta_f0_coupled.toml` and `cavity_re1000_coupled.toml`,
  gallery 78, recipe 78, requirements step 22.
- **Log.** The column `K` (`linear.coupled`) shows the Krylov iterations
  of the coupled solve; `residuals.csv` and the run record carry them as
  `krylov` for coupled runs, and the summary of a run shows the
  pseudo-time step of its last iteration (`pseudo_step` in the run
  record). The keys of `[solver.coupled]` and
  `[solver.pseudo_time]` may change during a run.
- **Chart tool.** `tools.plot.settling_chart` draws a monitored value
  against the outer iteration for several runs, with the ±1 % band and
  the iteration from which each run stays inside it.
- **Intermediate results and balance tables no longer change a steady
  run (D31).** A `.result_N` request and the balance table of an
  iteration (`[balance] every`) updated the boundary values and gradients
  for their output and left them in place, so the next iteration started
  from values that had seen one more update: the path of a steady run
  depended on its output schedule (a duct with 24 × 8 cells: 7 % in the
  momentum residual of the iteration after a result; the step case 10⁻⁶
  with SIMPLEC and 10⁻⁴ with the coupled algorithm), though not its
  converged result. Both now put the boundary values, gradients and
  limiters of the iteration back. A run with result files or balance
  tables repeats the plain run bit by bit, with SIMPLEC and with the
  coupled algorithm (test
  `intermediate_results_and_balances_do_not_change_the_run`). Transient
  runs were not affected. The figure of gallery 78 is redrawn from
  histories recorded this way: the SST step settles in 80 coupled
  iterations (85 before). The step on 32 800 cells, run to the end
  with both algorithms (x_r/H = 6.352), settles in 175 coupled iterations
  against 1 600 with SIMPLEC, in 235 s against 327 s.
- **Multigrid for the momentum sweep of the coupled algorithm (D179, the
  momentum part of L44).** The preconditioner of the coupled algorithm
  now applies one V-cycle of a reduction multigrid to each velocity
  component instead of BiCGStab: classical strength of connection, the
  first pass of the Ruge–Stüben splitting into coarse and fine points, a
  restriction that approximates the ideal one by a two-term Neumann
  series (Manteuffel, Ruge & Southworth 2018), direct interpolation, and
  Jacobi relaxation on the fine points only (`amg::reduction`). The
  cycle runs on the level kernels of the pressure multigrid (CPU and GPU
  from one source, float32 hierarchy); the setup is deterministic. On
  the backward-facing step the Krylov iterations per outer iteration
  halve (10 → 5.3 on 8 200 cells, 14 → 6.0 on 32 800), the fine mesh
  settles in 150 instead of 175 iterations, and the run time to the
  settled result on one thread is 7.0 s (SIMPLEC 18.7 s) and 74 s
  (SIMPLEC 243 s, the BiCGStab sweep 131 s); the cavity at Re = 1000 on
  128² converges in 12.1 s (BiCGStab sweep 18.8 s, SIMPLEC 28.3 s).
  Converged results do not change. New keys `[solver.coupled]
  momentum_sweep` (`"multigrid"`, the default, or `"bicgstab"`),
  `momentum_cycles`, `momentum_reuse` and the table
  `[solver.coupled.multigrid]`. Gallery 80, recipe 80, requirements
  step 22 sections 3.1 and 7.7, verification stage 6 part 6f.
- **Kept hierarchies.** A hierarchy of the momentum sweeps is kept while
  the momentum matrix has changed by at most 2 % since its setup
  (`momentum_reuse`) and while its cycle still halves the residual;
  components with the same matrix share one, a component without a
  residual (the third one of a planar case) needs none. The restart file
  holds the matrices of the kept hierarchies (`momentum_amg_use`,
  `momentum_amg_matrix_<n>`), so a continued run stays bit-identical;
  older restart files still load. If a setup fails, BiCGStab does the
  sweeps of that outer iteration and the log carries a warning. The
  report of a run counts the setups of the momentum sweeps and gives
  the time of the turbulence model and of the scalars among its
  seconds per phase.
- **One thread without a pool.** On a pool of one thread (meshes below
  20 000 cells, or `--threads 1`) every kernel call and every level
  operation of a multigrid cycle was handed to the worker thread and
  waited for, about 2 000 times per outer iteration of a cavity run.
  Such loops, and loops of a single task on any number of threads (the
  coarse levels of a multigrid cycle), now run on the calling thread.
  The values are the same bit by bit. Small and medium cases gain with
  both algorithms: the step on 8 200 cells takes 18.7 s instead of 31 s
  with SIMPLEC (525 iterations) and 8.3 s instead of 21 s with the
  coupled algorithm and the BiCGStab sweep (65 iterations); the step on
  32 800 cells with SIMPLEC 243 s instead of 327 s.
- **Chart tool.** `tools.plot.krylov_chart` draws the Krylov iterations
  of the coupled solve against the outer iteration for several runs.
- **Multigrid for the turbulence equations and larger steps with it
  (D180, the turbulence part of L44).** With the coupled algorithm the
  transport equations of the k-ε family (k-ε, realizable k-ε, k-ε-ζ-f,
  k-ε-ζ-f₀) take one cycle of the reduction multigrid of D179 as the
  preconditioner of BiCGStab, with kept hierarchies (`[solver.turbulence]
  preconditioner = "reduction"`, the default there, and `reuse`), and
  the relaxations of the momentum and turbulence equations default to
  0.995 instead of 0.98. The relaxation acts as a local step that
  shrinks with the cells: at 0.98 it made the outer iterations grow with
  the mesh. The backward-facing step settles in 40 iterations on 8 200
  cells and 65 on 32 800 (65 and 150 before), k-ε in 45 (75), the
  channel converges in 231 (323). One thread: the fine step takes 56 s
  instead of 74 s; the coarse steps about the same time as before (7.5 s
  against 7.0 s, k-ε 5.7 s against 4.5 s), since an iteration costs
  more. SST keeps Jacobi and 0.98 (its steady state on the step is not
  held with accurate solves of its equations), laminar cases keep 0.98.
  Converged results do not change. The restart file holds the matrices
  of the kept hierarchies; a failed setup falls back to Jacobi with a
  warning; the report counts the setups. Gallery 81, recipe 81,
  requirements step 22 sections 4.2 and 7.8, verification stage 6 part
  6g.
- **Coupled algorithm: looser pressure solves in the preconditioner, and
  the Schur complement measured.** `[solver.coupled] pressure_tolerance`
  defaults to 0.3 instead of 0.1: the Krylov iteration corrects what the
  pressure solve of the preconditioner leaves, so the Krylov count stays
  and the CG iterations fall by a fifth to more than a quarter. One thread, to the settled
  result: the coarse step takes 7.4 s instead of 8.0 s, k-ε 5.9 s instead
  of 6.4 s; the fine step is unchanged (57.1 s against 56.9 s), since
  its pressure solves stop at their iteration limit either way; the
  results do not change. Two published alternatives to the SIMPLE-type Schur complement
  were measured and do not pay (SIMPLER: a second pressure solve for a
  few Krylov iterations; the least-squares commutator: fine on the
  cavity, at the Krylov limit on the step). Requirements step 22
  section 7.9; the next step is a pressure hierarchy refreshed in every
  outer iteration.
- **Coupled algorithm: the pressure hierarchy of the preconditioner
  follows its matrix (D181, stage 6 part 6h).** The multigrid hierarchy
  of the pressure solve inside the coupled preconditioner is built anew
  when its matrix has changed by more than
  `[solver.coupled] pressure_reuse` (5 %) since its setup, besides every
  `amg_rebuild` iterations as before (`pressure_reuse = 1` restores the
  periodic rebuild alone). A hierarchy up to nine iterations old needed
  9 to 20 CG iterations per solve where a fresh one needs two. One
  thread, to the settled result: the fine backward-facing step (32 800
  cells) takes 39.8 s instead of 57.1 s, 6.1 times faster than SIMPLEC;
  the coarse step 6.2 s instead of 7.4 s, k-ε 4.7 s instead of 5.9 s.
  The settle counts and the converged results do not change; laminar
  cases do not trigger the rule. Requirements step 22 section 7.10,
  gallery and recipe 83.
- **Multigrid setup: flat row builders (L44, no change of results).** The
  reduction multigrid of the coupled algorithm (momentum and turbulence
  equations) builds its strong graph, interpolation, restriction and
  Galerkin products into flat arrays, blocks of rows in parallel joined in
  row order, with one dense accumulator per worker instead of a vector
  per row. The matrices are bit-identical on any number of threads, and
  runs give the same residual history bit for bit. One thread: the
  multigrid setups of the fine backward-facing step take 4.9 s instead of
  6.9 s, the run 33.3 s instead of 39.8 s (7.3 times faster than
  SIMPLEC); the coarse step 5.7 s instead of 6.2 s. Requirements step 22
  section 7.11.
- **Passive scalars of a turbulent flow: turbulent diffusivity and thermal
  wall function (D135, stage 6 part 6f).** A scalar now diffuses with
  ν/Pr + ν_t/Pr_t on every face, and a wall face carries the conductance
  h_w = ρ u*/T⁺ of the wall law `scalars.<name>.wall_function` (`kader`,
  the default, valid for all y⁺ and any Pr, `jayatilleke`, or `none`).
  `turbulent_prandtl` (0.85) and `turbulent_prandtl_model` (`constant`
  or `kays-crawford`) set Pr_t. Fixed-flux walls report the wall value
  from T⁺. The wall file gains `<name>_wall`, `<name>_flux`, `<name>_h`
  and `<name>_t_plus`. The heated pipe at Re = 10⁵, Pr = 0.71 gives Nu
  182.6 (Kays–Crawford 181.3) against Gnielinski's 180.2; the flat
  plate St is +1.7 % to +7.5 % from the correlation for 0.25 ≤ x ≤ 1.
  Cases without a turbulence model do not change. Requirements step 6
  section 5, gallery and recipe 85.
- **Heated channel against DNS (stage 6 part 6f, specification 9.4).**
  `channel_heated_keps.toml` is the Re_τ = 395 channel with a passive
  temperature (Pr 0.71, uniform wall heat flux, periodic heat-flux jump).
  Its Nusselt number on the width 2h is 36.01 with the constant Pr_t and
  35.65 with Kays–Crawford, against 36.39 of the DNS of Abe, Kawamura &
  Matsuo (−1.0 % and −2.0 %). `examples/studies/channel_heat_dns.py`
  fetches the DNS tables of the JAXA database into a git-ignored folder
  and recomputes their Nusselt numbers for Re_τ 180 to 1020 at Pr 0.71
  and 0.025; no DNS data enters the repository (JAXA reserves the
  rights). Gallery and recipe 86.
- **Heated channel at every DNS point (stage 6 part 6f).** The channel of
  `channel_heated_keps.toml` at Re_τ 180, 395, 640 and 1020 and Pr 0.71
  and 0.025 against the DNS of Abe, Kawamura & Matsuo, on uniform meshes
  with first-cell y⁺ ≈ 30: Nu within −2.6 … +1.0 % at Pr 0.71 with both
  Pr_t models; at Pr 0.025 +5.9 … +7.2 % with Kays–Crawford and
  +12 … +22 % with the constant Pr_t. New case `channel_heated_pr0025.toml`;
  `examples/studies/channel_heat_dns.py --run` runs all sixteen points.
  The thermal law now takes T⁺ at the scalable treatment's floor
  ỹ⁺ = max(y⁺, 11.06), as the momentum law does (channel Nu on a y⁺ ≈ 8
  mesh +10 % instead of +28 %). CG stops when the preconditioned residual
  vanishes below the float32 range of the multigrid (an exactly
  one-dimensional flow), as BiCGStab did. The PTX module now has the
  entry points of the two passive-scalar kernels of pull request 85
  (`scalar_turb_faces`, `scalar_wall_faces`): without them a GPU run did
  not load the module; a test checks that the module has every entry the
  CUDA backend loads. Gallery and recipe 87.
- **Elliptic-blending k-ε (stage 6 part 6e, D133).** New model
  `elliptic-blending-k-epsilon`, the BL-v²/k model of Billard & Laurence
  (2012) with the equations and constants of the paper: k, ε, φ = v²/k
  and the blending parameter α (α − L²∇²α = 1, α = 0 at walls), the E
  term in the k equation and the variable C*_ε2, ν/2 in the molecular
  diffusion, ε_w = νk/y²; wall treatments `compound` (default) and
  `low-re`. It runs on the fields, solvers and multigrid of k-ε-ζ-f (φ in
  the place of ζ, α in the place of f); new element-wise kernels
  `squares_add` and `scale_vector` (also in the PTX module). Channel C_f
  at 97.8 / 99.0 / 99.1 % of the DNS at Re_τ 180 / 395 / 590 (the paper:
  100 / 98 / 100 %); TMR plate C_f(0.97) +0.5 % from White; backward-facing
  step x_r/H = 7.59, +21 % (finding: the variable C*_ε2;
  `constants = { c_epsilon4 = 1.83 }` gives 6.24 and a plate 4.9 % high).
  Output fields `phi` and `alpha`, log columns `ResPhi` and `ResAlpha`;
  the key `zeta` sets φ. New cases `channel_eb.toml`, `tmr_plate_eb.toml`,
  `backstep_eb.toml`; specification 3.4 corrected after the paper.
  Gallery and recipe 88.
- **Backward-facing step against the experiment (stage 6 part 6g,
  specification 9.5).** New case `backstep_validation.toml`: the step of
  Driver & Seegmiller (1985) in the layout of NASA's Turbulence Modeling
  Resource (walls from x = −110 H, outlet at 50 H, no-slip top wall at
  9 H). New study `examples/studies/backstep_validation.py`: six models
  on three meshes, the reattachment length with its GCI, C_p and C_f at
  the experiment's stations and the profiles at x/H = 1, 4, 6, 10; the
  experimental data of the TMR (CC0) in `examples/studies/backstep/data`.
  New output `[[output.wall_crossings]]`: the first point along a
  direction where the wall shear changes sign (reattachment or
  separation), in the report and with its observed order and GCI in a
  level sweep; `skip` passes the corner vortices behind a step.
  Results on the finest mesh: SST x_r/H 6.747 (+7.8 %), k-ε 5.372
  (+0.5 % from the published k-ε, GCI 1.94 %), realizable k-ε 6.407,
  k-ε-ζ-f₀ 6.296 (+0.6 %); ζ-f and EB 7.74 and 7.56 on the middle mesh,
  outside the band (their finest mesh follows). The run banner names
  the turbulence model and wall treatment instead of "laminar". Gallery
  and recipe 89.
- **Impinging jet at H/D = 2 (stage 6 part 6g, specification 9.6).** New
  cases `jet_pipe_profile.toml` (the developed pipe flow at Re = 23 750
  on a periodic wedge) and `impinging_jet.toml` (the round jet from that
  pipe on a heated plate, axisymmetric wedge, a passive temperature with
  a uniform wall flux). New study `examples/studies/impinging_jet.py`:
  six models on three meshes, Nu₀ with its GCI, Nu(r/D) with its
  secondary maximum, the stagnation-point anomaly with and without the
  production limiters, and the wall-jet velocity profiles; it compares
  with the experiment once the data are in
  `examples/studies/impinging_jet/data`. On 41 600 cells (with the
  fix of #91) Nu₀ at the axis: ζ-f 173.8 (GCI 0.12 %), SST 141.2
  (2.9 %), EB 249.2 (0.19 %); Nu at r/D = 0.1, the second probe `r01`:
  ζ-f 173.9, EB 205.0, SST 141.1 (GCIs 0.03 to 0.40 %), ζ-f₀ 151.7
  (GCI 5.3 %). The k-ε without a limiter has the anomaly (Nu₀ 211), its
  Durbin default removes 71 % of the excess k; SST has none (its ν_t
  bound holds on the axis). Gallery and recipe 90.
- **Inlet tables with the turbulence of the profile (specification 7.1).**
  The header of a `profile = "table"` file names its columns: `u_n` or
  `u_x`, `u_y`, `u_z`, and `k` with `epsilon` or `omega`, and `zeta`.
  The turbulence columns set the inlet's k, ε or ω and ζ face by face; a
  boundary that gives turbulence values as well is refused (BC029), an
  unknown column too (BC019). `python3 -m foehncraft.profiles LINE.csv
  TABLE.csv` makes the table from a line of a periodic pipe or channel
  run (new module `foehncraft.profiles`).
- **Wall probes report the passive scalars.** Each `[[output.wall_probes]]`
  gives the wall value and the diffusive flux of every scalar there, in
  the log and the report, and as GCI quantities of a level sweep
  (`wall_probes.<name>.<scalar>_wall`, `_flux`).
- **Fix: the thermal wall law of the k-ε family and ζ-f/EB takes
  u* = C_μ^¼ k_P^½ (specification 5.2), not u_τ.** u_τ vanishes with the
  wall shear, so the heat transfer of a stagnation point or a
  reattachment line went to zero (the k-ε Nu₀ of the jet was 37 instead
  of 156). SST keeps its blended u_τ. The heated channel moves by −0.1 to
  −1.2 points (still within 2.9 % of the DNS at Pr 0.71), the heated pipe
  by +0.3; the flat plate is +8 to +9 % for 0.4 ≤ x ≤ 1, and +14 % at
  x = 0.29 just after the k-ε start of the turbulent layer, where k
  overshoots (the test window moves from 0.25 to 0.4).
- **Fix: the full viscous stress on symmetry planes, slip walls and wedge
  planes (stage 6 part 6g).** With a turbulence model the momentum rows
  take the transposed part of the stress, ∇·[μ_eff (∇u)ᵀ], on the
  interior faces; on symmetry faces it was missing. There u_n = 0, so
  that part is μ_eff |S| ∂u_n/∂n along the normal, and the normal stress
  on the face is 2μ_eff ∂u_n/∂n (implicit, as before with the factor 1).
  On the two planes of a wedge it is half of the hoop stress
  −2μ_eff v/r²: the cells next to the axis of the impinging jet had v/r
  too high and Nu too low, more so on finer meshes (the open item of
  #90). Laminar runs do not change. New test
  `tests/symmetry_stress.rs`: a linear flow with constant stress balances
  in every cell, on a wedge and on a symmetry plane (the residual was
  4 % and 65 % of a face flux).
- **Validation: the impinging jet against the ERCOFTAC data (stage 6 part
  6g, part 4).** The six models of the jet study are compared with
  the experiment (ERCOFTAC classic database, case 025, H/D = 2: Nu/Re^0.7
  of Baughn et al. scaled to Re 23 750, and the mean velocity of Cooper
  et al.). Nu₀ of SST (−0.2 %) and ζ-f₀ (+7.2 %) is inside its band, that
  of ζ-f (+22.9 %) and EB (+76 %) outside; the RMS of Nu(r/D) is met only
  by SST (13.7 %); standard k-ε without a limiter is +49 % (the band asks
  for more than +50 %). The data are not in the repository (the wiki of the
  database is licensed CC BY-NC-SA 4.0): `examples/studies/impinging_jet/ercoftac_to_csv.py` makes the
  CSV files from the database files, `.gitignore` keeps them out, and the
  study's new `--no-experiment` makes the gallery charts without the
  points. Verification page (finding 8), specification 9.6 and gallery 90
  updated.
- **Requirements: sliding mesh in both variants (D182).** The sliding mesh
  is planned together with the moving reference frame in stage 6 (6g parts 5
  to 7): conformal stepping (variant A, D56 moves from stage 8) and general
  sliding with the interface imprinted at every step (variant B, was L4).
  Specification, L4, D56, D58 and the stage rows updated; documentation only.
- **Moving reference frame (D55) with laminar Taylor–Couette flow (stage 6
  part 6g, part 5).** `[[mrf]]` tables turn a cell zone steadily about an
  axis: the solved velocity is the absolute one, momentum, turbulence
  variables and scalars are convected with the flux relative to the frame,
  the rotating cells get the Coriolis source, continuity and the pressure
  correction stay on the absolute flux. New: `[mesh.annulus]` (the gap
  between two cylinders with an optional `rotor` zone), `[analytic]
  type = "taylor-couette"`, the diagnostics `MRF001` to `MRF003`, the case
  `taylor_couette_mrf.toml` (L2 error 0.69 % on 1 024 cells, observed order
  2.3 and 2.4, the same in every frame), spec 9.7, verification page, gallery
  and recipe 94. Steady only; the sliding mesh follows (D182).
- **Sliding mesh with conformal stepping (D56, D182, stage 6 part 6g, part
  6).** `[[sliding]]` turns a cell zone of a ring mesh by whole sectors in
  every time step (Δt = shift · 2π/(N |Ω|), refused with the right value
  otherwise, `SLD003`), so interface cells meet new neighbours without
  interpolation and the mesh stays conformal. The solved velocity is the
  absolute one, momentum and scalars are convected with the flux relative to
  the moving mesh (the frame flux of D55, without the Coriolis source), and
  only the time term sees the motion: the old time levels of a rotor cell are
  those of the cell that stood at its place. Laminar flow and passive
  scalars; turbulence models, pressure boundaries on the rotor and steady
  cases are refused (`SLD001` to `SLD004`). New: `[initial] from_analytic`
  for transient runs, the case `taylor_couette_sliding.toml` (L2 error
  1.35 % on 512 cells, observed order 2.2 to 2.3 from 128 to 8 192 cells),
  spec 9.7, verification page, gallery and recipe 95. The variant with a free
  pitch ratio (imprinting) follows.
- **Sliding mesh by imprinting (D182 variant B, stage 6 part 6g, part 7).**
  A rotor and a stator with different numbers of sectors meet on an
  interface that is imprinted at the rotor angle of every time step, so the
  time step is free. `[mesh.annulus] n_theta_stator` makes the two rings
  with the boundaries `rotor_interface` and `stator_interface`;
  `[[sliding]] rotor_interface / stator_interface` names them. Every
  intersection of a rotor face with a stator face is an ordinary internal
  face (`foehncraft_mesh::imprint`: polygons clipped in the unrolled
  surface of revolution), the cells close, mass and momentum flux are
  conserved to round-off, and the solver is built on that mesh in every step
  with the state, the old time levels and the face fluxes carried over. The
  scheme is fully implicit in the step (`extrapolation = false`, at least
  two outer iterations, `SLD003`); `SLD005` and `SLD006` report an interface
  that cannot be imprinted. Taylor–Couette flow from rest with 32 rotor and
  48 stator sectors: L2 error 6.74, 1.29 and 0.25 % on 160, 640 and 2 560
  cells (order 2.4); equal pitch agrees with conformal stepping (1.350 % and
  1.354 %); solid-body rotation is kept; a passive scalar ends at 0.5 %.
  Laminar flow and passive scalars, one rotor, a fixed time step, no
  restart, CPU. Also: the VTKHDF writer writes cells whose faces do not
  close on the nodes of their shape as polyhedra, and probes in a moving
  rotor find their cell again in every step. New case
  `taylor_couette_imprint.toml`, gallery and recipe 96, spec 9.7.
- **Faster rebuild of the sliding mesh by imprinting (D182 variant B).**
  The solver and its pressure multigrid are still built for every step (the
  hierarchy of the step before was measured and does not fit: the rotor
  turns by about one cell per step, and the conjugate gradients needed 5 to
  11 times the iterations), but each build costs less: the dense inverse of
  the coarsest multigrid level takes a third of the work over contiguous
  rows (5 ms to 0.9 ms for 175 unknowns, in every setup of every run),
  multigrid setups below 20 000 rows run on one helper thread instead of
  handing each short parallel loop to the pool, the mesh geometry and the
  discretisation of a step are computed once instead of twice, and the
  state is moved instead of copied. The case file `taylor_couette_imprint.toml`
  runs in 5.6 s instead of 8.4 s, 2 560 cells in 45 s instead of 51 s, with
  the same results (L2 errors unchanged, histories bit-identical or to
  round-off). Verification page stage 6, finding 3 of the sliding mesh by
  imprinting.
- **Walls of a turning zone push the fluid (fix).** A wall in a zone of
  `[[mrf]]` or `[[sliding]]` kept only the tangential part of its `velocity`,
  the rule for walls that stand (D53, `BC010`), so a blade, which moves
  normal to itself, slid along the fluid instead of pushing it. Such a wall
  now moves normal to itself with the zone (Ω × r) and along itself with the
  given velocity: absolute flux ρ **S**·**V**, relative flux zero, as D55
  states. Cylinders that turn about their axis (gallery 94 to 96) are not
  affected. New test: a box turning with its frame carries its fluid (L2
  1.8·10⁻² before, 1.3·10⁻³ after).
- **A stirred vessel with blades and baffles, and field figures of rotating
  machinery (gallery 98, recipe 98).** `examples/meshes/mixer.py` meshes a
  2D baffled vessel with a four-blade rotor in Gmsh (conformal for the
  frame, split 64/96 for the sliding mesh); `examples/studies/mixer/` has the
  steady frame case (Re 100) and the sliding-mesh start-up over three
  revolutions (Re 400); `examples/studies/mixer.py` runs both and draws the
  figures. `tools/plot/rotor_fields.py` draws any 2D rotor run: speed with
  streamlines, the speed relative to the blades in the rotor, vorticity,
  pressure, time series and zooms with the cell edges. Gallery 94, 95 and 96
  have field figures now too.
- **The flow a blade sees: relative and frame velocities of rotating
  machinery (D183, gallery 99, recipe 99).** With an `[[mrf]]` or a
  `[[sliding]]` table, `output.derived` takes five new fields in the
  notation of turbomachinery (absolute **c**, blade speed **u** = Ω × r,
  relative **w** = **c** − **u**): `relative-velocity` (**w** in each turning
  zone, **c** elsewhere, so a pump shows the relative flow in the impeller
  and the absolute flow in the volute), `frame-velocity`, `turbomachinery`
  (c_r, c_u, c_a, c_m, w_u about the axis and the flow angles α and β),
  `relative-total-pressure` and `rothalpy`. `output.frame = "<zone>"` shows
  every cell in the frame of one zone. Sample lines get the columns of **w**
  and of the cylindrical components, point probes of a transient run those
  of **w**; on the sliding mesh at the current position of the cell.
  `tools/plot/rotor_fields.py` draws any dataset of the file, also in the
  rotor only (`NAME@rotor`).
- **Fix:** line samples and the reference comparison of the sliding mesh by
  imprinting located their points on the mesh of the start of the run, whose
  rotor cells had moved on; they use the mesh of the end of the run now.
- **Turbulence on rotating machinery: the moving reference frame and both
  sliding meshes (gallery 100, recipe 100).** Every turbulence model now runs
  with `[[sliding]]` (it was refused, `SLD004`) and is checked with
  `[[mrf]]`. With conformal stepping the old levels of k, ε, ω, ζ and f move
  with the rotor and each step starts from the moved fields; with imprinting
  the turbulence state is carried through the rebuild of every step. The wall
  distance of the turning rotor is kept per rigid part (one bounding volume
  hierarchy each) and only the cells nearer to the edge of their part than to
  its walls search the other part in each step, with a capped query that
  starts from the last nearest face. Several independent `[[mrf]]` zones are
  tested (two zones turning in opposite senses).
- **Fix:** the pressure multigrid built a hierarchy of NaN when a coarse row
  had a non-positive lumped diagonal in the prolongator smoothing (`GEN001` in
  the first iteration of the turbulent stirred vessel with the frame); such a
  row keeps its own diagonal now.
- **Torque, shaft power and machine performance of rotating machinery
  (D184, gallery 101, recipe 101).** For `[[mrf]]` and `[[sliding]]`: the
  torque of the fluid on every wall about the axis of its rotor (the walls of
  a rotor are its `walls`, by default the walls inside its zone), in the
  boundary table, `boundaries.csv`, `forces.csv` and the report; the shaft
  power −Ω·T of each rotor, booked in the step and the final energy balance
  (`balance.csv` column `shaft_power`, the rows of the ledger tables) and in
  the compact balance line; the angular momentum balance about the axis of
  each rotor. `[[output.machines]]` names a rotor, an inlet and an outlet and
  gives the volume flow, the total pressure rise, the head, the hydraulic and
  total-to-static efficiency and the Euler work ṁ Ω Δ(r c_u). New log
  columns `rotor.<zone>.torque|power|angle` (the angle of every sliding rotor,
  in degrees, each with its own speed) and `machine.<name>.flow|pressure_rise|head|efficiency`
  (all appear by default). The convected kinetic energy of the ledger uses the
  flux relative to a turning zone. The torque of a moving wall includes the
  transposed viscous stress: the Laplacian form of the momentum rows misses
  the −u_θ/r of the shear stress (a turning cylinder: 35 % too small before,
  0.5 % against the exact torque now). `tools/plot/rotor_movie.py` writes the
  frames of an animation of a field series in ParaView.
- **Several sliding rotors and the transient moving reference frame (D185,
  gallery 102, recipe 102).** One `[[sliding]]` table per rotor, each with
  its own zone, speed, axis, origin and interface to the stator: all
  interfaces are imprinted together in every step at the angles of their
  rotors (variant B of D182; conformal stepping stays one rotor, an
  interface between two rotors is refused). The exact wall distance of
  turbulence models follows every rotor. The log headings of rotor columns
  name the rotor. `[mesh.annulus] outer_rotor_layers` and `n_theta_outer`
  make a second rotor ring at the outer cylinder; `examples/meshes/twin_mixer.py`
  makes a vessel with two stirrers. `[[mrf]]` now runs in transient cases
  too (the transient frozen rotor), also next to sliding rotors in other
  zones; `MRF001` refuses a zone that a frame and a sliding mesh both turn
  (it refused every transient frame before). New cases
  `examples/cases/flow/couette_two_rotors.toml`,
  `examples/studies/twin_mixer/sliding.toml`,
  `examples/studies/mixer/mrf_transient.toml`.
- **Sliding interfaces of any rotationally symmetric shape (D186, gallery
  103, recipe 103).** One interface per rotor, of any surface of revolution
  about its axis whose meridian is made of straight pieces: a cylinder, a
  disc (an axial gap between blade rows), a cone, or a chain of them such as
  a pot of disc, cylinder and disc around an impeller; several separate
  pieces (discs before and after a rotor row) and discs through the axis
  too. The meridian is found from the mesh; the faces are clipped in the
  unrolled (angle, meridian length) coordinates with a polar chart at the
  axis, and the corners of the pieces are inserted into the neighbouring
  face edges, so every cell of an imprinted mesh closes to round-off on any
  shape. The sliding log line names the shape. New built-in mesh
  `[mesh.revolved]`: a block grid in (r, z) turned about the axis, with
  rotor blocks (own pitch), solid blocks (walls such as an impeller disc),
  cones and wedges at the axis. New cases
  `examples/cases/flow/axial_stage_uniform.toml`,
  `examples/cases/flow/pot_solid_body.toml`,
  `examples/studies/revolved/disc_pot.toml`,
  `examples/studies/revolved/swirl_stage.toml`; new plot tool
  `tools/plot/meridional_fields.py`.
- **README up to date, highlight images, gallery links that land.** The
  README lists what works on main ("What works today": turbulence models
  and wall treatments, heat transfer with passive scalars and thermal wall
  functions, the coupled algorithm, rotating machinery, …) under a banner
  and six highlight tiles linked to their gallery entries
  (`assets/readme/`). Gallery and README images carry their width and
  height (`tools/docs/images.py`, checked in CI), so a link to an entry far
  down a topic page no longer lands thousands of pixels too high while the
  images above it load. Recipe 33's anchor is `python-api` (it clashed with
  the page heading). New rule in CONTRIBUTING.md and the pull request
  template: every pull request keeps the README and the docs current.
- **Sayings**: new entry *Better to know what's not happening* in `docs/sayings.md`.
- **PISO corrector of SIMPLEC type with outer iterations: stable on thin
  wedge cells at an axis at high viscosity (gallery 103).** With
  `outer_iterations` > 1 the pressure corrections of PISO use the SIMPLEC
  coefficient D^C = V/(a_P/α − Σ|a_N|) with the consistent neighbour
  correction Σ|a_N| (u'_N − u'_P)/a_P between two correctors, instead of
  Issa's D = V/a_P with H(u')/a_P. Where a_P is almost all coupling to the
  neighbours (the wedge cells about an axis at a fine pitch and high
  viscosity, a_P about 50 times the time term), Issa's form let the
  pressure grow in every outer iteration: the disc impeller in a pot
  diverged at ν = 1e-4 m²/s. It now runs at that viscosity
  (`examples/studies/revolved/disc_pot.toml` is back at ν = 1e-4). Plain
  PISO keeps Issa's form, which damps more there (bitwise unchanged); new
  key `solver.corrector` (`auto`, `issa`, `simplec`). A converged step is
  unchanged. New case `examples/cases/flow/pot_solid_body_viscous.toml`:
  solid-body rotation at ν = 1e-2 m²/s, L2 error 0.11 % (2.0 before).
- **Rotor images with five blades (gallery 96, 98 to 100, 102, README).** The
  flow fields of the four-blade stirred vessel drew a four-armed pinwheel
  that can be misread as a symbol. Every flow image of a four-blade rotor
  is replaced by the same case on a vessel with five blades and three
  baffles, and the twin vessel (three and four blades) by three and five
  blades. The four-blade meshes, case files, tests and the numbers and
  torque plots from them stay. `examples/meshes/mixer.py --blades
  --baffles`, `examples/meshes/twin_mixer.py --right-blades`,
  `examples/studies/mixer.py --blades --rotors` (all gallery and README
  rotor images in one script). New rule in CONTRIBUTING.md: no images that
  could be read as a symbol; rotors in published images have three or five
  blades.
- **Derived fields of the turbulence models (D72, gallery and recipe 108).**
  `[output] derived` and `foehn post derive` take `turbulence-scales`
  (ε, ω, the time scale of the model, k^{3/2}/ε, ν_t/ν for every model),
  `reynolds-stress` (the Boussinesq estimate ⅔ k δᵢⱼ − 2 ν_t Sᵢⱼ, six
  components), `wall-normal` (∇α/|∇α| of the elliptic-blending k-ε, for the
  GGDH of stage 7) and `turbulence-wall` (u_τ of the wall treatment and y*
  on the walls). New plot `tools/plot/turbulence_fields.py`; tests
  `tests/turbulence_derived.rs`.
- **GPU parity check of the turbulence models (specification 6.6).**
  `tools/bench/stage6_cloud.py` and `tools/notebooks/stage6_colab.ipynb`
  run every turbulence model on the TMR plate and the channel, the heated
  channel and pipe and the coupled step on the CPU and the GPU and compare
  each pair bitwise; `--cpu-only` compares one thread with four.
  `tools/check/compare_runs.py` no longer reports the hash of
  `case.resolved.toml` in `result.json` as a difference when only the
  device keys of `[run]` differ (`--threads`, `--backend`).
- **Statistics of transient runs (D71, gallery and recipe 110).**
  `[output.statistics]` takes time means, RMS and covariances of the fields
  (`statistics.vtkhdf`: velocity, pressure, k, scalars, the resolved
  Reynolds shear stresses and scalar fluxes) and of the probes and force
  coefficients (`statistics.csv`), weighted with the time step, from
  `start` to the end. Each series gets the 95 % confidence interval of its
  mean from batch means and a verdict from the lag-1 correlation of the
  batch means; a window that is too short warns with STAT001.
  `phase_period` writes phase averages (`statistics_phase.csv`). Checked on
  the decaying Taylor–Green vortex against its exact time moments
  (`tests/statistics.rs`).
- **Grid convergence of the turbulence models (spec 9.3, 9.4).**
  `examples/studies/plate_channel_gci.py` runs all six models on three
  meshes of the TMR flat plate and the Re_τ 395 channel and reports the
  observed order, the extrapolated value and GCI_fine (Celik 2008) of
  C_f, C_D and U_b⁺ against White, the TMR and the DNS. Findings on the
  stage-6 verification page: no model is in the asymptotic range on the
  plate meshes (SST within 0.14 % of the TMR value, GCI 0.47 %), ζ-f does
  not converge on the finer plates, the realizable k-ε with scalable wall
  functions moves with every refinement of the channel.
- **SST `automatic` wall treatment holds C_f in the buffer layer (6g).**
  The near-wall ω is blended with the exponent 1.2 and imposed, and the
  first cell takes the equilibrium production of Reichardt's law, both with
  the weight tanh((y⁺/5)²). On the TMR plate C_f now lies within −2.6 to
  +2.4 % of the reference for first-cell y⁺ 0.24 to 85 (before: up to
  +15.6 % at y⁺ 4.6). TURB001 warns for `automatic` only above y⁺ 300.
  The sweep is `examples/studies/sst_wall_sweep.py`; gallery 68 shows it.
- **SST `low-re`: the wall value of ω checked.** A sweep of the factor in
  ω_w = F · 6ν/(β₁ d₁²) from 1 to 100 on the plate and the channel keeps
  F = 10, which has the smallest mesh dependence (verification manual).
- **Curvature and rotation correction of SST (6h, D170, gallery 113,
  recipe 113).** `turbulence.curvature_correction = true` multiplies the
  production of k and ω by the rotation function f_r1 of Spalart & Shur
  (1997) in the form of Smirnov & Menter (2009), from r* = S/Ω and the
  material derivative of the strain rate (constants `c_r1`, `c_r2`, `c_r3`).
  It sees the rotation of `[[mrf]]` zones; not with `[[sliding]]` yet.
  In pure shear the result is unchanged to the last digit.
- **A whole domain in a turning frame.** `flow.frame_rotation = [Ωx, Ωy, Ωz]`
  solves for the velocity relative to a frame that turns at Ω, with the
  Coriolis force (the centrifugal force stays in the pressure), for flows
  that are periodic in the rotating frame. The new case
  `channel_rotating_sst.toml` is the channel at Re_b 5 800 in spanwise
  rotation (Ro 0.15). There the wall shear stress of the unstable side is
  1.63 times that of the stable side with the correction (1.00 without).
- The derived field `curvature-correction` writes f_r1. TURB010 notes the
  correction together with Kato–Launder production.
- **Requirements step 24: elliptic-blending Reynolds-stress model as a later
  item (L47).** Review of a supplied EB-RSM specification (Manceau 2015) on
  the new page `docs/requirements/step24-eb-rsm.md`, with the rotation term
  per frame formulation, tensor boundary conditions, realizability by
  anisotropy scaling and the checks; the algebraic heat-flux companion is
  P18, open points O21–O23. No code.
- **Quadratic constitutive relation of SST (6h, D170, gallery 115,
  recipe 115).** `turbulence.qcr = "qcr2000"` adds the non-linear stress
  of Spalart (2000) to the momentum equations, and `"qcr2013"` adds the
  isotropic term of Mani, Babcock, Winkler & Spalart (2013) (constants
  `c_cr1`, `c_cr2`). The stress goes onto the momentum faces as an
  explicit stress, the path the later algebraic stress model reuses. The
  new case `square_duct_qcr.toml` (Re_b 3 500) shows the eight corner
  vortices with a largest secondary velocity of 1.56 % of U_b. Linear
  SST gives none.
- **Requirements: O22 answered.** The rotating channel of the EB-RSM (L47)
  and the EARSM (D171) runs on the whole-domain relative frame
  `flow.frame_rotation` of PR #113; the step 24 page points to it, and the
  frame term C_ij in the stress equations stays part of L47.
- **Validation reference data: sources and attribution.** New page
  `docs/verification/DATA_SOURCES.md` lists the published sources of the
  reference values of the validation cases (channel, square duct, rotating
  channel, EB-RSM benchmark) with their citations and the quantities used. The
  repository keeps the quoted numbers only, not the data sets; no fetch script
  ships.
- **Validation data sources: citations verified.** The DOIs of Manceau 2015 (IJHFF 51), Pinelli et al. 2010 (JFM 644) and Gavrilakis 1992 (JFM 244) are confirmed in `docs/verification/DATA_SOURCES.md`; no entry is left as "to verify".
- **Validation data sources: channel DNS citation.** `docs/verification/DATA_SOURCES.md` now cites Lee & Moser (2015, JFM 774) for the Re_τ = 180–5200 channel set, with its DOI. The Re_τ 395 and 590 entries keep the Moser, Kim & Mansour (1999) citation, since the 2015 set has no case at those values.
- **Validation data sources: MKM 1999 archive.** `docs/verification/DATA_SOURCES.md` now names the Moser, Kim & Mansour (1999) archive page and its Re_τ = 395 profile listing as the sources of the Re_τ 395 and 590 reference values. The Re_τ = 590 listing is still marked "to verify".
- **ζ-f on the finest meshes.** The multigrid setup of an equation with a
  wide range of coefficients (the f equation of k-ε-ζ-f on a fine mesh)
  refused a healthy coarsest level as singular, because its last pivot was
  compared with the largest diagonal. For the turbulence equations each pivot is
  now compared with its own diagonal (the pressure keeps the strict test). A transport or elliptic equation whose multigrid setup
  fails no longer stops the run: its solve takes the Jacobi preconditioner
  and the log notes it. The GCI study runs the level-3 ζ-f plate and channel with
  the relaxations 0.5, since both diverge with the defaults.
- **GCI levels 1 to 3 on the maintainer's machine.** The plate and channel
  results of the finest three meshes of the turbulence GCI study are in the
  stage 6 verification notes, with findings: SST plate GCI 1.87 %
  (+0.37 % from the TMR value), k-ε plate 2.39 %.
- **Level-3 channels rerun in the cloud.** SST, ζ-f₀ and EB reproduce the
  maintainer's values exactly; ζ-f does not converge on level 3 in 40 000
  iterations. Recorded in the stage 6 verification notes (the cause of the
  drop follows in #128).
- **Industrial applications track proposed (step 25).** A proposal page for an "Applications" gallery with its cases and recipes next to the validation and feature gallery: layout, numbering, an entry template, checks without reference data (balances, convergence, mesh sensitivity, wall resolution, plausibility) with three trust levels, 14 candidate cases that run with the features on main, and the CI plan. Nothing is implemented yet ([step 25 page](docs/requirements/step25-industrial-applications.md)).
- **SU2 meshes and one interface for every mesh format (D187, gallery 127,
  recipe 127).** `mesh.file` reads SU2 native files (`.su2`, ASCII) besides
  Gmsh: tetrahedra, hexahedra, prisms and pyramids in 3D; a 2D file
  (triangles, quadrilaterals) is extruded one cell layer in z with the planes
  `zmin` and `zmax` (`mesh.thickness`, default the median edge length).
  Every `MARKER_TAG` becomes a boundary; `[mesh.boundaries]` maps it to the
  name of a boundary condition. The readers sit behind one format layer
  (`foehncraft_mesh::format`): the format comes from the new key
  `mesh.format` (`gmsh`, `su2`), else from the extension, else from the
  content, and every reader hands cells and named faces to one shared mesh
  builder, so a further format is one parser. `foehn mesh` takes an `.su2`
  file directly. The Gmsh reader moved behind the layer unchanged (a test
  compares fingerprints of all Gmsh fixtures). Gallery 127: a NACA 0012
  C-mesh from PyAero, read from SU2, with a laminar flow at Re 1000.
- **GCI study: the level-3 channel drop resolved.** The drop of U_b⁺ on the finest channel meshes (SST 17.346 → 17.009, EB 17.866 → 16.720) came from runs that stopped at the scaled residual 10⁻⁶ while U_b⁺ was still moving (up to 2.9 % from the converged value). `examples/studies/plate_channel_gci.py` now converges the channel to 10⁻⁹ and refines it in y only (same y nodes, two cells in x); converged, SST (GCI 0.12 %, p 1.0) and EB (below 0.01 %, p 2.1) meet the 0.5 % band on levels 1 to 3. Finding: ζ-f₀ is not grid-convergent below first-cell y⁺ 1 (its wall-cell k does not vanish like y²); the plate results are unchanged.
- **OpenFOAM and CGNS meshes (D188, gallery 129, recipe 129).** `mesh.file`
  reads an OpenFOAM case, `constant` or `polyMesh` directory (ASCII or
  binary, polyhedral cells, patches as boundaries, `cellZones` as cell zones)
  and CGNS HDF5 files (hexahedra, tetrahedra, prisms, pyramids, NGON/NFACE
  polyhedra; BCs and Gmsh physical names as boundaries). `mesh.format` takes
  `cgns` and `openfoam`. Decomposed OpenFOAM cases, `.gz` files and ADF
  files are refused with the fix.
- **The viscous weight of the wall treatment as a wall field (spec 2.3,
  D72).** `turbulence-wall` of `[output] derived` and `foehn post derive`
  gains the boundary dataset `blending`: 1 where the wall is resolved
  (`low-re`, the sublayer of `standard`), 0 where the log law holds (the
  log layer, `scalable`), in between 1 − tanh((y⁺/5)²) of `automatic`,
  e^{−Γ} of `compound` and Γ = dU⁺/dy⁺ of `compound-2023`. It shows which
  walls of a mesh are resolved. The restart file stores it as
  `turb_wall_blending`; from an older restart file `turbulence-wall` is
  refused with CASE005 (continue the run for one iteration).
- **Requirements: thin walls (D189) and the heat exchange of the wall film
  (D190), stage 7.** Thin walls on wall boundaries, baffles and region
  interfaces with layers, heat capacity, sources and in-plane shell
  conduction, solved in the one energy matrix; the wall film exchanges heat
  with plain walls, thin walls and solids (evaporation cools the wall,
  condensation heats it), with ledger pairs and per-face slots built in
  stage 7. Checks V7.26–V7.32, PR 7t, open step O24. No code.
- **Requirements: O24 closed.** The maintainer accepted the thin-wall and
  film points TW1–TW5 as recommended (baffles from face zones, thin walls in
  the energy matrix, shell edges on solids refused first, radiation slot,
  film evaporation needs the vapour species of L2); TW6 (a film without
  sprays) waits until the wall film exists. No code.
- **Industry `.msh` and VTK meshes, VTU output (D191, D192, gallery 134,
  recipe 134).** `mesh.file` reads the ASCII face-based industry `.msh`
  (polyhedra, zones; it shares `.msh` with Gmsh, the content decides) and VTK
  grids, legacy `.vtk` and XML `.vtu` in every encoding including zlib.
  `mesh.format` takes `industry_msh` and `vtk`. `output.vtu` and
  `foehn mesh --vtu` write the mesh as a `.vtu` with polyhedra and the names
  of zones and boundaries.
- **Stage 7 plan decided.** The maintainer chose 19 small pull requests in
  four lanes (groundwork, energy, buoyancy, conjugate heat transfer, then
  turbulent heat transfer), GPU kernels in every pull request, water by
  IAPWS tables with all other property forms kept, a solids starter set and
  user material database files (stage 7 page §16.1, D164). No code.
- **Fix: smooth limits keep floors (spec 2.6).** With
  `turbulence.smooth_limits = true` the SST flat plate did not converge:
  the smooth width followed the larger operand, so the floor of CD_kω
  became a large, non-monotone value. The width of `smin`/`smax` now
  follows the smaller operand, m = |a||b|/(|a| + |b|), in a form free of
  cancellation. Runs without smooth limits are unchanged. New test: the
  flat-plate C_f with smooth limits is within 0.090 % of the hard form
  (band 0.1 %).
- **Ledger as data (D119, stage 7 part 7.0a).** The conservation ledger
  books every quantity as an account of named terms (quantity, unit,
  region, term kind, name, exchange-pair id) and closes it with one
  routine, so the energy module and later modules add their quantities
  without new structs. Mass and kinetic energy are booked this way; every
  report (`balance.csv`, log tables, `flow.md`, `result.json`) is bitwise
  as before.
- **Turbulence values of the backflow at pressure outlets (BC028, gallery
  and recipe 140).** A `static-pressure-outlet` or `total-pressure-outlet`
  that gives `k` with `omega`/`epsilon`, `turbulence_intensity` with
  `turbulence_length_scale` or `viscosity_ratio`, or `zeta` now uses them on
  the faces where the flow enters (fixed values), decided per face in every
  outer iteration; the faces where it leaves stay zero gradient. Before,
  the entering fluid always carried the values of the cell and BC028
  warned that the values were unused. New case
  `backstep_outlet_backflow.toml`, plot `tools/plot/outlet_backflow.py`.
- **Fix: restarts of turbulent runs with pressure boundaries.** The
  modified pressure p̂ = p + ⅔ρk prescribed at the pressure boundaries came
  from the start fields until the first turbulence solve after a restart,
  so a continued run was not bit-identical to the uninterrupted one. It is
  now set from the loaded k.
- **Requirements: heat exchangers with several fluids and materials (D194).**
  Any number of fluid and solid regions with their own materials; fluid
  parts joined only through solids or thin walls get their own pressure
  reference and ledger; heat-exchanger outputs (duty, effectiveness, NTU,
  LMTD, UA); thin walls allowed on every face set, also inside solids and
  between two fluids (D189 amended). Checks V7.33–V7.35. No code.
- **Requirements: numbering.** The heat-exchanger and thin-wall decision of
  #142 is D194 (D191 belongs to the `.msh` reader of #134). No code.
- **Iteration limits of the steady cases.** No case file allows 10 000
  iterations any more. `cylinder_re20_gci.toml` runs the coupled algorithm
  (51, 90 and 225 outer iterations instead of 960, 3 007 and 9 876 with
  SIMPLEC at the momentum relaxation 0.5; about a minute instead of 12 on
  four cores) with `max_iterations = 1000`; C_D and Δp agree to 10⁻⁵, the
  lift moves by up to 0.8 % with the pseudo-time step (gallery 25).
  `cavity_re1000.toml` and `cavity_re1000_poly3d.toml` keep SIMPLEC
  (1 397 and 1 240 iterations) with `max_iterations = 2000`;
  `tmr_plate_sst.toml` keeps SIMPLEC on level 1 (635) with
  `max_iterations = 2000`, and its four-level sweep runs with
  `solver.algorithm = "coupled"` (622 and 411 iterations on levels 2 and 3
  instead of 2 292 and more than 4 400).
- **Requirements: models per fluid region.** Turbulence model, buoyancy
  model and Pr_t may be set per fluid region (MF1 decided, D194). No code.
- **CI: shorter waits with parallel work.** Pull requests run on Linux
  only (about 5 minutes); macOS and Windows join when a pull request touches
  build files, the toolchain, the workflow, the command line, MPI, VTKHDF,
  restart, run control or the console. Pushes to main run only what the
  gate did not (macOS and Windows tests and quick cases, MPI on macOS, the
  long cases, debug tests), skip docs-only merges, and a newer merge
  cancels the older run. The full tier runs nightly, by hand and with the
  label `full-ci`. HDF5 file locking is off in CI (flaky on macOS).
- **Banner font.** The name of the code on top of the log is set in the
  "Alpha" figlet font by Lennert Stock ("Foehn" over "craft", 133 columns
  with the box), as in the owner's example; the glyphs are in
  `banner_art.rs` with the credit. Only text changes.
- **Outer iterations in the log.** Every logged time step shows the
  residuals and the linear iterations of each outer iteration under its
  box. New `docs/sayings.md` (*Residuen-gaffen*), linked from the README.
- **Log look (D125).** The log opens with "Foehncraft" in block letters
  (see the banner font entry above). Every block is a box of asterisks as wide as its
  content and centred on the page, which has no fixed width any more
  (the banner is 133 columns). Summaries have blank rows, a heading and
  dashed rules; a logged time step starts with a box (step, time, dt,
  Courant number, outer iterations). Messages read
  `%FOEHN-I-CASE, text`: severity and the capitalised name of the source
  file that writes them. Only text changes; results, CSV and JSON are
  bitwise the same. Gallery 27 updated.
- **Cell-quality remediation (D50).** Steady runs on tetrahedra with skewed
  faces (Gmsh meshes without `Mesh.OptimizeNetgen = 1`) diverged with the
  least-squares pressure gradient. The solver now measures the face
  skewness at start-up; when faces exceed `solver.skewness_limit` (0.9),
  `solver.remediation = "auto"` (the default) switches to the Gauss
  pressure gradient (new key `solver.pressure_gradient`) and the
  Venkatakrishnan limiter, and reports it (`MESH001`, `MESH002`,
  `flow.log`, `flow.md`, `flow.json`). Meshes without such faces run
  bitwise as before (all catalogue cases). The raw Gmsh T-junction that
  diverged in iteration 87 converges; gallery 26, recipe 36, case
  `flow/pipe_gmsh_raw.toml` with its mesh in the repository.
- **Divergence report.** A pressure multigrid that breaks down in the
  middle of a run (the pressure-correction matrix no longer positive
  definite) is reported as a divergence (`RUN014`, `divergence.md`)
  instead of "the pressure level is not fixed"; `DIV003` names skewed
  faces anywhere in the mesh when the remediation is off.
- The mesh quality report counts the faces with a skewness above 0.9.
- `examples/meshes/tjunction_netgen.geo`: the T-junction with the Netgen
  optimisation; `tjunction.geo` loses a refinement field that Gmsh 4.15
  rejects (it never applied, the mesh is unchanged).
- `tools/plot/residuals_chart.py`: residual histories of several runs in
  one chart.

**Log output (D125–D127).** The log of `foehn flow` is rewritten so that a log passed on alone shows the run: a banner with version and build, framed blocks (input and output files, run control, mesh information with quality, fluid properties, solution settings as a matrix per equation, boundary conditions), tables with repeating header rows for iterations and time steps, summaries (convergence, verification, results per boundary, ledger, run time, warnings) and a closing frame with the exit code. Frames use asterisk rules; `[log] style = "box"` draws them with box characters. Console and `flow.log` are identical. Gallery 27, recipe 37.

**Configurable log table (D125, part 2).** New `[log] columns` (a list) chooses the columns of the iteration and time-step table: the residuals, the linear iterations, values at probes (`probe.<name>.<quantity>`) or in one cell (`cell.<index>.<quantity>`), the largest and smallest value of a quantity with the cell where it occurs (`max.velocity_magnitude`, `min.pressure`), the mass flow of a boundary and the time quantities; `[log] digits` sets the significant digits. Without `[log] columns` the table is the one of before, and no result changes with the columns (CPU and GPU), so `[log]` is not part of the case hash. `run.jsonl` and the machine formats go to 1.1 (additive): a `columns` row describes the table, a `table_row` row carries the values of every table line, and a `section` row carries every framed block of the log with its label, value and unit, so a monitor draws what the terminal shows. Gallery 28, recipe 38, case `flow/cavity_re100_columns.toml`.

**Case-file format 0.6 (D126).** New key `case_format` (absent = 0.5); old keys are mapped on reading and listed in the log; `foehn case upgrade [--write|--check]` rewrites files and keeps their comments.

**Renamed: "patch" is now "boundary" (D126).** Keys `[boundary.<boundary>]` stay as they were; the names that change are the file `patches.csv` → `boundaries.csv`, the field `patches` → `boundaries` in `result.json`, `flow.json` and the ledger, the quantity names `patches.*`, the VTKHDF array `patch` → `boundary`, and the words in the log and the reports. Scripts that read the old names must follow.

**Solver settings per equation (D127).** `[solver.momentum]` and `[solver.pressure]` replace the flat keys: `relaxation_velocity` → `momentum.relaxation`, `relaxation_pressure` → `pressure.relaxation`, `momentum_tolerance` → `momentum.tolerance`, `momentum_max_iter` → `momentum.max_iter`, `pressure_tolerance` → `pressure.tolerance`, `pressure_max_iter` → `pressure.max_iter`, `pressure_preconditioner` → `pressure.preconditioner`, `amg` → `pressure.amg`, and `scheme`, `limiter`, `limiter_k`, `central_blending`, `central_bounding` → `momentum.*`. All 73 example case files are upgraded. Old files still run (format 0.5).

**Settings that change during a run (D128).** New table `[[schedule]]`: entries with `at_iteration` (steady), `at_step` or `at_time` (transient) and `set = { key = value }` change settings from a prepared point of the run, so a whole run is set up before it starts (under-relaxation, tolerances, iteration limits, time step, output and log cadences). Schedulable are the keys a re-read may change (D40) without `run.limits.*` and `run.reread_every`; everything else (mesh, boundaries, schemes, fluid) is refused when the case is read, with the reason (`SCHED001`). Every change is a line in `flow.log`, a row in the "Run control" frame and an `event` row `RUN015` in `run.jsonl` (`key`, `old`, `new`); entries that have fired stay in force over a re-read, a restart applies the entries before its start. Case format stays 0.6 (a new optional table). Without `[[schedule]]` results, files and logs are bitwise unchanged. Gallery 29, recipe 39, case `flow/cavity_re100_schedule.toml`.

CPU results are bitwise unchanged against 0.5 (checked with `tools/check/compare_runs.py --across-versions` on the steady and the transient cavity; only the renamed names differ).

## 0.5 (2026-11-16) – stage 5: transient laminar flow, run control and Python

**Highlights.**

- **Transient flow.** PISO with variable-step BDF2 and Crank–Nicolson,
  outer correctors (Courant number 9 at time order 2), an adaptive time
  step from the integration error with exact step rejection, output at
  exact simulated times, potential-flow start, restart files that
  continue a run bit for bit, control files and re-reading the case file
  during a run, probes and force histories. Verified on the Taylor–Green
  vortex (time order 2.0–2.4, space order 2.1) and the cylinder benchmark
  of Schäfer & Turek (Re 20 and Re 100).
- **GPU.** The whole flow loop runs on NVIDIA GPUs from the same kernel
  source as the CPU, bitwise equal to the CPU on a Tesla T4.
- **Adjoint-ready kernels.** Dual-number derivatives of every kernel,
  transposed matrices as gathers, binomial checkpointing (D59).
- **Run contract and health.** `--json`, `--set`, `result.json`, the run
  record, exit codes and signals, the case schema, diagnostic codes, the
  estimate before a run, limits, provenance; the mass and kinetic-energy
  ledger and a divergence report with ranked causes and fixes.
- **Numerics and boundary conditions.** The bounded central scheme, slip
  walls, wedges, inlet profiles from tables, backflow treatment and
  convective outlets; derived fields (vorticity, Q, λ₂, wall shear stress,
  y⁺) with the output and from restart files.
- **Expressions and materials.** Boundary values, body forces and the
  viscosity as expressions of x, y, z and t; a material database with
  sources; regions.
- **Python.** The package `foehncraft`: cases, expression objects, runs in
  process with callbacks, results, materials and parametric studies; all
  scripts of the repository are Python now.
- **Verification.** The grid convergence index of every sweep of three or
  more meshes or time steps, and the generated verification manual.

The parts in detail, newest first:

**Scripts in Python (stage 5 part 6d, D61 (2)).** The shell scripts are
ported to Python and `tools/` is split into groups that run as modules
from the repository root: `tools/check/` (`ci_cases`, `compare_runs`,
`backend`, `c_free`, `kernels`, `vtkhdf`), `tools/bench/` (`build_hypre`
and the cloud GPU drivers with their shared steps in `cloud`),
`tools/mesh/`, `tools/plot/` (the charts), `tools/release/`
(`verification_manual`) and `tools/notebooks/` (the Colab notebooks).
`tools/ci_cases.sh SET` is now `python3 -m tools.check.ci_cases SET`,
`gpu/ptx-kernels/build.sh` is `python3 gpu/ptx-kernels/build.py`; CI,
docs, examples and error messages are updated, and CI lints the scripts
(ruff, syntax and names). See `tools/README.md`.

**Discretisation uncertainty and the verification manual (stage 5 part
6c, D67, D68).** A sweep of three or more meshes or time steps reports
for every monitored quantity (patch mass flows, mean pressures and forces,
force coefficients, benchmark values, viscous and numerical dissipation)
the observed order by the fixed-point iteration of Celik et al. (2008),
the extrapolated value, the band φ1 ± U, the grid convergence index and a
verdict (monotonic, oscillatory, divergent, unchanged): a table in
`flow.md` and `uncertainty` in `flow.json` and `result.json` (an
addition; `Result.uncertainty` in Python). Level sweeps no longer need an
exact solution or a benchmark; `expected_order` without `[analytic]` is
now refused (CASE005) instead of being ignored. New case
`cylinder_re20_gci.toml` (the benchmark 2D-1 on 6 144 to 98 304 cells,
`long` set): C_D extrapolates to 5.5797 ± 0.0004 inside the reference
range. New script `tools/release/verification_manual.py` writes
`docs/verification/manual.md`, `results.json` and a chart of the observed
orders from the case files and a catalogue run. Gallery 25, recipes 34
and 35 on new Verification pages; `tools/gci_chart.py`. Runs are bitwise
unchanged.

**The Python package (stage 5 part 6b, D61, D62).** `python/` holds the
package `foehncraft` with a native module (`crates/foehncraft-py`, PyO3,
built with maturin, abi3 for Python 3.10+): `Case` (read, change with
dotted keys, write; the TOML round trip holds for every example case;
relative paths kept when saved elsewhere), expression objects with Python
operators that render the strings of the case file (`foehncraft.expr`,
evaluated with the solver's own compiler), `run` in process or through
`foehn` with callbacks on every iteration or time step that can stop the
run, `Result` (summary, CSV tables, VTKHDF fields), the material database
and material builders, and `foehncraft.study` (grid, list, Latin
hypercube, Sobol; one case file per variant, `study.csv`, resume). The
engine gains `engine::Observer` (sees every row of the run record) and
`RunOptions::observer`; runs are bitwise unchanged. New CI job "Python
package" (ruff, pytest). New scripts `examples/python/poiseuille_inflow.py`
and `examples/studies/couette_viscosity_study.py`; gallery 24, recipe 33
on the new Python pages, case catalogue page "Python scripts".

**Expressions, materials and regions (stage 5 part 6a, D53, D102, D112,
D121, D124 W3/W4).** Boundary values (velocity, normal velocity, pressure,
total pressure, mass flow), the body force and the viscosity may be
strings of a small expression language in x, y, z and t, with
`[constants]` and piecewise linear `[tables]` (inline or from a file); the
strings are checked when the case is read (EXPR001–EXPR005, with the
place and a "did you mean") and compiled to a stack-machine program that
the solver evaluates with new in-house elementary functions
(`foehncraft_core::math`, D93 (6)), the same on every platform. Fluid
properties from a built-in material database (air, water, engine oil,
ethylene glycol, glycerol, each with its source) with `[fluid] material`,
`temperature` and `operating_pressure`; `[materials.<name>]` with `base`
and the forms constant, polynomial, Sutherland, power law, table (linear
or monotone cubic) and expression; the new command `foehn materials`
lists and evaluates them (also `--json`). `[regions.<name>]` assigns cell
zones to materials; non-fluid regions and unknown zones are refused
(REG001, REG002); different viscosities per region give a viscosity per
face. Walls take a `mass_flux` (blowing and suction), checked for closed
volumes (BC026), and expose per-face exchange coefficients
(`derived::wall_exchange`). The resolved property program is written into
`case.resolved.toml`; `properties_hash` and `materials_database` join the
provenance. The random-number key gains a stream word (`rng::keyed`;
meshes unchanged). `foehn flow --check` also checks the regions against
the mesh. New exact solutions `couette-viscosity` and
`couette-transpiration`; new cases `flow/couette_viscosity.toml`,
`couette_transpiration.toml`, `poiseuille_water.toml`,
`poiseuille_expression.toml`, `taylor_green_expression.toml` and
`channel_ramp.toml`; gallery 23, recipes 31 and 32 on the new
"Expressions and materials" pages; `tools/property_chart.py`. Cases
without the new keys run bitwise as before.

**Derived fields of stage 5 (part 5c, D72).** `[output] derived` adds
fields computed from the solution to every `fields*.vtkhdf`: `vorticity`
(components and magnitude), `q-criterion`, `lambda2`, `enstrophy`,
`strain-rate`, `pressure-coefficient` (reference state in
`[output.reference]`: velocity, pressure, density), `total-pressure`, and
on the patch blocks of the file `wall-shear-stress` and `y-plus`. The new
command `foehn post derive CASE` writes the same file afterwards from a
restart file (`--restart`, default `latest`; `--fields`, `--file`), equal
byte for byte to the file of the run. The VTKHDF writer gains boundary
face fields on the patch blocks; the `units` attribute lists the derived
datasets; the estimate counts them; `output.derived` and
`output.reference` may change during a run. `tools/render_mesh.py` gains
`--diverging`. New case `flow/couette_derived.toml` (exact on any mesh);
gallery 22, recipe 30 on the new Post-processing pages. Without `derived`
every output is as before.

**Boundary conditions of stage 5 (part 5b, D29).** New condition types
`slip-wall`, `wedge` and `convective-outlet` (∂u/∂t + U_c ∂u/∂n = 0 in
transient runs, the outlet flow balanced with the inflow, U_c by default
the mean outflow speed); inlet profiles from a table (`profile = "table"`,
`table`, `table_coordinate` x, y, z or the radius about an axis, the
table's sha256 in the case hash); backflow treatment at static and total
pressure outlets (`backflow = "total-pressure"`, the new default,
`"zero-gradient"`, the treatment before, or `"suppress"`, which closes the
faces where the flow would enter). Axisymmetric wedge meshes from any 2D
mesh of the box generator (`mesh.generate.wedge`, the axis without a
patch), and the exact solutions `uniform` and `pipe-poiseuille`. Seven new
diagnostic codes BC019–BC025. The restart file of a run with a
convective outlet gains the datasets `ub_old_x|y|z`. New cases
`flow/channel_slip.toml`, `poiseuille_table.toml` (with
`poiseuille_profile.csv`), `pipe_wedge.toml`, `cylinder_re100_short.toml`
and `cylinder_re100_convective.toml`; gallery 21, recipe 29. Runs whose
outlets see no backflow are bitwise as before; the Poiseuille cases on
perturbed prisms, polygons and mixed cells, where a few outlet faces see
inflow in the first iterations, change by 2e-6 relative
(`backflow = "zero-gradient"` gives the earlier results bitwise).

**Wall film requirements (D123, D124).** Requirements for the wall film of the Lagrangian sprays (L12): an Eulerian thin film on the wall faces with parcels for splash, rebound, separation and stripping; impingement regimes (Bai–Gosman, Kuhnke), capillarity and dry patches in the first version, CHT coupling of the heated film, ledger and reproducibility rules, staging F1 to F5 and validation cases; Milestone 1 keeps a surface mesh and surface halo of the wall faces, per-face wall boundary values including a wall mass flux, and gravity as a case vector. Documentation only.

**Numerics of stage 5 (part 5a).** A bounded central convection scheme
(`solver.scheme = "central"`, D25) with the bound β and a blend with linear
upwind; the time step from the error estimate of BDF2 and Crank–Nicolson
(`time.error_tolerance`, D65), with steps above the tolerance taken back
exactly and repeated shorter (`solves[].transient.rejected` in
`result.json`, an `error` value in the step rows of `run.jsonl`); output in
simulated time that the steps land on (`output.fields_interval`,
`fields_times`, `monitor_interval`, `run.restart_interval`,
`restart_times`, D66); and a potential-flow start
(`initial.potential_flow`, D52). The restart file gains the attribute
`dt_prev2` and, with the error estimate, the datasets `u_old2_x|y|z`;
older files still read. New cases `flow/taylor_green_error.toml`,
`flow/cylinder_potential.toml` and the variant `bounded-central` of
`scalar/oblique_step_2d.toml`; gallery 20, recipe 28,
`tools/time_step_chart.py`. Runs without the new keys are bitwise as
before.

**Material property requirements (D94–D103, L23–L25).** Requirements for a
material database and the handling of properties: database, case materials
and a resolved, hashed property program; property forms (constant,
polynomial, NASA-7 and NASA-9, Sutherland, tables with linear or monotone
cubic interpolation, polynomial c_p expressions, mixing rules, kinetic
theory, equations of state); checks; GPU evaluation; SI only; no property
changes at run time; a built-in starter set with IAPWS water and steam;
importers, table generators and a generic interface for external property
sources. Implementation starts in stage 5 PR 6 (μ and ρ) and continues with L1.

**Renamed from CFDCraft (and the short-lived Ennecraft) to Foehncraft**, after
the foehn wind of Innsbruck (see the README), so that the name cannot be
confused with other projects. Crates are now `foehncraft-*`, the command is `foehn`, the
environment variables are `FOEHNCRAFT_*`, and the repository is
`chiefenne/Foehncraft`. Entries below keep the names of their time.

**Faster CI.** Pull requests get a fast gate (about 5 minutes instead of
about 25): a `ci` build profile (release optimisation without LTO, results
bitwise equal), the case catalogue split over parallel jobs
(`tools/ci_cases.sh`), and a VTKHDF check that no longer computes unused
volumes of field files (11.5 minutes to seconds). Push to main, a nightly run
at 02:07 Vienna time and pull requests with the label `full-ci` run the full
tier: `release` profile, debug tests, every case including the cylinder at
Re 100, and the slow tests. One summary check, "CI OK". Main warms the `ci`-profile cache that pull
requests read (without it every PR compiled its dependencies from scratch).

**Run contract for scripts and agents (stage 5, part 4a).** `foehn flow`
can be driven by a program: `--set key=value` overrides (TOML values),
global `--json` (one JSON object on standard output, human text on
standard error) and `--quiet`, exit codes 0 finished, 1 error, 2 failed
checks, 3 stopped; SIGUSR1 writes a restart file, SIGTERM, SIGINT and
SIGUSR2 stop cleanly, `--restart latest` continues bitwise; budgets in
`[run.limits]` (wall time, steps or iterations, output volume). Every run
writes `result.json` (status, overrides, provenance with commit and case
hash, diagnostics, results, SHA-256 of the outputs; byte-identical between
identical runs) and the run record `run.jsonl`. 41 stable diagnostic
codes with key paths, locations and `--set` fixes; `foehn schema` prints
the JSON Schema of the case file, `docs/keys.md` is generated from it;
`--check` estimates memory, output and wall time; `--read-root` and
`--write-root` confine the files; CSV, VTKHDF and restart files describe
themselves; HDF5 files have no timestamps. The CLI is a thin layer on
`foehncraft_flow::engine`; `foehncraft-flow` without default features is
checked C-free in CI. Formats and codes: `docs/interfaces.md`; recipe 26,
gallery 18, case `cavity_re100_budget.toml`. No result changes: the
catalogue gives bitwise the fields of main.

**Health checks: conservation ledger and divergence report (stage 5,
part 4b).** Every flow run books mass and kinetic energy (D88): storage,
the terms of each patch (viscous work, convected energy, pressure work,
mass flow), the body force, the viscous dissipation of the discrete
operator, and the remainder, the numerical dissipation, which the second
law wants positive (D90 part 4), split into its pressure part (the
momentum interpolation) and the part of the convection and time
schemes. Steady runs give the
table every `[balance] every` iterations and at the end; transient runs a
compact line with every progress line and a time-integrated ledger of the
run (trapezoidal rule). `balance.csv`, `balance.svg`, `balance` rows in
`run.jsonl`, `solves[].balance` in `result.json`, tolerances with the
codes `BAL001`–`BAL003` (the new key `[balance] tolerance_energy` for
the negative numerical dissipation) and an optional stop. Measured: on the lid-driven
cavity the numerical dissipation is positive, about 1.5 % of the lid
power and falling with the mesh; on the Taylor–Green vortex it falls with
order 2.5, its pressure part with order 3. A run that diverges (D63) now writes its last valid state and
restart file, a VTKHDF snapshot of the failing cells and their
neighbours, and a report (`divergence.md`, `divergence.json`) with the
likely causes ranked by their evidence and a `--set` fix for each, and
ends with `RUN014` (exit code 1). A linear-solver breakdown counts as a
divergence, and a NaN in the continuity residual no longer slips past the
check. The restart file can hold point coordinates and cell volumes
(D91). Recipe 27, gallery 19, case `cavity_re100_energy.toml`,
`tools/balance_chart.py`, `tools/energy_budget_chart.py`. No result
changes: the catalogue gives bitwise the fields of part 4a.

### Adjoint-ready kernels (part 3)

Preparation for a discrete adjoint solver (D59; the solver itself is L17).
No result changes: all flow cases give bitwise the files of part 2.

- **Dual numbers:** `foehncraft_core::Dual<N>` implements `Real`, so every
  kernel body also runs on dual numbers and returns the exact derivatives
  of its results, from the same source. Switches (upwind direction,
  limiter branch, clipping) follow the values, i.e. they are frozen at the
  linearisation state; the limiter array ψ can be held constant.
  **Jacobians of 11 face, cell and boundary kernels agree with central
  differences in every input array (320 580 derivatives, largest relative
  difference 5e-7).**
- **Shape derivatives:** the geometry of `foehncraft-mesh` (face areas and
  centroids, cell volumes and centroids) is generic over the coordinate
  type, so derivatives with respect to the node coordinates come from the
  same code (165 024 derivatives against central differences, 2.8e-7).
- **Transposed matrices:** a transpose map of the matrix storage gives Aᵀ
  in the storage of A and the product Aᵀx without storing it, both gathers
  without atomics (`foehncraft_kernels::adjoint`; flow-device calls
  `transpose`, `matrix_product`, `transposed_product`; PTX entries
  `flow_transpose`, `flow_matrix_product`, `flow_transposed_product`).
  ⟨Av, w⟩ = ⟨v, Aᵀw⟩ to 1e-14 on the matrices of a SIMPLEC solve; CG with
  the multigrid and BiCGStab solve the transposed systems.
- **Binomial checkpointing** (`foehncraft_flow::checkpoint`, Griewank &
  Walther 2000): an optimal schedule (checked against a dynamic program),
  a driver for any primal run and the in-memory snapshot of the flow
  solver; the reverse sweep of a BDF2 run meets every level bitwise.
- Gallery 17, recipe 25, `tools/checkpoint_chart.py`, report
  [stage 5, part 3](docs/verification/stage5.md#adjoint-ready-kernels-part-3).

### GPU flow loop (part 2)

- **The flow loop on the GPU:** `run.backend = "cuda"` or
  `foehn flow --backend cuda` runs every flow case, steady and transient,
  on an NVIDIA GPU (compute capability 7.0 or newer), with all fields,
  matrices and old levels in GPU memory; results bitwise equal to the CPU
  (D31). **Tesla T4 (Colab): all 8 cases bitwise equal to the CPU; 722 ns
  per cell and SIMPLEC iteration on 970 225 polyhedra (7.1 times the two
  CPU threads of the VM), 1 049 ns per cell and PISO step on 98 304 cells
  (9.2 times).** Gallery 16.
- **One source down to the argument lists:** the 27 operations of the flow
  loop are entries of `foehncraft_kernels::entry` (a `#[repr(C)]` argument
  block and a body per index). The CPU loops and the PTX entries `flow_*`
  run the same body with the same block; the flow device is written once
  over an executor (`device::kernel`).
- **CUDA in one crate (D60):** new crate `foehncraft-cuda` holds all CUDA
  code (flow executor, the scalar and multigrid backend, the G1 backends
  and the CUDA C reference, moved from `foehncraft-fv` and
  `foehncraft-bench`); the solver crates find it through registered
  factories. CI lint `tools/check_backend.py`. The feature is now
  `foehncraft-cuda/cuda` (the CLI's `cuda` feature is unchanged).
- New tools `tools/compare_runs.py` (bitwise comparison of two runs),
  `tools/stage5_cloud.py` and `tools/stage5_colab.ipynb` (CPU against GPU
  on eight cases up to one million polyhedra); new cases
  `cavity_poly3d_gpu.toml`, `cylinder_re100_gpu.toml`; recipe 24.
- The CPU results of all flow cases are bitwise those of part 1. A missing
  NVIDIA driver now gives a message instead of a panic.

### Transient laminar flow (part 1)

Stage 5 comes in several pull requests and is released as 0.5 when it is
complete. The first part, the transient core and its benchmarks
([stage 5](docs/verification/stage5.md)):

- **PISO (Issa 1986)** with variable-step BDF2, Crank–Nicolson (first step
  BDF1, the start of Rannacher 1984) and BDF1; two correctors with the
  neighbour correction between them; optional outer iterations per step
  (PIMPLE-type) with a residual tolerance; the convecting flux and the
  deferred corrections extrapolated to the new time, which keeps plain
  PISO second order. A case is transient when it has a `[time]` table.
- **Adaptive time step** from the largest Courant number, with a growth
  limit inside the zero-stability range of BDF2.
- **Rhie–Chow time-step term (D27)** whose steady state is exactly the
  steady solution, for any Δt (cavity: equal to SIMPLEC to 2e-12).
- **Restart files (D42, HDF5):** a continued run is bit-identical to the
  run without the interruption. **Control files and re-reading (D40):**
  `.stop`, `.result_N`, `.read_toml_N`, `run.reread_every`. **Monitors
  (D43):** `history.csv`, `forces.csv`, `probes.csv`, field series,
  force coefficients.
- **Built-in cylinder mesh** `[mesh.cylinder]` (O-grid and wake block) and
  the parabolic inlet profile; the Schäfer & Turek benchmarks 2D-1 and
  2D-2 with their evaluation (C_D, C_L, St, Δp).
- **Results:** Taylor–Green time order 2.21 (BDF2) and 2.00
  (Crank–Nicolson) on the finest pair, space order 2.09, order 2 at
  Courant numbers up to 9 with outer iterations; cylinder Re 20 inside all
  reference ranges on 98 304 cells; Re 100 on 6 144 cells with C_D,max,
  St and Δp inside the ranges, on 24 576 cells C_L,max 0.5 % below its
  range and the others inside.
- `cfdcraft flow --restart FILE --end-time T`; seven new case files,
  gallery 14–15, recipes 21–23. The Release workflow now refreshes the
  cached README badges (recipe 6).

## 0.4 (2026-11-15) – stage 4: laminar steady flow

New crate `cfdcraft-flow`, kernel bodies `cfdcraft-kernels::flow` (one
source for the CPU and the GPU) and the command `cfdcraft flow`:

- **SIMPLEC and SIMPLE (D19).** Segregated outer iterations on the
  collocated, cell-centred polyhedral grid: momentum with implicit upwind
  and deferred linear-upwind convection, orthogonal diffusion implicit and
  the non-orthogonal and skewness corrections deferred, implicit
  under-relaxation; pressure correction with the SIMPLEC factor
  D^C = V/(a_P/α − Σ|a_N|), solved with CG and the stage-3 multigrid
  (hierarchy rebuilt every 10 outer iterations); reference cell when no
  boundary fixes the pressure.
- **Rhie–Chow interpolation (D27)** with the relaxation term of Majumdar
  (1988): the converged result does not depend on the under-relaxation
  (lid force equal to 3e-11 for α_u = 0.7 and 0.9).
- **Boundary conditions (D29):** wall (also moving), velocity inlet (vector,
  normal speed or the exact profile), mass-flow inlet, static- and
  total-pressure inlet and outlet (freely combined), symmetry (implicit per
  component). Periodic boundaries follow with stage 6.
- **Boundary-condition check (D30)** before every run and with
  `cfdcraft flow --check`: missing and unknown patches with "did you mean",
  net mass flow without a pressure boundary, over-specified flow paths,
  wall normal velocity, unused turbulence values, non-planar symmetry,
  reference-cell note; the guidance table of sensible combinations in the
  case catalogue.
- **Case file (D39):** `[fluid]`, `[flow]`, `[initial]`, `[pressure]`,
  `[boundary.<patch>]`, `[solver]`, `[analytic]`, `[verification]`, `[run]`,
  `[output]`; unknown keys and values with "did you mean"; the resolved case
  with all defaults in `case.resolved.toml`.
- **Output (D43):** `flow.log` with a header of what is written and how
  large, `residuals.csv`, `patches.csv` (mass flow, mean pressure, force),
  `wall_<patch>.csv` (pressure and wall shear stress per face, in global
  face order), `line_<name>.csv`, `fields.vtkhdf`, `flow.md`, `flow.json`
  and SVG charts (residuals, convergence, centre lines against the
  reference).
- **Verification:** exact solutions (Couette, Poiseuille) and the
  centre-line data of Ghia et al. (1982) for Re 100 and 1000; thirteen case
  files (CI runs all of them on Linux and the quick ones on macOS and
  Windows); tests for Couette, Poiseuille order, the cavity, relaxation
  independence, quick convergence with symmetry planes, the check, "did you
  mean" and bitwise equality on 1 and 4 threads.
- `Backend::set_matrix` (new matrix values on the same pattern) on the CPU
  and CUDA backends; `tools/render_mesh.py --no-edges`.
- Documentation: [stage 4 verification](docs/verification/stage4.md),
  gallery 12–13, recipes 18–20, flow cases, keys, boundary conditions and
  guidance in the case catalogue.

---

## 0.3 (2026-11-14) – stage 3: pressure solver

New module `cfdcraft-fv::amg`, kernel bodies `cfdcraft-kernels::amg` (one
source for the CPU and the GPU, float32 and float64) and the command
`cfdcraft poisson`:

- **Smoothed-aggregation multigrid (D35).** Strength of connection,
  three-phase greedy aggregation in the cell order, filtered and
  Jacobi-smoothed prolongator, Galerkin coarse operators, explicit
  restriction (gather, no atomics), dense coarsest level; deterministic host
  setup in float64. Plain aggregation as an option.
- **Symmetric V-cycle** with a Chebyshev (default) or damped Jacobi smoother
  in D⁻¹A, λ_max from a fixed power iteration.
- **Mixed precision (D37).** The hierarchy (including a float32 copy of the
  fine matrix) in float32, CG in float64; `precision = "double"` for
  comparison. R10 allows f32 only in the multigrid kernels and rejects
  contracted, approximate and flush-to-zero f32 arithmetic.
- **Flexible CG** (Notay 2000). `[solver] linear_solver = "cg"` and
  `preconditioner = "amg"` in `cfdcraft scalar` (also AMG with BiCGStab);
  the report shows the linear iterations and the multigrid setup time.
- **GPU.** PTX entries `amg_*_f32`, `amg_*_f64`, `blas_axpy`, `blas_xpby`;
  the CUDA backend runs the V-cycle with all vectors resident.
- **hypre reference (D20).** Cargo feature `hypre`: a C shim over hypre's
  public interface (BoomerAMG with PCG), `tools/build_hypre.sh` builds hypre
  from source (CPU or CUDA); a CI job builds it and compares.
- **`cfdcraft poisson`.** Mesh sweeps with several solvers and backends;
  report of iterations, setup and solve times, ns per cell and iteration,
  hierarchy, differences to hypre, bitwise comparison across backends;
  checks of iteration growth and agreement.
- **Verification.** Stage-3 tests (iterations nearly independent of the
  mesh size on all mesh types, mixed precision equals float64,
  SPD V-cycle, bitwise reproducibility, agreement with hypre), five Poisson
  case files and one scalar case, gallery 10–11, recipes 15–17, the
  explanation page `docs/verification/stage3.md`, `tools/stage3_colab.ipynb`.

## 0.2 (2026-11-14) – stage 2: operators on a scalar equation

New crate `cfdcraft-fv` (features `hdf5`, default on, and `cuda`) and new
kernel bodies in `cfdcraft-kernels` (`fv`, `blas`), one source for the CPU
and the GPU:

- **Least-squares gradient (D24).** Weighted least squares over the face
  neighbours; weights per cell-face entry precomputed on the host;
  fixed-value, fixed-gradient and symmetry boundaries keep linear fields
  exact on every mesh type.
- **Convection (D25).** First-order upwind and linear upwind as a deferred
  correction; Venkatakrishnan and Venkatakrishnan–Wang limiters.
- **Diffusion (D26).** Over-relaxed non-orthogonal correction, optionally
  limited.
- **Assembly (D31, D37).** Face kernel for the flux coefficients, cell
  kernel that gathers them into a sliced-ELL row (C = 32, σ = 1), the
  right-hand side and the Jacobi diagonal; implicit under-relaxation. No
  atomics; results independent of the thread count.
- **BiCGStab (D36)** with Jacobi preconditioning; dot products in fixed
  blocks of 256, the same order on the CPU and the GPU.
- **Backends.** CPU (rayon) and NVIDIA GPU (`cuda`: the bodies as PTX entry
  points `fv_*`, `blas_*` in `gpu/ptx-kernels`, all fields resident on the
  GPU).
- **`cfdcraft scalar`.** Case file with `[problem]` (manufactured solutions,
  boundary profiles), `[solver]`, `[run]` (backends compared with each
  other), `[verification]` (refinement sweeps, expected order, bounds),
  `[[variants]]` and `[output]` (VTKHDF fields, sampling line). Reports in
  Markdown and JSON with time per phase and ns per cell and iteration (R6),
  convergence and profile plots as SVG.
- **Verification.** Tests for exact gradients, no new extrema, order of
  accuracy 1.8–2.2 on hex, tet, poly and mixed meshes in 2D and 3D
  (release builds, R7), bitwise reproducibility; seven scalar case files,
  gallery examples 8 and 9, recipes 12–14, the explanation page
  `docs/verification/stage2.md`.
- **CI.** Every scalar case except the GPU one runs as a test (R5);
  `tools/check_kernels.sh` refuses atomics, f32 and fused or approximate f64
  arithmetic in the kernels and the PTX (R10).
- **GPU check.** `tools/stage2_colab.ipynb` and `tools/stage2_cloud.sh`
  (CPU against two GPU runs on 0.9 million polyhedra). Result on a Tesla
  T4 (Colab): both GPU runs, the four oblique-step schemes and the sweep
  are bitwise equal to the CPU; 7.1 s against 158.8 s on the 2-thread
  Colab VM.

---

## 0.1 (2026-11-14) – stage 1: mesh

- Release workflow (`.github/workflows/release.yml`): creates the tag
  `v<version>` on `main` and a GitHub release with the changelog section of
  that version as notes; dry-run by default (recipe 6).

New crate `cfdcraft-mesh` (features `hdf5` and `metis`, both on by default;
`mpi` for the MPI halo test):

- **Mesh structure (D23).** Faces as node lists, `owner` and `neighbour`
  per face, the faces of each cell with their orientation; patches and cell
  zones. Order: inner faces, processor faces, boundary faces by patch;
  cells inner, owned cells touching the halo, halo cells by source rank,
  each group in reverse Cuthill-McKee order (R1). u64 global ids for every
  cell, face and node in input order (R2). `validate()` checks index ranges,
  ordering and topological closure (every edge used twice).
- **Geometry.** Face area vectors and centroids from a triangle fan about
  the node average, cell volumes and centroids from tetrahedra on the same
  fan: Σ S = 0 to round-off for every cell, volumes add up to the domain
  volume.
- **Quality report.** Closure, total against enclosed volume, patch areas,
  non-orthogonality, skewness, face warp, aspect ratio, volume ratio,
  inverted faces, non-positive volumes; Markdown and JSON.
- **Gmsh reader (D33).** MSH 4.1 ASCII and binary (either endianness),
  tetrahedra, hexahedra, prisms, pyramids; physical surfaces as patches,
  physical volumes as cell zones, periodic links; refuses higher-order
  elements and other versions with a clear message.
- **Test mesher (D34).** Box meshes of hexahedra, tetrahedra (Kuhn split),
  polyhedra (dual of the tetrahedra), mixed cells; 3D or 2D one cell thick
  (D3); exponential grading per direction, one- or two-sided; nested
  refinement levels; node perturbation by the counter-based generator,
  boundary nodes kept on their faces. Conversion of any tetrahedral mesh into
  polyhedra with the exact volume (also on curved walls).
- **Renumbering.** Reverse Cuthill-McKee and shuffle, with the ids kept.
- **Partitioning (D32).** METIS (vendored) and recursive coordinate
  bisection; imbalance, cut faces and neighbours in the report.
- **Decomposition and halo (D38, R3).** Local meshes with halo depth as a
  parameter; per-neighbour send lists and contiguous receive ranges;
  several fields per message; host-staged transport now, GPU-aware selected
  at run time later on the same plan. Halo geometry filled by exchange.
- **VTKHDF writer (D41).** VTKHDF 2.4 `PartitionedDataSetCollection`:
  block `internal` with cell fields and one block per patch; standard VTK
  cells and `VTK_POLYHEDRON`; global-id order. HDF5 built from source and
  linked statically (needs CMake).
- **Point location and tracking (D47).** Tetrahedral-decomposition walk
  from cell to cell through the faces, with a bin search where the walk
  stops at a non-convex boundary; reports where a track leaves the mesh or
  the rank.

Tests: closure, volume and patch areas of 16 generated variants; Gmsh ASCII
against binary, zones, prisms, pyramids, periodic links, refusals; VTKHDF of
all types; point location on all types; decomposition with METIS and RCB on
1, 2, 3 and 5 parts and 1 and 2 halo layers; **golden values (R4)** for 32
cases of mesh type × dimension × perturbation × refinement × 1, 2 and 4
ranks, checking that owned volumes sum to the total and that every halo
cell has exactly one owner; the MPI halo exchange on 2 and 4 ranks in CI.

CLI: `cfdcraft mesh CASE.toml | FILE.msh` builds or reads, renumbers,
checks, partitions and writes the report and `mesh.vtkhdf`. G1:
`mesh.type = "poly" | "tet" | "hex" | "mixed"` runs the benchmark on
stage-1 meshes.

Tools: `tools/check_vtkhdf.py` (checks files with VTK's reader),
`tools/render_mesh.py` (gallery pictures), `tools/gmsh_test_meshes.py`
(the Gmsh test files), `examples/meshes/tjunction.geo`.

Documentation: gallery examples 3–7, mesh cases and keys in the case
catalogue, recipes 7–11, the G1 stage-1 rerun, implementation notes in
D23, D32, D38, D41 and D47, new open item O15.

Findings:

- Polyhedral boundary faces merged across a curved wall lose volume
  (0.34 % on the T-junction); keeping one planar piece per triangle there
  makes the dual exactly as large as the tetrahedral mesh.
- VTK computes the volume of a polyhedron as that of the convex hull of its
  nodes, so the VTKHDF check computes it from VTK's faces instead.
- **G1 on polyhedra (shared cloud machine, 2 million cells):** bitwise
  equal; the single-source bodies are 25–42 % faster on cell gather, equal
  on SpMV-CSR, 4–30 % slower on face flux, as on a hexahedral box of the
  same size. Shuffled order costs a factor 3 to 4. Quiet-machine and GPU
  reruns are open (O15).

---

## 0.0 (2026-11-14) – stage 0: foundations and gate G1

Workspace (`Cargo.toml`, Rust 2024 edition, minimum Rust 1.89):

- `cfdcraft-core` (`no_std`): the generic floating-point type `Real`
  (f64 reference path, f32 possible, D7), 32-bit local and 64-bit global
  indices, pairwise summation in a fixed order (D31), counter-based random
  numbers keyed by identity, step and event (D47).
- `cfdcraft-kernels` (`no_std`): the kernel bodies, one source for CPU and
  GPU: face flux, cell gather, SpMV in CSR and SELL-C-σ. Gather-based, no
  atomics. Feature `checked-indexing` for bounds-checked loads.
- `cfdcraft-parallel`: `Communicator` trait with `SerialComm` and `MpiComm`
  (feature `mpi`, system MPI library, D9); reproducible all-rank sums;
  multi-threaded sums bitwise equal to the sequential sum for any number of
  threads.
- `cfdcraft-bench`: gate G1. Synthetic periodic face-based mesh (natural or
  shuffled numbering), CSR and SELL-C-σ matrices, backends `cpu-serial`,
  `cpu-threads`, `cpu-native`, and with feature `cuda` `cuda-reference`
  (hand-written CUDA C, compiled by NVRTC at run time) and `cuda-rust` (the
  kernel bodies compiled to PTX). TOML case files, JSON, Markdown and SVG
  reports, G1 verdict per candidate/reference pair.
- `cfdcraft-cli`: the `cfdcraft` command with `info`, `bench g1` and
  `bench backends`.
- `gpu/ptx-kernels`: the kernel bodies as PTX entry points, built with the
  nightly toolchain (`build.sh`).

Continuous integration (`.github/workflows/ci.yml`, D22): format, clippy and
docs; tests in debug and release on Linux, macOS and Windows; minimum Rust
version; MPI smoke test with 2 and 4 ranks on Linux and macOS (O12); PTX
build of the single-source kernels; G1 smoke run on every platform.

Cloud GPU runs: `tools/g1_cloud.sh` (installs Rust, builds PTX and CLI for
the GPU found, runs G1 twice) and `tools/g1_colab.ipynb` (the same on a free
Google Colab T4).

CLI: `cfdcraft info` reports the communicator and the rank count.

Documentation: [gallery](docs/gallery.md), [case catalogue](docs/cases.md),
[recipes](docs/recipes.md), [G1 procedure and results](docs/benchmarks/g1.md).

Findings:

- **G1 GPU verdict, Tesla T4 (Google Colab), 10 million cells: PASS.** The
  single-source Rust kernels, compiled to PTX, run within 1.0 % of the
  hand-written CUDA C kernels on all four kernels (220–255 GB/s of 320 GB/s),
  in two runs, with results bitwise equal to the CPU. D8: one kernel source;
  D11 stands. The single-source GPU route needs nightly Rust (O14).
- **G1 CPU verdict, Intel i9-9900K (macOS), 10 million cells: PASS** in two
  runs: largest time ratio single-source against hand-written Rust loops
  1.018, results bitwise equal, 20–26 GB/s.
- The rustc NVPTX target supports compute capability 7.0 (Volta) and newer
  only; G1 needs such a GPU for the single-source route (O13). The
  maintainer's GTX 960 (compute capability 5.2) runs the CPU verdict and the
  CUDA reference (`g1_gpu_reference_4m.toml`, recipe 2); the GPU verdict is
  taken on a free Colab T4 (recipe 3).
- On the CPU the single-source bodies match hand-written loops once the
  parallel loop uses large enough work packets (64 Ki outputs): with 4 Ki the
  face-flux kernel was about 30 % slower on 10 million cells.
- A branching max/min in the upwind flux cost bandwidth on random mass-flux
  signs; `Real::max_of`/`min_of` are now branch-free.
