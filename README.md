<p align="center">
  <img src="assets/logo/foehncraft.png" alt="FoehnCraft logo: an engraved peregrine falcon with the pressure gradient on its wing" width="180" height="180">
</p>

<h1 align="center">Foehncraft</h1>

<p align="center">
  An open-source, industry-strength, general purpose CFD solver, written in Rust and built for modern GPUs.
</p>

<p align="center">
  New here? Take the <b><a href="docs/quickstart.md">quick start</a></b>: hot water mixes into cold water in a pipe junction, computed in about 30 seconds.
</p>

---

> **Status: release 2.5.0.** Incompressible, low-Mach and all-speed compressible flow, laminar,
> RANS and large-eddy simulation (LES, hybrid RANS–LES), the energy equation, conjugate heat transfer with several fluids and
> solids, buoyancy and rotating machinery, on CPUs and GPUs and on
> several MPI ranks, with the first multiphysics modules: Lagrangian sprays,
> species and laminar and turbulent reacting flows (hydrogen flames, solid fuel furnaces), fog in the gas, heat pipes, water and steam with boiler circuits,
> Monte Carlo radiation, two fluids by the volume of fluid and the two-fluid model with cavitation, liquids as particles, melting, castings and plastics moulding, engine cylinders with moving valves, porous regions,
> deforming meshes, a structural solver, immersed walls and topology optimisation of them. The stage plan
> and every decision are in [docs/requirements.md](docs/requirements.md);
> [What works today](docs/features.md) lists what is on `main` now and the
> [changelog](CHANGELOG.md) what changed.

[![CI](https://github.com/chiefenne/Foehncraft/actions/workflows/ci.yml/badge.svg)](https://github.com/chiefenne/Foehncraft/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/chiefenne/Foehncraft)](https://github.com/chiefenne/Foehncraft/releases)
[![Rust 1.89+](https://img.shields.io/badge/rust-1.89%2B-orange.svg)](Cargo.toml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

<p align="center">
  <b><a href="docs/quickstart.md">Quick start</a></b> ·
  <b><a href="#install">Install</a></b> ·
  <b><a href="docs/features.md">What works today</a></b> ·
  <b><a href="docs/gallery.md">Example gallery</a></b> ·
  <b><a href="docs/applications.md">Engineering gallery</a></b> ·
  <b><a href="#connect-an-ai-assistant-claude-chatgpt-others">Connect an assistant</a></b> ·
  <b><a href="#documentation">Documentation</a></b>
</p>

<p align="center">
  <a href="docs/gallery/moving-solids.md#container-hero-video"><img src="assets/readme/hero_container.webp" alt="Rendered video of a steel container cut open: a hydrogen flame grows from the left end past four stacks of cargo, turns into a detonation, and a relief plate on four coil springs lifts off the roof" width="900" height="506"></a>
</p>

<sub>A loaded container with 30 vol% hydrogen in air, from the flame to the
detonation and the relief plate on its four springs
([gallery 588](docs/gallery/moving-solids.md#container-hero-video),
[MP4](assets/readme/hero_container.mp4)). The gas is the result of the run,
the container and the cargo are drawn. A demonstration, not a validated
blast.</sub>

<table>
  <tr>
    <td><a href="docs/gallery/energy.md#laptop-heat-pipe"><img src="assets/readme/hero_heat_pipe.jpg" alt="Cutaway of a flattened copper heat pipe above two chips and a fin stack: the far half shows the wick surface, red where water evaporates over the chips and blue where the vapour condenses over the fins; the near half shows the liquid pressure in the wick with white arrows of the liquid flowing back; stream lines of the vapour run from the chips to the cold end" width="900" height="506"></a></td>
  </tr>
  <tr>
    <td><a href="docs/gallery/particles.md#particle-film"><img src="assets/readme/hero_particle_film.webp" alt="Rendered film of 32 seconds in four scenes: three gear shafts in a cut-open gearbox throw golden oil up to the top shaft; honey runs out of four nozzles into four glass jars, one after the other; a print head lays a new layer of turquoise plastic on the spiral wall of a fan housing; three lines of grey thermal paste on a chip are pressed into one flat pad under a clear plate" width="900" height="506"></a></td>
  </tr>
  <tr>
    <td><a href="docs/gallery/sprays.md#spray-g"><img src="assets/readme/hero_spray_g_cutaway.jpg" alt="The eight plumes of the ECN Spray G gasoline injector in 3D at 0.4 ms, cut open along the plane of plumes 1 and 5 under the injector: drops as spheres coloured by their diameter, liquid blobs at the holes breaking up into clouds of small drops with larger drops at the plume heads; behind them the plane shows the fuel vapour on one side and the gas cooled by evaporation on the other, with labels and colour bars" width="900" height="506"></a></td>
  </tr>
  <tr>
    <td><a href="docs/applications/heat-exchangers.md#shell-tube-hx"><img src="assets/readme/hero_hx_cutaway.jpg" alt="Stepped cutaway of the shell and tube exchanger: the air temperature around the tubes on the mid plane, 300 °C at the inlet nozzle, the water in the tubes near 20 °C and air stream lines winding round the baffles to the outlet at about 125 °C" width="900" height="506"></a></td>
  </tr>
  <tr>
    <td><a href="docs/applications/process-engineering.md#sugar-dryer-cooler"><img src="docs/figures/applications/sugar_dryer_cooler_hero.jpg" alt="Cutaway of a fluid bed dryer-cooler for sugar 45 s after wet crystals were put in: red arrows bring hot air at 80 °C under the dryer bed and blue arrows cool air at 20 °C under the cooler bed; the dryer bed is coloured by the moisture of the crystals, dry below the drying front and wet above it, the cooler bed by the sugar temperature, and stream lines of the moist air rise into the two hoods" width="900" height="506"></a></td>
  </tr>
  <tr>
    <td><a href="docs/gallery/multiphase.md#wall-boiling"><img src="assets/readme/hero_tube_boiling.jpg" alt="Illustration of the Bartolomei B-7 tube: water entering at 193 °C, the liquid speed on the axis plane, the liquid temperature on six sections up to saturation at 284 °C, steam bubbles appearing at the wall and filling the upper end, red arrows of the wall heat" width="900" height="506"></a></td>
  </tr>
  <tr>
    <td align="center"><a href="docs/gallery/sprays.md#spray-device-surface"><img src="assets/readme/hero_spray_g_flyby.webp" alt="Animation of all eight plumes of the ECN Spray G injector from 0 to 1.2 ms: the camera comes down beside the injector tip looking with the flow, the plumes open like petals around it, then the camera swings down and pulls back while the drops, spheres sized by their diameter and coloured by their speed from orange near the nozzle to dark blue, break up and spread into eight rounded clouds" width="560" height="315"></a></td>
  </tr>
</table>

<sub>Real results of Foehncraft, each linked to its entry: a flattened
laptop heat pipe cooling two chips, with evaporation, condensation and the
liquid in the wick; four liquids as particles, gear oil, honey, molten
plastic and thermal paste ([MP4](assets/readme/hero_particle_film.mp4), the
liquids computed, the scenery drawn, a demonstration); the eight plumes of the ECN Spray G gasoline injector
cut open at 0.4 ms, with the fuel vapour and the gas cooled by evaporation
behind them; a shell and tube heat exchanger cut open; a fluid bed
dryer-cooler for sugar in the first minute of a wet batch; water boiling
in a heated tube against Bartolomei et al. (two-fluid model with wall
boiling); and the eight Spray G plumes under the drawn injector tip from
the first drops to 1.2 ms (Lagrangian parcels with KH-ACT breakup and
collisions, drops sized by their diameter and coloured by their speed).</sub>

## From one sentence to a moving rotor

> *"Make a 2D domain with three rotors (3, 5, 7 blades), each rotating with
> different speed, one turns in opposite direction and make an animation of
> the vorticity"*

One sentence in a chat with an AI coding assistant connected to
Foehncraft's MCP server (`foehn mcp`) started it. The assistant wrote the
Gmsh mesh script and the case file, checked the mesh, ran the transient
case with three sliding rotors through `foehn` (runs wait for the
engineer's approval in the chat), and rendered the vorticity into this
animation with ParaView. No GUI, no meshing by hand, no case file typed.

<p align="center">
  <a href="docs/gallery/flow.md#curved-blades"><img src="assets/readme/three_rotors.gif" alt="Animation of the vorticity in a vessel with three stirrers that start from rest: three straight blades at +10 rad/s, seven curved blades at +20 rad/s and five straight blades turning the other way at −15 rad/s" width="800" height="360"></a>
</p>

<sub>Three rotors on a sliding mesh by imprinting at +10, +20 and −15 rad/s,
started from rest: 26 060 cells, 800 time steps in about ten minutes on four
CPU cores. The seven curved blades and the movie script were refined in a
second chat ([gallery 225](docs/gallery/flow.md#curved-blades));
[MP4](assets/readme/three_rotors.mp4). Connect your own assistant:
[docs/agents.md](docs/agents.md).</sub>

## From one question to a design number

> *"How much water do I need to spray to cool 300 °C air to 150 °C before
> the filter?"*

The same kind of chat, with an engineering question instead of a picture.
The assistant wrote the duct and the nozzles, guessed the water flow from
the heat balance, ran it, read the outlet temperature, interpolated and
checked the result with a third run and on a finer mesh: **about 3.55 g/s
of water per 0.1 m of duct depth (5.9 % of the air mass flow), all of it
evaporated**. Then it
added what nobody asked for: 150 °C is only the mean, the air along the
walls leaves at up to 225 °C. Every run stated its limitations, and the
session is journaled so anyone can replay it.

<p align="center">
  <a href="docs/gallery/runs.md#spray-cooler-chat"><img src="docs/figures/gallery/spray_cooler_hero.png" alt="Air at 300 °C cooled by three water sprays in a duct: the air temperature as colour contours with the droplet streams, and below it a magnified view of the start of the upper spray with the single droplets as white dots" width="800" height="488"></a>
</p>

<sub>Steady evaporating sprays with k-ω SST on 3000 cells (the picture: the 12 000-cell mesh), three runs of about
seven minutes each on four CPU cores, and a mesh check on 12 000 cells. The transcript, with the assistant's
slips and the refusals of the action table:
[docs/agents.md](docs/agents.md#a-recorded-chat-sizing-a-spray-cooler).</sub>

## What works today

- **Meshes.** Polyhedral cells in 2D and 3D, read from Gmsh, SU2, CGNS, OpenFOAM, Fluent `.msh`, VTK and VTKHDF.
- **Flow.** Steady and transient; SIMPLEC, PISO and a coupled solver; periodic pairs, translated or turned for one sector of a part that repeats round an axis (also a sector that reaches the axis); RANS from k-ω SST to k-ε-ζ-f₀, with model-correction fields (production multiplier and sources) for learned or inferred corrections; large-eddy simulation (kinetic-energy-preserving convection, the σ, WALE, Vreman, AMD and Smagorinsky subgrid models with the subgrid and numerical dissipation in the energy ledger and a dynamic procedure that finds their coefficient from the resolved field (along path lines, over the volume or over homogeneous planes), statistics and spectra over homogeneous directions, DDES and IDDES on SST, synthetic inflow turbulence, a wall-modelled LES with an exchange point, the total-stress-conserved correction and a thermal wall model (with the integrated high-Pr wall layer, also in RANS), the subgrid heat flux, LES on ranks with synthetic inflow, the wall model, the hybrid models and periodic channels, the subgrid model as a device kernel, one transport equation for the subgrid energy, two fluids by the volume of fluid with subgrid terms at the interface, an explicit third-order Runge–Kutta step and its IMEX variant with implicit diffusion for wall-resolved meshes; show cases of thermal mixing in a T-junction and of a free jet fed by synthetic turbulence).
- **Heat.** The energy equation, conjugate heat transfer with several fluids and solids (laminar beside turbulent streams, sealed gases with their own pressure and buoyancy, plates without cells between two streams, duty, effectiveness and NTU of an exchanger, a tube-and-fin coil, also as one periodic module of a long exchanger), heat pipes with a wick and evaporation and condensation at its surface, tilted against gravity, with a wick that dries out where it cannot hold the liquid, and their thermal resistance and heat transport limits (capillary, sonic, entrainment, viscous and boiling), buoyancy, low-Mach density, all-speed compressible flow in its first stages (an ideal or real gas with the conservative total energy, laminar or with a RANS model: sound waves, compression heating, gas films, total-state inlets, supersonic outlets and non-reflecting ends, a nozzle with a normal shock up to Mach 3.3, a shock flux that takes the ringing out of shocks, shock tubes against the exact Riemann solution, a supersonic inflow with a wedge and an expansion corner at Mach 2 against the oblique shock and the Prandtl–Meyer fan, the Mach disk of a round under-expanded jet against the measured law, an exhaust valve that opens while its cylinder empties, the narrowed jet of a sharp-edged slot and orifice (within 1 % of the exact solution and of measurements), a far field that lets sound and shocks leave the box, deforming meshes with pistons that drive a shock and an expansion wave against their exact solutions and the work of the moving wall in the first law, a restart that continues bit for bit, a vessel that empties through a choked nozzle on its exact law, runs on several ranks byte for byte as one rank, and a real gas with the cubic equations of Peng–Robinson and Soave–Redlich–Kwong, carbon dioxide at 100 bar in a shock tube and a nozzle against the exact solutions of its equation, pressure solves whose preconditioner and iterations the solver chooses itself, the GPU backends on one rank, and species mixtures and reacting flows with the gas of the composition of every cell: hydrogen driving a shock into air, a closed vessel of hydrogen and air that burns to its exact equilibrium, a shock that rolls up a cylinder of hydrogen, and the afterburner of a jet engine from its flame at Mach 0.2 to the plume behind the nozzle, water hammer in a liquid that carries sound, vessels behind an outlet that need no mesh, and turbulent layers with their friction heating, a flat plate at Mach 0.8 on the recovery temperature and the friction law of van Driest, and a transonic diffuser with a weak and a strong shock that separates the boundary layer, and a strong under-expanded jet started from still air in a steady run by a pseudo-time step per cell and limits that keep the pressure and temperature positive; step 33), Monte Carlo radiation, also in cases without solid regions with each wall's emissivity in its own thermal condition and with the weighted sum of grey gases of the local H₂O and CO₂, across the gas gaps of a conjugate case with its cost held by a target error and of H₂O/CO₂ flue gas by the weighted sum of grey gases, and an offline line-by-line reference of gas spectra (HITRAN/HITEMP lists, exact slab, spectral Monte Carlo, k-distribution tables, FSCK slab, own WSGG fit, SLW slab and ALBDF tables, FSCK and SLW look-up tables over temperature and mole fractions, multi-group FSCK for hot gas in front of cold gas, which the gas of a conjugate case can radiate by; tables of real flue gas built from HITEMP ship with the examples).
- **More physics.** Rotating machinery (moving frame, sliding mesh; one blade passage in place of all, also in time and with bubbles), Lagrangian sprays with evaporation and condensation (water and fuel liquids, 1/3-rule film, high-pressure droplet surface), breakup and drop collisions, dense sprays that take room from the gas (ECN Spray A computed against its measured liquid length, vapour and mixture), fluid beds of solid particles as dense particle flow (MP-PIC; a sugar dryer-cooler), gas mixtures at supercritical pressure with the Peng-Robinson equation of state, the start of a spray from a run through its cavitating nozzle, fog that nucleates in a supersaturated gas or on condensation nuclei (moments of the droplet sizes, QMOM; κ-Köhler activation of soluble and Fletcher's of insoluble nuclei; nucleation and activation averaged over a presumed β-PDF of the mixture fraction in turbulent mixing; Lorenz-Mie optics of the droplets that give the fog's visibility and let it absorb and scatter in the Monte Carlo radiation; wet steam and humid air condensing in supersonic nozzles on the all-speed solver, with the condensation shock behind the throat where the measurements of the Barschdorff nozzle put the first droplets; droplets that merge, settle and deposit on the walls, with every gram on a wall booked; fog of fuels, methanol, ammonia or a liquid of your own, and fog in a gas that still reacts; the visible plumes of cooling towers against photographs, in air that cools as it rises), multi-hole injectors described by their mounting and holes and drawn as standard or own tips, species and reacting flows (laminar, and turbulent with the eddy dissipation concept or model; hydrogen and ammonia chemistry of the Lund model with mixture-averaged diffusion and the thermal diffusion of H and H₂, a stoichiometric hydrogen–air flame at its measured speed, balanced splitting of transport and chemistry so that a laminar flame does not depend on the time step, a lean hydrogen flame that breaks into cells, one-dimensional flamelets and flamelet tables, premixed and diffusion with beta PDFs and a stretch axis, read by laminar and turbulent flows: a lean hydrogen flame in seconds and the turbulent DLR H3 hydrogen jet flame, with its NO carried by a transport equation of its own; the same jet with finite-rate chemistry under the partially stirred reactor or the eddy dissipation concept with constants of each cell, a hydrogen flame lifted in a hot coflow, and a turbulent lean hydrogen flame read at the stretch of its turbulence and burnt by a turbulent flame speed closure with the leading-point speed of lean hydrogen; the flashback margin of the walls by the critical velocity gradient of Lewis and von Elbe, and a lean hydrogen flame that flashes back along the wall of a cold tube; hydrogen burning in a Mach 2.44 stream of hot air on the all-speed solver, the combustor of Burrows and Kurkov against its measured exit profiles; swirl in axisymmetric wedges, and the TU Delft hydrogen swirl burner as a 5° wedge against its PIV, OH-PLIF and NO; flamelet tables with heat-loss levels from burner-stabilised flamelets, read at the enthalpy that cooled walls take from the gas, and ammonia and ammonia–hydrogen flamelets and tables with fuel NO; a solid fuel as an equivalent gas that keeps its elements and its measured heating value, global mechanisms for that gas compared with GRI-Mech 3.0 over a matrix of reactors and one of our own whose CO burnout is fitted to it, and a staged furnace that burns it above a bed (also with the volatiles released over the splash zone) and radiates its heat to the membrane walls by the weighted sum of grey gases of the local H₂O and CO₂; one solid fuel particle that dries, releases its volatiles and burns its char on a kernel shared with the coming fuel parcels, a reduced fluidized bed held at its preset temperature that closes its energy balance against the radiation of the furnace above it), water and steam (IAPWS-IF97) with boiler tube circuits coupled to the walls of a 3D flow, two fluids by the volume of fluid with evaporation and film boiling, dispersed bubbles by the two-fluid (Euler–Euler) model with any number of dispersed phases (sizes, air and steam, oil; second-order transport that keeps the sum of the fractions, virtual mass, restart; blending of the continuous phase, so packed steam carries water drops and oil and water separate into layers; a pressure force from the faces that keeps layers at rest still and lets a water surface slosh at the period of theory; the turbulence the bubbles make in the liquid after Ma et al. and an own k and ε or ω for every dispersed phase; a temperature and a density for every phase, ideal gas or IF97, so that gas expands as it rises and superheated water flashes; cavitation, with vapour bubbles that grow and collapse at the Rayleigh–Plesset speed on a transported bubble number, a slot orifice that chokes, a vapour sheet in the Delft venturi compared with X-ray void fractions, and liquid nitrogen and hydrogen cavitating on Hord's ogive, cooled by their own vapour; the Potsdam propeller with vapour on its blades, one blade passage in its turning frame, thrust without vapour as measured; the places where collapsing vapour attacks a wall; gas nuclei followed as bubble parcels, which decide where water cavitates) and subcooled wall boiling (Kurul & Podowski, liquid and vapour temperatures), wet solid particles (sugar crystals and sugar-solution droplets drying in flash and spray dryers, stickiness and wall deposits), porous regions (with moist beds dried by humid air: sugar silos and batch dryers; honeycomb heat stores with the developing flow per brick, a housing, storage outputs and the frozen-flow march), immersed bodies (penalised or cut out of the mesh, primitive shapes and STL surfaces, wall functions on cut walls, conjugate heat transfer through cut cells, inlets and turning walls on cut bodies, near-body refinement with hanging-node faces, boundary-fitted layers grown between the body and a cut away from it: first cells a few micrometres high around an airfoil that is in no mesh, their height found from the y⁺ you ask for, and layers in the gaps of a finned heat sink whose metal is computed too), hexahedral meshes refined where a finished run asks for it (by pressure gradient, turbulent kinetic energy or any other field, several together), deforming meshes (by an expression, or by a motion bundle of the mesher for engine in-cylinder flow, with a conservative hand-over of the solution between its epoch meshes where cell layers change, and a replay tool that checks a bundle without flow), linear structures, bodies with one degree of freedom on spring laws (linear, conical, tables, dampers, friction, series and parallel) with seat, stop and latch, alone or moved by the flow: a relief plate that the gas of a box lifts off its seat, with the mesh morphed around it and a seal that closes while it sits, and a lean hydrogen deflagration in a container that a relief plate with its spring's mass vents to the open air (flame-speed closure on the all-speed solver), also on a block grid of one topology that a variational smoother keeps valid during the run while its walls slide.
- **Particles without a mesh.** Liquids that splash and break up as smoothed particles (SPH), 2D and 3D, with turning walls and their torque (with a wall function for fast walls, which gives the torque of a turning disc within 3 % of the exact laminar solutions and within 4 to 8 % of the measurements in a housing; the torque of a gear in an oil bath is not met yet: 39 % too low at 1000 rpm, 24 % too high at 3000 rpm; at a second measured rig, with a wheel and a pair of gears, it is too high by up to 0.41 N m, so do not take the losses of gears from the particles), tables of what each wall feels (push, suction, friction and surface tension, by part and face), of the empty spaces in the liquid and of its angular momentum budget, finer where it matters, with several fluids (water under air or oil that rests, or sloshes within 1.4 % of the period of theory) and surface tension with contact angles (a drop swings within 1 % of Rayleigh's period, in air within 1.5 %; 2D and 3D, with a gas around it 2D), poured from round or slot nozzles at any place and tilt, alone or in rows, rings and grids, at rest or moving on a path, with the poured mass the integral of the flow to one layer of particles, thick liquids whose viscosity follows the shear rate, with a yield stress as pastes and concrete have, at a time step that the viscosity does not limit (on the CPU), which stick to the walls or slide along them against a friction (the torque between two cylinders within 1 % of the exact one; [example](docs/gallery/particles.md#sph-wall-slip)), and with a temperature that makes them thicker as they cool on a plate; one pour file (material, nozzles, surface or mould) runs with the particles and the volume of fluid (whose nozzles also stand or move inside the mesh, in any direction) and compares both in one report (a honey pool within 4 % of the theory of thin layers, a cement paste at rest within 4 % of its exact shape, honey over hills); on CPU threads or a GPU (25 million particle steps per second on a Tesla T4). Also as part of a volume-of-fluid case: particles where the liquid splashes, finite volumes for the air and the calm liquid.
- **Balances.** Every run books mass, kinetic and thermal energy per boundary, region and module, and reports the energy in first-law form (in, out, sources, work, storage) for the domain and each fluid and solid; in a reacting flow the heat release of the reactions is a source row of its own, and the energy equation of a gas mixture conserves its sensible enthalpy h_s(T, Y), so a flame closes its first-law balance. A closed gas compressed by a piston shows the work of the piston and its internal energy in the first law. One periodic unit of a row, such as finned tubes in cross flow, runs driven by its mass flow and books the heat of every cooled or heated wall in each time step. Volume sources (`[[sources]]`: mass with its enthalpy, species and momentum, heat and forces put into a part of the domain) are rows of their own in every account.
- **Elastic structures in a flow.** Beams, shells and solids that the flow bends and that move the mesh, coupled inside every time step, with a stop and a seat: a steel reed valve in water that opens and closes, and the flag of Turek and Hron against its published drag and deflection ([gallery 529](docs/gallery/moving-solids.md#structure-coupling)).
- **Engine cylinders on a moving mesh.** Piston and valves move the mesh, which changes its layers of cells during a stroke and is cut along the seat while a valve is closed. A cylinder closed from 200° to 540° keeps its mass to round-off and follows the isentrope of its volume within 0.03 % up to 15 bar ([gallery 593](docs/gallery/moving-solids.md#engine-valve-closure)). Runs, time steps and field files are said in degrees of crank angle, and a report gives work, mean pressure, trapped mass, swirl and tumble per cycle ([gallery 606](docs/gallery/moving-solids.md#engine-crank-angle)). In the all-speed form a cylinder at 5 bar blows down through its opening valve in a supersonic jet ([gallery 610](docs/gallery/moving-solids.md#engine-blowdown)). Two published engine flows are held against their measurements, a tumbling vortex and the jet around a valve ([gallery 611](docs/gallery/moving-solids.md#engine-measurements)).
- **Run times that explain themselves.** Every flow run writes the seconds of its phases for each iteration, names each slow iteration with its reason, and says which setting makes it faster; `foehn post timing` shows this while the run goes on ([example](docs/gallery/runs.md#run-timing)). Multigrid solves use all CPU cores on stretched meshes too.
- **Detonations and blast waves.** An explicit shock-capturing path of its own beside the all-speed solver: a hydrogen detonation that crosses a container before its relief plate has opened, a flame between stacks of cargo that turns into one, and the container in 3D under a plate on four coil springs.
- **Hardware.** CPUs and GPUs in one process, with two GPU backends that share the same kernels (`--features cuda`, and `--features hip`, which is built and checked, with first runs on its hardware pending); with a GPU backend the energy bundles of coupled radiation are emitted and walk on the device of the flow, scattering fog included, with the bits of the CPU threads; MPI ranks with results bitwise equal to one rank.
- **Driving it.** TOML case files, the `foehn` command, a Python package with a stepping API (the solver held in memory: advance n steps, fields in and out as arrays, snapshots) and a training-data export of whole studies (fields, face graph, manifest), field inversion of model corrections from measurements (ensemble Kalman, no adjoint needed), a search of the solver settings that gives the fastest settings with the same answer against a tight reference run, a tool that proposes the next designs of an optimisation (sampling, genetic or Bayesian, for one target or a trade-off, with any mesher behind it), the derivatives of a pressure drop, a force or any other smooth monitor of a steady laminar case by its inputs, and maps of what an obstacle or a wall flow at each point would change (discrete adjoint, `foehn adjoint`), and an MCP server for AI assistants.
- **Melting and freezing.** Ice, wax and alloys, on the exact freezing front, for a pure substance as a sharp front inside the cell, with the buoyant flow of the melt, of water that is densest at 4 °C too, and a free surface that rises over the lighter ice.
- **Plastics.** Melts with their viscosity by shear and temperature fill a cavity under air, with weld lines, trapped air and short shots; packing, crystals, the mould with its coolant over whole cycles, fibres, resins that cure, and the shrinkage, warpage and residual stress of the part, against a measured moulding. Gas assist, two melts, compression, foam and resin infusion. Pastes with a yield stress (Herschel-Bulkley, Casson) lie on their exact profiles in a slit, and a dab of thermal paste pressed to 0.2 mm takes the force of theory within 2.2 %; at the walls pastes stick, or slip against a friction that is linear or a power law, also under air: the force of a press with slip is within 6 % of theory ([laws](docs/gallery/plastics.md#paste-laws), [slip](docs/gallery/plastics.md#paste-slip)). On CPUs; the GPU kernels are written and checked, with a first run on the hardware pending.
- **Castings and metals.** Freezing paths of alloys, the gap to the mould, shrinkage criteria and hot spots, segregation, dendrite spacing, grain size and a hot tear index, melt pools below a laser on a flat surface, continuous casting, and the stress and change of shape that a casting keeps. The gallery says where a measured limit is missed.

**[The full list, with the evidence for each feature →](docs/features.md)** ·
[verification status](docs/verification/status.md)

## Goal

Foehncraft aims to be a general purpose computational fluid dynamics solver of
industry strength: the class of tool that engineers rely on every day for
fluid flow, heat and mass transfer, species transport and reacting flows, on real
geometries and at real problem sizes. It is free and open source under the MIT
licence.

The guiding targets are:

- **General purpose.** Arbitrary polyhedral meshes in 3D, with a physics
  roadmap that reaches from incompressible flow to conjugate heat transfer,
  reacting flow, multiphase flow, moving meshes and scale-resolving
  turbulence.
- **Performance first.** Modern parallel GPUs are the primary platform, with
  a design target of more than 100 million cells on several GPUs and on
  clusters. The same solver runs on any CPU.
- **Accuracy that can be checked.** Double precision, numerics taken from the
  published literature, and every development stage verified against analytic
  solutions and published reference data.
- **Solver first.** A case file and a command line; meshes from established
  open tools, results to established open post-processors.

## Milestones

Version 1.0 (milestone 1): incompressible flow, steady and transient, on
unstructured 3D meshes with the RANS models above, heat transfer with the
energy equation, buoyancy and conjugate heat transfer (stage 7), the
internal-flow cases of stage 8, on GPUs and CPUs in one process.

Version 1.1: runs on several MPI ranks with the output of one rank, and the
first version of each multiphysics module (sprays, species and laminar
reacting flows, water and steam, radiation, the volume of fluid, porous
regions, deforming meshes, structures, immersed walls). Version 1.2 adds
drop collisions and the turbulence the drops take from the gas to the
sprays; version 1.3 adds turbulent flames, boiler circuits at the walls,
cut bodies with wall functions, heat transfer and refinement, injector
devices and ready-to-run programs for every release. Everything after that follows the roadmap in the [requirements](docs/requirements.md):
the steam furnace (its turbulent flames started on `main`), boiling, fluid–structure
coupling, radiation with band models, and scale-resolving turbulence.
Radiation across the gas gaps of conjugate cases is on `main`; radiation in
cases without solid regions, also with reacting flows, is on the integration
branch.

## Install

### Quick install with Kraxn

> **Download Kraxn, latest release:** [macOS](https://github.com/chiefenne/Foehncraft/releases/latest/download/kraxn-macos-universal.dmg) · [Windows](https://github.com/chiefenne/Foehncraft/releases/latest/download/kraxn-windows-x86_64.exe) · [Linux x86-64](https://github.com/chiefenne/Foehncraft/releases/latest/download/kraxn-linux-x86_64.tar.gz) · [Linux ARM](https://github.com/chiefenne/Foehncraft/releases/latest/download/kraxn-linux-aarch64.tar.gz)  
> macOS 11 or newer (ARM and x86-64), Windows 10 or 11, Linux with glibc 2.28 or newer. All files and checksums: [releases](https://github.com/chiefenne/Foehncraft/releases/latest).

**Kraxn** is the installer of FoehnCraft, MurmelCraft and KoflCraft: one file for your
system that needs nothing else on the computer (no Rust, no Python, no
package manager). It downloads the programs from the releases, checks them
against `SHA256SUMS.txt` and installs them for you or for every user, with
versions side by side and the PATH set. If you want, it also sets up
FoehnCraft's Python with Gmsh, NumPy, Matplotlib and h5py, the examples, the MCP servers of your AI assistants, and the
build environment for building from source (Rust, a C compiler, CMake, on
the Mac the Command Line Tools).

1. Download Kraxn with the links above (they work from release 1.5.0 on), or from the
   [latest release](https://github.com/chiefenne/Foehncraft/releases/latest),
   with one file per system:

   | System | File |
   |---|---|
   | macOS 11 or newer, ARM and x86-64 | `kraxn-<v>-macos-universal.dmg` |
   | Windows 10 or 11, x86-64 | `kraxn-<v>-windows-x86_64.exe` |
   | Linux x86-64 or 64-bit ARM (glibc 2.28 or newer) | `kraxn-<v>-linux-x86_64.tar.gz` or `kraxn-<v>-linux-aarch64.tar.gz` |

2. Start it:
   - **macOS:** open the `.dmg` and drag Kraxn into Applications, then
     open it. From v1.7.0 on, Kraxn is signed with an
     Apple Developer ID and notarized by Apple, so it opens with a
     normal double click. Kraxn from v1.6.0 and older is not signed, so
     macOS refuses it the first time ("cannot be opened" or "cannot
     verify the developer"). Allow it in System Settings, the way Apple
     describes it ([Open a Mac app from an unknown developer](https://support.apple.com/guide/mac-help/mh40616/mac)):
     open **System Settings ▸ Privacy & Security**, scroll down to
     **Security**, click **Open Anyway** beside Kraxn (the button stays
     for about an hour after the refused start) and enter your login
     password. On macOS 14 and older a right-click on Kraxn ▸ **Open** ▸
     **Open** also works. The second option is the Terminal:
     `xattr -dr com.apple.quarantine /Applications/Kraxn.app`.
   - **Windows:** double-click the `.exe`. When SmartScreen says
     "Windows protected your PC", click **More info** ▸ **Run anyway**.
   - **Linux:** in a terminal,
     `tar xzf kraxn-*linux*.tar.gz && ./kraxn-*/kraxn`. On a desktop
     the window opens; over SSH or on a server Kraxn asks the same
     questions in the terminal.

3. Choose the programs, for you or for every user, and the extras, then
   **Install**. To build from source yourself, tick **Set up the build
   environment** too (or only that). Kraxn asks for administrator rights only for the steps
   that need them, checks every download and starts each program once at
   the end (`foehn info`). The programs it installs start without the
   macOS question above, because Kraxn downloads them itself.

Kraxn also updates, switches the default version and uninstalls (**Manage
what is installed**), installs from a folder of downloaded files without
internet, and repeats an install from a plan file (`kraxn apply
plan.toml`, for scripts and clusters). Everything is in
[Kraxn's guide](https://github.com/chiefenne/MurmelCraft/blob/main/docs/kraxn.md).

### Download a release

To install by hand instead: the ready-to-run programs are attached to
each [release](https://github.com/chiefenne/Foehncraft/releases/latest), with
`SHA256SUMS.txt` to check them:

| System | File | Then |
|---|---|---|
| macOS 11 or newer, ARM and x86-64 | `foehncraft-<version>-macos-universal.tar.gz` | unpack, run `./foehn info` |
| Linux x86-64 (glibc 2.28 or newer: RHEL/Rocky/Alma 8 and 9, Debian 11-13, Ubuntu 20.04 and newer; v1.2.0 needs 2.39) | `foehncraft-<version>-linux-x86_64.tar.gz` | unpack, run `./foehn info` |
| Linux aarch64, 64-bit ARM (glibc 2.28 or newer; from v1.4.0 on) | `foehncraft-<version>-linux-aarch64.tar.gz` | unpack, run `./foehn info` |
| Windows 10 or 11, x86-64 | `foehncraft-<version>-windows-x86_64.zip` | unpack, run `foehn.exe info` |

Each one holds `foehn`, built with HDF5, METIS and BLAKE3 (no MPI and no GPU
backend: for those, build from source as below). To call it by name, put the
unpacked folder on your `PATH` or copy the programs into a folder that is
on it, such as `~/.local/bin` or `~/.cargo/bin`.

For one install under `/opt` that all users of a Linux machine share, with
several versions side by side (`foehncraft-use 1.2.0`, `module load
foehncraft/1.2.0`), see [Shared install on Linux](docs/install.md#shared-install-on-linux)
and `tools/install-shared.sh`.

From v1.7.0 on, the Mac programs are signed with an
Apple Developer ID and notarized by Apple, so they start without a
question. v1.6.0 and older are not signed, and macOS stops them the first
time ("cannot be opened" or "cannot verify the developer").
Allow them once in System Settings, the way Apple describes it
([Open a Mac app from an unknown developer](https://support.apple.com/guide/mac-help/mh40616/mac)): start a
program (macOS refuses), open **System Settings ▸ Privacy & Security**,
scroll down to **Security**, click **Open Anyway** (the button stays for
about an hour after the refused start) and enter your login password.
The second option is the Terminal: clear the download mark once, in the
unpacked folder,

```sh
xattr -dr com.apple.quarantine .
```

Windows SmartScreen may warn the same way: **More info** ▸
**Run anyway**. To check a download: `shasum -a 256 -c SHA256SUMS.txt
--ignore-missing` (macOS), `sha256sum -c SHA256SUMS.txt --ignore-missing`
(Linux), `certutil -hashfile <file> SHA256` (Windows).

### Build from source

You need Rust 1.89 or newer ([rustup](https://rustup.rs)), a C and C++
compiler, CMake (HDF5 and METIS are built from source on the first build;
no system HDF5 or METIS is needed) and Git:

| System | Commands |
|---|---|
| macOS | `xcode-select --install`, then `brew install cmake` and rustup |
| Ubuntu, Debian | `sudo apt install build-essential cmake git curl`, then rustup |
| Fedora | `sudo dnf install gcc gcc-c++ make cmake git curl`, then rustup |
| Windows | Visual Studio C++ Build Tools, rustup, CMake and Git with `winget install --id ...` (the four commands are in the guide) |

The rustup command on macOS and Linux is
`curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh`.
Gmsh is not needed to build or run Foehncraft; the Python mesh scripts in
`examples/` use the pip package `gmsh`. The step-by-step guide for each
system, with Python, Gmsh, MPI and the GPU backend, is
[docs/install.md](docs/install.md).

Then, in a terminal (on Windows in PowerShell):

```
git clone https://github.com/chiefenne/Foehncraft.git
cd Foehncraft
cargo build --release -p foehncraft-cli
target/release/foehn info
```

The first build takes several minutes (HDF5 and METIS), later builds are
fast. The program is `target/release/foehn` (`foehn.exe` on Windows). To
call `foehn` from any folder, install it into `~/.cargo/bin`, which rustup
puts on your `PATH`:

```
cargo install --locked --path crates/foehncraft-cli
foehn info
```

To update, pull and build again:

```
git pull --ff-only
cargo build --release -p foehncraft-cli    # and cargo install ... again if you installed it
```

CI builds and tests on Linux, macOS and Windows. Python and Gmsh for the
example scripts, MPI, the GPU backend (`--features cuda`), a build without
the C libraries and the checks after an install are in
[docs/install.md](docs/install.md).

## Build and run

With the prerequisites of [Install](#install) in place:

```
cargo test --workspace
cargo build --release -p foehncraft-cli
target/release/foehn info
target/release/foehn bench g1 examples/cases/bench/g1_ci_small.toml
target/release/foehn mesh examples/cases/mesh/poly_partition.toml
target/release/foehn scalar examples/cases/scalar/mms_poly_box.toml
target/release/foehn poisson examples/cases/poisson/poisson_poly_box.toml
target/release/foehn flow examples/cases/flow/cavity_re100.toml
target/release/foehn flow examples/cases/flow/taylor_green_bdf2.toml
target/release/foehn flow examples/cases/flow/backstep_zeta_f0.toml
target/release/foehn flow examples/cases/flow/impinging_jet.toml
target/release/foehn flow examples/cases/flow/taylor_couette_mrf.toml
target/release/foehn motion replay examples/bundles/piston_box --check-host
target/release/foehn flow examples/cases/flow/engine_piston_bundle.toml
target/release/foehn flow examples/cases/flow/engine_piston_layer_events.toml
```

## Connect an AI assistant (Claude, ChatGPT, others)

The chats above come from an AI assistant on your own
computer that starts Foehncraft's MCP server (`foehn mcp`) and calls its
tools: the same tools as `foehn commands`, to check a case, see what a run
will cost, start it and read the result. Any assistant that can start a
local MCP server (a "stdio" server) can do it; the server is the same for
all of them. The recorded chats were made with Claude; the entries below
start the same command and have not all been tested yet. ChatGPT and
Claude in a web browser or on a phone cannot start a program on your
computer, so they cannot connect. The full guide, with the action table,
replay and safety advice, is [docs/agents.md](docs/agents.md).

**1. A folder of its own.** The server reads only below its read roots,
writes only below its write roots and refuses to start without one of
each. Relative paths in the calls start in the folder the server starts
in. `foehn` is `target/release/foehn` after a build from source, or
`foehn` (`foehn.exe`) in the unpacked release; the assistant needs its
full path. In a terminal **in the Foehncraft folder**:

```sh
FOEHN="$PWD/target/release/foehn"            # or the path of the unpacked release
mkdir -p ~/cfd/heatsink/runs
cp examples/cases/flow/cht_heat_sink_turbulent.toml examples/cases/tools/mcp/foehn-mcp.toml ~/cfd/heatsink/
cd ~/cfd/heatsink
"$FOEHN" mcp --read-root ~/cfd/heatsink --write-root ~/cfd/heatsink/runs   # one line on stderr, then waits; Ctrl + D ends it
```

`foehn-mcp.toml` is the action table: whether a run starts, asks you first
or is refused. Assistants that support MCP elicitation ask you in the chat
before a run; with the others, a run is refused (`MCP005`) until you set
`start-run = "allow"` in the table ([the action table](docs/agents.md#4-the-action-table)).

**2. Register it with your assistant**, from `~/cfd/heatsink`, with full
paths:

| Assistant | How |
|---|---|
| Claude Code (`claude`) | `claude mcp add foehn -- "$FOEHN" mcp --read-root ~/cfd/heatsink --write-root ~/cfd/heatsink/runs --policy ~/cfd/heatsink/foehn-mcp.toml` |
| ChatGPT (OpenAI's Codex: the `codex` command, the ChatGPT desktop app and the Codex IDE extension share one list) | `codex mcp add foehn -- "$FOEHN" mcp --read-root ~/cfd/heatsink --write-root ~/cfd/heatsink/runs --policy ~/cfd/heatsink/foehn-mcp.toml`, or `[mcp_servers.foehn]` with `command`, `args` and `cwd` in `~/.codex/config.toml` |
| Gemini CLI (`gemini`) | `gemini mcp add foehn "$FOEHN" -- mcp --read-root ~/cfd/heatsink --write-root ~/cfd/heatsink/runs --policy ~/cfd/heatsink/foehn-mcp.toml` |
| Claude Desktop, Cursor, VS Code, LM Studio and others | the `"mcpServers"` JSON entry of [docs/agents.md](docs/agents.md#3-register-it-with-the-assistant) in the app's MCP settings (Claude Desktop: Settings ▸ Developer ▸ **Edit Config**, then restart the app); full paths, no `~` |

`claude mcp list` (or `codex mcp list`, `gemini mcp list`) shows the
server; the assistant then lists about two dozen tools whose names start
with `case.`, `flow.`, `result.` and so on. A host that refuses dots in
tool names needs `--names underscore`. A first session is
[step 5 of the guide](docs/agents.md#5-a-first-session); when the tools
do not show up, see [troubleshooting](docs/troubleshooting.md#the-mcp-server).

## Documentation

| Kind | What it is for | Where |
|---|---|---|
| **Quick start** | start here: from an STL to a mesh, a flow and a picture with KoflCraft and MurmelCraft: hot water mixes into cold water, by hand and with an AI assistant | [docs/quickstart.md](docs/quickstart.md) |
| Guides | install and update, connect an assistant to `foehn mcp` with safety advice, troubleshooting | [docs/install.md](docs/install.md), [docs/agents.md](docs/agents.md), [docs/troubleshooting.md](docs/troubleshooting.md) |
| How-to | steps for one task: build, run, check, partition, rerun G1, order of accuracy, pressure solver and hypre, GPU runs, flow cases and boundary conditions, transient runs, turbulence models and wall treatments, scalars and heat transfer, the coupled algorithm, rotating machinery, derived fields, restart and control files, scripts and agents, balances and divergence reports | [docs/recipes.md](docs/recipes.md) (index of topic pages) |
| Reference | every case file, its keys and defaults; the machine interfaces (JSON formats, exit codes, signals, diagnostic codes, balance and divergence files) | [docs/cases.md](docs/cases.md) (index of topic pages), [docs/keys.md](docs/keys.md), [docs/interfaces.md](docs/interfaces.md) |
| Features | everything on `main` now, with the evidence and the gallery entry of each feature | [docs/features.md](docs/features.md) |
| Examples | what each feature computes, with pictures and the commands | [docs/gallery.md](docs/gallery.md) (index of topic pages) |
| Engineering Gallery | industrial cases with complex geometry and the checks that trust them (demonstration entries, no reference data) | [docs/applications.md](docs/applications.md) |
| Sayings | the small words of the trade, for example *Residuen-gaffen* | [docs/sayings.md](docs/sayings.md) |
| Contributing | the documentation every feature ships with (gallery example, case files, recipe) and where it goes | [CONTRIBUTING.md](CONTRIBUTING.md) |
| Explanation | requirements, decisions, benchmark and verification results and their reading | [docs/requirements.md](docs/requirements.md), [G1](docs/benchmarks/g1.md), [stage 2](docs/verification/stage2.md), [stage 3](docs/verification/stage3.md), [stage 4](docs/verification/stage4.md), [stage 5](docs/verification/stage5.md), [stage 6](docs/verification/stage6.md), [verification manual](docs/verification/manual.md), [verification status](docs/verification/status.md) |

The [changelog](CHANGELOG.md) lists every release.

| Crate | Content |
|---|---|
| `foehncraft-core` | generic floating-point type, index types, reproducible sums, counter-based random numbers (`no_std`) |
| `foehncraft-kernels` | compute kernels, one source for CPU and GPU (`no_std`): benchmark, scalar operators, multigrid, flow, the cell walk of particles and radiation, water and steam states of IAPWS-IF97 |
| `foehncraft-parallel` | communicator (serial, MPI) with exact all-reduce, exact threaded reductions |
| `foehncraft-mesh` | polyhedral mesh, geometry, quality report, mesh-format layer with the Gmsh, SU2, CGNS, OpenFOAM, Fluent .msh, VTK and VTKHDF readers, test mesher (also the cylinder benchmark mesh and annuli for rotors), partitioning and halo, VTKHDF output, point location and ray casting, the hand-over of walks between ranks, wall distance, the imprint of sliding interfaces |
| `foehncraft-particles` | Lagrangian parcels of the sprays: injectors (also from measured droplets, or from the holes of a mounted injector device), drag, gravity and the Corrected Distortion drag, evaporation, KH-ACT, KH-RT and TAB breakup, drop collisions, dense beds (MP-PIC), the drops' damping of the gas turbulence (optional), tracking through the polyhedral mesh, walls, datums, droplet statistics, output and restart; bitwise the same on any thread count |
| `foehncraft-radiation` | thermal radiation by Monte Carlo energy bundles on the cell walk: emission from Owen-scrambled Sobol points, exact path lengths per cell, grey diffuse walls, symmetry planes and open boundaries, integer tallies with an exact energy account, bitwise the same on any number of threads and ranks; exact solutions of the verification cases; the weighted sum of grey gases with published coefficient sets (RA2); the line-by-line reference of gas spectra (RA3: HITRAN/HITEMP reader, Voigt profiles, exact slab, spectral Monte Carlo in slabs and boxes, k-distributions, FSCK slab, WSGG fit, SLW and ALBDF tables); FSCK and SLW look-up tables with their reader and interpolation, benchmark enclosures of the gas models (RA4) |
| `foehncraft-circuits` | one-dimensional water and steam tube circuits of a boiler (SF7b): tubes, headers and drums, two-phase pressure drop, flow boiling heat transfer, critical heat flux, natural circulation, the circuit case file |
| `foehncraft-sph` | smoothed particle hydrodynamics (L56): liquids as particles without a mesh, the particle start on signed distances, walls in motion with force and torque |
| `foehncraft-structure` | linear structural finite elements (L53): beams, coil springs with their force curve, shells, quadratic solids, dynamics, thermal loads (given or mapped from a flow result), the residual stress of parts that freeze (step 41), clamp springs, contact with rigid planes, the sparse LDLᵀ solver with its Sturm count, shift-invert Lanczos, the structural case file and the clamp fit; bodies with one degree of freedom on a spring law (RV1) |
| `foehncraft-fv` | finite-volume operators on a scalar (gradients, limiters, convection, diffusion, assembly), BiCGStab, and the pressure solver: CG with smoothed-aggregation multigrid in mixed precision, optional hypre reference; CPU backend (the GPU backend is in `foehncraft-cuda`) |
| `foehncraft-flow` | incompressible flow: SIMPLEC and SIMPLE (steady), PISO with BDF2 and Crank–Nicolson (transient), the coupled algorithm, the Rhie–Chow interpolation, boundary conditions and their check, turbulence models and wall treatments, passive scalars and thermal wall functions, the moving reference frame and sliding meshes, torque and machine performance, restart and control files, probes and force coefficients, the flow device written once over a CPU or GPU executor, the `foehn flow` case, exact solutions, reference and benchmark data |
| `foehncraft-bench` | gate G1: kernel benchmark, CPU backends |
| `foehncraft-cuda` | the first GPU backend (D60): the flow executor, the scalar and multigrid backend, the radiation transport, water and steam states, the G1 backends with their C reference kernels |
| `foehncraft-hip` | the second GPU backend (D60, L16): the same backends on a second GPU runtime, loaded at run time, and the G1 backends with the same C reference kernels compiled at run time |
| `foehncraft-tools` | the tool registry (D196): every engine function as a typed tool with a stable id, its JSON schemas, the catalogue and `call` by id, what a call would write and the action table of agent calls (D198); the front ends call it |
| `foehncraft-cli` | the `foehn` command, with the MCP server `foehn mcp` |
| `foehncraft-py` | the Python package `foehncraft` (in `python/`) |
| `gpu/ptx-kernels` | the kernels compiled for both GPU backends (nightly toolchain) |

## How it is built

Foehncraft follows the paradigm of the
[ArtCraft Crafting Apps](https://getartcraft.com/apps/craft-anything): open
source software in Rust, one engine with thin front ends on top, and
development carried out together with a coding agent in a loop of exploring,
building, checking and refining. The falcon joins the animals of that family.

What the agent builds is decided by a person. The development is driven by the
expert knowledge of the maintainer, from 40 years in computational fluid
dynamics: the requirements, the choice of methods, the test cases and the
judgement of every result come from that experience. The agent writes and
checks code; it does not decide what a CFD solver has to be.

Three rules follow from this:

1. **Requirements before code.** Each decision is recorded with its reason in
   [docs/requirements.md](docs/requirements.md) before anything is implemented.
2. **Every stage ends with results that can be tested.** No stage is done
   until its verification cases pass.
3. **Clean-room numerics.** Methods come from the published literature, with
   references; no code is taken from other solvers.

## Why a falcon

The peregrine falcon is the fastest animal there is, and its shape is the work
of the flow around it.

## Why the name

**Foehn** (German *Föhn*) is pronounced [føːn], with a long "ö" as in French *feu*, followed by "n". English speakers say /fɜːn/ ("fern") or /feɪn/. Foehncraft is therefore [ˈføːnkraft].

The foehn is the warm, dry wind that falls down the lee side of a mountain
range. Innsbruck, where the maintainer grew up and where the name comes from,
is one of the best-known foehn places in the world. With a southerly flow, air crosses the main Alpine ridge
at the Brenner Pass, the lowest gap at about 1370 m, runs down the Wipp valley
past Mount Patscherkofel and breaks into the Inn valley at Innsbruck, often in
strong gusts. Sinking without cloud, the air warms by about 1 °C per 100 m of
descent; when the foehn reaches the valley floor at about 580 m, the
temperature in town can rise by 5 to 10 °C within an hour, and the cold air
pooled in the valley is swept away.

Gap flow, a downslope windstorm, stratified flow over complex terrain and a
moving front between warm and cold air: the foehn is computational fluid
dynamics in the open air, and it has been studied at the University of
Innsbruck since the early twentieth century. The command is `foehn`.

## Contributing

The project is at release 2.5.0 and has one maintainer. Comments on the
requirements are welcome as GitHub issues. [CONTRIBUTING.md](CONTRIBUTING.md)
has the rules every pull request follows, among them that it keeps this
README and the documentation up to date with what it changes.

## Licence

Distributed under the MIT licence. See [LICENSE](LICENSE) for more information.

<!-- year:start -->2027<!-- year:end --> Andreas Ennemoser – andreas.ennemoser@aon.at
