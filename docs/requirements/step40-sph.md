# Step 40: smoothed particle hydrodynamics (L56, D500 to D518, D580, D596)

Status: maintainer go of 2026-12-22 ("add an SPH module with the current
best models but extendable"; "a full SPH and one coupled to finite
volumes"; "CPU and GPU speed are key goals"). **Stages S1 (CPU) and
S2 (GPU) implemented 2026-12-22, S3 (wall torque, restart) 2026-12-23,
S4 (particles of several sizes, wall function) and S5 (coupling with the
finite volumes) 2026-12-24**; the gear check of S4 is not met (findings
below), [gallery 471](../gallery/particles.md#sph-splashing) and
[gallery 499](../gallery/particles.md#sph-in-a-flow). The stages below
followed in this order; the finite-volume solver stays the core
of Foehncraft, the particles are for liquids that splash, break up and meet
moving parts (sloshing tanks, gear oil, wading), where a mesh is a burden.

## Method

Weakly compressible SPH with p = c₀² (ρ − ρ₀), c₀ ten times the largest
speed, the Wendland C2 kernel with h = 1.45 Δx in 2D and 1.3 Δx in 3D, one pair sum for the
acceleration and one for the density rate in each step.

| Part | Choice | Source |
|---|---|---|
| Stabilisation | `riemann` (default): a linear Riemann problem per pair with the dissipation limiter η = 3; `delta`: density diffusion δ = 0.1 and artificial viscosity α = 0.02 | Zhang, Hu & Adams 2017; Molteni & Colagrossi 2009, Antuono et al. 2010 |
| Density diffusion | without its hydrostatic part, so that water at rest stays at rest | Fourtakas et al. 2019 |
| Tension | pairs under tension change the sign of the own pressure inside the liquid | Sun et al. 2018 |
| Shifting | inside the liquid only; the velocity field is carried against the shift (the particle samples the field; without the jump to a wall with a wall function), the density is not | Lind et al. 2012; Sun et al. 2017 |
| Free surface | div r < 0.75 d; no tension there, and a drop on its own has no pressure but that of its surface tension | Lee et al. 2008 |
| Viscosity | `stress` (default with no-slip walls): the stress of both particles from corrected velocity gradients, plus the pair force of what the velocity differs from the gradients; `pairs` (default with slip walls): the force along the pair alone | Randles & Libersky 1996, Bonet & Lok 1999, Fatehi & Manzari 2011; Monaghan & Gingold 1983 |
| Walls | layers of wall particles with the normal and depth of the surface; one-sided Riemann problem along the normal; no-slip by the linear profile through the wall | Zhang, Hu & Adams 2017; Morris et al. 1997 |
| Boundary layers | `walls = "wall-function"`: the wall stress of the power law, solved for the mean velocity of the first particles; `turbulence = "sigma"`: the σ model for the eddies smaller than the particles | Werner & Wengle 1991; Nicoud et al. 2011 |
| Full containers | the mean pressure is held: the density error that the sums make for all particles together goes out again | own |
| Time | position Verlet, two pair sums per step, (c₀ + v) Δt / h = 0.6 | Zhang, Rezavand & Hu 2020 |
| Several sizes | `[[refine]]`: a particle a third too heavy splits in two, two that are too light merge; h follows the wanted spacing, a pair takes the kernel of its mean h | Yang & Kong 2019; Muta & Ramachandran 2022 |
| Several fluids | `[fluids.<name>]`: every particle carries its fluid, all with the speed of sound of the run; a pair of two fluids meets with the pressure and the velocity that their densities weigh, and with the harmonic mean of their viscosities; a gas bears no tension | Rezavand, Zhang & Hu 2020 |
| Surface tension | `fluid.surface_tension`: the pressure γ κ on the free surface, as the force −κ c on every particle near it, with c = 2 γ times what the kernel of the particle lacks and the curvature κ from a least-squares fit of the directions of c in the first row of particles; a wall turns the surface in the row on it to its contact angle, the advancing or the receding one by the motion of the edge, and the surface pulls at the wall with γ along itself | Brackbill, Kothe & Zemach 1992; Morris 2000; Breinlinger et al. 2013; Lafaurie et al. 1994 |
| Start | `lattice`, or `packed`: relaxed on the signed distance of the shapes, liquid and walls together | Zhu et al. 2021; Yu, Zhu & Hu 2022; Neher et al. 2025 |

## Decisions

- **D500** Own crate `foehncraft-sph` on the pair kernels of
  `foehncraft-kernels` (one source for CPU and GPU), a case format of its
  own (`sph-0.1`), run by `sph.run` and `sph.fill`.
- **D501** Weakly compressible with an explicit step, not a pressure solve:
  local pair sums suit CPUs and GPUs best. `riemann` is the default because
  it has no tuned coefficient per case; `delta` is the second model behind
  the same interface.
- **D502** The pair sums run in 32 bits by default (`precision = "f64"`
  is the other choice), on offsets from the centre of the search cell; the
  positions, velocities and densities stay in 64 bits. The still water, the
  cylinders and the dam break agree in both. Rule R10 (no `f32` in kernels)
  has an exception for `sph.rs` and `sph_step.rs`.
- **D503** Particle start: the packing on the signed distance is the state
  of the art of the SPH field, and the blue-noise sampling of computer
  graphics (Jiang et al. 2015) relaxes the same kernel sum. No outside code
  is used. The lattice stays the default (see Findings).
- **D504** Particle files: VTKHDF points `sph/particles_<step>.vtkhdf`
  (format `foehncraft.particles` 1) listed in `series.json` under
  `particles`; MurmelCraft reads them.
- **D505** The same bits for any number of threads and any output schedule.
- **D506** On a GPU all particles stay on the device. The cells sort their
  particles themselves: between two lists a particle moves by less than a
  cell, so each cell finds its new ones in the 27 old cells around it, in
  the order of a stable sort, without atomics (R10). The lists of
  neighbouring particles lie interleaved in memory. Every step reads back
  the largest speed, acceleration and way of blocks of 256 particles.
- **D507** The viscous force comes from the stress where friction at walls
  counts (`walls = "no-slip"`), and from the pairs alone with slip walls:
  the stress takes a third pass over the pairs (1.7 times the time in 3D).
  `viscous` chooses one of them in any case. With the gradients at hand
  the Riemann problem of a pair sees only the velocity jump that they leave,
  so it no longer brakes a smooth shear flow.
- **D508** The restart file `restart.sph` holds the 64-bit state in the
  order of the solver, with the positions at the last neighbour lists: a
  continued run builds those lists again and has the bits of a run that
  never stopped. It is a line of text, a line of JSON and plain
  little-endian arrays, so that it needs no HDF5; the input `restart` of
  `sph.run` reads it.

- **D509** Several particle sizes: `[[refine]]` names a wall (the fine zone
  moves with it) or a shape with a `spacing` and a `distance`; from there
  the spacing grows by `growth` (0.1 m per m) up to `sph.spacing`, at most
  eight times the finest. Particles split 1 to 2 and merge 2 to 1, looked at
  with every third neighbour list, so that mass and momentum stay exact.
  Walls keep the sizes of the start. One time step for all, of the finest
  h. On a GPU the host splits and merges; the lists and steps stay there.
- **D510** Wall function: with `walls = "wall-function"` the liquid moves
  with the wall, through a boundary layer thinner than a particle. The
  viscosity of a pair of a liquid and a wall particle is raised by the ratio
  of the stress of the power law (Werner & Wengle 1991) to that of the linear
  profile, never below 1, so slow flows keep the exact no-slip stress. The
  liquid beside the wall mixes with the eddy viscosity of the same law.
  `turbulence = "sigma"` is the σ model, which is zero in plain shear and in
  solid rotation. A wall comes up to its speed over `ramp`, the loads of
  `sph.csv` are means between its rows, `[fluid] tension` is the largest
  tension that the liquid bears before it cavitates, and `[fluid] pressure` is the
  start pressure of a container that is full.
- **D606** A wall that passes fast does not damp (stage S6, maintainer's go
  of 2026-12-27): the damping of what comes nearer fades once the liquid
  passes a wall particle at more than about a hundredth of the speed of
  sound. The pressure acts as before, and a wall still does not pull at a
  free surface. No key: it is part of the wall treatment
  ([findings of S6](#findings-of-s6)).
- **D607** A wall that slides fast holds the liquid (stage S6, maintainer's
  go of 2026-12-29): liquid beside a flat wall that passes fast and along
  itself, as the end of a gear, is no free surface while it has half of its
  neighbours. It then bears tension up to `[fluid] tension`. Not beside a
  wall that moves along its normal, as the flank of a tooth: air gets in
  behind it. No key ([findings of S6](#findings-of-s6)).
- **D608** Foam closes (stage S6, maintainer's go of 2026-12-30): where
  liquid lies all around a particle but leaves more than a twentieth of the
  space empty, its density falls, and with it the pressure, until the gaps
  are closed, within 500 passages of sound over the reach of the kernel. A
  free surface is told apart by the gradient of the packing and is left
  alone. No key ([findings of S6](#findings-of-s6)).
- **D611** Air gets in where a held layer is thin (stage S6, limits D607):
  liquid that only D607 keeps from being a free surface bears no more tension
  than the friction of the wall that drags it along. Beyond that its density
  rises, and the tension goes, within the time of sound over the reach of the
  kernel. No key ([findings of S6](#findings-of-s6)).
- **D514** Wall function on turning walls (stage S7, maintainer's go of
  2026-12-25). On a wall that turns, and under a liquid that turns, the
  boundary layer stays thinner than the turning lets it grow: about 1 % of
  the radius on a disc at Re = 10⁶. A particle beyond it takes the stress of
  that layer instead of the stress of a layer as thick as its distance:
  laminar from the similarity solutions between von Kármán's disc (1921)
  and Bödewadt's turning liquid (1940), turbulent from von Kármán's momentum
  integrals with the 1/7 power profiles and a core that turns; the larger of
  the two counts. The rate at which the liquid turns is half the curl of its
  velocity from its liquid neighbours. Without turning the law of D510
  stays as it is. Three more rules belong to it: the slope of the
  velocity that the strain rate sees at the wall fades beyond the layer; the
  pressure at a wall goes on along the wall with the acceleration of the
  liquid, not of the wall; and the particle on the wall carries the mean
  velocity of its slice, so the speed at the edge of a thin layer is larger
  by the displacement thickness over the size of the particle. Check: a
  laminar disc against the exact solution within 5 %, a disc in a housing
  against the measurements of Daily & Nece (1960) within 10 % at two speeds
  (`tools/check/sph_disc.py`). The constants come from
  `tools/verification/sph_turning_layers.py`.
- **D511** Coupling with the finite volumes: `[sph]` in a volume-of-fluid
  case makes the liquid in a box, the zone, particles. The finite volumes
  carry the gas everywhere and the liquid outside of the zone. The particles
  give the cells their volume fraction, and a force K α ρ/Δt (u_p − u) gives
  the flow their velocity (Di Mascio et al. 2021); the flow gives back the
  pressure of the gas at the free surface. At an open side of the zone a
  layer of particles goes with the flow (Federico et al. 2012; Tafuni et al.
  2018) and carries the mean of the pressures of the two sides. The volume
  of the liquid is held exactly. Particles on the CPU, `bdf1`, one mesh, no
  restart, no ranks (`SPH007`).
- **D512** The gear in the measured rig, stages S6 to S10 (maintainer's
  choices of 2026-12-24). The case is the rig of Changenet & Velex 2008
  itself, so the fit of the measured torques holds for it without a
  conversion. The check passes when the torque at 1000 and at 3000 rpm lies
  within 15 % of the fit and the runs with 1 mm and with 0.5 mm at the teeth
  differ by less than 10 %; the band is not widened afterwards. First come
  finer particles at the teeth and runs of about a second (S6), then the
  friction at the walls (S7), then several fluids with air as particles (S8:
  every particle carries its fluid, with one speed of sound for all of them,
  after Rezavand, Zhang & Hu 2020), surface tension and wetting (S9), and a
  time step of its own for every size (S10). The long runs go to a GPU, with
  one check command that goes on from the restart file of a run. The second
  measured rig is that of D515; the rig of Mauz (1988) stays out, since the
  open sources give its gear and its torques but not its housing.
- **D515** A second measured gear rig (maintainer's choices of 2026-12-25):
  the no-load loss rig of the FZG in Munich with its type C gears, as H. Liu
  describes and measures it (Numerische Berechnung der Ölströmung und der
  Leerlaufverluste von Stirnrädern, TU München 2025,
  <https://mediatum.ub.tum.de/doc/1772121/document.pdf>). One wheel (24 teeth
  of module 4.5 mm, 14 mm wide) and the pair with its pinion of 16 teeth turn
  in a housing of 268 x 180 x 56 mm, in mineral oil FVA 3 that stands 3
  modules above the lowest tooth tip. A run takes its wall up to the speed at
  40 m/s² and goes on for 0.345 s, as the runs of the thesis do. It passes
  when the mean loss torque of these 0.345 s lies within 0.1 N m of the
  measured churning torque, which is the stated accuracy of the torque sensor
  of the rig, and when the torque rises from each speed to the next: the
  wheel at 10, 20, 30 and 40 m/s at the pitch circle, the pair at 10, 20 and
  30 m/s. The band is not widened afterwards; the 15 % of D512 stay for the
  first rig. The measured churning torque is the loss with oil less the loss
  of the same gears without oil, so runs without air compare with it; with
  air as particles (S8) the loss less that of the bare shaft is the
  reference. The thesis does not give the height of the housing and the oil
  temperature of these runs: 180 mm with the axes in the middle, read from
  its pictures, and 40 degrees (95 mm²/s) are taken. In the pair both gears
  are scaled to 98 % about their axes, as in the finite volume runs of the
  thesis (after Concli & Gorla 2012): real flanks touch, and neither a cell
  nor a particle fits between them. Check command
  `python3 tools/check/sph_gear_fzg.py`.
- **D516** Several fluids as particles (stage S8; maintainer's choices
  "air as particles" of 2026-12-24 and of 2026-12-25). `[fluids.<name>]`
  names a further fluid with its density and viscosity, a `[[fill]]` names
  the fluid it holds, and where two fills overlap the later one holds its
  fluid. Every particle carries its fluid, and all fluids have the speed of
  sound of the run. A pair of two fluids meets with the pressure
  (ρ_i p_j + ρ_j p_i)/(ρ_i + ρ_j), at rest the hydrostatic pressure halfway
  between them, and with the velocity that the densities weigh
  (Rezavand, Zhang & Hu 2020): the light fluid meets the heavy one as a wall
  that moves, the heavy one the light one as a free surface under its
  pressure. The viscosity of the pair is the harmonic mean of the two. A
  fluid lighter than a tenth of the heaviest is a gas: it bears no tension
  unless the case gives it one, and leaves a gap where it is stretched. A
  run with one fluid takes the pair sums of before. The fluids run on the
  CPU and on GPUs, with several sizes and in restart files; particles
  inside a finite-volume flow stay one fluid. Checks
  (`tools/check/sph_fluids.py`): two layers at rest within 2 % of the
  hydrostatic pressure, with the weight of both on the tank within 3 %;
  water that sloshes under air within 3 % of the period of the linear
  theory of two fluids and with 85 % of its height after a period; the gear
  in oil with air as particles within 15 % of the torque without air, over
  the second turn after the start. Under
  a gas a fifth as heavy as the water only the period is checked: the wave
  loses 28 % of its height in the first period, a limit of the method that
  stage S11 cures with a reference density (maintainer's choice of
  2026-12-25; D580). Two more limits are
  stated, not cured: a gas must not stand under a pressure of more than
  about a tenth of its ρ c₀², so it lies on top of the liquid; and air that
  a body squeezes against the liquid can reach the speed of sound of the
  run, which stops it ([findings of S8](#findings-of-s8)).
- **D517** Surface tension and wetting (stage S9; maintainer's choice "in
  this round, after air" of 2026-12-24, with the checks "an oscillating
  drop, a contact angle"). `fluid.surface_tension` (N/m) is the surface
  tension of the liquid against the gas beyond its free surface. It acts as
  the pressure γ κ on the free surface (continuum surface force, Brackbill,
  Kothe & Zemach 1992; with particles Morris 2000), in three gathers per
  step: every particle near the surface gets a film c, 2 γ times what its
  kernel lacks, a vector out of the liquid that adds up to γ across the
  surface; the particles of the first row get the curvature κ from a
  least-squares fit of the directions of the films around them; the force
  per volume is −κ c with the mean curvature of the first row around the
  particle. It is in balance with the pressure force at every particle, so
  a drop at rest stays at rest. A `[[wall]]` has a `contact_angle` (degrees,
  through the liquid; 90 without the key): in the row of particles on the
  wall the film takes the direction of a surface that meets the wall at
  that angle (Brackbill et al. 1992; Breinlinger et al. 2013).
  `contact_hysteresis` (degrees) makes it the advancing angle
  `contact_angle` + `contact_hysteresis` where the edge moves to the dry
  side and the receding one where it moves back, which holds an edge
  between the two in its place, as on a real surface. The surface pulls at
  the wall with γ along itself (the surface stress of Lafaurie et al.
  1994), so that the wall under a drop at rest bears the weight of the drop
  and not the pressure in it. `stretch` of a `[[fill]]` gives the liquid a
  rate of strain at the start, which sets a drop swinging. The speed of
  sound of the run is at least ten times √(γ/(ρ Δx)), and the time step
  stays below a quarter of √(ρ h³/(2π γ)), the time of the shortest
  capillary wave. The three gathers run on the CPU threads and as GPU
  kernels. Checks (`tools/check/sph_tension.py`), a drop of water of 1 mm
  radius in no gravity: at rest the pressure inside within 3 % of γ/R (2D,
  40 particles over the radius) and within 5 % of 2 γ/R (3D, 10 over the
  radius); its swing within 2 % (2D) and 8 % (3D) of the period of Rayleigh
  (1879); a drop on a wall within 5° of the contact angle for 60°, 90° and
  120° in 2D and 60° and 120° in 3D, with the pressure of that cap inside
  within 5 % (2D) and 6 % (3D), and with a load on the wall below a fifth
  of the pull of the surface at its edge (2D, 60° and 120°). The stated
  limits ([findings of S9](#findings-of-s9)): the period and the angle
  converge with the first order of the spacing; the forces of the surface
  on a free drop add up to zero only within about 1 %, so that it wanders
  in no gravity; a drop on a wall needs a liquid about ten times as viscous
  as water at this size of the particles; on walls of 75° to 90° single
  particles leave the edge after 0.1 to 0.25 s; a surface that is hollow
  as seen from the liquid (a meniscus in a tube) is not formed; the load on
  the wall under a drop is right within 0.3 of the pull of the surface; and
  the surface tension goes with one fluid: a case with `[fluids]`, or
  particles inside a finite-volume flow, are refused with it.
- **D518** The same results in less time (stage S10; maintainer's go of
  2026-12-24 for the stages S6 to S10, with the check "the same results in
  less time"). The stage was planned as a time step of its own for every
  size of particles. Measured on the gear first
  ([findings of S10](#findings-of-s10)), such a step can save at most a
  quarter of the work with 1 mm at the teeth and an eighth with 0.5 mm,
  because most particles there are of the finest size, and its results are
  the same only within the error of the time steps. Two other parts cost as
  much and are saved with every number kept, bit by bit. The search for
  the neighbour lists of particles of several sizes looked into every bin
  of the 27 search cells around a particle; it now leaves out a bin that
  lies farther off in one direction than the particle and the largest
  particle of the run reach, and a cell without particles, and tests the
  other bins as before. The loads on the walls came from a second pass that
  worked out the forces of the particles beside a wall again; in the steps
  that sample them they now come with the accelerations. Both run on the
  CPU threads and as GPU kernels. The summary of a run has the seconds of
  its passes (`passes`: moves, velocity slopes, surface tension, forces,
  densities, building the lists, splitting and merging), and `sph.run`
  prints their shares; on a device a pass is timed in one step of 16, after
  a wait for what was launched, and scaled up. Check
  (`tools/check/sph_speed.py --before REF`): the solver of the commit before
  the change and the present one run the first steps of the gear with 1 mm
  at the teeth on the same machine and device; the monitor file and the
  restart file must be the same byte by byte, and the steps must take less
  time (on the CPU threads the present code must be more than 1.15 times as
  fast). A time step per size is not part of this stage.
- **D580** A reference density for containers full of fluids, and a start
  without rows (stage S11; maintainer's choice "cure it in its own stage"
  of 2026-12-25, with the check: water that sloshes under a gas a fifth as
  heavy keeps 85 % of its height over a period). `[sph] reference_density`
  counts the pressure of the particles from the weight of a fluid of that
  density: p = p′ + ρ_ref g·(x − x_top), with x_top half a spacing above the
  highest particle. Every fluid feels gravity times 1 − ρ_ref/ρ₀; the start
  pressures, the pressure of the wall particles and the density diffusion
  take that reduced weight; the loads on the walls get the weight of the
  reference back, and the particle files hold the whole pressure p. With
  the density of the lightest fluid, that fluid stands under the start
  pressure of the container alone and not under its own weight, and two
  fluids that shear along their surface lose less of their motion. The key
  is for a container without a free surface: a free surface at the start,
  a surface tension and particles inside a finite-volume flow are refused,
  and so is a lightest fluid that bears tension without a start pressure
  (`fluid.pressure`). With the key at 0 a run has the bits of before.
  `[sph] start = "shaken"` moves every particle off the lattice by up to a
  fifth of its spacing, the same way in every run, and packs them then: a
  full box, which the packing leaves on its lattice, starts without rows.
  Both run on the CPU threads and as GPU kernels and go through restart
  files. Check (`tools/check/sph_reference.py`): fluids at rest over a
  reference density with the bands of D516 (whole pressure within 2 % of
  that at the bottom, weight on the tank within 3 %), and the wave under
  the gas of 200 kg/m³ with the period within 3 % of the linear theory and
  at least 85 % of its height after a period. The case
  `sloshing_heavy_gas.toml` keeps 87.6 % with both keys; with the reference
  density alone it keeps 84.2 %, so the band is met with both and is not
  widened ([findings of S11](#findings-of-s11)).

- **D596** Surface tension between a liquid and a gas as particles (stage
  S12; maintainer's choice "cure them in a stage after S11" of 2026-12-26,
  with the checks: a drop in air, water on a wall, a meniscus in a tube).
  With `[fluids]`, `surface_tension` is no longer refused. The surface
  between two fluids is a stress of the particles, Π = |c| (I − n n)
  (Lafaurie et al. 1994; with particles Hu & Adams 2006), c being the
  gradient of the colour of the own fluid times the difference of the two
  tensions, and the force is a sum over pairs, −(1/ρ_i) Σ w (Π_i + Π_j) ·
  r_ij, which a pair gives and takes in equal parts. The weight w grows
  with the distance where the stress pulls, which keeps the particles of a
  surface from clumping; a damping of 0.2 √(γ ρ Δx) between particles of the
  surface takes out what the force leaves of the stray motion. At a wall the
  force of Young's law, γ cos θ along the wall, acts on the particles where
  the surface meets it, with the advancing or receding angle by the speed
  of the edge, taken over (1 + cos θ/π) for the part of the surface that
  the particles near a wall lack (chosen on the runs of the check, see the
  findings); the wall holds the liquid along its normal only. A closed
  container with a wetting wall needs a start pressure and a large enough
  speed of sound, as a liquid under tension drifts. The free surface of one
  liquid keeps the form of D517. Checks (`tools/check/sph_gas_surface.py`,
  2D): the drop at rest in air within 15 % of γ/R with 20 particles over
  the radius and 10 % with 40, in its place within 10 µm; its swing within
  5 % of the period of the exact cylinder of two fluids; drops on walls of
  60, 90 and 120 degrees within 10 degrees; the meniscus of water in a
  tube of 2 mm at 60, 90 and 120 degrees within 10 degrees and 25 % of the
  jump of pressure γ cos θ/(W/2); at most 1 % of the particles of the
  liquid leave it. The bands were fixed before the first judged run and are
  not widened ([findings of S12](#findings-of-s12)).

- **D612** What a wall feels (stage S13, maintainer's go of 2027-01-01). A
  run writes the load of every `[[wall]]` in shares: push, where the liquid
  presses on the wall, suction, where it pulls at it, friction, and the pull
  of the surface tension. The shares are given for the whole wall and for
  its parts, as force and as torque about the pivot of the wall, and they
  add up to the columns of `sph.csv`. Parts come without a key from the
  motion of the wall: faces that lead, whose normal points along their own
  velocity, faces that trail, and faces that slide along themselves.
  `[[wall.part]]` names further parts by a shape that moves with the wall.
  With each part goes its wetted share, the share of its area with liquid
  within one particle spacing. The gaps of a run are counted on a grid of
  cells of one spacing: the volume of the liquid, the space it takes up, the
  empty space that is connected to the air, the empty space that is not, and
  the small gaps between particles inside the liquid. The angular momentum
  budget of the liquid about an axis sets its rate of change against the
  torques of every wall and of gravity and shows what is left over. Each of
  the rules D606, D607, D608 and D611 gets a switch (`[sph.rules]`, on by
  default), so that a switch-off study needs no scratch build. Nothing of
  this changes the solution. Check `python3 tools/check/sph_loads.py`
  ([plan of S13 to S16](#plan-of-s13-to-s16)). **Implemented 2027-01-01
  (#671)**, with the count of the gaps on cells of the finest spacing and
  the particles spread over them
  ([findings of S13](#findings-of-s13),
  [gallery 671](../gallery/particles.md#sph-wall-loads)).
- **D613** General checks of a liquid under air pressure (stage S14;
  planned, the go is still to come). Six cases in two dimensions, each in
  minutes on the CPU: a column that hangs in a tube closed at the top, a
  siphon, a plate moved square to itself deep under a free surface, the same
  plate reaching through the surface, a cylinder that leaves oil, and one
  blade on a shaft that turns under a surface. Each is judged against an
  exact value or a measurement where there is one. Where a body moves, two
  twins are computed with it: the same body in the same tank closed by a lid
  and full of liquid under a start pressure above the largest suction, which
  the particles compute rightly without any air pressure, and the same case
  in the finite volumes with the air as a second fluid. A twin counts as a
  reference only where its own result changes by less than a third of the
  band from one size to the next finer one, and where the two twins agree
  within the band. The bands are fixed by the maintainer's card before the
  first judged run of a check and are not widened. Until stage S15 the lines
  that need the air pressure are stated as not met. Check
  `python3 tools/check/sph_air.py`.
- **D614** The air pressure of the particle liquid (stage S15; planned, the
  go is still to come. Maintainer's decision of 2027-01-01: both routes are
  built and compared). `[sph] air` says which gaps the air reaches: `"off"`
  as before, `"history"` or `"regions"`. With both, liquid that the air does
  not reach is no free surface. It keeps its pressure, also below zero down
  to `[fluid] tension`, which is the air pressure of the run and is limited
  to a share of ρ c₀², and the wall beside it takes that pressure with its
  sign. With `"history"` the air reaches a particle only if the test on the
  positions says free surface and the particle or a neighbour was free
  surface in the step before (Moghimi & Quinlan 2019; Zhang et al. 2023a).
  With `"regions"` the empty space is sorted into connected regions in every
  step: a region open to the air space has the air pressure, a region cut
  off from it keeps its air and follows a gas law, a region that opens in
  the liquid holds none, and the difference to the air pressure acts on the
  particles at its rim. No gas particle is created. The default, and whether
  the other route stays, follow from the comparison on the checks of S14, on
  the older checks and on both gear rigs, by the maintainer's card.
- **D615** The stand-in rules after the air pressure (stage S15; planned).
  D606, D607 with D611, and D608 are switched off one at a time with the air
  pressure on, on the checks of S14, on the older checks and on the gears. A
  rule stays only if a judged number needs it, by the maintainer's card for
  each rule.
- **D616** The gears after the air pressure (stage S16; planned). The
  switch-off study is repeated on the second rig at 30 m/s with the outputs
  of S13. Both measured rigs run with the air pressure, judged with the bands
  of D512 and D515 as they stand, in three dimensions, at every speed and
  with 1 mm at the teeth, and with 0.5 mm by the maintainer's card. Nothing
  is fitted to a gear number.

## Stages

| Stage | Content | Checks | Model for the work |
|---|---|---|---|
| S1 | CPU solver, start, tools, particle files | still water, dam break (Martin & Moyce 1952), rotating cylinders | Opus |
| S2 | the same kernels on NVIDIA and AMD GPUs, state on the device | CPU against GPU, particle steps per second | Opus |
| S3 | corrected gradients for wall torque and viscous stress, restart | rotating cylinders within 2 %, a wall jet | Opus |
| S4 | adaptive spacing and a wall model | a gear in an oil bath against measured torque | Opus |
| S5 | two-way coupling with the finite volumes | a drop through the interface, sloshing with air | Opus, highest effort |
| S6 | the gear in the measured rig, 1 mm and 0.5 mm at the teeth, runs of about a second on a GPU | torque within 15 % of the fit at 1000 and 3000 rpm, 1 mm against 0.5 mm within 10 % | Fable |
| S7 | friction at the walls | a disc in a housing within 10 % at two speeds, a laminar disc against the exact solution | Fable or Opus |
| S7b | a second measured gear rig (D515): one wheel and a pair of gears | loss torque within 0.1 N m of the measured churning torque, rising with the speed | Fable or Opus |
| S8 | several fluids, air as particles, CPU and GPU | two layers at rest, sloshing with air against the exact period and against S5, the gear with air | Fable or Opus, highest effort |
| S9 | surface tension and wetting at the free surface of a liquid | an oscillating drop, a contact angle | Fable |
| S10 | the same results in less time: the search for the neighbour lists, the loads on the walls, the seconds of the passes (planned as a time step of its own for every size, D518) | the same bytes and less time on the gear with 1 mm at the teeth, before against after | Fable |
| S11 | a reference density for the pressure in a full container, so that a heavy second fluid does not cost the waves their height, and a start without rows (D580) | water that sloshes under a gas a fifth as heavy keeps 85 % of its height over a period; fluids at rest over a reference density with the bands of S8; the checks of S8 as before | Fable |
| S12 | surface tension between a liquid and a gas as particles, in a form that keeps the momentum (D596) | a drop in air, water on walls, a meniscus in a tube | Sonnet or Opus |
| S13 | what a wall feels (D612): the load of every wall in push, suction and friction for each of its parts, the wetted share, the volumes of the liquid and of the gaps that are open to the air or not, the angular momentum budget of the liquid, a switch for each of the rules D606 to D611 | the shares add up to the load of before; still water, rotating cylinders and a closed gap against exact values; the same bytes with the outputs on and off. Implemented 2027-01-01 (#671), [findings](#findings-of-s13) | Opus |
| S14 | six general checks of a liquid under air pressure (D613): a hanging column, a siphon, a plate deep under a surface, the plate through the surface, a cylinder leaving oil, a blade turning under a surface, with twins in the finite volumes and in a full container | each against an exact value, a measurement or a twin, with bands fixed before the first judged run; the lines that need the air pressure are stated as not met until S15 | Opus |
| S15 | the air pressure of the particle liquid (D614) on two routes under one key, the history rule of the free surface and air reach by regions with closed pockets, compared by runs; then the rules D606 to D611 switched off one at a time (D615) | all lines of S14 within their bands at two sizes with the default route; no change with the limit of the air pressure; every older check within its band; the same bytes as before with the key off | Fable, highest effort |
| S16 | the gears after the air pressure (D616): the switch-off study again at 30 m/s with the outputs of S13, the gear runs of the comparison of S15, then both measured rigs with the route that is kept | the bands of D512 and D515 as they stand | Opus; GPU runs by the maintainer |

## Plan of S13 to S16

Planned on 2027-01-01, after the gear torques of S6 and S7b were not met.
Only S13 has the maintainer's go; each further stage starts on its own go.

- **The cause that the plan follows**, from reading the code and the papers
  on 2026-12-31, not yet shown by a run: the particle liquid has no air
  pressure around it. Pressures count from zero at the free surface, and
  three places keep suction off the walls. The share of a wall in `momentum`
  cancels a tension along the normal, so a wall feels no suction. A wall that
  moves away lowers the pressure in `density` only down to zero. And a
  particle with too few neighbours is a free surface, judged from the
  positions alone in every step, and goes back to the density of rest. The
  liquid therefore lets go of a wall that leaves it once the pull exceeds the
  head of liquid above, where a real liquid holds on up to about 1 bar unless
  air has a path. This is general, not a gear matter. D606, D607, D608 and
  D611 stand in for it locally: they decide by the speed of a wall or by a
  pace, not by whether air can get there.
- **Three rules.** Every constant of the air pressure is fixed on the
  general checks of S14: nothing is fitted to a gear number, and the gears
  run again only with a model that passes the checks. The bands of a check
  are fixed by the maintainer's card before its first judged run and are not
  widened; the bands of D512 and D515 stay. No patented method is used, and
  every search is recorded here.
- **Order.** S13 comes first, because without it a failed check or gear run
  says only that the torque is off, not which part of a wall carries the
  error. S14 comes before S15, so that the bands exist before the model does.
  The plate deep under a surface is also the test of the cause: if it keeps
  its drag on the code of today, the plan stops for a new assessment.
- **The checks of S14 with the bands as proposed** (to be fixed by card
  before the first judged run; "today" is what the code before S15 is
  expected to show):

  | Check | Judged | Reference | Proposed band | Today |
  |---|---|---|---|---|
  | hanging column, closed | height, pressure under the lid, load on the lid | exact: the column stays, −ρ g H under the lid | one spacing; 5 % | falls |
  | hanging column, vented lid | height | exact: the level of the bath | two spacings | passes |
  | hanging column, air pressure of ρ g 0.6 H | height | exact: 0.6 H | two spacings | falls |
  | siphon, thick oil | flow rate, pressure at the crest | exact: plane Poiseuille flow | 10 % | no flow |
  | siphon, vented crest | flow rate | exact: none | 2 % of the closed siphon | passes |
  | plate deep under a surface | drag over a travel of 1 to 4 heights, suction share, wetted share of the rear face | twin in a full container, twin in the finite volumes | 10 % of each twin; 0.05; 98 % | an open gap, about half the drag |
  | plate through the surface | drag, depth of the air gap, suction share | twin in the finite volumes | 15 %; 10 % or two spacings; below 0.05 | passes |
  | cylinder leaving oil | height of the lifted oil over the radius when its top passes the level of rest, at Fr = U²/(g a) of 2, 4 and 7; wetted share until then | measured (Ashraf et al. 2024): 0.95, 1.10, 1.22; twin in the finite volumes | 15 %; 10 %; 98 % | not known |
  | blade under a surface, deep | torque over turns 2 to 4, suction share, rest of the budget | both twins | 10 % and 15 %; 0.05; 2 % | a gap behind the blade |
  | blade under a surface, shallow | torque, air carried under the surface | twin in the finite volumes | 15 %; the air after the twin ran at two sizes | not known |

  The sources behind the moving bodies (read 2027-01-01):
  - Cylinder: the photographs of Greenhow & Lin 1983 do not serve as a
    number. Zhang et al. 2023b (arXiv 2310.11179, figure 8) match them with
    frames whose times differ by 0.075 s at the start and by 0.013 s at the
    end. Ashraf, Vincent, Falla, Terrapon, Scheid & Dorbolo 2024 (arXiv
    2406.16445) measured a cylinder that leaves water or silicone oil of
    50 cSt at a constant speed, seven runs for every point: the height of
    the lifted liquid in oil (figure 3b, read off) is 0.87, 1.00 and 1.11
    radii at Fr = 2, 4 and 7 with a radius of 25 mm and 1.03, 1.20 and 1.34
    with 12.5 mm. The authors put the difference down to the size of their
    tank (0.785 m long, 0.275 m wide). A case in two dimensions lies between
    the two in this respect, so the reference is the middle of the two
    curves, and a band of 15 % holds both of them (9 %) and the scatter of
    their points. With 12.5 mm the Reynolds number is 250 to 460. The pull
    behind the cylinder, estimated as ½ ρ U², is only half of the head of
    liquid above its rear at Fr = 2, equal to it at 4 and 1.75 times as large
    at 7, where the cylinder passes the surface. So this check guards the
    model with a measurement; it may pass on the code of today, and the
    plates and the blade are the ones that tell the cause.
  - Plate: no published drag curve serves as a reference. At a Reynolds
    number of 1000 Xu & Nitsche 2014 (arXiv 1401.3365, figure 20b) and
    Koumoutsakos & Shiels 1996 (J. Fluid Mech. 328) differ by tens of
    percent over the first two lengths of travel, and Xu & Nitsche state
    that their drag converges slowly. The two twins stay the reference.

  Every other case is sized so that the pull is two to three times the head of
  liquid above (plate: 10 mm high, 100 mm deep, 2 m/s); slower, the code of
  today would pass for the wrong reason. The moving bodies run in a thick
  liquid at a Reynolds number of about 200, with 10 and 20 particles over the
  body. Every line is judged at two particle sizes. The vented lines must
  pass before and after S15: a model that holds liquid where air has a path
  fails them.
- **The two routes of S15** share everything but one question, which gaps
  the air reaches. Shared: the air pressure of a run is `[fluid] tension`,
  limited to a share of ρ c₀² (first value 5 %, fixed on the checks of S14);
  liquid that the air does not reach is no free surface, keeps its density
  and bears tension down to that limit; the wall beside it takes the pressure
  with its sign; liquid that the air reaches stays at gauge pressure zero.
  - `"history"`: a particle is free surface only if the test on the
    positions says so and the particle or a neighbour was free surface in the
    step before (Moghimi & Quinlan 2019, Eng. Anal. Bound. Elem. 106; Zhang,
    Zhang, Zhang & Hu 2023a, arXiv 2206.06875). One flag per particle.
  - `"regions"`: the empty space is sorted into connected regions on a grid
    of one spacing in every step, with the search of S13. A region open to
    the air space has the air pressure. A region cut off from it keeps its
    air and follows a gas law; regions that join add their air, a region that
    splits shares it by volume. A region that opens inside the liquid or at a
    wall holds none. The difference to the air pressure acts on the particles
    at the rim through `open_side`. No gas particle is created. Keeping a
    volume and a pressure for every gas region follows the bubble model of
    free-surface lattice Boltzmann codes (Anderl et al. 2014, Comput. Math.
    Appl. 67) and Goldade & Batty 2017 (arXiv 1711.11470).
  - Expected before any run: the routes agree wherever no air gets enclosed.
    Enclosed air stays a bubble with the regions and is gone with the history
    rule, which lets a pocket close under constant pressure. The history rule
    is the smaller change and costs less per step.
- **The comparison of the routes** runs each route, and `air = "off"` beside
  it, with the rules D606 to D611 as they are and switched off: the checks of
  S14 at two sizes; the older checks with a free surface (`sph.py`,
  `sph_gpu.py`, `sph_tension.py`), in a full container (`sph_disc.py`) and
  coupled with the finite volumes, each within its band; the checks with air
  as particles (`sph_fluids.py`, `sph_reference.py`, `sph_gas_surface.py`)
  with the same bytes; the time per step (`sph_speed.py`); and both gear rigs
  on the GPU with 2 mm at the teeth, the first rig also with 1 mm. How the
  result is read is fixed before the runs:
  1. A route qualifies if every line of S14 is met at both sizes, every older
     check stays within its band, and doubling the limit of the air pressure
     changes no judged number by more than a third of its band.
  2. If only one route qualifies, it is kept and the other one is removed.
  3. If both qualify and no judged number differs by more than its band,
     gears included, the history rule is kept and the regions are removed,
     except the search of S13.
  4. If both qualify and differ, the route that meets more gear lines becomes
     the default; the other one stays as a value of the key only if it is
     better on some case.
  5. If none qualifies, the findings are written down with the shares of S13,
     no rule is fitted to a gear number, and the cause is assessed anew.

  The maintainer decides by card in every case.
- **S16.** The switch-off study of S7b ran at 10 m/s, where the measured
  torque of 0.005 N m lies far below the accuracy of the sensor. It is
  repeated at 30 m/s (measured 0.165 N m, computed 0.369 N m) with the shares
  of S13, after the air pressure of S15 and not before (maintainer's card of
  2027-01-01). The judged gear runs follow the choice of
  the route. If their lines are not met, the findings are written down and no
  band is widened.
- **Open points.** A closed region smaller than about two cells can lose its
  air between two steps. Both routes let the air through a layer of liquid
  thinner than about one spacing, and both let it in at once, where real air
  needs time to pass a narrow neck. Liquid that a wall pulls at can clump;
  published help exists (Lyu et al. 2021, Appl. Ocean Res. 117; Zhang, Fan,
  Zhang, Adams & Hu 2023b, arXiv 2310.11179) and gets its own patent search
  before it is built. The cost of the regions on a GPU is not known. The grid
  of the regions has to follow the local spacing of `[[refine]]`. Runs with
  air as particles and coupled zones carry their own air and stay as they
  are. Neither route models the flow of the air itself or air dissolved in
  the oil.
- **Patents** (searched 2026-12-31 and 2027-01-01, Google Patents full text,
  32 queries with and without the classes G06F30/25, G06F30/28 and G06T13/60,
  about 30 documents read; no legal clearance):
  - The history rule is claim 1 of an IBM family of 2011: JP5576309B2
    (cancelled on 2018-07-11 for unpaid fees), US8935135B2 (lapsed from
    2019-01-13 for unpaid fees) and US8949086B2 (expired for fees), with no
    member outside Japan and the US. The maintainer checked the family on
    Espacenet as well and decided on 2027-01-01 that the rule may be used.
  - No granted patent was found on air reach by connected regions. A Samsung
    application family of 2015 (KR20170067374A, US20170161413A1, EP3179390A1,
    CN106855900A) describes bubbles as flood-filled empty cells with a gas
    equation; it was never granted. Fujitsu JP7246636B2 (Japan, in force)
    detects spaces that liquid particles enclose and creates bubble particles
    there; the regions create no particle.
  - Nothing was found on suction at walls or on an air pressure applied at
    free-surface particles.
  - Seen and not used: US7739088B2, US11501481B2, US11455444B2, US10068037B2,
    US11113438B2, JP7395456B2, JP5892257B2, JP7453779B2, CN118013809B,
    CN115374722A, CN118656939A, CN117828947A.
  - Espacenet, J-PlatPat and CNIPA were not searched by the agent, and
    applications younger than 18 months are not public.

## Findings of S1

- Letting the shift change the density keeps the mass of a closed gap but
  fills a free-surface flow with pressure noise; without it the pressure of
  a closed gap creeps up by a constant (about 3 % of ρ₀c₀² in the
  rotating cylinders), which does no harm to the flow.
- The viscous force along the velocity difference (Morris) lost a third of
  the torque of the inner cylinder; the force along the pair keeps it.
- The packed start follows round walls, the lattice cuts them in steps. In
  the rotating cylinders the wall torque is 1 to 9 % low with the packed
  start and up to 7 % high with the lattice: packing gives the better shape,
  no clear gain in this torque.
- The 3D column on a block stopped at 0.44 s: a particle under tension
  felt the sum form of the pressure from the wall and the difference form
  from the liquid, which pulled it into the wall and along it. The wall
  now takes the difference form too, and the run goes through; a wall
  therefore feels no suction.
- A drop that broke off kept the pressure it had in the liquid; the free
  surface now carries no tension and a drop on its own no pressure. This
  alone did not cure the run above.
- After a hard impact on a coarse spacing (0.04 m in the 3D column) single
  particles lay up to 0.4 Δx inside a wall.
- At the vertical edges of the block the liquid should separate and air
  come in; without air it holds on under tension, and 40 to 110 of 82 350
  particles show pressures far from their neighbours. To solve with the
  pressure comparison of the 3D column.
- Half the time of the 3D column went into the neighbour lists. Cells out
  of reach are now skipped and the buffers kept.

## Findings of S2

- A table of the 27 cell offsets in the arguments put 808 bytes per GPU
  thread into the slow local memory; the kernels now compute the offsets,
  with the same bits.
- The GPU kernels sum plainly in the order of the lists, the CPU solver in
  vector lanes: over some hundred steps the positions differ by rounding
  only (1e-9 of the spacing in 64 bits).

## Findings of S4

- Splitting 1 to 2 with the kernel of the mean h of a pair keeps water at
  rest calm: the floor carries the weight within 0.1 % (mean over 0.5 s)
  with a zone of 12 mm particles in 40 mm ones.
- The wall particles below a fine zone must lie without gaps and not be
  coarser than the liquid. A start that relaxed them without a second layer
  behind to hold them opened gaps of two spacings; single particles then
  fell through the floor.
- The rows next to a surface are kept at half a spacing from it while the
  start relaxes: the density error at the start falls from 6 to 0.8 % rms.

- A smooth round wall braked the liquid: its particles do not lie exactly on
  the surface, and the pairs push along it. The push of a wall particle now
  goes along the wall normal alone where the walls beside a particle agree,
  so a frictionless drum full of water in solid rotation loses 0.01 % of its
  speed per turn. The first form of this rule took the wall particles at a
  sharp edge for a smooth wall and pushed the water around a block at rest;
  the limit that tells the two apart is a hundred times smaller now.
- In a container without a free surface the mean pressure drifts, because
  nothing ties it down; the liquid then comes under tension or the time
  step suffers. Holding the mean density cures it, with the same bits in the
  CPU solver and the GPU kernels.
- A disc in a closed housing (gap 0.25 of the radius, Daily & Nece 1960) at
  Re = 10⁶ gives a moment coefficient of 0.0034 to 0.0036 with 16 and
  0.0037 to 0.0042 with 24 particles per radius, against 0.0056 of the published
  fit; at Re = 10⁵ 0.0059 to 0.0060 with 16 against 0.0089 to 0.0102. So the
  torque is about a third low and closes in slowly. (Cured in S7, see
  below.)
- In that check the housing first took half the torque of the disc, and the
  oil lost its spin. The shifting carries the velocity field against the
  shift, `(δr·∇)v`; with a wall function the jump to the wall is no slope of
  the field, and carried along it braked the oil. That share is left out
  now with `walls = "wall-function"`, and both walls carry the same torque.
- A gear that jumps to its speed tears the oil within 3 ms; hence `ramp`.
- Single particles between the teeth became faster than the speed of sound of
  the run. The kernel reaches through a tooth: there the particles on its far
  side belong to a surface that looks away, and with their normal the
  damping and the friction of the wall law pushed where they should brake.
  They now act along the normal of the nearest surface. With their own
  normal turned round, a drop that slid out of a gap past the edge to the
  end of the gear was still compressed by the end face, up to 10 MPa.
- `[fluid] tension` is the largest tension the liquid bears. Real oil holds
  until its pressure falls by that of the air. With 2 kPa the oil lets go of
  the teeth during the start, with 90 kPa only after it.
- The gear in an oil bath misses its check. Module 3, 53 teeth, 24 mm wide,
  a third in oil of 45 mm²/s: 0.09 N m in the second turn at 1000 rpm, against about 0.41 of
  the fit of Changenet & Velex 2007 for this box, and 0.19 against about 1.4
  at 3000 rpm (with the wall function of S7: 0.14 and 0.32). The
  teeth empty during the start and turn in an open groove from then on. Not
  tried yet: finer particles at the teeth (2 mm are three over a tooth), and
  air, which needs moving walls in the coupling of S5.
- The start pressure counted the depth from the highest particle of all
  fills. A drop above a pool put 3.8 kPa on it at the start; each body of
  liquid now has its own level.

## Findings of S7

The disc in a housing of S4 was a third low for five reasons, found one
after the other; each cure is in the kernels that the CPU threads and the
GPU share.

- The law of the wall took the distance of the particle as the thickness of
  the layer. On a turning disc the layer ends far inside the first particle
  (0.9 % of the radius at Re = 10⁶ with a core at 0.4 of the disc's rate,
  against 3 % to the first particle with 16 on the radius), and a thinner
  layer has more stress. D514 gives the law the stress of the turning layer.
- With that stress alone the torque started right and fell to a quarter
  within half a turn. The strain rate of the particle on the wall took the
  slope of the wall velocity from the stress, seven times that of the linear
  profile; the viscous stress of the liquid then pushed the first row of
  particles ahead of its neighbours and the second row back. Beyond the
  layer the liquid turns as a whole: the slope now fades there.
- The row on the disc flowed towards the axis and the row on the lid away
  from it, the reverse of what a disc drives. The pressure at a wall was
  carried on with the acceleration of the wall, also along it; a liquid that
  slips past a turning disc was held on its circle as if it turned with the
  disc. Along the wall the liquid's own acceleration now counts,
  ω_liquid × slip + ω_wall × v, through the wall that of the wall. With the
  law of the wall only: with `no-slip` the old rule stays.
- The turning rate of the liquid faded out where the liquid neighbours of a
  particle fill half the space, which is every particle on a wall: it was
  read at a third. The limit is ten times lower now (a film two particles
  thick still has none).
- A laminar disc in oil at rest was 11 % low, with the row on the disc at
  0.3 of the disc's speed and the rows above it at 0.06. The particle on the
  wall carries the mean velocity of its slice, layer included; the speed at
  the edge of the layer is larger. With the displacement thickness of the
  layer (0.783 μu/τ on the disc, 0.5 in the Ekman layer, an eighth of the
  turbulent layer) the run is 2 % low.

The first version of the cures took 2.2 times as long as before on the
disc case, where every particle lies beside a wall. A profile showed that
half of the time went into square roots: the law of the wall, already that
of D510, took the exact root of `foehncraft_core::math` (an integer root
with divisions) for each wall particle in reach of each liquid particle,
some eighty per particle, twice in every step. Now the law takes the fast
root of the pair sums; the layer of a wall is worked out once for all its
particles in reach where they give the same speed, distance and turning to
nine digits, which they do on a flat wall; and the turning rate of the
liquid comes from the same pass over the neighbours as the forces. On four
cores the disc case runs 30 % faster than before S7 (one thread: 74 000
against 57 000 particle steps per second), the gear in oil 14 % faster
(0.42 against 0.37 million).

Results with 16 particles on the radius and 4 across the gap of 0.25
radius (`tools/check/sph_disc.py`, moment coefficient of two sides):

| Run | Particles | Reference | Difference | With 24 on the radius |
|---|---:|---:|---:|---:|
| laminar disc in oil at rest, Re = 10⁴ | 0.0376 | 0.0383, exact for the swirl of the oil in the run (0.05) | −2.0 % | −2.1 % |
| laminar disc under oil at 0.33 of its rate, Re = 10⁵ | 0.01043 | 0.01026, exact | +1.6 % | +3.1 % |
| disc in the housing, Re = 10⁵, torques in balance | 0.00933 | 0.01019, Daily & Nece, laminar | −8.4 % | −5.4 % |
| disc in the housing, Re = 10⁶, torques in balance | 0.00536 | 0.00560, Daily & Nece, turbulent | −4.2 % | −4.6 % |

With 12 particles on the radius, three across the gap, the two laminar
discs are 5.4 and 3.7 % low: 16 is the least.

Before S7 the last two were 0.0077 (falling) and 0.0035.

The gear in oil of S4 has 0.14 N m at 1000 rpm and 0.32 at 3000 rpm in its
second turn with the new law, where it had 0.09 and 0.19; the fit of the
measurements gives about 0.41 and 1.4. More oil stays at the teeth below
the gear and on the rising side; the groove where the teeth enter the oil
is still open.

What stays open:

- In the housing at Re = 10⁵ the oil turns at 0.42 of the disc's rate in
  the balance, where 0.36 was measured at a gap of 0.22 radius and
  Re = 4 · 10⁴ (Daily & Nece, quoted in Harmand et al. 2013, Int. J. Therm.
  Sci. 67) and 0.313 holds between infinite discs. The
  disc's torque is right for the swirl, so the housing takes too little at
  a given swirl: the layer that carries the fast oil from the disc along the
  shroud is thinner than a particle, and the law there is that of a flat
  wall. With 24 particles on the radius the balance lies at 0.0096 (−5.4 %).
- The flow along the walls that the layers drive (out on the disc, back on
  the lid) is carried by one row of particles each and is weak, 0.002 of
  the speed of the rim in the mean; the rows keep the swirl of the core
  within 0.02.
- Whether a layer has become turbulent is not modelled: the larger stress
  counts. In a housing that fits the regimes of Daily & Nece (their fits
  cross at Re = 1.6 · 10⁵, the law changes over at a local Re_r of 9 · 10⁴
  with a core at 0.4). A disc in a liquid at rest stays laminar up to
  Re_r = 2.6 · 10⁵ (Lingwood 1995), and the law is turbulent from 3.5 · 10⁴
  on: up to 1.6 times too much stress in between.
- A wall that turns slower than 0.23 of the liquid above it has no
  similarity solution; the law takes the layer of a liquid that turns only
  a little faster than the wall, with the liquid's rate.
- From rest the oil of the housing takes about 40 turns to its balance
  (8 s of the flow for a rate of 10 rad/s); the check starts near it.

## Findings of S6

- **The check is not met.** With 1 mm at the teeth, on a GPU, the gear has
  0.125 N m at 1000 rpm against 0.282 of the fit (−56 %) and 0.406 N m at
  3000 rpm against 0.741 (−45 %); the band of D512 is 15 % and stays. The
  runs have settled (9 and 4 % between the last two quarters) and lose no
  particle. The maintainer chose on 2026-12-27 to merge the stage with the
  check stated as not met and to look for the cause next.
- 1 mm is no nearer to the fit than 2 mm (0.15 N m in the second turn at
  1000 rpm, still falling). 0.5 mm was not run (more than a day).
- **What is missing is the oil in the gaps between the teeth** (found on
  2026-12-27, CPU). In the 2 mm run after two turns the oil lies against the
  ends of the gear, but the submerged gaps are empty and the oil under the
  teeth moves at 0.5 to 2 m/s, the tips at 8.6 m/s: the teeth slide over the
  oil. A tooth passes every 1.1 ms, in which oil under this head comes
  0.5 to 1 mm nearer, less than a particle.
- The same gear as a flat (2D) case at 1000 rpm, torque for 24 mm of width,
  mean from 30 to 135 ms, against a smooth wheel of the tip radius (mean from
  30 to 120 ms):

  | Particles at the teeth | Gear | Smooth wheel |
  |---:|---:|---:|
  | 2 mm | 0.006 N m |  |
  | 1 mm | 0.019 N m | 0.090 N m |
  | 0.5 mm | 0.030 N m | 0.058 N m |
  | 0.25 mm | 0.054 N m |  |

  The torque of the teeth grows with every step and has not settled at
  0.25 mm. A gear with less torque than a smooth wheel cannot be right: the
  oil touches the smooth wheel, but stays about two particle spacings away
  from turning teeth, at every size. 1 and 2 mm therefore agree with each
  other because both miss the gaps, not because the size is fine enough.
  These were scratch runs, not a check of the repository.
- **The passing teeth pushed it off, and no longer do.** A wall damps what
  comes nearer and not what leaves, which is right for a drop on a floor.
  The kernel of a particle outside the tips reaches the flanks of the teeth
  that pass below it: each gave a push as it came nearer, and nothing took
  it back as it left. Now a wall particle that passes fast does not damp
  (`passing` in `foehncraft_kernels::sph`; its share is v⁴/(v⁴ + (0.01 c₀)⁴)
  with the velocity v between the liquid and the wall particle). Flat gear
  over three turns, mean from 45 to 180 ms, ± the scatter of the mean over
  pieces of 15 ms:

  | Particles at the teeth | Before | Now |
  |---:|---:|---:|
  | 2 mm | 0.015 ± 0.008 N m | 0.035 ± 0.013 N m |
  | 1 mm | 0.030 ± 0.009 N m | 0.057 ± 0.008 N m |
  | 0.5 mm | 0.038 ± 0.005 N m | 0.057 ± 0.002 N m |
  | 0.25 mm | 0.057 ± 0.006 N m |  |

  1 and 0.5 mm agree, at the torque that took 0.25 mm before; 2 mm, two
  particles between two teeth, stays too coarse.
- **A cure for a flat gear can be wrong for a gear.** The first form also
  let a passing wall pull: in the density, so that a tooth that leaves takes
  back all that it gave, and at a free surface. The flat gear looked well
  with it (0.096 and 0.087 N m), but the gear in 3D with 2 mm had 1.4 N m,
  five times the measured torque: the teeth held on to oil that comes in
  from their ends. Without the pull at the free surface it was still
  1.3 N m, so the density was the cause.
- **The gear in 3D with 2 mm gains little** (CPU, two turns, 1000 rpm): 0.15 N m
  over the last half turn, about 0.13 before, 0.28 measured. The gaps stay
  empty at this size, as in the flat gear. The oil also leaves the ends of
  the gear: the first 2 mm beside them are a fifth full, and the ends give
  0.04 N m of the torque.
- **The check of S6 with it is still not met** (RTX 2080, 2026-12-29, 1 mm,
  1000 rpm, 1 s, no particle lost): 0.166 N m, 0.125 before, 0.282 of the
  fit (−41 %, band 15 %). The last two quarters differ by 1 %, so the run has
  settled. 3000 rpm was not repeated.
- **The rest was missing at the ends of the gear.** At ω R_p b/ν = 4400 the
  measured torques depend on the viscosity and not on the teeth (Changenet &
  Velex 2008, below 6000), so most of the torque is friction. A laminar layer
  that starts where a point of the ends enters the oil gives 0.12 N m for
  both, the layer of a turning disc 0.16 N m. The run with 2 mm had 0.18 N m
  there at first and 0.05 N m after two turns: the first 2 mm beside the ends
  had drained from 95 to 26 %, with the oil beyond still in place, from the
  side where the teeth enter and from the tips inwards. 89 % of its particles
  then counted as free surface. Such particles bear no tension, so nothing
  drew oil after what the ends flung out.
- **Liquid beside a wetted wall is no free surface.** Zhang et al. (2023,
  arXiv:2310.11179) keep the liquid at a wetted body inside the liquid, against
  false voids when it leaves the water. The same rule for a wall that slides
  fast (`holds` in `foehncraft_kernels::sph`) keeps 0.11 N m at the ends. 3D
  gear, 2 mm, 1000 rpm, mean from 105 to 135 ms, CPU:

  | Wall treatment | Torque | At the ends |
  |---|---:|---:|
  | before | 0.147 N m | 0.046 N m |
  | flat walls that slide along themselves hold the liquid (taken) | 0.232 N m | 0.112 N m |
  | all flat walls that pass fast hold it, the flanks of the teeth too | 0.265 N m | 0.110 N m |
  | the same, and the shifting works there | fell to 0.17 N m by 85 ms, stopped | |

  The third row lies nearer to the fit (0.282), but holds oil behind the
  teeth, where air has to get in; with it the torque was 0.58 N m at 80 ms.
  The flat gear, which has no ends, has 0.050 ± 0.007 N m with 1 mm and
  0.064 ± 0.004 N m with 0.5 mm with it (0.057 for both before): no change
  beyond the scatter of these short runs.
- **The check of S6 on the GPU with it** (RTX 2080, 2026-12-30, 1 mm, no
  particle lost): 0.240 N m at 1000 rpm, −15 % of the fit, just inside the
  band, the last two quarters 2 % apart: met. 0.532 N m at 3000 rpm, 0.406 in
  the first runs, −28 %: not met, and not settled (the last two quarters
  differ by 20 %, asked 15 %). That 1 and 0.5 mm agree within 10 % is not
  shown: 0.5 mm was not run in 3D.
- **At 3000 rpm the oil swelled.** The torque of that run fell all the time:
  1.24 N m at 0.1 s, 0.90 at 0.2 s, 0.57 at 0.3 s, 0.44 at 0.49 s. The
  positions of the oil show why: counted in cells of 2 mm it took up 1.4
  times its volume after 0.1 s, 1.8 times after 0.2 s and 2.0 times from
  0.3 s on (1.6 times at the end of the run at 1000 rpm), and 84 % of it
  counted as free surface. Measured gears have less than a tenth of air in
  their oil. The density comes from the motion and is set to that of rest at
  a free surface. Oil that is flung out and falls back so joins the rest at
  full density whatever gaps lie between, resists every compression, and the
  gaps stay.
- **The problem is known.** Pilloton, Sun, Zhang & Colagrossi (2024, Comput.
  Methods Appl. Mech. Eng. 419, 116640) follow the volume of violent flows
  over long times. Ma et al. (2026, ibid. 452, 118756) close the gaps with
  the difference between the packing of the particles and their density, by
  moving the particles along the gradient of an extra pressure. Here the same
  difference lowers the pressure (`foam` in `foehncraft_kernels::sph`, D608).
  Flat gear, 2 mm, 3000 rpm, CPU, a short and coarse comparison:

  | | Space of the oil after 0.2 s, 1 at the start | Torque, mean from 90 to 210 ms |
  |---|---:|---:|
  | before | 1.28 | 0.06 N m |
  | foam closes | 1.12 | 0.16 N m |

  From 180 to 250 ms it has 0.26 N m, the means of 15 ms between 0.09 and 0.35. At 1000 rpm
  the flat gear stays at 0.03 to 0.06 N m. A water column that collapses in a
  tank stands 6 % too high after 8 s instead of 12 %. The torque depends on
  how fast the gaps close: 0.6 N m from 90 to 165 ms with 100 passages of
  sound, 0.25 with 300, 0.14 with 1000 (all without the twentieth that is
  left alone).
- **With the oil at its volume the ends of the gear held too much.** 3D gear on
  the GPU (RTX 2080, 2026-12-30, no particle lost), difference to the fit in
  brackets:

  | Wall and foam | Size | 1000 rpm, fit 0.282 N m | 3000 rpm, fit 0.741 N m |
  |---|---:|---:|---:|
  | D607, foam stays | 1 mm | 0.240 (−15 %) | 0.532 (−28 %), falls |
  | D607, foam closes | 2 mm | 0.270 (−4 %) | 1.232 (+66 %), not settled |
  | D607, foam closes | 1 mm | 0.328 (+16 %) | 1.734 (+134 %) |
  | without D607, foam closes | 2 mm | 0.162 (−43 %) | 0.579 (−22 %) |
  | D607 with the limit of D611, foam closes (taken) | 2 mm | 0.176 (−38 %) | 0.813 (+10 %) |
  | D607 with the limit of D611, foam closes (taken) | 1 mm | 0.173 (−39 %) | 0.918 (+24 %) |

  So the 15 % of the first row were two errors that cancelled: oil that had
  swelled, and ends that held too much of it. The layer at the ends bore up to
  28 kPa of tension at 3000 rpm and 3 kPa at 1000 rpm, and drew oil up to where
  the oil at rest does not reach. Oil that lies thinly on a wall has air beside
  it, which gets in first. The limit of D611, the friction of the wall, is our
  own estimate of that and not a measured law.
- **The check of S6 is not met at either speed with it** (last two rows: the
  last two quarters differ by 5 % at 1000 rpm and by 14 % at 3000 rpm). 1 and
  2 mm differ by 2 % and 13 % (asked: 10 % between 1 and 0.5 mm, which was
  not run in 3D). Of the forms that close the foam it has the smallest
  largest error. It was the fourth form tried on this gear, so no further one
  was fitted to these two numbers. What the ends hold at 1000 rpm is missing.
- **Patents** (searched 2026-12-30, web and Google Patents, after D606 to D608
  were built; no legal clearance): nothing found on closing gaps from the
  packing of the particles, or on when a wall holds the liquid. Seen: EP
  2538359 A2 (walls as slab cut balls, withdrawn) and US 2015/0161810
  (position based fluids), neither used here.
- Two faults stopped the first runs with 1 mm: a particle inside a tooth
  whose density could only rise, and forces that read a tension without its
  limit ([pitfalls](../pitfalls.md#sph-inside-walls)).

## Findings of S7b

The second measured rig (D515) is set up and runs: the wheel alone and the
pair, with `tools/check/sph_gear_fzg.py`. The gears come from
`tools/mesh/spur_gear_stl.py` with their profile shifts (0.1715 and 0.1817)
and shortened tips; turned through one pitch against each other the two
outlines never cut and come within 0.001 mm, so shift, tip circles and
centre distance belong together, and within 0.74 mm when both are scaled to
98 %.

**The rig is not met: the torque is too high.** On a GPU (RTX 2080,
2026-12-31, with D606 to D608 and D611, no particle lost), mean of the
0.345 s after the run-up:

| Run | Size at the teeth | Loss torque | Measured churning torque | Difference, band 0.1 |
|---|---:|---:|---:|---:|
| wheel, 10 m/s | 2 mm | 0.086 N m | 0.005 N m | +0.081 |
| wheel, 20 m/s | 2 mm | 0.214 N m | 0.040 N m | +0.174 |
| wheel, 20 m/s | 1 mm | 0.249 N m | 0.040 N m | +0.209 |
| wheel, 30 m/s | 2 mm | 0.369 N m | 0.165 N m | +0.204 |
| wheel, 40 m/s | 2 mm | 0.354 N m | 0.215 N m | +0.139 |
| pair, 10 m/s | 2 mm | 0.210 N m | 0.085 N m | +0.125 |
| pair, 20 m/s | 2 mm | 0.618 N m | 0.380 N m | +0.238 |
| pair, 30 m/s | 2 mm | 1.030 N m | 0.620 N m | +0.410 |

- Only the wheel at 10 m/s lies in the band, where the band is 20 times the
  measured torque. The torque of the wheel does not rise from 30 to 40 m/s.
  The two halves of the averaged time differ by more than 0.05 N m for the
  wheel at 30 m/s and the pair at 20 and 30 m/s: not settled.
- Finer particles do not cure it: with 1 mm the wheel at 20 m/s has 16 %
  more torque than with 2 mm. The other speeds and the pair were not run with
  1 mm.
- The first runs, before D606 to D611 (CPU, 2 mm, 10 m/s), had 0.023 N m for
  the wheel and 0.068 N m for the pair (wheel 0.045, pinion 0.023), both in
  the band. So these changes to walls and foam raise the torque here three to
  four times.
- Most of the rise comes from D606, by which a wall that passes fast does not
  damp. One change switched off at a time (scratch build, CPU, the wheel at
  10 m/s with 2 mm, mean after the run-up; 0.086 N m with all of them):

  | Switched off | Loss torque |
  |---|---:|
  | D606, passing walls do not damp | 0.034 N m |
  | D608, foam closes | 0.063 N m |
  | D607 and D611, the sliding ends hold the liquid (stopped at 0.43 s) | 0.086 N m |

  At the first rig D606 brought the torque nearer to the measured one (0.125
  to 0.166 N m at 1000 rpm, measured 0.282), here it takes it away from it
  (0.005 measured). Higher speeds and the pair were not run this way.
- The first rig is too low at 1000 rpm and too high at 3000 rpm
  ([findings of S6](#findings-of-s6)), this one too high throughout: no
  single factor corrects both. Do not take the losses of gears from the
  particle solver.

Seen in the first runs at 10 m/s, before D606:

- The wheel digs a trough in the run-up and then skims the oil. Its torque
  has a peak once in a turn, always at the same angle of the wheel: a few
  particles of oil ride in one gap of the teeth, held by the tension that
  the liquid may take, and strike the oil once in a turn.
- In the pair the teeth come to the mesh from above, so they arrive dry at
  this speed. Single particles leave the mesh at up to 37 m/s, three times
  the speed of the tips; the bound on the speed of the pair (twice the tip
  speed) is there for them.

## Findings of S8

- With the weights of Rezavand, Zhang & Hu (2020) alone, water under air
  blew up after 0.08 s: the odd and the even particles of the top row of
  the water swung against each other. The pressure difference of a pair
  evens out in the density rate with the weight 2 ρ_i/(ρ_i + ρ_j), which is
  2 for water beside air; with half of its neighbours air the row needs two
  thirds of the time step. The weight is now at most 1, as between two
  particles of one fluid.
- The sum div r that finds the free surface counts a neighbour of another
  fluid in full if that is at least half as heavy, and else by ρ_j/(ρ_i − ρ_j):
  water under air has a surface, where it is not shifted into the air, and
  two liquids have none. The density is held at ρ₀ only where nothing at
  all lies beyond the surface.
- A gas under tension is hurled away. The first run of the gear in oil and
  air stopped after 0.012 s with a particle at the speed of sound of the
  run: the oil behind a tooth is under a tension of 30 kPa and more, the air
  can bear ρ_air c₀² = 20 kPa at the most, and a single air particle between
  oil and teeth was stretched to that limit within 0.2 ms and pulled into
  the wall at more than 100 m/s. A gas now bears no tension (D516); with
  that the air stays below 15 m/s there.
- A gas must not stand under pressure either. The force on a particle is
  its own pressure over its density times what the kernel sum of its
  neighbours lacks of zero, and a gas has little density. Two layers at rest
  with a start pressure of 0.1 ρ_air c₀² keep calm, with particles of
  0.24 m/s where there were 0.015; with 0.3 ρ_air c₀² the run stops after
  0.56 s, with ρ_air c₀² after 19 steps (`SPH003`). So the gas lies on top of
  the liquid, where its pressure is its own weight; under a column of liquid
  it needs a `max_speed` that keeps ρ_liquid g H below a tenth of
  ρ_gas c₀².
- The gear in oil and air (the rig of S6 at 1000 rpm, 2 mm at the teeth,
  two turns after the start, CPU): 219 335 particles of oil and air where
  the oil alone has 71 929, 12 379 steps, none lost, 107 minutes on four
  cores (40 without the air). The torque on the gear over the second turn is
  0.171 N m with the air and 0.152 N m without, 12 % more (band 15 %); over
  the first turn after the start-up it is 0.300 and 0.310 N m. Both runs
  still fall then: the gear digs its trough, the gaps between the teeth
  hold 0.04 g of oil where they held 11 g at the start, and the oil alone
  drops to 0.12 N m at 0.09 s, the one with air more evenly. The teeth take
  a film of air down into the oil, and with the air the gear has thrown
  15 % less oil above the level after 0.084 s. In the particle files the
  air has 0 to 2.2 kPa and stays below 20 m/s.
- Air that a body traps against the liquid is squeezed out faster than a
  run sized on the speed of the body can hold. In the gear run single
  particles reach 49 m/s, six times the speed of the tips (6 of 113 rows of
  the monitor above 20 m/s; 16 m/s without the air); the speed of sound of
  the run is 130 m/s. A flat wheel with teeth in oil under air (2D, 20 000
  particles) shows the cause: a tooth that enters the oil shuts air in
  against it and squeezes it to 22 kPa, 2.1 times its density, before it
  breaks out at 74 m/s (18 m/s without the air). With `max_speed` doubled
  it breaks out at 101 m/s. In nature the air leaves at up to
  √(ρ_oil/ρ_air) = 27 times the speed of the liquid that squeezes it, so no
  speed of sound that a run can afford holds it. In 2D the air cannot leave
  to the side, which makes the flat wheel the worst case. No particle
  reached the speed of sound in the two turns of the gear; in a long run
  one may, and the run then stops (`SPH003`).
- Waves lose height where two fluids of similar weight slosh. With 100
  particles on the width of 1 m and over three periods:

  | Sloshing, first mode, 30 mm | Period against the linear theory | Height after one period |
  |---|---:|---:|
  | water alone, free surface | −1.4 % | 89 % |
  | water under air, both particles | −1.4 % | 88 % |
  | water under a gas of 200 kg/m³, both particles | −1.7 % | 72 % |
  | the same, the gas as finite volumes (S5) | −2.2 % | 85 % |

  The loss grows with the level of the pressure: particles lose energy where
  their lattice is sheared under pressure. With 1000 Pa more at the start
  the wave under the heavy gas keeps 62 % of its height, with 3000 Pa 43 %.
  It is not the stabilisation (70 % with `delta`), not the shifting (69 %
  without), not the walls and not a slip at the surface between the fluids;
  5 mm particles keep 77 %. Under air the pressure at the surface is that of
  the air's own weight, and nothing is lost over the water alone. A cure
  would be pressures relative to the lightest fluid in a full container;
  that is stage S11.
- Two layers at rest for 2 s, 50 particles on 0.5 m: the pressure stays
  within 0.33 % (air above) and 0.96 % (oil of 900 kg/m³ above) of that at
  the bottom, the fastest particle has 15 and 16 mm/s, the tank carries the
  weight of both within 0.12 %, and the surface between the two stays within
  the band of one spacing.
- The GPU kernels, run on the CPU threads, give the run of the CPU solver
  for the sloshing of two fluids, and a restart file of two fluids goes on
  with the bits of the run that never stopped. No GPU has run them yet.

## Findings of S9

- Four ways to bring the surface tension to particles were built and run
  against each other on a drop of water of 1 mm radius, and three were
  dropped. The surface stress γ (1 − n n) |∇C| carried by the liquid alone
  (Lafaurie et al. 1994; with particles Zhang, Lourenço & Hu 2025) keeps the
  momentum exactly, but puts the one row of particles at the surface under
  a tension of about 1.2 kPa, 17 times the pressure in the drop: the row
  clumps within 0.2 ms. It needs a gas as particles all around. A film of
  pairs of surface particles that pull at each other with γ keeps the
  momentum too and clumps in the same way. The surface pressure γ κ added
  to the pressure of every pair is the gradient of a field, which the
  pressure of the liquid cancels at once: no capillary motion is left. An
  energy of the surface, 2 γ Σ V |∇C|, comes back to the tension of the
  first form. What they share: a form that keeps the momentum exactly
  carries the tension γ over the thickness of one row, and rows of
  particles under tension clump unless a pressure around them holds them.
  The form of D517 has no tension anywhere; its price is the momentum
  (below).
- The curvature is the weak part of the continuum surface force with
  particles: the divergence of the unit normals over a kernel that the
  surface cuts in half is short by a third and noisy. D517 takes the
  particles of the first row only, where the film is the largest that a
  neighbour can make, and fits a straight line (a plane in 3D) through the
  directions of their films over their places along the surface, with the
  kernel as weight; the slope is the curvature. The surface lies half a
  spacing beyond the particles of the first row, which the curvature takes
  into account. A surface in the steps of a lattice has a curvature noise
  of the size of the curvature itself, so that a curved surface needs the
  relaxed particles of `start = "packed"`.
- A drop of water at rest in no gravity, R = 1 mm, γ = 0.072 N/m (exact:
  72 Pa in 2D, 144 Pa in 3D): 71.3 Pa over the inner 0.6 R with 40
  particles over the radius in 2D (−1.0 %), the fastest particle at 2.9 mm/s,
  1.1 % of √(γ/(ρ R)); 70.2 Pa with 20 over the radius (−2.2 %, single
  particles at 5 % of that speed); 141.5 Pa with 10 over the radius in 3D
  (−1.6 %), the fastest particle at 13 %.
- The swing of the same drop, set going with a rate of strain of 33 /s (40 /s
  in 3D), against the period of Rayleigh (1879), ω² = 6 γ/(ρ R³) for a disc
  and 8 γ/(ρ R³) for a ball, with the radius of the liquid that the
  particles are. The period is that of a damped cosine through the shape of
  all particles, the mean of x² less that of y², over the first two
  periods:

  | Particles over the radius | 2D, period | 3D, period |
  |---:|---:|---:|
  | 10 | +5.1 % | +6.4 % |
  | 16 |  | +5.8 % |
  | 20 | +4.1 % |  |
  | 32 |  | +2.5 % |
  | 40 | +0.8 % |  |

  The force acts in a layer under the surface, as if the drop were half a
  spacing larger: a first-order error, uneven from size to size. The swing
  is damped with 11 /s in 2D at 40 over the radius where the viscosity of
  water gives 4 /s; the damping is not checked. Over the first two periods
  the CPU threads and the GPU kernels on the CPU give the same period
  within 0.1 %; later the runs part, see the next point, which is why the
  period is taken there and not from the widths of the drop over a longer
  time (those gave 1.7 to 3.4 % for one case).
- The forces of the surface on a drop do not add up to zero: every particle
  has its own curvature, and the sum over a closed surface is left with
  about 1 % of the force on one side. A free drop in no gravity therefore
  wanders: some mm/s after 40 ms (its centre 0.07 to 0.14 mm off), 5 cm/s
  after 0.1 s; a swinging drop of water with 20 particles over the radius
  broke up after 80 ms. With gravity, or on a wall with a hysteresis, the
  drop is held. Smoothing the curvature does not cure it, as the part of
  the noise that pushes the whole drop survives the smoothing. The cure is
  a form that keeps the momentum, which needs a gas as particles around
  the liquid (first point): a later stage.
- The wall, in the form of D517 after ten variants. Dropped, each run on a
  half disc set down on a wall of 60°, 90° and 120°: a force of Young at the
  edge alone, γ (cos θ − cos θ_now) along the wall (120° overshot to 133°
  to 144° and the drop slid); the wall particles as neighbours of the first
  row with the normal of the contact angle (2° to 10° low, slid); the
  least-squares fit of the curvature with a point for the wall (4° to 6°
  low); the direction of the contact angle blended in only partly in the
  row on the wall (8° high at 60°); the surface carried on as a plane into
  the wall (drops ran away); a friction at the edge; no push into the wall
  at all (the drop at 60° blew up).
- Drops on a wall in 2D, 632 particles (20 over the radius), γ = 0.072 N/m,
  μ = 0.05 Pa s, hysteresis 5°, set down as half a disc, no gravity, over
  0.3 s: 59.6° to 61.1° for 60°, 107.2° to 107.4° for 105°, 122.1° to 123.0°
  for 120°, no particle lost, the drop within 0.04 mm of its place. With
  gravity (Bond number 0.14): 59.0° and 117.8° to 118.3°, the fastest
  particle at 0.5 to 1.2 mm/s. In 3D with 16 particles over the radius,
  over 40 ms: 62.0° to 62.1° and 122.6° to 123.2°, the pressure inside 4 %
  and 1 % above that of the exact cap; with 10 over the radius 58° to 62°
  and 126° to 127°. The angle is that of the circle (ball) through the
  particles of the free surface more than two spacings above the wall.
- Walls of 75° to 90° keep the angle as well (75° to 79°, 85° to 87°), but
  single particles are thrown out of the edge after 0.1 to 0.25 s (2 to 8 of
  632), with gravity too, and without gravity the drop of 90° then leaves
  the wall. There the first row on the wall and the free surface above it
  pull at the same particles from two sides. The check judges 90° at 50 ms.
- The edge of a drop needs viscosity. The number μ/√(ρ γ Δx) is 0.83 in the
  cases of the check; at 0.17 a drop loses 1 to 6 of 632 particles in
  0.15 s; water with particles of 50 µm has 0.017, and its drop on a wall
  breaks up within 10 to 50 ms. From 0.2 on the drops hold. A free drop of
  water swings well, as above.
- Without `contact_hysteresis` nothing holds the edge against the forces
  that do not add up to zero, and a drop wanders along the wall after 0.1 s;
  5° hold it. Angles from 15° to 165° are taken.
- A surface that is hollow as seen from the liquid is not formed: a
  meniscus in a tube, or the rise in a capillary, need a pressure below
  that of the gas in the liquid under the surface, and the particles at a
  free surface are held at the density of rest or above, which gives
  pressures of zero or above.
- The load on a wall under a drop. A drop at rest in no gravity must not
  load its wall: its pressure pushes on the wall with 2 γ sin θ per metre
  (2D), and the surface pulls at the wall with γ along itself at both
  edges, which is as much. With the forces on the liquid alone the wall
  felt the push only, 0.10 to 0.11 N/m at 60° to 120° where the weight of
  the drop is 0.016 N/m. D517 gives the wall the pull as the stress
  |c| (1 − n n) of the film of the free surface on the wall particles in
  the kernel; where a surface ends on a wall the liquid bears
  ¾ (1 + cos θ/π) of the film of a whole surface (the kernel integrals of
  the wedge), and the pull is taken over that. It comes out 1.06, 1.23,
  1.04 and 1.15 times the exact one at 60°, 90°, 105° and 120° in 2D
  without gravity, 1.13 and 1.01 at 60° and 120° with gravity, and 1.30
  and 1.04 to 1.07 at 60° and 120° in 3D. What is left, up to 0.3 of the
  pull, is small against the loads of a flow and as large as the weight of
  a drop of 1 mm. The motion of the liquid does not depend on it.
- The surface tension between two fluids as particles is in the kernels
  (the difference of the two tensions, Antonow's rule, shared by the
  densities after Adami, Hu & Adams 2010) but not in use. A drop of water
  in air as particles, in a closed tank, has 82 to 106 Pa inside where
  72 Pa are exact and does not come to rest (particles at 0.06 to 0.2 m/s);
  a drop of water in oil with a difference of 0.042 N/m has 24 to 136 Pa
  where 42 Pa are exact. In the first the air stands under a pressure of
  the size of its ρ c₀², the limit of S8; in the second the full tank
  drifts in its pressure. A case with `[fluids]` and a surface tension is
  refused, and so are particles with a surface tension inside a
  finite-volume flow, where the flow has a surface tension of its own.
- The GPU kernels, run on the CPU threads, give the run of the CPU solver
  for a drop on a wall and for a swinging ball, with the loads on the wall
  (positions within 10⁻⁷ of the spacing). No GPU has run them yet.

## Findings of S10

- Where the time of the gear goes (1000 rpm, four cores, the seconds of
  the passes that this stage added). The thread solver with 1 mm at the
  teeth, 190 000 particles of oil and 238 000 of the walls: the neighbour
  lists 37 %, the velocity slopes for the viscous stress and the wall
  function 22 %, the forces 22 %, the loads on the walls 3 %, the
  densities 15 %. With 2 mm (72 000 and 104 000): lists 13 %, slopes 31 %,
  forces 31 %, loads 5 %, densities 20 %. The GPU kernels run on the CPU
  threads (loops without lanes, 1.8 times the time of the thread solver,
  which says nothing about a GPU) spend 10 to 17 % of their pair sums on
  the loads. A new list comes every four to five steps: the walls of the
  gear move half the skin in that time.
- A time step of its own for every size. Every particle would step at the
  pace of its own size, so the work falls to the sum over the sizes of
  their share of the particles times the finest step over their own. With
  1 mm at the teeth 62 to 69 % of the oil particles are of the finest size
  (the zone at the gear holds most of the oil that counts): at best 1.27
  to 1.33 times as fast. With 0.5 mm, estimated from the zones of the 1 mm
  run, 80 % are of the finest size: at best 1.15 times. With 2 mm, 35 %:
  1.48 times. The published gain with local time steps in four nested
  levels, 1.74 times (Ricci et al., SPHERIC 2025), is this bound too: the
  mean number of steps per particle fell from 1.85 to 1. The method pays
  where a small fine zone sits in a large coarse run, not on the gear, and
  its results agree with those of one time step only within the error of
  the steps. It would touch every pass of the device code. So it is left
  out of this stage. The other published way, pair sums at two paces
  (Zhang, Rezavand & Hu 2020: the viscous force and the lists at the pace
  of the flow, the pressure at the pace of sound), would here take the
  velocity slopes out of three steps of four, about 1.25 times as fast;
  the lists are at that pace already. It changes the results within the
  error of the steps too and is not built.
- The neighbour lists. With several sizes the search cells are as wide as
  the largest particles reach, and each is cut into bins as wide as the
  finest reach, one to four in each direction: one with 2 mm at the teeth,
  three with 1 mm, four with 0.5 mm. Every particle tested every bin of its
  27 cells against its own reach and that of the largest particle in the
  bin: 729 tests with three bins in each direction, 1728 with four, once
  for the liquid and once for the walls. These tests, not the particles in
  the bins, were two thirds of the time of a list. A fine particle reaches
  about 25 of the 729 bins. The search now looks first, direction by
  direction, how far the particle lies outside of each row of bins, and
  leaves a bin out when that is farther than the particle and the largest
  particle of the run reach: 64 of 729 bins are left for a fine particle,
  and a cell without particles costs two reads. The test of the bins that
  are left is the old one, so the lists hold the same entries in the same
  order. In the run of the check (`tools/check/sph_speed.py`, the first
  355 steps with 1 mm at the teeth, four cores) the thread solver spends
  18.2 s instead of 55.1 s on its 89 lists and the splitting between them,
  3.0 times as fast, and the steps take 115.9 s instead of 156.1 s, 1.35
  times as fast (1.25 in an earlier pair of runs, whose machine wandered);
  the monitor file and the restart file are the same byte by byte. The GPU
  kernels on the CPU threads build their lists 1.5 times as fast. With
  2 mm, one bin per cell, nothing changes. The test of one
  direction is safe where a device fuses a product and a sum into one
  operation; a test of the sum of two directions would not be.
- The loads on the walls are sampled every fourth step. They came from a
  pass of their own over the particles beside a wall, with the pair sums
  of the forces again and a share for every wall particle. The pass of the
  forces takes the shares itself in those steps: the same sums in the same
  order. On the thread solver that is 3 to 5 % of the pair sums, with the
  GPU kernels on the CPU threads a run with 2 mm is 1.09 times as fast.
- The same results are the same bits. A faster form of the roots of the
  eddy viscosity (σ model), which agrees with the exact one within 1e-12
  at every particle, changed the kinetic energy of the gear run by 0.5 %
  and the torque by 0.7 % (2 % in single rows of the monitor file) within
  709 steps: particles split and merge by thresholds, and a last bit
  decides for one of them. So this stage takes only changes that keep the
  bits, and its check compares bytes. That form is left out. It made the
  thread solver 1 % faster and the GPU kernels on the CPU threads 6 %. On
  an NVIDIA GPU the exact root is a loop over integers of about 10 000
  instructions (counted in the text of the kernel module, not measured);
  the seconds of the velocity slopes in a run on a GPU will show whether
  it counts there.
- A flaw that the other last bits showed: a run of the device code that
  went on from a restart file took the mean density of a full container
  from the sum of the host, its steps take it from the block sums of the
  device. With the sums of this code the two agree; they need not. A run
  that goes on now takes the block sums once before its first step.
- Not cured: the start. Packing the particles takes 66 s with 2 mm and
  4.5 minutes with 1 mm on four cores, also when a run goes on from a
  restart file, which holds every particle.
- The times. The speed of the cloud machine wandered by about 10 % between
  two runs of one binary, and a profiler that looked at the run every
  1.5 s doubled its time. The check runs the two solvers back to back and
  compares the seconds of their steps.
- No GPU has run this stage. The kernels build for NVIDIA and pass their
  checks, and on the CPU threads they give the bytes of the run before.
  How much a GPU gains, and where its time goes, is for the run of the
  check on one.

## Findings of S11

- The loss of the wave under the heavy gas has two parts (water under a
  gas of 200 kg/m³, 100 particles on the width of 1 m; the height of the
  first mode at its turning points). A steady part: from one turning point
  to the next the wave loses 7.4 % of its height, where it loses 2.5 %
  under air. And a part of the start: the first half period costs 22 %
  (11 % under air). After one period 72.5 % are left.
- The steady part grows with the pressure where the two fluids shear. The
  force on a particle is its pressure over its density times what the
  kernel sum of its neighbours lacks of zero. Particles of two fluids that
  slide along each other change their neighbours all the time, so that
  error does not settle, and its size goes with the pressure there: the
  weight of the gas above, 930 Pa under the heavy gas and 6 Pa under air.
  Not the cause, each tried alone on the run with the reference density
  (84.2 %): the density diffusion of `stabilisation = "delta"` (82 %), the
  limiter of the Riemann dissipation at 1 (84.3 %), no shifting (83.6 to
  84 %).
- A reference density takes the weight of the lightest fluid out of the
  pressure of all particles. With `reference_density = 200.0` the gas lies
  on the water with its start pressure, 95 Pa, and the steady loss falls to
  4.2 % per half period; the first half period costs 13 %, and 84.2 % are
  left after one period. Half the density of the gas as the reference
  leaves 79 %. With the gas at its own reference the loss hardly depends
  on its density any more: 86.2, 85.3, 84.2 and 84.0 % for gases of 50,
  100, 200 and 400 kg/m³.
- The fluid at the reference density has no weight that keeps it under
  pressure. Without a start pressure the gas comes under tension where the
  wave pulls: with 10 mm particles the run broke up after 2.7 s (particles
  at 1.4 m/s by 3 s), with 5 mm at once. A start pressure of 50 or
  100 Pa cures that without a cost (83.9 and 84.2 %); 300 Pa cost three
  points (81.2 %), the pressure level again. A gas told to bear no tension
  (`tension = 0.0`) is stable too (83.6 %) but leaves a visible gap at the
  water. So a case with a reference density whose lightest fluid bears
  tension is refused without a `fluid.pressure`.
- The part of the start is the lattice. In a box full of particles the
  lattice is at rest under the packing, so `start = "packed"` leaves it as
  it is, row by row, and the first shear along the surface breaks the
  rows. Shaken by up to a fifth of the spacing and then packed, the
  particles have no rows (12 % of them lie within a hundredth of a
  spacing of a row of the lattice, all of them before), the density is as
  even as before (0.6 % rms), and the first half period costs 8 %: 87.6 %
  after one period with the reference density, 76.1 % without it, 92.0 %
  under air. The first half period still costs twice a later one.
- The check (`python3 tools/check/sph_reference.py`, cloud, four cores,
  2026-12-26: ALL 10 STEPS PASSED, 7 minutes with the build). Water under
  the heavy gas with both keys: period 1.433 s (theory 1.447 s, −1.0 %),
  87.6 % of the height after one period (band 85 %); without both 72.5 %,
  with the reference density alone 84.2 %; under air with both 91.4 %,
  period −0.7 %. With 50, 100 and 200 particles on the width: 87.8, 87.6
  and 88.6 %, the period 1.9, 1.0 and 0.5 % short.
- At rest for 2 s over a reference density (the tank of `two_layers.toml`,
  50 particles on its width): water under oil of 900 kg/m³ over the
  density of the oil has the whole pressure within 0.02 % of that at the
  bottom (0.96 % without a reference density) and the weight on the tank
  0.36 % low (0.10 % high from a shaken start); water under air over the density of the air
  0.40 % and 0.06 %; a tank full of water over its own density, where no
  particle has any weight, 0.00 % and 0.48 % low. In 3D two layers in a
  cube with 20 particles on its side carry their weight 1.6 % low from the
  lattice and 0.1 % low shaken (a scratch run).
- The weight of the reference on the walls needs the place of a particle,
  not its place in its search cell. The pair sums work with positions
  relative to the cell of a particle, which keeps 32-bit sums exact; the
  first form took the reference pressure from those, and the tank of two
  layers carried −90 % of the weight. The callers now pass the reference
  pressure at the particle from its 64-bit position. Without a reference
  density the weight on the tank is exact by the balance of the pair
  forces; with one the weight of the reference comes through the sum over
  the wall particles and has its error, the 0.4 to 1.6 % above.
- Left as it is. The wave still loses 4 % per half period under the heavy
  gas (2.5 % under air); what makes that rest is not traced. A reference
  density does not help a container with a free surface, where the
  pressure level is that of the liquid itself. It is not run with
  `[[refine]]`, and no GPU has run it: the
  kernels build and give the numbers of the thread solver on the CPU
  threads (positions to 1e-7 of a spacing, loads to 1e-7).

## Findings of S12

- The free-surface film of D517 gives a force per volume that no pair of
  particles answers. With a gas as particles the air stands under a
  pressure around the surface, and the drop of S9 in air had 82 to 106 Pa
  inside where 72 are exact. The surface stress of the particles of the own
  fluid, taken as pair forces, keeps the momentum and needs the gas around
  to hold the row under tension, which it does.
- The stress pulls in the row of the surface: with the gradient of the
  kernel as weight the row clumps, as found in S9. A weight that grows with
  the distance where the stress pulls (the pairs of a surface under tension
  then push apart at short range) holds it.
- Without a damping between the particles of the surface single ones move
  at 0.11 m/s around a drop at rest; with 0.2 √(γ ρ Δx) they stay below
  about 20 mm/s. The shifting of the particles is needed as well: without
  it the run blows up.
- A flat surface between water and air had a pressure jump of −10 Pa
  where none is exact. The cause was weak false surfaces in the moving
  water: the colour gradient of a particle deep in one fluid is not zero.
  A particle with no other fluid within reach now needs a gradient of
  |∇C| h above 0.2 to 0.35 to count as surface, one next to the other fluid
  0.012 to 0.03. The jump of the flat surface is then −1 to −5 Pa.
- At a wall, a part of the stress of the wall particles along the wall (as
  in the load of D517) gave forces in the corners and a meniscus that did
  not come to rest. The force of Young's law at the edge does both: it sets
  the angle and it loads the wall with what the surface pulls. The wall
  holds the particles at its face along its normal only, with the weight of
  the pull, and the part of the force into the wall fades as a particle
  comes to the face.
- The pull at the contact line. The force of Young is summed over the
  particles of the liquid near the wall, and their part of the surface is
  smaller there: the kernel integrals of the wedge give ¾ (1 + cos θ/π) of
  the pull of a whole surface (computed again for this sum, 0.87 at 60
  degrees and 0.63 at 120). With the pull as summed, the first judged run
  ended at 108.5 degrees for a drop asked to take 120 (band 10). With the
  whole factor taken out, the drop took 117.5 degrees and the channel of 60
  degrees spread to 38 (52 Pa where 36 are exact): particles at the line are
  pressed together, their pressure pulls along the wall as well, and more
  pull presses them more. The part of the factor that depends on the angle,
  (1 + cos θ/π), is taken out, the ¾ is not. **This choice was made on the
  runs of the check themselves**; drops of 45 and 135 degrees, not used for
  it, are the check of it (band 10 degrees, fixed before they ran): 45
  degrees gave 42.6, 135 degrees gave 122.3. So the form holds from 45 to
  120 degrees, and a wall that the liquid wets much less comes out too
  wetting. The check after the change: ALL 12 STEPS PASSED (cloud, 4
  cores): the drop at rest 76.4 and 73.6 Pa where 72 are exact (20 and 40
  particles over the radius), its swing 9.460 ms for 9.601, drops on walls
  of 60, 90 and 120 degrees at 64.7, 91.0 and 110.7, the channel at 62.6,
  89.7 and 115.2 with 30.9, -3.1 and -36.3 Pa of air over water (exact 36,
  0, -36).
- A closed tank with a wall that the liquid wets drifts and gets voids: the
  liquid stands under tension. A start pressure of 100 Pa with a speed of
  sound of 40 m/s (`max_speed = 4.0`) holds it; 200 Pa at a lower speed of
  sound blows up the gas, the limit of S8.
- In trials before the change above a wall wetted by 30 degrees let a film
  climb it: the pressure jump of the meniscus was right, its shape was not.
  Angles below 45 degrees are not checked.
- Found with it: in a run with several fluids a fill that lies inside
  another one lost its start velocity and its rate of strain (the drop set
  swinging in air stood still). Fixed.
- Not checked: 3D, particles of several sizes, the GPU on a card (the
  kernels are the same code and agree with the thread solver on the CPU
  threads), particles inside a finite-volume flow (still refused there) and
  the surface between two liquids.

## Findings of S13

Stage S13 (D612, #671) adds outputs only; no number of a run changes. What
the first runs with them showed (CPU threads, 2027-01-01; check
`python3 tools/check/sph_loads.py`):

- **A wall feels next to no suction.** In the drum with bars a bar feels
  −0.406 N m/m over the second half of the run: −0.384 of push (−0.377 on
  the faces that lead), −0.022 of friction and −0.00003 of suction. The
  faces that trail are mostly dry (wetted share mostly 0 to 0.3) and carry
  +0.004 of push and +0.0001 of suction. On the floor of still water the
  suction and the friction are exactly zero and the push is the weight
  (4905.8 N/m against 4905.0, +0.016 %). That is what the cause named in
  the [plan](#plan-of-s13-to-s16) predicts. It is no proof of it: at the
  speed of the bar, 0.7 m/s, real water near a free surface may let go as
  well. The checks of S14 are sized for that question.
- **The liquid does not keep its angular momentum with the default forms.**
  The budget sets the rate of the angular momentum of the liquid against
  the torques of the walls and of the weight; the rest is what the liquid
  gained or lost by itself.
  - Rotating cylinders in the steady state: the liquid loses 1.15 % of the
    torque that passes through it. The inner cylinder gives 0.41537 N m/m
    (−0.84 % of the exact 0.41888), the outer one takes 0.41054 (−1.99 %;
    the band of S3 is 2 %). The friction in its stress form loses about
    1.5 %, the shifting of the particles gives about 0.9 % back. The flow
    is steady only after about 2.5 s; at the end of the example case, 2 s,
    the outer torque is 2.3 % low because the liquid still speeds up.
  - Water column: in single rows of the first 10 ms the rest is up to 76 %
    of the largest term. The pressure of a particle under tension
    (`[fluid] tension`) enters a pair as a difference, so the two forces of
    a pair are equal and not opposite. The same form leaves a rest of up to
    0.05 % in the first 60 ms of the cylinders set turning at once, while
    pressure waves put liquid under tension.
  - With friction along the pairs (`viscous = "pairs"`), `shifting = false`
    and `tension = 0.0` the rest is 9.1 · 10⁻¹¹ % of the largest term for
    the cylinders from rest and 0.0063 % for the water column. The output
    is therefore right, and the rest of the default forms is a property of
    these forms. The check judges the budget with the forms that keep the
    angular momentum (band 1 %) and prints the rest of the default forms as
    a stated number. The maintainer accepted that on 2027-01-01 (card "Yes,
    record the loss as a finding"): the loss is a finding of this stage,
    and no cure of the default forms belongs to it.
  - This matters for S15: an air pressure keeps more liquid under tension,
    where the pressure form of today does not keep the angular momentum.
- **Still water.** The wetted share of the floor is 1, of the sides 0.500
  (depth over height 0.5). The push on a side is 1200.3 N/m where the exact
  one is 1226.3 (−2.1 % with 25 particles over the depth). The wall above
  the waterline pulls at the water just below it with 1.0 N/m: the suction
  share of a side is not zero at a waterline.
- **The empty spaces.** The air around the water column before it is let go
  is one open region of 0.173502 m² (exact 0.173468), and the space that
  the water takes up is 0.006498 m² (exact 0.006532). In a closed tank with
  a wall of water between two air spaces the count gives 0.1050 m² open and
  0.0450 m² closed, both exact; the seal breaks at 0.16 s, and the open
  space is then 0.1499 m² of 0.1500. A splash shows up to 19 small closed
  regions (3.5 · 10⁻⁵ m² in all): gaps between drops that touch. The gear
  with 2 mm at the teeth has no closed region in the first 2.4 ms.
- **How the empty spaces are counted.** The decision names a grid of cells
  of one spacing. With every particle counted in its own cell, the room
  between the particles of a liquid in disorder came out as closed regions:
  94 to 286 on the gear with 2 mm, and thousands where particles of several
  sizes lie on cells of the finest one. The count now runs on cells of the
  finest spacing of the case; every particle is spread over the cells as a
  tent of its own size, and a cell is filled when the particles cover half
  of it. A gap therefore counts from about two spacings of the particles
  around it on, and the space the liquid takes up is known to about half a
  cell at its surface (gear with 2 mm: 3.325 · 10⁻³ m³ against a volume of
  3.386 · 10⁻³ m³).
- **The sums.** The shares of every wall add up to its load in `sph.csv` to
  at most 8.4 · 10⁻¹⁰ of the largest share of the wall, in 2D and 3D, with
  particles of one and of several sizes and on the gear; `sph.csv` prints
  ten digits. The difference is measured against the largest share, because
  a wall that is loaded evenly all around has no net force. The restart
  file and `sph.csv` of the gear with 2 mm have the same bytes with the
  tables on and off and with the four rules named in `[sph.rules]`.
- **The budget needs the torque of every step.** A torque taken only with
  the monitor rows left a rest of 7 % at a start at once. The loads of the
  walls are now summed in every step while a budget is written.
- **Cost.** On the CPU threads the gear with 2 mm at the teeth (71,929
  particles of oil, 103,322 of the walls, 426 steps) takes 51.96 s with the
  tables and 51.39 s without, the faster of two runs each: +1.1 %, where
  the check allows 5 %. A second run of the check gave 53.05 and 51.65 s,
  +2.7 %; two equal runs differ by 3 to 4 % on that machine. A monitor row with the three tables takes about
  0.1 s there (the count of the spaces is nine tenths of it). On a GPU
  (NVIDIA RTX 2080, 2027-01-01, 1 mm at the teeth, 190,130 particles of oil
  and 237,678 of the walls, 851 steps) the tables cost 32 %: 25.17 s against
  19.08 s, 3.3 s of it the rows and files. **Not met.** Since then the gaps
  are counted by runs of cells (0.26 to 0.09 s per count on a box of 3.3
  million cells, 4 cores), once for a row and its particle file, and two
  sums of the card are arranged for its threads. None of this changes a
  number. On 2027-01-02 the same run on that card takes 21.21 s with the
  tables and 19.25 s without: +10.2 %, still **not met**. Of the difference
  1.2 s is in the steps, about 1 s of it the shares of every fourth step
  (from the timed passes, which are estimates), and 0.7 s in the rows and
  files.
- **A GPU card** (RTX 2080, 2027-01-01): the shares add up to the loads of
  the card, and the restart file is the same bytes with the tables on and
  off. The first row of the monitor differed from the CPU threads by 41 % of
  the largest share: the device solver summed its first loads from positions
  without pressures. Release 2.5.0 has this fault in the first row of
  `sph.csv` on a GPU; every later row was right. Fixed; the test of the two
  back ends holds the first row now. On 2027-01-02 the card and the CPU
  threads agree in the first three rows to 4.5 · 10⁻¹⁶ of the largest
  share.
- Limits: particles inside a finite-volume flow write none of the three
  tables. In a run with several fluids every fluid counts as liquid in the
  spaces, air as particles included. The first row of the budget after a
  restart has no terms. In a run with nozzles (step 42) the rest of the budget holds what
  the nozzles do, since the budget has no term for it: the angular momentum
  of the layers that join, the weight of the plugs, which does not move
  them, and the force that holds them. For the row of three nozzles over a
  plate the rest is 96 % of the largest term in the first row, where the
  nozzles start, and 8 % on the mean of the last ten rows. The shares and
  the wetted share of the plate are written as in every run; the spaces are
  counted in the box of the walls, so liquid above an open plate is not in
  them.

## Findings of S5

- Where the particles set the volume fraction, the fluxes of the flow do not
  balance its change. The density of the old level that they do balance is
  positive only if a face of such a cell takes the smaller fraction of its
  two sides; with the mean the gas layer blew up after 0.17 s of sloshing.
- An open side in calm water is the hard part. A layer with the pressure of
  the flow alone feeds back the force that makes the flow follow the
  particles, and runs away. With the pressure of the particles alone the two
  sides share a velocity and no pressure, and a wave between them grows with
  a rate of 35/s. The mean of both, and K = 1 instead of 10, keep the water
  calm for the first 0.1 s (1 mm/s); after 0.24 s 0.04 m/s of false motion are left in
  a pool of 0.6 m × 0.35 m. Stronger forcing makes it worse (K = 10: 0.2 m/s,
  K = 100: 0.5 m/s), a shorter time step too.
- So an open side belongs where the liquid moves on, or some way below a
  splash; water that shall stay calm for long is better all particles or all
  finite volumes.
- Sloshing with all of the liquid as particles (first mode, tank of 1 m,
  5 000 particles, 50 × 50 cells): the period is 1.6 % (air) and 2.2 % (a gas of
  200 kg/m³) shorter than that of the linear theory, the waves lose 7 and
  11 % of their height per period.
- A drop of 0.1 m that falls through a zone: all 314 particles come in and go
  out again; its centre is 7 mm above that of free fall after 0.6 m, the
  volume of fluid alone has it 11 mm below.

## Findings of S3

- The false pressures at the block edges: a wall counted liquid that leaves
  it as expansion without end, so the water above an edge was held under
  tension of up to −160 kPa. The share of a leaving wall now takes away the
  pressure the particle has within the time h/c₀ and does not pull below
  zero. In the 3D column with 43 120 particles the outliers at the block
  (more than 5 kPa from the median of their neighbours, 25 frames) fall from
  72 to 46, the lowest pressure rises from −161 to −30 kPa. In the gallery run with
  82 350 particles 4 to 26 particles per picture are left (before: 40 to
  80), between −11 and +29 kPa (before: −53 and +55). A 2D column on a
  step shows less in 64 bits (19 to 17) than in 32 bits (19 to 6): single
  runs scatter.
- Taking for wall particles behind an edge the normal of the near face
  instead of their own made the flow above the edge worse (tension of
  −70 kPa) and brought nothing beside the rule above.
- The torque of the inner cylinder stayed 6 % low with 25 particles across
  the gap, and the liquid between turned up to 0.033 m/s (of 0.5) too
  slowly. Three causes, found by putting the exact velocity on the particles
  of a run and by changing one part at a time:
  1. On the exact flow the force along the pairs gives 85 % of the outer
     and 81 % of the inner torque; the stress from corrected gradients 98
     and 91 % (12 particles across the gap: 86 and 73 against 99 and 84 %).
     Away from the walls its error is below 1 %. The velocity in a turning
     wall must go on relative to the solid-body motion, not to the speed
     of the wall particle, else the shear at the inner wall is 16 to 21 % low.
  2. The Riemann dissipation braked the shear flow: 2 to 5 % more torque.
  3. With h = 1.3 Δx in 2D the particles line up in rings; the velocity is
     then 5 % (of the wall speed) low and the pressure of the closed gap
     creeps up. From h = 1.4 Δx on both vanish: the velocity error falls to
     0.2 %. In 3D the kernel holds 74 particles at 1.3 already, against 21
     in 2D, and 1.45 costs 1.4 times the time: it stays at 1.3 there.
- With all three the torques are 0.98 (outer) and 1.005 (inner) of the exact
  one with 25 particles across the gap, 0.98 and 1.03 with 12.
- The packing keeps its own kernel (1.3 Δx): with the wider one the rows at
  round walls lie farther from the surface.
