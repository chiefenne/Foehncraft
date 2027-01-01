# Step 42: pouring concrete, honey and other thick liquids (D666)

Status: maintainer request of 2026-12-26 ("pouring concrete, honey and
other materials ... a pouring nozzle (or arrangement of nozzles) and a plate
(or arbitrary surface) to pour onto ... aligned as good as possible with
existing FV, multi-phase tools like VOF and/or Euler-Euler"), planned in six
decisions; go for the stages PO1 to PO6 after the release 2.5.0, started
2027-01-01. **Stages PO1 (#670), PO2 (#666), PO3 (#672), PO4 (#674), PO5
(#678) and PO6 (#679) implemented 2027-01-01**, gallery
[670](../gallery/particles.md#pour-both-solvers),
[666](../gallery/particles.md#sph-nozzles),
[672](../gallery/particles.md#sph-flow-laws),
[674](../gallery/particles.md#sph-temperature),
[678](../gallery/multiphase.md#vof-nozzles) and
[679](../gallery/particles.md#pour-honey-paste). The later stages (PO7 to
PO11: stiffening at rest, setting, moulds, printing, stones) each need a go
of their own.

## Decisions of the maintainer

| | Decision |
|---|---|
| 1 | One pour file for both solvers: materials, nozzles and the target surface are written once and run as particles or as a volume of fluid; one report compares spread, height and load |
| 2 | Pour and spread on a surface first, then moulds, then printing |
| 3 | The flow laws with the temperature at once: the particles get an energy equation in this round |
| 4 | Nozzles round or as a slot, in any place and direction, each with its material, temperature and flow over time; single, in a row, a ring or a grid; moving on a path. Vessels that tilt come later |
| 5 | One paste first, stones later as a second Euler-Euler phase |
| 6 | Go for PO1 to PO6 |

## Stages

| Stage | Content | Check | State |
|---|---|---|---|
| PO2 | particles: nozzles that feed in liquid, arrays, flow over time, a path; liquid that leaves the domain | the mass to a layer of particles; a falling jet thins as free fall demands | implemented |
| PO1 | the pour file for both solvers and the common report | both solvers read the same file; the volume poured is the integral of the flow; radius and height alike on a fine slot | implemented |
| PO3 | particles: the flow laws of `[[vof.phase]] rheology` with an implicit viscous step | exact profiles with and without a yield stress (between cylinders, because the particles have no periodic sides); a heap that comes to rest on its yield stress | implemented on the CPU; kernels for the GPU open |
| PO4 | particles: temperature, heat through walls and to the air, friction heat, viscosity by temperature | exact conduction; the friction heat between two cylinders | implemented on the CPU |
| PO5 | volume of fluid: thick jets and drops, nozzles inside the mesh that move | a falling sheet against its exact curve; the layer that a moving slot lays | implemented |
| PO6 | honey and cement paste on a plate and on an STL surface, both solvers | a viscous pool that spreads (Huppert 1982); cement paste at rest on its yield stress | implemented |

## Nozzles of particles (D666)

`[[nozzle]]` of a particle case ([keys](../cases/sph.md#particle-case-file-keys)).

- **The opening** is a pattern of sites, each as large as a particle: a slot
  a rectangle of them, a round hole rings a spacing wide with the particles
  of their area, each ring turned against the next. Every nozzle of an
  `array` has the same sites.
- **The plug.** Behind the opening stands a plug of layers a spacing apart,
  as deep as the kernel and two spacings more, so that the liquid at the
  opening has all its neighbours. Its particles are in the pair sums as all
  others, with a density of their own, but move with the velocity of their
  plug. A layer that passes the opening is free from there on; a new one
  joins the end when there is room (Lastiwka, Basa & Quinlan 2009; Federico
  et al. 2012).
- **The mass.** The plug has gone ∫ṁ dt / (ρ n Δx^(d−1)) with n sites, and
  its velocity in a step is the exact way of that step over its length. What
  came out is the integral of the flow to less than a layer, whatever area
  the sites have. `sph.csv` has `poured`, `asked` (the integral) and `left`
  (what left the domain), in kg.
- **The path** moves the opening with straight lines between its points; the
  liquid leaves with the velocity of the nozzle on top of its own.
- **Devices.** One new kernel entry, `sph_lead`, at the start of a step and
  after the forces. Layers join on the host while the lists are built, once
  for every spacing that the plug goes on.
- **Restart.** The file holds the layers of every nozzle; a flow or a path
  changed for later times goes on, one changed for the time before is
  refused (`SPH006`).
- **Not with** `[[refine]]`, a start pressure, a reference density, or
  particles inside a finite-volume flow.

### Findings

- The speed of a falling jet lies under that of free fall as if the liquid
  fell 1.5 to 2 mm less (round opening of 10 mm, water, 0.5 m/s), with 1 mm
  as with 1.25 mm particles. Liquid that starts to draw in is under suction,
  and that holds back what falls. The slender jet of u = √(u₀² + 2 g z) does
  not hold within about three diameters of the opening; from there on the
  speed is 1 to 2 % low.
- Without tension (`[fluid] tension = 0`) the speed is closer (1 % at two
  diameters), but the jet does not draw in: its cross section is 1.6 times
  that of the free jet, full of gaps. So the default, which bears tension,
  is right for pouring.
- Single particles leave the surface of a water jet with six particles
  across. They carry little mass but double the mean of r² in a slice; a
  cross section has to be measured by the median.

## Flow laws and the implicit viscous step (D672)

`[fluid.rheology]` and `sph.viscous = "implicit"`
([keys](../cases/sph.md#particle-case-file-keys)).

- **One reader for both solvers.** `foehncraft-sph::rheology` holds the keys,
  their checks and the law; `foehncraft-flow::rheology` takes them from there
  and adds what a mesh needs. The curves are `kernels::plastics`.
- **The step.** (M/Δt + K) (v − vₙ) = F(vₙ). F holds all forces at the
  velocities before the step, with them the viscous stress from corrected
  gradients; K is the friction along the pairs (Monaghan & Gingold 1983) with
  the viscosity of every particle, times 1.25, so that it is not less than
  half of what F answers with. K damps only the change of the velocities: in
  a steady flow the friction is that of the gradients alone. Conjugate
  gradients with the 3 × 3 block of each particle (Zago et al. 2018), three
  to five iterations between the cylinders, some twenty in a paste that comes
  to rest.
- **The viscosity** of a particle is that of its shear rate before the step.
  The yield stress is smooth after Papanastasiou, as in the finite volumes.
- **The rest along the pairs.** The force from the gradients has a second
  part along the pairs, for what the velocity differs from its gradients. It
  takes dτ/dγ̇ of the law, not τ/γ̇.
- **The loads on the walls** hold the friction K too, so that the walls get
  the momentum that the liquid loses.

### Findings

- The friction along the pairs alone as the viscous force (the first form of
  this step, as in Zago et al. 2018) has 7 to 8 % too little torque between
  the cylinders: on a square arrangement of particles it gives a shear along
  the rows 13 % less than the stress, along the diagonals 12 % more. The
  force from the gradients has no such direction.
- With τ/γ̇ in the rest along the pairs a heap of paste stood 2 to 3 %
  narrower at the same time: the particles carried more than the yield
  stress. With dτ/dγ̇ everywhere the rim, where the gradients fade,
  slipped away. So the rest keeps τ/γ̇ by the share in which they fade.
- A heap with a yield stress comes near its rest as 1/t only. A check of its
  shape needs a long run or the theory of the flowing layer.
- An explicit step of 5 Pa s with 1 mm particles ran at its stability limit:
  the load on a plate under a pour swung between 0.6 and 1.7 of the weight.
  The implicit step has it at 1.00, and it stays stable with a viscosity 400
  times the explicit limit.

## The pour file (D670)

`pour-0.1`, tools `pour.plan`, `pour.run` and `pour.report`
([keys](../cases/pour.md)).

- **It writes cases, it is no third solver.** `pour.plan` makes an ordinary
  case of each solver, which can be run, read and changed by hand. What only
  one solver knows goes into `[native.particles]` or `[native.vof]` and is
  laid over its case.
- **One nozzle, one meaning.** The keys of `[[nozzle]]` are those of a
  particle case. On a mesh the nozzle is a tube of cells with a source
  behind the opening (D678, below), so that the volume poured is the integral
  of the flow on any mesh.
- **One report.** Both results go into columns as wide as the resolution,
  and everything is measured there: covered area, extent, height. The load
  is the force of the liquid on the target, the mean since the row before.
- **The target lets the air out.** A film of air one cell thick stays shut in
  between the liquid that lands and the mesh of the target, and the liquid
  slides on it. The walls of the target vent
  (`[vof.venting]`, step 41, P2), with `open = true`, so that the rate follows
  the pressure of the same step and the load does not swing.
- **The pressure at a thick surface.** With `[vof] full_stress` the pressure
  force of the cells adds up over every face, so that it can balance the
  viscous stress across the surface ([pitfalls](../pitfalls.md)).
- **Refused before anything is written**: what a solver cannot take, for the
  mesh more than one liquid and nozzles with fewer than four cells across.

## Nozzles inside the mesh (D678)

`[[vof.nozzle]]` of a flow case, with the keys of a particle nozzle
([gallery](../gallery/multiphase.md#vof-nozzles)).

- **The tube.** Behind the opening stand a plug of two cells, a source of
  three and a closed end of one and a half, in a wall of one and a half
  cells. All of it is held at a velocity by a penalty force (Angot, Bruneau &
  Fabrie 1999): the wall at that of the nozzle, the liquid at that of the
  nozzle plus the flow over the area.
  The force also bears the weight of what is in the tube, so a nozzle that is
  shut keeps its liquid (without that, 11 % sank out in 0.3 s).
  While the nozzle is shut the force is 500 times as strong, because a pool
  that hangs on the opening pulls too: below a slot 5 mm above a pool of
  paste the tube ran empty in 3 s. With a stronger force on a nozzle that
  pours and moves the layer comes out wavy (17 % between its highest and
  lowest place at ten times the force).
  The source and the closed end behind the plug always have the stronger
  force. A thread pulls more out of the tube than the source gives; with the
  force of the plug the rest came in as air through the closed end, 9 % of a
  pool of honey, which then was too flat and 7 % too fast at its edge.
  While a nozzle is on its way the stronger force is only five times that of
  the plug. Fifty and five hundred times ended in a pressure solve that broke
  down below it: the coefficients differ so much that the multigrid in single
  precision is no longer positive definite ([pitfalls](../pitfalls.md)).
- **The wall gives back what it soaks up.** A tube that moves through the
  cells leaves liquid in those of its wall, and the source fills the tube
  again: after one second of a pour over two hills 4 of 30 cm³ stood in the
  wall (cells of 5 mm), and the pool was 15 % too small against the particles.
  Every step a quarter of that liquid goes back to the source, with air in its
  place. The pool now holds 29.5 of 29.9 cm³. `vof.csv` shows the rest as
  `in_walls`.
- **The source** is a volume per time in the continuity equation and in the
  transport of the volume fraction (Xia, Lu, Dabiri & Tryggvason 2018). Its
  sum is the flow of the case, so the amount is right on any mesh, for any
  tilt and on a path. `vof.csv` has `poured`, `in_nozzles` and
  `in_walls` (m³).
- **The path** moves the tube through the mesh; the shares of the cells are
  taken anew in every step.
- **Restart** bit by bit, also in the middle of a path.
- **Not with** ranks, a mesh that moves, particles or sprays in the same
  case, two-fluid cases, a change of phase, or a gas as the first phase
  (`VOF001`).

### Findings

- The pressure that balances the viscous stress across the surface was
  several times too small; found with the falling sheet, cured in #670.
- In the cells that a nozzle holds, the air in the wall of the tube is some
  thousand times lighter than the liquid beside it. The pressure correction
  sped the liquid there up to 1 000 m/s. Their faces now take the larger
  density.
- On cut cells the air beside the liquid sped itself up through the
  transposed stress ([pitfalls](../pitfalls.md)). The gradient of a face in
  that term is now weighted by the densities of its two cells. The falling
  sheet came a little closer to its exact speed (+0.2 instead of +0.6 %).
- A thick drop that its surface tension pulls round is 11 to 14 % slower than
  the limit without inertia (14 per second; 20 and 10 cells on the radius).
  The cells of the surface have a share of the viscosity of the liquid.

## Temperature of the particles (D674)

`[energy]` of a particle case ([keys](../cases/sph.md#particle-case-file-keys)).

- **Conduction** along the pairs with the harmonic mean of the two
  conductivities (Cleary & Monaghan 1999). What one particle gives, the other
  takes, so the heat is kept.
- **Walls.** A particle near a wall has a share of its area, from the
  gradient of the kernel over the wall. Through it goes the heat flux of the
  wall, or that of its temperature over the distance from the wall to the
  particle, with a heat transfer coefficient in series.
- **The free surface.** The same gradient of the whole sum gives the area of
  the free surface (the colour gradient of Brackbill, Kothe & Zemach 1992).
  Air and heat radiation act on it; a particle with less than a tenth of a
  free side counts as inside.
- **The friction** heats each particle with μ γ̇² of its flow law.
- **The step** is explicit, with 0.1 ρ c h²/k as its limit. In thick liquids
  that is far above the limit of sound, so it costs no steps.
- **Shifted particles** take the temperature of the place they are moved to,
  over the gradient of the temperature.
- **Restart** files hold the temperatures, and the run goes on with the
  same bits.
- **Not** with `[[refine]]`, on a GPU, or inside a finite-volume flow. The
  density stays constant: no buoyancy, no expansion.

### Findings

- In a liquid at rest the conduction is exact within 1 %. In one that is
  sheared it carries 3 to 4 % too much across the shear, with 2 mm as with
  4 mm particles, and without the term of the shift just the same: the
  arrangement of the particles turns with the shear. The bands of the
  turning cylinder are therefore 5 %, and 2 % at rest.

## Honey and cement paste against exact results (D679)

`tools/check/pour_spread.py` runs three pour files with both solvers.

- **Honey, fed at a constant rate** (2D). The pool is thin and creeps, so
  lubrication theory holds: x_N = η (g q³ / 3ν)^{1/5} t^{4/5} with the flow q
  to each side (Huppert 1982, J. Fluid Mech. 121, 43-58). The check solves
  his equation for the shape and gets η = 1.001. The honey needs time to fall
  and the slot is no line, so the start of the clock is free: the slope of
  x_N^{5/4} over the time from 5 s on is judged.
- **Cement paste at rest** (2D). The yield stress holds the slope. In a thin
  layer h² = 2B (L − x) with B = τ₀/(ρ g). The next order in the thickness,
  with the pull along the layer, is h = √(2B (L − x)) + (π/2) B (Liu,
  Balmforth, Hormozi & Hewitt 2016, J. Non-Newtonian Fluid Mech. 238, 65-79,
  eq. 9), and the area of one side (2/3) √(2B) L^{3/2} + (π/2) B L. The
  values of the paste are those of a rheometer (Herschel-Bulkley, water to
  cement 0.52: τ₀ = 15.3 Pa, K = 0.83 Pa sⁿ, n = 0.99; PMC10820004).
- **Honey over two hills** (3D). Nothing exact is known. The mass, the load
  against the weight, and one solver against the other.

The bands: 5 % for both edges and for the mean height of the paste from
10 mm beside its middle to 10 mm before its edge, 15 % between the solvers on
the hills, where the nozzle is eight particles or cells wide. The first
version of the check judged the paste by its height in the middle (band
10 %). The formula has a sharp ridge there, where the slope turns and its
assumptions end, and the pools are round: that height is now printed and no
longer judged, and the mean height took its place, with half the band.

### Findings

- The pours found two faults of the volume of fluid that the falling sheet
  did not show: the air that sped itself up beside the honey, and the air
  that came in through the closed end of the nozzle (both cured in #678, see
  above).
- Cement paste hangs on a slot that is shut and makes a bridge to the pool,
  with both solvers. The pour file lifts the slot after the pour, as one does
  by hand. The last bit that tears off then stands in the middle of the
  pool, which is another reason not to judge the height there.
- Honey edge: particles +3.6 %, volume of fluid +2.2 %. Paste at rest, half
  width: +3.9 and +1.8 %, mean height −1.5 and −1.2 %, both at 1 mm. With
  cells of 0.5 mm the volume of fluid came to +1.8 % and −4.6 % (with the
  slot not lifted).
- Honey over the hills: the pool on the mesh is 12.7 % smaller than that of
  the particles at 1 s and 5.9 % at 3 s, with eight cells across the nozzle.
  Before the wall of the moving tube gave its honey back (#678) it was
  17.4 % smaller at 1 s and missed the band: honey was missing in the pool.
- On the slopes the film gets thinner than half a cell. The pictures of the
  mesh show holes there, the amount of honey is right.
- Not done: the plan also named a measured thread of silicone oil that folds
  on a moving belt. It needs several particles across a thin thread and with
  that the implicit viscous step on a GPU, which has no kernels yet.

## Thick liquids that slide along walls (D687)

`[wall.slip] friction` ([keys](../cases/sph.md#particle-case-file-keys)). A
wall pulls at the liquid with τ = β s along itself, s the velocity of the
liquid against the wall (Navier 1823).

- **The step.** (M/Δt + K + C)(v − vₙ) = F − K vₙ − C(vₙ − V). F holds the
  pressure, the weight and all else; K is the viscosity, C the friction of
  the walls. Both are derivatives of a power, symmetric and never negative,
  so conjugate gradients solve them in one.
- **The viscosity** is the derivative of the dissipation Σ V μ D:D with the
  rates of strain from corrected gradients over the liquid alone (Bonet & Lok
  1999: forces from an energy keep momentum and angular momentum), and a
  friction along the pairs on what the velocity differs from its gradients.
  No wall particle is in these sums: a wall is free of shear by itself.
- **The walls.** Points on the surfaces have an area and a normal. The
  velocity of the liquid at a point is a linear least-squares fit to the
  liquid particles around it, û = Σ Φⱼ vⱼ. The traction A β (û − V) along the
  wall goes back to the particles with the same weights, as finite elements
  put slip on a boundary (Silliman & Scriven 1980).
- **What balances, for any arrangement of the particles.** The weights add up
  to 1 and give back the place of the point. So the liquid loses the force and
  the torque that the wall gets, the power of the walls is the heat of the
  viscosity and of the slip, and a liquid that moves with its walls feels
  nothing.
- **A wall without `[wall.slip]`** in such a case has β = 100 μ/Δx.
- **Wetted area.** The share of a point rises from 0 to 1 while the liquid
  fills 15 to 35 % of the space around it: the edge of a layer has a quarter,
  a flat wall under liquid a half.

### Findings

- 16 particles across the gap of two cylinders give the torque within 0.8 %
  for slip lengths of 0.1, 1 and 10 gaps, a gap of 3 particles within 0.2 %
  for a slip length of one gap. With little slip it takes more particles than
  with much: at a tenth of the gap the error is 2.6, 0.8 and 0.2 % with 8, 16
  and 24 across.
- In a fast solid rotation (1000 kg/m³, 10 rad/s, 10 Pa s) the walls keep a
  friction torque of 2.5 % of that between a turning and a standing cylinder.
  It is not the friction that makes it: the pressure forces and the shifting
  do not keep the angular momentum exactly, and the walls answer. At 1 rad/s
  and 100 Pa s it is 0.03 %.
- A block of paste slides down a slope 3 % too slowly: the grains of the wall
  hold it back a little through the pressure.
- A wetted share that was full from 20 % on made the block 3 % longer than it
  is, and that much slower.

## Search for patents (2027-01-01)

As the rule in `AGENTS.md` asks; Google Patents and the open web, no legal
clearance.

| Method | Found | What follows |
|---|---|---|
| Layers of particles at an inlet (PO2) | no patent that claims it. Published: Lastiwka, Basa & Quinlan 2009; Federico et al. 2012; Tafuni et al. 2018 | used |
| Implicit viscosity of particles (PO3) | no patent on the implicit viscous step itself. US 8,762,117 B2 (Algoryx) claims a density constraint whose forces a linear system gives, and US 2015/0161810 A1 positions moved by constraints. Published: Litvinov et al. 2010; Zago et al. 2018 (lava, conjugate gradients on a GPU) | no constraint on density or positions is used; the plain viscous operator made implicit |
| Heat between particles and at their free surface (PO4) | no patent on conduction along the pairs or on the heat of a free surface. CN 107798198 B (North China Univ. of Technology, in force): melting ice with packets of photons and water that sticks to it. US 2023/0008334 A1 (E8ight): which cells of polygons a particle hits. Published: Cleary & Monaghan 1999; Brackbill, Kothe & Zemach 1992; Zago et al. 2018 | no packets of photons, no melting; the published sums are used |
| A skin with its own viscosity on the free surface | JP 2018-185743 A, granted (Fujitsu, Daido): particles of the surface get a higher viscosity than those inside | not used: the viscosity follows the temperature and the shear rate of each particle, never its place at the surface |
| Very thick liquids as a volume of fluid in a chamber with walls (PO5) | US 9,135,380 B2 (Sumitomo Rubber, in force), claims read 2027-01-01: a chamber with a turning rotor whose wall has the slip speed α v_t + (1 − α) v_wall with α/(1 − α) from viscosity, wall distance and a slip factor. The volume of fluid and the viscous stress are not claimed | liquids stick to walls here; that slip formula is not used |
| A source inside the mesh as a nozzle (PO5) | no patent that claims it. US 2015/0242545 A1 (pouring without a nozzle model) read. Published: Xia et al. 2018; Angot, Bruneau & Fabrie 1999 | used |
| Slip of a liquid at a wall (D687) | claims read: US 9,135,380 B2 (Sumitomo Rubber) and its family EP 2674885 B1, JP 5564074, KR 102110989, CN 103488862, shown as in force: a slip speed α v_t + (1 − α) v_wall with α/(1 − α) from viscosity, distance and a slip factor. JP 7743747 B2: a slip speed from the volume fractions of several materials. Cai, Li & Bian 2023 publish the first formula for particles | neither is used: the speed at the wall is a fit to the liquid alone, without wall velocity, distance or viscosity, and the friction belongs to the wall. Published: Navier 1823; Silliman & Scriven 1980; Bonet & Lok 1999 |
| Pouring and printing of concrete | papers only | |
