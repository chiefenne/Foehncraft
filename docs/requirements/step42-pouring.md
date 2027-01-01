# Step 42: pouring concrete, honey and other thick liquids (D666)

Status: maintainer request of 2026-12-26 ("pouring concrete, honey and
other materials ... a pouring nozzle (or arrangement of nozzles) and a plate
(or arbitrary surface) to pour onto ... aligned as good as possible with
existing FV, multi-phase tools like VOF and/or Euler-Euler"), planned in six
decisions; go for the stages PO1 to PO6 after the release 2.5.0, started
2027-01-01. **Stages PO1 (#670), PO2 (#666), PO3 (#672) and PO4 (#674)
implemented 2027-01-01**, gallery
[670](../gallery/particles.md#pour-both-solvers),
[666](../gallery/particles.md#sph-nozzles),
[672](../gallery/particles.md#sph-flow-laws) and
[674](../gallery/particles.md#sph-temperature). The later stages (PO7 to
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
| PO5 | volume of fluid: thick jets and drops, nozzles inside the mesh that move | exact and published results | planned |
| PO6 | honey and cement paste on a plate and on an STL surface, both solvers | a viscous pool that spreads (Huppert 1982); the spread of cement paste | planned |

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
  particle case. On a mesh an opening is the set of faces whose centres lie
  in it, and its speed is the flow over the area of those faces, so that the
  volume poured is the integral of the flow on any mesh.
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
- **Refused before anything is written**: what the mesh cannot do yet, that
  is nozzles that move, tilt or stand at different heights, and more than one
  liquid (stage PO5 takes the nozzles into the mesh).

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
| Slip of a liquid at a wall (D687) | claims read: US 9,135,380 B2 (Sumitomo Rubber) and its family EP 2674885 B1, JP 5564074, KR 102110989, CN 103488862, shown as in force: a slip speed α v_t + (1 − α) v_wall with α/(1 − α) from viscosity, distance and a slip factor. JP 7743747 B2: a slip speed from the volume fractions of several materials. Cai, Li & Bian 2023 publish the first formula for particles | neither is used: the speed at the wall is a fit to the liquid alone, without wall velocity, distance or viscosity, and the friction belongs to the wall. Published: Navier 1823; Silliman & Scriven 1980; Bonet & Lok 1999 |
| Pouring and printing of concrete | papers only | |
