# Step 40: smoothed particle hydrodynamics (L56, D500 to D509)

Status: maintainer go of 2026-12-22 ("add an SPH module with the current
best models but extendable"; "a full SPH and one coupled to finite
volumes"; "CPU and GPU speed are key goals"). **Stages S1 (CPU) and
S2 (GPU) implemented 2026-12-22, S3 (wall torque, restart) and the first
half of S4 (particles of several sizes) 2026-12-23**, [gallery 471](../gallery/particles.md#sph-splashing). The
stages below follow in this order; the finite-volume solver stays the core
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
| Shifting | inside the liquid only; the velocity field is carried against the shift (the particle samples the field), the density is not | Lind et al. 2012; Sun et al. 2017 |
| Free surface | div r < 0.75 d; no tension there, and a drop on its own has no pressure | Lee et al. 2008 |
| Viscosity | `stress` (default with no-slip walls): the stress of both particles from corrected velocity gradients, plus the pair force of what the velocity differs from the gradients; `pairs` (default with slip walls): the force along the pair alone | Randles & Libersky 1996, Bonet & Lok 1999, Fatehi & Manzari 2011; Monaghan & Gingold 1983 |
| Walls | layers of wall particles with the normal and depth of the surface; one-sided Riemann problem along the normal; no-slip by the linear profile through the wall | Zhang, Hu & Adams 2017; Morris et al. 1997 |
| Time | position Verlet, two pair sums per step, (c₀ + v) Δt / h = 0.6 | Zhang, Rezavand & Hu 2020 |
| Several sizes | `[[refine]]`: a particle a third too heavy splits in two, two that are too light merge; h follows the wanted spacing, a pair takes the kernel of its mean h | Yang & Kong 2019; Muta & Ramachandran 2022 |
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

## Stages

| Stage | Content | Checks | Model for the work |
|---|---|---|---|
| S1 | CPU solver, start, tools, particle files | still water, dam break (Martin & Moyce 1952), rotating cylinders | Opus |
| S2 | the same kernels on NVIDIA and AMD GPUs, state on the device | CPU against GPU, particle steps per second | Opus |
| S3 | corrected gradients for wall torque and viscous stress, restart | rotating cylinders within 2 %, a wall jet | Opus |
| S4 | adaptive spacing and a wall model | a gear in an oil bath against measured torque | Opus |
| S5 | two-way coupling with the finite volumes | a drop through the interface, sloshing with air | Opus, highest effort |

No stage has a time estimate yet; S5 is the least certain.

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
