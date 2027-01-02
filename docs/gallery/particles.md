# Particles without a mesh

Part of the [Example gallery](../gallery.md): liquids as particles, by smoothed particle hydrodynamics (SPH, L56, [step 40](../requirements/step40-sph.md), crate `foehncraft-sph`). There is no mesh to make: the liquid is filled into shapes, and the particles splash, break up and meet walls that move.

| # | Example | Stage | Feature |
|---|---|---|---|
| 471 | [Liquids that splash: a collapsing column, a drum with three bars, water on a block](#sph-splashing) | S1 to S3 | `sph.run`, `sph.fill`, `[[fill]]`, `[[wall]]`, `omega`, `start = "packed"`, `viscous`, `run.backend` |
| 497 | [Fine particles that move with the bars](#sph-fine-zones) | S4 | `[[refine]]`, `growth` |
| 499a | [A gear churns in an oil bath](#sph-gear) | S4 | `walls = "wall-function"`, `turbulence`, `ramp` |
| 499b | [A drop falls into a pool, particles inside a finite-volume flow](#sph-in-a-flow) | S5 | `[sph]` of a flow case, `forcing`, `blend` |
| 521 | [A disc turns in a housing: the friction of walls that turn](#sph-disc) | S7 | `walls = "wall-function"` on turning walls |
| 553 | [A second measured gear rig: one wheel and a pair of gears](#sph-gear-second-rig) | S7b | two turning `[[wall]]`s with `pivot`, gears with a profile shift from `tools/mesh/spur_gear_stl.py` |
| 556 | [Two fluids as particles: water under air, and a gear in oil and air](#sph-two-fluids) | S8 | `[fluids.<name>]`, `fill.fluid` |
| 571 | [Surface tension: a drop swings, and drops take the contact angle of a wall](#sph-surface-tension) | S9 | `fluid.surface_tension`, `wall.contact_angle`, `contact_hysteresis`, `fill.stretch` |
| 576 | [The same numbers in less time: where the time of a particle run goes](#sph-speed) | S10 | `summary.passes`, `tools/check/sph_speed.py` |
| 580 | [A wave under a heavy gas keeps its height: a reference density for full containers](#sph-reference-density) | S11 | `reference_density`, `start = "shaken"` |
| 596 | [Surface tension against a gas: a drop in air, water on walls, water in a tube](#sph-gas-surface) | S12 | `surface_tension` with `[fluids]`, `contact_angle` |
| 666 | [Nozzles that pour: a falling jet, and a row of nozzles over a plate](#sph-nozzles) | PO2 | `[[nozzle]]`, `array`, `path`, `flow` |
| 670 | [One pour file for particles and for the volume of fluid: syrup out of two nozzles and out of a slot](#pour-both-solvers) | PO1 | `pour.run`, `pour.plan`, `pour.report` |
| 671 | [What a wall feels: push, suction and friction on its parts, the empty spaces, the angular momentum](#sph-wall-loads) | S13 | `sph_loads.csv`, `sph_gaps.csv`, `sph_budget.csv`, `[[wall.part]]`, `[sph.rules]`, `[output] loads`, `gaps`, `[output.budget]` |
| 672 | [A paste with a yield stress: between two cylinders, and a block that slumps to a heap](#sph-flow-laws) | PO3 | `[fluid.rheology]`, `viscous = "implicit"` |
| 674 | [Warm honey stiffens on a cold plate, and oil that heats itself](#sph-temperature) | PO4 | `[energy]`, `[[wall]] temperature`, `shift` |
| 687 | [Thick liquids slide along walls: oil between two cylinders, and a block of paste on a slope](#sph-wall-slip) | WS1 | `[wall.slip]` |
| 679 | [Honey and cement paste, poured onto a plate and over two hills](#pour-honey-paste) | PO6 | `pour.run`, `path`, `[target] shape = "surface"` |
| 695 | [Four liquids in one film: gear oil, honey, molten plastic, thermal paste](#particle-film) | S4 to PO6 | `[[wall]] shape = "stl"`, `omega`, `velocity`, `[[nozzle]]`, `path`, `[fluid.rheology]` |

---

<a id="sph-splashing"></a>
## 471. Liquids that splash: a collapsing column, a drum with three bars, water on a block

<img src="../figures/gallery/sph_drum_with_bars.png" alt="Three round bars on a circle turn in a drum half full of oil, at six times in one second, coloured by the speed of the oil: the bars dive into the still oil, drag a fast wake behind them, open an air pocket and throw drops against the wall" width="800" height="547">

**Three bars in a drum of oil.** `examples/cases/sph/drum_with_bars.toml`:
a drum of 0.2 m, half full of oil (870 kg/m³, 0.03 Pa s); a hub and three
bars turn at 12 rad/s. The 4 738 particles start packed onto the round
walls. The oil sticks to the walls, tears behind the bars and falls back.
`sph.csv` holds the force and the torque on the drum, the hub and each bar.

```sh
cargo build --release -p foehncraft-cli
target/release/foehn call sph.run --input examples/cases/tools/sph_drum_with_bars.json
python3 -m tools.plot.sph drum drum.png output/sph_drum_with_bars
```

There is no measurement of this case; the two cases below check the method.

<img src="../figures/gallery/sph_water_column.png" alt="Left: a water column collapses in a tank at four times, coloured by the pressure; it runs along the floor, hits the wall on the right and climbs it. Right: the front of the water against time runs parallel to and somewhat ahead of the points measured by Martin and Moyce" width="800" height="630">

**A collapsing column, against Martin & Moyce (1952).**
`water_column.toml`, 57.15 mm wide and twice as high, 6 498 particles of
1 mm. The pressure is smooth, also in the corner where the water hits the
wall. The front runs 7 to 21 % ahead of the measurement (the
volume-of-fluid solver: 5 to 17 %, [gallery 317](multiphase.md#vof-dam-break));
the runs know nothing of the friction of the dry floor and of the time the
diaphragm took to open. After 0.6 s 98 % of the energy is left.

<img src="../figures/gallery/sph_rotating_cylinders.png" alt="Oil between a standing outer and a turning inner cylinder: the speed falls in rings from the inner to the outer wall; the velocity of the particles lies on the exact curve; the torques of both walls settle on the exact value" width="800" height="246">

**Rotating cylinders, against the exact solution.**
`rotating_cylinders.toml`, 25 particles across the gap. From 1.2 s on the
torque of the outer wall is 1.8 % below and that of the inner wall 0.4 %
above the exact 4πμΩ r₁² r₂² / (r₂² − r₁²) = 0.419 N m per metre, and the
velocity lies within 0.001 m/s of the exact profile (wall speed 0.5 m/s).
The viscous force comes from corrected velocity gradients
(`viscous = "stress"`, the default with walls that hold the liquid); the
force along the pairs alone left the inner torque 6 % and the velocity up to
0.033 m/s too low.

<img src="../figures/gallery/sph_column_on_block.png" alt="A 3D water column runs along a tank onto a small block at four times, coloured by the speed: the front reaches the block at 4 metres per second, water shoots up and around it, and drops fall back onto the water behind it" width="800" height="529">

**Water on a block, in 3D.** `column_on_block.toml`: the tank of Kleefsman
et al. (2005) with 0.55 m of water and a block, 82 350 particles of 2 cm,
1.2 s in 3 844 steps. No particle is lost. The pressures and forces
measured on the block are not compared yet.

**Speed.** On four cores of a cloud machine (2.1 GHz) the whole 3D run above
does 1.4 million particle steps per second (4 minutes), the 2D cases 2.1 to
2.6 million. A calm flow, whose neighbour lists last longer, is faster: 2.4
million at the start of a run with 384 000 particles (1.5 million with
64-bit pair sums), four times that of one core.

On a Tesla T4 (Google Colab, 2026-12-23, `tools/check/sph_gpu.py`, the first
0.05 s of the 3D column, 32-bit pair sums), with the energies, the extent of
the water and the loads of the CPU run:

| Particles | Steps | Million particle steps per second | Neighbour lists, steps (s) |
|---:|---:|---:|---:|
| 10 500 | 74 | 5.3 | 0.00, 0.14 |
| 82 350 | 147 | 21.1 | 0.05, 0.53 |
| 348 480 | 240 | 25.1 | 0.34, 2.98 |

The largest run is about 18 times as fast there as the whole 3D run on the
four cores above. The two CPU threads of the Colab machine reach 0.27
million.

---

<a id="sph-fine-zones"></a>
## 497. Fine particles that move with the bars

<img src="../figures/gallery/sph_fine_zones.png" alt="Three bars turn in a drum half full of oil, at three times. Above, coloured by the size of the particles: rings of fine particles go with the bars that are in the oil, and grow in steps to the coarse ones around. Below, coloured by the speed of the oil: fast wakes behind the bars" width="800" height="547">

`examples/cases/sph/drum_with_fine_bars.toml` is the drum of
[gallery 471](#sph-splashing) with particles of 0.8 mm at the bars and 2.4 mm
elsewhere. Each `[[refine]]` names a bar, and its fine zone goes with it: a
particle that the zone reaches splits in two, two that it leaves behind merge.
In one second (1.9 turns) 23 052 particles split and 23 748 pairs merge; the volume of
the oil stays to the last digit, and no particle is lost.

| Run | Particles | Torque on the three bars, mean of the second half (N m per metre) |
|---|---:|---:|
| 2.4 mm everywhere | 1 846 | −0.754 (19 % more) |
| 0.8 mm at the bars, 2.4 mm elsewhere | 3 189 at the start, 2 493 at the end | −0.591 (7 % less) |
| 0.8 mm everywhere | 16 774 | −0.633 |

```sh
cargo build --release -p foehncraft-cli
target/release/foehn call sph.run --input examples/cases/tools/sph_drum_with_fine_bars.json
python3 -m tools.plot.sph fine fine.png output/sph_drum_with_fine_bars
```

All particles take the time step of the finest: the run needs the 31 000
steps of the fine one, with a fifth of its particles, and less than half its
time (3.5 against 8 minutes on a busy cloud machine with four cores).

**Checks.** Water at rest with 12 mm particles in one corner and 40 mm ones
around it: the floor carries the weight within 0.1 %, the pressure lies
within 1.4 % (rms) of the hydrostatic one. The rotating cylinders with 1 mm particles at the inner
wall and 2 mm elsewhere give the inner torque of 1 mm particles everywhere
within 0.5 %, with 7 900 instead of 23 600 particles (0.2 s after the start).

---

<a id="sph-gear"></a>
## 499a. A gear churns in an oil bath

<img src="../figures/gallery/sph_gear_in_oil.png" alt="Three cuts through the middle of a gear that turns in a box with oil. After 30 ms the teeth drag a fast layer of oil along and up the side. After 72 and 126 ms a groove is open where the teeth enter the oil; below the gear and on the rising side the oil stays at the teeth and climbs the wall. Below, the torque over two turns: 0.55 N m while the gear speeds up, then between 0.07 and 0.25, below the line of the fit at 0.41" width="1125" height="720">

A spur gear (module 3 mm, 53 teeth, 24 mm wide) turns at 1000 rpm in oil of
45 mm²/s. The case is a measured rig (Changenet & Velex 2008: a housing of
380 x 260 x 100 mm, oil up to half the pitch radius). The particles are 2 mm
large at the gear and 4 mm elsewhere, 71 929 of oil at the start. The picture
is from the first version of the case, a smaller box filled a third of the
gear's height, for which the fit gives about 0.41 N m. The boundary layer on the
ends of the gear is about 1 mm thick, so the wall function gives its stress.

**The torque does not match the measurements yet.** While
the gear comes up to its speed, the teeth fling the oil out of their gaps.
After that a groove stays open where the teeth enter the oil. The check
`tools/check/sph_gear.py` ([recipe 501](../recipes/particles.md#sph-gear-check))
ran the rig with particles of 1 mm at the teeth on a GPU (RTX 2080), for 1 s
at 1000 rpm and 0.5 s at 3000 rpm. Its band is 15 %: **not met, too low at
1000 rpm and too high at 3000 rpm**:

| Speed | Mean torque of the last quarter, 1 mm | Fit of the measured torques | Difference | Hours |
|---|---:|---:|---:|---:|
| 1000 rpm | 0.173 N m | 0.282 N m | −39 % | 1.8 |
| 3000 rpm | 0.918 N m | 0.741 N m | +24 % | 2.6 |
| 1000 rpm, before #644 | 0.240 N m | 0.282 N m | −15 % | 1.6 |
| 3000 rpm, before #644, not settled | 0.532 N m | 0.741 N m | −28 % | 1.9 |
| 1000 rpm, before #638 | 0.166 N m | 0.282 N m | −41 % | 1.5 |
| 1000 rpm, before #625 | 0.125 N m | 0.282 N m | −56 % | 1.2 |
| 3000 rpm, before #625 | 0.406 N m | 0.741 N m | −45 % | 2.0 |

The 15 % before #644 were two errors that cancelled, see below. With 2 mm the
torque is 0.176 N m (−38 %) and 0.813 N m (+10 %).

Two faults of the walls had kept the oil away from the gear
([findings of S6](../requirements/step40-sph.md#findings-of-s6)):

- Every tooth damped the oil as it came nearer, a push that nothing took back
  as it left. Since #625 a wall that passes fast does not damp. A flat (2D)
  gear then has twice the torque with 1 mm, and 1 and 0.5 mm agree.
- The oil beside the flat ends of the gear drained away. Since #638 a wall
  that slides fast holds the liquid. With 2 mm the torque after two turns is
  0.23 N m instead of 0.15, of which the ends give 0.11 (boundary layer
  theory: 0.12 to 0.16).

Before #644 the oil swelled: what fell back kept gaps between its particles,
and after 0.3 s at 3000 rpm it took up twice its volume, while the torque fell
from 1.24 to 0.44 N m. Foam now closes its gaps (D608). The ends of the gear
then held far too much oil, 1.73 N m with 1 mm at 3000 rpm: a thin layer bore
28 kPa of tension, where air would get in. It now bears no more than the
friction of the wall (D611), which leaves too little at 1000 rpm. All forms are
in the [findings of S6](../requirements/step40-sph.md#findings-of-s6). 0.5 mm
has not been run in 3D. The runs have no air; in an earlier comparison air added 12 %
([gallery 556](#sph-two-fluids)). Do not take the loss of a fast gearbox from
this case.

```sh
cargo build --release -p foehncraft-cli
target/release/foehn call sph.run --input examples/cases/tools/sph_gear_in_oil.json
python3 -m tools.plot.sph gear gear.png output/sph_gear_in_oil
```

The two turns take 12 000 steps, about 40 minutes on four cores of a cloud
machine.

---

<a id="sph-in-a-flow"></a>
## 499b. A drop falls into a pool, particles inside a finite-volume flow

<img src="../figures/gallery/sph_drop_into_pool.png" alt="Six pictures of a drop that falls into a pool. The water above the lower dashed line is drawn as particles, coloured by speed, the water below it lies on the mesh; the air around is grey, darker where it is fast. The drop hits, throws up a crown on both sides, opens a crater, and the water that flows back rises as a jet in the middle" width="800" height="904">

`examples/cases/flow/sph_drop_into_pool.toml` computes the air and the calm
water at the bottom as a volume of fluid on a mesh of 60 × 100 cells, and
the water between the two dashed lines, where it splashes, as particles. The
particles push the air, the air presses on them, and water that crosses the
lower line changes from one to the other. The volume of the water stays the
same to the last digits. Crater, crown and jet have the size and the timing
of the run without particles; the crown breaks into drops here and smears
over the cells there.

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/sph_drop_into_pool.toml --out output/sph_drop_into_pool
python3 -m tools.plot.sph pool pool.png output/sph_drop_into_pool
```

The 700 steps take two minutes on one core of a cloud machine.

<img src="../figures/gallery/sph_sloshing.png" alt="Left, the sloshing water as particles coloured by speed, at half a period, when it almost stands still, and at three quarters, when it is fastest near the surface. Right, the height of the first mode over three seconds against the exact cosine: the period is two per cent shorter and the height falls slowly" width="800" height="427">

`sph_sloshing.toml` has all of its liquid as particles, under a gas of a
fifth of its density, and swings in the first mode of a tank. The exact
period of small waves counts both fluids: 1.447 s. The run gives 1.416 s,
2.2 % less; under air it is 1.6 % less (1.164 against 1.183 s). The height
falls by 11 and 7 % per period; the linear theory has no friction.

**What to know.** The lower line lies in calm water, the hardest place for
such a line: the two solvers disturb each other a little there, 0.04 m/s
after 0.24 s, just before the drop, which comes with 2.6 m/s, hits. Put an open side where the
liquid moves on, or some way below a splash
([step 40](../requirements/step40-sph.md#findings-of-s5)).

---

<a id="sph-disc"></a>
## 521. A disc turns in a housing: the friction of walls that turn

<img src="../figures/gallery/sph_disc_in_housing.png" alt="A disc under water in a closed housing, drawn in one plane through the axis: the particles coloured by their speed around the axis, from blue at the axis to red at the rim, and by the pressure; the turning rate of the water, 0.4 of that of the disc in every row; and the torques on the disc and on the housing over two turns, both within the band of 10 % around the measured value." width="800" height="563">

A disc of 0.1 m radius turns at 955 rpm under water in a closed housing,
with a gap of a quarter of the radius to the lid: Re = ω a²/ν = 10⁶. The
boundary layer on the disc is about 1 mm thick, the particles are 6 mm
large, four across the gap. All of the torque is therefore the work of the
wall function. The picture shows the particles of one run turned into one
plane through the axis: the water turns as a whole at 0.4 of the disc's
rate, row by row, and the torques of the disc and of the housing are in
balance at 4 % below the measured one.

On a wall that turns, and under a liquid that turns, the layer cannot grow
as thick as on a flat plate; the wall function takes the stress of the
turning layer where the particle lies beyond it, laminar or turbulent,
whichever is larger ([step 40](../requirements/step40-sph.md#findings-of-s7),
D514).

<img src="../figures/gallery/sph_disc_torques.png" alt="Moment coefficient of the disc against the Reynolds number on logarithmic axes: lines of the exact laminar solutions and of the measurements in a housing, and the four runs as dots on or just below them, 2.0 % below, 1.6 % above, 8.4 % below and 4.2 % below." width="800" height="521">

| Run, 16 particles on the radius | Moment coefficient | Reference | Difference |
|---|---:|---:|---:|
| laminar disc in oil at rest, Re = 10⁴ | 0.0376 | 0.0383, exact (von Kármán 1921) for the swirl of the oil in the run | −2.0 % |
| laminar disc under oil that turns at a third of its rate, Re = 10⁵ | 0.01043 | 0.01026, exact | +1.6 % |
| disc in the housing, thin oil, Re = 10⁵ | 0.00933 | 0.01019, measured (Daily & Nece 1960) | −8.4 % |
| disc in the housing, water, Re = 10⁶ | 0.00536 | 0.00560, measured | −4.2 % |

Before this stage the last two runs gave 0.0077 and 0.0035. With 24
particles on the radius the four runs are 2.1 % below, 3.1 % above, 5.4 %
below and 4.6 % below.

```sh
python3 tools/check/sph_disc.py                  # the four runs, 4 minutes on four cores
python3 tools/check/sph_disc.py --backend cuda   # on an NVIDIA GPU, and against the CPU

cargo build --release -p foehncraft-cli
target/release/foehn call sph.run --input examples/cases/tools/sph_disc_in_housing.json
python3 -m tools.plot.sph disc disc.png output/sph_disc_in_housing 1e6
```

**What to know.** The liquid of a closed housing needs about 40 turns from
rest until the torques of disc and housing are in balance; the case starts
near the balance. With the thin oil the balance lies 8 % low (5 % with 24
particles on the radius): the oil turns
at 0.42 of the disc's rate where about 0.36 is measured, because the fast
layer that runs from the disc along the shroud is thinner than a particle.
The law takes the larger of the laminar and the turbulent stress. A disc
in a liquid at rest stays laminar up to a local Reynolds number of
2.6 · 10⁵; there the law is turbulent from 3.5 · 10⁴ on and gives up to 1.6
times the stress.

---
<a id="sph-gear-second-rig"></a>
## 553. A second measured gear rig: one wheel and a pair of gears

<img src="../figures/gallery/sph_gear_fzg_pair.png" alt="Two meshing gears in a housing, cut through the middle: the smaller pinion on the left and the wheel on the right have each dug a trough into the oil and throw it up their own side wall, the particles coloured by their speed up to 2 m/s; beside it a close-up of the dry mesh of the teeth; below, the loss torque over the time, which rises to 0.1 N m while the gears come up to speed and then stays near 0.07 N m, just under the line of the measured 0.085 N m and inside the grey band of 0.1 N m around it." width="800" height="602">

A pinion of 16 teeth and a wheel of 24 teeth (module 4.5 mm, 14 mm wide)
turn at 10 m/s at their pitch circles in a housing of 268 x 180 x 56 mm,
the wheel at 1739 rpm counter-clockwise. The oil stood 62 mm deep, 3 modules
above the lowest tip of the pinion. This is the no-load loss rig of the FZG
in Munich with its type C gears, as H. Liu describes and measures it
([thesis, TU München 2025](https://mediatum.ub.tum.de/doc/1772121/document.pdf)).
The gears come up to their speed at 40 m/s², in a quarter of a second, and
the 0.345 s after that are averaged, as in the runs of the thesis.

**The torque does not match the rig: it is too high at every speed** (table
below). The two pictures and their torques are from the first runs, before the
walls and the foam were changed (#625, #638, #644).

Each gear throws the oil up its own side of the housing and digs a trough
under itself; the teeth come to the mesh from above and dry. The loss torque
at the shaft of the wheel, the power that both gears lose over the speed of
the wheel, is 0.068 N m in this picture; the rig measured 0.085 N m. The grey band is the
accuracy of its torque sensor, 0.1 N m, which is the band of the check
(D515).

<img src="../figures/gallery/sph_gear_fzg_wheel.png" alt="One gear wheel in the same housing: the oil lies in a trough under the wheel and rises at the right wall, the teeth run just above it; the loss torque over the time stays near 0.02 N m with a short peak once in a turn, above the line of the measured 0.005 N m and inside the grey band." width="800" height="602">

The wheel alone, in oil 44 mm deep: it has dug its trough within the
run-up and then only skims the oil, with 0.023 N m where 0.005 N m is
measured.

With today's solver, on a GPU (RTX 2080):

| Run | Size at the teeth | Loss torque | Measured churning torque | Difference, band 0.1 N m |
|---|---:|---:|---:|---:|
| the wheel, 10 m/s | 2 mm | 0.086 N m | 0.005 N m | +0.081 N m |
| the wheel, 20 m/s | 2 mm | 0.214 N m | 0.040 N m | +0.174 N m |
| the wheel, 20 m/s | 1 mm | 0.249 N m | 0.040 N m | +0.209 N m |
| the wheel, 30 m/s | 2 mm | 0.369 N m | 0.165 N m | +0.204 N m |
| the wheel, 40 m/s | 2 mm | 0.354 N m | 0.215 N m | +0.139 N m |
| the pair, 10 m/s | 2 mm | 0.210 N m | 0.085 N m | +0.125 N m |
| the pair, 20 m/s | 2 mm | 0.618 N m | 0.380 N m | +0.238 N m |
| the pair, 30 m/s | 2 mm | 1.030 N m | 0.620 N m | +0.410 N m |

```sh
python3 tools/check/sph_gear_fzg.py                # NVIDIA GPU: the wheel at 10 to 40 m/s, the pair at 10 to 30 m/s, 1 mm at the teeth
python3 tools/check/sph_gear_fzg.py --backend cpu --size 2 --speeds 10   # coarse, 37 and 72 minutes on four cores

cargo build --release -p foehncraft-cli
target/release/foehn call sph.run --input examples/cases/tools/sph_gear_fzg_pair.json
python3 -m tools.plot.sph fzg pair.png output/sph_gear_fzg_pair
```

**What to know.** Do not take the losses of gears from these cases; they show
where the oil goes. Finer particles do not cure the torque, and the changes to
walls and foam since the first runs raised it three to four times at 10 m/s
([findings of S7b](../requirements/step40-sph.md#findings-of-s7b)). Both gears of the pair are scaled to 98 %, as in the finite volume
runs of the thesis, because real flanks touch and no particle fits between
them; the gap in the mesh is then 0.7 mm. The thesis does not give the
height of the housing and the oil temperature of these runs; 180 mm and
40 degrees are taken. The runs have no air; the measured torque they are
compared with is the loss with oil less the loss of the same gears without
oil.

<a id="sph-two-fluids"></a>
## 556. Two fluids as particles: water under air, and a gear in oil and air

<img src="../figures/gallery/sph_two_layers.png" alt="Left, a closed tank with particles coloured by their pressure: blue in the air of the upper half, then from blue at the surface of the water to red at the bottom, in level bands. Right, the pressure of every particle over the height: the air on a line at zero, the water on the straight line of the hydrostatic pressure up to 2450 Pa." width="1265" height="594">

Until now the particles were one liquid, and where there was none there was
nothing. Now a case names further fluids, and every particle carries its
own:

```toml
[fluid]
density = 1000.0
viscosity = 1.0e-3

[fluids.air]
density = 1.2
viscosity = 1.8e-5

[[fill]]          # the air fills the tank
shape = "box"
lower = [0.0, 0.0, 0.0]
upper = [0.5, 0.5, 0.0]
fluid = "air"

[[fill]]          # the water then takes the lower half
shape = "box"
lower = [0.0, 0.0, 0.0]
upper = [0.5, 0.25, 0.0]
```

A particle of water and one of air meet with the pressure and the velocity
that their densities weigh (Rezavand, Zhang & Hu 2020): the air meets the
water as a wall that moves, the water the air as a free surface under its
pressure. All fluids have the speed of sound of the run, so the air costs no
smaller time step. The first picture is water under air after 2 s at rest:
the pressure is the hydrostatic one within 0.33 % of that at the bottom, the
fastest particle has 15 mm/s, and the tank carries the weight of both within
0.06 %. With oil of 900 kg/m³ above the water it is 0.96 %.

<img src="../figures/gallery/sph_sloshing_under_air.png" alt="Left, two pictures of a closed tank 1 m wide, half water and half air, all particles coloured by their speed: at 0.30 s the water flows to the right below the level surface and the air back above it, both red at the surface; at 0.60 s the surface is tilted and nearly all is at rest. Right, the height of the first sloshing mode over 3 s: the particles follow the cosine of the linear theory, a little faster, and reach 27 of 30 mm after one period." width="1320" height="704">

Water sloshes in the same way under air: the tilted surface swings with a
period of 1.167 s, where the linear theory of two fluids has 1.183 s, and
after one period the wave has 88 % of its height. The water alone, with
nothing above it, has 89 %.

<img src="../figures/gallery/sph_gear_in_oil_and_air.png" alt="Left, the gear in its housing after two turns, cut in the middle of its width, all particles coloured by their speed: the oil, drawn with a dark rim, lies in the lower part with a trough under the gear and a sheet that the teeth throw up on the right; the air above goes around with the gear, red at the teeth and blue far from them, with a plume to the upper left. Right, a close view where the teeth enter the oil: brown particles of oil, blue particles of air and grey ones of the teeth, with a film of air between the teeth and the oil. Below, the torque on the gear over 0.135 s for oil and air as particles and for oil alone: both rise to 0.5 N m while the gear comes up to speed and fall to 0.1 to 0.15 N m in the second turn." width="1125" height="846">

The gear of [gallery 499a](#sph-gear), with the rest of its housing full of
air: 219 000 particles instead of 72 000. The air goes around with the gear,
the teeth take a film of it down into the oil, and the oil that they throw
off flies through air. Over the second turn the gear has a torque of
0.171 N m with the air and of 0.152 N m with the oil alone, 12 % more: two
turns after the start both still fall, the one with air more evenly. No
particle is lost; the run takes 107 minutes on four cores, 40 without the
air.


| Check (`tools/check/sph_fluids.py`) | Result | Band |
|---|---:|---:|
| two layers at rest, water under air: pressure | 0.33 % | 2 % |
| two layers at rest, water under oil: pressure | 0.96 % | 2 % |
| the tank carries the weight of both | within 0.12 % | 3 % |
| sloshing under air: period | 1.4 % short | 3 % |
| sloshing under air: height after one period | 88 % | at least 85 % |
| sloshing under a gas of 200 kg/m³: period | 1.7 % short | 3 % |
| the gear in oil with air, 2 mm at the teeth: torque of the second turn against the run without air (`--gear 0.135`) | 12 % more | 15 % |
| the same: particles lost | 0 | 0 |

```sh
python3 tools/check/sph_fluids.py                 # layers and sloshing, 2 minutes on four cores
python3 tools/check/sph_fluids.py --gear 0.135    # and two turns of the gear with and without air, 2.5 hours
python3 tools/check/sph_fluids.py --backend cuda  # on an NVIDIA GPU, and against the CPU

cargo build --release -p foehncraft-cli
target/release/foehn call sph.run --input examples/cases/tools/sph_two_layers.json
python3 -m tools.plot.sph layers layers.png output/sph_two_layers
target/release/foehn call sph.run --input examples/cases/tools/sph_sloshing_two_fluids.json
python3 -m tools.plot.sph wave wave.png output/sph_sloshing_two_fluids
python3 -m tools.plot.sph air gear.png target/sph-gear/cpu-2mm-1000rpm-0.135s-air target/sph-gear/cpu-2mm-1000rpm-0.135s
```

**What to know.** A gas lies on top of the liquid. The pressure of a gas
must stay below about a tenth of its ρ c₀², or its particles are hurled
about and the run stops (`SPH003`): air under a column of water, or a closed
container with a start pressure, needs a larger `max_speed`. A gas bears no
tension: where it is stretched it leaves a gap. With one speed of sound for
all, the air is softer than real air (7 times in the gear case). Air that a
body traps against the liquid is squeezed out much faster than the body
moves, in nature by up to the square root of the ratio of the densities (27
for oil and air): in the two turns of the gear single particles reach
49 m/s, six times the speed of the teeth, where the run has a speed of
sound of 130 m/s. A particle that reaches it stops the run (`SPH003`), and
a larger `max_speed` raises their speed with it. A second fluid of similar
weight costs the waves height: under a gas of 200 kg/m³ the
sloshing wave keeps 72 % over a period, where it keeps 85 % with the gas as
finite volumes ([gallery 499b](#sph-in-a-flow)); that is the work of a later
stage ([step 40](../requirements/step40-sph.md#findings-of-s8)). The fluids
do not mix and have no surface tension between them (it acts at the free
surface of one liquid, [gallery 571](#sph-surface-tension)), and particles
inside a finite-volume flow stay one fluid. No GPU has run several fluids
yet.

---

<a id="sph-surface-tension"></a>
## 571. Surface tension: a drop swings, and drops take the contact angle of a wall

<img src="../figures/gallery/sph_drop_swings.png" alt="Above, three pictures of a drop of water of 1 mm radius as particles, coloured by their pressure, with the circle of the drop at rest as a dashed line: after 2.5 ms the drop is longest along x, with 80 Pa in yellow at its two ends and 60 Pa in blue-green above and below; after 4.8 ms it is round again and all green at 70 Pa; after 7.3 ms it is highest, yellow above and below. Below, how long the drop is over 20 ms: the points of the disc and of a ball follow damped cosines, the disc with a period of 9.63 ms beside the exact 9.56 ms, the ball with 8.84 ms beside 8.31 ms." width="800" height="486">

A liquid of particles now has a surface tension: one key, `surface_tension`
of the `[fluid]` (N/m), against the gas beyond its free surface.

```toml
[sph]
dimension = 2
spacing = 2.5e-5
start = "packed"          # relaxed particles: a surface in steps has no curvature

[fluid]
density = 1000.0
viscosity = 1.0e-3
surface_tension = 0.072

[[fill]]                  # a drop of 1 mm radius
shape = "cylinder"
center = [0.0, 0.0, 0.0]
axis = [0.0, 0.0, 1.0]
radius = 0.001
stretch = [33.0, -33.0, 0.0]   # rates of strain at the start (1/s): it swings
```

The surface tension acts as a pressure on the free surface, the tension
times the curvature (continuum surface force, Brackbill, Kothe & Zemach
1992; with particles Morris 2000): every particle near the surface is
pushed inward by what its kernel lacks, times the curvature that the first
row of particles has there. In the first picture a drop of water in no
gravity, stretched at the start, swings between long and high. Where it is
more curved the pressure is higher, and that drives it back. A drop at rest
has 71.3 Pa inside, where γ/R = 72.0 Pa. The period of the first two swings
is 9.63 ms with 40 particles over the radius, 0.8 % longer than that of
Rayleigh (1879) for a small swing; a ball of the same size with 10
particles over the radius has 8.84 ms where 8.31 ms are exact, 6.4 % more.
The force acts in a layer under the surface, as if the drop were half a
particle larger, so the period comes down with the size of the particles:

| Particles over the radius | 10 | 16 | 20 | 32 | 40 |
|---|---:|---:|---:|---:|---:|
| disc (2D), period | +5.1 % |  | +4.1 % |  | +0.8 % |
| ball (3D), period | +6.4 % | +5.8 % |  | +2.5 % |  |

<img src="../figures/gallery/sph_drop_on_wall.png" alt="Three drops on a grey wall as particles, each coloured by its pressure, with the exact cap as a black line: on a wall of 60 degrees a wide flat cap in green at 46 Pa, on a wall of 90 degrees half a disc in orange at 70 Pa, on a wall of 120 degrees a nearly round drop in dark red at 92 Pa. The particles fill the black lines; the angles found are 60.8, 87.3 and 122.5 degrees." width="800" height="212">

A wall has a contact angle, the angle at which the free surface meets it,
measured through the liquid:

```toml
[[wall]]
name = "floor"
shape = "box"
lower = [-0.0035, -0.0012, 0.0]
upper = [0.0035, 0.0, 0.0]
contact_angle = 120        # degrees; below 90 the liquid wets the wall
contact_hysteresis = 5     # the edge moves forward above 125 and back below 115
```

In the row of particles on the wall the surface takes the direction of that
angle (Brackbill et al. 1992; Breinlinger et al. 2013). The three drops of
the second picture were set down as half a disc on walls of 60°, 90° and
120°, in no gravity: the first spreads, the last draws itself together, and
each comes to rest as the part of a circle that meets the wall at its angle
within 3°, with the pressure of that circle inside. `contact_hysteresis`
is what holds a drop in its place, as the roughness of a real wall does.

<img src="../figures/gallery/sph_drop_on_wall_3d.png" alt="Two drops in 3D on a grey wall, a slice through the middle with the particles coloured by their pressure and the exact cap as a black line: on a wall of 60 degrees a flat cap in yellow-green at 101 Pa, on a wall of 120 degrees a nearly round drop in dark red at 172 Pa. The angles found are 62.1 and 122.6 degrees." width="800" height="318">

The same in 3D, half a ball of 8 756 particles (16 over the radius) after
20 ms: 62.1° and 122.6°, with 101 Pa and 172 Pa inside where the exact caps
have 97 Pa and 170 Pa.

| Check (`tools/check/sph_tension.py`) | Result | Band |
|---|---:|---:|
| drop at rest, 2D, 40 particles over the radius: pressure inside | −1.0 % | 3 % |
| the same: fastest particle, of √(γ/(ρ R)) | 1.1 % | 5 % |
| drop at rest, 3D, 10 over the radius: pressure inside | −1.6 % | 5 % |
| the same: fastest particle | 13.5 % | 20 % |
| drop swings, 2D: period of the first two swings | +0.8 % | 2 % |
| drop swings, 3D: period | +6.4 % | 8 % |
| drop on a wall, 2D, 60°, 90°, 120°: angle | +0.8°, −2.7°, +2.5° | 5° |
| the same: pressure inside against the exact cap | +1.4 %, −2.9 %, +0.7 % | 5 % |
| the same, 60° and 120°: load on the wall, of the pull of the surface at the edge (exact 0) | 5 %, 13 % | 20 % |
| drop on a wall, 3D, 60°, 120°: angle | +2.1°, +2.6° | 5° |
| the same: pressure inside against the exact cap | +3.9 %, +1.0 % | 6 % |
| particles lost, all runs | 0 | 0 |

```sh
python3 tools/check/sph_tension.py                 # all of it, 5 minutes on four cores
python3 tools/check/sph_tension.py --backend cuda  # on an NVIDIA GPU, and against the CPU

cargo build --release -p foehncraft-cli
target/release/foehn call sph.run --input examples/cases/tools/sph_drop_swings.json
target/release/foehn call sph.run --input examples/cases/tools/sph_drop_swings_3d.json
python3 -m tools.plot.sph swing swing.png output/sph_drop_swings output/sph_drop_swings_3d
target/release/foehn call sph.run --input examples/cases/tools/sph_drop_on_wall.json
python3 -m tools.plot.sph wetting wall.png 120=output/sph_drop_on_wall
```

**What to know.** The surface tension goes with one liquid and its free
surface: a case with `[fluids]`, and particles inside a finite-volume flow,
are refused with it (a drop of water in air as particles has 15 to 50 % too
much pressure). The period and the angle are right to the first order of
the spacing: take 20 particles over the radius of a drop for 4 %, 40 for
1 %. The forces of the surface on a drop add up to zero only within about
1 %, so a free drop in no gravity wanders, some mm/s after 40 ms; gravity
or a wall with a hysteresis hold it. A drop on a wall needs viscosity,
μ/√(ρ γ Δx) of 0.2 or more: the cases have a liquid 50 times as viscous as
water, and a drop of water on a wall breaks up at this size of the
particles. On walls of 75° to 90° single particles leave the edge after 0.1
to 0.25 s. A surface that is hollow as seen from the liquid, as the
meniscus in a tube, is not formed, so there is no capillary rise. The load
on the wall under a drop holds the pull of the surface at the edge of the
drop to within 0.3 of it. No GPU has run the surface tension yet
([step 40](../requirements/step40-sph.md#findings-of-s9)).

<a id="sph-speed"></a>
## 576. The same numbers in less time: where the time of a particle run goes

<img src="../figures/gallery/sph_search_bins.png" alt="Above left, the teeth of the gear in the oil after 2 ms as particles coloured by their size, the walls of the gear in grey above them: red particles of 1 mm between and below the teeth, dark red ones of 1.5 mm in a band under them, then orange ones of 2 mm, green ones of 2.5 mm and light blue ones of 3 mm at the bottom; a black square marks the search cells of one particle. Above right, that square enlarged: three by three search cells with heavy lines, each cut into three by three bins with thin lines, a cross at one red particle and a dashed circle around it for its reach; four bins around it have a heavy outline and their particles in full colour, they are the bins whose particles are compared, the bins of a block of four by four around them have dotted outlines and are still tested, all others are veiled in white and left out now; the legend counts over the three layers of cells: compared 25 of 729, still tested 64 of 729, left out now 665 of 729. Below, two bars of the seconds of 355 steps with 427,808 particles on the CPU threads: before 156.1 s, of which 55.1 s in orange for the neighbour lists; now 115.9 s, of which 18.2 s for the lists; the blue part, the pair sums and the rest, is nearly the same." width="800" height="550">

A run of particles now says where its time went. The last lines of
`sph.run`, for the gear of [example 499a](#sph-gear) with particles of 1 mm
at its teeth and 4 mm far from them, on four cores:

```
6336 particles split, 6039 pairs merged
time of the steps: velocity slopes 33 %, forces 30 %, densities 20 %, moves 2 %, lists 15 %, split and merge 1 %
```

The seconds are in `result.json` (`summary.passes`). Before this change the
lists took 35 % of the steps: with particles of several sizes the search for
the neighbours was the largest single cost, and it grows with every finer
size.

**Why the lists cost.** The cells of the search have the size of the
coarsest particles, so each is cut into bins for the fine ones: 3 × 3 × 3
with 1 mm at the teeth, 4 × 4 × 4 with 0.5 mm. Every particle went through
all bins of its 27 cells, 729 of them, once for the liquid and once for the
walls, and tested the distance to each bin with the reach of the largest
particle in it. Now a bin that lies farther off in one direction than the
particle and the largest particle of the run can reach is left out before
that test, and so is a cell without particles: of the 729 bins around the
particle of the picture, 64 are still tested and 25 hold particles that
are compared. The bins that remain
are tested as before, in the same order, so the lists are the same entry
for entry.

**The loads with the forces.** Every fourth step the loads on the walls
were summed in a pass of their own, over the same pairs as the forces. Now
that step takes both from one pass.

Both changes keep every bit of a run. The check runs the solver before and
after on the same machine and compares the files byte by byte
(`python3 tools/check/sph_speed.py --before REF --backend cpu`, cloud, four
cores, 2026-12-26: ALL 9 STEPS PASSED):

| The first 355 steps of the gear, 1 mm at the teeth (190,130 particles of oil, 237,678 of the walls) | Before | Now |
|---|---:|---:|
| the steps | 156.1 s | 115.9 s |
| of them the 89 neighbour lists, with the splitting and merging | 55.1 s | 18.2 s |
| of them the pair sums (velocity slopes, forces and loads, densities) | 98.4 s | 95.2 s |
| million particle steps per second | 0.43 | 0.58 |
| monitor file (21 rows) and restart file | | the same byte by byte |
| times as fast (the check asks for more than 1.15) | | 1.35 |

```sh
python3 tools/check/sph_speed.py --before REF                # NVIDIA GPU: before against now
python3 tools/check/sph_speed.py --before REF --backend cpu  # the CPU threads, 40 minutes with the two builds
python3 tools/check/sph_speed.py --backend cpu --size 2      # the tests and where the time goes, 2 mm at the teeth

python3 -m tools.plot.sph search search.png target/sph-speed/gear-1-mm-now target/sph-speed/gear-1-mm-before
```

**What to know.** The gain is that of runs with particles of several
sizes whose search cells are cut into bins: with 2 mm at the teeth and 4 mm
far from them there are none, and the run gains only the pass of the loads
(3 to 5 % of the pair sums). No GPU has run the check yet; on a GPU the split of the time is an
estimate from one step of 16. The stage was planned as a time step of its
own for every size. That was measured first and not built: on the gear 62
to 69 % of the particles are of the finest size (80 % with 0.5 mm), so it
could save a quarter of the work at best, an eighth with 0.5 mm, and its
results differ from those of one time step. The start of a run, with the
packing of the particles, is as slow as before, 4.5 minutes here, and is
repeated when a run goes on from a restart file
([step 40](../requirements/step40-sph.md#findings-of-s10),
[recipe 576](../recipes/particles.md#sph-speed)).

<a id="sph-reference-density"></a>
## 580. A wave under a heavy gas keeps its height: a reference density for full containers

<img src="../figures/gallery/sph_sloshing_heavy_gas.png" alt="Left, two pictures of a closed tank 1 m wide and high at 0.72 s, half a period of the wave, as particles coloured by the pressure they carry from 0 to 6000 Pa, with a black line along the surface of the water, which stands a little higher at the right wall. Above, without a reference density: the gas over the water goes from dark blue at the lid to nearly black at the water, where it lies on the water with 930 Pa; the water goes from light blue through green, yellow and orange to red at the bottom, near 6000 Pa. Below, over the reference density of 200 kg/m3: the gas is one even blue, it lies on the water with 95 Pa, and the water goes from dark blue through light blue and green to yellow at the bottom, near 4000 Pa. Right, the height of the first mode in millimetres over 3 s for a gas of 200 kg/m3: the black cosine of the linear theory with the period 1.447 s between plus and minus 30 mm; grey squares without a reference density, which come back to 22 mm after one period, 72 %; orange triangles with the reference density from a lattice start, 84 %; blue circles with the reference density from a shaken start, 88 %, which pass above a short red line at 85 % of the height of the start." width="800" height="440">

Water sloshes in a closed tank under a gas a fifth as heavy, as in a tank
under high pressure, both as particles. In
[example 556](#sph-two-fluids) this wave lost 28 % of its height in one
period, where the same wave under air lost 12 %. Two keys now keep it
(`examples/cases/sph/sloshing_heavy_gas.toml`):

```toml
[sph]
start = "shaken"            # no rows of particles at the start
reference_density = 200.0   # the density of the lightest fluid

[fluid]
pressure = 100.0            # the start pressure of the full tank (Pa)
```

**The reference density.** The gas presses on the water with its own
weight, 930 Pa here, and its particles slide along those of the water at
that pressure. The force on a particle is its pressure over its density
times what the kernel sum of its neighbours lacks of zero, and particles
that slide past each other change their neighbours all the time: the
higher the pressure where two fluids shear, the more of the motion is
lost. With `reference_density` the pressure of the particles counts from
the weight of a fluid of that density. Every fluid then feels only its
weight less that of the reference: the gas none at all, the water four
fifths of its own. The gas lies on the water with the start pressure of
the tank, 95 Pa in the picture, and each half period costs the wave 4.2 %
of its height instead of 7.4 %.

Nothing else changes for the user: the particle files hold the whole
pressure, with the weight of the reference, and the walls carry the whole
weight.

<img src="../figures/gallery/sph_shaken_start.png" alt="Above, the particles of water in blue and of the gas in orange in a window 24 cm wide and 12 cm high around the surface between them at the start. Left with start = lattice: straight rows and columns, the surface a staircase of one particle. Right with start = shaken: the particles lie evenly but in no rows, the surface is slightly wavy. Below, the height of the wave at its turning points over that of the start, on a logarithmic axis from 0.6 to 1.0, over two periods, with a red line at 85 %. Blue circles, reference density and shaken start: 0.92 after half a period, 0.88 after one, 0.84, 0.81; legend: 8 % lost in the first half period, 4.2 % in each later one. Orange triangles, reference density and lattice start: 0.87, 0.84, 0.81, 0.77; 13 % and 4.2 %. Grey squares, no reference density and lattice start: 0.78, 0.73, 0.67, 0.62; 22 % and 7.4 %." width="800" height="501">

**The shaken start.** The first half period costs more than any later one:
13 % from a lattice start where a later one costs 4.2 %. At the start the
particles lie in the rows of the lattice, and the first shear along the
surface has to break them. `start = "packed"` does not help in a full box:
there the lattice is at rest under the packing and stays as it is.
`start = "shaken"` moves every particle off the lattice by up to a fifth of
its spacing, the same way in every run, and packs them then. The first
half period then costs 8 %.

| Water under a gas of 200 kg/m³, 100 particles on the width of 1 m | Height after one period | Period against the linear theory (1.447 s) |
|---|---:|---:|
| as in example 556 | 72.5 % | −1.7 % |
| with `reference_density = 200.0` | 84.2 % | −1.5 % |
| and with `start = "shaken"` | 87.6 % (band: at least 85 %) | −1.0 % |
| the same under air (`reference_density = 1.2`) | 91.4 % | −0.7 % |

With 50, 100 and 200 particles on the width the wave keeps 87.8, 87.6 and
88.6 %, and its period is 1.9, 1.0 and 0.5 % short of the theory. At rest
for 2 s, water under oil over the density of the oil has the whole
hydrostatic pressure within 0.02 % of that at the bottom (rms) and loads
the tank with the weight of both within 0.4 %; a tank full of water over
its own density, in which no particle has any weight, has it within
0.00 % and 0.5 % (`python3 tools/check/sph_reference.py`, cloud, four
cores, 2026-12-26: ALL 10 STEPS PASSED).

```sh
python3 tools/check/sph_reference.py                  # the CPU threads, 7 minutes with the build
python3 tools/check/sph_reference.py --backend cuda   # an NVIDIA GPU, and against the CPU

target/release/foehn call sph.run --input examples/cases/tools/sph_sloshing_heavy_gas.json
python3 -m tools.plot.sph heavy wave.png output/sph_sloshing_heavy_gas
```

**What to know.** A reference density is for a container that is full of
fluids: with a free surface the run is refused, as with a surface tension
and for particles inside a finite-volume flow. The fluid at the reference
density has no weight that keeps it under pressure, so the case needs a
start pressure (`[fluid] pressure`; 100 Pa will do, 300 Pa cost three
points of the height) unless that fluid is a gas, which bears no tension.
The band of 85 % is met with both keys, not with the reference density
alone (84.2 %). The wave still loses 8 % in its first half period and 4 %
in each later one. The weight of the reference reaches the walls through
the pair sums: within 0.5 % in these runs, 1.6 % in a cube with 20
particles on its side. It is not checked with fine zones (`[[refine]]`),
and no GPU has run it yet
([step 40](../requirements/step40-sph.md#findings-of-s11),
[recipe 580](../recipes/particles.md#sph-reference-density)).

<a id="sph-gas-surface"></a>
## 596. Surface tension against a gas: a drop in air, water on walls, water in a tube

<img src="../figures/gallery/sph_surface_in_air.png" alt="Six pictures of water and air as particles, the air pale blue, the walls grey, the water coloured by its pressure over that of the air. Top row, three drops on a floor: asked for 60 degrees a flat cap, orange, about 40 Pa over the air, with a black circle through its surface that meets the floor at 66 degrees at 40 ms; asked for 90 degrees a half disc, darker, about 70 Pa, 91 degrees; asked for 120 degrees a drop that stands on less than its width, dark red, about 90 Pa, 111 degrees. Bottom row, the water in a narrow channel of 2 mm under air: asked for 60 degrees a hollow surface, the water light blue, some 30 Pa below the air, 62 degrees; asked for 90 degrees a flat surface, green, no difference, 88 degrees; asked for 120 degrees a domed surface, red, some 36 Pa over the air, 114 degrees. Particles at the edges of the surfaces have noisy pressures." width="800" height="660">

Water and air, both as particles, with the surface tension between them
([`surface_tension`](../cases/sph.md#particle-case-file-keys) with
`[fluids]`). In [example 571](#sph-surface-tension) the surface tension acted
on the free surface of one liquid; here it acts where two fluids of
particles meet, in a form that keeps the momentum: what one particle takes,
its neighbour gives.

```toml
[fluid]
surface_tension = 0.072      # N/m, against the gas
pressure = 100.0             # the start pressure of a closed tank (Pa)

[fluids.air]
density = 1.2
viscosity = 1.8e-5

[[wall]]
contact_angle = 60           # degrees, through the water
```

**The pressure in a drop.** A drop of 1 mm radius at rest in air has
76.4 Pa more inside than outside with 20 particles over its radius and
73.6 Pa with 40, where Laplace's law gives 72 Pa. Set swinging, it takes
9.46 ms per period where the exact solution for the two fluids gives
9.60 ms.

<img src="../figures/gallery/sph_drop_swings_in_air.png" alt="Above, three times of a water drop of 1 mm radius swinging in air, the water coloured by pressure from 36 to 108 Pa, the air pale blue, a dashed circle for the drop at rest: stretched sideways at 2.5 ms, round at 4.5 ms, stretched upward at 7 ms. The pressure inside is about 80 Pa, and the particles at the surface are noisy, red, blue and black. Below, the shape of the drop over 20 ms, blue points and a fitted line, falling a little from swing to swing, with dotted lines at the whole periods of the exact solution, 9.59 ms; the period of the particles is 9.46 ms." width="800" height="487">

**Walls.** A wall takes its contact angle, through the water. After 40 ms,
the angle of the circle through the surface is (mean of the last 10 ms):

| Contact angle asked | 45° | 60° | 90° | 120° | 135° |
|---|---:|---:|---:|---:|---:|
| Drop on a flat wall | 42.6° | 64.7° | 91.0° | 110.7° | 122.3° |
| Water in a channel of 2 mm | | 62.6° | 89.7° | 115.2° | |
| Water over the air there, exact −36, 0 and +36 Pa | | −30.9 Pa | 3.1 Pa | 36.3 Pa | |

The band of the check is 10 degrees. 45 and 135 degrees were run after the
pull at the contact line was fixed, to check the fix at angles it was not
chosen on: 135 degrees comes out 13 degrees short, so angles above 120
degrees are not to be trusted.

**What to know.** Checked in 2D with water and air. The pressure of single
particles at the surface is noisy, and at the surface of a swinging drop
some particles move at up to 0.25 m/s where the drop itself moves at
0.03 m/s. The drop's swing dies about four times as fast as the viscosity
of water alone would make it. A closed container with a wetting wall needs a
start pressure and `sph.max_speed` high enough that it hardly squeezes the
air (here 100 Pa and 4 m/s). The pull at the contact line is corrected for
the angle in a way that was chosen on these runs
([step 40](../requirements/step40-sph.md#findings-of-s12),
[recipe 596](../recipes/particles.md#sph-gas-surface)).

```sh
python3 tools/check/sph_gas_surface.py                  # the CPU threads, 20 minutes on 4 cores
python3 tools/check/sph_gas_surface.py --backend cuda   # an NVIDIA GPU, and against the CPU

target/release/foehn call sph.run --input examples/cases/tools/sph_drop_on_wall_in_air.json
python3 -m tools.plot.sph contact walls.png 60=RUN 90=RUN 120=RUN 60=RUN 90=RUN 120=RUN
```

---

<a id="sph-nozzles"></a>
## 666. Nozzles that pour: a falling jet, and a row of nozzles over a plate

<img src="../figures/gallery/sph_pour_row_on_plate.png" alt="Three grey round nozzles in a row pour a thick syrup, drawn as particles coloured by their height, onto a light grey plate at four times. At 0.4 s three short strands lie behind three red streams. At 0.9 s the strands reach along the plate and the liquid piles up to 8 mm where the nozzles turn. At 1.5 s the first strands have run together into one sheet 3 mm high, and the nozzles lay three new strands on their way back. At 2.2 s the flow has stopped, the new strands touch each other, and no liquid has reached the edge of the plate" width="800" height="443">

**A row of nozzles on a path.** `examples/cases/sph/pour_row_on_plate.toml`:
three round openings of 10 mm, 25 mm apart, pour a thick syrup
(1400 kg/m³, 5 Pa s) onto a plate 40 mm below. They move along the plate at
0.25 m/s, to the side, and back. Each gives 30 g/s, with a soft start and a
soft stop:

```toml
[[nozzle]]
name = "arm"
diameter = 0.01
along = [0.0, 1.0, 0.0]     # the row lies across the way
array = { kind = "row", count = 3, pitch = 0.025 }
path = [[0.0, 0.0, 0.0, 0.04], [0.8, 0.2, 0.0, 0.04], [1.0, 0.2, 0.08, 0.04], [1.8, 0.0, 0.08, 0.04]]
flow = [[0.0, 0.0], [0.05, 0.03], [1.75, 0.03], [1.8, 0.0]]
```

The strands run together behind the nozzles into a sheet about 3 mm high.
Of the 157.50 g asked for 157.25 g were poured, less than a layer of
particles away (0.67 g); all of it lies on the plate, which bears 1.562 N
where the liquid weighs 1.543 N (+1.3 %, band 3 %). Particles of 2 mm, 14 340
at the end, 200 s on 4 cores while a second program ran.
There is no measurement of this case.

<img src="../figures/gallery/sph_falling_jet.png" alt="Left, a slice through a jet of water that falls out of a round nozzle of 10 mm, as particles coloured by their speed from blue at the opening over green to red 100 mm below; grey particles above the opening are the liquid still in the nozzle; the jet gets thinner on its way down and its edge follows a black line. Middle, the speed against the way down: red points a little below the black line of free fall near the opening and on it further down, from 0.5 to 1.5 m/s. Right, the diameter against the way down: blue points lie above the black line of the free jet over the first 30 mm and about it further down, from 10 to 6 mm." width="800" height="431">

**A falling jet, against free fall.** `falling_jet.toml`: water leaves an
opening of 10 mm at 0.5 m/s and falls 100 mm, where it leaves the domain.
Without friction the speed is √(u₀² + 2 g z) and the cross section the flow
over that speed.

| | Particles of 1 mm | Band of the check |
|---|---:|---:|
| Mass poured, of 11.781 g asked for | 11.771 g | one layer, 0.079 g |
| Mass in the jet and gone through the bottom | 11.771 g | one layer |
| Speed at 30 to 90 mm, farthest from free fall | −1.1 % | 3 % |
| Cross section there | +6.6 % | 8 % |
| Flow through a slice there | −1.2 % | 3 % |

Over the first three diameters the jet is slower and wider than the formula.
The liquid that starts to draw in is under suction and holds back what
falls; the formula leaves that out.

**How it works.** In each nozzle stands a plug of particles that moves with
the given flow. A layer that passes the opening is free from there on, and a
new one joins behind (Lastiwka, Basa & Quinlan 2009; Federico et al. 2012).
So the mass is exact to a layer, whatever the size of the particles.

**What to know.** Flow laws with a yield stress, as concrete has, are in
[gallery 672](#sph-flow-laws), the temperature in [gallery 674](#sph-temperature)
([step 42](../requirements/step42-pouring.md),
[recipe 666](../recipes/particles.md#sph-nozzles)). The kernels for graphics
cards have run on CPU threads only.

```sh
python3 tools/check/sph_nozzles.py                  # the CPU threads, 3 minutes on 4 cores
python3 tools/check/sph_nozzles.py --backend cuda   # an NVIDIA GPU, and against the CPU

target/release/foehn call sph.run --input examples/cases/tools/sph_pour_row_on_plate.json
python3 -m tools.plot.sph pour pour.png output/sph_pour_row_on_plate
target/release/foehn call sph.run --input examples/cases/tools/sph_falling_jet.json
python3 -m tools.plot.sph jet jet.png output/sph_falling_jet
```

---

<a id="sph-wall-loads"></a>
## 671. What a wall feels: push, suction and friction on its parts, the empty spaces, the angular momentum

<img src="../figures/gallery/sph_wall_shares.png" alt="Left, a drum with a hub and three bars that turn in water, after 0.4 s: the particles of the water coloured by pressure from dark blue at zero over green and yellow to red at 900 Pa at the bottom of the drum; wall particles with liquid beside them have black rims and the colour of the pressure they feel, dry ones are grey. Right above, the torque on the first bar over the time in its shares: the push on the faces that lead, a red line, falls to -0.6 N m per metre when the bar enters the water at 0.14 s and carries nearly all of the thin grey line of the whole load; the push on the faces that trail and slide, the friction in green and the suction in blue stay near zero. Right below, the wetted share of the inner and the outer half of the bar for the faces that lead, trail and slide: the leading faces are wet to between 0.6 and 1, the trailing faces mostly dry." width="800" height="486">

A torque says how much a wall is loaded, not where and how. Every particle
run now writes three more tables, and none of them changes a bit of the
solution:

- `sph_loads.csv` splits the load of every `[[wall]]` into **push** (the
  liquid presses on the wall), **suction** (it pulls at the wall),
  **friction** and the pull of the **surface tension**, as force and as
  torque about the pivot of the wall. The shares come for the faces that
  **lead** (they move into the liquid), that **trail** and that **slide**
  along themselves, and for every part named with `[[wall.part]]`. With each
  goes its area and its **wetted share**. The shares add up to the columns
  of `sph.csv`.
- `sph_gaps.csv` counts the **empty spaces**: those open to the air around
  the liquid and those that liquid and walls close off, with their volumes.
- `sph_budget.csv` is the **angular momentum budget** of the liquid: its
  rate of change, the torques of the walls and of the weight, and the rest
  that none of them gave.

The picture above is the drum of [example 471](#sph-splashing) with the
first bar cut into an inner and an outer half. Over the second half of the
run the bar feels −0.406 N m/m: −0.384 of push, nearly all of it on the
faces that lead, −0.022 of friction and −0.00003 of suction. The faces that
trail are mostly dry. A wall of the particle liquid feels next to no
suction; whether real water would hold on to the trailing face is the
question of the [plan of S13 to S16](../requirements/step40-sph.md#plan-of-s13-to-s16),
and these tables are its tool.

<img src="../figures/gallery/sph_empty_spaces.png" alt="Above, three times of a closed tank with a wall of water between two air spaces, the particles coloured by pressure from 0 to 2900 Pa, magenta where the liquid lies beside an empty space that is closed off from the air: at the start the column stands from floor to lid with a magenta right edge, 1 open and 1 closed region; at 0.05 s it has sunk a little and still seals, its right edge magenta; at 0.6 s it lies in two heaps in the corners with drops in between, 1 open and 10 small closed regions. Below left, the volumes over the time: the open space stays at 0.105 square metres and the closed one at 0.045 until the seal breaks at 0.16 s, then the open space is 0.150 and the closed one near zero; the space that the liquid takes up and the volume of the liquid lie on each other at 0.03. Below right, the count of the closed regions, 1 until the seal breaks, then between 0 and 11 in the splash." width="800" height="413">

The second picture is a closed tank with a wall of water between two air
spaces. At the start the water seals the smaller one: the count gives
0.1050 m² open and 0.0450 m² closed, both exact. At 0.16 s the water has
run apart along the floor, the two spaces join, and the open space is
0.1499 m² of 0.1500. The particle field `region` marks the liquid beside a
closed space (magenta).

<img src="../figures/gallery/sph_angular_momentum.png" alt="Left, the angular momentum budget of oil between two cylinders, the inner one set turning at once, over 4 s: the rate of the angular momentum, a black line, and the torque of the walls on the liquid, a dashed blue line, start at 2.9 N m per metre, fall on each other and reach zero after about 1.5 s; the rest, a red line, stays near zero. Right, the rest over the largest torque on a wall on a logarithmic axis: with the forms of the case, red, it stays near 0.001, below the dotted line of 1 %; with the forms that keep the angular momentum, blue, over the first half second, it lies near 10⁻¹⁵, which is rounding." width="800" height="304">

| Check | Found | Reference |
|---|---:|---:|
| still water, push on the floor | 4905.8 N/m | the weight, 4905.0 N/m (+0.016 %) |
| still water, suction and friction on the floor | 0 | none |
| still water, wetted share of the sides | 0.500 and 0.500 | depth over height, 0.500 |
| rotating cylinders at 4 s, friction torque, inner and outer | 0.41537 and 0.41054 N m/m | exact 0.41888 (−0.84 % and −1.99 %, band 2 %) |
| rotating cylinders, torques of push and suction | 0.020 % of the exact torque | none |
| water column before it is let go, air around it | 1 open region of 0.173502 m² | exact 0.173468 |
| closed tank, open and closed air space | 0.1050 and 0.0450 m² | exact |
| rest of the budget with forms that keep the angular momentum, cylinders from rest and water column | 9.1 · 10⁻¹¹ % and 0.0063 % of the largest term | exact 0 (band 1 %) |
| sum of the shares against `sph.csv`, 2D and 3D, gear included | at most 8.4 · 10⁻¹⁰ of the largest share | the print of `sph.csv`, 10 digits |
| restart file and `sph.csv` of the gear with the tables on and off | the same bytes | the same bytes |
| seconds of the gear with 2 mm at the teeth with the tables, CPU threads | +1.1 % and +2.7 % in two runs of the check | at most 5 % |
| the same with 1 mm at the teeth, NVIDIA RTX 2080, before the speed-up of 2027-01-01 | +32 %, not met | at most 5 % |

```sh
python3 tools/check/sph_loads.py --size 2         # 18 steps, 25 minutes on 4 cores
python3 tools/check/sph_loads.py --backend cuda   # an NVIDIA GPU, against the CPU, the cost with 1 mm at the gear

target/release/foehn call sph.run --input examples/cases/tools/sph_sealed_air_space.json
python3 -m tools.plot.sph loads shares.png RUN bar1
python3 -m tools.plot.sph spaces spaces.png output/sph_sealed_air_space
python3 -m tools.plot.sph budget budget.png RUN
```

**What to know.** The budget shows a flaw that was there before: with the
default forms the liquid itself does not keep its angular momentum. Between
the cylinders it loses 1.15 % of the torque that passes through it (the
outer cylinder gets 1.99 % too little, the inner 0.84 %), and in single
rows of the water column the rest is up to 76 % of the largest term. The
causes are the friction in its stress form, the shifting of particles and
the pressure of liquid under tension; with friction along the pairs, no
shifting and no tension the rest is zero to rounding
([findings of S13](../requirements/step40-sph.md#findings-of-s13)). The
push on a side wall of still water is 2.1 % low with 25 particles over the
depth, and the wall above the waterline pulls at the water with 1 N/m. An
empty space counts from about two particle spacings on; a splash shows a
few small closed regions that are gaps between drops. The budget has no
terms in the first row after a restart. An NVIDIA RTX 2080 ran the sums on
2027-01-01: they add up to the loads of the card and the bytes are the same
with the tables on and off. The tables cost 32 % there with 1 mm at the teeth
(line 5 %), and the first row of `sph.csv` lacked the pressure of the liquid;
both were changed after that run, which a card has not repeated.
[Recipe 671](../recipes/particles.md#sph-wall-loads).
<a id="sph-flow-laws"></a>
## 672. A paste with a yield stress: between two cylinders, and a block that slumps to a heap

<img src="../figures/gallery/sph_paste_heap.png" alt="A block of paste 100 mm wide and 50 mm high stands on a grey plate, drawn as particles coloured by their shear rate. At 0.1 s it has sunk to a dome 170 mm wide, dark red where it shears fast beside the plate and yellow in the middle of its foot. At 10 s it is a flat heap 348 mm wide and 20 mm high, almost all blue because it hardly moves, with a green line of slow shear along the plate; a black line, the exact shape at rest, runs along its surface. Below, the half width against the time rises fast to 150 mm in half a second and then comes slowly near the black line at 176 mm" width="800" height="547">

**A block of paste slumps.** `examples/cases/sph/paste_heap.toml`: a paste
of 2000 kg/m³ with a yield stress of 20 Pa and 3 Pa s on top of it, as a
block of 100 × 50 mm on a plate. It falls apart, and then its own yield
stress bears the slope:

```toml
[fluid]
density = 2000.0

[fluid.rheology]
model = "herschel_bulkley"
yield_stress = 20.0    # Pa
consistency = 3.0      # Pa s^n
index = 1.0
```

The shape at rest is known for a flat heap, h = √(2B (L − x)) + πB/2 with
B = τ_y/(ρ g) (Liu, Balmforth, Hormozi & Hewitt 2016). Eight particles over
the height at the end:

| | Particles of 2.5 mm, after 10 s | Exact, at rest | Band of the check |
|---|---:|---:|---:|
| Half width | 174.1 mm | 175.8 mm | 5 % |
| Surface, root mean square | 2.3 % of the height off | | 6 % |
| Load on the plate | 98.1 N/m | 98.1 N/m | 1 % |

A heap comes near its rest ever more slowly: after 4 s it was 169 mm wide.

<img src="../figures/gallery/sph_flow_laws.png" alt="Left, paste in the ring between a turning inner and a standing outer cylinder as particles coloured by their speed, from red at the inner cylinder over yellow and cyan to blue; outside a dashed circle near the outer wall it stands. Right, the speed around the axis against the radius for oil, a thinning liquid and the paste: the points of all three lie on the black exact curves; that of the oil is almost straight, that of the paste falls steepest and is zero from 95 mm on" width="800" height="320">

**Three liquids between two cylinders, against the exact solutions.** The
inner cylinder turns at 10 rad/s, the outer one stands
(`rotating_cylinders.toml`, `rotating_cylinders_paste.toml`). The stress
M/(2πr²) is the same for every liquid, so the speed follows from the law.
Particles of 2 mm, 25 across the gap:

| | Torque on the turning cylinder | on the standing one | Velocity, root mean square |
|---|---:|---:|---:|
| Oil, 1 Pa s | −0.8 % | −2.3 % | 0.08 % of that of the cylinder |
| Power law, K = 3 Pa sⁿ, n = 0.5 | −0.7 % | −3.3 % | 0.18 % |
| Paste, τ_y = 15 Pa, 1 Pa s | −0.8 % | −2.0 % | 0.09 % |
| Band of the check | 5 % | 5 % | 1 % |

**How it works.** The laws are those of the finite volumes
([gallery 519](plastics.md#melt-viscosity)): power law, Cross,
Carreau-Yasuda, Herschel-Bulkley and Cross-WLF. Every particle has the
viscosity of its own shear rate. An implicit viscous step, solved by
conjugate gradients, keeps the time step free of the viscosity; with an
explicit one a paste at rest would need steps a thousand times as short
([step 42](../requirements/step42-pouring.md)).

**What to know.** The standing cylinder gets 2 to 3 % less torque than the
turning one, as with the explicit step; it falls with the spacing. The
temperature is in [gallery 674](#sph-temperature). No stiffening at rest,
and the CPU only. There is no measurement in these cases.

```sh
python3 tools/check/sph_flow_laws.py                # all four, 5 minutes on 4 cores

target/release/foehn call sph.run --input examples/cases/tools/sph_paste_heap.json
python3 -m tools.plot.sph heap heap.png output/sph_paste_heap
python3 -m tools.plot.sph laws laws.png target/sph-flow-laws   # the runs of the check
```

<a id="pour-both-solvers"></a>
## 670. One pour file for particles and for the volume of fluid: syrup out of two nozzles and out of a slot

<img src="../figures/gallery/pour_two_nozzles.png" alt="Two rows of three pictures, particles above and volume of fluid below, at 0.25, 0.5 and 0.8 s: two jets of syrup land on a grey plate, their pools meet and spread as one, coloured by the height over the plate from blue to red" width="800" height="394">

**Two nozzles pour 54 g of syrup onto a plate, with both solvers.**
`examples/cases/pour/syrup_two_nozzles.toml` says what is poured, out of
what and onto what, once:

```toml
pour_format = "pour-0.1"

[pour]
resolution = 0.002
region = [[-0.06, -0.046, -0.01], [0.06, 0.046, 0.04]]
end = 0.8
solvers = ["particles", "vof"]

[materials.syrup]
density = 1400.0
viscosity = 5.0

[[nozzle]]
name = "pair"
diameter = 0.016
position = [0.0, 0.0, 0.03]
array = { kind = "row", count = 2, pitch = 0.032 }
flow = [[0.0, 0.0], [0.05, 0.06], [0.45, 0.06], [0.5, 0.0]]

[target]
shape = "box"
lower = [-0.06, -0.046, -0.01]
upper = [0.06, 0.046, 0.0]
```

`pour.plan` makes an ordinary case of each solver from it, `pour.run` runs
them, and `pour.report` measures both in the same way.

<img src="../figures/gallery/pour_slot_report.png" alt="Four charts over 0.5 s, particles in red and volume of fluid in blue, lines almost on each other: radius of the covered area up to 23 mm, greatest height up to 17 and 18 mm, mass poured on the line of what was asked for, and load on the surface up to 8.7 N below the weight of what was asked for" width="800" height="197">

**How near are the two?** A slot of 10 mm pours the same syrup in two
dimensions, 20 particles or cells across (`syrup_slot.toml`). From 0.3 s on,
the volume of fluid against the particles:

| | Largest difference | Band of the check |
|---|---:|---:|
| Radius of the covered area | −4.3 % | 5 % |
| Mean thickness there | +4.9 % | 10 % |
| Greatest height | +7.8 % | 10 % |
| Load on the plate, mean of the last 0.1 s | −0.3 % | 5 % |

**What to know.** A film of air one cell thick used to stay shut in under
the syrup on the mesh. The syrup slid on it and spread up to 7 % too far.
The plate of a pour now lets that air out (`[vof.venting]`). The two nozzles
are only eight cells wide, so their runs are shown and not judged against
each other: at 0.8 s the particles cover a radius of 43 mm and the volume of
fluid 39 mm. There is no measurement of these pours. On the mesh the nozzles pour
one liquid ([gallery 678](multiphase.md#vof-nozzles)); the particles take all
that a [particle case](#sph-nozzles) takes.

```sh
python3 tools/check/pour.py                    # both pours, some minutes on 4 cores

target/release/foehn call pour.run --input examples/cases/tools/pour_syrup_two_nozzles.json
python3 -m tools.plot.pour views views.png output/pour_syrup_two_nozzles
python3 -m tools.plot.pour report report.png output/pour_syrup_slot
```

<a id="sph-temperature"></a>
## 674. Warm honey stiffens on a cold plate, and oil that heats itself

<img src="../figures/gallery/sph_honey_on_cold_plate.png" alt="Honey from a slot on a cold plate at 1, 4 and 10 s, coloured by temperature and by viscosity: a cold, stiff layer grows above the plate, and the pool stays narrower than on a warm plate" width="800" height="474">

**Honey of 40 °C runs out of a slot onto a plate of 5 °C.**
`examples/cases/sph/honey_on_cold_plate.toml`: a slot of 4 mm, 6 s long
1 cm/s, particles of 0.25 mm. The honey has 3.5 Pa s in the jet and up to
150 Pa s at the plate. Heat goes through honey slowly: after 10 s the cold
layer is some 1 mm thick, and above it the honey is as warm as it came.
The pool slides on a layer that gets thicker and stiffer:

| At 10 s | Plate at 5 °C | Plate at 40 °C |
|---|---:|---:|
| Width of the pool | 64.6 mm | 73.3 mm |
| Lowest temperature of the honey | 7.3 °C | 39.2 °C |

```toml
[fluid]
conductivity = 0.36     # W/(m K)
specific_heat = 2900.0  # J/(kg K)
temperature = 313.15    # K

[fluid.rheology]
model = "power_law"
consistency = 16.0      # Pa s, at the reference temperature
index = 1.0
shift = "arrhenius"
activation_energy = 7.8e4
reference_temperature = 298.15

[energy.surface]        # the air of the room
heat_transfer_coefficient = 10.0
ambient_temperature = 293.15
emissivity = 0.9
```

The viscosity is that of a measured honey (Saxena, Panicker & Gautam 2014).
There is no measurement of this pour.

<img src="../figures/gallery/sph_warm_oil.png" alt="Left, thick oil in the ring between a turning inner and a standing outer cylinder as particles coloured by how much warmer than the cylinders they are: blue at both cylinders, red in the middle with 8.5 kelvin. Middle, the temperature against the radius: the points lie on the black exact curve, which rises from zero to 8.5 kelvin at 68 millimetres and falls back to zero. Right, the speed around the axis: the points lie on the exact curve, which differs clearly from the dashed one without the heat" width="800" height="265">

**Oil that its own friction heats, against the exact equations.**
`rotating_cylinders_hot.toml`: both cylinders are at 300 K, the inner one
turns. The friction warms the oil in the middle by 8.5 K, the warm oil is
thinner, and the speed bends away from that of a cold oil. And the same ring
at rest, with heat from a room of 400 K through a heat transfer coefficient:

| | Particles of 2 mm, off the exact value | Band of the check |
|---|---:|---:|
| At rest: heat flow in and out | −1.7 %, −1.7 % | 2 % |
| At rest: temperatures, root mean square | 0.4 % of the 100 K | 2 % |
| Turning: torque on the turning and the standing cylinder | −2.0 %, −4.0 % | 5 % |
| Turning: heat of the friction; heat into the cylinders | −2.0 %; −2.3 % | 5 % |
| Turning: temperatures, root mean square | 0.6 % of the largest rise | 5 % |
| Turning: velocity, root mean square | 0.3 % of that of the cylinder | 2 % |

**How it works.** Every particle has a temperature. Heat goes from particle
to particle with the form of Cleary & Monaghan (1999), which gives one heat
flow also between liquids of different conductivity; what one particle loses
the other gets, so no heat is lost. A wall has a temperature, a heat flux or
a heat transfer coefficient. At the free surface the liquid loses heat to
the air and by radiation. What the friction takes from the motion it gives
to the temperature ([step 42](../requirements/step42-pouring.md)).

**What to know.** The density stays constant, so warm liquid does not rise.
No stiffening at rest and no setting yet, and the CPU only.

```sh
python3 tools/check/sph_heat.py                # both rings, 5 minutes on 4 cores

target/release/foehn call sph.run --input examples/cases/tools/sph_honey_on_cold_plate.json
python3 -m tools.plot.sph honey honey.png output/sph_honey_on_cold_plate
python3 -m tools.plot.sph warm warm.png target/sph-heat/turning-cylinder
```

<a id="sph-wall-slip"></a>
## 687. Thick liquids slide along walls: oil between two cylinders, and a block of paste on a slope

<img src="../figures/gallery/sph_wall_slip.png" alt="Three rings of particles between a turning inner and a standing outer cylinder, coloured by speed. With a slip length of a tenth of the gap the oil runs at 0.38 m/s beside the inner cylinder, orange, and falls over yellow, green and cyan to dark blue outside. With one gap the whole ring is cyan to blue at 0.17 to 0.08 m/s. With ten gaps it is blue all over and a little faster outside. Right, the speed over the radius: the points of all three lie on the black exact curves, and a dashed curve without slip starts at 0.5 m/s" width="800" height="222">

**Oil that slides between two cylinders.** The inner cylinder turns at
10 rad/s, the outer one stands. Both hold the oil back only with a friction,
τ = β s, where s is the speed along the wall:

```toml
[[wall]]
name = "inner"
shape = "cylinder"
solid = "inside"
center = [0.0, 0.0, 0.0]
radius = 0.05
omega = [0.0, 0.0, 10.0]

[wall.slip]
friction = 200.0      # beta (Pa s/m); mu/beta is the slip length
```

The flow is known exactly, u = A r + B/r with the torque 4πμB and
B = ω/(1/a² − 1/b² + 2(μ/β)(1/a³ + 1/b³)). With 16 particles across the gap
(100 Pa s, so that it settles in a tenth of a second):

| Slip length over the gap | Exact torque | Turning cylinder | Standing one | Power of the walls over the heat | Velocity, root mean square |
|---:|---:|---:|---:|---:|---:|
| 0.1 | 32.2 N m/m | −0.80 % | −0.81 % | +0.025 % | 0.56 % of that of the cylinder |
| 1 | 10.5 N m/m | −0.14 % | −0.15 % | +0.004 % | 0.17 % |
| 10 | 1.35 N m/m | −0.02 % | −0.12 % | +0.008 % | 0.02 % |
| Band of the check | | 2 % | 2 % | 0.1 % | 1 % |

Without slip the torque is 41.9 N m/m: a slip length of one gap takes three
quarters of it away.

<img src="../figures/gallery/sph_paste_slides.png" alt="Left, a grey slope of 30 degrees with a block of paste as particles in upright rainbow stripes; a dashed outline shows where it began, 72 mm further up. The stripes are still straight and upright to the slope. Middle, the same block without slip lies in its dashed outline. Right, the speed along the wall over the time rises to 0.194 m/s in 0.15 s, just below the black exact curve that ends at 0.2 m/s" width="800" height="245">

**A block of stiff paste on a smooth slope**
(`examples/cases/sph/paste_slides_down.toml`). The stress under the block,
98 Pa, is far below its yield stress of 400 Pa, so it does not flow. It slides
as a whole until the friction bears the weight, at ρ g h sin 30°/β = 0.2 m/s.
The stripes show where the particles were at the start: they stay upright.
The block ends at 0.194 m/s, 3.1 % too slow (band 5 %), and its wetted length
is 0.8 % short of 80 mm. Without `[wall.slip]` it stays where it is.

**How it works.** The speed of the liquid at the wall is a fit to the liquid
particles beside it, and the friction goes back to the same particles with the
same weights. So the walls get exactly what the liquid loses, in force, torque
and energy. Viscosity and friction are one implicit step, and the time step
falls with neither ([step 42](../requirements/step42-pouring.md)).

**What to know.** A constant friction, rigid walls and the CPU so far; no
temperature, no second fluid and no nozzles beside it. The friction step is
nine tenths of the time of such a run. Little slip needs more particles than
much. No measurement is in these cases: a real friction comes from a test with
the pair of paste and wall.

```sh
python3 tools/check/sph_slip.py                # all eight, a minute on 4 cores

target/release/foehn call sph.run --input examples/cases/tools/sph_paste_slides_down.json
python3 -m tools.plot.sph slip slip.png target/sph-slip    # the runs of the check
python3 -m tools.plot.sph slide slide.png target/sph-slip
```

<a id="pour-honey-paste"></a>
## 679. Honey and cement paste, poured onto a plate and over two hills

<img src="../figures/gallery/pour_honey_hills.png" alt="Honey from a nozzle that moves over two hills, at 1, 1.75 and 3 seconds, coloured by height from blue on the plate to red at the nozzle. Above as particles, below as a volume of fluid: the honey lands on the first hill, follows the nozzle to the second one and runs down between them" width="800" height="394">

**A nozzle that moves over a surface from an STL file.** The pour file
`examples/cases/pour/honey_hills.toml` gives the nozzle a path of four points
over two hills. The honey (5 Pa s) lands on the slopes, runs down and gathers
in the valley. Both solvers run from the same file:

```toml
[[nozzle]]
name = "round"
diameter = 0.02
path = [[0.0, -0.055, -0.030, 0.038], [0.8, -0.035, 0.018, 0.038], [1.4, 0.0, -0.012, 0.038], [2.2, 0.045, 0.028, 0.038]]
flow = [[0.0, 0.0], [0.1, 0.044], [2.0, 0.044], [2.1, 0.0]]

[target]
shape = "surface"
file = "two_hills.stl"
```

Nothing exact is known here, so each solver is held against the amount of
honey and its weight, and then against the other one. The nozzle is eight
particles or cells wide:

| | Particles | Volume of fluid | Band |
|---|---:|---:|---:|
| Honey poured, 88.00 g asked for | 88.98 g | 88.28 g | one layer (2.29 g); 1 % |
| Load on the surface against the weight, last 0.5 s | +0.1 % | −3.4 % | 5 % |
| Radius of the covered area, mesh against particles, from 1 s on | | −12.7 % at 1 s, −5.9 % at 3 s | 15 % |

<img src="../figures/gallery/pour_pools.png" alt="Two pools of 1 mm resolution, particles on the left and the volume of fluid on the right, coloured by speed. Above, honey at 7 and 15 seconds: green at its surface, blue at the plate, its outline on the black curve of Huppert. Below, cement paste at 2 seconds under the slot, and at 9 seconds at rest, all blue, its outline on the black curve of the theory. On the right, the edge against time: both solvers follow the black curve for the honey, and stop at the black line for the paste" width="800" height="461">

**Two pools with an exact answer.** Honey that is fed at a constant rate
spreads as a thin pool whose edge moves with the time to the power 4/5
(Huppert 1982). Cement paste has a yield stress: it spreads, slows down and
stops, and the slope that is left is the one that the yield stress can just
hold. Both are two-dimensional, 1 mm, with the values of a measured paste
(Herschel-Bulkley: 15.3 Pa, 0.83 Pa sⁿ, n = 0.99).

| | Particles | Volume of fluid | Band |
|---|---:|---:|---:|
| Honey: how fast the edge moves | +3.6 % | +2.2 % | 5 % |
| Paste at rest: half width | +3.9 % | +1.8 % | 5 % |
| Paste at rest: mean height, 10 mm from middle and edge | −1.5 % | −1.2 % | 5 % |

The theory has a sharp ridge in the middle of the paste, and no pool has one.
The height there is therefore not judged. On the mesh the last bit that tears
off the lifted slot stands there as a small bump, and the paste that still
hangs in the slot above it disturbs the measured height (14 instead of
10 mm).

**What to know.**

- Cement paste hangs on a slot that is shut and makes a bridge to the pool.
  The pour file lifts the slot after the pour, as one does by hand. A
  particle nozzle still holds a thread for about 2 s, the mesh for 0.2 s.
- The surface of the volume of fluid in the first picture has holes where the
  film is thinner than half a cell. There is honey in them.
- These are exact results and one solver against the other. The published
  spreads of cement paste hang on how the cone was lifted, so they do not
  judge a solver to a few percent.
  A trial outside the check shows the size of it: a cone of 60 mm let go at
  once spreads to 277 mm on the mesh (1 mm cells), 11 % more than the
  250 ± 5 mm measured with a cone that is lifted
  ([PMC10820004](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10820004/)).

```sh
python3 tools/check/pour_spread.py             # all three pours, about 50 minutes on 4 cores

target/release/foehn call pour.run --input examples/cases/tools/pour_honey_hills.json
python3 -m tools.plot.pour_spread surface hills.png output/pour_honey_hills
```

<a id="particle-film"></a>
## 695. Four liquids in one film: gear oil, honey, molten plastic, thermal paste

<img src="../figures/gallery/particle_film.jpg" alt="Four pictures of the film. Top left, a gearbox cut open, its lower gear in golden oil that the gears throw up to the top shaft. Top right, four glass jars under four nozzles, filled with amber honey to different heights. Bottom left, a print head over the spiral wall of a turquoise fan housing, the new layer shining on top. Bottom right, three flattened lines of grey paste on a chip under a clear plate" width="1600" height="900">

<img src="../../assets/readme/hero_particle_film.webp" alt="Rendered film of 32 seconds in four scenes: three gear shafts in a cut-open gearbox throw golden oil up to the top shaft; honey runs out of four nozzles into four glass jars, one after the other; a print head lays a new layer of turquoise plastic on the spiral wall of a fan housing; three lines of grey thermal paste on a chip are pressed into one flat pad under a clear plate" width="900" height="506">

[MP4, 1280 x 720](../../assets/readme/hero_particle_film.mp4).

Four runs of the particle solver, one scene of eight seconds each. **The
liquids are the results of the runs. The rest is drawn:** the gears, jars,
nozzles, chip and plate are rendered with the sizes of the cases, and the
surface of a liquid is laid around its particles and smoothed. This is a
demonstration. Nothing in it is compared with a measurement, and no torque,
filling time or pad thickness should be read from it.

| Scene | Liquid | Particles | Computed | Shown |
|---|---|---:|---:|---|
| Gear oil: three shafts, two gear pairs, 400 rpm at the large gear | 870 kg/m³, 0.08 Pa s | 205 210 of 1.25 mm | 0.15 s | about 70 times slower |
| Honey: four nozzles of 12 mm into four jars, each half a second later | 1400 kg/m³, 10 Pa s | 108 850 of 1.5 mm at the end | 2.5 s | about 3 times slower |
| 3D printing: a new layer on a fan housing, 0.1 m/s | 1200 kg/m³, Cross law, 2000 Pa s at rest | 18 300 of 0.75 mm at the end | 3.2 s | about 2.5 times slower |
| Thermal paste: three lines under a plate that comes down at 30 mm/s | 2500 kg/m³, Herschel-Bulkley, yield stress 50 Pa | 57 600 of 0.3125 mm | 0.13 s | slower, and not evenly |

None of the runs lost a particle.

**What to know.**

- The gear scene starts with the oil at rest, and the gears reach their speed
  after 0.05 s. It ends before the flow is steady.
- The jars are not full at the end of the film. Each nozzle pours for 2.5 s,
  enough for about 60 % of a jar, and the film ends when the first is done.
- Only the top layer of the fan housing is liquid. The layers below are a
  solid wall, and the plastic does not cool or set.
- The print nozzle and the paste lines are far larger than in practice, and
  the paste is pressed faster, so that the runs stay short.
- Honey needs `courant = 0.25` here. With the default step the run stops with
  `SPH003` after 0.06 s.

```sh
python3 examples/applications/particle_film/shapes.py      # gears, jars, housing and the path of the nozzle
cargo build --release -p foehncraft-cli
target/release/foehn call sph.run --input examples/cases/tools/particle_film_gears.json
target/release/foehn call sph.run --input examples/cases/tools/particle_film_honey.json
target/release/foehn call sph.run --input examples/cases/tools/particle_film_fan_housing.json
target/release/foehn call sph.run --input examples/cases/tools/particle_film_paste.json
```

The four runs took about eight hours side by side on four CPU cores. The
pictures were rendered with Blender from the particle files.

Recipe: [695](../recipes/particles.md#particle-film).
