# Melting and solidification

Part of the [Example gallery](../gallery.md): materials that change between solid and liquid ([step 41](../requirements/step41-melting-solidification.md)). The latent heat is part of the energy equation on the fixed mesh; the front is where the liquid fraction lies between 0 and 1.

| # | Example | Stage | Feature |
|---|---|---|---|
| 508 | [A freezing front with an exact solution, and wax melting between fins](#latent-heat) | C1 | `[materials.<name>.melting]`, `[energy.melting]`, `melting.csv` |
| 510 | [Octadecane that melts beside a warm wall, and water past growing ice](#melting-flow) | C2 | the melt flows; `drag`, `dendrite_spacing` |
| 512 | [A sharp front inside the cell, against the enthalpy method](#melting-sharp-front) | C4 | `[energy.melting] front = "sharp"` |
| 514 | [Ice that needs more room than its water](#melting-surface) | C3 | `[[vof.phase]] melting`, `solid.density` |
| 516 | [Ice in a store, in a pipe and on a cold wall beside warm water](#ice-water) | I1 | `[buoyancy] expansion = "curve"` |
| 584 | [Which part of a casting does the feeder reach?](#casting) | M1 | `path`, `casting_gap`, `[energy.melting.casting]`, `casting.csv` |
| 592 | [Where does the tin go when lead freezes?](#segregation) | M2 | `[materials.<name>.melting.solute]`, `segregation.csv` |
| 594 | [How fine is the metal, and where does it tear?](#microstructure) | M3 | `dendrite_arm_spacing`, `grain_size`, `hot_tear_index` |
| 597 | [How big is the melt pool below a laser?](#melt-pool) | M4 | `[energy.melting.pool]`: beam, losses, flow by surface tension |
| 598 | [How deep is the melt in a strand?](#continuous-casting) | M5 | `[energy.melting] strand_velocity` |
| 605 | [What stress does a casting keep?](#casting-stress) | R3 | `[solidification.strand]`, `ludwik`, `creep` |

---

<a id="latent-heat"></a>
## 508. A freezing front with an exact solution, and wax melting between fins

<img src="../figures/gallery/melting_wax_fins.png" alt="Wax in a box on an aluminium base with four fins of different heights, at 3, 10 and 15 minutes after the base went to 70 °C. Left the temperature, right the liquid fraction: liquid wax grows in layers around the base and the fins and joins between the two that stand close, solid wax stays longest between the far ones" width="800" height="549">

**Wax between aluminium fins.** `wax_fins_melting.toml` is a heat store
with latent heat: a box of 90 mm × 40 mm of solid wax at 20 °C stands on an
aluminium base with four fins of different heights. The underside of the
base goes to 70 °C at t = 0. The wax melts between 27 and 29 °C and takes
200 kJ/kg; it melts in layers along the metal, the layers join between the
fins that stand close, and the wax between the far ones stays solid
longest: 62 % is liquid after 15 minutes. Wax and metal share one energy
matrix although the metal conducts a thousand times better; the heat
balance closes in every step to 10⁻⁹ of the heat flow or better. The run
(14 400 cells, 180 steps) takes about half a minute on 4 threads. The
liquid is at rest here, without gravity.

<img src="../figures/gallery/melting_neumann.png" alt="Left: the temperature through ice and water one hour after the wall went to -10 °C, the cells on the exact profile with its kink at the front. Middle: the thickness of the ice over the hour, on the exact square-root curve. Right: the L2 error of the temperature over the cell size, falling a little faster than first order" width="800" height="245">

**Neumann's freezing front.** `freezing_front_neumann.toml`: water at rest
at 5 °C, a wall that goes to −10 °C. The exact solution (Carslaw & Jaeger
1959, §11.2) has the front at 2λ√(α_s t) and an erf profile in each phase,
with four times the conductivity in the ice. After an hour the exact ice is
20.363 mm thick:

| Cells | Cell size (mm) | Ice (mm) | L2 error of T (K) |
|---|---|---|---|
| 50 | 2 | 20.315 | 0.0825 |
| 100 | 1 | 20.346 | 0.0249 |
| 200 | 0.5 | 20.361 | 0.0095 |
| 400 | 0.25 | 20.361 | 0.0049 |

The error of the temperature falls with an order between 1 and 1.7: the
front lies somewhere in a cell, and the cell has one temperature. The front
itself is found much finer than a cell, for the latent heat is conserved.
The tests add Stefan's problem (water that starts at 0 °C), ice melting as
a solid region, and an alloy that freezes between solidus and liquidus
against its similarity solution.

**What it does not do yet.** Both phases have one density (stage C3). A
cell at the front has one temperature, hence the first order of the error;
the [sharp front](#melting-sharp-front) of stage C4 removes most of it.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/wax_fins_melting.toml --out output/wax_fins
target/release/foehn flow examples/cases/flow/freezing_front_neumann.toml --out output/neumann
for n in 50 100 400; do
  target/release/foehn flow examples/cases/flow/freezing_front_neumann.toml --out output/neumann_$n \
      --set "mesh.generate.cells=[$n, 1, 1]" --set verification.scalar_max_error=0.1
done
python3 -m tools.plot.melting docs/figures/gallery output/wax_fins output/neumann \
    output/neumann_50 output/neumann_100 output/neumann_400
```

One command checks all of it: `python3 tools/check/melting.py`.

---

<a id="melting-flow"></a>
## 510. Octadecane that melts beside a warm wall, and water past growing ice

<img src="../figures/gallery/melting_octadecane.png" alt="Octadecane beside a warm wall at 17, 50, 83 and 133 minutes. Above the temperature, below the speed of the melt with the solid in grey: a thin film of melt along the wall first, then a melt that rises along the wall, crosses below the top and melts the solid from above, and in the end a small cone of solid at the bottom" width="640" height="960">

**The measured case.** `octadecane_melting.toml` follows the experiment of
Vogel & Bauer (Int. J. Heat Mass Transfer 127 (2018) 1264): a box 50 mm
wide filled with n-octadecane, 1 K below its melting point of 28 °C at the
start, both side walls 10 K above it from t = 0 on. The picture shows the
left half. Heat conducts through a thin film of melt at first; then the melt
rises along the warm wall, crosses below the top and gives its heat to the
solid there. The front leans over, and the solid ends as a cone at the
bottom.

<img src="../figures/gallery/melting_octadecane_curve.png" alt="The liquid fraction over time: the run beside the fit of the measurement and its error band" width="800" height="476">

The measured liquid fraction follows 1.04 erf(1.57 t/t_end) with
t_end = 11 880 s; the authors give 0.027 to 0.054 as the error of one value.
The band of ±0.06 was set before the run:

| t/t_end | measured | run | difference |
|---|---|---|---|
| 0.25 | 0.438 | 0.411 | −0.027 |
| 0.5 | 0.762 | 0.728 | −0.034 |
| 0.75 | 0.940 | 0.924 | −0.016 |

In the first minutes the run lies above the fit, on Stefan's solution for a
film that only conducts (0.095 at 390 s, exact 0.096); the straight start of
the fit is not physical there.

The model is 2D, without the front and back wall of the box, with the mean
of the two densities and no free surface: the real melt is 10 % lighter and
rises over the solid (stage C3).

**The exact check.** `freezing_channel.toml`: water between a wall at −5 °C
and one at 10 °C, driven along the walls. The ice stops growing where the
conduction through both layers is the same, at 6.471 mm of the 10 mm; the
water flows through the gap that is left as between two plates. The tests
stop at 200 s, while the ice still grows, and compare the kinetic energy of
the water with that of Poiseuille's flow through the gap of that moment:

| Cells across | C (kg/(m³ s)) | kinetic energy, run over exact |
|---|---|---|
| 40 | 10⁶ | 1.047 |
| 80 | 10⁶ | 1.025 |
| 80 | 10⁸ | 0.992 |

The front lies inside a cell and the drag smears it over that cell: an
error of first order, and larger than the influence of the drag constant.
The [sharp front](#melting-sharp-front) of stage C4 removes it.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/octadecane_melting.toml --out output/octadecane
target/release/foehn flow examples/cases/flow/freezing_channel.toml --out output/channel
python3 -m tools.plot.melting_flow docs/figures/gallery output/octadecane
```

The first run took one and a half hours on one core;
add `--set time.end_time=1200.0` for a look at it.

---

<a id="melting-sharp-front"></a>
## 512. A sharp front inside the cell, against the enthalpy method

<img src="../figures/gallery/melting_sharp_octadecane.png" alt="Octadecane beside a warm wall after 50, 100 and 150 minutes, above by the enthalpy method, below with the sharp front: both leave a leaning front and in the end a cone of solid at the bottom, with the sharp front a little more of it" width="640" height="1036">

**The measured case again.** The octadecane of [gallery 510](#melting-flow)
with both methods, same mesh and time step, against the measured liquid
fraction (band ±0.06, set before the runs):

| t/t_end | measured | enthalpy | sharp |
|---|---|---|---|
| 0.25 | 0.438 | 0.411 | 0.401 |
| 0.5 | 0.762 | 0.728 | 0.716 |
| 0.75 | 0.940 | 0.924 | 0.918 |

The two agree within 0.012, far less than the error of the measurement, so
this case does not tell which is better; the exact ones below do. Both melt
a little more slowly than the experiment. The model leaves out that the
solid is denser than the melt, and the front and back wall of the box.

**Why.** The enthalpy method knows how much of a cell is ice, not where. The
cell conducts from its centre at the melting point, and the melt beside it
feels the solid at a cell centre. With `front = "sharp"` the liquid fraction
places the front as a plane across the cell, normal to the heat flow: heat
crosses the layers of ice and water that are there, and the friction of the
melt acts at the front.

<img src="../figures/gallery/melting_sharp_error.png" alt="Left: the L2 error of the temperature of the freezing front over the cell size, right: the error of the flow past the ice, each with the enthalpy method in grey and the sharp front in red, which lies two to eleven times lower" width="1210" height="506">

**Neumann's freezing front**, as in [gallery 508](#latent-heat) but in a
bar of 0.2 m, so that its far end does not feel the front:

| Cell size (mm) | L2 error, enthalpy (K) | L2 error, sharp (K) |
|---|---|---|
| 4 | 0.1335 | 0.0443 |
| 2 | 0.0584 | 0.0123 |
| 1 | 0.0174 | 0.0021 |
| 0.5 | 0.0062 | 0.0027 |
| 0.25 | 0.0022 | 0.0004 |

The error of the sharp front does not fall evenly: it depends on where the
front stands in its cell at the end.

**Water past growing ice**, `freezing_channel.toml`: the flow through the
gap that the ice leaves, over the exact one of that gap:

| Cells across | enthalpy | sharp |
|---|---|---|
| 40 | 1.036 | 1.009 |
| 80 | 1.031 | 1.003 |

**What it costs.** About as many energy solves per step as before. Ice that
is thinner than a cell is held too: in the tests it rests within the first
cell at a cold plate.

```
cargo build --release -p foehncraft-cli
C=examples/cases/flow; F="target/release/foehn flow"
for n in 50 100 200 400 800; do
  for m in enthalpy sharp; do
    $F $C/freezing_front_neumann.toml --out output/neumann_${n}_$m --set energy.melting.front=$m \
        --set "mesh.generate.upper=[0.2, 0.001, 0.001]" --set "mesh.generate.cells=[$n, 1, 1]" \
        --set verification.scalar_max_error=1
  done
done
for m in enthalpy sharp; do
  $F $C/octadecane_melting.toml --out output/octadecane_$m --set energy.melting.front=$m
done
python3 -m tools.plot.melting_front docs/figures/gallery output/octadecane_enthalpy output/octadecane_sharp
```

---

<a id="melting-surface"></a>
## 514. Ice that needs more room than its water

<img src="../figures/gallery/melting_ice_cup.png" alt="Half a mould after 20, 80, 150 and 280 seconds: above ice in light blue that grows from the bottom and the wall around the water in dark blue, whose surface rises over the dotted line of the start until the ice ends higher in the middle than at the wall; below the temperature from −20 °C at the wall to +2 °C in the water" width="1200" height="800">

**Water freezes in an open mould.** `ice_cup.toml`: a mould 24 mm wide holds
10 mm of water at 2 °C, its bottom and walls are at −20 °C, air is above.
Ice takes 9 % more volume than its water. The rim freezes first at the old
height; the water inside is lifted by the ice that grows below it and at its
sides, freezes higher and higher, and the ice ends with a hump in the
middle, as every ice cube does. After 280 s
1.2 % of the water is left; the surface stands at 10.9 mm in the middle and
at 10.4 mm beside the wall. Water and ice together keep their mass within
4·10⁻⁵ from 20 s to the end. The cells are a third of a millimetre, so the
hump is one to two cells high: right in its cause, not a converged shape.

<img src="../figures/gallery/melting_column.png" alt="Left: the height of the ice and of the water surface over a quarter of an hour, both on the exact curves; the surface rises by 0.7 mm. Right: the temperature through ice, water and air at the end, on the exact profile with its kink at the front" width="1210" height="506">

**A column with an exact solution.** `freezing_column.toml`: 80 mm of water
at 5 °C freeze from a plate at −10 °C below them. The water is pushed up by
the growing ice, which adds a convection to Neumann's problem; it keeps its
similarity solution with another root λ = 0.16554 (Carslaw & Jaeger 1959,
section 11.2). After 15 minutes:

| Cells | Ice (mm) | Rise of the surface (mm) | L2 error of T (K) |
|---|---|---|---|
| 50 | 10.549 | 0.709 | 0.076 |
| 100 | 10.608 | 0.713 | 0.018 |
| 200 | 10.616 | 0.714 | 0.024 |
| 400 | 10.623 | 0.715 | 0.006 |
| exact | 10.616 | 0.720 | |

The run starts with 2.000 mm of ice, whole cells, where the exact front
stands at 1.938 mm: 0.005 mm of the difference in the rise. The rest is the
volume of the last steps, which the surface gets one step later. The mass of
water and ice stays that of the start within 1.3·10⁻⁵.

```
cargo build --release -p foehncraft-cli
C=examples/cases/flow; F="target/release/foehn flow"
$F $C/freezing_column.toml --out output/freezing_column
$F $C/ice_cup.toml --out output/ice_cup
python3 -m tools.plot.melting_surface docs/figures/gallery output/ice_cup output/freezing_column
```

---

<a id="ice-water"></a>
## 516. Ice in tanks, pipes and stores: water that is densest at 4 °C

<img src="../figures/gallery/ice_store.png" alt="An ice store after 2, 8, 30 and 120 minutes. Above the temperature, below the speed of the water with the ice pale: rings of ice grow around five pipes, warm water collects at the bottom once the tank is below 4 °C, the rings touch after half an hour, and after two hours only two corners at the top are still water" width="800" height="343">

**An ice store is charged.** `ice_store.toml`: five pipes of 16 mm in two
staggered rows stand at −8 °C in a tank of water at 6 °C; the model is the
cut through them. Water is densest at 4 °C. The first cold water
sinks; after 8 minutes the tank is near 2 °C and it is the other way round:
the coldest water rises past the pipes, and the warmest that is left lies at
the bottom. After half an hour all water is at 0 °C and nothing flows any
more; from then on the store freezes by conduction alone:

| Time | Share of ice |
|---|---|
| 2 min | 9.6 % |
| 8 min | 20.8 % |
| 30 min | 52.2 % |
| 60 min | 76.1 % |
| 120 min | 93.5 % |

The thicker the ice, the slower: the last quarter takes longer than the
first three. The heat balance closes to
3e-6 of the heat flow in the worst of the 14 400 steps, early on when many
cells begin to freeze at once.

The buoyancy takes the density curve of the water as it is
(`[buoyancy] expansion = "curve"`, D548) in place of one expansion
coefficient, which would have the wrong sign on one side of 4 °C. The pipes
are cut out of a box mesh.

<img src="../figures/gallery/ice_front_convection.png" alt="Ice on a cold wall beside warm water. Left the speed of the water with the ice pale: along the ice the cold water rises, above it warmer water sinks, and both leave the ice as one jet that falls slantwise through the cell. Right the thickness of the ice over the height: the run and the measured points have the same shape, thin at the top, thickest a little above half height; the run is a tenth thinner there" width="1210" height="572">

**Against a measurement.** `ice_front_convection.toml`: a cell of 240 mm,
one side at −10 °C, the other at +10 °C (Wang, Jiang, Du, Sun &
Calzavarini, arXiv 2012.12078). The bounds were set
before the run: the mean thickness within 0.03 of the side, the root mean
square of the difference over the height within 0.04.

| Thickness of the ice over the side of the cell | Run | Measured | Difference |
|---|---|---|---|
| Mean over the height | 0.158 | 0.180 | −0.021 (bound 0.03) |
| Thickest place | 0.220 at 0.55 of the height | 0.244 at 0.55 | −0.024 |
| Root mean square of the difference | | | 0.030 (bound 0.04) |

Below 4 °C the water along the ice rises, above it the water sinks. Where
both meet they leave the ice as one jet, and the ice turns from thick to
thin. The run puts that turn 0.05 of the height higher than the measurement,
and its ice is thinner: by 10 % in the middle, a quarter at the bottom and
40 % at the very top. The measured points are read off a figure of the paper. The run is
2D; the cell of the experiment is 60 mm deep, and the friction of its front
and back wall slows the water. Whether that is the reason for the thinner
ice has not been tried. The mean still grew by 0.0002 in the last 500 s of
20 000 s.

<img src="../figures/gallery/freezing_pipe.png" alt="Ice in a pipe with a cold wall. Above the temperature over length and radius with the ice front in white, below the radius that is left: it falls from 10 mm to 6 mm along 200 mm, and the run lies on the curve from the heat transfer of Graetz" width="800" height="512">

**A cold pipe.** `freezing_pipe.toml`: water enters a pipe of 20 mm with
5 °C and 2 cm/s; its wall is at −2 °C. The heat that a laminar flow gives to
the wall per length does not depend on the radius that is left (Graetz), so
the steady ice follows from ln(R₀/R) = k_s (T_m − T_w)/(k_l (T_in − T_m)
G(ξ)) (Zerkle & Sunderland, J. Heat Transfer 90 (1968) 183). After 200 mm only 6 of the
10 mm radius are open.

| Cells over the radius | Mean of (R/R₀)² | Difference to 0.484 |
|---|---|---|
| 20 | 0.530 | +9.6 % |
| 40 | 0.501 | +3.5 % |
| 80 | 0.498 | +2.9 % |

The rest that does not vanish belongs to the theory: it leaves out the
conduction along the pipe, which counts at the entry. Behind the entry the
radius is right within 1.6 %.

**The slot between walls on both sides of the density maximum** is the exact
check of the body force alone (`tests/buoyancy.rs`): a fluid that is densest
in the middle is lighter at both walls and rises on both sides,
v = (a² b θ² g/12 ν)(1 − ξ⁴) with half the width a and half the temperature
difference θ, where a linear law would let one side sink. The kinetic energy
is right within 1 % on 32 cells and converges with second order.

```
cargo build --release -p foehncraft-cli
C=examples/cases/flow; F="target/release/foehn flow"
for c in ice_store ice_front_convection freezing_pipe; do $F $C/$c.toml --out output/$c; done
python3 -m tools.plot.ice_water docs/figures/gallery output/ice_store output/ice_front_convection output/freezing_pipe
```

---

<a id="casting"></a>
## 584. Which part of a casting does the feeder reach?

<img src="../figures/gallery/casting_boss.png" alt="A plane section through an aluminium casting in a steel mould: a feeder on the left, open at the top, a plate at the bottom, a boss on the right; the left column with a plate of 10 mm, the right with one of 34 mm. Above the temperature after 20 s: the thin plate is already dark orange between two bright yellow ends, the thick one is as bright as they are. In the middle the time at which the metal froze: the thin plate is blue, about 20 s, the boss behind it green, 50 s in its middle and less at its rim; with the thick plate the colours run from green at the far end of the boss over orange to dark red beside the feeder, which is still freezing after 120 s. Below left the pools of melt over time: two between 9 and 33 s with the thin plate, always one with the thick plate. Below right the criterion of Niyama for the thin plate: dark in the middle of the plate and in the middle of the boss, bright beside the feeder" width="800" height="747">

**A boss that its feeder cannot reach.** Metal shrinks as it freezes, and
a feeder has to make up for it with melt. `casting_boss_mould.toml` is a
plane section through a casting of aluminium with 4.5 % copper in a steel
mould: a heavy boss hangs on its feeder by a plate of 10 mm. The plate
freezes first. From 9 s to 33 s there are two pools of melt that do not touch
(`casting.csv`), and the log names the middle of the boss as a hot spot, a
place that froze later than all around it, after 50 s: pores are to be
expected there. With a plate of 34 mm the melt stays one pool, the metal
freezes from the far end of the boss towards the feeder, and there is no hot
spot. A plate of 24 mm is not enough: the boss is cut off for 8 s.

Each run takes about 20 s.

**What is new.**

| Part | Choice |
|---|---|
| Freezing path | how much is liquid at which temperature: `path = "lever"` (the lever rule), `"scheil"` (no diffusion in the solid; Gulliver 1913, Scheil 1942) or the points of a `"table"`. What is left at the solidus freezes there, as the eutectic: 9 % here |
| Gap to the mould | `[interfaces.<name>] casting_gap`: a coefficient while the metal at the wall is liquid, one for its first skin, and the gas in the gap β L (T_s − T) that opens as the casting shrinks away |
| Records | the time at which each cell froze, how long it took, its cooling rate, and the criterion of Niyama et al. (1982), the temperature gradient over the root of the cooling rate near the end of freezing: where it is low, melt does not get through the mush |

<img src="../figures/gallery/casting_front.png" alt="Left the temperature over the distance from a cold wall after 10 s: the cells lie on the exact curve, with a kink at the eutectic front at 17 mm and a weak one at the liquidus at 33 mm. Right the liquid fraction of aluminium with 4.5 % copper over the temperature: the straight line of the linear path, the lever rule that reaches zero at 848 K, and the curve of Scheil, which keeps 9 % of melt down to the eutectic temperature" width="800" height="274">

**An exact solution.** `casting_eutectic_front.toml`: melt at 973 K beside
a wall that goes to 600 K. Two fronts leave it, that of the first crystals
and that of the eutectic, where the last tenth of the melt freezes at once
(Tien & Geiger, J. Heat Transfer 89 (1967) 230). After 10 s they are at
32.7 and 17.1 mm; the L2 error of the temperature is 0.115, 0.054, 0.037, 0.034 and
0.011 K on 100, 200, 400, 800 and 1600 cells. The time that a place takes to
freeze and the number of Niyama also have closed forms there, and the run
meets them between 5 and 15 mm within 1.3 and 4.0 % on 1600 cells. On 400
cells the time is off by 6 % and the criterion by 8 %: near the wall its
temperature lies less than a cell from the front.
Further tests: one cell that loses heat at a constant rate follows the lever
rule, Scheil's curve and a table to 10⁻⁴ K, and a block that shrinks away
from its mould cools as the closed formula says.

**What it does not do.** The metal is at rest: the filling of the mould and
the melt that the feeder gives are not computed, only where it could get to.
The pore itself, its size and the gas in it are not modelled; the critical
value of the criterion of Niyama belongs to the alloy and comes from
measurements. The gap opens by one length per interface, without the stress
of the casting. The solute stays where it is unless [gallery 592](#segregation) is added. Not
below a free surface, one rank, not run on a GPU. No measured casting yet.

```
cargo build --release -p foehncraft-cli
F="target/release/foehn flow examples/cases/flow"
$F/casting_boss_mould.toml --out output/boss
$F/casting_boss_mould.toml --out output/boss_thick \
    --set 'regions.mould.zones=["bottom", "left", "over_plate", "over_boss", "right"]'
$F/casting_eutectic_front.toml --out output/front
python3 -m tools.plot.casting docs/figures/gallery output/boss output/boss_thick output/front
```

One command checks all of it: `python3 tools/check/casting.py`.

---

<a id="segregation"></a>
## 592. Where does the tin go when lead freezes?

<img src="../figures/gallery/segregation_ingot.png" alt="Above the tin in a box of lead with 48 % tin that is cooled on its left, after 100, 300 and 1300 s: at first one colour with a slightly poorer foot at the left, then rich melt, orange, ahead of the mush under the lid, at the end a red upper right corner and a blue lower left one. A black line marks the edge of the mush, a dashed one where the last melt has frozen. Below four graphs of the tin over the distance to the cold wall, at 5, 25, 35 and 55 mm above the bottom: the computed lines lie near the measured dots, below the mean at the bottom left and above it at the top right" width="800" height="459">

**An ingot that was sawn up and analysed.** Hebditch & Hunt (Metall. Trans.
5 (1974) 1557) froze lead with 48 % tin in a flat box, 100 mm long and 60 mm
high, from one end. The first crystals hold a third of the tin of their
melt. The rest stays in the melt between them, which is therefore lighter
than the melt ahead: it rises through the mush and gathers under the lid on
the far side. `segregation_lead_tin.toml` computes that. After freezing the
ingot has between 41 and 62 % of tin where the alloy had 48 %. (Two single
cells under the lid have 26 and 35 %: hot melt streams into colder mush
there, freezes and closes it.)

Measured are 24 places. The computed tin is 3.6 percentage points of the
nominal content off (root mean square, limit 7, set before the run), with a
correlation of 0.96, and the bottom is poor and the top rich as measured.
On a mesh of 100 × 60 cells with half the time step the difference is 3.1,
the correlation 0.97, and no cell is below 41 %. The run is plane: the friction of the front and back
wall of the flat box is left out.

**What is new.** `[materials.<name>.melting.solute]` gives a freezing alloy
its solute. It is one field, `solute`, the mass of the solute over that of
the metal in a cell, and only the melt carries it.

| Part | Choice |
|---|---|
| The melt of a cell | from its solute, its temperature and the freezing path (`"lever"`, or `"scheil"`, where the solid keeps what it took). A cell that gets richer melts at a lower temperature |
| Transport | after the energy step, with the mass fluxes of the flow, bounded (Zalesak 1979), second order in space; no solute is lost (10⁻¹⁴ over a run) |
| Buoyancy | `expansion`: how much lighter the melt is for its solute, beside the thermal expansion |
| Records | the fields `solute` and `solute_melt`, and `segregation.csv` with the mean, the smallest, the largest and the standard deviation |

<img src="../figures/gallery/segregation_feeding.png" alt="Left the liquid fraction over the distance from the cold side: the cells lie on the exact curve, below the dashed curve without flow. Right the copper in the metal: 3 % at the cold side rising along the exact curve to 4.5 % at the front at 50 mm" width="800" height="263">

**An exact solution.** `segregation_feeding.toml`: aluminium with 4.5 %
copper freezes from the left, and melt flows towards the cold side, as it
does when metal shrinks. It arrives with 4.5 % and leaves richer, so the
frozen metal is poorer than the alloy
(after Flemings & Nereo, 1967). Over the mush the liquid fraction
is within 0.002 of the exact value and the copper within 0.1 % after 200
steps. The difference is one of time: half the step halves it.

**What it does not do.** One solute and one density: shrinkage does not draw
melt into the mush by itself (the exact case prescribes that flow). The
crystals do not move, so the settling of loose grains is missing. The heat
capacity and the conductivity change over the nominal range of the alloy.
Plane or 3D, laminar, one rank, not below a free surface; the solute runs on
the host, there is no GPU kernel yet.

```
cargo build --release -p foehncraft-cli
F="target/release/foehn flow examples/cases/flow"
$F/segregation_lead_tin.toml --out output/ingot      # about 5 minutes
$F/segregation_feeding.toml --out output/feeding
python3 -m tools.plot.segregation docs/figures/gallery output/ingot output/feeding
```

One command checks all of it: `python3 tools/check/segregation.py`.

---

<a id="microstructure"></a>
## 594. How fine is the metal, and where does it tear?

<img src="../figures/gallery/casting_microstructure.png" alt="Three coloured strips of a column of 100 mm that froze from its left end: the arm spacing grows from dark blue at the chill to yellow at the far end, the grain size too, the hot tear index is even along the first 70 mm, falls to almost nothing where the last melt pool cools as a whole, and is highest at the far end. Below left the arm spacing over the distance to the chill: the computed line rises from 15 to 35 µm, a little below the dashed measured one, which falls again behind 65 mm. Below right the hot tear index over the copper content: a steep rise to a peak at 0.7 % and a slow fall to 4.5 %, the runs as dots on the curve" width="800" height="491">

**Three numbers per place.** The strength of a casting follows from how fine
its structure is, and whether it cracks as it freezes from how long it stays
nearly solid. `[energy.melting.casting]` now keeps, from the cooling of each
cell:

| Field | Law |
|---|---|
| `dendrite_arm_spacing` | λ₂ = C t_sⁿ over the local solidification time: the side arms of the dendrites ripen as long as there is melt |
| `grain_size` | d = a + b/(Q √Ṫ) with the cooling rate just above the liquidus (Easton & StJohn 2008): solute (Q) and fast cooling start more grains |
| `hot_tear_index` | the time with 10 to 1 % of melt over the time from 60 to 10 % (Clyne & Davies 1981): long in the brittle range, short in the range where melt still heals a gap |

They are laws over the cooling curve; no grain is resolved. C, n, a and b
belong to the alloy and come from measurements.

**Arms against a measurement.** `casting_directional_al_cu.toml` freezes a
column of aluminium with 4.5 % copper from one end, with the constants of
Quaresma, Santos & Garcia (Metall. Mater. Trans. A 31 (2000) 3167), who
measured λ₂ = 29.9 µm · V^(−2/3) over the speed V of the liquidus in mm/s. The
run takes its law from another measurement, 7.5 µm · t_s^0.39 (Bower, Brody &
Flemings 1966), and the time from its own cooling curves. The run's arms are
18, 24 and 34 µm at 10, 30 and 70 mm, the measured law gives 23, 30 and 37 µm:
8 to 24 % less (limit 25 % from 10 to 70 mm, set before the run).

**The tear index against its closed form.** `casting_hot_tear_index.toml`:
one cell that loses heat at a constant rate, for ten copper contents. The
index follows the closed form within 0.2 %. It has its peak at 0.7 % copper
and falls to a quarter of that at 4.5 %: with little copper the last melt
freezes over a long range, with much of it eutectic is left to fill the gaps.

**What it does not do.** The tear index knows no strain: it compares alloys
and places, it does not say that a part will crack. The grain size has no
measured case yet, its numbers in the example are round ones. It needs a melt that starts
a tenth of the freezing range above its liquidus or higher. No columnar or
equiaxed zones, no phases, no strength.

```
cargo build --release -p foehncraft-cli
F="target/release/foehn flow examples/cases/flow"
$F/casting_directional_al_cu.toml --out output/column
$F/casting_hot_tear_index.toml --out output/tear
```

One command checks all of it and draws the picture:
`python3 tools/check/microstructure.py`.

---

<a id="melt-pool"></a>
## 597. How big is the melt pool below a laser?

<img src="../figures/gallery/melt_pool.png" alt="Top: the surface of the plate from above and in its middle plane, a melt pool 382 µm long behind the hot spot of the beam, with arrows that run outwards at the hot spot, inwards from the rim and down where they meet. Bottom left: length, width and depth of three pools beside the measured ones. Bottom right: the speed over the height of a layer that its surface tension drives, on the exact curve" width="800" height="606">

**A beam that melts a line.** Laser welding and metal printing draw a small
pool of melt across the metal, a third of a millimetre long, for a few
thousandths of a second. Its width and depth decide whether two tracks
join. `[energy.melting.pool]` puts on one flat boundary:

| Key | What it does |
|---|---|
| `laser` | a Gaussian beam: power, absorbed share, diameter D4σ, start, velocity, time it goes out |
| `emissivity`, `ambient` | the heat that the surface radiates |
| `evaporation` | the heat that boiling metal takes away, by its vapour pressure (Knight 1979) |
| `surface_tension_slope` | dσ/dT: a negative one pulls the melt from hot to cold and spreads the heat, a positive one pulls it to the hot spot and down |
| `surface_active` | traces of sulphur or oxygen, which turn that slope round where the melt is not very hot (D610) |

**The tracks that NIST measured.** `melt_pool_in625.toml` is benchmark
AMB2018-02 of the NIST AM-Bench 2018: single laser tracks on a bare plate of
nickel alloy 625, a beam of 170 µm, three pairs of power and speed. The
absorbed share of the power and the sulphur of this plate are not known. Both
are fitted on the width and the depth of track B alone (0.30 and 0.008 %) and
then the same for all: tracks A and C are the test.

| Track | Power, speed | | Length | Width | Depth |
|---|---|---|---|---|---|
| A (test) | 137.9 W, 0.4 m/s | measured | 300 µm | 148 µm | 42.5 µm |
| | | computed | 314 µm (+5 %) | **130 µm (−12 %, limit missed)** | 49 µm (+14 %) |
| B (fitted) | 179.2 W, 0.8 m/s | measured | 359 µm | 123.5 µm | 36 µm |
| | | computed | 382 µm (+6 %) | 121 µm (−2 %) | 36 µm (+1 %) |
| C (test) | 179.2 W, 1.2 m/s | measured | 370 µm | 106 µm | 29.5 µm |
| | | computed | 357 µm (−4 %) | 109 µm (+3 %) | 28 µm (−4 %) |

The limits, set before the first run, are 25 % of the length, 10 % of the width
and 20 % of the depth. The width of the slowest track misses its limit by two
points and stays marked as missed.

**Why sulphur decides the depth.** The surface of a clean metal pulls the melt
from hot to cold: outwards, and the pool gets wide and flat. Traces of
sulphur sit at the surface as long as it is not too hot, and there the pull
turns round. With 0.008 % the slope is positive up to about 2100 K and that
of the clean metal, −1.1 · 10⁻⁴ N/(m K) (Mills 2002), at the hot spot:

σ = σ₀ + A (T − T_m) − R T Γ ln(1 + K a), K = k₁ exp(−ΔH/(R T))

(Sahoo, DebRoy & McNallan 1988, with their values for sulphur in nickel). Up
to version 2.4.4 the case had one constant slope, +5 · 10⁻⁵ N/(m K), also
fitted on track B. It gave the slow track A 27 % too much depth and the fast
track C 10 % too little length and 12 % too little depth: their surfaces have
other temperatures, so one slope cannot serve both.

**The heat against the exact temperature.** `melt_pool_conduction.toml` runs
a beam of 20 W over a plate that does not melt. The exact temperature is a
sum of Gaussian spots that spread in a half space. After 1.6 ms all 32 000
cells are within 3.8 K, 0.3 % of the peak of 1278 K (limit 3 %).

**The flow against the exact profile.** In `melt_pool_layer.toml` a layer of
melt, 1 mm deep, is hot on one side. Its surface tension pulls the surface to
the cold side with 5 mm/s, and the melt returns below: 3 z² − 2 z of that
speed (Sen & Davis 1982). The run is within 0.2 % (limit 2 %).

**What it does not do.** The surface stays flat. There is no recoil pressure
and no keyhole: with more power on a smaller spot the vapour digs a hole into
the melt, and the pool gets deeper than this model says. No powder, no loss
of mass by evaporation, no stress. The heat of the surface follows the
temperature of the cells below it.

```
cargo build --release -p foehncraft-cli
F="target/release/foehn flow examples/cases/flow"
$F/melt_pool_conduction.toml --out output/plate
$F/melt_pool_layer.toml --out output/layer
$F/melt_pool_in625.toml --out output/track_b
```

One command checks all of it and draws the picture:
`python3 tools/check/melt_pool.py`.

---

<a id="continuous-casting"></a>
## 598. How deep is the melt in a strand?

<img src="../figures/gallery/continuous_casting.png" alt="Three cuts through an ingot at 50, 60 and 80 mm per minute: a yellow pool of melt in the shape of a V that reaches 353, 438 and 598 mm down, arrows of the flow in it, the metal below fading to dark blue at the faces; beside it the depth of the pool over the casting speed, computed and measured" width="800" height="434">

**A casting without an end.** Aluminium for sheet and most of the steel are
cast as a strand: melt runs in at the top, the skin freezes in a mould and
under water, and the solid is drawn away below. Inside stands a pool of melt
that gets deeper the faster one casts. Too deep, and the ingot cracks or the
melt breaks out.

`[energy.melting] strand_velocity = [0.0, -0.001, 0.0]` gives the solid its
motion. The mesh stays where it is and the metal runs through it:

- the mush holds the melt to the speed of the strand, not to rest;
- solid that is drawn on carries no latent heat with it. The heat that it
  gave off on the way stands in the heat account.

**The measured ingot.** `dc_cast_ingot.toml` is the sheet ingot, 1860 × 510
mm, of Drezet & Plata (Light Metals 1995). They let thermocouples travel down
with the metal at three casting speeds. All three runs have the same material
data and the same cooling, taken from the literature before the first run;
nothing is fitted.

| Casting speed | Measured depth of the pool | Computed | |
|---|---|---|---|
| 50 mm/min | 425 mm | 353 mm | 17 % too shallow, limit missed |
| 60 mm/min | 480 mm | 438 mm | 9 % too shallow |
| 80 mm/min | 580 mm | 598 mm | 3 % too deep |

The limit, set before the first run, was 15 % of the measured depth. The
slowest speed misses it and stays marked as missed. The computed depth grows
in step with the speed, as it must with the same cooling at every speed; the
measured one grows more slowly. A slower ingot may have been cooled less; the
paper does not give the water for each speed. Where the water starts does not
explain it: with the heat flux that the same group measured down the face of
such an ingot later (Drezet & Rappaz 1996), water from 65 mm on and hardly
any cooling above, the pool is 334 mm deep at 50 mm/min.

**Do the measured depths agree with each other?** Not to 15 %. For the same
alloy, the same ingot and 60 mm/min the later paper also shows what a
thermocouple 249 mm from the face felt on its way down, 6 mm from the middle:
read off its Figure 3, the metal there freezes near 415 mm. The table above
says 480 mm. That paper also measured the alloy itself: it conducts about
10 W/(m K) less than pure aluminium. Runs with its values (density 2650 kg/m³,
latent heat 9.5 · 10⁸ J/m³, its heat capacity and conductivity):

| Casting speed | Table of 1995 | Thermocouple | Handbook values | Values of the alloy |
|---|---|---|---|---|
| 50 mm/min | 425 mm | – | 353 mm | 329 mm |
| 60 mm/min | 480 mm | about 415 mm | 438 mm | 409 mm |
| 80 mm/min | 580 mm | – | 598 mm | 561 mm |

With the values of the alloy the run meets the thermocouple within 2 % and
misses the table by 23, 15 and 3 %. So the material is not why the slow ingot
is off, and no fault was found in the program. What is left is the cooling
at 50 mm/min, which nobody has published. The case keeps the handbook values
it had before the first run, and the limit stays missed.

**The exact front.** In `strand_front_exact.toml` melt enters on one side at
973 K and solid leaves on the other at 500 K. The front stands where the
latent heat and the heat of the melt balance what the solid conducts away:
142.9 mm. The run starts from other values and settles.

| Cells | Front off by | Temperature off by (L2) |
|---|---|---|
| 100 | 0.55 mm | 0.31 K |
| 200 | 0.42 mm | 0.14 K |
| 400 | 0.17 mm | 0.06 K |

**What it does not do.** One velocity for the whole strand: no bending of a
curved steel caster, no bulging between rolls. The cooling of the faces is an
input. No stress and no change of shape: the shrinking faces of the ingot do
not move.

```
cargo build --release -p foehncraft-cli
F="target/release/foehn flow examples/cases/flow"
$F/strand_front_exact.toml --out output/front
$F/dc_cast_ingot.toml --out output/ingot
```

One command checks all of it and draws the picture:
`python3 tools/check/continuous_casting.py`.

<a id="casting-stress"></a>
## 605. What stress does a casting keep?

<img src="../figures/gallery/casting_stress.png" alt="Left: the stress along a cold aluminium billet over its round section, 70 MPa of pull in the middle and 42 MPa of pressure at the surface. Middle: the three stresses over the radius as lines beside the measured dots. Right: how far each face of a sheet ingot comes in at two casting speeds beside the measured distance" width="800" height="309">

**Cold outside, hot inside.** The skin of a billet freezes and shrinks first,
the middle last. When the middle wants to shrink, the cold skin holds it: the
finished billet is pulled in the middle and pressed at the surface. Sawn
apart, such a billet can break. A hot metal cannot carry much of this stress
at once: it creeps. How much it creeps decides what is left.

The stress march of a solidifying part has two new laws for that and a new
way to get the temperatures:

- `[materials.x.ludwik]`: the stress is K(T) εⁿ⁽ᵀ⁾ ε̇ᵐ⁽ᵀ⁾, hardening when cold
  and flow by the rate when hot in one law;
- `[materials.x.creep]`: the rate follows from the stress by the power law of
  Norton or the hyperbolic sine of Garofalo, with an activation energy;
- `[solidification.strand]`: a slice travels with the metal through one
  steady temperature field, that of a
  [continuous casting](#continuous-casting);
- `expansion_curve` and `hardening_curve` over the temperature.

**A round billet, measured with neutrons.** AA6063, 320 mm across, cast at
66 mm/min. Drezet & Phillion (2010) measured the strain of the crystals over
the radius. The law of the metal is the one of their paper, nothing is
fitted.

| Stress | In the middle | At the surface | Mean distance from the measured points | Limit |
|---|---|---|---|---|
| across (radial) | 39 MPa | 0 | 14 MPa | 15 MPa |
| around (hoop) | 39 MPa | −39 MPa | 24 MPa | 30 MPa |
| along (axial) | 70 MPa | −42 MPa | 21 MPa | 30 MPa |

The stress around the billet changes its sign at 75 mm from the middle
(measured 60 mm), the one along it at 100 mm (measured 85 mm; limit 20 mm for
both). The computed stress is lower than the measured one near the surface: 39
in place of 68 MPa around the billet. Half as many steps give the same
numbers.

**An ingot that gets thinner.** A sheet ingot does not keep the shape of its
mould. Under the mould the shell is cold outside and hot inside and bends
inwards while the middle is still liquid. What freezes next freezes onto a
shell that leans. Drezet & Rappaz (1996) measured by how much each rolling
face comes in; shrinkage alone gives 5.5 mm.

| Casting speed | Each face comes in by | Measured | Off | Limit |
|---|---|---|---|---|
| 60 mm/min | 17.1 mm | 19.2 mm | 11 % | 15 % |
| 80 mm/min | 22.7 mm | 23.5 mm | 3 % | 15 % |

The first half metre of the ingot comes in by less, because no shell below it
leans yet. The small teeth on the curves are one element high. With elements a third
smaller the faces come in by 16.9 mm at 60 mm/min.

All limits were set before the first run: 15 MPa across and 30 MPa around and
along the billet, 20 mm for the places without stress, 15 % for the ingot.

**What it does not do.** The stress does not act back on the flow or on the
heat: where the shell leaves the mould is part of the given cooling. The
melt has no weight in the ingot. No cracks, only the stress that opens them.
Quenching of a finished part is not covered.

```
cargo build --release -p foehncraft-cli
F=target/release/foehn
$F flow examples/cases/flow/dc_cast_billet.toml
$F call structure.run --input '{ "case": "examples/cases/structure/billet_residual_stress.toml" }'
```

One command checks all of it and draws the picture:
`python3 tools/check/casting_stress.py`.
