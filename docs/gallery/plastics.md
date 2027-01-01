# Plastics: melts and moulding

Part of the [Example gallery](../gallery.md): polymer melts and other fluids whose viscosity follows the flow, on the way to mould filling ([step 41](../requirements/step41-melting-solidification.md), the plastics block).

| # | Example | Stage | Feature |
|---|---|---|---|
| 519 | [A melt through a slit die, and power-law fluids on their exact profiles](#melt-viscosity) | P1 | `[materials.<name>.rheology]`, fields `viscosity`, `shear_rate` |
| 544 | [A melt fills a mould: the frozen layer, two fronts that meet, and the exact pressure](#mould-filling) | P2 | `[[vof.phase]] rheology`, `[vof.venting]`, field `fill_time` |
| 547 | [Weld lines, trapped air and short shots: a mould filled at a given pressure](#weld-lines-short-shots) | P2 | `[vof.venting] open`, `derived = ["filling"]`: fields `weld_angle`, `air_trap` |
| 555 | [Packing and holding: a melt that can be compressed](#packing-holding) | P3 | `[vof.phase.pvt]` (Tait law), `derived = ["packing"]`: fields `melt_density`, `volumetric_shrinkage` |
| 560 | [Crystallisation by cooling rate: a crystalline skin, a core kept warm by its own heat](#crystallisation) | P4 | `[vof.phase.crystallisation]`, scalar `nakamura`, `derived = ["crystallinity"]`, `no_flow_temperature` |
| 562 | [A whole moulding cycle: steel, coolant, and a mould that warms up to its periodic state](#mould-cycle) | P5 | `[mould]`: walls, steel, coolant, `start_from`, `open_time`, `ejection_temperature`; table `mould.csv` |
| 564 | [The stress a moulding keeps: frozen-in pressure, shrinkage and the bow of a strip](#moulding-stress) | R2 | structure `[solidification]`: `pressure`, `set_field`, `held`, `release`, `relaxation_time`; fields `frozen_pressure`, `set_temperature` |
| 566 | [Short fibres: turned along the flow by shear, across it where the melt spreads](#fibre-orientation) | P6 | `[fibres]`: `interaction`, `aspect_ratio`, `closure`, `initial`; scalars `fibre_xx` … `fibre_zx` |
| 568 | [A plate that buckles from the shrinkage of its own fibre pattern](#fibre-warpage) | R4 | structure `[materials.<name>.fibres]`, `[[fibre_fields]]`, `orientation`; `[analysis] buckling`, `large_deflection`, `imperfection` |
| 572 | [A resin that cures in a hot mould: cured skins, then a core hotter than the mould](#cure) | P7 | `[vof.phase.cure]`: rate of Kamal and Sourour, induction time, `heat`, `gel`; scalars `cure`, `cure_induction` |
| 590 | [A moulded strip against its measured pressures and its measured stress](#measured-moulding) | P3, R2 | `mould_compliance` in `[vof.phase.pvt]` |
| 599 | [How thick is the skin that the gas leaves?](#gas-assist) | P8 | `[vof] full_stress` |
| 600 | [Resin that runs ahead along a gap in the fibres](#resin-infusion) | P8 | `[vof.preform]`: `porosity`, `permeability` |
| 602 | [A core melt inside a skin melt](#two-melts) | P8 | `[vof.phase.rheology]` in both phases |
| 603 | [How hard must the press push?](#compression-moulding) | P8 | `[mesh_motion]` with `[vof]` and `[vof.venting]` |
| 604 | [How does gas fill a mould?](#foam-moulding) | P8 | `[vof.phase.foam]` |
| 676 | [Thermal paste: pressed flat, and four laws on their exact profiles](#paste-laws) | P1 | `[materials.<name>.rheology]` `casson`, `cross` with `infinite_shear`; `[analytic] type = "law-slit"` |
| 685 | [Does the paste stick or slide?](#paste-slip) | – | `[boundary.<name>.slip]` |

---

<a id="melt-viscosity"></a>
## 519. A melt through a slit die, and power-law fluids on their exact profiles

<img src="../figures/gallery/rheology_slit_die.png" alt="A melt pressed from a reservoir 8 mm high into a slit 2 mm high. Top the viscosity on a logarithmic scale: about 1800 Pa s in the middle of the reservoir and of the slit, about 100 Pa s at the walls of the slit. Middle the shear rate: below 1 1/s in the reservoir, up to 900 1/s at the walls of the slit. Bottom the temperature above that of the walls: a thin layer at each wall of the slit that warms along it to 3 K" width="800" height="537">

**A melt through a slit die.** `melt_slit_die.toml` presses a melt at
230 °C from a reservoir 8 mm high into a slit 2 mm high and 24 mm long, the
die of an extruder or the gate of a mould, with 0.2 m/s as the mean speed
in the slit. The viscosity follows the Cross law with the zero-shear
viscosity after Williams, Landel and Ferry (`model = "cross_wlf"`), by the
shear rate, the temperature and the pressure of every place:

| | |
|---|---|
| Viscosity | 103 to 1765 Pa s |
| Largest shear rate (wall of the slit) | 904 1/s |
| Pressure in the reservoir | 2.70 MPa (outlet 0.1 MPa) |
| Warmest melt | 3.07 K above the walls |
| Friction heat | 0.976 W per mm of depth; 0.331 W leave through the walls, 0.645 W with the melt |

The melt is seventeen times thinner at the wall of the slit than in its
middle, so the profile is a plug with two thin sheared layers, and all the
friction heat arises in those layers: they warm along the slit although
the walls are held at 230 °C, and the warmer melt is thinner again. The
heat balance closes to 3 · 10⁻⁸ of the heat flow. The steady run (7040
cells, the slit cut out of the box mesh by two blocks) converges in 636
outer iterations, 24 seconds on one thread. The values of the law are
round numbers in the range of an amorphous thermoplastic, not a grade.

<img src="../figures/gallery/rheology_slit_profiles.png" alt="Left: the velocity across a slit for the indices 0.5, 1 and 1.5 of the power law, the cells on the exact profiles: blunt for 0.5, the parabola for 1, pointed for 1.5. Middle: the temperature of the thinning fluid heated by its own friction, flat in the middle and steep at the walls, the cells on the exact profile. Right: the L2 errors of the velocity and of the temperature over the cell size, both parallel to the line of second order" width="800" height="263">

**Power-law fluids on their exact profiles.** `power_law_slit.toml`: a
fluid with η = K γ̇ⁿ⁻¹ between two plates has the exact profile
u = U_m (2n + 1)/(n + 1) (1 − |2y/H − 1|^((n+1)/n)) (Bird, Armstrong &
Hassager 1987). The inlet carries it, and the error against it is measured
on three meshes whose points are moved at random by 15 % of a cell:

| Index n | L2 error of the velocity, 512 / 2048 / 8192 cells | Observed orders |
|---|---|---|
| 0.3 | 5.74 · 10⁻³ / 1.62 · 10⁻³ / 4.43 · 10⁻⁴ | 1.82, 1.87 |
| 0.5 (the case) | 3.63 · 10⁻³ / 9.53 · 10⁻⁴ / 2.55 · 10⁻⁴ | 1.93, 1.90 |
| 1 (Newtonian) | 1.62 · 10⁻³ / 4.17 · 10⁻⁴ / 1.15 · 10⁻⁴ | 1.96, 1.86 |
| 1.5 | 1.09 · 10⁻³ / 3.01 · 10⁻⁴ / 7.80 · 10⁻⁵ | 1.85, 1.95 |

`power_law_slit_heating.toml` adds the friction heat. For n = 0.5 the
temperature between two cold walls is exact too,
T = T_w + G³/(20 K² k) ((H/2)⁵ − s⁵) with the pressure gradient G and the
distance s from the middle. The error of the temperature is 6.50 · 10⁻³,
1.46 · 10⁻³ and 3.60 · 10⁻⁴ K on the three meshes (the rise is 0.283 K),
orders 2.15 and 2.02; the friction heat is 0.1130 W against 0.1131 W.

**How it is solved.** The viscosity is evaluated on every face in every
outer iteration, from the velocity gradients with the difference of the
two cell values along the line between them; cell values of the viscosity
that are interpolated to the faces gave orders of 1.2 and 1.7 in the same
check. The stress has its transposed part, at outlets too.

**What it does not do yet.** No free surface: mould filling is the next
stage. No turbulence, no regions, one rank (`RHE002` says so). The law runs in
device kernels, the same functions on the CPU and a GPU; it has not been
run on a GPU yet. Elastic effects of a melt (die
swell, the vortex in the corner before a contraction) are not in a
viscosity law of this kind.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/melt_slit_die.toml --out output/die
target/release/foehn flow examples/cases/flow/power_law_slit.toml --out output/slit
target/release/foehn flow examples/cases/flow/power_law_slit_heating.toml --out output/slit_heating
python3 tools/check/rheology.py        # everything above, one PASS or FAIL line per step
```

Recipe: [519](../recipes/plastics.md#melt-viscosity).

---

<a id="mould-filling"></a>
## 544. A melt fills a mould: the frozen layer, two fronts that meet, and the exact pressure

<img src="../figures/gallery/mould_filling_slit.png" alt="A slit 2 mm high and 40 mm long, filled with melt from the left up to 34 mm, the air ahead light grey. Top the speed: 0.35 m/s in the middle near the gate, 0.25 m/s near the front, nothing at the walls. Middle the temperature: 230 °C everywhere but in a thin layer at each wall, which is coldest near the gate and thinner towards the front. Bottom the viscosity on a logarithmic scale: about 100 Pa s in the sheared layers, up to 1000 Pa s in the middle and 100 000 Pa s in the cold layer at the walls near the gate" width="812" height="324">

**A hot melt in a cold slit.** `mould_filling_cold_slit.toml` is a section
through the thickness of a moulded part: melt at 230 °C is pressed at
0.2 m/s into a slit 2 mm high whose walls are held at 50 °C. The melt has
the Cross law with the zero-shear viscosity after Williams, Landel and
Ferry, the slit holds air, and the walls let the air out where the melt
presses on it (`[vof.venting]`). After 0.16 s the front is at 34 mm:

| | |
|---|---|
| Viscosity of the melt | 74 Pa s in the sheared layers, 100 000 Pa s (the cap) at the cold walls near the gate |
| Melt at the walls, 5 / 15 / 25 mm from the gate | 108 / 124 / 157 °C in the cell at the wall, at rest |
| Middle of the slit | 230 °C, 0.35 m/s near the gate and 0.25 m/s near the front |
| Gate pressure | 49.2 bar; 31.7 bar with walls at the temperature of the melt |

At the wall the melt cools below the temperature at which the law lets it
flow and stands still: the frozen layer, 0.1 mm thick after this short
time and thickest near the gate, where the melt has touched the wall for
longest. The melt of the middle flows between the two layers, faster than
the front, and turns to the walls at the front (the fountain flow): the
skin of a moulded part is melt that came down the middle. The narrower
channel costs pressure, half again that of the same filling between hot
walls.

<img src="../figures/gallery/mould_filling_pin.png" alt="A plate 60 mm long and 30 mm wide seen from above, coloured by the time at which the melt reached each place, from 0 s at the left edge to 0.28 s at the right, with thin lines of equal time. A round pin at 22 mm from the left stands in the way: the lines bend around it, behind the pin they have a sharp notch that points back to the pin, and the notch flattens out over the next 15 mm" width="812" height="400">

**Two fronts meet behind a core pin.** `mould_filling_pin.toml` fills a
plate 60 mm long, 30 mm wide and 2 mm thick with a hole, in three
dimensions (28 800 cells, the upper half of the thickness). The melt parts
at the pin that forms the hole, and the two fronts meet behind it. The
field `fill_time` holds the time at which the melt reached each cell; its
lines of equal time are the fronts of those times. The notch behind the
pin is where the two fronts meet, the weld line of the part: 2 mm behind
the pin the melt arrives 0.017 s later than 4 mm to the sides, and the
notch has flattened 15 mm further on. The run of 280 time steps takes six
minutes on one thread; the gate pressure at the end is 42.8 bar.

<img src="../figures/gallery/mould_filling_check.png" alt="Left: the pressure along the slit, falling in a straight line from 19.9 bar at the gate to 1 bar at the front at 34 mm and flat in the air beyond; a dashed line with the exact gradient, moved up a little, runs parallel to it. Right: the place of the front over the time, a straight line from 2 mm to 34 mm in 0.16 s, on the dashed line of the mean speed of the inlet" width="812" height="266">

**The exact pressure.** `mould_filling_slit.toml`: behind the front a
power-law melt has its exact profile, and the pressure falls along it with
the gradient G = K ((2n + 1)/n U)ⁿ / (H/2)ⁿ⁺¹ = 5.657 · 10⁷ Pa/m (Bird,
Armstrong & Hassager 1987). The gate pressure of two times 0.02 s apart
gives the gradient without the part of the front:

| Cells across the slit | Pressure gradient | Against the exact one |
|---|---|---|
| 8 | 5.491 · 10⁷ Pa/m | −2.9 % |
| 12 | 5.577 · 10⁷ Pa/m | −1.4 % |
| 16 (the case) | 5.612 · 10⁷ Pa/m | −0.8 % |

The front is where the mean speed puts it, within the cell that holds it,
and the volume of the melt is the volume that came in to nine digits: no
film of air stays between the melt and the walls. The front itself costs a
little less pressure than the same length of developed flow (0.5 bar of
20).

**How it is solved.** The melt and the air are the two fluids of the
volume-of-fluid method; the law gives the viscosity of the melt on every
face in every outer iteration, mixed with that of the air by the fraction
of the face. Three things were needed for a fluid ten million times
thicker than the air beside it. The pressure corrector of a cell that the
melt has just entered used the density of the air that was there before
and corrected the cell's velocity a hundredfold too strongly; it now takes
the density of the new time. A time step takes one pressure correction per
outer iteration; the second one, which hands the velocity correction of the
neighbours on, left wiggles at the front. And the momentum solves get up
to 500 iterations; at the usual limit of 50 they stopped short and the air
ahead of the front ran away. With three outer iterations per time step the
gate pressure changes by 1.4 % from one time step to half of it (6 % with
one).

**Limits.** The stress of a filling has no transposed part: every form of
it that was tried diverged at the front, where the viscosity jumps by
seven orders. Behind the front of a slit it vanishes; at the front and
around the pin it is missing. The front stays nearly flat across the slit:
the walls take the air out as fast as the melt comes, and the angle at
which a real front meets the wall is not modelled. The heat balance of the
report closes to round-off since [579](#mould-cycle) (4.5·10⁻¹³ in the
cold slit); the temperatures themselves are checked by their plausibility
only: the cooled layer has the thickness √(a t) that conduction gives. No measured case yet: the published filling
experiments found so far rest on material data of commercial libraries.
The weld-line field, trapped air and short shots are in
[547](#weld-lines-short-shots). The mobility of the melt runs in a
device kernel, one rank, not run on a GPU yet.

Cases: `mould_filling_slit.toml`, `mould_filling_cold_slit.toml`,
`mould_filling_pin.toml`; one check command
`python3 tools/check/mould_filling.py`;
[recipe 544](../recipes/plastics.md#mould-filling).

---

<a id="weld-lines-short-shots"></a>
## 547. Weld lines, trapped air and short shots: a mould filled at a given pressure

A moulding machine pushes with the pressure it has. With the gate at a
given pressure (`static-pressure-inlet`) the filling takes the time the
melt allows, and where the melt freezes faster than the pressure can push
it the part stays short. The cavity is closed: the air leaves through the
vents of the mould (`[vof.venting] open = true`) and nowhere else. And the
places where two fronts met, the weld lines of the part, are a field of
their own: `[output] derived = ["filling"]` writes `weld_angle`, the angle
at which the fronts met, and `air_trap`, the cells that the melt reached
after all their neighbours.

<img src="../figures/gallery/mould_filling_weld.png" alt="A plate 60 mm long and 30 mm wide seen from above with a round pin at 22 mm from the left; thin lines show the front of the melt at equal steps of time, bent around the pin. A coloured line starts at the back of the pin and runs to the right: dark violet for the first two millimetres, red and orange up to five millimetres, then yellow for another 15 mm, drifting slowly towards the lower edge" width="812" height="400">

**The weld line behind a core pin.** `mould_filling_pin.toml` (the plate
of [544](#mould-filling), 2 mm thick, in three dimensions) with the new
field. The melt parts at the pin and the two fronts close behind it like
scissors:

| Distance behind the pin | Meeting angle of the two fronts |
|---|---|
| 0.75 mm | 53° |
| 1.25 mm | 34° |
| 2.25 mm | 72° |
| 3.25 mm | 106° |
| 4.25 mm | 136° |
| 5.75 mm | 161° |
| 7 to 19 mm | 171° to 179° |

Fronts that meet below 135° leave a weld line, the weak place of a part;
above it the two streams flow side by side and the mark is a meld line.
Here the weld line is 4 mm long behind a pin of 10 mm, and the mark beyond it runs on for 15 mm and drifts to the side on which
the cavity is narrower (the pin does not stand in the middle of the
plate).

<img src="../figures/gallery/mould_filling_two_gates.png" alt="Above: a slit 40 mm long and 2 mm high coloured by the fill time, dark blue at both ends and dark red in the middle at 0.17 s; thin lines show the two fronts at equal times, each bulging towards the middle of the slit. Below: the same slit in grey with one thin column of coloured cells at 20 mm: dark violet in the middle of the height, red towards the walls and yellow at the walls" width="812" height="266">

**Two gates, a closed cavity.** `mould_filling_two_gates.toml`: a slit
40 mm long and 2 mm high with a gate at each end, both at 5 bar above the
air, and no outlet. The power-law melt of 544 comes from both sides; the
fronts meet in the middle after 0.164 s, and the last cell fills at
0.171 s. The weld line is one column of cells at 20.1 mm. In the middle of
the height the bulging fronts meet head-on (9°); towards the walls the
gap between them closes from the middle outwards and the angle opens to
162°. The two cells at the walls of that column fill last of all: that is
where a mould needs its vent, and where a part without one shows a burn
mark. With the vents open everywhere the cavity fills to the last cell
(the volume of the melt is that of the cavity to ten digits), and the
melt comes to rest: the gates still stand at 5 bar and nothing flows
(largest speed 0.0009 m/s at the end, falling).

**The exact law of the front.** With a gate at a pressure above the air
the front of a power-law melt in a slit moves by
dx/dt = n/(2n + 1) (H/2)^(1 + 1/n) (Δp/(K x))^(1/n). The run follows it
from ahead, by the pressure that the front itself costs less than the
same length of developed flow:

| Time | Front, run on 8 cells across | Exact law |
|---|---|---|
| 0.10 s | 17.7 mm | 16.6 mm |
| 0.20 s | 25.1 mm | 24.1 mm |
| 0.30 s | 29.6 mm | 28.6 mm |
| 0.40 s | 33.1 mm | 32.0 mm |
| 0.50 s | 35.9 mm | 34.8 mm |
| 0.60 s | 38.4 mm | 37.2 mm |

The lead of about 1 mm (half the height of the slit) does not grow.

<img src="../figures/gallery/mould_filling_short_shot.png" alt="Above: a slit 40 mm long and 1 mm high; the melt fills it from the left to 18.6 mm, black at the walls, orange in the middle, the rest of the cavity is empty. Below: the filled length over the time for three gate pressures: each curve rises steeply for 0.02 s and then turns flat, at 10.5 mm for 15 bar, 18.6 mm for 40 bar and 30.2 mm for 80 bar; a thin line marks the end of the cavity at 40 mm" width="812" height="348">

**Short shots.** `mould_filling_short_shot.toml`: the Cross-WLF melt of
544 at 230 °C in a slit 1 mm high with walls at 50 °C, the gate at 40 bar.

| Gate pressure | Filled length after 0.5 s (of 40 mm) |
|---|---|
| 15 bar | 10.5 mm |
| 40 bar (the case) | 18.6 mm |
| 80 bar | 30.2 mm |

The melt runs for as long as the pressure rises (0.02 s) and then slows
within a tenth of a second: the two layers at the walls stand at the cap
of the law, a quarter of the height each, and the melt between them, at
190 °C and no longer sheared, has a viscosity of 4000 to 7000 Pa s where
it had 74 Pa s in the filling at a given speed. The front creeps on at
0.1 mm/s while the layers grow. None of the three pressures fills the
part; this slit needs a faster filling, a hotter mould or a thicker wall,
which is what a short shot tells the moulder.

**How it is solved.** The open vents take the gas of a cell at the rate
that empties it within a few time steps, where the pressure lies above
that behind the vents; the rate enters the pressure equation with its
slope, so the pressure of an enclosed pocket of air settles just above
the vent pressure within the step, in place of rising without bound in a
cavity that has no outlet. The fill time is taken within the time step
(where the fraction passes one half between two steps). A weld cell is a
cell that the melt reached later than two neighbours on opposite sides:
a ridge of the fill time. Its angle is 180° less the angle between the
directions from which the two fronts came, each the gradient of the fill
time on its side by least squares.

**Limits.** The air is incompressible: a pocket without a vent does not
build up pressure and heat, it stops the melt at once (use
`everywhere = true`, or the walls as vents). A gate pressure must rise
over some steps: a pressure that stands at the gate from the first step
diverges in it. Once a cavity is full the pressure behind the gates
levels out only over many time steps (0.2 s after the fronts met the
middle of the slit still lies 0.4 bar of 5 below the gates); a melt with
a `pvt` table settles at once ([555](#packing-holding)). The fields of the
weld line come from the fill time alone: the temperature of the two
fronts where they met, which decides the strength of a weld, is not
stored yet. The vent terms are assembled on the
device, those of a vent that opens or closes on the host; not run on a GPU
yet, one rank. No measured case, as in 544.

Cases: `mould_filling_two_gates.toml`, `mould_filling_short_shot.toml`,
`mould_filling_pin.toml`; one check command
`python3 tools/check/mould_filling.py`;
[recipe 547](../recipes/plastics.md#weld-lines-short-shots).

---

<a id="packing-holding"></a>
## 555. Packing and holding: a melt that can be compressed

A cavity that is full is not a finished part. The melt shrinks by a tenth
of its volume on the way to room temperature, so the machine keeps
pressing: the holding pressure pushes more melt in while the part cools,
until the gate freezes. For that the melt needs what the filling could do
without, a volume that follows the pressure and the temperature. A phase
with a `pvt` table has it: the two-domain Tait law of the data sheets, or
a constant compressibility and expansion for the exact checks.
`[output] derived = ["packing"]` writes the density of the melt and the
shrinkage that is still to come; the column `pvt_mass` of `vof.csv` is the
weight of the part.

<img src="../figures/gallery/mould_packing_cycle.png" alt="Above: the pressure at three places in the cavity over four seconds. All three rise to 80 bar at once, step to 400 bar at 0.3 s and stay close together at first; then the curve of the middle and still more that of the end bend down, to 350 and 320 bar at 3 s, while the gate stays at 400 bar. At 3 s the gate falls to zero at once, the middle and the end follow within 0.7 s. Middle: the weight of the part jumps to 75 mg in the filling, rises slowly to 80 mg during the hold and drops by 1 mg when the gate lets go. Below: the slit coloured by the shrinkage still to come, dark at the walls with under 1 %, green in the middle with 3 to 4 %, yellow at the gate with 6 %" width="800" height="600">

**One cycle.** `mould_packing_slit.toml`: a slit 40 mm long and 2 mm high
with walls at 50 °C, the Cross-WLF melt of [544](#mould-filling) at 230 °C
with a Tait law of round numbers. The gate fills at 80 bar, holds 400 bar
from 0.3 s and lets go at 3 s; the run takes 44 s on one thread.

| Time | Gate | Middle | End | Melt in the middle | Weight |
|---|---|---|---|---|---|
| 0.25 s, full since 0.06 s | 80 bar | 76 bar | 75 bar | 230 °C | 75.80 mg |
| 0.5 s | 400 bar | 396 bar | 394 bar | 228 °C | 78.21 mg |
| 1 s | 399 bar | 394 bar | 391 bar | 219 °C | 78.78 mg |
| 2 s | 399 bar | 380 bar | 370 bar | 189 °C | 79.66 mg |
| 3 s, the gate lets go | 398 bar | 350 bar | 320 bar | 160 °C | 80.26 mg |
| 3.2 s | 4 bar | 71 bar | 124 bar | 154 °C | 79.24 mg |
| 4 s | 1 bar | 0 | 0 | 136 °C | 79.24 mg |

The step to 400 bar reaches the end of the cavity at once: the melt is
still thin, and compressing it takes 3 % more of it. Then the frozen
layers grow, the melt between them thickens, and the pressure that
arrives at the end falls behind, by 80 bar after 2.7 s of holding. This
is the curve a pressure sensor in a cavity draws. When the gate lets go,
the melt that the pressure had stored runs back out (the gate of this
case is as wide as the part and has not frozen), the pressure in the
cavity is gone within 0.8 s, and from there the cooling melt comes off
the wall: voids, 0.25 % of the volume one second after the release.

<img src="../figures/gallery/mould_packing_weight.png" alt="The weight of the part over the time for holding pressures of 200, 400 and 600 bar: three curves that jump to 77, 78 and 79 mg at 0.3 s, rise in parallel to 79.4, 80.3 and 80.9 mg at 3 s and then fall within a tenth of a second to nearly the same weight, 79.1 to 79.2 mg" width="800" height="297">

**Weight against holding pressure.** The same case at three holding
pressures:

| Holding pressure | Weight gained in the hold | Weight at 3 s | After the gate let go | Voids at 4 s |
|---|---|---|---|---|
| 200 bar | 4.8 % | 79.42 mg | 79.12 mg | 0.38 % |
| 400 bar (the case) | 5.9 % | 80.25 mg | 79.24 mg | 0.25 % |
| 600 bar | 6.8 % | 80.92 mg | 79.27 mg | 0.22 % |

More pressure, more weight, as long as it is held. Let go before the
gate has frozen, the three parts end within 0.2 % of each other: what the
pressure had pressed in comes back out, because this gate is as wide as
the part and does not freeze in 3 s.

<img src="../figures/gallery/mould_packing_gate.png" alt="Left: the pressure in the cavity over four seconds at three places, which lie on one curve: 70 bar in the filling, a step to 385 bar at 0.35 s, a short plateau to 0.6 s and then a steady fall to zero at 2.4 s, where the curve stays; a dashed line shows the pressure in front of the gate, which holds 400 bar until 3 s. Right: the weight of the part over the time for five holding times; all curves climb together to 80.8 mg at 0.8 s; the curve let go at 0.45 s falls back to 78.7 mg, the one let go at 0.6 s to 79.7 mg, the three let go at 0.9, 1.5 and 3 s stay at 80.8 to 80.9 mg" width="800" height="319">

**A gate that freezes.** `mould_packing_gate.toml` puts a gate in front
of the same cavity: 0.6 mm high and 4 mm long, two blocks cut out of the
mesh at the temperature of the mould. Now the curve is that of a real
cycle. The thin gate freezes first: 0.7 s after the start no melt comes
through it and the weight of the part stands. From there the cavity is on
its own, and its pressure falls with the cooling, from 380 bar to that of
the air at 2.4 s, while the machine still pushes with 400 bar in front of
the gate. Then the part shrinks away from the wall (voids, 1.3 % of the
volume at 4 s). When the machine lets go at 3 s, nothing happens: no melt
runs back.

| Gate pressure let go at | Weight of the part at 4 s |
|---|---|
| 0.45 s | 78.72 mg |
| 0.6 s | 79.68 mg |
| 0.9 s | 80.83 mg |
| 1.5 s | 80.85 mg |
| 3 s (the case) | 80.89 mg |

The weight stops rising with the holding time where the gate is frozen:
holding longer than 0.9 s buys nothing here, holding 0.45 s loses 2.7 %
of the part. (The last 0.07 % are the creep through the cap of the
viscosity, which stands for "frozen" until stage P4.)

<img src="../figures/gallery/melt_pressure_diffusion.png" alt="Left: the pressure over the time at 10, 20 and 40 mm from the gate; the gate rises to 5 bar within 0.02 s, the three places follow late, the farthest starting after 0.03 s and reaching 4.1 bar at 0.2 s; circles of the run lie on the lines of the exact law. Right: the pressure along the slit at 0.1 s and 0.2 s, falling from 5 bar at the gate to 2.5 and 4.1 bar at the closed end, circles on lines, the circles a little above the lines towards the end" width="800" height="319">

**The exact checks.** A melt between two walls can only creep, so a
pressure does not arrive at once in a compressible melt, it spreads like
heat: ∂p/∂t = D ∂²p/∂x² with D = H²/(12 η κ) for a Newtonian melt in a
slit. `melt_pressure_diffusion.toml` (5000 Pa s, a compressibility ten
times that of a real melt, so that the spreading takes many steps) follows
the exact curve within 1.5 % of the gate pressure on 8 cells across, and
within 0.4 % on 16. `melt_heated_cavity.toml` heats a melt in a closed
box by 100 K: the pressure rises by 9.998 bar, β ΔT/κ gives the same to
four digits, and the mass in the box stays the same to eight. The same box
cooled by 100 K stays at the pressure of the air to a hundredth of a
pascal and leaves a void of 0.0999 % of its volume, 1 − exp(−β ΔT).

**How it is solved.** Two things are new in the pressure equation of a
phase with a `pvt` table, and only there (the fillings of 544 and 547 give
the numbers they gave).

*The volume.* A cell of melt loses the share 1 − v(T, p)/v_old of its
volume in a step. That rate enters the pressure rows together with its
slope, the compressibility over the time step, the same way the open
vents of [547](#weld-lines-short-shots) do, and the volume fraction is
moved with the same sink. Where the pressure would fall below the
reference pressure of the law (the air), the melt gives up volume
instead of taking tension: the gas phase takes the room, at most twice
as fast as the cooling melt of the cell gives it up.

*The mobility.* The pressure correction of a time step moves a cell by
Δt/ρ per pressure gradient. That is right for water and wrong by four
orders of magnitude for a melt between two walls, which moves by
H²/(12 η): the corrected speeds were a plug sliding along the wall, and
the pressure of a full cavity took hundreds of steps to settle (the limit
named in 547). For a phase with a `pvt` table the mobility is now the
answer of the momentum rows themselves to a unit pressure gradient, one
more solve with the momentum matrix per outer iteration; summed over a
gap it is the conductance H³/(12 η) of the lubrication theory. It is
used three cells and more behind the front; at the front the old one
stays, which keeps the fillings as they were.

The viscosity keeps the pressure coefficient of stage P1 as a constant.

**Limits.** "Frozen" is still the cap of the viscosity: a frozen gate
lets a creep of 0.05 % of the weight pass in two seconds (a no-flow
temperature and the heat of crystallisation come later). The gate is cut
out of a mesh of cells 0.25 mm high, so its 0.6 mm are two and a half
cells: the freeze time of 0.7 s is that of this mesh, not a converged
one. The convective part of the density change (u·∇v) is left
out, 0.2 % of the mass gain in the exact check. After the release the
melt stays at the pressure of the air within 0.04 bar at the probes and
0.13 bar in the frozen cells at the walls (50 bar below without the void
rule). A void has the pressure of the air and no surface of its own: it appears as a volume fraction
just below one where the melt is hottest, not as a bubble. A row of
cells that passes the transition of the Tait law under pressure changes
its volume at once; the weight curve shows it as dips of 0.03 %. The
frozen layer does not carry stress and the mould does not give way: the
part's stress and its shrinkage after ejection are stage R2. The new
terms run in device kernels, the energy rows of the two fluids on the
host; not run on a GPU yet, one rank. The Tait
numbers are round ones, not a grade, and there is no measured cavity
pressure curve to hold the cycle against yet.

Cases: `mould_packing_slit.toml`, `mould_packing_gate.toml`,
`melt_pressure_diffusion.toml`, `melt_heated_cavity.toml`; one check
command
`python3 tools/check/mould_packing.py`;
[recipe 555](../recipes/plastics.md#packing-holding).

---

<a id="crystallisation"></a>
## 560. Crystallisation by cooling rate: a crystalline skin, a core kept warm by its own heat

Polyethylene, polypropylene, the polyamides: most moulded plastics
crystallise as they cool, and how much and when depends on how fast. A
phase with a `crystallisation` table carries the model of Nakamura with
the melt: θ = ∫ K(T) dt as the transported scalar `nakamura`, the relative
crystallinity χ = 1 − exp(−θⁿ), the rate K(T) after Hoffman and Lauritzen
or as a bell curve. The crystals set their heat of fusion free in the
energy equation, and they thicken the melt (the viscosity law times
1 + f exp(−h/χᵐ)). `[output] derived = ["crystallinity"]` writes the mass
share of crystal; the probes have it as a column.

<img src="../figures/gallery/mould_crystallisation.png" alt="Above: the slit, 40 mm long and 2 mm high, coloured by the mass share of crystal at 4.6 s: the layers at both walls are yellow (0.5, fully set), the next layers green, the core dark (melt). Below it the temperature at the same time: 50 °C at the walls, 130 °C in the core, 200 °C at the gate. Below: temperature and crystallinity over twelve seconds at the wall and in the middle. The wall layer falls to 93 °C within a second, stays there for half a second while its crystallinity rises to 0.5, and cools on. The core falls to 117 °C by six seconds, stays there for three seconds while it crystallises, and cools on; a grey curve without the heat of crystallisation falls straight through and crystallises two seconds earlier." width="800" height="600">

**In the mould.** `mould_crystallisation_slit.toml` is the packing slit of
[555](#packing-holding) (walls at 50 °C, melt of 230 °C, held at 400 bar
until 10 s) with a melt of which half can crystallise, 200 kJ per
kilogram of crystal; the run takes 110 s on one thread.

| Place | Reaches its plateau | Plateau | Set at | Without the heat |
|---|---|---|---|---|
| layer at the wall | 1.1 s | 93 °C | 2.4 s | 2.3 s |
| core | 5.8 s | 117 °C | 9.5 s | 7.2 s |

The skin is quenched: it crosses the range of fast crystallisation in a
second and sets at 93 °C. The core cools through the wall layers, reaches
the range slowly and then feeds on its own heat: three seconds at 117 °C,
2.3 s longer in the mould than the same melt without a heat of
crystallisation. The crystals lock the melt, so the pressure that is
still in the cavity when the core has set stays there when the gate lets
go at 10 s: about 100 bar in the middle and 145 bar at the end at 12 s, the pressure that stage R2 will turn
into stress.

<img src="../figures/gallery/crystallisation_checks.png" alt="Three graphs, each with a thick grey exact curve under a thin coloured curve of the run that covers it. Left: the relative crystallinity at 400 K over 20 s, an S-shaped curve from 0 to 1 with its half at 6.5 s. Middle: the temperature of an insulated melt, from 380 K up to 405 K within ten seconds. Right: the crystallinity of a polypropylene over the temperature for cooling at 5, 20 and 600 K per minute: steps from 0 to 1 at 117, 108 and 72 °C; triangles for the measured peaks at 113, 105 and 86 °C." width="800" height="248">

**The exact checks.** Three boxes of melt at rest:

| Case | Exact | Run |
|---|---|---|
| `crystallisation_isothermal.toml`: 400 K held | χ = 1 − exp(−(K t)³), K = 0.13514/s | the curve to 3e-14; half at 6.56 s (6.55 s) |
| `crystallisation_insulated.toml`: 380 K, no heat out | warmer by X∞ ΔH/c_p = 25 K | 25.00005 K; on the way within 0.0001 K of the balance |
| `crystallisation_cooling.toml`: 210 °C cooled at 5, 20, 600 K/min | the integral of K over the ramp, by quadrature | fastest crystallisation at 117.1, 107.7, 71.5 °C, each within 0.05 K of the integral |

**Against measurements.** The cooling case has the published kinetics of
an isotactic polypropylene (Koscher & Fulchiron, Polymer 43 (2002) 6931,
as printed in Boutaous, Brahmia & Bourgin, C. R. Mécanique 338 (2010)
78): growth after Hoffman and Lauritzen and nuclei whose number grows
with the undercooling. Calorimeter peaks of another polypropylene from 2
to 6000 K/min have the fit 122.73 − 5.76 ln(rate in K/min) °C (Polymers
12 (2020) 1515, eq. 19). The band, set before the first comparison: the
peak within 10 K.

| Cooling rate | Model | Measured (fit) | Difference |
|---|---|---|---|
| 5 K/min | 117.1 °C | 113.5 °C | +3.6 K |
| 20 K/min | 107.7 °C | 105.5 °C | +2.2 K |
| 600 K/min | 71.5 °C | 85.9 °C | −14.4 K, outside the band |

At the rates of an ordinary calorimeter the model is inside the band,
with kinetics of one grade against peaks of another. At 600 K/min it is
not: the kinetics were measured in slow cooling, and fast cooling brings
nuclei and a second crystal form that this model does not have. The wall
layer of a moulding cools faster still; its crystallinity is to be read
with that in mind.

**What it does not do yet.** The rate does not follow the pressure or the
shear (flow-induced crystallisation, which rules the skin of a real
moulding). The specific volume of the `pvt` table does not follow the
crystallinity: its Tait law still switches at its own transition
temperature. One crystal form, one Avrami exponent. The mould case uses
round numbers, not a grade. The heat of a step enters the energy equation
one outer iteration late (the cases use three). The crystallinity and its
heat run in a device kernel; not run on a GPU yet, one rank.

**A no-flow temperature.** `no_flow_temperature` in a `rheology` table
sets the viscosity to its `max` below that temperature whatever the shear
rate: the simple switch of the moulding handbooks for melts that set
without crystals (it was promised with [555](#packing-holding)).

Cases: `mould_crystallisation_slit.toml`, `crystallisation_isothermal.toml`,
`crystallisation_insulated.toml`, `crystallisation_cooling.toml`; one
check command
`python3 tools/check/crystallisation.py`;
[recipe 560](../recipes/plastics.md#crystallisation).

---

<a id="mould-cycle"></a>
## 562. A whole moulding cycle: steel, coolant, and a mould that warms up to its periodic state

Until here the cavity walls had a temperature that the case gave them. A
real mould is steel that takes the heat of every shot, holds part of it
and passes it to a coolant, and it is warmer in the hundredth cycle than
in the first. `[mould]` puts that steel behind the walls of a cavity: a
plate per wall face, cut into layers with their heat capacity, and a
coolant with its heat transfer coefficient behind the plate. A run is one
cycle; the next starts from the steel that the one before left
(`start_from`), after a pause with the mould open (`open_time`). The
table `mould.csv` is the heat account of the cycle, and
`ejection_temperature` names the time from which the part can be taken
out.

<img src="../figures/gallery/mould_cycle.png" alt="Above: the part, 40 mm long and 2 mm thick, between two plates of steel 10 mm thick, at the end of the sixth cycle. The part is dark (50 to 90 °C) with a bright spot of 180 °C at the gate on the left; the steel is brightest next to the part (52 °C, and 75 °C beside the gate) and darkest (41 °C) at its far side, where the coolant is. Middle: the temperature of the cavity wall over six cycles of 12 s with pauses of 3 s: a saw-tooth that jumps up when the melt arrives and falls for the rest of the cycle, climbing from 40 °C to a top of 52 °C in the first cycle and 58 °C from the fourth on. Below: bars per cycle of the heat that came in with the melt (43 J), went to the mould (34 J), was left in the part (6 J), left with the volume given up (2 to 3 J) and went to the coolant: 15 J in the first cycle, 29 J in the second, 34 J from the fourth on, as much as the mould gets." width="800" height="771">

**Six cycles.** `mould_cycle_slit.toml` is the crystallising slit of
[560](#crystallisation) (melt of 230 °C, filled at 80 bar, held at
400 bar until 10 s, mould opens at 12 s) between 10 mm of steel
(30 W/(m K), 7800 kg/m³, 460 J/(kg K)) with a coolant of 40 °C and
5000 W/(m² K) behind it; the mould stands open for 3 s between two
cycles. Each cycle is a run of two minutes on one thread.

| Cycle | Cavity wall when the shot comes | Hottest | Steel holds at the end | Coolant takes | 95 % of the part below 90 °C from |
|---|---|---|---|---|---|
| 1 | 40.0 °C | 51.6 °C | 20.3 J | 14.8 J | 10.9 s |
| 2 | 46.5 °C | 56.6 °C | 25.6 J | 29.1 J | 11.4 s |
| 3 | 48.2 °C | 57.9 °C | 27.0 J | 32.9 J | 11.5 s |
| 4 | 48.6 °C | 58.2 °C | 27.3 J | 33.9 J | 11.6 s |
| 6 | 48.8 °C | 58.3 °C | 27.4 J | 34.2 J | 11.6 s |

The mould needs four cycles to find its periodic state. From then on the
coolant takes in a cycle what the part gives the steel (34.2 J), the wall
swings between 49 and 58 °C, and the part is ready to come out 0.7 s later
than in the cold mould of the first shot: a first shot says little about
the cycle time of a running machine.

**The heat account of a cycle** (cycle 6, joules above the coolant
temperature):

| | J |
|---|---|
| came in with the melt (through the gate, with the heat its crystals can set free) | 42.68 |
| went into the mould | 34.23 |
| still in the part when the mould opens (mean 75 °C) | 5.76 |
| left the books with the volume the melt gave up (`shrinkage_heat`) | 2.65 |
| missing | 0.05 (0.1 %) |

The mould side of the account is exact: what crosses the cavity wall is
what enters the steel, and steel and coolant keep their books to
round-off (10⁻¹¹ of the heat of a cycle). The cavity side misses 0.1 %.
Until [579](https://github.com/chiefenne/Foehncraft/pull/579) it missed
1.3 %, all of it lost while the cavity fills: the melt front moved with
the flux of one step and its heat with the flux of the next. Now both
move with the same flux. The energy equation carries heat by volume
with the constant `density` of the phase: the melt that the holding
pressure pushes in to make up the shrinkage brings its heat, and the heat
of the volume given up leaves the books (6.2 % here). The column
`shrinkage_heat` says how much; the part cools as if it were lighter by
that share.

<img src="../figures/gallery/mould_checks.png" alt="Left: the temperature in 10 mm of steel under a steady heat flow, ten dots on a straight line from 59 °C at the cavity wall to 53.4 °C at the far side, the coolant at 50 °C as a dashed line below. Right: the heat of a closed mould over 30 s as three bands: the heat in the part shrinks from 3.6 J to nothing within 20 s, the heat held by the steel grows to 2.2 J at 6 s and shrinks again, the heat taken by the coolant grows to 3 J; the dashed line of the sum is level." width="800" height="319">

**The exact checks.**

| Case | Exact | Run |
|---|---|---|
| `mould_wall_steady.toml`: melt 2 mm, steel 10 mm and the coolant film in a row, 230 °C against 50 °C | q = 180 K/(0.01 + 0.000333 + 0.0002) m² K/W = 17 088.6 W/m²; first steel layer at 331.979114 K | 331.979114 K; heat flow into the mould and to the coolant within 10⁻⁹ of the exact one |
| `mould_cooled_box.toml`: a closed slab of melt between two mould halves | part + mould = 3.6 J at every step; mould = held + coolant | both to 10⁻¹² J over 1500 steps |

**How it works.** The two-fluid solver knows no solid regions, so the
steel is a wall model: one plate per wall face, heat only along its
normal. The energy equation sees the wall as a convection condition
towards the first layer of the plate, 2k/Δ (T₁ − T_wall), implicit in its
matrix; after the step the flux that this condition took is the given
flux of the plate, which takes one implicit step of its own. The flux
goes to the steel and the temperature to the melt, so the heat is kept
exactly whatever the time step.

**What it does not do yet.** No heat along the steel (a plate per face:
no spreading towards a cooling channel, no hot corner between two walls),
and no cooling channels as geometry: one coolant temperature and one
coefficient for all walls. The gate is a boundary at the melt temperature
and stays hot (the bright spot in the picture); `ejection_share` leaves it
out of the ejection rule. The ejection is a time, not a force: ejector
pins and the stress of the part come with stage R2. No measured mould
temperature or cycle found to compare with. The plates are advanced on
the host; not run on a GPU yet, one rank, no restart inside a cycle.

Cases: `mould_cycle_slit.toml`, `mould_wall_steady.toml`,
`mould_cooled_box.toml`; one check command
`python3 tools/check/mould_cycle.py`;
[recipe 562](../recipes/plastics.md#mould-cycle).

---

<a id="moulding-stress"></a>
## 564. The stress a moulding keeps: frozen-in pressure, shrinkage and the bow of a strip

<img src="../figures/gallery/moulding_stress.png" alt="Three long sections of a moulded strip 40 mm long and 2 mm thick, the gate at the left. Top the frozen-in pressure: nearly 400 bar in the layers at both walls, falling to about 200 bar in the core towards the far end. Middle the stress along the free strip at 20 °C: blue (compression, up to 8 MPa) in the layers at the walls, red (tension, up to 3 MPa) in the core. Bottom the strip moulded with its upper wall 30 K warmer, drawn with its bow 20 times too large: it hangs through like a bowl, hollow on its upper, warm side." width="800" height="512">

<img src="../figures/gallery/moulding_stress_profiles.png" alt="Four graphs. Across the 2 mm of the strip, half way along: the frozen-in pressure, 390 bar at the walls and 245 to 265 bar inside for the cycle with its mould, and 270 to 300 bar inside for the strip with a warm upper wall; the temperature the layers set at, 78 °C at the walls and 116 °C in the middle, and 97 to 118 °C in the upper half of the strip with the warm wall; the stress along the strip, from 7 MPa compression at the walls to 2.9 MPa tension in the middle. Right the line of the bowed strip, 161 µm below the line through its ends in the middle, on the line of a beam with the curvature of its layers." width="800" height="234">

When the mould opens, a moulding is not at peace. Every layer of it set
at another moment: the skin early, under the full holding pressure, the
core seconds later, under what was left of it, and warmer. This stage
(R2) computes what that leaves behind: the stress the part keeps, how
much it shrinks, and how it bows when one side of the mould was warmer.

**How.** The structure solver marches through the fields of the flow run
(`[solidification]`, the march of [gallery 515](structure.md#residual-stress)),
now with the melt pressure. The melt carries its pressure and nothing
else. A point sets when its crystallinity passes a threshold
(`set_field`, `set_above`; without them: when it falls through the
`solidus` of its material), and it starts from the stress of the melt at
that moment, the frozen-in pressure p_s
(Baaijens 1991; Jansen and Titomanlio 1996):

σ = −p_s I + C : (ε − ε_s − α (T − T_s))

The mould holds the part on the surfaces named in `held` and lets go of
all of them at once (`release`, default: when the fields end); then the
part cools to `cool_to`. An optional `relaxation_time` over the
temperature lets the stress deviator relax (one Maxwell element).

```toml
[solidification]
series = "../../../output/mould_cycle_slit/series.json"
pressure = "pressure"
pressure_reference = 101325.0  # the fields hold absolute pressures
set_field = "crystallinity"
set_above = 0.25
cool_to = 293.15
held = [
    { part = "strip", surface = "ymin", fix = ["all"] },
    # ... the other faces of the cavity
]
```

**The strip of the moulding cycle** (`moulded_strip.toml` on the fields of
`mould_cycle_slit.toml`, [gallery 562](#mould-cycle); 640 twenty-node
hexahedra, 16 over the thickness, E = 2 GPa, ν = 0.35, α = 8·10⁻⁵/K, round values and no grade).
Half way along, the layers at the walls set under 390 bar and at 78 °C,
the core under 266 bar and at 116 °C. A layer that set under a higher
pressure wants to grow more when the mould lets go, by
(1 − 2ν) p_s / E, and one that set colder has less cooling ahead of it:
the free strip at 20 °C carries 7.0 MPa of compression at its skin and
2.9 MPa of tension in its core, adding up to nothing over the thickness,
and nothing across. It is 89.6 µm (0.22 %) shorter than the cavity; the
sum of its layers, each with its growth (1 − 2ν) p_s / E and its
shrinkage α (T_room − T_s) read from the result, gives 87.3 µm.
(With half the layers 96.2 and 88.3 µm: the skin that sets first is thinner
than such an element.)

**With a relaxation time** (30 s at 50 °C, 3 s at 90 °C) the largest von
Mises stress in the mould before it lets go falls from 23.8 to 17.8 MPa;
the free strip keeps 6.3 MPa at its skin and is 81.4 µm shorter.

**One wall 30 K warmer** (`moulded_strip_warped.toml`: the crystallising
slit with its upper wall at 80 °C). The upper layers set later, under a
lower pressure and warmer; they grow less and shrink more. The free strip
bows towards the warm side: its middle stands 161 µm off the line through
its ends, with a curvature of 0.828 per metre. A beam with the layers of
the result, κ = 12/h³ ∫ ε(y) (y − h/2) dy, gives 0.828 per metre (right
graph).

**Checks.** Exact: a slab that sets layer by layer under a falling
pressure keeps (1 − 2ν)/(1 − ν) (mean p_s − p_s) in its plane and the
strain α ΔT + (1 − 2ν) mean p_s / E, both to 10⁻⁶; a strip that sets from
one side bows with the curvature of its layers to 0.1 %; a block moulded
through field files is born at the pressure and temperature of the moment
its crystallinity passes the threshold, to 10⁻⁹; a held shear stress
relaxes by exp(−t/λ) for any step. On the cases: the two layer formulas
above, within the bands 5 % (length; found 2.6 %) and 10 % (curvature;
found 0.1 %) that were set before the comparison.

**What it does not do.** The mould lets go of the whole part in one step:
there are **no ejector pins, no ejection force and no friction** in this
stage (maintainer decision of 2026-12-25). The mould holds the part even
where the part pulls away from it (no loss of contact, so no shrinkage
in the mould under a falling pressure). Small strains; the stress does
not act back on the flow, so no sink marks. Under a melt pressure an
element sets as a whole, so the layers are as thick as the elements. The
shear stress of the flow (frozen-in orientation, flow-induced stress) is
left out, as are the dependence of E, ν and α on crystallinity and
pressure. One Maxwell element, linear between the points of its table.
No comparison with a measured stress profile: layer-removal measurements
are published (Zoetelief, Douven and Ingen Housz 1996; Jansen and others
1999), but a comparison needs the laws of their grades, which this stage
does not have. Runs on the CPU.

Cases: `structure/moulded_strip.toml`, `structure/moulded_strip_warped.toml`;
one check command `python3 tools/check/moulding_stress.py`;
[recipe 564](../recipes/plastics.md#moulding-stress).

---

<a id="fibre-orientation"></a>
## 566. Short fibres: turned along the flow by shear, across it where the melt spreads

<img src="../figures/gallery/fibre_orientation.png" alt="Top the plan view of a flat cavity 60 mm long and 40 mm wide with a gate 8 mm wide in the middle of its left edge, coloured by the share of the fibres that lie across the flow: yellow, above 0.9, in a band through the middle of the cavity behind the gate, dark blue along both side walls. Short white lines show the main direction of the fibres: upright in the middle band, lying along the flow near the walls, fanned out around the gate. Below the section of a slit 2 mm thick that fills from the left, coloured by the share of the fibres along the flow: bright, near 0.9, in a layer at each wall, darker, 0.4 to 0.6, in a band through the middle, and dark at the front; the air ahead of the front is grey." width="800" height="656">

<img src="../figures/gallery/fibre_orientation_shear.png" alt="Left a channel 40 mm long and 10 mm high coloured by the share of the fibres along the flow: one third at the inlet, rising along the way, fastest near the slow lower wall where it reaches 0.88. Right the share along the flow and the shear component over the length for three heights: the computed points lie on the lines of the law of Folgar and Tucker." width="800" height="240">

A melt with short glass or carbon fibres makes a part that is stiff and
strong along its fibres, and where they point is decided by the flow in
the mould. This stage (P6) carries the orientation of the fibres with the
flow and turns it.

**The law.** The state of a point is the orientation tensor A of Advani
and Tucker (1987), the mean of the products p p of the fibre directions:
its diagonal says which share of the fibres lies along x, y and z. `[fibres]`
turns it by the law of Folgar and Tucker (1984), Jeffery's motion of a
slender body plus a diffusion for the fibres knocking into each other:

DA/Dt = W·A − A·W + ξ (D·A + A·D − 2 A₄:D) + 2 C_I γ̇ (I − 3 A)

```toml
[fibres]
interaction = 0.01     # C_I
closure = "hybrid"     # or "quadratic", "linear"
# aspect_ratio = 20    # ξ = (r² − 1)/(r² + 1); default: slender
# initial = [xx, yy, zz, xy, yz, zx]   # default: all directions
```

The six components are transported scalars, `fibre_xx` to `fibre_zx`, and
fields of the result. The flow carries them; after every time step the
tensor of every cell is turned by the law over the step with the velocity
gradient of the cell. In a filling the law acts where the melt is.

**Shear lays the fibres along the flow** (`fibres_shear_flow.toml`, second
picture). Between two moving walls u = 0.05 + 10 y m/s, and fibres enter
in all directions. A fibre at the height y has been sheared for the time
x/u(y): every cell is compared with the law integrated on its own along
its streamline. The largest distance of a component is 0.007 over the
1 600 cells (band 0.02, set before the run), strains up to 7.6, and the
share along the flow reaches 0.89.

**Spreading lays them across it** (`fibres_diverging_flow.toml`, first
picture, top). Behind a narrow gate the stream slows down and widens: a
stretch across the flow direction. In the middle of the cavity 0.91 of
the fibres lie across the flow and 0.01 along it; near the side walls
the shear wins, 0.90 along. This is how the core of a moulded plate
gets its fibres across the flow.

**A mould that fills** (`mould_filling_fibres.toml`, first picture,
bottom): the cold slit of [gallery 544](#mould-filling) with fibres. The
shear between the frozen layer and the middle lays 0.89 of the fibres
along the flow within a few millimetres: the two skins of a moulded
plate. In the middle there is hardly any shear, and the fibres keep much
of the orientation they came with (0.4 to 0.6 along the flow); at the
front the fountain flow brings fresh melt from the middle to the walls.
Skins along the flow around a core that is not: the picture every cut
through a fibre-filled moulding shows.

**Checks.** Exact for the law itself: fibres that all lie in one
direction follow p = F p₀/|F p₀| in a shear and in a stretch (10⁻⁶ over
strains of 6 and 3, quadratic closure); fibres in all directions start
at dA/dt = (2/5) D (10⁻¹⁴, linear and hybrid closure); the trace of the
rate is 0. Through the solver: the mean orientation the shear flow
carries out against the law, within 0.01.

**What it does not do.** The orientation does not act back on the flow
(no anisotropic viscosity). The slower orientation kinetics of
concentrated compounds (the reduced strain closure and its successors,
anisotropic rotary diffusion) are left out, some of them for patents in
force; Folgar and Tucker with these closures orients faster than a real
compound and, with the hybrid closure, somewhat too strongly. No fibre
breakage or fibre length. No comparison with a measured orientation:
the centre-gated disc of Bay and Tucker (1992) needs a disc case and the
laws of their compound. The step that turns the tensor runs in a device
kernel (not run on a GPU yet), one rank, transient cases only.

Cases: `fibres_shear_flow.toml`, `fibres_diverging_flow.toml`,
`mould_filling_fibres.toml`; one check command
`python3 tools/check/fibre_orientation.py`;
[recipe 566](../recipes/plastics.md#fibre-orientation).

---

<a id="fibre-warpage"></a>
## 568. A plate that buckles from the shrinkage of its own fibre pattern

<img src="../figures/gallery/fibre_warpage.png" alt="Four views of a plate 60 mm by 40 mm. Top left the fibre pattern the flow from a gate in the middle of the left edge left behind: a bright band through the middle where the fibres lie across the flow, dark at both sides where they lie along it, short white lines show the direction. Top right the first buckling shape: flat along the left and the lower edge, rising smoothly to the upper right corner. Bottom left the height of the cooled plate above its lowest point: about 5.5 mm along the left and lower edges, falling to zero at the upper right corner. Bottom right the same plate in three dimensions with heights to scale, a gently twisted sheet with one corner off the plane of the other three." width="800" height="529">

<img src="../figures/gallery/fibre_warpage_path.png" alt="Left a graph of the largest displacement of the plate over the cooling in kelvin, on a logarithmic axis: it grows in proportion up to 0.27 mm at 70 K, then jumps to 2.3 mm at 80 K and reaches 5.7 mm at 100 K; two red lines at 77 and 78 K mark the buckling factors, a dashed line the small-deflection answer, which stays near 0.35 mm. Right a long section of a strip 25 mm by 2 mm with the stress along the flow: red, tension up to 10 MPa, in a band through the middle, light blue, compression of 2 MPa, in the two layers at the walls." width="800" height="250">

A plastic with short glass fibres does not shrink alike in all
directions. Along its fibres it is stiff and hardly shrinks, across them
it shrinks like the plastic alone. Where the fibres point was decided by
the flow ([gallery 566](#fibre-orientation)), and it differs from place
to place. When the part cools, its pieces want sizes that do not fit
together, and a thin part answers by leaving its plane. This stage (R4)
gives the structural solver the three things that takes: a stiffness and
an expansion that follow the fibres, the buckling factor, and large
deflections.

**Stiffness by fibre direction.** A material with `fibres` is their
matrix:

```toml
[materials.filled]            # the matrix
young = 3.0e9
poisson = 0.38
density = 1300.0
expansion = 8.0e-5

[materials.filled.fibres]
young = 72.0e9
poisson = 0.22
expansion = 5.0e-6
volume_fraction = 0.2
aspect_ratio = 25.0            # length over diameter

[[fibre_fields]]               # where they point: from the flow run
parts = ["plate"]
file = "../../../output/fibres_diverging_flow/fields.vtkhdf"
```

Three steps from the literature. The material with all fibres one way
has five constants from the equations of Halpin and Tsai (Halpin and
Kardos 1976) and two expansion coefficients after Schapery (1968). Its
stiffness averaged over the directions the fibres really have needs the
second and the fourth orientation tensor (Advani and Tucker 1987), the
expansion the average of stiffness times expansion (Camacho and others
1990). The fourth tensor comes from the second by the same closures as
in the flow solver. Every element takes the orientation of the flow cell
nearest to its centre; a part with one orientation takes the key
`orientation` in place of a field. Without fibres every step gives the
matrix back, with all fibres one way the aligned material, with fibres
every way alike an isotropic one: all three exact in the tests.

**The plate** (`fibre_plate_warpage.toml`: 60 mm by 40 mm, 1 mm thick,
600 twenty-node hexahedra, on the fibre pattern of
`fibres_diverging_flow.toml`; matrix and fibres are round numbers and no
grade). Cooled by 100 K and free:

- `static = true`, the small-deflection answer: the plate shrinks and
  shears in its plane and stays flat (0.3 µm out of it).
- `buckling = 3`: the factors 0.77, 0.78 and 1.36. A factor below 1 says
  the load is more than the flat part takes: this plate buckles after
  77 K of the 100 K.
- `large_deflection = true` with `imperfection = 1.0e-5` (the first
  buckling shape, 10 µm): the cooling grows in ten steps. Up to 70 K the
  plate stays flat, between 70 K and 80 K it leaves its plane, where the
  buckling factor said it would, and at 100 K one corner stands 5.6 mm
  off the plane of the other three: a twist.

The two analyses do not know of each other: the factor comes from an
eigenvalue problem on the flat plate, the path from Newton steps on the
bent one.

**The strip** (`fibre_strip_shrinkage.toml`: 25 mm of the slit of
`mould_filling_fibres.toml`, 2 mm thick, with its two skins along the
flow around a core that is not). Cooled by 100 K it shrinks 0.17 % along
the flow and 0.85 % across its thickness, where the matrix alone would
shrink 0.80 % each way. The skins hold the length; the core, which would
shrink more, is left with up to 7.6 MPa of tension, the skins with 2 MPa of
compression.

**Exact checks** (tests, bands set before the first run). A bar stretched
by 30 % follows the material of St. Venant and Kirchhoff to 1e-9. A
cantilever bent by a tip load of 3 EI/L² (the tip comes up by 0.60 of the
length) follows the elastica within 1 %, a column loaded 20 % past its
buckling load within 2 %. Euler's column within 1 % for its first two
factors; a bar held at both ends buckles at the temperature of Euler's
load with the shear correction of Engesser within 1 % (against Euler
alone it is 2.2 % low: the bar is stocky, and the first run showed that
the reference had to carry the shear). A block with fibres expands by α₁
along them and α₂ across, to 1e-8.

**What it does not do.** Both new analyses are for solid elements only,
not for beams and plates of the structural solver, and not with contact.
Loads keep their direction (a pressure does not follow the surface). The
material is linear (St. Venant and Kirchhoff): large displacements and
rotations, small strains. The load grows in equal steps without arc
length control: a path that snaps back is not followed. The stress march
of a moulding ([gallery 564](#moulding-stress)) takes isotropic materials
only, so the frozen-in pressure and the fibres do not act together yet:
this stage cools a part that is free of stress at the start. The moduli
are those of Halpin and Tsai, the simplest that are in use; the
orientation of the flow stage builds up faster than measured (no slowed
kinetics), and a plate here has one orientation through its thickness
when its field comes from a flow in the plane. No comparison with a
measured warpage. Runs on the CPU with a direct solver; the plate takes
2.5 minutes.

Cases: `structure/fibre_plate_warpage.toml`,
`structure/fibre_strip_shrinkage.toml`; one check command
`python3 tools/check/fibre_warpage.py`;
[recipe 568](../recipes/plastics.md#fibre-warpage).

---

<a id="cure"></a>
## 572. A resin that cures in a hot mould: cured skins, then a core hotter than the mould

<img src="../figures/gallery/cure.png" alt="Three sections of a slit 40 mm long and 2 mm thick and a diagram. First section, 0.13 s: cool resin, dark, has filled the slit to 22 mm; only the layers at the hot walls and the front are warmer. Second section, 10 s, coloured by the degree of cure: green layers at both walls, above 0.6, a white line where the gel point is, and a blue core below 0.25; the first millimetre at the gate has not cured. Third section, 13 s, coloured by temperature: a bright yellow core above 210 °C between orange walls at 180 °C. The diagram over 30 s: the temperature at the wall rises quickly to the 180 °C of the mould, the temperature in the core follows slowly, then shoots up to 219 °C at 13 s and falls back; the cure at the wall passes the gel point at 9 s, the cure in the core stays low until 10 s, then rises steeply and overtakes the wall." width="800" height="752">

<img src="../figures/gallery/cure_curves.png" alt="Three diagrams of the degree of cure over time. Left, a resin at a constant 400 K: an S-shaped curve from 0 to 1 in 100 s, the points of the run on the line of the exact logistic curve. Middle, an insulated resin: cure and temperature creep up for 40 s and then rise steeply together, the temperature from 380 K to 480 K, with points of the start temperature plus 100 K times the cure on the temperature line. Right, a rubber at 440 K: nothing for the induction time of 13.3 s, then an exponential rise, the points of the run on the exact line." width="800" height="258">

Thermosets, rubber and casting resins do not set by cooling. They come
into a hot mould cool and thin, and a chemical reaction sets them there.
This stage (P7) carries the degree of cure α (0 the fresh resin, 1 fully
cured) with the flow.

**The law.** The rate of Kamal and Sourour (1973):

dα/dt = (k₁ + k₂ αᵐ) (1 − α)ⁿ,   k_i = A_i exp(−E_i/(R T))

```toml
[vof.phase.cure]
rate = 2.4e6                  # A₁ (1/s)
activation_energy = 7.0e4     # E₁ (J/mol)
autocatalytic_rate = 6.0e7    # A₂ (1/s): the cure speeds itself up
autocatalytic_energy = 7.0e4  # E₂ (J/mol)
exponent_m = 0.8
exponent_n = 1.6
heat = 1.5e5                  # J/kg for the whole cure
gel = 0.6                     # the viscosity times (α_g/(α_g − α))^(C₁ + C₂ α)
viscosity_c1 = 2.0
viscosity_c2 = 2.0
# induction_time = 1.0e-6     # rubber: t_i = t₀ exp(E_i/(R T)) before it cures
# induction_energy = 6.0e4
```

Without the second rate it is a reaction of order n. The degree of cure
is a transported scalar, `cure`, and a field of the result; after every
time step every cell cures for the step at its own temperature. The heat
of the cure goes into the energy equation. With a `gel` point the
viscosity of the phase rises with the cure (Castro and Macosko 1982), and
from the gel point on the resin has the largest viscosity of its law: it
does not flow any more.

**A hot mould that fills and cures** (`mould_filling_cure.toml`, first
picture). The slit of the moulding cases the other way round: the mould
at 180 °C, the resin at 90 °C, pushed in with 1 bar. It is full after
0.50 s and has hardly cured by then (0.001 at the wall). Then the heat
of the mould reaches in. The layers at the walls pass their gel point at
9.3 s; the core, still at 0.18 at 10 s, takes off, passes its gel point
at 12.0 s and overtakes the walls, because the heat of its own reaction
has nowhere to go fast enough: it reaches 219 °C at 13.3 s, 39 K above
the mould, before the walls cool it back. After 30 s the mean cure is
0.97. The first millimetre at the gate stays cool and uncured, as in a
cold runner. Too hot a core is what scorches thick rubber and resin
parts; the picture shows where and when.

**Three closed boxes against exact curves** (second picture).
`cure_isothermal.toml`: at a constant temperature the rate with
m = n = 1 has the logistic curve
α = k₁ (e^{(k₁+k₂) t} − 1)/(k₂ + k₁ e^{(k₁+k₂) t}); the run follows it
to 10⁻¹⁰ over all 1 000 steps. `cure_insulated.toml`: an insulated resin
warms by ΔH/c_p = 100 K over its cure; the temperature of every step is
the start plus 100 K times the cure of the step before to 5·10⁻¹¹ K, and
the cure runs away (a tenth after 35 s, nine tenths 23 s later).
`rubber_scorch_isothermal.toml`: a rubber compound waits its induction
time (13.27 s at 440 K) and then cures, on the exact curve to 2·10⁻¹².
At a temperature that changes the wait ends when ∫ dt/t_i(T) reaches 1
(the scalar `cure_induction`).

**What it does not do.** No comparison with a measured cure: the
kinetics are round numbers, not a compound, and a measured mould (cavity
temperature and cure of a rubber or epoxy part) with its own kinetics
has not been set up. The cure does not stop early at the glass
transition (no diffusion control), the resin does not shrink as it cures
(no specific volume by cure), and the stress march of the structure
solver does not know the cure. The heat of a step enters the next step
(first order in time; the sum is exact); the heat table `heat.csv` books
it in its column `released`. The step that cures the cells runs in a
device kernel (not run on a GPU yet), one rank, transient cases with `[vof]` only.

Cases: `cure_isothermal.toml`, `cure_insulated.toml`,
`rubber_scorch_isothermal.toml`, `mould_filling_cure.toml`; one check
command `python3 tools/check/cure.py`;
[recipe 572](../recipes/plastics.md#cure).

---

<a id="measured-moulding"></a>
## 590. A moulded strip against its measured pressures and its measured stress

<img src="../figures/gallery/moulding_measured.png" alt="Above a strip of ABS 300 mm long and 2.5 mm thick, 5 s after the start: the temperature with a hot yellow core and cold black skins, the pressure falling from 49 MPa at the gate on the left to 31 MPa at the far end, the density, highest at the cold walls. Below left the pressure over time at two places: the computed lines rise steeply at 1.2 s and fall along the measured circles, a little faster at the far place. Below right the stress along the strip over the thickness: about +1 MPa in the core and down to -10 MPa near both faces, the measured circles close to the line" width="800" height="697">

**The measurement.** Zoetelief, Douven and Ingen Housz (Polym. Eng. Sci. 36
(1996) 1886) moulded strips of ABS, 300 × 75 × 2.5 mm, with three pressure
transducers in the cavity, and measured the stress left in the cold strip by
milling off layer after layer and watching it bend. They print the laws of
their material: viscosity, specific volume, relaxation. That makes the
strip a test of the whole chain, filling, holding, cooling, stress, with
numbers that belong together.

`mould_abs_strip.toml` starts at the first transducer and is given its
pressure. The other two pressures and the stress are results.

| | Measured | Computed | Limit, set before the first run |
|---|---|---|---|
| Pressure at 50 mm after 2 s | 46.5 MPa | 47.9 MPa | 10 % |
| the same from 2 to 12 s | | 2.4 MPa off (rms) | 6 MPa |
| Pressure at 255 mm after 2 s | 44.0 MPa | 43.5 MPa | 10 % |
| the same from 2 to 12 s | | 5.2 MPa off (rms) | 6 MPa |
| Pressure at 255 mm gone after | 12.2 s | 10.5 s | 15 % |
| Stress in the core | 2.0 MPa | 1.2 MPa | 2 MPa |
| Stress over the thickness | | 1.1 MPa off (rms, 14 places) | 4 MPa |
| Lowest stress | −8.0 and −7.2 MPa | −11.5 and −11.3 MPa | factor 2 |
| Place of the lowest stress, over half the thickness | 0.90 and 0.94 | 1.00: **not met** | 0.80 to 0.98 |

**The limit that is not met.** Measured and computed stress fall together
from the core to a tenth below the faces. In the computed strip the
compression goes on to the very face; the calculation of the paper turns to
tension there, probably because its outermost skin sets while the mould is
still filling, under hardly any pressure. Here the skin sets under 45 MPa, just
after the mould is full. Steps of 0.05 s in place of 0.125 s and 30
cells in place of 20 over the thickness change the numbers of the table by
less than 0.2 MPa. So it is not the resolution; which part of the model
does it is open.

**What it took.**

- **The mould gives.** At 50 MPa a mould opens by hundredths of a
  millimetre. `mould_compliance` in
  `[vof.phase.pvt]` (1/Pa) is the share by which the gap widens per pressure.
  The less it gives, the faster the pressure falls. The paper gives 6.0·10⁻¹³ m/Pa
  and does not say whether for the whole gap or for half of it. The case reads
  it for the half gap; over the whole gap the pressure at the far transducer
  is 11 MPa off in place of 5. So this one number is chosen with the result in
  sight, between the two readings of the paper.
- **A frozen layer makes no heat of friction.** The viscosity of cold melt is
  a cap, not a property. The heat of friction now leaves out the faces at that
  cap; it broke the run down after 12 s before.
- **Flat cells keep their profile.** The cells of the strip are 3 mm long and
  0.1 mm high. The temperatures that the stress march took from them were
  wrong by a layer; distances are now measured in units of the cell.

**What it does not say.** It is one strip, in one plane along the flow. The
stress of the flow itself, frozen orientation, is left out, as in the paper's
simpler model, and the relaxation is one time over the temperature in place of
their six; here it changes the stress by less than 0.1 MPa.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/mould_abs_strip.toml      # 7 minutes
target/release/foehn call structure.run --input '{ "case": "examples/cases/structure/mould_abs_slab.toml" }'
```

One command checks all of it and draws the picture:
`python3 tools/check/moulding_measured.py`;
[recipe 590](../recipes/plastics.md#measured-moulding).

---

<a id="gas-assist"></a>
## 599. How thick is the skin that the gas leaves?

<img src="../figures/gallery/gas_assist.png" alt="Four cuts along a round channel at 20, 30, 40 and 50 ms: a light blue finger of gas runs through orange melt and leaves an even skin; below, the share of melt left behind over the capillary number in a flat and a round channel, computed points on the published curves" width="800" height="514">

**Hollow on purpose.** A thick handle takes minutes to cool and sinks in at
its surface. In gas assisted moulding nitrogen is blown into the melt: it
runs along the hot core, pushes the melt ahead into the rest of the mould and
leaves a hollow part. What decides over weight and strength is the skin that
stays on the wall.

**A free surface pulls in two directions.** The viscous stress is
μ(∇**u** + ∇**u**ᵀ). Free-surface runs usually leave the second part out,
which changes nothing in water and air. At the surface of a melt that is far
thicker than the gas it is as large as the first: without it the finger left 69 % of the
half gap in place of 40 %. `[vof] full_stress = true` takes the whole
stress.

**Against theory and measurement.** The skin depends on the capillary number
Ca = μU/σ, with the speed U of the tip. The limits, 10 % of each value, were
set before these runs.

| Channel | Ca | Melt left on the wall | Published | Off by |
|---|---|---|---|---|
| flat | 0.52 | 31.4 % | 29.4 % | 7 % |
| flat | 1.67 | 37.1 % | 37.0 % | 0.3 % |
| flat | 5.51 | 40.4 % | 40.9 % | 1 % |
| round | 0.42 | 48.1 % | 45.3 % | 6 % |
| round | 1.51 | 55.5 % | 54.6 % | 2 % |

Flat: the computed values of Halpern & Gaver (1994) in their closed form.
Round: the measurements of Taylor (1961) in the form of Aussillous & Quéré
(2000). The volume of the melt is kept to 1e-9.

**A trick that is not one.** A melt creeps: its inertia is ten thousand times
smaller than its friction. The time step of the solver, however, is limited
by the ratio of the two. The cases raise the density two hundred times; the
Reynolds number is then about 0.02, still nothing, and the step is two hundred times
longer. With the true density and the same step the skin came out wavy and
50 % too thick, without any message from the solver.

**What it does not do.** The gas has a constant density: give its speed at
the pin, not a pressure in a closed bubble. The melt in these two cases has a
constant viscosity and one temperature. A melt that thins with the shear rate
leaves a thinner skin, a cold wall a thicker one; both laws work in the same
run, but are not compared with a measurement here. How the gas finds its way
through a part with ribs is not checked either.

```
cargo build --release -p foehncraft-cli
F="target/release/foehn flow examples/cases/flow"
$F/gas_assist_slit.toml --out output/slit
$F/gas_assist_tube.toml --out output/tube
```

One command checks all of it and draws the picture:
`python3 tools/check/gas_assist.py`.

---

<a id="resin-infusion"></a>
## 600. Resin that runs ahead along a gap in the fibres

<img src="../figures/gallery/infusion.png" alt="A plate of 300 by 200 mm seen from above, coloured by the time at which the resin arrives, from yellow at the gate on the left to dark violet: the resin runs ahead along the upper edge, flows around a round insert and leaves a dry corner on the right; beside it two curves of the front over the time with the computed points on them" width="800" height="480">

**Fibres first, resin second.** Blades, boat hulls and car panels are laid up
from dry fibres; then resin is pressed or sucked through them. If the fibres
do not quite reach the edge of the mould, resin races along the gap, comes to
the vent early and closes in on fibres that are still dry. The plate shows
it: a gap of 4 mm lets the resin pass twenty times more easily.

**What the solver does.** `[vof.preform]` gives the whole mesh a porosity and
a permeability. The fibres hold the fluid with the drag of Darcy's law, with
the viscosity of the resin where there is resin and that of the air
elsewhere, and the front runs faster than the volume flow by one over the
porosity, for the resin only finds the room between the fibres.

**Against exact solutions.** Resin that is pressed in at a constant pressure
slows down as the wetted length grows. The front in a strip and the one
around a round gate have exact solutions. The limits were set before the
first run: 3 mm in the strip, 1.9 mm in the plate.

| | Exact | Computed | Largest error on the way |
|---|---|---|---|
| Strip, front after 150 s | 245.6 mm | 246.3 mm | 1.0 mm (1.9 on half the cells, 0.5 on twice as many) |
| Round gate, radius after 200 s | 182.5 mm | 182.6 mm | 1.3 mm |

In the plate the resin that came in is in the fibres or has left at the vent
to 6 parts in 10⁸.

**What it does not do.** The front is a sharp line: the slow wetting inside a
bundle of fibres and the bubbles it traps are not computed. The fibres pull
no resin in by capillarity. The permeability is the same in all directions
and does not change when the bag is pressed. No heat and no cure in the same
run yet.

```
cargo build --release -p foehncraft-cli
F="target/release/foehn flow examples/cases/flow"
$F/infusion_strip.toml --out output/strip
$F/infusion_radial.toml --out output/radial
$F/infusion_plate.toml --out output/plate
```

One command checks all of it and draws the picture:
`python3 tools/check/infusion.py`.

---

<a id="two-melts"></a>
## 602. A core melt inside a skin melt

<img src="../figures/gallery/two_melts.png" alt="Three cuts along a slit full of blue skin melt into which yellow core melt is pushed from the left: a narrow finger for a thin core, a parabola on the dashed exact line for two like melts, a blunt plug for a thick core; beside them the speed over the distance to the middle, the points on the exact curve with a bend where the melts meet" width="800" height="434">

**Good outside, cheap inside.** In co-injection a second melt follows the
first through the same gate. The first one lies down on the cold walls, the
second one runs in the middle and stays inside: recycled plastic below a
clean skin, a barrier layer in a bottle, foam in a hard shell. If the core
runs too far ahead, it breaks through the skin at the end of the part.

**The viscosities decide.** Each melt has its own viscosity law in
`[vof.phase.rheology]`, by shear rate, temperature and pressure. A thin core
runs ahead in a narrow finger, a thick one pushes the skin like a plug.

**Against exact solutions.** Two melts in layers in a slit have an exact
profile: the shear stress grows evenly from the middle to the wall, and each
melt answers with its own law. And if both melts are alike, the boundary
between them moves with the known flow of one melt. The limits were set
before the first run: 2 % of the largest speed on the finest mesh, and 3 % of
the way of the core.

| | Computed against exact |
|---|---|
| Two power-law melts in layers, speed | 1.5, 0.7 and 0.4 % of the largest speed off on 20, 40 and 80 cells |
| Boundary between two like melts after a way of 9 mm | 0.004 mm off |

| Core against skin | Tip of the core after 0.09 s |
|---|---|
| ten times thinner | 9.8 mm |
| alike | 9.0 mm |
| ten times thicker | 7.8 mm |

**What it does not do.** Three fluids in one run: the air in the empty mould
is not there together with two melts, so the slit is full of skin melt at the
start. The two melts do not mix and do not stick or slip at their boundary.
Curing, crystallisation, packing and venting work with one melt only.

```
cargo build --release -p foehncraft-cli
F="target/release/foehn flow examples/cases/flow"
$F/two_melts_layers.toml --out output/layers
$F/two_melts_core.toml --out output/core
```

One command checks all of it and draws the picture:
`python3 tools/check/two_melts.py`.

---

<a id="compression-moulding"></a>
## 603. How hard must the press push?

<img src="../figures/gallery/compression.png" alt="Four cuts through a round charge of melt between two grey halves of a mould, at 1.75, 1.5, 1.25 and 1 mm: the charge gets thinner and wider and its rim faster, from violet to yellow; below, the force of the press over the time for two melts, the computed points on the exact curves that rise steeply at the end" width="800" height="457">

**No gate, no runner.** In compression moulding a warm charge lies in the
open mould and the press closes it. Large flat parts and parts with long
fibres are made this way. What the press must give grows steeply at the end:
the force goes with the fifth power of the gap.

**What the solver does.** The mesh closes with the mould (`[mesh_motion]`),
the free surface carries the charge outwards, and the walls let the air out
(`[vof.venting]`). Nothing new was built for it: the case shows that these
three work together.

**Against the exact force.** A thin charge between two plates has an exact
solution, for a constant viscosity (Stefan 1874) and for a power law (Scott
1931).

| Melt | Force at 1 mm, exact | Computed | Largest error, second half of the stroke |
|---|---|---|---|
| constant viscosity, 1000 Pa s | 48.3 kN | 46.5 kN | 5.2 % |
| thins, 5000 Pa sⁿ, n = 0.5 | 24.4 kN | 23.9 kN | 5.5 % |

The melt keeps its volume to 11 digits. The limit of 6 % was set after trial
runs with the first melt and before any run with the second. The computed
force is always a little low: the exact solution takes the rim of the charge
as a straight cylinder, the real one bulges.

**What it does not do.** The press follows a given way, not a given force.
The charge has one temperature here; a cold mould works with `[energy]`, but
is not compared with anything. The mesh must keep some cells over the gap,
so a mould that closes to nothing is out of reach.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/compression_disc.toml --out output/compression
```

One command checks all of it and draws the picture:
`python3 tools/check/compression.py`.

---

<a id="foam-moulding"></a>
## 604. How does gas fill a mould?

<img src="../figures/gallery/foam.png" alt="Four cuts through a slit 30 mm long at 0.5, 1, 1.5 and 8 s, coloured by the size of the bubbles in the melt, larger at the far end at first and even at the end; below, the rising height of a foam, the radius of one bubble against filmed points and the pressure in the full mould" width="800" height="480">

**Less plastic, no sink marks.** In foam moulding the melt carries dissolved
gas, like the water in a closed bottle of soda. The machine injects too
little of it, a short shot. When the pressure falls the gas comes out into
millions of small bubbles, and they push the melt into the last corner. The
part is lighter and does not sink in where it is thick.

**Two brakes on a bubble.** The thick melt around it has to give way, and the
gas has to find its way through the melt to it. A small young bubble waits
for the first, a large one for the second. `[vof.phase.foam]` puts a number of
equal bubbles into the melt, each in its own shell. What they gain in volume
goes into the pressure equation, so that the foam moves the melt ahead of it,
and where the mould is full the pressure rises until the gas stays dissolved.

**Against the law and against a film.** The limits were set before the first
run.

| | Expected | Computed | Limit |
|---|---|---|---|
| Foam rises in an open cup, height over time | cell model by itself | at most 1.3 % off | 2 % |
| The same at the end | 2.393 times the melt | 2.393 | 1 % |
| Pressure in the full mould | 292.8 kPa | 292.8 kPa | 3 % |
| Melt that is still there | 100 % | 100.00 % | 1 % |
| One bubble in polystyrene, 1.7 to 9.5 s | filmed: 75 to 184 µm | 71 to 197 µm, at most 10 % off | 15 % |

A foam that can only rise has to stretch the melt between its bubbles, and
the melt resists. The cell model by itself does not know that; the first
comparison left it out and was 2.1 % off. With this resistance in the
comparison (4/3 of viscosity times rate) the difference is 1.3, 0.7 and 0.4 %
with steps of 10, 5 and 2.5 ms.

Han and Yoo filmed single bubbles in polystyrene at 200 °C (Polymer
Engineering and Science 21 (1981) 518). The case takes the material numbers
of their paper; none was fitted here.

**What it does not do.** The number of bubbles is given; how many a melt
really forms depends on additives and on the speed of the pressure drop. The
melt is viscous, not elastic: after a fast injection Han and Yoo saw the
bubbles held back for two seconds, which this model does not know. The
temperature is one for the whole melt, and the dissolved gas does not make it
thinner. The smooth skin of a foamed part, which freezes before its gas comes
out, is therefore not there yet.

```
cargo build --release -p foehncraft-cli
F="target/release/foehn flow examples/cases/flow"
$F/foam_rise.toml --out output/rise
$F/foam_bubble.toml --out output/bubble
$F/foam_mould.toml --out output/mould
```

One command checks all of it and draws the picture:
`python3 tools/check/foam.py`.

---

<a id="paste-laws"></a>
## 676. How hard must a heat sink press on its paste?

<img src="../figures/gallery/paste_press.png" alt="Four cuts through a dab of paste between a chip and a heat sink at gaps of 0.35, 0.30, 0.25 and 0.20 mm, coloured by the viscosity: orange in a layer along the middle, where the paste hardly shears, violet along both plates, where it does, and yellow on the axis at the plates. The dab grows from 10.7 to 14.1 mm radius. Below, the force of the press rises from 6 to 68 N, the computed points on the curve of a thin layer with a yield stress" width="800" height="514">

**A paste is not a melt.** Thermal paste stays where it is put until the
stress passes its yield stress, then it flows and thins. Between a chip and
its heat sink it shears in two layers along the plates and moves as a nearly
stiff sheet in between.

**The press against a thin layer.** `paste_press.toml` presses a dab of 10 mm
radius from 0.4 to 0.2 mm in half a second. The paste has a yield stress of
200 Pa, K = 100 Pa sⁿ and n = 0.5: round values, no product. A thin layer
with a yield stress has a force that follows from the slit flow at every
radius (Covey & Stanmore 1981):

| Gap | Force, thin layer | Computed | Difference |
|---|---|---|---|
| 0.32 mm | 13.2 N | 13.3 N | +0.3 % |
| 0.25 mm | 29.4 N | 29.7 N | +0.9 % |
| 0.20 mm | 67.1 N | 67.3 N | +0.2 %; at most 2.2 % over the stroke |

The limit was 6 %, the one of the [melts](#compression-moulding), set before
this case was there. The paste keeps its volume to eleven digits. The force of
a single time step scatters by up to 10 %, whenever the edge of the dab enters
new cells; the numbers are means of ten steps.

<img src="../figures/gallery/paste_slit.png" alt="Left the velocity across a slit for four laws, cells on the exact curves: Herschel-Bulkley and Casson with a flat plug in the middle, Cross and Carreau-Yasuda round. Middle the viscosity across the slit: the two laws with a yield stress at their cap of 5000 Pa s in the plug and 5 and 16 Pa s at the walls, the other two below 200 Pa s. Right the errors over the cell size, all four parallel to the line of second order" width="800" height="274">

**Four laws on their exact profiles.** In a slit the stress grows evenly from
the middle to the walls, whatever the fluid. So every law has an exact
profile, and `[analytic] type = "law-slit"` computes it from the law of the
case. `paste_slit.toml` carries a paste with a yield stress; the other laws
take its place:

| Law | L2 error of the velocity, 512 / 2048 / 8192 cells | Observed orders |
|---|---|---|
| Herschel-Bulkley, 100 Pa, 20 Pa sⁿ, n = 0.5 | 6.44 · 10⁻³ / 1.84 · 10⁻³ / 4.94 · 10⁻⁴ | 1.80, 1.90 |
| Casson, 100 Pa, 2 Pa s | 6.20 · 10⁻³ / 1.53 · 10⁻³ / 4.03 · 10⁻⁴ | 2.02, 1.92 |
| Cross, 200 to 2 Pa s | 4.42 · 10⁻³ / 1.14 · 10⁻³ / 2.99 · 10⁻⁴ | 1.95, 1.93 |
| Carreau-Yasuda, 200 to 2 Pa s | 4.40 · 10⁻³ / 1.13 · 10⁻³ / 2.85 · 10⁻⁴ | 1.96, 1.99 |

Casson's law is new, and so is the viscosity at high shear rates
(`infinite_shear`) of the Cross law.

**What a surface costs.** In `paste_under_oil.toml` a liquid fifty
times thinner drags a layer of paste along. The cell that holds the surface has
one viscosity for both, which makes the stress 9.2 %, 4.6 % and 2.3 % too high
on 17, 33 and 65 cells over the height: it halves with the cell size. Under
air, as in the press, this does not show.

**What it does not do.** The paste sticks to both plates. Real pastes slide on
a thin film of their oil, so the force in gaps of some 0.1 mm is too high;
[the next entry](#paste-slip) lets it slide.
The yield stress does not weaken with the time of shearing, and the paste does
not spring back. No measured paste yet. The press follows a given way, not a
given force.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/paste_press.toml --out output/paste_press
target/release/foehn flow examples/cases/flow/paste_slit.toml --out output/paste_slit
target/release/foehn flow examples/cases/flow/paste_under_oil.toml --out output/paste_under_oil
```

One command checks all of it and draws the pictures:
`python3 tools/check/paste.py`. Recipe:
[676](../recipes/plastics.md#paste-laws).

---

<a id="paste-slip"></a>
## 685. Does the paste stick or slide?

<img src="../figures/gallery/paste_slip_press.png" alt="Four cuts through a dab of paste between two plates at gaps of 0.35, 0.30, 0.25 and 0.20 mm, coloured by the speed outwards over its mean. In the left half the paste sticks: slow blue and green layers at both plates, a fast orange middle. In the right half it slides: one even yellow from plate to plate. Below, the force of the press over the time: to 67 N when the paste sticks, to 27 N when it slides, the computed points close to the curves of a thin layer" width="800" height="514">

**A thick paste slides.** Pastes, melts and rubber do not stick to a wall the
way water does: they slide along it, held back by a friction. For a press
that matters. The dab of [676](#paste-laws) needs 67 N at the end
when it sticks to both plates, and 27 N when they hold it with
10⁵ Pa for each m/s of sliding. The sliding paste hardly shears any more, it moves
outwards like a slab. The friction is a round value, no product.

**One table per wall.** `[boundary.<name>.slip]` takes `friction` (τ = β s), or
`consistency` and `index` (τ = k sᵐ), where s is the speed of the liquid
against the wall. The liquid's speed at the wall comes from the cells of the
liquid alone; the law then gives the force that goes into the momentum
equations, and with `viscous_heating` its heat.

**Against exact solutions:**

| Check | Result |
|---|---|
| Paste in a slit, three friction laws, 512 to 8192 cells on randomly moved points | orders 1.90 to 1.98; L2 error 2.8 to 4.2 · 10⁻⁴ on the finest mesh |
| Liquid between two plates, one moving, both sliding | stress μU/(h + 2b) to 4 · 10⁻⁹; friction and shear heat it by all the work of the plate, to 1 · 10⁻⁸ |
| Torque between two cylinders, both sliding | 2.0 and 1.1 % off on 16 and 32 cells across the gap |
| Both cylinders turning at one speed: nothing may rub | 34 and 5 % of that torque is left on 16 and 32 cells, an error of the mesh that falls faster than second order |
| Force of a press, slip length 0.1 mm | +0.5 % on average, at most 1.1 % |
| Force of a press, slip length 1 mm | +2.8 % on average, at most 5.8 % |

The limit for the press was 3 % on average, set before the runs. The exact
force has a part that the usual thin-layer formula leaves out: the stretching
of the layer, 5 % of the force at the start for the slip length of 1 mm. The
paste with the yield stress has no such exact solution; it is compared with a
thin layer without that part (+2.9 % on average when it slides, −2.4 % when it sticks).

<img src="../figures/gallery/paste_slip_slit.png" alt="Left the velocity across a slit: the cells of three friction laws lie on one exact curve, which is that of a sticking paste moved on by 3 mm/s. Middle the three friction laws, which meet at 3 mm/s and 250 Pa. Right the errors over the cell size, all three parallel to the line of second order" width="800" height="274">

**What it does not do.**

- The friction is a given law; nothing predicts it from the filler or the oil.
  No measured paste yet. The law does not depend on temperature or pressure,
  and there is no stress below which the paste sticks.
- Beside a gas (`[vof]`) a fluid sticks where the friction is stiffer than 20
  times its own hold on the wall, μ/d. That is how air sticks. It also drops the slip of
  a paste that slides at less than about 1/20 of the speed in the cell at
  the wall.
- With a yield stress and randomly moved points the order falls on fine
  meshes, with slip (1.71 on 128 × 64 cells) and without (0.8 on
  256 × 128). On regular cells it is 1.96.
- Laminar, one rank, no variable density, no melting, no `[immersed]` bodies:
  `SLP002` names the setting. Not run on a GPU.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/paste_slit_slip.toml --out output/paste_slit_slip
target/release/foehn flow examples/cases/flow/taylor_couette_slip.toml --out output/taylor_couette_slip
target/release/foehn flow examples/cases/flow/paste_press_slip.toml --out output/paste_press_slip
```

One command checks all of it and draws the pictures:
`python3 tools/check/paste_slip.py`. Recipe:
[685](../recipes/plastics.md#paste-slip).
