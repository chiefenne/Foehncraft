# Plastics: melts and moulding

Part of the [Example gallery](../gallery.md): polymer melts and other fluids whose viscosity follows the flow, on the way to mould filling ([step 41](../requirements/step41-melting-solidification.md), the plastics block).

| # | Example | Stage | Feature |
|---|---|---|---|
| 519 | [A melt through a slit die, and power-law fluids on their exact profiles](#melt-viscosity) | P1 | `[materials.<name>.rheology]`, fields `viscosity`, `shear_rate` |
| 544 | [A melt fills a mould: the frozen layer, two fronts that meet, and the exact pressure](#mould-filling) | P2 | `[[vof.phase]] rheology`, `[vof.venting]`, field `fill_time` |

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
stage. No turbulence, no regions, one rank (`RHE002` says so). The law is
evaluated on the host in every outer iteration, so it runs with a GPU
backend but has not been run on a GPU. Elastic effects of a melt (die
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
report does not close in a filling yet (it lacks about half of the heat
flows in the cold slit; the cause is not found), so the temperatures are
checked by their plausibility only: the cooled layer has the thickness
√(a t) that conduction gives. No measured case yet: the published filling
experiments found so far rest on material data of commercial libraries.
A weld-line field, trapped air and short shots are the second part of this
stage. Evaluated on the host, one rank, not run on a GPU yet.

Cases: `mould_filling_slit.toml`, `mould_filling_cold_slit.toml`,
`mould_filling_pin.toml`; one check command
`python3 tools/check/mould_filling.py`;
[recipe 544](../recipes/plastics.md#mould-filling).
