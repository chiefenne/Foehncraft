# Plastics: melts and moulding

Part of the [Example gallery](../gallery.md): polymer melts and other fluids whose viscosity follows the flow, on the way to mould filling ([step 41](../requirements/step41-melting-solidification.md), the plastics block).

| # | Example | Stage | Feature |
|---|---|---|---|
| 519 | [A melt through a slit die, and power-law fluids on their exact profiles](#melt-viscosity) | P1 | `[materials.<name>.rheology]`, fields `viscosity`, `shear_rate` |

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
