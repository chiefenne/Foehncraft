# Melting and solidification

Part of the [Example gallery](../gallery.md): materials that change between solid and liquid ([step 41](../requirements/step41-melting-solidification.md)). The latent heat is part of the energy equation on the fixed mesh; the front is where the liquid fraction lies between 0 and 1.

| # | Example | Stage | Feature |
|---|---|---|---|
| 508 | [A freezing front with an exact solution, and wax melting between fins](#latent-heat) | C1 | `[materials.<name>.melting]`, `[energy.melting]`, `melting.csv` |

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
liquid is held at rest here: the buoyant flow of the melt comes with stage
C2.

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

**What it does not do yet.** The melt does not move (stage C2), both phases
have one density (stage C3), and a cell at the front has one temperature
(the sharp front of stage C4 is to remove the first order).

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
