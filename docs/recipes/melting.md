# Melting and solidification

Part of the [Recipes](../recipes.md): materials that change between solid and liquid ([step 41](../requirements/step41-melting-solidification.md)).

| # | Recipe |
|---|---|
| 508 | [Let a material melt or freeze](#latent-heat) |

---

<a id="latent-heat"></a>
## 508. Let a material melt or freeze

**The material says it.** A material with a `melting` table changes phase
wherever the case uses it, as the `[fluid]` or as the material of a solid
region. Its own keys are those of the liquid; `solid` has what differs in
the solid:

```toml
[fluid]
material = "wax"

[materials.wax]
density = 800.0                      # one density for both phases
viscosity = 4.0e-3
specific_heat = 2200.0
conductivity = 0.15
[materials.wax.melting]
solidus = 300.15                     # a mixture or an alloy melts over a range
liquidus = 302.15
latent_heat = 2.0e5                  # J/kg
solid = { specific_heat = 2000.0, conductivity = 0.25 }
```

A pure substance takes `temperature = 273.15` in place of the range. The
properties may follow the temperature, in both phases, with the forms of
every material. The database has `water-ice` and `gallium`. The plain
`water` does not freeze.

**The case.** It needs `[time]` and `[energy]`. The start temperature says
what is solid; cells that start exactly at the melting temperature of a pure
substance are liquid, or ice with

```toml
[energy.melting]
initial_liquid_fraction = 0.0
```

**The output.** `melting.csv` has per step and region the mean liquid
fraction, the volumes of liquid and solid and the latent heat held by the
liquid; the fields have `liquid_fraction`; the report has the same under
`energy.melting`, and `latent_storage`, the part of the stored heat that
melts (positive) or freezes.

**Mesh and time step.** The front is one cell wide for a pure substance.
Its position is found finer than a cell, the temperature next to it with
the accuracy of a cell. A front that crosses less than about a cell per
step is resolved well in time; larger steps stay stable and conserve the
heat, and take more energy solves (`energy_solves` in `melting.csv`,
about 8 per step in the wax case). If it says `MEL003`, the step was too large for the
`iterations` of `[energy.melting]`.

**With a metal beside it,** set
`[solver.energy] preconditioner = "reduction"`: the wax between aluminium
fins ran 2.7 times faster with it than with the default.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/freezing_front_neumann.toml --out output/neumann
target/release/foehn flow examples/cases/flow/wax_fins_melting.toml --out output/wax_fins
```

**Limits of this step.** The liquid is at rest: a melting fluid with inlets,
gravity or moving walls is refused (`MEL002`) until stage C2 gives the solid
its drag. No change of volume, steady runs, turbulence models, species,
sprays, radiation, porous regions of a melting material or ranks yet.
