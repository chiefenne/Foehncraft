# Melting and solidification

Part of the [Recipes](../recipes.md): materials that change between solid and liquid ([step 41](../requirements/step41-melting-solidification.md)).

| # | Recipe |
|---|---|
| 508 | [Let a material melt or freeze](#latent-heat) |
| 510 | [Melt that flows past its solid](#melting-flow) |
| 512 | [A sharper front for water and other pure substances](#melting-sharp-front) |
| 514 | [Freezing that lifts the surface](#melting-surface) |
| 516 | [Ice and water near 4 °C: tanks, pipes, stores](#ice-water) |
| 584 | [Freeze a casting: alloy, mould gap, hot spots](#casting) |
| 592 | [Let the melt carry the solute: segregation](#segregation) |
| 594 | [Get arm spacing, grain size and the risk of hot tears](#microstructure) |
| 597 | [Size the melt pool of a laser track](#melt-pool) |
| 598 | [Draw a strand: continuous casting](#continuous-casting) |
| 605 | [Get the stress of a cast strand](#casting-stress) |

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

**Limits.** No change of volume, steady runs, turbulence models, species,
sprays, radiation, porous regions of a melting material or ranks yet.

---

<a id="melting-flow"></a>
## 510. Melt that flows past its solid

**Nothing to switch on.** A melting `[fluid]` flows as every other fluid
does, with inlets, moving walls, `[flow] body_force` or `[gravity]` with
`[buoyancy]`. Where it is solid, a drag C (1 − f)²/(f³ + 0.001) holds the
velocity, implicit in the momentum equations. The solid stands still.

```toml
[gravity]
vector = [0.0, -9.81, 0.0]
[buoyancy]
model = "boussinesq"
expansion_coefficient = 8.9e-4
```

**The constant of the drag** matters little for a pure substance: the front
is one cell wide. The default is 10⁶ kg/(m³ s). For an alloy the melt creeps
through the zone between solidus and liquidus, and the constant has a
meaning: give the spacing of the dendrites, C = 180 μ/λ² (Kozeny and
Carman):

```toml
[materials.my-alloy.melting]
solidus = 850.0
liquidus = 890.0
latent_heat = 3.9e5
dendrite_spacing = 5.0e-5            # m; or drag = 1.0e6
```

**Time step.** It follows the front and the melt, seconds in both cases of
the gallery. In a narrow gap such a step is far above Δx²/ν, and the default
pressure corrector can diverge there, with or without ice: set

```toml
[solver]
corrector = "simplec"
```

**The front costs up to a cell.** The flow sees the solid from the centre of
the first solid cell on: a gap of 40 cells gives 5 % too much kinetic
energy, one of 80 cells 2.5 %.

**`MEL003` in a few steps** is a front cell that ends its change just at the
tolerance; the heat balance in `heat.csv` tells whether it matters.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/freezing_channel.toml --out output/channel
target/release/foehn flow examples/cases/flow/octadecane_melting.toml --out output/octadecane
```

**Limits.** Laminar, transient, one density for both phases, one rank; the
solid does not float or sink.

---

<a id="melting-sharp-front"></a>
## 512. A sharper front for water and other pure substances

**One key.**

```toml
[energy.melting]
front = "sharp"                      # default "enthalpy"
```

The cell that melts or freezes then holds the front as a plane at the place
that its liquid fraction gives. Heat crosses the true thickness of ice and
water on both sides of it, and the melt feels the solid at the front, not
at a cell centre.

**When to use it.** For a pure substance (`temperature` in its `melting`
table) where the thickness of the solid, the temperature next to it or the
flow through the gap beside it matters: the errors are two to eleven times
smaller on the same mesh.
For a mixture or an alloy (`solidus`, `liquidus`) it is refused with
`MEL001`: the change is spread over many cells there, and the enthalpy
method is the right one.

**What it costs.** About as many energy solves per step as the enthalpy
method: 5 to 7 for the freezing front, 12 for the octadecane that melts.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/freezing_channel.toml --out output/channel_sharp \
    --set energy.melting.front=sharp
```

**With a flow** keep the Courant number of the melt below about 4, with
either method. In the octadecane case steps of 1 s (Courant number near 5)
break down after some 1400 steps; steps of 0.5 s hold.

**Limits.** Those of [recipe 510](#melting-flow).

**`liquid_fraction` a little outside 0 to 1.** In a cell that the sharp
front has just reached or is about to leave, the field can pass 0 or 1 by up
to 0.01: that heat is on its way to the next cell.

---

<a id="melting-surface"></a>
## 514. Freezing that lifts the surface

**The melting goes to the phase.** With `[vof]` the phase that freezes has
the table, and its solid has a density:

```toml
[[vof.phase]]
name = "water"
density = 1000.0
viscosity = 1.8e-3
specific_heat = 4200.0
conductivity = 0.6
[vof.phase.melting]
temperature = 273.15
latent_heat = 3.34e5
solid = { density = 917.0, specific_heat = 2100.0, conductivity = 2.2 }
```

Leave `density` of the solid out and the ice is as heavy as the water.
Metals and waxes shrink on freezing: a solid heavier than its liquid draws
the surface down, which is the pipe on top of a casting.

**Time step.** The ice allows seconds, the waves of the free surface do not:
keep it below √(Δy/g) of the smallest cell (5 ms at 0.25 mm). Where the
surface only moves up and down as a whole, as in the column, seconds work;
there set `corrector = "simplec"`.

**Leave the liquid a way out.** The solid stands still. Ice that closes over
the water, as in a bottle that freezes from the top, leaves the water no
room for its 9 %: the pressure solve then has no solution. That case needs
the stress of the ice and is not covered.

**Read the result.** `melting.csv` has the volumes of ice and water,
`vof.csv` the volume of both below the surface. The field `volume_fraction`
is water and ice together, `liquid_fraction` 1 minus the share of ice in the
cell.

**Limits.** One of the two phases melts; no sharp front, no evaporation of
the same phase, laminar, one rank.

---

<a id="ice-water"></a>
## 516. Ice and water near 4 °C: tanks, pipes, stores

**Let water be densest at 4 °C.** One expansion coefficient has the wrong
sign on one side of 4 °C, and the ice then grows in the wrong place. Give
the water its density over the temperature and let the body force use it:

```toml
[materials.water.density]
form = "expression"
expression = "999.972 * (1 - 9.297173e-6 * abs(T - 277.17933)^1.894816)"
source = "Gebhart & Mollendorf, Deep-Sea Res. 24 (1977) 831"

[fluid]
material = "water"
temperature = 277.15                 # the density of every other term

[buoyancy]
model = "boussinesq"
expansion = "curve"                  # no expansion_coefficient
```

The formula holds from 0 to 20 °C. An expression in T is sampled every
0.5 K and joined by straight lines; if your density bends much within that,
give it as a polynomial. The curve moves the melt only; the volume
that freezing takes is [recipe 514](#melting-surface).

**Only the steady ice matters?** It does not depend on the latent heat: set
a tenth of it and the ice grows much faster. The water still takes its own
time to reach the temperature of its middle; start with the one you expect
there. Do not read times from such a run.

**Cold pipes in a tank** are cut out of a box mesh with `[immersed]
method = "cut"` and one `[[immersed.body]]` each; the boundary has the name
of the body.

**Flow through a cold pipe.** Set `corrector = "simplec"` and keep one outer
iteration: at a large Courant number several of them swing to and fro. When
the ice closes the pipe the inlet has nowhere to push the water to; drive
the flow by a pressure difference if that can happen.

---

<a id="casting"></a>
## 584. Freeze a casting: alloy, mould gap, hot spots

**The alloy.** Give the freezing path that fits it. For a binary alloy the
phase diagram has all it needs:

```toml
[materials.al-cu.melting]
solidus = 821.4                      # K, the eutectic
liquidus = 919.0
path = "scheil"                      # or "lever"
solvent_temperature = 933.5          # the pure metal
partition = 0.17                     # solute in the solid over that in the melt
latent_heat = 3.9e5
solid = { specific_heat = 1000.0, conductivity = 170.0 }
```

`"scheil"` for solutes that hardly move in the solid (copper or silicon in
aluminium), `"lever"` for those that do (carbon in steel). For an alloy of
many elements take the curve from a measurement or a phase-diagram program:

```toml
path = "table"
table = [[821.4, 0.05], [900.0, 0.4], [919.0, 1.0]]   # [K, liquid fraction]
```

The first point is the solidus; what is still liquid there freezes at that
temperature.

**The mould** is a solid region, and the heat passes to it through a gap
that opens as the casting shrinks:

```toml
[interfaces.metal-mould]
regions = ["fluid", "mould"]
casting_gap = { liquid = 2500.0, solid = 1200.0, shrinkage_length = 0.02, expansion = 2.4e-5, gas_conductivity = 0.05 }
```

`liquid` and `solid` are heat transfer coefficients (W/(m² K)), the second
for metal that has just set. `shrinkage_length` is the length that pulls the
casting off this wall, for example half its width; without it (and without
`expansion` and `gas_conductivity`) no gap opens. Take the coefficients from
measurements on your process: they decide the freezing time in a metal
mould, and hardly count in sand.

**The records.**

```toml
[energy.melting.casting]
niyama_at = 0.1                      # criterion a tenth above the solidus
feeding_limit = 0.3                  # melt still flows above this fraction
```

The fields are `solidification_time`, `local_solidification_time`,
`solidification_cooling_rate` and `niyama` (−1 where the metal has not come
so far). `casting.csv` has the pools of melt that do not touch and the melt
in the largest. The log ends with the hot spots, the latest first.

**How to read it.** More than one pool means that a part has lost its
feeder; the hot spot names the place. Make the way to it thicker, move the
feeder or chill the place, and run again until one pool stays, that of the
feeder. The criterion of Niyama is in √(K s)/m; divide by 7746 for the
√(K min)/mm of the foundry tables. Compare it with the critical value of your
alloy and leave out cells beside a corner, where one gradient per cell is
rough.

**Time step.** So small that a place takes ten steps or more to cool
through the range. The run stops
nothing by itself: let it go on until the feeder is the only melt left.

---

<a id="segregation"></a>
## 592. Let the melt carry the solute: segregation

Start from a casting with `path = "lever"` or `"scheil"` ([recipe
584](#casting)) and add the solute:

```toml
[materials.lead-tin.melting]
path = "lever"
solvent_temperature = 600.65         # the pure metal
liquidus = 488.618                   # of the alloy as it is poured
solidus = 456.1754                   # the eutectic
partition = 0.307
latent_heat = 5.35e4
dendrite_spacing = 40.0e-6           # sets the drag of the mush
solute = { initial = 0.48, expansion = 0.45 }
```

- `initial`: the mass fraction in the metal as it is poured. The slope of
  the liquidus follows from it: (liquidus − solvent_temperature)/initial.
- `expansion`: −(1/ρ) dρ/dC of the melt, for a mass fraction C. Positive for
  a solute that makes the melt lighter (tin in lead), negative for one that
  makes it heavier (copper in aluminium). It needs `[buoyancy]` with
  `model = "boussinesq"` and an `expansion_coefficient` that is not zero.
- `diffusivity`: in the melt (m²/s), 0 by default. Metals have about 3 · 10⁻⁹:
  seldom of weight beside the flow.

Results are the fields `solute` (of the metal) and `solute_melt` (of its
melt) and the file `segregation.csv`; its `_mean` has to stay the same in a
closed box.

**The dendrite spacing decides.** The melt flows through the mush, and the
permeability goes with the square of `dendrite_spacing`. Take it from a
micrograph of the casting; half the spacing is about a quarter of the
segregation at first.

**Mesh and time step.** The rich melt moves in a layer behind the front, a
few cells wide. Compare two meshes before you trust the number at one place;
the pattern comes out on a coarse mesh already. Take steps in which a cell
does not freeze through more than a tenth.

---

<a id="microstructure"></a>
## 594. Get arm spacing, grain size and the risk of hot tears

Add the keys you have numbers for to a casting ([recipe 584](#casting)):

```toml
[energy.melting.casting]
dendrite_arm_spacing = { coefficient = 7.5e-6, exponent = 0.39 }   # m, for t in s
grain_size = { smallest = 1.0e-4, growth = 5.0e-3 }                # m, m K sqrt(K/s)
hot_tear_index = true
```

- **Arm spacing.** The coefficient and the exponent of λ₂ = C t_sⁿ: the values
  above are those of aluminium with 4.5 % copper (Bower, Brody & Flemings
  1966). Without `exponent` it is a third. From one micrograph and the
  computed `local_solidification_time` at its place you get C for your alloy.
- **Grain size.** `smallest` and `growth` from two samples or more, cast at
  different cooling rates with the grain refiner you use: plot the size over
  1/(Q √Ṫ). Q follows from the path (`lever`, `scheil`); for another path give
  `restriction` (K). Pour a tenth of the freezing range above the liquidus or
  hotter, else the field stays at −1.
- **Tear index.** Compare: which place of the casting is highest, which alloy
  is lower. Then look where the
  casting is held by the mould: a tear needs a pull too.

A field is −1 where the metal has not frozen, and where its key is missing.

---

<a id="melt-pool"></a>
## 597. Size the melt pool of a laser track

Start from `examples/cases/flow/melt_pool_in625.toml`:

```toml
[energy.melting.pool]
surface = "zmax"                     # a slip-wall or symmetry, without its own heat
emissivity = 0.4
surface_tension_slope = -1.1e-4      # N/(m K), the clean metal, see below
surface_active = { activity = 0.008, excess = 1.5e-5, entropy_factor = 0.00318, adsorption_heat = -1.47e5 }  # sulphur
laser = { power = 179.2, absorptivity = 0.30, diameter = 1.7e-4, start = [0.0, 0.0, 0.0], velocity = [0.8, 0.0, 0.0] }
evaporation = { boiling_temperature = 3190.0, latent_heat = 6.3e6, molar_mass = 0.0587 }
```

- **Mesh.** Half the plate is enough. Cells of a twentieth of the beam along
  and across the track, thinner ones below the surface, coarser ones away from
  the pool. Leave room of about a pool width to the sides and below.
- **Time step.** The beam moves a fifth of a cell per step. The pool has its
  full length once the beam has gone about two pool lengths.
- **Absorbed share.** Fit `absorptivity` on the width of one track that you
  cut and measured, and the `activity` of the sulphur on its depth, then keep both
  for the other powers and speeds. For this
  plate others fitted 0.38 (arXiv:1903.09076) and 0.43 in another machine
  with a narrower beam.
- **Beam.** `diameter` is D4σ, the 1/e² diameter of a Gaussian beam. From a
  full width at half maximum multiply by 1.70.
- **Surface tension.** A clean metal has a slope of −1 to −4 · 10⁻⁴ N/(m K):
  the pool gets wide and flat. Some hundredths of a percent of sulphur or
  oxygen turn the slope where the melt is not much hotter than its melting
  point and make the pool narrow and deep. A value from a handbook is for
  clean metal; say when you fitted yours.
- **Sulphur.** `surface_active` holds the element that gathers at the
  surface. `activity` is its share in mass per cent (alloy 625 may hold
  0.015 % sulphur); the other three belong to the pair of metal and element
  and are given here for sulphur in nickel (Sahoo, DebRoy & McNallan 1988).
  The slope then is positive near the melting point, passes zero near
  2100 K and ends at the slope of the clean metal. One constant slope
  cannot fit a slow and a fast track at once: their surfaces have other
  temperatures.
- **Is it a keyhole?** If the hottest cells come near `boiling_temperature`
  and the measured pool is deeper than half its width, this model does not
  hold.
- **The heat it takes up** stands in `heat.csv` under `source`, less the
  losses.

---

<a id="continuous-casting"></a>
## 598. Draw a strand: continuous casting

Start from `examples/cases/flow/dc_cast_ingot.toml`:

```toml
[energy.melting]
strand_velocity = [0.0, -0.001, 0.0]     # m/s, the same as at the inlet and the walls

[boundary.ymax]                          # the metal level
type = "velocity-inlet"
velocity = [0.0, -0.001, 0.0]
[boundary.ymax.energy]
temperature = 938.15
[boundary.ymin]                          # the strand leaves
type = "static-pressure-outlet"
pressure = 101325.0
[boundary.xmax]                          # the face moves with the strand
type = "wall"
velocity = [0.0, -0.001, 0.0]
[boundary.xmax.energy]
heat_transfer_coefficient = "if(y > -0.05, 2000.0, if(y > -0.1, 200.0, 20000.0))"
ambient_temperature = "if(y > -0.1, 373.15, 298.15)"
```

- **One speed in four places.** The strand, the inlet, the moving walls and
  the initial velocity. If they differ, the solid slips along the wall or
  piles up at the outlet.
- **A nozzle in place of a whole inlet**: make the rest of the metal level a
  slip wall and raise the speed of the melt so that the volume per second is
  that of the strand.
- **Length.** The outlet belongs well below the pool: twice its depth.
- **Time.** The run marches in time until the pool stands still: about three
  times the length divided by the speed, less with a good start temperature.
- **Density** is that of the cold solid, so that the mass per second is right.
- **Cooling.** Three zones are the least: metal against the mould, the gap
  below, the water. The water decides the depth of the pool least once its
  coefficient is high; the conductivity of the solid decides it most.
- **Not together with** `[vof]`, `front = "sharp"`, `[energy.melting.casting]`,
  `[energy.melting.pool]` or a solute.

<a id="casting-stress"></a>
## 605. Get the stress of a cast strand

First the temperatures, a steady [continuous casting](#continuous-casting).
Then a slice of the strand that travels through them:

```toml
[solidification]
series = "../../../output/dc_cast_billet/fields.vtkhdf"   # one file, the end of the run
cool_to = 293.15                    # K, after the slice has left the mesh
cool_time = 3600.0                  # s
cool_steps = 60
flat = [{ part = "billet", surface = "zmax", along = "z" }]   # a slice of a long strand

[solidification.strand]
velocity = [0.0011, 0.0, 0.0]       # m/s in the flow mesh
time = 700.0                        # s
steps = 1400
axis = "z"                          # only for a round strand on a wedge mesh

[materials.aa6063.ludwik]           # K (Pa), n and m over T (K)
consistency = [[293.0, 160e6], [673.0, 50e6], [903.0, 2e6]]
hardening = [[293.0, 0.34], [673.0, 0.0]]
rate = [[373.0, 0.0], [903.0, 0.31]]
```

- **Which law.** `ludwik` when tests with several rates are at hand: it needs
  no yield stress. `creep` (Norton or Garofalo) for data of creep tests, with
  `yield_stress` beside it if the cold metal yields.
- **Solidus.** Set `solidus` of the structure to the temperature at which the
  crystals begin to hang together (80 to 90 % solid), not to the last drop.
  Above it a point carries nothing.
- **Steps.** One step should not move the slice by more than half a cell of
  the flow mesh.
- **A slice or a length.** A slice with `flat` cuts is right far from the
  ends. For the shape of the faces take a length of at least three times the
  thickness and hold it with `fix` across its long side.
- **What came in.** The result field `displacement_since_set` is how far a
  point moved since it set: the change of shape of the casting. The plain
  displacement counts from the start of the run.
- **Travel time** times speed may be more than the mesh is long: a slice that
  has left has the temperature of the last cells.
