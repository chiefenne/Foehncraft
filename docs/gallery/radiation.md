# Thermal radiation

Part of the [Example gallery](../gallery.md): thermal radiation by Monte Carlo transport of energy bundles (step 29, L15). R1a covers grey absorbing-emitting gas on a prescribed temperature field, grey diffuse walls, symmetry planes and open boundaries. Bundles follow the cell walk with exact path lengths per cell and carry integer tallies, so a call gives bitwise the same result on any number of threads and ranks and on the GPU (D255 to D259, D269). The specification is the [radiation page](../requirements/step29-radiation.md). R1b (gallery 380) couples it to the energy equation of conjugate cases, and BFB-3a (gallery 406r) of cases without solid regions: `[radiation]` on any set of gas regions, the faces to the solids as grey walls, periodic pairs that bundles wrap through. RA1 (gallery 384) adds cost control: the bundles of each call from a target error, the calls from the change of the temperature field, and black openings at the temperature of what they look into. RA2 (gallery 384a) lets a gas of H₂O and CO₂ radiate by the weighted sum of grey gases: published coefficients (Bordbar 2014 and 2021 with ten pressures from 0.1 to 80 atm, Ehlmé 2025 up to 5000 K) or an own table, one Monte Carlo call per grey gas. RA3 (gallery 383) is the offline line-by-line reference of the gas spectra, the yardstick of the coming band models; gallery 385 adds the k-distributions, the FSCK slab and our own WSGG coefficients fitted to it, gallery 386 the SLW model and its ALBDF tables, and gallery 387 the FSCK and SLW look-up tables a flow solver reads (RA4).

| # | Example | Stage | Feature |
|---|---|---|---|
| 259 | [A box furnace with cooled tubes, and the cases with exact solutions](#furnace) | R1a | `foehncraft_radiation::Domain::solve`, `Settings::points`, `output::write_vtkhdf` |
| 281 | [Paths of energy bundles in the box furnace, and the net flux into every wall](#furnace-paths) | R1a | `foehncraft_radiation::Domain::trace` |
| 380 | [Radiation across the air gap of two concentric pipes, transparent and participating](#radiation-gaps) | R1b | `[radiation]` `regions`, `bundles`, `interval`, `average`, `emissivity.<boundary>`; `[materials.<name>]` `emissivity`, `absorption_coefficient`; periodic wrap; `result.json` `radiation` |
| 384 | [A honeycomb store channel charged with hot air, radiation between its walls at a controlled cost](#radiation-honeycomb) | R1b, RA1 | `[radiation]` `error`, `min_bundles`, `max_bundles`, `max_interval`, `change`, `surroundings.<boundary>`; `result.json` `radiation` `mean_error`, `seconds`, `share`; ledger rows by boundary |
| 384a | [A flue-gas pass of a boiler: the gas radiates by the weighted sum of grey gases](#radiation-wsgg) | RA2 (R1f) | `[radiation.gas]` `model = "wsgg"`, `coefficients`, `x_h2o`, `x_co2`, `pressure`, `k`, `b`; `result.json` `radiation.spectral` |
| 383 | [Line by line: the spectrum of a hot gas, a non-isothermal slab and a box with a hot zone](#line-by-line) | RA3 | tool `radiation.lbl`; `[lbl]` `lines`, `synthetic`, `partition`, `grid`, `[[lbl.state]]`, `[lbl.slab]`, `[lbl.box]` |
| 385 | [k-distributions, the FSCK slab and our own WSGG fit from the line-by-line spectra](#fsck-wsgg) | RA3 | tool `radiation.lbl`; `[lbl.slab] fsck`, `[lbl.kdist]`, `[lbl.wsgg]` |
| 386 | [SLW and the ALBDF tables from the line-by-line spectra](#slw-albdf) | RA3 | tool `radiation.lbl`; `[lbl.slab] slw`, `[lbl.albdf]` |
| 387 | [FSCK and SLW look-up tables from the line-by-line spectra](#kdist-tables) | RA4 | tool `radiation.lbl`; `[[lbl.table]]`; `foehncraft_radiation::kdist_table` |
| 387a | [A flue-gas duct whose gas radiates by FSCK and SLW look-up tables](#kdist-flow) | RA4 | `[radiation.gas]` `model = "fsck"`, `"slw"`, `table` |
| 387f | [The flue-gas duct with real spectra: FSCK and SLW tables built from HITEMP, against WSGG and a grey gas](#kdist-hitemp) | RA4 | `examples/cases/flow/hitemp_fsck.json`, `hitemp_slw.json`; `result.json` `radiation` `in_mean`, `change`, `imbalance`, `settled` |
| 393c | [Multi-group FSCK: a hot core radiating through cold layers, within 1 to 2 % of line by line](#kdist-multigroup) | RA4 | tool `radiation.lbl`; `[lbl.slab] fsck` `groups`, `correlation`; `[[lbl.table]]` `groups` |
| 406r | [The flue-gas pass without a solid region: the wall a boundary condition that carries the radiation](#radiation-single-fluid) | BFB-3a | `[radiation]` without solid regions; `emissivity.<boundary>` with any wall condition; `wall_<boundary>.csv` `temperature_wall` |
| 406s | [A staged pass: WSGG of the local H₂O and CO₂, flue gas beside air](#radiation-local-wsgg) | BFB-3c | `[radiation.gas] composition = "local"`; `result.json` `radiation.spectral.local` |
| 525 | [Benchmark enclosures: WSGG, FSCK and SLW against published narrow-band results](#gas-benchmarks) | RA4 | tool `radiation.enclosure`; `[enclosure]` `temperature`, `x_h2o`, `x_co2`, `[[enclosure.model]]` `wsgg`, `table`, `dilute`, `grey`; `[[enclosure.probe]]`, `[[enclosure.line]]` |

---

<a id="furnace"></a>
## 259. A box furnace with cooled tubes, and the cases with exact solutions

<img src="../figures/gallery/radiation_furnace_plane.png" alt="Mid-depth plane of a box furnace 4 m long and 2.5 m high with seven tubes under the roof. Top: the prescribed flame temperature, which rises from the burner on the left to 1950 K and leans up towards the outlet. Bottom: the net radiative source of the gas, strongly negative (the gas emits more than it absorbs) in the flame core and close to zero elsewhere" width="800" height="937">

**The furnace (D255).** The chamber is 4 m long, 2 m deep and 2.5 m high.
The figures use KoflCraft's mesh of it with wall layers on every wall: 2.11
million cells (303 000 polyhedra and 1.81 million prisms of the layers, from
170 542 facets of the STL), where the side walls keep their layers and the
tube layers run into them (`layers_yield`). The coarse mesh of
`examples/meshes/furnace.py` (about 58 500 tetrahedra) gives the same totals
within 1 %, and the example runs on either.
Seven tubes of 0.16 m diameter cross it under the roof, the burner is a
disc of 0.5 m in the front wall, and the flue gas leaves through an
opening under the roof of the back wall. The example `furnace` prescribes
the flame: the temperature peaks at 1 950 K about 1.2 m from the burner
and falls to the 1 250 K of the flue gas, and the absorption coefficient
(soot) rises from 0.3 1/m to 1.1 1/m in the core. The walls are grey
(ε = 0.75) at 1 150 K, the tubes grey (ε = 0.85) at 620 K, the burner
disc grey (ε = 0.8) at 1 100 K, and the opening is an open boundary.

The call of 18 million bundles takes 2 h 15 min on the fine mesh (16 threads,
an 8-core CPU with Hyper-Threading), and about 5 minutes for 16 million on the
coarse mesh (4 threads).
Every bundle carries a whole number of quanta (the emitted power over
2⁵²), so the energy account closes exactly:

| Energy account | kW |
|---|---|
| emitted by the gas (4κσT⁴V) and the walls (εσT⁴A) | 10 242.0 |
| absorbed by the gas | 4 705.4 |
| absorbed by the walls, the tubes and the burner | 5 448.5 |
| escaped through the opening | 80.2 |
| removed by Russian roulette (net) | 0.000 |

| Boundary | Area (m²) | Incident (kW) | Net into the wall (kW) | Net (kW/m²) |
|---|---|---|---|---|
| tubes | 7.02 | 898.5 | 713.7 ± 0.5 | 101.7 |
| walls | 20.52 | 2 735.7 | 525.5 ± 0.8 | 25.6 |
| side walls (the tubes pass through) | 19.72 | 2 836.4 | 660.6 ± 0.8 | 33.5 |
| front wall | 4.80 | 640.2 | 122.8 ± 0.4 | 25.6 |
| burner | 0.20 | 31.8 | 12.5 ± 0.1 | 63.8 |
| opening (open) | 0.48 | 80.2 | – | – |

<img src="../figures/gallery/radiation_furnace_walls.png" alt="Top: the incident radiative flux on the side wall of the furnace, highest (about 180 kW per square metre) on the wall opposite the flame core, lower under the roof next to the cold tubes. Bottom: the net flux into three of the tubes against the angle around the tube, highest on the underside that faces the flame" width="800" height="780">

The tubes take 714 kW, about 102 kW/m² on average. The tubes
furthest downstream take the most (from 95 kW/m² on the second tube to 110 kW/m² on the seventh, as the flame leans up towards the outlet), and every tube takes most
on its underside, which faces the flame. The side wall sees the flame core
with up to about 180 kW/m² and less under the tubes, which are cold and so send
little back.

**Verification (section 3 of the specification).** Every case runs in
`crates/foehncraft-radiation/tests/cases.rs` against an exact solution.
The statistical error σ is the batch-mean error of the call, which is
conservative because the scrambled Sobol points stratify all the bundles
of an emitter while the batches are only random subsets of them.

| Case | Exact solution | Result |
|---|---|---|
| 1. Isothermal grey slab between cold black plates, τ = 0.01 to 10 | wall flux σT⁴ (1 − 2 E₃(τ)), the source of every layer from E₂ | wall flux within 0.14 % for every τ; every layer source within 3σ |
| 2. Isothermal enclosure, black and grey walls | no net source, no net wall flux | mean \|source\| 1.6 to 2 % of the emission, mean z² 0.7 |
| 3. Transparent gas between opposed black plates | configuration factor of parallel rectangles (Howell's catalogue) | 0.19983 against 0.19982, and 0.50866 against 0.50899 |
| 4. Energy account, threads, ranks, GPU data path | emitted = absorbed + escaped + roulette, to the quantum | closes exactly; bitwise the same on 1, 2 and 4 threads, on 1 to 4 ranks (also with MPI in CI) and on the device path |
| 5. Cube of isothermal grey gas (κL = 1), cold black walls | flux into each wall face, the gas emission integrated over the five other walls (`exact::cube_wall_flux`, adaptive Gauss–Legendre to 1e-10) | 600 wall faces of 10³ hexahedra: mean z² 0.74, the largest \|z\| 3.2; every wall mean within 0.08 % on hexahedra and within 0.17 % on perturbed polyhedra |
| 6. Sobol against pseudo-random emission | cases 1 and 3 | below; at 512 000 bundles Sobol is 13 times (slab) and 8 times (plates) more accurate |

<img src="../figures/gallery/radiation_sobol.png" alt="Root-mean-square error of the slab wall flux and of the plate exchange against the number of bundles, for scrambled Sobol and for pseudo-random emission points on log axes: the Sobol errors are lower and fall faster than the square-root line that the pseudo-random errors follow" width="770" height="506">

**Sobol against pseudo-random emission (case 6, the benchmark rule of
section 4).** The position and the direction of every bundle come from
one Owen-scrambled Sobol point per emitter (Burley 2020); a wall face
picks its triangle with the first coordinate and uses the rest of that
coordinate inside the triangle, so the position and the direction of a
wall bundle form one stratified point in four dimensions.
`Settings::points = Points::Random` gives the plain Monte Carlo estimate
with keyed pseudo-random numbers. Over 16 independent calls per point,
the error of the slab wall flux falls as N^-0.70 with the Sobol points
and as N^-0.52 with pseudo-random ones, and the error of the plate
exchange as N^-0.63 against N^-0.50. At 512 000 bundles the Sobol points
are 13 times (slab) and 8 times (plates) more accurate, which is the
accuracy of 180 and 60 times as many pseudo-random bundles.

**Speed.** On a cloud machine with 4 cores, one million bundles in the
furnace take 84 s on one thread, 44 s on two and 20 s on four, about
84 µs per bundle on one thread. A bundle there crosses the chamber
several times between the grey walls before Russian roulette ends it. On
MPI ranks with one thread each, the polyhedral case of the example
`mpi_radiation` (2 431 cells, one million bundles) takes 22.1 s on one
rank, 11.8 s on two and 6.2 s on four, with 1.8 million hand-overs
between the ranks, and the tallies are bitwise those of one rank.

**CPU = GPU.** On a Tesla T4 (Google Colab, 2026-12-25) every tally of the
GPU is bitwise the CPU's and every energy account closes. The CPU column
is the 2 threads of the Colab machine; the times include the emission on
the host and the transfers.

| Case | Cells | Bundles | CPU, 2 threads | GPU | Speed-up |
|---|---|---|---|---|---|
| slab, κL = 1 (case 1) | 160 | 1 000 000 | 4.09 µs per bundle | 0.76 µs | 5.4 |
| isothermal enclosure (case 2) | 5 760 | 999 992 | 17.5 µs | 1.46 µs | 12.0 |
| parallel plates (case 3) | 567 | 999 993 | 8.14 µs | 0.53 µs | 15.4 |
| mixed walls, polyhedra | 33 046 | 3 999 919 | 78.3 µs | 7.69 µs | 10.2 |

Repeat it with the notebook `tools/notebooks/radiation_colab.ipynb`
([recipe 259](../recipes/radiation.md#radiation-call)).

```
pip install gmsh matplotlib numpy
python3 examples/meshes/furnace.py --size 0.15 --out output/furnace.msh
cargo run --release -p foehncraft-radiation --example furnace -- \
    output/furnace.msh output/furnace 16000000
cargo run --release -p foehncraft-radiation --example sobol_study > output/sobol.csv
python3 -m tools.plot.radiation_furnace docs/figures/gallery output/furnace output/sobol.csv
cargo test --release -p foehncraft-radiation --test cases -- --nocapture
```

`output/furnace/furnace.vtkhdf` opens in ParaView with the source, its
error, the temperature and the absorption coefficient in the cells, and
the incident and net flux with its error on every boundary.

[↑ back to top](#thermal-radiation)

---

<a id="furnace-paths"></a>
## 281. Paths of energy bundles in the box furnace, and the net flux into every wall

<img src="../figures/gallery/radiation_paths_3d.png" alt="The box furnace in 3D, seen from above the near side wall, with the seven cooled tubes under the roof. The floor, the far side wall and the front wall with the burner are coloured by the net radiative flux into the wall, brightest on the floor and the side wall opposite the flame and on the burner disc, dark on the side wall around the tube ends. Sixty bundle paths cross the chamber as straight lines between wall reflections, cyan for bundles from the gas and green for bundles from the walls, each fading as its energy is absorbed" width="800" height="512">

**Paths from the call itself.** The furnace of [gallery 259](#furnace)
with the same mesh, flame and walls and the same call of 18 million
bundles. `Domain::trace` takes the arguments of `Domain::solve` and the
bundles to follow (`pick`: how many of each emitter, counted from its
first). It emits these bundles as the call does, with the same emitters,
weights and Sobol points, and moves them with the same kernel, whose
tracing hook does nothing in a call and on the GPU. A traced path is
therefore the path that bundle takes in the call, and the energy it
leaves in the cells and on the walls is its share of the call's result:
the test `tests/trace.rs` traces every bundle of a call of 20 000 and
finds the absorbed power of every cell, the net flux of every wall face
and the energy account of the call again, to the quantum.

The example `furnace` with `PATHS = 60` draws the emitters in proportion
to their power (systematic sampling over the cells, then the wall faces),
so the 60 paths are a fair sample of the call: 40 start in the gas and 20
on the walls. Every point of a path is where the bundle leaves a cell (145
points per path on average), is reflected at a grey wall, or ends.

**A path fades with the energy it still carries.** In every cell the gas
takes the share 1 − exp(−κℓ) of it; a grey wall absorbs ε of what
arrives (0.75 for the refractory, 0.85 for the tubes) and sends the rest
back diffusely. Each reflection leaves the bundle with less of its energy, and a bundle
ends when Russian roulette takes what is left. Three of the 60 leave
through the opening; in the whole call 0.8 % of the emitted power does
(80 kW of 10 242 kW).

<img src="../figures/gallery/radiation_paths_plane.png" alt="Side view of the furnace, x from 0 to 4 m and z from 0 to 2.5 m, with the gas temperature on the mid-depth plane in Rainbow Desaturated: the flame leaves the burner on the left, peaks at 1950 K and leans up towards the outlet on the right. The 60 bundle paths are drawn over it as white lines from their start points, bright while they carry most of their energy and faint after the first wall" width="800" height="533">

<img src="../figures/gallery/radiation_paths_walls.png" alt="The net radiative flux into the six walls of the furnace on one Inferno scale, in two rows: floor, roof and front wall with the burner disc; the side wall y = 0, the side wall y = 2 m and the back wall with the opening. The floor and both side walls are brightest opposite the flame core, the roof is dark behind the tubes, the side walls have dark rings around the tube ends, and the burner disc is bright" width="800" height="387">

**The net flux into every wall** from the same call: the floor takes
36 kW/m² on average, the side walls 33 and 34, the back wall 36, the front wall
with the burner 27 and the roof 9. The floor and the side walls see the
flame core and take up to about 65 kW/m² opposite it. The roof lies
behind the cold tubes (620 K), which take 102 kW/m² themselves and send
little back; next to them the side walls emit more than they receive
(close to zero in the dark rings around the tube ends). The two side
walls agree within the noise, as the furnace is symmetric about its
mid-depth plane.

The paths do not depend on the number of bundles of the call: bundle k
of an emitter takes the same Sobol point, so a call of 200 000 bundles
traces the same 60 paths, in the same points, in a few seconds. The
call of 18 million bundles takes 2 h 15 min on 16 threads, tracing the 60
bundles in 0.15 s.

```
pip install gmsh matplotlib numpy
python3 examples/meshes/furnace.py --size 0.15 --out output/furnace.msh
cargo run --release -p foehncraft-radiation --example furnace -- \
    output/furnace.msh output/furnace 16000000 60
python3 -m tools.plot.radiation_paths docs/figures/gallery output/furnace
cargo test --release -p foehncraft-radiation --test trace
```

`output/furnace/paths.csv` has one row per point of a path (path,
emitter kind, point, what happens there, position, the fraction of the
energy left), for ParaView or any plotting tool.

<img src="../figures/gallery/radiation_furnace_hero.jpg" alt="Cutaway of the box furnace on a dark background, the near half taken off at the flame plane: the plane shows the gas temperature of the flame from the burner disc; the seven cooled tubes under the roof, the floor and the far walls are coloured by the net radiative flux into them; paths of energy bundles cross the chamber, cyan from the gas and magenta from the walls, fading as the gas absorbs them; the flue gas opening is outlined on the back wall" width="800" height="450">

**The hero image** of the same furnace from one call of 8 million bundles
(about 75 s on four cloud cores): the near half is taken off at the flame
plane, which shows the gas temperature; behind the tube bank the plane is
cut away in a step so the far side wall shows. Walls, floor and tubes carry
the net radiative flux, smoothed over patches of about 0.25 m against the
Monte Carlo noise of single faces; 45 of 120 traced paths run in front of
the plane. The cooled tubes take up 712 kW (102 kW/m²). The flame is the
prescribed one of the example; the radiation is the solver's.

```
pip install gmsh meshio pyvista matplotlib
python3 examples/meshes/furnace.py --out output/furnace.msh
cargo run --release -p foehncraft-radiation --example furnace -- \
    output/furnace.msh output/furnace 8000000 120
python3 examples/applications/radiation_furnace/hero.py \
    output/furnace.msh output/furnace radiation_furnace_hero.png
```

[↑ back to top](#thermal-radiation)

<a id="radiation-gaps"></a>
## 380. Radiation across the air gap of two concentric pipes, transparent and participating

<img src="../figures/gallery/cht_concentric_radiation.png" alt="Left: a cut-away view of a pipe-in-pipe exchanger, a quarter removed, coloured by the computed temperature with radiation across the air gap: hot water near 363 K in the core, the steel tube at 355 K, the temperature falling across the 4 mm air gap to about 309 K at the outer steel tube, cold oil near 300 K and an insulating shell outside. Right: the temperature along the radius for three runs with the six layers shaded: without radiation the gap takes a 50 K drop and 28.73 W per metre cross it; with radiation across a transparent gap the drop is 46 K and the heat flow 44.22 W per metre against the exact 44.23; with a gap gas of absorption coefficient 100 per metre the curve is nearly the same and 43.76 W per metre cross" width="1320" height="572">

**The case.** `cht_concentric_pipes_radiation_periodic.toml` is the
pipe-in-pipe module of gallery 379 (hot water in a 10 mm core, two steel
tubes with an air gap at rest between r = 11 and 15 mm, cold oil in the
annulus, an insulating shell; an axisymmetric wedge of 5°, one periodic
module of 20 mm) with thermal radiation across the gap. Three keys switch
it on:

```toml
[materials.tube-steel]
# …
emissivity = 0.8                   # grey diffuse surface (oxidised steel)

[radiation]
regions = ["gap"]                  # the gas regions that radiate
bundles = 100000                   # energy bundles per radiation call
interval = 10                      # energy solves between two calls
```

The gap's cells form the radiation mesh. Its faces to the two tubes are
grey diffuse walls at the face temperature with the steel's emissivity; the
wedge planes are mirrors, which gives the full ring by symmetry; the gap's
periodic pair is kept, and a bundle that leaves through one end goes on
from the other, so the gap is infinitely long. Every 10 energy solves a
call follows 100 000 bundles from the gas and the walls. Its net powers go
into a running mean (the window grows with the run, so the statistical
noise falls as the run settles) and into the energy rows as linearised
sources (the emission implicit, Fleck and Cummings 1971). The power a tube
surface absorbs or emits goes into the steel cell behind it.

**Reference.** The gas is transparent, so conduction and radiation cross
the gap side by side. The heat flow per metre q′ solves

q′ = (T₁ − T₂)/R_gap + 2π r₁ σ (T₁⁴ − T₂⁴)/(1/ε + (r₁/r₂)(1/ε − 1)),

where the surface temperatures are T₁ = 360 K − q′ (R_water + R_tube) and
T₂ = 300 K + q′ (R_tube + R_oil). The resistances are those of gallery
379. The exact value is q′ = 44.23 W/m, up from 28.73 W/m without
radiation: at these temperatures radiation with ε = 0.8 carries about as
much as the 4 mm of still air.

**Result.** 44.233 W/m against the exact 44.226 W/m (+0.017 %). Every
interface carries the same heat to 0.02 %. Of it, 18.36 W/m cross the gap
as radiation (the inner tube emits what the outer one absorbs, to 4·10⁻⁴,
the statistical noise of the mean) and 25.87 W/m by conduction. The
ledger books the radiation as a source of the thermal account. The run
converges in 1858 iterations (186 radiation calls), 42 s on 4 threads.

With `--set materials.gap-air.absorption_coefficient=100` the gap gas
takes part (κ = 100 1/m, optical thickness 0.4 across the gap). The gas
absorbs part of the radiation between the tubes and emits it again at its
own temperature, and the heat flow drops slightly to 43.77 W/m. The exact
check of the participating coupling is a grey gas slab in radiative
equilibrium between black walls (test
`participating_gas_slab_reaches_radiative_equilibrium`): the energy
equation with radiation finds the equilibrium of the gas, and the flux
matches the exact integral equation.

The radiation crate checks the periodic wrap against exact solutions
(`crates/foehncraft-radiation/tests/periodic.rs`):

| check | result | exact |
|---|---|---|
| isothermal slab τ = 1, periodic sides, hexahedra and polyhedra | within 0.06 % | 1 − 2E₃(τ) |
| grey plates ε = 0.7/0.4, transparent | 5·10⁻⁷ | σ(T₁⁴ − T₂⁴)/(1/ε₁ + 1/ε₂ − 1) |
| grey concentric cylinders, transparent gap, ring periodic along the axis | 1.3·10⁻⁴ | A₁σ(T₁⁴ − T₂⁴)/(1/ε₁ + A₁/A₂ (1/ε₂ − 1)) |
| grey gas in radiative equilibrium, τ = 1 | Ψ 0.5536 (repeated calls); 0.5516 (coupled through the energy equation) | 0.55341 (own quadrature of the integral equation, Heaslet and Warming 1965) |

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_concentric_pipes_periodic.toml --out output/plain
target/release/foehn flow examples/cases/flow/cht_concentric_pipes_radiation_periodic.toml --out output/radiation
target/release/foehn flow examples/cases/flow/cht_concentric_pipes_radiation_periodic.toml \
    --set materials.gap-air.absorption_coefficient=100 --out output/participating
pip install matplotlib numpy
python3 -m tools.plot.cht_concentric_radiation output/plain output/radiation output/participating docs/figures/gallery/cht_concentric_radiation.png
```

[↑ back to top](#thermal-radiation)

<a id="radiation-honeycomb"></a>
## 384. A honeycomb store channel charged with hot air, radiation between its walls at a controlled cost

<img src="../figures/gallery/honeycomb_channel_temperature.png" alt="Three stacked side views of one quarter channel of a ceramic honeycomb brick, 150 mm long, the height stretched four times, coloured by temperature from 300 K (blue) to 1073 K (red). Hot air enters at the left. At 300 s the ceramic is hot only in the first 40 mm and the air cools to about 590 K at the outlet; at 600 s the front has moved to the middle; at 900 s the ceramic is above 700 K almost to the outlet. The air is hottest on the channel axis and cools towards the ceramic wall" width="1300" height="826">

<img src="../figures/gallery/honeycomb_channel_profiles.png" alt="Left: the ceramic temperature along the channel at 300, 600, 900 and 1200 s for three runs. With radiation (solid lines) the front lies about 20 K above the run without radiation (dashed) in the middle of the brick and up to 70 K above it at the inlet early in the charge, where the hot plenum shines into the channel; the run with radiation on a fixed dense schedule (dots) lies on the controlled run. Right: the air leaving the channel over 1200 s, rising from about 420 K after the first step to about 930 K, about 15 to 20 K warmer with radiation; the two radiation runs agree" width="1560" height="598">

**The case.** `cht_honeycomb_channel_radiation.toml` is one quarter
channel of a ceramic honeycomb thermal store, the brick being charged by
hot air: square channels of 6.9 mm at a pitch of 13.8 mm (open fraction
0.25), 150 mm long, a made-up cordierite-like ceramic (ε 0.9) and air with
constant properties near 800 K. All four sides are symmetry planes (the
centre planes of the channel and of its walls), 60 × 12 × 12 hexahedra.
Air enters at 2 m/s and 1073 K into the brick at 300 K (Re about 80,
laminar). The flow settles in 0.3 s and is then held (frozen-flow march,
D118); the temperatures of air and ceramic march with steps of 5 s to
20 minutes.

The air is a transparent gas, so radiation runs between the channel walls:
a hot wall upstream heats the cooler wall downstream across the channel.
The bundles reflect at the symmetry planes and so see the full channel.
The inlet looks into the hot plenum in front of the brick, the outlet into
the cold store below it:

```toml
[radiation]
regions = ["fluid"]
bundles = 50000            # the first call
error = 0.01               # target standard error of the running mean
min_bundles = 10000
max_bundles = 1000000
interval = 2               # energy solves between calls, at least
max_interval = 200         # … and at most
average = 4
surroundings = { xmin = 1073.0, xmax = 300.0 }   # black openings at these temperatures
```

**Cost control (RA1).** With `error`, each call takes the bundles that
bring the running mean of the absorbed powers to the target standard
error: the error of a call falls as 1/√N, so the next call takes N
(e/e_target)², within the bounds. With `max_interval` above `interval`,
a call comes only when the power the walls emit at the current
temperatures has moved since the last call by more than a third of the
error of the mean (no call while the source is converged within its own
noise), and after 200 solves in any case; the change is summed with its
sign within blocks of neighbouring faces, so the noise of single faces
cancels and a moving front counts (gallery 387f). When the emission has
drifted by more than the noise of one call since the first call of the
running mean, the mean starts again from the new call, because the
earlier calls saw temperatures the field has left. Between calls the source stays
as it was, its emission linearised in T, so the energy equation stays
stable however far apart the calls are.

**Result.** 248 radiation calls with 2.53 million bundles in all, 10 000
in most calls; the mean error at the end is 0.53 %. Radiation takes 9.9 s
of the run (4.3 %, measured with three other runs on the machine; on a
quiet machine before the change of gallery 387f, 268 calls took 3.9 s of
139 s); the same run without radiation takes 141 s.
The radiation moves heat along the channel ahead of the convective front:
at 600 s the middle of the brick is 678 K against 656 K without
radiation, and the air leaves at 742 K against 723 K. At the end the
plenum still radiates 0.14 W into the channel while the outlet loses 0.22 W
to the cold store; the ledger books both as boundary rows `thermal
radiation` of `xmin` and `xmax`, and the heat balance of every step closes
to 10⁻¹² relative.

The own reference is the same case with radiation on a fixed dense
schedule (200 000 bundles every 2 solves: 2436 calls with 487 million
bundles, 193 times those of the controlled run, and about 880 s of the
18 min run, measured while other runs shared the machine). The two runs
agree to 1.3 K in the air leaving the channel and to 2.2 K in the ceramic
at any time, while radiation itself moves these temperatures by up to
20 K and 25 K; the dots of the fixed run lie on the lines of the
controlled run in the right picture.

**The slab with conduction and radiation.** The exact check of the
controller is the grey slab of gallery 380 with a conducting gas (test
`slab_with_conduction_and_radiation_matches_the_exact_solution`): κL = 1,
conduction–radiation number N = kκ/(4σT₁³) = 0.1, black walls at about
993 K and 507 K. The exact solution is our own: the energy equation with
the exact radiative flux of a slab whose emissive power is constant on
each of 400 layers, solved by Newton's method
(`foehncraft_radiation::exact::slab_conduction_radiation`; its limits N → 0,
N → ∞, τ → 0 and τ → ∞ are tested against the integral equation of
radiative equilibrium, the linear profile, conduction plus the exchange of
two black plates and Rosseland diffusion). The coupled run gives the heat
flux 42 154 W/m² against 42 217 (−0.15 %) and the radiative part at the
hot wall 29 472 W/m² against 29 325 (+0.5 %), with 17 calls and 100 000
bundles in all; the fixed schedule of gallery 380 (100 000 bundles every
5 solves) would have spent about 24 million.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/cht_honeycomb_channel_radiation.toml --out output/hc_rad
# without radiation: remove the [radiation] table; fixed schedule: bundles = 200000,
# interval = 2 and no error, min_bundles, max_bundles, max_interval
target/release/foehn flow hc_norad.toml --out output/hc_norad
target/release/foehn flow hc_fixed.toml --out output/hc_fixed
pip install matplotlib numpy h5py
python3 -m tools.plot.honeycomb_channel_radiation output/hc_rad output/hc_norad output/hc_fixed docs/figures/gallery
```

---

<a id="radiation-wsgg"></a>
## 384a. A flue-gas pass of a boiler: the gas radiates by the weighted sum of grey gases

<img src="../figures/gallery/flue_gas_channel_temperature.png" alt="Two side views of a plane channel 2 m long and 324 mm wide between steel walls 12 mm thick, the height stretched two times, coloured by temperature from 600 K (blue) to 1500 K (red); flue gas enters at the left at 1500 K. Top, with the gas radiating by WSGG: the whole core of the gas cools along the channel, to about 1310 K on the centre plane at the outlet, and thin hot layers lie on the walls. Bottom, without radiation: only a thin layer next to each wall cools, the core stays at 1500 K to the outlet" width="1057" height="688">

<img src="../figures/gallery/flue_gas_channel_profiles.png" alt="Left: the heat flux through the steel wall into the water side along the channel for four runs. WSGG (red) and the grey gas at the mean beam length (green, dash-dot) lie on each other, from about 168 kW per square metre at the inlet down to about 34 kW per square metre at 1.5 m, rising to 46 near the outlet; 210 and 211 kW per metre for both walls. The grey gas at the Planck mean (orange, dotted) lies above, 277 kW per metre. Without radiation (blue, dashed) the flux is below 40 kW per square metre at the inlet and about 4 further on, 23 kW per metre. Right: the gas on the centre plane falls from 1500 K to 1314 K with WSGG, to 1287 K with the grey gas at the beam length, to 1137 K with the Planck-mean grey gas, and stays at 1500 K without radiation" width="1560" height="598">

**The case.** `cht_flue_gas_channel_wsgg.toml` is a made-up, generic
flue-gas pass of a boiler: a plane channel 0.3 m wide and 2 m long between
steel walls 12 mm thick (ε 0.8), cooled from outside at 600 K (the water
side), half of it by symmetry on 80 × 54 hexahedra in 2D. Flue gas of
natural gas burnt with some excess air (x_H₂O = 0.18, x_CO₂ = 0.09,
1 atm) enters at 1500 K and 5 m/s; the flow is laminar with constant
properties to keep the case short. The bundles reflect at the centre plane
and the z planes, so they see the full channel, infinitely wide; the inlet
looks into the furnace (black at 1500 K), the outlet into the pass after
it (black at 1100 K).

```toml
[radiation]
regions = ["fluid"]
bundles = 200000           # shared by the grey gases by their power
interval = 10
average = 10
surroundings = { inlet = 1500.0, outlet = 1100.0 }

[radiation.gas]
model = "wsgg"
coefficients = "bordbar2014"
x_h2o = 0.18
x_co2 = 0.09
```

**The model (RA2).** The set of Bordbar, Węcel & Hyppänen (2014, Table 1)
splits the gas into four grey gases and a window. At the molar ratio
x_H₂O/x_CO₂ = 2 and p_a = 0.27 atm the grey gases have κ_j = 0.018,
0.199, 1.61 and 18.2 1/m; at 1500 K they carry the weights 0.34, 0.30,
0.17 and 0.04 of the black body, the window the rest. Each grey gas is
one Monte Carlo call with its share of the 200 000 bundles; the sum of
the calls is the radiation of the gas, and the run record names the set
and its paper (`result.json` → `radiation.spectral`). The engine is
checked on an isothermal slab against the exact sum of grey gases
Σ a_j σT⁴ (1 − 2E₃(κ_j L)) to 4·10⁻⁵, within its noise.

**Result.** The run converges in 698 iterations and 2.5 minutes on 4
threads, 70 radiation calls taking 89 % of it. The gas radiation carries
88 % of the heat that crosses the wall (917 of 1047 W in the half channel
0.01 m deep): 210 kW per metre of depth for both walls, against 23 kW/m
without radiation, where only a thin layer next to the wall cools. With
radiation the whole core cools, to 1314 K on the centre plane at the
outlet. The same case with a grey gas:

| Gas model | Heat through both walls (kW/m) | Centre plane at the outlet (K) | Run (s) |
|---|---|---|---|
| WSGG, Bordbar 2014 | 210 | 1314 | 152 |
| grey, κ = 0.365 1/m: ε of the set at the mean beam length 1.8 H and 1500 K | 211 | 1287 | 167 |
| grey, κ = 1.151 1/m: the Planck mean of the set at 1500 K | 277 | 1137 | 78 |
| no radiation | 23 | 1500 | 4 |

The grey gas at the mean beam length, the classic hand estimate, gives
the total heat within 1 % here, because its κ was taken from the
emissivity of this set at this composition and the inlet temperature; it
cools the core 27 K more. The grey gas at the Planck mean, right only for
an optically thin gas, overstates the heat by 32 %: it lets the strong
bands emit from the whole channel although they absorb their own
radiation within centimetres. The flux rises over the last 0.4 m because
the outlet looks into black surroundings at 1100 K, a brighter view than
the real pass beyond it (a gas of emissivity about 0.3 between cold
walls); a longer channel or a cooler `surroundings.outlet` moves it.

```
cargo build --release -p foehncraft-cli
C=examples/cases/flow/cht_flue_gas_channel_wsgg.toml
target/release/foehn flow $C --out output/fg_wsgg
target/release/foehn flow $C --set radiation.gas.model=grey --set materials.flue-gas.absorption_coefficient=0.365 --out output/fg_grey_beam
target/release/foehn flow $C --set radiation.gas.model=grey --set materials.flue-gas.absorption_coefficient=1.151 --out output/fg_grey_planck
# without radiation: remove the [radiation] and [radiation.gas] tables
target/release/foehn flow fg_norad.toml --out output/fg_norad
pip install matplotlib numpy h5py
python3 -m tools.plot.flue_gas_channel_wsgg output/fg_wsgg output/fg_grey_beam output/fg_grey_planck output/fg_norad docs/figures/gallery
```
---

<a id="line-by-line"></a>
## 383. Line by line: the spectrum of a hot gas, a non-isothermal slab and a box with a hot zone

<img src="../figures/gallery/lbl_slab.png" alt="Left: the spectral absorption coefficient from 500 to 4500 per centimetre of the open synthetic gas, line by line on a logarithmic scale from 1e-6 to 1000 per metre: four bands of thousands of lines, the hottest layer at 1782 K in dark red with its bands wider and its line wings filled in, a cold layer at 402 K in blue below it. Middle: the spectral net flux into the wall at x = 0, only inside the bands, 11529 watts per square metre in all. Right: along the 1 m slab the temperature peaks at 1782 K near x = 0.4 m; the radiative source is −130 kW per cubic metre in the hot layers and slightly positive near the cold walls; the Monte Carlo points with three-sigma bars sit on the exact line-by-line curve" width="1540" height="506">

<img src="../figures/gallery/lbl_box.png" alt="Spectral Monte Carlo in a box of 2 by 1.2 by 1 m: left, the radiative source on a horizontal cut through the hot zone, deeply negative (down to −220 kW per cubic metre) at the edges of the 1800 K zone and its 2000 K core off the centre, near zero in the warm gas; middle, the net flux into the floor, up to 12 kW per square metre below the hot zone and falling off towards the far end, 11.83 kW in all; right, the grey end wall at x = 2 m with emissivity 0.7, about 2 kW per square metre, 2.12 kW in all" width="1650" height="484">

**The tool.** `radiation.lbl` is the line-by-line reference of RA3 (the
[advanced radiation path](../assessments/radiation-advanced-models-path.md),
D368): an offline tool, not part of a flow run. It sums the absorption
coefficient κ_η of every line at a gas state on a fine wavenumber grid,

κ_η = Σ N_m S_l(T) f_V(η − η_l; γ_D, γ_L),

with the line intensity S_l scaled from 296 K by the Boltzmann factor of
its lower state, the stimulated emission and the partition sum, the
Doppler and Lorentz half widths of the state (air and self broadening,
temperature exponent, pressure shift) and the Voigt profile f_V. The Voigt
function is Weideman's 32-term rational approximation near the line
centre and the Laplace continued fraction of erfc away from it (relative
error below 10⁻⁷). The far wings go on a coarse grid ten times wider and
are interpolated; near the centre and the cut the fine points take the
exact profile minus that interpolant, so the line centres are exact. Every
grid point sums its lines in order of wavenumber, so a spectrum is
bitwise the same on any number of threads.

On top of the spectra: the **exact line-by-line slab** of homogeneous
layers between black walls (in every wavenumber the exact solution with
exponential integrals, then the sum over the grid), and **spectral Monte
Carlo** in slabs and boxes: each bundle carries one wavenumber, sampled
from the spectral emission of its emitter (Wang & Modest 2007), and walks
the cells of the box with the voxel traversal of Amanatides & Woo (1987,
the graphics method for uniform grids). Walls are grey and diffuse or
mirrors. Batches of bundles give the standard errors.

**The data.** Real spectra need HITEMP 2010 (water vapour, carbon
dioxide; Rothman et al. 2010) or HITRAN, free at hitran.org, with the TIPS
partition sums. They are not in the repository (D201,
[data sources](../verification/DATA_SOURCES.md)). The cases here use an
**open synthetic line list** in the same file format: two statistical
bands of random lines (Poisson centres, Malkmus intensities, lower-state
energies that widen the bands as the gas heats) filed as water vapour and
two filed as carbon dioxide. Its Planck-mean absorption coefficient is
about 0.3 1/m at furnace states, a realistic order, but it is **not the
spectrum of either molecule**.

**The slab** (`lbl_synthetic_slab.toml`): 1 m between cold black walls,
20 layers, the temperature peaking at 1782 K near x = 0.4 m and the water
fraction following it; 7906 lines on 200 001 grid points (0.02 cm⁻¹). The
exact line-by-line net flux into the walls is 11 529 and 10 698 W/m²;
10 million Monte Carlo bundles give 11 532 ± 9 and 10 697 ± 8 W/m², and
every layer source agrees within 2.5 standard errors. 3 s on 4 threads.

**The box** (`lbl_synthetic_box.toml`): 2 m × 1.2 m × 1 m, 40 × 24 × 20
cells, a hot zone at 1800 K with a 2000 K core off the centre inside warm
gas at 900 K, black walls at 400 K and one grey end wall (ε 0.7); 40
million bundles in 12 s on 4 threads. The floor takes 11.83 ± 0.01 kW,
the grey end wall 2.12 kW; the energy account (emitted = absorbed by the
gas and the walls + roulette) closes to 3·10⁻¹³.

**Checks** (`crates/foehncraft-radiation/tests/lbl.rs` and the unit tests
of the module):

| check | result | exact |
|---|---|---|
| Voigt function against direct quadrature of the convolution, x to 150, y 0.05 to 10 | below 10⁻⁶ | |
| Voigt on the imaginary axis | below 10⁻⁷ | e^{y²} erfc(y) |
| line area at 296 K | 10⁻⁵ | S N (minus the cut Lorentz wings) |
| regular band of 401 Lorentz lines | 2·10⁻³ (the lines beyond the cut, corrected) | Elsasser's closed sum |
| one Lorentz line through 0.01 to 3 m | 10⁻⁴ | Ladenburg–Reiche equivalent width |
| two grids against every point exact | 10⁻³ pointwise, 10⁻⁵ band integral | |
| isothermal grey slab τ = 0.1, 1, 5 | 10⁻¹⁰ | σT⁴ (1 − 2E₃(τ)) |
| spectral Monte Carlo slab, 5 layers of synthetic gas, 600 to 1800 K | within 4 standard errors (1 %) | exact line-by-line slab |
| grey walls across a transparent slab | within 4 standard errors | σ(T₁⁴ − T₂⁴)/(1/ε₁ + 1/ε₂ − 1) |
| grey cube, κL = 1 | within 4 standard errors (0.2 %) | own quadrature of the wall flux |
| box with four mirror sides | within 4 standard errors | exact line-by-line slab |
| thread counts 1, 2, 3, 4 | bitwise equal | |

```
cargo build --release -p foehncraft-cli
target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_slab.json
target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_box.json
pip install matplotlib numpy
python3 -m tools.plot.lbl_reference slab output/lbl_synthetic_slab docs/figures/gallery/lbl_slab.png
python3 -m tools.plot.lbl_reference box output/lbl_synthetic_box docs/figures/gallery/lbl_box.png
```

---
<a id="fsck-wsgg"></a>
## 385. k-distributions, the FSCK slab and our own WSGG fit from the line-by-line spectra

<img src="../figures/gallery/lbl_fsck_wsgg.png" alt="Left: k-distributions k(g) on a logarithmic scale from 1e-6 to 100 per metre against g from 0 to 1, for the hottest layer at 1782 K (solid) and a cold layer at 402 K (dashed), each Planck-weighted at 500, 1000, 1500 and 2000 K in blue, green, orange and dark red: zero (the windows) up to g of about 0.25 to 0.33, then rising smoothly to about 100 per metre at g = 1. Middle: total emissivities from 0.001 to 0.3 against the pressure path from 0.001 to 10 m atm on logarithmic axes, line-by-line points and the fitted four-gas WSGG curves through them at 400, 800, 1200, 1600 and 2000 K from blue to dark red; rms error 1.5 %, largest 7.4 %. Right: the radiative source along the 1 m slab with its temperature peak of 1800 K near x = 0.4 m, the exact line-by-line curve in blue, FSCK with 32 g points in green close to it, the fitted WSGG model in dark red above it in the cold layers; the wall flux is 5.6 % low with FSCK and 15.8 % low with WSGG" width="1650" height="517">

**What it is.** RA3 part 2 turns the line-by-line spectra of gallery 383
into the quantities of the band models, so that RA2 (WSGG) and RA4 (FSCK,
SLW) get their tables from our own spectra and a reference to check them
against.

* **k-distributions.** Sorting κ_η of a state and accumulating the
  Planck weights at T_p in that order gives g(T_p, φ, k), the
  Planck-weighted fraction of the spectrum with κ_η below k; its inverse
  k(g) is smooth and monotonic and replaces the spectrum (Modest & Zhang
  2002; Modest 2003). The g quadrature is Gauss–Legendre on two panels,
  [0, 0.9] and [0.9, 1], half of the points in the steep top where the
  strong line centres are. `[lbl.kdist]` writes k(g) of every state at
  chosen Planck temperatures into `kdist.csv`: the table a FSCK look-up
  is made of.
* **The FSCK slab.** The correlated method picks a reference state φ₀ at
  T₀; at every g₀ node a layer takes k(T₀, φ_j; g₀), its own spectrum
  Planck-weighted at T₀, and emits a(T_j, T₀, g₀)·E_b(T_j) with the
  stretching factor of the reference spectrum, averaged over each g cell
  so that Σ w a = 1 exactly. The slab is then solved exactly in every g
  node with the same exponential-integral solver as the line-by-line
  slab (one quadrature-point solver for both), so the difference between
  the two is the error of the FSCK model alone.
* **Our own WSGG coefficients.** `[lbl.wsgg]` computes the total
  emissivities ε(T, p_a L) of a mixture line by line over a table of
  temperatures and pressure paths and fits
  ε ≈ Σ_j a_j(T)(1 − e^{−k_j p_a L}) with a_j(T) polynomials in T/T_ref:
  for given k_j the polynomial coefficients follow from a linear least
  squares fit of the relative error (Householder QR), and the k_j from
  Nelder–Mead on log k_j from three starts. This is how the published fits
  are made (Bordbar, Węcel & Hyppänen 2014); done on our own spectra the
  coefficients are our own. The fitted model is solved in the slab too
  (one grey gas per quadrature point plus the transparent window).

**The case** (`lbl_synthetic_fsck_wsgg.toml`): the slab of gallery 383
(1 m, 20 layers, peak 1782 K, black walls at 300 K, open synthetic gas,
not the spectrum of water or carbon dioxide), 4 s on 4 threads.

| solution | net flux into the wall at x = 0 | at x = L |
|---|---|---|
| exact line by line | 11 529 W/m² | 10 698 W/m² |
| FSCK, 32 g points, reference the hottest layer | 10 888 W/m² (−5.6 %) | 9 674 W/m² (−9.6 %) |
| own WSGG fit, 4 grey gases, a_j(T) of order 4 | 9 711 W/m² (−15.8 %) | 8 473 W/m² (−20.8 %) |

The WSGG fit reproduces the line-by-line emissivities from 400 to 2000 K
and 0.001 to 10 m·atm with an rms error of 1.5 % (largest 7.4 %), with
k_j = 0.25, 2.98, 30.3 and 295 1/(m·atm). In the slab both models are
close in the hot core, where most of the radiation is emitted, and miss in
the cold layers: the spectrum of the hot gas is not the spectrum of the
cold gas at the same g (FSCK) or the same grey gas (WSGG). That is the
correlation error the multi-scale FSCK and the SLW reference approach of
RA4 address; the synthetic gas, whose bands widen strongly with
temperature, makes it larger than real water vapour would. Real HITEMP
2010 spectra and the published non-homogeneous slabs (Bordbar et al.
2014) follow once the data is downloaded.

**Checks** (`crates/foehncraft-radiation/tests/lbl.rs` and the unit tests
of `lbl::kdist`, `lbl::wsgg_fit`):

| check | result | exact |
|---|---|---|
| Gauss–Legendre, 6 points | x⁰ … x¹¹ to 10⁻¹³ | the integral |
| k(g) of a flat spectrum; stretching factors | constant to 10⁻¹²; Σ w a = 1 to 10⁻¹², a = 1 at T = T₀ | |
| FSCK, homogeneous isothermal slab of 0.05, 0.5, 5 m | 3·10⁻² with 8, 4·10⁻³ with 16, 2·10⁻³ with 32 g points | exact line-by-line slab |
| FSCK, 5 layers 600 to 1800 K | wall fluxes 2 to 15 % low for three reference states, hot core within 5 % | exact line-by-line slab (the correlation error, kept known) |
| WSGG fit of a known 3-gas model | 10⁻⁵, k_j to 10⁻³ | the model's emissivities |
| WSGG fit of the synthetic gas, 3, 4, 5 grey gases | rms 5, 2.5, 2 % or better, falling with more gases; a_j ≥ 0, Σ a_j < 1 | line-by-line emissivities |

```
cargo build --release -p foehncraft-cli
target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_fsck_wsgg.json
pip install matplotlib numpy
python3 -m tools.plot.lbl_reference fsck output/lbl_synthetic_fsck_wsgg docs/figures/gallery/lbl_fsck_wsgg.png
```


<a id="slw-albdf"></a>
## 386. SLW and the ALBDF tables from the line-by-line spectra

<img src="../figures/gallery/lbl_slw.png" alt="Left: the absorption-line blackbody distribution function F(C) from 0 to 1 against the absorption cross section C from 1e-5 to 100 m²/mol on a logarithmic axis, for the hottest layer at 1782 K (solid) and a cold layer at 402 K (dashed), each at blackbody temperatures of 500, 1000, 1500 and 2000 K in blue, green, orange and dark red; all curves rise from 0.3 to 0.45 at the smallest cross section to 1 at about 10 m²/mol, the cold gas to the left of the hot one. Middle: the SLW wall flux error in per cent against the number of grey gases from 1 to 60 on a logarithmic axis, both walls; it swings between -62 and +109 % with 1 to 3 gases (labelled off-scale values), then settles from 7 gases on to the FSCK error lines at -5.6 and -9.6 %. Right: the radiative source along the 1 m slab with its temperature peak near x = 0.4 m, exact line by line in blue, FSCK with 32 g points in green and SLW with 10 grey gases in dark red, the three nearly on top of each other, from +15 kW/m³ in the cold layers to -132 kW/m³ in the hot core" width="1650" height="517">

**What it is.** RA4 groundwork: the spectral line-based WSGG model (SLW;
Denison & Webb 1993) built on our own line-by-line spectra, with its tables
and its convergence, before the model goes into the flow.

* **The ALBDF.** The absorption-line blackbody distribution function
  F(C; φ, T_b) is the fraction of the blackbody energy at T_b in the
  spectral intervals where the absorption cross section
  C_η = κ_η/N of the gas is below C (N the molar density of the absorbing
  species, x·p/(R T)). It is the k-distribution of gallery 385 written in
  cross sections instead of absorption coefficients, so it comes from the
  same sorted spectrum. `[lbl.albdf]` writes F(C) of every state at chosen
  blackbody temperatures into `albdf.csv`: the SLW tables, our own,
  from our spectra.
* **SLW in the slab.** Supplemental cross sections are spaced evenly in
  the logarithm between `cross_sections[0]` and `[1]`; each grey gas
  covers the spectrum between two of them, with weight
  F(C̃_j) − F(C̃_{j−1}) and its cross section at the geometric mean, and a
  transparent gas takes the rest below the smallest one. In the
  rank-correlated form (Solovjov et al. 2017) this is the FSCK quadrature
  of gallery 385 with cells fixed by the cross sections instead of
  Gauss–Legendre nodes in g, so the non-isothermal slab is solved by the
  same stretching factors and the same exact slab solver. The difference
  from the line-by-line slab is the error of the model alone.
* **Convergence.** `convergence = [...]` solves the slab once per number
  of grey gases and writes the wall fluxes against the exact slab into
  `slw_convergence.csv`.

**The case** (`lbl_synthetic_slw.toml`): the slab of gallery 383 and 385
(1 m, 20 layers, peak 1782 K, black walls at 300 K, open synthetic gas,
not the spectrum of water or carbon dioxide), reference state the hottest
layer, 4 s on 4 threads including the sweep of 12 SLW solutions.

| solution | net flux into the wall at x = 0 | at x = L |
|---|---|---|
| exact line by line | 11 529 W/m² | 10 698 W/m² |
| FSCK, 32 g points | 10 888 W/m² (−5.6 %) | 9 674 W/m² (−9.6 %) |
| SLW, 10 grey gases | 10 970 W/m² (−4.8 %) | 9 730 W/m² (−9.1 %) |
| SLW, 60 grey gases | 10 889 W/m² (−5.6 %) | 9 674 W/m² (−9.6 %) |

With 1 to 3 grey gases over six decades of cross section the cells are
too wide and the answer swings by tens of per cent. From 7 gases on, SLW
sits within 1 % of FSCK, and with 60 gases it matches FSCK to 0.01 %. In
a non-isothermal slab both share the same correlation error, which the
multi-scale FSCK and the SLW reference approach of RA4 address. In an
isothermal slab there is no such error, and SLW converges to line by line
(checks below).

**Checks** (`crates/foehncraft-radiation/tests/lbl.rs` and the unit tests
of `lbl::kdist`):

| check | result | exact |
|---|---|---|
| ALBDF of a two-level spectrum (two cross sections, half the Planck weight each) | steps of 0 → 0.5 → 1 at the two cross sections, to 1 % (grid Planck weight) and 10⁻¹² | the two-level F(C) |
| SLW quadrature | weights sum to 1 to 10⁻¹², g nodes increasing, one node per cell | |
| SLW, homogeneous isothermal slab of 0.05, 0.5, 5 m | within 5 % with 10, 1 % with 20, 0.25 % with 40 grey gases | exact line-by-line slab |
| SLW, non-isothermal slab of 5 layers, 20 grey gases | wall fluxes within 1 % of FSCK with 32 g points | the FSCK slab (same correlation) |

```
cargo build --release -p foehncraft-cli
target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_slw.json
pip install matplotlib numpy
python3 -m tools.plot.lbl_reference slw output/lbl_synthetic_slw docs/figures/gallery/lbl_slw.png
```

<a id="kdist-tables"></a>
## 387. FSCK and SLW look-up tables from the line-by-line spectra

<img src="../figures/gallery/lbl_tables.png" alt="Left: the FSCK look-up table, the logarithm of the absorption coefficient k from -4 to 3 (1/m) over the gas temperature from 300 to 2000 K and the Planck-weighted cumulative g₀ from 0 to 1, at mole fractions 0.12 H2O and 0.075 CO2 and the reference temperature 1782 K; horizontal colour bands from blue at small g through cyan and green to red near g = 1, nearly independent of temperature. Middle: the stretching factors a(T, T₀, g) of the reference spectrum from 0 to 4 over the same axes for 32 g points, cyan near 1 for most of the map, dark blue below 1 for cold gas at small and middle g, yellow to red above 2 for cold gas at the smallest and middle g. Right: the radiative source along the 1 m slab with its temperature peak of 1782 K near x = 0.4 m (grey, right axis), exact line by line in blue, FSCK from the layers' own spectra as cyan dots and from the table as a cyan line, SLW with 20 grey gases from the layers' own spectra as dark red squares and from the table as a dark red dashed line; all lie nearly on top of each other from +15 kW/m³ in the cold layers to -132 kW/m³ in the hot core, wall flux errors -5.6 and -5.7 % for FSCK, -5.3 and -5.5 % for SLW" width="1650" height="517">

**What it is.** RA4, part 1: the FSCK and SLW models as tables a flow
solver can read. Galleries 385 and 386 solve the slab with the
k-distribution of each layer's own spectrum. A flow solver cannot compute
a spectrum per cell, so it looks the k-distribution up in a table built
once from the line-by-line spectra, and interpolates between the states
of the table.

* **The table.** `[[lbl.table]]` builds the k-distribution
  k(T₀, φ; g₀ⱼ) of every state of a grid of gas temperatures and mole
  fractions of each absorbing species. It is Planck-weighted at the
  reference temperature T₀, on the g nodes of the model: the two-panel
  Gauss–Legendre nodes of FSCK, or the cells between log-spaced cross
  sections of the rank-correlated SLW model. With it go the stretching
  factors a(T, T₀, g₀ⱼ) of the reference spectrum and the band fraction
  f(T), the part of σT⁴ inside the spectral grid. Everything is written as
  one JSON file of the format `foehncraft-kdist-table-1`: our own tables,
  from our own spectra.
* **The look-up.** For a cell of temperature T and mole fractions x, the
  table gives the absorption coefficient κⱼ of each g node and the
  emission share wⱼ·a(T, T₀, g₀ⱼ)·f(T) of σT⁴. A black wall emits the same
  shares at its own temperature, and the rest, 1 − f, goes to a
  transparent gas. The interpolation is linear in the mole fractions,
  because k grows nearly in proportion to x. It is log-linear in the
  temperature between positive values, and linear in a and f. A state
  outside the table is clamped to its edge and counted.
* **The check.** The slab of gallery 385 is solved with the look-ups of
  each table, next to the direct FSCK and SLW of the layers' own spectra.
  The difference is the error of the table alone.

**The case** (`lbl_synthetic_tables.toml`): the slab of gallery 383 to 386
(1 m, 20 layers, peak 1782 K, black walls at 300 K, open synthetic gas,
not the spectrum of water or carbon dioxide). Two tables are built on 11
temperatures from 300 to 2000 K and 5 × 5 mole fractions of H2O
(0.04 to 0.20) and CO2 (0.025 to 0.125), 275 states each. Their
reference state is the hottest layer. The run takes 29 s on 4 threads,
including the 550 spectra of the tables. The tables are 150 kB (FSCK,
32 g points) and 120 kB (SLW, 20 grey gases plus the transparent gas).

| solution | net flux into the wall at x = 0 | at x = L |
|---|---|---|
| exact line by line | 11 529 W/m² | 10 698 W/m² |
| FSCK, 32 g points, own spectra | 10 888 W/m² (−5.6 %) | 9 674 W/m² (−9.6 %) |
| FSCK, table | 10 869 W/m² (−5.7 %) | 9 661 W/m² (−9.7 %) |
| SLW, 20 grey gases, own spectra | 10 914 W/m² (−5.3 %) | 9 694 W/m² (−9.4 %) |
| SLW, table | 10 897 W/m² (−5.5 %) | 9 680 W/m² (−9.5 %) |

The tables add 0.14 to 0.18 % to the error of the models, and no look-up
is clamped. Most of the error against line by line is still the
correlation error of both models in this strongly non-isothermal slab. The
table removes none of it and adds little.

**Checks** (`crates/foehncraft-radiation/tests/lbl.rs` and the unit tests
of `kdist_table`):

| check | result | reference |
|---|---|---|
| table written to JSON and read back; look-ups on a state, linear in x, log-linear in T, clamped above the table; shares w·a·f | the same table; each look-up to 10⁻¹², one clamped look-up counted | the interpolation formulas |
| broken tables (a missing k, weights not summing to 1, temperatures not increasing, a NaN stretching factor, broken JSON, a wrong field type) | an error each, no panic | |
| 5-layer slab, layers on table states, FSCK 16 points and SLW 20 gases | walls and sources equal to the direct slab to 10⁻⁹ | the direct FSCK and SLW slab |
| temperatures between the table temperatures | within 1 % | the direct slab |
| mole fractions between the table values, and both | within 2 % | the direct slab |

```
cargo build --release -p foehncraft-cli
target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_tables.json
pip install matplotlib numpy
python3 -m tools.plot.lbl_reference tables output/lbl_synthetic_tables docs/figures/gallery/lbl_tables.png
```

---

<a id="kdist-flow"></a>
## 387a. A flue-gas duct whose gas radiates by FSCK and SLW look-up tables

<img src="../figures/gallery/flue_gas_duct_kdist_temperature.png" alt="Three side views of a plane duct 2 m long and 240 mm high between steel walls 20 mm thick, the height stretched two times, coloured by temperature from 400 K (blue) to 1500 K (red). Top: the gas radiates by the FSCK look-up table; the hot core cools from 1500 K at the inlet to dark red about 1260 K at the outlet, and thin layers of 700 to 1000 K lie along both walls. Middle: a grey gas of the table's Planck mean; the core cools faster, to orange about 1120 K at the outlet. Bottom: no radiation; the core stays at 1500 K and only the layers along the walls cool. The steel stays near 400 to 450 K in all three, hotter only within the first 0.2 m" width="800" height="649">

<img src="../figures/gallery/flue_gas_duct_kdist_profiles.png" alt="Left: the heat flux through the lower steel wall into the cooling along the duct on a logarithmic axis. FSCK (red line) and SLW (purple dashes) lie on top of each other from 130 kW/m² at the inlet down to 8 kW/m² at 1.3 m and up to 25 kW/m² at the outlet; both walls take 85.8 and 85.9 kW/m. The grey gas of the Planck mean (orange dots) lies up to 20 % above in the middle, 92.2 kW/m. Without radiation (blue dash-dots) the flux falls from 15 to 2 kW/m², 13.4 kW/m. Right: the gas temperature on the centre plane. FSCK and SLW fall almost straight from 1500 to 1259 and 1253 K, the grey gas bends down to 1122 K, without radiation the centre stays at 1496 K" width="800" height="307">

**What it is.** RA4, part 2: the FSCK and SLW tables of gallery 387 in the
coupled radiation of a conjugate case. `[radiation.gas] model = "fsck"` or
`"slw"` with `table = "<file>.json"` reads a table written by
`radiation.lbl` (`[[lbl.table]]`). Every radiation call is the grey-gas
sum of the RA2 engine with one grey gas per g point of the table:

* **The gas.** Each cell looks up the absorption coefficient κⱼ of every g
  point at its own temperature and the mole fractions of `x_h2o` and
  `x_co2`, and emits the share wⱼ·a(T, T₀, g₀ⱼ)·f(T) of σT⁴ in gas j (the
  weight, the stretching factor of the reference spectrum, the band
  fraction). The energy equation takes the emission 4σT⁴ Σ κⱼ·shareⱼ and
  its linearisation from the same sum.
* **The walls.** A grey wall emits the same shares of εσT⁴ at its own
  temperature; the part outside the band of the table (1 − Σ shares) goes
  to a transparent window gas, so the wall emits εσT⁴ in all.
* **The record.** `result.json` `radiation.spectral` names the model, the
  table file and the provenance of its spectra, the number of grey gases,
  and the look-ups clamped to the table so far: a temperature or mole
  fraction outside the axes is held at the edge and counted.

**The case** (`cht_flue_gas_duct_fsck.toml`): a made-up, generic duct of
2 m between steel walls of 20 mm (ε 0.8, k 30 W/(m K)), cooled to 400 K
outside, 80 × 24 cells in 2D. Flue gas of 10 % H₂O and 6 % CO₂ enters at
1500 K and 1 m/s (laminar, Re about 1200 on the height); the inlet looks
into a plenum at 1500 K, the outlet into one at 1000 K (`surroundings`).
**The gas is the open synthetic gas** of the line-by-line cases, not the
spectrum of water and carbon dioxide, so the numbers say nothing about a
real flue gas; real tables wait for HITEMP lists, which stay out of the
repository. The tables (`lbl_flue_gas_tables.toml`, 8.5 s) are FSCK with
16 g points and SLW with 10 grey gases, over 300 to 1700 K and 3 × 3 mole
fractions around the gas, the reference state the inlet gas at 1500 K; 23
and 18 kB of JSON next to the case.

| gas | radiation into the walls | net emission of the gas | heat through both walls | gas at the outlet, mean / centre | radiation calls, time |
|---|---|---|---|---|---|
| FSCK table, 16 g points | 72.2 kW/m | 12.5 kW/m | 85.8 kW/m | 1127 / 1259 K | 10, 2.5 of 10.8 s |
| SLW table, 10 grey gases | 72.4 kW/m | 12.8 kW/m | 85.9 kW/m | 1124 / 1253 K | 10, 2.2 of 10.3 s |
| grey, κ = 0.151 1/m (Planck mean of the table at 1500 K) | 80.0 kW/m | 21.5 kW/m | 92.2 kW/m | 1018 / 1122 K | 10, 2.0 of 8.1 s |
| no radiation | | | 13.4 kW/m | 1308 / 1496 K | 0.7 s |

All runs converge (533, 531, 619 and 73 iterations; 717, 717, 619 and 73 before the controller change of gallery 387f), the radiation ledger
closes, and no look-up is clamped. FSCK and SLW agree within 0.2 % on the
heat into the walls and within 6 K on the gas. The grey gas of the Planck
mean emits 70 % more: the strong lines are optically thick within a few
centimetres and reabsorb most of their own emission, which a grey gas of
the mean cannot do. Radiation carries 84 % of the heat into the walls,
most of it from the hot inlet plenum; the rise of the flux at both ends is
the walls seeing the black plenums.

**Checks** (`crates/foehncraft-flow/tests`):

| check | result | reference |
|---|---|---|
| FSCK (2 g points) and SLW (3 gases) tables of one grey gas, κ = 10 1/m at every state, in the conjugate slab of the grey checks | heat flux within 1 % of the grey gas, ledger closed, the record with model, gases, file and no clamped look-ups | the grey coupled slab |
| a table with an `absorption_coefficient` of the material, of the other model, at another pressure, a missing file | refused (RAD001), also by `foehn flow --check` | |
| broken tables (negative pressure, g outside 0 to 1, an infinite weight, temperatures out of order, a negative k, a wrong format, an unknown species, a band fraction of 7, deep nesting, the corpus mutations) | an error each, no panic | broken-input corpus (D202) |

```
cargo build --release -p foehncraft-cli
target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_flue_gas_tables.json   # remakes the two tables
C=examples/cases/flow/cht_flue_gas_duct_fsck.toml
target/release/foehn flow $C --out output/duct_fsck
target/release/foehn flow $C --out output/duct_slw --set radiation.gas.model=slw --set radiation.gas.table=flue_gas_slw.json
target/release/foehn flow $C --out output/duct_grey --set radiation.gas.model=grey --set materials.flue-gas.absorption_coefficient=0.1506
# without radiation: a copy of the case without its [radiation] and [radiation.gas] tables, run to output/duct_norad
pip install matplotlib numpy h5py
python3 -m tools.plot.flue_gas_duct_kdist output/duct_fsck output/duct_slw output/duct_grey output/duct_norad docs/figures/gallery
```

---

<a id="kdist-hitemp"></a>
## 387f. The flue-gas duct with real spectra: FSCK and SLW tables built from HITEMP

<img src="../figures/gallery/flue_gas_duct_hitemp_temperature.png" alt="Three side views of the plane duct of gallery 387a, 2 m long and 240 mm high between steel walls 20 mm thick, the height stretched two times, coloured by temperature from 400 K (blue) to 1500 K (red). Top: the gas radiates by the FSCK table built from HITEMP; the hot core cools from 1500 K at the inlet through dark red and orange to yellow-green about 940 K at the outlet, with green and cyan layers of 700 to 900 K along both walls. Middle: WSGG of Bordbar 2014; nearly the same picture, the core a little cooler, about 910 K at the outlet. Bottom: a grey gas of the table's Planck mean; the core turns yellow already at 0.75 m and green about 820 K at the outlet. The steel stays near 400 to 450 K in all three" width="800" height="649">

<img src="../figures/gallery/flue_gas_duct_hitemp_profiles.png" alt="Left: the heat flux through the lower steel wall into the cooling along the duct on a logarithmic axis. FSCK from HITEMP (red line), SLW from HITEMP (purple dashes) and WSGG (green line) lie on top of each other from 130 kW/m² at the inlet down to 9 kW/m² at 1.5 m and up to 25 kW/m² at the outlet; both walls take 100.3, 100.7 and 102.3 kW/m. The grey gas (orange dots) starts higher and dips lower, 105.5 kW/m. The synthetic gas of gallery 387a (thin grey line) lies below, 85.8 kW/m; without radiation (blue dash-dots) 13.4 kW/m. Right: the gas temperature on the centre plane. FSCK and SLW fall from 1500 to 945 and 940 K on one line, WSGG to 907 K, the grey gas bends down to 819 K, the synthetic gas only to 1259 K, and without radiation the centre stays at 1496 K" width="800" height="320">

**What it is.** The duct of gallery 387a again, now with the spectrum of
real water vapour and carbon dioxide. The FSCK and SLW tables
(`hitemp_fsck.json`, `hitemp_slw.json`, next to the case) were built by
`radiation.lbl` from the HITEMP line lists on the maintainer's machine:
water vapour of HITEMP 2010 (Rothman et al. 2010) and carbon dioxide of
HITEMP 2024 (Hargreaves et al. 2025), cut by `tools/data/extract_hitemp.py`
to 225–6025 cm⁻¹ and to lines above 10⁻²⁵ cm/molecule at some temperature
up to 2000 K: 6.6 million H₂O and 55.7 million CO₂ lines. The spectra
were computed with Voigt lines on a grid of 0.02 cm⁻¹ from 250 to
6000 cm⁻¹ (287 501 points), for 72 states (300 to 1700 K in steps of
200 K, 3 × 3 mole fractions around the gas), in 61 minutes. The line
lists stay out of the repository; the two tables are our own numbers
derived from them (26 and 17 kB). The flue gas of 10 % H₂O and 6 % CO₂ at
1500 K has a Planck-mean absorption coefficient of 0.825 1/m, and the
table's band holds 84 % of the blackbody emission at 1500 K (the
synthetic gas: 65 %).

**Result.** WSGG of Bordbar et al. (2014), a correlation fitted to
line-by-line results of HITEMP 2010 that knows nothing of our tables,
lands within 2 % of the HITEMP tables on the heat into the walls and
within 38 K on the gas at the outlet: two independent routes from the same
kind of data agree.

| gas | radiation into the walls | net emission of the gas | heat through both walls | gas at the outlet, mean / centre | iterations, radiation calls, time |
|---|---|---|---|---|---|
| FSCK table from HITEMP, 16 g points | 85.7 kW/m | 29.1 kW/m | 100.3 kW/m | 875 / 945 K | 198, 20, 12.8 s |
| SLW table from HITEMP, 10 grey gases | 86.0 kW/m | 29.3 kW/m | 100.7 kW/m | 872 / 940 K | 383, 19, 9.4 s |
| WSGG, Bordbar et al. 2014, 4 grey gases | 88.6 kW/m | 32.0 kW/m | 102.3 kW/m | 846 / 907 K | 158, 12, 4.6 s |
| grey, κ = 0.825 1/m (Planck mean of the table at 1500 K) | 93.9 kW/m | 39.3 kW/m | 105.5 kW/m | 774 / 819 K | 526, 10, 3.2 s |
| FSCK table of the synthetic gas (387a) | 72.2 kW/m | 12.5 kW/m | 85.8 kW/m | 1127 / 1259 K | 533, 10, 7.4 s |
| no radiation | | | 13.4 kW/m | 1308 / 1496 K | 73 |

All runs converge, the radiation ledger closes, and no look-up is
clamped. FSCK and SLW agree within 0.4 % on the heat and within 5 K on
the gas. The real gas emits 2.3 times what the synthetic one did, and the
heat into the walls rises by 17 %, so the outlet gas is 252 K cooler. The
grey gas of the Planck mean still emits a third more than the spectral
models: the band centres of H₂O and CO₂ are optically thick over the
duct height and absorb most of what they emit.

**The radiation calls in a thick gas.** With the real tables the first
runs did not stop: the controller of RA1 made a call at every
`interval` (600 calls in 3000 iterations), and the running mean started
again at every call. In the thick g points every cell absorbs nearly what
it emits, so the noise of one call moves each cell's temperature, and so
its emission, at random. The controller summed |E(T) − E(T*)| cell by
cell and read that noise as a moving field. It now sums the change with
its sign within blocks of about √n neighbouring cells (faces of a wall
group) and adds the blocks: the noise cancels within a block, a front that
moves over more than a block counts in full. Two more changes came out of
the check of the honeycomb charge of gallery 384 against its dense fixed
schedule: the running mean starts again when the emission has drifted by
more than the noise of one call since the first call of the mean (not
only since the last call), and by default a call comes when the emission
has moved by a third of the mean error (it was the full mean error),
since between calls the absorbed power stays frozen and its lag adds up
in a transient. The synthetic duct now stops after 533 instead of 717
iterations with the same 10 calls and results; the WSGG channel of
gallery 384a runs as before; the honeycomb charge takes 248 calls (was
268) and stays within 1.3 K of the dense schedule in the outlet air and
2.2 K in the ceramic. `result.json` `radiation` now also records
`in_mean` (the calls in the running mean), `change`, `imbalance` and
`settled`, the numbers of the steady stop.

```
cargo build --release -p foehncraft-cli
C=examples/cases/flow/cht_flue_gas_duct_fsck.toml
target/release/foehn flow $C --out output/hitemp_fsck --set radiation.gas.table=hitemp_fsck.json
target/release/foehn flow $C --out output/hitemp_slw --set radiation.gas.model=slw --set radiation.gas.table=hitemp_slw.json
target/release/foehn flow $C --out output/hitemp_wsgg --set radiation.gas.model=wsgg
target/release/foehn flow $C --out output/hitemp_grey --set radiation.gas.model=grey --set materials.flue-gas.absorption_coefficient=0.8247
target/release/foehn flow $C --out output/duct_fsck
# without radiation: a copy of the case without its [radiation] and [radiation.gas] tables, run to output/duct_norad
pip install matplotlib numpy h5py
python3 -m tools.plot.flue_gas_duct_hitemp output/hitemp_fsck output/hitemp_slw output/hitemp_wsgg output/hitemp_grey output/duct_fsck output/duct_norad docs/figures/gallery
```

To remake the tables (HITEMP needs a free HITRAN account; recipe 387f):

```
# the line lists and q1.txt, q7.txt in a folder hitemp next to the repository
python3 tools/data/extract_hitemp.py ../hitemp/h2o_cut.par ../hitemp/01_*_HITEMP2010.zip --nu 225 6025 --smin 1e-25 --tmax 2000
python3 tools/data/extract_hitemp.py ../hitemp/co2_cut.par ../hitemp/02_HITEMP2024.par.bz2 --nu 225 6025 --smin 1e-25 --tmax 2000
target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_hitemp_tables.json   # about one hour
```

[↑ back to top](#thermal-radiation)

---

<a id="kdist-multigroup"></a>
## 393c. Multi-group FSCK: a hot core radiating through cold layers, within 1 to 2 % of line by line

<img src="../figures/gallery/lbl_multigroup.png" alt="Top: a coloured strip of the gas temperature across the 1 m slab, dark blue near 300 K walls on both sides, through cyan, green and yellow to a dark red core of 1782 K between 0.3 and 0.45 m, and long cold layers of 400 to 480 K from 0.7 m to the right wall. Left: the radiative source of the 20 layers, absorbed minus emitted; the core emits down to -130 kW/m³, the cold layers absorb up to 12 kW/m³. The exact line-by-line solution (black), FSCK with one k-distribution of 32 g points (orange dashes) and FSCK with 4 spectral groups of 8 g points (red) lie close together; the orange dashes sit visibly above black in the cold layers. Right: the error of the source in per cent of its largest exact value; one k-distribution is 1.4 to 1.9 % too high in all cold layers and loses 5.6 and 9.6 % of the wall fluxes, the 4 groups stay below 0.65 % and lose 1.2 and 1.2 %" width="800" height="399">

**What it is.** The 20-layer slab of gallery 386 (1 m, a core of 1782 K
between cold layers, black walls at 300 K) solved exactly line by line and
with FSCK in two ways: one k-distribution over the whole spectrum
(32 g points), and the spectrum split into 4 spectral groups with an FSCK
solution of 8 g points in each. Both need 32 grey solutions.

**Why one k-distribution is not enough.** FSCK assumes that the order of
the spectral points by absorption is the same in every layer ("correlated").
A hot gas has lines that a cold gas hardly has ("hot lines"): at 1782 K
they are strong, at 400 K weak. One k-distribution puts them next to the
cold gas's strong lines, so the cold layers seem to absorb what in truth
passes through them to the walls. The wall flux comes out low, more on the
side with the long cold layers. This is a property of the method, not of
the reference state or the scheme: the three schemes compared by Wang et
al. (2021), `correlation = "reference"` (their FSCK-1), `"local"` (FSCK-2,
Cai & Modest 2014, which keeps the emission of every layer) and `"rank"`
(FSCK-3, Solovjov et al. 2017), and lower reference temperatures all stay
5 to 15 % low on this slab.

**The groups.** Following Zhang & Modest (2003), every grid point goes into
one spectral group by how its absorption coefficient changes from a cold
to a hot state: we sort the points by ln κ(hot)/κ(cold), here of the
hottest and the coldest layer, and cut them into groups of equal blackbody
emission. Inside a group the hot lines are among themselves, so the
correlation holds much better; the groups do not overlap, so their
solutions add.

**Result.** Wall-flux errors against the exact line-by-line slab:

| model | grey solutions | synthetic gas, walls 1 / 2 | real H₂O/CO₂ from HITEMP, walls 1 / 2 |
|---|---|---|---|
| FSCK, one k-distribution, 32 g points | 32 | −5.6 / −9.6 % | −5.8 / −10.7 % |
| FSCK `local` (Cai & Modest 2014), 32 g points | 32 | −8.2 / −14.7 % | |
| FSCK `rank` (Solovjov et al. 2017), 32 g points | 32 | −5.3 / −9.4 % | −7.3 / −11.9 % |
| SLW, 10 grey gases | 11 | −4.8 / −9.1 % | −6.4 / −11.0 % |
| our WSGG fit, 4 grey gases | 4 | | −4.8 / −9.0 % |
| **FSCK, 4 groups of 8 g points** | **32** | **−1.2 / −1.2 %** | **−1.0 / −2.0 %** |
| FSCK, 2 groups of 32 g points | 64 | −2.2 / −3.1 % | |
| FSCK, 16 groups of 32 g points | 512 | −0.7 / −0.6 % | |

The HITEMP column was run on the maintainer's machine (H₂O 2010,
CO₂ 2024, the lists of gallery 387f; 25 minutes); the synthetic column
runs in seconds. 4 points per group are too few (−9 %). The largest error
of the layer sources drops from 1.9 % to 0.6 % of the peak.

**In the flow.** `[[lbl.table]] groups = 4` writes a table with the
32 grey gases of all groups in the existing format, so `[radiation.gas]
table` reads it without change. In the HITEMP flue-gas duct of
gallery 387f the multi-group table (`hitemp_fsck_groups.json`, built on
the maintainer's machine) gives 100.1 kW/m into the walls against 100.3
with one group, inside the Monte Carlo noise of about 1 %: the gas there
is only 200 mm thick between thin cold boundary layers, and the heat is
bounded by the enthalpy the gas brings in. The slab, with its 0.55 m of
cold gas in front of a wall, is where the groups matter.

**Limits.** The groups come from two states (the hottest and the coldest
layer, or the table's reference mixture at its lowest and highest
temperature), not from the scaling functions fitted over many
temperatures in Zhang & Modest (2003). SLW has no groups yet.

**Run it:**

```
target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_slw.json
target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_synthetic_multigroup.json
pip install matplotlib numpy
python3 -m tools.plot.lbl_multigroup output/lbl_synthetic_slw output/lbl_synthetic_multigroup docs/figures/gallery/lbl_multigroup.png
```

With HITEMP (the lists of recipe 387f next to the repository):

```
target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_hitemp_slab.json          # about 25 minutes
target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_hitemp_tables_groups.json # about one hour
```

---

<a id="radiation-single-fluid"></a>
## 406r. The flue-gas pass without a solid region: the wall a boundary condition that carries the radiation

<img src="../figures/gallery/radiation_single_fluid_temperature.png" alt="Two side views of the plane flue-gas channel 2 m long and 300 mm wide, the height stretched two times, coloured by temperature from 600 K (blue) to 1500 K (red); flue gas enters at the left at 1500 K. Top, the case without a solid region, its steel walls a convection condition to the water side; bottom, the conjugate case of gallery 384a with the steel as cells. The two fields are alike: the core of the gas cools along the channel and thin layers lie on the walls" width="800" height="534">

<img src="../figures/gallery/radiation_single_fluid_profiles.png" alt="Left: the heat flux into the water side along the channel, the case without solids and the conjugate case. Right: the wall temperature and the gas on the centre plane of both" width="800" height="307">

**The case.** `radiation_flue_gas_channel_walls.toml` is the made-up,
generic flue-gas pass of gallery 384a (x_H₂O = 0.18, x_CO₂ = 0.09, 1 atm,
1500 K and 5 m/s at the inlet, WSGG of Bordbar 2014, laminar with constant
properties) without its solid region: the 12 mm steel wall (k = 40 W/(m K),
ε = 0.8) to the water side at 600 K is the convection condition h = k/t =
3333 W/(m² K), T_amb = 600 K, of the wall boundary, 80 × 50 hexahedra of
gas only.

```toml
[radiation]
regions = ["fluid"]
bundles = 200000
interval = 10
average = 10
emissivity = { ymin = 0.8 }
surroundings = { xmin = 1500.0, xmax = 1100.0 }

[boundary.ymin.energy]
heat_transfer_coefficient = 3333.333333333333   # 12 mm of steel, k = 40 W/(m K)
ambient_temperature = 600.0                     # the water side
```

**The model (BFB-3a, D460).** The radiation runs on the flow's own mesh,
so a furnace needs no artificial solid regions. A wall's net radiative
flux, linearised about its temperature at the last radiation call, joins
the wall's thermal condition: here the surface balance k/d (T_w − T_P) +
h (T_w − T_amb) = q, implicit in T_w. Before this stage only a wall at a
fixed temperature took the radiation out of the domain; any other wall put
it into the gas cell. Now a cooled wall passes it on to the water, a
refractory (adiabatic) wall heats up until it re-radiates what it absorbs.

**Checks.** Exact cases without solids (tests
`crates/foehncraft-flow/tests/radiation_single_fluid.rs`): the grey slab in
radiative equilibrium (κL = 1, Ψ = 0.55341 within 1 %), the
conduction–radiation slab (N = 0.1, total flux within 1 %, radiative flux
at the hot wall within 2 %), a convection wall facing a black wall at
1000 K across a transparent gas (wall temperature from σ(T₁⁴ − T_w⁴) =
h (T_w − T_amb) within 0.5 % of T_w − T_amb), a flux wall that radiates
its flux away (T_w = (T₂⁴ + q₀/σ)^¼). For this pass the check command
compares the heat into the water with the conjugate run of 384a, band 3 %
(the conduction along the steel and its cells differ), and closes the
surface balance of the wall to 10⁻³.

**Result.** Both walls pass 209.7 kW per metre of depth into the water
without solids, against 209.5 kW/m with the steel as cells (+0.1 %); the
wall's surface balance closes to 4 × 10⁻⁷ and the energy balance to
3 × 10⁻¹⁵, in 900 iterations and 90 radiation calls (3 min 13 s on four
cloud cores, the conjugate run 2 min 57 s). The flux profiles along the
wall lie on top of each other, the wall surface sits within a few kelvin
of the steel cell next to the gas.

```
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/radiation_flue_gas_channel_walls.toml --out output/fg_walls
target/release/foehn flow examples/cases/flow/cht_flue_gas_channel_wsgg.toml --out output/fg_wsgg
pip install matplotlib numpy h5py
python3 -m tools.plot.radiation_single_fluid_channel output/fg_walls output/fg_wsgg docs/figures/gallery
```

---

<a id="radiation-local-wsgg"></a>
## 406s. A staged pass: WSGG of the local H₂O and CO₂, flue gas beside air

<img src="../figures/gallery/radiation_local_wsgg_fields.png" alt="Three side views of a plane channel 2 m long and 300 mm wide, the height stretched two times. Top: the mole fraction of H2O plus CO2, about 0.27 in the lower half where flue gas enters and zero in the upper half where air enters, the layer between them widening slowly along the channel. Middle: the temperature with the radiation of the local composition, from 1500 K at the inlet; the flue gas below cools, the air above keeps 1500 K except in the thin layer at the wall. Bottom: the temperature with one mean composition for all cells, cooling both halves alike" width="800" height="729">

<img src="../figures/gallery/radiation_local_wsgg_walls.png" alt="The heat flux into the water side along the lower wall (behind the flue gas) and the upper wall (behind the air), with the local and with the mean composition: with the local composition both walls take less than with the mean, the lower wall least" width="800" height="409">

**The case.** `radiation_staged_channel_local_wsgg.toml` is a made-up,
generic staged pass: flue gas (x_H₂O = 0.18, x_CO₂ = 0.09) in the lower
half and air in the upper half enter side by side at 1500 K and 5 m/s, a
plane channel 2 m long and 0.3 m wide between steel walls (ε 0.8) cooled
to water at 600 K, the walls convection conditions (BFB-3a), laminar with
constant properties, 80 × 100 cells.

```toml
[radiation.gas]
model = "wsgg"
coefficients = "bordbar2014"
composition = "local"
```

**The model (BFB-3c).** Each radiating cell takes κ_j and a_j of the
Bordbar 2014 set from its own molar ratio and partial pressure, computed
from the species fields at every call; the air half is transparent where
no H₂O and CO₂ has mixed into it. The same case with one mean composition
for all cells (x_H₂O 0.09, x_CO₂ 0.045) spreads the emission over both
halves.

**Checks.** Exact: a slab of two layers of different molar ratio between
cold black boundaries, the flux that leaves each side within 1 % of the
exact sum of grey gases of the layered slab; fresh air beside flue gas
transparent (κ = 0, no NaN, the cells counted); a homogeneous gas local
against uniform within the noise, and `composition = "uniform"` the default
bit for bit. The check command also runs the pass of gallery 384a and
compares it bit for bit with the run before BFB-3c.

**Result** (cloud run, 12-10). The pass of 384a with `composition =
"uniform"` is bit for bit the run before BFB-3c (radiation record,
temperature field and 698 iterations). In the staged pass the core of the
air half keeps its inlet temperature to 10⁻⁵ K: air without H₂O and CO₂
neither emits nor absorbs. With the mean composition the same cells
radiate and cool by up to 163 K. The net radiation into the walls is 75.2
kW/m on the flue-gas side and 79.7 kW/m on the air side, against 81.5
kW/m on both with the mean composition (heat into the water 87.7 and 91.2
against 93.8 kW/m). The wall behind the flue gas takes the least: both
walls look at the same flue-gas layer, which radiates and cools to about
1360 K, but the lower wall looks through the cooled flue gas next to it
(700 to 1300 K), which absorbs, while the upper wall looks through
transparent air. Local and mean composition differ by 8 % at the flue-gas
wall: a furnace with staged air needs the local composition.

```
cargo build --release -p foehncraft-cli
C=examples/cases/flow/radiation_staged_channel_local_wsgg.toml
target/release/foehn flow $C --out output/staged_local
target/release/foehn flow $C --out output/staged_uniform --set 'radiation.gas.composition="uniform"' --set radiation.gas.x_h2o=0.09 --set radiation.gas.x_co2=0.045
pip install matplotlib numpy h5py
python3 -m tools.plot.radiation_local_wsgg_channel output/staged_local output/staged_uniform docs/figures/gallery
```

---

<a id="gas-benchmarks"></a>
## 525. Benchmark enclosures: WSGG, FSCK and SLW against published narrow-band results

<img src="../figures/gallery/enclosure_fields.png" alt="Four coloured fields. Top left: the gas temperature of a flame in a box 1 m long and 0.5 m high, 400 K at the left wall, a peak of 1800 K at x = 0.1 m on the middle line, falling to 800 K at the right end. Top right: its radiative source, strongly negative at the peak and slightly positive in the cold gas on the left. Bottom left: the temperature on the mid-plane of the flame in a box 4 m long and 2 m wide. Bottom right: the net flux into the side wall of that box, largest about 1 m from the start of the flame" width="800" height="406">

<img src="../figures/gallery/enclosure_models.png" alt="Top left: the flux into the cold top wall of the flame enclosure along x with six gas models; FSCK, SLW and FSCK with 4 groups pass through the published value at x = 0.24, the WSGG sets lie above it. Top right: the radiative source along the middle line with the two published values. Bottom: bars of the deviation of the wall fluxes from the published values in the five two-dimensional cases; FSCK and SLW stay within 5 percent, the WSGG sets reach from 0 to 55 percent" width="800" height="517">

**The cases.** Two papers give enclosures with prescribed temperature and
H₂O/CO₂ fields at 1 atm between black walls, solved with a statistical
narrow-band model: five rectangles of 1 m × 0.5 m (Goutière, Liu &
Charette 2000) and three boxes of 2 m × 2 m × 4 m (Liu 1999, as given by
Coelho 2002). Two of the rectangles and two of the boxes hold gas at
1000 K, two rectangles a peak of temperature and of one gas in the middle,
and one of each a flame of up to 1800 K in 20 % H₂O and 10 % CO₂.

**The tool.** `radiation.enclosure` takes the fields as numbers or
expressions and solves every gas model of the case side by side: a grey
gas, the published WSGG sets, and the FSCK and SLW look-up tables of
`radiation.lbl`. It solves twice. The Monte Carlo solution is the one the
flow uses, one call per grey gas. Between black walls each probe and line
is also integrated along rays through the cells with a fixed set of
directions, without noise. The two share nothing but the grey gases, so
each checks the other; they agree within the standard errors. The
comparisons below use the rays.

**The tables.** The flame uses the HITEMP tables of galleries 387f and
393c. They end at 15 % H₂O, 9 % CO₂ and 1700 K, so the richer gas is
looked up diluted at the same ratio (`dilute = true`), and a few cells at
the peak are held at 1700 K. The gases at 1000 K use four small new tables
from the open HITRAN2020 lines (`lbl_hitran_1000k_tables.toml`). HITRAN
misses weak hot lines: against our HITEMP table the emission is 7 to 9 %
low near 1000 K but 19 % low at 1500 K, so the two single-gas cases with a
hot peak are shown with WSGG only.

**Result, two dimensions.** Deviation from the published narrow-band
values of Goutière et al. (2000): flux at the middle of the top wall,
flux at the middle of the end wall, radiative source in the middle.

| Case | published | Bordbar 2014 | Ehlmé 2025 | FSCK | SLW |
|---|---|---|---|---|---|
| 1. 10 % CO₂, 1000 K | 5537, 5479 W/m², −12.59 kW/m³ | +9.0, +10.3, +0.8 % | +0.1, −0.4, −2.6 % | −4.1, −4.0, −7.7 % | −3.8, −3.8, −7.3 % |
| 2. CO₂ peak | 11 581, 9230 W/m², −187 kW/m³ | +16.4, +10.4, +14.6 % | +16.1, +3.5, +36.4 % | | |
| 3. 20 % H₂O, 1000 K | 10 640, 10 495 W/m², −40.0 kW/m³ | +42.5, +42.6, +28.6 % | +14.7, +13.1, +28.2 % | −2.0, −1.9, −2.4 % | −1.6, −1.4, −2.3 % |
| 4. H₂O peak | 17 270, 13 205 W/m², −304 kW/m³ | +51.8, +55.3, +30.0 % | +17.1, +16.3, +16.1 % | | |

| 5. Flame | published | Bordbar 2014 | Bordbar 2021 | Ehlmé 2025 | FSCK | SLW | FSCK, 4 groups |
|---|---|---|---|---|---|---|---|
| top wall, maximum | 21 630 W/m² | +12.0 % | +14.8 % | +23.3 % | −0.5 % | +0.2 % | +0.5 % |
| end wall, middle | 12 668 W/m² | +12.0 % | +14.2 % | +12.8 % | +3.7 % | +4.1 % | +0.5 % |
| source, peak | −796 kW/m³ | −3.0 % | 0.0 % | +10.1 % | +16.7 % | +17.9 % | +17.2 % |
| source, middle | −226 kW/m³ | +9.8 % | +13.3 % | +22.9 % | +0.7 % | +1.5 % | +2.1 % |

**Result, three dimensions.** Mean deviation from the narrow-band curves
in the figures of Coelho (2002), which we read off for this comparison and
do not reproduce here. For scale, the best band model of that paper (a
correlated-k model) is within 1 to 5 % of the same curves and its WSGG 6 to
12 % off on the side wall and 22 to 30 % along the centre line.

| Case | line | Bordbar 2014 | Ehlmé 2025 | FSCK | SLW | FSCK, 4 groups |
|---|---|---|---|---|---|---|
| steam alone, 1000 K | side wall flux | 8.9 % | 4.2 % | 1.3 % | 1.3 % | |
| | source on the centre line | 3.5 % | 5.1 % | 4.6 % | 4.6 % | |
| H₂O in N₂, x = z (1 − z/4), 1000 K | side wall flux | 21 % | 4.4 % | 4.5 % | 4.6 % | |
| | source on the centre line | 11 % | 5.8 % | 3.1 % | 3.1 % | |
| flame | side wall flux | 12 % | 6.8 % | 5.0 % | 5.3 % | **2.5 %** |
| | source on the centre line behind the peak | 11 % | 12 % | 3.7 % | 3.7 % | 3.9 % |

**What it says.**

- FSCK and SLW give the wall flux of all cases within about 5 % (in three
  dimensions the mean along the line), and the
  spectral groups halve what is left in the long flame, where hot gas
  radiates through cold gas.
- The source at the flame peak is 17 to 18 % above the published value with FSCK and SLW.
  The peak is one cell wide and hotter than the table; at 1800 K HITEMP
  also holds more hot lines than the band data of 2000. We cannot tell the
  two apart here.
- WSGG is made for mixtures. In the flames it is 7 to 23 % high on the
  walls. For water vapour alone the Bordbar 2014 set is far outside its
  molar ratios (held at 4) and 40 to 55 % too high: use `ehlme2025_h2o`
  there, which is 13 to 17 % high.

**Against our own line-by-line solution.** The narrow-band values are a
model's results, not exact ones. Our spectral Monte Carlo (`[lbl.box]`)
with the HITRAN lines gives −2.4, −2.1 and −0.4 % for case 3 and −4.8, −5.5
and −1.4 % for case 1, so the published values are good to a few per
cent, and a deviation below that says nothing about a model.

**Two positions in the paper.** Table 6 of Goutière et al. prints the flame
values at (0.5, 1) on the top wall and at (0.24, 0.25) for the source. Its
own figure 8 shows that they are the maximum of the wall flux at x = 0.24
and the peak of the source at x = 0.107. We compare there.

**The diluted look-up.** 20 % H₂O looked up as 15 % loses the broadening
of the lines by the water itself: the wall flux of case 3 drops by 3 %
against the full table. The FSCK and SLW fluxes of the flames would be
higher by about that much with a table that covers the gas.

**Limits.** The oxy case and the slabs of Bordbar et al. (2014) are not
compared: their results are printed as pictures only, and FSCK and SLW
need HITEMP tables up to 85 % CO₂, which need the line lists on the user's
machine. The papers stay out of the repository; the numbers above are
single published values with their source.

```
cargo build --release -p foehncraft-cli
for c in 2d_co2_uniform 2d_co2_peak 2d_h2o_uniform 2d_h2o_peak 2d_flame 3d_h2o_uniform 3d_h2o_layered 3d_flame; do
  target/release/foehn call radiation.enclosure --input examples/cases/tools/enclosure_$c.json
done
pip install matplotlib numpy
python3 -m tools.plot.enclosures output docs/figures/gallery
```
