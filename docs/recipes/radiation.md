# Thermal radiation

Part of the [Recipes](../recipes.md): thermal radiation by Monte Carlo energy bundles (step 29, L15). In R1a the radiation is called from Rust on a prescribed temperature field; with R1b (recipe 380) `[radiation]` couples it to the energy equation of a conjugate case, and since BFB-3a (recipe 406r) of a case without solid regions. Recipe 383 computes line-by-line spectral references with the tool `radiation.lbl` (RA3); recipe 385 makes k-distribution tables, checks FSCK in a slab and fits our own WSGG coefficients from them; recipe 386 makes the SLW tables and checks SLW in a slab; recipe 387 makes FSCK and SLW look-up tables over temperatures and mole fractions.

| # | Recipe |
|---|---|
| 259 | [Compute the radiation of a prescribed temperature field, and check it](#radiation-call) |
| 281 | [Follow chosen bundles of a radiation call](#radiation-paths) |
| 380 | [Couple radiation across gas gaps to a conjugate case (concentric pipes, enclosures, transparent or participating gas)](#radiation-gaps) |
| 384 | [Keep the cost of coupled radiation down: bundles from a target error, calls when the temperatures move](#radiation-cost) |
| 384a | [Let a gas of H₂O and CO₂ radiate by the weighted sum of grey gases](#radiation-wsgg) |
| 383 | [Compute a line-by-line reference: gas spectra, an exact slab, spectral Monte Carlo in a box](#line-by-line) |
| 385 | [Make k-distribution tables, check FSCK in a slab and fit WSGG coefficients from line-by-line spectra](#fsck-wsgg) |
| 386 | [Make SLW tables (ALBDF) and check the SLW model in a slab from line-by-line spectra](#slw-albdf) |
| 387 | [Make FSCK and SLW look-up tables from line-by-line spectra](#kdist-tables) |
| 387a | [Let a gas radiate by an FSCK or SLW look-up table in a conjugate case](#kdist-flow) |
| 387f | [Build FSCK and SLW tables of real flue gas from HITEMP and use them in a flow](#kdist-hitemp) |
| 393c | [Use spectral groups when a hot gas radiates through cold gas (multi-group FSCK)](#kdist-multigroup) |
| 406r | [Let the gas of a case without solid regions radiate: walls with their emissivity and thermal condition](#radiation-single-fluid) |
| 406s | [Let WSGG follow the local H₂O and CO₂ of every cell](#radiation-local-wsgg) |
| 406t | [Let a reacting furnace radiate to its walls](#furnace-radiation) |
| 525 | [Compare the gas models on an enclosure with prescribed temperature and H₂O/CO₂](#gas-benchmarks) |

---

<a id="radiation-call"></a>
## 259. Compute the radiation of a prescribed temperature field, and check it

One call of `foehncraft_radiation` takes a mesh, the temperature (K) and
the absorption coefficient (1/m) per cell, and one wall condition per
boundary of the mesh. The conditions are `Wall::black(T)`,
`Wall::grey(ε, T)`, `Wall::mirror()` for a symmetry plane and
`Wall::open()` for an opening. The call returns the net source per cell
(W/m³) with its statistical error, the incident and net flux per wall face
(W/m²), and the energy account:

```rust
use foehncraft_radiation::{Domain, Settings, Wall};

let walls: Vec<Wall> = mesh.boundaries.iter().map(|b| match b.name.as_str() {
    "outlet" => Wall::open(),
    "tubes" => Wall::grey(0.85, 620.0),
    _ => Wall::grey(0.75, 1150.0),
}).collect();
let s = Settings { bundles: 4_000_000, ..Settings::default() };
let sol = Domain::whole(&mesh, &geo).solve(&temperature, &kappa, &walls, &s)?;
assert!(sol.ledger.closes());
foehncraft_radiation::output::write_vtkhdf("radiation.vtkhdf", &mesh, &sol, &[])?;
```

- **Noise.** The error falls with the number of bundles, faster than
  1/√N thanks to the scrambled Sobol points (gallery 259). `source_error`
  and `wall_net_error` give it per cell and face; `Settings::batches`
  (8 by default) sets how many batches it is estimated from.
- **Repeatable.** The same `Settings::call` gives bitwise the same result
  on any number of threads; another `call` number gives an independent
  estimate.
- **Ranks.** On a rank, use `Domain::rank(&local, &geo, &comm)` with the
  local mesh of `foehncraft_mesh::decompose::extract`. Bundles cross to
  the rank behind a processor face, and the tallies are bitwise those of
  one rank.
- **GPU.** With the CUDA backend registered
  (`foehncraft_cuda::register()`), use `Domain::whole(...).on_gpu(0, ptx)`.
  The CPU = GPU check is `python3 -m tools.bench.radiation_cloud` on a
  machine with an NVIDIA GPU, or the notebook
  `tools/notebooks/radiation_colab.ipynb` on a free Colab T4 (Runtime,
  Change runtime type, T4 GPU, then Run all). On a T4 all four cases are
  bitwise equal and 5 to 15 times faster than the 2 CPU threads there
  (gallery 259).

Check the build against the exact solutions and look at the furnace of
gallery 259:

```
cargo test --release -p foehncraft-radiation --test cases -- --nocapture
pip install gmsh
python3 examples/meshes/furnace.py --size 0.15 --out output/furnace.msh
cargo run --release -p foehncraft-radiation --example furnace -- \
    output/furnace.msh output/furnace 4000000
```

The gallery figures of gallery 259 and 281 use KoflCraft's mesh of the same
furnace, with wall layers on every wall and the side walls' layers yielding
to the tube layers (`layers_yield`): 2.11 million cells. The example takes
it as the `foehncraft.vtu` hand-off of `kofl generate-duct` (polyhedral mode):

```
cargo run --release -p foehncraft-radiation --example furnace -- \
    PATH/TO/KOFLCRAFT/OUTPUT/foehncraft.vtu output/furnace_fine 16000000 60
python3 -m tools.plot.radiation_furnace output/figures_fine output/furnace_fine
python3 -m tools.plot.radiation_paths output/figures_fine output/furnace_fine
```

The fine call of 18 million bundles takes 2 h 15 min on 16 threads (8 cores
with Hyper-Threading); the coarse call takes about 5 minutes. The plot
scripts average the Monte Carlo fluxes over about 10 cm of wall and over a
volume band of the chamber: single faces and cells carry the noise of the
bundles they catch, so they are drawn as averages, not one by one.

On MPI ranks (Open MPI or MPICH, with the `mpi` feature):

```
cargo build --release -p foehncraft-radiation --features mpi --example mpi_radiation
RAYON_NUM_THREADS=1 mpirun -n 4 target/release/examples/mpi_radiation
```

[↑ back to top](#thermal-radiation)

---

<a id="radiation-paths"></a>
## 281. Follow chosen bundles of a radiation call

`Domain::trace` follows chosen bundles of the call that `Domain::solve`
makes with the same arguments: the same emitters, weights and Sobol
points, moved by the same kernel. `pick` says how many bundles of each
emitter to follow, counted from its first (zero: none; more than the
emitter has: all). Every path lists the points where the bundle leaves a
cell, is reflected at a wall or ends, with the quanta it still carries,
and the quanta it leaves in each cell and on each wall:

```rust
use foehncraft_radiation::{Domain, Source, Trace};

let domain = Domain::whole(&mesh, &geo);
let sol = domain.solve(&temperature, &kappa, &walls, &s)?;
// the first two bundles of cell 120 and the first bundle of boundary face 7
let traced = domain.trace(&temperature, &kappa, &walls, &s, |e| match e {
    Source::Cell(120) => 2,
    Source::Wall(7) => 1,
    _ => 0,
})?;
for path in &traced.paths {
    for p in &path.points {
        let fraction = p.w as f64 / path.w0 as f64; // energy left
        if p.at == Trace::Escaped { /* left through an opening at p.x */ }
    }
    let watts = path.w0 as f64 * traced.quantum;
}
```

- **Exact share.** The quanta a traced bundle leaves are its share of the
  call's tallies: tracing every bundle (`|_| u32::MAX`) gives the call's
  absorbed power per cell, net flux per face and energy account again, to
  the quantum.
- **Any bundle count.** Bundle k of an emitter starts from the same Sobol
  point whatever `Settings::bundles` is; only its weight changes. The 60
  paths of the furnace (gallery 281) are the same in a call of 200 000
  and of 16 million bundles, so a small call traces the paths of a large
  one.
- **A fair sample.** To draw paths that represent the call, pick emitters
  in proportion to their power, as the example `furnace` does with its
  last argument (`PATHS`, written to `paths.csv`).
- **Whole mesh only.** Tracing runs on the threads of one process; on a
  rank's part of a mesh it returns an error, since a path would stop at
  the processor faces.

```
python3 examples/meshes/furnace.py --size 0.15 --out output/furnace.msh
cargo run --release -p foehncraft-radiation --example furnace -- \
    output/furnace.msh output/furnace 200000 60
python3 -m tools.plot.radiation_paths output/figures output/furnace
```

[↑ back to top](#thermal-radiation)

<a id="radiation-gaps"></a>
## 380. Couple radiation across gas gaps to a conjugate case (concentric pipes, enclosures, transparent or participating gas)

**When.** Gas gaps or enclosures between solids where radiation carries a
noticeable part of the heat. Examples are an air gap between concentric
pipes, an insulated double wall, a cavity in a component, or an
enclosure around a hot part. Any number of fluids and solids may be in the
case. Radiation runs in the gas regions you name and stays off in the
others (a liquid, an opaque fluid).

**The keys.**

```toml
[radiation]
regions = ["gap", "cavity"]        # fluid regions whose gas radiates ("fluid": every fluid cell)
bundles = 100000                   # energy bundles per call
interval = 10                      # energy solves (outer iterations) between calls
average = 10                       # calls in the running mean, at least (it grows to half the calls)
tolerance = 1e-3                   # steady stop: the mean wall powers changed less than this in a call
balance = 1e-2                     # steady stop: the radiation balance of the mean closes to this
emissivity = { outer_wall = 0.9 }  # walls of the mesh that bound a radiating gas

[materials.tube-steel]
emissivity = 0.8                   # every solid (or fluid) a radiating gas sees

[materials.flue-gas]
absorption_coefficient = 20.0      # 1/m, grey gas; 0 or missing: transparent
```

**What happens.** The cells of the regions form the radiation mesh. A
face to a cell that does not radiate is a grey diffuse wall at the face
temperature. That temperature comes from the two cells' temperatures,
weighted by their conductances k/δ, and the wall takes the material's
`emissivity`. A wall of the mesh keeps its kind: `wall` and `slip-wall`
are grey at the boundary temperature with `emissivity.<boundary>`;
`symmetry` and `wedge` are mirrors (an axisymmetric wedge is the full
ring); inlets and outlets are open to surroundings at 0 K, or black at the
temperature of `surroundings.<boundary>` (recipe 384). Periodic pairs
of the gas are kept, and bundles wrap through them, so one periodic module
radiates like the infinitely long device.

The running mean holds what the gas cells and the surfaces absorb; their
emission is computed exactly from the temperatures of each solve, so the
mean does not lag behind the temperatures while they still move. The net
powers enter the energy rows as linearised sources:

- in the gas, the emission is implicit (16κσT³V on the diagonal);
- a solid surface hands what it absorbs to the solid cell behind it;
- a wall of the mesh hands it to the gas cell, unless the wall has a fixed
  temperature, which takes it out of the domain.

A steady run stops when the residuals are below `[solver] tolerance` and,
in addition, the window of `average` calls is full and the last call
changed the mean net power of every wall group by less than
`[radiation] tolerance` of the largest, and the radiation balance of the
mean (absorbed minus emitted over the walls and the gas, plus what
escapes) closes to `[radiation] balance` of the largest wall group. While
it does not, the window stays at `average` calls. The residuals alone
cannot tell: between calls the energy converges to the sources of the
last call.

**What to check.** `result.json` → `solves[-1].radiation`. `walls` gives
the net power each wall group absorbs (W, positive in) with its area and
mean temperature; the groups are `interface-<region>` (or
`interface-<gas>-<solid>` for a fluid region of its own) and the boundary
names. `gas` is the net power the gas absorbs, and in a steady state it
is balanced by conduction and convection. `relative_error` is the
statistical error of the largest group from the batches of the last call;
raise `bundles` when it is above about 1 %. `ledger_closed` says whether
the Monte Carlo account closed in every call. The thermal account of the
ledger has the term `thermal radiation`, which is zero in a closed
enclosure up to round-off.

**Cost.** A call costs about `bundles` times the cells a bundle crosses.
`interval` spreads that over the iterations: 10 to 20 for a steady run.
In a transient run, count the outer iterations of a step: an `interval`
equal to them gives one call per step.

**Limits.** A case without solid regions radiates too (BFB-3a, recipe
[406r](#radiation-single-fluid)). Grey
gas and grey diffuse walls: no scattering, no band models (RA2 and later
in the [advanced path](../assessments/radiation-advanced-models-path.md)).
One rank, CPU threads (the GPU transport is not wired into the coupling
yet). The face temperature of a wall leaves out the radiative flux in its
own interpolation; the error is q δ/(k₁ + k₂), a few millikelvin on metal
walls.

**The cases** (gallery 380):

```
target/release/foehn flow examples/cases/flow/cht_concentric_pipes_radiation_periodic.toml --out output/radiation
```

[↑ back to top](#thermal-radiation)

<a id="radiation-cost"></a>
## 384. Keep the cost of coupled radiation down: bundles from a target error, calls when the temperatures move

**When.** Any coupled radiation run of recipe 380 where the fixed
`bundles` and `interval` are a guess: a steady run whose temperatures
settle (later calls change nothing but cost the same), a transient run
whose temperatures move fast at first and slowly later, or a case where
you want a stated statistical error instead of a bundle count.

**The keys.**

```toml
[radiation]
regions = ["fluid"]
bundles = 50000          # bundles of the first call
error = 0.01             # target standard error of the running mean (0: bundles stay fixed)
min_bundles = 10000      # bounds of the bundles per call
max_bundles = 1000000
interval = 2             # energy solves between two calls, at least
max_interval = 200       # … and at most (0: a call every `interval` solves)
change = 0.0             # emission change that makes a call; 0: the error of the mean
surroundings = { inlet = 1073.0, outlet = 300.0 }   # openings black at these temperatures (K)
```

**What happens.** After each call the error of the running mean is
estimated (`mean_error`): the largest standard error of the absorbed
power of a wall group or of the gas in that call, over the largest
absorbed power of a group, reduced by the calls in the mean. The next
call takes the bundles that bring a full window of the mean to `error`
(the error falls as 1/√bundles; at most 4 times more or fewer than the
last call). After `interval` solves the power the cells and walls emit at
the current temperatures is compared with what they emitted at the last
call; a call comes when it has moved by more than `change` (by default a
third of the error of the mean; the change is summed with its sign within
blocks of about √n neighbouring cells or faces, so the noise of single
cells cancels), and after `max_interval` solves in any case. When the
emission has drifted by more than the noise of one call since the first
call of the running mean, the mean starts again from the new call. Between calls the source stays frozen
with its emission linearised in T, so the energy equation stays stable.

`surroundings.<boundary>` makes an inlet or outlet a black surface at that
temperature: the hot plenum in front of a channel, a furnace behind an
opening. What the opening absorbs and emits leaves or enters the domain;
the ledger books it as a boundary row `thermal radiation` of that
boundary, and the power into walls at a fixed temperature likewise.

**What to check.** `result.json` → `solves[-1].radiation`: `mean_error`
(at or below `error` once the window is full), `bundles` (the last call)
and `bundles_total`, `calls`, `interval` (solves from the call before the
last to the last call), `seconds` and `share` (the part of the run's
wall-clock time spent in radiation calls). If `bundles` sits at
`max_bundles` and `mean_error` stays above `error`, raise `max_bundles`
or accept the larger error. In the thermal account of the ledger, the rows
`thermal radiation` per boundary show what radiation takes out through
openings and into fixed-temperature walls; the volume row of the same name
holds the rest (statistics of the mean and the linearised change since
the last call). When the temperatures swing from one iteration to the
next (a steady run of a swinging flame), that rest swings with them; its
mean over the solves is `rest_mean` in `result.json` (W), against
`out_mean`, what the walls and openings take out (406t). `conserve =
true` scales the mean absorbed powers before every energy solve so that
this rest is nil at the temperatures of the last solve (406t).

**Choosing.** `error = 0.01` and `max_interval` of 50 to 200 solves suit
most steady and frozen-flow runs. For a transient run with few outer
iterations per step, `interval` equal to them and `max_interval` a few
steps. A transparent gas between walls needs few bundles; a thick gas in
a large enclosure needs more for the same error.

**Limits.** As recipe 380 (conjugate cases, grey gas, one rank, CPU
threads). The error estimate is that of the batches of one call; the
batches are not stratified, so it is conservative.

**The cases** (gallery 384):

```
target/release/foehn flow examples/cases/flow/cht_honeycomb_channel_radiation.toml --out output/hc_rad
```
---

[↑ back to top](#thermal-radiation)

<a id="radiation-wsgg"></a>
## 384a. Let a gas of H₂O and CO₂ radiate by the weighted sum of grey gases

**When.** A radiating gas of a conjugate case is a mixture of H₂O and CO₂
(flue gas, products of reacting flows, a furnace or a boiler pass) and one
grey absorption coefficient would be a guess: the gas absorbs strongly in
its bands and hardly at all between them, so a grey gas fitted at one
path length is wrong at another.

**The keys.**

```toml
[radiation]
regions = ["fluid"]
bundles = 200000          # shared by the grey gases by their power

[radiation.gas]
model = "wsgg"            # default "grey": absorption_coefficient of the material
coefficients = "bordbar2014"   # a published set (this one the default), or "table"
x_h2o = 0.18              # mole fractions of the radiating gas
x_co2 = 0.09
pressure = 101325.0       # total pressure (Pa, absolute)
```

An own set (`coefficients = "table"`): `k` the pressure absorption
coefficient K_j of each grey gas in 1/(atm m), `b` per grey gas the
coefficients of its weight a_j = Σ_i b_ji (T/T_ref)^i,
`reference_temperature` T_ref and `temperature_range` of the fit.

**What happens.** The gas is J grey gases and a window. Grey gas j has the
absorption coefficient κ_j = K_j (x_H₂O + x_CO₂) p and emits the share
a_j(T) of the black body; the window (1 − Σ a_j) does not absorb. For
`bordbar2014` (Bordbar, Węcel & Hyppänen, Combust. Flame 161 (2014),
Table 1) K_j and the polynomials of a_j depend on the molar ratio
M_r = x_H₂O/x_CO₂ (0.01 to 4), the fit covers 300 to 2400 K at 1 atm.
Each grey gas is one Monte Carlo call with its share of the bundles; the
walls emit into the gas j with the weight a_j at the wall temperature, and
the results are summed. The energy equation gets the emission
4 Σ a_j κ_j σT⁴ V of each cell (the Planck mean Σ a_j κ_j) and its
linearisation. Outside the fit the weights are taken at the nearest end of
the temperature range. A material `absorption_coefficient` above zero is
refused in a WSGG case (RAD001): the gas takes its κ from the set.

**What to check.** `result.json` → `solves[-1].radiation.spectral`:
`coefficients`, `source` (the paper and table of the set), `gases`,
`ratio` (M_r), `partial_pressure` (atm) and `absorption` (κ_j in 1/m).
The run record (`flow.json`) holds the same. A ratio outside the range of
the set is taken at its nearest end, like the temperature.

**Choosing.** The published sets:

| `coefficients` | Paper | Gas | Range |
|---|---|---|---|
| `bordbar2014` (default) | Bordbar, Węcel & Hyppänen, Combust. Flame 161 (2014), Table 1 | H₂O + CO₂, 0.01 ≤ M_r ≤ 4 | 300 to 2400 K, 1 atm |
| `bordbar2021` | Bordbar et al., Int. J. Heat Mass Transfer 173 (2021), Appendix A | H₂O + CO₂, 0.1 ≤ M_r ≤ 4 | 300 to 3000 K; one set at each of 0.1, 0.5, 1, 2, 5, 10, 20, 30, 50, 80 atm |
| `ehlme2025` | Ehlmé et al., ACS Omega 10 (2025), Table S1 | H₂O + CO₂, 0.4 ≤ M_R ≤ 4 | 500 to 5000 K, 1 atm |
| `ehlme2025_h2o`, `ehlme2025_co2` | the same, Tables S2 and S3 | H₂O or CO₂ alone (x 0.05 to 1) | 500 to 5000 K, 1 atm |

`bordbar2014` suits air-fired and oxy-fuel flue gas at 1 atm.
`bordbar2021` is for a pressurised or sub-atmospheric gas: `pressure` must
be one of its ten pressures (within 1 %, no interpolation between the
fits; another pressure is refused with the list). `ehlme2025` reaches
5000 K (flames with oxygen, plasma-heated gas; dissociation is not in the
fit), and its one-gas sets cover a gas of H₂O or CO₂ alone, where M_r is 0
or infinite. The sets agree within a few per cent at 1 atm where they
overlap (the tests compare them). For a gas with soot no set applies. A
grey gas at the mean beam length is the classic hand estimate; the
gallery case shows how far it is from WSGG.

**Limits.** As recipe 380 (conjugate cases, one rank, CPU threads).
Uniform composition and pressure over the radiating regions (no species
fields yet); no soot, no scattering.

**The cases** (gallery 384a):

```
target/release/foehn flow examples/cases/flow/cht_flue_gas_channel_wsgg.toml --out output/fg_wsgg
```
---

[↑ back to top](#thermal-radiation)

<a id="line-by-line"></a>
## 383. Compute a line-by-line reference: gas spectra, an exact slab, spectral Monte Carlo in a box

**When.** You need the exact spectral answer for a gas radiation problem:
to check a band model (WSGG, FSCK, SLW) on a slab or an enclosure, to see
which bands carry the heat to a wall, or to build the tables of a band
model from a spectroscopic database. The tool runs offline, outside a flow
run.

**1. The line list.** Real spectra come from HITEMP (water vapour of
HITEMP 2010, carbon dioxide of HITEMP 2024) or HITRAN, free at
[hitran.org](https://hitran.org/hitemp/) with a free HITRAN account (the
files are behind the login). The H₂O list comes as zip pieces by
wavenumber (`01_00000-00050_HITEMP2010.zip` …), the CO₂ list as one
`02_HITEMP2024.par.bz2` (6 GB packed, 326 million lines). Cut them to the
window and the intensity you need with `tools/data/extract_hitemp.py`
(it reads plain, `.bz2` and `.zip` files, see recipe 387f), and get the
TIPS partition sums of the main isotopologues from
[hitran.org/data/Q](https://hitran.org/data/Q/) (`q1.txt` for water,
`q7.txt` for carbon dioxide, two columns T Q, no login). Keep both outside
the repository and cite them (Rothman et al. 2010; Hargreaves et al. 2025;
Gamache et al. 2021). Without them, `synthetic` gives an open test list in
the same format; its spectrum is not that of any molecule.

**2. The case file.**

```toml
[lbl]
lines = ["../hitemp/h2o_cut.par", "../hitemp/co2_cut.par"]   # cut by tools/data/extract_hitemp.py
partition = { H2O = "../hitemp/q1.txt", CO2 = "../hitemp/q7.txt" }
grid = { start = 150.0, end = 9000.0, step = 0.01 }   # cm⁻¹
wing = 25.0                 # line cut from the centre (cm⁻¹)
coarse = 10                 # wings on a 10× coarser grid (1: all exact)
min_intensity_296 = 1e-29   # skip the weakest lines while reading (optional)
spectrum_every = 10         # every 10th point into spectra.csv

[[lbl.state]]
name = "flame"
temperature = 1800.0
pressure = 101325.0
mole_fractions = { H2O = 0.2, CO2 = 0.1 }

[[lbl.state]]
name = "cold"
temperature = 600.0
mole_fractions = { H2O = 0.1, CO2 = 0.05 }

[lbl.slab]                  # layers from x = 0, black walls for the exact solution
walls = [{ temperature = 400.0 }, { temperature = 400.0 }]
solver = "both"             # "exact", "monte-carlo" or "both"
monte_carlo = { bundles = 10000000, batches = 40 }
layers = [
  { thickness = 0.3, state = "cold" },
  { thickness = 0.4, state = "flame", parts = 4 },
  { thickness = 0.3, state = "cold" },
]

[lbl.box]                   # optional: spectral Monte Carlo in a box of cells
size = [2.0, 1.0, 1.0]
cells = [40, 20, 20]
state = "cold"
zones = [{ min = [0.2, 0.2, 0.2], max = [1.0, 0.8, 0.7], state = "flame" }]
walls = [{ temperature = 400.0 }, { temperature = 400.0, emissivity = 0.7 },
         { mirror = true }, { mirror = true },
         { temperature = 400.0 }, { temperature = 400.0 }]
monte_carlo = { bundles = 40000000 }
```

A grid step of 0.01 to 0.02 cm⁻¹ resolves the lines at atmospheric
pressure (Doppler half widths at furnace temperatures are near 0.005 to
0.01 cm⁻¹, Lorentz half widths 0.02 to 0.1 cm⁻¹). Grey walls need the Monte
Carlo solution; the exact slab takes black walls only.

**3. Run.**

```
target/release/foehn call radiation.lbl --input lbl.json
```

with `lbl.json` = `{ "case": "my_lbl.toml", "out": "output/my_lbl" }`.
It writes `lbl.json` (Planck-mean absorption coefficients of every state,
the wall fluxes, the largest difference of Monte Carlo against the exact
slab in standard errors), `spectra.csv`, `slab.csv` (layer sources),
`slab_spectral_flux.csv`, `box_cells.csv` (cell sources with their
standard errors) and `box_walls.csv` (net flux per wall patch).

**4. Check.** The Monte Carlo slab must agree with the exact slab within
about three standard errors at every wall and layer; a box with four
mirror sides is the slab. The energy account of the box closes to
rounding (`balance` in `lbl.json`). The cost grows with the lines times
the states; the synthetic cases of gallery 383 take seconds, a HITEMP
water list (114 million lines) minutes per state.

**Cases**: `examples/cases/radiation/lbl_synthetic_slab.toml`,
`lbl_synthetic_box.toml` (gallery 383).

---
<a id="fsck-wsgg"></a>
## 385. Make k-distribution tables, check FSCK in a slab and fit WSGG coefficients from line-by-line spectra

**When.** You want the tables of a band model from your own spectra, or
the error of FSCK or WSGG against the exact answer on a slab. Start from a
case of recipe 383; the three tables below can be added to any of them.

**1. The case file** (on top of `[lbl]`, the lines and the states):

```toml
[lbl.slab]
walls = [{ temperature = 300.0 }, { temperature = 300.0 }]   # black
solver = "exact"
fsck = { points = 32, split = 0.9 }   # reference: the hottest layer, or
                                      # reference = "<state>", t0 = 1500.0
layers = [ ... ]

[lbl.kdist]                 # k(g) of every state into kdist.csv
points = 32
split = 0.9
planck_temperatures = [500.0, 1000.0, 1500.0, 2000.0]   # empty: each state's own T

[lbl.wsgg]                  # own WSGG coefficients
temperatures = [400.0, 600.0, 800.0, 1000.0, 1200.0, 1400.0, 1600.0, 1800.0, 2000.0]
mole_fractions = { H2O = 0.125, CO2 = 0.075 }   # p_a = the sum of these
paths = { min = 0.001, max = 10.0, count = 25 }  # p_a L in m atm
gases = 4
order = 4
t_ref = 1200.0
```

The FSCK comparison needs the exact slab (`exact` or `both`, black
walls). With `[lbl.wsgg]` and black walls the fitted model is solved in
the slab as well. The WSGG table computes one spectrum per temperature,
so it costs as many states.

**2. Run** as in recipe 383. It writes `kdist.csv` (state, its
temperature, T_p, g, weight, k), `wsgg.csv` (k_j and the polynomial
coefficients b_j,m of a_j(T) in (T/T_ref)^m), `wsgg_table.csv`
(line-by-line and fitted emissivities) and the columns
`source_fsck_W_m3` and `source_wsgg_W_m3` of `slab.csv`; `lbl.json`
holds the wall fluxes of all three solutions and the fit errors.

**3. Check.** A homogeneous isothermal slab with the reference at its own
temperature must give FSCK within the g quadrature (a few 10⁻³ with 16 to
32 points). In non-isothermal slabs the difference to the exact slab is
the error of the model; keep it next to the tables you publish. A WSGG
fit with `a_min` below 0 or `a_sum_max` above 1 in `lbl.json` is not
physical: change the number of gases or the order.

**Cases**: `examples/cases/radiation/lbl_synthetic_fsck_wsgg.toml`
(gallery 385).


<a id="slw-albdf"></a>
## 386. Make SLW tables (ALBDF) and check the SLW model in a slab from line-by-line spectra

**When.** You want the absorption-line blackbody distribution function of
your own spectra, the table the SLW model reads, or the error of SLW with a
chosen number of grey gases against the exact answer on a slab. Start from
a case of recipe 383 or 385.

**1. The case file** (on top of `[lbl]`, the lines and the states):

```toml
[lbl.slab]
walls = [{ temperature = 300.0 }, { temperature = 300.0 }]   # black
solver = "exact"
fsck = { points = 32, split = 0.9 }          # optional, to compare
slw = { gases = 10, cross_sections = [1e-5, 100.0], convergence = [1, 2, 3, 5, 10, 20, 40] }
                                             # reference = "<state>", t0 = 1500.0
layers = [ ... ]

[lbl.albdf]                 # F(C) of every state into albdf.csv
cross_sections = { min = 1e-5, max = 100.0, count = 61 }   # m²/mol, log-spaced
planck_temperatures = [500.0, 1000.0, 1500.0, 2000.0]      # empty: each state's own T
```

The SLW comparison needs the exact slab (`exact` or `both`, black walls).
The supplemental cross sections are spaced evenly in the logarithm between
the two values of `cross_sections`; the reference state defaults to the
hottest layer, as for FSCK.

**2. Run** as in recipe 383. It writes `albdf.csv` (state, its
temperature, T_b, C, F), the column `source_slw_W_m3` of `slab.csv` and,
with `convergence`, `slw_convergence.csv` (gases, cells with weight, the
two wall fluxes and their errors against the exact slab); `lbl.json`
holds `slw_wall_net` and `slw_wall_error`.

**3. Check.** In a homogeneous isothermal slab SLW must converge to the
exact slab as gases are added (within 1 % with 20 gases on the synthetic
gas). In non-isothermal slabs it converges to the FSCK answer, not to the
exact one: the rest is the correlation error of both models. Too few
gases over a wide range of cross sections swing by tens of per cent; read
the convergence file before choosing a number.

**Cases**: `examples/cases/radiation/lbl_synthetic_slw.toml`
(gallery 386).

<a id="kdist-tables"></a>
## 387. Make FSCK and SLW look-up tables from line-by-line spectra

**When.** You want an FSCK or SLW table over the temperatures and mole
fractions of a flow, from your own spectra, and the error the table adds
to the model in a slab. Start from a case of recipe 383, 385 or 386.

**1. The case file** (on top of `[lbl]`, the lines and the states; one
`[[lbl.table]]` per table):

```toml
[[lbl.table]]
model = "fsck"                  # or "slw"
points = 32                     # fsck: g points (even); split = 0.9
# gases = 20                    # slw: grey gases besides the transparent one
# cross_sections = [1e-5, 100.0]   # slw: m²/mol, log-spaced
reference = "layer07"           # a [[lbl.state]]: T0 and the stretching spectrum
# t0 = 1800.0                   # default: the reference state's temperature
temperatures = [300.0, 400.0, 500.0, 600.0, 800.0, 1000.0, 1200.0, 1400.0, 1600.0, 1800.0, 2000.0]
fractions = { H2O = [0.04, 0.08, 0.12, 0.16, 0.20], CO2 = [0.025, 0.05, 0.075, 0.10, 0.125] }
# file = "fsck_table.json"      # default: <model>_table.json
```

One spectrum is computed per state (temperatures times all mole-fraction
combinations, at most 20 000). The pressure is that of the reference state.
Each axis must increase. Give each species of the lines a mole-fraction
axis.

**2. Run** as in recipe 383. It writes the tables as JSON
(`foehncraft-kdist-table-1`: g, w, k per state and node, the stretching
factors a and the band fraction per temperature). With `[lbl.slab]`
(black walls, `exact` or `both`) it also solves the slab with each table.
`slab.csv` gets a column `source_<table>_W_m3`, and `lbl.json` gets the
wall fluxes, their errors and the number of clamped look-ups.

**3. Check.** The table slab should be within a few tenths of a per cent of
the direct FSCK or SLW slab with the same g points (`fsck`, `slw` in
`[lbl.slab]`). If it is not, add temperatures or mole fractions where the
layers lie. Clamped look-ups mean that a layer or a wall lies outside the
table, so widen the axes: the walls count too, so the table must reach
down to the coldest wall.

**Cases**: `examples/cases/radiation/lbl_synthetic_tables.toml`
(gallery 387).

<a id="kdist-flow"></a>
## 387a. Let a gas radiate by an FSCK or SLW look-up table in a conjugate case

**When.** The radiating gas of a conjugate case (recipe 380) should
radiate with its spectrum, not as one grey gas, and you have an FSCK or
SLW table of `radiation.lbl` (recipe 387) over the temperatures and mole
fractions of the case.

**1. The table.** Make it with `[[lbl.table]]` as in recipe 387, with
the temperature axis from below the coldest wall to above the hottest gas,
and the mole fractions around those of the case. The reference state is
the hot gas. 16 FSCK points or 10 SLW gases are enough for a flow; each
g point is one grey Monte Carlo call per radiation call, with its share of
the bundles. Put the JSON file next to the case or name its path.

**2. The case file** (on top of `[radiation]` of recipe 380 or 384):

```toml
[radiation.gas]
model = "fsck"                 # or "slw", the model of the table
table = "flue_gas_fsck.json"   # relative to the case file
x_h2o = 0.10                   # the mole fractions of the gas; one species
x_co2 = 0.06                   #   the table has no axis for must be 0
# pressure = 101325.0          # must be the table's, within 1 %
```

The gas materials of the radiating regions keep `absorption_coefficient`
at 0 (or leave it out); the walls keep their `emissivity`.
`foehn flow --check` reads the table and refuses (RAD001) a missing or
broken file, a table of the other model, another pressure, an unknown
species or an absorption coefficient beside the table.

**3. Run and read the record.** `result.json` `radiation.spectral` gives
the model, the table file, the provenance of its spectra, the number of
grey gases and the look-ups clamped to the table so far. Clamped look-ups
mean a cell or wall lies outside the axes: widen the table, or a cold
wall reads the coldest temperature of the table.

**4. Compare.** The same case with a grey gas
(`--set radiation.gas.model=grey --set
materials.<gas>.absorption_coefficient=<κ>`) shows what the spectrum
changes; a grey gas of the Planck mean overestimates the emission of a gas
with strong lines. Running FSCK and SLW on the same table pair is a cheap
check of the model error: they should agree within a few per cent.

**Cases**: `examples/cases/flow/cht_flue_gas_duct_fsck.toml` with
`flue_gas_fsck.json` and `flue_gas_slw.json`, made by
`examples/cases/radiation/lbl_flue_gas_tables.toml` (gallery 387a).

[↑ back to top](#thermal-radiation)

---

<a id="kdist-hitemp"></a>
## 387f. Build FSCK and SLW tables of real flue gas from HITEMP and use them in a flow

**When.** A conjugate case with H₂O/CO₂ gas should radiate with the real
spectrum, and the tables in the repository (`hitemp_fsck.json`,
`hitemp_slw.json`: 300 to 1700 K, x_H₂O 0.05 to 0.15, x_CO₂ 0.03 to 0.09,
1 atm) do not cover its temperatures or mole fractions. If they do, skip
to step 4.

**1. Download** (a free HITRAN account, [hitran.org/hitemp](https://hitran.org/hitemp/))
into a folder `hitemp` next to the repository: the H₂O pieces
`01_*_HITEMP2010.zip` (3.2 GB), the CO₂ file `02_HITEMP2024.par.bz2`
(6.0 GB), and `q1.txt`, `q7.txt` from [hitran.org/data/Q](https://hitran.org/data/Q/).
Do not unpack them; the cut reads them packed.

**2. Cut the lists** (from the repository folder; minutes per file):

```
python3 tools/data/extract_hitemp.py ../hitemp/h2o_cut.par ../hitemp/01_*_HITEMP2010.zip --nu 225 6025 --smin 1e-25 --tmax 2000
python3 tools/data/extract_hitemp.py ../hitemp/co2_cut.par ../hitemp/02_HITEMP2024.par.bz2 --nu 225 6025 --smin 1e-25 --tmax 2000
```

`--nu` is the wavenumber window (cm⁻¹; keep 25 cm⁻¹ of wing beyond the
grid), `--smin` the intensity (cm/molecule) a line must reach at some
temperature up to `--tmax`. The test S(T) ≤ S₂₉₆ exp(c₂E″(1/296 − 1/T))
leaves out the partition sum and so keeps a few lines too many, never too
few. At 10⁻²⁵ the cut keeps 6.6 million H₂O and 55.7 million CO₂ lines;
10⁻²⁷ keeps 199 million CO₂ lines (about 30 GB).

**3. Build the tables.** Edit the axes of
`examples/cases/radiation/lbl_hitemp_tables.toml` (temperatures from below
the coldest wall to above the hottest gas, the mole fractions around the
case, the reference state the hot gas), then

```
target/release/foehn call radiation.lbl --input examples/cases/tools/lbl_hitemp_tables.json
```

writes `output/lbl_hitemp_tables/hitemp_fsck.json`, `hitemp_slw.json` and
`lbl.json` (the lines read, the Planck mean of the reference state). The
72 states of the case take about one hour on an iMac. The tables are our
own numbers; their `provenance` names the lines and the grid.

**4. Use them** as in recipe 387a: copy the JSON next to the case and set

```toml
[radiation.gas]
model = "fsck"                 # or "slw"
table = "hitemp_fsck.json"
x_h2o = 0.10
x_co2 = 0.06
```

**5. Check.** FSCK and SLW from the same spectra should agree within a
few per cent (0.1 % in gallery 387f); WSGG (`--set
radiation.gas.model=wsgg`, Bordbar 2014) is an independent route and
lands within a few per cent; a grey gas of the Planck mean overestimates
the emission. A steady run with a thick gas should stop like the others:
`result.json` `radiation` `settled` true, `in_mean` well above 1. A run
that ends at `max_iterations` with `in_mean` 1 restarts its mean at every
call; set `[radiation] change` (for example 0.01) and report it.

**Cases**: `examples/cases/flow/cht_flue_gas_duct_fsck.toml` with
`hitemp_fsck.json` and `hitemp_slw.json`, made by
`examples/cases/radiation/lbl_hitemp_tables.toml` (gallery 387f).

[↑ back to top](#thermal-radiation)

---

<a id="kdist-multigroup"></a>
## 393c. Use spectral groups when a hot gas radiates through cold gas (multi-group FSCK)

**When.** A hot zone radiates through thick layers of much colder gas to a
wall: a flame or a furnace core in front of cooled walls, a hot jet in a
cold chamber. FSCK and SLW with one k-distribution then lose 5 to 11 % of
the wall flux (gallery 393c). For thin cold layers (a duct with boundary
layers of a few mm) one group is enough.

**1. Check the slab first.** Put the temperatures and mole fractions of a
line through your case into `[lbl.slab]` (as in
`examples/cases/radiation/lbl_synthetic_multigroup.toml`) and compare
groups against the exact slab:

```toml
[lbl.slab]
walls = [{ temperature = 300.0 }, { temperature = 300.0 }]
solver = "exact"
fsck = { points = 8, split = 0.9, groups = 4 }
```

`lbl.json` `slab.fsck_wall_error` holds the errors of both walls. Keep
at least 8 points per group (4 lose 9 %); 4 groups of 8 have the cost of
one group of 32.

**2. Build the table with groups.**

```toml
[[lbl.table]]
model = "fsck"
points = 8
split = 0.9
groups = 4
reference = "flue"
temperatures = [300.0, 500.0, 700.0, 900.0, 1100.0, 1300.0, 1500.0, 1700.0]
fractions = { H2O = [0.05, 0.10, 0.15], CO2 = [0.03, 0.06, 0.09] }
file = "my_fsck_groups.json"
```

The groups come from the reference mixture at the lowest and the highest
table temperature; let the table span the temperatures of the case.

**3. Use it** like any table: `[radiation.gas] model = "fsck"`,
`table = "my_fsck_groups.json"`. Each radiation call solves one grey
problem per grey gas (32 here), so it costs as much as a 32-point table.

**Not with groups:** `model = "slw"` tables and the slab's `slw` (one group
only). `correlation = "local"` or `"rank"` in the slab do not replace the
groups.

**Cases**: `examples/cases/radiation/lbl_synthetic_multigroup.toml`,
`lbl_hitemp_slab.toml`, `lbl_hitemp_tables_groups.toml` (gallery 393c).

[↑ back to top](#thermal-radiation)

---

<a id="radiation-single-fluid"></a>
## 406r. Let the gas of a case without solid regions radiate: walls with their emissivity and thermal condition

**When.** A furnace, a flue-gas pass or any hot gas whose walls you do not
want to mesh as solids (D460, step 35 BFB-3a). The walls stay boundary
conditions; `[radiation]` works on the flow's own mesh.

```toml
[energy]
initial = 1000.0

[radiation]
regions = ["fluid"]                 # every cell of the gas
bundles = 200000
interval = 10
average = 10
emissivity = { ymin = 0.8 }         # every wall that bounds the gas
surroundings = { xmin = 1500.0, xmax = 1100.0 }   # inlets and outlets

[boundary.ymin.energy]              # any thermal condition of a wall
heat_transfer_coefficient = 3333.3  # e.g. 12 mm steel, k = 40, to the water
ambient_temperature = 600.0
```

**What each wall does.** The radiation a wall absorbs minus what it emits
at its surface temperature is the net flux q. It enters the wall's own
surface balance, linearised about the wall temperature of the last call
(q = c − h_r T_w, h_r = 4 ε σ T*³):

| Wall condition | Where the radiation goes |
|---|---|
| `temperature` | out of the domain through the wall (ledger row of the boundary) |
| none (adiabatic) or `heat_flux` | into the gas by conduction; T_w rises until the surface balances (a re-radiating refractory) |
| `heat_transfer_coefficient`, `ambient_temperature` | split between the gas and the outside by the surface balance k/d (T_w − T_P) + h (T_w − T_amb) = q |
| a circuit (SF7c) | as a convection condition with h and T_amb of the circuit per face |

Symmetry planes and wedges are mirrors; inlets and outlets are openings,
black at `surroundings.<boundary>` (0 K without it). The steady stop waits
for the radiation as in a conjugate case (`tolerance`, `balance`).

**Check.** `result.json` → `radiation.walls` gives the net power per wall;
`wall_<boundary>.csv` the wall temperature `temperature_wall`. The energy
ledger books the wall's share in that wall's heat flow and the gas cells'
share as `thermal radiation`; it closes as before.

**Limits.** One rank; no moving or sliding mesh, no second phase
(RAD001). For the local H₂O and CO₂ of a species case see recipe 406s.

**The case** (gallery 406r): the flue-gas pass of 384a with its steel wall
as a convection condition,

```
target/release/foehn flow examples/cases/flow/radiation_flue_gas_channel_walls.toml --out output/fg_walls
python3 tools/check/radiation_single_fluid.py     # tests, both passes, the comparison and the pictures
```

[↑ back to top](#thermal-radiation)

---

<a id="radiation-local-wsgg"></a>
## 406s. Let WSGG follow the local H₂O and CO₂ of every cell

**When.** A case with `[species]` that carries H₂O and CO₂ (a reacting
flow, staged air, recirculated flue gas): the radiation of each cell
should follow its own composition (BFB-3c).

```toml
[species]
names = ["H2O", "CO2", "N2"]        # H2O and/or CO2 among the names

[radiation.gas]
model = "wsgg"
coefficients = "bordbar2014"        # the molar-ratio form; any WSGG set works
composition = "local"               # leave out x_h2o and x_co2
```

**What it does.** Every radiation call takes the mole fractions of H₂O
and CO₂ of each radiating cell from its mass fractions (x_k = (Y_k/W_k) /
Σ Y_i/W_i). Each cell gets κ_j = K_j(M_r) p_a and its weights a_j(M_r, T)
from its own molar ratio M_r = x_H₂O/x_CO₂; a wall takes the weights at its
own temperature with the mixture of the gas cell in front of it. A cell
without H₂O and CO₂ is transparent (κ = 0). `composition = "uniform"` (the
default) keeps one composition for all cells and is unchanged to the bit.

**Bounds and counters.** M_r is held in the range of the set (0.01 to 4
for Bordbar 2014) and T in its temperatures; mass fractions outside [0, 1]
are held. `result.json` → `radiation.spectral.local` gives the ranges of
x_H₂O, x_CO₂ and M_r of the last call and the cells held (`ratio_held`,
`temperature_held`, `fractions_held`, `transparent`, `ratio_held_total`).

**Limits.** WSGG only (FSCK and SLW tables of the local composition follow
RA4); the total pressure is `[radiation.gas] pressure`, one for all cells;
no soot.

**The case** (gallery 406s):

```
target/release/foehn flow examples/cases/flow/radiation_staged_channel_local_wsgg.toml --out output/staged_local
python3 tools/check/radiation_local_wsgg.py   # tests, uniform bit for bit, local against mean, pictures
```

[↑ back to top](#thermal-radiation)

<a id="furnace-radiation"></a>
## 406t. Let a reacting furnace radiate to its walls

**When.** A case with reacting flows whose walls take most of their heat
by radiation: a furnace or a boiler, where the gas would stay far too hot
without it (step 35, BFB-3).

```toml
[radiation]
regions = ["fluid"]
bundles = 200000
interval = 10                       # a call every 10 iterations
average = 10                        # the mean over at least 10 calls
conserve = true                     # absorbed = emitted at every energy solve
emissivity = { wall_left = 0.8, wall_right = 0.8 }   # every wall the gas sees
# what each inlet and outlet opens to (black at that temperature):
surroundings = { bed = 1123.15, air_left = 473.15, air_right = 473.15, exit = 773.15 }

[radiation.gas]
model = "wsgg"
coefficients = "bordbar2014"
composition = "local"               # the H2O and CO2 of every cell (recipe 406s)
```

**The walls.** A wall at a fixed temperature (`[boundary.<name>.energy]
temperature`, a membrane wall) takes its radiation out of the domain; a
convective, flux or adiabatic wall carries it in its own surface balance
(recipe 406r). Give every wall the gas sees an emissivity, or the case
stops with RAD001.

**The openings.** Without `surroundings` an inlet or outlet looks into
surroundings at 0 K and the gas loses its radiation there. A bed surface
is a black opening at the bed temperature; an air slot at the air
temperature; a furnace exit at the temperature of what lies behind it
(here the tube banks of the next pass).

**What to read.**
* `radiation_walls.csv`: per wall face the absorbed, emitted and net
  radiation (W/m²) along the walls; the net times the area, summed over a
  boundary, is that boundary's `thermal radiation` row of the ledger.
* `wall_<name>.csv` (`[output] wall_csv = true`): the convective flux
  (`temperature_flux`, into the fluid) beside it.
* `result.json` → `solves[-1].balance.first_law`: the rows `thermal
  radiation` per wall and opening, and the volume row with the rest;
  `solves[-1].radiation`: `rest_mean` and `out_mean`, that rest averaged
  over the solves against what the walls and openings take out.

**A swinging steady run.** The eddy dissipation model swings the heat
release by about ±2 % between iterations, and the gas emission swings
with it. The absorbed powers are a running mean of the calls while the
emission follows the temperatures, so the radiation the gas gives off and
what the gas and the walls take differ: by about 1 % averaged over the
iterations with the eddy dissipation model, 4 % with the eddy dissipation
concept, whose heat release drifts slowly. `conserve = true` scales the
mean absorbed powers by one factor before every energy solve, so that at
the temperatures of the last solve they add up to the emission; the gap
that is left is the change of the emission over one iteration, and it
averages out (0.2 % in gallery 406t). The factor stays within the noise of
the mean (`scale`, `scale_spread` in `solves[-1].radiation`: about 1 ±
0.01). A call at every second iteration does not close the gap. Judge the
mean (`rest_mean`), the heat release over many iterations
(`chemistry.csv`) and the monitored quantities, not one iteration. Watch
the exit temperature and the heat of each side wall with `[[monitor]]`
tables.

**Symmetric furnaces tip.** A plume between two opposed rows of air jets
can lean to either side: the noise of the bundles picks one after 1000 to
2000 iterations (a lopsided start does the same without radiation). Both
sides give the same totals; run 4000 iterations and compare the side
walls before reading a profile.

**The case** (gallery 406t):

```
target/release/foehn flow examples/cases/flow/furnace_staged_reacting_radiation.toml --out output/furnace_radiation
python3 tools/check/furnace_radiation.py   # with and without radiation, the ledger, the picture
```

[Gallery 406t](../gallery/species.md#furnace-radiation) · [↑ back to top](#thermal-radiation)

<a id="gas-benchmarks"></a>
## 525. Compare the gas models on an enclosure with prescribed temperature and H₂O/CO₂

**When.** Before a flow run, to see how much the choice of the gas model
(WSGG set, FSCK, SLW, one grey gas) changes the wall flux and the source at
your temperatures and mole fractions, or to check a new table against a
published case.

```toml
[constants]                          # optional names for the expressions
hot = 1600.0

[enclosure]
size = [1.0, 0.5, 0.1]               # m, from the origin
cells = [60, 30, 1]                  # one cell in z: two-dimensional, endless in z
temperature = "800 + (hot - 800)*exp(-((x - 0.3)/0.2)^2 - ((y - 0.2)/0.15)^2)"
x_h2o = 0.12                         # number or expression, also x_co2
x_co2 = 0.08
wall = { temperature = 600.0 }       # emissivity = 1 when left out
sides = { ymin = { temperature = 900.0 } }   # single walls that differ
bundles = 4000000

[[enclosure.model]]
name = "WSGG"
wsgg = "bordbar2014"

[[enclosure.model]]
name = "FSCK, 4 groups"
table = "hitemp_fsck_groups.json"    # relative to the case file

[[enclosure.probe]]
name = "roof"
point = [0.3, 0.5, 0.05]
side = "ymax"                        # wall flux; without side the source
reference = 20000.0                  # optional: the deviation is reported

[[enclosure.line]]
name = "roof line"
from = [0.0083, 0.5, 0.05]
to = [0.9917, 0.5, 0.05]
points = 60
side = "ymax"
```

```
target/release/foehn call radiation.enclosure --input my_enclosure.json   # { "case": "my_enclosure.toml" }
```

**What it writes.** `enclosure.json` (every probe: `value`, `monte_carlo`,
`error`, `deviation`), `cells.csv` and `walls.csv` (the Monte Carlo fields
of every model) and `lines.csv`.

**Two solutions.** With black walls `value` and the lines come from rays
with a fixed set of directions (`directions`, 40 polar and 160 azimuthal per
hemisphere): no noise, the mean over the cell or wall face. `monte_carlo`
is the solver of the flow. If they differ by more than about four `error`s,
raise `directions`. With a grey wall only Monte Carlo is left. In thick gas
the source of Monte Carlo is noisy (emission and absorption nearly cancel);
trust the rays there.

**Outside the table.** `clamped` counts look-ups held at the edge of the
table. For a gas richer in H₂O or CO₂ than the table set `dilute = true` on
the model: the mixture is looked up diluted at the same ratio and κ scaled
back. That loses the self-broadening, 3 % of the wall flux for 20 % H₂O in
a table that ends at 15 %. A temperature above the table stays clamped.

**Which model.** From the benchmarks of gallery 525: FSCK or SLW from a
table that covers the gas (wall flux within about 5 % of narrow-band results),
with spectral groups where hot gas radiates through cold; WSGG for a quick
answer in mixtures (7 to 23 % high in the flames); for water vapour or CO₂
alone the one-gas sets `ehlme2025_h2o` and `ehlme2025_co2`, not the mixture
sets.

**Check it all** (tests, the eight benchmark enclosures, the pictures; about
ten minutes): `python3 tools/check/gas_benchmarks.py`.

[Gallery 525](../gallery/radiation.md#gas-benchmarks) · [↑ back to top](#thermal-radiation)
