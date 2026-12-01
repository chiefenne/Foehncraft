# Python

Part of the [Recipes](../recipes.md): the `foehncraft` Python package (D61): cases, expressions, runs with callbacks, results, materials and studies.

| # | Recipe |
|---|---|
| 33 | [Build, run and study cases from Python](#python-api) |
| 388a | [Drive the solver step by step from Python (stepping API)](#stepping-api) |

---

<a id="python-api"></a>
## 33. Build, run and study cases from Python

**Install.** The package builds its native module from the Rust sources
with maturin (Python 3.10 or newer, a Rust toolchain and CMake for HDF5).
Without it the package drives the `foehn` executable instead
(`backend="cli"`; `FOEHN=target/release/foehn` or `foehn` on `PATH`):

```
pip install ./python                     # or: cd python && maturin develop --release
pip install "./python[fields,study]"     # with h5py, NumPy and SciPy
python -c "import foehncraft; print(foehncraft.__version__, foehncraft.native_available())"
```

**Cases.** A `Case` is the table of a case file with dotted keys, the
names of `--set`; it writes TOML that reads back to the same table, and
keeps relative paths (mesh, tables) valid when saved elsewhere:

```python
from foehncraft import Case
from foehncraft.expr import y, t, constant, table, sin, pi

case = Case.load("examples/cases/flow/poiseuille_hex.toml")
case["fluid.viscosity"] = 0.05
case["constants"] = {"u_mean": 1.0}
case["boundary.xmin.velocity"] = [6 * constant("u_mean") * y * (1 - y), 0.0, 0.0]
del case["boundary.xmin.profile"]
case.save("output/my_case.toml")
```

**Expressions** are built with Python operators and render as the strings
of the case file (D53): `-x**2` is `-x ^ 2`, `(x < 1) & ~(y > 2)` is
`x < 1 and not y > 2`; `eq(a, b)`, `if_(c, a, b)`, `min_`, `max_`,
`clamp`, `step`, `table("ramp")(t)`. `foehncraft.expr.evaluate(e, x=…, y=…,
t=…, constants=…, tables=…)` evaluates with the solver's own compiler and
functions.

**Run** in process or through the command line; callbacks see every row
of the run record and a true return value stops the run (restart file,
final output, exit code 3):

```python
from foehncraft import run

res = run(case, out="output/my_case",
          sets={"solver.max_iterations": 2000},
          on_iteration=lambda r: r["continuity"] < 1e-8,   # steady runs
          on_step=None,                                     # transient runs
          log=print)
res.ok, res.status, res.exit_code, res.orders
res.value("errors.l2"), res.value("boundaries.ymin.force.0")
res.table("residuals")["continuity"]      # any CSV of the run as columns
res.fields()["velocity_x"]                # VTKHDF cell data (h5py)

from foehncraft.vtkhdf import internal     # the blocks of fields.vtkhdf in one piece
g = internal("output/my_case/fields.vtkhdf")
g["Points"], g["Connectivity"], g["Offsets"], g["CellData/pressure"]
```

**Materials** from the solver's database, and materials of a case:

```python
from foehncraft import materials
materials.get("water", temperature=313.15)["viscosity"]["value"]
case["materials.warm-oil"] = materials.material(
    base="engine-oil", viscosity=materials.power_law(0.25, 320.0, -6.0, source="own data"))
```

**Studies** (D62): variants from `grid`, `listing`, `latin_hypercube`
or `sobol` (the last two need SciPy), one case file and output directory
per variant, one table `study.csv`, resumed when run again:

```python
from foehncraft.study import Study, grid
rows = Study(case, grid({"fluid.viscosity": [0.05, 0.1, 0.2]}), "output/visc_study").run(jobs=1)
```

`jobs > 1` runs that many `foehn` processes at once. Examples:
`examples/python/poiseuille_inflow.py`,
`examples/studies/couette_viscosity_study.py` (gallery 24). Tests:
`python -m pytest python/tests`, lint `ruff check python`.

<a id="stepping-api"></a>
## 388a. Drive the solver step by step from Python (stepping API)

A `Session` builds the solver of a case once and keeps it in memory
(D105). It needs the native module (`pip install ./python`).

```python
import foehncraft as fc

with fc.Session("examples/cases/flow/session_cavity_teacher.toml") as s:
    s.fields                        # velocity_x … pressure, k/omega, scalars, x, y, z, volume
    rows = s.advance(100)           # 100 outer iterations (time steps if transient)
    u = s.get("velocity_x")         # NumPy array, one value per cell
    s.snapshot("base")              # the whole state in memory
    s.set(velocity_x=0.9 * u)       # set fields from arrays
    s.advance(20, dt=None)          # dt: a time step of its own (transient)
    s.restore("base")               # back; advancing again gives the same bits
```

The same functions are the tools `flow.session.open`, `advance`, `get`,
`set`, `snapshot`, `restore`, `info`, `close` and `list` (an MCP host or
`fc.call` reaches them). A script of calls runs in one process from the
command line, so the session lives through it:

```
target/release/foehn run --script examples/cases/tools/session_cavity_stepping.jsonl
```

What a session does not hold yet ends in SES001 with the reason (sweeps,
ranks, solid regions, sprays, chemistry, radiation, two-phase models,
moving meshes, schedules, analytic solutions, restart files, adaptive Δt);
those cases run with `flow.run`. A session belongs to the thread that
opened it (SES002 elsewhere). Example: `examples/python/session_solver_as_teacher.py`
([gallery 388a](../gallery/python.md#solver-as-teacher)).

<a id="dataset-export"></a>
## 388c. Export runs and studies as a learning dataset

```python
import foehncraft as fc

# one run: its output directory or its fields file
fc.dataset.export_run("output/cavity", "cavity.h5", fidelity=0)

# a whole study (its study.csv): one sample per finished run, the manifest
# dataset.json and the table dataset.parquet in <root>/dataset
manifest = fc.dataset.export_study(
    "output/visc_study",
    fidelity="mesh.generate.refine",     # the column with the mesh level, or a function of the row
    derived=["turbulence-features"],     # optional: post.derive first (needs restart.h5)
)

s = fc.dataset.read("output/visc_study/dataset/v0000.h5")   # needs h5py
s["cells"]["x"], s["fields"]["velocity"], s["graph"]["owner"], s["graph"]["neighbour"]
```

The runs need `output.vtkhdf = true` (the fields file). The same export is
the tool `post.dataset` (`source`, `file`, `fields`, `fidelity`), so an MCP
host or a call script can write samples too:

```
echo '{"source": "output/cavity/fields.vtkhdf", "fidelity": 0}' | target/release/foehn call post.dataset --input -
```

Layout of a sample: `/cells` (`x`, `y`, `z`, `volume`), `/fields/<name>`
(vectors (cells, 3)), `/graph` (`owner`, `neighbour` from 0, `face_area`
(faces, 3) out of the owner, `face_centre`, `distance`), `/boundary`
(`owner`, `patch` into the attribute `patches`, `face_area`,
`face_centre`), attributes `format`, `format_version`, `cells`,
`interior_faces`, `boundary_faces`, `fields`, `source`, `fidelity`,
`provenance` (JSON). Example: `examples/python/dataset_cavity_study.py`
([gallery 388c](../gallery/python.md#dataset-export)).
