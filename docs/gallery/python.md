# Python

Part of the [Example gallery](../gallery.md): cases built, run and studied from Python (D61, D62), on the same engine as the `foehn` command line.

| # | Example | Stage | Feature |
|---|---|---|---|
| 24 | [A parametric study from Python: Couette flow with a viscosity gradient](#python-study) | 5 | `foehncraft` package: `Case`, expressions, `run`, callbacks, `Result`, `study` |
| 388a | [The solver as teacher: a flow session held in memory](#solver-as-teacher) | D105 | `foehncraft.Session`, tools `flow.session.*`: advance, fields in and out, snapshots |

---

<a id="python-study"></a>
## 24. A parametric study from Python: Couette flow with a viscosity gradient

<img src="../figures/gallery/python_study.svg" alt="The wall shear stress of plane Couette flow with μ = μ0 (1 + a y) for six viscosity gradients a, from a study run in Python, against the exact μ0 U a / ln(1 + a)" width="640" height="380">

**Six runs, one table.** `examples/studies/couette_viscosity_study.py`
takes `couette_viscosity.toml` (gallery 23) as the base case and varies
the viscosity gradient a from 0.5 to 16 1/m (`constants.a`, and
`analytic.gradient` for the exact solution). The study writes a case file
per variant (`v0000/v0000.toml` …), runs each in process, and collects
the numbers of every run into `study.csv`: status, iterations, residuals,
velocity errors, and per boundary the mass flow, mean pressure and force.
The wall shear stress (force on the lower wall over its area) follows the
exact τ = μ0 U a / ln(1 + a); on 32 × 16 cells it is 0.17 % low at
a = 0.5 and 6.9 % low at a = 16, where the viscosity changes by a factor
of 17 across the channel and the one-sided wall gradient sees the
steepest velocity; one refinement brings the a = 16 value to 2.1 %. The
study takes 5 s; run again, it reads the finished variants back
(resume).

```
pip install ./python
python examples/studies/couette_viscosity_study.py output/couette_study \
    --chart docs/figures/gallery/python_study.svg
```

**A case built in Python.** `examples/python/poiseuille_inflow.py`
replaces the analytic inflow of `poiseuille_hex.toml` with a profile
built from expression objects, `6 * u_mean * (y / h) * (1 - y / h)`, and
runs it with a callback that sees every outer iteration and stops the run
once the continuity residual is below 1e-8 (stopped after 145 iterations,
with the restart file and the final output). The case file the package
writes is the run: the same case written by hand gives the same fields
bit for bit, in process and through the command line.

```
python examples/python/poiseuille_inflow.py output/poiseuille_py
target/release/foehn flow output/poiseuille_py/poiseuille_py.toml   # the same run
```

How to use it: [recipe 33](../recipes/python.md#python-api).

<a id="solver-as-teacher"></a>
## 388a. The solver as teacher: a flow session held in memory

<img src="../figures/gallery/session_solver_as_teacher.png" alt="Lid-driven cavity at Re 100: the speed of a stand-in surrogate prediction, the speed after 20 solver iterations started from it, the solver's correction, and the residual histories of a cold start and of the start from the surrogate" width="1760" height="460">

**A solver started from someone else's state.** Learning methods that
pair a surrogate with a numerical solver ("solver as teacher", unrolled
training, warm starts) need the solver as an object: set its fields from
arrays, advance a few steps, read the fields back, go back and try again.
`foehncraft.Session` does this (D105): it builds the solver of
`session_cavity_teacher.toml` (the cavity at Re 100 on 48 × 48 cells)
once and keeps mesh, models and multigrid in memory. The example
`examples/python/session_solver_as_teacher.py` runs the cavity from rest
to 1e-7 (225 outer iterations, counted in blocks of 25), then gives a
second session a stand-in "surrogate" state (80 % of the converged flow
with a smooth error mode, no network needed) with `set`, keeps it as a
snapshot, advances 20 iterations and reads the correction Δu (largest
0.19 m/s, under the lid and in the error mode below the vortex). That
difference is what a surrogate would be trained on. Back at the snapshot,
the solver runs to the tolerance in 200 iterations and ends 2.5e-6 m/s
from the cold run. The example also checks that a restored snapshot
advances to the same bits; the contract tests do the same for steady and
transient (BDF2) cases. Nothing is written to files; the whole example
takes about 4 s.

```
pip install ./python
python examples/python/session_solver_as_teacher.py \
    --image docs/figures/gallery/session_solver_as_teacher.png
```

The same steps are tools (`flow.session.open`, `advance`, `get`, `set`,
`snapshot`, `restore`, `info`, `close`, `list`), so an MCP host can drive
a session too, and a script of calls replays from the command line:
`foehn run --script examples/cases/tools/session_cavity_stepping.jsonl`.
Models never run inside the solver: they enter as field values through a
session or as correction fields (D104). Cases with sprays, solids,
radiation, two-phase models, moving meshes or ranks are refused for now
(SES001). How to use it: [recipe 388a](../recipes/python.md#stepping-api).

<a id="dataset-export"></a>
## 388c. A study as a learning dataset: fields, face graph and manifest

<img src="../figures/gallery/dataset_cavity_study.png" alt="Three lid-driven cavity samples of a dataset at Re 100, 200 and 400 on 48 by 48 cells, drawn as speed from the exported files: the main vortex moves down and towards the centre as Re grows. Right: the face graph of the coarse Re 100 sample near the lid, cell centres joined by the interior faces, coloured by pressure, high in the upper right corner where the lid flow hits the wall" width="1870" height="473">

**Runs a learning code can read without the solver.** A surrogate or a
graph network is trained on many runs; it needs the fields, the mesh as a
graph and a table of what was run. `foehncraft.dataset.export_study`
(D106) does this for a study (D62): every finished run becomes one HDF5
file (tool `post.dataset`, format `foehncraft.dataset`) with the cell
centres and volumes, the cell fields (vectors as (cells, 3)), the face
graph (owner and neighbour of every interior face, the area vector, face
centre and centre distance, so the edge list and the edge features of a
graph network), the boundary faces with their patch, and the provenance
of the run (case hash, commit, D85) and its fidelity as attributes. The
manifest `dataset.json` and the table `dataset.parquet` (`dataset.csv`
without pyarrow) hold one row per run: parameters, status, fidelity, file,
cells, edges, case hash and commit, and the licence of the data (MIT for
our own runs, D168).

The example `examples/python/dataset_cavity_study.py` runs the cavity at
Re 100, 200 and 400 on 24 × 24 and 48 × 48 cells (fidelity 0 and 1, six
runs), exports them and reads them back with `foehncraft.dataset.read`:
576 cells and 1 104 edges per coarse sample, 2 304 cells and 4 512 edges
per fine one. The figure is drawn from the dataset files, not from the
run directories. With `derived=["turbulence-features"]` the invariant
features of D166 (and any derived field of D72) are computed by
`post.derive` first and exported with the fields.

```
pip install ./python h5py
python examples/python/dataset_cavity_study.py --root output/dataset_cavity \
    --image docs/figures/gallery/dataset_cavity_study.png
```

The contract tests check that the area vectors of the graph and of the
boundary faces close every cell to 10⁻¹⁴, that a field keeps its bits, and
that a missing field ends in DATA001. Not yet: resampling onto a box or
points, and the time series of transient runs (the last fields file is
exported). How to use it: [recipe 388c](../recipes/python.md#dataset-export).
