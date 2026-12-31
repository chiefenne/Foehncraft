# GPU runs

Part of the [Recipes](../recipes.md): scalar operators, pressure solver and flow cases on an NVIDIA GPU (also a free Colab T4) or an AMD GPU.

| # | Recipe |
|---|---|
| 14 | [Run the scalar operators on an NVIDIA GPU](#scalar-gpu) (also: free Colab T4) |
| 16 | [Run the pressure solver on an NVIDIA GPU against hypre](#poisson-gpu) (also: free Colab T4) |
| 24 | [Run a flow case on an NVIDIA GPU and compare it with the CPU](#flow-gpu) (also: free Colab T4) |
| amd-gpu | [Run on an AMD GPU (HIP): build, check, compare with the CPU](#amd-gpu) |
| 416 | [Check the multigrid setup against main: same bits, setup time](#multigrid-setup-check) |
| 418 | [Refresh the multigrid values instead of a full setup, and check it](#multigrid-refresh-check) |
| 423 | [Check the multigrid refresh on the GPU: device = host, time per cell](#gpu-multigrid-refresh-check) |
| 431 | [Find where a run goes through the host, and sweep every model on CPU and GPU](#gpu-sweep) |
| 434 | [Compare the host copies before and after a change](#gpu-g1a-check) |
| 435 | [Check the all-speed solver on the GPU: same bits, fewer copies](#gpu-g1b-check) |
| 438 | [Compare a GPU run before and after a change on one card](#gpu-g1c-check) |
| 440 | [Check the total-energy source on the GPU: same bits, fewer copies](#gpu-g1d-check) |
| 442 | [Check the energy assembly on the GPU: same bits, fewer copies](#gpu-g2-check) |
| 448 | [Check the multigrid full setup on the GPU: before and after, device = host](#gpu-multigrid-staged-check) |
| 457 | [Compare the emission of the radiation bundles on the device and on the host](#gpu-g5-emission-check) |
| 444 | [Run a porous matrix of its own temperature or a turned periodic pair on the GPU](#gpu-g9-check) |
| 447 | [Run coupled radiation on the GPU, and check it: same bits, time of the calls](#gpu-g5-check) |
| 446 | [Check a moving mesh on the GPU: same bits, fewer copies, no kernel reload](#gpu-g3-check) |
| 449 | [Check the LES add-ons on the GPU: same bits, fewer copies](#gpu-g6-check) |
| 445 | [Run stiff chemistry on the GPU: all-speed reactors and balanced splitting](#gpu-g7-check) |
| 451 | [Check a spray run on the GPU: same bits, fewer copies, the host share of the parcels](#gpu-g8-check) |
| 455 | [Check the parcel kernel of a spray: same bits as the host tracker, the parcels on the device](#gpu-g8-parcels-check) |
| 460 | [Check the dispersion of the parcels in the kernel: same bits, the eddies on the device](#gpu-g8-dispersion-check) |
| 461 | [Check evaporating drops in the parcel kernel: same bits, the tracks on the device](#gpu-g8-evaporation-check) |

---

<a id="scalar-gpu"></a>
## 14. Run the scalar operators on an NVIDIA GPU

Without a GPU of your own: open
[`tools/notebooks/stage2_colab.ipynb`](https://colab.research.google.com/github/chiefenne/Foehncraft/blob/main/tools/notebooks/stage2_colab.ipynb)
in Google Colab, choose a T4 runtime, set `BRANCH` if the stage-2 branch is
not merged yet, and run all cells (about 15 minutes). On any Linux machine
with an NVIDIA GPU of compute capability 7.0 or newer:

```
python3 -m tools.bench.stage2_cloud
```

By hand:

```
python3 gpu/ptx-kernels/build.py sm_75                          # your GPU's sm_XY (nvidia-smi: compute_cap)
cargo build --release -p foehncraft-cli --features cuda
target/release/foehn scalar examples/cases/scalar/mms_poly_gpu.toml
target/release/foehn scalar examples/cases/scalar/oblique_step_2d.toml --backends cpu,cuda
target/release/foehn scalar examples/cases/scalar/mms_poly_box.toml --backends cuda
```

`mms_poly_gpu.toml` solves on the CPU and twice on the GPU (`run.backends =
["cpu", "cuda", "cuda"]`); the column "vs first backend" of the report says
"bitwise equal" when a GPU run reproduces the CPU run bit for bit, and the
run fails if any difference exceeds 1e-10. Since MPI step W2 (#219) the CPU sums exactly and the GPU keeps block sums, so GPU results agree with the CPU to rounding, not bitwise. Keys: `run.backends`,
`run.rust_ptx` (or `--rust-ptx`).

[↑ back to top](#gpu-runs)

---

<a id="poisson-gpu"></a>
## 16. Run the pressure solver on an NVIDIA GPU against hypre

Without a GPU of your own: open
[`tools/notebooks/stage3_colab.ipynb`](https://colab.research.google.com/github/chiefenne/Foehncraft/blob/main/tools/notebooks/stage3_colab.ipynb)
in Google Colab, choose a T4 runtime, set `BRANCH` if the stage-3 branch is
not merged yet, and run all cells (about 30 minutes, most of it compiling
hypre with CUDA). On any Linux machine with an NVIDIA GPU of compute
capability 7.0 or newer and the CUDA toolkit:

```
python3 -m tools.bench.stage3_cloud
```

By hand (sm_75 for a T4; `nvidia-smi --query-gpu=compute_cap --format=csv`):

```
python3 -m tools.bench.build_hypre $PWD/target/hypre-cuda75 75
python3 gpu/ptx-kernels/build.py sm_75
HYPRE_DIR=$PWD/target/hypre-cuda75 cargo build --release -p foehncraft-cli --features cuda,hypre
target/release/foehn poisson examples/cases/poisson/poisson_poly_gpu.toml
target/release/foehn poisson examples/cases/poisson/poisson_poly_box.toml --backends cuda --solvers amg,amg-double,hypre
```

`poisson_poly_gpu.toml` solves 912 673 polyhedra with the in-house solvers
on the CPU and on the GPU and with hypre on the GPU; the report gives the
setup and solve times and ns per cell and iteration of each, and the
column "Bitwise vs first backend" says whether the GPU solve equals the CPU
solve bit for bit. Keys: `study.backends`, `study.solvers`,
`study.rust_ptx` (or `--rust-ptx`), `study.repeat`.

[↑ back to top](#gpu-runs)

---

<a id="flow-gpu"></a>
## 24. Run a flow case on an NVIDIA GPU and compare it with the CPU

Every flow case runs on the GPU as it is: the whole flow loop (gradients,
limiters, momentum and pressure-correction assembly, Rhie–Chow fluxes,
corrections, the BiCGStab and CG + multigrid solves) stays on the device.
Up to v0.7 the results were bitwise those of the CPU (D31); since MPI step W2 (#219) the CPU sums exactly and the GPU keeps block sums, so GPU results agree with the CPU to rounding, not bitwise. Needs an NVIDIA GPU of
compute capability 7.0 or newer with its driver; the build needs no CUDA
toolkit, the kernels need the nightly toolchain (installed by
`rust-toolchain.toml` on first use). From the repository root:

```
python3 gpu/ptx-kernels/build.py sm_75                       # PTX for your GPU (sm_75: T4, sm_86: RTX 30xx, ...)
cargo build --release -p foehncraft-cli --features cuda
target/release/foehn info                             # features: cuda ...
target/release/foehn flow examples/cases/flow/cavity_re100.toml --backend cuda
```

To check the GPU against the CPU, run the case twice and compare the output
directories (`pip install h5py numpy` once):

```
target/release/foehn flow examples/cases/flow/cylinder_re100_gpu.toml --backend cpu  --out output/gpu/cpu
target/release/foehn flow examples/cases/flow/cylinder_re100_gpu.toml --backend cuda --out output/gpu/cuda
python3 -m tools.check.compare_runs output/gpu/cpu output/gpu/cuda    # differences in the last bits
```

The GPU sums in blocks, so `compare_runs` reports the CPU and GPU
outputs as different in the last bits; two CPU runs with different thread
counts stay bitwise equal.

`python3 -m tools.bench.stage5_cloud` does this for eight cases, from Couette
flow to the cavity on one million polyhedra, and writes
`output/stage5_gpu/report.md` with the times per cell and iteration.
**Without a GPU of your own:** open
[`tools/notebooks/stage5_colab.ipynb`](https://colab.research.google.com/github/chiefenne/Foehncraft/blob/main/tools/notebooks/stage5_colab.ipynb)
in Google Colab, choose a T4 runtime, set `BRANCH` if the stage-5 branch
is not merged yet, and run all cells (about 15 minutes).

**The turbulence models (stage 6, specification 6.6):**
`python3 -m tools.bench.stage6_cloud` runs every model on the TMR flat
plate and the channel, the heated channel and pipe and the coupled step,
300 outer iterations each, on the CPU and on the GPU, and compares each
pair bitwise (`output/stage6_gpu/report.md`); `--quick` runs the five
channels only. Without a GPU, `--cpu-only` compares one thread with four
on the CPU. In Colab:
[`tools/notebooks/stage6_colab.ipynb`](https://colab.research.google.com/github/chiefenne/Foehncraft/blob/main/tools/notebooks/stage6_colab.ipynb)
(T4 runtime, run all cells, about 20 minutes).

Keys: `run.backend` (`cpu`, `cuda`), `run.ptx` (the PTX module); the
command-line options `--backend` and `--ptx` override them. A build
without the `cuda` feature, or a machine without the NVIDIA driver, stops
with a message instead of running on the CPU.

[↑ back to top](#gpu-runs)

---

<a id="amd-gpu"></a>
## amd-gpu. Run on an AMD GPU (HIP): build, check, compare with the CPU

The AMD backend (L16, crate `foehncraft-hip`) runs the same Rust kernel
bodies as the NVIDIA backend and the CPU: the flow loop, the scalar
operators and multigrid, radiation, chemistry and steam. It needs an AMD
GPU with ROCm 6.2 or newer on Linux (or the HIP SDK on Windows) at run
time; the build needs no ROCm. macOS has no ROCm, so an AMD GPU in a Mac
cannot be used, and Apple GPUs have no float64 (D16).

**1. Kernels.** Unlike PTX, an AMD code object runs only on the
architecture it was built for, so the build makes one per family:

```
python3 gpu/ptx-kernels/build.py --amd           # gfx90a (MI200), gfx942 (MI300), gfx950 (MI350),
                                                 # gfx10-3-, gfx11-, gfx12-generic (Radeon RX 6000, 7000, 9000)
python3 gpu/ptx-kernels/build.py --amd gfx1100   # only your GPU: rocminfo | grep gfx
python3 -m tools.check.kernels --amd             # R10: no contraction, no fast math, denormals kept
```

The files land in `target/amdgcn-amd-amdhsa/release/`; the backend tries
them in turn (chip-specific before generic) and uses the first the GPU
accepts. `run.ptx` (`--ptx`, or `run.rust_ptx` / `--rust-ptx` for `foehn
scalar`, `poisson` and `bench`) may name one `.hsaco` file or a directory
of them instead; the default PTX path means the directory above.

**2. Build and run.**

```
cargo build --release -p foehncraft-cli --features hip          # or --features cuda,hip
target/release/foehn info                                        # features: hip ...
target/release/foehn scalar examples/cases/scalar/mms_poly_amd_gpu.toml
target/release/foehn flow examples/cases/flow/cylinder_re100_gpu.toml --backend cpu --out output/amd/cpu
target/release/foehn flow examples/cases/flow/cylinder_re100_gpu.toml --backend hip --out output/amd/hip
python3 -m tools.check.compare_runs output/amd/cpu output/amd/hip   # differences in the last bits, as on NVIDIA
```

`mms_poly_amd_gpu.toml` solves on the CPU and twice on the GPU and reports
the difference of each GPU run from the CPU run and whether the two GPU
runs are bitwise equal. Every flow case takes `--backend hip`.

**3. Gate G1 on AMD.** `foehn bench` with the backends `hip-reference`
(the CUDA C reference `g1_reference.cu`, compiled by HIPRTC with
`-ffp-contract=off`) and `hip-rust` (the Rust code objects) compares the
single-source kernels with hand-written ones on the same GPU, as G1 did
on the T4 (D8, D60: each new backend passes a G1-type gate).

```
target/release/foehn bench g1 examples/cases/bench/g1_amd_gpu_10m.toml
```

Status (2026-12-04): built and checked, not yet run on AMD hardware; the
verification table lists `backend.hip` as unverified until the parity runs
of recipe 24 and the G1 gate have run on an AMD GPU. Keys: `run.backend`
(`cpu`, `cuda`, `hip`), `run.ptx`. A build without the `hip` feature, or a
machine without the HIP runtime, stops with a message instead of running
on the CPU.

[↑ back to top](#gpu-runs)

---

<a id="multigrid-setup-check"></a>
## 416. Check the multigrid setup against main: same bits, setup time

A change to the multigrid setup must leave every hierarchy, and so every
result, bit for bit as it was, unless the change says otherwise
(D498). One command builds this checkout and a reference (by default the
commit where the branch leaves `origin/main`) in a worktree below
`target/`, runs the multigrid unit tests, and runs the cavity of 970 k
polyhedra, the cylinder at Re 100 and the laptop heat pipe (60
iterations) with both binaries:

```
python3 tools/check/multigrid_setup_speed.py                  # CPU, any machine
python3 tools/check/multigrid_setup_speed.py --gpu            # also on the NVIDIA GPU
python3 tools/check/multigrid_setup_speed.py --reference v2.2.0 --threads 16
python3 tools/check/multigrid_setup_speed.py --only cylinder  # the builds, then the chosen steps
```

Each case prints the time per cell and iteration and the seconds of
multigrid setup of both binaries, and passes when every output file is
bitwise equal (`tools/check/compare_runs.py --across-versions`) and the
new binary is not slower than the reference by more than 10 %. A run on
one thread and a run on two ranks must give the same bits too. On the GPU
the runs of the two binaries are compared with each other (the GPU keeps
block sums, so it agrees with the CPU to rounding, D31), and the time per
cell is printed against the stage targets of D498. The output of every
step is in `target/multigrid-setup-check/`.

To see the setup time of a single run, read the row "Multigrid setup" of
the run report (since #418 it holds the setups of the energy equation of
a conjugate case too; before, they were booked under "Passive
scalars"); `--threads` now sets the threads of the setup too.

[↑ back to top](#gpu-runs)

---

<a id="multigrid-refresh-check"></a>
## 418. Refresh the multigrid values instead of a full setup, and check it

A run whose matrices keep their pattern can keep the structure of its
multigrid hierarchies and refresh only their values (D498 stage A,
[gallery 418](../gallery/benchmarks.md#multigrid-refresh-a)):

```toml
[solver]
multigrid_refresh = "values"   # the default since #422; "full": bit for bit as 2.2
```

or `--set solver.multigrid_refresh=full` on the command line for the old
behaviour. The run
report's "Multigrid setup" row then has a line "of which refreshes: N of
M setups". It pays most where a hierarchy is set up often: the reduction
multigrid of an energy equation (set up in every outer iteration), the
momentum sweeps of the coupled solver, transient runs that set up the
pressure hierarchy every few steps. Results agree with a full setup to the
solver tolerance, not bit for bit. A restart continues bit for bit: the
restart file keeps the matrix and settings of each slot's last full setup
(on one rank or on ranks; a restart mapped to another cell order rebuilds
the structure).

One command checks it against main:

```
python3 tools/check/multigrid_value_refresh.py                  # CPU, any machine
CUDA_VISIBLE_DEVICES=GPU-... python3 tools/check/multigrid_value_refresh.py --gpu   # also on an NVIDIA GPU (UUID from nvidia-smi -L)
python3 tools/check/multigrid_value_refresh.py --only heat      # the builds, then the chosen steps
```

It builds this checkout and a reference (the commit where the branch
leaves `origin/main`, or `--reference REV`), runs the multigrid unit
tests, and runs the cavity, the cylinder and the laptop heat pipe three
times: the reference, this checkout with `full` (which must give the
reference's bits), and this checkout with `values`. The `values` line
prints the refreshes, the setup seconds, the time per cell and the inner
iterations against the `full` run (at most 25 % more). The heat pipe
then runs to convergence with both settings: the outer iterations must
agree to 10 % and the thermal resistance to 0.5 %. A restart with
`values` must continue bit for bit (a conjugate heated wall and the
cylinder), and a `values` run on one thread must give the bits of the run
on all threads. With `--gpu` the
first step names the GPU that CUDA_VISIBLE_DEVICES selects, and the GPU
lines print the stage A targets of D498. The output of every step is in
`target/multigrid-refresh-check/`.

[↑ back to top](#gpu-runs)

---

<a id="gpu-multigrid-refresh-check"></a>
## 423. Check the multigrid refresh on the GPU: device = host, time per cell

Since #423 the value refresh of a multigrid hierarchy (`[solver]
multigrid_refresh = "values"`, the default) runs on kernel entries that
the CPU runs on the host and a GPU on the device (D498 stage B,
[gallery 423](../gallery/benchmarks.md#gpu-multigrid-refresh)). Nothing
changes in a case file: a run on `--backend cuda` or `hip` refreshes on
the GPU, and the run report says so:

```
  * Multigrid setup            ... s
      of which refreshes: 19 of 20 setups (19 on the device)
```

A full setup (the first one, a new pattern, drifted strong connections)
still runs on the host. To compare, `FOEHNCRAFT_MULTIGRID_REFRESH_ON_HOST=1`
makes a GPU run refresh on the host instead; both give the same bits.

One command checks it against main:

```
python3 tools/check/gpu_multigrid_refresh.py                  # CPU, any machine
CUDA_VISIBLE_DEVICES=GPU-... python3 tools/check/gpu_multigrid_refresh.py --gpu   # also on an NVIDIA GPU (UUID from nvidia-smi -L)
python3 tools/check/gpu_multigrid_refresh.py --only cylinder  # the builds, then the chosen steps
```

It builds the PTX and AMD kernels and runs the R10 checks on them (no
fused multiply-adds, IEEE division), builds this checkout and a reference
(the commit where the branch leaves `origin/main`, or `--reference REV`),
runs the multigrid unit tests, the device-equals-host test and the ranks
test, and runs the cavity, the cylinder and the laptop heat pipe with the
reference and with this checkout: setup seconds, time per cell and inner
iterations (at most 10 % more than the reference). With `--gpu` each case
also runs on the GPU three times: the reference (refresh on the host),
this checkout (every refresh must be counted "on the device") and this
checkout with the refresh on the host, whose files must be the same bit
for bit; the device line prints the stage B target of D498 (RTX 2080:
cavity 200, cylinder 600, heat pipe 1900 ns per cell and iteration). The
heat pipe then runs to convergence (outer iterations within 10 %, thermal
resistance within 0.5 %), a restart must continue bit for bit, and the
cylinder must give the same bits on one and all threads and on one, two
and three ranks. The output of every step is in
`target/gpu-multigrid-refresh-check/`.

[↑ back to top](#gpu-runs)

---

<a id="gpu-sweep"></a>
## 431. Find where a run goes through the host, and sweep every model on CPU and GPU

Every run books the copies between the flow device and the host by the
source file and line that asked for them (GPU plan G0,
[gallery 431](../gallery/benchmarks.md#gpu-sweep)). Nothing changes in a
case file. The run-time table of the log ends with a summary:

```
  * Host transfers             11980 down, 3990 up, 2950.8 MB, 1.20 s
      of which: scalar.rs: 2650.1 MB
```

and `flow.json` has the whole book under `solves[].timings.host_transfers`:
per file the downloads, uploads, bytes down and up, the seconds of the
copies and the same per line (`lines`). The counts and bytes are the same
on the CPU and on a GPU (the same code path), so a CPU run already shows
which model would go through the host in a GPU run; the seconds are those
of the device that ran. To list the lines that copy the most:

```
python3 - <<'PY'
import json
s = json.load(open("out/flow.json"))["solves"][-1]["timings"]["host_transfers"]
rows = [(f"{k}:{l}", (r["bytes_down"] + r["bytes_up"]) / 1e6) for k, f in s.items() for l, r in f["lines"].items()]
for name, mb in sorted(rows, key=lambda x: -x[1])[:10]:
    print(f"{mb:10.1f} MB  {name}")
PY
```

One command runs 32 models on the CPU and on an NVIDIA GPU and compares
them (one rank; select one GPU of several by its UUID from `nvidia-smi -L`):

```
CUDA_VISIBLE_DEVICES=GPU-... python3 tools/check/gpu_sweep.py
python3 tools/check/gpu_sweep.py --cpu-only --no-sizes   # any machine: the transfer map without a GPU
python3 tools/check/gpu_sweep.py --only les,vof          # the builds, then the chosen steps
python3 -m tools.plot.gpu_sweep docs/figures/gallery target/gpu-sweep/sweep_summary.json
```

It builds the PTX kernels (R10 check) and foehn with `cuda`, runs each
model of the audit (the core loop, RANS, LES with its add-ons, energy,
CHT, IF97, porous, heat pipe, coupled radiation, MRF, sliding, swirl,
immersed, all-speed, species, chemistry, VOF, two-fluid, cavitation,
boiling, fog, sprays) shortened to a few hundred iterations or a few dozen
steps, compares the fields of the two runs relative to their range (for
sensitive cases, unconverged or chaotic in the short run, against five
times the noise floor of a third CPU run with one input one bit larger:
`SENSITIVE` in the script), and
gives per model the speed-up, the share of the GPU run spent in copies and
the line that copies the most. Volume of fluid has nine rows (the dam
break, periodic pair, contact angle, k-omega SST, moving mesh, cut body,
dye, sliding mesh, film boiling). Large meshes (among them 970k polyhedra,
CHT 240k, LES 262k, all-speed 262k, VOF 356k) follow unless `--no-sizes`. The table goes
to `target/gpu-sweep/sweep_table.md`, the numbers to
`target/gpu-sweep/sweep_summary.json`.

`--first-runs` takes another list, the models that no GPU had run before
2.4.3: melting, casting, polymers from the slit to the moulding cycle, the
later two-fluid and cavitation kernels, moving structures, a refined
immersed body, superheated steam and more, 55 short cases. It also replays
the motion of an engine mesh and checks the radiation bundles, device
against host. Each case runs three times (CPU, GPU, CPU with one input one
bit larger), and every field is held against its own noise.

```
CUDA_VISIBLE_DEVICES=GPU-... python3 tools/check/gpu_sweep.py --first-runs
```

On an RTX 2080 (2026-12-30, under 20 minutes) CPU and GPU agree to rounding
in 54 of them; the start of a jet with a local time step is printed only (it
differs more than two CPU runs one bit apart). The cases are small, most below 5,000 cells, and there
the GPU is slower than the CPU; above it gains: 1.9 times as fast on 8,000
cells of melting octadecane, 3.4 on 12,120 cells of wax between fins, 3.7
on 19,200 cells of film boiling, 3.2 on 27,600 cells of a mould that
fills.

<a id="gpu-g1a-check"></a>
## 434. Compare the host copies before and after a change

The counts and bytes of the host copies are the same on every device, so
a CPU dry run of the sweep shows what a change saves
([gallery 434](../gallery/benchmarks.md#gpu-g1a)). Keep the summary of
the run before the change, run again, and draw both:

```
python3 tools/check/gpu_sweep.py --cpu-only --no-sizes
cp target/gpu-sweep/sweep_summary.json before.json
# ... the change, then:
python3 tools/check/gpu_sweep.py --cpu-only --no-sizes
python3 -m tools.plot.gpu_sweep docs/figures/gallery target/gpu-sweep/sweep_summary.json --before before.json
```

The chart `gpu_sweep_before_after.png` shows each model whose copies
changed by more than 5 %. The table the sweep prints on a GPU (pasted
into a `.md` file) serves as `--before` too. The fields of each model
before and after can be compared with `tools/check/gpu_same.py`; a change
that only moves copies keeps them bit for bit.

[↑ back to top](#gpu-runs)

<a id="gpu-g1b-check"></a>
## 435. Check the all-speed solver on the GPU: same bits, fewer copies

The all-speed terms of each pressure correction run on the device
([gallery 435](../gallery/benchmarks.md#gpu-g1b)). On a machine with an
NVIDIA GPU, one command builds with CUDA, runs the six all-speed models
of the sweep (wedge, nozzle, Sod, hydrogen-air shock tube, sound burst,
Sajben diffuser) on the CPU and on the GPU, compares the fields and
prints the copies per iteration and the speed-up:

```
python3 tools/check/gpu_sweep.py --only all-speed
```

It ends with `ALL N STEPS PASSED`; the table goes to
`target/gpu-sweep/sweep_table.md`. Without `--no-sizes` it also runs the
two all-speed size rows (cavity at 262k cells, sound burst at 246k) for
the speed-up where the GPU is full.

Without a GPU, the copies before and after a change come from two CPU dry
runs; `--binary` runs a `foehn` built from the commit before:

```
python3 tools/check/gpu_sweep.py --cpu-only --no-sizes --only all-speed --binary /path/to/old/foehn
cp target/gpu-sweep/sweep_summary.json before.json
python3 tools/check/gpu_sweep.py --cpu-only --no-sizes --only all-speed
python3 -m tools.plot.gpu_sweep /tmp/chart target/gpu-sweep/sweep_summary.json --before before.json
```

Runs on several ranks and on moving meshes keep the host loops of the
all-speed terms; their copies do not change.

[↑ back to top](#gpu-runs)

<a id="gpu-g1c-check"></a>
## 438. Compare a GPU run before and after a change on one card

The density refresh of the all-speed solver runs on the device
([gallery 438](../gallery/benchmarks.md#gpu-g1c)). A before/after timing
means something only on one card: on a machine with several GPUs, pick
one by its UUID (`nvidia-smi -L`) for both runs. One command checks out
the commit before the change in a worktree below `target/` (with its own
build folder), runs the sweep there and on the current checkout on the
same GPU, and prints per model the copies, the speed-up and the share of
the copies, before and after:

```
nvidia-smi -L
export CUDA_VISIBLE_DEVICES=GPU-...        # the same card for both runs
python3 tools/check/gpu_before_after.py --before <commit before> --only all-speed
```

For a merged change, the commit before is its parent (`<merge commit>~1`).
It ends with `ALL N STEPS PASSED`; the chart and both tables go to
`target/gpu-before-after/`. Without a GPU, `--cpu-only` gives the copies
of both builds (the counts are those of a GPU run, only the seconds
differ). Runs on several ranks and on moving meshes keep the host loops
of the density refresh.

[↑ back to top](#gpu-runs)

<a id="gpu-g1d-check"></a>
## 440. Check the total-energy source on the GPU: same bits, fewer copies

The face loop of the total-energy source of the all-speed solver runs on
the device ([gallery 440](../gallery/benchmarks.md#gpu-g1d)). Two checks,
on any machine:

```
cargo test --release -p foehncraft-kernels --lib allspeed
cargo test --release -p foehncraft-flow --test flow2 host_transfers
```

The first runs the kernel stages on a two-cell mesh against the hand
values; the second counts the copies of the subsonic all-speed cavity
(below 70 cell fields per outer iteration in 20 iterations: 62.8, 88.0 before G1d). On a machine
with an NVIDIA GPU, one card, the sweep before and after the change
([recipe 438](#gpu-g1c-check)):

```
nvidia-smi -L
export CUDA_VISIBLE_DEVICES=GPU-...        # the same card for both runs
python3 tools/check/gpu_before_after.py --before <merge commit>~1 --only all-speed
```

It ends with `ALL N STEPS PASSED`. A run on several ranks, on a moving
mesh, with conjugate regions or with a real gas keeps the host loop of the
energy source.

[↑ back to top](#gpu-runs)

<a id="gpu-g2-check"></a>
## 442. Check the energy assembly on the GPU: same bits, fewer copies

The refresh of the energy equation keeps the mass flux, the temperature
and the face conductivity on the device when the gas has a c_p and a
conductivity that do not follow the temperature
([gallery 442](../gallery/benchmarks.md#gpu-g2)). On any machine:

```
cargo test --release -p foehncraft-flow --test flow2 host_transfers
```

counts the copies of the subsonic all-speed cavity: its energy module
(`scalar.rs`) copies below 12 cell fields per outer iteration in 20
iterations (about 30 before G2). On a machine with an NVIDIA GPU, one card,
the sweep before and after the change ([recipe 438](#gpu-g1c-check)), with
the energy models as well:

```
nvidia-smi -L
export CUDA_VISIBLE_DEVICES=GPU-...        # the same card for both runs
python3 tools/check/gpu_before_after.py --before <merge commit>~1 --only all-speed,energy
```

It ends with `ALL N STEPS PASSED`; without matplotlib the chart step prints
`SKIP` and the numbers are in the two tables. A run on several ranks, with
conjugate regions, porous matrices, a species mixture, a real gas,
convection walls or properties that follow T keeps the host loop of the
energy assembly.

[↑ back to top](#gpu-runs)

---

<a id="gpu-multigrid-staged-check"></a>
## 448. Check the multigrid full setup on the GPU: before and after, device = host

Since #448 a full multigrid setup on `--backend cuda` or `hip` runs
staged (D498 stage C,
[gallery 448](../gallery/benchmarks.md#gpu-multigrid-staged)): the host
finds the structure of each level, the device computes its values, and a
refresh that drifts on a coarse level rebuilds only the levels below it.
Nothing changes in a case file or on the CPU. Two environment variables
switch it for a comparison:

| Variable | Effect on a GPU run |
|---|---|
| `FOEHNCRAFT_MULTIGRID_SETUP_ON_HOST=1` | full setups on the host as in stage B (no partial rebuilds) |
| `FOEHNCRAFT_MULTIGRID_REFRESH_ON_HOST=1` | the same staged setups and refreshes, run by the host loops: same bits as the device |

The run report gives the setup seconds per equation (the same numbers are
in `flow.json` under `timings.multigrid_slots`).

The whole check, on a Linux machine with an NVIDIA GPU (on several GPUs
pick one by its UUID):

```
nvidia-smi -L
export CUDA_VISIBLE_DEVICES=GPU-...        # the same card for every run
python3 tools/check/gpu_multigrid_staged.py --gpu
```

Without a GPU of your own: open
[`tools/notebooks/gpu_multigrid_staged_colab.ipynb`](https://colab.research.google.com/github/chiefenne/Foehncraft/blob/main/tools/notebooks/gpu_multigrid_staged_colab.ipynb)
in Google Colab, choose a T4 runtime and run all cells (about 60 to 90
minutes); it runs the check with `--gpu --no-cpu` (`--no-cpu` leaves out
the CPU runs of the three cases).

It builds the kernels (R10), this checkout and the commit where the branch
leaves main, runs the multigrid tests, then the cavity, the cylinder and
the heat pipe (60 iterations) on the CPU (cylinder and heat pipe must be
bit for bit those of main) and four times on the GPU: before (main),
after (staged), stage B setups in this binary, and the staged setups by
the host loops, which must give the files of the device run bit for bit.
The "after" line prints the setup seconds and ns per cell before and
after, the inner iterations (at most 10 % more), the setup per equation
and the targets. The heat pipe also runs to convergence (outer iterations
within 10 %, thermal resistance within 0.5 %), two restarts on the GPU
must continue bit for bit, and with Nsight Systems installed (`nsys`) the
heat pipe runs once under it for stage D (summary in
`target/gpu-multigrid-staged-check/nsys/`, otherwise noted `SKIP`). It
ends with `ALL N STEPS PASSED`; `--only WORDS` reruns chosen steps.

<a id="gpu-heat-pipe-loops-check"></a>
## 464. Check the host loops of a heat pipe on the GPU: before and after

Since #464 a heat pipe (and any case with a porous wick, several regions
or the coupled solver) copies less between host and GPU
([gallery 464](../gallery/benchmarks.md#gpu-heat-pipe-loops)). Nothing
changes in a case file, and the results are the same bit for bit. To see
what a run of yours still copies, look at "Host transfers" in the run-time
table or at `timings.host_transfers` in `flow.json`, by source file and
line.

The check, on a Linux machine with an NVIDIA GPU (on several GPUs pick one
by its UUID):

```
nvidia-smi -L
export CUDA_VISIBLE_DEVICES=GPU-...        # the same card for every run
python3 tools/check/gpu_heat_pipe_loops.py --gpu
```

Without a GPU of your own: open
[`tools/notebooks/gpu_heat_pipe_loops_colab.ipynb`](https://colab.research.google.com/github/chiefenne/Foehncraft/blob/main/tools/notebooks/gpu_heat_pipe_loops_colab.ipynb)
in Google Colab, choose a T4 runtime and run all cells.

It builds the kernels (R10), this checkout and the commit before stage D,
runs the kernel tests, then the laptop heat pipe for 60 iterations with
both builds on the CPU and on the GPU: on each device the two must give the
same files bit for bit. The "after" line prints ns per cell and iteration,
the seconds of the whole run and the copies per iteration, before and
after. On the GPU the heat pipe also runs to convergence with both builds
(same outer iterations). `--no-cpu` leaves out the CPU runs, `--only
WORDS` reruns chosen steps, `--reference REV` compares with another commit.
It ends with `ALL N STEPS PASSED`.

<a id="gpu-g9-check"></a>
## 444. Run a porous matrix of its own temperature or a turned periodic pair on the GPU

A porous region whose matrix has a temperature of its own (`porosity`,
`solid` and an exchange in `[regions.<name>.porous]`) and a turned
periodic pair (`rotation_angle` on a periodic boundary, the sides of a
sector) run on a GPU backend since GPU plan G9
([gallery 444](../gallery/benchmarks.md#gpu-g9)). Nothing changes in the
case file but the backend:

```
foehn flow examples/cases/flow/porous_storage_charge.toml --backend cuda --out output/store_gpu
foehn flow examples/cases/flow/taylor_couette_sector.toml --backend cuda --out output/sector_gpu
```

Both are hybrids: the device assembles the rows, the host solves the
extended gas and matrix system (or the three velocity components of the
sector in one system) and writes the solution back, once per outer
iteration; `Host transfers` in the run-time table of `flow.log` shows the
copies by source file. On one rank only; ranks stay refused.

The check on any machine (builds foehn with the `cuda` feature, runs the
tests and asks foehn for the GPU on every case) and on a machine with an
NVIDIA GPU (five cases on the CPU and the GPU, every cell field within
1e-3 of its range, and two larger cases timed):

```
python3 tools/check/gpu_niche_g9.py
python3 tools/check/gpu_niche_g9.py --gpu
```

Each ends with `ALL N STEPS PASSED`; a failed step names its log below
`target/gpu-niche-g9-check/`.

[↑ back to top](#gpu-runs)

<a id="gpu-g5-emission-check"></a>
## 457. Compare the emission of the radiation bundles on the device and on the host

With a device (`[radiation] device`, [recipe 447](#gpu-g5-check)) the
bundles of a radiation call are emitted on the device: a launch sends the
records of its emitters and the kernel emits and moves their bundles
([gallery 457](../gallery/benchmarks.md#gpu-g5-emission)). To time a run
against the emission on the host, set `FOEHN_HOST_EMISSION=1`; the bits of
the run do not change:

```
target/release/foehn flow examples/cases/flow/cht_flue_gas_channel_wsgg.toml --backend cuda --out a
FOEHN_HOST_EMISSION=1 target/release/foehn flow examples/cases/flow/cht_flue_gas_channel_wsgg.toml --backend cuda --out b
```

Compare `radiation.seconds`, `radiation.device.seconds` and
`radiation.device.bytes_up` of the two `result.json` files: the difference
of the first two is the host part of the calls.

The check of recipe 447 does this for every case (the step
`device, emitted on host`), asks for the same bits of all three runs and
prints the calls with the bundles emitted on the host and their megabytes
beside those of the device; `--no-host-emission` leaves the run out. On the
two large meshes of a GPU run the calls must not be slower than with the
bundles emitted on the host.

<a id="gpu-g5-check"></a>
## 447. Run coupled radiation on the GPU, and check it: same bits, time of the calls

A flow case with `[radiation]` moves its Monte Carlo bundles on the GPU of
the flow ([gallery 447](../gallery/benchmarks.md#gpu-g5)); nothing in the
case file changes:

```
target/release/foehn flow examples/cases/flow/cht_flue_gas_channel_wsgg.toml --backend cuda
```

`[radiation] device` chooses where the bundles move: `auto` (the default)
follows `[run] backend`, `cpu` keeps them on the CPU threads beside a GPU
flow, `cpu-device-path` runs the data path of the GPU on the CPU threads.
Every choice gives the same bits, so two runs can be compared file by
file. `result.json` → `radiation.device` gives the name of the device, its
launches and bundles, its `seconds` (part of `radiation.seconds`; the rest
is the host part of the calls) and `bytes_up`, `bytes_down`.

The check, one command. On any machine (a dry run: the device data path on
the CPU threads, no speed judged):

```
python3 tools/check/gpu_radiation.py --cpu-only --no-sizes
```

On Google Colab (a free T4 will do): open
`tools/notebooks/radiation_coupled_colab.ipynb`, choose a GPU runtime and
**Run all**. It runs the seven cases and then the two large meshes, which take
hours, and a free machine can be reset before they finish; `SIZES = False` in
its first code cell leaves them out.

On a machine with an NVIDIA GPU:

```
nvidia-smi -L
export CUDA_VISIBLE_DEVICES=GPU-...        # one card
python3 tools/check/gpu_radiation.py
```

It builds the kernels and foehn, runs the tests of the feature, then runs
seven cases (grey walls with a periodic gap, WSGG, an FSCK table, the
controlled march of the honeycomb, the walls of the mesh, local WSGG with
species, the scattering fog) and two meshes of about 260 000 cells with
one million bundles per call, each four times: on the CPU, on the GPU
with the bundles on the CPU threads (what a GPU run did before), on the
GPU with the bundles on the device, and the same with the bundles emitted
on the host ([recipe 457](#gpu-g5-emission-check)). Per case it prints

- `same bits`: the GPU runs agree in every bit of every cell field,
  in the iterations and in the radiation numbers (the gate);
- `calls`: the seconds of the radiation calls on the threads and on the
  device, the speed-up, the share of a call that is the device and the
  megabytes copied per call; on the two large meshes the calls must not be
  slower on the device.

On an RTX 2080 the whole check takes about 40 minutes, 11 of them the Rust
tests, and ends with 62 steps passed. There the device is 2.6 to 3.3x faster
than the threads on the large meshes and mostly slower on the small ones
([gallery 447](../gallery/benchmarks.md#gpu-g5)): for a small mesh set
`[radiation] device = "cpu"`, the bits are the same.

It ends with `ALL N STEPS PASSED`; the table is in
`target/gpu-radiation/radiation_table.md`, and
`python3 -m tools.plot.gpu_radiation OUT target/gpu-radiation/radiation_summary.json`
draws the chart of the gallery entry. `--only WORDS` runs chosen steps,
`--no-tests` leaves the Rust tests out. The CPU run and a GPU run of these
cases differ by more than rounding (one bundle more or less of an emitter
changes the sample), so that difference is of the size of the Monte Carlo
noise and only printed.

[↑ back to top](#gpu-runs)

<a id="gpu-g3-check"></a>
## 446. Check a moving mesh on the GPU: same bits, fewer copies, no kernel reload

On a deforming mesh (pistons, engine bundles, the relief valve) the
all-speed terms of the pressure correction, the energy source and the
density refresh run on the device as on a mesh at rest, and a GPU loads its
kernel module once per run instead of in every step
([gallery 446](../gallery/benchmarks.md#gpu-g3)). On any machine:

```
cargo test --release -p foehncraft-flow --test flow2 host_transfers
```

counts the copies of the all-speed piston: its all-speed files
(`compressible*.rs`) copy below 70 cell fields per outer iteration in 30
steps (128.0 before G3, 45.1 after). On a machine with an NVIDIA GPU, one
card, the sweep before and after the change ([recipe 438](#gpu-g1c-check))
with the moving-mesh rows and the 250k moving piston:

```
nvidia-smi -L
export CUDA_VISIBLE_DEVICES=GPU-...        # the same card for both runs
python3 tools/check/gpu_before_after.py --before <merge commit>~1 --only moving
```

It ends with `ALL N STEPS PASSED`; without matplotlib the chart step prints
`SKIP` and the numbers are in the two tables. The relief valve line prints
its CPU-GPU difference without a limit (the plate's path is sensitive to
rounding, [gallery 430](../gallery/moving-solids.md#relief-valve-gpu)). A
moving mesh on several ranks keeps the host loops of the all-speed terms.

[↑ back to top](#gpu-runs)

<a id="gpu-g6-check"></a>
## 449. Check the LES add-ons on the GPU: same bits, fewer copies

The shear-layer-adapted length and the shielded blend of the hybrid
RANS-LES models, the fluctuations of a synthetic inflow and the wall model
of an LES run as kernel entries on the device
([gallery 449](../gallery/benchmarks.md#gpu-g6)). On any machine:

```
cargo test --release -p foehncraft-flow --test flow2 host_transfers
```

counts the copies of four short runs: the wall model of the channel at
Re_τ 1000 (its modules copy below 3 cell fields per step in 20 steps, 22.3
before; with the time filter and TSSC too), the heated channel (energy
module below 40, 69.2 before), the shielded σ blend with Δ_SLA (hybrid
module below 5 in 10 steps, 74.3 before) and the synthetic inflow (below
0.2). The kernels themselves have unit tests against hand values:

```
cargo test -p foehncraft-kernels les
```

On a machine with an NVIDIA GPU, one card, the LES rows of the sweep before
and after the change ([recipe 438](#gpu-g1c-check)):

```
nvidia-smi -L
export CUDA_VISIBLE_DEVICES=GPU-...        # the same card for both runs
python3 tools/check/gpu_before_after.py --before <merge commit>~1 --only les: --no-sizes
```

It ends with `ALL N STEPS PASSED`. Both sweeps run the rows of the sweep
script of the current checkout (rows such as `les_channel_iddes_re1000@ddes-sla`
are a case with other settings, so the commit before has them too). The
wall model on several ranks, TSSC on a mesh where two wall columns share a
cell, the first update of a synthetic inflow and a deforming mesh keep the
host loop.

[↑ back to top](#gpu-runs)

<a id="gpu-g7-check"></a>
## 445. Run stiff chemistry on the GPU: all-speed reactors and balanced splitting

A stiff reactor of the all-speed form and balanced splitting run on a GPU
since GPU plan G7 ([gallery 445](../gallery/benchmarks.md#gpu-g7)); set
the backend as for any case:

```
python3 gpu/ptx-kernels/build.py
cargo build --release -p foehncraft-cli --features cuda
target/release/foehn flow examples/cases/flow/flame_hydrogen_air_phi04_konnov.toml --backend cuda
```

The reactors give the bits of the CPU threads; the flow of a GPU keeps its
block sums, so a whole run agrees with the CPU to rounding. On any machine
the check runs the kernel test, the case checks and asks for the GPU with
the four cases that were refused before; on a machine with an NVIDIA GPU
it runs the example `chemistry_gpu` (8 rows bitwise) and the cases on CPU
and GPU:

```
python3 tools/check/chemistry_gpu.py          # any machine
python3 tools/check/chemistry_gpu.py --gpu    # gryz01
```

Both end with `ALL N STEPS PASSED`. In the all-speed cases a
field dominated by rounding (the heat release at equilibrium, the chemical
time of cells that hardly react) is judged against the difference of two CPU
runs with a start temperature 10⁻¹³ apart, within 5 times. For cases of a
few thousand cells or fewer the CPU threads are faster than the GPU. `interaction = "table"`, `"edm"` and
`"flame-speed"` have no stiff integration and run on the CPU threads beside
a GPU flow, as before.

[↑ back to top](#gpu-runs)

<a id="gpu-g8-check"></a>
## 451. Check a spray run on the GPU: same bits, fewer copies, the host share of the parcels

The parcels of a spray are tracked on the host on every backend; the gas
they see and the sources they leave cross between the device and the host
([gallery 451](../gallery/benchmarks.md#gpu-g8)). The run-time table of a
run with `[spray]` (`foehn log`, or `timings.spray` in `flow.json`) has
four rows for it: gas for the parcels, parcel passes (host), sources and
lag, closing step and output. On any machine:

```
cargo test --release -p foehncraft-flow --test flow2 host_transfers
```

counts the copies of the two-way jet (`spray_two_way`, 20 steps): below
150 cell fields per step over all files (about 470 before; 100 measured),
below 60 from the spray module (38 measured). The spray models of the
sweep as a dry run:

```
python3 tools/check/gpu_sweep.py --cpu-only --no-sizes --only sprays
```

On a machine with an NVIDIA GPU, one card, the sweep before and after the
change ([recipe 438](#gpu-g1c-check)), with the two sizes (288k and 205k
cells):

```
nvidia-smi -L
export CUDA_VISIBLE_DEVICES=GPU-...        # the same card for both runs
python3 tools/check/gpu_before_after.py --before <merge commit>~1 --only sprays
```

It ends with `ALL N STEPS PASSED`. Each GPU line of a spray model and a
second table give the share of the run spent in the parcel passes on the
host: the part of a spray run the GPU does not speed up. The "before"
sweep runs with the sweep script of the current checkout, so models added
to the sweep later are measured before the change too. Evaporating sprays
still copy several hundred fields per step through the mixture properties
of the species and energy equations, as every run with species does.

[↑ back to top](#gpu-runs)

<a id="gpu-g8-parcels-check"></a>

## 455. Check the parcel kernel of a spray: same bits as the host tracker, the parcels on the device

The host tracks the parcels of a spray. With `[spray] tracker = "kernel"`
those of a spray with sphere drag, without breakup, wet solids or datum
surfaces, are tracked by a single-source
kernel that runs as an entry of the flow device
([gallery 455](../gallery/benchmarks.md#gpu-g8-parcels)); every other
spray, and every parcel the kernel gives back, takes the tracker of the
host. The kernel is slower than the host tracker on the GPU measured
([gallery 461](../gallery/benchmarks.md#gpu-g8-evaporation-gpu)). Whether
a run used it is in its run-time table (`foehn log`) and in
`timings.spray` of `flow.json`:

```
parcel tracks by the kernel: 87840 of 87840 (87840 on the flow device)
```

`tracks` counts a parcel in a pass, `kernel_tracks` those the kernel
followed, `device_tracks` those that ran as an entry of the flow device
(the gas stayed there). The fields are the same bit for bit with either
tracker.

The kernel against the host tracker, parcel by parcel (hexahedral,
tetrahedral and polyhedral cells, one-way and two-way, with and without
heat exchange; no bit may differ):

```
cargo test --release -p foehncraft-particles --test kernel_tracker -- --nocapture
```

The copies and the device tracks of a one-way and a two-way spray:

```
cargo test --release -p foehncraft-flow --test flow2 host_transfers
```

The spray models of the sweep as a dry run on any machine; the second
table has the share of parcel tracks on the device per model (0 except in the kernel row, since the host
tracks by default):

```
python3 tools/check/gpu_sweep.py --cpu-only --no-sizes --only sprays
```

On a machine with an NVIDIA GPU, one card, before and after the change
with the two spray sizes ([recipe 438](#gpu-g1c-check)):

```
nvidia-smi -L
export CUDA_VISIBLE_DEVICES=GPU-...        # the same card for both runs
python3 tools/check/gpu_before_after.py --before <merge commit>~1 --only sprays
```

It ends with `ALL N STEPS PASSED`. A row whose parcels moved to the
device sends packed parcel results where gas fields came to the host
before; on a small mesh with many parcels these can be more numbers, so
such a row passes when its copies are fewer or take no larger share of
the run.

[↑ back to top](#gpu-runs)

<a id="gpu-g8-dispersion-check"></a>

## 460. Check the dispersion of the parcels in the kernel: same bits, the eddies on the device

A spray with `dispersion = "eddy-lifetime"` and sphere drag (no
evaporation, breakup, wet solids or datum surfaces) is tracked by the
kernel on the flow device, eddies included
([gallery 460](../gallery/benchmarks.md#gpu-g8-dispersion)). The run-time
table of `spray_dispersion` shows it:

```
foehn flow examples/cases/flow/spray_dispersion.toml --set time.steps=60 \
  --set 'spray.tracker="kernel"'
parcel tracks by the kernel: 56742 of 56742 (56742 on the flow device)
```

The host draws the normal numbers of the eddies and sends them with the
parcels, so the fields are those of the host tracker bit for bit; compare
with a run without that `--set` (the host tracker)
(`python3 -m tools.check.compare_runs A B`).

The kernel against the host tracker, parcel by parcel, with and without
dispersion (the last line counts the tracks, the eddies and the eddies
held at the limit of a pass):

```
cargo test --release -p foehncraft-particles --test kernel_tracker -- --nocapture
```

The copies and the device tracks of the dispersion case (its third
part):

```
cargo test --release -p foehncraft-flow --test flow2 host_transfers
```

The dispersion rows of the sweep as a dry run on any machine (the model
at 4500 cells and the size row at 162k cells):

```
python3 tools/check/gpu_sweep.py --cpu-only --only dispersion
```

On a machine with an NVIDIA GPU, one card, before and after
([recipe 455](#gpu-g8-parcels-check)):

```
nvidia-smi -L
export CUDA_VISIBLE_DEVICES=GPU-...        # the same card for both runs
python3 tools/check/gpu_before_after.py --before <merge commit>~1 --only sprays
```

[↑ back to top](#gpu-runs)

<a id="gpu-g8-evaporation-check"></a>

## 461. Check evaporating drops in the parcel kernel: same bits, the tracks on the device

A spray with `[spray.evaporation]` and sphere drag is tracked by the
kernel on the flow device, the heat and mass exchange of its drops
included ([gallery 461](../gallery/benchmarks.md#gpu-g8-evaporation)):
water or a library liquid, both evaporation models, the film by the 1/3
rule with at most six carrier gases. The Peng-Robinson surface, the
real-fluid film, breakup, wet solids and datum surfaces keep the tracker
of the host. The run-time table shows where the parcels ran:

```
foehn flow examples/cases/flow/spray_evaporation.toml --set time.steps=60 \
  --set 'spray.tracker="kernel"'
parcel tracks by the kernel: 94584 of 94584 (94584 on the flow device)
```

The fields are those of the host tracker bit for bit; compare with a run without that `--set` (the host tracker)
(`python3 -m tools.check.compare_runs A B`).

The kernel against the host tracker, parcel by parcel: drops that
evaporate, vanish and take up vapour, in one go and in rounds that start
with room for two records (the parcels go on where a round ended; the
last line counts the passes and their rounds):

```
cargo test --release -p foehncraft-particles --test kernel_tracker -- --nocapture
```

The device tracks of the evaporation case and the copies of its spray
module (the fourth part of the test):

```
cargo test --release -p foehncraft-flow --test flow2 host_transfers
```

The evaporation rows of the sweep as a dry run on any machine (two
models at 2000 cells and the size row at 162k cells; the copies fall on
the large mesh and rise on the small ones, where the packed parcels
outweigh the gas fields):

```
python3 tools/check/gpu_sweep.py --cpu-only --only evaporation
```

On a machine with an NVIDIA GPU, one card, before and after
([recipe 455](#gpu-g8-parcels-check)):

```
nvidia-smi -L
export CUDA_VISIBLE_DEVICES=GPU-...        # the same card for both runs
python3 tools/check/gpu_before_after.py --before <merge commit>~1 --only sprays
```

[↑ back to top](#gpu-runs)
