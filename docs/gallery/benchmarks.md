# Kernel benchmarks and GPU runs

Part of the [Example gallery](../gallery.md): gate G1 on CPUs and GPUs, on box, polyhedral and tetrahedral meshes, and the flow loop on a GPU.

| # | Example | Stage | Feature |
|---|---|---|---|
| 1 | [Kernel benchmark G1 on the CPU](#g1-cpu) | 0 | gate G1, reproducible kernels |
| 2 | [Kernel benchmark G1 on a Tesla T4](#g1-gpu) | 0 | gate G1, single-source Rust on the GPU |
| 7 | [G1 on polyhedral and tetrahedral meshes](#g1-stage1) | 1 | G1 rerun on stage-1 meshes, natural and shuffled order |
| 16 | [The flow loop on a GPU](#gpu-flow) | 5 | single-source flow kernels, CPU = GPU bitwise, time per cell on a Tesla T4 |
| 393b | [The benchmark suite and its results table](#bench-suite) | 7 | whole-solver timing on a size ladder, check value, results from many machines |
| 416 | [A faster multigrid setup with the same bits](#multigrid-setup-a0) | 22 | host setup in parallel, hierarchy bit for bit that of 2.2.0, step A0 towards the setup on the GPU |
| 418 | [Keep the structure, refresh the values: multigrid setup stage A](#multigrid-refresh-a) | 22 | `[solver] multigrid_refresh = "values"`: aggregates, splitting and product patterns kept, values recomputed; the default since #422 |
| 423 | [The multigrid refresh on kernel entries: the matrix stays on the GPU](#gpu-multigrid-refresh) | 22 | the value refresh as single-source kernels on CPU, CUDA and HIP; device refresh = host refresh bit for bit, step B towards the setup on the GPU |
| 431 | [Where a GPU run goes through the host: the parity and profile sweep](#gpu-sweep) | GPU plan G0 | host transfers booked by source line in every run; 32 models on CPU and GPU in one check |
| 434 | [Fewer host copies: gather on the device, one state copy per step](#gpu-g1a) | GPU plan G1a | the first fixes from the sweep: up to 4x fewer copies, results bit for bit the same |
| 435 | [The all-speed pressure terms on the device](#gpu-g1b) | GPU plan G1b | rows, compressibility fluxes, outflow and shock terms of each pressure correction as kernel entries: 11 to 28 % fewer copies, results bit for bit the same |
| 438 | [The all-speed density refresh on the device](#gpu-g1c) | GPU plan G1c | boundary temperature and Mach test of the face density on the device, pressure once per refresh, shock coefficients added on the device: 7 to 31 % fewer copies, results bit for bit the same |
| 440 | [The all-speed total-energy source on the device](#gpu-g1d) | GPU plan G1d | kinetic energy, its reconstruction, viscous work and their sum per cell as one kernel entry: 3 to 30 % fewer copies, results bit for bit the same |
| 442 | [The energy assembly on the device](#gpu-g2) | GPU plan G2 | ṁ c_p and μ c_p as device products, the face conductivity kept on the device: 5 to 51 % fewer copies, results bit for bit the same |
| 448 | [The multigrid full setup on the GPU, kept structure](#gpu-multigrid-staged) | 22 | the host finds the structure of each level, the device computes its values; partial rebuilds below a drifted level; the CPU keeps the bits of main |
| 464 | [The host loops of the heat pipe on the device](#gpu-heat-pipe-loops) | 22 | wick sink and matrix checks as kernels, interfaces copy their own cells and faces: 151 to 67 MB per iteration, results bit for bit the same; stage D of the multigrid setup plan |
| 457 | [Bundles emitted on the device](#gpu-g5-emission) | GPU plan G5 | a radiation launch sends the records of its emitters (40 bytes each) and the device emits and moves their bundles; the host part of a call drops from 4 to 24 % to 0 to 6 %, the upload per call from 2 to 42 MB to 0 to 4 MB (CPU dry run) |
| 444 | [A porous matrix of its own temperature and turned periodic pairs on the GPU](#gpu-g9) | GPU plan G9 | two refusals lifted (POR002, BC030): both run as hybrids, the host solve reads its rows from the device |
| 447 | [Coupled radiation on the device](#gpu-g5) | GPU plan G5 | the Monte Carlo bundles of every radiation call of a flow on the GPU of the flow, scattering particles included; `[radiation] device`, `result.json` `radiation.device`; results bit for bit the same, calls 2.6 to 3.3x faster on 256 000 cells on an RTX 2080 |
| 446 | [Moving meshes on the device: the all-speed terms and no kernel reload](#gpu-g3) | GPU plan G3 | the all-speed device path on a deforming mesh with the relative flux formed on the device, the kernel module loaded once per run: 8 to 59 % fewer copies on moving meshes, results bit for bit the same |
| 449 | [The LES add-ons on the device](#gpu-g6) | GPU plan G6 | hybrid length and blend, synthetic inflow and wall model as kernel entries, the thermal wall model by gather and scatter: wall model 50.5 to 29.6 fields per step, shielded σ 112.4 to 42.2, results bit for bit the same |
| 445 | [The chemistry of the cells on the GPU: a pressure and a forcing per cell](#gpu-g7) | GPU plan G7 | the stiff reactor of the all-speed form and balanced splitting run on the GPU (CMP001 and CHM003 lifted), one kernel body with the CPU; the flamelet table stays on the host by measurement |
| 451 | [The copies of a spray run: gas for the parcels, values at spray cells](#gpu-g8) | GPU plan G8 | the parcel passes take velocity, gradients and turbulence only, lag and closing step gather the spray cells, the source rows are scattered: 44 to 79 % fewer copies, results bit for bit the same; the share of a run spent in the parcel passes in the run-time table |
| 460 | [Turbulent dispersion of the parcels in the kernel on the flow device](#gpu-g8-dispersion) | GPU plan G8 | the eddies of the eddy-lifetime dispersion are entered in the tracking kernel from k and ω on the device, with normal numbers the host draws: a dispersed spray tracks all its parcels on the flow device, 162k-cell duct 87 to 63 copied fields per step, results bit for bit the same |
| 461 | [Evaporating drops in the parcel kernel on the flow device](#gpu-g8-evaporation) | GPU plan G8 | the d² law, the film by the 1/3 rule and the vapour records of evaporating and condensing drops run in the tracking kernel: all parcel tracks of four evaporating sprays on the flow device, bit for bit the same; a parcel that runs out of room goes on where it stood; 162k-cell duct 1147 to 1063 copied fields per step |
| 490 | [The volume of fluid on a GPU](#vof-gpu) | 38 | nine VOF models on an RTX 2080: 2.2 to 5.9 times the CPU; a solver fault on wedges that made two of them differ, found and fixed |
| 493 | [Host work of a time step on all threads, fewer copies of a VOF step](#host-work-threads) | 38 | the energy balance and the forces of a time step ran on one thread; on four threads they take 42 % less time; a VOF step copies 15 to 28 % less; 356,400 cells on an RTX 2080: 17 % less time per step; results bit for bit the same |
| 455 | [The parcels of a spray tracked by a kernel on the flow device](#gpu-g8-parcels) | GPU plan G8 | the parcel passes of sprays with sphere drag and heat exchange run as a kernel entry where the gas is: no gas field comes to the host for them, a one-way step builds no host state; 288k-cell jet 109 to 73 copied fields per step, results bit for bit the same |

---

<a id="g1-cpu"></a>
## 1. Kernel benchmark G1 on the CPU

<img src="../figures/gallery/g1_cpu_10m.svg" alt="G1 effective bandwidth of the four kernels on 10 million cells" width="720" height="400">

The four kernels that dominate a finite-volume solver — face flux, cell
gather and the sparse matrix-vector product in CSR and SELL-C-σ form — on a
periodic box of 10 million hexahedra in face-based form. The single-source
kernel bodies (`cpu-threads`) run as fast as hand-written Rust loops
(`cpu-native`) and give bitwise the same results as the single-thread run
(`cpu-serial`), for any number of threads. The bars are effective bandwidth:
bytes that must move over the median time. Procedure, numbers and reading:
[G1](../benchmarks/g1.md).

| | |
|---|---|
| Mesh | periodic box 215 × 215 × 216 = 9 984 600 cells, 29 953 800 faces, natural numbering |
| Machine | chart: Intel Xeon @ 2.10 GHz, 4 virtual cores (shared cloud machine); the verdict run on a quiet i9-9900K is in [G1](../benchmarks/g1.md#cpu-verdict-imac-i9-9900k-2026-11-14) |
| Case file | `bench/g1_cpu_10m.toml` |

```
cargo build --release -p foehncraft-cli
target/release/foehn bench g1 examples/cases/bench/g1_cpu_10m.toml
# picture: output/g1_cpu_10m/g1.svg, numbers: g1.md and g1.json
```

The same run with a randomly numbered mesh (`bench/g1_cpu_10m_shuffled.toml`)
shows what a badly ordered mesh costs: three to five times less bandwidth.

<img src="../figures/gallery/g1_cpu_10m_shuffled.svg" alt="G1 with shuffled cell numbering" width="720" height="400">

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

---

<a id="g1-gpu"></a>
## 2. Kernel benchmark G1 on a Tesla T4

<img src="../figures/gallery/g1_gpu_t4_10m.svg" alt="G1 effective bandwidth on a Tesla T4, 10 million cells" width="720" height="400">

The same four kernels on a Tesla T4 (Google Colab, free tier). Blue: the
hand-written CUDA C kernels; orange: the single-source Rust kernels compiled
to PTX. Both reach 220–255 GB/s of the T4's 320 GB/s, the Rust kernels are
within 1.0 % of the CUDA C kernels (gate limit: 10 %), and all results are
bitwise equal to the CPU. The two short bars per group are the CPU backends
of the Colab machine (2 virtual cores). Reading and limits:
[G1](../benchmarks/g1.md#gpu-verdict-tesla-t4-google-colab-2026-11-14).

| | |
|---|---|
| Mesh | periodic box 215 × 215 × 216 = 9 984 600 cells, natural numbering |
| Machine | Tesla T4 (sm_75, 16 GB), Intel Xeon @ 2.00 GHz, 2 threads |
| Case file | `bench/g1_gpu_10m.toml` |

```
python3 -m tools.bench.g1_cloud      # on any Linux machine with an NVIDIA GPU of compute capability 7.0+
# or open tools/notebooks/g1_colab.ipynb in Google Colab (recipe 3)
```

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

---

<a id="g1-stage1"></a>
## 7. G1 on polyhedral and tetrahedral meshes

<img src="../figures/gallery/g1_cpu_poly_2m.svg" alt="G1 on 2 million polyhedra, natural order" width="720" height="400">

The G1 kernels rerun on the stage-1 meshes, as D8 asks: 2 million
polyhedra (14 faces per interior cell, uneven rows) in the generator's
order and shuffled, and 2 million tetrahedra. All results are bitwise
equal between the backends. On this shared 4-core cloud machine the
single-source bodies beat the hand-written loops on cell gather (by 25 to
40 %), tie on SpMV-CSR and lose 4 to 30 % on face flux, where one kernel
call takes only 2 to 10 ms; the same gap appears on a 2 million periodic
box, so it is a small-kernel effect, not a polyhedral one. The verdict
needs a quiet machine (recipe 10); the numbers are in
[G1](../benchmarks/g1.md#stage-1-rerun-polyhedral-and-tetrahedral-meshes-2026-11-14).

<img src="../figures/gallery/g1_cpu_poly_2m_shuffled.svg" alt="G1 on 2 million polyhedra, shuffled order" width="720" height="400">

A shuffled polyhedral mesh costs a factor 3 to 4 in bandwidth: the reason
the mesh is renumbered by reverse Cuthill-McKee on input (example 6).

<img src="../figures/gallery/g1_cpu_tet_2m.svg" alt="G1 on 2 million tetrahedra" width="720" height="400">

| | |
|---|---|
| Meshes | poly 2 048 383 cells, 14 145 894 faces; tet 1 999 620 cells |
| Machine | Intel Xeon @ 2.30 GHz, 4 virtual cores (shared cloud machine) |
| Case files | `bench/g1_cpu_poly_2m.toml`, `bench/g1_cpu_poly_2m_shuffled.toml`, `bench/g1_cpu_tet_2m.toml`, `bench/g1_gpu_poly_4m.toml` |

```
target/release/foehn bench g1 examples/cases/bench/g1_cpu_poly_2m.toml
target/release/foehn bench g1 examples/cases/bench/g1_cpu_poly_2m_shuffled.toml
target/release/foehn bench g1 examples/cases/bench/g1_cpu_tet_2m.toml
```

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

---

<a id="gpu-flow"></a>
## 16. The flow loop on a GPU

<img src="../figures/gallery/gpu_flow_times.svg" alt="Time per cell and iteration (or step) of eight flow cases, CPU against a Tesla T4" width="760" height="488">

The same flow cases run on the CPU and on an NVIDIA GPU
(`run.backend = "cuda"`). The operations of the flow loop are written once
in Rust and run as CPU loops and as PTX; fields, matrices and old time
levels stay in GPU memory, and the pressure and momentum solves run on the
GPU backend. On a free Colab Tesla T4 (sm_75) against the two CPU threads
of the VM, **all eight cases give bitwise the same fields, residual
histories, forces, reports and restart files** (D31: gather-based
assembly, no fused multiply-adds, no atomics, fixed reduction tree).

| Case | Cells | CPU ns/cell | GPU ns/cell | CPU s | GPU s |
|---|---:|---:|---:|---:|---:|
| couette_poly | 153 | 12 358 | 20 594 | 0.2 | 1.5 |
| poiseuille_mixed | 12 288 | 2 925 | 855 | 43.1 | 15.3 |
| cavity_re100 | 4 096 | 4 011 | 1 389 | 7.3 | 2.9 |
| cavity_re100_poly3d | 5 445 | 5 848 | 1 559 | 6.4 | 2.3 |
| cavity_re100_transient | 4 096 | 14 085 | 6 140 | 28.9 | 13.0 |
| taylor_green_cn | 4 096 | 8 678 | 2 621 | 46.4 | 15.1 |
| cylinder_re100_gpu | 98 304 | 9 692 | 1 049 | 191.8 | 22.2 |
| cavity_poly3d_gpu | 970 225 | 5 116 | 722 | 200.1 | 136.4 |

Time per cell and SIMPLEC iteration (steady cases) or PISO step
(transient cases); the wall times include mesh generation and output, which
is why the million-cell case gains less in wall time (1.5 times, 30
iterations) than per iteration. Small meshes do not fill the GPU: the
153-cell case is slower on the GPU. The Krylov solvers still read a dot
product back per iteration (D76 follows later).

| | |
|---|---|
| Mesh | generated cavity (hexahedra, polyhedra, 3D polyhedra up to 970 225 cells), built-in cylinder mesh, refine 2 |
| Solver | SIMPLEC (steady) and PISO with BDF2 or Crank–Nicolson (transient), CG + AMG and BiCGStab on the GPU |
| Case files | `flow/cavity_poly3d_gpu.toml`, `flow/cylinder_re100_gpu.toml`, and the catalogue cases of the table |
| Report | `docs/benchmarks/stage5_gpu_t4.md` |

```
cargo build --release --features cuda   # nightly Rust, PTX: python3 gpu/ptx-kernels/build.py
python3 -m tools.bench.stage5_cloud           # eight cases on cpu and cuda, bitwise comparison, report.md
target/release/foehn flow examples/cases/flow/cylinder_re100_gpu.toml --backend cuda
python3 -m tools.plot.gpu_chart output/stage5_gpu/report.md gpu_flow_times.svg
```

Without a GPU of your own: `tools/notebooks/stage5_colab.ipynb` on a free Colab T4
(recipe 24).

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

---

<a id="bench-suite"></a>
## 393b. The benchmark suite and its results table

`foehn bench suite` runs four whole-solver cases, a steady k-omega SST channel,
a transient lid-driven cavity and the concentric pipes of gallery 379 and 380
without and with radiation (the time difference is the cost of radiation), on generated boxes from 0.1 million to 100
million cells with a fixed iteration count, and writes one `bench.json` per
run: time per iteration, million cell-iterations per second, peak memory, and
the total kinetic energy checked against a reference (a fast wrong answer is
not ranked). A case stops at the first size that does not fit in memory. The
results of every machine that was sent in are in the generated table
[Benchmark results](../benchmarks/results.md); send yours by pull request
(recipe 393b). The plan covers CPU, GPU and operating systems; sprays, reacting
flows and rotating zones are later tiers.

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

---

<a id="multigrid-setup-a0"></a>
## 416. A faster multigrid setup with the same bits

<img src="../figures/gallery/multigrid_setup_a0.svg" alt="Seconds of multigrid setup in three runs, 2.2.0 against stage A0: cavity 7.99 to 5.63 s, cylinder 4.16 to 1.98 s, heat pipe 5.98 to 4.71 s" width="720" height="360">

On the GPU the multigrid hierarchies are still built on the host: on an
RTX 2080 the setup took 68 % of the cavity run of 970 k polyhedra and
38 % of the cylinder run (2.2.0, against 16 CPU threads). Stage A0 of the
GPU multigrid setup plan (D498 in the [requirements](../requirements.md)) makes the host
setup faster without changing one bit of what it builds: the eigenvalue
estimate of the Chebyshev smoother runs in parallel with exact dot
products (the sums do not depend on the thread count), the strength
graph, the tentative, filtered and smoothed prolongators and the dropped
coarse matrices of the reduction multigrid are built as flat rows in
parallel, and the SELL-C-σ copy of each level is filled in parallel. The
aggregation stays the serial greedy pass of 2.2.0, so the aggregates are
the same. The setup now runs on the run's own threads (`--threads`); it
used every core before. The GPU backends build the host matrix from the
values they already downloaded (one copy from the device fewer).

The chart is the "Multigrid setup" row of the run reports on 4 threads of
a shared cloud machine; every output file of the new runs is bit for bit
that of 2.2.0 (`compare_runs --across-versions`). For the heat pipe, the
energy equation's reduction multigrid is rebuilt in every iteration and
booked under "Passive scalars" (48.4 s → 46.2 s); stage A (keep the
structure, refresh the values) is the step for it.

| | |
|---|---|
| Cases | `flow/cavity_poly3d_gpu.toml` (30 iterations), `flow/cylinder_re100_gpu.toml` (200 steps), `examples/applications/laptop_heat_pipe/case.toml` (level 1, 60 iterations) |
| Time per cell and iteration | cavity 1518 → 1398 ns, cylinder 4938 → 4575 ns, heat pipe 11936 → 11651 ns (CPU, 4 threads) |
| Machine | Intel Xeon, 4 virtual cores (shared cloud machine), 2026-12-15 |
| Check | `python3 tools/check/multigrid_setup_speed.py` (`--gpu` with an NVIDIA GPU), [recipe 416](../recipes/gpu.md#multigrid-setup-check) |
| Chart | `python3 tools/bench/multigrid_setup_chart.py` |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

---

<a id="multigrid-refresh-a"></a>
## 418. Keep the structure, refresh the values: multigrid setup stage A

<img src="../figures/gallery/multigrid_refresh_a.svg" alt="Seconds of multigrid setup in three runs, full setup against value refresh: cavity 5.84 to 4.11 s, cylinder 2.29 to 1.26 s, heat pipe 25.59 to 17.25 s" width="720" height="360">

A full multigrid setup decides the structure of a hierarchy from the
values of the matrix (the strong connections, the aggregates or the C/F
splitting, the patterns of the prolongator, the restriction and the coarse
operators) and then computes its values. From one outer iteration or time
step to the next the matrix keeps its pattern and its values change a
little, so stage A of the GPU multigrid setup plan (D498 in the
[requirements](../requirements.md)) keeps the structure and recomputes
only the values: the filtered matrix and the smoothed prolongator, the
restriction gathered from it, the Galerkin products on their known
patterns, the λ_max estimates of the smoother (power iterations started
from the vectors of the full setup) and the coarsest inverse. The aggregation, the
splitting and every symbolic product are skipped. A full setup still
follows when the pattern changes, when the strong connections of a level
have drifted by more than 5 % from the last full setup, or when the
coarsest level fails its check.

The key is `[solver] multigrid_refresh`, `"values"` by default since
#422; `"full"` gives bit for bit the results of 2.2. With `values` the
preconditioner differs from that of a full setup, so the two agree to the
solver tolerance, not bit for bit. A refresh depends only on the last
full setup of its slot and the new matrix, so the restart file keeps the
matrix and settings of each slot's last full setup, and a restart
continues bit for bit, on one rank or on ranks (a restart mapped to
another cell order rebuilds the structure). The refreshes are the same on
any number of threads and on every backend: the host computes them
(D31).

The chart is the "Multigrid setup" row of the run reports on 4 threads
of a shared cloud machine; the row now also holds the setups of the
energy equation of a conjugate case (before, they were booked under
"Passive scalars"), and the line below it says how many setups were
refreshes. The pressure CG of the cavity and the cylinder needs fewer
inner iterations with the refreshed hierarchies (136 → 131, 8439 → 8055);
the coupled solver's pressure in the heat pipe needs about 16 % more
(3124 → 3624 over 60 iterations: its kept aggregates fit the changing
pressure block less well), its energy BiCGStab the same (549 → 554).

Run to convergence, the heat pipe needs the same 405 outer iterations and
gives the same thermal resistance with both settings, and its setup drops
from 142 to 96 s (138 to 84 s in a second pair of runs); but the extra
inner iterations (pressure +16 %, energy +9 %) eat most of that on 4 CPU
threads: the whole run took 11 % longer in one pair and 5 % less in the
other. The shared cloud machine scatters by that much (the cavity's setup
gave 5.32 → 5.55 s in a second pair), so on the CPU the two settings are
about even for this case. On a GPU an inner iteration is cheap and the
setup still runs on the host, so the balance differs there: on an RTX
2080 the heat pipe to convergence ran 32 % faster per cell (setup 159 →
85 s, the same 405 outer iterations), the cylinder 16 % and the cavity
5 %. That run made `values` the default (#422).

| | |
|---|---|
| Cases | `flow/cavity_poly3d_gpu.toml` (30 iterations), `flow/cylinder_re100_gpu.toml` (200 steps), `examples/applications/laptop_heat_pipe/case.toml` (level 1, 60 iterations) |
| Refreshes | cavity 2 of 3 setups, cylinder 19 of 20, heat pipe 62 of 77 (pressure, momentum sweeps, energy) |
| Time per cell and iteration | cavity 1769 → 1404 ns, cylinder 5555 → 5433 ns, heat pipe 13312 → 12213 ns (CPU, 4 threads, profile `ci`, one run each on a shared machine) |
| Heat pipe to convergence | 405 → 405 outer iterations, R_th 0.68892 K/W with both; setup 142.1 → 96.4 s and 137.6 → 83.8 s (442 of 457 setups refreshed); 10301 → 11431 and 9848 → 9314 ns per cell (pressure CG 19054 → 22154, energy BiCGStab 3431 → 3747 inner iterations) |
| GPU, RTX 2080 (`--gpu`, 16 host threads) | ns per cell and iteration full → values: cavity 294 → 280, cylinder 726 → 607, heat pipe 60 iterations 4469 → 3349, heat pipe to convergence 4263 → 2907 (405 → 405 outer iterations, setup 159 → 85 s); CPU with `full` bit for bit the reference; ALL 37 STEPS PASSED |
| Machine | Intel Xeon, 4 virtual cores (shared cloud machine), 2026-12-15; GPU: AMD Threadripper 2950X with an NVIDIA RTX 2080 (maintainer), 2026-12-15 |
| Check | `python3 tools/check/multigrid_value_refresh.py` (`--gpu` with an NVIDIA GPU), [recipe 418](../recipes/gpu.md#multigrid-refresh-check) |
| Chart | `python3 tools/bench/multigrid_refresh_chart.py` |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

---

<a id="gpu-multigrid-refresh"></a>
## 423. The multigrid refresh on kernel entries: the matrix stays on the GPU

<img src="../figures/gallery/multigrid_refresh_kernels.svg" alt="Seconds of multigrid setup in three runs on the CPU, host refresh of #422 against the kernel entries: cavity 4.10 to 4.53 s, cylinder 1.08 to 0.97 s, heat pipe 14.48 to 13.67 s" width="720" height="360">

Stage A ([418](#multigrid-refresh-a)) keeps the structure of a multigrid
hierarchy and refreshes only its values, but on a GPU it still did that on
the host: the matrix went down, the hierarchy came back up. Stage B of the
GPU multigrid setup plan (D498 in the [requirements](../requirements.md))
writes the refresh as 18 single-source kernel entries
(`foehncraft_kernels::amg_refresh`): the filtered matrix, the smoothed
prolongator and the Galerkin products as row gathers on the patterns of
the last full setup (each column found by a galloping search in its row,
no lists of triple products), the strength checks that send a drifted
level back to a full setup, the Gershgorin bound and the power iterations
of λ_max with sums in fixed blocks of 256. The CPU runs the bodies on the
host in parallel loops; CUDA and HIP run them as entries `mgr_*` of the
PTX module and the AMD code objects. A GPU run uploads the plan of each
hierarchy slot once after its full setup, gathers the fine values from the
assembled matrix on the device and fills the stored hierarchy in place
(entries `mgr_sell_fill_f32/f64`, into the precision of the cycle); only
the drift counts, the block sums and the coarsest matrix (at most a few
hundred rows, inverted on the host) leave the device. The full setup stays
on the host.

The refresh on the device gives the bits of the same refresh on the host:
the check runs each GPU case once more with
`FOEHNCRAFT_MULTIGRID_REFRESH_ON_HOST=1` and compares the files. Against
#422 the λ_max dot products now sum in blocks instead of exactly, so
`values` runs differ from #422 at rounding; the inner iterations of the
three cases below came out the same. `full` still gives the bits of 2.2.

On the CPU the refresh first ran 2 to 3 times slower than stage A's host
code: the product entry searched every column in its row. The host now
finds the columns in a position map (the same terms in the same order, so
the same bits; a test checks the entry against it) and keeps the arrays of
its plan between refreshes; a refresh of 262 k cells now takes 0.37 s
(reduction, #422 0.48 s) and 0.12 s (aggregation, 0.19 s). The chart is
the "Multigrid setup" row of whole runs: the cavity (one full setup and
two refreshes) pays once for building the host arrays; the cylinder and
the heat pipe, which refresh often, gain. Run to convergence, the heat
pipe needs the same 405 outer iterations, gives the same thermal
resistance and spends 24 % less time in the multigrid setup. The check
script passed all 26 steps in the cloud.

| | |
|---|---|
| Cases | `flow/cavity_poly3d_gpu.toml` (30 iterations), `flow/cylinder_re100_gpu.toml` (200 steps), `examples/applications/laptop_heat_pipe/case.toml` (level 1, 60 iterations) |
| CPU, 4 threads | setup #422 → B: cavity 4.10 → 4.53 s, cylinder 1.08 → 0.97 s, heat pipe 14.48 → 13.67 s; time per cell and iteration 1384 → 1378, 4145 → 4153, 10195 → 10370 ns (one run each on a shared machine); inner iterations equal (pressure 131, 8041, 3616; energy 555) |
| Heat pipe to convergence | 405 → 405 outer iterations, R_th 0.6889 K/W with both; setup 92.1 → 69.9 s (442 of 457 setups refreshed), 10254 → 9503 ns per cell and iteration |
| Bit for bit | 1 and all threads, 1, 2 and 3 ranks; restarts of a conjugate case and the cylinder; device path = host path (unit test on the host device; on the GPU in the `--gpu` check) |
| GPU, RTX 2080 (`--gpu`, 16 host threads), #422 → B | ns per cell and iteration, setup per run: cavity 278 → 290 (setup 4.04 → 4.38 s), cylinder 627 → 558 (1.95 → 0.55 s), heat pipe 60 iterations 3423 → 2796 (16.6 → 12.1 s), heat pipe to convergence 2879 → 2188 (setup 85.3 → 52.1 s, 405 → 405 outer iterations, same thermal resistance); the device refresh and the same refresh on the host have identical inner iteration counts |
| Targets of D498 B | cavity 200 (not met: 290), cylinder 600 (met: 558), heat pipe 1900 (not met: 2796, 2188 to convergence); the cavity setup is the full setup on the host, a refresh saves little there |
| Machine | Intel Xeon, 4 virtual cores (shared cloud machine), 2026-12-16 |
| Check | `python3 tools/check/gpu_multigrid_refresh.py` (`--gpu` with an NVIDIA GPU), [recipe 423](../recipes/gpu.md#gpu-multigrid-refresh-check) |
| Chart | `python3 tools/bench/multigrid_refresh_kernels_chart.py` |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

---

<a id="gpu-sweep"></a>
## 431. Where a GPU run goes through the host: the parity and profile sweep

<img src="../figures/gallery/gpu_sweep.png" alt="Left: cell fields copied between device and host per iteration for 32 models, from 0.6 for the steady core loop to about 200 for the all-speed form and over 1000 for fog and chemistry. Right: speed-up of an RTX 2080 over 16 CPU threads, up to 10x for LES and immersed bodies and 2 to 7x on meshes of 240k to 970k cells, below 1 for cases of a few hundred cells" width="800" height="640">

The first item of the all-GPU plan (G0) measures before it moves work. A
GPU run keeps fields and matrices on the device, but some models still
download a field, work on it on the host and upload it again every
iteration. Every such copy is now booked by the source file and line that
asked for it (`timings.host_transfers` in `flow.json`, "Host transfers" in
the run-time table). The same code path runs on every device, so a CPU run
gives the counts and bytes of a GPU run; only the seconds differ.

The left panel is the transfer map (the same on every device): 32 models, each
shortened to a few hundred iterations or a few dozen steps, and the
number of whole cell fields (one value per cell) that cross between device
and host per iteration or step. What it shows:

- The steady core loop, RANS, MRF and the immersed bodies copy less than
  one field per iteration (a multigrid matrix at each setup): they stay on
  the device.
- Every transient run copies 30 to 90 fields per step through
  `Flow::state` (`simplec.rs`), the host copy of the whole state that the
  step outputs and checks take: one fix there helps LES, VOF, sliding
  meshes, sprays and the two-fluid model at once.
- Energy, CHT, species and the heat pipe copy 45 to 185 fields per
  iteration: the conjugate coupling copies the velocity gradients into the
  energy device (`cht.rs`), the scalar path downloads face values and
  uploads the diffusivities of the mixture (`scalar.rs`).
- The all-speed form copies about 210 fields per iteration
  (`compressible.rs`: the face densities and the compressible terms).
- The wedge check of the axisymmetric two-fluid cases downloads the
  boundary velocities every iteration even without swirl
  (`wedge_swirl.rs`), the largest single item of three two-fluid cases.
- Fog and chemistry copy the species of every cell for the host kernels
  (over 1 000 fields per step).

The right panel is the maintainer's run on an NVIDIA RTX 2080 against
16 threads of a Threadripper 2950X (2026-12-20): the speed-up per cell
and iteration, and the share of the GPU run spent in the copies.

- On the four large meshes the GPU pays on every path: the core loop
  2.7x at 970k polyhedra, CHT 4.4x at 240k (8 % of the run in copies),
  LES 7.4x at 262k, the all-speed form 1.8x at 262k with 18.5 % of the run
  in copies, the largest host share and the first item of plan G1.
- On the catalogue meshes LES gains 4.7 to 10.6x, the immersed cylinder
  8.1x, the two-fluid pipes and the venturi 1.4 to 4.5x, VOF 3.2x.
- Cases of a few hundred cells or fewer (nozzle 120 cells, flame 200,
  flashing box 4, IF97 duct 400, SST channel 192) run 2 to 20 times
  slower on the GPU: launch latency, not host copies. Below about
  20 000 cells the CPU is the right device.
- CPU = GPU: 22 models agree within their limit. Ten others (the SST
  channel, periodic heat transfer, IF97, the swirl wedge, the five
  two-fluid cases and fog) differ by 4e-6 to 0.75 of the range, because
  the shortened runs are unconverged or chaotic there: two CPU runs with
  one input one bit apart differ by 0.4 to 4.5 times as much. The sweep
  now runs that one-bit-off CPU run for these cases and passes CPU = GPU
  within five times this noise floor. (For the five two-fluid cases the
  noise was a fault of the solver, fixed since: [gallery 492](multiphase.md#two-fluid-closed-faces).)

| Cases | 32 flow cases of the catalogue (table in [recipe 431](../recipes/gpu.md#gpu-sweep)), shortened by `--set`; sizes: `cavity_poly3d_gpu`, `cht_heated_wall` at 240k, `les_taylor_green_re1600` at 262k, `cavity_re100_compressible` at 262k |
| GPU run | NVIDIA GeForce RTX 2080 (compute capability 7.5) against 16 threads, Linux, 2026-12-20: 103 of 113 steps passed; the 10 failed CPU = GPU steps are the sensitive cases above (one-bit-off CPU runs in the cloud, 2026-12-20: noise floors 2.5e-6 to 2.1 of the range) |
| Dry run | CPU, both sides on the CPU: all 98 steps passed, the two runs of every model bitwise equal (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-19) |
| Check | `python3 tools/check/gpu_sweep.py` (`--cpu-only` without a GPU), [recipe 431](../recipes/gpu.md#gpu-sweep) |
| Chart | `python3 -m tools.plot.gpu_sweep docs/figures/gallery target/gpu-sweep/sweep_summary.json` (or the table the check prints, pasted into a `.md` file) |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

<a id="gpu-g1a"></a>
## 434. Fewer host copies: gather on the device, one state copy per step

<img src="../figures/gallery/gpu_sweep_before_after.png" alt="Cell fields copied between device and host per iteration or step for 14 models before and after: periodic heat transfer 12.7 to 0.8, transient PISO 68.7 to 37.4, LES 75 to 42, the two-fluid pipes 300 to 460 down to 110 to 120" width="800" height="696">

The first fixes chosen from the sweep of [431](#gpu-sweep) (GPU plan
G1a). Three changes, each found by the line it books in
`timings.host_transfers`:

- **Gather on the device.** A run that needs a few values of a field (the
  cells and faces of a periodic heat-flux plane for the bulk
  temperature, the inlet faces of a wedge for the swirl check, the
  boundary faces of the two-fluid outflow) used to copy the whole field
  and pick the values on the host. A new kernel entry `pick` copies only
  them. The index lists go to the device once.
- **One host copy of the state per step.** A transient run took the host
  copy of all fields twice per step, once for the conservation ledger and
  once for the monitors and the field output. Nothing changes the flow
  between the two, so the second one now reuses the first.
- **The two-fluid outflow of α** reads the boundary faces of the flux
  and the face fraction, not all faces.

Each of the 32 models of the sweep gives the same fields bit for bit as
before (CPU dry run, compared with the run before the change). The chart
shows the models whose copies changed by more than 5 %: periodic heat
transfer drops from 12.7 to 0.8 fields per iteration, the core transient
loop, LES and sliding meshes by about 30 to 45 %, the two-fluid pipes
(before, counted on the maintainer's RTX 2080) by 2.5 to 4 times.

What is left is larger work. The per-step ledger still copies the state
once a step, and the all-speed terms (about 210 fields per iteration),
the conjugate coupling (the velocity gradients into the energy device),
the species properties and the swirl terms still run on the host. G1b
moves the all-speed terms to the device next.

| | |
|---|---|
| Cases | the 32 models of the sweep ([recipe 431](../recipes/gpu.md#gpu-sweep)) |
| Check | `python3 tools/check/gpu_sweep.py --cpu-only --no-sizes`: all 98 steps passed; every model bitwise the same as before (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-20). On a GPU: `python3 tools/check/gpu_sweep.py`, [recipe 434](../recipes/gpu.md#gpu-g1a-check) |
| Chart | `python3 -m tools.plot.gpu_sweep docs/figures/gallery target/gpu-sweep/sweep_summary.json --before BEFORE` (BEFORE: an earlier summary or a printed table) |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

<a id="gpu-g1b"></a>
## 435. The all-speed pressure terms on the device

<img src="../figures/gallery/gpu_g1b_all_speed_copies.png" alt="Cell fields copied between device and host per iteration or step for the six all-speed models of the sweep, before and after: wedge 212.8 to 155.3, nozzle 209.7 to 175.3, Sajben diffuser 183.5 to 155.4, sound burst 621.9 to 447.8, Sod 6917.5 to 5135.3, hydrogen-air shock tube 8282.9 to 7343.3" width="800" height="384">

The sweep of [431](#gpu-sweep) found the all-speed solver to be the
model that goes through the host the most: about 210 cell fields per
iteration, 18.5 % of a GPU run at 262k cells. Every pressure correction
built its compressibility terms on the host from fields it downloaded
(GPU plan G1b). These terms now run as four kernel entries on the same
device as the pressure matrix:

- **`all_speed_rows`**: the rows of the pressure matrix: the upwind
  ψ = ρ/p fluxes of each face, the storage of the time step or the local
  pseudo-time step, the shock terms and the supersonic outflow faces,
  with the diagonal dominance of the rows (a block reduction).
- **`all_speed_fluxes`**: the compressibility part of the face fluxes
  after each correction, with the shock flux.
- **`all_speed_faces`**: the open outflow faces in the coefficients and
  the correction, the shock fluxes and their memory over the correctors.
- **`all_speed_momentum`**: the density factor of the momentum after a
  density change.

The boundaries of an all-speed run read only the cells and faces of their
edges, and the boundary temperature of the energy equation only its
boundary cells (a device gather, as in [434](#gpu-g1a)). The kernels do
the arithmetic of the host loops in the same order, so the fields are
the same bit for bit: 49 cases (all 37 all-speed cases of the catalogue,
variable-density, conjugate, species and heat-pipe cases) compared array
by array with the run before the change. The isentropic temperature
update stays on the host: the power function of the kernels differs from
the host's in the last bit.

The chart compares the six all-speed models of the sweep with the build
before (G1a): 11 to 28 % fewer copies per iteration (per time step for
the shock tubes and the sound burst, each with many inner iterations).
The rest moves in later steps: the density refresh with the face
density (the largest line now), the total-energy source, the switches of
the shock faces and one download of the shock flux per corrector. Runs
on several ranks and on moving meshes keep the host loops.

On the maintainer's Quadro RTX 4000 (after the merge) all 29 steps of
the all-speed sweep pass. The GPU gains where the mesh fills it: 5.5x on
the Sajben diffuser (29k cells), 1.9x on the steady cavity at 262k cells
(1.8x before on an RTX 2080, another card), 1.7x on the sound burst at
15k and 1.4x at 246k cells. The copies still take 10 to 17 % of the GPU
run, nearly all from the face density of the density refresh, which is
the next step. Meshes of a few hundred cells (Sod, hydrogen-air tube,
nozzle) stay faster on the CPU (0.05 to 0.3x): kernel launches cost
more than the work, as for every model of the sweep on such meshes. CPU and GPU agree to rounding (1e-14 to 1e-16 of the range) on
the shock tubes and the sound burst; the steady shock cases differ as
the sweep expects where the shock-flux switch flips (wedge 0.087 of the
range of the entropy, printed only).

| | |
|---|---|
| Cases | the six all-speed models of the sweep ([recipe 435](../recipes/gpu.md#gpu-g1b-check)): `wedge_mach2`, `nozzle_shock`, `shock_tube_sod`, `hydrogen_shock_tube`, `sound_burst_box`, `sajben_diffuser`; 49 cases in the bitwise comparison |
| Check | `python3 tools/check/gpu_sweep.py --cpu-only --no-sizes --only all-speed`: all 20 steps passed, before and after; test `host_transfers.rs::all_speed_pressure_terms_stay_on_the_device` (82 cell fields per iteration from the all-speed files on the wedge, 137 before) (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-20). On a GPU: `python3 tools/check/gpu_sweep.py --only all-speed` |
| GPU run | NVIDIA Quadro RTX 4000 (compute capability 7.5) against the CPU of the same machine, Linux, 2026-12-20, `python3 tools/check/gpu_sweep.py --only all-speed`: all 29 steps passed; speed-up wedge 1.01x, nozzle 0.05x, Sod 0.17x, hydrogen-air 0.31x, sound burst 1.70x, Sajben 5.50x, cavity 262k 1.90x, sound burst 246k 1.39x; copies 3 to 17 % of the GPU run |
| Chart | `python3 -m tools.plot.gpu_sweep OUT after.json --before before.json` (before: the same sweep with `--binary` of the G1a build) |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

<a id="gpu-g1c"></a>
## 438. The all-speed density refresh on the device

<img src="../figures/gallery/gpu_g1c_density_refresh_copies.png" alt="Cell fields copied between device and host per iteration or step for the six all-speed models of the sweep, before and after G1c: hydrogen-air shock tube 7343.3 to 5787.5, Sod 5135.3 to 3556.9, sound burst 447.8 to 386.6, nozzle 175.3 to 162.8, Sajben diffuser 155.4 to 133.2, wedge 155.3 to 115.9" width="800" height="384">

After [435](#gpu-g1b) the largest line of the copies of an all-speed run
was the download of the mass flux for the face density
(`compressible.rs`, the sweep's top line). Grouped by function, that line
is about 12 % of the copies of a subsonic all-speed cavity; the density
refresh around it is about 45 %: it runs up to three times per outer
iteration and each time downloaded the temperature twice, the pressure
twice, both coefficient arrays of the energy boundary conditions and the
mass flux, and uploaded the densities (GPU plan G1c). On one rank and a
mesh at rest it now takes from the device only what the host needs:

- **Boundary temperature on the device**: T_b = a T_P + b of the energy
  equation (the boundary densities) is computed by the new kernel entry
  **`all_speed_density`**; only T_b crosses, not a, b and T.
- **Mach test on the device**: the densities of the refresh go to the
  device first, and the same entry tests every interior face for
  M = |ṁ|/(ρ_f |S| c̄) above 0.9 with a block maximum. A flow without such a
  face downloads no mass flux; a flow with them keeps the host
  reconstruction of the upwind-biased face density (its densities cross
  either way) and skips the test while it has such faces.
- **The pressure once**: the pressure the positivity of a steady run
  downloads serves the pressure factor of the same refresh.
- **Shock coefficients on the device**: the shock-flux parts of the face
  coefficients, k ρ̄ in the continuity and k in the energy and mass
  fraction rows, are added on the device (`all_speed_faces`, add and
  subtract): one upload of k per iteration instead of downloading and
  uploading both coefficient arrays at each assembly.

The kernels do the arithmetic of the host loops, so the fields stay the
same bit for bit: 49 cases (all 37 all-speed cases of the catalogue and 12
low-Mach variable-density, species, reacting, fog and moving-piston cases)
compared array by array with the build before the change. The chart
compares the six all-speed models of the sweep with that build: 7 to 31 %
fewer copies per iteration (per time step for the shock tubes and the
sound burst). The subsonic cavity of the size row copies 88.0 instead of
109.6 cell fields per iteration (−20 %).

Still on the host per iteration: the total-energy source (about 28 % of
the copies of the cavity: velocity, gradients, pressure and fluxes for
the kinetic energy and the viscous work; next step G1d), the energy
equation's own assembly (G2), the shock-face switches themselves (the
velocity is downloaded once per iteration), the isentropic temperature
update and the host reconstruction of fast faces. Runs on several ranks
and on moving meshes keep all host loops.

| | |
|---|---|
| Cases | the six all-speed models of the sweep ([recipe 438](../recipes/gpu.md#gpu-g1c-check)): `wedge_mach2`, `nozzle_shock`, `shock_tube_sod`, `hydrogen_shock_tube`, `sound_burst_box`, `sajben_diffuser`; 49 cases in the bitwise comparison |
| Check | `python3 tools/check/gpu_sweep.py --cpu-only --no-sizes --only all-speed`: all 20 steps passed, before and after; test `host_transfers.rs::all_speed_density_refresh_stays_on_the_device` (cavity: 88.0 cell fields per iteration, 109.6 before) (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-20). On a GPU: `python3 tools/check/gpu_sweep.py --only all-speed` |
| GPU run | NVIDIA GeForce RTX 2080 against the CPU of the same machine, Linux, 2026-12-20, `python3 tools/check/gpu_before_after.py --before 7f71302~1 --only all-speed` (both sweeps on that card): all 13 steps passed, both sweeps 29 of 29. Speed-up before → after: cavity 262k 1.90x → 2.04x (copies 17.4 → 14.1 % of the GPU run), sound burst 246k 1.39x → 1.51x (15.2 → 14.4 %), sound burst 15k 1.66x → 2.05x, Sajben 5.48x → 5.59x, wedge 1.00x → 1.09x, Sod 0.18x → 0.19x, hydrogen-air 0.32x → 0.33x, nozzle 0.05x → 0.06x |
| Chart | `python3 -m tools.plot.gpu_sweep OUT after.json --before before.json` (before: the same sweep with `--binary` of the G1b build) |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

<a id="gpu-g1d"></a>
## 440. The all-speed total-energy source on the device

<img src="../figures/gallery/gpu_g1d_energy_source_copies.png" alt="Cell fields copied between device and host per iteration or step for the six all-speed models of the sweep, before and after G1d: hydrogen-air shock tube 5787.5 to 5370.7, Sod 3556.9 to 2871.9, sound burst 386.6 to 320.3, nozzle 162.8 to 131.8, Sajben diffuser 133.2 to 108.1, wedge 115.9 to 93.7" width="800" height="384">

After [438](#gpu-g1c) the largest piece of the copies of an all-speed run
was the source of the energy equation that makes its residual the one of
the conservative total energy (`compressible.rs`,
`total_energy_source`, about 28 % of the copies of the subsonic cavity).
Every outer iteration it downloaded the velocity, its nine gradients, the
pressure, the boundary velocity and pressure, the mass flux and the face
viscosity, to compute on the host per face the kinetic energy carried by
the flux (with the limited linear reconstruction of the energy scheme)
and the work of the viscous stress (GPU plan G1d). On one rank, a mesh
at rest, without conjugate regions and with an ideal gas or a mixture,
that face loop now runs on the device as the new kernel entry
**`all_speed_energy`** in four stages:

- **Kinetic energy** K = ½|u|² per cell.
- **Reconstruction** of K per cell: the Green–Gauss gradient with the face
  values of K and the limiter of the energy scheme (Venkatakrishnan with
  the domain scale from a block minimum and maximum of K, Barth–Jespersen
  or none).
- **Faces**: per face the viscous work (the interpolated velocity
  gradient with the compact correction along the line of the centroids,
  periodic shifts included) and ṁ (K_f − K_P) from the upwind
  reconstruction; on a boundary face also the ledger parts (viscous work
  and −ṁ K_f).
- **Cells**: the parts of the faces of each cell added in the order of its
  faces, as the host did.

Only the source per cell and the two ledger arrays of the boundary faces
cross to the host. The time terms of a time step, the pseudo-time storage
of the step per cell and the energy part of the shock flux stay on the
host for now; for them K, p and T come down, and only when they are
needed (a steady run without shock faces takes none of them).

The kernel does the arithmetic of the host loop in the same order, so the
fields stay the same bit for bit: 49 cases (all 37 all-speed cases of the
catalogue and 12 low-Mach variable-density, species, reacting, fog and
moving-piston cases) compared array by array with the build before the
change. The chart compares the six all-speed models of the sweep with
that build: 7 to 19 % fewer copies per iteration (per time step for the
shock tubes and the sound burst). Over the 49 cases the all-speed runs
that take the device path copy 3 to 30 % less; the subsonic cavity copies
58.8 instead of 84.0 cell fields per iteration (−30 %).

Still on the host per iteration: the time terms and the shock part of the
energy source (they need h_s(T, Y) of the gas on the device, G2), the
energy equation's own assembly (G2), the shock-face switches, the
isentropic temperature update and the host reconstruction of fast faces.
Runs on several ranks, on moving meshes, with conjugate regions and with
a real gas (Peng–Robinson) keep the host loop of the energy source; their
copies do not change.

| | |
|---|---|
| Cases | the six all-speed models of the sweep ([recipe 440](../recipes/gpu.md#gpu-g1d-check)): `wedge_mach2`, `nozzle_shock`, `shock_tube_sod`, `hydrogen_shock_tube`, `sound_burst_box`, `sajben_diffuser`; 49 cases in the bitwise comparison |
| Check | `python3 tools/check/gpu_sweep.py --cpu-only --no-sizes --only all-speed`: all 20 steps passed, before and after; kernel test `allspeed::tests::energy_source_faces`; test `host_transfers.rs::all_speed_energy_source_stays_on_the_device` (cavity: 62.8 cell fields per iteration in 20 iterations, 88.0 before, bound 70) (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-20). On a GPU: `python3 tools/check/gpu_before_after.py --before <commit before> --only all-speed` |
| GPU run | RTX 2080 (gryz01), same card before and after, 2026-12-20: both sweeps 29 of 29 steps, all 12 comparison steps PASS. The 262k all-speed cavity 2.08x to 2.74x, copies 14.1 to 13.5 % of the run (82.7 to 57.7 cell fields per iteration); sound burst 2.05x to 2.60x; Sajben diffuser 5.73x to 6.26x; wedge 0.99x to 1.05x; the two shock tubes and the nozzle (a few hundred to a few thousand cells) stay below 1x as before. The 246k transient case 1.49x to 1.70x with the copies share 14.0 to 15.4 % (fewer copies, faster run, so the share of a shorter run grows) |
| Chart | `python3 -m tools.plot.gpu_sweep OUT after.json --before before.json` (before: the same sweep with `--binary` of the G1c build) |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

<a id="gpu-g2"></a>
## 442. The energy assembly on the device

<img src="../figures/gallery/gpu_g2_energy_assembly_copies.png" alt="Cell fields copied between device and host per iteration or step, before and after G2: Sod shock tube 2871.9 to 2162.7, sound burst 320.3 to 257.3, nozzle 131.8 to 102.8, Sajben diffuser 108.1 to 76.0, wedge 93.7 to 72.5, natural convection 45.0 to 22.9" width="800" height="384">

After [440](#gpu-g1d) the largest piece of the copies of an all-speed run
was the energy equation's own assembly before each solve (`scalar.rs`,
`refresh_energy`): 50 % of the copies of the subsonic cavity, 36 % of the
Sod shock tube, 27 % of the sound burst (copies grouped by the function
that asks for them). Every outer iteration it downloaded the mass flux,
the temperature and the old boundary coefficients, computed c_p, k and the
heat capacity on the host and uploaded the heat capacity flux ṁ c_p, the
face conductivity twice, ρ c_p, the boundary coefficients and the source;
a turbulence model added a download of μ and μ_eff and an upload of μ c_p
and μ_eff c_p.

Where the properties do not follow the temperature (GPU plan G2: one
rank, one material whose c_p and conductivity are constants, h_s of a
constant c_p, no conjugate regions, porous matrices, species mixture, real
gas, convection walls or volume sources; every all-speed case with an
ideal gas, natural convection and the variable-density cases with a
single gas), nothing of the assembly needs T or ṁ on the host but the
outflow faces:

- **ṁ c_p and μ c_p** are products on the device (`product` with c_p per
  face kept on the device: the same multiplication per face as the host).
- **Face conductivity**: uploaded only when it changes; the conductivity
  without the turbulent part (`gamma0`) stays on the device and is copied
  to the diffusivity there in each refresh.
- **ρ c_p**: uploaded only when it changes (a gas whose density follows
  the pressure still uploads it each iteration).
- **Outflow faces** gather their flux and the temperature of their cell
  (a few values) for the backflow condition.
- A viscosity that follows T (Sutherland: Sajben diffuser, under-expanded
  jet) still takes T and the boundary coefficients, not the mass flux.

The results stay the same bit for bit: 53 cases (all 37 all-speed cases,
the 12 low-Mach cases of [440](#gpu-g1d), natural convection and three
conjugate cases) compared array by array with the build before the
change, with the same exit status. Over those cases the runs that take
the light path copy 5 to 51 % less (cavity −36 %, Sajben −29 %, Mach 2
wedge −22 %, Sod −24 %, SST flat plate −42 %, natural convection −48 %);
mixtures, real gases and conjugate cases copy as before. The chart
compares the models of the sweep that changed by more than 5 %.

Still on the host per iteration: ρ c_p of a compressible gas and the
source per cell (one cell field each), the time terms and the shock part
of the total-energy source (the energy ledger takes exact sums of their
per-cell parts on the host, so moving them saves copies only together
with an exact sum on the device), the pressure factor and the boundary
temperature of the density refresh, the boundary conditions of
supersonic runs. Species mixtures (h_s(T, Y) and the mixture properties),
real gases, conjugate cases and properties that follow T keep the host
loop of the assembly.

| | |
|---|---|
| Cases | the sweep models of the chart ([recipe 442](../recipes/gpu.md#gpu-g2-check)): `shock_tube_sod`, `sound_burst_box`, `nozzle_shock`, `sajben_diffuser`, `wedge_mach2`, `natural_convection_cavity_ra1e5`; 53 cases in the bitwise comparison (80 iterations or 12 steps, one thread) |
| Check | `python3 tools/check/gpu_sweep.py --cpu-only --no-sizes --only all-speed,energy`: all 34 steps passed, before (`--binary` of main ab2ecbf) and after; test `host_transfers.rs::energy_assembly_stays_on_the_device` (cavity, 20 iterations: the energy module copies 11.2 cell fields per iteration, about 30 before, bound 12; all files 41.9, 62.8 before) (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-20). On a GPU: `python3 tools/check/gpu_before_after.py --before <commit before> --only all-speed,energy` |
| GPU run | RTX 2080 (gryz01) against the CPU of the same machine, same card before and after, 2026-12-21, `python3 tools/check/gpu_before_after.py --before 07b1372~1 --only all-speed,energy`: both sweeps 46 of 46 steps, all 18 steps passed. The 262k all-speed cavity 2.73x to 2.80x, copies 13.8 to 10.1 % of the run (57.7 to 36.7 cell fields per iteration); the 246k transient case 1.73x to 1.77x (15.3 to 13.5 %); Sajben diffuser 6.32x to 6.43x (7.6 to 6.1 %); sound burst 2.56x to 2.63x; natural convection 3.41x to 3.48x (45.0 to 22.9 fields per iteration); wedge 1.06x to 1.09x; CHT, IF97 and the hydrogen-air tube copy as before |
| Chart | `python3 -m tools.plot.gpu_sweep OUT after.json --before before.json` (before: the same sweep with `--binary` of the G1d build) |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

---

<a id="gpu-multigrid-staged"></a>
## 448. The multigrid full setup on the GPU, kept structure

<img src="../figures/gallery/multigrid_staged_setup.svg" alt="One full setup of the cavity pressure hierarchy, 970 k rows: the host setup of stage B takes 2.30 s, all on the host; the staged setup of stage C takes 2.44 s by the host loops, of which 0.96 s structure, 0.24 s pattern uploads and 0.59 s fine check, coarsest inverse and copy stay on the host and 0.65 s of values move to the device on a GPU" width="720" height="300">

Stage B ([423](#gpu-multigrid-refresh)) moved the value refresh of a
multigrid hierarchy to the GPU but left every full setup on the host, and
three things kept it from its targets: the cavity (30 iterations) spends
about half a host full setup per run, the GPU timer of the setup did not
wait for the queue (so the heat pipe's setup time also held queued
kernels), and the heat pipe's momentum never refreshed (level 0 drifts by
about 0.5 %, level 2 by 6 % against the 5 % limit), so each of its setups
was a full one on the host.

Stage C of the GPU multigrid setup plan (D498 in the
[requirements](../requirements.md)), in the kept-structure form the
maintainer chose, splits a full setup on a GPU executor. Per level the
host finds the structure: the strong connections, the greedy aggregates
(or the C/F split of the reduction multigrid) and the symbolic patterns of
P, R and R A P. The device then computes the values with the refresh
entries of stage B in a fresh mode: the filtered matrix, the smoothed
prolongator, the Galerkin product and the λ_max power iterations from the
start vector, all iterations. Only the next operator comes back for the
structure of the next level. A refresh that drifts on a coarse level l
keeps levels 0 to l − 1 and rebuilds only from A_l down (a partial
rebuild); restart files keep the partial rebuilds with the seeds, so a
restart replays them exactly. The aggregation is the same greedy one, so
a staged hierarchy is the host one up to rounding: same aggregates and
patterns, values within 10⁻⁹ in the tests. Nothing changes on the CPU,
whose runs keep the bits of main.

The index maps of each level are now built in parallel and the patterns
are moved, not copied: the host structure of the cavity's finest level
went from 1.43 s to 0.87 s (4 threads). The chart splits one full setup
of the cavity pressure as the host loops run it: on a GPU the values move
to the device, about 1.8 s stays on the host against 2.3 s of the host
setup. That is a gain per full setup, not the cavity target: the greedy
aggregation and the symbolic products stay on the host by design, and a
device aggregation (MIS-2) was the other form of stage C, which changes
the hierarchy on the CPU too.

The kernel flow now waits for the GPU queue before it times a setup, and
the run report and `flow.json` (`timings.multigrid_slots`) give the setup
seconds per equation, full setups and refreshes apart:

```
  * Multigrid setup                   14.66 s
  *   pressure                        1.33 s: 3 full 0.80 s, 6 refreshed 0.52 s
  *   momentum x                      0.96 s: 4 full 0.96 s, 0 refreshed 0.00 s
  *   energy                          9.82 s: 4 full 1.90 s, 56 refreshed 7.92 s
```

| | |
|---|---|
| Cases | `flow/cavity_poly3d_gpu.toml` (30 iterations), `flow/cylinder_re100_gpu.toml` (200 steps), `examples/applications/laptop_heat_pipe/case.toml` (level 1, 60 iterations and to convergence) |
| Bit for bit | CPU runs of the heat pipe (60 iterations) the same as main; staged setup and partial rebuild on a device = the same on the host loops (`multigrid_device_refresh.rs::staged_setup_on_a_device_is_the_host_one`); a staged plan rebuilt from its seed (with partial rebuilds) gives the same bits; any thread count |
| Host setup, cavity pressure | host setup 2.30 s; staged by the host loops 2.44 s: structure 0.96 s, pattern uploads 0.24 s, values 0.65 s, fine check, coarsest inverse and copy 0.59 s (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-21) |
| Heat pipe on the CPU, setup per equation | 60 iterations, 4 threads: energy 9.82 s (4 full, 56 refreshed), pressure 1.33 s (3 full, 6 refreshed), momentum x and y 0.96 and 0.91 s (4 full each, no refresh: the coarse levels drift) |
| GPU, Tesla T4 (Google Colab, 2 host threads), main → C | maintainer's run 2026-12-21, `--gpu --no-cpu`, all 31 steps passed. ns per cell and iteration, setup per run: cavity 587 → 489 (setup 10.44 → 7.61 s), cylinder 727 → 710 (0.76 → 0.65 s), heat pipe 60 iterations 4737 → 3847 (22.1 → 15.4 s; momentum 2 full setups and 2 partial rebuilds instead of 4 full setups), heat pipe to convergence 3376 → 3222 (setup 80.6 → 74.8 s, 405 → 405 outer iterations, R_th 0.6889 K/W with both); inner iterations within 2 %; device = host loops bit for bit in all three cases; restarts of the heated wall and the cylinder on the GPU bit for bit; RTX 2080 targets not judged on a T4 |
| Stage D (Nsight, heat pipe on the T4) | copies take about 1.8 s of the roughly 30 s run (0.95 s up, 0.81 s down); the 14.7 s inside the downloads is the host waiting for queued kernels. Of about 450 downloads per iteration only about 59 belong to host loops (phase change, wick, conjugate coupling, energy properties), counted later by source line; the rest are most likely the sums the iterative solvers read back (not traced). Stage D moves those loops: [464](#gpu-heat-pipe-loops) |
| Targets of D498 | cavity 200, cylinder 600, heat pipe 1900 ns per cell and iteration; stage D heat pipe 1300 |
| Check | `python3 tools/check/gpu_multigrid_staged.py` (`--gpu` with an NVIDIA GPU), [recipe 448](../recipes/gpu.md#gpu-multigrid-staged-check) |
| Chart | `python3 tools/bench/multigrid_staged_setup_chart.py` |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

---

<a id="gpu-heat-pipe-loops"></a>
## 464. The host loops of the heat pipe on the device

<img src="../figures/gallery/heat_pipe_loops_on_device.svg" alt="Two bar charts of the laptop heat pipe with 128 k cells, before and after. Left, megabytes copied per iteration by source file: cht.rs 39 to 11, scalar.rs 35 to 28, conduction.rs 23 to 8.3, porous.rs 21 to 0, coupled.rs 20 to 9.1, simplec.rs 9.1 unchanged, phase.rs 2.7 to 1.7; in all 151 to 67. Right, milliseconds of the host loops per iteration on 4 CPU threads: energy properties 65 to 40, phase change and wick 33 to 15, momentum matrix check 32 to 12, interface temperatures 30 to 12, pressure matrix check 9.0 to 4.7, sink of the wicks 6.6 to 1.6" width="1000" height="440">

The last stage of the GPU multigrid setup plan (stage D of D498 in the
[requirements](../requirements.md)). A heat pipe couples a wall, a wick, a
vapour space and their phase change, and the loops of that coupling ran on
the host: they brought whole fields down, most of them worked on one
thread, and they sent the result up. The book of host copies
([431](#gpu-sweep)) names the source lines, so the loops were taken in the
order of their measured time and bytes:

- **Sink of the wicks** (Darcy and Forchheimer, isotropic or a turned
  tensor): a kernel entry (`porous_sink`) on the momentum rows, no copy.
- **Has the matrix changed?** The coupled solver compares its momentum and
  pressure matrices with the ones its multigrid hierarchies were built
  for. The device keeps that matrix and compares it there
  (`block_change`); only the largest change per block comes back.
- **Interfaces between regions**: the interface temperatures, their
  correction and the phase change gather and scatter the cells and faces
  of the interface, not the whole field.
- **Velocity gradient and viscosity** go to the energy equation only when
  viscous heating or a property that needs them asks for them.
- **Loops that stay on the host** (properties of the energy equation, the
  wick) run on all threads of the run.
- **Nearest wick surface of each wick cell**: a k-d tree instead of
  testing every pair, 0.03 s instead of 15 s once at the start of the run
  (this time was in no row of the run-time table). Among equally near
  faces it takes the same one as before.

The results do not change by a bit, on the CPU and on the GPU. On an RTX
2080 the heat pipe takes 23 % less time per cell and iteration to
convergence (2112 to 1633 ns), and the whole run 95 instead of 133 s; the
target of 1300 ns is not met. The chart and the first rows of the table
are from the CPU, whose book counts the copies of a GPU run.

| | |
|---|---|
| Case | `examples/applications/laptop_heat_pipe/case.toml` (level 1, 127,712 cells), 20 iterations |
| Copies per iteration | 58.9 down and 41.5 up → 28.4 and 20.2; 151 → 67 MB |
| Wall time of the 20 iterations | 59.9 → 41.3 s on 4 threads, 15 s of the difference from the search at the start (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-22) |
| Bit for bit | the heat pipe (fields, restart file, residuals, balances) and 24 more runs give the files of main: heat pipes with dry-out, tilt and boiling, porous blocks, a silo, storage, conjugate cases (steady, transient, orthotropic, turbulent, two fluids, radiation), the coupled cavity and backward-facing step, viscous heating, natural convection |
| Test | `host_transfers.rs::heat_pipe_loops_stay_on_the_device` (`heat_pipe_flat_3d`, cell fields per iteration): porous 21.0 → 0.0, coupled 21.5 → 14.0, conduction 27.3 → 14.5, conjugate 42.2 → 12.2 |
| Still copied | the properties of the energy equation (28 MB per iteration, `scalar.rs`), the reduction multigrid of the momentum on a new matrix |
| Ranks | the old path (whole fields) |
| GPU run | RTX 2080 (gryz01), main 7e0f9fe → c9125b3, 2026-12-22, `--gpu`, all 18 steps passed. 60 iterations: 2509 → 2015 ns per cell and iteration, whole run 68 → 19 s. To convergence: 2112 → 1633 ns, whole run 133 → 95 s, 405 → 405 outer iterations, R_th 0.6889 K/W with both. Copies per iteration 93 → 41, 139 → 49 MB (converged). Files of the 60 iterations bit for bit the same, on the CPU and on the GPU |
| Outside the iterations | whole run less the time per cell and iteration: 49 → 4 s in the first pair, 24 → 11 s in the converged pair. The search for the wick surface is one part of it; the rest was not split, and the first run of a build may also pay for the driver's kernel compilation, so the converged pair is the fairer one |
| CPU of the same machine | 60 iterations: 11,475 → 10,991 ns per cell and iteration, whole run 104 → 89 s (16 threads) |
| Target of D498 | 1300 ns per cell and iteration on an RTX 2080: not met (1633 to convergence, 2015 over the first 60 iterations) |
| Check | `python3 tools/check/gpu_heat_pipe_loops.py` (`--gpu` with an NVIDIA GPU), [recipe 464](../recipes/gpu.md#gpu-heat-pipe-loops-check) |
| Chart | `python3 tools/bench/heat_pipe_loops_chart.py` |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

---

<a id="gpu-g5-emission"></a>
## 457. Bundles emitted on the device

<img src="../figures/gallery/gpu_g5_emission_on_device.png" alt="Bar chart of the time of the radiation calls per bundle for seven cases, three bars each: bundles on the CPU threads, on the device with the bundles emitted on the host, and on the device with the bundles emitted on the device (dry run on the CPU threads). The orange host part of a call shrinks from 4 to 24 percent to 0 to 6 percent, the megabytes sent per call from 18, 39, 10, 2, 39, 42 and 8 to 0.0, 2.4, 3.2, 0.1, 2.4, 4.4 and 0.4" width="1000" height="720">

The second part of coupled radiation on the device ([447](#gpu-g5)). There
the host still emitted every bundle (its position in a tetrahedron of the
cell or a fan triangle of the wall face, its direction, its batch) and
sent it to the device as a record of 184 bytes: 2 to 42 MB per call, and
the one part of a call a GPU could not shorten.

Now a launch sends the records of its **emitters**, 40 bytes each (the
identity, the cell and face, the quanta, the number of bundles and the
index of the first one), and the kernel emits bundle `i` itself: it finds
its emitter by bisection, draws the point from the emitter's scrambled
Sobol sequences and walks it to its end. The shapes the bundles start
from (the tetrahedra of the cells and the fan triangles of the boundary
faces with their cumulative fractions) belong to the mesh and go to the
device once, with the first launch. The emission is one kernel body
(`foehncraft_kernels::radiation::emit`), the one the CPU threads call, so
a run still gives **the same bits** wherever its bundles are emitted and
moved.

`FOEHN_HOST_EMISSION=1` in the environment emits on the host as before
(the reference of a timing; no case key, the bits are the same). The check
runs every case that way too, which gives the before and after of this
entry in one table:

| Case | Host part of a call: emitted on host | on device | MB up per call: before | after |
|---|---:|---:|---:|---:|
| grey walls, periodic gap, 176 cells | 13.1 % | 0.0 % | 18.4 | 0.0 |
| WSGG gas, 4 000 cells | 5.0 % | 0.8 % | 39.0 | 2.4 |
| FSCK table, 1 600 cells | 16.0 % | 5.4 % | 10.2 | 3.2 |
| controlled bundles, march, 2 160 cells | 24.0 % | 5.8 % | 2.3 | 0.1 |
| walls of the mesh, 4 000 cells | 4.9 % | 1.0 % | 39.0 | 2.4 |
| local WSGG, species, 8 000 cells | 4.3 % | 1.6 % | 41.9 | 4.4 |
| scattering fog, 3 200 cells | 13.7 % | 3.1 % | 7.7 | 0.4 |

This is the dry run on the CPU (`cpu-device-path`), where the emission
costs the same threads either way, so the time of a call barely moves
(0.95 to 1.19 times, within the noise of a shared machine); what changes
is where the work is done. On a GPU the launches are much shorter, and
the host part and the upload are what is left of a call.

On an RTX 2080 (gryz01, 2026-12-23) the emission on the device gives the same
bits as on the host and makes the calls 1.02x faster on the two meshes of
256 000 cells (71.98 → 70.65 s and 72.17 → 70.58 s) and 1.03 to 1.25x faster on
the seven small ones; the upload per call of the large meshes drops from 390 to
176 MB.

What is left on the host in a call: the emitters (the emitted power of
every cell and face and their bundle counts), the set-up of a WSGG mixture
or a table look-up, the sums of the tallies, and the walk mesh and shapes
that every call builds again from the mesh.

| | |
|---|---|
| Cases | the seven cases of [447](#gpu-g5), each also with `FOEHN_HOST_EMISSION=1` |
| Check | `python3 tools/check/gpu_radiation.py --cpu-only --no-sizes`: all steps passed, 7 of 7 cases the same bits on the threads, on the device path and on the device path with the bundles emitted on the host (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-21); tests `cases.rs::case4_ledger_and_threads` (emitter launches, host emission and pseudo-random points against the threads, the exact byte book: 40 bytes per emitter, the shapes once), `radiation.rs::a_launch_finds_the_emitter_of_every_bundle`, `scattering.rs::a_device_scatters_as_the_threads`, `radiation_device.rs`; the PTX module builds with the emission in the entry and passes the R10 check (the integer atomics stay in the entry) |
| GPU run | RTX 2080 (gryz01), 2026-12-23, `python3 tools/check/gpu_radiation.py`: all 62 steps passed, 9 of 9 cases the same bits with the bundles emitted on the device, on the host and moved on the threads ([recipe 457](../recipes/gpu.md#gpu-g5-emission-check)) |
| Chart | `python3 -m tools.plot.gpu_radiation docs/figures/gallery target/gpu-radiation/radiation_summary.json` (the file is `gpu_radiation_calls.png`) |
<a id="gpu-g9"></a>
## 444. A porous matrix of its own temperature and turned periodic pairs on the GPU

<img src="../figures/gallery/gpu_g9_host_copies.png" alt="Cell fields copied between device and host per outer iteration, by the source file that asks: Schumann bed 93.7, honeycomb store 97.6, moist sugar bed 217.3 (porous matrix of its own temperature), Taylor-Couette sector 19.8 and drum sector 19.7 (turned periodic pairs)" width="800" height="415">

Two models were refused on a GPU backend although their code is the code
of every device (GPU plan G9, the niche refusals of the
[coverage audit](../verification/status.md)):

- **A porous matrix with a temperature of its own** (stages PM2/PM3 of
  the porous plan, was POR002 with a GPU backend). The device assembles the
  gas rows of the energy equation as for any case; the matrix rows are
  added to them and the extended system is solved with BiCGStab on the
  host, reading the matrix values, the right-hand side, the diagonal and
  the gas temperature from the device and writing the gas temperature
  back.
- **Turned periodic pairs**, the sides of a sector (D29, was BC030 with a
  GPU backend). The face kernels that turn the neighbour's velocity, its
  gradient and the pressure gradient into the frame of the face are
  device kernels already; the three velocity components are solved in one
  system on the host from the momentum rows on the device, and the
  velocity goes back.

G9 lifts both refusals; they run on one rank as hybrids. The chart shows
what that costs in copies, from the CPU dry run (the copies are booked by
source file as on a GPU, [431](#gpu-sweep)): the extended system of the
porous matrix (`porous_energy.rs`) copies about 8 to 9 cell fields per
outer iteration and the turned momentum solve (`simplec.rs`) about 20. In
the porous cases most of the copies are not G9's own: the energy assembly
keeps its host loop with porous regions (`scalar.rs`, see
[442](#gpu-g2)) and the porous sink of the flow goes through the host once
per outer iteration (`porous.rs`, heat pipe stage HP9). On the RTX 4000 the 70k-cell 3D store ran 2.86x
and a 49k-cell sector 1.68x faster than the CPU; small cases are slower; the porous assembly and sink on
the device would be the next step if a large two-temperature case needs
it. Ranks stay refused for both (PM5, G10).

| | |
|---|---|
| Cases | `porous_schumann`, `porous_storage_charge`, `porous_sugar_batch_bed` (two temperatures), `taylor_couette_sector`, `rotating_drum_sector` (turned pairs, level 1 of their sweep) ([recipe 444](../recipes/gpu.md#gpu-g9-check)) |
| Check | `python3 tools/check/gpu_niche_g9.py`: the seven cases of the check reach the device on the `cuda` backend (no case code), the judges of the GPU steps run CPU against CPU with difference 0, tests `periodic.rs::turned_pair_is_not_refused_on_the_gpu` and `heat_pipe.rs::heat_pipe_is_not_refused_on_the_gpu` (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-21) |
| GPU run | Quadro RTX 4000 (gryz01) against the CPU of the same machine, 2026-12-21, `python3 tools/check/gpu_niche_g9.py --gpu`: Taylor-Couette sector 5e-12 of the range, drum sector 9e-13, Schumann bed 1e-10; 49k-cell sector, 200 iterations, 40.5 s CPU / 24.1 s GPU (1.68x, fields 5e-5); 70k-cell 3D store, 20 steps, 81.2 s / 28.4 s (2.86x, 2e-13). The honeycomb store and the sugar bed differ in the velocity by 0.4 and 0.7 of its range, as much as two CPU runs whose time step is one bit apart (0.42 and 0.53): their clear-gas flow is unconverged within the outer iterations of a step; they are judged on the two temperatures against five times that noise floor. Small cases are slower on the GPU (Schumann, 100 cells: 2.9 s CPU, 80 s GPU) |
| Chart | `python3 -m tools.plot.gpu_niche_g9 OUT RUN_DIR ...` (the run folders of the five cases on the CPU) |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

<a id="gpu-g5"></a>
## 447. Coupled radiation on the device

<img src="../figures/gallery/gpu_g5_radiation_calls.png" alt="Bar chart of the time of the radiation calls per bundle on an RTX 2080 for nine meshes, with the bundles on the CPU threads and on the GPU: on the two meshes of 256 000 cells the GPU takes 14.7 microseconds against 48 and 38, 3.27 and 2.61 times faster; on the small meshes of 1 600 to 8 000 cells it is as fast or slower, 0.24 to 1.00 times, and 1.49 times faster on the 176-cell annulus. The orange host part of a call is a few percent" width="1000" height="718">

Radiation is a large cost of a run once it is on (83 to 96 % of the five
shortened steady runs below, with a call of 100 000 or 200 000 bundles
every 10 iterations),
and until now a GPU run did not help: the Monte Carlo transport had a GPU
entry ([259](radiation.md#furnace)), but only for single radiation
calls. Inside a flow the bundles moved on the CPU threads beside the GPU
flow, and a device refused a cloud that scatters.

With `[run] backend = "cuda"` or `"hip"` the radiation coupling now keeps
one device for its radiation mesh (GPU plan G5): the walk mesh is uploaded
once, and every call lends the device to its bundles — a grey gas, each
grey gas of the weighted sum of grey gases, each g point of an FSCK or SLW
table, in a conjugate case or on the flow's own mesh. The scattering
coefficient and the asymmetry factor of a particle cloud are part of the
argument block of the transport kernel, so the fog droplets
([407z](fog.md#fog-optics)) scatter on the device as on the threads.

```toml
[run]
backend = "cuda"

[radiation]
regions = ["fluid"]
device = "auto"        # the default: the GPU of the flow; "cpu": the CPU threads beside it;
                       # "cpu-device-path": the data path of the GPU on the CPU threads
```

In this first part a call emitted its bundles on the host (emitters,
positions and directions from the scrambled Sobol points), sent them to
the device as flat records of 23 words, and read the integer tallies back;
since [457](#gpu-g5-emission) the device emits them itself. The tallies are whole
numbers of quanta, added with integer atomics, so their sums do not depend
on the order: a run gives **the same bits** wherever its bundles moved.
`result.json` → `radiation.device` names the device and books its
launches, its seconds and the bytes copied to and from it; the rest of
`radiation.seconds` is the host part of the calls.

**Measured on an RTX 2080** (gryz01, 2026-12-23, one run each), against the
bundles on the CPU threads of the same machine with the flow on the GPU:

| Case | Cells | Calls on threads (s) | Calls on device (s) | Speed-up |
|---|---:|---:|---:|---:|
| WSGG gas, CHT, 1M bundles | 256 000 | 231.14 | 70.65 | 3.27x |
| grey gas and walls, 1M bundles | 256 000 | 184.22 | 70.58 | 2.61x |
| grey walls, periodic gap, CHT | 176 | 3.04 | 2.04 | 1.49x |
| controlled bundles, march | 2 160 | 0.20 | 0.20 | 1.00x |
| WSGG gas, CHT | 4 000 | 8.22 | 9.31 | 0.88x |
| walls of the mesh, no solids | 4 000 | 8.09 | 9.62 | 0.84x |
| scattering fog | 3 200 | 1.33 | 1.67 | 0.80x |
| local WSGG, species | 8 000 | 4.88 | 13.02 | 0.37x |
| FSCK table, CHT | 1 600 | 0.60 | 2.49 | 0.24x |

All nine give the same bits. The device pays on a large mesh, where the two
whole runs take 86 and 84 s against 246 and 198 s with the bundles on the
threads. On a small mesh the threads of this machine are as fast or faster:
`[radiation] device = "cpu"` keeps the bundles there. Where the two cross,
between 8 000 and 256 000 cells, is not measured. The speed-up depends on the
CPU beside the card: on a Colab Tesla T4, whose threads took 10 to 26 times
longer for the same small calls, the seven small meshes ran 2.0 to 11x faster
on the device, with the same bits (2026-12-22).

The host part of a call, what a GPU cannot shorten, is 5 % on the large
meshes: [457](#gpu-g5-emission) emits the bundles on the device.

Not on the device: ranks (the coupling runs on one rank), the set-up of a
call (emitters, the mixtures of a local WSGG
gas, the table look-ups) and the energy rows the call feeds.

| | |
|---|---|
| Cases | `cht_concentric_pipes_radiation_periodic` (grey walls, periodic wrap), `cht_flue_gas_channel_wsgg` (WSGG), `cht_flue_gas_duct_fsck` (FSCK table), `cht_honeycomb_channel_radiation` (controlled bundles, transient march), `radiation_flue_gas_channel_walls` (walls of the mesh), `radiation_staged_channel_local_wsgg` (local WSGG with species), `fog_optics_duct` (scattering fog); shortened to 60 to 200 iterations or 20 steps |
| Check | `python3 tools/check/gpu_radiation.py --cpu-only --no-sizes`: all steps passed, 7 of 7 cases the same bits (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-21); tests `radiation_device.rs` (concentric pipes and WSGG channel: the report of the run on the device path equals that on the threads, the book counts every bundle), `fog.rs::fog_scatters_on_the_device_path`, `scattering.rs::a_device_scatters_as_the_threads`; the PTX module builds with the scattering arguments and passes the R10 check |
| GPU run | RTX 2080 (gryz01), 2026-12-23, `python3 tools/check/gpu_radiation.py`: all 62 steps passed (the tests of the feature, seven small and two large meshes, each the same bits); the runs are shortened, so most steady ones end unconverged ([recipe 447](../recipes/gpu.md#gpu-g5-check)) |
| Chart | `python3 -m tools.plot.gpu_radiation docs/figures/gallery target/gpu-radiation/radiation_summary.json` (the RTX 2080 run; the file is `gpu_radiation_calls.png`, kept here as `gpu_g5_radiation_calls.png`) |
<a id="gpu-g3"></a>
## 446. Moving meshes on the device: the all-speed terms and no kernel reload

<img src="../figures/gallery/gpu_g3_moving_mesh_copies.png" alt="Cell fields copied between device and host per step, before and after G3: relief valve 4654.7 to 2253.7, all-speed piston 3426.7 to 1421.9, low-Mach piston 636.8 to 583.4, engine piston bundle 412.7 to 373.4" width="814" height="312">

A deforming mesh (pistons, the engine motion bundles, the relief valve of
[430](moving-solids.md#relief-valve-gpu)) builds the flow solver again on
the moved mesh in every step. On a GPU two things made it slow
(GPU plan G3, measured on main before the change):

- **The all-speed terms went through the host on any moving mesh.** The
  device path of [435](#gpu-g1b) to [442](#gpu-g2) (pressure rows, flux
  correction, density refresh, energy source) ran only on a mesh at rest,
  because the host loops take the flux relative to the moving faces,
  ṁ − ρ_f Ḟ_f. On the relief valve (6,480 cells, 100 steps) that was about
  1,800 copies per step, 13 GB down over the 100 steps.
- **Every rebuild loaded the kernels again.** The new flow device opened a
  CUDA context and read and JIT-compiled the PTX file, twice per step (the
  flow executor and the scalar operators), which fits the host part of the
  mesh motion of 38 s on the GPU against 9 s on the CPU in 430.

What changed:

- **The relative flux on the device.** The rows take 1·ṁ + (−1)·ρ_f Ḟ_f
  formed from the grid mass flux the device already holds, the same
  operation as the host's ṁ − ρ_f Ḟ_f bit for bit; the flux correction
  takes its upwind cell from it (a new optional argument `carried` of the
  kernel entry `all_speed_fluxes`). The pressure work of the moving
  boundary faces in the time terms of the energy source reads the boundary
  pressures; the face loop stays on the device.
- **The grid mass flux of a density refresh** is a device product of the
  volume rates Ḟ_f (uploaded once per step) and the face densities the
  device holds since that refresh, instead of an upload per refresh; the
  Mach test of the face densities takes the relative flux formed the same
  way.
- **One kernel module per run.** The CUDA backends (flow, scalar
  operators, motion, radiation, chemistry, steam) take the module from a
  process-wide cache keyed by the GPU and the PTX file (its size and time:
  a rebuilt file is loaded anew); the HIP backends do the same with their
  code objects.

The results stay the same bit for bit: 26 cases compared array by array
with the build before the change, with the same exit status (every
moving-mesh case: the three valves on their own and the hydrogen valve on
the block grid, the pistons, the engine bundle, expression and layer
events, the free streams, the breathing channel on ranks; the sliding and
imprinting rotors; the all-speed cases at rest). The only difference is
the smoother's own time in the body record of the block valve's restart
file, a wall-clock number that differs between any two runs. Over the
moving-mesh rows of the sweep the copies fall by 8 to 59 % (relief valve
−52 %, all-speed piston −59 %, low-Mach piston −8 %, engine bundle −10 %);
the host-transfer test counts the all-speed files of the piston at 45.1
cell fields per outer iteration in 30 steps, 128.0 before.

Still on the host in every step of a moving mesh: the node motion of a
body (the motion device serves the bundles), the discretisation of the
moved mesh and the full multigrid setup of the new solver, and the copy of
the state into it. The multigrid could keep its hierarchy and refresh its
values across a move (as `multigrid_refresh = "values"` does at rest), but
that changes the numbers, so it is not done here. The density refresh
still reads the temperature, the pressure and the boundary temperature
once per refresh, as at rest. On several ranks a moving mesh keeps the
host loops.

| | |
|---|---|
| Cases | the moving-mesh rows of the sweep ([recipe 446](../recipes/gpu.md#gpu-g3-check)): `motion_piston_adiabatic`, `compressible_piston_adiabatic`, `engine_piston_bundle`, `relief_valve_cold_blowdown` (40 steps each), and the 250k moving piston of SIZES; 26 cases in the bitwise comparison (full CI cases, the valves shortened to 5 ms and 20 ms, one thread) |
| Check | `python3 tools/check/gpu_sweep.py --cpu-only --no-sizes --only moving`: all 14 steps passed, before (`--binary` of main 8ca5f38) and after; test `host_transfers.rs::all_speed_moving_mesh_stays_on_the_device` (piston, 30 steps: 45.1 cell fields per outer iteration in the all-speed files, 128.0 before, bound 70) (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-21). On a GPU: `python3 tools/check/gpu_before_after.py --before <commit before> --only moving` |
| GPU run | owner's RTX 2080 (gryz01, 2026-12-22), `gpu_before_after.py --before b44636e~1 --only moving` (before 5336c17, after main 7e0f9fe, which also holds later merges): all 10 steps passed, both sweeps 20 of 20. GPU over CPU speed-up, before → after: relief valve 1.14x → 1.59x (copies 4654.7 → 2253.7 cell fields per step, 11.9 → 8.0 % of the GPU run), moving all-speed piston at 250k cells 4.40x → 4.59x (3696.6 → 1528.5 per iteration, 3.2 → 1.5 %). The three small cases stay slower on the GPU than on the CPU: low-Mach piston 0.14x → 0.22x, all-speed piston 0.14x → 0.21x (3431.1 → 1423.5 copies), engine bundle 0.33x → 0.61x (copies 1.5 → 2.4 % of a run that got shorter) |
| Chart | `python3 -m tools.plot.gpu_sweep OUT after.json --before before.json` (before: the same sweep with `--binary` of main 8ca5f38) |
<a id="gpu-g6"></a>
## 449. The LES add-ons on the device

<img src="../figures/gallery/gpu_g6_les_addons_copies.png" alt="Cell fields copied between device and host per step, before and after G6: heated wall model 119.8 to 60.3, shielded sigma blend 112.4 to 42.2, DDES with the shear-layer length 72.8 to 42.2, wall model with filter and TSSC 50.5 to 29.6, wall model 50.5 to 29.6" width="800" height="346">

The subgrid models of an LES have been kernel entries since LES6, but
three add-ons of a scale-resolving run still went through the host every
step ([audit of 2026-12-19](../verification/status.md), rows `les.hybrid`,
`les.synthetic-inflow`, `les.wall-model`): the hybrid module downloaded
the nine components of the velocity gradient for the shear-layer-adapted
length and the eddy viscosity for the shielded blend; the synthetic
inflow summed its eddies per inlet face on the host and uploaded the
boundary velocity of the whole mesh; the wall model downloaded the
velocity, its boundary values and the subgrid viscosity, walked its
columns on the host and uploaded the wall viscosity and the corrected
subgrid viscosity. On the owner's RTX 2080 (2026-12-20) the wall-modelled
channel reached 1.55 times the CPU where the other LES rows reached 4.7 to
10.6. After G6 it reaches 4.4 times on the same card (GPU run in the
table below).

GPU plan G6 moves the three loops into kernel entries (one body for the
CPU, NVIDIA and AMD, `crates/foehncraft-kernels/src/les.rs`):

- **Hybrid RANS-LES** (`hybrid_tilting`, `hybrid_length`, `hybrid_blend`):
  the vortex-tilting measure per cell, its mean over the face neighbours,
  F_KH and Δ_SLA = F_KH · (largest distance of the face centroids turned
  by the vorticity direction) / √3, and the shielded blend
  ν_t = f_d ν_σ + (1 − f_d) ν_RANS. The lengths of the mesh go up once at
  the start; nothing crosses per step.
- **Synthetic inflow** (`synthetic_inflow`): per inlet face the sum over
  the eddies (tent functions of SEM, or the curl of the vector potential
  of the divergence-free method), the Cholesky factor of the Reynolds
  stresses and U + a u′ written into the boundary velocity on the device.
  The eddies move and are redrawn on the host (6 values each go up); the
  inlet faces come back for the host's copy of the boundary values. The
  boundary velocity of the whole mesh is no longer uploaded every step.
- **Wall model** (`wall_model_columns`, `wall_model_cells`): per wall face
  the velocity at the exchange cell, the time filter, u_τ of the
  equilibrium wall law, μ_w, and for TSSC the running averages and the
  corrected subgrid viscosity of the cells below the exchange point. The
  filter state and the averages live on the device; the density and the
  viscosity of the columns go up when they change.
- **Thermal wall model**: reads the diffusivity, the scalar at the wall
  and exchange cells and the boundary coefficients of its wall faces by
  index and writes them back by index (new entry `put`,
  `FlowDevice::scatter`) instead of whole fields.

The results stay the same bit for bit on the CPU: 13 short runs compared
array by array with the build before the change, with the same exit
status (the wall model plain, with the time filter, with TSSC, heated and
on 4 ranks; the synthetic inflow with both methods and on 4 ranks; IDDES,
DDES with Δ_SLA, shielded σ with both lengths, DDES with Δ_SLA on 3
ranks). The chart shows the rows of the sweep that changed by more than
5 %: the modules of the wall model copy 1.3 cell fields per step instead
of 22.3, the hybrid module its lengths once instead of 30 to 70 fields
every step. The synthetic inflow copies as many bytes as before on this
small box (29.4 fields per step: the eddies up and the inlet faces back
weigh about what the boundary upload did); what moved to the device is
the loop over faces × eddies, which shows no gain in the GPU run of this
box (see the table).

Still on the host: the wall model on several ranks (its columns cross
rank borders; every rank updates all columns) and TSSC on a mesh where
two columns share a cell; columns deeper than 24 cells; the first update
of a synthetic inflow, and every update on a deforming mesh or after
another part of the solver has uploaded the boundary velocity; the
thermal wall model on ranks. What remains per step in these runs is the
state copy of the transient ledger and monitors (`simplec.rs`, about 27
fields), which is not an LES add-on.

| | |
|---|---|
| Cases | `les_channel_wmles_re1000` (plain and with `time_filter`, `tssc`), `les_channel_wmles_heated_re1000`, `les_channel_iddes_re1000` (IDDES and with `model = "ddes"` or `"shielded-sigma"`, `length = "sla"`), `les_synthetic_inflow_box` (both methods); on ranks `les_wmles_channel_inflow_ranks`, `les_inflow_box_ranks` ([recipe 449](../recipes/gpu.md#gpu-g6-check)) |
| Check | `python3 tools/check/gpu_sweep.py --cpu-only --no-sizes --only les:`: all 35 steps passed, before (`--binary` of main 8ca5f38) and after; kernel tests `cargo test -p foehncraft-kernels les` (3 passed); the PTX module builds with the 7 new entries and passes the R10 check (`python3 gpu/ptx-kernels/build.py`, `python3 -m tools.check.kernels`) (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-21). On a GPU: `python3 tools/check/gpu_before_after.py --before <commit before> --only les: --no-sizes` |
| GPU run | RTX 2080 (owner's machine, 2026-12-22), same card before (add1497) and after (main 42e9052), `gpu_before_after.py --before 0997c9f~1 --only les: --no-sizes`: all 16 steps passed, both sweeps 38 of 38 with the CPU = GPU check of all 11 LES rows. Speed-up over the CPU before and after: wall model 1.57x to 4.43x, with filter and TSSC 1.57x to 4.63x, heated 1.53x to 4.29x, DDES with Δ_SLA 8.91x to 10.82x, shielded σ 6.75x to 10.86x; the fields copied per step are those of the chart. No gain for the synthetic inflow on this box (4.70x to 4.86x, SEM 4.94x to 4.71x), which is the scatter of the rows G6 did not touch (σ model 9.91x to 9.83x, dynamic procedure 9.23x to 9.44x, RK3 8.91x to 9.06x, IDDES 10.90x to 10.99x). Heated wall model: the run books 46.6 % of its time as copies (1.8 % before), which is the wall model kernel, not a copy: the read-back of u_τ (one number per wall face) waits for it. Traced on the same card on 2026-12-23 with a wait before and after the kernel: kernel 1.40 s of the 3.18 s of the heated run (44 %) and of the 2.88 s of the plain run (49 %), 17.7 ms per call for 1,536 wall faces; wait for the kernels before it 0.03 s, read-back 0.001 s. Its cause and the cheaper solve: [wall-modelled LES](les.md#les-wall-model). With that solve (#498) on the same card, 2026-12-24, `gpu_before_after.py --before 2434bb3~1 --only "wall model"` (before 4b3407b, after main 92f49f0; both sweeps 17 of 17): plain 4.61x to 6.63x over the CPU, with filter and TSSC 4.43x to 6.60x, heated 4.40x to 5.83x (time booked as copies 45.7 to 18.8 % of the run), channel with 262k cells 7.07x to 8.07x; the fields copied per step are unchanged |
| Chart | `python3 -m tools.plot.gpu_sweep OUT after.json --before before.json` (before: the same sweep with `--binary` of main) |
<a id="gpu-g7"></a>
## 445. The chemistry of the cells on the GPU: a pressure and a forcing per cell

<img src="../figures/gallery/gpu_g7_table_copies.png" alt="Cell fields copied per outer iteration in a turbulent hydrogen jet flame with a flamelet table (8250 cells), by function: refresh_species 142.6, solver 64.2, species_face_molar 46.4, species_face_flux 44.1, species_turbulent_gamma 40.2, refresh_energy 33.2, set_reaction_with 21.0, set_field_gamma 16.8; the table and its sources 8 %, the species mixture 61 % of 463 fields per iteration" width="800" height="384">

The GPU had a stiff reactor since SF2b ([gallery 16](#gpu-flow) and the
reacting-flow cells of [species](species.md#reacting-flow-cells)): the PTX
entry `chemistry_react` runs the kernel body of the CPU threads, one GPU
thread per cell, bitwise with the CPU. It took one pressure for all
cells and no forcing, so two kinds of case were refused on a GPU:

- **the stiff reactor of the all-speed form** (`interaction = "laminar"`,
  `"pasr"` or `"edc"` with `[energy] density = "compressible"`), whose
  cells react at their own pressure: CMP001;
- **balanced splitting** (`[chemistry] splitting = "balanced"`, D438),
  whose reactor of each cell carries the transport rate of the cell:
  CHM003.

GPU plan G7 gives the argument block of the entry a pressure per cell and
a forcing per cell (species + 1 values), each empty when not used, and
calls the one body `react_cell_forced` with them. The CPU threads take the
same path (`device::Launch`, `react_cpu_launch`), so the reactors give the
same bits on the GPU as on the CPU, also at a pressure per cell and with a
forcing; the kernel test `the_entry_gives_the_bits_of_the_cell_body`
checks the entry against the body with both. Both refusals are gone: the
closed hydrogen vessel, the supersonic hydrogen combustor of Burrows and
Kurkov (PaSR), the planar lean hydrogen flame and the flame in a cold tube
(both balanced) pass every case check on `cuda` and `hip`. The cells whose
forced reactor fails or overdraws a species still take the reactor alone
on the CPU threads (a few cells per step).

**The flamelet table stays on the host, by measurement.** The plan listed
a table lookup on the device. A CPU run of the turbulent hydrogen jet flame
with a table (`jet_flame_hydrogen_table`, 40 iterations; the copies are
booked by source line, GPU plan G0, and are the same on every device)
copies 463 cell fields per outer iteration. The lookup itself downloads
one (Z and C), and the sources and diffusivities it sets add 38: 8 % of
the copies, while the species mixture that every species case carries
(mixture properties, face composition, turbulent diffusivities) is 61 %.
A lookup on the device (variances from gradients, the stretch axis, the
heat-loss levels) would save at most that 8 %; the species mixture
assembly is the item that pays, and it is shared with every species case.

| | |
|---|---|
| Cases | `hydrogen_closed_vessel`, `supersonic_hydrogen_burrows_kurkov`, `flame_hydrogen_air_phi04_konnov`, `flashback_hydrogen_tube_konnov` (refused on a GPU before); `jet_flame_hydrogen_table` for the chart |
| Check | `python3 tools/check/chemistry_gpu.py` ([recipe 445](../recipes/gpu.md#gpu-g7-check)): the kernel entry, the case checks, the four cases accepted on `cuda`, the judges against themselves (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-21). On a GPU: `python3 tools/check/chemistry_gpu.py --gpu`: the example `chemistry_gpu` (4096 methane-air cells, GRI-Mech 3.0 and Jones-Lindstedt, one interval, an interval per cell, a pressure per cell, a forcing: 8 rows bitwise) and the four cases on CPU and GPU |
| GPU run | gryz01, Quadro RTX 4000, 2026-12-22 (maintainer): the example 8 of 8 rows bitwise, the GPU at most 0.5 times as fast per cell as that machine's CPU threads; planar flame (120 cells) within 5·10⁻¹¹ of the CPU, 10.5 s on the CPU and 122.9 s on the GPU; flame in a cold tube within 5·10⁻¹⁰, 52.2 and 61.1 s. The two all-speed cases differed in fields dominated by rounding (heat release of the vessel at equilibrium, chemical time), where two CPU runs with a start temperature 10⁻¹³ apart differ as much; the check now judges them against that scatter. Rerun 2026-12-23: the closed vessel passes (14 fields within 3·10⁻¹⁴). The combustor agrees after 1 iteration (all 35 fields within 10⁻³, one renewal of the reactors), and parts from the second iteration on; the laminar flow without chemistry does so too (8·10⁻³ in the density at 5 iterations) and agrees at 11 iterations once the linear solves are tight, so the paths differ by the loose linear solves of the coupled algorithm. The converged combustor was not compared on a GPU; the check compares 1 iteration |
| Chart | `python3 -m tools.plot.gpu_g7_table_copies OUT target/g7-table/flow.json` after `foehn flow examples/cases/flow/jet_flame_hydrogen_table.toml --backend cpu --ranks 1 --out target/g7-table --set solver.max_iterations=40` (table from `foehn chemistry table examples/cases/chemistry/table_hydrogen_nitrogen_konnov.toml`, 11 s) |

Not in G7: the state of the reacting cells still goes from the flow's
device through the host to the chemistry's device each step (a second
CUDA context; one device for both is the next saving for big mechanisms),
and a block of threads per cell for mechanisms with many species.

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

<a id="gpu-g8"></a>
## 451. The copies of a spray run: gas for the parcels, values at spray cells

<img src="../figures/gallery/gpu_g8_spray_copies.png" alt="Cell fields copied between device and host per time step, before and after: evaporating spray 2380.7 to 1052.5, ECN Spray G 972.5 to 489.2, two-way heat 819.6 to 232.0, two-way momentum 470.1 to 97.1, KH-RT breakup 313.1 to 75.7" width="800" height="346">

The parcels of a spray are tracked on the host on every backend: on a GPU
the gas goes to the host for each parcel pass and the sources of the drops
come back. The sweep of [431](#gpu-sweep) had one spray model (one-way
parcels in a duct), and the run-time table did not show the time of the
parcels at all. Measured first (GPU plan G8, 15 spray and fog cases,
30 to 60 steps, CPU dry run):

- A spray with two-way coupling copied 330 to 2700 whole cell fields per
  time step, where a plain transient run copies about 30. About half of
  it was the whole host state of the flow (velocity, pressure, both
  gradients, fluxes, boundary values), built twice per parcel pass and
  once more per step without a reader; the momentum sources downloaded
  twelve fields and uploaded nine per assembly to change the rows of the
  few cells that hold drops.
- The parcel passes take 2 to 55 % of the wall time of a CPU run (ECN
  chamber 55 %, heptane evaporation 42 %, evaporating spray 23 %, two-way
  jet 11 to 19 %, Spray G in its first 20 steps 2 %). On a GPU, where the
  flow is several times faster, this share grows accordingly: it is the
  part of a spray run a GPU does not speed up yet.

This step takes the copies (the parcels themselves stay on the host, see
below):

- **Gas for the passes**: velocity, its gradient and the two turbulence
  variables only (the mass flux when a vapour inflow needs it); no
  pressure, pressure gradient or boundary values. One download per pass.
- **Coupling lag and closing step** read velocity, temperature and vapour
  fraction at the cells that hold sources (`gather_many`: an index list
  and the packed values cross, not the fields).
- **Momentum, species and turbulence rows** of the spray: the device
  copies or clears the source buffers, the host gathers the rows of the
  spray cells, applies the same arithmetic and scatters them back
  (`scatter_many`). Two new kernel entries, `pick_at` and `put_at`, with
  index lists in reusable buffers (the lists change every pass, so they
  are not cached like those of `gather`).
- **Run-time table**: four spray rows (gas for the parcels, parcel passes,
  sources and lag, closing step and output), so the host share of a spray
  run can be read from every `flow.json` and log.

The results stay the same bit for bit: 15 cases (one-way, two-way
momentum and heat, dispersion, evaporation, condensation, breakup,
distortion, ECN Spray A chamber and Spray G, heptane, both dryers, the
device injector, the fog plume) compared array by array with the build
before the change. The copies per step (the five models of the chart
from the sweep, the others from the comparison runs):

| Case | Before | After |
|---|---:|---:|
| `spray_two_way` (momentum) | 470 | 97 |
| `spray_breakup` (KH-RT) | 313 | 76 |
| `spray_dispersion` | 358 | 89 |
| `spray_cooling` (heat) | 820 | 232 |
| `spray_a_distortion` | 501 | 190 |
| `spray_heptane_evaporation` | 894 | 360 |
| `spray_g_g1` (ECN Spray G) | 973 | 489 |
| `spray_chamber_ecn` | 1496 | 645 |
| `spray_evaporation` | 2381 | 1053 |
| `spray_condensation` | 2678 | 1487 |
| `spray_sugar_flash_dryer` | 1423 | 760 |
| `spray_duct`, `spray_multihole_device` (one-way) | 107, 51 | the same |

What an evaporating spray still copies is no longer the spray: the
mixture properties of the species and energy equations (`scalar.rs`:
mixture density, diffusivities, h_s(T, Y) and the species fluxes) are
computed on the host in every run with species; the fog plume without a
single parcel copies 1645 fields per step. Of the spray itself remain the
gas per pass (12 to 16 fields), the mass source of evaporation and whole
temperature and vapour fields for the heat and mass exchange.

Not in this step: the parcels on the device. Tracking, drag, heat and
evaporation, breakup, wall interaction and collisions of each pass run on
the CPU threads beside the GPU flow; their kernels are single source
(`walk`, `particle`, `evaporation`, `breakup`, `distortion`,
`wet_particle`), the pass that strings them together with its records,
children and exact sums per cell is not a device entry yet.

| | |
|---|---|
| Cases | the sweep models of the chart ([recipe 451](../recipes/gpu.md#gpu-g8-check)): `spray_two_way`, `spray_cooling`, `spray_evaporation`, `spray_breakup`, `spray_g_g1` (40 or 20 steps), two models with many parcels per cell that were added after the chart (`spray_chamber_ecn`: 1618 to 702 fields per step, 45 % of the CPU run in the parcel passes; `spray_a_distortion`: 442 to 173, 18 %) and two sizes (`spray_two_way` at 288k cells, `spray_breakup` at 205k); 15 cases in the bitwise comparison (30 to 60 steps) |
| Check | `python3 tools/check/gpu_sweep.py --cpu-only --no-sizes --only sprays`: all steps passed, before (`--binary` of main 8ca5f38) and after; test `host_transfers.rs::a_two_way_spray_copies_the_gas_of_its_parcels_only` (two-way jet, 20 steps: 100.1 cell fields per step over all files, bound 150; 37.9 from the spray module, bound 60); the six sweep runs bit for bit those of the main build (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-21). On a GPU: `python3 tools/check/gpu_before_after.py --before <commit before> --only sprays` |
| GPU run | not yet: the numbers above are CPU dry runs (the counts are the same on every device). The sweep prints, per spray model, the share of the GPU run spent in the parcel passes on the host |
| Chart | `python3 -m tools.plot.gpu_sweep OUT after.json --before before.json` (before: the same sweep with `--binary` of the build before the change) |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

<a id="gpu-g8-parcels"></a>

## 455. The parcels of a spray tracked by a kernel on the flow device

<img src="../figures/gallery/gpu_g8_parcel_kernel.png" alt="Cell fields copied between device and host per time step, before and after: two-way jet at 288,000 cells 108.7 to 73.2, one-way parcels in a duct 106.5 to 68.0, two-way jet at 4500 cells 97.1 to 85.4" width="800" height="267">

After [451](#gpu-g8) the parcels of a spray still ran on the CPU threads
beside a GPU flow, and each parcel pass fetched the gas they see (12 to
16 cell fields). A pass is a pure function per parcel (D247): the parcel,
the frozen gas and the mesh go in, the parcel at the end of the step and
its exchange records come out. This step makes that function a
single-source kernel (`foehncraft_kernels::parcel_track`) and runs it as
an entry of the flow device, one thread per parcel on a GPU, where the
velocity and its gradient already are.

- **What the kernel covers (stage 1)**: sphere drag, gravity, the heat
  exchange of a drop that does not evaporate, the sub-steps limited by
  Courant number and Reynolds change, the walk from face to face on
  hexahedral, tetrahedral and polyhedral cells, stick, escape, rebound
  and mirror boundaries, and the exchange records of the two-way
  coupling. Evaporation, breakup, distortion drag, turbulent dispersion,
  wet solids, collisions and datum surfaces are not covered yet: a spray
  with one of them takes the tracker of the host for all its parcels, as
  before.
- **Coverage is never a matter of correctness**: the kernel reports a
  parcel it cannot finish (a start point outside the cells it knows, a
  walk that leaves the mesh), and the unchanged tracker of the host
  follows that parcel from its start. The CPU pass calls the same kernel
  body, so a CPU run takes the path of a GPU run.
- **Same bits**: the kernel mirrors the host tracker operation by
  operation. 167,400 parcel tracks on three kinds of cells, one-way and
  two-way, with and without heat, agree with the host tracker in every
  bit; 15 spray and fog cases agree with the build before array by array.
- **A pass on the device**: the packed parcels go up (18 numbers each),
  their results come back (28 numbers and 11 per exchange record). The
  first launch gives every parcel the records that 19 of 20 parcels of
  the last pass needed; the few that crossed more cells run once more
  with four times the room. The temperature is read from the buffer of
  the energy equation; c_p and k go up when they change. When no parcel
  is given back, no gas field comes to the host: the frozen velocity,
  temperature and turbulence of the sources are gathered at the spray
  cells, and the step of a one-way spray builds no host state.

| Case (CPU dry run) | Cells | Copied cell fields per step, before | After | Parcel tracks on the device |
|---|---:|---:|---:|---:|
| `spray_two_way`, 288k size | 288,000 | 108.7 | 73.2 | 100 % |
| `spray_duct` (one-way) | 1600 | 106.5 | 68.0 | 100 % |
| `spray_multihole_device` (one-way, 30 steps) | 9600 | 50.5 | 32.4 | 100 % |
| `spray_two_way` | 4500 | 97.1 | 85.4 | 100 % |
| `spray_cooling` (heat) | 2000 | 232.0 | 223.2 | 100 % |

On a mesh of a few thousand cells with several hundred parcels the packed
results are about as many numbers as the gas fields were (the two small
two-way cases: 98 to 98 and 232 to 238 fields per step over 60 steps, a
little fewer over the 40 steps of the sweep); on the mesh sizes a GPU is
used for they are a small part, and the 288k jet copies a third less.
What a GPU gains beyond the copies is the tracking itself, which no
longer waits on the CPU threads: that needs the GPU run below. The spray
rows of the run-time table (`timings.spray`) now count the parcel tracks,
those the kernel followed and those that ran on the flow device.

Not covered in this step, in the order planned: turbulent dispersion
(covered since [460](#gpu-g8-dispersion)), heat and mass exchange of
evaporating drops (covered since [461](#gpu-g8-evaporation)), breakup
with child parcels, the per-cell sums of
the sources on the device (then the records stay there too), collisions.
The sprays where the parcels take most of the run (ECN Spray A chamber:
50 % of a CPU run) evaporate and break up, so they still take the host
tracker; this step is the frame they will move into.

| | |
|---|---|
| Cases | `spray_duct`, `spray_multihole_device`, `spray_two_way`, `spray_cooling` (covered; the sweep models with 40 steps) and `spray_two_way` at 288k cells; 15 cases in the bitwise comparison (30 to 60 steps), eleven of which keep the host tracker |
| Check | `cargo test --release -p foehncraft-particles --test kernel_tracker` (both trackers on every parcel, bit for bit); `host_transfers.rs::the_parcels_of_a_covered_spray_move_on_the_flow_device` (all tracks on the device; one-way: no host state for the spray; two-way jet: 20 fields per step from the spray module, 38 before); `python3 tools/check/gpu_sweep.py --cpu-only --no-sizes --only sprays`: all steps passed; 15 cases bit for bit those of the build before (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-21). [Recipe 455](../recipes/gpu.md#gpu-g8-parcels-check) |
| GPU run | RTX 2080, 2026-12-22 (all stages together, [461](#gpu-g8-evaporation-gpu)): where the kernel runs it is slower than the host tracker, so `[spray] tracker = "kernel"` now selects it and the host is the default |
| Chart | `python3 -m tools.plot.gpu_sweep OUT after.json --before before.json` (the three rows that changed by more than 5 %) |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

<a id="gpu-g8-dispersion"></a>

## 460. Turbulent dispersion of the parcels in the kernel on the flow device

<img src="../figures/gallery/gpu_g8_parcel_dispersion.png" alt="Cell fields copied between device and host per time step, before and after: the dispersion case at 4500 cells 87.5 to 78.8, at 162,000 cells 87.3 to 62.9" width="800" height="229">

The tracking kernel of [455](#gpu-g8-parcels) left out the turbulent
dispersion, so a spray with `dispersion = "eddy-lifetime"` kept the
tracker of the host and fetched the gas for every pass. This stage puts
the eddies into the kernel.

- **What an eddy needs**: a parcel in a turbulent cell sees the mean gas
  velocity plus a fluctuation σ z, σ² = 2k/3, with three standard normal
  numbers z per eddy, for the interaction time of Gosman and Ioannides
  (the eddy lifetime, or the time the drop needs to cross the eddy). k
  and ω or ε are buffers of the turbulence model on the device; the
  kernel reads them there.
- **The random numbers come from the host**: the host tracker draws z
  from a keyed generator (parcel identity, eddy count) with a logarithm
  and a cosine of the standard library. Formed on a device these would
  differ in the last bit, and with them every dispersed spray. So the
  host draws the numbers of the next eddies of each parcel and packs
  them behind the parcel (three per eddy); the kernel only multiplies
  them with σ. The bits of a run stay, on every device.
- **How many eddies**: the first launch gives every parcel the eddies
  that 19 of 20 parcels of the last pass entered, and one more. A parcel
  that enters more reports it and runs once more with four times as
  many, up to the 33 a pass allows (D243: the 33rd lasts to the end of
  the pass). The same rounds give it more exchange records.
- **Same bits**: 167,400 parcel tracks with dispersion on hexahedral,
  tetrahedral and polyhedral cells (1.9 million eddies; eddies that
  outlive a step and eddies a hundred times shorter, a slab without
  turbulence, planar and in space, one-way and two-way) agree with the
  host tracker in every bit; 15 spray and fog cases agree with the build
  before array by array.

| Case (CPU dry run) | Cells | Copied cell fields per step, before | After | Parcel tracks on the device |
|---|---:|---:|---:|---:|
| `spray_dispersion`, 162k size (30 steps) | 162,000 | 87.3 | 62.9 | 100 % |
| `spray_dispersion` (40 steps) | 4500 | 87.5 | 78.8 | 100 % |

At 162k cells the spray module copies 2.9 cell fields per step where it
copied 23.8 (40 steps); what is left of the run's copies is the flow
solver's own. On the 4500-cell case with several hundred parcels the
packed parcels are again about as many numbers as the gas fields were
(over 60 steps 88.7 to 88.2), as in 455. The parcel passes of that small
case take about a fifth more CPU time than with the host tracker (0.28 to
0.34 s of a 3 s run): one parcel in twenty runs twice. On a GPU the
passes no longer wait on the CPU threads; that needs the GPU run below.

Still on the host tracker: sprays with evaporation (covered since
[461](#gpu-g8-evaporation)), breakup, distortion drag, wet solids or
datum surfaces.

| | |
|---|---|
| Cases | `spray_dispersion` (two-way, SST k-ω, planar; the sweep model with 40 steps) and at 162k cells (`mesh.generate.cells=[900,180,1]`, 30 steps); 15 cases in the bitwise comparison |
| Check | `cargo test --release -p foehncraft-particles --test kernel_tracker` (both trackers on every parcel, with and without dispersion, bit for bit); `host_transfers.rs::the_parcels_of_a_covered_spray_move_on_the_flow_device` (dispersion: all tracks on the device, 12 fields per step from the spray module, 28 before); `python3 tools/check/gpu_sweep.py --cpu-only --only dispersion`: all steps passed with the build before and after (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-21). [Recipe 460](../recipes/gpu.md#gpu-g8-dispersion-check) |
| GPU run | RTX 2080, 2026-12-22 (all stages together, [461](#gpu-g8-evaporation-gpu)): CPU = CUDA to 3.6e-13 and 5.2e-5 (162k); the parcel passes take 22 % of the 4500-cell run and 5.5 % at 162k cells on the kernel |
| Chart | `python3 -m tools.plot.gpu_sweep OUT after.json --before before.json` |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

<a id="gpu-g8-evaporation"></a>

## 461. Evaporating drops in the parcel kernel on the flow device

<img src="../figures/gallery/gpu_g8_parcel_evaporation.png" alt="Cell fields copied between device and host per time step, before and after: the evaporation case at 162,000 cells 1146.8 to 1062.7, the heptane case at 2000 cells 372.6 to 515.2" width="800" height="229">

The tracking kernel of [455](#gpu-g8-parcels) and
[460](#gpu-g8-dispersion) left out drops that evaporate, so every spray
with `[spray.evaporation]` kept the tracker of the host. This stage puts
the heat and mass exchange of the drops into the kernel.

- **What the kernel does now**: the d² law of a sub-step with frozen
  coefficients (Ranz-Marshall or Abramzon-Sirignano), Raoult's law at the
  drop surface with the vapour pressure of water or of a library liquid,
  the gas properties of the film by the 1/3 rule (vapour and up to six
  carrier gases, mixed as on the host: one source for both), the
  sub-step limits of the drop (change of d², change of the drop
  temperature, the last sub-step of a vanishing drop), drops that take
  up vapour (condensation), and the vapour, its slope, the vapour
  fraction the drop saw and the latent heat in the exchange records.
- **What it reads where it is**: the vapour fraction is the buffer of
  the species equation and the temperature that of the energy equation;
  neither comes to the host for the parcels. The molar mass of the gas
  without the vapour and the diffusivity of the vapour are still formed
  on the host from the mixture and go up once per pass (two cell
  fields).
- **A parcel goes on where it stood**: a launch gives every parcel room
  for the exchange records and the eddies that three of four parcels of
  the last pass needed. Until now a parcel that needed more was tracked
  again from its start with more room; with evaporating drops that was
  a fifth of the work twice, and room for 19 of 20 parcels was three
  times what a pass filled. Now such a parcel stops at the start of the
  sub-step that found no room and comes back with what it has; the next
  round takes it from there (its time left, the tetrahedron of its
  walk, its sums) with twice the room. No sub-step is computed twice,
  and the bits are those of a parcel followed in one go.
- **The saturation limiter stays on the host** (D253): it needs the
  temperature, the vapour and the face fluxes of the whole mesh. With
  every parcel tracked on the device it now takes only these, no
  velocity, gradient or turbulence (14 cell fields per pass less).
- **Same bits**: 191,123 tracks of evaporating and condensing drops on
  hexahedral, tetrahedral and polyhedral cells (one-way and two-way,
  both evaporation models, with and without the film rule, water and
  n-heptane, with dispersion) agree with the host tracker in every bit;
  so do 630 passes run in 1936 rounds that start with room for two to
  four records and one or two eddies. 15 spray and fog cases agree with
  the build before array by array.

| Case (CPU dry run) | Cells | Copied cell fields per step, before | After | Of these the spray module, before | After | Parcel tracks on the device |
|---|---:|---:|---:|---:|---:|---:|
| `spray_evaporation`, 162k size (10 steps) | 162,000 | 1146.7 | 1062.7 | 122.3 | 53.5 | 100 % |
| `spray_evaporation` (40 steps) | 2000 | 1052.5 | 1081.1 | 119.9 | 162.3 | 100 % |
| `spray_heptane_evaporation` (40 steps) | 2000 | 372.6 | 515.2 | 46.9 | 195.2 | 100 % |
| `spray_chamber_ecn` (60 steps) | 6400 | 645.1 | 967.1 | 67.4 | 397.6 | 100 % |

Read the table with the mesh size in mind. On the 162k-cell duct the
spray module copies less than half of what it did. The small cases hold
about as many parcels as cells (the chamber more), and there the packed
parcels with their exchange records (15 numbers per sub-step) are more
numbers than the gas fields the host tracker fetched: the copies of
these cases go up. The copies an evaporating spray run is made of are
not the spray's in either case: about 1000 fields per step come from the
mixture refresh of the species and energy equations.

What this stage buys is where the work runs: the parcel passes are 17 to
55 % of the CPU time of these runs, and they now run as a kernel of the
flow device with one thread per parcel. On the CPU device they take 7 to
30 % longer than with the host tracker (60 steps, four threads:
`spray_evaporation` 2.0 to 2.6 s of a 9 s run, the ECN chamber 14.0 to
16.0 s of 25 s; on one thread 7 to 12 %): the rounds, the packing and
the copies are work the host tracker does not have. The dispersion case
of [460](#gpu-g8-dispersion) is back at the time of the host tracker
(0.31 and 0.32 s), since no parcel runs twice. On a GPU the passes no
longer wait on the CPU threads; how much that is worth needs the GPU run
below.

Still on the host tracker: sprays with the Peng-Robinson surface or the
real-fluid film, breakup, distortion drag, wet solids or datum surfaces.
The exchange records still come to the host, where the sources are
summed (next: the sums on the device, which removes the largest copy of
this stage).

<a id="gpu-g8-evaporation-gpu"></a>

**On a GPU the kernel is slower than the host tracker.** One RTX 2080,
before G8 (host tracker) and after it (kernel), nanoseconds per cell and
step of the GPU run; the CPU times of the two builds are within a few
percent of each other:

| Case | Cells | GPU before | GPU with the kernel | Parcel passes, share of the run |
|---|---:|---:|---:|---:|
| evaporation | 2000 | 123,809 | 1,479,071 | 93 % |
| heptane evaporation | 2000 | 48,321 | 330,412 | 87 % |
| ECN Spray A chamber | 6400 | 39,507 | 697,706 | 97 % |
| two-way heat | 2000 | 35,457 | 52,952 | 36 % |
| two-way momentum | 4500 | 14,600 | 20,755 | 34 % |
| dispersion | 4500 | 10,416 | 12,587 | 22 % |
| evaporation, 162k size | 162,000 | 27,851 | 32,463 | 24 % |
| two-way, 288k size | 288,000 | 4888 | 3898 | 8 % |

(The last row gains from the fewer copies of [451](#gpu-g8), not from the
kernel.) A spray holds a few thousand parcels, each a long serial walk in
double precision: too few threads of too much work for this card. The
stages were built and judged on a CPU, where the kernel runs the same
body. So **the host tracker is the default again**;
`[spray] tracker = "kernel"` selects the kernel, with the same numbers
bit for bit. The two evaporating cases that differ between CPU and GPU
(1.3e-2 and 1.0e-2 of the range) did so by the same amount before G8, and
two CPU runs with one input one bit apart differ by as much: the sweep now
judges them against that noise.

**With the host tracker as the default** the same card, with the sweep of
the build after (52 of 52 steps passed), takes the time of the runs before
G8 or less (the 1600-cell duct 0.4 % more); the copies that
[451](#gpu-g8) removed are gone:

| Case | Cells | GPU before G8 | GPU with the kernel | GPU now |
|---|---:|---:|---:|---:|
| evaporation | 2000 | 123,809 | 1,479,071 | 119,400 |
| heptane evaporation | 2000 | 48,321 | 330,412 | 47,039 |
| ECN Spray A chamber | 6400 | 39,507 | 697,706 | 37,110 |
| two-way heat | 2000 | 35,457 | 52,952 | 33,781 |
| two-way momentum | 4500 | 14,600 | 20,755 | 13,500 |
| dispersion | 4500 | 10,416 | 12,587 | 9612 |
| evaporation, 162k size | 162,000 | 27,851 | 32,463 | 24,705 |
| two-way, 288k size | 288,000 | 4888 | 3898 | 3610 |

The parcel passes on the host take 13 to 37 % of the small evaporating
runs and about 1 % of the runs above 100,000 cells.

| | |
|---|---|
| Cases | `spray_evaporation` (water, two-way, with the saturation limiter), `spray_condensation`, `spray_heptane_evaporation` (library liquid), `spray_chamber_ecn`; the 162k size row (`mesh.generate.cells=[900,180,1]`, 10 steps); 15 cases in the bitwise comparison |
| Check | `cargo test --release -p foehncraft-particles --test kernel_tracker` (both trackers on every parcel, in one go and in rounds with little room, bit for bit); `host_transfers.rs::the_parcels_of_a_covered_spray_move_on_the_flow_device` (evaporation: all tracks on the device); `python3 tools/check/gpu_sweep.py --cpu-only --only evaporation`: all steps passed with the build before and after (Intel Xeon, 4 virtual cores, shared cloud machine, 2026-12-21). [Recipe 461](../recipes/gpu.md#gpu-g8-evaporation-check) |
| GPU run | RTX 2080, 2026-12-22: [the table below](#gpu-g8-evaporation-gpu) |
| Chart | `python3 -m tools.plot.gpu_sweep OUT after.json --before before.json` |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

---

<a id="vof-gpu"></a>
## 490. The volume of fluid on a GPU

<img src="../figures/gallery/vof_gpu_speed.png" alt="Left: cell fields copied between device and host per iteration for nine volume-of-fluid models, from 97 for the Rayleigh-Taylor plumes to 664 for film boiling. Right: speed-up of an RTX 2080 over the CPU, between 2.2 and 5.9 for all models except a sliding mesh of 640 cells, which runs at half the speed" width="1364" height="440">

Every feature of the volume of fluid ran on an NVIDIA RTX 2080 against the CPU of the same machine (2026-12-23). Times are nanoseconds per cell and iteration.

| Model | Cells | CPU | GPU | Speed-up | CPU against GPU | Copies, share of the GPU run |
|---|---:|---:|---:|---:|---:|---:|
| dam break | 7,560 | 9,377 | 2,846 | 3.3 | 5.9e-13 | 0.5 % |
| Rayleigh-Taylor, periodic | 32,768 | 7,139 | 1,390 | 5.1 | 7.6e-13 | 0.3 % |
| drop on a wall, contact angle | 15,000 | 8,941 | 2,038 | 4.4 | 4.2e-3 | 10.7 % |
| hydraulic jump, k-omega SST | 17,936 | 10,576 | 2,304 | 4.6 | 1.1e-9 | 8.5 % |
| wave maker, moving mesh | 28,000 | 20,305 | 9,109 | 2.2 | 5.0e-11 | 4.0 % |
| cylinder, cut body | 24,700 | 8,684 | 1,695 | 5.1 | 3.9e-12 | 6.9 % |
| dye, scalar | 15,000 | 10,711 | 2,359 | 4.5 | 7.7e-13 | 6.1 % |
| two layers, sliding mesh | 640 | 71,883 | 143,523 | 0.5 | 7.1e-11 | 5.3 % |
| film boiling, phase change | 19,200 | 69,594 | 11,866 | 5.9 | 4.7e-4 | 3.5 % |
| dam break in 3D | 356,400 | 6,454 | 1,360 | 4.7 | 1.2e-10 | 6.1 % |

What it shows:
- **Speed:** 2.2 to 5.9 times the CPU from 7,000 cells on. The sliding mesh has only 640 cells, too few for a GPU. The wave maker gains least: its mesh changes in every step.
- **Two rows failed the comparison** (limit 1e-4 of the range): the drop on a wall and film boiling. It was not the GPU. Two CPU runs whose input differs in one bit were as far apart.

**The cause was a fault of the solver.** The drop runs on a wedge around its axis, film boiling between symmetry planes. No fluid crosses such planes, but the computed flux there is not always exactly zero: it is round-off, about 10⁻²⁵ kg/s, of either sign. The solver took the fluid of the face by that sign. Where it was positive, the face got the fluid of its cell; where it was negative, it got air. So the two side planes of a water cell in the wedge could have different viscosities. The drop began to turn around its axis with 3·10⁻⁵ m/s after three steps, and the smallest difference in the input grew into a visible one.

Now a face that no fluid can cross always takes the fluid of its cell. Two CPU runs one bit apart then differ as follows, relative to the range of the field:

| Case | Steps | Before | After |
|---|---:|---:|---:|
| drop on a wall | 40 | 3e-3 to 1e-2 | 3e-10 |
| film boiling | 5 | 5e-4 to 7e-4 | 3e-9 |

| | |
|---|---|
| Cases | nine VOF cases of the catalogue, shortened (the VOF rows of `tools/check/gpu_sweep.py`), and `vof_dam_break_3d` with 356,400 cells |
| Check | `python3 tools/check/gpu_sweep.py --only vof` ([recipe 431](../recipes/gpu.md#gpu-sweep)); `a_drop_in_a_wedge_gets_no_swirl` in `vof.rs` |
| GPU run | NVIDIA GeForce RTX 2080, 2026-12-23, before the fix: 33 of 35 steps passed. After the fix, the same day: every step passed ([493](#host-work-threads)) |
| Chart | `python3 -m tools.plot.gpu_sweep OUT target/gpu-sweep/sweep_summary.json` |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)

<a id="host-work-threads"></a>
## 493. Host work of a time step on all threads, fewer copies of a VOF step

<img src="../figures/gallery/vof_host_copies.png" alt="Bar chart of the cell fields copied between device and host per step for eight volume-of-fluid cases, before and after: film boiling 744 to 634, wave maker 354 to 295, hydraulic jump 189 to 142, dye 177 to 146, drop on a wall 132 to 101, cylinder 131 to 100, Rayleigh-Taylor 122 to 91, dam break 105 to 75" width="800" height="450">

The run of [490](#vof-gpu) gave a surprise: the copies between CPU and GPU are only 6 % of the time of the large dam break. Timers showed what else keeps the GPU waiting. Two parts of every time step run on the host, and they ran on one thread:

- **the energy balance** (kinetic energy, dissipation, work of the pressure), in every transient run,
- **the forces of gravity and surface tension** on the faces, in every VOF run.

Both now use all threads on meshes with more than about 65,000 faces. Sums are exact sums, so the result does not depend on the number of threads.

A VOF step also copies less. The density, the body force and the surface tension go to the device once instead of twice, the pressure matrix of the multigrid setup stays on the device until somebody asks for it, and the volume fluxes come back only for the boundary faces.

Measured on `vof_dam_break_3d` (76,800 cells, 10 steps, 4 virtual cores, median of three runs):

| Part | Before | After |
|---|---:|---:|
| energy balance | 147 ms | 75 ms |
| forces of gravity and surface tension | 231 ms | 144 ms |
| whole run on the CPU | 8.7 s | 8.7 s |

On the CPU the two parts are only 4 % of the run, and the gain is lost in the scatter. On a GPU the rest of the step is much shorter, so they weigh more there. The sweep on an NVIDIA GeForce RTX 2080, time per cell and step:

| Case | Cells | GPU before (ns) | GPU after (ns) | CPU before / after (ns) | Speed-up now |
|---|---:|---:|---:|---:|---:|
| dam break in 3D | 356,400 | 1,360 | **1,125** | 6,454 / 6,292 | 5.6 |
| Rayleigh-Taylor, periodic | 32,768 | 1,390 | 1,446 | 7,139 / 6,896 | 4.8 |
| wave maker, moving mesh | 28,000 | 9,109 | 9,551 | 20,305 / 20,713 | 2.2 |
| cylinder, cut body | 24,700 | 1,695 | 1,837 | 8,684 / 8,606 | 4.7 |
| film boiling, phase change | 19,200 | 11,866 | 12,672 | 69,594 / 70,988 | 5.6 |
| hydraulic jump, k-omega SST | 17,936 | 2,304 | 2,561 | 10,576 / 11,306 | 4.4 |
| drop on a wall, contact angle | 15,000 | 2,038 | 2,368 | 8,941 / 9,861 | 4.2 |
| dye, scalar | 15,000 | 2,359 | 2,725 | 10,711 / 11,423 | 4.2 |
| dam break | 7,560 | 2,846 | 3,344 | 9,377 / 10,090 | 3.0 |

**The large mesh gains 17 %; the small ones were 4 to 17 % slower.** Part of that is scatter between two runs hours apart, as the CPU times moved by up to 10 % as well. The rest fits the cost of waking many threads for loops that are too short. So after this run loops over fewer than 65,536 cells or faces went back to one thread. That last change has not run on a GPU.

All 50 steps of the sweep passed, with the two-fluid, cavitation and boiling cases. The drop on a wall and film boiling, which failed in [490](#vof-gpu), now agree with the CPU to 2e-10 and 4e-9 of the range.

The fields, histories and balances of 20 cases are bit for bit the same as before: nine VOF cases, bubbly pipes, sliding and moving meshes, LES, a shock tube, a spray, fog and natural convection.

| | |
|---|---|
| Cases | `vof_dam_break_3d` for the times; the VOF rows of `tools/check/gpu_sweep.py` for the copies |
| Check | `sums_have_the_bits_of_one_exact_sum` in `hostloop.rs`; `python3 tools/check/gpu_sweep.py --only vof` ([recipe 431](../recipes/gpu.md#gpu-sweep)), copies before and after with [recipe 434](../recipes/gpu.md#gpu-g1a-check) |
| GPU run | NVIDIA GeForce RTX 2080, 2026-12-23: 50 of 50 steps (`--only vof,two-fluid,cavitation,boiling`), before the small loops went back to one thread |
| Chart | `python3 -m tools.plot.gpu_sweep OUT AFTER.json --before BEFORE.json` |

[↑ back to top](#kernel-benchmarks-and-gpu-runs)
