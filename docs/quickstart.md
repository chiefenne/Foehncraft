# Quick start: hot water mixes into cold water

You compute the flow and the temperature in a pipe junction: hot water
(60 °C) enters a pipe of cold water (20 °C) through a side branch. The run
takes about 40 seconds on a normal computer. Then you do it again on a finer
mesh and see what changes.

<p align="center"><img src="figures/quickstart/mixing.jpg" width="800" height="481" alt="Streamlines of the hot water, coloured by temperature: they enter through the branch, bend into the pipe and mix"></p>

This page is the third step of a chain of three programs. You can also start
here, because the first two steps are only two commands.

| Step | Program | What happens | Page |
|---|---|---|---|
| 1 | MurmelCraft | names the openings and walls of the STL | [MurmelCraft quick start](https://github.com/chiefenne/MurmelCraft/blob/main/docs/quickstart.md) |
| 2 | KoflCraft | fills the pipe with cells | [KoflCraft quick start](https://github.com/chiefenne/KoflCraft/blob/main/docs/quickstart.md) |
| 3 | **Foehncraft** | computes flow and temperature | this page |
| 4 | MurmelCraft | shows the result | [MurmelCraft quick start](https://github.com/chiefenne/MurmelCraft/blob/main/docs/quickstart.md#3-look-at-the-result) |

[Part A](#part-a-by-hand) does it by hand, [Part B](#part-b-with-an-ai-assistant)
with an AI assistant. If a step does not work, look at
[If something goes wrong](#if-something-goes-wrong).

## Before you start

Install the programs with the installer
[Kraxn](https://github.com/chiefenne/MurmelCraft/blob/main/docs/kraxn.md), or
as described in the [README](../README.md#install). A graphics card for
computing is not needed. Then get the input files and make the mesh:

```sh
mkdir -p ~/t-junction && cd ~/t-junction
base=https://raw.githubusercontent.com/chiefenne/Foehncraft/main/examples/quickstart
for f in t_junction.stl patches_ready.json mesh_coarse.json mesh_fine.json t_junction.toml compare.py; do
  curl -fLO $base/$f
done
kofl mesh t_junction.stl mesh_coarse --patches patches_ready.json --settings mesh_coarse.json
```

If you come from the KoflCraft page, you have the folder and the mesh
already. The files are also in [examples/quickstart](../examples/quickstart).

# Part A: by hand

## 1. Read the case file

Everything the solver needs to know is in one text file, `t_junction.toml`.
Open it in an editor. These are its main parts:

| Part | What it says |
|---|---|
| `[mesh]` | which mesh, and `scale = 0.001`, because the mesh is in millimetres and the solver works in metres |
| `[fluid]` | water, with its properties at 30 °C |
| `[turbulence]` | the k-ω SST model. The flow is turbulent: the Reynolds number is 31 000 |
| `[energy]` | the temperature is computed too |
| `[boundary.inlet_cold]` | 0.5 m/s at 293.15 K (20 °C) |
| `[boundary.inlet_hot]` | 0.8 m/s at 333.15 K (60 °C) |
| `[boundary.outlet]` | the pressure of the surroundings, 101 325 Pa |
| `[boundary.symmetry]`, `[boundary.walls]` | the mirror plane, and walls that let no heat through |
| `[solver]` | when to stop: all residuals below 10⁻⁵ |
| `[[monitor]]`, `[[output.lines]]` | the numbers and curves you want to have at the end |

The names after `boundary.` are the names of the patches. They must be the
same as in the mesh.

**What should come out?** You can work out one number before the run. The
walls are insulated, so all the heat that comes in goes out again. Both
streams together must therefore have the mixing temperature

T = (V̇₁ T₁ + V̇₂ T₂) / (V̇₁ + V̇₂) = **306.5 K** (33.4 °C),

with the volume flows V̇ = velocity × opening area. A run that does not give
this at the outlet is wrong.

## 2. Check the case

```sh
cd ~/t-junction
foehn flow t_junction.toml --check
```

The check reads the case and the mesh and computes nothing. It ends with
`the case can be run` and an estimate of memory and disk space. A typing
error in the case file shows up here, with the line and a suggestion.

## 3. Run it

```sh
foehn flow t_junction.toml --out run_coarse
```

Every 25 iterations one line appears:

```
      -- scaled residuals ----------------------------------- -- linear iterations -
 Iter      ResU     ResV     ResW     ResM     ResK    ResOm      U    V    W     P
    1  3.43E-02 4.14E-02 3.51E-02 7.09E-03 2.73E-01 8.88E-01      5    6    6     7
   25  6.93E-04 2.44E-03 1.65E-03 9.82E-04 1.98E-02 3.39E-03      6    5    5     3
   50  2.17E-04 1.11E-03 4.47E-04 1.63E-04 5.04E-03 1.23E-03      4    5    4     6
  ...
  153  2.43E-07 1.61E-06 4.46E-07 5.34E-07 9.95E-06 3.29E-06      5    4    4     3
```

The columns are the residuals: how far the equations are from being
fulfilled. They must fall. The run stops when the first six are below 10⁻⁵,
here after 153 iterations and 37 s on four cores of a small server.

At the end look for the line **Exit code**. `0` means that the run converged
and every built-in check passed.

## 4. Look at the numbers

The folder `run_coarse` holds the result. Three files are enough to start:

| File | What is in it |
|---|---|
| `flow.md` | the report for people: the setup, the balances, the checks |
| `monitors.csv` | the monitored numbers of every iteration; the last line is the result |
| `fields.vtkhdf` | velocity, pressure, temperature in every cell, for MurmelCraft or ParaView |

```sh
tail -n 1 run_coarse/monitors.csv
```

gives the iteration, the outlet temperature and the pressure at the cold
inlet:

| | Coarse mesh | Expected |
|---|---|---|
| Outlet temperature | 306.51 K | 306.51 K |
| Pressure drop from the cold inlet to the outlet | 298 Pa | |

The outlet temperature is right. It shows that no heat is lost, but it does
not show that the temperature is right in every place. That is what the finer
mesh is for.

Foehncraft also lists the **limitations** of the result, in `flow.md` and at
the end of the output (`LIM001` and so on). They say what has not been shown
for this case. The most important one here is `LIM004`: with one mesh only,
nobody knows how much the mesh changes the result.

For pictures of the flow go to
[MurmelCraft, step 3](https://github.com/chiefenne/MurmelCraft/blob/main/docs/quickstart.md#3-look-at-the-result)
and open `run_coarse/fields.vtkhdf`.

## 5. The finer mesh

Make a mesh with half the cell size inside the pipe and run the same case on
it. The case file stays as it is; `--set` changes the one line with the mesh:

```sh
kofl mesh t_junction.stl mesh_fine --patches patches_ready.json --settings mesh_fine.json
foehn flow t_junction.toml --set 'mesh.file="mesh_fine/foehncraft.vtkhdf"' --out run_fine
```

(Use `t_junction.vtkhdf` without `--patches` if you named the patches
yourself.) In PowerShell on Windows, change the line `file = …` in the case
file instead; the quotes of `--set` work differently there.

| | Coarse | Finer |
|---|---|---|
| Cells | 26 434 | 87 055 |
| Iterations | 153 | 196 |
| Time on four cores | 37 s | 2 min |
| Outlet temperature | 306.51 K | 306.51 K |
| Pressure drop | 298 Pa | 291 Pa |

The two numbers hardly change. The field does:

<p align="center"><img src="figures/quickstart/coarse-and-finer.jpg" width="800" height="475" alt="The temperature behind the branch on both meshes with the cells drawn in: on the finer mesh the layer between hot and cold water is thinner and the hot core reaches further"></p>

On the finer mesh the layer between hot and cold water is thinner. The coarse
mesh smears it out, because the temperature changes by 30 K across two or
three cells. The two curves across the pipe show the same:

```sh
pip install numpy matplotlib
python3 compare.py run_coarse run_fine
```

<p align="center"><img src="figures/quickstart/profiles.png" width="800" height="373" alt="Temperature over the height of the pipe, two and six diameters behind the branch, on both meshes"></p>

Two diameters behind the branch the meshes differ by 2.3 K on average and by
up to 5.5 K. Six diameters behind it, 0.9 K and 1.6 K remain. So the coarse
mesh is good enough for the pressure drop and for the picture of the flow. It
is not good enough for the exact temperature close to the branch.

**Is the finer mesh fine enough?** Two meshes cannot answer that. With three
meshes you can estimate the remaining error, the grid convergence index
(GCI). [The recipe on grid studies](recipes/verification.md#gci) shows how,
and [the T-junction study](recipes/flow.md#tjunction-mixing) does it for a laminar
junction.

## 6. A mesh of blocks

KoflCraft can also fill the junction with hexahedra in blocks. It finds the
two pipes in the STL by itself and proposes 27 blocks. You look at them, and
only then it builds the mesh. (This step needs a KoflCraft newer than 1.0.0.)
Get the files for this step and the next one:

```sh
for f in mesh_block.json mesh_reference.json refine.py judge.py; do
  curl -fLO https://raw.githubusercontent.com/chiefenne/Foehncraft/main/examples/quickstart/$f
done
kofl mesh t_junction.stl plan_block --patches patches_ready.json --mesher block --plan --settings mesh_block.json
```

Open `plan_block/blocks.svg` in a browser. The junction must be blue and the
line below it must say *good*. Then confirm the blocks and run the case:

```sh
kofl mesh plan_block/blocks.json mesh_block --confirm
foehn flow t_junction.toml --set 'mesh.file="mesh_block/foehncraft.vtkhdf"' --set solver.algorithm=coupled --out run_block
```

The plan and the mesh take about 1½ minutes each, the run 50 seconds and 198
iterations. `solver.algorithm=coupled` solves speed and pressure together.
Without it, this mesh does not converge in 1 000 iterations. The result does
not depend on it.

## 7. Refine only where it matters

The finer mesh of step 5 is finer everywhere, also where nothing happens. The
script `refine.py` reads the finished coarse run, finds the tenth of the pipe
where a quantity is largest, and asks KoflCraft for cells of 1.4 mm there. Do
it once with the pressure gradient and once with the turbulence intensity:

```sh
pip install numpy scipy h5py
python3 refine.py run_coarse mesh_coarse.json mesh_p.json --by pressure-gradient
kofl mesh t_junction.stl mesh_p --patches patches_ready.json --settings mesh_p.json
foehn flow t_junction.toml --set 'mesh.file="mesh_p/foehncraft.vtkhdf"' --set solver.algorithm=coupled --out run_p

python3 refine.py run_coarse mesh_coarse.json mesh_ti.json --by turbulence-intensity
kofl mesh t_junction.stl mesh_ti --patches patches_ready.json --settings mesh_ti.json
foehn flow t_junction.toml --set 'mesh.file="mesh_ti/foehncraft.vtkhdf"' --set solver.algorithm=coupled --out run_ti
```

Each round takes about 3 minutes. The turbulence intensity here is the
fluctuating speed over the mean speed at the outlet. The script leaves out
25 mm next to the inlets and the outlet, because the pressure given there
disturbs the flow a little.

<p align="center"><img src="figures/quickstart/blocks-and-refined.jpg" width="800" height="400" alt="The temperature behind the branch with the cells drawn in, four times: the coarse mesh, the blocks, the mesh refined by the pressure gradient with small cells where the hot jet enters the pipe, and the mesh refined by the turbulence intensity with small cells along the jet behind the branch"></p>

**Which mesh is best?** A fifth mesh with 177 232 cells is the measure. It
takes 2 minutes to make and 5 minutes to run:

```sh
kofl mesh t_junction.stl mesh_reference --patches patches_ready.json --settings mesh_reference.json
foehn flow t_junction.toml --set 'mesh.file="mesh_reference/foehncraft.vtkhdf"' --set solver.algorithm=coupled --out run_reference
python3 judge.py run_reference run_coarse run_block run_p run_ti run_fine
```

| Mesh | Cells | Mean error of the temperature up to 3 D behind the branch | from 3 D to 8 D | Pressure drop |
|---|---|---|---|---|
| Coarse | 26 434 | 2.6 K | 1.4 K | 298 Pa |
| Blocks | 22 672 | 2.4 K | 1.2 K | 314 Pa |
| Refined by pressure gradient | 55 173 | 1.3 K | 1.7 K | 293 Pa |
| Refined by turbulence intensity | 60 069 | 1.1 K | 1.4 K | 295 Pa |
| Finer everywhere | 87 055 | 0.9 K | 0.6 K | 291 Pa |
| Reference | 177 232 | – | – | 288 Pa |

- **Blocks** give about the temperature of the coarse mesh with 14 % fewer
  cells, but the pressure drop is too high.
- **The pressure gradient** is largest where the jet hits the main flow and
  turns. The cells go there and into the mouth of the branch.
- **The turbulence intensity** is largest in the layer between the jet and
  the cold water. The cells follow the jet, which is where the two waters mix.
- **Both refined meshes** halve the error near the branch with a third fewer
  cells than the finer mesh. Further behind, where they added no cells, they
  are no better than the coarse mesh. So refine where you need the answer:
  for the temperature at the outlet of a long pipe, these two quantities
  alone do not lead you to the right place.

The reference is itself a computation on a finite mesh, so the errors are
differences between meshes, not distances from the truth.

## 8. Split the hexahedra

Blocks can be refined without a new mesh. Foehncraft reads the finished run
and splits the hexahedra into eight where a quantity is large. It can use
several quantities at once, here the pressure gradient and the turbulent
kinetic energy `k`. (This step needs a Foehncraft newer than 2.3.0.)

```sh
foehn flow t_junction.toml --set 'mesh.file="mesh_block/foehncraft.vtkhdf"' --set solver.algorithm=coupled --set 'mesh.refine={result="run_block/fields.vtkhdf", by=["grad(pressure)", "k"], share=0.06, levels=2, keep_height=["walls"], keep={inlet_cold=0.025, inlet_hot=0.025, outlet=0.025}}' --out run_hex
python3 judge.py run_reference run_block run_hex
```

The run takes 1 minute and 40 seconds. What the settings mean:

- `by`: each quantity ranks the cells from the largest value down, and a cell
  counts with its better rank. So both have the same say, whatever their unit.
- `share`: 6 % of the volume is refined, for both together.
- `levels`: the better half of it is split twice.
- `keep_height`: the cells on the wall are split along the wall only. They
  keep their height, so y⁺ stays at 30 and the wall functions still fit.
- `keep`: nothing changes within 25 mm of the inlets and the outlet.

<p align="center"><img src="figures/quickstart/hex-refined.jpg" width="800" height="448" alt="The temperature behind the branch with the cells drawn in, four times: the blocks, the blocks refined by the pressure gradient around the mouth of the branch, by the turbulent kinetic energy along the jet, and by both, with small cells in both places"></p>

For the other two pictures, write only one quantity into `by`. (`k` alone
marks the same cells as the turbulence intensity of step 7, because one
follows from the other.)

| Mesh | Cells | Mean error of the temperature up to 3 D behind the branch | from 3 D to 8 D |
|---|---|---|---|
| Blocks | 22 672 | 2.4 K | 1.2 K |
| Split by pressure gradient | 89 297 | 2.8 K | 0.7 K |
| Split by turbulent kinetic energy | 72 149 | 2.8 K | 1.3 K |
| Split by both | 83 714 | 2.1 K | 0.6 K |

- **Both together** are the best of the three for the same refined volume.
  The error further behind is halved, although few cells were added there:
  it depends on how the jet leaves the edge of the mouth.
- **Near the branch little is gained.** All block meshes of this case stay
  about 2 K from the reference, which is made of polyhedra. Splitting every
  cell once (157 168 cells) gives 2.5 K, and a block mesh with twice the cells
  around the pipe 3.2 K. Neither the shape of the wall nor the height of the
  wall cells explains it; we do not know the cause yet.
- **Do not read too much into half a kelvin.** With `share=0.03` the pressure
  gradient alone gives 1.9 K and 0.6 K with 58 402 cells. The flow behind the
  mouth reacts strongly to where exactly the cells are.

## 9. What this case leaves out

- **Buoyancy.** Warm water is lighter and rises a little. At these speeds the
  effect is small (Richardson number about 0.03), so the case has no gravity.
  At a tenth of the speed it would matter.
- **Changing properties.** Water at 60 °C is less than half as viscous as at
  20 °C. The case uses the values at 30 °C everywhere. See
  [temperature-dependent properties](recipes/energy.md#energy-fluid).
- **Swinging of the jet.** A real junction has temperature swings in time. A
  steady run gives an average picture.
- **A comparison with measurements.** This case has none. It teaches the
  steps; it is not a validation.

**Try something.** Change `normal_velocity` of `inlet_hot` from 0.8 to 1.6,
run into a new folder and look at the jet. First work out the new mixing
temperature by hand. You should get 313.2 K (40.0 °C), and the run gives the
same.

# Part B: with an AI assistant

An AI assistant can check the case, run it and explain the result. It uses
the same functions as the commands above, and you decide what it may do.

## 1. Connect it once

This is the entry for Claude Code. Other assistants are in
[agents.md](agents.md#3-register-it-with-the-assistant).

```sh
cd ~/t-junction && mkdir -p runs
claude mcp add foehn -- /full/path/to/foehn mcp --read-root ~/t-junction --write-root ~/t-junction/runs
claude mcp list
```

The assistant may read the folder and write only into `runs`. Before each run
it has to ask you. If your assistant cannot show such a question, the run is
refused; [the action table](agents.md#4-the-action-table) allows it.

## 2. Ask for the run

Start the assistant in `~/t-junction` and write:

> *"Check t_junction.toml and run it into runs/coarse. Does the outlet
> temperature fit the heat balance? What should I not trust in this result?"*

These are the calls of the recorded chat (the action table allowed the run
beforehand):

| # | Call | What came back |
|---|---|---|
| 1 | `case.check` | the case can be run; 26 434 cells, about 250 MB of memory and 50 MB of files |
| 2 | `flow.run` | exit code 0; the last monitor row and eight limitations |
| 3 | `result.read` | the same summary again, from the folder |

`[run.limits]` in the case file allows a run of at most 30 minutes and 2 GB.
Without such limits an assistant cannot start a run at all.

A good answer from these numbers: *"The run converged after 153 iterations.
The outlet is at 306.51 K, and the heat balance of the two inlets gives
306.51 K, so no heat is lost. Do not trust the exact temperature near the
branch yet: this is one mesh only (LIM004), and the wall functions are only
partly validated (LIM001, LIM002)."*

**Check it yourself.** Ask for the numbers of the heat balance and compare
them with [step 1](#1-read-the-case-file). Open `flow.md` in the run folder:
the numbers of the answer must be in it.

## 3. Ask for the finer mesh

> *"Mesh the junction with mesh_fine.json and run the case on that mesh.
> Compare both runs."*

For the mesh the assistant needs KoflCraft's server too, see
[the KoflCraft page](https://github.com/chiefenne/KoflCraft/blob/main/docs/quickstart.md#part-b-with-an-ai-assistant).

## 4. Ask for blocks and for a local refinement

> *"Propose blocks for t_junction.stl with the settings in mesh_block.json and
> show me the picture. Wait for my yes before you build the mesh."*

> *"Refine the coarse mesh where the turbulence intensity of run_coarse is
> large: use refine.py. Mesh it, run the case with the coupled algorithm and
> compare it with run_coarse and run_fine."*

For the second one the assistant must be allowed to run `refine.py` in your
terminal. Ask it how many cells it added and where.

# If something goes wrong

| What you see | What to do |
|---|---|
| `command not found: foehn` or `kofl` | Open a new terminal, or use the full path of the program. See [install.md](install.md). |
| macOS or Windows warns about an unknown program | [README](../README.md#install) shows how to allow it. |
| `MESH003` … No such file or directory | Paths in the case file start in the folder of the case file. Start the commands in `~/t-junction` and look whether `mesh_coarse/foehncraft.vtkhdf` is there. |
| `BC001` … no boundary condition, `BC002` … the mesh has no such boundary | A name in the case file differs from the patch name in the mesh. The message lists the names of the mesh. |
| The run diverged (`RUN014`) | The report `divergence.md` in the run folder names the place and the likely causes. Check first that `scale = 0.001` is there. On your own mesh, try `--set solver.momentum.relaxation=0.5`. |
| The run stops at 1 000 iterations | It did not converge, and the exit code is not 0. Look at `residuals.svg`. Curves that still fall need more iterations: `--set solver.max_iterations=2000`. |
| `MESH006` … for a mesh from `refine.py` | KoflCraft refuses a few combinations of sizes. Run `refine.py` again with a slightly different size, for example `--size 1.7`. |
| `MESH007` … `[mesh.refine]` | The message names the setting. Only hexahedra can be split, so use the block mesh, not the coarse one. |
| The run is much slower than here | Close other programs that compute. `--threads 4` sets the number of threads. A laptop on battery is slower. |
| Not enough memory | The coarse run needs about 0.3 GB, so this is rare. Your own meshes: `--check` shows the estimate. |
| The run does not use the graphics card | That is normal. The case runs on the processor; a graphics card pays off with millions of cells ([GPU recipes](recipes/gpu.md)). |
| The assistant is refused with `MCP002` | The case has no `[run.limits]`. Take the case file of the quick start, or add them. |
| The assistant is refused with `MCP005` | Your assistant cannot ask you. Set `start-run = "allow"` in [the action table](agents.md#4-the-action-table). |

More causes: [troubleshooting.md](troubleshooting.md). Is it something else?
Open an [issue](https://github.com/chiefenne/Foehncraft/issues) with the
message and the file `flow.log`.
