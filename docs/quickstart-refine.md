# Quick start, second part: blocks and local refinement

The [quick start](quickstart.md) computed hot water that mixes into cold water
on two meshes: a coarse one and one that is finer everywhere. This page tries
three other ways to spend the cells, and measures which one pays off:

| Step | Mesh | Idea |
|---|---|---|
| [1](#1-a-mesh-of-blocks) | blocks | hexahedra in rows along the pipes |
| [2](#2-refine-only-where-it-matters) | refined polyhedra | small cells only where the flow changes fast |
| [3](#3-which-mesh-is-best) | a very fine mesh | the measure for all the others |
| [4](#4-split-the-hexahedra) | refined blocks | the hexahedra are split where the flow changes fast |

**Do the [quick start](quickstart.md) first.** This page uses its folder
`t-junction` with the finished runs `run_coarse` and `run_fine`, and the same
versions: MurmelCraft 1.1.0, KoflCraft 1.2.0 and Foehncraft 2.5.0. Start all
commands in that folder. Everything together takes about 25 minutes, most of
it computing.

## 1. A mesh of blocks

KoflCraft can also fill the junction with hexahedra in blocks. It finds the
two pipes in the STL by itself and proposes 27 blocks. You look at them, and
only then it builds the mesh:

```sh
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

**What you should see.** 22 672 cells, an outlet temperature of 306.51 K and a
pressure drop of 314 Pa.

<details markdown="1">
<summary><b>Blocks or polyhedra?</b></summary>

In a block mesh the cells lie in rows along the pipe, so the flow crosses
their faces at a right angle. That smears a sharp layer out less than cells
that lie in all directions. The price: the geometry has to be cut into
blocks. For two pipes the program finds them by itself; for most real parts it
does not. Polyhedra fill any shape.

</details>

## 2. Refine only where it matters

The [finer mesh](quickstart.md#8-the-finer-mesh) of the quick start is finer everywhere, also where nothing happens. The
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

Each round takes about 3 minutes.

<details markdown="1">
<summary><b>What the script does</b></summary>

It sorts the cells of the finished run by the quantity you name and takes the
ones with the largest values until they fill a tenth of the pipe. Around them
it puts boxes, and writes them into the new settings with a cell size of
1.4 mm. KoflCraft then makes a new mesh; no cell is split.

The turbulence intensity here is the fluctuating speed over the mean speed at
the outlet. The script leaves out 25 mm next to the inlets and the outlet,
because the pressure given there disturbs the flow a little.

</details>

<p align="center"><img src="figures/quickstart/blocks-and-refined.jpg" width="800" height="400" alt="The temperature behind the branch with the cells drawn in, four times: the coarse mesh, the blocks, the mesh refined by the pressure gradient with small cells where the hot jet enters the pipe, and the mesh refined by the turbulence intensity with small cells along the jet behind the branch"></p>

Top left the coarse mesh, then the blocks, then the two refined meshes. The
small cells sit where the script found the largest values.

## 3. Which mesh is best?

A fifth mesh with 177 668 cells is the measure. It
takes 2 minutes to make and 5 minutes to run:

```sh
kofl mesh t_junction.stl mesh_reference --patches patches_ready.json --settings mesh_reference.json
foehn flow t_junction.toml --set 'mesh.file="mesh_reference/foehncraft.vtkhdf"' --set solver.algorithm=coupled --out run_reference
python3 judge.py run_reference run_coarse run_block run_p run_ti run_fine
```

| Mesh | Cells | Mean error of the temperature up to 3 D behind the branch | from 3 D to 8 D | Pressure drop |
|---|---|---|---|---|
| Coarse | 21 966 | 3.0 K | 1.9 K | 313 Pa |
| Blocks | 22 672 | 2.2 K | 1.1 K | 314 Pa |
| Refined by pressure gradient | 51 271 | 1.2 K | 0.9 K | 318 Pa |
| Refined by turbulence intensity | 53 146 | 1.3 K | 0.8 K | 313 Pa |
| Finer everywhere | 70 838 | 1.4 K | 0.9 K | 316 Pa |
| Reference | 177 668 | – | – | 318 Pa |

- **The pressure drop** is the same on all of them within 2 %.
- **Blocks** are closer to the reference than the coarse mesh with about as many
  cells.
- **The pressure gradient** is largest where the jet hits the main flow and
  turns. The cells go there and into the mouth of the branch.
- **The turbulence intensity** is largest in the layer between the jet and
  the cold water. The cells follow the jet, which is where the two waters mix.
- **Both refined meshes** are at least as close to the reference as the finer
  mesh, with a quarter fewer cells. Their cells of 1.4 mm sit where the two waters
  meet, and what happens there decides the temperature further behind too.

The reference is itself a computation on a finite mesh, so the errors are
differences between meshes, not distances from the truth.

## 4. Split the hexahedra

Blocks can be refined without a new mesh. Foehncraft reads the finished run
and splits the hexahedra into eight where a quantity is large. It can use
several quantities at once, here the pressure gradient and the turbulent
kinetic energy `k`.

```sh
foehn flow t_junction.toml --set 'mesh.file="mesh_block/foehncraft.vtkhdf"' --set solver.algorithm=coupled --set 'mesh.refine={result="run_block/fields.vtkhdf", by=["grad(pressure)", "k"], share=0.06, levels=2, keep={walls=0.003, inlet_cold=0.025, inlet_hot=0.025, outlet=0.025}}' --out run_hex
python3 judge.py run_reference run_block run_hex
```

The run takes about 1½ minutes.

<details markdown="1">
<summary><b>What the settings mean</b></summary>

- `by`: each quantity ranks the cells from the largest value down, and a cell
  counts with its better rank. So both have the same say, whatever their unit.
- `share`: 6 % of the volume is refined, for both together.
- `levels`: the better half of it is split twice.
- `keep`: nothing changes within 25 mm of the inlets and the outlet, and
  within 3 mm of the wall. That leaves the two cells on the wall whole, so
  y⁺ stays at 30 and the wall functions still fit. With split cells on the
  wall this run does not settle.

</details>

<p align="center"><img src="figures/quickstart/hex-refined.jpg" width="800" height="448" alt="The temperature behind the branch with the cells drawn in, four times: the blocks, the blocks refined by the pressure gradient around the mouth of the branch, by the turbulent kinetic energy along the jet, and by both, with small cells in both places"></p>

For the other two pictures, write only one quantity into `by`. (`k` alone
marks the same cells as the turbulence intensity of step 2, because one
follows from the other.)

| Mesh | Cells | Mean error of the temperature up to 3 D behind the branch | from 3 D to 8 D | Pressure drop |
|---|---|---|---|---|
| Blocks | 22 672 | 2.2 K | 1.1 K | 314 Pa |
| Split by pressure gradient | 90 775 | 1.9 K | 1.5 K | 315 Pa |
| Split by turbulent kinetic energy | 72 092 | 2.3 K | 1.1 K | 319 Pa |
| Split by both | 84 223 | 2.5 K | 1.8 K | 311 Pa |

- **The small cells sit where each quantity is large:** around the mouth of
  the branch for the pressure gradient, along the jet for `k`, in both places
  for both. The refined volume is the same each time.
- **The answer does not come closer to the reference.** All block meshes of
  this case stay about 2 K from it near the branch, also with every cell
  outside `keep` split once (134 273 cells: 1.7 K and 1.1 K). On blocks the
  hot jet stays together for longer than on the polyhedra of the reference.
  This case has no measurement that could say which is right.
- **Among the block meshes the pressure gradient does most.** Measured
  against the blocks with every cell split once, it is 1.2 K away near the
  branch and the blocks themselves 1.8 K, with two thirds of the cells.
- **Do not read too much into half a kelvin.** With `share=0.03` the pressure
  gradient alone gives 2.5 K and 1.9 K with 58 890 cells. The flow behind the
  mouth reacts strongly to where exactly the cells are.

# With an AI assistant

Connect it as in the [quick start](quickstart.md#part-b-with-an-ai-assistant).
Then ask:

> *"Propose blocks for t_junction.stl with the settings in mesh_block.json and
> show me the picture. Wait for my yes before you build the mesh."*

> *"Refine the coarse mesh where the turbulence intensity of run_coarse is
> large: use refine.py. Mesh it, run the case with the coupled algorithm and
> compare it with run_coarse and run_fine."*

For the second one the assistant must be allowed to run `refine.py` in your
terminal. Ask it how many cells it added and where.

# Where to go next

- [How to set up a case like this one](recipes/energy.md#quickstart-t-junction)
  for a junction of your own
- [Refine where a result asks for it](recipes/meshes.md#refine-by-result)
- [Grid studies with an error estimate](recipes/verification.md#gci)
- If a step fails: [the table of the quick start](quickstart.md#if-something-goes-wrong)
