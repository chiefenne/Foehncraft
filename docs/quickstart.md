# Quick start: hot water mixes into cold water

You take a pipe junction from its STL file to a picture of the flow. Hot
water (60 °C) enters a pipe of cold water (20 °C) through a side branch. You
name the openings, make the mesh, compute the flow and the temperature, and
look at the result. Then you do it again on a finer mesh and see what
changes. This takes about half an hour. The two computations need about two
minutes of it.

<p align="center"><img src="figures/quickstart/mixing.jpg" width="800" height="480" alt="Streamlines of the hot water, coloured by temperature: they enter through the branch, bend into the pipe and mix"></p>

Three programs work one after the other, and the whole way is on this page:

| Step | Program | What happens |
|---|---|---|
| [1](#1-name-the-openings-murmelcraft) | MurmelCraft | you name the openings and walls of the STL |
| [2](#2-make-the-mesh-koflcraft) | KoflCraft | fills the pipe with cells |
| [3](#3-read-the-case-file) to [6](#6-look-at-the-numbers) | **Foehncraft** | computes flow and temperature |
| [7](#7-look-at-the-result-murmelcraft) | MurmelCraft | you look at the result |
| [8](#8-the-finer-mesh) | all three | the same case on a finer mesh |

[Part A](#part-a-by-hand) does it by hand, [Part B](#part-b-with-an-ai-assistant)
with an AI assistant. If a step does not work, look at
[If something goes wrong](#if-something-goes-wrong).

**How to read this page.** The open text is all you need: what to do, why,
and what you should see. The lines with a small triangle open more: the
background, other ways to do the step, and what every setting means. You can
skip them all the first time.

## Before you start

**1. Install these versions.** All numbers and pictures on this page come from
one run with exactly these three programs:

| Program | Version |
|---|---|
| MurmelCraft | [1.1.0](https://github.com/chiefenne/MurmelCraft/releases/tag/v1.1.0) |
| KoflCraft | [1.2.0](https://github.com/chiefenne/KoflCraft/releases/tag/v1.2.0) |
| Foehncraft | [2.5.0](https://github.com/chiefenne/Foehncraft/releases/tag/v2.5.0) |

The installer [Kraxn](https://github.com/chiefenne/MurmelCraft/blob/main/docs/kraxn.md)
installs all three. Choose these versions in its list. It keeps several
versions side by side, so a newer one you already have can stay. A graphics
card for computing is not needed.

**2. Get the files.** In a terminal (macOS, Linux, or Git Bash on Windows):

```sh
cd ~
curl -fLO https://github.com/chiefenne/Foehncraft/releases/download/v2.5.0/t-junction-1.zip
unzip t-junction-1.zip
cd t-junction
```

Or click the
[download](https://github.com/chiefenne/Foehncraft/releases/download/v2.5.0/t-junction-1.zip)
and unpack it in your home folder. You get a folder `t-junction`, where
everything on this page happens.

**3. Check the versions.**

```sh
kofl info
foehn --version
murmel info
```

If a number is not the one in the table, the terminal still uses another
version. Open a new terminal, or make the three versions of the table the
default ones in Kraxn.

<details markdown="1">
<summary><b>What is in the folder?</b></summary>

| File | What it is |
|---|---|
| `t_junction.stl` | the geometry: the surface of the pipe junction |
| `patches_ready.json` | the names of the openings, if you want to skip step 1 |
| `mesh_coarse.json`, `mesh_fine.json` | the settings of the two meshes |
| `t_junction.toml` | the case: fluid, boundary conditions, solver |
| `compare.py` | draws the curves that compare the two runs |
| `mesh_block.json`, `mesh_reference.json`, `refine.py`, `judge.py` | for the [second part](quickstart-refine.md) |
| `views/` | one small file for each picture of a mesh or a result. MurmelCraft opens it and shows that view |

</details>

<details markdown="1">
<summary><b>Will I get exactly the same results?</b></summary>

Yes, with these versions and these files: the same number of cells, the same
number of iterations, and the same temperatures and pressures as printed here.

Two things can differ:

- **Round-off.** Computers round the last digits of a number in different ways.
  On some computers this moves a few cells of the mesh. With KoflCraft's
  program for ARM processors we got 21 898 cells instead of 21 966 and a
  pressure drop of 316 Pa instead of 313 Pa. Differences of about one per
  cent are normal and say nothing about your work.
- **Other versions.** A newer program may make a better mesh or open a result
  in other colours. The steps stay the same, but the numbers can move by a few
  per cent.

The times on this page are from four cores of a small server.

</details>

<details markdown="1">
<summary><b>Only look, compute nothing</b></summary>

The finished meshes and results are a download too:
[t-junction-1-finished.zip](https://github.com/chiefenne/Foehncraft/releases/download/v2.5.0/t-junction-1-finished.zip)
(about 190 MB). Unpack it in the same place as the first file. It adds the folders
`mesh_coarse`, `run_coarse`, `mesh_fine` and `run_fine`. Then you can go to
[step 7](#7-look-at-the-result-murmelcraft), or compare your own numbers with
ours. To compute them yourself later, delete these four folders first.

</details>

**The geometry** is one half of the junction, because the other half is its
mirror image. That halves the computing time. The main pipe has a diameter of
50 mm, the branch 28 mm. The STL is in millimetres.

# Part A: by hand

## 1. Name the openings (MurmelCraft)

The STL is only a skin of 9 008 triangles. The solver has to know where the
water enters, where it leaves, and what is wall. You click each opening and
give it a name.

1. Start MurmelCraft and choose **File ▸ Import ▸ STL surface…**. Pick
    `t_junction.stl`. The panel **Prepare for meshing** opens on the right, at
    its step **Patches**.
2. Click **Define patches**. Move the pointer over the big flat face at the
    front. MurmelCraft outlines the triangle under the pointer and, after a
    moment, the whole flat face that a click will take.

    ![The pointer rests on the flat face of the half pipe and the whole face is outlined](figures/quickstart/01-hover-the-plane.png)

3. Click. A small window asks for the name. Type `symmetry` and press Enter.
    The role changes to Symmetry by itself, because the name says so.

    ![The name window with the name symmetry and the role Symmetry](figures/quickstart/02-name-the-patch.png)

4. Do the same for the three openings. Use exactly these names, because the
    case file of the solver uses them too:

    | Face | Name | Role |
    |---|---|---|
    | the half circle at the near end of the long pipe | `inlet_cold` | Inlet |
    | the half circle on top of the branch | `inlet_hot` | Inlet |
    | the half circle at the far end of the long pipe | `outlet` | Outlet |

    The far end is hidden at first. Click a corner of the view cube at the top
    right to turn the model until you see it, or drag with the mouse.

5. Click **Auto** next to the heading Patches. Everything that has no name
    yet becomes `walls`.

    ![Five patches in five colours: symmetry, inlet_cold, inlet_hot, outlet and walls](figures/quickstart/03-five-patches.png)

6. Choose **Prepare ▸ Save surface file as…** and save as `t_junction.vtkhdf`
    in the folder `t-junction`. This file holds the triangles together with
    your names.

**What you should see.** The list on the right has five names. The numbers are
the triangles of each patch:

| symmetry | inlet_cold | inlet_hot | outlet | walls |
|---|---|---|---|---|
| 129 | 56 | 41 | 56 | 8 726 |

A wrong click is no problem: Ctrl + Z (Cmd + Z on a Mac) takes it back, and a
double-click on a name in the list changes it.

<details markdown="1">
<summary><b>Why names and roles?</b></summary>

The **name** is the link between the three programs. KoflCraft writes it into
the mesh, and the case file of the solver says for each name what happens
there: `[boundary.inlet_cold]` has a speed and a temperature, `[boundary.walls]`
stops the water.

The **role** tells KoflCraft how to build the mesh at that place. A wall gets
thin flat cells, because the speed drops to zero there. An opening gets cells
that the flow crosses at a right angle. A symmetry plane stays flat.

</details>

<details markdown="1">
<summary><b>Skip this step</b></summary>

The file `patches_ready.json` holds the same names. Step 2 shows the command
that uses it with the STL.

</details>

<details markdown="1">
<summary><b>My own geometry has openings that are not flat</b></summary>

Besides **Flat** there are the tools Smooth, Normal, Box and Brush:
[Boundary patches of a surface model](https://github.com/chiefenne/MurmelCraft/blob/main/docs/patches.md).

</details>

## 2. Make the mesh (KoflCraft)

The solver computes on cells that fill the inside of the pipe. KoflCraft makes
them. The file `mesh_coarse.json` says how: cells of 2 to 5 mm, and two flat
layers of cells along the wall.

If you named the openings in step 1:

```sh
cd ~/t-junction
kofl mesh t_junction.vtkhdf mesh_coarse --settings mesh_coarse.json
```

If you skipped step 1, take the STL and the names from the download:

```sh
cd ~/t-junction
kofl mesh t_junction.stl mesh_coarse --patches patches_ready.json --settings mesh_coarse.json
```

Both give the same mesh. It takes about half a minute and is in the folder
`mesh_coarse`.

**Is it good?** Open `mesh_coarse/mesh-evidence.json` in an editor and look for
three entries:

| Entry | Here | What it should be |
|---|---|---|
| `cells` | 21 966 | what your computer can handle |
| `inverted_faces`, `tangled_cells` | 0 and 0 | always 0 |
| `patches` | five, with their roles | every opening is there and has the right role |

**Look at it.** In MurmelCraft choose **File ▸ Open…** and pick
`views/mesh.murmel`. Or open `mesh_coarse/foehncraft.vtkhdf` and click
**Right** on the view cube.

![The mesh in MurmelCraft, seen on the mirror plane](figures/quickstart/mesh.jpg)

**What you should see.** The cells inside have many sides (polyhedra). Along
the wall lie two flat layers. At the inlets and the outlet the cells are
longer and stand in rows. The status bar says 21 966 cells.

<details markdown="1">
<summary><b>What the settings mean</b></summary>

| Setting | What it does |
|---|---|
| `units` | the numbers of the STL and of this file are millimetres. The finished mesh is in metres, the unit of the solver |
| `size` | the cells are between 2 and 5 mm; small ones at the rounded edge of the branch, large ones in the pipe |
| `layers` | two flat layers of cells along the wall, the first 1.2 mm thick, the second 1.2 times that |
| `advanced` | how far the mesh may be from the STL |

The [KoflCraft quick start](https://github.com/chiefenne/KoflCraft/blob/main/docs/quickstart.md)
goes on from here with this mesh: why the first layer is 1.2 mm thick, how to
set the layers of each opening, and how to judge a mesh.

</details>

<details markdown="1">
<summary><b>Why polyhedra?</b></summary>

A polyhedron has about a dozen neighbours, a tetrahedron only four. The solver
works out from the neighbours how speed and temperature change inside a cell,
so more neighbours give a better answer. It also needs fewer cells to
fill the same pipe.

</details>

## 3. Read the case file

Everything the solver needs to know is in one text file, `t_junction.toml`.
Open it in an editor. You do not have to change anything. These are its main
parts:

| Part | What it says |
|---|---|
| `[mesh]` | which mesh |
| `[fluid]` | water, with its properties at 30 °C |
| `[turbulence]` | the k-ω SST model, because the flow is turbulent |
| `[energy]` | the temperature is computed too |
| `[boundary.inlet_cold]` | 0.5 m/s at 293.15 K (20 °C) |
| `[boundary.inlet_hot]` | 0.8 m/s at 333.15 K (60 °C) |
| `[boundary.outlet]` | the pressure of the surroundings, 101 325 Pa |
| `[boundary.symmetry]`, `[boundary.walls]` | the mirror plane, and walls that let no heat through |
| `[solver]` | when to stop: all residuals below 10⁻⁵ |
| `[[monitor]]`, `[[output.lines]]` | the numbers and curves you want to have at the end |

The names after `boundary.` are the names of the patches. They must be the
same as in the mesh.

**What should come out?** You can work out one number before the run. The walls
are insulated, so all the heat that comes in goes out again. The mixed water
must therefore leave at **306.51 K** (33.4 °C). A run that does not give this
at the outlet is wrong.

<details markdown="1">
<summary><b>How to get the 306.51 K</b></summary>

Water keeps its heat when it mixes. So the temperature at the outlet is the
mean of the two inlets, weighted with the volume flows:

T = (V̇₁ T₁ + V̇₂ T₂) / (V̇₁ + V̇₂)

A volume flow V̇ is speed times area. The cold inlet has 981.7 mm² and the hot
one 307.9 mm² (half circles of 50 and 28 mm):

| | Speed | Volume flow | Temperature |
|---|---|---|---|
| cold | 0.5 m/s | 0.491 L/s | 293.15 K |
| hot | 0.8 m/s | 0.246 L/s | 333.15 K |

(0.491 × 293.15 + 0.246 × 333.15) / 0.737 = 306.51 K

</details>

<details markdown="1">
<summary><b>How do I know that the flow is turbulent?</b></summary>

The Reynolds number compares the momentum of the flow with the friction in the
fluid: Re = U D / ν. Here that is 0.5 m/s × 0.05 m / 0.8 × 10⁻⁶ m²/s ≈ 31 000.
In a pipe the flow is turbulent above about 4 000.

A turbulent flow is full of small eddies. They are too small and too many to
compute one by one. The k-ω SST model describes their effect with two more
quantities: `k`, the energy of the eddies, and `omega`, how fast they turn
over.

</details>

<details markdown="1">
<summary><b>Other lines of the file</b></summary>

- `[initial] potential_flow = true` starts from a smooth flow through all
  openings instead of water at rest. The run needs fewer iterations.
- `turbulence_intensity = 0.05` at the inlets says that the speed of the
  incoming water swings by 5 %.
- `wall_function = "kader"` is the formula for the temperature in the thin
  layer at the wall.
- `[run.limits]` is for AI assistants. Without limits they may not start a run.

</details>

## 4. Check the case

```sh
foehn flow t_junction.toml --check
```

The check reads the case and the mesh and computes nothing.

**What you should see.** It ends with `the case can be run` and an estimate of
memory and disk space. A typing error in the case file shows up here, with the
line and a suggestion.

## 5. Run it

```sh
foehn flow t_junction.toml --out run_coarse
```

Every 25 iterations one line appears:

```
      -- scaled residuals ----------------------------------- -- linear iterations -
 Iter      ResU     ResV     ResW     ResM     ResK    ResOm      U    V    W     P
    1  3.43E-02 4.52E-02 3.46E-02 7.74E-03 3.04E-01 8.97E-01      5    5    5     8
   25  1.47E-03 4.88E-03 2.70E-03 1.71E-03 3.58E-02 4.65E-03      5    4    4     3
   50  4.97E-04 1.90E-03 8.63E-04 2.32E-04 4.71E-03 1.89E-03      4    4    4     7
  ...
  148  7.40E-07 2.72E-06 1.13E-06 1.10E-06 9.86E-06 3.85E-06      4    4    5     3
```

**What you should see.** The numbers get smaller and smaller. After 148
iterations and about 30 seconds the run stops by itself. Near the end there is
a line **Exit code**. `0` means that the run converged and every built-in check
passed.

<details markdown="1">
<summary><b>What do the columns mean?</b></summary>

The solver starts with a guess and improves it in every iteration. A
**residual** says how far an equation is from being fulfilled. `ResU`, `ResV`
and `ResW` belong to the three directions of the speed, `ResM` to the mass
(what flows into a cell must flow out), `ResK` and `ResOm` to the turbulence.
The run stops when all six are below 10⁻⁵, as the case file says.

The last four columns count the inner steps for solving each equation.

Small residuals alone do not prove that a result is right. They only say that
the equations are solved on this mesh. That is why step 6 compares with the
number you worked out before.

</details>

## 6. Look at the numbers

The folder `run_coarse` holds the result. Three files are enough to start:

| File | What is in it |
|---|---|
| `flow.md` | the report for people: the setup, the balances, the checks |
| `monitors.csv` | the monitored numbers of every iteration; the last line is the result |
| `fields.vtkhdf` | velocity, pressure, temperature in every cell, for MurmelCraft or ParaView |

```sh
tail -n 1 run_coarse/monitors.csv
```

gives the iteration, the outlet temperature, and the pressure at the cold inlet
(take away 101 325 Pa to get the pressure drop).

**What you should see:**

| | Your run | Expected |
|---|---|---|
| Iterations | 148 | |
| Outlet temperature | 306.51 K | 306.51 K |
| Pressure drop from the cold inlet to the outlet | 313 Pa | |

The outlet temperature is right. It shows that no heat is lost, but it does
not show that the temperature is right in every place. That is what the finer
mesh is for.

<details markdown="1">
<summary><b>What does "limitations" at the end of the output mean?</b></summary>

Foehncraft lists what has **not** been shown for this case, in `flow.md` and at
the end of the output (`LIM001` and so on). The most important one here is
`LIM004`: with one mesh only, nobody knows how much the mesh changes the
result. Step 8 does something about that.

</details>

## 7. Look at the result (MurmelCraft)

Each picture below has a view file in the folder `views`. Follow the clicks to
learn how it is made. Or choose **File ▸ Open…** and pick the view file: it
opens your result with the same camera, colours and streamlines as in the
picture.

### The temperature on the mirror plane

1. **File ▸ Open…** and pick `run_coarse/fields.vtkhdf`. The names of the
    openings and walls are in the list on the left, under Patches.
2. Press `2` for the shaded look without cell edges.
3. Open the list **Colour by** in the toolbar, scroll down to the fields and
    choose **temperature**.
4. Click the face **Right** of the view cube. You now look straight at the
    mirror plane, that is, into the middle of the pipe.

![The temperature on the mirror plane: the hot jet from the branch bends into the pipe and mixes on the way to the outlet](figures/quickstart/temperature.jpg)

*View file: `views/temperature.murmel`*

**What you should see.** The scale is in kelvin: 293 K is 20 °C and 333 K is
60 °C. The hot jet bends into the pipe and does not reach the opposite wall at
first. The cold water carries it along the middle. On the way it grows wider,
cooler, and sinks towards the bottom.

### The way of the hot water

1. Under RESULTS on the left, click the **+** of *Slices and surfaces* and
    choose **Add streamlines ▸ From a patch ▸ inlet_hot**. The pipe turns
    see-through and lines show the way of the water.
2. Right-click the new row *Streamlines 1* for its look: **Shaded tubes**,
    and **Colour by** temperature.
3. Click the corner of the view cube between **Top**, **Front** and **Right**
    for a view in perspective.

![Tubes follow the hot water from the branch into the pipe](figures/quickstart/streamlines.jpg)

*View file: `views/streamlines.murmel`*

**What you should see.** Right behind the branch some lines turn back on
themselves. The water swirls there, and that mixes hot and cold.

### A number at a point

1. Hide the streamlines with the eye in front of their row, and click
    **Right** on the view cube again.
2. Press Shift + P and click two pipe diameters behind the branch, in the
    middle of the pipe.

![A probe behind the branch reads 317.2 K](figures/quickstart/probe.jpg)

*View file: `views/probe.murmel`*

**What you should see.** The probe in the view file sits exactly 100 mm behind
the branch and reads **317.2 K** (44 °C). Your own click gives a number close
to it, because it is not at the very same point.

### A check of the mesh at the wall

1. Choose **y_plus** in the list Colour by.
2. Click the corner of the view cube between **Top**, **Left** and **Front**
    to see the wall.

![y+ on the pipe wall: mostly between 20 and 40, higher where the jet speeds up the water](figures/quickstart/y-plus.jpg)

*View file: `views/y-plus.murmel`*

**What you should see.** Most of the wall is between 20 and 40, the average is
31. That fits this case, which needs about 30 or more.

<details markdown="1">
<summary><b>What is y⁺?</b></summary>

At the wall the water stands still, and a little further in it has nearly its
full speed. y⁺ says how thick the first cell at the wall is, measured in the
scale of this thin layer.

There are two ways to treat the layer. With y⁺ of about 1 the cells are thin
enough to follow the speed down to the wall; that needs many cells. With y⁺
of about 30 and more, a formula (a **wall function**) bridges the layer inside
the first cell. This case does the second. In between, from about 5 to 30, the
formula is least accurate.

It is lower where the water is slow, in front of the branch, and highest where
the jet pushes the water along the wall.

</details>

### Keep it

**File ▸ Export ▸ Export image…** writes a picture.
**File ▸ Save session as…** keeps the whole view (colours, streamlines, probe,
camera), so you can go on tomorrow. The view files on this page are such
sessions.

There is much more to see in this result: slices, arrows, surfaces of one
temperature. The
[MurmelCraft quick start](https://github.com/chiefenne/MurmelCraft/blob/main/docs/quickstart.md)
goes on from here with the same files.

<a id="5-the-finer-mesh"></a>

## 8. The finer mesh

Make a mesh with half the cell size inside the pipe and run the same case on
it. The case file stays as it is; `--set` changes the one line with the mesh:

```sh
kofl mesh t_junction.stl mesh_fine --patches patches_ready.json --settings mesh_fine.json
foehn flow t_junction.toml --set 'mesh.file="mesh_fine/foehncraft.vtkhdf"' --out run_fine
```

(Use `t_junction.vtkhdf` without `--patches` if you named the patches
yourself. In PowerShell on Windows, change the line `file = …` in the case
file instead; the quotes of `--set` work differently there.)

**What you should see:**

| | Coarse | Finer |
|---|---|---|
| Cells | 21 966 | 70 838 |
| Iterations | 148 | 214 |
| Time on four cores | about 30 s | about 1½ min |
| Outlet temperature | 306.51 K | 306.51 K |
| Pressure drop | 313 Pa | 316 Pa |

The two numbers hardly change. The field does:

<p align="center"><img src="figures/quickstart/coarse-and-finer.jpg" width="800" height="476" alt="The temperature behind the branch on both meshes with the cells drawn in: on the finer mesh the layer between hot and cold water is thinner and the hot core reaches further"></p>

To see it in MurmelCraft, open `views/finer-mesh.murmel`. Or open
`run_fine/fields.vtkhdf`, colour it by temperature and press `1` for the cell
edges. On the finer mesh the layer between hot and cold water is thinner. The
coarse mesh smears it out, because the temperature changes by 30 K across two
or three cells.

**What it means.** The coarse mesh is good enough for the pressure drop and for
the picture of the flow. It is not good enough for the exact temperature close
to the branch.

<details markdown="1">
<summary><b>The two temperature curves across the pipe</b></summary>

```sh
pip install numpy matplotlib
python3 compare.py run_coarse run_fine
```

<p align="center"><img src="figures/quickstart/profiles.png" width="800" height="373" alt="Temperature over the height of the pipe, two and six diameters behind the branch, on both meshes"></p>

Two diameters behind the branch the meshes differ by 2.4 K on average and by
up to 5.8 K. Six diameters behind it, 1.3 K and 2.7 K remain.

</details>

<details markdown="1">
<summary><b>Is the finer mesh fine enough?</b></summary>

Two meshes cannot answer that. With three meshes you can estimate the
remaining error, the grid convergence index (GCI).
[The recipe on grid studies](recipes/verification.md#gci) shows how, and
[the T-junction study](recipes/flow.md#tjunction-mixing) does it for a laminar
junction.

</details>

<details markdown="1">
<summary><b>Why are the layers at the wall not finer too?</b></summary>

The first layer stays 1.2 mm thick in both meshes, because the wall function
needs y⁺ of about 30 or more. A thinner layer would fall into the range where
the formula is least accurate. It also keeps the comparison clean: only one
thing changes, the size of the cells inside.

</details>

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

## 10. Where to go next

<a id="6-a-mesh-of-blocks"></a><a id="7-refine-only-where-it-matters"></a><a id="8-split-the-hexahedra"></a>

All three go on with the files you have now:

| Page | What you learn |
|---|---|
| [KoflCraft quick start](https://github.com/chiefenne/KoflCraft/blob/main/docs/quickstart.md) | cell sizes, layers at walls and openings, and how to judge a mesh |
| [MurmelCraft quick start](https://github.com/chiefenne/MurmelCraft/blob/main/docs/quickstart.md) | the window, slices, arrows, surfaces of one value, and the search |
| [Blocks and local refinement](quickstart-refine.md) | a mesh of hexahedra, small cells only where they matter, and which mesh is best |

# Part B: with an AI assistant

An AI assistant can do the same steps for you: name the openings, make the
mesh, run the case and look at the result. It uses the same functions as the
commands and buttons above, and you decide what it may do.

## 1. Connect it once

This is the entry for Claude Code, one line for each program. Other
assistants are in [agents.md](agents.md#3-register-it-with-the-assistant).

```sh
cd ~/t-junction && mkdir -p runs
claude mcp add murmelcraft-live -- /full/path/to/murmel mcp --live --root ~/t-junction
claude mcp add koflcraft -- /full/path/to/kofl mcp --read-root ~/t-junction --write-root ~/t-junction
claude mcp add foehn -- /full/path/to/foehn mcp --read-root ~/t-junction --write-root ~/t-junction/runs
claude mcp list
```

`murmel` lies beside `murmelcraft` in the installed folder. With `--live` it
works in your open window, so you see every step (macOS and Linux; on Windows
leave `--live` out).

<details markdown="1">
<summary><b>What may the assistant do?</b></summary>

It may read and write only in `~/t-junction`. For Foehncraft it may read the
folder and write only into `runs`. Before each run it has to ask you. If your
assistant cannot show such a question, the run is refused;
[the action table](agents.md#4-the-action-table) allows it.

`[run.limits]` in the case file allows a run of at most 30 minutes and 2 GB.
Without such limits an assistant cannot start a run at all.

</details>

## 2. Name the openings

Start MurmelCraft, start the assistant in `~/t-junction` and write:

> *"Open t_junction.stl. It is half of a T-junction with a mirror plane at
> x = 0. Name the patches: inlet_cold is the pipe end at the smallest y,
> outlet the end at the largest y, inlet_hot the top of the branch, symmetry
> the mirror plane, all the rest walls. Show me a picture and save it as
> t_junction.vtkhdf."*

![The five patches in the picture of the assistant](figures/quickstart/chat-patches.jpg)

**Check it yourself.** The two ends of the long pipe must have the same area,
and the picture must show the names where you expect them.

<details markdown="1">
<summary><b>The calls of the assistant</b></summary>

| # | Call | What came back |
|---|---|---|
| 1 | `mesh.open` | 9 008 triangles, from (−25, −150, −25) to (0, 450, 130) mm |
| 2 | `patch.select_plane` at (−10, −150, 0) | `inlet_cold`, 56 triangles, 981 mm² |
| 3 | `patch.select_plane` at (−6, 0, 130) | `inlet_hot`, 41 triangles, 308 mm² |
| 4 | `patch.select_plane` at (−10, 450, 0) | `outlet`, 56 triangles, 981 mm² |
| 5 | `patch.select_plane` at (0, 100, 0) | `symmetry`, 129 triangles |
| 6 | `patch.rest` | `walls`, 8 726 triangles |
| 7 | `patch.list` | every triangle is in exactly one patch |
| 8 to 10 | `display.color_by`, `view.standard`, `export.image` | the picture above |
| 11 | `patch.save` | `t_junction.vtkhdf` |

</details>

## 3. Make the mesh

> *"Mesh t_junction.vtkhdf with KoflCraft and the settings in mesh_coarse.json
> into mesh_coarse. First tell me how many cells it will have. Afterwards tell
> me whether the mesh is good."*

A good answer: *"The mesh has 21 966 cells. No face is inverted. The two wall
layers have the thickness you asked for (1.2 and 1.44 mm). The mesh is ready
for Foehncraft."*

**Check it yourself.** The number of cells is in
`mesh_coarse/mesh-evidence.json`. Open the mesh in MurmelCraft and look at the
place where the branch meets the pipe.

<details markdown="1">
<summary><b>The calls of the assistant</b></summary>

| # | Call | What came back |
|---|---|---|
| 1 | `mesh.estimate` | about 21 200 cells, 87 MB of memory, 43 MB of files |
| 2 | `mesh.build` | the mesh in 25 s, and its report |

</details>

## 4. Ask for the run

> *"Check t_junction.toml and run it into runs/coarse. Does the outlet
> temperature fit the heat balance? What should I not trust in this result?"*

A good answer: *"The run converged after 148 iterations. The outlet is at
306.51 K, and the heat balance of the two inlets gives 306.51 K, so no heat is
lost. Do not trust the exact temperature near the branch yet: this is one mesh
only (LIM004), and the wall functions are only partly validated (LIM001,
LIM002)."*

**Check it yourself.** Ask for the numbers of the heat balance and compare
them with [step 3](#3-read-the-case-file). Open `flow.md` in the run folder:
the numbers of the answer must be in it.

<details markdown="1">
<summary><b>The calls of the assistant</b></summary>

The action table allowed the run beforehand.

| # | Call | What came back |
|---|---|---|
| 1 | `case.check` | the case can be run; 21 966 cells, about 240 MB of memory and 50 MB of files |
| 2 | `flow.run` | exit code 0; the last monitor row and eight limitations |
| 3 | `result.read` | the same summary again, from the folder |

</details>

## 5. Look at the result

> *"Open runs/coarse/fields.vtkhdf in MurmelCraft. Show me the way of the hot
> water, coloured by temperature. Is the water well mixed at the outlet?"*

A good answer: *"Not yet. Completely mixed water would have 306.5 K everywhere.
At the outlet the water is at 303.0 K near the top and at 307.8 K near the
bottom. The rest of the hot jet is in the lower half of the pipe."*

**Check it yourself.** Ask the assistant for the points where it read a number,
and place a probe there in the window.

<details markdown="1">
<summary><b>The calls of the assistant</b></summary>

| # | Call | What came back |
|---|---|---|
| 1, 2 | `mesh.open`, `field.list` | 21 966 cells; temperature from 293.1 to 333.2 K |
| 3, 4 | `display.render_mode`, `display.color_by` | shaded, coloured by temperature |
| 5 | `stream.set` from `inlet_hot`, tubes | the streamlines |
| 6, 7 | `view.standard`, `export.image` | a picture like the one at the top of this page |
| 8 | `probe.at` 3 mm below the top wall at the outlet | 303.0 K |
| 9 | `probe.at` 3 mm above the bottom wall at the outlet | 307.8 K |

</details>

## 6. Ask for the finer mesh

> *"Mesh the junction with mesh_fine.json and run the case on that mesh.
> Compare both runs."*

The answer must have the numbers of [step 8](#8-the-finer-mesh) in it.

# If something goes wrong

| What you see | What to do |
|---|---|
| `curl: (22) … 404` | The address has a typing error. Use the download link in [Before you start](#before-you-start). |
| `command not found: foehn` or `kofl` | Open a new terminal, or use the full path of the program. See [install.md](install.md). |
| macOS or Windows warns about an unknown program | [README](../README.md#install) shows how to allow it. |
| The MurmelCraft window does not open, or closes at once | It needs a graphics driver: Metal on macOS, Vulkan on Linux, DirectX 12 on Windows. |
| The STL opens but no panel is on the right | **Prepare ▸ Define patches** opens it. |
| A click takes only a part of a face, or nothing | The tool **Flat** must be on. The pointer must be on the face itself, not on its edge. |
| A view file says that it cannot find the mesh | It looks for `mesh_coarse`, `run_coarse` or `run_fine` beside the folder `views`. Use exactly these names, and do not move the view file. |
| My picture has other colours or another background than here | You have saved your own defaults or the light theme. The view files bring their own colours; the theme is switched with the small moon beside the search. |
| `IN001` … settings format_version 3: this build reads 1 to 2 | Your KoflCraft is older than 1.2.0. Install the version [above](#before-you-start). |
| `IO005` The output folder … exists already | Choose another name, or add `--overwrite` to replace the old mesh. |
| The mesher stops with `PATCH001` … has no role | A patch still has the role Unspecified. Choose the role in the list, or click **Auto**, and save again. |
| The result opens without the colours of a field | MurmelCraft 1.1.0 opens a result in the colours of its patches. Choose a field in Colour by; the list has to be scrolled. |
| The pressure drop is thousands of pascals, not about 300 | The mesh is 1 000 times too small: your `t_junction.toml` or `mesh_coarse.json` is an older copy. Take the files of the download and make the mesh into a new folder. |
| `MESH003` … No such file or directory | Paths in the case file start in the folder of the case file. Start the commands in `~/t-junction` and look whether `mesh_coarse/foehncraft.vtkhdf` is there. |
| `BC001` … no boundary condition, `BC002` … the mesh has no such boundary | A name in the case file differs from the patch name in the mesh. The message lists the names of the mesh. |
| The run diverged (`RUN014`) | The report `divergence.md` in the run folder names the place and the likely causes. Check first the size of the mesh: a mesh of KoflCraft is in metres, so its case needs no `scale`. On your own mesh, try `--set solver.momentum.relaxation=0.5`. |
| The run stops at 1 000 iterations | It did not converge, and the exit code is not 0. Look at `residuals.svg`. Curves that still fall need more iterations: `--set solver.max_iterations=2000`. |
| The run is much slower than here | Close other programs that compute. `--threads 4` sets the number of threads. A laptop on battery is slower. |
| Not enough memory | The coarse run needs about 0.3 GB, so this is rare. Your own meshes: `--check` shows the estimate. |
| The run does not use the graphics card | That is normal. The case runs on the processor; a graphics card pays off with millions of cells ([GPU recipes](recipes/gpu.md)). |
| The assistant is refused with `MCP002` | The case has no `[run.limits]`. Take the case file of the quick start, or add them. |
| The assistant is refused with `MCP005` | Your assistant cannot ask you. Set `start-run = "allow"` in [the action table](agents.md#4-the-action-table). |

More causes: [troubleshooting.md](troubleshooting.md). Is it something else?
Open an [issue](https://github.com/chiefenne/Foehncraft/issues) with the
message and the file `flow.log`.
