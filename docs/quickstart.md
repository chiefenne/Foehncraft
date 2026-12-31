# Quick start: hot water mixes into cold water

You take a pipe junction from its STL file to a picture of the flow. Hot
water (60 °C) enters a pipe of cold water (20 °C) through a side branch. You
name the openings, make the mesh, compute the flow and the temperature, and
look at the result. This takes about half an hour; the computation itself
about 30 seconds. Then you do it again on finer meshes and see what changes.

<p align="center"><img src="figures/quickstart/mixing.jpg" width="800" height="481" alt="Streamlines of the hot water, coloured by temperature: they enter through the branch, bend into the pipe and mix"></p>

The whole way is on this page. Three programs work one after the other:

| Step | Program | What happens |
|---|---|---|
| [1](#1-name-the-openings-murmelcraft) | MurmelCraft | you name the openings and walls of the STL |
| [2](#2-make-the-mesh-koflcraft) | KoflCraft | fills the pipe with cells |
| [3](#3-read-the-case-file) to [6](#6-look-at-the-numbers) | **Foehncraft** | computes flow and temperature |
| [7](#7-look-at-the-result-murmelcraft) and [8](#8-look-closer-and-get-to-know-the-window) | MurmelCraft | you look at the result and get to know the window |
| [9](#9-the-finer-mesh) to [12](#12-split-the-hexahedra) | all three | finer meshes, blocks and local refinement |

[Part A](#part-a-by-hand) does it by hand, [Part B](#part-b-with-an-ai-assistant)
with an AI assistant. If a step does not work, look at
[If something goes wrong](#if-something-goes-wrong).

## Before you start

Install the three programs with the installer
[Kraxn](https://github.com/chiefenne/MurmelCraft/blob/main/docs/kraxn.md): tick MurmelCraft, KoflCraft and
FoehnCraft. The other ways are in the [README](../README.md#install). You
need KoflCraft 1.2.0 or newer (`kofl info` shows the version), so update an
older installation first. A graphics card for computing is not needed. Then
make a folder and get the
input files (macOS, Linux, or Git Bash on Windows):

```sh
mkdir -p ~/t-junction && cd ~/t-junction
base=https://raw.githubusercontent.com/chiefenne/Foehncraft/main/examples/quickstart
for f in t_junction.stl patches_ready.json mesh_coarse.json mesh_fine.json t_junction.toml compare.py; do
  curl -fLO $base/$f
done
```

Without a terminal, download them one by one from
[examples/quickstart](../examples/quickstart).

The geometry is one half of the junction, because the other half is its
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

    ![The pointer rests on the flat face of the half pipe and the whole face is outlined](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/01-hover-the-plane.png)

3. Click. A small window asks for the name. Type `symmetry` and press Enter.
    The role changes to Symmetry by itself, because the name says so.

    ![The name window with the name symmetry and the role Symmetry](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/02-name-the-patch.png)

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

    ![Five patches in five colours: symmetry, inlet_cold, inlet_hot, outlet and walls](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/03-five-patches.png)

6. Compare the list with this one. The numbers are the triangles of each
    patch:

    | symmetry | inlet_cold | inlet_hot | outlet | walls |
    |---|---|---|---|---|
    | 129 | 56 | 41 | 56 | 8 726 |

    A wrong click is no problem: Ctrl + Z (Cmd + Z on a Mac) takes it back,
    and a double-click on a name in the list changes it.

7. Choose **Prepare ▸ Save surface file as…** and save as `t_junction.vtkhdf`
    in the same folder. This file holds the triangles together with your
    names.

More about naming, also for openings that are not flat:
[Boundary patches of a surface model](https://github.com/chiefenne/MurmelCraft/blob/main/docs/patches.md).

You can skip this step on a first try: the file `patches_ready.json` from the
download holds the same names, and step 2 shows the command that uses it.

## 2. Make the mesh (KoflCraft)

The solver computes on cells that fill the inside of the pipe. KoflCraft makes
them. `mesh_coarse.json` says how:

| Setting | What it does |
|---|---|
| `units` | the numbers of the STL and of this file are millimetres |
| `size` | the cells are between 2 and 5 mm; small ones at the rounded edge of the branch, large ones in the pipe |
| `layers` | two flat layers of cells along the wall, the first 1.2 mm thick, the second 1.2 times that |
| `advanced` | how far the mesh may be from the STL |

If you named the openings in step 1 and saved `t_junction.vtkhdf`:

```sh
cd ~/t-junction
kofl mesh t_junction.vtkhdf mesh_coarse --settings mesh_coarse.json
```

If you skipped step 1, take the STL and the names from the download:

```sh
kofl mesh t_junction.stl mesh_coarse --patches patches_ready.json --settings mesh_coarse.json
```

Both give the same mesh. It takes about half a minute. (The numbers on this
page are from the day it was written; another version of the programs gives
a few percent more or fewer cells and iterations.) The mesh is in the folder
`mesh_coarse`, and it is in metres, the unit of the solver.

**Is it good?** Look at `mesh_coarse/mesh-evidence.json`:

| Entry | Coarse mesh | What it should be |
|---|---|---|
| `cells` | 21 966 | what your computer can handle |
| `inverted_faces`, `tangled_cells` | 0 and 0 | always 0 |
| `patches` | five, with their roles | every opening is there and has the right role |

Then look at it: open `mesh_coarse/foehncraft.vtkhdf` in MurmelCraft and click
**Right** on the view cube.

![The mesh in MurmelCraft, seen on the mirror plane](https://raw.githubusercontent.com/chiefenne/KoflCraft/main/docs/figures/quickstart/mesh-window.png)

You see polyhedral cells inside and flat layers along the wall. At the inlets
and the outlet every polyhedron goes on as three layer cells that grow
towards the opening. The
[KoflCraft quick start](https://github.com/chiefenne/KoflCraft/blob/main/docs/quickstart.md) explains every
setting, the report and why the first layer is 1.2 mm thick.

**Layers for each opening.** Without any setting, every inlet and outlet gets
three layers. You can change that for one opening. Copy `mesh_coarse.json` to
`my_openings.json` and replace its `"layers"` line with this one, which gives the
outlet five layers that grow faster and the hot inlet none:

```json
 "layers": {"count": 2, "first_height": 1.2, "growth": 1.2,
   "openings": {"patches": {"outlet": {"count": 5, "growth": 1.3}, "inlet_hot": {"count": 0}}}},
```

```sh
kofl mesh t_junction.stl my_openings --patches patches_ready.json --settings my_openings.json
```

The summary shows what each opening got:

```
  Layers at the openings, from the polyhedra outwards
    inlet_cold  3 layers, 4.461 to 6.424 mm, together 16.24 mm
    outlet      5 layers, 4.466 to 12.76 mm, together 40.39 mm, as set
```

`count`, `growth` and `first_height` can be set for one opening under
`patches`, or for all of them directly under `openings`. `"count": 0` turns
the layers off.
[All about the layers at the openings](https://github.com/chiefenne/KoflCraft/blob/main/docs/mesh.md#layers-at-the-openings).

## 3. Read the case file

Everything the solver needs to know is in one text file, `t_junction.toml`.
Open it in an editor. These are its main parts:

| Part | What it says |
|---|---|
| `[mesh]` | which mesh. It is in metres, as the solver needs it |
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

## 4. Check the case

```sh
cd ~/t-junction
foehn flow t_junction.toml --check
```

The check reads the case and the mesh and computes nothing. It ends with
`the case can be run` and an estimate of memory and disk space. A typing
error in the case file shows up here, with the line and a suggestion.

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

The columns are the residuals: how far the equations are from being
fulfilled. They must fall. The run stops when the first six are below 10⁻⁵,
here after 148 iterations and about 30 s on four cores of a small server.

At the end look for the line **Exit code**. `0` means that the run converged
and every built-in check passed.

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

gives the iteration, the outlet temperature and the pressure at the cold
inlet:

| | Coarse mesh | Expected |
|---|---|---|
| Outlet temperature | 306.51 K | 306.51 K |
| Pressure drop from the cold inlet to the outlet | 313 Pa | |

The outlet temperature is right. It shows that no heat is lost, but it does
not show that the temperature is right in every place. That is what the finer
mesh is for.

Foehncraft also lists the **limitations** of the result, in `flow.md` and at
the end of the output (`LIM001` and so on). They say what has not been shown
for this case. The most important one here is `LIM004`: with one mesh only,
nobody knows how much the mesh changes the result.

## 7. Look at the result (MurmelCraft)

**The temperature on the mirror plane**

1. **File ▸ Open…** and pick `run_coarse/fields.vtkhdf`. The names of the
    openings and walls are in the list on the left, under Patches.
2. Press `2` for the shaded look without cell edges.
3. The result opens coloured by its velocity (up to version 1.1.0 by patch).
    Open the list **Colour by** in the toolbar, go to the fields and
    choose **temperature**.
4. Click the face **Right** of the view cube. You now look straight at the
    mirror plane, that is, into the middle of the pipe.

    ![The temperature on the mirror plane: the hot jet from the branch bends into the pipe and mixes on the way to the outlet](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/04-temperature.png)

    The scale is in kelvin: 293 K is 20 °C and 333 K is 60 °C. The hot jet
    does not reach the opposite wall. The cold water pushes it back up and
    carries it along the middle of the pipe.

**The way of the hot water**

1. Under RESULTS on the left, click the **+** of *Slices and surfaces* and
    choose **Add streamlines ▸ From a patch ▸ inlet_hot**. The pipe turns
    see-through and lines show the way of the water.
2. Right-click the new row *Streamlines 1* for its look: **Shaded tubes**,
    and **Colour by** temperature. Click a corner of the view cube for a view
    in perspective.

    ![Tubes follow the hot water from the branch into the pipe](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/05-streamlines.png)

**A number at a point**

1. Hide the streamlines with the eye in front of their row, and click
    **Right** on the view cube again.
2. Press Shift + P and click two pipe diameters behind the branch, in the
    middle of the pipe. The probe shows the temperature there, about 317 K
    (44 °C). It depends on where you click; the picture is from an older mesh.

    ![A probe behind the branch reads 320.5 K](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/06-probe.png)

**A check of the mesh at the wall**

1. Choose **y_plus** in the list Colour by. It says how thick the first cell
    at the wall is, measured in the scale of the turbulence there. This mesh
    uses wall functions, which work best with values of about 30 and more. The
    average here is 31. It is lower where the water is slow, in front of the
    branch.

    ![y+ on the pipe wall: mostly between 20 and 45, higher where the jet speeds up the water](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/07-y-plus.png)

**Keep it**

1. **File ▸ Export ▸ Export image…** writes a picture.
    **File ▸ Save session as…** keeps the whole view (colours, streamlines,
    probe, camera), so you can go on tomorrow.

## 8. Look closer and get to know the window

You have a first picture. These steps show more of the flow, and on the way
you meet the parts of the window you will use every day. You cannot break
anything: Ctrl + Z takes back every step, also a turn of the camera. On a Mac,
read Cmd for Ctrl and Option for Alt.

![The window with numbers on its parts](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/08-the-window.png)

| | Part | What it is for |
|---|---|---|
| 1 | **Menus** | every command, sorted by topic, with its key beside it |
| 2 | **Search** (`S`) | finds every command, field and patch by its name |
| 3 | **Toolbar** | what you need most: fit, view, look, Colour by |
| 4 | **Model tree** (`T`) | everything in the scene. The eye hides a row, a right-click shows what you can do with it, the **+** adds something new |
| 5 | **View cube** | click a face, an edge or a corner to look from there |
| 6 | **Colour bar** | the scale; its title opens the settings of the colours |
| 7 | **Properties** (`P`) | the numbers of the row you selected in the tree |
| 8 | **Status bar** | hints for the mouse, the number of cells, messages in red if something fails |

**Switch between quantities**

1. Click the name of the quantity on top of the colour bar. A menu opens. Its
    first row holds the list of all quantities. Choose **speed**, then
    **pressure**, then **k** (the energy of the turbulence). The menu stays
    open, so you can go through them one by one.

    ![The menu of the colour bar with the list of quantities; speed is shown in bands](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/09-quantities.png)

    The water is fastest in the jet, where it bends round the corner into the
    pipe. Right behind the branch it nearly stands still, and the pressure is
    lowest there. The turbulence is strongest between the two.

2. In the same menu, click **Banded** and **Contour lines**. Bands make it
    easier to read a value from a picture. The keys `B` and `L` do the same.
3. Go back to **temperature** and to **Smooth**. Close the menu with Esc.

**Cut through the pipe**

1. Click the house above the view cube, or press `R`, for the home view. Then
    press Shift + Y. A slice cuts the pipe in the middle, three pipe diameters
    behind the branch. Drag the white arrow to move it, and the orange and blue
    ones to tilt it. Then take the moves back with Ctrl + Z.
2. Right-click the row *Slice 1* in the tree and choose **Arrows on this
    slice**. Right-click the new row *Arrows: velocity* and choose **Only the
    part in the slice**. The arrows now show how the water turns, without its
    way along the pipe.
3. Hide the pipe with the eye in front of `fields.vtkhdf`, press Alt + 1 to
    look from the front and zoom in with the mouse wheel. Shift + H hides the
    handles of the slice.

    ![The slice from the front: warm in the middle, arrows go up along the wall and down in the middle](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/10-swirl.png)

    The water goes up along the wall and comes down in the middle. The other
    half of the pipe does the same in the mirror, so the jet makes a pair of
    vortices. They stir the hot water into the cold.

4. Show the pipe again with its eye and press `R`. Right-click *Slice 1* and
    choose **Slice: a series of 5 through the mesh**. You see how the hot core
    grows wider and cooler on its way.

    ![Five slices through the see-through pipe, coloured by temperature](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/11-slices.png)

**Where is it hotter than …?**

1. Hide the slice and the arrows with their eyes. Press Alt + I. A surface
    appears on which the temperature has one value everywhere, an iso-surface.
    A small mark on the colour bar shows the value.
2. Press `S`, type `iso temperature 320` and press Enter. Inside this surface
    the water is hotter than 320 K (47 °C). Now try 310: that surface reaches
    the outlet.

    ![The surface of 320 K ends less than three pipe diameters behind the branch](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/12-hot-core.png)

**Find any command with the search**

You just used it: `S` opens the search, and it is the fastest way to
everything in MurmelCraft.

1. Press `S` and type `vortcity`, with the typing error. **Derive vorticity**
    is still the first hit. Press Enter. MurmelCraft computes the vorticity
    and adds it at the end of the list of quantities of the colour bar.

    ![The search finds Derive vorticity although the word has a typing error](https://raw.githubusercontent.com/chiefenne/MurmelCraft/main/docs/images/quickstart/13-search.png)

2. The search also takes a command with its values in one line:

    | Type | What happens |
    |---|---|
    | `colour field pressure` | colours by pressure |
    | `slice y 0.1` | moves the slice 0.1 m from the middle of the model towards the branch |
    | `iso temperature 310` | sets the iso-surface to 310 K |
    | `undo` | finds the undo and shows its key |

    A grey hit does not fit at the moment. **Tab** opens a small form
    for the values of a hit, **F1** opens its page in the manual, and the arrow
    up brings back what you typed before.

**Good to know**

- **Ctrl + B** saves the view with its camera. It gets a row under *Saved
  views*; `V` goes from one to the next.
- **Ctrl + F** filters the tree. Type `inlet` and only the two inlets are left
  under Patches.
- **Ctrl + /** lists all keys, and **F1** opens the manual.
- The small moon beside the search changes between dark and light. Light is
  often better for a report.
- **Alt + T** makes the pipe see-through or solid.

What else MurmelCraft can show of a result (charts, regions, your own
formulas, movies) is in its
[post-processing guide](https://github.com/chiefenne/MurmelCraft/blob/main/docs/post-processing.md).

<a id="5-the-finer-mesh"></a>

## 9. The finer mesh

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
| Cells | 21 966 | 70 838 |
| Iterations | 148 | 214 |
| Time on four cores | about 30 s | about 1½ min |
| Outlet temperature | 306.51 K | 306.51 K |
| Pressure drop | 313 Pa | 316 Pa |

(FoehnCraft before version 2.4.5 gives 298 Pa and 291 Pa, because it smoothed
the speeds in all cells when a mesh had a few badly shaped ones.)

The two numbers hardly change. The field does:

<p align="center"><img src="figures/quickstart/coarse-and-finer.jpg" width="800" height="475" alt="The temperature behind the branch on both meshes with the cells drawn in: on the finer mesh the layer between hot and cold water is thinner and the hot core reaches further"></p>

You can see it yourself: open `run_fine/fields.vtkhdf` in MurmelCraft, colour
it by temperature and press `1` for the cell edges. On the finer mesh the
layer between hot and cold water is thinner. The coarse
mesh smears it out, because the temperature changes by 30 K across two or
three cells. The two curves across the pipe show the same:

```sh
pip install numpy matplotlib
python3 compare.py run_coarse run_fine
```

<p align="center"><img src="figures/quickstart/profiles.png" width="800" height="373" alt="Temperature over the height of the pipe, two and six diameters behind the branch, on both meshes"></p>

Two diameters behind the branch the meshes differ by 2.4 K on average and by
up to 5.8 K. Six diameters behind it, 1.3 K and 2.7 K remain. So the coarse
mesh is good enough for the pressure drop and for the picture of the flow. It
is not good enough for the exact temperature close to the branch.

**Is the finer mesh fine enough?** Two meshes cannot answer that. With three
meshes you can estimate the remaining error, the grid convergence index
(GCI). [The recipe on grid studies](recipes/verification.md#gci) shows how,
and [the T-junction study](recipes/flow.md#tjunction-mixing) does it for a laminar
junction.

<a id="6-a-mesh-of-blocks"></a>

## 10. A mesh of blocks

KoflCraft can also fill the junction with hexahedra in blocks. It finds the
two pipes in the STL by itself and proposes 27 blocks. You look at them, and
only then it builds the mesh. (This step needs KoflCraft 1.1.0 or newer.)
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

<a id="7-refine-only-where-it-matters"></a>

## 11. Refine only where it matters

The finer mesh of step 9 is finer everywhere, also where nothing happens. The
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

**Which mesh is best?** A fifth mesh with 177 668 cells is the measure. It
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

<a id="8-split-the-hexahedra"></a>

## 12. Split the hexahedra

Blocks can be refined without a new mesh. Foehncraft reads the finished run
and splits the hexahedra into eight where a quantity is large. It can use
several quantities at once, here the pressure gradient and the turbulent
kinetic energy `k`. (This step needs Foehncraft 2.4.5 or newer.)

```sh
foehn flow t_junction.toml --set 'mesh.file="mesh_block/foehncraft.vtkhdf"' --set solver.algorithm=coupled --set 'mesh.refine={result="run_block/fields.vtkhdf", by=["grad(pressure)", "k"], share=0.06, levels=2, keep={walls=0.003, inlet_cold=0.025, inlet_hot=0.025, outlet=0.025}}' --out run_hex
python3 judge.py run_reference run_block run_hex
```

The run takes about 1½ minutes. What the settings mean:

- `by`: each quantity ranks the cells from the largest value down, and a cell
  counts with its better rank. So both have the same say, whatever their unit.
- `share`: 6 % of the volume is refined, for both together.
- `levels`: the better half of it is split twice.
- `keep`: nothing changes within 25 mm of the inlets and the outlet, and
  within 3 mm of the wall. That leaves the two cells on the wall whole, so
  y⁺ stays at 30 and the wall functions still fit. With split cells on the
  wall this run does not settle.

<p align="center"><img src="figures/quickstart/hex-refined.jpg" width="800" height="448" alt="The temperature behind the branch with the cells drawn in, four times: the blocks, the blocks refined by the pressure gradient around the mouth of the branch, by the turbulent kinetic energy along the jet, and by both, with small cells in both places"></p>

For the other two pictures, write only one quantity into `by`. (`k` alone
marks the same cells as the turbulence intensity of step 11, because one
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

## 13. What this case leaves out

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
leave `--live` out). For FoehnCraft the assistant may read the folder and write
only into `runs`. Before each run it has to ask you. If your assistant cannot
show such a question, the run is refused;
[the action table](agents.md#4-the-action-table) allows it.

## 2. Name the openings and make the mesh

Start MurmelCraft, start the assistant in `~/t-junction` and write:

> *"Open t_junction.stl. It is half of a T-junction with a mirror plane at
> x = 0. Name the patches: inlet_cold is the pipe end at the smallest y,
> outlet the end at the largest y, inlet_hot the top of the branch, symmetry
> the mirror plane, all the rest walls. Show me a picture and save it as
> t_junction.vtkhdf. Then mesh it with KoflCraft and the settings in
> mesh_coarse.json into mesh_coarse, and tell me whether the mesh is good."*

**Check it yourself.** The two ends of the long pipe must have the same area,
and the picture must show the names where you expect them.

## 3. Ask for the run

Then write:

> *"Check t_junction.toml and run it into runs/coarse. Does the outlet
> temperature fit the heat balance? What should I not trust in this result?"*

These are the calls of the recorded chat (the action table allowed the run
beforehand):

| # | Call | What came back |
|---|---|---|
| 1 | `case.check` | the case can be run; 21 966 cells, about 240 MB of memory and 50 MB of files |
| 2 | `flow.run` | exit code 0; the last monitor row and eight limitations |
| 3 | `result.read` | the same summary again, from the folder |

`[run.limits]` in the case file allows a run of at most 30 minutes and 2 GB.
Without such limits an assistant cannot start a run at all.

A good answer from these numbers: *"The run converged after 148 iterations.
The outlet is at 306.51 K, and the heat balance of the two inlets gives
306.51 K, so no heat is lost. Do not trust the exact temperature near the
branch yet: this is one mesh only (LIM004), and the wall functions are only
partly validated (LIM001, LIM002)."*

**Check it yourself.** Ask for the numbers of the heat balance and compare
them with [step 3](#3-read-the-case-file). Open `flow.md` in the run folder:
the numbers of the answer must be in it.

## 4. Look at the result

> *"Open runs/coarse/fields.vtkhdf in MurmelCraft. Show me the way of the hot
> water, coloured by temperature. Is the water well mixed at the outlet?"*

It is not yet: completely mixed water would have 306.5 K everywhere, and the
rest of the hot jet is still warmer than that in the middle of the pipe.

**Check it yourself.** Ask the assistant for the points where it read a
number, and place a probe there in the window.

## 5. Ask for the finer mesh

> *"Mesh the junction with mesh_fine.json and run the case on that mesh.
> Compare both runs."*

## 6. Ask for blocks and for a local refinement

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
| The MurmelCraft window does not open, or closes at once | It needs a graphics driver: Metal on macOS, Vulkan on Linux, DirectX 12 on Windows. |
| The STL opens but no panel is on the right | **Prepare ▸ Define patches** opens it. |
| A click takes only a part of a face, or nothing | The tool **Flat** must be on. The pointer must be on the face itself, not on its edge. |
| `IN001` … settings format_version 3: this build reads 1 to 2 | Your KoflCraft is older than 1.2.0. Update it as in the next row. |
| `IN002` … unknown field `units` | Your KoflCraft is older than 1.1.0. Update it (with Kraxn, or `git pull` and `cargo install --locked --path crates/mesh-cli`) and check with `kofl info`. Do not delete the line: the mesh would be 1 000 times too large for the case. |
| The mesher stops with `PATCH001` … has no role | A patch still has the role Unspecified. Choose the role in the list, or click **Auto**, and save again. |
| The result opens without colours | Up to version 1.1.0 of MurmelCraft a result opens in the colours of its patches. Choose a field in Colour by; the list has to be scrolled. |
| The pressure drop is thousands of pascals, not about 300 | The mesh is 1 000 times too small: your `t_junction.toml` or `mesh_coarse.json` is an older copy. Download the input files again and make the mesh into a new folder. |
| `MESH003` … No such file or directory | Paths in the case file start in the folder of the case file. Start the commands in `~/t-junction` and look whether `mesh_coarse/foehncraft.vtkhdf` is there. |
| `BC001` … no boundary condition, `BC002` … the mesh has no such boundary | A name in the case file differs from the patch name in the mesh. The message lists the names of the mesh. |
| The run diverged (`RUN014`) | The report `divergence.md` in the run folder names the place and the likely causes. Check first the size of the mesh: a mesh of KoflCraft is in metres, so its case needs no `scale`. On your own mesh, try `--set solver.momentum.relaxation=0.5`. |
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
