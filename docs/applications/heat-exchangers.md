# Heat exchangers

Part of the [Engineering Gallery](../applications.md): shell and tube,
plate and finned exchangers, with the fluids and the metal in one mesh for
conjugate heat transfer (recipes [156](../recipes/energy.md#cht-solids) to
[190](../recipes/energy.md#cht-cycle)).

| # | Application | Sector | Confidence |
|---|---|---|---|
| 203 | [Shell and tube heat exchanger: hot air, water and steel in one conjugate case](#shell-tube-hx) | heat exchangers | demonstration |

---

<a id="shell-tube-hx"></a>
## 203. Shell and tube heat exchanger: hot air, water and steel in one conjugate case

<img src="../figures/applications/hx_hero.jpg" alt="Stepped cutaway of the shell and tube exchanger on a dark background: in the front half the housing, tubes and inlet nozzle are cut on the mid plane, showing the air temperature around the tubes (300 °C yellow in the inlet nozzle, about 100 to 250 °C between the tubes), the water in the tubes near 20 °C in blue and the steel in grey; in the rear half the whole tubes and baffles with air stream lines coloured by temperature winding round the baffles to the outlet at about 125 °C" width="800" height="450">

*The counter-flow case on level 0 (2 500 iterations), drawn by
`hero.py`: `python3 examples/applications/shell_tube_hx/hero.py
output/hx_counterflow/fields.vtkhdf hero.png` (pyvista, h5py, matplotlib;
`xvfb-run -a` on a headless box).*

**Problem.** A compact shell and tube exchanger: hot air flows around the
tube bundle on the shell side, guided by three segmental baffles, and heats
water that flows through seven tubes from one end chamber to the other. To
compute the heat duty both fluids and every metal part must share one mesh
whose faces match across every interface. This entry builds that mesh from
the CAD assembly with Gmsh and solves the air, the water and the steel in
one steady conjugate case, with the water in coflow and in counter flow.

| | |
|---|---|
| Sector | heat exchangers |
| Geometry | `examples/applications/shell_tube_hx/shell_tube_hx.step` (realistic, not from a real project): shell of inner diameter 90 mm, wall 6 mm, dished heads, 474 mm long; seven tubes 21 × 3 mm, 300 mm long; two tubesheets and three segmental baffles 6 mm thick (cut 20 mm off the axis, alternating); tube-side nozzles DN 40 on top, shell-side nozzles DN 30 on the sides |
| Mesh | Gmsh tetrahedra (HXT, Netgen optimised), no prism layers; level 2 (3 mm): 983 249 cells, 196 435 nodes; largest non-orthogonality 73.6° (2 faces above 70°), 74 faces of skewness above 0.9 (D50 remediation); level 0 (5.1 mm): 477 921 cells |
| Cell zones | `shell_side` (hot air), `tube_side` (water: the end chambers and the tube bores), `tubes`, `tubesheets`, `baffles`, `housing` |
| Boundaries | `tube_nozzle_front`, `tube_nozzle_rear` (water), `shell_nozzle_front`, `shell_nozzle_rear` (air), `housing_outer` (every outer face of the housing) |
| Interfaces | found by the solver from the cell zones (`interface-<region>`, recipe 156); the two fluids touch nowhere |
| Run cost | meshing 40 s (level 0) to 2 min (level 2) on one core; the flow on level 0, 2 500 iterations in 90 min on four cores |
| Confidence | **demonstration**: one mesh (level 0), the water-side heat flows not settled (C3), see the check card |
| Boundary conditions | hot air in through `shell_nozzle_front` at 15 m/s and 300 °C, out through `shell_nozzle_rear` at 1.5 bar; water in through a top nozzle at 5 m/s and 20 °C, out through the other at 1 bar (absolute values, case format 0.7: each fluid at its own operating pressure, D239); housing outside at 25 °C; everything starts at rest, the air at 300 °C and the water at 20 °C, each at its own outlet pressure (D238) |
| Case files | `applications/shell_tube_hx/mesh.toml` (mesh check); `case_coflow.toml` (water in at `tube_nozzle_front`, the air's end) and `case_counterflow.toml` (water in at `tube_nozzle_rear`); `flow_images.py` draws the flow and steel images |

### The mesh

<img src="../figures/applications/hx_mesh_section.png" alt="Section through the mesh of the shell and tube heat exchanger: hot air on the shell side, water in the end chambers and the tube bores, tubes, tubesheets, baffles and housing in their own colours" width="800" height="400">

*The section x < 0 (whole cells): water in the end chambers and in the
bore of the centre tube (blue), hot air between the tubesheets (orange),
the three baffles alternating top and bottom, the housing around them.*

<img src="../figures/applications/hx_mesh_cutaway.png" alt="Cut-away of the housing with the surface mesh of the tube bundle, tubesheets and segmental baffles" width="800" height="400">

*The housing cut open, the bundle whole: seven tubes, the two tubesheets
and the three segmental baffles with their surface mesh.*

### Volumes and interfaces

The zone volumes match the CAD solids: tubes 7 × 50 893.8 mm³, tubesheets
2 × 23 623.2 mm³, baffles 3 × 18 470.4 mm³ exactly, the housing to
1·10⁻⁵. The interfaces the solver will couple:

| Zone | Zone | Area (cm²) |
|---|---|---:|
| shell_side | tubes | 1 263.4 |
| shell_side | housing | 883.8 |
| shell_side | baffles | 193.0 |
| shell_side | tubesheets | 78.7 |
| tube_side | tubes | 1 013.4 |
| tube_side | housing | 643.5 |
| tube_side | tubesheets | 78.7 |
| tubes | baffles | 66.7 |
| tubes | tubesheets | 55.4 |
| tubesheets | housing | 33.9 |
| baffles | housing | 32.9 |

### How the mesh is built

`mesh.py` reads only the housing from the STEP file. The tubes, tubesheets
and baffles are rebuilt as exact OpenCASCADE primitives with the
dimensions of the STEP file (the same to 10⁻¹² mm): a Boolean cut of the
STEP tubes from the void inside the housing returned wrong pieces (tube
walls classified as fluid), the primitives do not. One `fragment` of a box,
the housing, four nozzle plugs and every internal part then gives each
piece once, with shared faces. A piece takes its zone from the inputs that
contain it (housing before tube bore before tube wall before tubesheet
before baffle); a piece only inside the box is fluid, on the shell side
between the tubesheets and on the tube side beyond them. The plugs, short
discs just outside the nozzle ends, close the nozzles: their flat faces
become the four inlet and outlet boundaries. The script stops when the two
fluids share a face or a nozzle face is missing.

### The flow cases

Two steady conjugate cases share the mesh. Air enters the shell side
through the side nozzle at the front end (x = −100 mm) at 15 m/s and
300 °C and leaves at the rear end against 1.5 bar. Water
enters at 5 m/s and 20 °C and leaves against 1 bar: through
`tube_nozzle_front` in `case_coflow.toml`, so both streams run from the
front to the rear end, and through `tube_nozzle_rear` in
`case_counterflow.toml`, against the air (counter flow overall; in the
baffle windows the air crosses the tubes). The outside of the housing is
held at 25 °C, the metal is plain carbon steel. Reynolds numbers: about
9 400 for the air in its nozzle, 7.6·10⁴ for the water in the tubes
(5.1 m/s, d = 15 mm); k-ω SST with the automatic wall treatment and the
thermal wall function. Each fluid region names its own material
(`[regions.air]` with air, `[regions.water]` with water, D194).
The pressures are absolute (case format 0.7, D239): `pressure = 1.5e5`
at the air outlet and `1.0e5` at the water outlet, and each fluid takes
its own outlet as its operating pressure (the log lists both, PRS005).
Each region starts on its own (D238): `[regions.air.initial] temperature
= "inlet"` starts the air at its 300 °C, the water at its 20 °C, the
steel at the 20 °C of `[energy] initial`, and each fluid at its own
outlet pressure (REG010).

### Results

Both cases ran on level 0 (477 921 cells, 220 985 of them in the two
fluids) with the coupled solver from rest, the energy equation with the
vertex limiter of D237 (`limiter = "mlp"`), k-ω SST in both fluids.

<img src="../figures/applications/hx_flow_temperature.png" alt="Section through both air nozzles and the axis of the exchanger, temperature from 15 to 300 °C: the hot air enters at the top left at 300 °C, cools to about 120 °C across the four baffle compartments and leaves at the bottom right; the water in the end chambers and tubes and the steel stay near 20 °C" width="800" height="419">

*Coflow, iteration 3 250: the air cools from 300 °C to 123 °C across the
four compartments between the baffles; the water, the tubes and the
housing stay within a few kelvin of 20 °C.*

<img src="../figures/applications/hx_flow_speed.png" alt="The same section coloured by the speed from 0 to 25 m/s, steel grey: a 15 m/s jet from the inlet nozzle, faster flow through the baffle windows and up to about 25 m/s into the outlet nozzle, slow water in the end chambers and about 5 m/s in the tubes" width="800" height="424">

*The speed on the same section: the air jet of the inlet nozzle, the
windows of the segmental baffles and the outlet nozzle; the water at
about 5 m/s in the tubes.*

<img src="../figures/applications/hx_flow_tube_plane.png" alt="Plane x = 0 through the two water nozzles and two tubes, temperature: the air between the baffles cools from red near the inlet to green at the outlet end, the baffle cuts alternating top and bottom" width="800" height="388">

*The plane through the water nozzles: the air winds around the baffle
cuts, alternately above and below the tubes.*

| | Coflow | Counter flow |
|---|---|---|
| Iterations | 3 250 | 2 500 |
| Air outlet, mixed mean | 396.6 K (123.5 °C) | 397.0 K (123.8 °C) |
| Heat given up by the air | 1.722 kW | 1.719 kW |
| Heat into the outer housing face (25 °C) | 0.86 kW (0.77 to 0.86 over the last 600 iterations) | 0.80 kW |
| Heat taken up by the water | 2.58 kW (2.49 to 2.59) | 2.51 kW |
| Temperature rise of the water | 0.094 K | 0.088 K |
| Effectiveness of the air side, ε = (T_air,in − T_air,out)/(T_air,in − T_water,in) | 0.630 | 0.629 |
| Pressure drop, air / water | 905 Pa / 47.5 kPa | 909 Pa / 48.9 kPa |

**Coflow and counter flow give the same result.** The water carries
6.2 kg/s, about 2 600 times the heat capacity flow of the air (9.5 g/s):
C_r = C_air/C_water = 3.8·10⁻⁴, so the water warms by less than 0.1 K and
the flow arrangement drops out of ε-NTU (for C_r → 0, ε = 1 − e^(−NTU)
for every arrangement; here NTU = 0.99, UA = 9.7 W/K). The two runs agree
within the swing of the iterations. The water also takes up the heat that
enters through the outer housing face, held at 25 °C above the 20 °C of
the water: 0.8 kW, almost half of the air's heat.

### Steel temperatures

<img src="../figures/applications/hx_steel_cutaway.png" alt="Cut-away of the exchanger, the housing cut open at x = 0 around the whole tube bundle, coloured by the steel temperature from 20 to 30 °C: the tubes and the tubesheets dark at 20 to 24 °C, the rims of the three baffles and the housing near the air nozzles warmer, up to about 27 °C" width="800" height="507">

*Coflow, iteration 3 250: the housing cut open at x = 0 around the whole
tube bundle. The colour range is 20 to 30 °C, not the 15 to 300 °C of the
flow images: the steel stays within a few kelvin of the water.*

<img src="../figures/applications/hx_steel_bundle.png" alt="The tube bundle alone from the other side, coloured by the steel temperature from 20 to 30 °C: seven dark tubes near 21 °C, the two tubesheets at 21 to 24 °C, the three segmental baffles warmest at their rims and their cut edges, about 26 to 27 °C" width="800" height="527">

*The bundle from the other side: the tubes, the two tubesheets and the
three baffles.*

| Part | Coflow: min / mean / max (°C) | Counter flow: min / mean / max (°C) |
|---|---|---|
| Tubes | 20.4 / 21.4 / 24.0 | 20.3 / 21.4 / 24.2 |
| Tubesheets | 20.7 / 22.3 / 24.5 | 20.4 / 22.2 / 24.8 |
| Baffles | 22.0 / 23.9 / 27.3 | 21.9 / 23.9 / 27.6 |
| Housing | 21.3 / 24.9 / 27.7 | 21.4 / 24.9 / 27.7 |

The steel follows the water, not the air. The water at 5 m/s takes up heat
far better than the air gives it off, so the tube walls sit within about 4 K
of the 20 °C water while the air around them is at 120 to 300 °C. All
parts are warmest near the air inlet, where the path to the water is
longest: the housing where the inlet nozzle joins the shell (27.7 °C),
the rim of the first baffle, far from the tubes (27.3 °C), and the ends
of the tubes at the front tubesheet (24.0 °C). The baffles are warmer at
their rims and cut edges than between the tubes. The housing is held at
25 °C on its outer face; inside the end chambers the water cools it to
about 21 °C. Coflow and counter flow differ by 0.15 K on average in the
steel and by at most 1.5 K in a single cell. The values are cell values
of the level 0 mesh, whose walls are only a few cells thick (a
demonstration, like the rest of the entry).

### Renderings

The counter-flow case on level 2 (985 551 cells, stopped after 2 500
iterations with the largest residual at 6·10⁻³), rendered with ParaView by
`render_images.py`. Every colour range is the 2nd to 98th percentile of
what the picture shows, so the variation inside each region is visible;
the water has its own temperature range.

<img src="../figures/applications/hx_render_hero.jpg" alt="The exchanger with a quarter of the steel housing cut away on a dark background: the tube bundle coloured by the steel temperature from 21 to 25 °C, the tubes cool, the baffles and the tubesheet rims warmest; air streamlines coloured by speed from 5 to 20 m/s wind through the baffle windows" width="800" height="500">

*The steel housing with a quarter cut away; the bundle coloured by the
steel temperature, the air streamlines by speed (seeded in the inlet
nozzle and, traced backwards, in the outlet nozzle).*

<img src="../figures/applications/hx_render_airpath.jpg" alt="The housing as faint glass, the tubes, tubesheets and baffles in steel, and 1 400 streamlines coloured by speed, half traced forwards from the inlet nozzle and half backwards from the outlet nozzle: the jet spreads over the first compartment, passes the baffle windows at up to 20 m/s alternately above and below and leaves through the outlet nozzle" width="800" height="500">

*The air path: 1 400 streamlines wind around the three baffles from inlet
to outlet. Half are seeded in the inlet nozzle and traced forwards, half
in the outlet nozzle and traced backwards, so the whole path is covered:
seeded at the inlet alone, only a few lines reach the outlet.*

<img src="../figures/applications/hx_render_cut.jpg" alt="Lengthwise section at x = 0 on a white background: air temperature from 80 to 270 °C hot in the first compartment and coolest in the last, the water in the end chambers and the centre tube on its own range of 19.7 to 20.5 °C, the steel from 21 to 26 °C, thin outlines on the borders of the zones" width="800" height="352">

*The plane x = 0 through the water nozzles and the centre tube, three
temperature ranges: air, water and steel.*

<img src="../figures/applications/hx_render_baffle.jpg" alt="Close-up section through the middle baffle at y = 150 mm: the baffle, tube walls and housing coloured by the steel temperature from 22 to 26 °C, the tube walls coolest, the housing warmest; the air speed in the baffle window above the cut from 3 to 22 m/s; the water in the seven tubes plain blue-grey" width="800" height="611">

*Section through the middle baffle: the steel temperature of the baffle,
the tube walls and the housing, the air speed in the baffle window.*

### Check card

| Check | Result |
|---|---|
| C1 Mass balance | **pass**: net imbalance 3.7·10⁻⁷ (coflow) and 1.0·10⁻⁶ (counter flow) of the throughput |
| C2 Energy balance | heat ledger closes to 1.3·10⁻⁵ (coflow) and 2.8·10⁻⁵ of the heat flows; the mechanical energy balance is not evaluated |
| C3 Iterative convergence | **fail**: the air outlet temperature and the air's heat stay within 0.13 % over the last 600 of 3 250 iterations, but the heat into the water swings by ±1.8 % and the heat through the housing by ±5.5 % (together: the end chambers and the housing walls); the residuals stall near 10⁻³ from iteration 400 (`RUN016`) |
| C4 Mesh sensitivity | **not run**: one mesh; levels 0 to 3 (ratio 1.3) are ready, level 2 is about 5 h per case on four cores |
| C5 Wall resolution | **pass**: automatic wall treatment, y⁺ from 0.6 to 459 (mean 72) on the walls between fluid and steel, all within its range |
| C6 Mesh quality | **pass**: 81 faces with skewness above 0.9 in 162 cells, remediated (`MESH001`, `MESH002`, D50) |
| C7 Plausibility | ε-NTU: at C_r = 3.8·10⁻⁴ coflow and counter flow must give the same ε, and they do (0.630, 0.629); the shell-side heat transfer coefficient is not compared with a tube-bank correlation yet |
| C8 Independence of the domain | not run: the nozzles end at the boundaries with uniform inlet velocities |
| C9 Health | warnings explained: `MESH001`, `MESH002` (C6), `RUN016` (C3), `BAL001` (the per-step mass imbalance 3.5·10⁻⁶ above `tolerance_step`, a consequence of the stall) |

### Limits

One mesh, the coarsest level; the case files name level 2, run here with
`--set 'mesh.file="hx_L0.msh"'`. The steady run stalls near 10⁻³ and the
heat into the water and through the housing swings by a few percent: a
transient run of the end chambers would settle it (not run). No prism
layers yet: the first cell at the tube walls is about 1 mm, so the walls
take wall functions. The properties of each fluid are constant, the air's
at 300 °C and 1.5 bar, the water's at 20 °C: the air, which cools to about
124 °C, keeps the density and viscosity of its inlet, so its speeds and its
pressure drop downstream are too high (variable density with several
fluids comes with MF-B of D194). With these flow rates the two cases cannot
show a difference between coflow and counter flow (C_r ≈ 0, see above);
water slow enough for C_r near 1 is laminar and waits for turbulence
models per fluid region (MF-C of D194). The water is not strictly
bounded: in the slow recirculation of the end chambers 145 of its
137 791 cells (coflow; 230 in counter flow) lie below 19.5 °C, the lowest
at 15.7 °C, below its 20 °C inlet; the vertex limiter bounds the
reconstruction, not the stalled steady iteration. The air stays within
0.5 K of its 300 °C inlet. The results above were run with gauge values
and one operating pressure of 1.5 bar for both fluids (the water outlet at
1.5 bar instead of 1 bar) and with the air starting cold; the case files
now give absolute pressures, each fluid takes its own outlet as its
operating pressure (D239), and the air starts at its 300 °C (D238). The
water's density is constant and the air's operating pressure is the same,
so the converged results do not change; the runs were not repeated.

Recipe: [203](../recipes/applications.md#shell-tube-hx-recipe).
