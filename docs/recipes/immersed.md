# Immersed bodies

Part of the [Recipes](../recipes.md): put bodies into the flow without meshing them (L13). The keys are on the [key page](../keys.md) (`immersed.*`).

| # | Recipe |
|---|---|
| 270 | [Put a body in the flow without meshing it](#penalised-body) |
| 291 | [Search the shape of a duct with a density field](#topology-search) |
| 392a | [Make a topology search mesh-independent with a filter and projection](#topology-filters-recipe) |
| 392b | [Use MMA in a topology search, or minimise the fluid volume at a pressure-drop limit](#topology-mma-recipe) |
| 392c | [Design an extruded part, the same cross-section along an axis](#topology-extrusion-recipe) |
| 313 | [Cut a body out of a mesh](#cut-body) |
| 310 | [Check an STL surface before it becomes a body](#surface-check) |
| 589 | [Repair a broken STL surface](#surface-repair) |
| 315 | [Cut a mesh exactly by an STL surface](#cut-moments) |
| 322 | [Put an STL body into the flow](#stl-body) |
| 595 | [Put a STEP part or a MurmelCraft surface file into the flow](#step-body) |
| 357 | [Run a turbulent flow with wall functions on a cut body](#cut-wall-functions) |
| 359 | [Keep a cut body as a solid region (conjugate heat transfer)](#cut-cht) |
| 360 | [Give a cut body inlets, outlets and a turning wall](#cut-patches) |
| 361 | [Refine the mesh near a body](#refine) |
| 639 | [Grow boundary-fitted layers on a body](#immersed-layers) |
| 640 | [Let the solver find the first layer height from y⁺](#immersed-layers-y-plus) |
| 643 | [Cool a solid body in boundary-fitted layers (conjugate heat transfer)](#immersed-layers-solid) |
| 656 | [Make the box mesh fine at the body without splitting cells](#graded-box) |

---

<a id="penalised-body"></a>
## 270. Put a body in the flow without meshing it

**Add an `[immersed]` table with one `[[immersed.body]]` per body** to a laminar, isothermal flow case on any mesh. The mesh needs no boundary for the body; the body may cross cells and faces anywhere:

```toml
[immersed]
permeability = 1e-8        # K (m²): sink μ χ V / K; no default
# samples = 4              # sample points per direction and tetrahedron (1 to 16)

[[immersed.body]]
name = "cylinder"
shape = "cylinder"         # "cylinder", "sphere" or "box"
centre = [0.2, 0.2, 0.0]   # a point on the axis
radius = 0.05
# axis = [0.0, 0.0, 1.0]   # default z
# length = 0.1             # default endless

[[immersed.body]]
name = "block"
shape = "box"
lower = [0.6, 0.1, -1.0]
upper = [0.7, 0.2, 1.0]

[output]
derived = ["solid-fraction"]   # χ in fields.vtkhdf
```

**Choose K.** Smaller K is closer to a no-slip wall and stiffer, but it does not make the wall sharper: the solid fraction of the cells along the wall smears the body outward by up to half a cell, and a large K lets the flow seep in over the depth √K. Take K about 0.01 h² (h the cell width at the body): on the sweeps of [gallery 291](../gallery/immersed.md#topology-bend) the drag and mass flow errors are then a few per cent and fall with h at about first order; 10⁻³ h² and below is two to three times as far off on the sphere (the cylinder case uses 4·10⁻⁴ h²). SIMPLEC takes any K; the coupled solver converges from rest with a sink up to about 10⁵ times the viscous diagonal (μ/K below about 10⁵ μ/h²), above that its linear solver can break down. Check the effect of K by halving it once.

**Run and read the forces.**

```sh
target/release/foehn flow examples/cases/flow/immersed_cylinder_re20.toml --out output/imm
```

The log lists every body with its solid volume on the mesh against the exact volume (IMM104; IMM103 warns when the mesh does not resolve the body). `result.json` has, per solve, `immersed`: name, solid volume, exact volume, cells and the force of the fluid on the body (N). `[verification] benchmark = "schafer-turek-2d1"` takes the body named `cylinder` (or `benchmark_boundary`) when the mesh has no boundary of that name.

**Limits.** Laminar and low-Re only, and isothermal: a turbulence model, the energy equation, passive scalars, gravity, regions, rotating zones and sprays are refused (IMM102). The wall is smeared over about a cell: drag and pressure come out well, wall shear stress and lift do not ([gallery 270](../gallery/immersed.md#penalised-cylinder)). Use it for a first look and topology; a sharp wall comes with the cut cells of L13 stage 2.

---

<a id="topology-search"></a>
## 291. Search the shape of a duct with a density field

**Add `[immersed.topology]`** to a laminar, steady, isothermal case: the cells whose centroid lies in the box `lower`–`upper` become design cells with a fluid fraction γ (1 fluid, 0 solid); the search minimises the power the flow takes from its boundaries, with `fluid_fraction` of the box's volume fluid. Bodies of `[[immersed.body]]` stay fixed solid beside the design.

```toml
[flow]
convection = false           # Stokes flow: the gradient is exact

[immersed]
permeability = 4e-5          # K of a fully solid cell: μ/K = 2.5e4 here

[immersed.topology]
lower = [0.0, 0.0, -1.0]     # the design region
upper = [1.0, 1.0, 1.0]
fluid_fraction = 0.25
# interpolation = 0.1        # q of χ = q (1 − γ)/(q + γ); smaller: grey cells penalised harder
# filter_radius = 0.0        # m; 1.5 h against checkerboards and mesh dependence
# move_limit = 0.2           # largest change of γ per update
# every = 20                 # flow iterations between two updates
# designs = 100              # most updates
# change = 0.01              # stop when no γ changes by more
# start = 0.25               # start value of γ (default fluid_fraction)

[output]
derived = ["solid-fraction"] # 1 − γ̃ in fields.vtkhdf
```

**Choose μ/K** large against the viscous term (μ/K ≥ 10⁴ μ/L² for the domain size L), so that solid cells carry no flow; the coupled solver needs the sink below about 10⁵ times its viscous diagonal from rest, SIMPLEC takes any K.

**Run it** like any case:

```sh
target/release/foehn flow examples/cases/flow/immersed_topology_bend.toml --out output/bend
```

The log has one `topology design` line per update (Φ, fluid fraction, largest change, grey level); `topology.csv` the same rows; `topology.stl` the surface γ = ½ (marching tetrahedra, closed and manifold), ready for a body-fitted mesh or the cut cells of stage 2; `result.json` per solve `topology` (designs, converged, first and final Φ, fluid fraction, grey level, triangles, surface area) and the force on the design as the body `design`.

**What the gradient is.** ∂Φ/∂γ = (μ/K) χ′(γ) |u|² V, the derivative of the dissipation of Stokes flow (self-adjoint): exact for `convection = false`, an approximation with convection (0.5 % at Re 20, larger at higher Re; the adjoint solver L17 is not built yet). Checked against central differences in `tests/immersed.rs`.

**Limits.** Steady, laminar and isothermal only (IMM102 refuses a transient run and the settings of recipe 270), one rank, a box as design region. The result is a topology, not a final shape: the wall is smeared over a cell, so check the design on a body-fitted mesh made from `topology.stl`.

---

<a id="cut-body"></a>
## 313. Cut a body out of a mesh

**Set `method = "cut"`** in `[immersed]` and name a wall condition for every body: the cut takes the bodies out of the mesh before the run, and each body surface becomes a wall boundary with the body's name.

```toml
[immersed]
method = "cut"

[immersed.cut]
min_volume_fraction = 0.3   # merge cut cells below this fraction (0 to 0.9)
# edge_root = "exact"       # crossing points on the true surface; "linear": marching cubes
# wall_point = true         # wall faces fanned around a point on the surface
# face_point = true         # cuts across the faces bent onto the surface

[[immersed.body]]
name = "cylinder"
shape = "cylinder"          # "cylinder", "sphere", "box", "field" or "stl"
centre = [0.2, 0.2, 0.0]
radius = 0.05

[boundary.cylinder]
type = "wall"               # any wall condition: velocity, temperature, heat flux
```

No permeability is needed. The log has the cut report (IMM203): cells cut, removed, split and merged, the smallest kept volume fraction, the closure of the cut cells and the wall area of each body against the exact area where it is simple. IMM204 warns when a small cell found no neighbour to merge into or a face is left that the discretisation refuses; refine the mesh near the body or move it by a small fraction of a cell. Forces and coefficients come from the body boundary like from any wall (`boundaries.csv`, `[verification] benchmark_boundary`).

**Choose the merge threshold.** On the Re 20 cylinder the lift moves from 4 % to 0.4 % below the benchmark range between 0.1 and 0.4, drag and Δp hardly move ([gallery 313](../gallery/immersed.md#cut-cylinder)); 0.3 is the default. Merged cells are larger and non-convex, so do not go far above 0.4.

**Resolution.** The body is seen through its values at the mesh nodes: a part thinner than a cell can vanish, and the wall faces are flat between crossing points (second order in the cell width). Put about 20 cells across the smallest feature.

**Limits.** STL bodies: [recipe 322](#stl-body). Regions and conjugate heat transfer, a topology search and rotating zones are refused (IMM202). One rank only.
<a id="surface-check"></a>
## 310. Check an STL surface before it becomes a body

**Run the check** on the file (ASCII or binary STL, a surface file of MurmelCraft or STEP; an STL is taken as millimetres, `scale` is the factor to metres for another unit):

```sh
echo '{"input": "body.stl"}' | target/release/foehn call mesh.surface --input -
```

It prints the counts (triangles, distinct corners, pieces, area, enclosed volume, closed or open) and one line per finding; with `--json` the whole report (`clean`, the counts and the first 20 defective triangles or pairs of each kind) and `items`, the list of what [recipe 589](#surface-repair) can repair. The check changes nothing.

| Code | What | What to do |
|---|---|---|
| IMM001 | no triangles, non-finite corners | export again |
| IMM002 | holes (edges with one triangle) | small holes are fine for inside/outside (the winding number closes them); close large ones ([recipe 589](#surface-repair) or CAD) |
| IMM003 | edges with more than two triangles | separate touching bodies |
| IMM004 | inconsistent orientation | [recipe 589](#surface-repair); a few flipped triangles only dent the inside test locally |
| IMM005 | self-intersections | tolerated by the winding number; a cut (stage 2) needs a clean surface |
| IMM006, IMM007 | degenerate, duplicate triangles | [recipe 589](#surface-repair) |
| IMM008 | pieces wound the wrong way: inward normals (negative volume), or a cavity wound like the outside, which counts as solid | [recipe 589](#surface-repair) |
| IMM009 | box larger than 20 m or smaller than 2 mm, near-duplicate corners | set `scale` (1 for a file in metres); join them ([recipe 589](#surface-repair)) |

**In code** (Rust, `foehncraft_mesh::surface`): `surface::file::read(path, None, Resolution::Fine)?.into_surface()`, `check(&s)`, `s.winding_number(x)` (fast, β = 2) or `winding_number_exact(x)`, `s.inside(x)`, `s.signed_distance(x)` and `signed_distances(&points, Some(band))` (negative inside, ±band beyond the band), `s.crossings(p, q)` and `first_crossing(p, q)` (the exact points where a segment enters or leaves the body: the root along a mesh edge for the cut of stage 2).

**Limits.** The fast winding number is within about 4e-3 of the exact sum next to the surface, which decides inside and outside except within a hair of the surface (there `inside` re-evaluates more precisely). The signed distance of a self-overlapping surface counts the buried triangles (its sign is right, its magnitude inside is the distance to the nearest triangle). The signed-distance benchmark and the exact cut followed in [recipe 315](#cut-moments).

<a id="surface-repair"></a>
## 589. Repair a broken STL surface

**Repair a copy** with `mesh.heal`. The input stays as it is, and a flow run never repairs a body by itself:

```sh
echo '{"input": "body.stl", "output": "body_healed.stl", "all": true}' | target/release/foehn call mesh.heal --input -
```

| Call | What it does |
|---|---|
| without `all` | what keeps the shape: near points joined (a millionth of the box diagonal, or `weld_tol`), duplicates and triangles without area out, every piece wound the right way, cavities inward |
| `"all": true` | also fins and small loose pieces removed, holes filled, crossings cut so that only the outer skin stays |
| `"items": [3], "repair": {"repair": "remove_pieces"}` | one repair on items of the list of `mesh.surface`, by their `number`; `repair` is one of their `choices` (left out: the first) |

It prints each repair and says whether the new file is a clean solid (exit status 0; otherwise 2, and `items` lists what is left). `cell_size` and `weld_tol` are in the unit of the file, like the coordinates it writes.

**Patches stay.** The new file is an ASCII STL with the solids of the input, so `patches = "solids"` still works; the attributes of a binary file become solids `tag_<n>`. A hole closed with a flat cap is a solid `opening`, which can carry an inlet or outlet.

**Look before you trust it.** A hole that is an inlet is closed as well, and a cut keeps the outer skin only. Compare the volume before and after, or look at the file in MurmelCraft, whose Heal step does the same repairs one place at a time. KoflCraft's `kofl heal` is the same code.

**Limits.** STL and surface files of MurmelCraft; a STEP part is mended in the CAD system. Edges of more than two triangles that no fin explains stay in the list, and so do needles: thin triangles do no harm to a cut.

<a id="cut-moments"></a>
## 315. Cut a mesh exactly by an STL surface

The geometry kernel gives the numbers a cut-cell method needs, for any polyhedral mesh (Rust, `foehncraft_mesh::surface`):

```rust
let s = file::read(path, None, Resolution::Fine)?.into_surface(); // STL in mm
let geo = Geometry::compute(&mesh);
let cut = s.cut_moments(&mesh, &geo);
// cut.cell_inside_volume[c], cut.cell_inside_centroid[c]   part of cell c inside the body
// cut.face_inside_area[f], cut.face_inside_centroid[f]     part of face f inside (aperture = area / |S_f|)
// cut.walls: WallPiece { cell, triangle, area (out of the body), centroid }
```

The fluid part of a cell is its volume minus the inside volume; the fluid aperture of a face is one minus the inside one. Use the signed distance (recipe 310, `signed_distances(&nodes, Some(band))`) where a level set is enough, and `cut_moments` where volumes, apertures and wall faces must be exact: the cut of a sphere is 40 to 2500 times more accurate than a linear level-set cut on 64³ to 8³ cells (gallery 315), and conservative (both cells of a face see the same aperture, every cell closes).

**Which signed distance.** The default (closest point with winding-number sign) won the benchmark of gallery 315: exact on clean surfaces and sharp edges, no sign errors on holes and soups. Check the surface first (recipe 310): a patch of flipped triangles (IMM004) gives wrong signs next to it.

**Limits.** The surface must be in general position with respect to the mesh except for edges lying in a mesh face (handled); a surface lying flat in a mesh face or a surface corner exactly on a mesh node is not decided consistently yet. The cut gives moments, not polygons: building cut cells into a mesh is stage 2 (D227).
**Limits.** The fast winding number is within about 4e-3 of the exact sum next to the surface, which decides inside and outside except within a hair of the surface (there `inside` re-evaluates more precisely). The signed distance of a self-overlapping surface counts the buried triangles (its sign is right, its magnitude inside is the distance to the nearest triangle). Not yet: the signed-distance benchmark against fast sweeping and the heat method, and the exact triangle–cell clipping (the next parts of stage 0).

<a id="stl-body"></a>
## 322. Put an STL body into the flow

**Name the file** in a body of `shape = "surface"` (`"stl"` is its older name and still works); the surface becomes a wall boundary with the body's name when it is cut out of the mesh, or a penalised body without `method = "cut"`:

```toml
[immersed]
method = "cut"              # or leave it out (penalisation, needs permeability)

[[immersed.body]]
name = "part"
shape = "surface"
file = "part.stl"           # ASCII or binary, relative to the case file
# scale = 1e-3              # factor to metres (default: a file in millimetres)

[boundary.part]
type = "wall"
```

**Units.** An STL does not say its unit. From case format 0.8 on it is taken as millimetres, and the log says how large the body is (IMM010). For a file in metres set `scale = 1`. A case file of an older format keeps its meaning, metres, and says so in the log. STEP parts and MurmelCraft's files: [recipe 595](#step-body).

**Check the surface first** ([recipe 310](#surface-check)): the run does the same check and writes its findings to the log (IMM002 to IMM009); holes and overlaps are tolerated through the winding number, a patch of flipped triangles gives wrong signs next to it. A file that cannot be read (missing, no triangles, a corner that is not a number) stops the run with CASE006.

**Sharp edges and corners stay sharp by default.** Where the triangles under a wall loop meet at more than 15°, the wall faces are fanned around the point of dual contouring on the edge or corner, and `face_point = true` bends the cuts across the faces onto the surface; on a box turned against the mesh this makes the wall area seven to ten times closer at 32³ than the closest point ([gallery 322](../gallery/immersed.md#stl-cut)). Where such a point would give a face the discretisation refuses, the cut drops it for the cells around it (IMM203 says how many cells, in how many rounds); `face_point = false` and `wall_point = false` switch them off everywhere.

**Resolution.** About 6 cells per radius give the drag of a sphere array within 2.3 %, 10 cells within 0.9 % (hexahedra, second order). A part of the surface thinner than a cell can vanish; put two or more cells across thin walls.

**Limits.** Hexahedral meshes are the best checked; on tetrahedra the force balance of the wall is within 5 %, on polyhedra the cut is less accurate (the faces are not planar). Merged cells keep faces that do not lie in one plane apart, so two cells can share several faces (IMM203 counts them). Wall functions: [recipe 357](#cut-wall-functions), conjugate heat transfer: [recipe 359](#cut-cht). Other wall conditions per surface patch and near-body refinement follow (stages 2e and 2f). One rank only.

---

<a id="step-body"></a>
## 595. Put a STEP part or a MurmelCraft surface file into the flow

**Name the file.** A body of `shape = "surface"` takes three kinds of file and tells them apart by their content:

```toml
case_format = "0.8"

[[immersed.body]]
name = "valve"
shape = "surface"
file = "valve.step"         # or valve.stl, or valve.vtkhdf from MurmelCraft
# resolution = "fine"       # STEP only: coarse, normal or fine (default)

[boundary.valve]
type = "wall"
```

| File | Unit without `scale` | Patches with `patches = "solids"` |
|---|---|---|
| STL | millimetres | the solids of an ASCII file |
| surface file of MurmelCraft (`.vtkhdf`) | the one the file states (`length_unit`, chosen in MurmelCraft); older files: millimetres, or metres when made from a STEP file | its patches |
| STEP | the unit the file states | the named faces, all others under the name of their part |

`scale` is always the factor from the numbers of the file to metres; for STEP it comes on top (`scale = 2.0` doubles the part). The log lists for each body what was read, the unit and the size of its box (IMM010). Read that line first when a drag looks a million times off.

**Conditions per face without an STL editor.** Name the faces in the CAD system, or paint patches in MurmelCraft and save the surface file. With `patches = "solids"` each becomes a boundary `<body>-<patch>` ([recipe 360](#cut-patches)).

**How fine.** The exact faces of a STEP file are cut into triangles that stay within 1/500 (`coarse`), 1/2000 (`normal`) or 1/10000 (`fine`) of the diagonal of its box. `fine` costs little: the bored sphere of [gallery 595](../gallery/immersed.md#step-body) has 77 752 triangles and the whole run takes 30 s. Take a coarser one only when a part has very many faces.

**The same files elsewhere.** `mesh.surface` checks all three; `[[datum]] type = "surface"`, the drawing of an injector (`geometry = "stl"`) and the SPH shapes (`shape = "surface"`) read them with the same units, SPH from `case_format = "sph-0.2"` on.

**Limits.** All solids of a STEP file are one body: an assembly whose parts touch keeps the faces between them inside (IMM003). Export the parts one by one, or join them. Sheets without a volume are left out and named in the log; a face that cannot be cut into triangles stops the run. Reading `.vtkhdf` needs a build with HDF5 (the default).

---

<a id="cut-wall-functions"></a>
## 357. Run a turbulent flow with wall functions on a cut body

**Nothing extra to set.** A cut body (`method = "cut"`) in a turbulent case with wall functions (any k-ε treatment but the low-Re ones, SST with its automatic wall treatment) gets them on its wall: every cut or merged wall cell takes the exact distance of its centroid to the body, and its wall function takes the velocity from the cell one layer out along the wall normal.

```toml
[immersed]
method = "cut"

[immersed.cut]
# wall_sample = true        # sample one layer out (default); false: the cut cell itself

[[immersed.body]]
name = "plate"
shape = "plane"             # a half-space: an inclined wall across the mesh
centre = [0.0, 0.02, 0.0]   # a point on the plane
normal = [-0.0349, 0.9994, 0.0]   # out of the solid into the fluid

[boundary.plate]
type = "wall"

[turbulence]
model = "k-epsilon"
wall_treatment = "scalable"
```

**Read the y⁺ of the body.** LIM011 in the log and in `result.json` gives the smallest, mean and largest first-cell y⁺ of every cut body; `[output] wall_csv = true` writes the `y_plus` of every wall face (`wall_<body>.csv`), the y⁺ map. The y⁺ of a cut wall spreads more than on a fitted wall (a plate crossing cell rows: 30 to 140 where the fitted plate has 100), because the cut cells have every height between a fifth and one and a half cells.

**Mesh for the sample.** The sampled cell has to lie in the log layer: keep the first two or three cell rows near the body below y/δ ≈ 0.15. With 2 mm cells on a plate with a 16 mm boundary layer the skin friction came out 17 % high; with 1 mm cells within 7 % ([gallery 357](../gallery/immersed.md#cut-plate)). Where the mesh is too coarse for that, `wall_sample = false` takes the cut cell itself: the mean is then right but single faces scatter by ±40 % or more.

**Start the flow along the wall.** A uniform start velocity that points into a cut body at high Reynolds numbers can diverge in the first iteration (net inflow into the cut cells): start with the velocity along the body or from a coarser run.

**Limits.** Resolved walls (low-Re treatments, ζ-f to the wall) take the exact distance but no sample. Single wall faces scatter about ±15 % in C_f even with sampling; integrated forces and the mean along the body are closer. One rank only.

---

<a id="cut-cht"></a>
## 359. Keep a cut body as a solid region (conjugate heat transfer)

**Name the body as the zone of a solid region.** The cut then keeps the inside of the body as the cells of that region; the cut faces become the region interface (D160), the flow sees the wall `interface-<region>`:

```toml
[immersed]
method = "cut"

[[immersed.body]]
name = "pin"
shape = "cylinder"          # any shape, an STL body too
centre = [0.2, 0.2, 0.0]
radius = 0.05

[materials.aluminium]
kind = "solid"
density = 2700.0
specific_heat = 900.0
conductivity = 200.0

[regions.pin]
kind = "solid"
zones = ["pin"]             # the body, not a mesh zone
material = "aluminium"

[energy]
initial = 300.0

[[energy.sources]]
region = "pin"
power_density = 2e5         # W/m³
```

The body needs no `[boundary.<body>]`: its wall is the interface. A body without a region is cut out as before (a wall); both kinds can be in one case. The energy equation is required (IMM202 otherwise).

**Read the cut.** The log's mesh line gives, per solid body, the interface area and the solid volume against the exact ones (`cut body pin (solid region pin): interface area …, solid volume …`) and the solid cells, the small ones merged and the smallest kept fraction (`cut cells both ways`). The heat balance of the energy line closes to round-off when the energy solve has converged.

**Converge the energy equation.** The solid with k_s ≫ k_f is stiff in one matrix with the fluid; give the energy solve its own tolerance and enough linear iterations:

```toml
[solver.energy]
relaxation = 1.0
tolerance = 1e-10
max_iter = 300
```

Without it the pin of [gallery 359](../gallery/immersed.md#cut-cht) stalled with a heat imbalance of 33 %.

**Two cells across, or a thin wall.** A solid body must be about two cells thick where it is thinnest; a thinner one is refused with IMM205. Refine the mesh in the body, or model the wall as a thin wall on a region interface (`[interfaces.<name>] thin_wall`, D189), which carries its conduction without cells.

**Limits.** Hexahedra and tetrahedra are the best checked; on polyhedra a few flat solid slivers stay. Solids that move (stage 5) and the thin-wall model on a cut interface are not built. One rank only.

---

<a id="cut-patches"></a>
## 360. Give a cut body inlets, outlets and a turning wall

**Name the patches in the STL file.** Write the surface as an ASCII STL file with one `solid <name>` per patch (most CAD tools export the faces of a part as named solids), or tag the triangles of a binary file with their 16-bit attribute. Then:

```toml
[immersed]
method = "cut"

[[immersed.body]]
name = "cylinder"
shape = "surface"
file = "blown_cylinder.stl"
patches = "solids"              # ASCII: one patch per solid
# patches = { slot = 1, wall = 2 }   # binary: patch = attribute

[boundary.cylinder-slot]        # <body>-<patch>
type = "velocity-inlet"
normal_velocity = 0.4
[boundary.cylinder-wall]
type = "wall"
```

Any condition goes on a patch: inlets, outlets, walls with their own wall velocity, roughness or energy condition. Faces of triangles without a listed tag stay in the boundary `<body>`. The log lists the faces and area of every patch.

**Turn the wall.** `omega` (rad/s) turns the wall of a body about its `axis` through its `centre` (a box: its middle):

```toml
[[immersed.body]]
name = "rotor"
shape = "cylinder"
centre = [0.0, 0.0, 0.0]
radius = 0.05
omega = 10.0                    # the wall moves with ω × (x − centre)

[boundary.rotor]
type = "wall"                   # no `velocity`: omega gives it
```

The boundary summary of every wall of the body (`result.json`, the log) then has its `torque` about the axis; give `omega = 0` for the torque of a body at rest. The body itself does not move: this is exact for a body of revolution about its axis (a shaft, a disc, a cylinder) and for a body at rest. A wall `velocity` of your own and `omega` on the same body are refused (IMM101).

**Keep the fluid inside.** `invert = true` turns a cylinder, sphere or box inside out: the fluid inside, the solid outside. A pipe or the outer wall of a gap then needs no fitted mesh. Boundaries of the mesh that lie wholly in the solid are left out and need no condition (a condition the case gives them anyway is kept, on an empty boundary).

**Limits.** A wall face of a cut cell is not split along a patch edge: patch edges are resolved to the cell size. Solid regions (recipe 359) cannot turn or have patches. One rank only.
**Limits.** A wall face of a cut cell is not split along a patch edge: patch edges are resolved to the cell size. Solid regions (recipe 359) cannot turn or have patches. One rank only.

---

<a id="refine"></a>
## 361. Refine the mesh near a body

**Start from a coarse box mesh and let the bodies refine it.** Add `[immersed.refine]` to a case with `[[immersed.body]]` bodies (cut or penalised):

```toml
[mesh.generate]
type = "hex"
dimension = 2
upper = [2.2, 0.41, 0.01]
cells = [220, 41, 1]           # h = D/10 away from the body

[immersed]
method = "cut"

[immersed.refine]
levels = 2                     # halve the cells near the bodies twice: D/40
distance = 0.08                # the finest level within 0.08 m of a surface,
                               # the next one within 0.16 m, ...
# layers = 4                   # or: each level 4 of its own cells wide (default)

[[immersed.body]]
name = "cylinder"
shape = "cylinder"
centre = [0.2, 0.2, 0.0]
radius = 0.05
```

The hexahedra of the mesh near the surfaces are halved before the cut, 2:1 balanced, into hexahedra with hanging-node faces; a planar mesh (one cell thick) is refined in its plane. The log (IMM206) gives the cells per level, the faces between levels and the largest non-orthogonality and skewness.

**Choose the widths.** Make the finest band wide enough for the flow features at the body: the lift of the Schäfer–Turek cylinder ([gallery 361](../gallery/immersed.md#refine)) is 5 % below the reference range with the finest band 0.02 m (0.2 D) wide and inside it at 0.08 m (0.8 D); drag and pressure difference were within 0.2 % of their ranges already at 0.02 m. Use `distance` for a convergence study (`[verification] levels`): the refined region is then the same in metres on every level, while `layers` narrows it with the cells.

**Limits.** Only hexahedra are refined; tetrahedra, prisms and polyhedra are kept whole. The refinement follows the distance to the bodies only, not the solution, and never coarsens. A mesh with periodic pairs is refined before the pairing. One rank only.

---

<a id="topology-filters-recipe"></a>
## 392a. Make a topology search mesh-independent with a filter and projection

**Add three keys** to `[immersed.topology]` and a table of stages:

```toml
[immersed.topology]
filter = "helmholtz"         # "hat" (default): weights; "helmholtz": PDE filter, no neighbour search
filter_radius = 0.03         # m: r of -r² ∇²γ̃ + γ̃ = γ (a hat filter of radius 2√3 r)
# filter_outside = "free"    # "fluid": value 1 on faces to cells outside the design region
projection_beta = 1.0        # sharpness β of the smoothed Heaviside; 1 is nearly linear
# projection_threshold = 0.5 # η

[[immersed.topology.stage]]  # continuation: one table per stage
beta = 1.0
interpolation = 1.0          # q of the interpolation in this stage
designs = 30                 # most updates of the stage (default 30)
[[immersed.topology.stage]]
beta = 8.0
interpolation = 0.1
designs = 60
```

**Why.** The filter keeps every feature at least about r wide, so the design does not change with the mesh. The projection makes the density nearly 0 or 1; raising β in stages, with q falling, starts the search convex and ends it sharp. A stage ends when the design settles or its update cap is reached; the last stage ends the search. `topology.csv` has a last column `stage`.

**Fixed solids.** `[[immersed.body]]` stays solid beside the design, so an obstacle forces the flow around it (`immersed_topology_bend_obstacle.toml`).

**Limits.** The Helmholtz filter is a serial host CG (one rank); the stage table is fixed, not adaptive. Stokes flow only has the exact gradient. IMM101 reports a bad key.

---

<a id="topology-mma-recipe"></a>
## 392b. Use MMA in a topology search, or minimise the fluid volume at a pressure-drop limit

**Add `optimiser = "mma"`** to `[immersed.topology]`:

```toml
[immersed.topology]
optimiser = "mma"            # "oc" (default): optimality criteria, one volume constraint
move_limit = 0.15            # largest change of γ per update
# objective = "power"        # default: least power Φ at `fluid_fraction`
```

**Another problem:** `objective = "volume"` minimises the fluid volume with a limit on the power:

```toml
optimiser = "mma"
objective = "volume"
power_limit = 0.6            # W; for Stokes flow at fixed flow rate Φ = Δp·Q: a pressure-drop limit
# fluid_fraction is then only the start value
```

IMM101 refuses `objective = "volume"` without `optimiser = "mma"` or without `power_limit`, and a `power_limit` without it.

**How it works.** Φ is divided by its value at the first update of each stage and the constraint by its limit, so both are of order one. Every update builds the MMA subproblem (asymptotes moved by the sign of the last steps) and solves it through its dual. Each continuation stage starts a new MMA state. The log is the same as with the optimality criteria.

**Use MMA in your own problem.** The crate `foehncraft-opt` has `Mma::step` (one iteration for a caller that evaluates the functions) and `solve` with a `Problem` trait (MMA or GCMMA with inner iterations). Functions of order one, constraints f_i ≤ 0, an elastic penalty c = 1000.

**Limits.** One constraint inside the topology search; the gradient of Φ is exact for Stokes flow only (`convection = false`).

---

<a id="topology-extrusion-recipe"></a>
## 392c. Design an extruded part, the same cross-section along an axis

**Add one key** to `[immersed.topology]` of a 3D case whose design region has several cells along the axis:

```toml
[immersed.topology]
extrusion_axis = "z"         # "x", "y" or "z"; absent: one variable per cell
```

**What it does.** Cells with the same two other coordinates form a column; a column has one design variable, so the design is constant along the axis, exactly. The sensitivities of a column are summed along it, and the filtered field is averaged over each column, so the filter and the projection work on the cross-section. Everything else (filter, stages, optimiser, obstacles) is as in recipes 392a and 392b.

**Why.** An aluminium profile or any extruded part cannot change along the axis. A freeform 3D search would not give one; the constraint does, at a price in power (3 % on the case of gallery 392c), which is the freeform optimum's gain from the third dimension.

**Check.** The solid fraction in `fields.vtkhdf` is the same in every layer; `python3 -m tools.plot.topology_extrusion` draws the spread along the axis.

**Limits.** The columns are found from the cell centroids to 1e-6 of the design box, so the mesh has to be an extrusion along the axis (a structured or extruded mesh); IMM101 refuses a wrong `extrusion_axis`. Primitives such as straight fins come in stage T4b.

---

<a id="immersed-layers"></a>
## 639. Grow boundary-fitted layers on a body

**Set `method = "layered"` and the height of the first cell.** The mesh is then cut one stack of layers away from the body, and prisms of a height you choose fill the space between that cut and the wall. The body surface becomes a wall boundary with the name of the body, as with `method = "cut"`; patches, `omega`, `invert` and `[immersed.refine]` work the same way.

```toml
[immersed]
method = "layered"

[immersed.layers]
first_height = 4e-6      # height of the first cell at the wall (m)
growth = 1.2             # each layer 1.2 times as high as the one below (default)
# count = 27             # default: until the last layer is half a background cell high
# total_thickness = 0.01 # or give the whole stack (m); growth is adjusted to fill it

[immersed.refine]        # optional: halve the box cells near the body first
levels = 5
layers = 16              # a slow change of the cell size, and room for the wake

[[immersed.body]]
name = "airfoil"
shape = "surface"        # STL, STEP or a MurmelCraft surface file; also cylinder, sphere, box, plane
file = "wing.stl"
scale = 1.0              # an STL in metres (without it: millimetres)

[boundary.airfoil]
type = "wall"
```

**Choose the first height from y⁺.** With a skin friction c_f ≈ 0.003 the friction velocity is u_τ ≈ 0.04 U, and the centre of the first cell lies at half its height: first_height ≈ 2 y⁺ ν / u_τ.

| Wall treatment | y⁺ | first_height |
|---|---|---|
| wall functions (`scalable`, `automatic`) | 30 to 100 | about 1500 to 5000 ν/U |
| resolved (`low-re`) | below 1 | about 25 to 50 ν/U |

The first run tells the truth: the log ends with the smallest, mean and largest y⁺ of every wall (`wall airfoil: first-cell y⁺ …`), and `[output] wall_csv = true` writes the `y_plus` of every wall face. Correct `first_height` in proportion and start again; the mesh is made anew at every start. Or let the solver do it: `y_plus` in place of `first_height` ([recipe 640](#immersed-layers-y-plus)).

**Leave `count` out at first.** The stack then ends where its last layer is half as high as the background cells are wide, so the cell size does not jump there. IMM209 warns when a stack is much thinner than a background cell, because then the cut cells still lie close to the wall.

**Read the report.** The source of the mesh in the log (IMM208, also `mesh` of every solve in `result.json`) gives the layers, the height of the first cell as built, and two shares of the wall: with layers at all, and with the full stack. On a smooth body both are 100 %. In a narrow gap, at an inner corner or on a feature thinner than a few cells the stack gets thinner, down to `min_thickness` (a tenth of the full one), and below that the wall is cut as with `method = "cut"`. Refine the background there when the share matters; in a gap each of the two stacks gets 30 % of the gap, or what leaves `core_cells` (default 2) background cells free in the middle where that is more. All layers get thinner alike there; `keep_first = 1` keeps the first one at its height and lets the outer ones take the loss. KoflCraft's layers follow the same rules (shared crate `mesh-layers`).

**Turbulent runs take a gradient limiter.** With a turbulence model and no limiter in the case, the solver sets `solver.momentum.limiter = "venkatakrishnan"` and says so in a note: the first cells are hundreds of times wider than high, and where the wall bends between two of them an unlimited second-order scheme overshoots. `solver.remediation = "off"` keeps the case as written. A laminar run stays as it is; the log says on which part of the wall the bend is larger than the first cell.

**Refine a mesh study as a whole.** In a sweep over `[verification] levels` the heights are halved with the mesh.

**When it does not work.** IMM207 names the reason: no surface crosses the mesh (check the position and the units of the body), or faces are left that the solver refuses, mostly in gaps narrower than about four background cells. Refining the background near the body (`[immersed.refine]`) or a thinner stack cures most of these. A body thinner than a cell is no obstacle: the layers see it even where the background does not.

**Limits.** Hexahedral backgrounds are the best checked; tetrahedra and polyhedra work but lose more of the stack at corners. None on a `field` body. A body kept as a solid region: [recipe 643](#immersed-layers-solid). The wall does not move. One rank only.

<a id="immersed-layers-y-plus"></a>
## 640. Let the solver find the first layer height from y⁺

**Give `y_plus` in place of `first_height`.** Before the run the solver makes short trial runs, measures y⁺ on the body and corrects the height until 95 % of the wall area stays at or below the value you ask for. The run then goes on from the last trial.

```toml
[immersed]
method = "layered"

[immersed.layers]
y_plus = 1               # resolved to the wall; 60 to 200 with wall functions
growth = 1.2
```

| Wall treatment | Ask for |
|---|---|
| `low-re` (k-ω SST, elliptic blending) | 1; 0.8 for an airfoil at high lift, whose y⁺ still grows by a quarter after the search |
| wall functions (`scalable`, `automatic`) | 60 to 200: the value holds for the 95 %, the slow parts of the wall lie lower and should stay above 30 |

**Read the log.** Every look is one line (`%FOEHN-I-LAYER_HEIGHT`: height, iterations, mean, 95 % and largest y⁺), and the line `immersed.layers.first_height = … found for y_plus = …` gives the result. `result.json` has the same under `layer_height`, the folder `first_height/` the logs of the trials.

**Use the height again.** `case.resolved.toml` in the output folder holds the height as `first_height` and no `y_plus`. Take it (or copy the number into your case) for a repeat, a mesh study, a transient run or a restart: these need a fixed mesh and refuse `y_plus` (IMM101).

**Another Reynolds number, the same file.** Change `[fluid] viscosity` or the inlet speed and start again. The first guess is a flat plate with the length of the body and the largest speed that the case gives as a number (inlets, moving walls, start field); a speed given as a formula is not seen, and the search then starts from a thousandth of the body and takes a trial more.

**When the finished run is off.** IMM209 compares y⁺ at the end with the value asked for. More than a factor 1.4 means that the wall shear changed after the search, for example because a separation moved. Take the height the message names as `first_height` and run once more.

Gallery: [640](../gallery/immersed.md#immersed-layers-y-plus). Case file: `examples/cases/flow/immersed_layered_airfoil_y_plus.toml`.

---

<a id="immersed-layers-solid"></a>
## 643. Cool a solid body in boundary-fitted layers (conjugate heat transfer)

**Keep the body as a solid region and grow layers on it.** Name the body in `zones` of a solid region; `method = "layered"` then keeps the cells inside it, cut at the same wall that the layers stand on.

```toml
[materials.aluminium-6061]
kind = "solid"
density = 2700.0
specific_heat = 896.0
conductivity = 167.0

[regions.sink]
kind = "solid"
zones = ["sink"]             # the name of the body
material = "aluminium-6061"

[immersed]
method = "layered"

[immersed.layers]
first_height = 1e-4          # in the fluid (m), or y_plus
growth = 1.3
count = 5

[immersed.refine]
levels = 1                   # at least two cells across the thinnest part of the solid
layers = 6

[[immersed.body]]
name = "sink"
shape = "stl"
file = "immersed_heat_sink.stl"

[solver.energy]
relaxation = 1.0
tolerance = 1e-8
max_iter = 300
preconditioner = "reduction" # metal next to thin air cells
```

**Give the energy equation enough to do.** Metal conducts thousands of times better than air and the first cells are thin; with the default inner solver the heat balance lags hundreds of iterations behind the flow. The four keys of `[solver.energy]` above cure that. Check the line `heat balance` at the end of the log: the imbalance must be far below the heat you put in.

**Layers inside the solid, only when a thin temperature front runs through it:**

```toml
[immersed.layers]
first_height = 8e-4
count = 6
solid_first_height = 8e-4    # layers inside the body (m)
solid_count = 6              # default: until the last layer is half a background cell high
```

| Case | Layers inside |
|---|---|
| steady heat sink, pipe wall, any good conductor | no: the cells of the box carry the smooth temperature |
| a contact, a heat pulse, short heating or cooling | yes, when the front √(α t) is thinner than two background cells |
| poor conductor (plastic, ceramic, wood) with a steep front | yes |

A start height for both sides: a tenth to a fifth of the front thickness √(α t) at the first time that matters.

**Heat into the solid.** A body that reaches through the side of the box gives the box boundary solid faces there: put the heat on that boundary, as `heat_flux` with a formula for the patch (see `[boundary.zmin.energy]` in the case file), or use `[[energy.sources]] region = "sink"` for heat made in the volume.

**Watch the run.** The interface is the wall `interface-<region>`: the log and `result.json` give its heat flow, mean temperature, force and y⁺. A `[[monitor]]` sees the fluid, not a solid region; take a pressure or a temperature at a fluid boundary (MON003 says so otherwise).

**When the mesh is refused.** IMM205: the solid is thinner than about two background cells, so refine near the body (`[immersed.refine]`) or model a thin sheet as `[interfaces.<name>] thin_wall`. IMM207 as in [recipe 639](#immersed-layers).

**Limits.** One rank, bodies at rest. `y_plus` works with a solid region too and sets the height in the fluid only.

Gallery: [643](../gallery/immersed.md#immersed-layers-solid). Case files: `immersed_layered_heat_sink_cht.toml`, `immersed_layered_contact_transient.toml`, `immersed_layered_cylinder_cht.toml` in `examples/cases/flow/`.

---

<a id="graded-box"></a>
## 656. Make the box mesh fine at the body without splitting cells

**Grade the box mesh.** Give each direction a chain of segments: one with small, even cells where the body is, and one on each side in which the cells grow:

```toml
[mesh.generate]
type = "hex"
dimension = 2
upper = [2.2, 0.41, 0.01]
cells = [290, 147, 1]          # the sums of the segments

[mesh.generate.segments]       # ratio: last cell of the segment over its first
x = [ { to = 0.07, cells = 16, ratio = 0.3125 }, { to = 0.33, cells = 104, ratio = 1 }, { to = 2.2, cells = 170, ratio = 12 } ]
y = [ { to = 0.07, cells = 20, ratio = 0.5 }, { to = 0.33, cells = 104, ratio = 1 }, { to = 0.41, cells = 23, ratio = 2 } ]
```

**Let the cells meet with the same width.** For a segment of length L whose cells grow from a to b, take `cells` ≈ 1 + L ln(b/a) / (b − a) and `ratio` = b/a. Between 1.02 and 1.15 from cell to cell is a good growth.

**Choose the width of the fine part.** Make it wide enough for the flow features at the body: here 0.08 m (0.8 D) on each side of the cylinder, which puts the lift of the Schäfer–Turek cylinder into the reference range ([gallery 656](../gallery/immersed.md#graded-box)). Behind the body let the cells grow slowly, for the wake.

**When to take it.** A graded box has no faces between two levels, so nothing of [recipe 361](#refine) has to be watched. It costs more cells, because the fine rows and columns run through the whole box. For a body in a large room, or several bodies, split the cells near the bodies with `[immersed.refine]`, or make a polyhedral mesh with a size source in KoflCraft and give it as `mesh.file`: the cut works on it as well.
