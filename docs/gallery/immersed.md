# Immersed bodies

Part of the [Example gallery](../gallery.md): bodies in the flow without a body-fitted mesh (L13; [staged plan](../requirements/l13-immersed-boundary-plan.md), D225 to D234, D589).

| # | Example | Stage | Feature |
|---|---|---|---|
| 270 | [A cylinder put into a box mesh by Brinkman penalisation](#penalised-cylinder) | L13 stage 1 | `[immersed]`, `[[immersed.body]]`, solid fraction, body force, `solid-fraction` field |
| 291 | [Topology search of a pipe bend, and how accurate the penalised wall is](#topology-bend) | L13 stage 1 | `[immersed.topology]`, `shape = "field"`, `topology.stl`, K/h sweeps, Stokes sphere array, MMS, gradient check, iso-surface benchmark |
| 392a | [Topology filters: Helmholtz filter, projection, continuation, and a bend around an obstacle](#topology-filters) | step 30 T1a | `filter = "helmholtz"`, `projection_beta`, `[[immersed.topology.stage]]`, `[[immersed.body]]` as fixed solid |
| 392b | [Topology search with MMA: least power, and least fluid volume at a pressure-drop limit](#topology-mma) | step 30 T1b | `optimiser = "mma"`, `objective = "volume"`, `power_limit`, crate `foehncraft-opt` |
| 392c | [Topology search of an extruded part: one cross-section along an axis](#topology-extrusion) | step 30 T1c | `extrusion_axis` |
| 313 | [A cylinder cut out of a box mesh: sharp walls on cut cells](#cut-cylinder) | L13 stage 2 | `[immersed] method = "cut"`, `[immersed.cut]`, cut and merged cells, body walls as boundaries, cut benchmark (marching cubes, exact crossings, dual-contouring wall point) |
| 310 | [A dirty STL body: surface check, winding number and signed distance](#dirty-stl-winding) | L13 stage 0 | `mesh.surface`, IMM001 to IMM009, `foehncraft_mesh::surface` (winding number, signed distance, crossings) |
| 589 | [A dirty STL body repaired](#surface-heal) | L13 stage 0 | `mesh.heal`, IMM008 for wrongly wound cavities, crates `mesh-query` and `mesh-features` shared with KoflCraft and MurmelCraft |
| 315 | [Signed distance by three methods, and a sphere cut exactly out of a mesh](#sdf-benchmark-cut) | L13 stage 0 | signed-distance benchmark (ours, fast sweeping, heat method), `Surface::cut_moments` (volume fractions, apertures, wall pieces) |
| 322 | [STL bodies cut out of a mesh: sharp edges, face points and the Stokes sphere array](#stl-cut) | L13 stage 2 | `shape = "stl"` (`file`, `scale`), `[immersed.cut] face_point`, dual-contouring wall points on sharp edges, the per-cell fallback, STL cut benchmark against the exact moments |
| 595 | [A bored sphere straight from its STEP file](#step-body) | L13 stage 2 | `shape = "surface"` with STEP and MurmelCraft's surface file, `resolution`, millimetres by default (case format 0.8), IMM010 |
| 357 | [A turbulent plate tilted against the mesh: wall functions on cut cells](#cut-plate) | L13 stage 2c | `shape = "plane"` (`normal`), wall functions with the exact first-cell distance, `[immersed.cut] wall_sample`, y⁺ per body (LIM011) |
| 359 | [A heated pin cut out of a box mesh: conjugate heat transfer through cut cells](#cut-cht) | L13 stage 2d | `[regions.<name>] zones = ["<body>"]` on a cut body, solid cut cells, the cut faces as region interface, thin solids refused (IMM205) |
| 360 | [A cylinder that blows through a slot, and Taylor–Couette flow cut out of a box: conditions on cut bodies](#cut-patches) | L13 stage 2e | `patches` of an STL body (ASCII solids, binary attribute tags), `[boundary.<body>-<patch>]`, `omega` (turning wall, torque), `invert` |
| 361 | [A cylinder on a box mesh refined near it: hanging-node faces](#refine) | L13 stage 2f | `[immersed.refine]` (`levels`, `layers` or `distance`), refinement of hexahedra with hanging-node faces, 2:1 balance (IMM206) |
| 639 | [An airfoil, a plate and a cylinder in boundary-fitted layers: the cut away from the wall](#immersed-layers) | L13 stage 3 | `[immersed] method = "layered"`, `[immersed.layers]` (`first_height`, `growth`, `count`, `total_thickness`, `core_cells`, `min_thickness`), columns that fan out at sharp edges and get thinner in gaps, IMM207 to IMM209, automatic limiter |
| 640 | [One case file, three Reynolds numbers: the first layer height found from y⁺](#immersed-layers-y-plus) | L13 stage 3g | `[immersed.layers] y_plus` in place of `first_height`: trial runs before the run find the height at which 95 % of the wall stays at or below it; `layer_height` in `result.json`, IMM209 when the finished run ends elsewhere |
| 643 | [A heat sink and a hot block in boundary-fitted layers: heat through the wall of an immersed solid](#immersed-layers-solid) | L13 stage 3h | `method = "layered"` with a body named in `[regions.<name>] zones`: layers in the fluid on the wall of a solid region, `[immersed.layers] solid_first_height`, `solid_count` for layers inside it |
| 656 | [A cylinder on a graded box mesh: fine cells only where the body is](#graded-box) | L13 stage 2 | `[mesh.generate.segments]` with `[immersed]`: a box mesh that is fine at the body from the start, without split cells |

---

<a id="penalised-cylinder"></a>
## 270. A cylinder put into a box mesh by Brinkman penalisation

<img src="../figures/gallery/immersed_cylinder_re20.png" alt="Four panels of the cylinder in a channel at Re 20. Top left: the speed on a plain box mesh with the cylinder as a penalised body, the exact circle dashed. Top right: the speed of the same case on the body-fitted mesh; the two fields look alike. Bottom left: the vorticity of the penalised run, red below and blue above the cylinder. Bottom right: a close-up of the solid fraction of each cell around the cylinder, 1 inside, 0 outside and partial values in a ring of cells along the dashed circle." width="800" height="346">

`immersed_cylinder_re20.toml` is the steady benchmark 2D-1 of Schäfer &
Turek (1996), the case of [gallery 15](flow.md#cylinder), on a plain box
mesh of 440 × 82 hexahedra (cell width h = D/20) that knows nothing of the
cylinder. The cylinder is one `[[immersed.body]]`: every cell gets its solid
fraction χ (the part of its volume inside the body, from 64 sample points per
tetrahedron of the cell), and the momentum rows get the Brinkman drag
−μ χ u / K with the permeability K = 10⁻⁸ m² (Angot, Bruneau & Fabrie 1999).
The drag is implicit and sits inside the momentum row before the
under-relaxation, so the Rhie–Chow flux sees it and the pressure does not
decouple in the solid. The force on the body is the momentum the sink takes
out of the fluid, Σ μ χ V u / K.

| Mesh | Cells | C_D | C_L | Δp (Pa) |
|---|---|---|---|---|
| box, h = D/10 (220 × 41) | 9 020 | 5.421 | 0.0163 | 0.1203 |
| box, h = D/20 (the case file) | 36 080 | 5.581 | 0.0147 | 0.1187 |
| box, h = D/40 (880 × 164) | 144 320 | 5.571 | 0.0140 | 0.1179 |
| body-fitted, [gallery 15](flow.md#cylinder) | 24 576 | 5.581 | 0.0104 | 0.1175 |
| reference range | | 5.57 – 5.59 | 0.0104 – 0.0110 | 0.1172 – 0.1176 |

Drag and pressure difference reach the reference range at h = D/20 to D/40;
the lift stays 27 % above it at D/40 and falls slowly (about first order).
SIMPLEC and the coupled solver give the same values to all printed digits
(D/10: 542 and 75 iterations; D/40: SIMPLEC does not converge in 3 000
iterations, the coupled solver needs 288).

**What this is for, and its flaws (D226).** Penalisation is the cheap first
look and the topology tool of L13, not the accurate immersed wall: the wall
is smeared over about one cell, so wall shear stress and lift are poor, and
the result depends on K and on the mesh width. Plane Poiseuille flow between
two penalised walls that do not lie on cell faces converges at about first
order (mass flow error 20, 8.5 and 2.3 % on 16, 32 and 64 cells across the
channel; with K = 10⁻⁴ m², √K about a third of a cell, the walls leak and
the flow is 3 % too large). Turbulence models, the energy equation and the
other settings that need a sharp wall are refused (IMM102). Sharp walls on
cut cells are stage 2.

Reproduce (about a minute each):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/immersed_cylinder_re20.toml --out output/imm
target/release/foehn flow examples/cases/flow/cylinder_re20.toml --out output/fitted
pip install matplotlib h5py numpy
python3 -m tools.plot.immersed_fields docs/figures/gallery output/imm output/fitted
```

Recipe: [270](../recipes/immersed.md#penalised-body). Case file: `examples/cases/flow/immersed_cylinder_re20.toml`.

---

<a id="topology-bend"></a>
## 291. Topology search of a pipe bend, and how accurate the penalised wall is

<img src="../figures/gallery/immersed_topology_bend.png" alt="Three panels. Left: the unit square with the design found by the topology search, solid (magenta) everywhere except a straight fluid channel (blue) from the inlet on the left side near the top to the outlet on the bottom side near the right, outlined by the black extracted surface. Middle: the speed in the final design, highest along the middle of the channel, zero in the solid, the white surface outline on top. Right: the objective falls from 4.7 W to 0.37 W within about ten design updates and then stays, while the grey level falls from 0.7 to 0.04." width="900" height="288">

`immersed_topology_bend.toml` is the pipe bend of Borrvall & Petersson
(2003): Stokes flow in the unit square, fluid in on the left
(0.7 ≤ y ≤ 0.9, parabolic, 1 m/s at the middle) and out at the bottom
(0.7 ≤ x ≤ 0.9), walls elsewhere, a quarter of the square allowed to be
fluid. Every cell of the 60 × 60 mesh carries a fluid fraction γ, the
design variable; the momentum rows get the Brinkman sink μ χ(γ) V / K with
the interpolation χ = q (1 − γ)/(q + γ), q = 0.1 and μ/K = 2.5·10⁴.
The search minimises Φ, the power the flow takes from its boundaries
(the total-pressure flux into the domain, at the steady state the
dissipation), with optimality-criteria updates during the flow iterations
(one update every 20 iterations, D206 "one-shot"). The gradient needs no
adjoint solve: Stokes flow is self-adjoint (the velocity minimises the
dissipation), so ∂Φ/∂γ = (μ/K) χ′(γ) |u|² V in every cell.

The search stops after 28 updates (no γ changes by more than 0.01) and the
flow converges on the final design: 645 iterations and 3.5 s in all, Φ
from 4.69 W (grey start, γ = 0.25 everywhere) to 0.369 W, the grey level
4 γ (1 − γ) down to 0.04. The design is a straight channel from the
inlet to the outlet with rounded corners: in Stokes flow, with this much
fluid, the short straight pipe beats a curved one. The run writes
`topology.csv` (one row per update) and `topology.stl`, the surface
γ = ½ by marching tetrahedra, closed and manifold across cells, 2 792
triangles: the input of the cut cells of stage 2. A density filter
(`filter_radius = 1.5 h`) gives the same channel with Φ 1 % higher after
64 updates; the staircase of speeds along the walls is the diagonal wall
on square cells, not a checkerboard of the solution.

**The gradient (check of the plan).** A grey plug in a channel, one design
update after the converged flow: the self-adjoint gradient against central
differences of converged runs agrees to 3·10⁻⁶ (80 × 40 cells; 8·10⁻⁵ on
40 × 20, where the pressure-stabilising Rhie–Chow term, which makes the
discrete operator not quite self-adjoint, is larger). With convection at
Re = 20 the formula is an approximation, 0.5 % off.
(`tests/immersed.rs::topology_gradient_matches_central_differences`; the
dual numbers of D59 enter with the adjoint solver of L17, which would also
give exact gradients with convection.)

**The manufactured solution of the penalised equations**
(`immersed_mms.toml`, a smooth solid fraction χ = exp(−r²/0.05) as a
`field` body, the sink a hundred times the viscous term at the middle):
the L2 error of u falls at order 2.00 on hexahedra and 2.05 on polygons
(16² to 64²), as without penalisation. On triangular prisms and the mixed
2D mesh the error stalls at about 2 %; the same solution without the sink
stalls at 6 % there, so this is a gap of the flow discretisation on those
meshes, not of the penalisation (written in `features.toml`).

<img src="../figures/gallery/immersed_k_h_sweep.png" alt="Three line charts. Left: the mass flow error of a penalised Poiseuille channel against the number of cells for several permeabilities, falling at about first order. Middle: the position of the effective wall in cells, between −0.33 and +0.43 cells, its sign changing with where the wall cuts its cell. Right: the drag coefficient error of a sphere in a periodic array against the cells per box edge for four permeabilities, from −17 % to +18 % on the coarsest mesh and closing in on zero." width="900" height="276">

**How accurate the penalised wall is: the K/h sweeps.** In a plane
Poiseuille channel whose walls do not lie on cell faces, and for Stokes
flow through a simple cubic array of spheres (`immersed_stokes_sphere.toml`,
radius 0.2 of the box, solid fraction 0.0335), against the drag
coefficient 2.152 of the series of Hasimoto (1959) and Sangani & Acrivos
(1982), which agrees within 1 % with the lattice-Boltzmann value at the same
solid fraction of Bogner, Mohanty & Rüde (2015):

| Sphere array, cells per edge | K = 0.1 h² | K = 0.03 h² | K = 0.01 h² | K = 0.001 h² |
|---|---|---|---|---|
| 16³ | -17.0 % | -3.4 % | +6.2 % | +17.9 % |
| 24³ | -9.3 % | -0.2 % | +5.5 % | +12.0 % |
| 32³ | -6.7 % | +0.0 % | +3.9 % | +8.1 % |
| 48³ | -4.4 % | -0.0 % | +2.6 % | +5.6 % |

| Channel, cells across the box | K = 0.1 h² | K = 0.03 h² | K = 0.01 h² | K = 0.001 h² |
|---|---|---|---|---|
| 16 | +8.2 % (-0.16) | -7.9 % (+0.16) | -15.6 % (+0.32) | -19.9 % (+0.42) |
| 32 | +2.9 % (-0.12) | -3.9 % (+0.16) | -6.8 % (+0.27) | -8.4 % (+0.34) |
| 64 | +0.9 % (-0.07) | -1.2 % (+0.09) | -1.9 % (+0.15) | -2.3 % (+0.18) |
| 128 | +1.8 % (-0.28) | +1.2 % (-0.18) | +1.0 % (-0.15) | +0.9 % (-0.14) |
| 256 | +0.2 % (-0.06) | -0.4 % (+0.12) | -0.6 % (+0.18) | -0.7 % (+0.22) |

Drag coefficient error of the sphere array; mass flow error of the channel
with, in brackets, the position error of the effective wall in cells
(positive: the wall stands inside the fluid). All runs converged with the
coupled solver (`python3 -m tools.verification.immersed_sweeps run`). The
wall error stays within half a cell for every K; its sign and size follow
where the wall cuts its cell (at 0.08, 0.16, 0.32, 0.64 and 0.28 of a cell
from 16 to 256 cells), which is why the channel errors do not fall
monotonically. K = c h (dashed in the figure) behaves like K = c h² on
coarse meshes and leaks on fine ones (wall −0.33 cells at 256 for 10⁻³ h).

Two errors of opposite sign meet: a small K/h² smears the solid over the
cells around the wall (the body acts larger, the drag is high), a large one
lets the flow seep in over the depth √K (the body acts smaller). With K a
fixed fraction of h² both shrink with h, at about first order; around
K = 0.03 h² they cancel on these cases, which is luck of the geometry, not
a rule. The recipe takes K = 0.01 h² as the default advice (errors a few
per cent, one-signed on the sphere), with a halving of h to check.

<img src="../figures/gallery/immersed_isosurface_benchmark.png" alt="Three rendered surfaces on a 24 cubed grid. Left: a rotated rectangular box by marching tetrahedra, closed but with ragged edges. Middle: the same box by dual contouring, with straight sharp edges. Right: the surface of a smeared solid fraction of a sphere by marching tetrahedra, a slightly bumpy ball." width="900" height="345">

**Iso-surface extraction, benchmarked against the graphics methods**
(`tools/bench/isosurface.py`, 24³ cubes, owner rule to benchmark the
computer-graphics algorithms):

| Field | Method | Triangles | Hausdorff (cells) | Area | Volume | Open / non-manifold edges | Intersecting pairs | Smallest angle |
|---|---|---|---|---|---|---|---|---|
| sphere | marching tets | 5880 | 0.05 | -0.5 % | -1.0 % | 0 / 0 | 0 | 0.6° |
| sphere | dual contouring | 1932 | 0.04 | +0.3 % | +0.2 % | 0 / 0 | 0 | 24.3° |
| sphere | subgrid marching tets | grid edges with ≥ 2 crossings: 0 | | | | | | |
| box | marching tets | 4288 | 0.47 | -6.2 % | -2.5 % | 0 / 0 | 0 | 0.0° |
| box | dual contouring | 1492 | 0.26 | -2.2 % | -0.9 % | 0 / 0 | 0 | 1.6° |
| box | subgrid marching tets | grid edges with ≥ 2 crossings: 10 | | | | | | |
| plate | marching tets | 0 (missed) | | | | | | |
| plate | dual contouring | 0 (missed) | | | | | | |
| plate | subgrid marching tets | grid edges with ≥ 2 crossings: 289 | | | | | | |
| fraction | marching tets | 5880 | 0.36 | +4.0 % | -0.9 % | 0 / 0 | 0 | 0.7° |
| fraction | dual contouring | 1932 | 0.10 | +0.3 % | +0.1 % | 0 / 0 | 0 | 21.3° |

`sphere` and `box` (a rotated box 1.1 × 0.76 × 0.54) are exact signed distances, `plate` a plate 0.3 cells thick, `fraction` the smeared solid fraction clamp(½ − d/h) of the sphere (what a penalised body or a design gives), compared with the exact sphere.

Dual contouring (Ju et al. 2002) is the more accurate on smooth and sharp
surfaces with a third of the triangles and no slivers, but its surfaces are
manifold only where no cell is ambiguous, and it needs normals; marching
tetrahedra is guaranteed closed, manifold and free of self-intersections on
any polyhedral mesh, which the cut of stage 2 needs, so the solver writes
marching tetrahedra. Subgrid marching tetrahedra (Baktash, Gillespie & Crane
2026, read in full) puts no lower bound on the feature size, but it needs
every crossing of the surface along an edge: on node values interpolated
linearly (a cell field) an edge has at most one, so it gives exactly the
marching-tets surface. Its gain is on exact fields: a plate 0.3 cells thick
crosses 289 grid edges twice, and both other methods miss it entirely. It is
the candidate for the signed distances of stage 0 and the layers of
stage 3, together with dual contouring on the cut of sharp CAD.

Reproduce:

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/immersed_topology_bend.toml --out output/bend
pip install matplotlib h5py numpy
python3 -m tools.plot.immersed_topology docs/figures/gallery/immersed_topology_bend.png output/bend
python3 -m tools.verification.immersed_sweeps run target/release/foehn output/sweeps.json   # about an hour
python3 -m tools.verification.immersed_sweeps plot output/sweeps.json docs/figures/gallery/immersed_k_h_sweep.png
python3 -m tools.bench.isosurface --figure docs/figures/gallery/immersed_isosurface_benchmark.png
```

Recipe: [291](../recipes/immersed.md#topology-search). Case files: `examples/cases/flow/immersed_topology_bend.toml`, `immersed_stokes_sphere.toml`, `immersed_mms.toml`.

---

<a id="cut-cylinder"></a>
## 313. A cylinder cut out of a box mesh: sharp walls on cut cells

<img src="../figures/gallery/immersed_cut_cylinder.png" alt="Three panels of the cylinder in a channel at Re 20 on a box mesh with the cylinder cut out. Top left: the speed, slow behind the cylinder and fastest beside it. Bottom left: the vorticity, blue above and red below the cylinder. Right: a close-up of the cut mesh coloured by the pressure: square cells everywhere except a ring of cut cells whose wall faces follow the dashed exact circle, high pressure in front of the cylinder and low behind it." width="1375" height="660">

`immersed_cut_cylinder_re20.toml` is the case of [gallery 270](#penalised-cylinder)
(Schäfer & Turek 2D-1, Re = 20, the same box mesh of 440 × 82 hexahedra,
h = D/20) with `[immersed] method = "cut"`: the cylinder is cut out of the
mesh instead of penalised (L13 stage 2a and 2b, D227, D228). The mesh
operation `foehncraft_mesh::cut`

- takes the signed distance of the body at the nodes (negative inside),
- clips every face to its fluid part, with the crossing point of each mixed
  edge shared by all faces of the edge (so the cut is watertight),
- closes every cut cell with wall faces made of the chords of its faces,
  fanned around a point projected onto the surface,
- turns a cell whose fluid falls into separate pieces into one cell per piece,
- merges cut cells below `min_volume_fraction` (0.3) of their volume, or
  with a face the discretisation cannot take, into the neighbour with the
  largest shared face; the faces a merged cell shares with one neighbour are
  joined into one face where they lie in one plane and kept as separate
  faces where they do not (two cells may share several faces, see
  [gallery 322](#stl-cut)).

The body surface becomes the wall boundary `cylinder`: the forces are the
ordinary wall forces and the wall is sharp. The cut is serial on the global
mesh before renumbering, so the cut mesh is bitwise the same for any number
of threads. Plane Poiseuille flow between two cut walls off the cell faces
(the channel of [gallery 270](#penalised-cylinder)) has mass flow errors of
1.24, 0.29 and 0.066 % on 16, 32 and 64 cells across, second order (the
penalised walls: 20.5, 8.5, 2.3 %). On the cylinder mesh 84 cells are cut, 276 removed and 24 merged; the
area vectors of every cut cell close to 3·10⁻¹⁶ of its largest face, and the
wall area is 0.012 % below 2πr × depth (0.024 % without the face points of
[gallery 322](#stl-cut)).

| Mesh, method | Cells | C_D | C_L | Δp (Pa) | Iterations |
|---|---|---|---|---|---|
| box h = D/10, cut | 8 944 | 5.554 | 0.0078 | 0.1140 | 543 |
| box h = D/20, cut (the case file) | 35 780 | 5.588 | 0.0103 | 0.1160 | 1 627 |
| box h = D/40, cut | 143 088 | 5.595 | 0.0106 | 0.1171 | 4 000 (residual 1.1·10⁻⁷) |
| box h = D/20, penalised ([gallery 270](#penalised-cylinder)) | 36 080 | 5.581 | 0.0147 | 0.1187 | |
| body-fitted, [gallery 15](flow.md#cylinder) | 24 576 | 5.581 | 0.0104 | 0.1175 | |
| reference range | | 5.57 – 5.59 | 0.0104 – 0.0110 | 0.1172 – 0.1176 | |

At h = D/20 the drag is in the range, the lift 1.4 % below it (the penalised
wall: 35 % above), Δp 1 % below. At h = D/40 all three values meet the
range (C_D 0.09 % above its upper end, Δp 0.05 % below its lower end); the
penalised wall at D/40 still has the lift 27 % high. SIMPLEC stalls at a
residual of 10⁻⁷ on the D/40 mesh, as the penalised run does; the values do
not move in the last thousand iterations. The settings of the cut at h = D/20
(the rows run before the face points of [gallery 322](#stl-cut) became the
default; the last row is the default now):

| `[immersed.cut]` | C_D | C_L | Δp (Pa) |
|---|---|---|---|
| `min_volume_fraction` 0.1 | 5.580 | 0.0100 | 0.1158 |
| 0.2 | 5.583 | 0.0102 | 0.1160 |
| 0.3 (default) | 5.583 | 0.0102 | 0.1160 |
| 0.4 | 5.586 | 0.0104 | 0.1160 |
| `wall_point = false` (one non-planar wall face per cell) | 5.557 | 0.0099 | 0.1160 |
| `edge_root = "linear"`, `wall_point = false` (marching cubes) | 5.556 | 0.0099 | 0.1160 |
| 0.3 with `face_point = true` (default since #322) | 5.588 | 0.0103 | 0.1160 |

<img src="../figures/gallery/immersed_cut_benchmark.png" alt="Two log-log charts of the relative error of the fluid volume (left) and the wall area (right) of a sphere cut out of a box against the cell width, for hexahedral, tetrahedral and polyhedral meshes and three ways to place the cut surface. All lines run parallel to the slope-2 guide; the green lines of the exact crossings with the surface point lie lowest, the red lines of the linear crossings highest." width="1210" height="462">

**Benchmark with the computer-graphics methods (maintainer rule).** The
crossing points can be put where the linear interpolant of the node values is
zero (marching cubes and marching tetrahedra), or at the root of the body's
own function on the edge, on the true surface; the wall face can stay one
polygon through the crossing points, or be fanned around a point projected
onto the surface (the vertex of dual contouring, which lets the wall bulge
with the body inside the cell). A sphere (r = 0.55) cut out of box meshes
of 8³ to 32³ cells (`cargo run --release -p foehncraft-mesh --example
cut_bench`): all three converge at second order in volume and area on
hexahedra, tetrahedra and polyhedra; exact crossings with the wall point are
2 to 4 times closer than the linear crossings (volume error at 32³: hex
7.7·10⁻³ → 3.1·10⁻³, tet 6.5·10⁻³ → 1.6·10⁻³, poly 4.7·10⁻³ → 2.0·10⁻³), so
they are the default. On the cylinder the wall point moves the drag from
0.3 % below the range into it. Cutting 33 000 polyhedra takes 1.7 s.

**What is not here yet.** STL bodies followed in [gallery 322](#stl-cut), wall functions
on cut bodies in [gallery 357](#cut-plate), conjugate heat transfer through cut
cells in [gallery 359](#cut-cht). Named surface patches with other conditions
(2e) and the near-body refinement (2f) follow. One rank only.

Reproduce (about a minute and a half for the case, ten minutes for D/40):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/immersed_cut_cylinder_re20.toml --out output/cut
cargo run --release -p foehncraft-mesh --example cut_bench > output/cut_bench.md
pip install matplotlib h5py numpy
python3 -m tools.plot.immersed_cut docs/figures/gallery output/cut output/cut_bench.md
```

Recipe: [313](../recipes/immersed.md#cut-body). Case file: `examples/cases/flow/immersed_cut_cylinder_re20.toml`.
<a id="dirty-stl-winding"></a>
## 310. A dirty STL body: surface check, winding number and signed distance

<img src="../figures/gallery/immersed_surface_winding.png" alt="Three panels of a slice through a lumpy body. Left: the generalised winding number, blue zero outside, green one inside, red two where a second lump overlaps the main body; at a hole in the top and at a patch of flipped triangles on the lower left the value dips smoothly, and the dashed line where it is one half closes the hole. Middle: the signed distance, negative (green) inside and positive (yellow to red) outside, with contour lines every 0.1 m; the zero line follows the body and bridges the hole. Right: the base-10 logarithm of the difference between the fast and the exact winding number, between 1e-10 and 4e-3, largest next to the surface." width="900" height="273">

The geometry kernel of L13 stage 0 (D225) on a surface with the defects
real STL files have: a lumpy ball of 25 443 triangles with a hole in its top
(37 open edges), a patch of flipped triangles (85 edges run the same way by
both triangles) and a second lump that overlaps it (335 pairs of
intersecting triangles). The surface check (`mesh.surface`, IMM001 to
IMM009) finds each of them with exact predicates and repairs nothing (Q2):

```text
IMM005 335 pairs of triangles intersect (first: [[9536, 20617], [9536, 20623], [9809, 21289]]); inside/outside comes from the winding number
IMM002 open surface: 37 edges with one triangle (holes); the winding number closes them smoothly
IMM004 85 edges whose two triangles run them in the same direction (inconsistent orientation)
```

**Winding number** (left): the solid angle the surface subtends, divided by
4π (Jacobson et al. 2013). It is 1 inside, 0 outside and 2 where the lumps
overlap; at the hole it falls smoothly and the half level closes the hole
with a cap close to the missing surface. The flipped patch cancels part of
the surface, so there the half level bulges into a small bubble: a defect
the check reports and the winding number only softens.

**Signed distance** (middle): the exact closest-point distance of the
surface hierarchy (D108) with the sign of the winding number, negative
inside. The overlapping lump keeps its buried surface, so inside the body
the distance falls to zero along it while the sign stays negative: what a
cut needs (φ < 0) is right, the magnitude inside a dirty body is not a
distance to the outer skin.

**Fast winding number** (right): the hierarchy replaces far groups of
triangles by a three-term expansion of the dipole kernel (Barill et al.
2018). With the default ratio β = 2 it differs from the exact sum by at most
3.9e-3 next to the surface and by 1e-6 to 1e-9 away from it, 211 times
faster (118 400 points: 0.07 s against 15.6 s on 4 threads); the inside test
re-evaluates points with |w − ½| < 0.05 with β = 8 (error 6e-6).

Verification (`crates/foehncraft-mesh/tests/surface.rs`): the signed
distance of icospheres converges to the sphere at second order (the sagitta
h²/8) and equals the brute-force closest point bitwise; the fast winding
number against the exact sum on 2000 points; holes, flips, duplicates,
degenerate and intersecting triangles detected; touching configurations
(corner on a face, edge through an edge, coplanar overlap, folds over a
shared edge, a corner 1e-300 above a face) decided exactly; crossings
through a surface edge counted once with the exact root; results bitwise
equal on 1, 2 and 4 threads (D93).

Reproduce:

```sh
cargo run --release -p foehncraft-mesh --example surface_slice -- output/surface
pip install matplotlib numpy
python3 -m tools.plot.surface_slice output/surface docs/figures/gallery/immersed_surface_winding.png
echo '{"input": "output/surface/body.stl"}' | target/release/foehn call mesh.surface --input -
```

Recipe: [310](../recipes/immersed.md#surface-check).

<a id="surface-heal"></a>
## 589. A dirty STL body repaired

<img src="../figures/gallery/immersed_surface_heal.png" alt="Four panels of a slice through the lumpy body of example 310, above as given, below after mesh.heal. Left: the winding number; above it is two (red) where the second lump overlaps, and it dips at the hole in the top and at the flipped triangles on the lower left; below it is one everywhere inside and zero outside. Right: the signed distance; above its zero line also runs through the body along the buried lump and bends around the flipped patch; below its contour lines follow the outer skin only, down to 0.9 m inside." width="800" height="625">

The body of [example 310](#dirty-stl-winding) (hole, flipped triangles, a
second lump that overlaps it) after `mesh.heal` with `all`:

```text
Wound every shell outward.
Filled holes smoothly with 147 triangles.
Cut the surface along its crossings: 25590 triangles before, 22588 after (1 places cut, 0 filled, 0 left).
wrote healed.stl: 22588 triangles, a clean solid
```

**What the solver sees** changes in two ways. The winding number is 1 in all
of the body, also at the former hole and flips, so inside and outside no
longer depend on how gracefully it degrades. And the buried part of the
second lump is gone, so the signed distance inside (right) is the distance to
the outer skin, not to a triangle in the middle of the solid.

**The same list in three programs.** The checks and repairs are those of
KoflCraft's `kofl heal` and MurmelCraft's Heal step (crate `mesh-features`),
and the search tree, exact tests, winding number and signed distance, first
written here, are the crate `mesh-query` that all three use. The move changed
no bit that was compared: the 118 400 points of the slice of example 310 and
the residuals and forces of the Stokes sphere array of
[example 322](#stl-cut) are the same files byte for byte, so are our signed
distances of the benchmark of example 315 (12 grids), and the cut benchmark
of example 322 gives the same errors.

**A fault it uncovered.** A cavity whose triangles are wound like those of
the outside passed the check before: every edge is closed and the enclosed
volume is positive, only too large. The winding number in it is 2, so the
solver took the cavity as solid. The check now asks for each closed piece
whether it lies in another one (IMM008), and `mesh.heal` turns it.

Verification (`crates/foehncraft-mesh/tests/heal.rs`): ten made-up broken
files that KoflCraft and MurmelCraft are tested with too, each with its IMM
codes, its list and a clean solid after the default repairs, judged on the
written file; the cavity is solid before and open after; the solids of a file
survive a repair and a flat cap is a solid of its own.

Reproduce:

```sh
cargo run --release -p foehncraft-mesh --example surface_slice -- output/surface
echo '{"input": "output/surface/body.stl", "output": "output/healed.stl", "all": true}' | target/release/foehn call mesh.heal --input -
cargo run --release -p foehncraft-mesh --example surface_slice -- output/healed output/healed.stl
python3 -m tools.plot.surface_heal output/surface output/healed docs/figures/gallery/immersed_surface_heal.png
python3 tools/check/surface_repair.py      # all of it with one command
```

Recipe: [589](../recipes/immersed.md#surface-repair).

<a id="sdf-benchmark-cut"></a>
## 315. Signed distance by three methods, and a sphere cut exactly out of a mesh

<img src="../figures/gallery/immersed_sdf_benchmark.png" alt="Nine panels in three rows (a rotated box, a sphere with a hole, a soup of a sphere with duplicated triangles and an overlapping inner ball) and three columns (closest point with the winding-number sign, fast sweeping with scan conversion, the signed heat method), each a slice of the signed distance from blue inside to red outside with contour lines, the exact surface dashed white and the zero level magenta. The closest point keeps the box sharp and the zero level on the dashed line in every row. Fast sweeping leaks a streak of wrong sign through the hole and turns the inner ball into a cavity. The heat method rounds the box corners, closes the hole best and shrinks the soup." width="900" height="855">

**Signed distance, benchmarked against the graphics methods** (decision
Q11: the default is decided by this benchmark). Three methods on the nodes
of a grid over [−1.5, 1.5]³ (`examples/sdf_benchmark.rs`,
`tools/bench/sdf.py`): **ours**, the exact closest point on the surface
hierarchy with the winding-number sign (#310); **sweep**, fast sweeping for
the eikonal equation (Zhao 2005) from the exact distance within 1.5 cells,
sign by scan conversion (crossing parity along grid lines, as in Roosing et
al. 2019); **heat**, the signed heat method (Feng & Crane 2024: diffused
normals, normalised, integrated by a Poisson solve), on the grid with
conjugate gradients. Errors in cells against the exact distance (the clean
sphere for the dirty variants), 96³ nodes (Hausdorff of the marching-tets
zero level on 48³):

| Surface | Method | Near max | Near RMS | Wrong signs | Zero level Hausdorff (48³) | s per M nodes |
|---|---|---|---|---|---|---|
| sphere | ours | 0.009 | 0.006 | 0 | 0.026 | 1.8 |
| sphere | sweep | 0.041 | 0.016 | 0 | 0.026 | 0.27 |
| sphere | heat | 0.126 | 0.041 | 0 | 0.031 | 2.3 |
| torus | ours | 0.036 | 0.020 | 0 | 0.071 | 0.84 |
| torus | sweep | 0.098 | 0.034 | 0 | 0.071 | 0.46 |
| torus | heat | 0.474 | 0.218 | 0 | 0.342 | 2.4 |
| box (sharp) | ours | 0.000 | 0.000 | 0 | 0.485 | 0.11 |
| box (sharp) | sweep | 0.460 | 0.053 | 0 | 0.485 | 0.94 |
| box (sharp) | heat | 2.323 | 0.505 | 0 | 1.287 | 2.9 |
| holed | ours | 7.59 | 0.272 | 0 | 0.867 | 1.7 |
| holed | sweep | 7.94 | 0.402 | 0.22 % | 12.8 | 0.54 |
| holed | heat | 1.07 | 0.071 | 0 | 0.516 | 3.0 |
| flipped | ours | 6.38 | 0.674 | 0.39 % | 4.56 | 1.8 |
| flipped | sweep | 0.041 | 0.016 | 0 | 0.026 | 0.36 |
| flipped | heat | 4.75 | 0.712 | 0.35 % | 20.6 | 3.0 |
| soup | ours | 3.09 | 0.219 | 0.01 % | 1.06 | 2.0 |
| soup | sweep | 6.36 | 0.515 | 1.85 % | 15.0 | 0.54 |
| soup | heat | 5.82 | 2.96 | 2.30 % | 2.25 | 3.0 |

"Near": nodes within 0.1 m of the surface; "wrong signs": nodes more than
a cell from the surface; 4 threads. The sphere and torus errors of ours are
the facets of the STL (the reference is the smooth shape); the box is exact.

**Decision (Q11): the default is ours**, the exact closest point with the
winding-number sign: exact on clean surfaces including sharp edges, the
only method without sign errors on holes and soups, and with a narrow band
(3 cells) about four times cheaper than the full grid. Its weak case is a
patch of flipped triangles (the winding number subtracts it; IMM004 reports
it); scan conversion ignores orientation and wins there but leaks through
every hole. The heat method fills holes most smoothly (its zero level is the
best cap of the missing surface) but rounds sharp edges by about two cells,
loses accuracy away from the surface and is the slowest: it stays a
candidate for hole filling of the layered boundary (stage 3), not the
default. The zero levels of all three are limited by marching tetrahedra on
sharp edges (0.49 cells on the box, see gallery 291).

<img src="../figures/gallery/immersed_cut_sphere.png" alt="Three panels. Left: a slice of a 24 cubed hexahedral mesh with the volume fraction inside a sphere per cell, 1 (red) inside, 0 (blue) outside and partial values in a ring of cut cells along the dashed exact circle, with short black lines for the wall area vector of each cut cell pointing outward. Middle: the aperture of the low-x face of the cut cells on a dark background, from 0 to 1 around the circle. Right: log-log chart of the volume fraction error of the cut cells against cells per side: a linear level-set cut from 0.14 down to 0.018 (maximum) at first order, the exact cut between 4e-5 and 3e-4, rising slowly as the cells shrink because it is the facet error of the STL." width="900" height="285">

**Exact cut of a mesh by the surface** (`Surface::cut_moments`): for every
cell the volume and centroid of its part inside the body, for every face
the area and centroid of its part inside (the aperture, computed once per
face so both cells agree), and the surface clipped to each cell (wall
pieces with area vector, centroid and triangle). It works by Gauss–Green in
one dimension after the other: inside parts of edges from exact crossings,
inside parts of face triangles from those and the surface segments, cell
volumes from the face parts and the clipped surface. Nothing is meshed, so
there is no topology to break; ties where surface edges lie exactly in a
mesh face are decided by simulation of simplicity.

On a sphere of 327 680 triangles cut out of hexahedral meshes of 8³ to
64³ cells (`examples/cut_sphere.rs`):

| Cells per side | Cut cells | Fraction error, exact cut (max / mean) | Fraction error, linear level set (max / mean) | Time |
|---|---|---|---|---|
| 8 | 118 | 3.8e-5 / 1.7e-5 | 0.138 / 0.042 | 0.12 s |
| 16 | 432 | 8.0e-5 / 3.6e-5 | 0.068 / 0.023 | 0.16 s |
| 32 | 1744 | 1.6e-4 / 7.2e-5 | 0.034 / 0.012 | 0.36 s |
| 64 | 6968 | 3.3e-4 / 1.4e-4 | 0.018 / 0.0058 | 1.8 s |

The reference is the analytic sphere (sub-grid integration of each cut cell,
Richardson-extrapolated). The linear level-set cut (exact distance at the
nodes, interpolated linearly in six tetrahedra per cube, what a cut from
node values gives) is first order in the volume fraction. The exact cut is
exact for the STL: its error against the sphere is the facet error of the
triangles (2.8e-6 m), seen relative to the shrinking cells; its total
volume and wall area differ from the sphere by −3.4e-5 and −1.9e-5 on every
mesh, which is the icosphere's own volume and area to 1e-15.
`tests/surface_cut.rs` checks on hexahedra, tetrahedra, polyhedra and
mixed meshes that the inside volumes add up to the STL volume and the wall
pieces to its area to 1e-12, that every cell closes (inside face areas plus
wall area vector sum to zero, 1e-12), a torus whose ring of edges lies
exactly in a mesh plane, and bitwise equal results on 1, 2 and 4 threads.

Reproduce:

```sh
cargo run --release -p foehncraft-mesh --example sdf_benchmark -- output/sdf 48 96
python3 -m tools.bench.sdf output/sdf --figure docs/figures/gallery/immersed_sdf_benchmark.png
cargo run --release -p foehncraft-mesh --example cut_sphere -- output/cut
python3 -m tools.plot.cut_sphere output/cut docs/figures/gallery/immersed_cut_sphere.png
```

Recipe: [315](../recipes/immersed.md#cut-moments).

<a id="stl-cut"></a>
## 322. STL bodies cut out of a mesh: sharp edges, face points and the Stokes sphere array

<img src="../figures/gallery/immersed_stl_sphere_array.png" alt="Three panels of Stokes flow through a simple cubic array of spheres, the sphere a triangle surface cut out of a hexahedral mesh of 32 cubed cells. Left: the cut sphere wall seen from the side, coloured by the pressure, red on the upstream side, blue on the downstream side, the fan triangles of the cut wall faces visible. Middle: the speed in the plane through the sphere's centre, upper half, slow (blue) next to the sphere and fastest (red) midway between the spheres, the square cells meeting the dashed exact circle. Right: log-log chart of the error of the drag coefficient against the series of Hasimoto and Sangani and Acrivos over the cell width: the cut sphere on hexahedra falls along the slope-2 line from 9 to 0.9 percent, tetrahedra rise from 1.7 to 4.8 percent, polyhedra fall from 6.1 to 4.0 percent, the penalised sphere stays between 3.9 and 6.2 percent along slope 1." width="800" height="267">

`[[immersed.body]] shape = "surface"` (`"stl"` before #595) reads a triangle surface (ASCII or binary
STL, `file` relative to the case file, `scale` for its unit) and makes it a
body for both methods of L13 (D227): penalised, with the exact cut volumes
of `Surface::cut_moments` as solid fractions ([gallery 315](#sdf-benchmark-cut)),
or cut out of the mesh. The file is read once per run, checked (IMM002 to
IMM009 go to the log as notes) and kept for the re-reads of
the case.

**How the cut sees a triangle surface** (`foehncraft_mesh::surface::SurfaceBody`):

- **node values**: the signed distance (closest point, winding-number sign,
  negative inside) in a narrow band: a node farther from the surface than
  its longest edge keeps only its sign;
- **crossing points**: the first exact crossing of the edge with the
  triangles from its fluid end (watertight segment–triangle test, D225),
  shared by all faces of the edge;
- **wall point**: where the normals of the triangles under a wall loop open
  by more than 15° (a sharp edge or corner runs through the cell, the
  feature test of Kobbelt et al. 2001), the vertex of dual contouring (the
  quadratic error function of the loop points and normals, Ju et al. 2002,
  solved about the mass point with small eigenvalues dropped, Lindstrom
  2000), kept when it lies on the surface; elsewhere the exact closest point
  to the loop centroid;
- **face points** (new key `[immersed.cut] face_point`, default true, for
  every shape): every straight chord of a clipped face is bent through the
  crossing of the surface with its perpendicular bisector in the face plane,
  or, where a sharp edge pierces the face, through that point (the crossing
  of the traces of its two sides). The clipped faces then follow the body
  too, not only the wall faces.

<img src="../figures/gallery/immersed_stl_box_walls.png" alt="Two panels of the section z = 0.05 m through a box turned against a hexahedral mesh of 16 cubed cells and cut out of it: grey cell edges outside the box, the dashed exact section of the box, and the cut wall faces as thick lines coloured by the distance of their face centroids to the box. Left, closest point: three corners of the section are cut off by straight wall faces up to a quarter cell away from the box, the enlarged lower corner shows the flat cut. Right, dual contouring and face points: the wall follows the dashed box into its corners, blue everywhere except a short orange piece at the lower corner." width="800" height="400">

**Sharp edges.** A box turned against the mesh (left: the closest point,
right: dual contouring with face points): the closest point puts the fan
point on a side of the box and cuts every edge and corner off inside its
cells, so the wall area converges at first order only (−6.0 % at 16³); the
dual-contouring point puts it on the edge or corner, and the face points
keep the edge where it passes from cell to cell (−1.3 %).

**The merge and the fallback.** A cut cell with a face where d · S ≤ 0 is
refused by the discretisation. The merge picks the neighbour whose union
passes that check, preferring one whose faces to every other cell lie in
one plane and none of which the solver would count as skewed (above its
`skewness_limit` 0.9: that switches on the cell-quality remediation of the
whole run, D50). The faces a merged cell shares with a neighbour are joined
into one face where they lie in one plane and kept as separate faces where
they do not: one face joined across a bend (an L-shaped group of cells
around its neighbour) is fanned about one point, folds, and moves volume
from one cell into the other (48 such faces on the 32³ sphere array of
#322, the largest moving 11.5 % of the smaller cell). So two cells may
share several faces (owner decision; the mesh builder allows it for cut
meshes only, IMM203 counts the pairs), and the solver treats them as one
face: the two-point flux, the interpolation weight, the least-squares
stencil, the skewness and the d · S check take the summed area vector of
the pieces at their centroid projected onto its plane, while the volumes
stay exact. Where a face is still refused after
the merge, the input cells around it are cut again with fewer points: first
without face points, then without the sharp-edge point, then without a
wall point (one wall face per loop). Each step is a new round of the cut,
the rest of the mesh keeps the finest points. In all 162 cuts of the
benchmark below no refused face is left; the box on 32³ tetrahedra, the
hardest case, needs three rounds and simplifies 307 of its cells.

<img src="../figures/gallery/immersed_stl_benchmark.png" alt="Six log-log charts of the relative error against the cell width for an icosphere, a turned box and a torus (columns) cut out of hexahedral, tetrahedral and polyhedral meshes of 8 to 32 cells per side, top row the fluid volume, bottom row the wall area. Five methods: marching cubes (red), exact crossings (orange), with the closest-point wall point (light green), with the dual-contouring wall point (teal) and with face points (dark blue). On the icosphere and the torus all methods follow the slope-2 line, the face points lowest. On the box the wall area of marching cubes, exact crossings and the closest point follows slope 1, dual contouring and face points slope 2, ten times lower at 32 cells." width="800" height="468">

**Benchmark with the computer-graphics methods** (maintainer rule;
`cargo run --release -p foehncraft-mesh --example cut_stl_bench`): three
surfaces (an icosphere of 20 480 triangles, a box of 12 triangles turned by
0.35 and 0.6 rad, a torus of 24 576 triangles, tilted) cut out of box meshes
of 8³ to 32³ cells, against the exact moments of the same triangles. Relative
errors at 32³ cells per side:

| Surface, mesh | Marching cubes | Exact crossings | + closest point | + dual contouring | + face points (default) |
|---|---|---|---|---|---|
| icosphere, hex: volume | 7.7e-3 | 6.2e-3 | 3.1e-3 | 3.1e-3 | 1.6e-3 |
| icosphere, tet: volume | 6.5e-3 | 3.0e-3 | 1.6e-3 | 1.6e-3 | 7.2e-4 |
| icosphere, hex: face apertures (mean) | 4.1e-3 | 2.6e-3 | 2.6e-3 | 2.6e-3 | 6.6e-4 |
| box, hex: wall area | 5.3e-2 | 4.5e-2 | 3.1e-2 | 4.0e-3 | 4.2e-3 |
| box, tet: wall area | 3.9e-2 | 2.6e-2 | 1.6e-2 | 2.6e-3 | 1.6e-3 |
| box, poly: wall area | 4.2e-2 | 4.2e-2 | 2.4e-2 | 7.2e-3 | 4.5e-3 |
| box, hex: volume | 1.3e-2 | 1.0e-2 | 7.0e-3 | 4.0e-3 | 2.0e-3 |
| torus, tet: volume | 1.2e-2 | 6.1e-3 | 3.3e-3 | 3.3e-3 | 1.5e-3 |
| icosphere, poly: volume cell by cell (L1) | 5.1e-3 | 5.0e-3 | 2.7e-3 | 2.7e-3 | 2.2e-3 |

On smooth surfaces every method is second order and each step halves the
error; on the sharp box the wall area of everything without the
dual-contouring point is first order. The fluid volume of every group of
input cells that a merged cell covers is checked too (L1 over the body
volume): with the faces kept apart where they do not lie in one plane, it
equals the error of the total volume on hexahedra and tetrahedra (at most
1.06 times it in every cut; with the joined faces up to 4 times it, 6.9e-3
against 2.0e-3 for the box on 32³ hexahedra), so no volume moves from one
cell into another; on polyhedra it is 1.0 to 1.9 times the total and
converges at order 1.6 to 1.8 from 16³ to 32³ (with the joined faces up to
24 times the total, order 0.9). The default is the last column. Timings (busy machine): 0.3 to 0.4 s for 32³
hexahedra, 8 to 16 s for 196 608 tetrahedra with face points and the
fallback (1.5 to 2.0 s with the exact crossings alone).

**Stokes flow through an array of STL spheres** (top figure,
`immersed_cut_stl_sphere_array.toml`): the case of [gallery 291](#topology-bend)
with the sphere an icosphere of 5120 triangles cut out of the mesh. The
drag coefficient K = F/(6π μ a U) with F = G L³ against the series of
Hasimoto (1959) and Sangani & Acrivos (1982), 2.152:

| Mesh | Cells | K | Error | Wall force / G L³ |
|---|---|---|---|---|
| hex 16³ | 3 960 | 1.959 | −9.0 % | 1.044 |
| hex 24³ | 13 392 | 2.074 | −3.6 % | 1.015 |
| hex 32³ (the case file, 256 iterations, 51 s) | 31 752 | 2.111 | −1.9 % | 1.004 |
| hex 48³ | 107 144 | 2.132 | −0.9 % | 0.998 |
| tet 16³ | 23 856 | 2.188 | +1.7 % | 1.047 |
| tet 24³ | 80 340 | 2.254 | +4.8 % | 0.987 |
| poly 16³ (17³ polyhedra) | 4 820 | 2.021 | −6.1 % | 1.027 |
| poly 24³ (25³ polyhedra) | 15 212 | 2.066 | −4.0 % | 1.011 |
| hex 32³, primitive sphere cut | 31 752 | 2.108 | −2.0 % | 1.004 |
| hex 16³, 24³, 32³, penalised ([gallery 291](#topology-bend)) | | | +6.2, +5.5, +3.9 % | |

The cut converges at second order (16³ to 48³: order 2.1) where the
penalised wall converges at first order or less; on 32³ cells the cut is
closer than the penalised sphere on 32³ by 2.1 times. The STL sphere and the
primitive sphere differ by 0.13 %, of which the icosphere's own size (its
volume-equivalent radius is 0.07 % below 0.2 m) is part. The penalised STL
sphere matches the penalised primitive within 1 % (`tests/immersed.rs`).

**The cylinder of [gallery 313](#cut-cylinder) with face points** (the new
default): C_D 5.588 (in the range), C_L 0.01025 (1.4 % below it; 2.1 %
without face points), Δp 0.1160, and the wall area 0.012 % below 2πr ×
depth instead of 0.024 %.

**Several faces per cell pair (#329).** Keeping the faces at a bend
apart first cost the 32³ run its force balance: a small separate piece
nearly parallel to the line between the two cell centroids (84°) counted as
a face of skewness 5.2, which switched on the cell-quality remediation (D50:
Gauss pressure gradient, limiter, bounded face velocity) for the whole run,
and the wall carried only 0.94 of G L³. With the faces of one pair treated
as one face and the merge avoiding skewed faces, the 32³ run takes no
remediation, K is −1.9 % (−2.3 % with the folded faces of #322) and the
wall carries G L³ to 0.4 %; 288 pairs of cells share several faces there.
The merge threshold 0.4 instead of 0.3 gives −2.3 % on 32³ (24³ and the
2D cylinder at h = D/10: no change; at D/20 it puts C_L into the range,
0.01047, and C_D 0.06 % above it); the maintainer kept 0.3.

**What is not here yet.** The fallback cuts the whole mesh again per round.
On polyhedral meshes the faces are not planar, so the fan of a clipped face
is not that of the input face and the face apertures do not converge (the
cell-by-cell volumes now do). On tetrahedra the drag error grows from +1.7 %
on 16³ to +4.8 % on 24³ and the wall carries G L³ to 5 % on 16³ (1.3 % on
24³; the −1.8 % of #322 on 24³ ran with the cell-quality remediation on): the
cut cells of tetrahedra need a closer look (features.toml). A feature thinner than a cell can vanish between the
nodes. Wall functions on cut bodies followed in [gallery 357](#cut-plate),
conjugate heat transfer through cut cells in [gallery 359](#cut-cht); named
surface patches (2e) and the near-body refinement (2f) follow. One rank only.

Reproduce (about a minute for the case, two for the benchmark):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/immersed_cut_stl_sphere_array.toml --out output/stl_sphere
for n in 16 24 48; do target/release/foehn flow examples/cases/flow/immersed_cut_stl_sphere_array.toml --out output/stl_sphere_$n --set "mesh.generate.cells=[$n,$n,$n]"; done
cargo run --release -p foehncraft-mesh --example cut_stl_bench -- output/cut_stl_bench.json > output/cut_stl_bench.md
cargo run --release -p foehncraft-mesh --example cut_stl_walls -- output/cut_stl_walls.json
pip install matplotlib h5py numpy
python3 -m tools.plot.immersed_stl fields docs/figures/gallery output/stl_sphere output/stl_sphere_16 output/stl_sphere_24 output/stl_sphere output/stl_sphere_48
python3 -m tools.plot.immersed_stl walls docs/figures/gallery output/cut_stl_walls.json
python3 -m tools.plot.immersed_stl bench docs/figures/gallery output/cut_stl_bench.json
```

The tetrahedral and polyhedral runs take `--set 'mesh.generate.type="tet"'`
(or `"poly"`) and are added to the `fields` call. Recipe:
[322](../recipes/immersed.md#stl-body). Case file:
`examples/cases/flow/immersed_cut_stl_sphere_array.toml`.

---

<a id="step-body"></a>
## 595. A bored sphere straight from its STEP file

<img src="../figures/gallery/immersed_step_body.png" alt="Two panels. Left: the speed of air on the plane through the middle of a sphere of 20 mm with a bore of 6 mm along the flow; the flow comes from the left at 30 mm/s, speeds up to 43 mm/s beside the sphere, creeps through the bore at about 7 mm/s and leaves a long slow wake. Right: the sphere seen from upstream, coloured by the pressure on its wall: highest in a ring around the mouth of the bore, falling in bands to a slight suction at the widest place and behind it; the wall of the bore is visible through its mouth." width="800" height="327">

`immersed_bored_sphere.toml` puts a CAD part into the flow with nothing in
between: no export to STL, no unit to remember, no mesh of the body.

```toml
[[immersed.body]]
name = "sphere"
shape = "surface"
file = "immersed_bored_sphere.step"
```

The STEP file says that it is in millimetres. Its exact faces are cut into
77 752 triangles within a ten-thousandth of its size, and the triangles cut
the body out of a box mesh of 1 mm cells, halved near it (146 578 cells). The
log says what it read, so a wrong unit shows at once:

```text
immersed body sphere: STEP with 77752 triangles, unit from the file; its box is 1.9079e-2 by 1.9999e-2 by 2.0000e-2 m
```

**The flow** (air, Re 40 with the diameter): the run converges in 242
iterations and half a minute. The air creeps through the bore at about
7.5 mm/s in its middle, a quarter of the speed outside, and is almost at rest
behind the sphere (0.7 mm/s at the slowest place on the axis), without
flowing back. The body and the mesh are symmetric, and the force shows it:
5.04·10⁻⁷ N along the flow, less than 10⁻⁴ of that across it.

**The same part from MurmelCraft.** MurmelCraft opens the STEP file with the
same reader and saves it as a surface file, here with its coarser standard
resolution (18 544 triangles). That file is in metres and says so. A run with
it as the body:

| Body | Triangles | Wall area (exact 1558.4 mm²) | Drag |
|---|---|---|---|
| STEP file | 77 752 | 1554.5 mm² | 5.037·10⁻⁷ N |
| surface file of MurmelCraft | 18 544 | 1552.9 mm² | 5.033·10⁻⁷ N |

The missing quarter of a percent of the wall is at the two sharp rims of the
bore, where a cell of 0.5 mm cannot follow the edge everywhere.

**Millimetres.** An STL does not say its unit. From case format 0.8 on it is
taken as millimetres, the usual unit of such files; a case file of an older
format keeps metres and the log says that it does.

Verification: the STEP reader gives the exact volume of a box with a bubble
and of a sphere within the chosen resolution; a surface file gives the
triangles and patches of the file it was made from; the blown cylinder of
[example 360](#cut-patches) has the same flow from MurmelCraft's surface file
as from its STL; the Stokes sphere array of [example 322](#stl-cut) has the
same drag within 0.1 % with a STEP sphere on 16³ cells
(`crates/foehncraft-mesh/tests/surface_file.rs`,
`crates/foehncraft-flow/tests/immersed.rs`).

**Limits.** All solids of a STEP file are one body. Single small wall cells
stand out in the pressure on the wall (one is visible at the upper right of
the sphere); the force does not feel them.

Reproduce:

```sh
target/release/foehn flow examples/cases/flow/immersed_bored_sphere.toml --out output/bored
python3 -m tools.plot.step_body output/bored docs/figures/gallery/immersed_step_body.png
python3 tools/check/body_files.py      # the tests, the run and the picture with one command
```

Recipe: [595](../recipes/immersed.md#step-body).

---

<a id="cut-plate"></a>
## 357. A turbulent plate tilted against the mesh: wall functions on cut cells

<img src="../figures/gallery/immersed_cut_plate.png" alt="Three panels of a turbulent flat plate tilted by 2 degrees and cut out of a box mesh. Left: the speed near the trailing part of the plate, rows of square cells above a grey plate whose dashed edge rises across the cell rows, the first cells along the plate cut to different heights, slow (green and cyan) next to the wall and red in the free stream. Middle: the skin friction of every wall face along the plate; the black correlation of White falls from 5 to 2.8 thousandths, the blue body-fitted line follows it after a short laminar start, the red dots of the sampled cut cells stay close to it, the orange dots of the unsampled cut cells scatter about twice as wide. Right: the first-cell y plus of every wall face of the cut plate, coloured from blue to red, a band from about 30 to 140 that repeats every few centimetres as the plate crosses a cell row, against the smooth blue line of the body-fitted plate near 100." width="1500" height="520">

`immersed_cut_plate_keps.toml` is a turbulent flat plate (k-ε, scalable
wall functions, the free stream of the TMR plate of
[gallery 71](turbulence.md#k-epsilon), Re = 5·10⁶ per metre) that the mesh does not
know: the plate is the half-space below a plane rising at 2° (`shape =
"plane"`, `normal`), cut out of a 150 × 130 box mesh with 1 mm cells near
the wall (L13 stage 2c, D229). The plate crosses one cell row every 28.6 mm,
so the wall cells take every cut fraction between 0.3 (smaller ones are
merged into their neighbour) and 1, and their centroids every distance from
the wall between a fifth and one and a half cells. This is the hard case for
a wall function: on a body-fitted mesh all first cells along the plate have
the same height.

Three things make the wall functions of a cut body work:

- **The exact first-cell distance (D108).** The distance y_P of a cut or
  merged wall cell is the distance of its centroid to the body itself
  (closest point on the plane, cylinder, sphere, box or STL triangles, the
  same signed distance the cut uses), one value per cell, not the distance
  to the plane of each wall facet. On a cylinder cut out of a 2D mesh the
  facet distance is off by more than 10⁻³ R and differs between the facets
  of one cell; the exact distance is |r_P − R| to 10⁻¹² R (unit test). The
  wall distance of the turbulence models (`derived` `wall-distance`, SST,
  ζ-f) takes the same exact distance.
- **The sampled wall function** (`[immersed.cut] wall_sample = true`, the
  default). A cut cell's own velocity depends on how it was cut: a sliver
  of fluid next to the wall and a nearly whole cell both see the same
  outer flow. The wall function of each cut wall face takes its velocity,
  k and distance from the cell one layer out along the wall normal (the
  first cell whose centroid lies further from the body than the wall
  cell), whose distance does not depend on the cut, and solves the same
  log law there; the wall shear stress and the log-law production of k in
  the wall cell use that u_τ (Capizzano 2011, Tamaki, Harada & Imamura
  2017, Berger & Aftosmis 2012 sample the same way).
- **No non-orthogonal correction on the cut wall faces.** The wall
  diffusion of a cut face takes A / y_P with the exact distance, so the
  wall shear stress the momentum equation sees is the one the wall
  function computed.

| s along the plate (m) | 0.3 | 0.5 | 0.7 | 0.97 | 1.15 |
|---|---|---|---|---|---|
| White, c_f × 10³ (turbulent from the edge) | 3.496 | 3.203 | 3.030 | 2.875 | 2.798 |
| body-fitted plate, same cells | −3.5 % | +6.1 % | +0.8 % | −1.4 % | −2.3 % |
| cut, sampled (default), mean | +18.2 % | +7.5 % | +1.2 % | +3.6 % | +6.7 % |
| cut, sampled, single faces | +13 … +22 % | +4 … +13 % | −4 … +6 % | −16 … +12 % | −15 … +20 % |
| cut, wall cell itself (`wall_sample = false`), single faces | −26 … +58 % | −25 … +40 % | −25 … +25 % | −46 … +50 % | −44 … +6 % |

Sampling narrows the scatter of the skin friction of single faces to
between a tenth and a third of the unsampled one; the mean is within 7 % of White's correlation from s = 0.5 on.
LIM011 in the log and in `result.json` gives the y⁺ range of every cut body
(here 4 to 148, mean 83), the map is the `y_plus` column of `wall_plate.csv`
(right panel). A coarser test of the same plate (75 × 115 cells,
`cut_plate_wall_function_samples_one_layer_out`) gives −4.4 % with 9.9 %
scatter sampled and −3.9 % with 38 % scatter unsampled over 0.8 < s < 1.15.

**Benchmark with the computer-graphics methods (maintainer rule).** The wall
distance can be taken as the distance to the plane of the cell's wall
facets (what a mesh-only code has), or as the exact closest point on the
body through its bounding-volume hierarchy (the STL bodies) or its closed
form (the primitives). The closest point costs one BVH query per wall cell
and is exact; the facet plane is exact only on planar bodies and differs
between the facets of a curved cell. The heat method and fast sweeping
distances of [gallery 315](#sdf-benchmark-cut) are first order near the
surface and not used here.

**What is not here yet.** The first layer of cut cells makes about 30 to
60 % more k than the equilibrium in the first 2 mm and its velocity is 10 to
20 % below the log law; near the leading edge the cut plate is turbulent at
once (+18 % at s = 0.3) while the fitted plate has a short laminar run. The
sample has to lie in the log layer: with 2 mm first cells (75 × 65) it sits
at y/δ ≈ 0.25 and C_f comes out 17 % high. A uniform start along x pushes
fluid into the cut cells and diverges in the first iteration, so the case
starts with the velocity along the plate. The k residual stalls near
2·10⁻³ at the leading edge (the inlet corner) for both the cut and the
fitted plate. Resolved walls (low-Re treatments) take the exact distance
but no sample. One rank only.

Reproduce (about a minute per run on 4 cores):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/immersed_cut_plate_keps.toml --out output/cut_plate
target/release/foehn flow examples/cases/flow/immersed_cut_plate_keps.toml --out output/cut_plate_cell --set immersed.cut.wall_sample=false
target/release/foehn flow examples/cases/flow/immersed_cut_plate_fitted.toml --out output/cut_plate_fit
pip install matplotlib h5py numpy
python3 -m tools.plot.immersed_cut_plate docs/figures/gallery output/cut_plate output/cut_plate_fit output/cut_plate_cell
```

Recipe: [357](../recipes/immersed.md#cut-wall-functions). Case files:
`examples/cases/flow/immersed_cut_plate_keps.toml`,
`examples/cases/flow/immersed_cut_plate_fitted.toml`.

---

<a id="cut-cht"></a>
## 359. A heated pin cut out of a box mesh: conjugate heat transfer through cut cells

<img src="../figures/gallery/immersed_cut_cht.png" alt="Four panels. Top left: the temperature in the first metre of a channel, blue at 300 kelvin, with a dark red round pin at 440 kelvin near the inlet and a warm wake, yellow and green, then cyan, drifting downstream along the centre of the pin. Top right: a zoom on the front of the pin, square fluid cells coloured from yellow to dark red, the dotted exact circle crossing them, and the cells on the circle split by short straight cut faces into a fluid part and a red pin part. Bottom left: the temperature against the radius for three conductivity ratios of the concentric-cylinder case, flat in the solid up to the interface at 0.25 metres, then falling with the logarithm of the radius; the dots of every cell lie on the exact lines. Bottom right: the L2 error of the temperature against the cells across the box on log axes, three nearly coincident straight lines from 0.12 to 0.007 parallel to the dashed second-order line." width="1400" height="900">

A cut body can be a solid region of a conjugate run (L13 stage 2d, D229,
D112): `[regions.<name>] kind = "solid"` names the body as its zone, and the
cut keeps the inside of every cut cell as a cell of that region instead of
throwing it away. The fluid and the solid part of a cut cell come from the
same crossing points of the cell edges and the same cut faces, so every cut
face has exactly one twin on the other side; the twins become interior
faces between a fluid and a solid cell, the region interface of D160, with
the series conductance of the energy equation (D117). The flow sees a no-slip
wall `interface-<region>`, the energy equation one matrix over fluid and
solid. Small solid pieces are merged into a solid neighbour as small fluid
pieces into a fluid one.

**A heated pin in a channel** (`immersed_cut_pin_cht.toml`, top): the
channel of the Schäfer–Turek benchmark 2D-1 (Re = 20) on the plain box mesh
of [gallery 313](#cut-cylinder) (440 × 82, h = D/20), the pin an aluminium
heater (k = 200 W/(m K), 2·10⁵ W/m³, 15.7 W in the 1 cm slice) in a fluid of
Pr = 1 entering at 300 K, adiabatic channel walls. The cut keeps 332 solid
cells (12 small ones merged); the interface area is 0.012 % below the
circumference, the solid volume 0.047 % below πR². The flow converges in
1 627 iterations, the heat made in the pin leaves with the flow to
1.3·10⁻¹¹ W (8·10⁻¹³ of the flow). The drag of the pin, now an interface
wall, is C_D = 5.588 (reference range 5.57–5.59), C_L = 0.0103 (0.0104–0.0110),
as for the cut cylinder of gallery 313. The pin is at 438 to 440 K.

**Verification: concentric cylinders** (`immersed_cut_cylinder_cht.toml`,
bottom). A solid cylinder of radius R = 0.25 m makes q = 1000 W/m³ in a box
of fluid at rest whose walls hold the exact temperature

    r ≤ R:  T = T_R + q (R² − r²) / (4 k_s)
    r ≥ R:  T = T_R − q R² / (2 k_f) ln(r / R)

so the solution has a kink at the interface that the cut cells have to
carry: the interface is crossed by the cut, not by cell faces.

| Conductivity ratio k_s / k_f | L2 error, 20 cells across | 40 | 80 | Order |
|---|---|---|---|---|
| 9 | 0.0814 K | 0.01828 K | 0.004641 K | 2.17, 2.00 |
| 90 | 0.0802 K | 0.01796 K | 0.004583 K | 2.17, 1.99 |
| 900 | 0.0800 K | 0.01793 K | 0.004576 K | 2.17, 1.99 |

(Numbers since [gallery 643](#immersed-layers-solid), which corrected the
heat flow through wall pieces that are not square to the line between the two
cells; before, ratio 90 gave 0.1223, 0.02754 and 0.007105 K.)

The temperature converges at second order for every ratio, and the heat
balance closes to 10⁻¹¹ W on every mesh: the interface passes one flux per
face, so the flux leaving the solid is the flux entering the fluid to
round-off. The source on 80 cells across is 0.01 % below q π R² (the solid
volume of the cut).

**Thin solids are refused (owner decision Q4).** A body kept as solid cells
must be about two cells thick: the cut measures the depth of the body (the
largest distance of a solid cell centroid to the surface) against the width
of its cut cells (their uncut volume over the interface area in them) and
refuses the body with IMM205 when the depth is below one cell width, or when
small solid pieces find no solid neighbour to merge into. IMM205 points to
the thin wall of a region interface (`[interfaces.<name>] thin_wall`, D189),
the right model for a wall a cell or less thick.

**Benchmark with the computer-graphics methods (maintainer rule).** Cutting
both ways is a mesh boolean in the sense of computer graphics: the
intersection and the difference of every cell with the body. A two-pass
cut (the fluid with the body, the solid with its complement) gives two sets
of cut faces that meet only as well as two root finds agree and leaves gaps
or overlaps where they do not; the boolean here takes one set of crossing
points and bent chords for both sides, as exact mesh booleans do (one
classification of the intersection points, Zhou et al. 2016, "Mesh arrangements
for solid geometry", ACM Trans. Graph. 35(4)). The mesh tests check it as a boolean is
checked: fluid and solid volumes add up to the box to 10⁻¹¹, every cell
closes, every cut face has exactly one twin, the interface area of the
solid equals the wall area of the fluid (sphere and slab on hexahedra,
tetrahedra and polyhedra).

**What is not here yet.** On polyhedral meshes the solid side keeps a few
flat three-face slivers that the merge does not remove (the cut faces of
the polyhedra are not planar), so the poly mesh test skips the merge check
there. The heat transfer of the pin has no reference here (the
concentric cylinders are the verification). A `field` body (the density of
a topology search) is not checked for thin parts. Rigid motion of the solid
(stage 5) and the thin-wall model on a cut interface are not built. One rank
only.

Reproduce (the pin: about 15 minutes on 4 cores; the cylinders: seconds):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/immersed_cut_pin_cht.toml --out output/cut_pin
for k in 9 90 900; do
  target/release/foehn flow examples/cases/flow/immersed_cut_cylinder_cht.toml --out output/cut_cyl_$k \
    --set "verification.levels=[0,1,2]" --set constants.ks=$k \
    --set materials.core-solid.conductivity=$k
done
pip install matplotlib h5py numpy
python3 -m tools.plot.immersed_cut_cht docs/figures/gallery output/cut_pin output/cut_cyl_9 output/cut_cyl_90 output/cut_cyl_900
```

Recipe: [359](../recipes/immersed.md#cut-cht). Case files:
`examples/cases/flow/immersed_cut_pin_cht.toml`,
`examples/cases/flow/immersed_cut_cylinder_cht.toml`.

---

<a id="cut-patches"></a>
## 360. A cylinder that blows through a slot, and Taylor–Couette flow cut out of a box: conditions on cut bodies

<img src="../figures/gallery/immersed_cut_patches.png" alt="Four panels. Top left: the speed in the first metre of a channel, blue at the walls and red in the middle, around a grey cylinder near the inlet; a short red arc on its upper rear side marks the blowing slot, from which a thin jet bends downstream, and the wake behind the cylinder is wide and blue. Top right: a zoom on the upper rear quarter of the cylinder, square cells coloured by speed ending at the curved wall, the wall drawn black and the slot part of it drawn red. Bottom left: the azimuthal velocity over the inner cylinder speed against the radius from 0.05 to 0.1 metres, red dots of every cell on the falling black exact curve. Bottom right: relative errors against the cells across the box on log axes: the velocity error falls parallel to a dashed second-order line, the torque errors of the inner and the outer cylinder fall below it." width="1400" height="900">

The wall of a cut body is an ordinary boundary (D227), so it takes every
condition of D29. L13 stage 2e gives it three things:

- **Named surface patches.** `patches = "solids"` splits the wall of an STL
  body by the solids of its ASCII file, `patches = { inlet = 1, … }` by the
  16-bit attribute of the triangles of a binary file. Each patch becomes a
  boundary `<body>-<patch>` with its own `[boundary.<body>-<patch>]`; every
  cut face takes the patch of the triangle closest to its centroid, so a
  patch edge is resolved to the cell size.
- **A turning wall.** `omega` turns the wall of a body rigidly about its
  axis: every face moves with ω × (x − centre), and the summary of every
  wall of the body gives its torque about the axis (`omega = 0` for a body
  at rest). The torque takes the transposed viscous stress of the rigid
  motion, μ ω × S, exactly: from the gradient of the cut cells the torque
  of the turning cylinder below stayed 2.8 % off on every mesh.
- **Inverted bodies.** `invert = true` keeps the fluid inside a cylinder,
  sphere or box and cuts away the rest: a pipe or the outer cylinder of a
  gap in a box mesh. Mesh boundaries that end up inside the solid are left
  out (they need no condition; one the case gives a condition stays,
  empty).

**A cylinder that blows through a slot** (`immersed_cut_blown_cylinder.toml`,
top): the Schäfer–Turek channel of [gallery 313](#cut-cylinder) (Re 20, the
plain box mesh of 440 × 82 cells), the cylinder an STL file in two solids,
`slot` (the mantle from 45° to 75°) and `wall`. The slot is a velocity inlet
of 0.4 m/s normal to the surface, the rest a no-slip wall. The cut gives the
slot 40 faces of 2.661·10⁻⁴ m² (+1.6 % on the exact arc: the cells at its
two edges go whole to one patch), the wall 400 faces; the flow converges in
1 572 iterations and the 1.064·10⁻⁴ kg/s blown in leave through the outlet
with the channel flow to 7·10⁻¹⁷ kg/s. The jet bends with the flow and
lifts the wake: C_D = 6.71 and C_L = −2.70 (the same cut cylinder without
the slot: 5.59 and 0.010).

**Taylor–Couette flow with both cylinders cut** (`immersed_cut_taylor_couette.toml`,
bottom): the gap of `taylor_couette_mrf.toml` (r₁ = 0.05 m turning at
10 rad/s, r₂ = 0.10 m at rest, Re = 50) in a square box mesh that knows
neither cylinder: the inner one a body with `omega = 10`, the outer one a
cylinder with `invert = true` and `omega = 0` (for its torque). Both walls
cross the cells at every angle.

| Cells across the box | 44 | 88 | 176 |
|---|---|---|---|
| Velocity L2 error (relative) | 1.36·10⁻² | 3.22·10⁻³ | 7.16·10⁻⁴ |
| Order | | 2.11 | 2.19 |
| Torque on the inner cylinder | +5.1 % | +0.97 % | +0.23 % |
| Torque on the outer cylinder | −0.73 % | −0.11 % | −0.036 % |

against the exact u_θ = A r + B / r and the exact torque
4π μ ω r₁² r₂² L / (r₂² − r₁²) = 2.094·10⁻⁶ N m. The velocity is second
order, the torques converge at second order and to each other (the angular
momentum of the gap balances).

**Benchmark with the computer-graphics methods (maintainer rule).** The
patch of a cut face is a closest-point query on the triangle hierarchy of
the surface (D108), the same query as the exact wall distance of
[gallery 357](#cut-plate); the alternative of mesh-processing tools,
transferring the triangle labels by the majority area of the clipped
surface in each cell, gives the same faces wherever a cell sees one patch
and differs only in the cells a patch edge crosses (not measured here: the
two choices differ in a few faces per patch edge). Those cells hold one
face per cell and body in 2D (the wall loop is one face), so the patch edge
is resolved to the cell size either way; splitting the wall face of a cell
along the patch edge would make it exact and is not built.

**What is not here yet.** A wall face of a cut cell is not split along a
patch edge (the slot area is 1.6 % off here). `omega` turns the wall, not the
body: the cut stays where it is, which is exact for bodies of revolution
about their axis; rigid motion of the body itself is stage 5 (L4). A body
kept as a solid region (stage 2d) cannot turn or have patches. `invert` is
for the primitive shapes; an STL surface is inverted in its file. One rank
only.

Reproduce (each run a few minutes on 4 cores):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/immersed_cut_blown_cylinder.toml --out output/cut_blown
target/release/foehn flow examples/cases/flow/immersed_cut_taylor_couette.toml --out output/cut_tc
pip install matplotlib h5py numpy
python3 -m tools.plot.immersed_cut_patches docs/figures/gallery output/cut_blown output/cut_tc
```

The STL file is written by `python3 -m tools.mesh.blown_cylinder_stl
examples/cases/flow/immersed_blown_cylinder.stl`. Recipe:
[360](../recipes/immersed.md#cut-patches). Case files:
`examples/cases/flow/immersed_cut_blown_cylinder.toml`,
`examples/cases/flow/immersed_cut_taylor_couette.toml`.

---

<a id="refine"></a>
## 361. A cylinder on a box mesh refined near it: hanging-node faces

<img src="../figures/gallery/immersed_refine.png" alt="Four panels. Top left: the speed around a grey cylinder in a channel, blue in the wake and red beside the cylinder, the cells outlined: large square cells far away, cells half and a quarter as wide in two bands around the cylinder. Top right: a close-up of a perturbed mesh with a dashed circular arc, the cells a quarter as wide along the arc and half as wide further out, coloured by the temperature error, pale near the arc and dark red in the coarse cells in the middle of the circle, with no jump where the cell size changes. Bottom left: the lift coefficient against the number of cells on a log axis: blue points for uniform meshes rise from 0.0078 to 0.0106, a red square for the refined mesh at about 19 000 cells lies inside the grey reference band. Bottom right: the temperature error against the width of the input cells on log axes, two falling lines parallel to a dashed second-order line, the refined one below." width="1400" height="900">

Cut cells resolve a body only as well as the cells it crosses; a box mesh
fine enough everywhere wastes cells far from the body. `[immersed.refine]`
(L13 stage 2f, owner decision Q7) halves the hexahedra near the bodies
before the cut, up to `levels` times, into hexahedra with **hanging-node
faces** (D57): where a cell meets two (2D) or four (3D) cells of the next
level, its face is split into their faces and the corners of the small
faces are added to the edges of every face that passes through them, so
each cell stays a closed polyhedron of D23 and the solver sees an ordinary
polyhedral mesh. The refinement is the first piece of the refinement kernel
of L14:

- **2:1 balanced** across faces, edges and corners: neighbouring cells
  differ by one level at most.
- **Conservative geometry.** The faces of an input face add up to its area
  vector, the cells of an input cell to its volume, to round-off (measured
  2·10⁻¹⁵ also on warped hexahedra); Σ S = 0 on every cell.
- **Deterministic and serial**, before the cut and the partition: every new
  node is named by the entity of the input mesh it lies on (edge, face or
  cell, with its position in a frame fixed by the node numbers), and its
  coordinates come from that entity alone, so both sides of a face compute
  it bit for bit and the result is the same on every run (D93).
- **Planar meshes** (one cell thick) are refined in the plane only; cells
  that are not hexahedra are kept whole. The log (IMM206) lists the cells per
  level, the faces between levels and the largest non-orthogonality,
  skewness and closure.

A cell is halved while its distance to the nearest body surface, less its
own radius, is below the width of its level: `layers` cells of that level
(default 4), or with `distance = w` the width w · 2^(levels − 1 − level) in
metres, the same region on every mesh of a convergence study.

**The cylinder at Re 20** (`immersed_refine_cylinder_re20.toml`, top left
and bottom left): the Schäfer–Turek channel of [gallery 313](#cut-cylinder)
on the plain D/10 box mesh (220 × 41) refined twice within 0.08 m of the
cylinder (D/40 there, D/20 out to 0.16 m): 20 372 cells, 19 140 after the
cut.

| Mesh | Cells | C_D | C_L | Δp (Pa) |
|---|---|---|---|---|
| uniform box, h = D/10, cut | 8 944 | 5.554 | 0.0078 | 0.1140 |
| uniform box, h = D/40, cut | 143 088 | 5.595 | 0.0106 | 0.1171 |
| D/10 refined to D/40 near the cylinder | 19 140 | 5.593 | 0.01063 | 0.1171 |
| reference range | | 5.57 – 5.59 | 0.0104 – 0.0110 | 0.1172 – 0.1176 |

The refined mesh gives the values of the uniform D/40 mesh with a seventh
of its cells (1 334 SIMPLEC iterations instead of more than 4 000).

**Second order across the faces between levels** (`immersed_refine_mms.toml`,
top right and bottom right): heat conduction with the manufactured
T = T0 + A sin(πx) sin(πy) on the unit square in perturbed hexahedra (nodes
moved by up to 15 % of a cell), refined twice near a circle cut out and kept
as a solid of the fluid's own conductivity (it only steers the
refinement):

| Input cells across | 16 | 32 | 64 |
|---|---|---|---|
| Cells, refined | 1 762 | 6 628 | 25 978 |
| L2 error, refined (K) | 5.54·10⁻² | 1.46·10⁻² | 3.76·10⁻³ |
| L2 error, without refinement (K) | 1.08·10⁻¹ | 2.41·10⁻² | 5.86·10⁻³ |

The order is 1.93 and 1.95 from the width of the input cells (2.04 and 1.99
from the cell counts); the error field shows no jump at the faces between
levels: the non-orthogonal correction carries the offset of the cell
centres across a hanging face.

**Benchmark with the computer-graphics methods (maintainer rule).** The
tree is the octree of mesh generators and of adaptive codes (a forest of
octrees, one per input hexahedron, as p4est); the 2:1 balance by corners is
the standard ripple propagation. The node names replace the hash of
coordinates that octree meshers often use: a hash of floating-point
coordinates merges or splits nodes by tolerance, the names do not need one.
Splitting the coarse face into the faces of the fine side (the "conformal
polyhedral" approach) keeps a plain finite-volume face loop; the alternative
of hanging-node interpolation (a constraint on the coarse side) is not
conservative.

**What is not here yet.** Only hexahedra are refined (prisms, tetrahedra and
polyhedra are kept whole); no coarsening and no refinement driven by the
solution (that is L14 on this kernel); the refined cells near the body have
the faces of trilinear hexahedra, the body surface is still the cut. One
rank only, like the cut.

Reproduce (each run under a minute on 4 cores):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/immersed_refine_cylinder_re20.toml --out output/ref_cyl
target/release/foehn flow examples/cases/flow/immersed_refine_mms.toml --out output/ref_mms
target/release/foehn flow examples/cases/flow/immersed_refine_mms.toml --out output/ref_mms1 --set 'verification.levels=[1]'
pip install matplotlib h5py numpy
python3 -m tools.plot.immersed_refine docs/figures/gallery output/ref_cyl output/ref_mms1
```

Recipe: [361](../recipes/immersed.md#refine). Case files:
`examples/cases/flow/immersed_refine_cylinder_re20.toml`,
`examples/cases/flow/immersed_refine_mms.toml`.

---

<a id="immersed-layers"></a>
## 639. An airfoil, a plate and a cylinder in boundary-fitted layers: the cut away from the wall

<img src="../figures/gallery/immersed_layers_airfoil.png" alt="Six panels. Top left: the speed around an airfoil at an angle of attack, red over the nose, blue at the stagnation point below it, a thin dark layer on the upper side that thickens to the trailing edge and leaves as a wake. Top right: the pressure coefficient over the chord, the red line of the upper side through the open circles of the wind tunnel from a suction peak of minus 5.5 down to the trailing edge, the lower side in blue. Bottom left: the cells at the nose, square cells outside, then a band of layers that get thinner and thinner towards the grey airfoil. Bottom middle: the sharp trailing edge, the layers of both sides turning around it in a fan. Bottom right: the same edge a hundred times closer, the fan of the first cells meeting in the edge." width="800" height="501">

A cut cell puts the wall where it belongs, but it is as high as the cut
leaves it: next to a full cell sits a sliver, y⁺ jumps from face to face, and
a boundary layer with a first cell a few micrometres high is out of reach.
`method = "layered"` (L13 stage 3, D230 to D232) moves the cut away from the
surface of interest. The background is cut at a distance of one stack of
layers from the body, and the space between that cut and the wall is filled
with **prisms that follow the wall**, the first one as high as you ask for:

- **The outer surface.** The mesh is cut where the exact distance to the body
  equals the local thickness of the stack. The cut faces there become the
  tops of the columns, so the layers and the background share their faces
  one to one: nothing is interpolated and nothing is imprinted.
- **The columns.** Every top face is carried to its closest points on the
  wall, those feet are slid and snapped onto the sharp edges, and the prism
  between top and feet is cut into layers with the growth you give. At a
  sharp convex edge the columns **fan out**; where slivers of the outer cut
  would make thin columns, neighbours are joined, but never across a bend of
  the wall. A plate far thinner than a background cell, which no cut would
  see, gets its layers on both sides.
- **Gaps and inner corners.** The stack gets thinner where another wall or
  the end of the box is near, smoothly along the wall, and leaves
  `core_cells` background cells in the middle. Below `min_thickness` the wall
  is cut as in [gallery 313](#cut-cylinder). The log (IMM208) says which part
  of the wall has layers and which part the full stack.
- **A checked mesh.** Volumes, areas and closure are verified; where a column
  fails, the outer surface retreats there and the mesh is made again. The
  result is the same on every run (D93).

**The airfoil** (`immersed_layered_airfoil.toml`, picture above): NACA 0012 at
10° and Re = 6·10⁶, k-ω SST resolved to the wall. The airfoil is a triangle
surface and in no mesh. A box mesh that reaches 200 chords in every direction
is halved near it, and 31 layers from 4 µm up (y⁺ about 0.5) wrap it, around
the nose and around the sharp trailing edge.

| NACA 0012, Re 6·10⁶, α ≈ 10° | Cells | C_L | C_D |
|---|---|---|---|
| 4 mm along the airfoil (`levels = 4`) | 70 305 | 1.054 | 0.0145 |
| **2 mm** (`levels = 5`, the case file) | 107 588 | 1.061 | 0.0133 |
| 1 mm (`levels = 6`, `layers = 12`), after 3500 iterations | 181 332 | 1.065 | 0.0130 |
| wind tunnel, transition fixed (Ladson 1988), α = 10.1 to 10.2° | | 1.071 – 1.081 | 0.0117 – 0.0120 |

The pressure coefficient lies on the measurements of Gregory & O'Reilly
(1970) from the suction peak to the trailing edge. The lift is 1 to 2 % low.
The drag is 12 % high on the cells of the case file and still 9 to 10 % on
cells half as wide.

**Where the rest of the drag comes from.** We ran the same model on a mesh
fitted to the airfoil (the 225 × 65 C-mesh of the NASA Turbulence Modeling
Resource, 14 336 cells, and the same halved once):

| Same case, same model | Cells | C_L | C_D | pressure part | friction part |
|---|---|---|---|---|---|
| layers in a box mesh, 1 mm | 181 332 | 1.065 | 0.0130 | 0.0068 | 0.0062 |
| fitted C-mesh | 14 336 | 1.073 | 0.0127 | | |
| fitted C-mesh, halved | 57 344 | 1.073 | 0.0121 | 0.0059 | 0.0062 |

The friction is the same. The excess of 0.0009 is pressure drag, and it starts
at the nose: where the flow, twice as fast as the stream there, passes through
the cells at the outer edge of the layers (1 to 10 mm off the wall), it loses 2
to 3 % of the dynamic pressure of the stream in total pressure. The layers end
there in cut cells of a square mesh that the flow crosses at an angle. On an
airfoil that lives from the suction at its nose this costs drag; a mesh that
follows the flow has less of it. From 2 mm to 1 mm the excess shrank by a
quarter, so finer background cells around the nose should help and more layers
should not; a zone of its own for the nose is not tried yet.

Two things about the setup count as well (both seen at 4 mm): with the outer boundary 20
chords away in place of 200 the drag was 11 % higher, and with fine cells only
close to the airfoil, so that the wake falls into coarse ones, 3 %. Lift and
drag settle long after the residuals look good: on 1 mm cells the lift rose by
another 2 % between 2000 and 3500 iterations. The case file logs both.

<img src="../figures/gallery/immersed_layers_plate.png" alt="Four panels. Top: the cells above a plate that rises to the right against a box mesh, coloured by the speed, the height stretched. On the left, cut at the wall, the wall cells have every height from slivers to full cells and the colour jumps from cell to cell; on the right six layers follow the plate with even bands of colour, and the box cells begin above them. Bottom left: the skin friction with wall functions along the plate, yellow points of the cut scattered by up to a third around the dashed correlation, red points of the layers on a smooth line next to the blue line of the fitted mesh. Bottom right: the skin friction resolved to the wall, red points of the layers on the blue line of the fitted mesh, both 5 to 6 % below the dashed correlation." width="800" height="501">

**Flat plate, tilted by 2° against the mesh**, the case of
[gallery 357](#cut-plate). With wall functions
(`immersed_layered_plate_keps.toml`) every wall cell now has the same height
and the skin friction is a smooth line:

| Skin friction over White's correlation | 0.6 – 0.8 m | 0.8 – 1.0 m | 1.0 – 1.15 m | y⁺ |
|---|---|---|---|---|
| k-ε, cut at the wall | 1.08 ± 0.10 | 1.05 ± 0.08 | 1.03 ± 0.09 | 28 – 128 |
| k-ε, layers | 1.024 ± 0.007 | 1.008 ± 0.002 | 1.005 ± 0.0005 | 94 – 100 |

(± is the scatter over the wall faces.) Resolved to the wall with k-ω SST and
a first cell of 5 µm (`immersed_layered_plate_sst.toml`) the plate agrees with
a mesh made for it (`immersed_layered_plate_sst_fitted.toml`) to 0.2 % from
0.2 m on, with about as many iterations:

| SST, y⁺ ≈ 0.5, over White | 0.2 – 0.4 m | 0.4 – 0.6 m | 0.6 – 0.8 m | 0.8 – 1.0 m | 1.0 – 1.15 m | Iterations |
|---|---|---|---|---|---|---|
| layers on the tilted plate | 0.935 | 0.937 | 0.942 | 0.946 | 0.950 | 850 |
| body-fitted mesh | 0.934 | 0.939 | 0.943 | 0.946 | 0.948 | 829 |

(The last wall face before the outlet is off by 60 % on the tilted plate: the
layers meet the outlet at an angle there.)

<img src="../figures/gallery/immersed_layers_cylinder.png" alt="Three panels. Left: the speed around a grey cylinder cut out of a square mesh, blue at the front, at the wall and in the wake, red beside it; the cells at the wall are slivers and corners of squares. Middle: the same flow with six rings of cells around the cylinder, thin at the wall and thicker outwards, the square cells cut where the rings end. Right: the wall shear stress over the angle from the front, a wave between minus 41 and plus 41 mPa: a smooth red line for the layers, yellow points of the cut scattered around it at the two peaks." width="800" height="267">

**The four ways side by side** (the comparison D232 asks for): the cylinder at
Re 20 of Schäfer & Turek on the same box mesh, h = D/20.

| Cylinder, Re 20 | Cells | C_D | C_L |
|---|---|---|---|
| penalised ([270](#penalised-cylinder)) | 36 080 | 5.581 | 0.0147 |
| cut ([313](#cut-cylinder)) | 35 780 | 5.588 | 0.01024 |
| **layers** (`immersed_layered_cylinder_re20.toml`) | 36 096 | 5.573 | 0.01069 |
| body-fitted ([15](flow.md#cylinder)) | 24 576 | 5.581 | 0.0104 |
| published range | | 5.57 – 5.59 | 0.0104 – 0.0110 |

The wall result does not hang on where the cut goes: with the cut one
background cell further out (eight layers in 15 mm in place of six in 10 mm)
C_D is 5.576 and C_L 0.01047, a change of 0.06 % and 2 %, both still in the
published range.

**Against exact solutions**, layers and cut on the same boxes:

| | Cells across | Cut | Layers |
|---|---|---|---|
| Taylor–Couette, velocity error (L2) | 44 | 1.37·10⁻² | 1.95·10⁻³ |
| | 88 | 3.23·10⁻³ | 5.68·10⁻⁴ |
| | 176 | 7.17·10⁻⁴ | 1.62·10⁻⁴ |
| Taylor–Couette, torque on the inner cylinder | 44 | +5.1 % | +0.04 % |
| | 88 | +0.98 % | +0.01 % |
| | 176 | +0.23 % | +0.02 % |
| Stokes flow through an array of spheres, drag | 16 | −9.0 % | −1.8 % |
| | 32 | −1.9 % | −0.9 % |

The layers add cells at the wall, so compare at equal cell count too: the
Taylor–Couette flow with layers on 44 cells across has 1 748 cells and a
smaller error than the cut on 88 across with 3 840.

**Heat** (`immersed_layered_annulus_convection.toml`): natural convection
between two horizontal cylinders at Ra = 10⁴, the equivalent conductivity.

| | 44 across | 88 across |
|---|---|---|
| cut | 2.049 | 1.996 |
| layers | 1.974 | 1.982 |
| body-fitted, 96 × 16 and 192 × 32 cells | 1.981 | 1.979 |

Kuehn & Goldstein (1976) computed 2.010 at the inner and 2.005 at the outer
cylinder; our own fitted meshes and the layers agree with each other to
0.2 % and lie 1.4 % below that.

**Turbulent runs take a gradient limiter by themselves.** The first cells are
hundreds of times wider than high. Without a limiter the second-order scheme
put waves into the skin friction of the SST plate and its residuals stalled;
on the airfoil, where the wall also bends from cell to cell by more than a
cell height, the run diverged. A turbulent case with layers and no limiter
therefore gets `solver.momentum.limiter = "venkatakrishnan"` with a note in
the log. Laminar runs stay as they are: on the coarsest Taylor–Couette mesh
the limiter would raise the error from 1.95·10⁻³ to 2.70·10⁻³.

**Benchmark with the computer-graphics methods (maintainer rule).** The plan
asked for the outer surface by marching cubes, dual contouring and marching
tetrahedra. The cut of stage 2 won that comparison before
([gallery 313](#cut-cylinder)), and it has a second advantage here: its faces
are already faces of the background, so no second surface mesh has to be
joined to it. The growth directions come from the exact closest point, not
from a heat field: the heat method answers with an error of the order of the
cell size, which is far more than a first cell of 4 µm. Its smoothing is
replaced by a limit on how fast the thickness may change along the wall.

**What is not here yet.** (The first height can also follow from the y⁺ you
want: [gallery 640](#immersed-layers-y-plus).) For a body kept as a
solid region see [gallery 643](#immersed-layers-solid). In gaps
narrower than about four background cells little is left of the stack; of 184
random scenes (turned spheres, boxes, L-profiles, wedges, thin plates and gaps)
two, both with a very narrow gap, ended in IMM207. Tetrahedral and
polyhedral backgrounds work but keep less of the stack at corners. One rank
only, like the cut.

Reproduce (the airfoil takes 20 minutes on 2 cores, the others one or two):

```sh
cargo build --release -p foehncraft-cli
C=examples/cases/flow
target/release/foehn flow $C/immersed_layered_airfoil.toml --out output/lay_air
target/release/foehn flow $C/immersed_layered_plate_keps.toml --out output/lay_keps
target/release/foehn flow $C/immersed_cut_plate_keps.toml --out output/cut_keps
target/release/foehn flow $C/immersed_cut_plate_fitted.toml --out output/fit_keps
target/release/foehn flow $C/immersed_layered_plate_sst.toml --out output/lay_sst
target/release/foehn flow $C/immersed_layered_plate_sst_fitted.toml --out output/fit_sst
target/release/foehn flow $C/immersed_layered_cylinder_re20.toml --out output/lay_cyl --set output.wall_csv=true
target/release/foehn flow $C/immersed_cut_cylinder_re20.toml --out output/cut_cyl --set output.wall_csv=true
pip install matplotlib h5py numpy
python3 -m tools.plot.immersed_layers airfoil docs/figures/gallery output/lay_air
python3 -m tools.plot.immersed_layers plate docs/figures/gallery output/lay_keps output/cut_keps output/fit_keps output/lay_sst output/fit_sst
python3 -m tools.plot.immersed_layers cylinder docs/figures/gallery output/cut_cyl output/lay_cyl
```

Recipe: [639](../recipes/immersed.md#immersed-layers). Case files:
`immersed_layered_airfoil.toml`, `immersed_layered_plate_keps.toml`,
`immersed_layered_plate_sst.toml`, `immersed_layered_plate_sst_fitted.toml`,
`immersed_layered_cylinder_re20.toml`,
`immersed_layered_taylor_couette.toml`,
`immersed_layered_sphere_array.toml`,
`immersed_layered_annulus_convection.toml` in `examples/cases/flow/`. One
command checks the feature: `python3 tools/check/immersed_layers.py`.

---

<a id="immersed-layers-y-plus"></a>
## 640. One case file, three Reynolds numbers: the first layer height found from y⁺

<img src="../figures/gallery/immersed_layers_y_plus.png" alt="Four panels. Top, from left to right: the same piece of the upper side of an airfoil at Reynolds numbers of one, three and six million, coloured by the speed from blue at the wall over green and yellow to red outside; the layers of cells get thinner towards the grey airfoil, and the first ones are 30.3, 12.2 and 6.8 micrometres high. Bottom: y plus of the first cell along the airfoil for the three runs; on the upper side it falls from a peak of 2.5 to 3 at the nose through 1 at a tenth to a fifth of the chord to 0.2 at the trailing edge, on the lower side it stays near 0.7; the three curves lie close together, and a dotted line at 1 marks the value asked for." width="800" height="501">

The height of the first cell follows from the y⁺ you want, but y⁺ follows
from the wall shear stress, which only the run knows. The usual way is a
flat-plate formula, a run, a look at y⁺, a new mesh and a second run. With
layers grown at the start of the run the solver can do that itself (L13
stage 3g, D231):

```toml
[immersed.layers]
y_plus = 1        # in place of first_height
```

`y_plus` is the value that **95 % of the wall stays at or below**: the area of
every layered wall counts, not its faces, and the small spot of the highest
shear (the nose here) does not drive the whole mesh. y⁺ is that of the centre
of the first cell, as in the log and in `wall_*.csv`.

**What happens before the run.** The flat-plate formula
c_f = 0.026 / Re^(1/7) with the length of the body and the largest speed of
the case gives a first height. The run starts with it and looks at y⁺ every
100 iterations. Far off (more than a factor 2), it corrects the height at
once and starts again on a new mesh; near the target it waits until y⁺ stands
still to 5 %, at most 600 iterations, and accepts a deviation of 15 %. The iterations of the last trial are
not lost: the run goes on from its restart file. The trials are kept in
`first_height/` with their own log, and `result.json` holds every look
(`layer_height`).

**The airfoil at three Reynolds numbers** (`immersed_layered_airfoil_y_plus.toml`,
the NACA 0012 at 10° of [gallery 639](#immersed-layers) on 4 mm cells): one
file, only the viscosity changes.

| Re | Flat plate says | Found | Looks before the run | Layers | y⁺ at the end: 95 % below | mean | C_L |
|---|---|---|---|---|---|---|---|
| 1·10⁶ | 47.1 µm | **30.3 µm** | 2 heights, 1000 iterations | 24 | 1.06 | 0.63 | 1.005 |
| 3·10⁶ | 17.0 µm | **12.2 µm** | 2 heights, 800 iterations | 29 | 1.16 | 0.70 | 1.020 |
| 6·10⁶ | 8.9 µm | **6.8 µm** | 2 heights, 600 iterations | 32 | 1.24 | 0.76 | 1.051 |

The flat plate is 31 to 55 % too high here, because the flow over the nose is
twice as fast as the stream. The y⁺ at the end lies above the target all the
same, by 6 to 24 %: the lift of an airfoil, and with it the speed over its
nose, keeps growing for a thousand iterations after y⁺ seemed to stand
still. If 95 % must stay below 1, ask for 0.8.

**The plates** of gallery 639, tilted by 2°: k-ω SST with `y_plus = 1` finds
8.45 µm (flat plate 10.7 µm) and ends at 0.98; k-ε with wall functions and
`y_plus = 60` finds 0.535 mm (0.642 mm) and ends at 58.8. With wall
functions the lower end matters too: 15 % of that plate, near its leading
edge, lies below y⁺ 30, and the log says so. Ask for a value in the
hundreds there, not for 30.

**When the run ends elsewhere.** If y⁺ of the finished run is off by more
than a factor 1.4, IMM209 says so and names the height for the next run. The
height found is written into `case.resolved.toml` as `first_height`, so a
repeat, a restart or a run on another machine needs no search.

**Not with** laminar cases (y⁺ means nothing there), transient cases (search
on a steady run first), `[run] restart` and `[run] ranks`: IMM101 says so
before anything is computed. In a sweep over `[verification] levels` the
search runs on the first level, and the height is halved with the mesh.

Reproduce (about 9 minutes each on one core, the search takes 2 to 4 of them):

```sh
cargo build --release -p foehncraft-cli
C=examples/cases/flow/immersed_layered_airfoil_y_plus.toml
target/release/foehn flow $C --out output/re1 --set fluid.viscosity=1e-6
target/release/foehn flow $C --out output/re3 --set fluid.viscosity=3.333333e-7
target/release/foehn flow $C --out output/re6
pip install matplotlib h5py numpy
python3 -m tools.plot.immersed_layers y_plus docs/figures/gallery output/re1 output/re3 output/re6
```

Recipe: [640](../recipes/immersed.md#immersed-layers-y-plus). Case file:
`examples/cases/flow/immersed_layered_airfoil_y_plus.toml`.

---

<a id="immersed-layers-solid"></a>
## 643. A heat sink and a hot block in boundary-fitted layers: heat through the wall of an immersed solid

<img src="../figures/gallery/immersed_layers_heat_sink.png" alt="Four panels. Top left: the gaps between three grey fins seen along the fins, square cells of one millimetre coloured by the speed, one coarse cell in orange or yellow beside every fin. Top right: the same gaps with five thin layers on every fin and on the floor of the gaps, the colour goes from blue at the metal over green and yellow to dark red in the middle of the gap. Bottom left: the temperature in a horizontal plane, five red fins at an angle to the wind from the left, a warm wake in green, yellow and light blue drifting to the right. Bottom right: the speed in the same plane, red jets leave the gaps between the grey fins and a dark blue dead zone lies behind the lowest fin." width="800" height="608">

A cooled part needs the fine cells twice: in the air at its wall, and
sometimes in the solid behind it. `method = "layered"` now takes a body that
is **kept as a solid region** (L13 stage 3h, D232). Name the body as the zone
of a solid region, as with the cut ([gallery 359](#cut-cht)):

```toml
[regions.sink]
kind = "solid"
zones = ["sink"]
material = "aluminium-6061"

[immersed]
method = "layered"

[immersed.layers]
first_height = 1e-4          # in the air
# solid_first_height = 1e-4  # optional: layers inside the solid as well
# solid_count = 5
```

- **One wall, seen from both sides.** The layers in the fluid stand on the
  wall. The background cells inside the body are cut there too, and take over
  the feet of the layers as their own faces, so every wall face has a fluid
  cell on one side and a solid cell on the other. The heat that leaves the
  solid enters the fluid to round-off.
- **Layers inside the body.** With `solid_first_height` the cut inside also
  moves away from the wall, and a second stack grows inwards on the same feet.
- **A check from both sides.** A wall face must lie ahead of the centres of
  both cells. Where it does not, the layers retreat, on the side that fails.
- **Corners keep their layers.** Between a fin and its base the solid cells
  have a longer way to the wall than they are wide, and used to fold on it;
  the layers above them then had to give way. Their points now move without
  folding, with the energy of Garanzha, Kaporin, Kudryavtseva, Protais, Ray
  and Sokolov (*Foldover-free maps in 50 lines of code*, ACM Trans. Graph.
  40(4), 2021), and a cell that wraps round the inner edge is cut in two
  there. Edges and corners of the body stay sharp in the mesh.

**A plate-fin heat sink in the wind** (`immersed_layered_heat_sink_cht.toml`,
picture above). The sink stands on the floor of a duct, turned by 20° against
the box mesh, in air at 3 m/s; 10 W enter through its base. It is an STL
surface and in no mesh. The box cells are 1 mm wide near it, so a fin is two
cells thick and a gap four cells wide, and five layers from 0.1 mm lie on
every wall (y⁺ 1.0 on average). The full stack stands on 100 % of the metal.

A mesh fitted to the sink by hand (`examples/meshes/finned_heat_sink_mesh.py`,
bricks along the fins and thin layers on every wall) tells which answer is
right:

| Heat sink, 10 W, air at 3 m/s | Cells (air, metal) | Heat in, out | Metal above the wind (mean) | Hottest spot | Pressure drop |
|---|---|---|---|---|---|
| cut at the wall, 1 mm | 96 297, 7 246 | 10.000, 10.000 W | 30.3 K | 31.9 K | 2.8 Pa |
| cut at the wall, 0.5 mm | 217 582, 57 630 | 10.000, 10.000 W | 29.7 K | 31.6 K | 2.8 Pa |
| **layers in the air, 1 mm** | 122 451, 12 972 | 10.000, 10.000 W | 36.5 K | 38.1 K | 3.0 Pa |
| **layers in the air, 0.5 mm** | 322 000, 80 088 | 10.000, 10.006 W | 35.4 K | 36.9 K | 3.0 Pa |
| fitted mesh, coarse | 210 520, 20 160 | 10.000, 10.000 W | 34.4 K | 36.0 K | 3.0 Pa |
| fitted mesh, fine | 301 201, 25 900 | 10.000, 10.000 W | 34.3 K | 35.9 K | 3.1 Pa |

The fitted mesh gives the same temperature on both of its cell sizes. With
layers the metal comes closer to it as the cells get smaller: 6 % off on
1 mm, 3 % on 0.5 mm. The cut at the wall is 12 % off on 1 mm cells, on the
other side, and 14 % on 0.5 mm. Place by place:

| Heat transfer coefficient (W/m²K) | fitted mesh, fine | layers, 1 mm | cut, 1 mm |
|---|---|---|---|
| sides of the fins, more than 1 mm from an edge | 39.6 | 38.7 | 55.7 |
| sides of the fins, last millimetre before an edge | 75.7 | 78.1 | 59.9 |
| the two ends of the fins | 116.3 | 116.7 | 101.6 |
| tips of the fins | 71.0 | 61.9 | 60.3 |
| floor of the gaps | 31.2 | 22.7 | 35.4 |

The layers have the sides and the ends of the fins right, where four fifths of
the heat leave; on the floor of the gaps and on the tips they stay too low.
The cut passes 40 % too much heat through the flat sides of the fins: its
first cells are up to a millimetre high there, y⁺ about 7, where neither the
wall law nor a resolved wall layer holds.

The pictures on top show the difference. With the cut at the wall one cell
next to a fin holds the whole boundary layer, half a cell on one side of a gap
and a sliver on the other. The layers follow every wall, also down in the gaps
and around the edges. The wake behind the turned sink sways a little, so the
pressure drop is the mean of the last 200 iterations (± 5 %). Radiation is
left out.

<img src="../figures/gallery/immersed_layers_contact.png" alt="Four panels. Top: the cells around a wall that rises steeply from right to left through a mesh of squares, hot plastic in red on the left, cold water in blue on the right. On the left picture the squares are cut at the wall and the colour jumps from red over one or two cells to blue; on the right picture six thin layers on each side of the wall carry the colour smoothly from red over yellow and green to blue. Bottom left: the temperature over the distance from the wall, a black exact curve that falls from 400 to 300 kelvin within three millimetres on each side, the blue squares of the layers on the curve, few and scattered red circles of the cut cells. Bottom right: the error of the heat flow through the wall over fifteen seconds, the red line of the cut and the yellow line of layers in the water only start 20 to 27 percent off, the blue line of layers on both sides stays within about three percent." width="800" height="737">

**A hot block of plastic meets cold water**
(`immersed_layered_contact_transient.toml`). Here the layers inside the body
pay off. The run starts 5 s after the contact, when the temperature front is
1.4 mm thick in the plastic and 1.7 mm in the water, and the wall lies at 25°
across background cells of 4 mm. The exact solution of two half spaces
(Carslaw & Jaeger 1959) is the reference:

| | Temperature error (L2) after 15 s, 25 cells across | 50 | 100 | Largest error of the heat flow, 25 | 50 | 100 |
|---|---|---|---|---|---|---|
| cut at the wall | 1.24 K | 0.382 K | 0.077 K | 26.9 % | 7.9 % | 2.1 % |
| layers in the water | 0.995 K | 0.324 K | 0.079 K | 20.7 % | 7.0 % | 1.9 % |
| **layers on both sides** | **0.228 K** | **0.110 K** | **0.042 K** | **3.2 %** | **1.2 %** | **0.5 %** |

Layers in the water alone hardly help: the plastic conducts worse than the
water, so most of the resistance sits in the front inside the plastic.

**The heated cylinder** of [gallery 359](#cut-cht) against its exact solution
(`immersed_layered_cylinder_cht.toml`), solid 90 times and half as conductive
as the fluid, on 20, 40 and 80 cells across:

| L2 error of the temperature (K) | k ratio 90: 20 | 40 | 80 | k ratio 0.5: 20 | 40 | 80 |
|---|---|---|---|---|---|---|
| cut at the interface | 0.0802 | 0.0180 | 0.0046 | 0.1113 | 0.0269 | 0.0067 |
| layers in the fluid | 0.0499 | 0.0161 | 0.0047 | 0.0511 | 0.0165 | 0.0048 |
| layers on both sides | 0.0541 | 0.0161 | 0.0048 | 0.0659 | 0.0182 | 0.0051 |

In a steady run the layers inside the solid gain nothing: the temperature
there is a smooth parabola that the background cells already carry. **Leave
them out for steady heat sinks**, and use them for short heating and cooling,
for poor conductors with a steep front, and for heat pulses.

**The energy equation wants the stronger preconditioner here.** Metal
conducts thousands of times better than air, and the first cells are thin.
With the default (Jacobi, 50 inner iterations) the flow of the heat sink had
settled after 600 iterations while 8.6 of 9.7 W were still missing at the
outlet (on a coarser box). With `preconditioner = "reduction"`,
`relaxation = 1.0` and a tight inner tolerance in `[solver.energy]` the
balance closes within 500.
Judge such a run by its heat balance, not by the residuals alone.

**What is not here yet.** Making the mesh of a large 3D body takes a while:
a quarter of a minute for the heat sink on 1 mm cells, a minute on 0.5 mm.
Where the wall meets the side of the box at an angle, the layers run out to
nothing on the acute side, and a few cells there are badly skewed. In a box of
tetrahedra a body with fins keeps layers on less than half of its wall; take
box cells or polyhedra. A solid thinner than about two background cells is
still refused (IMM205): refine there, or use the thin wall of a region
interface (D189).
Bodies that move and runs on several ranks stay open, as for the other layers.

Reproduce (the heat sink takes about five minutes on 4 cores, the others seconds):

```sh
cargo build --release -p foehncraft-cli
C=examples/cases/flow
target/release/foehn flow $C/immersed_layered_heat_sink_cht.toml --out output/sink_lay
sed -e 's/"layered"/"cut"/' -e '/^\[immersed.layers\]/,/^$/d' $C/immersed_layered_heat_sink_cht.toml > $C/sink_cut.toml
target/release/foehn flow $C/sink_cut.toml --out output/sink_cut; rm $C/sink_cut.toml
# the fitted mesh (the finer one of the table: --core 1e-3)
pip install gmsh numpy
python3 examples/meshes/finned_heat_sink_mesh.py $C/heat_sink_fitted.msh
sed -e '/^\[mesh.generate\]/,/^$/d' -e '/^\[\[*immersed/,/^$/d' -e 's/^\[mesh\]$/[mesh]\nfile = "heat_sink_fitted.msh"/' $C/immersed_layered_heat_sink_cht.toml > $C/sink_fitted.toml
target/release/foehn flow $C/sink_fitted.toml --out output/sink_fitted; rm $C/sink_fitted.toml $C/heat_sink_fitted.msh
target/release/foehn flow $C/immersed_layered_contact_transient.toml --out output/both
sed '/^solid_/d' $C/immersed_layered_contact_transient.toml > water.toml
sed -e 's/"layered"/"cut"/' -e '/^\[immersed.layers\]/,/^$/d' $C/immersed_layered_contact_transient.toml > cut.toml
target/release/foehn flow water.toml --out output/water
target/release/foehn flow cut.toml --out output/cut
pip install matplotlib h5py numpy
python3 -m tools.plot.immersed_layers heat_sink docs/figures/gallery output/sink_lay output/sink_cut
python3 -m tools.plot.immersed_layers contact docs/figures/gallery output/both output/water output/cut
```

Recipe: [643](../recipes/immersed.md#immersed-layers-solid). Case files:
`immersed_layered_heat_sink_cht.toml`,
`immersed_layered_contact_transient.toml`,
`immersed_layered_cylinder_cht.toml` in `examples/cases/flow/`. The heat sink
surface comes from `examples/meshes/finned_heat_sink_surface.py`.

---

<a id="graded-box"></a>
## 656. A cylinder on a graded box mesh: fine cells only where the body is

<img src="../figures/gallery/immersed_graded.png" alt="Two panels. Left: the speed around a grey cylinder in a channel, blue in the wake and red beside the cylinder, the cells outlined: small square cells around the cylinder that grow towards the walls, the inlet and the outlet. Right: the lift coefficient against the number of cells on a log axis: blue points for uniform meshes rise from 0.0078 to 0.0106, a red square for the graded mesh at about 41 000 cells lies inside the grey reference band." width="1400" height="480">

Cut cells resolve a body only as well as the cells it crosses; a box mesh
fine enough everywhere wastes cells far from the body.
`[mesh.generate.segments]` makes the box mesh fine at the body from the
start and lets the cells grow away from it. This is the second way beside
`[immersed.refine]` ([gallery 361](#refine)): every cell has one neighbour
across each face, and no face lies between two levels.

**The cylinder at Re 20** (`immersed_graded_cylinder_re20.toml`): the
Schäfer–Turek channel of [gallery 313](#cut-cylinder) with square cells of
2.5 mm (D/40) within 0.08 m of the cylinder, growing to 8 mm at the inlet,
5 mm at the walls and 30 mm at the outlet.

| Mesh | Cells | C_D | C_L | Δp (Pa) |
|---|---|---|---|---|
| uniform box, h = D/10, cut | 8 944 | 5.554 | 0.0078 | 0.1140 |
| uniform box, h = D/40, cut | 143 088 | 5.595 | 0.0106 | 0.1171 |
| graded box, D/40 at the cylinder | 41 398 | 5.594 | 0.01046 | 0.1171 |
| reference range | | 5.57 – 5.59 | 0.0104 – 0.0110 | 0.1172 – 0.1176 |

The graded mesh gives the values of the uniform D/40 mesh with less than a
third of its cells (2 472 SIMPLEC iterations instead of more than 4 000).

**What it costs.** The fine rows and columns of a box mesh run through the
whole domain. Split cells ([gallery 361](#refine)) or a KoflCraft mesh with a
size source are fine only around the body and need fewer cells.

Reproduce (three and a half minutes on 2 cores):

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/immersed_graded_cylinder_re20.toml --out output/graded_cyl
pip install matplotlib h5py numpy
python3 -m tools.plot.immersed_graded docs/figures/gallery output/graded_cyl
```

Recipe: [656](../recipes/immersed.md#graded-box). Case file:
`examples/cases/flow/immersed_graded_cylinder_re20.toml`. Test:
`graded_cylinder_reaches_the_reference` in
`crates/foehncraft-flow/tests/immersed.rs`.

---

<a id="topology-filters"></a>
## 392a. Topology filters, and a bend around an obstacle (step 30, T1a)

<img src="../figures/gallery/topology_filters.png" alt="Three panels. Left and middle: the unit-square pipe bend designed with the plain density field and with the Helmholtz filter, projection and continuation; both show a smooth blue fluid channel from the upper left to the lower right in a magenta solid, with a black surface outline. Right: the objective falls in steps at each of four continuation stages, the grey level falls with it." width="1500" height="480">

The three-field scheme of Wang, Lazarov and Sigmund (2011): design γ, Helmholtz filter (length scale `filter_radius`), smoothed Heaviside projection (`projection_beta`, `projection_threshold`), and the projected density is the Brinkman sink. `[[immersed.topology.stage]]` tables raise β and lower the interpolation q in steps, so the search starts convex and grey and ends sharp. On the easy Stokes bend of 291 both give almost the same design (Φ 0.369 W against 0.374 W); the filter fixes the length scale of the design and makes it independent of the mesh, which this one case does not show yet.

<img src="../figures/gallery/topology_obstacle.png" alt="Two panels. Left: the design of a pipe bend with a fixed circular obstacle (white dashed outline) in the lower left; the blue fluid channel runs from the upper left, hugs the obstacle and ends at the lower right. Right: the speed in the channel, highest in the middle, with black streamlines that bend around the obstacle." width="1650" height="780">

`immersed_topology_bend_obstacle.toml` puts a fixed solid cylinder (`[[immersed.body]]`) on the straight line from inlet to outlet: the channel goes around it (Φ 0.336 W, 150 updates, about 30 s, fluid fraction 0.30). The flow is Stokes flow (`convection = false`): the gradient is exact there. At higher Re inertia changes the optimum, so the extracted shape has to be re-checked with the full solver (D390).

```sh
target/release/foehn flow examples/cases/flow/immersed_topology_bend.toml --out output/bend
target/release/foehn flow examples/cases/flow/immersed_topology_bend_helmholtz.toml --out output/helm
target/release/foehn flow examples/cases/flow/immersed_topology_bend_obstacle.toml --out output/obstacle
pip install matplotlib h5py numpy
python3 -m tools.plot.topology_filters docs/figures/gallery/topology_filters.png output/bend output/helm
python3 -m tools.plot.topology_obstacle docs/figures/gallery/topology_obstacle.png output/obstacle
```

Recipe: [392a](../recipes/immersed.md#topology-filters-recipe). Case files: `immersed_topology_bend_helmholtz.toml`, `immersed_topology_bend_obstacle.toml`. Gaps: the filter is a serial host CG, no filter benchmark yet, the continuation table is fixed.

---

<a id="topology-mma"></a>
## 392b. Topology search with MMA (step 30, T1b)

<img src="../figures/gallery/topology_mma.png" alt="Three panels. Left and middle: the unit-square pipe bend designed with MMA; a blue fluid channel from the upper left to the lower right in a magenta solid with a black surface outline, the middle one slimmer. Right: the objective over 150 design updates for the optimality criteria and MMA lying on top of each other and falling in steps, and for the volume problem settling at the dotted 0.6 W limit." width="1500" height="480">

The new crate `foehncraft-opt` holds the method of moving asymptotes (MMA, Svanberg 1987) and its globally convergent variant (GCMMA, Svanberg 2002), written from the papers. `optimiser = "mma"` in `[immersed.topology]` replaces the optimality criteria: the functions are scaled to order one, the step is one convex subproblem solved through its dual, and `move_limit` bounds the change of γ per update.

On the bend of 392a (least power at a fluid fraction of 0.25) MMA agrees with the optimality criteria: Φ 0.373 W against 0.374 W. The optimality criteria have one constraint, the volume; MMA takes any. `immersed_topology_bend_min_volume.toml` turns the problem around: `objective = "volume"` minimises the fluid volume with Φ ≤ `power_limit` (0.6 W). For Stokes flow at a fixed flow rate Φ = Δp·Q, so this is the smallest channel for a given pressure drop. The search ends at Φ = 0.600 W with a fluid fraction of 0.203 (150 updates, about 15 s each).

The optimiser is checked on analytic problems in `crates/foehncraft-opt`: Svanberg's cantilever beam (f = 1.33996 at x = 6.016, 5.309, 4.494, 3.502, 2.153; MMA on the box [1, 10], GCMMA also on [0.01, 100]), a problem with two active constraints and known multipliers, an unconstrained problem and an infeasible start.

```sh
target/release/foehn flow examples/cases/flow/immersed_topology_bend_mma.toml --out output/mma
target/release/foehn flow examples/cases/flow/immersed_topology_bend_min_volume.toml --out output/vol
python3 -m tools.plot.topology_mma docs/figures/gallery/topology_mma.png output/helm output/mma output/vol
cargo test -p foehncraft-opt --release
```

Recipe: [392b](../recipes/immersed.md#topology-mma-recipe). Case files: `immersed_topology_bend_mma.toml`, `immersed_topology_bend_min_volume.toml`. Gaps: inside the search only MMA runs (GCMMA needs extra flow solves per design and is in the generic `solve` driver only); one volume or power constraint so far; the dual of several constraints is solved by projected gradient, not a Newton method.

---

<a id="topology-extrusion"></a>
## 392c. Topology search of an extruded part (step 30, T1c)

<img src="../figures/gallery/topology_extrusion.png" alt="Six panels in two rows, each a top view of the unit square. Top row, the extrusion along z: the design in the layer at the wall and in the middle layer is the same blue channel from the upper left to the lower right in a magenta solid, and the map of the spread along z is blue (zero) everywhere. Bottom row, the freeform design: the two layers differ slightly at the edge of the channel, and the spread map shows values up to 0.6 along both channel edges." width="1950" height="1260">

An aluminium profile is the same in every cross-section. `extrusion_axis = "z"` makes the part an extrusion along that axis (D392): the cells of the design region are grouped into columns along the axis, every column has one design variable, and the sensitivity of a column is the sum over its cells. The filtered field is averaged over each column (volume-weighted), so the design is constant along the axis exactly, not only to a tolerance; the filter and the projection act on the cross-section.

`immersed_topology_bend_extruded.toml` is the bend as a 3D duct between two walls (30 × 30 × 6 cells, Stokes flow) designed as an extrusion; `immersed_topology_bend_3d.toml` is the same case without the constraint. The extrusion has a spread of 0 along z in every column; the freeform design differs by up to 0.6 between the layers. The constraint costs power: Φ 4.625 W against 4.484 W (3 %). Both runs take about 22 s.

```sh
target/release/foehn flow examples/cases/flow/immersed_topology_bend_extruded.toml --out output/ext
target/release/foehn flow examples/cases/flow/immersed_topology_bend_3d.toml --out output/free
python3 -m tools.plot.topology_extrusion docs/figures/gallery/topology_extrusion.png output/ext output/free
```

Recipe: [392c](../recipes/immersed.md#topology-extrusion-recipe). Case files: `immersed_topology_bend_extruded.toml`, `immersed_topology_bend_3d.toml`. Gaps: the columns come from the centroids in the plane (a mesh that is not an extrusion along the axis has columns of different cell counts, handled by the volume weights); the surface `topology.stl` is the 3D iso-surface, not a 2D profile; fitting primitives to the cross-section is stage T4c.
