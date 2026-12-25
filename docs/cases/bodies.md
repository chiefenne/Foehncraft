# Bodies moved by forces (`examples/cases/body/`)

Part of the [Case catalogue](../cases.md): bodies with one degree of freedom (a plate that lifts along an axis, a flap that turns about a hinge) on a spring law, run without flow by `foehn body run` (tool `body.run`); `foehn body spring-curve` (tool `body.springcurve`) prints a body's spring law (relief valve stage RV1, the core of MS2 of the [moving solids plan](../assessments/moving-solids-reed-valves-plan.md), D288). From RV2 on the same `[[bodies]]` keys go into a flow case and the flow adds its force ([a body in a flow case](#body-in-a-flow-case)).

| Case | What it is | Discussed in |
|---|---|---|
| `relief_plate_pop_off.toml` | a 4 kg relief plate, 15 kN preload, under a pressure ramp: lift-off at exactly P/(r A) = 30 ms, then the exact lift until the conical spring touches | [gallery 417](../gallery/moving-solids.md#relief-valve-body) |
| `relief_plate_pulse.toml` | the same plate under a 6 bar pressure pulse with damper and guide friction: pop-off, conical spring, stop impacts, reseating; the closed work ledger | [gallery 417](../gallery/moving-solids.md#relief-valve-body), [recipe 417](../recipes/moving-solids.md#relief-valve-body) |
| `spring_library.toml` | every element type in one law: a soft and a hard spring in series (the soft one goes solid), a progressive spring, a monotone cubic table with a gap, a cubic expression | [gallery 417](../gallery/moving-solids.md#relief-valve-body), [recipe 417](../recipes/moving-solids.md#relief-valve-body) |

<a id="body-case-file-keys"></a>
## Body case-file keys

SI units. For a hinged body (`motion = "rotation"`) lifts are angles
(rad), forces moments (N·m) and stiffnesses N·m/rad. Expressions (D53) use
`x` (the lift from the seat), `v` (the velocity), `t` (the time) and the
case's `[constants]` and `[tables]`.

| Key | Meaning |
|---|---|
| `[run] name` | name of the case (default: the file name) |
| `[run] end_time`, `step` | end time and the outer step (s); the body sub-steps inside each step |
| `[run] output_every` | a CSV row every so many steps (default 1) |
| `[[bodies]] name` | name of the body; its history is `<name>.csv` |
| `[[bodies]] boundary` | the wall boundary that moves with the body (used by a flow case, RV2) |
| `[[bodies]] motion` | `translation` (default) or `rotation` |
| `[[bodies]] axis` | direction of opening (default `[0, 1, 0]`), or the hinge axis (the angle opens right-handed about it) |
| `[[bodies]] mass` | mass (kg; per metre depth in 2D); for a rotating body the mass of the gravity moment |
| `[[bodies]] inertia`, `hinge`, `center_of_mass` | rotation: moment of inertia about the hinge, a point on the hinge, the centre of mass at the seat |
| `[[bodies]] lift` | `[seat, stop]` |
| `[[bodies]] restitution`, `stop_restitution` | restitution coefficients of the impacts on the seat and on the stop (0 to 1; default 0, the stop takes the seat's) |
| `[[bodies]] latch_lift` | once the body passes this lift it stays at or above it (a catch; impact on it with restitution 0) |
| `[[bodies]] gravity` | gravity vector (default none) |
| `[[bodies]] max_step` | largest sub-step (default: 100 per period of the stiffest part of the spring law, and half of m/c) |
| `[[bodies]] start` | `{ lift, velocity }` (default: at rest on the seat) |
| `[bodies.load] force` | a force (number or expression of x, v, t) |
| `[bodies.load] pressure`, `area`, `arm` | a pressure difference (expression) on an area; on a rotating body times the lever `arm` |
| `[[bodies.springs]] name`, `type` | a named element: `linear`, `progressive`, `conical`, `table`, `expression`, `damper` or `friction` |
| `gap`, `block` | elastic elements: the lift after which the element touches (body's parallel law only), the deflection at which it is solid (a hard stop) |
| `linear`: `k`, `preload` or `free_length` + `installed_length`, `solid_length` | F = P + k s; P = k (free − installed); block = installed − solid |
| `progressive`: `rates`, `knees`, `preload` | piecewise linear: `rates[i]` up to `knees[i]` (one rate more than knees) |
| `conical`: `wire`, `diameters`, `coils`, `shear_modulus`, `pitch_gap` or `free_length` + `solid_length`, `installed` | analytic conical spring: wire diameter, the mean coil diameters at the two ends, active coils, G, the clearance per coil, the deflection when installed; its coils close from the large end on, solid at `coils * pitch_gap` |
| `table`: `deflection`, `force`, `interpolation` | measured points; the force must not decrease; `linear` (default) or `monotone-cubic`, linear beyond the ends |
| `expression`: `force` | F(x, v, t) |
| `damper`: `damping` | F = c v |
| `friction`: `force` | Coulomb friction force; the body sticks while the other forces stay below it, on the seat too |
| `mass`, `mass_share` | elastic elements: the spring's own mass (kg; per metre depth in 2D) and the share of it that moves with the body (0 to 1; default 1/3 by Rayleigh's method for coils that deflect evenly; a `conical` spring computes its own share from its coils, about 0.42 for a 2:1 cone on its large end). The body is accelerated by `mass` plus the moving shares, and half of the springs' weight rests on it under `gravity` (a real mass-spring-damper, RV4). Not for elements with a `gap` (they are not attached until they touch), not inside a series stack, not on a hinged body |
| `[bodies.spring_law]` | `parallel = [...]` or `series = [...]` of element names and nested lists; default all elements in parallel; a series stack holds elastic elements only |

Errors are `BOD001` with the key named (`foehn diag codes`).

<a id="body-in-a-flow-case"></a>
## A body in a flow case (RV2)

The same `[[bodies]]` keys go into a flow case; the flow adds the force of
the gas on the faces of the body's `boundary` (the pressure relative to
the operating pressure and the shear) to its load, and the body moves the
mesh. The flow case `flow/relief_valve_cold_blowdown.toml` is listed in
the [flow catalogue](flow.md#deforming-meshes)
([gallery 419](../gallery/moving-solids.md#relief-valve-flow),
[recipe 419](../recipes/moving-solids.md#relief-valve-flow)).

| Key | Meaning |
|---|---|
| `[[bodies]] boundary` | the wall of the mesh that is the body (must be a wall of the case); the mesh file holds the body on its seat |
| `[mesh_motion] body` | the name of the body that moves the mesh (one body that translates, in this version) |
| `[mesh_motion] morphing` | how the nodes between the body and the fixed boundaries follow it: `harmonic` (default, Laplace equation on the mesh edges), `distance` (smoothstep of the distances to the fixed boundaries and the body), `idw` (inverse distance weighting) or `column` (stage RV8: for a plate that lifts off a flat seat; every column of cells along the axis takes the lift evenly, so the lift can be nearly as large as the space above the body) |
| `[mesh_motion] rigid` | nodes this close to the body (m), and closer to it than to a fixed boundary, move with it (default 0) |
| `[[mesh_motion.pin]] lower`, `upper` | a box (m) in the mesh-file coordinates: the nodes in it never move (morphing weight 0, fixed for the rigid zone). A box across the vent plane makes thin gap layers stretch evenly over the vent too; several boxes allowed |
| `[mesh_motion] grid` | `morph` (default): the mesh of the case morphs (`morphing`, `rigid`, `pin`); `block`: the mesh is the block grid of `[mesh.block]` ([meshes](meshes.md#mesh-case-file-keys)), one topology for the whole run, no remeshing: every step the nodes follow the transfinite interpolation (TFI) of the topology from the last smoothed grid, and the variational smoother (Garanzha et al. 2021, KoflCraft's crate `block-smoother`) runs again every `smooth_lift` of lift, or at once when a cell corner of the moved grid has a sine below 0.05 |
| `[mesh_motion] smooth_lift` | lift (m) between two smoothings of the block grid, default 5e-4; 0: at every change of the lift |
| `[mesh_motion] slide` | the nodes of the roof's top, the vent's side walls and the plate's underside slide along those walls (default `true`); the walls keep their physical velocity, the seal lines stay where the TFI puts them |
| `[[mesh_motion.seal]] lower`, `upper` | a box (m): the interior faces with their centroid in it are walls while the body sits on its seat (not latched); several boxes make the seal |

The nodes of every boundary but the body and the symmetry-like planes
(symmetry, slip walls, wedges) hold still; those of the symmetry-like
planes along the axis slide. Errors are `MOV010` (more than one body, a
body that turns, a boundary that is not a wall, a seal box with no face,
several ranks, a body lighter than the fluid it moves, a block grid
motion without `[mesh.block]` or with morphing keys); a GPU backend runs
the flow on the device and keeps the body, the mesh motion and the
geometry on the host (stage RV2g, [recipe 430](../recipes/moving-solids.md#relief-valve-gpu)); `MOV011` warns
when the added mass of the fluid is more than a third of the body;
`MOV002` stops a block grid that folds even after the smoother. The
closed seal is out of both pressure gradients, least squares and Gauss
(the cell-quality remediation switches to Gauss on skewed faces).
