# Adjoint: derivatives of a result by the numbers of its case

Part of the [Example gallery](../gallery.md): the discrete adjoint of a converged steady run (L17, plan [step 27](../requirements/step27-adjoint-solver.md)): how a pressure drop, a force or any other monitor changes with inlet values, properties and constants, and with a force, an obstacle or a wall flow at every point. The first stage, the residual the adjoint differentiates, is [gallery 271](verification.md#adjoint-a0).

| # | Example | Stage | Feature |
|---|---|---|---|
| 537 | [Laminar bend: what changes the pressure drop](#adjoint-bend) | L17 A1 | `foehn adjoint`, `[adjoint] objectives`, `parameters`, `--check`, tools `adjoint.solve`, `gradient.check`, `adjoint.estimate` |

---

<a id="adjoint-bend"></a>
## 537. Laminar bend: what changes the pressure drop

<img src="../figures/gallery/adjoint_bend_fields.png" alt="Three views of a duct with a 90 degree bend, the flow entering at the lower left and leaving at the top. Left: the speed in rainbow colours with white streamlines; the flow separates from the inner wall behind the turn and leaves a long slow eddy there. Middle: the adjoint speed, the strength with which a force on the fluid moves the pressure drop, largest in a thin spot at the inner wall in the turn and in a band along the outer wall before it. Right: what an obstacle at each point does to the pressure drop, red where it raises it, darkest at the inner wall in the turn, pale blue inside the eddy, where it lowers the drop slightly" width="800" height="380">

**What it is.** A flow run answers "what is the pressure drop?". The
adjoint answers "what would change it, and by how much?", for all inputs at
once. `foehn adjoint` takes a steady laminar case, converges it, and solves
one linear system per objective. From that one solution it gives the
derivative by any number of inputs: the speed, the viscosity, an inlet
component, an outlet pressure, and three fields with one value per cell or
face.

**The case.** `examples/cases/flow/adjoint_bend.toml`: a duct of height H
with a turn of 90 degrees (inner radius 0.3 H) at Re = 400, a developed
parabola at the inlet. The flow separates from the inner wall behind the
turn (left picture). The objectives are two monitors, the static pressure
drop and the force on the walls in x. The case has 4,896 cells; the pictures
are of a mesh twice as fine (19,584 cells).

**The numbers.** On 4,896 cells the pressure drop is 0.6534 Pa. In the last
column, one per cent more of the input changes the drop by so many per cent:

| Input | dJ/dp | per cent per per cent |
|---|---|---|
| `constants.speed` | 1.1631 Pa s/m | +1.780 |
| `fluid.viscosity` | 57.34 Pa/(Pa s) | +0.220 |
| `fluid.density` | 0.5098 Pa m³/kg | +0.780 |

Pressure drop over ρU² can depend on the Reynolds number only, so the first
two of the last column must add up to 2 and the last two to 1. They do, to
eight digits: a check with an exact answer that the solver knows nothing
about.

**The fields.** The middle picture shows how strongly a force on the fluid
moves the pressure drop. The fluid is most sensitive at the inner wall in
the turn, just where it separates, and along the outer wall ahead of the
turn, from where a disturbance is carried into the bend. The right picture
turns this into a design question: an obstacle (a resistance −σu) raises the
drop where the map is red. In the eddy the map is pale blue: material there
would lower the drop a little. This map is the derivative a topology
optimisation follows from step to step.

<img src="../figures/gallery/adjoint_bend_walls.png" alt="Left: the change of the pressure drop by blowing through the inner and the outer wall over the distance along the duct; the inner wall has a peak of 70 in the middle of the bend, the outer wall 45 one duct height before it, both are positive everywhere. Right: the relative residual of the two adjoint solves over the iterations of the linear solver, falling from 1 to 1e-8 in 228 and 196 iterations" width="800" height="280">

**The walls.** Blowing through the wall raises the drop everywhere, suction
lowers it (left). Suction helps most at the inner wall in the middle of the
turn: 70 Pa s/m³ there against 26 in the straight duct far downstream. Right: the two linear solves on the fine mesh.

**How the derivatives are checked.** `--check` computes every derivative in
three more ways: the tangent (the linear system solved forward, with
products that share no code with the adjoint), the complex step (the
nonlinear equations solved in complex numbers at p + i·10⁻³⁰, which has no
subtraction error) and central differences of two full solves. Over the bend
the adjoint, the tangent and the complex step agree within 5 × 10⁻⁸ and the
finite differences within 3 × 10⁻⁹; the
[measurement note](../verification/adjoint-a1.md) has all 41 derivatives of
the four check cases.

**What it costs.** On 4,896 cells the flow takes 480 iterations and about
5 s, each adjoint 144 to 156 iterations and about 1 s on 4 threads. The number of
parameters costs almost nothing.

**What it does not cover yet.** Steady laminar flow of constant density on
one rank. Turbulence, energy, scalars, periodic boundaries, porous regions,
rotating zones and time steps are refused with ADJ001 and the reason. The
derivative by the shape of the walls is the next part of the plan (A2).

Commands: [recipe 537](../recipes/adjoint.md#adjoint-derivatives).
