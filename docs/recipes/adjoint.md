# Adjoint: derivatives of a result

Part of the [Recipes](../recipes.md): how a monitor of a steady laminar case changes with the numbers of the case, and with a force, an obstacle or a wall flow at every point. The keys are on the [key page](../cases/flow-keys.md#adjoint) (`adjoint.*`), the example is [gallery 537](../gallery/adjoint.md#adjoint-bend).

| # | Recipe |
|---|---|
| 537 | [Get the derivatives of a pressure drop or a force](#adjoint-derivatives) |

---

<a id="adjoint-derivatives"></a>
## 537. Get the derivatives of a pressure drop or a force

**Name what you want to know.** An objective is a `[[monitor]]` of the case
(a component of a force with `.x`, `.y`, `.z`), a parameter any number of the
case file by its key:

```toml
[[monitor]]
name = "p_in"
quantity = "mass_average"
boundaries = ["inlet"]
field = "pressure"

[adjoint]
objectives = ["p_in"]
parameters = ["boundary.inlet.velocity[0]", "fluid.viscosity"]
```

Or leave the case alone and name them on the command line:

```sh
foehn adjoint examples/cases/flow/adjoint_bend.toml
foehn adjoint examples/cases/flow/adjoint_bend.toml --objective static_drop --parameter fluid.viscosity
```

A number that several keys use belongs into `[constants]`
(`constants.speed`): its derivative then counts all of them. An expression
as an objective (`expression = "p_in - p_out"`) works as in the monitors.

**Read the answer.** The table gives the derivative and its relative form
(per cent of the objective per per cent of the parameter). The directory of
the case gets `adjoint.json` with the same numbers and `adjoint.vtkhdf` for
ParaView with, for each objective:

| Field | Meaning |
|---|---|
| `adjoint_velocity_x`, `_y`, `_z`, `adjoint_speed` | change of the objective by a force of 1 N on the fluid of a cell |
| `adjoint_pressure` | change by a mass source of 1 kg/s in the cell |
| `resistance_sensitivity` | change by a resistance −σu in the cell, per σ and volume: red cells are where material hurts |
| `boundary_velocity_sensitivity_x`, `_y`, `_z` | on the boundaries: change by the velocity prescribed there, per area (blowing and suction at walls, the inlet profile) |
| `boundary_pressure_sensitivity` | on the boundaries: change by the prescribed pressure, per area |

With more than one objective the name of each comes first
(`static_drop_adjoint_speed`).

**Check it on your own case.**

```sh
foehn adjoint examples/cases/flow/adjoint_bend.toml --check
```

computes every derivative also by the tangent, by a full solve in complex
numbers and by finite differences of two full solves, prints the largest
difference and ends with exit code 2 when one is out of its tolerance. It
takes several flow solves per parameter, so use a coarse mesh and few
parameters.

**When it refuses.** ADJ001 names what the first stage does not cover
(turbulence, energy, periodic boundaries and more), ADJ002 a monitor
without a smooth derivative (`min`, `max`), ADJ003 a parameter that is not a
number or that moves the mesh, ADJ004 a flow that is not steady. A flow that
oscillates has no steady derivative: check it with `foehn flow` first.

**Memory.** `foehn call adjoint.estimate '{"case": "examples/cases/flow/adjoint_bend.toml"}'`
gives the memory before the run. `[adjoint] restart` lowers it, for more
iterations.

**From a program.** The tools `adjoint.solve`, `gradient.check` and
`adjoint.estimate` take the same input as JSON (`foehn call`, the MCP
server): see [tools.md](../tools.md#adjointsolve).

**Repeat the pictures of the gallery** (fine mesh, about two minutes):

```sh
python3 examples/meshes/bend90.py /tmp/bend90_fine.su2 --level 1
foehn adjoint examples/cases/flow/adjoint_bend.toml --set mesh.file=/tmp/bend90_fine.su2 --out output/adjoint_bend_fine
python3 -m tools.plot.adjoint_bend output/adjoint_bend_fine output/adjoint_bend_fine
```

**All checks of the feature in one command:** `python3 tools/check/adjoint.py`.
