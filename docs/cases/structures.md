# Elastic structures in a flow (`[[structures]]`)

Part of the [Case catalogue](../cases.md): a wall of the flow that is the
surface of an elastic structure (a reed valve, a flap, a flexible wall).
The flow loads the structure, the structure moves the wall and the mesh,
and both agree at the end of every time step (stage MS6 of the
[moving solids plan](../assessments/moving-solids-reed-valves-plan.md),
L53, D289 to D291).

| Case | What it is | Discussed in |
|---|---|---|
| `flow/fsi_liquid_beam.toml` with `structure/liquid_beam.toml` | the elastic bottom of a liquid layer, 40 × 20 cells: the liquid adds 29 times the mass of the strip; exact solution | [gallery 529](../gallery/moving-solids.md#structure-coupling), [recipe 529](../recipes/moving-solids.md#structure-coupling) |
| `flow/fsi_flag.toml` with `structure/fsi_flag.toml` | the elastic flag behind a cylinder, FSI1 of Turek and Hron 2006, 6 662 cells | [gallery 529](../gallery/moving-solids.md#structure-coupling), [recipe 529](../recipes/moving-solids.md#structure-coupling) |
| `flow/fsi_reed_valve.toml` with `structure/fsi_reed_valve.toml` | a steel reed over a port in water, opened by a pressure pulse against a stop and closed again, 9 730 cells | [gallery 529](../gallery/moving-solids.md#structure-coupling), [recipe 529](../recipes/moving-solids.md#structure-coupling) |

## Two files

The structure has its own case file, the same one that
`foehn call structure.run` reads ([structural cases](structure.md)):
geometry, material, supports, clamps, contacts (a seat and a stop), own
loads and named points. The flow case names that file and the walls that
are its surface:

```toml
[mesh_motion]
structure = "reed"

[[structures]]
name = "reed"
case = "../structure/fsi_reed_valve.toml"
boundaries = ["reed"]
width = 1.0

[structures.coupling]
tolerance = 1e-4
```

Beams, shells and solids work. A beam or a shell has no thickness in its
own mesh; the wall of the flow does, and its nodes are carried by the
nearest section of the beam or shell, turned with it. The `[analysis]` and
`[transient]` tables of the structural file are not used: the flow sets
the time step.

## Keys

| Key | Meaning |
|---|---|
| `[mesh_motion] structure` | the `[[structures]]` entry that the mesh follows (one in this version) |
| `[mesh_motion] morphing` | how the nodes between the structure and the other boundaries follow: `harmonic` (default), `distance` or `idw`, as for a [body](bodies.md#body-in-a-flow-case) |
| `[mesh_motion] stiffness` | with `harmonic`: the exponent n of the stiffness (d + d₀)⁻ⁿ of the mesh, d the width of the room there: the distance from the structure plus that from the nearest boundary that stays (default 3). The cells at a tip move with it, the large cells far away deform, and the layers of a closing gap share the squeeze evenly. 0 gives the same stiffness everywhere |
| `[mesh_motion] rigid`, `[[mesh_motion.pin]]` | nodes this close to the structure move with it; boxes of nodes that never move |
| `[[structures]] name`, `case` | its name, and the structural case file relative to the flow case |
| `[[structures]] boundaries` | the walls of the flow mesh that are its surface. A node shared with another wall (the clamped end) holds still |
| `[[structures]] width` | 2D flow: the width that the structural file models (m); the force of the flow is scaled from the thickness of the mesh to it. Needed for beams, and for a mesh file with one layer of cells |
| `[[structures]] reach` | the largest distance of a wall node from the structure's axis, mid-surface or face (m); default: its thickness, or a hundredth of the size of a solid |
| `[[structures]] release` | the structure is held until this time (s), so that the flow develops first |
| `[[structures]] mode` | `dynamic` (default, with inertia) or `static` (the static deflection in every step, for a steady answer) |
| `[[structures]] rho_infinity` | numerical damping of the structure's time scheme (generalised-α): 1 none, 0 the most; default 0.8 |
| `[structures.coupling] method` | `iqn-ils` (default, interface quasi-Newton), `aitken` or `constant` |
| `[structures.coupling] tolerance`, `tolerance_absolute` | the step has converged when two passes differ by less than this part of the displacement of the step (default 10⁻⁴), or by less than this length |
| `[structures.coupling] max_iterations` | the largest number of passes per step, default 30. 1 couples explicitly, which a liquid makes unstable whatever the time step |
| `[structures.coupling] relaxation`, `reuse`, `filter` | the factor of the first correction (0.5); `iqn-ils`: earlier steps whose passes are used (4) and the least new information of a pass (0.01) |

Set `[solver] outer_iterations` to 2 or 3. One flow correction per step
leaves the pressure on the moving walls a little behind the motion: on the
elastic bottom the error is then 9 % of the amplitude instead of 0.6 %.

## Contact in a liquid

A pass moves the structure under the force of a flow whose wall is
somewhere else. A light reed in a liquid then goes many times too far, and
at a seat it hits nodes that it never reaches. In steps with a contact the
structure is therefore solved together with what the earlier passes have
shown of the flow's answer to the motion, mostly the added mass; the end of
the step is the same. It needs no key and comes with `iqn-ils` and
`[[contacts]]` in the structural file.

## Output

`structure_<name>.csv` has one row per step: the passes and the last
difference, the force of the flow, the displacement of the named points,
the force of each contact, and the energy book of the structure (work of
the flow, of its own loads and of the contacts, kinetic and strain energy,
damped energy, and the numerical damping of the time scheme).
`result.json` has the block `transient.mesh_motion.structure`. The restart
file carries the structure and the memory of the coupling; a continued run
is the unbroken one bit for bit.

## Messages

| Code | Meaning |
|---|---|
| `MOV012` | the settings cannot be used: a wall without a structure near it, a boundary that is not a wall, no `width` for a beam, or a model that cannot repeat a time step |
| `MOV013` | the coupling diverges in a step; the message says what to change |
| `MOV014` | a warning: some steps stopped at `max_iterations` before the tolerance |

A mesh that folds is `MOV002` with the place and the time: raise
`stiffness`, or give the mesh more room around the tip.

## Limits

- Displacements and rotations of the structure are small (linear
  structural solver). Large rotations, such as FSI2 and FSI3 of Turek and
  Hron, are stage MS9.
- One structure, one rank. The GPU path is not checked.
- The density must not follow the pressure or the temperature; choked gas
  valves are stage MS8. Free surfaces, two-fluid models, sprays, fog,
  chemistry, circuits and synthetic inflow are refused.
- A closed reed keeps a thin open gap in the mesh. Faces that seal it, as
  the relief valve has, are not available for a structure yet.
