# Pours (`examples/cases/pour/`)

One file says what is poured, out of which nozzles and onto which surface,
and two solvers can run it: particles without a mesh
([`sph.run`](sph.md)) and the volume of fluid on a mesh
([`foehn flow`](flow.md)). Both runs are measured in the same way
([step 42](../requirements/step42-pouring.md), stage PO1).

| File | What | Solvers | See |
|---|---|---|---|
| `syrup_slot.toml` | a slot of 10 mm pours a syrup of 5 Pa s onto a plate (2D, 0.5 mm): fine enough to compare the solvers | 2 700 particles; 14 400 cells | [gallery 670](../gallery/particles.md#pour-both-solvers) |
| `syrup_two_nozzles.toml` | two round nozzles pour 54 g of the same syrup onto a plate (3D, 2 mm) | 5 300 particles; 41 400 cells | [gallery 670](../gallery/particles.md#pour-both-solvers) |
| `honey_pool.toml` | honey of 5 Pa s, fed at a constant rate out of a slot, spreads as a thin pool (2D, 1 mm), against the exact pool of Huppert (1982) | 2 800 particles at the end; 10 200 cells | [gallery 679](../gallery/particles.md#pour-honey-paste) |
| `paste_pool.toml` | cement paste with a yield stress of 15.3 Pa out of a slot, until it lies still (2D, 1 mm), against the exact shape at rest | 800 particles at the end; 7 740 cells | [gallery 679](../gallery/particles.md#pour-honey-paste) |
| `honey_hills.toml` | a nozzle on a path pours honey over two hills (3D, 3.3 mm); `two_hills.stl` is the surface, made by `tools/mesh/pour_hills_stl.py` | 1 900 particles at the end; 68 000 cells | [gallery 679](../gallery/particles.md#pour-honey-paste) |

Tools ([list](../tools.md)):

| Tool | What it does |
|---|---|
| `pour.plan` | writes the case of each solver, `particles.toml` and `vof.toml`, and runs nothing |
| `pour.run` | writes the cases, runs them one after the other and writes the report |
| `pour.report` | measures runs that are there again |

```sh
foehn call pour.run --input examples/cases/tools/pour_syrup_two_nozzles.json
```

The output folder holds `particles.toml` and `vof.toml` (cases you can also
run or change by hand), the runs in `particles/` and `vof/`, and the report
as `pour.json` and `pour.csv`.

## Keys of a pour file

| Key | Meaning |
|---|---|
| `pour_format` | `"pour-0.1"` |
| `[pour]` | `dimension` 2 or 3 (default 3; in 2D y points up, and masses and forces are per metre); `resolution`: spacing of the particles and width of the cells (m); `region`: lower and upper corner of the space of the run (m), liquid that leaves it is counted; `gravity` (default 9.81 m/s² down); `end` (s); `report_every` (s, default a twentieth of `end`); `solvers`: `["particles"]` (default), `["vof"]` or both |
| `[materials.<name>]` | `density` (kg/m³); `viscosity` (Pa s) or `rheology`, a [flow law](sph.md#particle-case-file-keys) for both solvers (yield stress, thinning); `surface_tension` (N/m, default 0) |
| `[[nozzle]]` | the keys of a [particle case](sph.md#particle-case-file-keys): `name`, `shape`, `diameter` or `length` and `width`, `position` or `path`, `direction`, `along`, `array`, `flow`; `fluid` names the material and may be left out when there is only one |
| `[target]` | what the liquid lands on, a shape of a particle case: `box` with `lower` and `upper`, `sphere`, `cylinder`, or `surface` with the file of a closed surface |
| `[air]` | `density` and `viscosity` of the gas, volume of fluid only (default 1.2 kg/m³, 1.8·10⁻⁵ Pa s) |
| `[native.particles]`, `[native.vof]` | keys of the case of one solver, laid over the case that this file gives, for example `[native.particles.run]` with `backend = "cuda"` |

An error in the file has the code `POUR001`
([codes](../interfaces.md)).

## What each solver makes of it

| | Particles | Volume of fluid |
|---|---|---|
| Nozzle | a plug of particles in the opening, in any place and direction, also on a path | a tube of cells that stands in the mesh ([`[[vof.nozzle]]`](../gallery/multiphase.md#vof-nozzles)), in any place and direction, also on a path; at least four cells across |
| Liquids | several | one |
| Target | walls of particles | a `box` that carries the whole region is the floor of the mesh; any other shape is cut out of it (`[immersed]`) |
| Mass | the integral of the flow to one layer | a source behind the opening gives the flow, so the volume is exact on any mesh |
| Sides of the region | liquid that leaves is removed and counted | open |
| Thick liquids | an implicit viscous step, so that the time step does not fall with the viscosity | complete viscous stress at the surface (`[vof] full_stress`), 4 outer iterations |
| Air under the liquid | there is none | the target lets the air out of its cells (`[vof.venting]` with `open = true`; within 4 time steps under the weight of 5 cells of liquid) |

Liquid that lands shuts a film of air in below it. Real air drains out. On a
mesh the film is one cell thick and stays: the liquid lies on a cushion and
spreads too fast. That is why the target vents. To see the pour without it,
set `[native.vof.vof.venting]` with a very high `pressure_scale`.

What a solver cannot take is refused before anything is written.

## The report

A row of `pour.csv` holds for one solver and one time:

| Column | Meaning |
|---|---|
| `asked`, `poured`, `left` | integral of the flows of the file; liquid that came out of the nozzles; liquid that left the region (kg) |
| `volume` | liquid in the region (m³) |
| `area`, `radius` | covered area of the target, and the radius of a circle of that area (m², m) |
| `x_min` to `y_max` | extent of the covered area (m) |
| `height`, `mean_height` | greatest and mean thickness of the liquid on the target (m) |
| `load` | force of the liquid on the target, down, mean since the row before (N) |

For both solvers the liquid is spread over columns as wide as the
resolution. A column counts as covered when it holds liquid half the
resolution thick and some of it lies on the target, so the radius is good to
about half the resolution. Streams below a nozzle do not count for the
height.
