- **One pour file for two solvers (D670, step 42 stage PO1).** A file says
  which liquid comes out of which nozzles onto which surface; the tools
  `pour.plan`, `pour.run` and `pour.report` make a case for the particles and
  one for the volume of fluid, run them and measure both in the same way:
  mass, covered area, height and load. On a slot that pours a syrup of 5 Pa s
  the two solvers agree within 5 % in radius and load and within 10 % in
  height. New keys page `docs/cases/pour.md`, check `tools/check/pour.py`,
  cases `syrup_two_nozzles.toml` and `syrup_slot.toml`, gallery and recipe
  670.
- **Load on a wall that vents.** With `[vof] full_stress` the force on a wall
  has the whole viscous stress, also its normal part. Where liquid moves into
  the place of air that leaves through the wall, half of that part was
  missing (up to 9 % of the load in the slot pour).
- **Pressure at the surface of a thick liquid.** With `[vof] full_stress` the
  pressure force of the cells adds up over every face between heavy and light
  cells. Before, the pressure that balances the viscous stress across the
  surface came out several times too small: thick threads stretched too
  easily and pools at rest weighed too much. Runs without `full_stress` are
  unchanged.
