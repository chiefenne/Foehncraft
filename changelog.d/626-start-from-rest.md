- **A run starts from rest at a high Reynolds number.** The first cells
  behind an inlet took in its momentum before any outflow was counted, and
  their velocity came out up to a hundred thousand times too large: SIMPLE and
  SIMPLEC diverged within five iterations, and the first PISO step gave
  speeds that make no sense. The net inflow of a cell is now balanced in its
  momentum equation. Runs whose fluxes are balanced give the same digits as
  before.
- **The multigrid of the pressure follows a sudden change.** When a pressure
  solve runs into its iteration limit on a hierarchy of an earlier iteration,
  the next solve sets up a new one instead of waiting for
  `solver.amg_rebuild`.
- **A diverged run keeps its good restart file.** The state just before the
  failure now goes to `last_valid_restart.h5`. Before, it replaced
  `restart.h5`, although such a state is often already useless.
  `--restart latest` never takes the new file.
- **A sliding mesh by imprinting continues from its restart files.** Such a run
  wrote none before, so a stop after days meant a new start. A continued run
  gives the same digits as one in a single piece: one or several rotors,
  laminar or turbulent, one fluid or two, on one rank or more.
- **A run whose speeds have become absurd stops.** A velocity above the speed
  of light now ends a run as diverged (`RUN014`) with its report, also when
  all values are still finite.
- **The round under-expanded jet settles better.** Whether this example passed
  its mass balance was chance. It now takes smaller steps and a more sensitive
  shock sensor. Its residuals can still jump back once in a run, which stays
  open.
