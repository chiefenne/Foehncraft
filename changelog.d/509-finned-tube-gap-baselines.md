- **Finned tube in a heated gap: the baselines of the topology
  optimisation (stage F0).** A mesh script for a bare tube, straight fins
  and a family of branched fins with the same aluminium mass, four cases
  (`flow/finned_tube_gap*.toml`) and a study over 0.1, 1 and 2 m/s without
  and with radiation, a two-tube unit and a finite row
  (`examples/studies/finned_tube_gap.py`); check
  `tools/check/finned_tube_gap.py`. Gallery and recipe 509.
- **Fix: a periodic unit driven by its mass flow with a body across the
  flow.** The drive now solves the pressure its force raises; before, the
  force pushed the flow through the walls of a rib, a tube or a fin and the
  run could diverge within ten iterations. Straight channels run as before.
- **Fix: `[[schedule]]` in a steady case with solid regions.** An entry
  stopped the run with THM010 or THM001 when a heated or cooled boundary
  belonged to a solid alone.
- **`heat.csv` lists the heated and cooled walls of a conjugate case.** One
  column `<boundary>_heat` per wall with a `[boundary.<name>.energy]` table,
  next to those of the interfaces.
