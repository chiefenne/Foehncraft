- **Wall slip of pastes and melts (D685, step 41).** `[boundary.<name>.slip]`
  lets a thick liquid slide along a wall against a friction: `friction` for
  τ = β s, `consistency` and `index` for τ = k sᵐ; on moving and turning walls
  and beside a gas too, with the heat of the friction. Checked on the exact
  slit profile (second order, three laws), sliding Couette flow and its heat,
  the torque between sliding cylinders and the force of a press (3 % on
  average). New check `tools/check/paste_slip.py`, cases
  `paste_slit_slip.toml`, `paste_press_slip.toml` and
  `taylor_couette_slip.toml`, gallery and recipe 685, codes `SLP001` and
  `SLP002`.
