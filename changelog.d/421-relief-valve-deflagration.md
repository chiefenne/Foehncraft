- **A real mass-spring-damper (relief valve plan).** An elastic spring
  element takes its own `mass` and `mass_share`: the body is accelerated
  by its mass plus the moving share of its springs (1/3 by Rayleigh for
  evenly deflecting coils; a conical spring computes its share from its
  coils, about 0.42 for a 2:1 cone on its large end), and half of the
  springs' weight rests on it under gravity. Refused, with BOD001, for a
  spring with a gap, inside a series stack and on a hinged body.
- **Hydrogen deflagrations on coarse meshes (relief valve stage RV4).**
  `[chemistry] interaction = "flame-speed"` with
  `[chemistry.deflagration]`: H2 + ½ O2 → H2O at the rate
  ρ_u S |∇c| (Y_F,u − Y_F,b) of the burning speed S, the laminar speed of
  the fresh gas (heated and compressed by the pressure rise) times the
  leading-point factor of lean hydrogen and a Darrieus–Landau wrinkling
  that grows with the flame radius, or Zimont's turbulent speed with a
  turbulence model; transient, checked on the all-speed form.
  New built-in mechanism `hydrogen-global-1` (H2, O2, H2O, N2); fields
  `burning_speed`, `reaction_progress`. Case
  `flow/hydrogen_deflagration_closed_box.toml` ends at the exact
  adiabatic isochoric complete combustion pressure
  (6.646 against 6.649 bar, `tools/plot/deflagration_vessel_exact.py`);
  its species and temperature use bounded Barth–Jespersen transport, without
  which linear upwind undershoots the fuel of the burnt gas below zero.
- **A vented hydrogen deflagration in a container (stage RV5).** Case
  `flow/hydrogen_container_relief_valve.toml`: a 2D 20 ft container
  section with 20 vol% hydrogen, a spring relief plate with its spring's
  mass, a damper and gravity on a roof vent, the flame venting to the
  open air above: lift-off at 64 ms, the 15 cm stop at 110 ms, a peak of
  96 kPa over the outside; a demonstration (hero), not validated. Gallery and
  recipe 421, check `tools/check/relief_valve_deflagration.py`.
- **Fixed: a start pressure given as an expression was dropped by the
  all-speed solver in a closed volume** (it started at the operating
  pressure), found by the closed-box check.
