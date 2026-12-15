- **Bodies on spring laws (relief valve stage RV1).** A rigid body with
  one degree of freedom, a plate that lifts or a flap on a hinge, moves
  between its seat and its stop under a load, gravity and a spring law
  built in the case file from named elements: linear (preload or lengths,
  block length), progressive, an analytic conical spring whose coils close
  one after another, measured tables (linear or monotone cubic),
  expressions of lift, velocity and time, viscous dampers and Coulomb
  friction that sticks, combined in series and in parallel. Impacts with
  restitution, a latch, events located inside the sub-step (the pop-off
  comes when the force passes the preload, to 10⁻¹² s), a work ledger
  that closes the kinetic energy, CSV, `result.json` and a bitwise
  restart. New tools `body.run` and `body.spring_curve` (`foehn body run`,
  `foehn body spring-curve`), diagnostic `BOD001`, case page
  `docs/cases/bodies.md`, gallery and recipe 417, check
  `tools/check/relief_valve_body.py`. The flow's force on the body comes
  with RV2.
