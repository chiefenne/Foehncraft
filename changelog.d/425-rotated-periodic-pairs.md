- **Turned periodic pairs: one sector of a part that repeats round an
  axis (D29).** `[boundary.<name>] type = "periodic"` takes
  `rotation_angle` (degrees, right-handed), `rotation_axis` (default z)
  and `rotation_origin` (a point on the axis) on one side of the pair: the
  partner is that side turned. The faces are matched face for face after
  the turn, and the face kernels see the neighbour across the pair turned
  into the frame of the face: its velocity, velocity gradient, pressure
  gradient and scalar gradients, in the momentum fluxes, the Rhie–Chow
  flux, the least-squares gradients and the scalar fluxes; the velocity
  couples per component in the matrix with the turned rest deferred.
  Laminar Taylor–Couette flow in a 45° sector (`taylor_couette_sector`)
  converges at order 2.30 and 2.22, a passive scalar at 2.00 and 2.00;
  with the turn switched off the velocity error stalls at 9 to 12 %. Steady
  laminar incompressible flow and passive scalars on the CPU; turbulence
  models, transient runs, energy, rotating zones, ranks and the GPU
  backends are refused with BC030 by name, and a turned pair takes no
  driving. The keys are the ones KoflCraft's case skeleton writes for the
  cut faces of a sector. Check: `python3 tools/check/rotated_periodic.py`.
  Gallery 425, recipe 425.
