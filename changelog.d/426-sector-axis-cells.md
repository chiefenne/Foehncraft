- **Turned periodic pairs: sectors that reach their axis (D29).** A cell
  may be its own neighbour across a turned pair (the wedge cell at the
  axis of a sector; KoflCraft's blocked sectors always have one), where
  the pairing refused it with BC030 "a cell touches both sides". The
  three velocity components of a mesh with turned pairs are now solved in
  one system, so that the turned neighbour velocity couples in the matrix:
  with the turn as a deferred source the iteration diverged near the axis,
  where the coefficients across the angle outweigh those along the radius.
  The velocity limiter takes the turned neighbour velocity, and the
  bounded face velocity uses one limiter for the three components on a
  turned face, so the two faces of a pair carry equal and opposite fluxes
  (with the automatic mesh remediation the run stalled before). A turning
  drum as a 45° sector to the axis (`rotating_drum_sector`) converges at
  order 2.57 and 2.06; the Taylor–Couette sector of #425 gives the same
  numbers as before. Check: `python3 tools/check/rotated_periodic.py`.
  Gallery 426, recipe 426.
