- **Rotating zones and blade sectors for the two-fluid model (step 36, part of CV5).**
  `[[mrf]]` works with `[two_fluid]`: every phase has its own flux relative to
  the turning zone and its own Coriolis force, and the added mass takes the
  acceleration of the turning frame into account. Turned periodic pairs
  (`rotation_angle`) also run in time, with k-ω SST, in rotating zones and
  with the two-fluid model, so a pump or a propeller needs the mesh of one
  blade passage. Checked against the drift of bubbles in turning water and
  against the whole ring. New study: air in a stirred vessel with three
  blades.
