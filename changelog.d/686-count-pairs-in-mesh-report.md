- **The mesh report judges several faces between two cells as one face.**
  Two cells may share several faces, for example the pieces of a bent side of
  a layer cell. The solver takes them as one face with the sum of their area
  vectors. The mesh report now does so too: non-orthogonality, skewness and
  the test for inverted faces are those of the whole face, and it counts
  once. Before, a mesh could be called invalid for one small piece that looks
  back, although the solver runs on it. The solver itself does not change.
