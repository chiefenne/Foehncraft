- **A few skewed faces no longer change the whole flow (D609).** The
  automatic mesh remediation limited the velocities in every cell when a
  mesh had a few faces with a skewness above 0.9. On polyhedra that lowered
  the pressure drop of the quick start junction by up to 10 % and moved its
  temperatures by up to 4 K, on fine meshes too. The limiter now acts near
  those faces only; tetrahedra, pyramids and prisms run as before. The log
  names the number of limited cells. The quick start has new numbers and
  pictures: 314 to 320 Pa on all its meshes.
