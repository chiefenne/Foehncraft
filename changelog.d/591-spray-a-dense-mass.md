- **Fixed: `spray_a_dense.toml` closes its gas mass.** The case did three
  outer iterations per time step and ended with a failed mass check (3.5·10⁻⁴
  of the largest boundary flow). With `outer_iterations = 12` the account
  closes to 10⁻⁸ and the liquid lengths of gallery 527 become 2 to 3 % longer
  (9.1 and 8.6 mm at 0.1 ms).
