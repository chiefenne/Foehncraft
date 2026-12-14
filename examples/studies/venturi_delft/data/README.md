# Cavitating venturi of TU Delft: measured void profiles

`jahangir2019_void.csv` holds the time-averaged void fraction in the
diverging part of the cavitating venturi of Jahangir et al. (2019),
measured with X-ray computed tomography: radial profiles at six stations
downstream of the throat, for two cavitation numbers.

The venturi is axisymmetric: inlet and outlet diameter 50 mm, throat
diameter 16.67 mm (area ratio 1:9), converging part 2 × 18°, diverging
part 2 × 8°. The local radius of the diverging part is
R(x) = 50/6 mm + sin(8°) x, with x from the throat; the stations are
given as x/L with L = 93 mm. The cavitation number is
σ = (p_downstream − p_v) / (½ ρ u_0²) with the throat velocity u_0.

| σ | regime | throat velocity u_0 | stations x/L |
|---|---|---|---|
| 1.0 | re-entrant jet (sheet cavity) | 13.5 m/s | 0.0675, 0.1432, 0.2187, 0.2939, 0.3697, 0.4454 |
| 0.40 | bubbly shock (cloud shedding) | 13.7 m/s | 0.0864, 0.2480, 0.4090, 0.5719, 0.7348, 0.8977 |

| Column | Content |
|---|---|
| `sigma` | cavitation number σ |
| `x_over_L` | station x/L downstream of the throat |
| `r_mm` | radial position r (mm) |
| `alpha` | measured time-averaged void fraction (noise of the reconstruction gives small negative values near the axis) |

**Stations.** The readme of the data set lists the stations of the
σ = 1.0 row of the table for both files, and the column headers of both
files list those of the σ = 0.40 row. The last nonzero point of each
column lies at the wall radius R(x) of its station (within 0.1 mm): the
σ = 0.40 file holds the stations of its headers and the σ = 1.0 file
those of the readme, as in the table above. Points beyond the wall
radius (all zero) are left out.

**Source.** C. Poelma, "Data set containing void fractions in a
cavitating venturi", 4TU.ResearchData (2020),
https://doi.org/10.4121/uuid:d09a932c-15a3-476b-a0a9-0396097865b8; the
tab-separated files `alphas_re_entrant_jet_sigma_1.0.txt` and
`alphas_bubbly_shock_sigma_0.4.txt`, rewritten as one table
(2026-12-12).

**Reference.** S. Jahangir, E. C. Wagner, R. F. Mudde and C. Poelma,
"Void fraction measurements in partial cavitation regimes by X-ray
computed tomography", International Journal of Multiphase Flow 120,
2019, 103085, https://doi.org/10.1016/j.ijmultiphaseflow.2019.103085.
The geometry and the cavitation numbers are those of the paper and of
S. Jahangir, W. Hogendoorn and C. Poelma, "Dynamics of partial
cavitation in an axisymmetric converging-diverging nozzle",
International Journal of Multiphase Flow 106, 2018, pp. 34–45.

**Licence.** The data set is released under Creative Commons CC0;
it is redistributed here with this repository. Cite Jahangir et al.
(2019) when you use it.

Used by `examples/studies/venturi_delft/compare.py` (step 36, stage CV2).
