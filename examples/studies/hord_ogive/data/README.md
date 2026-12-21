# Hord's cryogenic ogive: measured cavity pressures and temperatures

`hord1973_ogive_nitrogen.csv` holds three runs of developed cavitation in
liquid nitrogen on the 0.357-inch (9.068 mm) quarter-caliber ogive, typed
from table A-3b (SI units) of

J. Hord, *Cavitation in liquid cryogens, III: Ogives*, NASA CR-2242,
National Bureau of Standards, Boulder, Colorado (1973); NASA Technical
Reports Server 19730019421, public use permitted.

The body is a cylinder with a flat face of half its diameter and a quarter
circle of radius D/4 to the cylinder; the tunnel bore at the nose is
1.160 in (9.5 % blockage) and widens behind it to 1.351 in (figures 3.10,
3.13 and 3.15 of the report; `examples/meshes/hord_ogive.py`). The five
pressure taps and the five thermocouples lie on the body surface at the
axial distances from the nose of figure 3.10.

| Column | Content |
|---|---|
| `run` | run number of the report (B, C, D: three settings of one series) |
| `cavity_cm` | visible cavity length (cm) |
| `T0_K`, `V0_m_s`, `P0_N_cm2` | free-stream temperature, velocity and static pressure at the tunnel inlet |
| `PV_N_cm2` | vapour pressure at T0 |
| `K` | cavitation number (P0 − PV)/(ρ V0²/2) |
| `station` | sensor number 1 to 5 from the nose |
| `x_p_in`, `P_N_cm2` | axial position of the pressure tap (in) and the measured wall pressure |
| `PT_N_cm2` | the vapour pressure at the measured wall temperature (the report's P,T column) |
| `x_t_in`, `T_K` | axial position of the thermocouple (in) and the measured wall temperature |

1 N/cm² = 10 kPa. Inside the cavity (stations 1 to 3 of 312D) the wall
pressure follows the vapour pressure of the local temperature, about
1.6 K below T0: the thermal delay of cavitation in a cryogen. The case
`examples/cases/flow/two_fluid_cavitation_hord_ogive.toml` runs 312D;
312B and 312C are the same case with their inlet velocity, outlet
pressure and temperature (`tools/check/two_fluid_cavitation.py --cryogens`).

`hord1973_ogive_parahydrogen.csv` holds run 349B in liquid hydrogen on the
same 0.357-inch ogive, typed from table A-4b (SI units) of the same report
(PDF pages 192 to 200; the wall pressures are on page 200). The columns are
those above. The thermal delay in hydrogen is smaller (about 0.5 K at the
nose against 1.6 K in nitrogen) although the free-stream ratio
ρ_v h_fg/(ρ_l c_l) is about the same (1.07 K against 0.97 K). The case
`examples/cases/flow/two_fluid_cavitation_hord_ogive_hydrogen.toml` runs it.
