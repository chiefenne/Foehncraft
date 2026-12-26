# Validation reference data: sources and attribution

The validation cases of Foehncraft compare against reference numbers from
published papers and published data sets. This page lists each source, the
quantities used, and how it is cited. **The repository holds only the numbers
that the tests and the validation pages quote, with their citation. It does
not hold the data sets themselves**, and it holds no figures, tables or prose
from the papers.

Status of each entry: **verified** means the citation (DOI or publisher page)
was found in a bibliographic search; **to verify** means the DOI, page range
or archive link still has to be checked against the paper or the archive
before the entry is used in a test.

The source code and the validation scripts are under the MIT licence (root
`LICENSE`). The reference values are factual scientific data points. If you
use them in your own work, cite the original authors and papers below, not
Foehncraft alone.

## 1. Plane channel flow, Re_τ = 395 and 590

### 1.1 DNS reference (Moser, Kim & Mansour 1999)

- Citation: R. D. Moser, J. Kim, N. N. Mansour, *Direct numerical simulation
  of turbulent channel flow up to Re_τ = 590*, Physics of Fluids 11(4),
  943–945 (1999).
- DOI: 10.1063/1.869966 (**verified**)
- Archive: the DNS data page of the authors' group,
  https://turbulence.oden.utexas.edu/MKM_1999.html (**verified**: the page
  names the friction Reynolds numbers 180, 395 and 590, cites Phys. Fluids
  11(4), page 943, and offers the statistics as a gzipped tar file and a
  browsable tree)
- Re_τ = 395 profiles: https://turbulence.oden.utexas.edu/data/MKM/chan395/profiles/
  (**verified**: the listing has chan395.flat, chan395.means,
  chan395.reystress, chan395.skew, chan395.velp and chan395.vortvar)
- Re_τ = 590 profiles: https://turbulence.oden.utexas.edu/data/MKM/chan590/profiles/
  (**verified**: the listing has chan590.flat, chan590.means, chan590.quad,
  chan590.reystress, chan590.skew, chan590.velp and chan590.vortvar). The 2015
  channel set (section 1.3) has no 395 or 590 case, so these values come from
  this archive
- Quantities used: mean streamwise velocity U⁺(y⁺); Reynolds stress
  components R₁₁⁺, R₂₂⁺, R₃₃⁺, R₁₂⁺; turbulent kinetic energy k⁺.

### 1.2 Model results of papers (not a data source)

The results of a model computed by its authors' own code (for example the
channel tables of an elliptic-blending model paper) are not reference
data (D201, rule 5 below). The numbering of 1.3 is kept.

### 1.3 Newer channel DNS set (Lee & Moser 2015)

- Citation: M. Lee, R. D. Moser, *Direct numerical simulation of turbulent
  channel flow up to Re_τ = 5200*, Journal of Fluid Mechanics 774, 395–415
  (2015).
- DOI: 10.1017/S0022112015002682 (**verified**: doi.org resolves to the
  publisher page for this article)
- Archive: the channel data page of the authors' group,
  https://turbulence.oden.utexas.edu/channel2015/ (the README asks that the
  data source be cited as above). The set has Re_τ = 180, 550, 1000, 2000 and
  5200. **It has no case at Re_τ = 395 or 590**, so the entries in section 1
  above keep their citation to Moser, Kim & Mansour (1999).
- Raw velocity fields are provided on request by the authors; statistics are
  published as text files on the archive. Nothing from the archive is copied
  into the repository. Only numbers quoted by a test or validation page, with
  this citation, may enter the repository.

## 2. Square duct (secondary flow, corner vortices)

### 2.1 Pinelli, Uhlmann, Sekimoto & Kawahara (2010)

- Citation: A. Pinelli, M. Uhlmann, A. Sekimoto, G. Kawahara, *Reynolds
  number dependence of mean flow structure in square duct turbulence*,
  Journal of Fluid Mechanics 644, 107–122 (2010).
- DOI: 10.1017/S0022112009992242 (**verified**: the publisher page carries
  this DOI, volume 644 and pages 107–122)
- Quantities used: mean streamwise velocity and the secondary velocity along
  the wall bisector and the corner diagonal, at the Reynolds numbers that
  the paper tabulates; the Re_b values to be taken from the paper (the
  abstract gives none).
- The data archive named in the draft (a KIT repository) has not been
  confirmed; it is removed until it is checked.

### 2.2 Gavrilakis (1992)

- Citation: S. Gavrilakis, *Numerical simulation of low-Reynolds-number
  turbulent flow through a straight square duct*, Journal of Fluid Mechanics
  244, 101–129 (1992).
- DOI: 10.1017/S0022112092002982 (**verified**: the publisher page carries
  this DOI, volume 244 and pages 101–129)
- Quantities used: secondary flow profiles and the wall shear distribution
  near the corners, as printed in the paper. The abstract states a bulk
  Reynolds number of 4410 (bulk velocity and hydraulic diameter); Re_τ is to
  be taken from the paper, not from this page.

## 3. Rotating channel

### 3.1 Kristoffersen & Andersson (1993)

- Citation: R. Kristoffersen, H. I. Andersson, *Direct simulations of
  low-Reynolds-number turbulent flow in a rotating channel*, Journal of Fluid
  Mechanics 256, 163–197 (1993).
- DOI: 10.1017/S0022112093002757 (**verified**, the publisher page carries
  this DOI)
- Quantities used: the asymmetric mean velocity profiles, the friction
  velocity ratio between the suction and the pressure side, and the
  Reynolds stresses across the channel, as printed in the paper for the
  rotation numbers it reports.
- The ERCOFTAC Classic Collection case is **not** used: its data carries
  CC BY-NC-SA 4.0, and it stays out of this repository. Values come from the
  paper.

### 3c. Power number and blend time correlations (to verify)

- Grenville blend time, θ₉₅ = 5.20 N_P^(−1/3) N⁻¹ (T/D)²: **to verify**
  (the source, Grenville's work on mixing times of turbulent stirred tanks,
  is quoted in the audit of 2026-11-21 as "Grenville (1992)"; no citation is
  confirmed yet).
- Measured power number of a four-blade 45° pitched-blade turbine in a
  baffled tank, about 1.2 to 1.4 in the turbulent range (Chapple, Kresta,
  Wall & Afacan 2002, Chem. Eng. Res. Des. 80): **to verify** before a test
  quotes it.

## 3d. Spray evaporation (SP4, SP5)

Published correlations, property formulations and analytic solutions; no
measured data set is stored. Each is quoted by the code or a test next to
its use.

- Saturation pressure of water: the auxiliary equation of the IAPWS-95
  formulation, Wagner, W., Pruss, A. (1993), International equations for
  the saturation properties of ordinary water substance, J. Phys. Chem. Ref.
  Data 22, 783-787, doi:10.1063/1.555926; the same equation as eq. (2.5) of
  Wagner, W., Pruss, A. (2002), The IAPWS formulation 1995 for the
  thermodynamic properties of ordinary water substance, J. Phys. Chem. Ref.
  Data 31, 387-535, doi:10.1063/1.1461829. The kernel test checks it at the
  triple point, 373.124 K and 101.325 kPa (values of the IAPWS-95 tables).
- Latent heat of water at 298.15 K, 2.4417 MJ/kg (IAPWS-95 tables, Wagner
  and Pruss 2002); at other temperatures from Kirchhoff's law with the
  vapour enthalpy of the NASA-7 data of GRI-Mech 3.0 (`H2O`, the species
  data the flow already uses) and h_l = c_l T.
- Droplet heat and mass transfer: Ranz, W. E., Marshall, W. R. (1952),
  Evaporation from drops, Chem. Eng. Prog. 48, 141-146 and 173-180
  (Nu = 2 + 0.6 Re^1/2 Pr^1/3, Sh = 2 + 0.6 Re^1/2 Sc^1/3); Abramzon, B.,
  Sirignano, W. A. (1989), Droplet vaporization model for spray combustion
  calculations, Int. J. Heat Mass Transfer 32, 1605-1618,
  doi:10.1016/0017-9310(89)90043-4 (film model with Spalding numbers B_M and
  B_T).
- d-squared law: Godsave, G. A. E. (1953), Studies of the combustion of
  drops in a fuel spray: the burning of single drops of fuel, Proc. 4th
  Symp. (Int.) on Combustion, 818-830, doi:10.1016/S0082-0784(53)80107-4;
  Spalding, D. B. (1953), The combustion of liquid fuels, Proc. 4th Symp.
  (Int.) on Combustion, 847-864, doi:10.1016/S0082-0784(53)80110-4. Used as
  the analytic solution of the single-droplet test (K = 8 ρ_g D ln(1 + B_M)
  / ρ_l at rest) and of the wet-bulb balance.
- Adiabatic saturation (closed box and V28.11): an exact energy and mass
  balance of the case itself, no external number.

## 3e. High-pressure droplet surface (Spray A, SA1)

Published measurements and equations, quoted by
`crates/foehncraft-particles/tests/high_pressure.rs` and the constants of
`foehncraft_kernels::realfluid`; no data set is stored.

- Vapour pressure of n-dodecane up to its critical point: eq. (3) and
  table 1 of Ambrose, D., Walton, J. (1989), Vapour pressures up to their
  critical temperatures of normal alkanes and 1-alkanols, Pure Appl. Chem.
  61, 1395-1403, doi:10.1351/pac198961081395 (T_c = 658.65 K, p_c =
  1.83 MPa, ω = 0.573, a = −9.08593, b = 2.77846, c = −5.1985,
  d = −4.173). The coefficients were read from the text layer of the open
  PDF; the test checks them against the normal boiling point 489.439 K of
  Lemmon, E. W., Goodwin, A. R. H. (2000), J. Phys. Chem. Ref. Data 29,
  1-39, doi:10.1063/1.556054, table 2 (0.1 % at 101.325 kPa). The
  Mathias-Copeman coefficients of `fuels::N_DODECANE` are our fit to this
  equation (300 to 655 K, every 5 K; reproduced by a test).
- Bubble points of nitrogen + n-dodecane: García-Córdova, T.,
  Justo-García, D. N., García-Flores, B. E., García-Sánchez, F. (2011),
  Vapor-liquid equilibrium data for the nitrogen + dodecane system at
  temperatures from (344 to 593) K and at pressures up to 60 MPa, J. Chem.
  Eng. Data 56, 1555-1564, doi:10.1021/je1012372 (record read through NIST
  ThermoML). The test quotes 21 of the points (three per isotherm, near 2,
  5 and 12 MPa); k_ij = 0.205 is our fit to all 75 points up to 20 MPa
  (mean deviation 2.7 %, at most 9.1 %).
- Critical points of the ambient gases from their reference equations of
  state (N₂: Span, Lemmon, Jacobsen, Wagner, Yokozeki 2000; O₂: Schmidt and
  Wagner 1985; CO₂: Span and Wagner 1996; H₂O: Wagner and Pruss 2002; Ar:
  Tegeler, Span, Wagner 1999); acentric factors from Poling, B. E.,
  Prausnitz, J. M., O'Connell, J. P. (2001), The Properties of Gases and
  Liquids, 5th ed., appendix A (**to verify** against the printed table).
- The Peng-Robinson constants Ω_a, Ω_b and Z_c are the roots of the
  critical conditions of the equation (Peng, D.-Y., Robinson, D. B. (1976),
  Ind. Eng. Chem. Fundam. 15, 59-64, doi:10.1021/i160057a011), recomputed
  to 19 digits by us; a test checks the triple root.
- Ideal gas of n-dodecane (`fuels::N_DODECANE.ideal_gas`, written by
  `tools/data/dodecane_ideal_gas.py`): the recommended c_p of n-nonane and
  n-decane of Scott, D. W. (1974), Correlation of the chemical
  thermodynamic properties of alkane hydrocarbons, J. Chem. Phys. 60,
  3144-3165, doi:10.1063/1.1681500, as the NIST Chemistry WebBook lists them
  (gas phase thermochemistry, 200 to 1500 K); Scott's scheme adds the same
  c_p per CH₂ group (the C7 to C10 differences agree to 0.01 J/(mol K)), so
  n-dodecane is n-decane plus two increments. Checked against the c_p of
  the reference equation of state of Lemmon, E. W., Huber, M. L. (2004),
  Energy Fuels 18, 960-967, doi:10.1021/ef0341062, at 1 Pa (NIST WebBook
  fluid tables): within 0.11 % at 300 to 700 K. Enthalpy of formation of
  the gas −290.9 kJ/mol (Prosen and Rossini 1945) and standard entropy
  622.50 J/(mol K) (Stull 1969), both NIST WebBook.
- Mixing line and liquid length (VA.4, VA.5,
  `crates/foehncraft-particles/tests/mixing_line.rs`): liquid density of
  n-dodecane at 363.15 K and 6 MPa, 703.71 kg/m³ (Lemmon and Huber 2004,
  NIST WebBook fluid tables). Measured Spray A liquid lengths by diffused
  back-illumination, injector 210675, 150 MPa, 0 % O₂: 11.7 mm at 900 K,
  16.3 mm at 700 K, 7.4 mm at 1200 K (22.8 kg/m³), 20.6 mm at 900 K and
  7.6 kg/m³ (Engine Combustion Network, ecn.sandia.gov/data/dbi675/, read
  2026-11-25; no uncertainty on the page). Nozzle: d = 90 µm, C_a = 0.95,
  full spreading angle 21.5° (and 18.7°), Pickett, L. M. et al. (2011),
  SAE 2011-01-0901 (OSTI 1121363). The scaling law and C_L = 0.62 of
  Siebers, D. L. (1999), SAE 1999-01-0528, as Yue, Z., Reitz, R. D. (2019),
  arXiv:1811.03714, eq. 4, give them.

## 3f. Liquid property library and single droplets (D320, D321)

Only our fitted coefficients are in the repository
(`crates/foehncraft-kernels/src/liquids.rs`, `crates/foehncraft-flow/data/species-vapours.toml`);
the tables they are fitted to are not stored. Generators:
`tools/data/liquid_properties.py`, `tools/data/isooctane_table.py`,
`tools/data/vapour_species.py`.

- Water, n-heptane, n-dodecane: saturation tables of the NIST Chemistry
  WebBook, SRD 69, "Thermophysical Properties of Fluid Systems" (Lemmon,
  E. W., McLinden, M. O., Friend, D. G.), https://webbook.nist.gov/chemistry/fluid/,
  1 K steps from the triple point region to T_c (URLs printed by
  `liquid_properties.py --urls`). The tests quote single table points.
  The viscosity of these three comes from the same tables with 1 K steps
  (read 2026-12-25; `tools/data/liquid_properties.py --viscosity`); the
  first tables had steps in the pressure and too few rows at low
  temperature.
- Methanol (NIST id C67561) and ammonia (C7664417) (fog track C11, D551):
  the same saturation tables, 1 K steps from the triple point to T_c; the
  surface tension takes the exponent 1.2. Below the triple point all fits
  are continued (supercooled liquid): an extrapolation, not data.
- Condensed species `NC7H16(L)`, `NC12H26(L)`, `IC8H18(L)`, `CH3OH(L)`,
  `NH3(L)`: made from the vapour's NASA record and these fits by
  `tools/data/condensed_species.py` (constant specific heat slope, latent
  heat within 2.1 %).
- Nucleation rates of n-heptane: K. E. Ogunronbi, A. Sepehri, B. Chen and
  B. E. Wyslouzil (2018), "Vapor phase nucleation of the short-chain
  n-alkanes (n-pentane, n-hexane and n-heptane): Experiments and Monte
  Carlo simulations", J. Chem. Phys. 148, 144312, doi:10.1063/1.5023567,
  table I (accepted manuscript open at OSTI, 1506524). Single numbers are
  quoted in the tests and in `tools/plot/fog_vapours.py`.
- Cooling tower plumes (fog track C12): A. J. Policastro and M. Wastag,
  "Studies on Mathematical Models for Characterizing Plume and Drift
  Behavior From Cooling Towers", volume 1, EPRI CS-1683 (1981), open at
  OSTI, 6663552: figures 3-7 (Gardanne, 9 December 1975, after Viollet) and
  3-8 (Lünen, 30 November 1972, after the Eidgenössische
  Kühlturm-Kommission): tower, exit state, sounding, visible outline.
  Single points are read off the figures in `tools/plot/fog_towers.py`; the
  curves other models gave there are not used.
- Nitrogen and parahydrogen (step 36, CV2b, the cryogens of Hord's
  cavitation tests): the saturation tables of the same NIST WebBook fluid
  system, 0.5 K steps from the triple point to T_c (nitrogen, CAS 7727-37-9)
  and 0.1 K steps (parahydrogen, NIST id B5000001); the surface tension of
  parahydrogen takes the exponent 1.06 in place of 1.26 (the fit with 1.26
  is not monotone). The saturated vapour density of both is computed from
  the fits by Clausius–Clapeyron; the test quotes four table rows (82 and
  88 K for nitrogen, 20 and 25 K for parahydrogen).
- Iso-octane (not in the NIST fluid system): vapour pressure, Wagner 3-6
  form of McGarry, J. (1983), Ind. Eng. Chem. Process Des. Dev. 22, 313
  (T_c 543.96 K, p_c 2.56155 MPa), checked against the Antoine law of
  Willingham, C. B., Taylor, W. J., Pignocco, J. M., Rossini, F. D. (1945),
  J. Res. NBS 35, 219 (297.5 to 373.3 K); density, specific heat, latent
  heat and viscosity: the DIPPR correlations printed in Perry's Chemical
  Engineers' Handbook, 8th ed. (2008), tables 2-32, 2-153, 2-150 and 2-313
  (published coefficients, transcribed through the `chemicals` Python
  package data files and **to verify** against the printed tables); latent
  heat checked against the calorimetric values of Majer, V., Svoboda, V.
  et al. (1979, 1982, 1985) quoted on the NIST WebBook (±0.1 kJ/mol);
  surface tension: Mulero, A., Cachadiña, I., Parra, M. I. (2012), J. Phys.
  Chem. Ref. Data 41, 043105 (σ0 = 0.04794 N/m, n0 = 1.209, 273 to 373 K);
  normal boiling point 372.4 K (NIST WebBook).
- Vapour species NC7H16 and IC8H18: ideal-gas heat capacities of the NIST
  WebBook gas-phase data (n-heptane and 2,2,4-trimethylpentane pages) and
  their enthalpies of formation (−187.8 and −224.1 kJ/mol); Lennard-Jones
  parameters from the critical point and acentric factor by Tee, L. S.,
  Gotoh, S., Stewart, W. E. (1966), Ind. Eng. Chem. Fundam. 5, 356-363.
- Vapour species NC12H26 (#320): the n-dodecane ideal gas of the real-fluid
  kernel (section 3e: Scott 1974 by the CH₂ increment, NIST WebBook
  enthalpy of formation −290.9 kJ/mol and standard entropy 622.50 J/(mol K),
  critical point of Ambrose and Walton 1989), written by
  `tools/data/vapour_species.py DIR NC12H26` from the table of
  `tools/data/dodecane_ideal_gas.py --csv`. The test quotes the c_p of the
  reference equation of Lemmon, E. W., Huber, M. L. (2004), Energy Fuels
  18, 960-967, at 1 Pa (NIST fluid tables: 426.12 and 532.92 J/(mol K) at
  500 and 700 K) and the dilute-gas viscosity of the same tables,
  7.660e-6 Pa s at 500 K.
- Single droplets: Chauveau, C., Birouk, M., Halter, F., Gökalp, I. (2019),
  Int. J. Heat Mass Transfer (title, volume and pages **to verify**; the
  rates are those of its eq. (4) as read in this work) (microgravity
  K0 = 3.6552e-4 T − 0.1078 mm²/s, 473 to 748 K, n-heptane in N2 at
  0.1 MPa, 14 µm cross fibres, d0 about 0.37 mm); Chauveau, C., Halter, F.,
  Lalonde, A., Gökalp, I. (2008), ILASS-Europe, Como (fibre-free
  extrapolation K0 = 4.485e-4 T − 0.1369 mm²/s). Measurements, D201
  accepted class. The model results of Both, A., Mira, D., Lehmkuhl, O.
  (2022), Int. J. Heat Mass Transfer, arXiv:2201.02818, are quoted only as
  context for the gap, not as targets (D201).
- Film reference state: Hubbard, G. L., Denny, V. E., Mills, A. F. (1975),
  Int. J. Heat Mass Transfer 18, 1003-1008; Yuen, M. C., Chen, L. W. (1976),
  Combust. Sci. Technol. 14, 147-154.

## 3g. ECN Spray G, condition G1 (D309)

Measurements of the Engine Combustion Network, quoted by
`tools/plot/spray_g_g1.py` (the penetrations) and
`examples/cases/flow/spray_g_g1_injectors.toml` (the injector); the files
are not stored.

- Liquid and vapour penetration along the injector axis, iso-octane, G1
  (573 K, 3.5 kg/m³, 20 MPa): the Sandia Spray G data of the ECN,
  https://ecn.sandia.gov/data/sandia-spray-g-data/ (files
  `liquid_data_2e-4_thr.mat`, `liquid_data_2e-3_thr.mat`, column 16, and
  `vapor_data.mat`, column 12; high-speed extinction imaging evaluated as
  projected liquid volume above 0.2e-3 and 2e-3 mm³/mm², and schlieren
  imaging, by J. Hwang and L. M. Pickett), cited as the data page asks:
  Hwang, J., Weiss, L., Karathanassis, I. K., Koukouvinis, P., Pickett,
  L. M., Skeen, S. A. (2020), Spatio-temporal identification of plume
  dynamics by 3D computed tomography using engine combustion network
  spray G injector and various fuels, Fuel 280, 118359,
  doi:10.1016/j.fuel.2020.118359. The script quotes 12, 10 and 12 points
  (the frames nearest to 0.05 to 1.2 ms). Measurements, D201 accepted
  class.
- Plume direction 33°: our mean of `plume_angles.mat` of the G1 3D
  computed tomography of the same data page and paper (0.3 to 0.7 ms,
  planes 2 to 15 mm from the tip: 32.9° to 33.7°).
- Rate of injection: the ECN file `roi_20MPa_680us.csv` (20 MPa, 680 µs
  energising, 10.16 mg); the injector file holds our 17-point
  least-squares fit to it, not the file.
- Nozzle: ECN Spray G specification (8 holes of 0.165 mm, orifice length
  0.16 to 0.18 mm, drill angle 37°), the ECN page "Spray G geometry".
  Area contraction 0.635 to 0.687 measured by Payri, R., Gimeno, J.,
  Martí-Aldaraví, P., Vaquerizo, D. (2015), Momentum flux measurements on
  an ECN GDi injector, SAE 2015-01-1893, doi:10.4271/2015-01-1893, and the
  full plume cone of 25° from the tomography and the schlieren boundary
  at 50 % intermittency, both as quoted by Colmenares F., J. D., Ameen,
  M. M., Patel, S. S., Large eddy simulation of gasoline sprays in a
  Lagrangian-Eulerian framework using the high-order spectral element
  method, ASME J. Eng. Gas Turbines Power, paper GTP-22-1576 (OSTI
  2427994; volume and pages **to verify**). Their model settings (B₁ = 80
  and others) are not used (D201).
- Drop size: the phase-Doppler data of the same data page ("Droplet size
  and velocity at z = 15 mm", GM, S. Parrish, injector #16, plume 1, file
  `PDI_distribution.xlsx`): the time-averaged Sauter mean diameter of
  9 µm, quoted by the plot script. Measurements, D201 accepted class.
- Gas velocity on the injector axis 15 mm from the tip: the PIV data of
  the same page ("Gas velocity at z = 15 mm, y = 0", Sandia, P. Sphicas,
  file `gasvel_z15.dat`, column Vzt), cited as Sphicas, P., Pickett,
  L. M., Skeen, S., Frank, J., Lucchini, T., Sinoir, D., D'Errico, G.,
  Saha, K., Som, S. (2017), A comparison of experimental and modeled
  velocity in gasoline direct-injection sprays with plume interaction and
  collapse, SAE Int. J. Fuels Lubr. 10(1), 184-201,
  doi:10.4271/2017-01-0837 (as listed in the references of OSTI 2427994);
  12 points quoted by the plot script. Their model settings are not used
  (D201). Measurements, D201 accepted class.
- Momentum flux of the Spray G holes (quoted in the gallery text to rule
  out the injected momentum, not used by the case): 2.5 N for the 8 holes
  at G1, measured at CMT, from Fig. 6b of Duke, D. J., Kastengren, A. L.,
  Matusik, K. E., Swantek, A. B., Powell, C. F., Payri, R., Vaquerizo, D.,
  Itani, L., Bruneaux, G., Grover, R. O., Parrish, S., Markle, L.,
  Schmidt, D., Manin, J., Skeen, S. A., Pickett, L. M. (2017), Internal
  and near nozzle measurements of Engine Combustion Network "Spray G"
  gasoline direct injectors, Exp. Therm. Fluid Sci. 88 (the accepted
  manuscript at OSTI 1392620; journal pages and DOI **to verify**).
  Measurements, D201 accepted class.
- Turbulence scale of KH-ACT at low gas density (a finding quoted in the
  gallery text, no numbers taken): Magnotti, G. M. (2017), Modeling the
  influence of nozzle-generated turbulence on diesel sprays, PhD thesis,
  Georgia Institute of Technology (OSTI 1785739), section 1.2.3.3.
## 3h. Air-blast water spray, phase Doppler data (D322)

- Rácz, E., Malý, M., Jedelský, J. et al., "Spatio-temporal analysis of
  sprays by using Phase Doppler Anemometry data", data set, Brno
  University of Technology (measured 2017), Zenodo record 17935932,
  licence CC BY 4.0. Measurements, D201 accepted class. Operating point
  `air-blast_1.28kgh_W_1.2bar_100C_1`: water, 1.28 kg/h, 1.2 bar air
  over-pressure, liquid at 100 °C at the atomizer inlet; 90 points on the
  x and y traverses at z = 20, 40 and 60 mm, raw droplet records (arrival
  time, axial velocity, the velocity along y, diameter).
- In the repository (attributed, CC BY 4.0 allows it): the reduced files
  made by `examples/studies/brno_spray/pda_to_csv.py` from the raw files:
  `examples/cases/flow/spray_brno_samples.csv` (6000 droplets of the plane
  z = 20 mm drawn by liquid volume), `examples/cases/flow/spray_brno_inlet.csv`
  (gas velocity and k from the droplets below 5 µm), and
  `examples/studies/brno_spray/data/brno_profiles.csv`,
  `brno_gas_20mm.csv` (statistics per point and size class). The raw files
  are not stored.
- Not in the data set and assumed in the case (stated in gallery 325):
  the air temperature (22 °C) and humidity, the droplet temperature at
  20 mm (95 °C), the nozzle geometry and air flow (the case starts at the
  measured plane), and the size dependence of the probe area.

## 3h. Collapse of a liquid column (Martin & Moyce 1952, L3 MP1)

- Citation: J. C. Martin, W. J. Moyce, *Part IV. An experimental study of
  the collapse of liquid columns on a rigid horizontal plane*, Philosophical
  Transactions of the Royal Society of London A 244 (882), 312-324 (1952),
  JSTOR 91519 (**to verify**: the DOI 10.1098/rsta.1952.0006 is to be checked).
- Quantities used: table 2, n² = 2 (column height 2a, a = 2¼ in), the surge
  front Z = z/a at T = n t √(g/a), twelve points from Z = 1.44 to 6.33.
  They are quoted in `crates/foehncraft-flow/tests/vof.rs` and
  `tools/plot/vof_dam_break.py`.
- The points were read from the text layer of the scanned paper, which is
  partly garbled (**to verify** against the scan before the check is
  tightened).
- Zalesak's slotted disk (Zalesak 1979, J. Comput. Phys. 31, 335-362,
  doi:10.1016/0021-9991(79)90051-2) and the Laplace jump σ/R are exact
  tests; no data are stored.

## 3i. Real-fluid film (Spray A, SA2, D313)

Only the published coefficients and the table points the tests quote are
in the repository (`crates/foehncraft-kernels/src/realfluid.rs`,
`crates/foehncraft-particles/tests/dense_film.rs`,
`crates/foehncraft-particles/examples/spray_a_film.rs`).

- Dense-fluid viscosity and conductivity: Chung, T. H., Ajlan, M., Lee,
  L. L., Starling, K. E. (1988), Generalized multiparameter correlation for
  nonpolar and polar fluid transport properties, Ind. Eng. Chem. Res. 27,
  671-679 (doi 10.1021/ie00076a024), with the dilute-gas form of Chung,
  T. H., Lee, L. L., Starling, K. E. (1984), Ind. Eng. Chem. Fundam. 23,
  8-13, and the collision integral of Neufeld, P. D., Janzen, A. R., Aziz,
  R. A. (1972), J. Chem. Phys. 57, 1100. The coefficient tables E1 to E10
  (viscosity) and B1 to B7 (conductivity) and the mixing rules are taken
  as printed in Poling, B. E., Prausnitz, J. M., O'Connell, J. P. (2001),
  The Properties of Gases and Liquids, 5th ed., tables 9-6 and 10-3 and
  eqs. 9-6.18 and 10-5.5, as recalled and cross-read in open secondary
  accounts (the Cantera documentation of its high-pressure Chung transport,
  read 2026-11-26). **To verify** against the printed tables. The water
  association factor κ = 0.076 is **to verify** too. The check in the
  repository is NIST nitrogen (below), which holds.
- Diffusivity at high pressure: Riazi, M. R., Whitson, C. H. (1993),
  Estimating diffusion coefficients of dense fluids, Ind. Eng. Chem. Res.
  32, 3081-3088 (doi 10.1021/ie00024a024): ρD/(ρD)° = 1.07 (μ/μ°)^(b + c
  p_r), b = −0.27 − 0.38 ω, c = −0.05 + 0.1 ω. Read from secondary accounts,
  **to verify**. We drop the 1.07 so that the factor is 1 at low pressure.
  Takahashi, S. (1975), J. Chem. Eng. Japan 7, 417, was not built: its
  correlation is a chart.
- Critical volume default: Z_c = 0.291 − 0.080 ω, Pitzer, K. S., Lippmann,
  D. Z., Curl, R. F., Huggins, C. M., Petersen, D. E. (1955), J. Am. Chem.
  Soc. 77, 3433. The gases' V_c are the critical densities of their NIST
  reference equations (NIST WebBook fluid tables); n-dodecane 1/1330
  m³/mol (critical density 226.5 kg/m³ of Lemmon and Huber 2004).
- Nitrogen check data: NIST Chemistry WebBook, SRD 69, fluid tables
  (equation of state of Span, R., Lemmon, E. W., Jacobsen, R. T., Wagner,
  W., Yokozeki, A. (2000), J. Phys. Chem. Ref. Data 29, 1361; transport of
  Lemmon, E. W., Jacobsen, R. T. (2004), Int. J. Thermophys. 25, 21), read
  2026-11-26: density, viscosity, conductivity and c_p at 300, 600, 900 and
  1200 K and 0.1, 6 and 15 MPa (eleven points, quoted in the test).
- n-dodecane check data: the same tables (Lemmon, E. W., Huber, M. L.
  (2004), Energy Fuels 18, 960; Huber, M. L., Laesecke, A., Perkins, R. A.
  (2004), Energy Fuels 18, 968), viscosity and conductivity at 500, 600 and
  700 K at 0.1 and 6 MPa.

## 3j. Distorted drops: the Corrected Distortion model (Spray A, SA4, D316)

Only published correlation coefficients are in the repository
(`crates/foehncraft-kernels/src/distortion.rs`); no data set.

- The model: Nguyen, T. M., Dahms, R. N., Pickett, L. M., Tagliante, F.
  (2022), The Corrected Distortion model for Lagrangian spray simulation of
  transcritical fuel injection, Int. J. Multiphase Flow 148, 103927 (doi
  10.1016/j.ijmultiphaseflow.2021.103927; the accepted manuscript at OSTI
  1841989, read in full 2026-11-26). Equations 17 to 32 and table 1 are
  built as printed: the spheroid of the TAB distortion (eqs. 24 to 31,
  C_b = 0.5), the drag and transfer of a viscous sphere (eqs. 17 to 20),
  the shape ratios (eqs. 23, 25) and the surface ratio (eq. 32). The
  comparison numbers quoted in the docs (liquid length about 10 mm
  measured, 12.5 mm standard and 10.5 mm Corrected Distortion with their
  RANS; fig. 18 transfer 1.1 to 1.2 at y ≤ 0.25 and 2.5 to 3.7 at y = 1;
  fig. 19 drag 1.2 to 1.9 at y = 1 against 3.63) are read from their text
  and figures.
- The viscous sphere: Feng, Z.-G., Michaelides, E. E. (2001a), Drag
  coefficients of viscous spheres at intermediate and high Reynolds
  numbers, J. Fluids Eng. 123, 841-849, and (2001b), Heat and mass
  transfer coefficients of viscous spheres, Int. J. Heat Mass Transfer 44,
  4445-4454. Taken as Nguyen et al. print them (eqs. 17 to 20); the
  original papers **to verify** (fit range 5 < Re < 1000, which we hold).
- The shape ratios: Richter, A., Nikrityuk, P. A. (2012), Drag forces and
  heat transfer coefficients for spherical, cuboidal and ellipsoidal
  particles in cross flow at sub-critical Reynolds numbers, Int. J. Heat
  Mass Transfer 55, 1343-1354. Taken as Nguyen et al. print them (eqs. 23,
  25); the original **to verify**.
- The dynamic drag compared with: Liu, A. B., Mather, D., Reitz, R. D.
  (1993), Modeling the effects of drop drag and breakup on fuel sprays,
  SAE 930072 (C_D = C_D,sphere (1 + 2.632 y), as already built in SP6).
- Applying the corrections as ratios to the solid sphere of the same
  correlations, on our own sphere laws (Schiller-Naumann, Ranz-Marshall,
  Abramzon-Sirignano), is our choice: the paper replaces the sphere laws.
  At y = 0 and λ → ∞ the ratios are 1, so the sphere laws are kept.

## 3k. The drops' work on the gas turbulence (D330)

Model equations and one model constant; no data set.

- The term: Amsden, A. A., O'Rourke, P. J., Butler, T. D. (1989), KIVA-II:
  a computer program for chemically reactive flows with sprays, Los Alamos
  report LA-11560-MS (OSTI 6228444, doi:10.2172/6228444), Eqs. 7, 8 and 46
  (the work W^s of the spray on the turbulence in the k and ε equations,
  with c_s (ε/k) W^s in ε) and the discrete form C-4; the constant
  c_s = 1.5 as the report gives it. The report's equations are used, not
  its code (D201). Taking only the part of the work correlated with the
  eddy (the parcel's response v′ to it) and the ω form for SST (the ε
  source written with ε = β* k ω) are our own steps.
- That small particles damp the turbulence (a finding quoted in the docs,
  no numbers taken): Skartlien, R., Palmer, K., Skjæraasen, O. (2022), a
  model of turbulence modulation by particles and its comparison with the
  measurements collected by Gore and Crowe (1989), arXiv:2211.04516.

## 3l. Spectroscopic databases of the line-by-line reference (RA3)

Line lists and partition sums for the tool `radiation.lbl`. Results
computed from a spectroscopic database are an accepted class of reference
(D201, like DNS); **the databases themselves are not in the repository**
and are downloaded by the user. The site states that the databases are
free; HITRAN asks users to register for its line-by-line search and API,
and the HITEMP files are linked from the HITEMP page behind the same free
login (checked 2026-11-30: every file link returns the login page without
an account). Read 2026-11-29 at https://hitran.org/faq,
https://hitran.org/hitemp/, https://hitran.org/citepolicy/
(**verified**). The TIPS files `q1.txt` and `q7.txt` are open at
https://hitran.org/data/Q/ (checked 2026-11-30).

**Tables derived from HITEMP in the repository.** `examples/cases/flow/
hitemp_fsck.json` and `hitemp_slw.json` (RA4, gallery 387f) are our own
k-distributions and ALBDF tables, computed by `radiation.lbl` on the
maintainer's machine from H₂O of HITEMP 2010 and CO₂ of HITEMP 2024, cut
by `tools/data/extract_hitemp.py` to 225–6025 cm⁻¹ and S ≥ 10⁻²⁵ cm/molecule
at some temperature up to 2000 K (62 335 586 lines; grid 250 to 6000 cm⁻¹,
step 0.02 cm⁻¹, Voigt lines, wing 25 cm⁻¹; 2026-11-30). No line of the
databases is in the repository; each table names its source in
`provenance`.

- HITEMP 2010: L. S. Rothman, I. E. Gordon, R. J. Barber, H. Dothe,
  R. R. Gamache, A. Goldman, V. Perevalov, S. A. Tashkun, J. Tennyson,
  *HITEMP, the high-temperature molecular spectroscopic database*,
  JQSRT 111, 2139–2150 (2010), doi:10.1016/j.jqsrt.2010.05.001
  (**verified** on the HITEMP page). Water vapour (114 million lines) and
  carbon dioxide; the HITEMP page asks to cite this article and the
  original sources of the data.
- Carbon dioxide update: R. J. Hargreaves, I. E. Gordon, X. Huang,
  G. C. Toon, L. S. Rothman, *Updating the carbon dioxide line list in
  HITEMP*, JQSRT 333, 109324 (2025), doi:10.1016/j.jqsrt.2024.109324
  (**verified** on the HITEMP page). The CO₂ list of the tables in the
  repository (`02_HITEMP2024.par.bz2`, 326 million lines, the CO₂ file
  the HITEMP page listed on 2026-11-30).
- HITRAN: I. E. Gordon et al., *The HITRAN2024 molecular spectroscopic
  database*, JQSRT 353, 109807 (2026), doi:10.1016/j.jqsrt.2026.109807
  (**verified** on the citation page).
- Partition sums (TIPS): R. R. Gamache et al., *Total internal partition
  sums for the HITRAN2020 database*, JQSRT 271, 107713 (2021),
  doi:10.1016/j.jqsrt.2021.107713 (**to verify**).
- The 160-character record: L. S. Rothman et al., *The HITRAN 2004
  molecular spectroscopic database*, JQSRT 96, 139–204 (2005), table 1
  (the documented file format; **to verify**).
- Methods (no data): the Voigt function of J. A. C. Weideman, SIAM J.
  Numer. Anal. 31, 1497–1518 (1994); the voxel walk of Amanatides & Woo,
  Eurographics 1987; spectral Monte Carlo after Wang & Modest, Int. J.
  Heat Mass Transfer 50, 3877–3889 (2007). The tests check against exact
  results (Elsasser band, Ladenburg–Reiche, grey slab and cube) and use
  synthetic line lists only.

## 3m. Benchmarks of the non-grey gas models (RA4, D371)

Published benchmark cases for FSCK, SLW and WSGG in H₂O/CO₂ mixtures. Only
the case definitions (geometry, temperature and concentration profiles,
wall conditions) and scalar results quoted on a validation page go into
the repository; no tables or curves are copied. The papers themselves stay
out of the repository.

- Bordbar, M. H., Węcel, G. & Hyppänen, T., *A line by line based weighted
  sum of gray gases model for inhomogeneous CO₂–H₂O mixture in oxy-fired
  combustion*, Combust. Flame 161, 2435–2445 (2014),
  doi:10.1016/j.combustflame.2014.03.013 (**verified** against the paper,
  2026-11-29). One-dimensional slabs, isothermal and non-isothermal, non-homogeneous,
  with line-by-line reference results computed from HITEMP 2010. Class:
  results computed from a spectroscopic database, accepted like the
  line-by-line reference of section 3l (D201). Our own RA3 line-by-line
  solution of the same slabs is the primary target; the published
  line-by-line values are the cross-check.
- Goutière, V., Liu, F. & Charette, A., *An assessment of real-gas
  modelling in 2D enclosures*, JQSRT 64, 299–326 (2000) (**verified**
  against the paper, 2026-12-25): five enclosures of 1 m × 0.5 m. The
  repository quotes the statistical narrow-band wall fluxes and source
  terms of its Tables 2 to 6 at two or three points per case (gallery 525,
  `enclosure_2d_*.toml`, `crates/foehncraft-radiation/tests/enclosure.rs`).
  Table 6 prints two positions that its Fig. 8 contradicts: 21 630 W/m² is
  the maximum of the top wall at x = 0.24 (printed: 0.5), −796 kW/m³ the
  peak at x = 0.107 (printed: 0.24).
- Coelho, P. J., *Numerical simulation of radiative heat transfer from
  non-gray gases in three-dimensional enclosures*, JQSRT 74, 307–328
  (2002) (**verified** against the paper, 2026-12-25), with the cases and
  narrow-band results of Liu, F., J. Heat Transfer 121, 200–203 (1999)
  (**to verify**, read only through Coelho): three boxes of 2 m × 2 m ×
  4 m. Its results are curves in figures; the repository holds none of
  them, only our mean deviations. Its temperature field of the flame is
  printed with (T_c − 400) in place of (T_c − 800); we use the form that
  gives the 1800 K peak and the 800 K end stated in the text, as Bordbar
  et al. (2014) print it.
- Class of both: results of the authors' narrow-band model, not data and
  not exact. **Owner decision 2026-12-25: single published values with
  their citation may stand in tests and docs.** They are check values with
  a band, not targets to tune to. Our own line-by-line box with HITRAN2020
  lines lands within 0.4 to 2.4 % (20 % H₂O) and 1.4 to 5.5 % (10 % CO₂) of
  them at 1000 K.
- HITRAN2020 lines: Gordon, I. E. et al., JQSRT 277, 107949 (2022),
  hitran.org, used for our own look-up tables at 1000 K
  (`lbl_hitran_1000k_tables.toml`); the lines are not in the repository.
- Methods only (no data): the spectral line-based WSGG (SLW) of Denison,
  M. K. & Webb, B. W., J. Heat Transfer 115, 1004–1012 (1993); the
  rank-correlated SLW of Solovjov, V. P., André, F., Lemonnier, D. &
  Webb, B. W., *The rank correlated SLW model of gas radiation in
  non-uniform media*, JQSRT 197, 26–44 (2017) (**verified** against the
  paper, 2026-12-01; `correlation = "rank"`); its one-gas form SLW-1
  (2018; **to verify**, not built); the full-spectrum correlated-k method
  of Modest, M. F. & Zhang, H., J. Heat Transfer 124, 30–38 (2002) and
  Modest, M. F., JQSRT 76, 69–83 (2003); the emission-preserving
  evaluation of the correlated k of Cai, J. & Modest, M. F., *Improved
  full-spectrum k-distribution implementation for inhomogeneous media
  using a narrow-band database*, JQSRT 141, 65–72 (2014)
  (`correlation = "local"`); the multi-group FSCK of Zhang, H. & Modest,
  M. F., *Scalable multi-group full-spectrum correlated-k distributions
  for radiative transfer calculations*, J. Heat Transfer 125, 454–461
  (2003), doi:10.1115/1.1560156 (**verified** against the paper,
  2026-12-03; `groups`: we take its idea of non-overlapping spectral
  groups by the temperature dependence of the absorption coefficient,
  with our own two-state criterion κ(hot)/κ(cold), not its fitted scaling
  functions or its database); the comparison of the schemes in Wang, C.,
  Modest, M. F., Ren, T., Cai, J. & He, B., *Comparison and refinement of
  the various full-spectrum k-distribution and spectral line
  weighted-sum-of-gray-gases models for nonhomogeneous media*, JQSRT 271,
  107695 (2021), doi:10.1016/j.jqsrt.2021.107695 (**verified**,
  2026-12-03; its names FSCK-1, FSCK-2 and FSCK-3 are our `reference`,
  `local` and `rank`). The absorption-line blackbody distribution
  function F(C) and the k-distributions are computed from our own RA3
  spectra (synthetic lines in the tests, HITEMP 2010 H₂O and HITEMP 2024
  CO₂ on the user's machine); no published ALBDF or FSCK tables are used.

## 3n. Coefficient sets of the weighted sum of grey gases (RA2)

Model constants, like the constants of a published correlation (rule 5):
the coefficients enter the model, they are not targets. The tests check
the transcription and the method against exact grey-gas sums.

- `bordbar2014`: Bordbar, M. H., Węcel, G. & Hyppänen, T. (2014), see
  section 3m, Table 1 (c_ijk, d_ik; four grey gases and a window,
  T_ref = 1200 K, 0.01 ≤ M_r ≤ 4, 1 atm). **Verified**: read from the
  paper on 2026-11-29; the minus signs, which a text extraction of the PDF
  drops, were checked row by row against the typeset table. The fit range
  is 300 to 2400 K in section 3 of the paper and 500 to 2400 K for the
  line-by-line database of section 2; the code holds T inside 300 to
  2400 K.
- `bordbar2021`: Bordbar, H., Coelho, F. R., Fraga, G. C., França, F. H. R.
  & Hostikka, S., *Pressure-dependent weighted-sum-of-gray-gases models for
  heterogeneous CO₂-H₂O mixtures at sub- and super-atmospheric pressure*,
  Int. J. Heat Mass Transfer 173, 121207 (2021),
  doi:10.1016/j.ijheatmasstransfer.2021.121207, CC BY 4.0. Eqs. (7)–(11):
  T̂ = T/1500 K, b_ij = Σ c_ijk M_r^(4−k), κ_p,i = Σ d_ik M_r^(4−k); one set
  per total pressure 0.1, 0.5, 1, 2, 5, 10, 20, 30, 50, 80 atm, fitted to
  HITEMP 2010 line-by-line emissivities for 0.1 ≤ M_r ≤ 4, 300 to 3000 K,
  0.01 to 60 m. **Verified**: the 1200 constants of Tables A.1 to A.10 of
  the supplementary material (Appendix A, mmc1.pdf) were read on
  2026-11-29 and are bitwise equal to the coefficient files the authors
  ship with the same supplementary material (a MATLAB function and one
  .dat file per pressure, which also confirm the order k = 0 for M_r⁴).
  The transcription is from the CC BY appendix; the .dat files carry their
  own note (non-commercial use, no redistribution without the author's
  permission), so they were used only for the check and are not in the
  repository. At 1 atm the set lies within 3 % of `bordbar2014` (test
  `bordbar_2021_sets`). The code takes the set at the pressure of the case
  (within 1 %) and does not interpolate between pressures.
- `ehlme2025`, `ehlme2025_h2o`, `ehlme2025_co2`: Ehlmé, E., Gunnarsson, A.,
  Normann, F. & Andersson, K., *Updated weighted-sum-of-gray-gases model
  parameters for a wide range of water and carbon dioxide concentrations
  and temperatures up to 5000 K*, ACS Omega 10, 2978–2985 (2025),
  doi:10.1021/acsomega.4c09432, CC BY 4.0. Eqs. (3)–(5): T_ref = 1200 K,
  a_j = Σ c_j,i (T/T_ref)^(i−1), c_j,i and κ_j quartic in M_R; fitted to a
  statistical narrow-band model (Rivière & Soufiani 2012 parameters, HITEMP
  2010 and CDSD-4000) at 1 atm, 500 to 5000 K, mixtures 0.4 ≤ M_R ≤ 4 and
  H₂O or CO₂ alone at mole fractions 0.05 to 1 in a transparent gas.
  **Verified**: Tables S1 to S3 of the Supporting Information
  (ao4c09432_si_001.pdf) read on 2026-11-29 and checked against the page
  images; the constants are printed with four decimals. The mixture set
  lies within 10 % of `bordbar2014` where both hold (test
  `ehlme_2025_sets`; a different reference model, not a transcription
  error).

## 3o. Reference states of three gases for the cubic equations of state (step 33, AS4b, check V15 (b))

Published reference values, quoted by the test
`reference_data_of_three_gases` of `crates/foehncraft-kernels/src/cubic.rs`
(eight states, four numbers each); no data set is stored.

- NIST Chemistry WebBook, NIST Standard Reference Database 69, section
  "Thermophysical Properties of Fluid Systems" (Lemmon, E. W., McLinden,
  M. O., Friend, D. G.), doi:10.18434/T4D303, read on 2026-12-05: the
  density, the speed of sound and the Joule–Thomson coefficient at the
  state, and the isobaric heat capacity at 1 kPa (the ideal-gas part
  c_p^ig of the test) at the same temperature. The WebBook computes them
  from the reference equations of state of each fluid: nitrogen (Span,
  Lemmon, Jacobsen, Wagner, Yokozeki 2000) at 300 K and 5 and 20 MPa, at
  200 K and 10 MPa; carbon dioxide (Span and Wagner 1996) at 10 MPa and
  350, 420 and 500 K; n-dodecane (Lemmon and Huber 2004) at 700 K and 3
  and 6 MPa. The values are those of the WebBook's equations, not
  measurements; the cubic equations are compared with them, and the
  differences are the result of the test (gaps of the feature row
  `compressible.real_gas`), not targets.
- The critical data the equations take are those of section 3e (the
  reference equations of state above) and, for n-dodecane, of Ambrose
  and Walton (1989); acentric factors from Poling, B. E., Prausnitz,
  J. M., O'Connell, J. P. (2001), The Properties of Gases and Liquids,
  5th ed., McGraw-Hill, appendix A.
- The case files `real_gas_*.toml` take the same critical data of CO₂ and
  a constant c_p^ig between the WebBook values above (895 J/(kg K) at
  350 K, 1014 at 500 K); their checks are against the exact solutions of
  the same equation of state (`tools/plot/real_gas_exact.py`), not
  against data.

## 3p. Hydrogen and ammonia chemistry and flame speeds (stage H0, D431, D432)

### 3p.1 The Lund NH₃ model (mechanism data, shipped)

- Citation: U. P. Padhi, A. A. Konnov, *A detailed chemical kinetic model of
  NH3 combustion*, Zenodo (2026).
- DOI: 10.5281/zenodo.19725531 (**verified**: the Zenodo record carries this
  DOI and the licence CC BY 4.0).
- What is in the repository: the mechanism, thermo and transport data,
  converted from CHEMKIN to the YAML format of D103 as the built-in
  mechanisms `konnov-h2` and `konnov-nh3`
  (`crates/foehncraft-flow/data/mechanisms/`), with the citation, the licence
  link and the changes in the head of each file: the excited species and He
  left out with their reactions and efficiencies, the photon of the
  light-emitting reactions removed; no rate, thermo or transport number
  changed. Written by `tools/data/konnov_mechanisms.py` from the Zenodo files.
  CC BY 4.0 allows the redistribution with attribution.

### 3p.2 Burning velocity of stoichiometric hydrogen and air

- Source: the experimental target `fls_H2_1_5` of FFCM-2 (Stanford, H. Wang
  and co-workers), https://web.stanford.edu/group/haiwanglab/FFCM2/docs/ValidationPages/fls_H2_1_5/
  (**verified**, 2026-12-08): 29.59 % H₂, 14.79 % O₂, 55.62 % N₂, 298 K,
  1 atm, 211.17 ± 10.99 cm/s, the mean of the measurements of Tse, Zhu &
  Law (2000), Aung, Hassan & Faeth (1997), Vagelopoulos, Egolfopoulos & Law
  (1994), Tang et al. (2008), Hu et al. (2009), Bradley et al. (2007),
  Lamoureux, Djebaïli-Chaumeix & Paillard (2003), Taylor (1991) and Huang et
  al. (2006), as listed there.
- Quantities used: the value and its uncertainty, as the band of
  `examples/cases/flow/flame_hydrogen_air_konnov.toml`. The pages are
  copyright Stanford: only the two numbers are used, no files or figures.

### 3p.3 Adiabatic flame temperature of stoichiometric hydrogen and air

- Source: I. Glassman, R. A. Yetter, *Combustion*, 4th ed., Academic Press
  (2008): 2400 K at 298 K and 1 atm (**to verify** the table against the
  book; the test band is ± 25 K).

## 3q. Cavitation (step 36, CV2, CV2b, CV4 and CV6)

### 3q.1 Void fractions in the Delft venturi (CV2)

- Source: C. Poelma, *Data set containing void fractions in a cavitating
  venturi*, 4TU.ResearchData (2020), doi:10.4121/uuid:d09a932c-15a3-476b-a0a9-0396097865b8
  (**verified**, CC0). Reference: S. Jahangir, E. C. Wagner, R. F. Mudde,
  C. Poelma (2019), Int. J. Multiphase Flow 120, 103085,
  doi:10.1016/j.ijmultiphaseflow.2019.103085; geometry of S. Jahangir,
  W. Hogendoorn, C. Poelma (2018), Int. J. Multiphase Flow 106, 34-45.
- What is in the repository: the two profile files rewritten as one table,
  `examples/studies/venturi_delft/data/jahangir2019_void.csv` (CC0 allows
  it; the readme there says which station list belongs to which file).
- Quantities used: the time-averaged void profiles at six stations for
  σ = 1.0 and σ = 0.40, compared by `examples/studies/venturi_delft/compare.py`.

### 3q.2 Hord's cryogenic ogives (CV2b, check V13)

- Source: J. Hord, *Cavitation in liquid cryogens, III: Ogives*, NASA
  CR-2242, National Bureau of Standards, Boulder (1973), NASA Technical
  Reports Server 19730019421 (**verified**, 2026-12-12: public use
  permitted). Measurements.
- What is in the repository: three runs of liquid nitrogen on the 0.357-inch
  ogive typed from table A-3b (SI units), 312B, 312C and 312D: free-stream
  state, cavity length and the five wall pressures and temperatures with the
  sensor positions of figure 3.10, in
  `examples/studies/hord_ogive/data/hord1973_ogive_nitrogen.csv`; the body
  and tunnel dimensions of figures 3.10, 3.13 and 3.15 in
  `examples/meshes/hord_ogive.py`. Run 349B of liquid parahydrogen on the
  same ogive typed from table A-4b (SI units) in
  `examples/studies/hord_ogive/data/hord1973_ogive_parahydrogen.csv` (CV3).
  No pages, figures or text of the report.

### 3q.3 Correlation of the slot orifice (CV1)

- W. H. Nurick (1976), *Orifice cavitation and its effect on spray mixing*,
  J. Fluids Eng. 98, 681-687, doi:10.1115/1.3448452 (**verified**, the DOI
  resolves to the ASME article): C_d = C_c √K, the contraction coefficient of a sharp slot about 0.61.

### 3q.4 Injector nozzles (CV4, checks V10 to V12)

- Throttle U (V10): E. Winklhofer, E. Kull, E. Kelz, A. Morozov,
  *Comprehensive hydraulic and flow field documentation in model throttle
  experiments under cavitation conditions*, ILASS-Europe, Zurich (2001)
  (**to verify**: the proceedings could not be reached). The shape
  (301 to 284 µm over 1 mm, 300 µm deep, inlet edge of 20 µm) and the 13
  measured points of the mass flow against the pressure drop were read from
  the text and the vector figure 1 of arXiv:1810.03283 (**verified**), in
  `examples/studies/injector_nozzles/data/winklhofer_throttle_u.csv`. The
  simulations of that paper are not used.
- Spray C 210037 (V11): mass flow 10.1 g/s from 1500 to 60 bar at 70 °C, R.
  Payri, J. Gimeno, J. Cuisano, J. Arco (2016), *Hydraulic characterization
  of diesel engine single-hole injectors*, Fuel 180, 357-366 (**verified**,
  the author copy of the university's repository). The nominal shape is that
  of the ECN page.
- Spray A 210675 (V12): C_d, C_v and the estimate of C_a from the nozzle
  table of the ECN page, https://ecn.sandia.gov (**verified**).
- Both in `examples/studies/injector_nozzles/data/ecn_nozzles.csv`. The
  measured shapes (STL, wire frame) are not in the repository: their page
  states no licence to pass them on.

### 3q.5 Radial erosion rig of LEGI Grenoble (CV6, check V14)

- Shape and operating point (pipe 16 mm, gap 2.5 mm, inlet edge 1 mm, 31 m/s
  in the pipe, 10.1 bar at the outlet, cavitation number 0.9): A. Peters,
  U. Lantermann, O. el Moctar (2020), J. Fluid Mech. 894, A19
  (**verified**, read). The simulations of that paper are not used.
- Eroded places of the experiment: J.-P. Franc, M. Riondet, A. Karimi, G. L.
  Chahine (2011), *Impact load measurements in an erosive cavitating flow*,
  J. Fluids Eng. 133, 121301, as quoted by M. H. Arabnejad, U. Svennberg,
  R. E. Bensow (2021), Wear 464-465, 203529 (**verified**, read): on the
  plate 19 to 32 mm, on the upper wall 17 to 27 mm and from the pipe exit to
  11 mm. The deepest place at about 21 to 22 mm is quoted by the papers on
  this rig (**to verify** against the original
  paper, which could not be reached). Single numbers, no figures or files.

## 3r. Optics of fog droplets (fog track C9, D497)

### 3r.1 Refractive index of liquid water

- Source: G. M. Hale, M. R. Querry (1973), *Optical constants of water in
  the 200-nm to 200-µm wavelength region*, Appl. Opt. 12, 555-563,
  doi:10.1364/AO.12.000555 (**verified**, the DOI resolves to the article),
  liquid water at 25 °C. Measurements, taken from the copy in the
  refractiveindex.info database (`main/H2O/Hale.yml`; the database is in
  the public domain, CC0 1.0).
- What is in the repository: the 169 rows (λ, n, k) from 0.2 to 200 µm as
  the constant `WATER_HALE_QUERRY` in `crates/foehncraft-radiation/src/mie.rs`
  (CC0 allows it). The built-in Mie table is computed from them.

### 3r.2 Mie efficiencies of the unit test

- The series of Lorenz-Mie theory as written by C. F. Bohren and
  D. R. Huffman (1983), *Absorption and Scattering of Light by Small
  Particles*, Wiley, appendix A (the analytic solution; our own code).
- Reference values of the test `against_an_independent_code`: Q_ext, Q_sca
  and g of six spheres (x = 1 to 100, real and absorbing indices)
  printed by miepython 3.4.0 (S. Prahl, MIT licence), an independent
  implementation of the same analytic series after Wiscombe's MIEV0; the
  source was not read,
  only the package called. These are values of an exact solution, not of
  a flow solver (D201 does not apply).

### 3r.3 Exact slab with isotropic scattering

- The integral equation of the source function of a plane, grey, isotropically
  scattering slab between black walls (M. F. Modest, *Radiative Heat
  Transfer*, 3rd ed., Academic Press 2013, chapter 14), solved in
  `crates/foehncraft-radiation/src/exact.rs` (`slab_scattering`) with exact
  E-function integrals over piecewise-constant layers and Richardson
  extrapolation; an analytic reference, no data.

## 3s. Free jets (step 33, stage AS9, check V10)

- H. Ashkenas, F. S. Sherman (1966), *The structure and utilization of
  supersonic free jets in low density wind tunnels*, in Rarefied Gas
  Dynamics, Proc. 4th Int. Symp., vol. II, ed. J. H. de Leeuw, Academic
  Press, 84-105 (no DOI; **to verify** in the original): the Mach disk of
  a round sonic jet at x/D = 0.67 √(p₀/pₐ).
- S. Crist, P. M. Sherman, D. R. Glass (1966), *Study of the highly
  underexpanded sonic jet*, AIAA J. 4 (1), 68-71, doi:10.2514/3.3386 (the
  DOI resolves to the AIAA article): x/D = √(p₀/pₐ/2.4).

## 4. Rules for adding an entry

1. A value goes into the repository only when a test or a validation page
   quotes it, with its citation next to it.
2. Digitised values from a figure are marked as such and name the figure.
3. Full data sets, archives and fetch scripts are not added to the
   repository. Data needed for a validation run is downloaded in the
   project for that run only, and stays out of the repository.
4. A new entry needs a verified DOI or publisher page, or it is marked
   **to verify** until it is.
5. Reference numbers are measurements, direct numerical simulations
   (published scalar values with their citation, no data sets), published
   correlations and analytic solutions. Numbers computed by another
   RANS or CFD code, whether a solver's result on a benchmark page or the
   authors' own model result in a paper, are not used as targets (D201,
   decision of 2026-11-22). Direct numerical simulations stay an accepted
   class: D201 targets code-to-code RANS/CFD numbers, not DNS.
