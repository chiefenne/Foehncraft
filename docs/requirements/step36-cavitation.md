# Step 36: cavitation in the Euler–Euler two-fluid model (CV0 to CV7, D470 to D477)

Status: requirements and plan, 2026-12-11. All eight cards D470 to D477
answered by the maintainer on 2026-12-11. **Every stage starts only on the
maintainer's go.** CV0 merged; **CV1 implemented 2026-12-11** on the
integration branch ([gallery 407c](../gallery/multiphase.md#two-fluid-cavitation)):
V1 and V3 checked, V13 (Hord) moved to CV2 because it needs the properties
of liquid nitrogen and hydrogen. **CV2 implemented 2026-12-12** on the
integration branch ([gallery 407m](../gallery/multiphase.md#two-fluid-cavitation-venturi)):
the volume account closes (rate and volume sources corrected after each
pressure solve), the bubbles hold saturated vapour, the blending lets a
cell hold up to 99 % vapour, and V5 (the Delft venturi) is run against
the X-ray void fractions; the dense clouds of a slot at 8 kPa still
diverge, and V4, V7 and V13 move to a stage CV2b (data in figures only,
cryogen properties). **CV2b implemented 2026-12-12** on the integration
branch ([gallery 407n](../gallery/multiphase.md#two-fluid-cavitation-cryogen)):
the dense clouds were not a turbulence effect but drops of 0.1 mm that
held the light vapour too loosely (drops of 10 µm in the vapour-continuous
cells run the slot at 8 kPa through 4 ms); nitrogen and parahydrogen in the
liquid library with the saturated vapour density, a thermal bound of the
rate (the latent heat of a step takes the liquid at most to T_s(p)) and the
vapour's heat exchange implicit in the liquid temperature; V13
(Hord's ogive in liquid nitrogen, run 312D) run at steps of 1 µs (the
liquid under the cavity 0.67 K colder, Hord 1.60 K; cavity 1.86 cm, Hord
1.52 cm: the thermal delay in sign, about half its size); V5 at σ = 0.40 run for
20 ms (the sheet still grows). V4 and V7 deferred by the maintainer
(2026-12-12): figures of a bulletin this machine cannot fetch; raw
listings under a no-commercial-reproduction note. **CV3 implemented
2026-12-21** ([gallery 454](../gallery/multiphase.md#two-fluid-cavitation-thermal)):
liquid parahydrogen on the ogive (run 349B) gets the wall temperatures
right (0.49 K of cooling at the first thermocouple, as measured); the
nitrogen runs 312B, 312C and 312D run through with a momentum relaxation
switched on where the sheet forms, and cool the wall by about half of
Hord's; turbulent heat diffusion is ruled out, the cause is the cell-mean
liquid at the cavity surface. **CV4 implemented 2026-12-24, CV5 (propeller),
CV6 and CV7 2026-12-25**; open are Twist-11, the size groups (MP6) and the
deferred V4 and V7. The assessment (model families, what the
code has, data, risks) is the [cavitation assessment](../assessments/cavitation-model.md);
its sections 1 to 9 are the first draft (mixture transport on the volume of
fluid as the lead), sections 10 and 11 the decisions that stand.

Scope: pressure-driven vapour formation and collapse in liquids (water,
fuels, cryogens) for nozzles, orifices, hydrofoils, pumps and propellers, and
the link to the fuel spray. The labels CV0 to CV7 map onto existing stages:
MP5b and MP5c (prerequisites), MP6 and MP5f (later multiphase stages) and
SP6 / the injector devices of step 28. No new L row: L3 carries it.

## 1. What was decided

| Id | Question | Decision |
|---|---|---|
| D470 | Lead approach | **Euler–Euler two-fluid model** (the vapour is a dispersed phase of the two-fluid model of MP3 to MP5e), not the mixture transport on the volume of fluid, not an equilibrium form on the all-speed solver. The VOF mass transfer and the barotropic / equilibrium forms stay documented as later options |
| D471 | Mass transfer and bubble size | Rayleigh–Plesset rate on the interfacial area of the vapour phase, with a **transported bubble number density** that sets the size (nuclei inflow and activation, growth, collapse); MP6 size groups may replace it later |
| D472 | Turbulence | **Wait for the per-phase turbulence of MP5b** (own k and ω per phase); no Reboud-type damping of the liquid's eddy viscosity as a separate switch. MP5b is merged on the integration branch (109aa0f, gallery 375c) |
| D473 | Thermal and compressible vapour | **Build on MP5c from the start**: enthalpy per phase, IF97 and ideal-gas properties, compressible phases, flashing; thermal cavitation and flash boiling are checks of the first stage |
| D474 | Place in the multiphase order | MP5b, MP5c, **CV0 to CV2 and CV4**, then MP6 (size groups), then MP5f (rotating zones, ranks, GPU) |
| D475 | Nozzle and spray | **One-way hand-over file**: a nozzle run writes C_d, C_a, exit velocity and exit vapour fraction per hole; the injector table reads them (KH-ACT already takes `area_contraction`) |
| D476 | Validation set of the first milestone | Core open set: pressure-step box and Nurick orifice (exact), Rouse–McNown hemisphere, Delft venturi (CC0 void fraction), NACA 66, Hord cryogenic (thermal); Winklhofer throttle and ECN Spray C and D with the nozzle link (CV4). Twist-11 (3D) after MP5f |
| D477 | Order of the later stages | Erosion indicators (CV6), then pumps and propellers on MP5f (CV5), then Euler–Lagrange nuclei and the hybrid (CV7) |

## 2. What the code has today (dev-integration 647c2d6)

Rechecked in the code (see the assessment, section 2, for the VOF and
all-speed rows).

- **Ready:** the two-fluid model with N dispersed phases, drag by partial
  elimination, one volume-continuity pressure, bounded second-order transport
  of the fractions with exact sum, virtual mass, restart (MP5a), blending of the
  continuous phase and the N×N drag solve (MP5e), per-phase turbulence with the
  bubble-induced sources (MP5b), and the mass-transfer path of wall boiling: a
  rate Γ (kg/(m³ s)) enters α as Γ/ρ_v and the volume continuity as
  Γ (1/ρ_v − 1/ρ_l) (`twofluid_boiling.rs`, MP4). Vapour pressure functions for
  water (IAPWS-IF97) and four fuels (Wagner fits, `kernels/liquids.rs`).
  KH-ACT of the spray takes the area contraction C_a.
- **Missing for cavitation:** a rate from the pressure (p_v − p), its implicit
  linearisation in the pressure rows (the boiling rate lags one step), a
  transported bubble number density, enthalpy and compressibility per phase
  (MP5c), a liquid equation of state (Tait or table) for collapse.
- **Refused by the two-fluid model today (TWF002):** steady runs, BDF2, VOF,
  species, sprays, immersed bodies, regions, the coupled algorithm, rotating
  zones and sliding interfaces, moving meshes, periodic boundaries; one process;
  the GPU entries are built but were never run on a GPU. Cavitation cases are
  built inside these limits (transient, one process) until MP5f.

## 3. Model (planned)

Per phase k (l liquid, v vapour), the equations of MP3 with the mass transfer Γ
between liquid and vapour:

- ∂(α_v ρ_v)/∂t + ∇·(α_v ρ_v u_v) = Γ, with Γ = −Γ_l for the liquid;
- volume continuity of the pressure: ∇·(α_l u_l + α_v u_v) = Γ (1/ρ_v − 1/ρ_l);
- **Rate** (inertially controlled bubble growth and collapse, Rayleigh 1917,
  Plesset 1949): Γ = sign(p_v − p) ρ_v a_i √(2/3 |p_v − p|/ρ_l), with the
  interfacial area per volume a_i = 6 α_v/d and d = (6 α_v/(π n))^⅓;
  vaporisation from nuclei: a_i of the nucleus population until α_v is
  established; limits so that the rate never takes more than the cell holds;
- **number density**: ∂n/∂t + ∇·(n u_v) = S_nuc − S_coll, with nuclei
  activation where p < p_v (n₀, d₀ given), conserved bubble number at
  collapse down to a floor size; d bounded between d₀ and a cap;
- **thermal** (with MP5c): p_v = p_sat(T_l) (IAPWS-IF97, Wagner fit for fuels),
  Γ takes its latent heat from the liquid and gives it back at collapse, the
  vapour density follows p and T;
- the drag, lift, wall and dispersion forces of the vapour take d from the
  number density and fade with the liquid's weight (MP5e blending), so that
  sheet cavities (α_v → 1) stay in the range of the model;
- the pressure rows carry ∂Γ/∂p implicitly (a diagonal term, Senocak and Shyy
  2002 in the one-fluid form).

Keys, planned (fixed here so that the stages and the tools can rely on them):
`[two_fluid.cavitation]` with `phase` (the vapour phase), `vapour_pressure` (a
number, or `{ liquid = "water" }` from the temperature), `nuclei_density`,
`nucleus_diameter`, `maximum_diameter`, `condensation_floor`; outputs: field
`vapour_fraction`, `bubble_number`, `bubble_diameter`, `mass_transfer`; file
`cavitation.csv` (vapour volume, vaporised and condensed mass, minimum p − p_v,
cavity length along a named line). Diagnostics: family `CAV` (CAV001 settings,
CAV002 unsupported combination, CAV003 vapour pressure out of the range of its
fit).

## 4. Stages

| Stage | Content | Builds on | Code | Runs |
|---|---|---|---|---|
| (MP5b) | Per-phase turbulence | MP5a, MP5e | **merged** | – |
| (MP5c) | Full enthalpy per phase, IF97 and ideal gas, flashing | MP4, MP5 | not sized yet (1 to 2 h in its plan) | not sized yet |
| CV0 | This page, D470 to D477, assessment, L3 row | – | 0.3 to 0.5 h | – |
| CV1 | `[two_fluid.cavitation]`: rate, number density, Γ implicit in the pressure rows, on the MP5c phase states; checks V1 (pressure-step box), V3 (Nurick) (**implemented 2026-12-11**; V13 moved to CV2) | MP4, MP5, MP5c | 5 to 7 h | 2 to 3 h |
| CV2 | V4 (Rouse–McNown), V5 (Delft venturi), V7 (NACA 66) with the MP5b turbulence, blending for sheet cavities, cryogen properties and V13 (Hord); gallery, cases, recipes (**implemented 2026-12-12**: consistent volume account, saturated vapour, blending to 99 %, V5 at σ = 1.0; V4, V7, V13 and the divergence of dense clouds moved to CV2b) | CV1, MP5b | 1 to 2 h | 3 to 5 h |
| CV2b | Dense vapour clouds (the slot at 8 kPa diverges with k-ω SST after about 3 ms, laminar it runs on: the turbulence in the cloud), V4 (Rouse–McNown, data digitised from the figures), V7 (NACA 66), cryogen properties and V13 (Hord) (**implemented 2026-12-12**: dense clouds run with drops of 10 µm, laminar broke too; nitrogen and parahydrogen, `density = "saturated"`, thermal bound of the rate; V13 run: liquid 0.67 K colder under the cavity, Hord 1.60 K; V5 at σ = 0.40 run 20 ms; V4 and V7 deferred by the maintainer) | CV2 | about 2 h | about 3 h |
| CV3 | Thermal cavitation done properly: the nitrogen gap of V13, runs 312B and 312C, a parahydrogen case (Hord's run 349B) (**implemented 2026-12-21**, [gallery 454](../gallery/multiphase.md#two-fluid-cavitation-thermal): hydrogen wall temperatures as measured; every run passes the sheet onset with a momentum relaxation scheduled there; nitrogen's delay about half of Hord's in all three runs, cause the cell-mean liquid at the cavity surface, a model of that layer needs its own card) | CV2b | about 1 h | about 5 h |
| CV4 | Nozzle hand-over file, injector table reader; V10 (Winklhofer), V11 and V12 (ECN Spray C, A) (**implemented 2026-12-24**, [gallery 502](../gallery/multiphase.md#injector-nozzle-handover): `[[output.nozzle]]` writes `nozzle.json`, `nozzle_file` of an injector reads it; throttle +3 to +7 % in mass flow and choked from about 70 bar as measured, Spray C 10.36 g/s against 10.1 measured, Spray A C_d 0.904 against 0.90) | CV1, CV2, SP6, step 28 | 1.5 to 2 h | 2 to 4 h |
| MP6, MP5f | Size groups; rotating zones, ranks, GPU (**rotating zones implemented 2026-12-25** as the part CV5 needs, with turned periodic pairs for one blade passage, [gallery 551](../gallery/multiphase.md#two-fluid-rotating-zone); sliding interfaces, ranks, GPU and the size groups open) | MP plan | not sized yet | not sized yet |
| CV6 | Erosion indicators (collapse energy, its share on every wall face, aggressiveness); V14 (**implemented 2026-12-25**, [gallery 554](../gallery/multiphase.md#cavitation-erosion): on the LEGI rig the strongest attack at 14.4 mm, deepest damage measured at about 22 mm; the sheet of the wedge collapses as a whole; compressible water needed) | CV2 | – | – |
| CV5 | Pumps and propellers (PPTC), Twist-11 in 3D (**propeller implemented 2026-12-25**, [gallery 561](../gallery/multiphase.md#cavitating-propeller): VP1304 at J = 1.019, K_T −0.4 % and K_Q −0.8 % with cavitation (measured −1.8 % and −0.7 %), K_T 0.387 without on the finer mesh (measured 0.387); Twist-11 not run) | MP5f | – | – |
| CV7 | Euler–Lagrange nuclei, hybrid with the dispersed vapour (**implemented 2026-12-25**, [gallery 558](../gallery/multiphase.md#cavitation-nuclei): `[nuclei]` with the equation of Keller and Miksis per parcel, `[nuclei.hybrid]`; in the slot orifice Blake's threshold sorts the sizes; the hybrid makes the sheet from nuclei; no measurement compared) | particles, CV2 | – | – |

First milestone CV0 to CV2 and CV4: about 8 to 11.5 h of code and 7 to 12 h of
runs after MP5c; long runs are tracked background tasks.

## 5. Validation (set before code)

| # | Case | Type | Data | Stage |
|---|---|---|---|---|
| V1 | Box with a pressure step: α_v(t) against the ODE of the rate | exact | analytic | CV1 |
| V3 | Sharp-edged orifice: discharge coefficient C_c √((p_in − p_v)/(p_in − p_out)) | correlation | Nurick 1976 | CV1 |
| V13 | Cryogenic ogive: temperature depression in the cavity | measurement | Hord, NASA CR-2242 (1973, ogives; CR-2156 is the hydrofoil report) | CV2b, CV3 (runs 312B, 312C, hydrogen 349B) (moved from CV1: needs cryogen properties) |
| V4 | Hemispherical head form, pressure coefficient at several cavitation numbers | measurement | Rouse and McNown 1948 | deferred 2026-12-12 (source not reachable here) |
| V5 | Axisymmetric venturi, re-entrant jet and bubbly shock, void fraction by X-ray tomography | measurement | Jahangir et al. 2018, 2019; 4TU data sets (the void fraction set is CC0; the licence of the nozzle set is still to read) | CV2 |
| V7 | NACA 66 hydrofoil, pressure under a sheet cavity | measurement | Shen and Dimotakis 1989 | deferred 2026-12-12 (raw listings, no-commercial-reproduction note) |
| V10 | Throttle channel: flow rate, pressure, vapour (done: mass flow at drops of 45, 60, 65, 70 and 80 bar) | measurement | Winklhofer et al. 2001 | CV4 |
| V11, V12 | ECN Spray C (cavitating) and Spray A nozzles: C_d, C_a, exit vapour | measurement | ecn.sandia.gov; the geometry is never shipped in the repository (no redistribution licence); the public cases use round holes of rounded sizes (done) | CV4 |
| V14 | Radial nozzle of LEGI Grenoble at σ = 0.9: eroded radii of the plate (19 to 32 mm) and of the upper wall | measurement | Franc et al. 2011, quoted by Arabnejad et al. 2021 | CV6 (run; 7 to 8 mm too close to the inlet) |
| V8 | Twist-11 hydrofoil in 3D, shedding frequency | measurement | Foeth 2008 | after MP5f |
| V15 | Potsdam propeller VP1304 (PPTC): thrust and torque with and without cavitation, case 2.3.1 | measurement | SVA Potsdam, reports 3752 and 3753, smp'11 workshop (downloaded by the user; not in the repository) | CV5 (J = 1.019 run) |

Every stage puts at least one of its cases in the gallery with 1 to 3
colourful field images (vapour fraction, pressure coefficient, void profile),
a case in `examples/cases/` and a recipe. Only published numbers and
CC0 or equivalent data go into the repository.

## 6. Risks

| Risk | Mitigation |
|---|---|
| Pure-vapour cells (α_l → 0) of a sheet cavity starve the liquid momentum row | MP5e blending and the fraction floors; the venturi sheet is the first test of CV2 |
| Closure forces of bubbly flow on vapour sheets | fade them with the liquid's weight (MP5e); report the sensitivity |
| Stiff density ratio 10⁴ to 10⁵ and the lagged rate | Γ implicit in p, the rate inside the outer iterations, bounded α source |
| Cost: a momentum solve per phase, transient BDF1, one process | cases at 2D and axisymmetric size first; 3D after MP5f |
| Little measured slip data for vapour clouds | the venturi void fraction (V5) discriminates; say what is not validated |
| Constants tuned to cases | n₀ and d₀ fixed at literature values; report the sensitivity, never fit per case |

## 7. References

Verified against the publisher or institutional record unless marked
*(to check)*. No code from other CFD software (D201).

- Rayleigh, Lord (1917) On the pressure developed in a liquid during the
  collapse of a spherical cavity. Phil. Mag. 34, 94–98.
- Plesset, M. S. (1949) The dynamics of cavitation bubbles. J. Appl. Mech. 16,
  277–282.
- Brennen, C. E. (1995) Cavitation and Bubble Dynamics. Oxford University
  Press.
- Schnerr, G. H. & Sauer, J. (2001) Physical and numerical modeling of
  unsteady cavitation dynamics. 4th Int. Conf. Multiphase Flow (ICMF),
  New Orleans.
- Senocak, I. & Shyy, W. (2002) A pressure-based method for turbulent
  cavitating flow computations. J. Comput. Phys. 176, 363–383.
- Zwart, P. J., Gerber, A. G. & Belamri, T. (2004) A two-phase flow model for
  predicting cavitation dynamics. 5th ICMF, Yokohama.
- Coutier-Delgosha, O., Fortes-Patella, R. & Reboud, J.-L. (2003) Evaluation
  of the turbulence model influence on the numerical simulations of unsteady
  cavitation. J. Fluids Eng. 125, 38–45.
- Ganesh, H., Mäkiharju, S. A. & Ceccio, S. L. (2016) Bubbly shock propagation
  as a mechanism for sheet-to-cloud transition of partial cavities. J. Fluid
  Mech. 802, 37–78.
- Nurick, W. H. (1976) Orifice cavitation and its effect on spray mixing.
  J. Fluids Eng. 98, 681–687.
- Jahangir, S., Hogendoorn, W. & Poelma, C. (2018) Dynamics of partial
  cavitation in an axisymmetric converging-diverging nozzle. Int. J. Multiphase
  Flow 106, 34–45; Jahangir, S., Wagner, E. C., Mudde, R. F. & Poelma, C.
  (2019) Void fraction measurements in partial cavitation regimes by X-ray
  computed tomography. Int. J. Multiphase Flow 120, 103085,
  doi:10.1016/j.ijmultiphaseflow.2019.103085 (verified 2026-12-12).
- Hord, J. (1973) Cavitation in liquid cryogens, III: Ogives. NASA CR-2242,
  National Bureau of Standards, Boulder (NTRS 19730019421, public use
  permitted); II: Hydrofoil, NASA CR-2156 (1973).
- Rouse, H. & McNown, J. S. (1948) Cavitation and pressure distribution, head
  forms at zero angle of yaw. Studies in Engineering, Bulletin 32, State
  University of Iowa.
- Shen, Y. T. & Dimotakis, P. E. (1989) The influence of surface cavitation on
  hydrodynamic forces. 22nd American Towing Tank Conference *(to check)*.
- Winklhofer, E., Kull, E., Kelz, E. & Morozov, A. (2001) Comprehensive
  hydraulic and flow field documentation in model throttle experiments under
  cavitation conditions. ILASS-Europe 2001, Zurich *(to check)*.
- Franc, J.-P., Riondet, M., Karimi, A. & Chahine, G. L. (2011) Impact load
  measurements in an erosive cavitating flow. J. Fluids Eng. 133, 121301.
- Arabnejad, M. H., Svennberg, U. & Bensow, R. E. (2021) Numerical assessment
  of cavitation erosion risk using incompressible simulation of cavitating
  flows. Wear 464–465, 203529.
- Foeth, E.-J. (2008) The structure of three-dimensional sheet cavitation.
  PhD thesis, TU Delft.
- Som, S. & Aggarwal, S. K. (2010) Effects of primary breakup modeling on
  spray and combustion characteristics of compression ignition engines.
  Combust. Flame 157, 1179–1193 *(page numbers to check)*.
- Payri, R., Garcia, J. M., Salvador, F. J. & Gimeno, J. (2005) Using spray
  momentum flux measurements to understand the influence of diesel nozzle
  geometry on spray characteristics. Fuel 84, 551–561.
- Payri, R., Gimeno, J., Cuisano, J. & Arco, J. (2016) Hydraulic
  characterization of diesel engine single-hole injectors. Fuel 180, 357–366.
- Keller, J. B. & Miksis, M. (1980) Bubble oscillations of large amplitude.
  J. Acoust. Soc. Am. 68, 628–633.
- Johnson, V. E. & Hsieh, T. (1966) The influence of the trajectories of gas
  nuclei on cavitation inception. 6th Symposium on Naval Hydrodynamics,
  Washington *(pages to check)*.
- Hsiao, C.-T. & Chahine, G. L. (2004) Prediction of tip vortex cavitation
  inception using coupled spherical and nonspherical bubble models and
  Navier–Stokes computations. J. Mar. Sci. Technol. 8, 99–108.
- Hsiao, C.-T., Ma, J. & Chahine, G. L. (2017) Multiscale two-phase flow
  modeling of sheet and cloud cavitation. Int. J. Multiphase Flow 90,
  102–117.
- Ghahramani, E., Ström, H. & Bensow, R. E. (2021) Numerical simulation and
  analysis of multi-scale cavitating flows. J. Fluid Mech. 922, A22.
- Hairer, E. & Wanner, G. (1996) Solving Ordinary Differential Equations II:
  Stiff and Differential-Algebraic Problems. 2nd ed., Springer.
- Barkmann, U., Heinke, H.-J. & Lübke, L. (2011) Potsdam Propeller Test Case
  (PPTC), test case description. 2nd Int. Symposium on Marine Propulsors
  (smp'11), Hamburg; SVA Potsdam reports 3752 (open water) and 3753
  (cavitation), https://www.sva-potsdam.de.
