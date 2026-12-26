# Step 35: solid fuels and fluidized bed furnaces (BFB-0 to BFB-10, D457 to D468)

Status: requirements and plan, 2026-12-10. All twelve cards D457 to D468
answered by the maintainer on 2026-12-10, each with the recommended option.
Every stage starts only on the maintainer's go. Built on the integration
branch: BFB-1 (gallery furnace-age-bfb1), BFB-3a and BFB-3c (gallery 406r,
406s), BFB-2a, BFB-2b and BFB-2c with the eddy dissipation model (gallery
406d, 406e, 406g; section 3a), our own fit of the CO burnout BFB-2d
(gallery 406u; section 3a), the reacting furnace with local-WSGG
radiation (gallery 406t; section 3b), the solid fuel particle kernel
with its single-particle tool, BFB-5 (gallery 406k; section 3c), and
the generic volume sources of BFB-4a (gallery 406h; section 3d), and
the reduced bed at its preset temperature coupled to the freeboard,
BFB-6a (gallery 406o; section 3e).

Scope: a general-purpose solid fuel capability (drying, devolatilisation,
char oxidation, ash; reduced-order beds; reacting solid parcels; particle
radiation), first applied to a staged bubbling fluidized bed (BFB) furnace
burning refuse-derived fuel (RDF/SRF). The same models serve biomass,
pulverised coal, waste, grates, calciners (L31), pyrolysis and gasification.
Only the bed model, case presets and the demonstrator are BFB-specific.

This page does not start a new roadmap. The labels BFB-0 to BFB-10 map onto
the existing stages of the [steam furnace path](../assessments/steam-furnace-development-path.md)
(SF5, SF9, SF16), the [radiation path](../assessments/radiation-advanced-models-path.md)
(RA2, RA4, RA5), the [hydrogen plan](hydrogen-first-reacting-flows.md) (PaSR,
local EDC of H3), L28 and L31 (section 3). Public examples use generic
geometry and generic fuels only (D457).

## 1. Four levels

| Level | What the CFD solves | What represents the fuel |
|---|---|---|
| 1 Thermal surrogate | RANS, low-Mach variable density, buoyancy, energy, radiation, walls | prescribed volumetric heat release by zone; bed as an equivalent inlet at the bed surface |
| 2 Reacting gas phase | + species and finite-rate chemistry (EDM, EDC, PaSR), radiation from the local composition | an equivalent gas stream from the bed (fuel surrogate tool) |
| 3A Reduced-order bed | as 2 | a 0D / multi-zone bed model on the shared solid fuel kernel, coupled to the freeboard |
| 3B Reacting parcels | as 2 | + fuel, char and ash parcels in the freeboard, particle radiation |
| 4 Dense gas–solid | assessment only (D466: MP-PIC on the parcel layer) | — |

The dense bed is never a dilute parcel cloud and, in Levels 1 to 3, not a
porous zone: it is a boundary (Levels 1, 2) or a reduced-order model (3A).

## 2. What the code has today (dev-integration dbe589d)

Rechecked in the code, not from the feature list.

- **Ready:** RANS (k-ε, SST), low-Mach variable density (7c), buoyancy (7b),
  temperature-dependent properties, `[energy] source` expressions and
  `[[energy.sources]]`, inlet profiles, Monte Carlo radiation with WSGG,
  FSCK and SLW, CHT walls with contact resistance, circuits behind walls
  (SF7c), species (SF1), mechanisms and the RODAS3 kernel (SF2), EDM and EDC
  (SF3), the mixture h_s energy form, the first-law ledger, Lagrangian
  parcels with steady two-way coupling, wet-solid parcels.
- **Refused combinations that matter here:**
  - radiation needed a solid region (RAD001); lifted by BFB-3a (gallery
    406r): a case without solid regions radiates on its own mesh, so species
    and radiation can now meet in one case (species still refuse solid
    regions, SPE002, BFB-3b);
  - passive scalars are refused on the variable density (`density.rs`): no
    mean age of fluid in a furnace;
  - expressions know x, y, z, t but no fields (`expr.rs`): no temperature-
    dependent scalar source;
  - radiation, WSGG, FSCK and SLW used one prescribed composition; BFB-3c
    (gallery 406s) adds `composition = "local"` for WSGG (FSCK and SLW
    still one composition);
  - chemistry refuses parcels (CHM003, `chemistry/flow.rs`); the mixture
    h_s form is off with parcels; a parcel cloud has one vapour species;
  - runs on ranks refuse gravity, regions, chemistry, sprays and circuits
    (`ranks.rs`); radiation is not on ranks.
- **Missing:** solid fuel conversion, bed models, particle radiation,
  generic user mass/species sources, gas tracer parcels and residence-time
  statistics.
- **Not on the path:** the porous-region limits (POR002), because the bed is
  not a porous zone here.

## 3. Stages

Kinds: S case setup, I integration of existing models, N new model.
Sizes are agent code time; runs separately.

| Stage | Content | Kind | Maps onto | Code | Runs |
|---|---|---|---|---|---|
| BFB-1a | Passive scalars on the variable density; mean age of fluid (Ghirelli & Leckner 2004); field variables T and Y in scalar and energy source expressions; exposure scalars (time above a temperature, age since the last air injection) | I | new | 60–90 min | minutes |
| BFB-1b | Generic staged furnace, thermal surrogate: bed-surface inlet, staged air, flue gas recirculation, zone heat release, refractory and membrane wall region, WSGG with a mean composition, first-law check | S | SF5 pattern | 30–45 min | 1–2 h |
| BFB-1c | Residence-time distribution by pulse; gas tracer parcels with temperature history; tool `residence.analyse` | N | parcel kinds (D465) | 60–90 min | minutes |
| BFB-3a | Radiation in single-fluid cases: wall emissivity with the wall's thermal condition (temperature, flux, convective, contact resistance, circuits), no artificial solids (D460) | I | SF4/SF5 | 60–90 min | 30 min |
| BFB-3b | Species with solid regions (the SPE002 item of SF5) | I | SF5 | 90–120 min | 30 min |
| BFB-3c | WSGG from the local H₂O and CO₂ (ratio-dependent sets), bounds and counters; local FSCK/SLW through RA4 part 3 | N | RA2, RA4 | 60–90 min | 30 min |
| BFB-2a | Fuel surrogate tool `fuel.surrogate` (CLI, Python, MCP): element- and energy-closing volatile split, measured and assumed inputs marked (D464) | N | new | 45–60 min | minutes |
| BFB-2b | Reduced mechanism study: Jones–Lindstedt, Westbrook–Dryer and their refits for diluted conditions against GRI-Mech 3.0 in 0D (D461) | I | SF2, D361 | 30–45 min | 30–60 min |
| BFB-2c | Reacting staged furnace: EDM start, EDC and PaSR reference, local-composition radiation | S/I | SF3, SF5 | 30 min | 1–2 h |
| BFB-4a | Generic conservative sources `[[sources]]`: mass with its composition, temperature and velocity; species; energy; momentum; explicit and implicit parts; ledger exchange pairs | N | D119, D122 | 90–120 min | minutes |
| BFB-4b | Mixture h_s form with parcels; several released species per parcel | I | D150 | 60–90 min | 30 min |
| BFB-5 | Solid fuel conversion kernel (`no_std`, D462): moisture, several volatile fractions, char, ash; drying, devolatilisation (single step, two competing rates, parallel fractions), char kinetic–diffusion with CO/CO₂ split, optional gasification; reference enthalpies from the heating value; tool `foehn fuel particle` | N | SF16, D120, L28, L31 | 2–3 h | minutes |
| BFB-6a | 0D bed with a preset bed temperature first, a computed bed temperature second (D463); coupling to the freeboard every N iterations like SF7c | N | L31 bed pattern | 90–120 min | 1–2 h |
| BFB-6b | Multi-zone / bubble–emulsion bed, elutriation | N | — | 90–120 min | 1 h |
| BFB-7 | Parcel kinds droplet, wet solid, solid, fuel, tracer on one layer (D465); fuel parcels on the BFB-5 kernel; chemistry with parcels (CHM003 lifted by solving the coupling, not by removing the check) | I/N | SF16, L28 | 3–4 h | 1–2 h |
| BFB-8a | Particle absorption and emission in the Monte Carlo transport | N | RA5 | 90–120 min | 30–60 min |
| BFB-8b | Thermally thick particles: radial conduction, drying and pyrolysis fronts, Biot check | N | — | 90–120 min | minutes |
| BFB-9 | Generic BFB furnace demonstrator: operating points, air staging, recirculation, temperature and residence time, wall fluxes, burnout | S | SF9 | 60 min + meshing | 2–4 h; 3D on ranks not sized |
| BFB-10 | Level 4 assessment (MP-PIC first, D466) | — | MP-PIC of L31 (the parcel layer: #549, `[spray.dense]`) | doc | — |

Before the 3D BFB-9: an MPI stage that lifts gravity, regions, chemistry,
sprays and radiation on ranks, shared with SF9 (D467). New kernels are
cell- or parcel-local and `no_std` so that the GPU follows without rework;
no GPU or ranks claim per combination until tested.

```
BFB-1a → BFB-1b ; BFB-1a + BFB-7 (tracer kind) → BFB-1c
BFB-3a → BFB-3c ; BFB-3b (SF5)
BFB-2a → BFB-2b (with H3 merged) → BFB-2c (with 3a, 3c)
BFB-4a → BFB-4b ; BFB-2a + BFB-4a → BFB-5 → BFB-6a → BFB-6b
BFB-5 + BFB-4b → BFB-7 → BFB-8a ; BFB-5 → BFB-8b
all mandatory stages + MPI stage → BFB-9 → BFB-10
```

First builds (D459): two threads in parallel, BFB-1 and BFB-3a/3c.

### 3a. BFB-2: what was built and found (2026-12-10)

- **BFB-2a, `fuel.surrogate`:** elements to round-off, heating value
  exactly. Finding: with CH₄ the only hydrocarbon the elements of a fuel fix
  the heating value its gas can carry within about 3 % (20.8 to 21.4 MJ/kg
  dry for the generic RDF; 20.5 to 22.9 with C₂H₄); the tool refuses a value
  outside that band with FUE001 and names it. The bed stream at the preset
  temperature closes its elements and reports the heat the bed gives off.
- **BFB-2b, mechanisms:** the refits of Andersen et al. (2009) as
  reproduced by Galletti et al. (2013), table 2. The printed hydrogen pair of
  JL-oxy is off K_c by 152, 29 and 12 times at 1000, 1500 and 2000 K (a 0D
  reactor overshot its equilibrium by up to 170 K); maintainer's choice
  (card, 2026-12-10): the forward step as printed, the reverse from K_c. The
  original paper's table was not checked (not reachable from here). Against
  GRI-Mech 3.0 over the acceptance matrix: the equilibrium band of 20 K holds
  up to 5 % O₂ (25 K at 10 %, 92 K in air, no dissociation); the burnout band
  (a factor 1.5 from the CO peak) is not held by any global scheme
  (Jones–Lindstedt 5 to 50 times too fast, Westbrook–Dryer oxy near the band
  at φ = 1 and 4 to 6 times too slow lean). Our own refit: BFB-2d below.
- **BFB-2c, staged furnace with the EDM:** 6.89 MW released against the
  6.87 MW the bed gas carries, first law 0.2 %. References with
  finite-rate chemistry over `jones-lindstedt-4` (JL-oxy is too stiff for
  the cell reactors of EDC and PaSR): EDC 6.925 MW and PaSR (C_mix 0.1)
  6.934 MW, exit temperature within 10 K and exit CO within 10 % of the
  EDM. The EDM burns the premixed bed gas at the mixing rate of the
  assumed bed turbulence instead of its kinetics (a known flaw of the
  model): 60 % of its CH₄ is left at 2.5 m against 14 to 19 %, and 2 to 5 %
  of the heat release moves above the secondary air (the bed gas holds
  only half the oxygen its fuel needs). PaSR with the default C_mix 0.5
  does not go out but leaves 15 times the CO at the exit (1.6·10⁻³): the
  constant moves the burnout more than the closure does; measured furnace
  CO is needed to set it. Found and fixed: mass-flow inlets
  with the low-Mach variable density took the start density (2.4 times the
  air flow). Open: a 3D furnace with nozzles, a computed bed (BFB-6a).
- **BFB-2d, our own fit of the CO burnout (2026-12-11):** the mechanism
  `fuel-gas-gri-refit`, one-way steps (gallery 406u). The CO oxidation is
  refitted to GRI-Mech 3.0 over the BFB-2b matrix (Nelder–Mead,
  `tools/data/fuel_gas_refit.py`): first order in O₂ (Andersen: 0.25),
  4.6 kcal/mol, no H₂O order (a fitted negative order would stop the step
  in dry gas under the kernel's regularised orders). A fitted water-gas
  shift pair and the steam reforming step of Jones & Lindstedt let rich gas
  reach its equilibrium, and all reverse steps come from K_c. The burnout
  band (a factor 1.5) holds in 55 of 96 lean and stoichiometric states from
  1100 K (westbrook-dryer-oxy-h2: 19) and in 25 of 36 hold-out states (6).
  The median ratio is 1.15 (2.49). Rich gas ends within 12 K of
  GRI-Mech 3.0 at 5 s (91 K). Finding: the burnout time of a rich state is
  ill-posed, since GRI-Mech 3.0's own values jump by factors up to 10⁴
  between neighbouring states; rich states are judged by their end state.
  In the furnace with the EDM: 6.89 MW, exit 1516 °C, CO 2.0·10⁻⁴ (1.1·10⁻⁴),
  with chemistry relaxation 0.05 (0.1 swung the heat release by ±4.6 %).
  Open: lean gas at 2 to 5 % O₂ (1.3 to 3.4 times slow), some states at
  1100 K (3 to 8 times fast), no flow-reactor measurements.

### 3b. BFB-3: the reacting furnace radiates (2026-12-11)

- **Case:** the furnace of BFB-2c with `[radiation]`, WSGG (Bordbar 2014)
  of the local H₂O and CO₂, membrane walls at 300 °C with ε = 0.8, the bed
  surface a black opening at 850 °C, the air slots at 200 °C, the exit at
  500 °C (gallery 406t).
- **Result (EDM):** the exit is about 430 K cooler than without radiation
  (about 1070 against 1511 °C); the walls take 2.8 to 2.9 MW, about 41 % of
  the heat release, 95 % of it by radiation (0.21 MW by convection
  without); the exit opening takes 0.43 to 0.46 MW. New output
  `radiation_walls.csv` (per wall face, absorbed, emitted and net).
- **Found and fixed:** the running mean of the absorbed powers with the
  emission linearised about the call temperatures does not conserve
  energy while the temperatures move. With the swinging EDM the gas gave
  off 0.9 % more than the surfaces took, averaged over the iterations; with
  the slowly drifting EDC, 4.4 %. The new key `[radiation] conserve = true`
  scales the mean absorbed powers before every energy solve to the
  emission of the last solve: 0.2 % with the EDM (band 0.5 %, set before
  the run). Off by default (existing cases unchanged).
- **Found:** the plume between the opposed slots is bistable; the noise of
  the bundles tips it to either side after about 1500 iterations (a
  lopsided start does so without radiation), with the same totals within
  0.3 %. EDC with radiation before `conserve` (2000 iterations, 24
  minutes) gave a cooler exit (910 °C) and a heat release that oscillated
  by ±0.25 MW over about 175 iterations. Rerun with `conserve` (12-11,
  3000 iterations, 52 minutes on 2 threads): gas minus surfaces 0.40 % over
  the first 2000 iterations and 0.15 % over all 3000 (band 0.5 %), heat
  release at the renewals 6.95 MW (standard deviation 0.015 MW over the last
  500 iterations), 2.99 MW of radiation into the walls and exit 1051 °C
  after 2000 iterations, close to the EDM (1072 °C). The 910 °C was energy
  that the unconserved coupling lost. Not steady yet: the exit wanders
  between 1010 and 1068 °C over about 1000 iterations, the fine-structure
  reactor fails in 25 to 76 of 3840 cells per renewal, and at iteration
  3000 the energy equation takes 6.55 MW from the reactions against 6.93 MW
  at the last renewal (0.3 % apart after 2000 iterations; cause not found
  yet). It is a reference, not part of the check.
- **Open:** comparison with measured furnace data (D468), a 3D furnace,
  radiation on ranks.

### 3c. BFB-5: one solid fuel particle on a shared kernel (2026-12-11)

- **Kernel (D462, D467):** `foehncraft_kernels::solid_fuel`, `no_std`,
  fixed-size arrays (12 gas species, 6 volatile fractions, 2 routes each),
  no allocation, one call `step(fuel, gas, particle, options)` per particle
  and interval, for the 0D tool, the bed (BFB-6) and the parcels (BFB-7).
  Liquid water, volatile fractions, char (carbon) and ash with absolute
  enthalpies h_f + c (T − 298.15): the heats of drying, pyrolysis and the
  char reactions follow from the NASA-7 enthalpies of the gas, booked once
  (D92). Drying `thermal` (heat-transfer limit on a plateau at the
  boiling point), `kinetic`, `diffusion` (Spalding mass transfer from a
  wet surface); devolatilisation in one step, parallel fractions or two
  competing routes with char yields (Kobayashi et al. 1977), each
  integrated as exp(−∫k dt) along the temperature path (three-point
  Gauss–Legendre); char oxidation with kinetic and film resistances in
  series and the CO/CO₂ ratio of Arthur (1951), optional gasification by
  CO₂ and H₂O, Heun in q = m_c^γ, γ = 1 − 2α/3 (α the burning mode), so the
  kinetic tail is exact; Ranz–Marshall convection, grey radiation; the
  temperature by exact exponential relaxation of the balance linearised
  about the mid-point, with the drying plateau as an event; the
  convective heat booked as the residual of the enthalpy balance, so the
  energy closes to round-off.
- **Tool `fuel.particle` (`foehn fuel particle`):** the particle from the
  `[fuel]` of the surrogate (BFB-2a) per kg as received; the volatile
  matter leaves as the surrogate gas, so its formation enthalpy is
  (h_fuel − M h_w,l)/V and the particle at 298.15 K holds exactly that of
  the fuel (no heat of pyrolysis at 298.15 K by construction). Routes that
  form char give their own products; the report gives their element
  difference and heat of pyrolysis. Frozen gas with mixture properties at
  the film temperature (or fixed for exact checks), prescribed
  temperature ramps for TGA, events, released gas, closures (FUE002).
- **Acceptance (section 5):** inert heating 6·10⁻¹⁰ (band 10⁻⁶); drying
  time 3·10⁻¹⁴ against the heat-transfer limit (1 %), latent heat 0.57 %
  above the steam tables at 100 °C; isothermal release 3·10⁻⁹ (10⁻⁸); TGA
  ramp with three fractions 8·10⁻¹¹ of V₀ against quadrature (10⁻⁵); char
  kinetic limit to round-off (0.5 %), diffusion limit d² law 2.5·10⁻⁵ of
  d₀ (1 %); competing routes 2·10⁻¹⁶; convection–radiation balance
  10⁻¹⁰ (0.5 %); the generic RDF particle closes mass, elements and energy
  to 10⁻¹⁵ (10⁻¹⁰). `tools/check/fuel_particle_bfb5.py`, gallery 406k.
- **Found and fixed:** event times on the output grid (now extrapolated
  inside the interval); a burnout one internal step late when the char
  ran out within rounding of a step end (the rest was taken as m₀ minus
  the carbon burnt; the char left is now kept as computed).
- **Open:** thermally thick particles (Ström & Thunman 2013) for RDF pieces
  of centimetres; the blowing (Stefan flow) correction of heat and mass
  transfer; char H and O, tar, fragmentation; measured kinetics of the
  real fuel (TGA, D468); the GPU build of the kernel; the closed-box
  equilibrium, oxygen competition and terminal velocity cases belong to
  BFB-7.

### 3d. BFB-4a: generic conservative volume sources (2026-12-11)

- **Built:** `[[sources]]` puts mass with its temperature, composition,
  velocity and scalars, heat (`power`, `conductance` to `ambient`) and
  momentum (`force`, `drag`) into a `zone` or `box` of cells, weighted by
  a `profile`. Mass taken out leaves at the state of its cells. The
  scalar and energy rows take S_m (φ_s − φ) in their non-conservative
  form; the dilution and the exchange go on the diagonal. Every part is a
  `volume sources` row of the mass, kinetic, thermal, species and element
  accounts and of the first law; `result.json` `sources` reports each
  source (sensible and chemical enthalpy apart). SRC001 to SRC004.
- **Acceptance (section 5):** the duct with a heater and hot gas leaves at
  the temperature of its heat balance to 1.3·10⁻⁴ of the rise (band
  0.1 %), first law 5·10⁻⁹; the mixture duct's ledgers close to 2·10⁻¹¹
  (band 10⁻¹⁰) and its outlet mixes to 10⁻⁹; the plug flow takes the
  momentum of its sources within 4·10⁻⁵ (band 0.5 %). A ramped transient
  source at constant density closes its mass in every step to 10⁻¹⁰.
- **Furnace:** the BFB-2c furnace with its fuel gas released over the
  splash zone (exp(−y/0.5) over 1.5 m) and the fluidising air through
  the bed surface: the same heat release (6.90 MW) and exit (1511 °C);
  28 % of the heat below the secondary air against 33 %, 90 K cooler at
  2.5 m. Carbon closes to 2·10⁻⁴, the first law to 0.5 % (the EDM swing).
- **Found and fixed:** the turbulent diffusion carried 2.8 % of the
  volatiles back out through the bed surface, and the species ledger
  booked boundary diffusion with the molecular diffusivity alone (the
  mixture refresh after each species solve put it back into the field):
  a false element imbalance in every species case with a turbulent inlet
  whose neighbouring gas differs from the inlet gas. The ledger now books
  the diffusivity the rows used; `[boundary.<name>.species]
  convective_only = true` is the Danckwerts inlet for species.
- **Open:** exchange pairs with a bed model and parcels (BFB-6a, BFB-7);
  the turbulence of the mass put in; ranks; one-outer-iteration transient
  steps with variable density close their mass only to about 10⁻³ of the
  step's flow, sources or not.

### 3e. BFB-6a: the reduced bed at its preset temperature (2026-12-12)

- **Built:** `fuel/bed.rs`, the 0D well-stirred bed at the preset
  temperature (D463 (a)) on the surrogate's bed stream: the share f of
  the combustible volatiles burnt in the bed is solved so that fuel +
  fluidising gas − gas out − ash = radiation to the freeboard + tubes +
  walls + other (`[bed.heat]`). Q_bed is affine in f at a fixed
  temperature, so two surrogate evaluations and one at the answer solve
  it exactly; f ≤ f_max from the oxygen of the fluidising gas; the bounds
  are reported as too hot (f = 0, surplus) or oxygen-limited (f = f_max,
  shortfall), FUE004. Tool `fuel.bed` (`foehn fuel bed`, `--incident`,
  `--toml`). `[bed]` of a steady flow case (`bed.rs`): every `every`
  outer iterations the bed reads the emission and the absorbed running
  mean of the Monte Carlo radiation on its boundary
  (`Coupling::group_powers`), solves and puts the composition of the
  relaxed share on the bed inlet (`Scalars::set_boundary_values`); the
  mass flow and temperature do not depend on f. Converged when the bed
  would be out of balance by less than `tolerance` of the fuel heat with
  the radiation now (FUE005). Own thermal account (region `bed`), its
  radiation row the exchange pair 2902 with the freeboard's `thermal
  radiation` row of the bed boundary. FUE003 for invalid input and the
  refused settings (transient, regions, ranks, multiphase, all-speed).
- **Acceptance (section 5, "Bed 0D model"):** the bed alone closes its
  balance to 4·10⁻¹⁷ of the fuel heat (band 10⁻¹⁰), the elements to
  10⁻¹⁶, the gas leaves at the preset temperature exactly; the share
  falls linearly with the incident radiation, d f/dG = −ε A/(dQ/df) to
  10⁻¹⁵; the surrogate at the solved share gives the heat of the routes
  to 3·10⁻¹⁷; both bounds are reported. Not done: a comparison with
  published 0D bed results (Costa et al. 2018 type), class C.
- **Furnace:** the radiating furnace of BFB-3 on the bed
  (`furnace_staged_bed_coupled.toml`): 200 bed solves in 4000
  iterations (5 min 20 s on 4 threads), the share settles at 0.246
  against the 0.25 assumed in BFB-3, 86 kW/m² incident and 27 kW net
  radiation from the bed to the freeboard, coupling residual 3.6·10⁻⁵
  (tolerance 10⁻³), the bed account closing to the same 348 W, the
  radiation pair to 2·10⁻¹¹ W, the first law to 5·10⁻⁴.
- **Open:** the computed bed temperature (D463 (b)); multi-zone bed and
  elutriation (BFB-6b); the particle kernel for the char inventory and a
  transient bed; several bed inlets or a bed split between an inlet and
  volume sources (BFB-4a); ranks.

## 4. Conservation

Every new source is a ledger module (D88, D119) with exchange pairs that
cancel in the global sum: bed ↔ gas, parcel ↔ gas, parcel ↔ radiation.
Mass sources carry their enthalpy h_s(T, Y) plus formation enthalpy and their
momentum. The fuel's formation enthalpy is derived from its heating value
and ultimate analysis, so volatiles and char products close the heating
value exactly; the heating value basis (lower or higher) is a declared key.
Latent heat is booked as an enthalpy flow (D92), never twice.

## 5. Verification and acceptance (set before code)

A analytical, N numerical, C code-to-code, E experimental, D demonstration.

| Case | Type | Acceptance |
|---|---|---|
| Duct with a prescribed volumetric source | A | outlet mean temperature within 0.1 %; first-law balance ≤ 0.1 % of the source |
| Mean age in plug flow | A | τ = x/U within 0.5 % on the finest of three meshes |
| Mean age in a stirred box | A | outlet flux-weighted mean age = V/Q within 1 % |
| Stirred-reactor residence-time distribution | A | fitted τ within 2 %, ∫E dt = 1 within 0.5 % |
| Exposure scalar in uniform hot plug flow | A | time above the threshold = L/U within 0.5 % |
| Single-fluid radiating enclosure (R1a exact cases without solids) | A | R1a tolerances (≤ 1 %, within 3σ of the bundle noise) |
| Uniform composition unchanged | regression | `composition = "uniform"` results bitwise as before |
| Isothermal H₂O/CO₂ slab, local composition | C | wall flux within 10 % of the line-by-line reference (RA3) |
| Non-isothermal, non-homogeneous slabs (Bordbar et al. 2014) | C | WSGG within 10 %, multi-scale FSCK/SLW within 5 % |
| Fresh-air limit | A | κ = 0 for no H₂O and CO₂; no NaN; clamp counters reported |
| Fuel surrogate closure | A | elements to 1e-12 relative; heating value recovered within 0.01 % |
| Adiabatic 0D surrogate | A/C | T_ad within 1 K of our equilibrium; elements 1e-10 |
| Reduced mechanisms against GRI-Mech 3.0 (900–1400 K, 2–21 % O₂, φ 0.5–2, 0–40 % recirculation) | C | equilibrium T within 20 K; time to 95 % CO burnout within a factor 1.5 at T ≥ 1100 K; failures reported |
| `[[sources]]` mass, species, momentum, enthalpy | A | ledgers to 1e-10; injected momentum and mixed temperature within 0.5 % and 0.1 % |
| Inert particle heating | A | 1e-6 relative |
| Isothermal single-step devolatilisation | A | 1e-8 relative |
| Char in the kinetic and in the diffusion limit | A | 0.5 % and 1 % |
| Multi-constituent particle | A | mass, elements and energy closed to 1e-10 |
| Bed model, preset temperature | A | balances closed to 1e-10; the preset temperature held exactly |
| Terminal velocity of a solid (Haider & Levenspiel 1989) | A | 0.5 % |
| Particles competing for oxygen | N | no Y_O₂ below −1e-12; oxygen used = stoichiometric need within 1e-10 |
| Reacting particle in a closed box | A | final state = equilibrium within 1e-6 |
| BFB demonstrator | E with plant data (internal, D468), else D | bed temperature, O₂ and CO at the bed surface and exit, wall flux, boiler balance; bands fixed once the data is known |

A local mean age or a single streamline is never presented as evidence that
a plant meets the 850 °C for 2 s rule of Directive 2010/75/EU, Article 50(2);
the tools give the distribution over gas paths and say what they assume.

## 6. Decisions (answered 2026-12-10)

| D | Question | Answer |
|---|---|---|
| D457 | Named plants and vendors in public material | Never public; generic examples only |
| D458 | Where the plan lives | This step page, with BFB labels mapped onto existing stages |
| D459 | Order of the first builds | BFB-1 and BFB-3a/3c in two parallel threads |
| D460 | Radiation without solid regions | Lift RAD001 with wall emissivity and the wall's thermal condition; no artificial solids |
| D461 | Gas-side chain for Level 2 | Global schemes and their refits for diluted conditions, checked against GRI-Mech 3.0; EDM to start, EDC and PaSR as reference; tables later |
| D462 | Home of the solid fuel model | One shared `no_std` kernel for the 0D tool, the bed and the parcels |
| D463 | Bed energy closure | Preset bed temperature first, computed bed temperature second |
| D464 | Fuel surrogate generator | Rust tool of the registry (CLI, Python, MCP) |
| D465 | Solid particles | One parcel layer with kinds; no separate solid-particle solver |
| D466 | Level 4 route (assessment only) | MP-PIC on the parcel layer, as sugar drying variant B and L31 |
| D467 | GPU and ranks | CPU first with GPU-ready kernels; an MPI stage before the 3D demonstrator, shared with SF9 |
| D468 | Validation data | Open literature plus plant data from the maintainer, used internally only |

## 7. References

Verified against the publisher or institutional record unless marked
*(to check)*. No code from other CFD software; commercial codes appear only
as the tools of cited papers (D201).

- Kallio, S., Gorshkova, E. & Huttunen, M. (2022) Modelling of effects of
  process inputs on conditions in a BFB furnace. Proc. 7th World Congress on
  Momentum, Heat and Mass Transfer (MHMT'22).
- Hovi, V. et al. (2017) Integrated transient simulation of a BFB boiler with
  CFD models for the BFB furnace and dynamic system models for the steam
  cycle and boiler operation. Energy Procedia 120, 508–515.
- Ravelli, S., Perdichizzi, A. & Barigozzi, G. (2008) Description,
  applications and numerical modelling of bubbling fluidized bed combustion
  in waste-to-energy plants. Prog. Energy Combust. Sci. 34(2), 224–253.
- Costa, M., Curcio, C., Piazzullo, D., Rocco, V. & Tuccillo, R. (2018) RDF
  incineration modelling through thermo-chemical conversion and gaseous
  combustion coupling. Energy 161, 974–987. doi:10.1016/j.energy.2018.07.142
- Thunman, H., Niklasson, F., Johnsson, F. & Leckner, B. (2001) Composition of
  volatile gases and thermochemical properties of wood for modeling of fixed
  or fluidized beds. Energy Fuels 15(6), 1488–1497. doi:10.1021/ef010097q
- Neves, D., Thunman, H., Matos, A., Tarelho, L. & Gómez-Barea, A. (2011)
  Characterization and prediction of biomass pyrolysis products. Prog.
  Energy Combust. Sci. 37(5), 611–630. doi:10.1016/j.pecs.2011.01.001
- Ström, H. & Thunman, H. (2013) CFD simulations of biofuel bed conversion: a
  submodel for the drying and devolatilization of thermally thick wood
  particles. Combust. Flame 160(2), 417–431.
  doi:10.1016/j.combustflame.2012.10.005
- Andersen, J., Rasmussen, C. L., Giselsson, T. & Glarborg, P. (2009) Global
  combustion mechanisms for use in CFD modeling under oxy-fuel conditions.
  Energy Fuels 23, 1379–1389. doi:10.1021/ef8003619
- Johansson, R., Andersson, K., Leckner, B. & Johnsson, F. (2011) Account for
  variations in the H₂O to CO₂ molar ratio when modelling gaseous radiative
  heat transfer with the weighted-sum-of-grey-gases model. Combust. Flame
  158(5), 893–901. doi:10.1016/j.combustflame.2011.02.001
- Bordbar, M. H., Węcel, G. & Hyppänen, T. (2014) (built in, see `wsgg.rs`).
- *(to check, DOI resolves)* Field, M. A. (1969) Combust. Flame 13(3),
  237–252, doi:10.1016/0010-2180(69)90002-9 (the char rate per external
  surface and O₂ partial pressure); Arthur, J. R. (1951) Trans. Faraday Soc.
  47, 164–178, doi:10.1039/TF9514700164 (CO/CO₂ at the char surface);
  Smith, I. W. (1982) Proc. Combust. Inst. 19, 1045–1065,
  doi:10.1016/S0082-0784(82)80281-6 (burning modes of char); Ranz, W. E. &
  Marshall, W. R. (1952) Chem. Eng. Prog. 48, 141–146 and 173–180.
- Ghirelli, F. & Leckner, B. (2004) Transport equation for the local residence
  time of a fluid. Chem. Eng. Sci. 59, 513–523.
- Haider, A. & Levenspiel, O. (1989) Drag coefficient and terminal velocity of
  spherical and nonspherical particles. Powder Technol. 58(1), 63–70.
  doi:10.1016/0032-5910(89)80008-7
- Directive 2010/75/EU on industrial emissions, Article 50(2).
- *(to check)* Kunii, D. & Levenspiel, O. (1991) Fluidization Engineering, 2nd
  ed.; Basu, P. (2006) Combustion and Gasification in Fluidized Beds; Di
  Blasi, C. (2008) Prog. Energy Combust. Sci. 34, 47–90; Kobayashi, H.,
  Howard, J. B. & Sarofim, A. F. (1977) Proc. Combust. Inst. 16, 411–425;
  Baum, M. M. & Street, P. J. (1971) Combust. Sci. Technol. 3, 231–243;
  Howard, J. B., Williams, G. C. & Fine, D. H. (1973) Proc. Combust. Inst. 14,
  975–986; Danckwerts, P. V. (1953) Chem. Eng. Sci. 2, 1–13; Andrews, M. J. &
  O'Rourke, P. J. (1996) Int. J. Multiphase Flow 22, 379–402; Snider, D. M.
  (2001) J. Comput. Phys. 170, 523–549.
