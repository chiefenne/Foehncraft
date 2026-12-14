# Cavitation model for Foehncraft: assessment and staged plan (D470 to D477)

Status: assessment 2026-12-11; D470 to D477 answered the same day (section 10 and the [step 36 page](../requirements/step36-cavitation.md)); **no coding before the maintainer's go**. Sections 1 to 9 are the first draft, which recommended the mixture transport on the volume of fluid as the lead; the maintainer chose the Euler–Euler two-fluid model instead (card 1). Sections 10 and 11 hold the decisions and the plan that stands; where they differ from sections 1 to 9, they win. Sections 4 and 6 (model families, validation cases) and section 7 (risks) stay valid.

Date: 2026-12-11. Plan only: no code without the maintainer's explicit go.
Code checked on `dev-integration` 7b01ac9; **MP5b (per-phase turbulence, bubble-induced sources, gallery 375c) was merged afterwards (109aa0f)**, so the statements in section 2 and 4.6 that the two-fluid turbulence is the liquid's model with the Sato viscosity only are out of date; MP5c (full enthalpy) is still to come. Clean-room (D201): every model below is taken from its original paper or a textbook; no solver source code (open or commercial) is read. No uploaded paper was used.

## 1. Summary

**Recommendation.** Build cavitation as a **homogeneous mixture model with a vapour transport equation and pressure-driven mass transfer** (Schnerr–Sauer default, Zwart–Gerber–Belamri option), on the volume-of-fluid machinery that MP1/MP2 already built. The MP2 phase change already puts the volume source ṁ (1/ρ_v − 1/ρ_l) into the continuity and takes ṁ/ρ_l out of α. Cavitation reuses that path with a rate taken from the local pressure (p_v − p), not from the interface energy. The **big prerequisite** is RANS turbulence in VOF: VOF002 refuses every turbulence model today, and no engineering cavitation case is laminar. Second, an **equilibrium (barotropic / HEM) density form** goes into the all-speed solver (step 33). It already carries ψ = ∂ρ/∂p in its pressure correction, so it can resolve bubbly shocks, compressible collapse and thermal (hot-water, fuel) effects. Then come the injector-nozzle-to-spray link (KH-ACT already takes the area contraction C_a), erosion indicators, rotating machinery, and finally Euler–Lagrange nuclei.

First-draft stages (VOF lead; **superseded by section 11**, whose CV labels differ from the ones in this table):

| Stage | Content | Builds on | Code | Runs |
|---|---|---|---|---|
| CV0 | Plan page (step page), D rows, L3 row update | – | 0.3–0.5 h | – |
| CV1 | VOF prerequisites: RANS in VOF (mixture ρ, μ per cell), bounded 2nd-order α (MP5a scheme) as option, restart | MP1, MP5a, D194 per-cell path, stage 6 models | 2–3 h | 1–1.5 h |
| CV2 | Mass transfer: Schnerr–Sauer, ZGB (+ Singhal-type turbulent pressure, non-condensable gas), implicit p-linearisation, p_v(T) sources, Reboud correction; checks | CV1, MP2 volume source, IF97, liquid fits | 3–4 h | 3–5 h |
| CV3 | Equilibrium form in the all-speed solver: `barotropic` and `hem` density forms, Tait liquid | AS1, AS2, AS4b, AS8, AS9a | 2–3 h | 1.5–3 h |
| CV4 | Injector nozzle → spray hand-over (C_d, C_a, C_v, exit vapour); Winklhofer throttle, ECN Spray C/D | CV2 (or CV3), SP6 KH-ACT, ID1–ID3 | 1.5–2 h | 2–4 h |
| CV5 | Erosion indicators and compressible collapse (VOF on the all-speed form) | CV3, AS + VOF combination | not sized yet | not sized yet |
| CV6 | Rotating machinery (MRF/sliding with VOF), ranks and GPU runs of VOF | 6g rotating, MPI W-stages, GPU entries | not sized yet | not sized yet |
| CV7 | Euler–Lagrange nuclei (Rayleigh–Plesset/Keller–Miksis parcels) and hybrid with VOF | particles crate, CV2 | not sized yet | not sized yet |

First milestone CV0–CV2: about 5.5–7.5 h of code and 4–6.5 h of runs. The long runs (venturi shedding, hydrofoil) are tracked background jobs in the cloud. Each stage ships its gallery example, case and recipe, per the project rule.

## 2. What the solver has today (checked in the code)

| Part | State on 7b01ac9 | Meaning for cavitation |
|---|---|---|
| **VOF (MP1, D293)** `crates/foehncraft-flow/src/vof.rs` | Two phases, explicit α with sub-steps (THINC, CICSAM, upwind), volume continuity, balanced gravity and CSF. **Refused (VOF002):** steady, **any turbulence model**, scalars/species, buoyancy model, regions, sprays, immersed, coupled algorithm, MRF/sliding, moving mesh, restart, periodic. One process; GPU (PTX) entries built, never run on a GPU. | The right skeleton for a mixture model, but a turbulence model is mandatory for every validation case. THINC sharpening is wrong for vapour clouds: they are a diffuse mixture, so a bounded non-compressive scheme is needed. |
| **VOF phase change (MP2, D351)** | Rate from interface energy (T − T_sat), fixed T_sat (or water IF97 at a given pressure); the rate adds ṁ (1/ρ_v − 1/ρ_l) to the continuity rows and an α sink (`sink` buffer), one step lagged; volume/mass accounts close. | **The volume-source path of cavitation exists.** Missing: a rate from the pressure, its implicit linearisation in p (the lag of one step would make a cavitating run unstable), and pure-cell sources in the mixture rather than at a sharp interface. |
| **Two-fluid (MP3–MP5e)** `twofluid.rs` | N phases, partial elimination, blending (MP5e), bounded transport, virtual mass, restart, liquid RANS + Sato. **Refused:** steady, BDF2, energy outside boiling, VOF, species, sprays, coupled, MRF/sliding, moving mesh. One process. | Could carry cavitation with slip (an approach used in some commercial injector codes), but per-phase momentum costs about 2× and the slip of vapour clouds is small. Not the lead (section 4.4). |
| **All-speed (step 33)** `compressible.rs` | ρ(p, T) with ψ in the pressure correction (BiCGStab + aggregation MG / Jacobi auto-choice), coupled + PISO + SIMPLEC, total energy, cubic EOS (PR, SRK), species mixtures, RANS (AS8), steady local pseudo time (AS9a). **Refused (CMP001):** gravity, CN, regions, sprays/fog, **VOF and two-fluid**, immersed, radiation. Density forms that follow p: ideal gas, cubic only. | A barotropic ρ(p) or HEM ρ(p, h) is "just" one more density form with a large ψ: the pressure equation already has the term. No liquid EOS (Tait / stiffened gas) yet. |
| **Properties** `kernels/steam.rs`, `kernels/liquids.rs` | IAPWS-IF97 (p_sat, T_sat, regions 1/2/3/5, mixture states, state_ph); Wagner vapour-pressure fits for water, n-heptane, n-dodecane, iso-octane (NIST-fitted, own coefficients). | p_v(T) for water and the ECN fuels exists; HEM tables for water can come from IF97 state_ph; for fuels a pseudo-HEM from Wagner + Watson latent heat. |
| **Sprays (SP6, ID1–ID3)** | KH-ACT (Som & Aggarwal 2010) takes `hole_diameter`, `area_contraction` C_a, rate table; `Cavitation::of(r_hole, C_a, ρ_l, p_v)` gives R_CAV = r_hole (1 − C_a)^½ (`kernels/breakup.rs` 313–370); injector devices with holes. | The nozzle-to-spray link has a ready receiver: a cavitating nozzle run can hand C_a, C_d, the exit velocity and the vapour fraction to the injector table. |
| **Particles** | Droplet/solid parcels; drag, breakup, evaporation, collisions; **no** added mass, no pressure-gradient force, no Rayleigh–Plesset. | Lagrangian bubbles (CV7) need new parcel physics. |
| **Turbulence** `turbulence/mod.rs` | k-ε, SST (+CC, QCR), ζ-f, EB k-ε, EB-RSM; per-cell ν and ρ already supported for several fluids (D194 path, lines ~1650–1980). | RANS in VOF can use the per-cell ρ/ν route; Reboud's correction is a per-cell factor on μ_t. |
| **Requirements** | L3 lists cavitation only implicitly; D291 "cavitation stays with L3 and is flagged in the limitations"; reed-valve plan risk R7 "cavitation in liquid valves (L3 not built)". | CV closes the L3 gap named in D291 / R7. |

## 3. Physics in one page

Cavitation is liquid that vaporises where the local pressure drops below the vapour pressure p_v(T), mostly at near-constant temperature (water at room temperature), and collapses where the pressure recovers. Its regimes are travelling bubbles, attached sheet cavities, cloud shedding (re-entrant jet, or bubbly shock at lower σ), vortex cavitation, and supercavities. The key number is σ = (p_∞ − p_v)/(½ ρ U²). What engineers need from a code: the cavity length and the pressure distribution (Cp), the shedding frequency (Strouhal), the performance breakdown (pump head drop, propeller thrust), the discharge coefficient of nozzles and orifices, and erosion risk. Thermal effects (cryogens, hot water, hot fuels) lower the local p_v through evaporative cooling. Non-condensable gas (air in water, N₂ in fuel) changes inception and the collapse.

## 4. Candidate model families

### 4.1 Homogeneous mixture with vapour transport and finite-rate mass transfer (RECOMMENDED lead)

∂(α_v)/∂t + ∇·(α_v u) = ṁ/ρ_v, ∇·u = ṁ (1/ρ_v − 1/ρ_l), ρ = α_v ρ_v + (1 − α_v) ρ_l, one momentum equation.

| Model | Rate | Constants | Comment |
|---|---|---|---|
| **Schnerr & Sauer 2001** (ICMF New Orleans) | ṁ = (ρ_v ρ_l/ρ) α(1 − α) (3/R_B) sign(p_v − p) √(2/3 · |p_v − p|/ρ_l), R_B from α and the nuclei density n₀ | n₀ (~10¹³ m⁻³), nucleus size | Derived from the inertial Rayleigh–Plesset rate; one physical parameter; the usual default. |
| **Zwart, Gerber & Belamri 2004** (ICMF Yokohama) | vaporisation F_vap 3 α_nuc (1 − α) ρ_v/R_B √(2/3 (p_v − p)/ρ_l); condensation F_cond 3 α ρ_v/R_B √(…) | F_vap 50, F_cond 0.01, R_B 1 µm, α_nuc 5·10⁻⁴ | Robust; the default of several industrial codes; tuned constants. |
| **Kunz et al. 2000** (Comput. Fluids 29) | C_dest ρ_v α_l min(0, p − p_v)/(½ ρ_l U∞² t∞) + C_prod ρ_v α_l² (1 − α_l)/t∞ | C_dest, C_prod, U∞, t∞ | Needs a free-stream U∞ and time scale t∞: ill-defined in a general internal geometry. **Not recommended** (option at most). |
| **Singhal et al. 2002** "full cavitation model" (J. Fluids Eng. 124) | vapour mass fraction f; rates with σ_surface, √k, turbulent pressure p_turb = 0.39 ρ k/2 raises the threshold; non-condensable gas fraction | C_e 0.02, C_c 0.01, f_g | Its two ideas (turbulent pressure, non-condensable gas) are worth taking as **options of SS/ZGB**, not as a separate model. |
| Merkle et al. 1998 | Kunz-type | empirical | Skip. |

**Numerics that matter** (pressure-based codes, e.g. Senocak & Shyy, J. Comput. Phys. 176, 2002): split ṁ = ṁ⁺ + ṁ⁻ and linearise each in p, so that ∂ṁ/∂p goes onto the diagonal of the pressure correction. Today's VOF lags the phase-change rate by one step, which is fine for boiling and unstable for cavitation. The α source goes in as a bounded implicit sink/source (Patankar). The density ratio is ~10⁴⁻⁵ (water 998 / vapour 0.017 at 20 °C), so the outer iterations of PISO/SIMPLEC must update ρ inside the loop. The mixture needs a bounded, non-compressive α scheme (MP5a van Leer mixture form); THINC stays an option for large sheet cavities with clear interfaces.

### 4.2 Equilibrium / barotropic / HEM in the all-speed form (RECOMMENDED second)

ρ = ρ(p) (barotropic) or ρ(p, h) (homogeneous equilibrium). The mixture sound speed follows Wallis (1969) or Wood. In the mixture it drops to ~1 m/s, against ~1480 m/s in water. The pressure correction of `compressible.rs` already holds the ψ terms (storage + convection of ρ′ = ψ p′), so the form is a new density curve, not a new solver.

- Forms: linear-c barotropic (c_min, Delannoy & Kueny 1990 sinusoidal law), Wallis/Wood with a vapour/gas mixture, **Tait liquid** (compressible liquid, needed for collapse pressures), **HEM** from IF97 `state_ph` for water. For the ECN fuels, a pseudo-HEM from the Wagner p_v fits and Watson latent heat.
- Strengths: captures **bubbly shocks** (Ganesh, Mäkiharju & Ceccio, JFM 802, 2016), which the incompressible-phase transport model cannot. It is thermodynamically consistent, carries thermal effects with HEM, and is cheap (no extra transport equation).
- Weaknesses: no baroclinic vorticity (∇ρ × ∇p = 0 by construction), which matters for cloud and vortex dynamics. No non-equilibrium delay. Shedding is often under-predicted with RANS.
- Extension: homogeneous relaxation model (HRM, Downar-Zapolski et al., IJMF 22, 1996) for **flash boiling** (ECN Spray G2 flash-boiling condition), as a later item.

### 4.3 Euler–Lagrange bubbles and hybrids (later, CV7)

Parcels of nuclei with Rayleigh–Plesset / Keller–Miksis (1980) radius dynamics, added mass, pressure-gradient force, drag and lift, and two-way volume displacement. The hybrid lets small bubbles live as parcels and hands them to the Eulerian vapour (VOF) when they outgrow the cell, and back (Hsiao, Ma & Chahine, IJMF 90, 2017; Ghahramani, Ström & Bensow, JFM 922, 2021; Vallier, PhD Lund 2013). Uses: inception, nuclei-content effects, erosion, noise. Needs a stiff ODE per parcel (collapse at µs) and new forces in the particle kernels. This is research-grade, so it belongs after CV2–CV4.

### 4.4 Euler–Euler two-fluid cavitation (not the lead)

This is the MP5 path with mass transfer between the liquid and a vapour phase, with a bubble size or MP6 size groups. Commercial injector codes use multi-fluid forms. Benefit: vapour–liquid slip and polydispersity. Cost: a momentum solve per phase, the MP5 refusals (one process, transient BDF1, no coupled), and little slip in most cavitating flows. Keep it as a later option once MP6 size groups exist (nuclei population balance with Rayleigh–Plesset growth).

### 4.5 Fully compressible density-based 4-/5-/6-equation models (rejected as a separate solver)

Kapila / Saurel-type multi-equation models resolve shock-driven collapse and erosion, but they mean a second, density-based solver family (rejected for the same reasons as in the step 33 assessment). Their target physics (collapse pressures) comes instead from CV5: VOF with per-phase EOS on the pressure-based all-speed form (Tait liquid + ideal-gas vapour).

### 4.6 Turbulence interaction

- **Reboud correction** (Reboud, Stutz & Coutier-Delgosha 1998; Coutier-Delgosha, Fortes-Patella & Reboud, J. Fluids Eng. 125, 2003): μ_t = f(ρ) C_μ k²/ε, f(ρ) = ρ_v + (ρ − ρ_v)ⁿ/(ρ_l − ρ_v)ⁿ⁻¹, n = 10. Without it, RANS over-damps the re-entrant jet and sheet cavities do not shed. A per-cell factor on μ_t, so it is cheap. Recommended on by default for SST and k-ε with cavitation, and off-switchable.
- **Turbulent pressure fluctuation** (Singhal): p_v,eff = p_v + 0.195 ρ k. Option.
- **Scale-resolving**: LES/DES (D172 approved) for cloud dynamics later; the RANS route comes first.
- Compressibility corrections of k-equations: not needed at low Mach of the liquid; relevant only in the barotropic mixture (sound speed ~1 m/s, local "Mach" > 1). Flag it as a gap.

## 5. Recommended architecture

1. **One mixture state, two closures.** The vapour fraction α_v either comes from its transport equation with finite rates (CV2) or follows the equilibrium density curve (CV3). Both feed the same mixture ρ, μ and the same turbulence route.
2. **CV2 lives on VOF** (incompressible phases, `[vof.cavitation]` beside `[vof.phase_change]`): the phase names, `model = "schnerr-sauer" | "zwart-gerber-belamri"`, `vapour_pressure` = number | `{ liquid = "water" | "n-dodecane" … }` (T from `[energy]`, else a fixed temperature), `nuclei_density`, `nucleus_diameter`, ZGB constants, `turbulent_pressure = false`, `noncondensable_fraction = 0`, `[vof] scheme = "bounded"` (new, the MP5a mixture van Leer). The rate is linearised in p in the pressure rows, and the α source is implicit and bounded. New diagnostics CAV001 (config), CAV002 (unsupported), CAV003 (vapour pressure out of range of the fit). Outputs: field `vapour_fraction`, `cavitation.csv` (vapour volume, vaporised and condensed mass, min p − p_v, cavity length along a named line).
3. **CV1 lifts VOF002 for turbulence**: mixture ρ and μ per cell through the D194 per-cell route, wall functions on the liquid. A laminar VOF stays bit for bit.
4. **CV3 adds density forms** to `materials.rs` (`barotropic`, `tait`, `hem`) that `compressible::validate` accepts (CMP_NO_PRESSURE passes them), plus the Reboud factor.
5. **Ledger**: the volume and mass accounts of MP2 (vof.csv) extended with the cavitation rates; heat.csv stays a known gap with VOF (as MP2).

## 6. Validation and verification (open data first)

| # | Case | Type | Data / licence | Stage | Note |
|---|---|---|---|---|---|
| V1 | Uniform box with a pressure step: α_v(t) of SS / ZGB | exact (ODE of the model) | analytic | CV2 | Checks rate and implicit linearisation. |
| V2 | Rayleigh collapse/growth of one bubble, t_c = 0.915 R₀ √(ρ_l/Δp) | exact | Rayleigh 1917; Brennen 1995 (Cambridge, open) | CV3/CV5 (resolved bubble) | Compressible-liquid variant with Keller–Miksis in CV7. |
| V3 | Sharp-edged orifice discharge coefficient C_d = C_c √((p_in − p_v)/(p_in − p_out)) | analytic correlation | Nurick, J. Fluids Eng. 98, 1976 | CV2 | Choked-cavitation plateau; ties to C_a of KH-ACT. |
| V4 | **Rouse & McNown hemispherical head form**, Cp along the body at several σ | measurement | Iowa Studies in Engineering Bull. 32 (1948), Iowa Research Online (open; fetch to be checked) | CV2 | Axisymmetric wedge; the classic steady sheet-cavity case. |
| V5 | **Delft axisymmetric venturi**: re-entrant jet vs bubbly shock regimes, X-ray CT void fraction | measurement | Jahangir, Hogendoorn & Poelma, IJMF 106 (2018); Jahangir, Wagner, Mudde & Poelma, IJMF 114 (2019); 4TU datasets doi 10.4121/uuid:d09a932c-… (**CC0**) and 10.4121/uuid:1c4fdb71-… (licence still to check) | CV2 (re-entrant), CV3 (bubbly shock) | Best open void-fraction data; discriminates the two closures. |
| V6 | Grenoble venturi (Stutz & Reboud, Exp. Fluids 1997/2000) | measurement | papers | CV2 | Classic void/velocity profiles; second venturi. |
| V7 | **NACA 66(MOD)** Cp under sheet cavitation | measurement | Shen & Dimotakis 1989 (Caltech, open) | CV2 | Steady sheet, 2D. |
| V8 | **Twist-11** hydrofoil (Delft): 3D sheet + cloud shedding, Strouhal | measurement | Foeth PhD TU Delft 2008 (repository, open access); SMP'11 workshop | CV2 run (3D, ~1–4 M cells: ranks or GPU) | Shedding needs Reboud; LES later. |
| V9 | Cloud cavitation with varying incidence (TU Darmstadt data set) / NACA 0009 (EPFL LMH) / NACA 0015 | measurement | TUdatalib (bot-blocked from the cloud, licence not read); EPFL papers | later | Alternatives to V8 if its data are thin. |
| V10 | **Winklhofer throttle** (diesel, 2D-like channel): mass flow vs Δp, pressure, velocity, vapour | measurement | Winklhofer et al., ILASS-Europe 2001; widely reused | CV4 | Choking flow rate is the key number. |
| V11 | **ECN Spray C (cavitating) vs Spray D (non-cavitating)** nozzle flow, C_d, then spray | measurement | ecn.sandia.gov geometry (STL, CSV wireframe, CT); citation requested, no licence for redistribution: never ship the STL (as ID3) | CV4 | Spray C's measured hole diverges; use the axisymmetric CSV wireframe. |
| V12 | ECN Spray A nozzle (convergent, k-factor): no cavitation expected | consistency | ECN | CV4 | Checks that the model stays quiet. |
| V13 | Hord cryogenic ogives/hydrofoils in LN₂, LH₂: temperature depression | measurement | NASA CR-2242 (1973, ogives) and companion reports (NTRS, public) | CV3 + energy | Thermal effect; needs p_v(T) of N₂/H₂ (fits to add). |
| V14 | Water expansion tube (double rarefaction → cavitation) | code-to-code/analytic | Saurel-type Riemann set-ups | CV3 | 1D, exact barotropic solution. |
| V15 | PPTC propeller (SVA Potsdam, SMP'11/'15) | measurement | open workshop data, terms to check | CV6 | Rotating, 3D, hero candidate. |

V4, V5, V7 and V10 are the core set. Each stage puts at least one of them in the gallery with an image (colourful field: vapour fraction iso-surface / Cp), plus a recipe.

## 7. Risks

| Risk | Effect | Mitigation |
|---|---|---|
| R1 Stiff density ratio (10⁴⁻⁵) with lagged rate | divergence | implicit p-linearisation (Senocak & Shyy); rate inside the outer loop; Courant limits on α sub-steps |
| R2 VOF + RANS untested | wrong k at the interface, wall functions in vapour | CV1 checks: laminar bitwise, turbulent single-phase in VOF equals plain run, stratified channel |
| R3 Mesh dependence of cavity length/shedding | validation scatter | two meshes per core case; GCI on V4 |
| R4 Model constants tuned to cases | false confidence | SS default with n₀ fixed at the literature value; report the sensitivity, never fit per case |
| R5 Barotropic sound speed ~1 m/s | tiny time steps in the all-speed form | pressure-based (no acoustic CFL); local pseudo time for steady |
| R6 One process / GPU never run | 3D cases (Twist-11, Spray C) slow | MP5f ranks and GPU |
| R7 Data licences (Spray C STL, TUdatalib, PPTC) | cannot ship | keep geometry out of the repo; script from published dimensions (as ID3) |

## 8. Questions for the maintainer (cards, answered; see section 10 onward)

1. Lead approach: mixture transport on VOF first (rec) / barotropic-HEM on all-speed first / both at once / Euler–Euler.
2. Mass-transfer models in CV2: SS + ZGB with Singhal options (rec) / SS only / all four (incl. Kunz).
3. Turbulence: RANS with Reboud correction on by default (rec) / Reboud optional, off by default / RANS plus LES/DES in the first milestone.
4. Compressibility and thermal effects: incompressible phases first, compressible liquid + HEM + thermal in CV3 (rec) / all in the first milestone / leave thermal out.
5. Nozzle-to-spray link: one-way hand-over file of nozzle coefficients (rec) / nozzle and spray in one run / no link.
6. Validation set: core open set V4, V5, V7, V10 + V1–V3 exact (rec) / add Twist-11 3D in the first milestone / smaller set.
7. Order after CV4: erosion (CV5) → rotating machinery + ranks/GPU (CV6) → Euler–Lagrange (CV7) (rec) / rotating machinery first / Euler–Lagrange first.

## 9. Sources

- Schnerr & Sauer, ICMF 2001; Zwart, Gerber & Belamri, ICMF 2004; Kunz et al., Comput. Fluids 29 (2000); Singhal et al., J. Fluids Eng. 124 (2002); Senocak & Shyy, J. Comput. Phys. 176 (2002); Coutier-Delgosha, Fortes-Patella & Reboud, J. Fluids Eng. 125 (2003); Delannoy & Kueny 1990; Wallis 1969; Brennen, *Cavitation and Bubble Dynamics* (1995); Downar-Zapolski et al., IJMF 22 (1996); Ganesh, Mäkiharju & Ceccio, JFM 802 (2016); Keller & Miksis, JASA 68 (1980); Hsiao, Ma & Chahine, IJMF 90 (2017); Ghahramani, Ström & Bensow, JFM 922 (2021); Nurick, J. Fluids Eng. 98 (1976); Som & Aggarwal, Combust. Flame 157 (2010).
- Data: [Delft venturi X-ray void fraction, CC0](https://doi.org/10.4121/UUID:D09A932C-15A3-476B-A0A9-0396097865B8); [X-ray dataset cavitating CD nozzle](https://data.4tu.nl/articles/_/12763694/1); [ECN Spray C nozzle geometry](https://ecn.sandia.gov/diesel-spray-combustion/target-condition/spray-c-nozzle-geometry/); [ECN Spray D nozzle geometry](https://ecn.sandia.gov/diesel-spray-combustion/target-condition/spray-d-nozzle-geometry/); [Rouse & McNown 1948, Iowa Research Online](https://iro.uiowa.edu/esploro/outputs/book/9984111228202771); [Hord, NASA NTRS](https://ntrs.nasa.gov/citations/19730007528); [Foeth, Twist-11 (TU Delft repository)](https://repository.tudelft.nl/record/uuid:82fcfa37-70a7-453e-af73-9b8a3c08c164); [TU Darmstadt cloud cavitation data set](https://tudatalib.ulb.tu-darmstadt.de/items/e73e3590-9ea8-4f2d-8063-896c2986344e/full); Winklhofer throttle as used in [arXiv:1810.03283](https://arxiv.org/pdf/1810.03283).

## 10. Maintainer decision, card 1 (2026-12-11): Euler–Euler two-fluid is the lead

The maintainer chose **"Euler–Euler two-fluid"** (not the recommendation, which was mixture transport on VOF). The plan below replaces the stage table of section 1. Sections 4.1 and 4.2 stay as later options and as the comparison baseline.

**Why it fits the code today (checked on 7b01ac9).**
- `[two_fluid.boiling]` (MP4, `twofluid_boiling.rs`) already puts a phase-change rate Γ (kg/(m³ s)) into α_g as Γ/ρ_g and into the volume continuity as Γ (1/ρ_g − 1/ρ_l). Cavitation is the same path with Γ taken from the pressure (p_v − p) instead of the wall and interface heat.
- MP5e blending (`[two_fluid.blending]`, merged c26d342) makes a phase continuous above α 0.7. Attached sheet cavities, where vapour reaches α ≈ 1, are therefore inside the model's range, not beyond it.
- N phases (MP5), bounded transport, virtual mass and restart (MP5a) already exist, and the liquid RANS with the Sato viscosity is in place.

**What it needs.**
- A pressure-driven rate on the vapour phase's own interfacial area a_i = 6 α_v/d. The Rayleigh–Plesset inertial growth/collapse speed √(2/3 |p_v − p|/ρ_l) gives the Schnerr–Sauer form in two-fluid terms.
- A bubble size: fixed nuclei, a transported bubble number density n (d = (6 α_v/(π n))^⅓), or MP6 size groups.
- An implicit linearisation of Γ in p in the volume-continuity pressure rows. The boiling rate lags one step, which is too slow for cavitation.
- A vapour phase with nuclei inflow. The lifts of TWF002 that the cases need are the coupled algorithm (not needed at first: transient PISO/SIMPLEC is enough) and, later, ranks.

**Revised stages** (labels CV; MP stages named where they are reused):

| Stage | Content | Builds on | Code | Runs |
|---|---|---|---|---|
| CV0 | Step page, D rows, L3 row | – | 0.3–0.5 h | – |
| CV1 | `[two_fluid.cavitation]` on a named dispersed vapour phase: Rayleigh–Plesset rate on a_i, p_v constant or from IF97 / Wagner fits at a fixed temperature, nuclei inflow and start fraction, Γ implicit in the pressure rows, bounded α source, vapour density constant; outputs vapour volume, Γ±, min p − p_v; checks V1 (box with a pressure step, exact ODE), V3 (Nurick orifice) | MP4 Γ path, MP5, MP5a, MP5e | 3–4 h | 2–3 h |
| CV2 | Bubble size: number-density transport (source from nuclei activation, collapse sink) or MP6 size groups (card); turbulence interaction (card); Rouse–McNown hemisphere (V4), Delft venturi (V5, CC0), NACA 66 (V7) | CV1, MP6 if chosen, stage 6 RANS | 2–4 h | 3–5 h |
| CV3 | Thermal and compressible vapour: on MP5c (full enthalpy, IF97 / ideal gas, flashing). Thermal cavitation (Hord, V13) and flash boiling | MP5c (maintainer decided "full enthalpy form at once") | not sized yet (MP5c sized 1–2 h code in its plan) | not sized yet |
| CV4 | Injector nozzle → spray hand-over (C_d, C_a, exit vapour) with fuel p_v; Winklhofer throttle (V10), ECN Spray C/D (V11, V12) | CV1–CV2, SP6 KH-ACT, ID1–ID3 | 1.5–2 h | 2–4 h |
| CV5 | Rotating zones (MP5f: MRF/sliding for two-fluid), ranks and the first GPU run of the two-fluid kernels; pump/propeller (PPTC, V15) | MP5f | not sized yet | not sized yet |
| CV6 | Erosion indicators (collapse pressure from the Rayleigh–Plesset collapse, Fortes-Patella energy); compressible liquid only via the all-speed form, a later card | CV2 | not sized yet | not sized yet |
| CV7 | Euler–Lagrange nuclei / hybrid with the dispersed vapour phase | particles crate, CV2 | not sized yet | not sized yet |

First milestone CV0–CV2: about 5.5–8.5 h of code and 5–8 h of runs. That is roughly 1.5–2× the VOF route's runs, because every phase has its own momentum solve per outer iteration.

**Risks specific to Euler–Euler cavitation.**
- (E1) Pure-vapour cells (α_l → 0) in a sheet cavity: the liquid momentum row loses its mass. This needs the MP5e blending plus the existing fraction floors; check the venturi sheet early.
- (E2) Closure forces (lift, wall lubrication, dispersion) of bubbly flow applied to vapour sheets: fade them with the liquid share, as MP5e does.
- (E3) Cost and one process: the 3D cases (Twist-11, Spray C) wait for CV5 ranks/GPU or run on the maintainer's hardware.
- (E4) Little measured slip data for vapour clouds: the venturi X-ray void fraction (V5) is the main discriminating data set.
- (E5) Transient BDF1 only: the steady attached cavity (V4) runs as a transient to a steady state.

**Remaining cards (one at a time):** 2 mass transfer and bubble size; 3 turbulence; 4 thermal/compressibility; 5 where CV goes in the MP order; 6 nozzle-to-spray link; 7 validation set; 8 order of the later stages.

**Card 2**: "Rayleigh–Plesset + number density"** (= recommendation). CV1 carries a transport equation for the bubble number density n of the vapour phase (∂n/∂t + ∇·(n u_v) = S_nuc − S_coll; nuclei inflow and start value; d = (6 α_v/(π n))^⅓ bounded between the nucleus size and a cap), and the rate Γ = ρ_v a_i sign(p_v − p) √(2/3 |p_v − p|/ρ_l) with a_i = 6 α_v/d. The drag and the forces of the vapour take that d. Adds 2–3 h of code to the first milestone (CV0–CV2 now about 7.5–11.5 h of code). MP6 size groups may replace n later.

**Card 3**: "Wait for per-phase turbulence"** (not the recommendation, which was the liquid RANS with a Reboud-type damping). CV2's validation runs (Rouse–McNown, Delft venturi, NACA 66) come after MP5b (own k/ω per phase, with the bubble-induced coupling terms). CV1 (rate, number density, the exact checks V1 and V3, laminar or with today's liquid RANS as a smoke test only) can be built before MP5b. MP5b is not sized yet; it carries the interaction of the vapour's turbulence with the cavity, and any eddy-viscosity damping in vapour-rich cells becomes a question for MP5b, not a separate Reboud switch.

**Card 4**: "Build on MP5c from the start"** (not the recommendation, which was isothermal first). Cavitation starts after MP5c (full enthalpy per phase, IF97 / ideal-gas vapour density from p, compressible phases, flashing). The stages merge accordingly:
- CV1 = pressure-driven Γ with number density on the MP5c phase states (p_v from T_l, latent heat to/from the liquid enthalpy, vapour density from p and T). Thermal cavitation (Hord, V13) and flash boiling become CV1 checks, not a later CV3.
- The isothermal case is the special case of a liquid with negligible thermal effect: the cold-water checks stay valid.
- Prerequisites in order: MP5b (per-phase turbulence) and MP5c (full enthalpy); both need their own go and are not sized yet (MP5c was estimated at 1–2 h of agent code in the MP plan).

**Card 5**: "Right after MP5c, before MP6"** (= recommendation). Multiphase order: MP5b (per-phase turbulence) → MP5c (full enthalpy) → **CV0–CV2 (cavitation)** → MP6 (size groups) → MP5f (rotating zones, ranks, GPU). Each stage needs its own go.

**Card 6**: "One-way hand-over file"** (= recommendation). CV4: a cavitating nozzle run writes per hole C_d, the area contraction C_a, the exit velocity (C_v) and the exit vapour fraction. The injector table of the spray reads them (`area_contraction` of KH-ACT, rate scaling). Nozzle and chamber keep their own meshes and time steps. Code 1.5–2 h.

**Card 7**: "Core open set (8 cases)"** (= recommendation). The first milestone uses V1 (box with a pressure step, exact), V3 (Nurick orifice), V4 (Rouse–McNown hemisphere), V5 (Delft venturi, CC0 X-ray void fraction), V7 (NACA 66, Shen & Dimotakis) and V13 (Hord cryogenic, thermal). V10 (Winklhofer) and V11/V12 (ECN Spray C/D, A) go with CV4. Twist-11 (V8) waits for MP5f ranks/GPU.

**Card 8**: "Erosion, machines, Euler–Lagrange"** (= recommendation).

## 11. Final plan after all 8 cards

| Order | Stage | Content | Go |
|---|---|---|---|
| 1 | MP5b | Per-phase turbulence (k/ω per phase with bubble-induced terms) | needs go (MP plan) |
| 2 | MP5c | Full enthalpy per phase, IF97 / ideal gas, compressible phases, flashing | needs go (MP plan) |
| 3 | CV0 | Step page, D rows (from D470 if free), L3 row; docs branch `cavitation-plan-docs` | needs go |
| 4 | CV1 | `[two_fluid.cavitation]`: Rayleigh–Plesset rate on the vapour's interfacial area, transported bubble number density, Γ implicit in the pressure rows, on the MP5c phase states (thermal effect included); checks V1, V3, V13 | needs go |
| 5 | CV2 | Validation V4, V5, V7 with MP5b turbulence; gallery, cases, recipes | needs go |
| 6 | CV4 | Nozzle → spray hand-over file; V10, V11, V12 | needs go |
| 7 | MP6, MP5f | Size groups; rotating zones, ranks, GPU (MP plan) | needs go |
| 8 | CV6 | Erosion indicators | needs go |
| 9 | CV5 | Pumps and propellers on MP5f (PPTC), Twist-11 3D | needs go |
| 10 | CV7 | Euler–Lagrange nuclei / hybrid | needs go |

Sizing of the cavitation stages proper (code / runs): CV0 0.3–0.5 h; CV1 5–7 h / 2–3 h (rate, number density, thermal coupling on MP5c); CV2 1–2 h / 3–5 h; CV4 1.5–2 h / 2–4 h. MP5b, CV5–CV7: not sized yet.
