# Hydrogen-first reacting flows: plan (H0 to H9, cards D430 to D437)

Status: plan 2026-12-08, thread "Plan reacting flows with hydrogen first"; all eight cards D430 to D437 answered the same night, every one with the recommended option (a). Maintainer's go for H0 and the next H stages the same night ("start with H0 and then continue how far you can go"). **H0 built 2026-12-09** on branch `hydrogen-chemistry-base-h0`, see section 7.
Decisions were asked one card at a time (provisional numbers D430 to D437;
re-check the next free D number before anything is merged into main).

Requested by the maintainer (2026-12-08): "on the reacting flows we start as
well. there you card me through the steps we plan. we must add hydrogen
prominently as it is everywhere nowadays".

Clean-room (D201): published papers, public workshop data and public manuals
only. Owner-uploaded papers are never copied into a repository or online.
Numbers marked *(to re-read)* come from memory of the literature or a summary
and must be re-read before they become a pass band.

## 0. Short answer

Hydrogen changes three things compared with methane, and every model choice
below follows from them:

1. **Light, fast-diffusing species (Le of H2 about 0.3, H about 0.2).** Lean
   hydrogen flames are thermodiffusively unstable: they wrinkle into cells by
   themselves, burn faster than the planar laminar flame speed, and respond
   strongly to stretch. A model that assumes unit Lewis numbers, or an
   unstretched flamelet table, is wrong by 20 % or more on lean H2
   (Porcarelli et al. 2025, survey section 2.3). Soret (thermal) diffusion of
   H and H2 changes lean flame speeds by a few per cent.
2. **Fast, robust chemistry with a small mechanism.** H2/O2 needs only about 9
   to 13 species and 20 to 30 reactions, so detailed chemistry per cell is
   affordable, and it is the natural first fuel for every model (tables, PaSR,
   stochastic fields). NOx is mostly thermal plus the NNH and N2O routes;
   ammonia blends add fuel NO.
3. **Wide flammability and high flame speed.** Flashback (boundary layer,
   core flow, combustion-induced vortex breakdown), autoignition in hot
   coflows, and supersonic burning (scramjets, rocket and afterburner plumes)
   matter far more than for methane. The last needs the compressible solver
   with species (AS7) and turbulence (AS8).

What we already have: species transport (SF1), stiff chemistry per cell with
species Lewis numbers, CPU and GPU (SF2a, SF2b, GRI 3.0 contains the H2/O2
sub-mechanism), EDC/EDM (SF3), mixture enthalpy closed to 0.2 % (D150 for
mixtures), radiation, the all-speed solver AS0 to AS5 in dev-integration, and
decisions D360 to D365 (tables next, H2/NH3 in the tables from the start,
PaSR + local EDC + clustering, reacting Spray A, stochastic fields then CMC).

The recommended hydrogen-first order puts a hydrogen chemistry base (H0) and
the laminar hydrogen flames (H1, which also give the first hero image of a
cellular lean H2 flame) in front of the flamelet tables, makes the tables
hydrogen-first (H2), and uses the public DLR H2/N2 jet flames and the
Cabra lifted H2 flame as the first turbulent validation (H3). Gas-turbine
style lean premixed H2 (H5), NOx (H4), the compressible link (H6), flashback
(H7), safety (H8) and engines (H9) follow.

## 1. What hydrogen needs, model by model

| Need | Why | What we have | Gap |
|---|---|---|---|
| H2/O2 mechanism | the base of everything | GRI 3.0 (53 species; H2 subset inside, tuned for CH4) | a dedicated small H2 mechanism; H2/NH3 mechanism; terms of use checked |
| Species diffusion with Lewis numbers | lean H2 flame speed, cells, stretch | constant species Lewis numbers (SF2b) | mixture-averaged diffusion coefficients per species; Soret for H and H2; correction velocity for mass conservation; enthalpy diffusion per species (done in D150) |
| Laminar flames 1D | flame speed, Markstein length, table generation | 1D premixed flame run in the 3D code (GRI 0.348 m/s vs 0.360) | a fast 1D flame solver (freely propagating, counterflow premixed and diffusion, stretched) = SF13 part 1 |
| Laminar multi-D flames | cellular instability, Bunsen tips, flashback in laminar tubes | transient laminar chemistry per cell | no new model; runs and a hero case |
| Turbulent non-premixed H2 | jet flames, furnace burners, H2 boilers | EDC, EDM | flamelet table (FPV) with differential diffusion; PaSR |
| Turbulent premixed lean H2 | gas turbines, H2 boilers with premix | none | FGM with a stretch coordinate and a thermodiffusive correction, or a turbulent flame speed closure with a Lewis number correction |
| Lifted / autoigniting flames | hot coflow, reheat combustors, sequential GT | detailed chemistry per cell | UFPV table or PaSR; stochastic fields as reference |
| NOx | the reason H2 burners exist (low NOx vs thermal NOx at high T) | none (SF6 post-step planned) | NO transport equation with thermal, N2O, NNH routes; fuel NO for NH3 |
| Flashback | the main design limit of H2 premixers | none | wall-gradient criterion in RANS; resolved laminar flashback; LES later |
| Supersonic H2 | scramjets, afterburners, rocket plumes | all-speed solver without species | AS7 species and chemistry on the compressible density, AS8 turbulence |
| Safety | leaks, dispersion, vented deflagrations | buoyant species transport | flame-front model in compressible flow; not sized |

## 2. Models: evidence and choice

### 2.1 Mechanisms

Candidates (all published with the paper; terms of use must be read before
any file goes into the repository, as for GRI 3.0):

- **Burke, Chaos, Ju, Dryer, Klippenstein 2012** (Int. J. Chem. Kinet. 44:444),
  H2/O2, about 13 species and 27 reactions *(to re-read)*; widely used
  reference for H2 at high pressure.
- **Li, Zhao, Kazakov, Dryer 2004** (Int. J. Chem. Kinet. 36:566), about 9
  species plus N2/Ar, 19 reactions *(to re-read)*; the classic small H2 set.
- **FFCM-2** (Stanford, Hai Wang lab): foundational fuel chemistry with
  uncertainty-quantified validation targets, including H2 laminar flame
  speeds (for example fls_H2_1_5: 298 K, 1 atm, phi 1.0, 211 +- 11 cm/s,
  [page](https://web.stanford.edu/group/haiwanglab/FFCM2/docs/ValidationPages/fls_H2_1_5/)).
  We already use the FFCM-1 targets for the GRI flame speed. Licence terms on
  the download page must be read.
- **Ammonia / H2**: Stagni et al. 2020 (CRECK, Polimi), Glarborg et al. 2018
  (Prog. Energy Combust. Sci. 67:31), and the 2025 NH3/H2 blend model
  ([arXiv 2510.09860](https://arxiv.org/pdf/2510.09860)); comparisons in
  [RSC 2026](https://pubs.rsc.org/en/content/articlehtml/2026/cp/d5cp04149j)
  and [arXiv 2304.03549](https://arxiv.org/pdf/2304.03549).

Recommendation: ship one small H2/O2 mechanism (Burke 2012 or Li 2004,
whichever has clear terms) as the default H2 set, keep GRI 3.0 for CH4/H2
blends, add one NH3/H2 mechanism (Stagni 2020 or Glarborg 2018) for ammonia.
Verify each against FFCM targets (flame speed lean to rich, 1 and 10 bar) and
shock-tube ignition delay.

### 2.2 Species transport

- Constant Lewis numbers (have) reproduce the methane flame speed; for lean H2
  they get the trend but not the curvature response.
- **Mixture-averaged** diffusion coefficients (Hirschfelder-Curtiss with a
  correction velocity) are the standard in flame codes and in the lean H2 DNS
  literature (Berger, Attili, Pitsch 2022 series *(to re-read)*).
- **Soret** for H and H2: a few per cent on lean flame speed; cheap once the
  mixture-averaged path exists.
- Full multicomponent: rarely worth it in 3D.

Recommendation: mixture-averaged plus optional Soret for light species (card
D432).

### 2.3 Non-premixed hydrogen (jets, burners, furnaces)

- **FPV / flamelet tables** with mixture fraction, progress variable,
  variances and enthalpy deficit. For H2 the counterflow flamelets must be
  computed with differential diffusion, and the transported mixture fraction
  then needs a definition that stays consistent (Bilger or a transported
  element fraction).
- **PaSR** and **local EDC** (D361) on the small H2 mechanism are cheap and
  robust; lifted flames in hot coflow need either UFPV or PaSR/detailed
  chemistry.
- **Stochastic fields** (D363) are the reference on lifted H2 flames.

### 2.4 Premixed and partially premixed lean hydrogen

- **FGM** with an unstretched premixed manifold over-predicts the consumption
  speed by about 20 % on lean H2; adding stretch (or a fixed-strain flamelet)
  brings it under 5 % (Porcarelli et al. 2025,
  [arXiv 2510.03324](https://arxiv.org/html/2510.03324v1)); in
  thermodiffusively unstable flames the H radical belongs in the enthalpy
  cross-diffusion term (Schepers and van Oijen 2025,
  [arXiv 2503.02620](https://arxiv.org/pdf/2503.02620)). D364 already chose
  these from the start.
- **Turbulent flame speed closures** (TFC / Zimont, with a Lewis number or
  "leading point" correction for H2, Lipatnikov and Chomiak; Muppala et al.
  2005 *(to re-read)*) are what general-purpose codes offer for RANS of
  premixers. Cheap, but tuned per fuel; the thermodiffusive enhancement factor
  of the lean H2 DNS (Berger et al. 2022 *(to re-read)*) is the current way
  to correct them.
- Recommendation (card D433): FGM with stretch and H-radical cross-diffusion
  as the main model, plus a turbulent flame speed closure with the
  thermodiffusive correction as a cheap industrial option that also gives a
  flame-speed input for the flashback criterion.

### 2.5 NOx

- H2 flames: thermal (Zeldovich), N2O intermediate and NNH routes; with
  detailed chemistry they come from the mechanism if it carries N chemistry
  (GRI 3.0 does; the small H2 sets do not).
- Tables: NO is slow and must be its own transport equation with a source
  from the table (D364: "NO by its own transport equation").
- NH3 blends: fuel NO; non-adiabatic tables needed (survey 2.3).

### 2.6 Flashback

- Boundary layer flashback: the critical velocity gradient at the wall vs the
  flame's quench distance and flame speed (Lewis-von Elbe), corrected for
  turbulence and confinement (Eichler, Sattelmayer, TUM theses,
  [Eichler](https://www.epc.ed.tum.de/fileadmin/w00cgc/td/Forschung/Dissertationen/Eichler.pdf));
  a model was validated on GT geometries in a TU Delft thesis
  ([record](https://repository.tudelft.nl/record/uuid:a48925b2-cf27-4f1b-9536-83a9ffb6ae5c)).
  In RANS a criterion on the wall gradient field is a post-step; resolved
  laminar flashback in a tube is a detailed chemistry run; turbulent
  flashback itself needs LES (L39 LES plan). Not sized in full yet.

### 2.7 Supersonic hydrogen

Needs the all-speed solver with species and chemistry (AS7) and with
turbulence (AS8), which another thread builds now; nothing of it is touched
here. Public NASA cases: Burrows-Kurkov Mach 2.44 vitiated air with a wall
H2 injection (NASA TM-X-2828, 1973,
[NPARC archive](https://www.grc.nasa.gov/WWW/wind/valid/bk/bk.html)) and the
Cheng et al. 1994 supersonic lifted H2 flame in a vitiated coflow (NASA CR,
[NTRS](https://ntrs.nasa.gov/api/citations/19970034729/downloads/19970034729.pdf),
LES with a PSR model in [arXiv 2103.14226](https://arxiv.org/pdf/2103.14226)).
NASA reports are US government works.

## 3. Validation cases with public data

| Case | What | Data and terms | Stage |
|---|---|---|---|
| FFCM flame speed targets H2 (and NH3/H2) | laminar flame speed lean to rich, 1 to 10 bar | Stanford FFCM pages; numbers cited, files not copied | H0 |
| Shock-tube ignition delay H2/O2/Ar | 0D | published tables (Burke 2012 validation set *(to re-read)*) | H0 |
| Lean H2 Markstein lengths | stretch response | published (Leeds, [White Rose pdf](https://eprints.whiterose.ac.uk/202439/1/Laminar%20burning%20velocities%20and%20Markstein%20numbers%20for%20pure%20hydrogen%20and%20methane%20hydrogen%20air%20mixtures%20at%20elevated%20pressures.pdf); Caltech [report](https://www.theforce.caltech.edu/CaltechMech/reports/report_SL_H2.pdf)) | H0/H1 |
| Thermodiffusive cell size (2D/3D laminar lean H2) | dispersion relation, cell size, consumption speed | published DNS ([arXiv 2312.11810](https://arxiv.org/pdf/2312.11810)); code-to-code (D201) | H1 |
| **DLR H3 jet flame** (50 % H2 / 50 % N2, Re 10 000, 8 mm) and H5, MA-MD, M2 (NO measured) | Raman T, H2, O2, N2, H2O, NO | DLR / TNF archive ([DLR page](https://www.dlr.de/en/vt/research-transfer/research-services/creation-of-validation-data-records/turbulent-h2-n2-jet-diffusion-flames)); velocity from TU Darmstadt; terms to ask | H3, H4 |
| **Cabra lifted H2/N2 flame in vitiated coflow** (Berkeley, TNF) | lift-off, T and species | TNF archive; stabilisation study [arXiv 2102.04854](https://arxiv.org/pdf/2102.04854), CMC [arXiv 2011.14083](https://arxiv.org/pdf/2011.14083) | H3 (UFPV / PaSR), stochastic fields later |
| **TU Delft partially premixed CH4/H2 swirl burner** | reacting mean flow fields, OH-PLIF, NO and CO2 exhaust | 4TU.ResearchData, **CC BY 4.0** ([dataset](https://data.4tu.nl/datasets/7e680c48-7408-4e35-8880-10220814afd5)) | H5 |
| DLR H2-enriched PRECCINSTA-type swirl burner | flashback and flame shapes vs H2 fraction | DLR open-access papers ([Kumar/Boxx 2023](https://elib.dlr.de/203748/1/2023_kumar_boxx_FTC_oa.pdf), [Castellani/Boxx 2023](https://elib.dlr.de/202247/1/2023_Castellani_Boxx_IJHE_oa.pdf)); comparison only unless data terms allow | H5 |
| Cardiff pressurized CH4-H2 swirl burner | confinement and swirl | Cardiff research data ([dataset](https://research-data.cardiff.ac.uk/articles/dataset/Experimental_Analysis_of_Confinement_and_Swirl_Effects_on_Premixed_CH4-H2_Flame_Behavior_in_a_Pressurized_Generic_Swirl_Burner/27052006)); terms to read | H5 (optional) |
| Lean H2 slot-burner DNS database | a-priori table checks | [quentinmale.com/data](https://quentinmale.com/data/) (terms to read) | H2 |
| TUM boundary layer flashback channel | flashback limits | theses (comparison only) | H7 |
| Burrows-Kurkov, Cheng 1994 | supersonic H2 | NASA, public | H6 (after AS7, AS8) |
| Sandia H2 optical engine | in-cylinder H2 | local only ([[sandia-h2-engine-data]]) | H9 |

## 4. Stages, order, dependencies and sizing (agent time)

Sizing is agent time: code minutes to hours, runs separate, the owner's Mac
test separate. Everything off `dev-integration` on keyword branches, no CI,
owner test script with PASS/FAIL lines, gallery + case + recipe per feature.

| Stage | Content | Depends on | Code | Runs | Gallery / cases / recipes |
|---|---|---|---|---|---|
| **H0 hydrogen chemistry base** | small H2/O2 mechanism + one NH3/H2 mechanism (terms checked), mixture-averaged diffusion with correction velocity, optional Soret for H and H2, `foehn chemistry flame-speed` check on FFCM targets, ignition delay tables | SF2a, SF2b | 2-3 h | 1 h | "Hydrogen flame speed lean to rich" plot vs FFCM targets; recipe "Pick a hydrogen mechanism" |
| **H1 laminar hydrogen flames** | 2D lean H2 (phi 0.4) cellular flame, H2 Bunsen tip opening, rich vs lean comparison; detailed chemistry per cell (no new model) | H0 | 1 h | 2-4 h (GPU helps) | hero image: cellular lean H2 flame front (colourful T and OH fields, no symbol-like shapes) |
| **H2 flamelet tables, hydrogen-first** (= SF13 brought forward, D360, D364, D365) | 1D flamelet solver (freely propagating, counterflow premixed with strain, counterflow diffusion, unsteady igniting flamelets), table generator, FGM/FPV lookup in flow cells with presumed PDFs, enthalpy deficit, H-radical cross-diffusion, stretch coordinate option, dense storage | H0 | 4-6 h (2-3 PRs) | 1-2 h | a-priori table vs lean H2 DNS; recipe "Build a hydrogen table" |
| **H3 turbulent H2 jet flames** | DLR H3 (RANS, FPV with differential diffusion vs EDC vs PaSR); Cabra lifted H2 (UFPV vs PaSR vs detailed chemistry); PaSR and local EDC (D361) built here on H2 first | H2; D361 | 2-3 h | 3-5 h | H3 and Cabra profiles vs measured, temperature and OH fields |
| **H4 NOx** | NO transport equation with table source; thermal, N2O, NNH; fuel NO for NH3; post-step on a frozen flow (D118) | H2 (tables) or GRI-level chemistry | 1.5-2.5 h | 1-2 h | DLR H5/M flames NO vs measured; recipe "NOx from a hydrogen burner" |
| **H5 lean premixed H2 burner (gas-turbine style)** | FGM with stretch, turbulent flame speed closure with thermodiffusive correction (option), wall heat loss in the table; TU Delft CH4/H2 swirl burner (CC BY) H2 sweep; NO exhaust | H2, H4 | 2-3 h | 4-8 h (3D swirl, fine mesh, ranks/GPU) | swirl burner fields vs PIV, NO vs H2 fraction; case "H2 swirl burner"; hero image |
| **H6 compressible hydrogen** | species + chemistry on the compressible density come with AS7 (other thread); here: Burrows-Kurkov, Cheng 1994 supersonic lifted H2 flame, closed-vessel H2 explosion (V12) | AS7, AS8 (other thread) | 1-2 h after AS7/AS8 | 2-4 h | supersonic H2 flame image; case |
| **H7 flashback** | wall-gradient criterion post-step (RANS); resolved laminar tube flashback (detailed chemistry); turbulent flashback with LES later | H0, H5; LES (L39) for the turbulent part | 1-2 h criterion + laminar; LES part not sized yet | 2-3 h | laminar flashback in a tube movie; recipe "Check a premixer for flashback" |
| **H8 hydrogen safety** | leak and dispersion (buoyant H2 jet, possible now), vented deflagration (needs flame model in compressible flow) | H6, H5 | dispersion 1 h; deflagration not sized yet | not sized | dispersion case |
| **H9 hydrogen engines** | DI H2 jet (gas injection, compressible), H2 SI engine (Sandia, local only) | H6, engine stages EN | not sized yet | not sized | local only until terms are known |

Total to H5 (the core hydrogen product: chemistry, laminar, tables, jets,
NOx, burner): code about 13-20 h, runs about 12-22 h. H6 waits for AS7/AS8.

How this fits the existing order of D360 to D365: SF3 EDC is done; the
recommended change is to put H0 and H1 first, then SF13 tables built on
hydrogen first (H2), with PaSR, local EDC and clustering (D361) built inside
H3 on the small H2 mechanism; reacting Spray A (D362) and stochastic fields
(D363) follow after H5. Methane furnace cases keep running with every new
model (GRI 3.0 is a CH4/H2 mechanism).

## 5. Cards (one at a time, each waits for the answer)

| No. | Question | Options | Recommendation |
|---|---|---|---|
| D430 | Which hydrogen order leads | (a) H0 chemistry base + H1 laminar flames first, then tables H2, jets H3; (b) tables first and H0 inside them; (c) gas-turbine burner H5 first with EDC/PaSR | (a): every later model needs the H2 mechanism and the diffusion; H1 gives an early measured-quality check and the first hydrogen hero image with no new model **Answered 2026-12-08 (maintainer, card 1): (a).** |
| D431 | Mechanisms to ship | (a) one small H2/O2 set + one NH3/H2 set, terms checked, GRI for blends; (b) H2 only; (c) FFCM-2 only | (a) **Answered 2026-12-08 (maintainer, card 2): (a).** |
| D432 | Species diffusion | (a) mixture-averaged + optional Soret for H, H2; (b) constant Lewis only; (c) full multicomponent | (a) **Answered 2026-12-08 (maintainer, card 3): (a).** |
| D433 | Turbulent premixed lean H2 model | (a) FGM with stretch + H-radical cross-diffusion, plus a flame speed closure with thermodiffusive correction as option; (b) FGM only; (c) flame speed closure only | (a) **Answered 2026-12-08 (maintainer, card 4): (a).** |
| D434 | First turbulent validation | (a) DLR H3 jet + Cabra lifted H2; (b) TU Delft swirl burner first; (c) both at once | (a) **Answered 2026-12-08 (maintainer, card 5): (a).** |
| D435 | NOx | (a) NO transport with table source + thermal/N2O/NNH, fuel NO for NH3, in H4; (b) post-step only | (a) **Answered 2026-12-08 (maintainer, card 6): (a).** |
| D436 | Flashback | (a) RANS criterion + laminar resolved now, turbulent with LES later; (b) wait for LES | (a) **Answered 2026-12-08 (maintainer, card 7): (a).** |
| D437 | Compressible and safety scope | (a) H6 supersonic cases right after AS7/AS8, H8 dispersion now, deflagration later; (b) all later | (a) **Answered 2026-12-08 (maintainer, card 8): (a).** |

## 6. Rules carried over

- Say "reacting flows" in docs and posts.
- Gallery images colourful, no symbol-like shapes, every example with an image.
- Owner-uploaded papers stay internal; data with unknown terms stays local.
- Each stage needs its own go; the owner tests on his Mac with one PASS/FAIL
  script before anything merges into dev-integration.
- Do not touch the all-speed branches (AS7, AS8) or release-v2-0-0 / PR #404.

## 7. Built

**H0, hydrogen chemistry base (2026-12-09, branch
`hydrogen-chemistry-base-h0`).** Mechanisms (D431): `konnov-h2` (11
species, 39 reactions) and `konnov-nh3` (35 species, 346 reactions, 13
PLOG) adapted from the detailed NH₃ model of Lund University (Padhi &
Konnov, Zenodo, doi 10.5281/zenodo.19725531, CC BY 4.0; excited species and
He left out, nothing else changed; `tools/data/konnov_mechanisms.py`). The
Burke et al. 2012 model was not reachable from the build machine and
Stagni et al. 2020 is CC BY-NC, so neither is shipped. PLOG rates in the
kernel and the importer with their Jacobian. The species of a reacting
flow take the thermo and transport data of their mechanism. Diffusion
(D432): `[species] diffusion = "mixture-averaged"` and `soret = true`.
Validation: the stoichiometric H₂–air flame at 2.093 m/s against the
measured 2.11 ± 0.11 m/s (FFCM-2 target fls_H2_1_5); the consumption
speed now takes off the fuel left in the burnt gas (hydrogen near
stoichiometry leaves about 9 %, which had read as a 10 % low speed).
Gaps: no measured ignition delays of H₂ or NH₃ yet (regression bands);
no measured lean H₂ speed with a band yet; mixture-averaged diffusion is
not yet coupled to spray evaporation; the polar corrections of the binary
diffusion coefficients (H₂O) are not applied.

**H2, hydrogen flamelet tables (2026-12-10, branch
`hydrogen-flamelet-tables-h2`).** A one-dimensional flamelet solver
(`foehn chemistry flamelet`: freely propagating, premixed counterflow,
counterflow diffusion; mixture-averaged with Soret or unity Lewis), a table
generator (`foehn chemistry table`: premixed FGM over φ with an optional
stretch axis, diffusion tables by strain continuation to extinction,
C = Y_H₂O, beta PDFs over the segregations of Z and C, `table.json` +
`table.bin`) and the table in the flow (`[chemistry] interaction =
"table"`). Numbers: stoichiometric flamelet 2.098 m/s (measured
2.11 ± 0.11); flame of C alone within 0.09 % of each flamelet; planar φ 0.4
flame with the table 0.2035 m/s against 0.2046 m/s of its flamelet; DLR H3
jet with a unity-Lewis diffusion table: axis peak 1894 K at x/D 46, enthalpy
out 48.0 W against 47.4 W of reaction heat, held temperatures 0.9 %.
Finding: mixture-averaged diffusion flamelets of the H3 fuel burn 420 K
hotter (super-adiabatic) and extinguish at 1.7 times the strain of
unity-Lewis ones; read in a turbulent flow that mixes Z with unity Lewis
number they break its first law (60 % more heat out than the fuel
releases), so turbulent diffusion tables take unity Lewis number until
differential diffusion is modelled in the flow (H3). Gaps: unsteady
igniting flamelets (Cabra, H3), heat-loss axis (H5), H cross-diffusion
(D433), the Karlovitz number of the cells (H5), the a-priori comparison
with lean H₂ DNS (no data with known terms yet), measured DLR H3 profiles
(terms not stated), tables on the GPU and on ranks.

**H3, turbulent hydrogen jets with finite-rate chemistry (2026-12-10,
branch `hydrogen-turbulent-jets-h3`, D361).** The partially stirred
reactor (`[chemistry] interaction = "pasr"`: κ = τ_c/(τ_c + τ_mix),
τ* = min(τ_c, τ_mix) or τ_mix, τ_mix = C_mix k/ε with C_mix 0.5 by
default (the DLR H3 jet goes out with it and runs with 0.1), τ_c the
slowest active species after Ferrarotti et al. 2018) and the local EDC
constants (`[chemistry.edc] constants = "local"`, the closed form of the
Sandia Fuego theory manual of Parente et al. 2016). Two fixes of the
energy of steady reacting mixtures: species before energy in steady
finite-rate runs, and the h-form correction carries the turbulent
diffusion of the species (a cold H₂/N₂ jet into air at 1000 K stays on its
mixing line within 9 K, 1.4 K on average; 40 K before). Numbers, DLR H3
jet on one mesh with k-ε (C_ε1 1.60), konnov-h2, unity Lewis: axis peaks table 1894 K at x/D 46, EDC 1957 K at x/D 50,
EDC with local constants 1962 K at x/D 47 (chemistry relaxation 0.1;
with 0.2 the hydrogen atoms close only to 1.6 %), PaSR with C_mix 0.1
1935 K at x/D 50; reaction heat of each finite-rate run 100.1 to 100.3 %
of the fuel's lower heating value, hydrogen atoms to 0.4 % or better,
below the equilibrium bound 2026 K (2111 K before the fixes). Finding:
with the default C_mix 0.5 the PaSR rate where the chemistry is fast is
the mixing rate 2 ε/k (Y* − Y), half the eddy dissipation model's, and
the jet flame goes out within 300 iterations; the case runs with 0.1, the
default stays 0.5 (maintainer's answer 2026-12-10: "Case 0.1, default 0.5
(D361)").
Cabra lifted flame (PaSR, C_mix 0.5): flame base at 5.7 D from
iteration 500 on against the measured about 10 D, axis peak 1508 K. Finding: in a coflow of 0.2 m/s
the default tolerance of a steady turbulence solve (10⁻²) leaves the
coflow's k unsolved and on its floor; such runs need 10⁻⁶. Gaps: measured
profiles of both flames (terms not stated), transported PDF, CMC, LES,
the reactors on the GPU and on ranks.

**H4, NO of hydrogen flames (2026-12-10, branch
`hydrogen-nitric-oxide-h4`).** A table built with `transported_species =
["NO"]` stores the production and the destruction of NO of every flamelet
point (the reactions of the mechanism that make and use NO at that state,
`production_split` of the kernel), Favre-integrated over the PDFs; a flow
carries NO with `[chemistry] transported = { NO = "nitric_oxide" }`, the
source ω̃⁺/ρ̄ + (ω̃⁻/ρ̄) Y/Ỹ_table (Ihme & Pitsch 2008) with the destruction
implicit, the diffusivity of Z and rows that store ρY. Numbers: the
konnov-nh3 diffusion table of the DLR H3 fuel has the flamelets of
konnov-h2 (1898.2 K at 10 1/s); the jet keeps its flame (axis peak 1894 K
at x/D 46) and gives EI_NO 0.66 g/kg H₂, the carried NO 33 ppm at the tip
of the flame against 26 ppm of the table, below the table's near the
nozzle and downstream. Gaps: measured NO of the DLR flames (terms not
stated), fuel NO of NH₃ (needs the heat-loss axis), the routes told apart,
NO as a step after a converged flow (D118), NO₂ and N₂O of their own.

**H5 part 1, turbulent lean premixed hydrogen (2026-12-10, branch
`hydrogen-lean-premixed-h5`).** A premixed table with a stretch axis is
read at the Karlovitz number of the turbulence of each cell (ITNFS,
Meneveau & Poinsot 1991: Ka = Γ_K (ε/k) δ_L/S_L, `[chemistry] karlovitz =
"turbulent"`, or a fixed number); the progress variable takes the source
of the turbulent flame speed closure of Zimont (`progress_source =
"flame-speed"`, ρ_u S_T |∇c̃| (C_b − C_u), S_T = A u'^¾ S_L^½ α_u^−¼ l_t^¼,
A = 0.52) with the leading-point speed S_L,max of the stretched flamelets
at the cell's Z as the thermodiffusive correction of D433 (Lipatnikov &
Chomiak 2005); its heat is the flamelets' formation enthalpy per unit of
C, net of the C the stiff sink trims at the burnt bound (a stretched
flamelet's burnt end holds more H₂O than complete burning of its fresh
mixture: at φ 0.5 2.6, 7.2 and 11 % more at Ka 0.3, 1 and 3, at φ 0.4
14 % at Ka 3). Numbers (plane slot flame, φ 0.5, 10 m/s,
10 % turbulence of 1 mm): leading point tip 38 mm, S_T global
1.30 m/s against 1.37 m/s of the closure on the front; unstretched
49 mm, 1.01 m/s, ratio 1.28 against √(S_L,max/S_L) = 1.231;
Ka of the cells below 0.12; the table's own source does not settle
(heat ±82 to 91 W). Gaps: the TU Delft swirl burner (done in part 2 below; then its data host was not
reachable from the cloud; a swirl wedge needs the swirl velocity, which
the wedge boundaries of the plane solver do not carry), the heat-loss
axis, H cross-diffusion, the leading point at the edge of a PDF of Z.

**H5 part 2, swirl in a wedge and the TU Delft swirl burner (2026-12-10,
branch `hydrogen-swirl-burner-h5`; D469, "Axisymmetric swirl wedge").**
The wedge planes take the image of the cell turned by the wedge angle for
the gradients and the viscous stress, the cells get the centrifugal and
Coriolis terms, the planes carry no mass; a wedge without swirl is
unchanged bit for bit; `[mesh] wedge` revolves a 2D file mesh. Verified
on exact solutions: rigid rotation in a turning pipe (5°, orders 2.54 and
2.51), Taylor–Couette flow (1°, 2.52 and 2.38), swirling outflow
w = A/r + B r³ (1°, 1.92 and 1.99; at 5° an error of order θ² of 1e-3 of
the swirl). The curvature correction and the QCR of SST are refused with
swirl (their tensor gradients are not turned at the planes). The TU Delft
burner (4TU.ResearchData, CC BY 4.0) on pure hydrogen, case
Sw11_AAI20_P12_H2_100 (φ 0.62, 11.1 kW, swirl number 1.1, 20 % axial
air): a 5° wedge of 13 236 cells, k-ω SST, the premixed konnov-nh3 table
(φ 0.4 to 1, Ka 1 and 3, NO) with the flame speed closure and the
leading-point speed; 3000 iterations, about 27 minutes on four threads. Numbers (judged): the
net heat of the ledger 152.8 W of the 154.7 W of the hydrogen's lower
heating value (−1.2 %, band 5 %), the hydrogen atoms through the exit
−0.7 % (band 2 %), the mixing-cup exit temperature 1873 K against the
φ 0.62 flamelet's 1874 K (band 1 %); these three were chosen after the
first run, which booked a reaction heat of 191.5 W and held cells of
−38.7 W (20 %: the burnt ends of the stretched flamelets hold more water
than complete combustion, preferential diffusion), against a first
draft that judged the booked heat and the held share. Shown: the flame
anchors at the lip of the tube like the measured OH-PLIF, but opens
wider (to 43 mm and r 27 mm, on the axis at 32 mm; measured to 29 mm,
r 20 mm, on the axis 5 to 21 mm); the axial velocity
misses the PIV (RMS 7.76 m/s, 63 % of the bulk velocity; band 30 %
drafted before the run, missed; shown, not judged, owner's choice of
2026-12-10): steady SST mixes the axial
air jet away in the swirling tube (12 m/s at the dump; the dataset's
cold tube PIV keeps 15.2 to 16.5 m/s on the axis) and opens an inner
recirculation zone 26 mm after the dump, which the measurement does
not have; NO 8.9 ppm (dry, 15 % O₂) against the measured 6.28 from an
adiabatic table (shown, not judged). Gaps: a turbulence model that keeps
the swirling jet (curvature correction in wedges, Reynolds stresses or
LES), the heat loss of the chamber, the discrete fuel jets, the
precessing vortex core, one mesh; the methane–hydrogen sweep of the set.

**H7, boundary layer flashback (2026-12-10, branch
`hydrogen-flashback-h7`; D436 (a), the RANS criterion and laminar
resolved flashback now, turbulent flashback with LES later).** The derived
field `flashback` writes the velocity gradient at every wall, g_w =
|τ_w|/μ, and its margin to the critical gradient of Lewis & von Elbe,
g_c = S_L²/(Pe_p α), Pe_p = 10 (Kalantari & McDonell 2017: Pe_flow =
Pe_flame²/80 for tube burners); `foehn chemistry flamelet` prints α and
g_c (φ 0.5: S_L 0.474 m/s, α 31.9 mm²/s, g_c 705 1/s). Resolved laminar
flashback: lean hydrogen–air (φ 0.5) in a cold 4 mm tube, konnov-h2 in
every cell with mixture-averaged diffusion, Soret and balanced splitting.
Numbers: wall gradient 8 U/D within 0.03 %; at the criterion's critical
bulk velocity 0.35 m/s the flame runs upstream at 0.42 m/s (edge at
0.5 to 0.8 mm from the wall, 1.5 to 1.8 S_L against the fresh gas,
1667 K above the adiabatic 1644 K); at 1.4 m/s it is carried downstream
at 0.85 m/s; at 0.7 m/s the front stands still at 5.7 mm from 2 to 6 ms,
so the resolved critical velocity is about 0.7 m/s, twice the criterion's
(Pe_p ≈ 5). Finding: the criterion with the planar S_L is not
conservative for lean hydrogen (Lewis number about 0.3: the curved edge
burns faster than the planar flame), as the literature reports; a
premixer of lean hydrogen needs a margin well above 1 or a criterion with
the flame's stretch. Gaps: turbulent flashback (LES, L39), measured limits
(the lean hydrogen tube data we could read are graphical only; the NACA
reports host was not reachable), the leading-point speed of H5 in the
criterion, heated walls, confined-duct pressure gradients, a second mesh.

**H6, supersonic hydrogen (2026-12-10, branch `hydrogen-supersonic-h6`;
D437 (a), the supersonic cases right after AS7 and AS8).** No new model:
the combustor of Burrows & Kurkov (1973) on the all-speed solver (coupled
algorithm, hybrid flux), k-ω SST with automatic wall treatment,
konnov-h2 on the compressible density of the mixture and the partially
stirred reactor (C_mix 0.1, as the DLR H3 jet of H3) in every cell;
geometry, inflow states and exit profiles of the NASA NPARC Alliance
Validation Archive (study 2; ntrs.nasa.gov was not reachable from the
cloud, grc.nasa.gov was). The fuel slot is a total-pressure inlet at the
plenum state of Mach 1 at 1 atm and 254 K (p0 192.7 kPa, T0 306.6 K); a
velocity inlet at Mach 1 pumped the choked slot up to 146 bar or, with
its pressure given, ended in CMP011. Numbers (13 992 cells, 3000 iterations, about 40 minutes on two threads):
ignition (the archive's criterion, the first cell above 3500 °R =
1944 K) at 7.5 cm against the measured onset 18 cm and the archive's
computed 14 cm; exit peak total temperature 2684 K at 1.8 cm against
2984 K at 1.9 cm (10 % low; judged within 15 %, the first draft of 10 %
set before any run), H₂O peak 0.47 against 0.53; below 1.5 cm the
profiles follow the measurements; hydrogen atoms to 0.1 %. With C_mix 0.5
no cell reaches 1944 K and the peak is 18 % low. Finding: started with
hot air under the hydrogen layer, the run burnt it at once and its water
stayed in the slow boundary layer of the lower wall (still 0.36 by mass
at the exit after 3000 iterations); the case starts the hydrogen layer
along the whole lower wall. A finer mesh (28 926 cells) gives the same:
ignition 7.8 cm, exit peak 2697 K at 2.0 cm (−9.6 %), H₂O peak 0.47. Gaps:
compressibility corrections of the turbulence model, the
supersonic lifted flame of Cheng et al. (1994), a hydrogen explosion in a
closed vessel (V12).

**F1, heat-loss levels of flamelet tables, and F2, ammonia (2026-12-12,
branch `flamelet-heat-loss-ammonia`; D360, D364, D435).** `[table]
heat_loss` gives a premixed table a sixth axis η, the share of the
sensible enthalpy above a floor temperature that a state has lost. The
states come from burner-stabilised flamelets at 0.7 to 0.07 of ρ_u S_L
(`burner_flux_ratios`; van Oijen & de Goey 2000), linear in η between
them at each progress; past the coolest one (about η 0.3) the
composition freezes and the sources fade to zero at η = 1. The first
version kept the adiabatic composition at every level and took the
rates of the mechanism at the cooled state: the hot radicals made the
rates rise with the loss (40 times the adiabatic peak at the wall
temperature), and it was dropped. `[chemistry] enthalpy_deficit`
carries ψ, fed by the heat the walls of the energy equation take; the
cells read the level whose enthalpy lies ψ below the adiabatic one. The
η = 0 level equals the table without levels bit for bit. Lean hydrogen
slot flame beside a wall at 350 K: the walls' heat in ψ equals the
ledger's conduction to 2e-4, ψ out matches walls and inlets within
2.0 % (band 5 %, set after the first run with burner flamelets), held
cells −5.0 % (shown: about −4 % with adiabatic walls already). Ammonia (konnov-nh3): NH₃–air 7.38 cm/s (measured 6 to
7), 60/40 NH₃–H₂ 28.1 cm/s (measured about 35); its table φ 0.8 to 1.2
with levels and NO (31 minutes) and its cooled slot flame
(walls' heat to 4e-4, deficit out +3.7 %, held −1.8 %; NO near the walls falls to the 1.3·10⁻³ of the cooled flamelets, shown). Gaps: the flame speed closure ignores the levels,
radiation and conjugate interfaces do not feed ψ, non-adiabatic
counterflow flamelets for diffusion tables, flamelets that cool after they burn (NO near cold walls), unsteady flamelets, H
cross-diffusion, the blend's speed 20 % low.
