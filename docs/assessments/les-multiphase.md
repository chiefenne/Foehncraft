# LES with volume of fluid and with the Euler–Euler multiphase model: assessment (D489 to D496)

Status: assessment 2026-12-13, requirements only, **no code before the
maintainer's go**. Decisions and stages: [step 38 page](../requirements/step38-les-multiphase.md).
Asked by the maintainer on 2026-12-13 ("when LES is implemented can we do
LES-VOF combined and also LES Eulerian-Multiphase?", then "yes, but no
coding, we just update our reqs"). Code state checked on `dev-integration`
at `cbb5c70` (after the LES dynamic procedure `4b06df2`, MP5a to MP5e,
CV2b, HP9). Method sources are the cited papers only (D201); other codes
are not named. No uploaded paper was used.

**Short answer.** Yes, both. They are two different things:

- **LES-VOF** resolves the interface (free surfaces, large bubbles, jets,
  waves) and filters the turbulence around it. The engineering practice is
  well established: a normal subgrid model in each phase, its eddy
  viscosity damped at the interface, the interface's own subgrid terms
  neglected. The interface subgrid terms (subgrid surface tension, subgrid
  transport of the volume fraction) are a research front with mostly
  a-priori tests. The blocker for us is cost: LES-VOF needs ranks and the
  GPU, and every multiphase case is on one rank today.
- **Euler–Euler LES** (also called EE-LES) filters the averaged two-fluid
  equations of dispersed bubbles. It is established for bubble columns and
  plumes since about 2001, cheap (bubble-sized cells, tens to hundreds of
  thousands of cells), and fits our two-fluid track (per-phase turbulence,
  Ma 2017 bubble sources, blending). It needs a filter wider than the
  bubbles and a time scheme better than BDF1.
- The **hybrid of both** (resolved interfaces where the mesh can carry
  them, dispersed bubbles elsewhere, MP8, D376) is the most advanced
  variant and has its own subgrid terms (Meller, Schlegel & Klein 2022).

**Recommendation.** Euler–Euler LES first (stage LM1), because it runs on
one rank and has a clear benchmark (Deen et al. 2001), then the shared
prerequisite "multiphase on ranks" (LM2), then basic LES-VOF (LM3), then the
dynamic procedure and one-equation subgrid energy for both (LM4), then the
interface subgrid closures (LM5), hybrid RANS-LES (LM6), and LES in the
morphology-adaptive hybrid after MP8 (LM7).

Contents

1. What the code has today (verified)
2. State of the art: LES with resolved interfaces (VOF)
3. State of the art: Euler–Euler LES of dispersed flows
4. State of the art: the hybrid of both
5. Variants from simple to advanced
6. Gaps against the current code
7. Validation data
8. Risks
9. Stage plan
10. Decisions for the maintainer (cards)
11. References

## 1. What the code has today (verified)

Checked in the source on `dev-integration` `cbb5c70`, 2026-12-13.

**LES (step 37).** `[les]` with σ (default), WALE, Vreman, AMD, Smagorinsky
and none; the dynamic procedure `[les.dynamic]` (Germano identity with
Lilly's least squares, test filter over the face neighbours, Lagrangian,
volume, plane or local averaging); filter widths (cube root, rational
length scale, largest extent, Scotti); kinetic-energy-preserving
convection `kep` with the per-face blending D174 (`wiggle`,
`mesh-quality`); the transient Rhie–Chow form; CN, BDF2, `rk3`, `rk3-imex`;
synthetic inflow; equilibrium and thermal wall models; DDES, IDDES, Δ_SLA
and shielded σ on SST (`[turbulence.hybrid]`); LES statistics and spectra;
LES on ranks bitwise; subgrid heat and scalar flux with Pr_t.

**What `[les]` refuses** (`crates/foehncraft-flow/src/les.rs`, fn
`refused`, diagnostic LES001): steady cases, a RANS model, regions,
**`[vof]` and `[two_fluid]` ("a multiphase model")**, the all-speed form,
species. `rk3`/`rk3-imex` also refuse every multiphase model (`rk.rs`,
LES003).

**VOF (`vof.rs`, MP1, MP2).** Two immiscible fluids, one momentum equation
for the mixture; α advected explicitly in sub-steps with THINC (default),
CICSAM or upwind; the mass flux that convects momentum is the one that
moved α (consistent mass and momentum transport, a good base for an
energy-preserving scheme); ρ and μ arithmetic in α per cell and face;
continuum surface force in balanced-force form, curvature from α smoothed
twice, contact angle 90° only; energy with series conductivity; phase
change by the interface energy (Rattner & Garimella 2014). **VOF refuses
(VOF002): any turbulence model**, steady cases, a variable density of
`[energy]`, scalars and species, `[buoyancy]`, regions, sprays, immersed
bodies, the coupled algorithm, MRF and sliding, a moving mesh, **a
restart, periodic boundaries**. VOF is laminar-only today.

**Euler–Euler (`twofluid*.rs`, MP3 to MP5e, CV0 to CV2b).** Up to 8
dispersed phases against one continuous liquid (or blended continuous
phase, MP5e), own momentum and α per phase, α explicit second-order bounded
with exact sum (MP5a), drag, lift, wall lubrication, Burns et al. (2004)
turbulent dispersion (the Favre-averaged drag, built on the RANS k and
ν_t), virtual mass, Sato bubble viscosity, Ma et al. (2017) bubble-induced
k and ε sources, an own k per dispersed phase (MP5b, k-ε and SST), full
enthalpy per phase (MP5c), cavitation, wall boiling, restart. **The
two-fluid model refuses (TWF002): a time scheme other than BDF1**, an
adaptive time step, steady cases, `[vof]`, `[energy]`, scalars, species,
`[buoyancy]`, regions, sprays, immersed, coupled, MRF and sliding, moving
mesh, **periodic boundaries, convective outlets**, `[flow] body_force`.

**Unguarded combination found.** `[two_fluid]` with SST and
`[turbulence.hybrid]` (DDES, IDDES, shielded σ) is refused neither by
`twofluid.rs` nor by `turbulence/hybrid.rs`, and no case or check has run
it. It would run the liquid's SST in DES mode with RANS bubble sources and
RANS turbulent dispersion, which is untested physics. It should be refused
until a stage validates it (D494 below).

**Ranks.** `ranks.rs` (`supported_solver`) refuses gravity, so every VOF
and two-fluid case (they need `[gravity]`) is one rank today; VOF002 and
TWF002 list ranks too. GPU entries of the two-fluid model are built and
never run on a GPU; VOF runs in the shared device kernels.

## 2. State of the art: LES with resolved interfaces (VOF)

**The filtered equations.** Filtering the one-fluid equations across a
sharp interface gives, besides the usual subgrid stress, terms that exist
only at the interface: the subgrid transport of the volume fraction
(ū α − ū ᾱ), the subgrid surface tension (filtered σκn δ minus its value
from filtered fields), subgrid parts of the viscous term (the viscosity
jumps) and, with Favre filtering, a residual in the continuity equation
(Labourasse et al. 2007; Toutant et al. 2008, 2009; Vincent et al. 2008;
Trontin et al. 2010). A-priori tests from DNS show that near the interface
these terms can be as large as the subgrid stress, and that they do not
look like any single-phase model.

**A-priori closures.** Hasslberger, Ketterl & Klein (2020) filtered a DNS
of a wobbling bubble in turbulence: gradient models of the α flux performed
worst (counter-gradient transport); models proportional to α(1−α) and
scale-similarity models performed well; for the subgrid surface tension a
scale-similarity model with a second, surface-weighted filter was robust.
Saeedipour & Schneiderbauer (2019) put the work of surface tension into
the subgrid kinetic energy and an eddy viscosity of mixing-length form,
and later (2021) closed the convective, surface-tension and continuity
subgrid terms of a Favre-filtered LES-VOF with it; better spectra and drop
size distributions than Smagorinsky in phase inversion and in decaying
turbulence with a flat interface. Aniszewski et al. (about 2012, arXiv
1404.7072) closed the subgrid surface tension by approximate deconvolution
of the velocity and a second interface advection. Learned closures of the
subgrid interfacial area are appearing (Bhattacharjee, Hatashita & Jain,
arXiv 2604.23946, 2026), with regime-dependent accuracy.

**Engineering practice ("large eddy and interface simulation").** Most
LES-VOF in use resolves the interface with the mesh and treats it like a
deformable wall for the turbulence: a standard subgrid model in each phase,
the eddy viscosity damped towards the interface, the interface subgrid
terms neglected (Reboux, Sagaut & Lakehal 2006; Liovic & Lakehal 2007).
Breaking waves (Lubin et al. 2006, 2011), plunging jets (Li, Yang & Zhang
2023: coupled level set and VOF, Vreman model, 10 cells per jet diameter,
mean void and velocity against Deshpande et al. 2012, bubble sizes on the
d^(−10/3) law) and ship wakes (implicit LES where ν_sgs ≪ ν) are done this
way. The RANS counterpart is the interface damping of the ω or ε source
(Egorov 2004; Frederix et al. 2018), which we would need anyway to lift the
VOF002 refusal of turbulence models.

**Sub-filter interface dynamics.** Herrmann (2013) and the dual-scale
method of his group (Goodrich, Kedelty & Herrmann 2022) keep a fully
resolved interface on a fine overset grid and close every interface term
exactly by explicit filtering; only the subgrid velocity there is
modelled. Most accurate, very expensive (32³ LES with a 512³ interface
grid), research grade. Han & Desjardins (2024) model films thinner than a
cell inside a two-plane VOF reconstruction (bag breakup at 25 cells per
drop diameter); this needs a geometric (PLIC) VOF.

**Numerics.** An LES needs low numerical dissipation, but a sharp interface
needs bounded α and a balanced force. Energy-preserving two-phase schemes
on collocated unstructured meshes exist (Valle, Trias & Castro 2020) and
require consistent mass and momentum transport, which our VOF has.
Spurious currents and interface compression feed momentum into mixed
cells and bias the resolved stresses (Hwang & Gorlé 2026: curvature
accuracy and the compression term changed the wave-coherent stress over
waves by a factor of up to 2.7). The dynamic procedure across an interface
is delicate: the test filter mixes the phases and the density jump; the
published two-phase LES use either Favre filtering or keep the averaging
inside one phase (our reading of the literature; we found no study that
settles it).

## 3. State of the art: Euler–Euler LES of dispersed flows

**Formulation.** The averaged two-fluid equations are filtered once more;
the continuous phase gets a subgrid model, the dispersed phase usually
none or a response-time-scaled one. Classical case: the square bubble
column of Deen, Solberg & Hjertager (2001), Smagorinsky with C_s about
0.1, PIV data of mean and fluctuating velocities. Milelli (2002) and
Lakehal, Smith & Milelli (2002) found that the filter must be wider than
the bubbles (about 1.2 to 1.5 times the diameter) for the averaged
closures to hold. The review of Dhotre et al. (2013) summarises:
C_s 0.08 to 0.12 in bubbly flows (larger values damp the plume into a
steady state); Sato's bubble viscosity has little effect; source terms of
the bubbles in a one-equation subgrid energy (Pfleger-type) do better;
the dynamic procedure needs no tuning but can be unstable; lift drives the
plume spreading and may need other values than in RANS; statistics over
at least one flow-through time.

**One-equation subgrid energy.** Niceno, Dhotre & Deen (2008) transported
the subgrid kinetic energy with bubble sources and found it better than
the dynamic Smagorinsky model; it also gives the subgrid k that the
turbulent dispersion force and the dispersed-phase response need.

**HZDR line.** Ma, Ziegenhein, Lucas, Krepper & Fröhlich (2014, 2015):
Smagorinsky with near-wall damping, the bubble-induced part added to the
subgrid viscosity, cells about one bubble diameter, rectangular column of
Akbar et al. (2012); LES better than URANS at the higher gas flow, both
under-predict fluctuations at the low one. Ma et al. (2017) gave the DNS-
based bubble sources we use in RANS (MP5b), and Ma, Lucas, Jakirlić &
Fröhlich (2020, J. Fluid Mech. 883, CC BY) note that scale-resolving
simulations reproduce the Deen plume even without bubble-induced
turbulence, because plume meandering dominates there.

**Subgrid dispersion.** Long et al. (2023) model the subgrid turbulent
dispersion of the bubbles from the Favre-averaged drag with subgrid
fluctuations and a bubble-modified subgrid viscosity; spectra show the
−5/3 slope of shear turbulence and the −3 slope of bubble-induced
turbulence.

**Gas–solid analogue.** Filtered two-fluid models for fluidised beds
(sub-filter drag corrections from fine two-fluid runs) are the same idea
for particles; relevant later for the bubbling bed (step 35), not for this
plan.

## 4. State of the art: the hybrid of both

The morphology-adaptive multifield two-fluid model (resolved interfaces as
VOF-like fields, small bubbles as dispersed fields) has its own filtered
form: Meller, Schlegel & Klein (2022) derived five unclosed subgrid terms,
modelled the convective and surface-tension parts and tested them
a-posteriori on rising bubbles on coarse meshes. Meller, Krull, Schlegel &
Tekavčič (2024) transfer resolved structures that the mesh can no longer
carry into the dispersed fields (rising bubble, phase inversion, plunging
jet). This is our MP8 (D376) with LES on top; it waits for MP6 and MP8.

## 5. Variants from simple to advanced

LES-VOF (V):

| Id | Variant | Content | Cost |
|---|---|---|---|
| V1 | Basic LES-VOF | `[les]` with `[vof]`: subgrid stress ρ ν_sgs with the mixture density of the face, ν_sgs from the resolved velocity (σ default); optional damping of ν_sgs towards the interface (by the distance to the α = ½ surface in filter widths); interface subgrid terms neglected; `kep` with the wiggle blend on interface faces; CN or BDF2; ledger with the surface energy σA as a row | small |
| V2 | VOF with RANS and hybrid | lift VOF002 for k-ω SST and k-ε with the interface damping of the ω/ε source; DDES/IDDES on it (big free-surface equipment) | medium |
| V3 | Dynamic and one-equation | the dynamic procedure in Favre form, averaging kept in one phase (mask at the interface) or Lagrangian; one-equation k_sgs with a surface-tension production (Saeedipour & Schneiderbauer 2019) | medium |
| V4 | Interface subgrid closures | subgrid α flux ∝ α(1−α) or scale-similar; subgrid surface tension by scale similarity with a surface-weighted filter (Hasslberger et al. 2020); tuned and judged a-priori from our own fine VOF runs (D106 datasets) before a-posteriori use | medium to large |
| V5 | Geometric VOF | PLIC reconstruction and height-function curvature on polyhedra, contact angles; needed for sub-cell films (Han & Desjardins 2024) and for low spurious currents | large, separate decision |
| V6 | Dual-scale interface | fine overset interface grid closing the interface terms exactly (Herrmann 2013; Goodrich et al. 2022) | research, later |
| V7 | LES-VOF with heat and phase change | subgrid heat flux per phase with Pr_t, MP2 phase change under LES | small after V1 |

Euler–Euler LES (E):

| Id | Variant | Content | Cost |
|---|---|---|---|
| E1 | Basic EE-LES | `[les]` with `[two_fluid]`: subgrid model on the continuous phase (α_l ρ_l ν_sgs), dispersed phases laminar or with ν_sgs scaled by the Tchen response (as MP5b); bubble-induced part as an added subgrid viscosity (Sato form, existing key) or off; Burns turbulent dispersion with the subgrid k and ν_sgs instead of RANS (resolved dispersion is explicit); BDF2 and CN for the two-fluid model; a filter-to-bubble field Δ/d with a warning below 1.2 | small to medium |
| E2 | One-equation k_sgs with bubble sources | k_sgs transported, Ma 2017 sources rescaled to the subgrid part (Niceno et al. 2008; Pfleger-type); dynamic procedure on the liquid (α_l-weighted test filter) | medium |
| E3 | Hybrid RANS-LES of two-fluid flows | DDES/IDDES/shielded σ on the liquid's SST with the bubble sources switched between RANS and subgrid form; first refuse the combination (D494) | medium |
| E4 | Subgrid dispersion and drag | subgrid turbulent dispersion from the Favre-averaged drag with k_sgs (Long et al. 2023); subgrid drag correction where Δ is close to d | medium |
| E5 | Size groups under LES | MP6 breakup and coalescence kernels fed by ε_sgs | after MP6 |

Hybrid (H):

| Id | Variant | Content | Cost |
|---|---|---|---|
| H1 | LES of the morphology-adaptive model | MP8 (D376) with the five subgrid terms of Meller et al. (2022) and the resolved-to-dispersed transfer (Meller et al. 2024) | large, after MP6, MP8 |

## 6. Gaps against the current code

| Gap | Where (verified) | Needed by |
|---|---|---|
| `[les]` refuses `[vof]` and `[two_fluid]` | `les.rs` fn `refused`, LES001 | V1, E1 |
| VOF refuses every turbulence model | `vof.rs` fn `validate`, VOF002 | V2, V3 (one-equation k_sgs reuses the turbulence path) |
| VOF refuses a restart and periodic boundaries | `vof.rs`, VOF002 | long LES statistics, channel-type checks |
| Two-fluid model only BDF1 | `twofluid.rs` (scheme check), TWF002 | E1 (BDF1 damps the resolved scales) |
| Two-fluid refuses periodic boundaries and convective outlets | `twofluid.rs`, TWF002 | periodic bubbly channel, open columns |
| Multiphase on ranks: gravity refused | `ranks.rs` fn `supported_solver` | V1 at realistic sizes, E1 beyond small columns |
| `rk3`, `rk3-imex` refuse multiphase | `rk.rs`, LES003 | optional (CN is enough first) |
| Turbulent dispersion and Tchen response use RANS k | `twofluid_turbulence.rs`, kernels `twofluid.rs` | E1 (subgrid k needed) |
| No subgrid k in `[les]` (equation-free slot only) | `les.rs` (one-equation k_sgs is a "later" item of step 37) | E2, V3 |
| Dynamic test filter blind to α jumps | `sgs_dynamic.rs` | V3, E2 |
| Curvature from smoothed α, contact angle 90° only, no PLIC | `vof.rs` | V5 |
| `[turbulence.hybrid]` with `[two_fluid]` not refused, never checked | `twofluid.rs`, `turbulence/hybrid.rs` | E3 (guard now) |
| GPU entries of the two-fluid model never run on a GPU | memory of MP5 | cost of V1/E1 at scale |

## 7. Validation data

Published numbers only enter the repository; data files only with a
licence that allows it (D201, the DNS licence rule). Owner-uploaded papers
stay internal.

Euler–Euler LES:

- Deen, Solberg & Hjertager (2001): square bubble column 0.15 × 0.15 ×
  0.45 m, PIV mean and RMS liquid velocities, d ≈ 4 mm. The standard EE-LES
  benchmark; small (about 40 k cells at Δ ≈ 1.5 d). Core case.
- Akbar et al. (2012), HZDR rectangular column (used by Ma et al. 2014):
  two gas fluxes, velocity fluctuations; reachability to be checked (HZDR
  hosts were refused by curl before, page fetch worked).
- Becker, Sokolichin & Eigenberger (1994): flat column, plume oscillation
  period (a dynamic quantity LES must get and RANS cannot).
- Wang et al. (1987, in the repo) and Hosokawa & Tomiyama (2009): pipe
  flows, for the hybrid variant and comparison with MP5b.
- Santarelli & Fröhlich (2015, 2016) bubble-resolved channel DNS, as
  published values in Ma et al. (2020, CC BY): subgrid bubble sources.

LES-VOF:

- Turbulent Rayleigh–Taylor mixing: growth constant α_b ≈ 0.02 to 0.03
  (Dimonte et al. 2004), published number, periodic box (needs VOF on
  periodic boundaries).
- Plunging jet: Deshpande, Trujillo, Wu & Chahine (2012) mean void and velocity,
  as in Li et al. (2023); needs ranks.
- Dam break with an obstacle: Kleefsman et al. (2005) water heights and
  pressures; licence of the data files to be checked; laminar today, LES
  shows the difference.
- Breaking waves: Ting & Kirby (1994, 1996) LDV of spilling and plunging
  breakers, as in Lubin et al. (2006).
- Hydraulic jump at Fr 2: Mortazavi, Le Chenadec, Moin & Mani (2016) DNS,
  published profiles.
- Interface subgrid terms: our own fine VOF runs filtered a-priori
  (decaying turbulence with a flat interface, after Trontin et al. 2010;
  phase inversion, after Vincent et al. 2008), kept as D106 datasets.

## 8. Risks

- **Cost.** LES-VOF of a plunging jet at 10 cells per diameter is tens of
  millions of cells; without multiphase on ranks and a GPU run it stays
  at demo size. EE-LES columns are small and run on one rank.
- **Filter against bubble size.** EE-LES needs Δ > d, so mesh refinement
  stops at about 1.2 d; there is no grid convergence in the usual sense.
  Report Δ/d and judge by statistics, not by GCI.
- **Time scheme.** The two-fluid model is BDF1 only; BDF1 damps resolved
  eddies, so E1 needs BDF2 or CN first (and the explicit α sub-steps
  inside a CN step must keep the sum exact).
- **Interface noise.** Spurious currents and α compression put momentum
  into mixed cells; `kep` without blending will feed it. The wiggle blend
  must act on interface faces, and the ledger must show the numerical
  share there.
- **Dynamic procedure across interfaces** can give negative or huge
  coefficients; needs masks, clipping and averaging in one phase.
- **Validation of interface subgrid terms** is thin: mostly a-priori
  studies; a-posteriori evidence is limited to a few cases. Pass bands are
  set after the first runs (as D485), and the docs say which terms are
  neglected.
- **Hybrid RANS-LES on two-fluid flows is unguarded today** (section 1).
- **Scope creep.** V5 (geometric VOF) and V6 (dual scale) are large; they
  get their own decisions.

## 9. Stage plan

Agent time for code and checks; runs as tracked cloud background tasks of
at most 2 h on coarse meshes (D485). Each stage: gallery entry with 1 to 3
field images, cases, recipe, README "What works today", docs (D18), a
check script with PASS/FAIL lines.

| Stage | Content | Code | Checks and runs |
|---|---|---|---|
| LM0 | Guard: refuse `[turbulence.hybrid]` with `[two_fluid]` until LM6 | minutes | one validation test |
| LM1 | EE-LES basic (E1): lift LES001 for `[two_fluid]`, BDF2 and CN for the two-fluid model, subgrid k for Burns dispersion and Tchen response, Δ/d field and warning, bubble subgrid viscosity option | 4 to 6 h | Deen column (1 to 2 h), plume spectra, laminar-limit test |
| LM2 | Multiphase on ranks: gravity, VOF and two-fluid on ranks bitwise; VOF restart and periodic boundaries; two-fluid periodic and convective outlets | 5 to 8 h | ranks bitwise checks, restart continues |
| LM3 | LES-VOF basic (V1 + V7): lift LES001 for `[vof]`, ρ_f ν_sgs, interface damping option, `kep` with interface wiggle blend, surface energy in the ledger, subgrid heat flux | 3 to 5 h | Rayleigh–Taylor mixing (periodic), dam break with obstacle, plunging jet coarse |
| LM4 | Dynamic and one-equation for multiphase (V3, E2): Favre/phase-masked dynamic procedure, k_sgs with bubble and surface-tension production | 4 to 6 h | Deen column, RT mixing against LM1/LM3 |
| LM5 | Interface subgrid closures (V4): α flux, subgrid surface tension, a-priori tool on our own fine runs | 5 to 8 h | a-priori correlations, then a-posteriori RT and decaying turbulence |
| LM6 | Hybrid RANS-LES with multiphase (V2, E3): VOF with SST/k-ε and interface damping, then DDES/IDDES/shielded σ for VOF and two-fluid, bubble sources switching RANS/subgrid | 5 to 8 h | Wang pipe, Hosokawa pipe, open channel |
| LM7 | LES of the morphology-adaptive hybrid (H1) after MP6 and MP8 | not sized yet | rising bubble, phase inversion, plunging jet |

Later, no size yet: geometric VOF with PLIC and height functions (V5);
dual-scale interface (V6); learned subgrid interfacial area (only with a
model whose weights carry a licence, D168); size groups under LES (E5).

## 10. Decisions for the maintainer (cards, one at a time)

**Answered 2026-12-13**: card 1 Euler–Euler LES first (recommended);
card 2 interface closures from the start (NOT the recommendation: the
first LES-VOF stage LM3 includes the subgrid α flux and surface tension
closures behind switches, after an a-priori tool); card 3 one-equation
k_sgs from the start (NOT the recommendation: LM1 transports k_sgs with the
bubble sources); card 4 refuse DDES with the two-fluid model now
(recommended); card 5 core validation set of four (recommended). Stage
changes: LM1 grows to 6 to 9 h, LM3 to 8 to 12 h, LM4 shrinks to the Favre
dynamic procedure, LM5 becomes the a-posteriori comparison of the closure
variants; the step 38 page holds the final table. The list below is the
original proposal.

1. **Order** (D489): EE-LES first, then multiphase on ranks, then LES-VOF
   (recommended); or LES-VOF first; or both basic stages together.
2. **LES-VOF level** (D490): basic interface practice first and interface
   subgrid closures as a later measured stage (recommended); or closures
   from the start.
3. **EE-LES subgrid model** (D491): σ/WALE on the liquid with subgrid k
   from the model, bubbles as an added viscosity, one-equation k_sgs in
   LM4 (recommended); or one-equation k_sgs with bubble sources from the
   start.
4. **The unguarded DDES on two-fluid** (D494): refuse it in the first
   build stage LM0 (recommended); or let it run and validate it in LM6.
5. **Validation set** (D495): Deen column, RT mixing, dam break with
   obstacle, plunging jet as core (recommended); or a larger set with
   breaking waves and the hydraulic jump.

## 11. References

Read for this assessment (abstract, summary or full text): Aniszewski et
al.; Bhattacharjee et al.; Dhotre et al.; Goodrich et al.; Han &
Desjardins; Hasslberger et al.; Hwang & Gorlé; Li et al.; Long et al.;
Ma et al. (2014, 2020); Meller et al. (2022, 2024); Saeedipour &
Schneiderbauer (2019, 2021). The others are cited from those papers or
from earlier Foehncraft assessments; volume numbers of those are to be
checked before they enter a gallery page.


Aniszewski, Bogusławski, Marek & Tyliszczak, A new approach to sub-grid
surface tension for LES of two-phase flows, arXiv 1404.7072 (about 2012).
Akbar et al., rectangular bubble column measurements, HZDR (2012), as
used by Ma et al. (2014).
Becker, Sokolichin & Eigenberger, Chem. Eng. Sci. 49 (1994).
Bhattacharjee, Hatashita & Jain, Learning subgrid interfacial area in
two-phase flows with regime-dependent inductive biases, arXiv 2604.23946
(2026).
Burns, Frank, Hamill & Shi, 5th Int. Conf. Multiphase Flow (2004).
Deen, Solberg & Hjertager, Chem. Eng. Sci. 56 (2001).
Deshpande, Trujillo, Wu & Chahine, Int. J. Heat Fluid Flow 34 (2012).
Dhotre, Deen, Niceno, Khan & Joshi, Large eddy simulation for dispersed
bubbly flows: a review, Int. J. Chem. Eng. 2013, 343276.
Dimonte et al., Phys. Fluids 16 (2004).
Egorov, Validation of CFD codes with PTS-relevant test cases, EVOL-ECORA
D07 (2004).
Frederix et al., Nucl. Eng. Des. (2018).
Goodrich, Kedelty & Herrmann, A dual-scale sub-grid closure for LES of
phase interfaces with phase change, CTR Summer Program (2022).
Han & Desjardins, Subgrid scale modeling of droplet bag breakup in VOF
simulations, arXiv 2405.12441 (2024).
Hasslberger, Ketterl & Klein, Flow Turb. Combust. 105, 359–375 (2020).
Herrmann, Comput. Fluids 87, 92–101 (2013).
Hosokawa & Tomiyama, Int. J. Heat Fluid Flow 30 (2009).
Hwang & Gorlé, Manifestation of spurious currents and interface
regularization in wind turbulence over fast-propagating waves, arXiv
2602.18024 (2026).
Kleefsman, Fekken, Veldman, Iwanowski & Buchner, J. Comput. Phys. 206
(2005).
Labourasse et al., Towards large eddy simulation of isothermal two-phase
flows: governing equations and a priori tests, Int. J. Multiphase Flow 33
(2007).
Lakehal, Smith & Milelli, J. Turbulence 3 (2002).
Li, Yang & Zhang, Numerical investigation of mixed-phase turbulence
induced by a plunging jet, arXiv 2306.12695 (2023).
Liovic & Lakehal, J. Comput. Phys. 222 (2007).
Long, Yang, Yang, Li, Shi & Sommerfeld, Chem. Eng. J. 477, 147239 (2023).
Lubin et al., Coastal Eng. 53 (2006); Lubin, Kimmoun & Branger, Eur. J.
Mech. B (2011).
Ma, Ziegenhein, Lucas, Krepper & Fröhlich, CFD4NRS-5 (2014); Int. J. Heat
Fluid Flow 56 (2015).
Ma, Santarelli, Ziegenhein, Lucas & Fröhlich, Phys. Rev. Fluids 2, 034301
(2017).
Ma, Lucas, Jakirlić & Fröhlich, J. Fluid Mech. 883, A9 (2020), CC BY.
Meller, Schlegel & Klein, Flow Turb. Combust. 108, 895–922 (2022).
Meller, Krull, Schlegel & Tekavčič, Nucl. Eng. Des. 428, 113470 (2024).
Milelli, PhD thesis, ETH Zürich (2002).
Mortazavi, Le Chenadec, Moin & Mani, J. Fluid Mech. 797 (2016).
Niceno, Dhotre & Deen, Chem. Eng. Sci. 63 (2008).
Rattner & Garimella, J. Heat Transfer 136 (2014).
Reboux, Sagaut & Lakehal, Phys. Fluids 18 (2006).
Saeedipour & Schneiderbauer, Int. J. Multiphase Flow 121, 103128 (2019);
Favre-filtered LES-VOF of two-phase flows with eddy viscosity based
subgrid closures, Int. J. Multiphase Flow 144, 103780 (2021).
Santarelli & Fröhlich, Int. J. Multiphase Flow 75 (2015), 81 (2016).
Ting & Kirby, Coastal Eng. 24 (1994), 27 (1996).
Toutant, Labourasse, Lebaigue & Simonin, Int. J. Multiphase Flow 34
(2008); Toutant, Chandesris, Jamet & Lebaigue, Int. J. Multiphase Flow 35
(2009).
Trontin et al., Int. J. Multiphase Flow 36 (2010).
Valle, Trias & Castro, An energy-preserving level set method for
multiphase flows, J. Comput. Phys. 400, 108991 (2020).
Vincent et al., Comput. Fluids 37 (2008).
Wang, Lee, Jones & Lahey, Int. J. Multiphase Flow 13 (1987).
