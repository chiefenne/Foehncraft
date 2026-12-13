# Step 31: heat pipes and vapour chambers

Maintainer request 2026-12-03: cooling of processors by heat pipes as an
industrial use case, with the full physics (cards 1 to 5 of the heat pipe
assessment) and the rule "wherever we can capture the physics better than
the usual models, we do". Ids taken by this page: D401 to D403.

## 1. What a heat pipe needs

A heat pipe is a closed container with a wall, a wick filled with liquid
and a vapour space. Heat evaporates liquid at the surface of the wick, the
vapour flows to the cooled end and condenses, and the capillary pressure
of the wick pumps the liquid back. The usual engineering models replace
the pipe by a bar of a high conductivity, or fix the saturation
temperature of the vapour as an input. This step resolves the pipe:

| Part | Model | Decision |
|---|---|---|
| Wall | solid region of the conjugate case | D150 |
| Wick | porous region, Darcy (and Forchheimer) flow of the liquid, one temperature for liquid and matrix with an effective conductivity | D270, D402 |
| Vapour | fluid region of its own, ideal gas, variable density at its own pressure | D194 (MF-B) |
| Wick surface | phase-change interface: saturation temperature of the local pressure, mass flux from the energy jump, optional kinetic resistance | D401 |
| Operating point | saturation level from the mass balance of the closed pipe | D401 |
| Limits | capillary pressure against 2σ/r with the hydrostatic head (HP6); sonic, entrainment and viscous limits (HP4); the boiling limit from the resolved wall superheat (HP8); dry-out of the wick on its capillary pressure curve (HP7) | D403 |
| Device | the CPU threads or one GPU (HP9): the porous terms and the rows of the interface pass through the device as host vectors once per outer iteration, the same code on every device | D401, D402 |

## 2. The phase-change interface (D401)

On a face between the wick (liquid side l) and the vapour (side v):

- T_i = T_sat(p₀ + p′_v): the face temperature is the saturation
  temperature of the local vapour pressure, p₀ the saturation level of the
  pipe and p′_v the solved pressure of the vapour relative to it;
- ṁ″ = (q_l − q_v) / L, with the conductive heat fluxes of both sides
  towards the face and L = h_fg(T₀) + (c_v − c_l)(T_i − T₀), so that the
  enthalpy the mass carries across the face and the latent heat close the
  first law exactly;
- the mass flux is the normal velocity of both flows at the face
  (ṁ″/ρ_l into or out of the wick, ṁ″/ρ_v into or out of the vapour);
- with `accommodation` σ̂ the kinetic resistance of Schrage in its linear
  form, h_i = (2σ̂/(2 − σ̂)) h_fg² ρ_v / (T_sat √(2π R T_sat)) (1 − p_sat/(2 ρ_v h_fg))
  (Carey 1992), acts in series on the liquid side.

In a steady state Σ ṁ = 0 over the interface. This condition fixes the
saturation level T₀: the solver corrects it by a secant step on the net
mass flow per outer iteration, sets p₀ = p_sat(T₀) and the operating
pressure of the vapour region to it. The saturation line is IAPWS-IF97
for water, or Clausius–Clapeyron through a given point for another fluid.

Numerics: the energy equation of wall, wick and vapour stays one matrix,
with the interface faces as rows of a given temperature. The mass fluxes
of the flow are the heat fluxes of the last energy solution, taken with
the interface temperatures that solution was solved with; the vapour
pressure of the iteration then sets the interface temperatures of the
next energy solve. Mixing the two (new interface temperatures against
old cell temperatures) makes the half-cell conductance at the interface
the gain of the loop, which grows with mesh refinement and needed strong
under-relaxation; taken consistently the loop needs none
(`pressure_relaxation`, `mass_relaxation` default 1). The residual table
shows the change of the level (`dTsat`) and the net mass (`NetMass`).

### Gravity and tilt (stage HP6)

With `[gravity]` every closed fluid part of a heat pipe (the liquid in the
wick, the vapour in the core) gets its own reference density ρ_ref, the
volume mean of its density at the start. Its reduced pressure
p′ = p − ρ_ref g·(x − x_ref) then needs no hydrostatic gradient, and the
body force of a cell is (ρ − ρ_ref) g with the reference of its own part
(`[buoyancy] model = "variable-density"`; with `none` there is no body
force and gravity enters only through the head). One reference for both
parts would leave a hydrostatic gradient of (ρ_l − ρ_v) g in one of them,
800 times the density of the vapour: the balance of the pressure gradient
and the body force would then decide the result.

At the interface the static pressures come back:
p_v = p′_v + ρ_v,ref g·(x_f − x_ref) and the same of the liquid. The
vapour's static pressure sets the interface temperature T_sat(p₀ + p_v),
and the capillary pressure p_c = p_v − p_l, which the wick has to hold,
includes the hydrostatic head (ρ_v − ρ_l) g·Δx: with the evaporator up
the liquid must climb, with the evaporator down gravity helps. The
`phase_change` block gives the range of the head along the interface
(`gravity_head`); `vapour_pressure_drop` and `liquid_pressure_drop` stay
the ranges of the reduced pressures (friction and inertia), and the run
writes the faces of each interface to `phase_<name>.csv` (position, area,
temperature, mass flux, static pressures, capillary pressure, head) for
maps of the wick surface.

Gravity with several fluids was refused (REG006) before HP6; it is now
allowed in the closed parts of a phase-change interface with the
`variable-density` model or none. Boussinesq (one density and one
expansion coefficient for all fluids) stays refused there, and so does
gravity with several fluids outside a heat pipe (a buoyancy model per
fluid comes with stage MF-C).

### Dry-out (stage HP7)

A wick with a `pore_radius` dries out where it cannot hold the
capillary pressure (on by default; `dry_out = false` keeps it wet). Each
cell of the wick takes the capillary pressure it has to hold,

  p_c = p_v(f) − p_l − p_c,0,

with the static vapour pressure at the nearest face f of the wick
surface, the static liquid pressure of the cell (its head included) and
p_c,0 the lowest p_v − p_l over the faces: the meniscus is flat at the
wettest point (the condenser end). Up to the entry pressure p_e = 2σ/r
the wick stays full; above it the larger pores empty along the curve of
Brooks and Corey (1964),

  s_e = (p_e / p_c)^λ,   s = s_r + (1 − s_r) s_e,

with the pore size index λ (`pore_size_index`, default 2) and the
residual saturation s_r (`residual_saturation`, default 0, reported
only). The liquid permeability falls with the relative permeability of
Burdine, k_rl = s_e^(3 + 2/λ), which divides the permeability of the
wick (the viscous resistance of the porous region grows by 1/k_rl). A
face of the wick surface evaporates and condenses on the share w the wick
wets, w = s_e of the cell behind it; the dry share 1 − w conducts from
the wick cell to the vapour cell through the face temperature
T_d = (g_l T_l + g_v T_v)/(g_l + g_v) of the two half-cell conductances,
and carries no mass. Where k_rl falls below `permeability_floor`
(default 10⁻⁴) the permeability is held at the floor, so that the
pressure of a drained cell stays defined, and w falls with the
permeability the cell would have, w = s_e k_rl / floor: a dry patch
stops evaporating instead of drawing liquid through the floor. The
saturation is relaxed from one outer iteration to the next
(`saturation_relaxation`, default 0.1; 0.5 lets the saturation and the
saturation level swing against each other). The wick starts to drain
once the operating point has formed (the level moves by less than
0.01 K and the net mass flow is below 10⁻³ of the evaporating one, at the
latest after 200 outer iterations): the first iterations overshoot the
capillary pressure, and a pipe near its limit (the slab at 92 %) ran
away when its wick drained in them. A run with dry-out stops only when
the saturation changes by less than 10⁻⁵ per iteration.

`pore_radius` is the radius of the largest pores (the bubble point), so
the classic capillary limit at 2σ/r is where the wick starts to drain;
the smaller pores still hold liquid at higher capillary pressures (with
λ = 2, at s_e = 0.25 the wick holds 2 p_e). Below the limit the wick
stays full and nothing changes. The `phase_change` block reports the dry
share of the interface area, Σ(1 − w)A/ΣA (`dry_fraction`), and the
lowest saturation (`saturation_min`); `phase_<name>.csv` gets a
`wetness` column, `fields.vtkhdf` a cell field `saturation` (NaN outside
the wick), and CHT005 says how much of the surface is dry.

The case `heat_pipe_flat_3d_dryout` stands the 3D pipe at 60° with the
chips up and gives it 100 µm pores: 2σ/r = 1.33 kPa against 1.5 kPa of
head, a classic capillary limit of 0 W. The CPU end drains (22.5 % of
the surface dry, saturation down to 0.03), the mean evaporator runs at
90.8 °C instead of 66.4 °C with a wet wick, the wall over the CPU at
119 °C, R_th 1.85 instead of 0.63 K/W, and all 20 W still leave as
latent heat. Over the tilt: no change up to 15°, 1 % dry at 30°, 10 % at
45° (the hottest wall 0.8 K warmer), 120 °C at 60°, 214 °C at 75°.

Not modelled: a measured p_c(s) of a screen or a powder (one Brooks–Corey
curve with textbook λ), the lower conductivity of a drained wick,
hysteresis between draining and wetting, the time a pipe takes to dry
out (steady only). The floor shows in a strongly dried pipe: at 60° the
mean evaporator temperature is 88.5, 90.8 and 92.2 °C with floors 10⁻³,
10⁻⁴ and 10⁻⁵ (the dry share 22.4 to 22.5 % for all three). A pipe whose
evaporator dries completely converges slowly (upright: not converged in
4000 outer iterations).

## 3. One temperature in a porous region (D402)

`effective_conductivity` as a number or a model of k_f, k_s and ε:
`parallel`, `series`, `maxwell` (dispersed matrix), `sintered` (the
relation used for sintered powder and fibre wicks, Chi 1976; Faghri 2016)
and `halpin-tsai` with a shape factor. The two-temperature model of D271
stays for beds and stores with a finite heat transfer between gas and
matrix.

### GPU (stage HP9)

A heat pipe runs on the GPU backend like any conjugate case:
`[run] backend = "cuda"` (or `--backend cuda`, `"hip"` for AMD) with foehn
built with the feature (`cargo build --release -p foehncraft-cli --features
cuda`). The flow and energy solves are the device kernels; the porous
resistance (`add_porous`), the rows of the phase-change interface, the
saturation level, the wick saturation of HP7 and the report read the device
fields as host vectors and write their rows back once per outer iteration,
the same code the CPU device runs (the CPU device and the GPU share the
kernels, `KernelFlow`). POR002 now refuses the GPU only for a porous matrix
with a temperature of its own (the two-temperature model, stage PM5 of the
porous plan); regions of one temperature (`effective_conductivity`) and
porous regions without the energy equation are accepted.

Run on a GPU: `python3 tools/check/heat_pipe_gpu.py --gpu` runs the five
heat pipe cases and two porous cases on the CPU and on the GPU and compares
every cell field (10⁻³ of its range) and the numbers of the heat pipe
report (R_th and the limits to 10⁻³, the temperatures to 0.02 K, the dry
share to 0.5 %). The maintainer ran it on a Colab GPU on 2026-12-13
([`tools/notebooks/heat_pipe_gpu_colab.ipynb`](https://colab.research.google.com/github/chiefenne/Foehncraft/blob/main/tools/notebooks/heat_pipe_gpu_colab.ipynb)) and
reported every step passed; the printed differences and run times were
not kept, so no CPU–GPU numbers or speed-up are quoted here. The
transfer of the porous and interface rows per outer iteration costs time on
large meshes; device kernels for them are later work.

## 4. Outputs and limits (D403)

Per interface, in the log, `flow.json` and the result summary
(`solves[].phase_change`): saturation state, range of the interface
temperature, evaporated and condensed mass flow, heat carried as latent
heat, largest mass flux, pressure drops of the liquid and the vapour along
the interface, the largest capillary pressure p_v − p_l (with a flat
meniscus at the wettest point) against 2σ/r, and the warning CHT005 above
the limit.

**The heat pipe report (stage HP4).** The block `solves[].heat_pipe` of
`result.json` and `flow.json`, one entry per interface, and the frame
"Heat pipe" of the log:

| Output | Definition |
|---|---|
| `evaporator`, `condenser` | the boundaries where the heat enters and leaves: `phase_change` keys `evaporator`, `condenser`, or found from the sign of the net heat of each boundary (more than 10⁻³ of the load) |
| `heat_load`, `heat_rejected`, `latent_share` | Q into the evaporator (W, as the heat balance books it), the heat out of the condenser, the share of Q the vapour carries as latent heat |
| `evaporator_temperature`, `condenser_temperature` | the area means T̄_e, T̄_c of the faces |
| `thermal_resistance` | R_th = (T̄_e − T̄_c)/Q, split at the saturation temperature into `evaporator_resistance` (T̄_e − T_sat)/Q and `condenser_resistance` (T_sat − T̄_c)/Q |
| `effective_length` | L_eff, the distance between the centres of the heat input and the heat output: the area centroid of each boundary, the boundaries weighted with their net heat (L_a + (L_e + L_c)/2 for one heated and one cooled section, the centre of the heat of several chips) |
| `cross_section`, `vapour_cross_section` | A and A_v: the volume of the case and of the vapour region over their length along the axis evaporator → condenser, or the keys of the same name |
| `equivalent_conductivity` | k_eq = Q L_eff / (A (T̄_e − T̄_c)): the conductivity of a solid bar that carries Q at the same ΔT |
| `uniformity` | the spread (largest minus smallest temperature) of the evaporator faces, of the condenser faces and of the whole outer wall (the boundary faces of the solids that are no symmetry planes), the area-weighted standard deviation of the outer wall and its range |
| `vapour_mach` | the largest Mach number |u|/√(γ R T) of the resolved vapour, with R = p₀/(ρ_v T₀) and γ = c_p/(c_p − R) |
| `weber` | the largest Weber number ρ_v u_t² 2r/σ of the vapour along the wick surface (u_t the tangential velocity of the vapour cell; entrainment above about 1) |
| `limits` | the heat transport limits (W) at the operating point, below |
| `limiting`, `limit_use` | the smallest limit and Q over it (`null` when the capillary limit is 0: with gravity, a wick that cannot lift the liquid at all) |

The limits:

- *capillary*: Q / capillary use. The pressure drops of the liquid
  (Darcy) and of the laminar vapour scale with the load, so the load at
  which the capillary pressure reaches 2σ/r follows from the resolved
  drops of one run. With gravity (HP6) the hydrostatic part of p_v − p_l
  does not scale with the load: the limit is the load factor at which the
  range of s·(friction) + (head) over the faces reaches 2σ/r, and 0 when
  the head alone reaches it (the wick cannot lift the liquid at all).
- *sonic* (Levy 1968; Chi 1976): the vapour chokes at the end of the
  evaporator, Q_s = A_v ρ_v h_fg √(γ R T₀ / (2(γ + 1))).
- *entrainment* (Cotter 1967): the vapour tears liquid from the wick
  surface, Q_e = A_v h_fg √(σ ρ_v / (2 r)) with r = `pore_radius`.
- *viscous* (Busse 1973): the vapour pressure falls to zero at the end of
  the condenser, from the resolved drop: Q_v = Q p₀ / Δp_v.
- *boiling* (stage HP8): bubbles grow in the wick at the heated wall
  where the liquid is superheated enough for the vapour nuclei in the
  cavities of the wall, of radius r_n (`nucleation_radius`, default
  2.54·10⁻⁷ m; Chi 1976). Over the faces between a solid cell and a wet
  cell of the wick (s_e ≥ 0.5, so a dry patch does not count), with the
  face temperature T_f from the two cell temperatures and their
  conductances and the static liquid pressure p_l of the wick cell
  (absolute: the vapour level at the wettest face, where the meniscus is
  flat, minus the capillary pressure, with its head), a bubble grows when
  p_sat(T_f) − p_l reaches 2σ/r_n, that is when the wall superheat
  T_f − T₀ reaches T_sat(p_l + 2σ/r_n) − T₀. The superheat of the wall
  grows with the load (conduction through the wall and the wick), so
  Q_b = Q min over the faces of (T_sat(p_l + 2σ/r_n) − T₀)/(T_f − T₀).
  The report gives the face that decides it (`boiling`: position, wall
  temperature, liquid pressure, 2σ/r_n, the two superheats) and the
  largest (p_sat(T_f) − p_l)/(2σ/r_n) (`nucleation_use`). The textbook
  limit (Chi 1976) takes the same criterion with a one-dimensional
  conduction through a cylindrical wick and the Clausius–Clapeyron slope;
  here the superheat comes from the resolved wall and wick, so the hot
  spot of the chip decides, and T_sat comes from the steam tables.

Above the capillary limit the run warns with CHT005 (as before; with
dry-out it says how much of the wick surface is dry), above any other
limit with CHT006. The usual tools compute the same limits from
one-dimensional correlations of the vapour and liquid flow; here the
capillary and the viscous limits come from the resolved pressure drops of
the actual geometry, and the vapour Mach and Weber numbers of the resolved
flow sit beside the sonic and entrainment correlations as a local check.
The temperature-pressure index of some recent papers is left out: it
mixes the two quantities with weights of the author's choice; R_th and the
two pressure drops are given separately.

## 5. Stages

| Stage | Content | State |
|---|---|---|
| MF-B (part) | variable density per fluid | implemented 2026-12-03 |
| HP1 | porous region of one temperature (`porous_equilibrium_wick_wall`) | implemented 2026-12-03 |
| HP2 | phase-change interface, saturation level, capillary use (`heat_pipe_flat_slab`, gallery 396) | implemented 2026-12-03 (steady, laminar) |
| HP3 | a flattened pipe in 3D with a composite wick (two wick layers), convective cooling (`heat_pipe_flat_3d`) | implemented 2026-12-03 |
| HP4 | outputs: thermal resistance, equivalent conductivity, temperature uniformity, vapour Mach and Weber numbers, capillary, sonic, entrainment and viscous limits, the `heat_pipe` block (gallery 396f) | implemented 2026-12-13 |
| HP5 | Engineering Gallery: a laptop heat pipe between a chip and a fin stack (gallery 396b) | implemented 2026-12-04 |
| HP6 | gravity and tilt: a reference density per closed fluid part, the hydrostatic head in the interface temperature and the capillary balance, the capillary limit with a head that does not scale (`heat_pipe_flat_3d_tilted`, gallery 396g) | implemented 2026-12-13 |
| HP7 | dry-out: liquid saturation in the wick from the capillary pressure curve p_c(s) (Brooks–Corey), relative permeability (Burdine), faces that run dry stop evaporating, a dry-out front (`heat_pipe_flat_3d_dryout`, gallery 396h) | implemented 2026-12-13 |
| HP8 | boiling limit: the superheat of the liquid at the heated wall against the nucleation superheat T_sat(p_l + 2σ/r_n) − T₀, locally from the resolved fields (`heat_pipe_flat_3d_boiling`, gallery 396i) | implemented 2026-12-13 |
| HP9 | GPU: heat pipes, porous regions of one temperature and porous flow without the energy equation on the GPU backend (`[run] backend = "cuda"` or `"hip"`); a matrix with a temperature of its own stays PM5 | implemented 2026-12-13 (GPU check passed on a Colab GPU, maintainer's report; numbers not kept) |
| Later | transient start-up, non-condensable gas, implicit pressure coupling, ranks, recorded CPU–GPU differences and run times (`tools/check/heat_pipe_gpu.py --gpu`) | not sized yet |

## 6. Checks

- a plate and a wick of one temperature in series: exact heat flow
  (`porous_equilibrium_wick_wall`);
- a flat pipe: evaporation equals condensation, the cooled wall takes the
  heat load to 10⁻⁶, more than 99.9 % of the heat as latent heat, liquid
  pressure drop against Darcy's law by hand, vapour pressure drop against
  plane Poiseuille flow, the kinetic resistance warms the heated wall
  (`heat_pipe_flat_slab`, tests `heat_pipe.rs`);
- the 3D pipe tilted by 30° with the chips up: the head along the wick
  against ρ_l g·Δx by hand (869 Pa), the capillary use rises by it, the
  capillary limit against the 1D estimate Q (2σ/r − head)/Δp_friction;
  the chips down raise the limit; a coarse wick below the head warns
  CHT005 (`heat_pipe_flat_3d_tilted`);
- the same pipe at 60° with 100 µm pores: with dry-out 15 to 35 % of the
  surface dry, the saturation below 0.1, the heat balance to 10⁻³, the
  evaporator more than 10 K hotter than with a wet wick and the condenser
  within 0.5 K; below the capillary limit the wick stays full; the five
  keys checked (`heat_pipe_flat_3d_dryout`);
- the boiling limit of the 3D pipe: 2σ/r_n against σ(T₀) of water by
  hand, the limit equal to the load times the ratio of the two superheats,
  decided under the GPU on the wall of the powder; 10 µm nuclei put it
  below the load (CHT006) with the same wall superheat
  (`heat_pipe_flat_3d_boiling`);
- the GPU backend (HP9): the heat pipe cases and the porous cases of one
  temperature pass the case checks and reach the device, a two-temperature
  store is refused with POR002, and the comparison of the GPU check passes
  against itself with the CPU in place of the GPU
  (`tools/check/heat_pipe_gpu.py`); with `--gpu` on a Colab GPU every
  CPU–GPU comparison passed (maintainer, 2026-12-13; numbers not kept);
- open: a measured pipe (wall temperatures along the pipe at several
  loads), a level sweep.

## References

- A. Faghri, *Heat Pipe Science and Technology*, 2nd ed., Global Digital Press, 2016.
- S. W. Chi, *Heat Pipe Theory and Practice*, Hemisphere, 1976.
- V. P. Carey, *Liquid-Vapor Phase-Change Phenomena*, Taylor & Francis, 1992.
- R. W. Schrage, *A Theoretical Study of Interphase Mass Transfer*, Columbia University Press, 1953.
- C. A. Busse, Theory of the ultimate heat transfer limit of cylindrical heat pipes, *Int. J. Heat Mass Transfer* 16 (1973) 169–186.
- E. K. Levy, Theoretical investigation of heat pipes operating at low vapor pressures, *J. Eng. Industry* 90 (1968) 547–552.
- R. H. Brooks, A. T. Corey, *Hydraulic Properties of Porous Media*, Hydrology Papers 3, Colorado State University, 1964.
- N. T. Burdine, Relative permeability calculations from pore size distribution data, *Trans. AIME* 198 (1953) 71–78.
- T. P. Cotter, *Heat Pipe Startup Dynamics*, Thermionic Conversion Specialist Conference, Palo Alto, 1967.
