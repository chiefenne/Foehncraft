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
| Limits | capillary pressure against 2σ/r, later sonic, entrainment and boiling limits, dry-out | D403 |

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

## 3. One temperature in a porous region (D402)

`effective_conductivity` as a number or a model of k_f, k_s and ε:
`parallel`, `series`, `maxwell` (dispersed matrix), `sintered` (the
relation used for sintered powder and fibre wicks, Chi 1976; Faghri 2016)
and `halpin-tsai` with a shape factor. The two-temperature model of D271
stays for beds and stores with a finite heat transfer between gas and
matrix.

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
- *boiling*: bubbles form in the wick at the heated wall (stage HP8).

Above the capillary limit the run warns with CHT005 (as before), above
any other limit with CHT006. The usual tools compute the same limits from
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
| HP1 | porous region of one temperature | implemented 2026-12-03 |
| HP2 | phase-change interface, saturation level, capillary use | implemented 2026-12-03 (steady, laminar) |
| HP3 | a flattened pipe in 3D with a composite wick (two wick layers), convective cooling (`heat_pipe_flat_3d`) | implemented 2026-12-03 |
| HP5 | Engineering Gallery: a laptop heat pipe between a chip and a fin stack (gallery 396b) | implemented 2026-12-04 |
| HP4 | outputs: thermal resistance, equivalent conductivity, temperature uniformity, vapour Mach and Weber numbers, capillary, sonic, entrainment and viscous limits, the `heat_pipe` block | implemented 2026-12-13 |
| HP6 | gravity and tilt: a reference density per closed fluid part, the hydrostatic head in the interface temperature and the capillary balance, the capillary limit with a head that does not scale (`heat_pipe_flat_3d_tilted`) | implemented 2026-12-13 |
| HP7 | dry-out: liquid saturation in the wick from the capillary pressure curve p_c(s), relative permeability, faces that run dry stop evaporating, a dry-out front | next (go 2026-12-13) |
| HP8 | boiling limit: the superheat of the liquid at the heated wall against the nucleation pressure 2σ/r_n, locally from the resolved fields | next (go 2026-12-13) |
| HP9 | GPU: porous regions and the phase-change interface on the GPU backend | next (go 2026-12-13) |
| Later | transient start-up, non-condensable gas, implicit pressure coupling, ranks | not sized yet |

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
- open: a measured pipe (wall temperatures along the pipe at several
  loads), a level sweep.

## References

- A. Faghri, *Heat Pipe Science and Technology*, 2nd ed., Global Digital Press, 2016.
- S. W. Chi, *Heat Pipe Theory and Practice*, Hemisphere, 1976.
- V. P. Carey, *Liquid-Vapor Phase-Change Phenomena*, Taylor & Francis, 1992.
- R. W. Schrage, *A Theoretical Study of Interphase Mass Transfer*, Columbia University Press, 1953.
- C. A. Busse, Theory of the ultimate heat transfer limit of cylindrical heat pipes, *Int. J. Heat Mass Transfer* 16 (1973) 169–186.
- E. K. Levy, Theoretical investigation of heat pipes operating at low vapor pressures, *J. Eng. Industry* 90 (1968) 547–552.
- T. P. Cotter, *Heat Pipe Startup Dynamics*, Thermionic Conversion Specialist Conference, Palo Alto, 1967.
