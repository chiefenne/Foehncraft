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

## 3. One temperature in a porous region (D402)

`effective_conductivity` as a number or a model of k_f, k_s and ε:
`parallel`, `series`, `maxwell` (dispersed matrix), `sintered` (the
relation used for sintered powder and fibre wicks, Chi 1976; Faghri 2016)
and `halpin-tsai` with a shape factor. The two-temperature model of D271
stays for beds and stores with a finite heat transfer between gas and
matrix.

## 4. Outputs and limits (D403)

Per interface, in the log, `flow.json` and the result summary: saturation
state, range of the interface temperature, evaporated and condensed mass
flow, heat carried as latent heat, largest mass flux, pressure drops of
the liquid and the vapour along the interface, the largest capillary
pressure p_v − p_l (with a flat meniscus at the wettest point) against
2σ/r, and the warning CHT005 above the limit.

## 5. Stages

| Stage | Content | State |
|---|---|---|
| MF-B (part) | variable density per fluid | implemented 2026-12-03 |
| HP1 | porous region of one temperature | implemented 2026-12-03 |
| HP2 | phase-change interface, saturation level, capillary use | implemented 2026-12-03 (steady, laminar, no gravity) |
| HP3 | a flattened pipe in 3D with a composite wick (two wick layers), uniform-flux and convective cooling | next |
| HP4 | outputs: thermal resistance, equivalent conductivity, temperature uniformity, sonic and entrainment limits | next |
| HP5 | Engineering Gallery: a laptop heat pipe between a chip and a fin stack | next |
| Dry-out | liquid saturation in the wick, capillary pressure curve p_c(s), relative permeability, a dry-out front; the meniscus radius follows the local pressure difference | later (card 5), prepared by the capillary use of D403 |
| Later | gravity and tilt, transient start-up, non-condensable gas, boiling limit, implicit pressure coupling, GPU | not sized yet |

## 6. Checks

- a plate and a wick of one temperature in series: exact heat flow
  (`porous_equilibrium_wick_wall`);
- a flat pipe: evaporation equals condensation, the cooled wall takes the
  heat load to 10⁻⁶, more than 99.9 % of the heat as latent heat, liquid
  pressure drop against Darcy's law by hand, vapour pressure drop against
  plane Poiseuille flow, the kinetic resistance warms the heated wall
  (`heat_pipe_flat_slab`, tests `heat_pipe.rs`);
- open: a measured pipe (wall temperatures along the pipe at several
  loads), a level sweep.

## References

- A. Faghri, *Heat Pipe Science and Technology*, 2nd ed., Global Digital Press, 2016.
- S. W. Chi, *Heat Pipe Theory and Practice*, Hemisphere, 1976.
- V. P. Carey, *Liquid-Vapor Phase-Change Phenomena*, Taylor & Francis, 1992.
- R. W. Schrage, *A Theoretical Study of Interphase Mass Transfer*, Columbia University Press, 1953.
