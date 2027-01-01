# Step 41: melting and solidification (L35, L24, D540 to D552, D556, D553, D562, D564, D554, D568, D572, D579)

Status: maintainer request of 2026-12-24 (water and ice, plastics with what
injection moulding needs, metals, residual stress), planned in fifteen
decisions; **go for the ice block C1, C2, C4, C3, I1, R1**, the plastics and
metals each need their own go. **Stage C1 implemented 2026-12-24 (#508)**,
[gallery 508](../gallery/melting.md#latent-heat); **stage C2 implemented
2026-12-24 (#510)**, [gallery 510](../gallery/melting.md#melting-flow).

## Method

The enthalpy method on the fixed mesh (Voller & Prakash 1987; Voller &
Swaminathan 1991): each cell carries its liquid fraction f, the energy
equation stores ρ(h_s(T) + L f).

| Part | Choice |
|---|---|
| Latent term | ρVL(a₀f + a₁fⁿ + a₂fⁿ⁻¹)/Δt with the coefficients of the time scheme, a source linearised in T about the temperature that belongs to f |
| Pure substance | a changing cell is held at T_m by a stiff slope; f follows from the heat balance |
| Mixture, alloy | f linear between solidus and liquidus, the true slope |
| Which cells change | an active set, renewed after each solve; from the seventh solve of a call on, of two neighbours only the one further past its end (all at once can cycle) |
| Sensible heat | h_s of the solid below, of the liquid above, continuous at T_m; the h-form correction of D150 |
| Conductivity | between two cells the mean ∫k dT/ΔT (Kirchhoff) over the phases between their temperatures. The blend k_s + f(k_l − k_s) of a front cell held the front back (ice 1 % too thin on 200 cells), and a k that depends on which cell is changing jumps, so that some steps had no solution |
| Start of a step | the last level, not an extrapolation |
| Solid in the flow (C2) | at rest by the drag C (1 − f)²/(f³ + 10⁻³) per volume and velocity, implicit in the momentum rows of the CPU and GPU kernels (the sink of the immersed bodies), at most 10⁴ ρ/Δt so that the pressure multigrid keeps its positive definiteness |
| Sharp front (C4) | `[energy.melting] front = "sharp"`: the front as a plane across the cell that changes, normal to the heat flow, placed by the liquid fraction f; the layers of ice and water between the front (at T_m) and the faces conduct in series with the neighbours, so the conductance of each face of the cell takes a factor for each side |
| Place of the front (C4) | the place and f have to agree: a secant search inside the repeats of the energy solve, with limits that are dropped when the neighbours have moved |
| Sharp front in the flow (C4) | the cell that holds the front is at rest; the friction of its faces to the melt takes the distance to the front in place of that to the cell centre |
| Density change (C3) | the phase of `[vof]` that freezes: the ice is a share of the cell's volume, with its own density; the surface of the liquid moves with the volume (1 − ρ_s/ρ_l) that each step freezes, a source of volume in the pressure equation. The solid takes its volume one time step after the heat that froze it |
| Latent heat in the flow (C2) | with one density and a solid at rest the convected latent heat ∇·(ρ**u**L) is zero, so no extra term |

## Stages of the ice block

| Stage | Content | State |
|---|---|---|
| C1 | latent heat, exact fronts | implemented |
| C2 | melting with flow: drag of the solid, buoyancy of the melt | implemented |
| C4 | sharp front for pure substances on the same mesh, compared with the enthalpy method | implemented |
| C3 | density jump with a free surface | implemented |
| I1 | ice in pipes, tanks and heat stores | implemented |
| R1 | residual stress, first laws | implemented |

## Stages of the metals

Maintainer go of 2026-12-26. Casting first, then melt pools, then continuous
casting; porosity, segregation, hot-tear risk, mean grain size and dendrite
spacing, no resolved grains.

| Stage | Content | State |
|---|---|---|
| M1 | freezing paths of alloys, the gap to the mould, solidification times, feeding | implemented (#584, [gallery 584](../gallery/melting.md#casting)) |
| M2 | the solute that the melt carries: segregation | implemented (#592, [gallery 592](../gallery/melting.md#segregation)) |
| M3 | grain size, dendrite spacing, hot-tear risk | implemented (#594, [gallery 594](../gallery/melting.md#microstructure)) |
| R3 | creep and hardening by temperature | implemented (#605, [gallery 605](../gallery/melting.md#casting-stress)): laws of Ludwik, Norton and Garofalo, a slice that travels through a continuous casting; quenching left out |
| M4 | melt pools of welding and additive manufacturing | implemented for a flat surface (#597, [gallery 597](../gallery/melting.md#melt-pool)); keyholes open |
| M5 | continuous casting | implemented (#598, [gallery 598](../gallery/melting.md#continuous-casting)) |

What M1 does:

| Part | Choice |
|---|---|
| Freezing path | f(T) between liquidus and solidus: linear, lever rule 1 − (T_l − T)/((1 − k)(T_m − T)), Scheil ((T_m − T)/(T_m − T_l))^(−1/(1 − k)), or points. The solve uses the inverse T(f) and the true slope ∂f/∂T; what is left at the solidus changes there as a pure substance does. A step of the solve ends at the corner of the path, for steps across it went to and fro |
| Specific heat in the mush | between that of solid and liquid linearly in T, not in f; the stored heat is a function of T alone and closes |
| Gap | resistance 1/h between h of the liquid and of the solid by the fraction of the metal cell, plus β L (T_s − T)/k_gas below the solidus |
| Criterion of Niyama | G/√(−∂T/∂t) when a cell passes T_s + 0.1 (T_l − T_s), G by least squares over the neighbours of the same metal; the rate is the mean between 1.5 and 0.5 of that height above the solidus, for the rate of one step gets worse on finer meshes (the temperature of a cell falls in stairs as its neighbours freeze) |
| Feeding | pools of cells with f above 0.3 that hang together; hot spots are cells (or groups) that froze after all their neighbours |

## Stages of the plastics block

Maintainer go of 2026-12-25 for the main chain of the plastics, one stage
after the other; the special processes need their own go.

| Stage | Content | State |
|---|---|---|
| P1 | viscosity by shear rate, temperature and pressure, with shear heating | implemented (#519) |
| P2 | mould filling: frozen skin, weld lines, air traps, short shots | implemented (#544, #547): the filling with a law, venting walls, the fill time, the frozen layer; a gate at a pressure in a closed cavity with open vents, weld-line angle, air traps, short shots |
| P3 | compressible melt, packing, gate freeze, shrinkage, sink marks | implemented (#555): the pvT law of a phase, holding pressure, gate freeze, voids, density and shrinkage fields; no sink marks (the frozen layer carries no stress before R2) |
| P4 | crystallisation by cooling rate | implemented (#560): Nakamura's model carried with the melt, rates after Hoffman and Lauritzen or a bell curve, the heat of crystallisation, a viscosity factor, a no-flow temperature |
| P5 | the whole cycle with mould, coolant and ejection | implemented (#562, D562): `[mould]`, steel plates behind the walls, coolant, chained cycles, the heat account `mould.csv`, the ejection time |
| R2 | pressure frozen in, ejection, small warpage, relaxation | implemented (#564, D564): the melt pressure in the stress march, frozen-in pressure, `held` and `release`, relaxation time, shrinkage and small warpage; the mould lets go of the whole part at once: no ejector pins, no ejection force (maintainer decision) |
| P6 | short-fibre orientation | implemented (#566, D554): `[fibres]`, the law of Folgar and Tucker for the orientation tensor with a hybrid, quadratic or linear closure, six transported scalars; no slowed kinetics, no effect on the viscosity |
| R4 | large deflection, buckling, fibre direction | implemented (#568, D568): stiffness and expansion of solids by fibre orientation (`fibres`, `[[fibre_fields]]`), `[analysis] buckling`, `large_deflection` with `imperfection`; solids only, not yet together with the stress march of R2 |
| P7 | thermosets, rubber and resins that cure | implemented (#572, D572): `[vof.phase.cure]`, the rate of Kamal and Sourour, an induction time for rubber, the heat of the cure, the viscosity up to the gel point; no measured case, no diffusion control, no cure shrinkage |

### P1: the viscosity law

`[materials.<name>.rheology]` makes the `[fluid]` a generalised Newtonian
fluid, τ = η(γ̇, T, p) (∇**u** + ∇**u**ᵀ) with γ̇ = √(2 **D**:**D**)
(requirement L24).

| Part | Choice |
|---|---|
| Laws | `power_law` η = K γ̇ⁿ⁻¹; `cross` η₀/(1 + (η₀γ̇/τ*)¹⁻ⁿ); `carreau_yasuda` η∞ + (η₀ − η∞)(1 + (λγ̇)ᵃ)^((n−1)/a); `herschel_bulkley` τ_y(1 − e^(−mγ̇))/γ̇ + K γ̇ⁿ⁻¹ (the yield stress made smooth after Papanastasiou 1987); `cross_wlf` the Cross law with η₀ = D₁ exp(−A₁(T − T*)/(A₂ + T − T*)), T* = D₂ + D₃p, A₂ = Ã₂ + D₃p |
| Temperature and pressure | the first four by a shift along the line of constant stress, η(γ̇, T, p) = a η_ref(a γ̇), a = a_T e^(β(p − p_ref)), a_T after Arrhenius or after Williams, Landel and Ferry; `cross_wlf` by its own form. T is that of the energy equation (or `[fluid] temperature`), p the absolute pressure |
| Where it is evaluated | per face in every outer iteration, on the host: the shear rate of the interpolated cell gradients with the compact difference along the line of the centroids (at a wall the difference to the wall, the one the friction is computed with); T and p interpolated |
| Limits | `min_shear_rate` (default 10⁻⁶ 1/s), `min`, `max` (default 10¹² Pa s); `relaxation` between outer iterations; in a steady run the viscosity of a face changes by at most a factor of 2 per outer iteration, from the start value on (a uniform start has all its shear at the walls) |
| Stress | the full stress with the transposed part, as with a turbulence model; with a law also on outflow faces, from the gradient of the cell (see the lesson in [pitfalls](../pitfalls.md)) |
| Shear heating | the existing `[energy] viscous_heating`, Φ = η γ̇², with the viscosity of the law |
| Start and reference | the viscosity at γ̇ = 1/s, the start temperature of `[energy]` (else `[fluid] temperature`) and the operating pressure: the start value and the Reynolds number of the report |
| Output | cell fields `viscosity` (Pa s) and `shear_rate` (1/s) |

Limits of P1, refused with `RHE002`: turbulence models, `[les]`, `[vof]`,
`[two_fluid]`, `[species]`, `[regions]`, a material that melts, a variable
density, Runge–Kutta schemes, the coupled algorithm, several ranks. The
viscosity runs in device kernels, on the CPU and on a GPU; it has not been
run on a GPU yet. The values of a law are
the user's: the material database has no polymer grades yet.

## Decisions

- **D540** Enthalpy method on the fixed mesh as the base for all media, and
  a sharp front for pure substances as a second method (C4).
- **D541** The material says what melts (`[materials.<name>.melting]`): the
  same model for the fluid and for solid regions, and no switch in the case.
- **D542** 3D first; a shell solver for thin parts is a later option.
- **D543** Every flow stage on the CPU and one GPU, ranks after the ice
  block, stress on the CPU; an exact check per stage and one measured case
  per track, with the pass band set beforehand.
- **D544** The solid is held by a drag, not by fixed velocities: one form
  for the front of a pure substance and for the zone between solidus and
  liquidus of an alloy, with C a number or from the dendrite spacing.
- **D545** The solid stands still in the ice block; solid that floats or
  sinks needs its own go.

- **D546** The sharp front is a choice beside the enthalpy method, which
  stays the default: it holds for pure substances only, and an alloy has no
  front. It moves within the fixed mesh; no cell is cut and no mesh moves.
- **D547** The change of volume needs a surface that can move: it belongs to
  the phase of `[vof]` that melts (`[[vof.phase]] melting`), and a closed
  volume with one fluid keeps one density. The solid does not move, also not
  when the liquid below it grows: freezing from the top of a closed vessel
  needs a solid that carries stress.
- **D548** Water near 4 °C by its density curve in the body force only
  (`[buoyancy] expansion = "curve"`): the flow keeps one density in every
  other term, as in the Boussinesq model with one coefficient.
- **D584** Porosity by where it is to be expected, not by a pore: the
  criterion of Niyama and the pools of melt that no feeder reaches. The
  growth of pores with the pressure of the melt in the mush is left out: a
  form of it is under patent, and it needs gas contents that a user seldom
  has.
- **D592** The solute is one field, its mass over the metal of a cell (melt
  and solid), and only the melt carries it. The melt of a cell follows from
  the solute, the temperature and the freezing path (`lever` or `scheil`,
  for the latter with the solute that the solid keeps); so the melting range
  moves with the solute and no table of the phases is needed. The solute
  moves after the energy step of each time step, explicitly and in
  sub-steps, with the mass fluxes of the flow: conservative to round-off,
  first order in time. Enriched melt drives the flow through one expansion
  coefficient. One density: shrinkage does not feed the mush by itself.
- **D594** The structure of a casting comes from laws over the cooling
  curve of each cell, no grain is resolved (maintainer card 10): arms by
  their ripening time, grains by growth restriction and cooling rate, hot
  tears by the ratio of times of Clyne and Davies. The numbers of the alloy
  are given by the user; the index knows no strain.
- **D597** A melt pool lies below a flat boundary: a moving Gaussian beam and
  the losses as linear sources of the surface cells, the pull of the surface
  tension as a force on their melt. No recoil pressure, no keyhole, and no
  control of a machine from the result.
- **D598** A strand is a solid with one given velocity on a fixed mesh. The
  drag of the mush pulls the melt to it, and the solid that crosses a face
  carries no latent heat: a cell gains ρL Σ (1 − f) **v**·**S**, taken with f
  of the cell the solid comes from.
- **D605** The stress of a strand comes from one steady flow result: a slice
  travels through it with the metal. The metal flows by one law of strain and
  rate (Ludwik) or creeps beside a yield stress (Norton, Garofalo). A point
  keeps the place at which it set, so the change of shape of the casting is
  the displacement since then. The stress does not act back on the cooling.
- **D549** The residual stress is computed after the flow, on the mesh of the
  structure: a march through the field files of the run. A point carries no
  stress above the solidus and starts with its shape of the moment it falls
  through it; E(T), von Mises yield σ_y(T) with linear hardening. The stress
  does not act back on the flow or the heat. Creep and relaxation are the
  next laws.
- **D550** The viscosity of a melt is a law of the material
  (`[materials.<name>.rheology]`): a generalised Newtonian fluid with the
  usual laws and shifts, evaluated per cell in every outer iteration (P1).
- **D552** A filling is a volume-of-fluid run with the law in one phase
  (`[[vof.phase]] rheology`). The walls let the gas out where the melt
  presses on it (`[vof.venting]`), as the parting plane and the vents of a
  mould do: a sink of the gas in the cells at the walls, by the pressure
  above that behind the vents. The frozen layer is the cap of the law
  below the temperature at which it lets the melt flow; no second model.
  The stress of a filling has no transposed part (P2). A closed cavity is
  filled through open vents (`open`, `everywhere`), whose rate enters the
  pressure equation with its slope. A weld line is a ridge of the fill
  time, its angle that of the directions from which the two fronts came;
  an air trap is a cell that fills after all its neighbours
  (`derived = ["filling"]`). The gas stays incompressible in this stage.
- **D556** Packing and holding are the same run with a melt that can be
  compressed (`[vof.phase.pvt]`: the two-domain Tait equation, or a
  constant compressibility and expansion; stage P3). A cell of melt loses
  the share 1 − v(T, p)/v_old of its volume per step; the rate and its
  slope enter the pressure rows as the open vents do, and the volume
  fraction takes the same sink. The melt carries no tension: below the
  reference pressure of its law the gas takes the room it gives up
  (voids). The pressure correction of such a phase uses D = A⁻¹V, the
  answer of the momentum rows to a unit pressure gradient, as mobility
  (summed over a gap the conductance H³/(12 η) of a melt that sticks to
  the walls) in place of the row-sum form Δt/ρ, from three cells behind
  the front on. *2026-12-30:* a phase with a viscosity law and
  without `pvt` or foam takes this mobility too, up to the front: in a
  cell of melt and gas 1/D = α/D_melt + (1 − α)/D_gas. The viscosity
  of a face between two cells takes the volume fraction interpolated from
  the two cells, no longer the one its flux carries. The convective part of
  the density change is left out.
  The pressure coefficient of the viscosity stays the constant of P1
  (the shear-dependent form of a commercial code is under patent and is
  not used). Fields `melt_density`, `volumetric_shrinkage`
  (`derived = ["packing"]`), column `pvt_mass`.
- **D553** Crystallisation is the model of Nakamura carried with the
  melt (`[vof.phase.crystallisation]`; stage P4): the run transports
  θ = ∫ K(T) dt as a scalar per unit mass (`nakamura`, declared by the
  reader), the relative crystallinity is χ = 1 − exp(−θⁿ). θ and not χ,
  because the source of θ does not depend on θ: no start value, no stiff
  term. K(T) after Hoffman and Lauritzen (with an optional factor
  exp(c ΔT) for nuclei that grow in number with the undercooling) or a
  bell curve. The heat enters the energy equation per cell as that of the
  step θ just made, ρ α V X∞ ΔH (χ(θ) − χ(θ − K Δt))/Δt, so that the heat
  of a run sums to the crystallinity it made. The viscosity law of the
  phase is multiplied by 1 + f exp(−h/χᵐ). A viscosity law also takes a
  `no_flow_temperature`. The rate does not follow the pressure or the
  shear, and the pvT law does not follow χ. Field `crystallinity`
  (`derived = ["crystallinity"]`), probe column `_crystallinity`.
- **D562** The mould of a cycle is a wall model (`[mould]`; stage P5):
  behind every face of the named cavity walls a plate of the mould
  material, cut into layers with their heat capacity, heat only along its
  normal, and the coolant h_c (T − T_c) on its far side. The two-fluid
  solver takes no solid regions; what a cycle needs of the mould is its
  heat capacity and its coolant. The coupling is staggered: the energy
  equation has the convection condition 2k/Δ (T₁ − T_wall) towards the
  first layer in its matrix; after the step the flux that the condition
  took is the given flux of the plate, which takes one implicit step.
  What leaves the cavity enters the steel to round-off. A run is one
  cycle; `mould_walls.csv` carries the steel to the next (`start_from`),
  `open_time` is the pause with the mould open. `mould.csv` is the heat
  account (gate, mould, coolant, steel, part), with `shrinkage_heat` for
  the heat of the volume a compressible melt gives up, which the energy
  equation (heat by volume, constant `density`) does not keep.
  `ejection_temperature` and `ejection_share` give the time of ejection;
  ejector pins and their forces are not part of this stage.
- **D564** The stress of a moulding (stage R2) is the stress march of
  D549 with the melt pressure of the flow run. Liquid points carry −p. A
  point that sets starts from the pressure of that moment, the frozen-in
  pressure p_s (Baaijens 1991; Jansen and Titomanlio 1996):
  σ = −p_s I + C : (ε − ε_s − α (T − T_s)). What decides "set" is the
  solidus of the material or a field above a threshold (`set_field`,
  `set_above`: the crystallinity). The mould holds the `held` surfaces
  and lets go of all of them at `release`; the part then cools to
  `cool_to`. `relaxation_time` (K, s) relaxes the deviator by
  exp(−Δt/λ(T)) per step, exact for any step at constant strain; what the
  stress gives up is kept as a permanent strain. Two rules keep the
  balance solvable. Under a melt pressure an element sets as a whole (by
  the mean over its points): an element that is partly solid has shapes
  that nothing solid resists. And the melt presses on what is solid only:
  with the pressure linear between the corners of an element, the force
  ∫ N ∇p that the pressure differences inside the melt leave over is
  taken off exactly, and nodes that no solid element reaches carry no
  force; those differences are balanced by the flow. Exact for a slab
  after release: σ in the plane (1 − 2ν)/(1 − ν) (mean p_s − p_s), strain
  α (T_end − T_s) + (1 − 2ν) mean p_s / E; curvature of a strip
  12/h³ ∫ ε (y − h/2) dy with ε = (1 − 2ν) p_s / E + α (T_end − T_s).
  The mould lets go of the whole part in one step. Ejector pins (their
  number, place, shape and speed), ejection forces and a contact or
  friction simulation of the ejection are left out by the maintainer's
  decision of 2026-12-25 and need a new decision.
- **D554** The orientation of short fibres (`[fibres]`; stage P6) is the
  second-order tensor A = ⟨p p⟩ of Advani and Tucker (1987), turned by
  the law of Folgar and Tucker (1984):
  DA/Dt = W·A − A·W + ξ (D·A + A·D − 2 A₄:D) + 2 C_I γ̇ (I − 3 A), with
  L = D + W the velocity gradient, γ̇ = √(2 D:D), ξ = (r² − 1)/(r² + 1).
  A₄:D is closed by `quadratic` (A (A:D)), `linear`
  (−(I tr D + 2 D)/35 + (A tr D + I (A:D) + 2 (A·D + D·A))/7) or `hybrid`
  (f quadratic + (1 − f) linear, f = 1 − 27 det A). The six components
  are transported scalars without diffusion (`fibre_xx`, `fibre_yy`,
  `fibre_zz`, `fibre_xy`, `fibre_yz`, `fibre_zx`), with the `initial`
  orientation at the start and at the inlets. The flow moves them; after
  every time step the tensor of every cell is turned over the step with
  the velocity gradient of the cell (classical Runge-Kutta, substeps of at
  most 0.05 of strain, the trace set back to 1). In a filling the law acts
  where the first phase is, and the other phase keeps `initial`. The
  orientation does not act back on the flow. The reduced strain closure
  and its successors are left out.
- **D572** A resin that cures (`[vof.phase.cure]`; stage P7) carries its
  degree of cure α as a transported scalar without diffusion (`cure`).
  The rate is that of Kamal and Sourour (1973),
  dα/dt = (k₁ + k₂ αᵐ)(1 − α)ⁿ with k_i = A_i exp(−E_i/(R T)); without
  k₂ the reaction of order n. A resin with an induction time
  t_i = t₀ exp(E_i/(R T)) (Claxton and Liska 1964) starts to cure when
  the scalar `cure_induction` = ∫ dt/t_i(T) reaches 1 (Isayev and Deng
  1988). The flow moves the scalars; after every time step every cell
  cures for the step at its temperature (classical Runge-Kutta, substeps
  of at most 0.02 of cure; a step in which the wait ends cures for the
  rest of it). The heat ρ ΔH Δα/Δt of a step is a source of the energy
  equation in the next step. The viscosity of the phase is its law times
  (α_g/(α_g − α))^(C₁ + C₂ α) (Castro and Macosko 1982) below the gel
  point α_g and the largest value of the law from there on. In a filling
  the law acts where the phase is. Left for later: diffusion control near
  the glass transition, the specific volume by the degree of cure, the
  cure in the stress march of the structure solver.
- **D579** The two fluids of a filling keep their heat. The surface moves
  at the start of a step with the fluxes of the step before; the energy
  equation takes the same fluxes (`m_moved`) and the heat capacity of the
  time level n, so that Σ Ċ_f = −Δ(ρc_p) V/Δt in every cell and the step
  ((ρc_p)ⁿ (Tⁿ⁺¹ − Tⁿ)) V/Δt + Σ Ċ_f (T_f − Tⁿ⁺¹) = … is the conservative
  one. Every scalar beside the temperature moves the same way. `heat.csv`
  books the heat that crystals and cure set free (`released`) and the
  heat of the volume a phase with a `pvt` table gives up or takes in
  (`volume_heat`). Cases with `[vof.phase_change]` and with ice below a
  free surface keep the old rows: their front cells are held at the
  temperature of the change.

## Limits of C1, C2 and C4

One density, one rank, transient only; refused
with `MEL002`: turbulence models, Runge–Kutta schemes, moving meshes, species, scalars, sprays, two fluids,
radiation, porous regions of a melting material, orthotropic conductivity,
the accelerated, cycle-averaged and frozen-flow marches. The run on a GPU
uses the host rows of the energy refresh as volume sources do; it has not
been run on a GPU yet.
- **D568** A part with short fibres (stage R4) is a solid whose elements
  each have their own stiffness and expansion. The material with all
  fibres one way is transversely isotropic, with the moduli of Halpin and
  Tsai (ζ = 2 l/d along the fibres, 2 across, 1 for the shear along,
  (K_m/G_m)/(K_m/G_m + 2) for the shear across) and the expansion
  coefficients of Schapery. Its stiffness is averaged over the
  orientation tensor of the element (Advani and Tucker 1987, equation 29;
  the fourth tensor by the hybrid, quadratic or linear closure), its
  expansion as ⟨C⟩⁻¹ : ⟨C : α⟩ (Camacho and others 1990). The orientation
  comes from the flow stage P6 (`[[fibre_fields]]`, the cell nearest to
  the centre of the element) or is given for a part. Warpage beyond the
  small-deflection range has two analyses for models of solids. The
  buckling factor is the smallest positive λ of (K + λ K_σ) φ = 0, K_σ
  the stress stiffness of the linear answer under all loads; Lanczos on
  K⁻¹(−K_σ) in the inner product of K. Large deflection is the total
  Lagrangian form with E = ½ (FᵀF − I) and S = D (E − E_th), solved in
  equal load steps by Newton's method with the material and the stress
  stiffness; loads keep their direction. A flat part past its buckling
  load needs an `imperfection`, taken from the first buckling shape. Not
  in this stage: beams and plates, contact, arc length control, fibres in
  the stress march of D564.
- **D590** The chain against a measured moulding (ABS strip of Zoetelief,
  Douven & Ingen Housz 1996), with bands set before the first run. The mould
  gives by one number, the share of the gap per pressure
  (`mould_compliance`), which adds to the compressibility of the melt: no
  elastic mould, no cores that shift. A face whose viscosity is at half of
  its cap or above makes no heat of friction. The stress march takes the
  temperatures of flat cells with distances in units of the cell.
- **D599** Gas assist (stage P8): gas that runs through a thick melt is the
  two-phase flow of P2 with the whole viscous stress (`[vof] full_stress`).
  Without the transposed part the skin is far too thick. Judged on the film
  between plates (Halpern & Gaver 1994) and in a tube (Taylor 1961).
- **D600** Resin infusion (stage P8): `[vof.preform]` puts one preform of dry
  fibres into the whole mesh. The drag μ/K stands in the momentum rows, with
  the volume mean of the two viscosities, which is exact for a front across
  the flow; the surface moves with the step Δt/φ. No heat, no cure, no
  capillary pull, no direction in the permeability yet.
- **D602** Two melts (stage P8): both phases of `[vof]` may carry a viscosity
  law. Not together with cure, crystallisation, packing or venting, which
  know one melt; no third fluid, so no air in front of the two melts.
- **D603** Compression moulding (stage P8): a mesh in given motion closes the
  mould, the free surface and the venting walls do the rest. Judged on the
  force of a thin charge (Stefan 1874, Scott 1931). A press with a given
  force is left for later.
- **D604** Foam (stage P8): `[vof.phase.foam]` gives one melt dissolved gas
  and a number of equal bubbles, each in its shell of melt. The bubbles grow
  against the viscosity of the shell and are fed by diffusion; their growth
  is a source of volume in the pressure rows. Judged on the growth law solved
  by itself, on the balance of the gas, on Scriven's exact growth and on the
  bubbles that Han & Yoo (1981) filmed. Nucleation is left for later.
- **D676** Flow laws of pastes: `casson`, √η = √η_p + √(τ_y (1 − e^(−mγ̇))/γ̇)
  (Casson 1959, made smooth like the yield stress of `herschel_bulkley`), and
  `infinite_shear` for `cross`. `[analytic] type = "law-slit"` gives the exact
  slit profile of every law, by integration by parts over the shear rate.
  Judged on that profile (Herschel-Bulkley, Casson, Cross, Carreau-Yasuda)
  and on the force of a thin layer with a yield stress (Covey & Stanmore
  1981). A shear rate of its own for the paste in the cells of the surface
  was considered and dropped: under a thinner liquid the error is that of one
  viscosity per cell, first order in the cell size. Patent search of
  2027-01-01 (web search for patents on simulation with Casson, Cross and
  regularised yield-stress laws): nothing found but papers; this is no legal
  clearance.
- **D685** Partial slip at walls. A wall holds the liquid back with the friction
  g(s) = β s (Navier 1823) or k sᵐ along itself, s = |û − V|, V its velocity.
  û is the linear extrapolation from the cell, û = u_P + ∇u_P·(x_f − x_P);
  the boundary value of the gradient is û itself, so that at the end of the
  iteration the gradient is the fit to the neighbouring cells. The stress of
  the face is g(s), a force in the momentum rows, implicit along the wall with
  a slope of 1.5 · ½ (1 + m) g/s (it sets the path, not the end). Across the
  wall nothing changes. Beside a gas (`[vof]`) the fluid sticks where that
  slope is above 20 μ/d. Judged on the slit profile of `law-slit` moved on by
  the slip, sliding Couette flow with its heat, the torque between sliding
  cylinders (the friction is the whole shear stress, so a liquid that turns
  as a solid does not rub), and the force of a press, derived from u_r = r f(x):
  F = π μ V R⁴ · 3/(2 h³ (1 + 6 b/h)) + π R² μ V/h · (1 + 2 s).
  Patent search of 2027-01-01 (Google Patents and Espacenet; claims read): **not
  used** are a slip speed as the mean of the speed at a distance d and that of
  the wall with a weight from viscosity, d and friction (US 9,135,380,
  EP 2674885, JP 5564074, KR 102110989, CN 103488862, shown as in force), and a
  slip speed from the volume fractions of several materials (JP 7743747). The
  law here belongs to the wall, the speed comes from the cells alone, and no
  balance with μ and d is solved for it. This is no legal clearance.
