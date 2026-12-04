# Process engineering

Part of the [Engineering Gallery](../applications.md): dryers, coolers,
silos and other apparatus of process engineering, with the gas and the
bulk solid in one case (porous beds with moisture, [gallery
392d](../gallery/porous.md#porous-moisture)).

| # | Application | Sector | Confidence |
|---|---|---|---|
| | [Fluid bed dryer-cooler for sugar: the first minute of a wet batch](#sugar-dryer-cooler) | drying | demonstration |

---

<a id="sugar-dryer-cooler"></a>
## Fluid bed dryer-cooler for sugar: the first minute of a wet batch

<img src="../figures/applications/sugar_dryer_cooler_hero.jpg" alt="Cutaway of a fluid bed dryer-cooler 1.6 m long, 45 s after wet sugar was put in. Below the bed, red arrows bring hot air at 80 °C into the dryer chamber and blue arrows cool air at 20 °C into the cooler chamber. The near half of the dryer bed is coloured by the moisture of the crystals: pale (dry) in the lower half, blue (1 %, wet) in the upper half, with enlarged crystals on its surface; the far half shows the sugar temperature, about 50 °C at the top and dark (cold) at the bottom of the cooler. Stream lines of the air, at about 50 °C, rise from the bed into the two hoods and their exhausts." width="800" height="450">

**Problem.** Sugar leaves the centrifuges with about 1 % moisture, a film
of saturated sucrose solution on every crystal. A fluid bed dryer-cooler
dries it with hot air in its first part and cools it with cool air in the
second. This entry puts the gas and the bed into one 3D case and asks
where the water goes and where the heat for it comes from in the first
minute.

| | |
|---|---|
| Sector | drying (sugar, granular food and chemicals) |
| Geometry | generic, not from a real plant: a trough 1.6 m long and 0.6 m wide; air chambers 0.15 m high under a distributor plate, a bed of crystals 0.2 m deep, hoods 0.45 m high, each with an exhaust 0.3 m long in its roof; a partition 40 mm thick splits the chambers and the hoods into dryer (0.88 m) and cooler (0.68 m), and ends 50 mm above the bed, so the bed runs on under it |
| Mesh | structured hexahedra from `mesh.py` (half model, z = 0 symmetry), 56 880 cells; 10 mm across the bed; `--fine` halves the spacing |
| Cell zones | `chamber-dryer`, `chamber-cooler`, `bed`, `hood-dryer`, `hood-cooler`, `grade-1` to `grade-3` (the graded layers, below) |
| Boundaries | `hot-air`, `cool-air` (the chamber floors), `exhaust-dryer`, `exhaust-cooler`, `walls`, `symmetry` |
| Physics | the sugar drying baseline: a porous bed with two temperatures (D271) and moisture (`isotherm = "sucrose-film"`, a_w ≈ 0.85 while the film lasts); crystals of 0.6 mm at ε = 0.4, resistance by Ergun (1952), h = 270 W/(m² K) and a = 6 000 m²/m³ (Wakao and Kaguei 1982), mass transfer by the heat-mass analogy; laminar (porous regions take no turbulence model yet, POR002) |
| Boundary conditions | 0.3 m/s superficial through each chamber floor: 80 °C under the dryer, 20 °C under the cooler, both with 1 % water vapour by moles; exhausts at 0 Pa gauge; walls adiabatic |
| Start | everything at rest at 50 °C; the whole bed wet (1 %) |
| Run cost | 60 s of process time, 173 steps (adaptive, Courant 40), 23 min on four cores |
| Confidence | **demonstration**: one mesh, the crystals at rest (a batch, not the continuous machine), a workaround at the edges of the bed (below) |
| Case files | `applications/sugar_dryer_cooler/mesh.py`, `case.toml`; `hero.py` draws the image |

**What it shows.** Over both parts a drying front climbs the bed from the
plate: the crystals below it have lost their film, those above still
hold 1 %. After 45 s the front is half way up in both parts, and both
have lost the same water (mean moisture 0.50 %; 0.33 % after 60 s). The
air leaves the top of the bed in equilibrium with the wet film there, at
about 50 °C and 82 % relative humidity, so each part carries away the
same vapour. What differs is where the latent heat comes from: over the
dryer the hot air brings it, and the dried crystals behind the front
warm towards 80 °C; over the cooler the crystals give it, and cool from
50 °C to about 20 °C from the plate up. In the real machine the crystals
travel from the dryer into the cooler and are mixed by the air; that
needs the parcels of variants A and B of the [drying
assessment](../assessments/sugar-drying-granular-assessment.md).

**The graded layers.** Where the resistance of the bed (μ/K ≈ 4·10⁴
Pa s/m²) meets free air in one face, the pressure-velocity coupling puts
a false velocity into the cell next to the bed (tens of m/s; the face
fluxes and so the moisture and the temperatures are not affected). The
case puts three layers of 10 mm on each side of the bed whose resistance
falls by ten per layer; the false velocity drops to a few m/s and the
time step to Courant 40 becomes possible. A proper treatment of the jump
is open.

**Check card.**

| Id | Check | Result |
|---|---|---|
| C1 | Mass balance | per step in `balance.csv` |
| C3 | Iterative convergence | 8 outer iterations per step, not converged to 10⁻⁶ in every step (`require_convergence = false`) |
| C4 | Mesh sensitivity | not run (one mesh) |
| C7 | Plausibility | the rate of the constant-rate period agrees with the 2D batch of gallery 392d (both halves lose 0.011 % per second) |
| C9 | Health | the false velocity at the edges of the bed (above) |
