# Structures

Part of the [Example gallery](../gallery.md): the linear structural solver of the crate `foehncraft-structure` (L53, stage MS5 of the [moving solids plan](../assessments/moving-solids-reed-valves-plan.md)), made for reed valves and other parts that the flow moves. Part 1 has Euler–Bernoulli and Timoshenko beams, clamp springs per length of the clamp line (D290) with the fit to a measured frequency, static analysis and modes by shift-invert Lanczos with a Sturm check; part 2 adds MITC4 and MITC3+ shells for plates and reed petals; part 3 adds the response in time (generalised-α, mode superposition, Rayleigh and modal damping, Craig–Bampton reduction) and thermal strain loads from a temperature field. Part 3b and part 4 add quadratic solids and contact with a seat and a stop; MS6 starts the coupling to the flow with the temperatures of a solid region of a flow case as the thermal load.

| # | Example | Stage | Feature |
|---|---|---|---|
| 295 | [A reed valve as a beam: modes, and the clamp spring against the frequency equation](#reed-beam) | MS5 | `structure.run`, `structure.fitclamp`, `[[beams]]`, `[[clamps]]` |
| 297 | [A reed petal as a shell: bending and twist on clamp springs](#reed-plate) | MS5 | `structure.run`, `[[plates]]`, `[[pressures]]`, `[[clamps]] along` |
| 299 | [A reed struck by a pressure pulse, and a hot reed](#reed-dynamics) | MS5 | `[transient]`, `[damping]`, `[histories]`, `[[temperatures]]` |
| 300 | [A curved reed stop as a solid, read from Gmsh](#reed-stop) | MS5 | `[[solids]]` |
| 302 | [A reed valve between its seat and its stop](#reed-valve-contact) | MS5 | `[[contacts]]`, `[contact]` |
| 515 | [A cast stress lattice: residual stress of a part that freezes](#residual-stress) | R1 | `[solidification]`, `yield_stress`, `solidus` |
| 532 | [The coil spring of the relief plate: coils that land one after another](#coil-spring) | RV9 | `structure.coilcurve`, `[[beams]] helix`, `[spring_curve]` |
| 308 | [A heat sink warmed by its chip: the flow case's temperatures as the load](#heat-sink-hot) | MS6 | `[[temperature_fields]]` |

---

<a id="reed-beam"></a>
## 295. A reed valve as a beam: modes, and the clamp spring against the frequency equation

<img src="../figures/gallery/structure_reed_modes.png" alt="The first four modes of a reed valve 30 mm long, 6 mm wide and 0.2 mm thick, clamped at one end, drawn as the deformed strip and coloured by the displacement: mode 1 at 184 Hz bends the reed once, mode 2 at 1152 Hz has one node along the length, mode 3 at 1745 Hz twists the strip about its axis, mode 4 at 3225 Hz bends with two nodes" width="990" height="726">

**The reed.** `examples/cases/structure/reed_beam.toml` is a reed of
spring steel (E = 206 GPa, ν = 0.3, ρ = 7850 kg/m³), 30 mm free length,
6 mm wide and 0.2 mm thick, as 40 Timoshenko beams along x, lifting along
z. The clamp at x = 0 holds every unknown of the root; with no springs
given it is rigid, and `result.json` says so (`"rigid": true` for the
translation and the rotation). The case asks for the static deflection
under 2 kPa over the width (12 N/m) and the first eight modes:

```sh
cargo build --release -p foehncraft-cli
target/release/foehn call structure.run --input examples/cases/tools/structure_reed_beam.json
```

```text
reed_beam: 8 modes, Sturm check passed
  mode   1      183.887139 Hz
  mode   2     1152.160832 Hz
  mode   3     1745.491401 Hz
  mode   4     3225.002430 Hz
  ...
reed_beam: static, largest displacement 1.474581e-3 m
```

The tip deflects 1.4746 mm, the deflection of the cantilever under a
uniform load qL⁴/(8EI) + qL²/(2κGA) to the printed digits (shear adds
0.005 %). The flapping modes 1, 2 and 4 are those of the clamped–free beam
(β_n L = 1.875, 4.694, 7.855, Blevins 1979). Mode 3 is the first torsion
mode, which the picture shows because every node of the beam carries its
6 mm section, moved by the axis and turned by the rotation. The Sturm
check counts the eigenvalues of K − σM below and above the modes found
from the signs of the pivots of its factorisation: no mode was skipped.

<img src="../figures/gallery/structure_reed_clamp.png" alt="The first two flapping frequencies of the reed against the stiffness of a rotational clamp spring k L over EI from 0.1 to 1000 on log axes: the solver's marks lie on the lines of the frequency equation, mode 1 rises from 28 Hz to the 184 Hz of the rigid clamp, mode 2 from 800 Hz to 1152 Hz" width="814" height="506">

**The clamp spring (D290).** A real reed is held by a clamp plate that
gives a little: `[[clamps]]` takes a translational stiffness along the
lift (`k_translation`, N/m per metre of clamp line) and a rotational one
about the clamp line (`k_rotation`, N·m/rad per metre), times the clamp
width (the 6 mm of the section). The picture sweeps the rotational spring
from soft (kL/EI = 0.1) to stiff (1000): `structure.run` with 40
Euler–Bernoulli beams lies on the frequency equation of the beam with a
rotational root spring (w(0) = 0, EI w''(0) = k w'(0), free tip) within
1.3·10⁻⁷ for both flapping modes, and both approach the rigid clamp from
below. `reed_beam_clamp_springs.toml` mounts the reed on
k_rotation = 40 N·m/rad per m and k_translation = 2·10⁷ N/m per m: the
first mode falls from 184 Hz to 152 Hz.

**The fit.** `structure.fitclamp` finds the spring that gives a measured
frequency. A stiffer spring raises every natural frequency, so the root is
unique; the fit brackets it by factors of ten and refines it by the
Illinois method on ln k:

```sh
target/release/foehn call structure.fitclamp --input examples/cases/tools/structure_fit_clamp.json
```

```text
clamp 0 rotation: k = 3.693688e1 per metre of clamp line (2.216213e-1 in total), mode 1 at 150.000000 Hz (rigid clamp 183.709967 Hz), 11 modal solves
```

A measured frequency at or above the rigidly clamped model cannot be met
by any spring; the fit stops with `STR004` and says the model is too soft
(free length, thickness or modulus).

**Verification** (`crates/foehncraft-structure/tests/beams.rs`):

| Check | Exact solution | Result |
|---|---|---|
| Tip load on a cantilever, 1, 7 and 40 elements | PL³/(3EI) (+ PL/(κGA)), tip slope PL²/(2EI) | within 10⁻⁸ (rounding of a reed whose axial stiffness is 10⁸ times its bending one) |
| Uniform load, every node | qx²(6L² − 4Lx + x²)/(24EI) (+ shear) | within 10⁻¹⁰ of the tip value |
| Cantilever modes 1 to 5, Euler–Bernoulli | β_n L of Blevins (1979) | within 2·10⁻⁵ on 40 elements, fourth order (3.8 to 4.2); first mode 61.3 % effective mass |
| Pinned round bar, L/d = 10, Timoshenko | the frequency equation of the pinned Timoshenko beam (Han, Benaroya & Wei 1999) | within 10⁻⁵ on 120 elements, second order; below Euler–Bernoulli |
| Clamp springs, static | PL³/(3EI) + PL²/k_r + P/k_t | within 10⁻¹⁰ |
| Rotational clamp spring, kL/EI = 0.3 to 300 | the frequency equation solved by bisection | within 10⁻⁸ |
| Clamp fit | the spring of the frequency equation | recovered within 10⁻⁵ in fewer than 40 solves |
| Free–free beam, negative shift | six rigid modes at 0, β₁L = 4.730 | within 10⁻⁶; the rigid modes carry the whole mass |
| Unsupported static case, a support off the mesh | – | `STR002` naming the free unknown, `STR001` |

The Timoshenko element (interdependent interpolation, Friedman & Kosmatka
1993) has the exact static stiffness, but its consistent mass converges
at second order in the frequency of a thick beam; on a thin reed it is the
Euler–Bernoulli element to rounding. The pictures are made with
`python3 -m tools.plot.structure_reed` (the commands are in its header).

---

<a id="reed-plate"></a>
## 297. A reed petal as a shell: bending and twist on clamp springs

<img src="../figures/gallery/structure_plate_modes.png" alt="The first four modes of a reed petal 30 mm long, 12 mm wide and 0.2 mm thick on clamp springs, drawn as the moved shell surface over the flat reed and coloured by the displacement: mode 1 at 154 Hz bends the petal once, mode 2 at 927 Hz twists it, mode 3 at 1002 Hz bends it with one node line across, mode 4 at 2865 Hz with two" width="1100" height="770">

**The petal.** `examples/cases/structure/reed_plate.toml` is a reed petal
of spring steel, 30 mm free length, 12 mm wide and 0.2 mm thick, as a
`[[plates]]` of 40 × 16 MITC4 shell elements (Dvorkin & Bathe 1984). The
clamp runs `along` the edge x = 0: its rotational spring
(40 N·m/rad per m) and translational spring (2·10⁷ N/m per m) are spread
over the 17 nodes of the edge by the length each node stands for (D290).
A `[[pressures]]` of 2 kPa pushes the petal off its seat:

```sh
target/release/foehn call structure.run --input examples/cases/tools/structure_reed_plate.json
```

```text
reed_plate: 6 modes, Sturm check passed
  mode   1      153.998466 Hz
  mode   2      926.558218 Hz
  mode   3     1001.871055 Hz
  mode   4     2865.342344 Hz
  ...
reed_plate: static, largest displacement 2.098715e-3 m
```

The clamp springs carry the whole load: the reaction force is the 0.72 N
of 2 kPa on 30 × 12 mm. The beam of entry 295 on the same springs per
metre flaps at 152.0 Hz; the plate flaps at 154.0 Hz because a wide plate
bends stiffer than a beam, by up to 1/(1 − ν²) (anticlastic bending held
back). What the beam cannot show is mode 2: the petal twists at 927 Hz,
below its second bending mode, the motion that makes a wide reed leak
at one corner first. The picture is made with
`python3 -m tools.plot.structure_plate` (commands in its header).

**Two elements.** `element = "mitc4"` (default) is the four-node shell
with assumed transverse shear strains on the edge midpoints (Dvorkin &
Bathe 1984); `element = "mitc3+"` is the three-node shell with a cubic
bubble on the rotations and the assumed shear of Lee, Lee & Bathe (2014)
on a grid of triangles with alternating diagonals. Both pass the patch
tests, neither locks in shear at thickness ratios down to 10⁻⁴, and both
carry six unknowns per node (a small drilling spring holds the rotation
about the normal), so beams and shells use the same nodes.

**Verification** (`crates/foehncraft-structure/tests/shells.rs`):

| Check | Reference | MITC4 | MITC3+ |
|---|---|---|---|
| Membrane and bending patch tests, distorted five-element mesh | MacNeal & Harder (1985): a constant strain or curvature field exactly | to rounding | to rounding |
| Simply supported square plate under uniform load, a/t = 100 and 10⁴ | Navier series with the Mindlin shear term (Timoshenko & Woinowsky-Krieger 1959) | within 4·10⁻⁴ at 32 × 32, second order | within 4·10⁻³, second order |
| Square plate clamped on one edge, first five modes | Leissa (1969), NASA SP-160, table 4.30 | within 1 % on 24 × 24 | within 1 % |
| Scordelis–Lo roof, vertical lift at the free edge | 0.3024 (MacNeal & Harder 1985) | within 2 % on 16 × 16 | 0.961 and 0.987 of it on 16 and 32 per side, as Ko, Lee, Lee & Bathe (2017, table 10): 0.955 and 0.985 |
| Plate on clamp springs, ν = 0 | the beam: qL⁴/(8D) + qL²/(2κGt) + qL³/(2k_r) + qL/k_t | within 10⁻³ | – |
| Case errors | – | `STR001` for a clamp `along` an edge with a `width`, a pressure on a missing plate, a segment off the mesh | |

MITC3+ converges from below more slowly than MITC4 on the curved roof, as
published; MITC4 is the default. Stresses, a Gmsh reader for shell
meshes and beams joined to plates come later.

---

<a id="reed-dynamics"></a>
## 299. A reed struck by a pressure pulse, and a hot reed

<img src="../figures/gallery/structure_reed_pulse.png" alt="Four snapshots of a reed petal on clamp springs after a 1 ms pressure pulse, coloured by the lift from blue (down 1.4 mm) through yellow (zero) to red (up 1.5 mm): rising at 1.0 ms, at its highest at 2.2 ms, flat at 3.8 ms, at its lowest at 5.4 ms; below, the tip lift against time over 20 ms ringing at 154 Hz and slowly decaying" width="1210" height="814">

**The pulse.** `examples/cases/structure/reed_plate_pulse.toml` is the reed
petal of entry 297 (30 × 12 × 0.2 mm, MITC4, clamp springs) under a
pressure that rises to 3 kPa in 0.5 ms and falls back to zero at 1 ms
(`[histories.pulse]`, a table). `[transient]` integrates 20 ms in 25 µs
steps with generalised-α (Chung & Hulbert 1993, ρ∞ = 0.9), from rest:

```sh
target/release/foehn call structure.run --input examples/cases/tools/structure_reed_plate_pulse.json
```

The reed lifts to 1.50 mm at 2.2 ms, after the pulse has ended, and then
rings at its first frequency, 154 Hz, with a ripple of the second bending
mode (1 kHz) on top. `[damping] ratios` sets the Rayleigh factors so that
both modes are damped by 2 %; the ripple dies out within a few periods,
the main swing slowly. `transient.csv` holds the tip lift and the kinetic
and strain energy at every kept step, and `structure.vtk` the whole field
at the four `snapshots` times.

<img src="../figures/gallery/structure_reed_hot.png" alt="A reed petal clamped at x = 0, 80 K warmer than when it was clamped and 6 K hotter on its upper side, bent downwards towards its seat; the colour runs from red at the clamp (no lift) to blue at the tip (0.18 mm down)" width="946" height="572">

**The hot reed.** A discharge reed runs hot, and its two sides are not
at the same temperature. `examples/cases/structure/reed_plate_hot.toml`
warms the reed by 80 K over its stress-free state and makes the side the
gas comes from 6 K hotter than the seat side (`[[temperatures]]`, with the
material's `expansion` α = 1.2·10⁻⁵ 1/K). The thermal strain α ΔT
lengthens the reed by 29 µm and bends it away from the hot side: the tip
moves 0.17 mm towards its seat, a preload the valve did not have cold.
The temperatures are given here; `[[temperature_fields]]` takes them from
the energy equation of a solid region of a flow case
([gallery 308](#heat-sink-hot)).

**Verification** (`crates/foehncraft-structure/tests/dynamics.rs`,
`tests/thermal.rs`):

| Check | Exact solution | Result |
|---|---|---|
| Damped oscillator, step force, ρ∞ = 1, 0.8, 0.5, 0 | u = F/k [1 − e^(−ζωt)(cos ω_d t + ζω/ω_d sin ω_d t)] | second order (2.00 to 2.02) |
| High-frequency damping, Δt = 10⁴ periods | the amplification matrix of Chung & Hulbert has the triple eigenvalue −ρ∞ | its characteristic polynomial (λ + ρ∞)³ within 10⁻³ |
| Energy, ρ∞ = 1, undamped cantilever under a constant force | ½vᵀMv + ½uᵀKu − fᵀu = 0 | within 10⁻¹⁰ of the largest strain energy over 2000 steps |
| Mode superposition, the oscillator and a ramp | exact per mode for a load linear in each step (Nigam & Jennings 1969) | 10⁻¹² for any step; one step and 1000 steps agree to 10⁻¹⁰ |
| Mode superposition with every mode against generalised-α, Rayleigh-damped cantilever | the same discrete system | the direct method converges to it at second order, 5·10⁻⁶ at the finest step |
| Rayleigh factors from two ratios | ζ = α/(2ω) + βω/2 at both frequencies | to rounding; the oscillator's logarithmic decrement gives ζ within 0.2 % |
| Craig–Bampton, cantilever reduced to its tip | the full model | every interior mode: eigenvalues within 10⁻⁸; 2, 4, 8 modes: above the full ones, converging; static tip deflection exact (10⁻¹⁰) |
| Beam, uniform ΔT and a difference across the thickness, both theories | free expansion α ΔT L, tip lift −(α ΔT/h) L²/2 | within 10⁻⁹, no reaction |
| Bar held at both ends | force E A α ΔT | within 10⁻⁹ |
| Free plate, MITC4 and MITC3+ | expansion α ΔT x; a sphere w = −(α ΔT/h)(x² + y²)/2 | within 10⁻⁸ and 10⁻⁶ |
| Transient case, direct and modal (8 modes) on a ramped tip force | each other | within 0.2 % at 20 ms |

The pictures are made with `python3 -m tools.plot.structure_dynamics`
(commands in its header). Not yet: temperature-dependent moduli (give E
at the operating temperature), a start from a static state, base motion,
and the temperature mapping from the flow case (now [gallery 308](#heat-sink-hot)).


---

<a id="reed-stop"></a>
## 300. A curved reed stop as a solid, read from Gmsh

<img src="../figures/gallery/structure_reed_stop.png" alt="The curved reed stop bent up by 0.3 MPa on its underside, displacement drawn 15 times larger over the grey unloaded stop and coloured by the von Mises stress from blue (0) to red (225 MPa at the clamped root); on the right its first two modes, 2033 Hz and 7734 Hz, coloured by the size of the displacement" width="800" height="451">

**The stop.** Above a reed sits a stop that limits its lift: a strip of
steel bent on a circle, here 25 mm long on a 40 mm radius, 8 mm wide and
1.5 mm thick. A strip this thick and curved is a solid, not a plate.
`examples/cases/structure/reed_stop.toml` reads it from a Gmsh file of
second order, `reed_stop.msh` (160 twenty-node hexahedra, physical groups
`stop`, `mount`, `underside`, `top`, `tip`; written by
`python3 -m tools.mesh.reed_stop_msh`, so no Gmsh is needed). The stop is
bolted at its mounting face and loaded by the reed landing on its
underside, here as 0.3 MPa over the whole underside:

```sh
target/release/foehn call structure.run --input examples/cases/tools/structure_reed_stop.json
```

The tip rises 0.23 mm; the von Mises stress peaks at 225 MPa at the
clamped root, where a cantilever estimate gives 6M/(wt²) = 250 MPa. The
first mode is at 2033 Hz, far above the reed's 154 Hz: the stop does not
ring with the reed. The elements are the ten-node tetrahedron and the
twenty-node hexahedron, isoparametric, so the edge nodes on the arcs make
the curved faces; a part can also be a generated block (`block =`).

**Verification** (`crates/foehncraft-structure/tests/solids.rs`):

| Check | Exact solution | Result |
|---|---|---|
| Quadrature, shape functions, faces | ∫xᵃyᵇzᶜ over the tetrahedron for a + b + c ≤ 5; N_i(x_j) = δ_ij | to rounding; faces point outward |
| Face loads, six-node triangle and eight-node quadrilateral | 0 and A/3 at corners and edge nodes; −A/12 and A/3 | to rounding |
| Rigid motions and mass, curved elements | K u = 0 for 6 rigid motions; the mass ρV | 10⁻¹¹ of the largest entry; 10⁻¹³ |
| Patch test, distorted meshes of both elements (Irons & Razzaque 1972) | uniform tension: u linear | to rounding (10⁻⁹ of the largest displacement) |
| Cantilever 100 × 10 × 10 mm, ν = 0 | Timoshenko beam PL³/(3EI) + PL/(κGA) | hex20 −0.12 %, tet10 −0.01 % |
| Its first frequency | the Timoshenko beam (40 elements) | hex20 +0.09 %, tet10 +0.01 %; both bending pairs equal |
| Thick-walled cylinder under internal pressure, plane strain, quarter of it | Lamé (Timoshenko & Goodier 1970) | ν = 0.3: hex20 7·10⁻⁵, tet10 1.5·10⁻³; ν = 0.49 (MacNeal & Harder 1985): 1.0·10⁻³ and 7.8·10⁻³ |
| Free and fully held block, ΔT = 40 K | α ΔT x without stress; σ = −E α ΔT/(1 − 2ν) | to rounding; the reaction within 10⁻¹⁰ |
| A block written as a Gmsh file of second order (faces in reverse order) | the generated block | the same tip deflection to 10⁻¹² |

The picture is made with `python3 -m tools.plot.structure_solid`
(commands in its header). Not yet: solids joined to beams or shells (a
solid shares no nodes with them), stresses other than the von Mises
stress at the nodes, a temperature field per node, and Gmsh's complete
second-order elements (27-node hexahedra; use
`Mesh.SecondOrderIncomplete = 1`).


---

<a id="reed-valve-contact"></a>
## 302. A reed valve between its seat and its stop

<img src="../figures/gallery/structure_reed_valve.png" alt="Four snapshots of the reed petal coloured by its lift from blue (0) to red (1.2 mm) under the grey plane of the stop: on the stop at 1.19 ms, sprung back to 0.8 mm at 2.40 ms, on the stop again at 3.40 ms and flat on its seat at 4.51 ms; below, the lift of the tip against time with the stop and the seat, and the contact forces of the stop (red) and the seat (green) at every step" width="1100" height="800">

**The valve.** A reed opens off its seat until it lies on its stop, and
closes by slamming back onto the seat; both are where it wears and
breaks. `examples/cases/structure/reed_valve_stop.toml` puts the reed
petal of gallery 299 (MITC4 shells on its clamp springs) between two
rigid planes: the seat under it, and the stop, a plane rising 1 mm over
the 30 mm of the reed. Both keep half the plate thickness from the
mid-surface (`offset = 0.1e-3`), so the faces touch. A pressure of 3 kPa
for 3 ms lifts it:

```sh
target/release/foehn call structure.run --input examples/cases/tools/structure_reed_valve_stop.json
```

The tip reaches the stop at 1.19 ms, springs back to 0.8 mm and settles
on it while the pressure holds; the stop takes up to 14 N. When the
pressure falls, the reed slams onto its seat at 4.5 ms, rebounds to
0.87 mm and lands again and again; the clamp end rocks on the seat
edge between the impacts (the small green humps). 2400 steps of 5 µs
take 20 s with 1990 factorisations (the active set changes in most
steps); the largest penetration is 6·10⁻¹¹ m.

**How.** A node touches a plane when its gap
g = (x + u − point)·n − offset falls to zero; the contact force pushes
along n and never pulls. A static solution is exact: the augmented
Lagrangian method (Simo & Laursen 1992; Wriggers 2006) iterates a
penalty and its multiplier until the penetration is below 10⁻⁹ of the
model size. In time, the penalty force acts at the end of each step and
enters the generalised-α balance α-averaged, like the other forces
(Erlicher, Bonaventura & Bursi 2002), with an active-set loop in each
step. Holding the α-point on the plane instead puts the end of the step
inside it and feeds energy into the next impact; a first version did,
and the reed bounced back to the stop after every slam. The penalty is
1000 times the stiffness of the stiffest contact node along the normal.

**Verification** (`crates/foehncraft-structure/tests/contact.rs`):

| Check | Exact solution | Result |
|---|---|---|
| Cantilever pressed by P onto a seat g = 1 mm below its tip | the propped cantilever with a settled support: R = P − 3EIg/L³ (Timoshenko & Gere) | the tip on the seat to 10⁻⁹ L; R within 10⁻⁶; the clamp takes P − R; short of the seat the free answer |
| Hex20 block pressed onto a seat by a uniform pressure | the block on rollers at the nodes that touch, every reaction pushing | to 10⁻⁶ of the largest displacement; the total force equals the load to 10⁻⁹ |
| Mass on a spring driven against a stop, elastic | the penalty model in continuous time: back at rest at the start after 2t₁ + τ; its penetration | 200 to 1600 steps converge to it (5.9·10⁻³ to 5.5·10⁻⁵ of the gap); the penetration within 5 % of the penalty model's, falling as 1/√penalty |
| Reed between a seat and a stop, the case keys | the tip between the planes | within the penetration; both planes carry force; a modal transient with contact is refused |

The block shows a property of the serendipity elements: a uniform
pressure gives the corner nodes of an eight-node face a pulling share
(−1/12), so on a seat these corners lift off (by 24 % of the largest
displacement here) and only the mid-side nodes carry the load. The
picture is made with `python3 -m tools.plot.structure_contact` (commands
in its header). Not yet: friction, curved or deformable seats and stops
(contact between parts), a coefficient of restitution (the impacts are
elastic; numerical damping, ρ∞ < 1, takes the energy of the high
frequencies they excite), and the flow through the closing gap (MS6).


---

<a id="heat-sink-hot"></a>
## 308. A heat sink warmed by its chip: the flow case's temperatures as the load

The thermal load of a part in a flow comes from the flow case itself: the
energy equation of a solid region of a conjugate heat transfer case gives
the temperature of every cell of the metal, and the structure takes it at
its own nodes (stage MS6, the owner's ask that the solid's energy equation
be ours). `examples/cases/structure/heat_sink_hot.toml` reads the result of
the turbulent heat sink case
([`cht_heat_sink_turbulent.toml`](../cases/flow.md), k-ω SST, air at 5 m/s,
2000 W/m² from a chip under the aluminium base) and maps the 680 cells of
the zones `base`, `fin_1`, `fin_2` and `fin_3` onto the 6938 nodes of 1164
twenty-node hexahedra of a mesh of its own (four elements through the
depth, where the 2D flow case has one layer of cells):

```toml
[[temperature_fields]]
parts = ["sink"]
file = "../../../output/cht_heat_sink_turbulent/fields.vtkhdf"
zones = ["base", "fin_1", "fin_2", "fin_3"]
reference = 300.0           # the stress-free (bonding) temperature, K
```

<img src="../figures/gallery/structure_heat_sink_hot.png" alt="The aluminium heat sink with three fins: top left, the temperature mapped from the flow case onto its nodes, 327.6 K at the fin tips to 329.5 K in the middle of the base; top right, the base held at its underside, drawn 300 times its displacement and coloured by the von Mises stress, highest at the ends of the bond line; below, the temperature along the top of the base from the flow cells (line) and the mapped structural nodes (dots), with dips under the three fins" width="1200" height="760">

The aluminium runs at 327.6 to 329.5 K, 28 K above the 300 K at which it
was bonded to its board. The bond holds the underside: the warm base
cannot grow, the stress in it is about E α ΔT/(1 − ν) ≈ 50 to 60 MPa, and
it gathers at the ends of the bond line (192 MPa at the corner, a
singularity of the sharp corner that grows with refinement; the colours
end at the 99.5 % value). The fins are free and rise by α ΔT times their
height: 18.5 µm at the tip of the third fin. The reaction forces add up to
zero (10⁻¹⁰ N): a thermal load is self-equilibrated. Along the top of the
base the mapped nodes follow the cells of the flow case, with the dips
under the fins a little deeper at y = 5 mm, the surface the fins draw
heat from, than in the cells at y = 4.5 mm.

**How.** At every structural node the mapping fits a linear field
T(y) = a + g·(y − x) to the 20 nearest cell centres of the chosen zones by
weighted least squares (weights 1/(d² + ε²)) and takes a; beams and plates
also take the slope g across their section. The fit is exact for a linear
field on any cell shape and of second order for a smooth one; a node a
little outside the cells (on the surface, or on a curved part) takes the
field extrapolated along its slope, and one farther from the nearest
centre than that cell's size is refused (`STR001`: units, `offset` or
`zones` wrong). Directions the centres do not span, such as the depth of
a 2D case, take no slope. Solids get a thermal strain α (T − T₀) at each
node, interpolated by the quadratic shape functions; plates get the
mid-surface value and α ∂T/∂n per node, bilinear over the element; beams
get the mean over the element of the axis value and of α ∂T/∂y and
α ∂T/∂z.

**Verification** (`crates/foehncraft-structure/tests/mapping.rs`):

| Check | Exact solution | Result |
|---|---|---|
| Linear field on hexahedra, tetrahedra and polyhedra, solid blocks of hex20 and tet10 | the node temperatures; a free body under a linear field is stress-free and moves by u = α[(T − T₀) x − ½ g \|x\|²] plus a rigid motion (Timoshenko & Goodier 1970) | node values to 10⁻⁹; the displacement less the exact one is rigid to 10⁻⁹ of α ΔT; von Mises below 10⁻⁸ E α ΔT |
| T₀ + 40 K + 3000 K/m across a plate (MITC4, MITC3+) and a beam | `[[temperatures]]` with `change = 40` and `difference = 3000 h` | every unknown within 10⁻⁹ of the largest |
| Smooth field 400 + 50 sin πx cos πy eᶻ, flow meshes of 8, 16, 32 cells | the field at the nodes | order 1.9 and 2.2; 0.28 K at 32 cells |
| One layer of cells (a 2D case), hexahedra and prisms | a field linear in x and y | node values to 10⁻⁹ |
| A zone or a field not in the file, an unknown part, no expansion, a structure outside the zones, bad `neighbours` or `max_distance`, a missing file | `STR001` | each refused; `offset` moves the structure into the zone |

The picture is made with `python3 -m tools.plot.structure_heat_sink`
(commands in its header). Not yet: a field that changes in time (one
result file, scaled by a history), the temperature-dependent moduli,
`.vtu` results (VTKHDF only), and mapping the other way (the structure's
motion back to the flow, the FSI part of MS6).


---

<a id="residual-stress"></a>
## 515. A cast stress lattice: residual stress of a part that freezes

<img src="../figures/gallery/residual_stress_lattice.png" alt="An eighth of a cast lattice, a thick bar at the left and a thin one at the right joined by a yoke: above the temperature after 200, 1000 and 3600 seconds and in the cold part, where the thin bar is cooler at first; below the stress along the bars, which grows to tension in the thick bar and compression in the thin one, strongest at the inner side of the thin bar" width="1200" height="960">

**A cold casting pulls at itself.** A stress lattice is the foundry's test
casting for that: three parallel bars, the middle one 30 mm and the outer
ones 10 mm wide, joined by a yoke at both ends. The thin bars freeze and
cool first. While the thick one is still soft, it follows; when it shrinks
in its turn, the cold thin bars hold it. In the end the thick bar is in
tension and the thin bars in compression although no force acts on the
part. Both stay
nearly free of stress until the thick bar is solid after ten minutes.
After an hour in the sand the mean stress along the thick bar is 5.4 MPa
and along the thin one −8.6 MPa, and in the cold part 7.3 and −11.5 MPa.
The largest von Mises stress, 50 MPa, sits in the inner corner of the
yoke, where the metal has yielded by 0.1 %. The mesh has three to four
cells across a bar, so these are numbers of an example, not of a
converged study; the exact check is the slab below.

<img src="../figures/gallery/residual_stress_history.png" alt="The mean stress in the thick and in the thin bar over the time in the mould and during the last cooling to 20 degrees: both are free of stress until the thick bar is solid after ten minutes; then the thick bar pulls ever more and the thin one is pressed ever more" width="990" height="528">

**Two runs.** `stress_lattice_cooling.toml` computes the temperatures: an
aluminium alloy at 700 °C in a sand mould, with its latent heat between
solidus and liquidus ([gallery 508](melting.md#latent-heat)) and metal and
sand in one energy matrix, a field file every 20 s.
`examples/cases/structure/stress_lattice.toml` marches through these files:

```toml
[materials.alloy]
young_curve = [[293.0, 70e9], [573.0, 60e9], [823.0, 20e9]]
yield_stress = [[293.0, 120e6], [473.0, 90e6], [623.0, 30e6], [823.0, 2e6]]
hardening = 1e9
solidus = 823.15

[solidification]
series = "../../../output/stress_lattice_cooling/series.json"
zones = ["fluid"]           # the metal, not the sand
initial = 973.15
cool_to = 293.15
```

**How.** A point of the metal carries no stress while it is liquid. When it
falls through the solidus, its shape of that moment is its shape without
stress; from there on it shrinks by α ΔT, is elastic with E(T) and yields
after von Mises with a yield stress σ_y(T) + H ε_p. Each step is solved by
Newton's method with the exact tangent of the return to the yield surface
(Simo & Taylor 1985); the linear systems are factorised, or solved by
conjugate gradients with an incomplete factorisation where the part is
large and compact.

**The exact check** is the slab of Weiner & Boley (J. Mech. Phys. Solids 11
(1963) 145): a melt freezes from its cold surface, the solid may shrink in
its plane but not bend, and its yield stress falls to zero at the melting
point. The skin yields in compression, the layer at the front in tension,
between them it is elastic. The error of the stress over the yield stress
of the cold surface:

| Elements across | Steps | L2 error |
|---|---|---|
| 10 | 20 | 1.3 % |
| 20 | 40 | 0.5 % |
| 40 | 80 | 0.13 % |

**What it leaves out.** Creep and relaxation: near the solidus a real alloy
gives way slowly, so the stress of the first minutes is an upper limit. The
gap that opens between metal and sand and its lower heat transfer. Small
strains, no failure. The material values are rounded and not those of a
grade; there is no comparison with a measurement yet.

```sh
cargo build --release -p foehncraft-cli
target/release/foehn flow examples/cases/flow/stress_lattice_cooling.toml --out output/stress_lattice_cooling
target/release/foehn call structure.run --input examples/cases/tools/structure_stress_lattice.json
python3 -m tools.plot.residual_stress docs/figures/gallery output/stress_lattice
```

<a id="coil-spring"></a>
## 532. The coil spring of the relief plate: coils that land one after another

<img src="../figures/gallery/relief_valve_coil_shapes.png" alt="A conical coil spring of 4.5 turns between a wide round base plate and a small round top plate, drawn four times and coloured by the displacement of its wire from dark blue (0 mm) over green to dark red (300 mm). Free length: a tall cone. Installed at 3.1 kN: half as tall, the largest coil close to the base. At 50 mm of plate lift and 4.4 kN the lowest coil rests on the base. At 100 mm and 6.8 kN the lower coils lie nested in each other on the base and only the two smallest still stand free." width="800" height="318">

Stage RV9 of the hydrogen relief valve plan. The bodies of
[417](moving-solids.md#relief-valve-body) take springs by formula; a real
one is a piece of bent wire. `helix` winds a `[[beams]]` line into a coil,
cylindrical or conical, and `structure.coilcurve` presses it between two
plates and gives its force over the deflection. The example is one of four
springs for the roof vent of the container of the hydrogen cases: a wire
of 16 mm in 4.5 turns, 300 mm wide at the base and 100 mm at the plate,
installed 200 mm short of its free length.

**The coils land.** Nothing in the case says that this spring is
progressive. The large coils are the soft ones; they reach the base first,
and what lies on the base no longer bends. The spring starts with
14.6 kN/m; between the seat and the stop of the plate its force rises from
3.1 to 6.8 kN, 2.6 times as much as the first stiffness would give.

<img src="../figures/gallery/relief_valve_coil_curve.png" alt="Two panels over the deflection from 0 to 320 mm. Top: the force of the beam elements as dots on the red line of the closed law, straight with 14.58 kN/m up to 180 mm, then bending upwards to 8.3 kN at 320 mm while the dashed line of the free coils ends at 4.7 kN; the stroke of the plate from 200 to 300 mm is shaded. Bottom: the turns that lie on the base, zero up to 170 mm, a few nodes up to 240 mm, then rising in small steps to 1.4 turns." width="800" height="653">

**Against the closed law.** Text books take the wire as a row of small
torsion springs that close one by one. The beams lie within −2.7 % and
+2.4 % of it over the whole stroke. The difference is real: the closed law
lets each piece close by itself, while the wire touches the base first at
one point and rolls onto it.

<img src="../figures/gallery/relief_valve_coil.gif" alt="Animation of the conical spring through one stroke of the plate: the plate comes down by 100 mm and goes back while the coils nest into each other on the base and rise again; the colours show the displacement of the wire." width="396" height="432">

**How it is solved.** Both plates are rigid planes that no node of the wire
passes. Between two contacts the solution is linear in the deflection, so
the solver steps exactly from one event to the next: a node lands, or a
contact force falls to zero (a parametric linear complementarity problem,
Cottle, Pang & Stone 1992). One factorisation serves the whole curve, 65
points in a tenth of a second.

**What it writes.** `spring_curve.csv`, the spring as a table for a flow or
body case (`spring.toml`, with its mass and the share that moves with the
plate), and `spring_shapes.json`, the wire at every point of the curve, so
a picture of the flow can show the spring at the lift of its plate.

**Checks.** The stiffness of cylinders and cones converges at second order
to the exact solution of the curved wire: 0.4 % off with 48 beams per turn,
0.024 % with 192. A cylinder closes where its coils touch. The surge of a
spring with both ends held lies 2.2 % below the text book frequency.

**What it leaves out.** Small rotations: the equilibrium is that of the
undeformed coil. No friction on the plates, no contact between coils (the
curve ends where two would touch), no yielding, and no surge in the moving
valve: the table is a static curve.

```sh
cargo build --release -p foehncraft-cli
target/release/foehn call structure.coilcurve --input examples/cases/tools/relief_valve_coil.json
python3 -m tools.plot.coil_spring output/relief_valve_coil docs/figures/gallery
```

or check the whole feature with one command:

```sh
python3 tools/check/relief_valve_spring.py
```

Recipe: [532](../recipes/structure.md#coil-spring).
