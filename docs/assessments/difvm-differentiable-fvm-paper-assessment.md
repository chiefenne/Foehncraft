# Assessment: "DiFVM: A Vectorized Graph-Based Finite Volume Solver for Differentiable CFD on Unstructured Meshes"

Du, Li, Xu, Wang (Notre Dame / Cornell), arXiv:2603.15920v1 [cs.MS], 16 Mar 2026, 45 pages. Assessed 2026-11-29 for Foehncraft. Analysis only, no code touched.

Marking: **[read]** = stated in the paper, with page. **[checked]** = checked today in the Foehncraft or PyAeroFlow repository (`dev-integration` / `main`). **[memory]** = from project memory, not re-checked. **[inferred]** = my conclusion.

## Verdict

**Do not adopt the solver or its architecture. Take three small ideas, all of which land on things we already planned.** DiFVM is a JAX re-implementation of a textbook incompressible PISO solver (laminar, single GPU, about 1 M cells) made differentiable by unrolling the time loop through JAX reverse mode. Its "graph message passing" framing is exactly the owner/neighbour face loop every unstructured FV code has, and exactly what PyAeroFlow already does in JAX with `segment_sum` [checked]. What it shows is that end-to-end gradients through a transient FV solve work on unstructured meshes. Foehncraft's route to the same gradients is the discrete adjoint of L17 (D220-D224), which is the better route at our scale and keeps D31 reproducibility. The rule "no NN inference inside the solver" is untouched by any recommendation here.

The three ideas worth taking:
1. **A differentiable Python layer** over the L17 tools (D223 `adjoint.vjp`): wrap a Foehncraft solve as a JAX `custom_vjp` / PyTorch `autograd.Function`, so a network *outside* the solver can be trained through the solver (solver-in-the-loop) while the solver only ever sees fields (D104). This is the one real extension the paper points to.
2. **Twin-experiment recovery as a gradient-ladder rung** (D222): recover a known parameter from synthetic probe data (their lid-velocity and six-parameter Windkessel tests), with the log-parametrisation of positive parameters (their eq. 42). Cheap, convincing, and a good gallery entry for A1.
3. **A lumped 0D outlet boundary condition** (resistance-compliance-resistance, or a general linear state-space block from the D288 elements) whose parameters are D223 "boundary value" parameters. In industry this is a downstream system resistance or plenum compliance for pulsating internal flows (valves, compressors, the L52 reed valve). Not urgent.

## 1. What the paper does

- **Solver** [read, p. 9-18]: incompressible Navier-Stokes, collocated, Rhie-Chow (p. 10, 15), PISO with two correctors (p. 15-16), upwind / SOU / QUICK by deferred correction (p. 11, 17), Gauss-Green gradients (p. 11), over-relaxed non-orthogonal correction (p. 12), Euler / backward Euler / Crank-Nicolson in time (p. 17), CG, BiCGStab, GMRES with ILU (p. 17). Dirichlet, zero-gradient, empty, time-varying inlet, three-element Windkessel outlet (p. 17-19). No turbulence, no energy, no FSI, single GPU (p. 35-36).
- **"FVM = GNN message passing"** [read, p. 12-15]: face fluxes are computed per edge (owner/neighbour arrays), summed per cell with `jax.ops.segment_sum`, the pressure equation is called a "weighted graph Laplacian". The authors themselves say the mapping is "exact and lossless", i.e. a re-naming of the classical FV loop, not a new discretisation (p. 9, 36).
- **Differentiation** [read, p. 16-17]: JAX reverse mode through `jax.lax.scan` over all time steps, binomial checkpointing (Griewank) for memory, and implicit differentiation through the pressure solve (adjoint linear solve with the same solver, eq. 25) instead of unrolling CG iterations.
- **Interfaces** [read, p. 19]: reads an OpenFOAM case directory unchanged (`polyMesh`, `0/U`, `0/p`, `transportProperties`, `controlDict`, `fvSchemes`, `fvSolution`), VTK grids, SimVascular meshes.
- **Validation** [read, p. 20-28]: 3D Poisson with manufactured solution on tets (convergence shown only as pictures, no order table), 2D advection, 2D elbow, 2D cavity, 2D cylinder Re 200, 3D aorta (VMR geometry). All forward checks are code-to-code against OpenFOAM with identical settings; differences 1e-5 (velocity) and up to 2e-3 (pressure). No experiment, no Strouhal or drag number for the cylinder.
- **Inverse tests** [read, p. 28-34]: lid velocity from 10 probes (0.5 -> 1.996 m/s in 18 Adam steps); six Windkessel parameters from inlet pressure and mean outlet flows (41 Adam steps, all within 1 %, 6000 time steps per forward run). Both are twin experiments with synthetic data.
- **Speed** [read, p. 34-35]: one NVIDIA L40 against OpenFOAM on 1, 16, 32 cores: 16-33x over one core, 1.6-2.3x over 32 cores; the 1 M-cell aorta takes 2.3 GB forward-only.

## 2. What is new and what is standard

Standard [read + inferred]: every numerical building block (Rhie-Chow 1983, PISO 1986, Jasak's over-relaxed correction, deferred correction, Gauss-Green, binomial checkpointing, implicit differentiation of a linear solve, Windkessel RCR with an exact exponential update of a linear ODE). Face loops over owner/neighbour arrays are how every unstructured FV code is written, including ours (D23, D31) and PyAeroFlow (13 uses of `segment_sum` in `src/` [checked]).

New [read]: the packaging. A JAX FV solver on general polyhedral 3D meshes with full reverse-mode AD, OpenFOAM case drop-in, and a differentiable lumped outlet. Their claim "first differentiable unstructured FV solver" is narrow: PyAeroFlow (2D unstructured, JAX) and JAX-FVM (arXiv:2607.07385, compressible, unstructured, appeared after this paper) are counter-examples in 2D or compressible form, and adjoint FV codes on unstructured meshes have existed for decades (SU2, cited by the authors themselves, p. 4).

## 3. Mapping to Foehncraft

| DiFVM element | Foehncraft today | Fit |
|---|---|---|
| JAX/XLA, unrolled tape AD | Rust, CUDA PTX kernels, MPI (D6, D8, D11) [checked]; L17 discrete adjoint on the converged residual (D220), scatter-free reverse sweep from local dual Jacobians (D221), A0 merged #271 [memory] | **No.** A tape through a steady solve costs memory proportional to the iterations; step 27 §1 already rejects "differentiable CFD in array languages, unrolled" for 1-10 M cell 3D runs [checked]. |
| `segment_sum` scatter-add on GPU | D31: gather-based assembly, no floating-point atomics, fixed summation order; D93 reproducible mode [checked] | **Conflict.** Scatter-add with atomics is not bitwise reproducible. Our gather over `cell_faces` already gives the same vectorisation. |
| CG / BiCGStab with ILU on GPU | D35: AMG-preconditioned CG, ILU smoothers excluded on GPU [checked] | Ours is the stronger choice at 100 M cells. |
| PISO, Rhie-Chow, deferred correction, non-orthogonal correction | All present (D19, D27, D28, D136) [checked] | Nothing to take. |
| Implicit differentiation through the pressure solve | D220: adjoint of the converged residual, adjoint linear solve on the transposed Jacobian with transposed preconditioner [checked] | Same idea, already decided. |
| Binomial checkpointing for transient gradients | D224: transient adjoint with binomial checkpointing, non-chaotic windows only; chaotic = L51 [checked] | Same idea, already decided. Their 6000-step pulsatile case is a non-chaotic laminar window, inside D224's scope. |
| Gradient-based inference of a few BC parameters | L17 A1: BC / property / D104 parameters [memory]; D167 EKI (derivative-free) built on branch `learning-field-inversion-d167` [memory] | **Fits A1.** For a handful of parameters EKI is enough; for D104 *fields* (one value per cell) the adjoint is the right engine. See idea 2 and section 5. |
| Twin experiment with synthetic probes | D222 gradient ladder: dot-product, local Jacobian, complex-step, tangent-linear, full-solve finite differences [checked] | **Add as the top rung** (idea 2). |
| ML trained "through the solver" (their motivation, p. 3-4) | No-NN-inference rule; D104 correction fields, D105 stepping API, D106 dataset export (branches, not merged) [memory]; D223 `adjoint.vjp` tool [checked] | **Extension** (idea 1): the NN stays outside, the solver gives dL/d(field) by its adjoint, the NN is trained in JAX/PyTorch. |
| Windkessel outlet, exact exponential update | No lumped outlet BC; L52 / D288 lumped mechanical elements and a linear state-space block for moving solids [checked] | **Possible generic BC** (idea 3). |
| OpenFOAM case directory drop-in | D188 OpenFOAM *mesh* reader (polyMesh, cellZones, binary) [checked]; no reader for `0/`, `fvSchemes`, `controlDict` | Optional: a `foehn import openfoam-case` translator to a case file would make code-to-code checks easy. Low priority, no card. |
| Topology optimisation (step 30, T0 branch) | Density method, own MMA, L17 A1 then A4-lite before A2 [memory] | No change. The paper has no design optimisation. |

**PyAeroFlow side note** [checked + inferred]: PyAeroFlow is already the DiFVM pattern in 2D (JAX, `segment_sum`, `jax.linearize` for Newton-Krylov). Its own requirement P1 (adjoint by JAX `vjp`) could reuse the paper's implicit-differentiation trick on the converged residual: one transposed solve, no tape. That would make the cheap fidelity level of D207 gradient-capable early. Not part of this assessment's decisions; mention only.

## 4. Cost, risks, evidence quality

- **Laminar only, rigid walls, single GPU** [read, p. 35-36]. Nothing about RANS, energy, multiphase, MPI. The hard parts of a differentiable industrial solver (turbulence-model limiters, wall functions, min/max switches, non-smooth upwinding) are not met.
- **Code-to-code validation only** [read]. All forward checks compare to OpenFOAM with identical schemes; there is no experiment and no grid-convergence order table. Under our D201 rule this is an accepted class of evidence for numerics, but it says nothing about physical accuracy.
- **Speed claims are modest** [read + inferred]. 1.6-2.3x one L40 over 32 CPU cores at up to about 1 M cells; DiFVM uses ILU on the GPU and JAX's generic sparse solves. No numbers on the cost of the backward pass (memory or time) are reported for the 3D case, only that checkpointing "costs one additional forward pass" (p. 35). Not a benchmark for our GPU path.
- **Inverse tests are easy** [read]. One or six scalar parameters, synthetic data without noise, good initial guesses (the Windkessel start is the textbook estimate, p. 30-31). No field inversion, no noise, no regularisation.
- **Not reproducible yet** [checked]: no code link in the paper and no public repository found on 2026-11-29 (arXiv abstract page and GitHub search). An APS DFD 2025 abstract by the same group exists.

## 5. Clean-room and licences

- **Paper**: arXiv licence CC BY 4.0 [checked on the arXiv abstract page]. We use methods only; all methods used are textbook and published elsewhere (section 2). No code was seen (none is public). No equations or text would be copied; any implementation follows the original sources (Westerhof / Stergiopulos for the Windkessel, Griewank for checkpointing).
- **Data**: we need none of it. The aorta geometry is from the Vascular Model Repository (ref. 65). Its licence could not be confirmed today (the site is script-rendered); under D168 it must not be imported without a recorded SPDX licence, and as medical data it is outside our scope anyway. The twin-experiment idea needs no external data: synthetic data from our own runs.
- **No-NN-inference rule**: kept. Idea 1 trains a network outside the solver; the solver receives only fields or constants (D104, D166) as now.

## 6. Proposals (ids proposed, check the table before taking: dev-integration ends at D383/L53/P18; the topology T0 branch reserves D384-D396 and L54)

- **D397 Differentiable Python layer** (idea 1). After L17 A1: `foehncraft.autodiff` wraps a steady solve (later D224 transient windows) as a JAX `custom_vjp` and a PyTorch `autograd.Function`; forward = D105 session solve to tolerance, backward = D223 `adjoint.vjp` for the declared parameters (boundary values, properties, D104 fields, D166 constants). Gradient error estimates (D206) returned beside the gradient; the gradient check of D222 runs on first use. NN weights never enter the solver. First demo: a small network outside the solver predicts a D104 β field from invariant features (D166) on the diffuser, trained through the solver against the same data as the D167 backstep run, compared with EKI.
- **D398 Twin-experiment rung in the gradient ladder** (idea 2). A stage of L17 is "verified" only when a known parameter set is recovered from synthetic observations of our own run (with and without noise), positive parameters log-parametrised. First case: the A1 laminar bend, recover inlet velocity and viscosity from probes.
- **D399 Lumped 0D outlet / inlet boundary condition** (idea 3). `[boundary.<name>] lumped` built from the D288 element set (resistance, compliance, inertance, a linear state-space block), exact update for linear blocks, coupled explicitly first and inside the PISO pressure solve later; its parameters are D223 boundary-value parameters. Use: pulsating internal flows with a downstream system, reed valve test rigs (L52), pump / fan system curves.
- **Adjoint engine for `foehncraft.inversion`** (no new id, extends D167): after A1, the same inversion problem solved by gradient descent / L-BFGS on the adjoint gradient beside EKI, compared on the backstep (misfit, cost, β smoothness). Uses the L37 conditioning already proposed.

Not proposed: a JAX port, scatter-add assembly, ILU on GPU, OpenFOAM `0/` reader (listed as optional above), anything cardiovascular-specific.

## 7. Smallest first experiment (after L17 A1, on the owner's go)

D398 on the A1 laminar bend: synthetic probe velocities from a run at known inlet velocity and viscosity, start 30 % off, recover both by L-BFGS on the adjoint gradient. Pass: within 0.5 % without noise, within the noise level with 1 % noise, gradient check of D222 green. Size: minutes of code once A1 exists, minutes of run time. It needs A1 first, which is not started (waits for go).

## 8. Questions for the owner (asked as cards, one at a time)

1. D397 differentiable Python layer: record now as a requirement to build after A1, keep on watch, or skip? **Answered 2026-11-29 23:28 UTC: record, build after A1.**
2. D398 twin-experiment rung and the adjoint engine beside EKI: add to L17 A1 scope? **Answered 2026-11-30 00:48 UTC: add both to A1.**
3. D399 lumped 0D boundary condition: record for later, or skip? **Answered 2026-11-30 06:19 UTC: record for later.**
