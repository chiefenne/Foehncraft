# Adjoint stage A1: verification note (L17, D220 to D223)

Stage A1 of the [adjoint plan](../requirements/step27-adjoint-solver.md):
the discrete adjoint of steady laminar flow of constant density, for all
inputs except the shape of the mesh. Pull request #537, 2026-12-25. Gallery
[537](../gallery/adjoint.md#adjoint-bend), recipe
[537](../recipes/adjoint.md#adjoint-derivatives). All of it again:
`python3 tools/check/adjoint.py`.

## 1. What is solved

The state is q = (u, p, ṁ) as in [stage A0](adjoint-a0.md). The crate
`foehncraft-adjoint` writes the residual R(q; x) once, generic over the
number type, with x all inputs of the equations: density and viscosity per
cell, velocity and pressure per boundary face, a force and a resistance per
cell. A monitor J(q; x) is a smooth function of sums over faces and cells.
From

    (∂R/∂q)ᵀ λ = −(∂J/∂q)ᵀ        one linear solve per monitor

follow the derivatives by every input, dJ/dx = ∂J/∂x + (∂R/∂x)ᵀ λ, without a
further solve. A parameter p of the case file moves the inputs by dx/dp,
which comes from reading the case again with p changed (fourth order; the
inputs are linear in most parameters, where that is exact).

The linear system is solved by FGMRES with the transpose of a SIMPLE step as
the preconditioner (momentum sweep, multigrid for the pressure). The products
with (∂R/∂q)ᵀ come from local dual-number Jacobians per face and per cell,
gathered without atomics (D221). The flow under the adjoint is brought to the
solution of its equations by Newton's method, three steps after the flow
solver stopped at 10⁻⁶ to 10⁻⁷.

## 2. The ladder (D222)

| Rung | Check | Result |
|---|---|---|
| 1 | ⟨λ, J q̇ + J_x ẋ⟩ = ⟨Jᵀλ, q̇⟩ + ⟨J_xᵀλ, ẋ⟩ on the whole residual, random state, all inputs and boundary kinds, four schemes | below 10⁻¹⁴ |
| 1 | the same bits on 1 and 4 threads, blocks stored or recomputed | equal |
| 3 | R on dual numbers against R on complex numbers, h = 10⁻³⁰ | below 10⁻¹⁴ |
| 3 | the full solve in complex numbers against the adjoint | table below |
| 4 | the tangent solve against the adjoint | table below |
| 5 | central differences of full solves against the adjoint | table below |
| – | central difference of two runs of the SIMPLEC solver, converged to round-off | below 10⁻⁷ |
| 8 | `gradient.check`, the tool that makes the table | – |

The last but one says that the equations of the adjoint are those of the
flow solver: its runs give the same derivative.

| Case | Cells | Derivatives | Largest difference of adjoint, tangent and complex step | Largest difference of the finite differences |
|---|---|---|---|---|
| duct with a moving side wall, five monitors (power, viscous force, coefficient, moment, mean speed), linear upwind | 630 | 25 | 1.1 × 10⁻⁹ | 1.4 × 10⁻⁸ |
| driven cavity on perturbed polygons, limiter of Venkatakrishnan, pressure fixed in one cell | 289 | 6 | 3.8 × 10⁻¹⁰ | 3.1 × 10⁻⁹ |
| penalised cylinder between slip walls, total-pressure inlet and body force | 432 | 4 | 2.3 × 10⁻¹¹ | 1.0 × 10⁻¹⁰ |
| 90 degree bend at Re = 400 | 4 896 | 6 | 4.7 × 10⁻⁸ | 1.8 × 10⁻⁹ |

Relative differences; a derivative below 1 % of J/p is measured in that.
Five of the 41 derivatives are zero by physics (a force between two pressure
values does not depend on their level) and come out as zero to 10⁻¹¹. The linear solves
stop at 10⁻¹⁰ in the first three cases and at the default 10⁻⁸ in the bend,
which is what its larger difference shows.

**An exact check of the bend.** Its pressure drop is ρU² f(Re), so the
relative derivatives by U and μ add up to 2 and those by μ and ρ to 1. On
4 896 and 19 584 cells they do within 4 × 10⁻⁸.

**Why the full solve in complex numbers replaces stage A0b.** The plan had a
flow solver generic over its number type, so that a whole run could be
repeated in complex numbers. The complex step here solves the same nonlinear
equations with Newton's method in complex arithmetic, which needs the
residual in complex numbers, not the algorithm of the solver: a converged
state does not remember how it was reached. The maintainer dropped A0b on
2026-12-25 for that reason.

## 3. A finding: finite differences have kinks

Differences of J with steps of 1 % of a parameter were off by up to
2 × 10⁻⁴, with the adjoint, the tangent and the complex step in agreement. The
cause is the upwind scheme: when the flux of a face changes its sign between
p − h and p + h, J has a kink there. With steps from 2 × 10⁻⁴ down to
2 × 10⁻⁷ the difference converges to the adjoint (0.34175254238 against
0.34175254291 in the case studied). `gradient.check` therefore uses a step of
10⁻⁵ of the parameter on states converged by Newton's method to round-off, and
measures the error of the difference by a second one four times as wide.

## 4. Cost

| | 4 896 cells | 19 584 cells |
|---|---|---|
| iterations of the flow solver | 481 | 1 303 |
| iterations of the adjoint, pressure drop and wall force | 157, 146 | 228, 196 |
| threads | 1 | 4 |
| time of the flow with Newton's method | 7 s | 62 s |
| time of the adjoint, pressure drop and wall force | 2.0 s, 1.9 s | 8.5 s, 7.4 s |

On a virtual machine with four cores, nothing else running. Four times the
cells need about 1.4 times the iterations of the linear solver. The table has
two meshes of one case, not a scaling study.

## 5. Open

- The twin experiment (D398) and the Python layer (D397) follow in their own
  pull request.
- One rank, CPU. Turbulence, energy, scalars, periodic boundaries, porous
  regions, rotating zones and time steps are refused (ADJ001).
- The derivative by node coordinates (stage A2).
- No derivative of `min` and `max` monitors and of heat flows.
