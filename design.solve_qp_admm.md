# design::solve_qp_admm

Solves a convex quadratic program to a set tolerance, also where its Hessian is only positive semidefinite. An LP is the case of a zero Hessian.

Header <damp/design/qp.hpp>, Category QP solvers and safety filters

## Description

- `design::solve_qp_admm(H, f, A, b, max_iterations, settings);`: Solves a convex quadratic program to a set tolerance by ADMM.

```cpp
template<size_t NV, size_t NI, typename T = double>
constexpr QPResult<NV, NI, T> design::solve_qp_admm(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>& f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>& b,
    size_t max_iterations = 4000,
    const AdmmSettings<T>& settings = {});
```

The problem is

$$
\min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b,
$$

with H symmetric positive semidefinite. A row whose bound is at or above `design::unbounded_bound()`/4 is skipped.

Pick it when H is singular, or when an answer to the tolerance of `settings` is accurate enough. `design::solve_qp` is exact, and is the one to start with: its page compares the four QP solvers. A converged `x` may violate a constraint by up to the tolerance.

Each call starts from zero. To solve on a tick, hold an `AdmmSolver<>::On<NV, NI, T>`, which starts from its last solution and keeps its factor, or name the solver to a law: `MPC law{res, AdmmSolver{}}`.

```cpp
// An LP: the largest x₀ + x₁ with x₀ + 2·x₁ ≤ 4, x₀ ≤ 3, x₀ ≥ 0 and x₁ ≥ 0, at x = [3, 0.5]
constexpr Matrix H{{0.0, 0.0}, {0.0, 0.0}};
constexpr ColVec f{-1.0, -1.0};
constexpr Matrix A{{1.0, 2.0}, {1.0, 0.0}, {-1.0, 0.0}, {0.0, -1.0}};
constexpr ColVec b{4.0, 3.0, 0.0, 0.0};
const auto answer = design::solve_qp_admm(H, f, A, b);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `H` | `Matrix<NV, NV, T>` | Hessian (NV × NV, symmetric positive semidefinite). |
| `f` | `ColVec<NV, T>` | Linear cost (NV). |
| `A` | `Matrix<NI, NV, T>` | Constraint matrix (NI × NV), one constraint aᵢᵀx ≤ bᵢ per row. |
| `b` | `ColVec<NI, T>` | Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one. |
| `max_iterations` | `size_t` | Largest number of ADMM iterations (default 4000). |
| `settings` | `AdmmSettings<T>` | Penalty, tolerances, and relaxation (default `AdmmSettings{}`, tolerances of √ε). |

## Output arguments

Solution (`QPResult`) holding the minimizer, the multiplier of each row, the cost, the iterations used, and the `QPStatus`.

| Member | Meaning |
| --- | --- |
| `x` | The minimizer; on a failed solve the last point reached, which may violate the constraints, or zero where there is none. |
| `lambda` | Multipliers of the constraints, one per row: λᵢ ≥ 0, and 0 on a row that does not bind. |
| `objective` | The cost ½xᵀHx + fᵀx at x. |
| `iterations` | Iterations used, in the solver's own unit: active-set changes, ADMM iterations, Newton steps, or the relaxations of a mixed-integer solve. |
| `status` | How the solve ended (`QPStatus`). |
| `success` | True when status is Success, and for a mixed-integer solve also when it stopped early with an integer point in x. |

## Errors

| QPStatus | When |
| --- | --- |
| `MaxIterations` | The budget ran out before the residuals met the tolerance. `x` is the last iterate, and may violate the constraints. |
| `Infeasible` | No `x` meets every constraint, with a certificate. |
| `Unbounded` | The cost decreases without bound on the feasible set, along a direction where H is singular. `design::solve_qp` and `design::solve_qp_interior_point` report `NotPositiveDefinite` there. |
| `NotPositiveDefinite` | $H + \sigma I + \rho A^\top A$ did not factor, so H is not positive semidefinite. Not every indefinite H is caught. |
| `Refused` | A setting is out of its range (`AdmmSettings`). `x`, `lambda`, and `objective` are zero. |
| `NonFinite` | An entry of the data or a setting is NaN or ±Inf, or the iterates overflowed. `x`, `lambda`, and `objective` are zero. |

## Algorithm

The operator splitting of OSQP: one factorization of $H + \sigma I + \rho A^\top A$, then iterations of a pair of triangular solves and a projection onto the bounds. `AdmmSolver` gives the update of the penalty ρ, the infeasibility certificates, and the cost per iteration.

## References

- "OSQP: an operator splitting solver for quadratic programs" (Stellato et al., 2020), Mathematical Programming Computation 12, https://doi.org/10.1007/s12532-020-00179-2

## See also

- `AdmmSolver`, `AdmmSettings`, `design::solve_qp()`
