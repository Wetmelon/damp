# design::solve_qp

Solves a small, dense quadratic program exactly, to the rounding of its scalar type, by the dual active-set method of Goldfarb and Idnani.

Header <damp/design/qp.hpp>, Category Model predictive control

## Overview

The Hessian must be positive definite. It returns a `QPResult`: the minimizer, a multiplier per row, and a `QPStatus` that says how the solve ended.

## Example

```cpp
// The example of MATLAB®'s quadprog documentation: the minimum is at x = [2/3, 4/3]
constexpr Matrix H{{1.0, -1.0}, {-1.0, 2.0}};
constexpr ColVec f{-2.0, -6.0};
constexpr Matrix A{{1.0, 1.0}, {-1.0, 2.0}, {2.0, 1.0}};
constexpr ColVec b{2.0, 2.0, 3.0};
constexpr auto kAnswer = design::solve_qp(H, f, A, b);
static_assert(kAnswer.success);
```

## Description

- `design::solve_qp(H, f, A, b, max_iterations);`: Solves a quadratic program under inequality constraints.

```cpp
template<size_t NV, size_t NI, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr QPResult<NV, NI, T> design::solve_qp(const Matrix<NV, NV, T>& H,
                                               const ColVec<NV, T>& f,
                                               const Matrix<NI, NV, T>& A,
                                               const ColVec<NI, T>& b,
                                               size_t max_iterations = 10 * (NV + NI));
```

The problem is

$$
\min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b,
$$

with H symmetric positive definite, so the minimizer is unique. A row whose bound is at or above `unbounded_bound()`/4 is skipped, so a fixed set of rows can hold optional limits.

It runs in constant expressions and on target, without allocating. Four functions solve this problem:

| Solver | Pick it when |
| --- | --- |
| `design::solve_qp` | by default: it is exact, and an infeasible problem is proved infeasible |
| `design::solve_qp_interior_point` | many constraints bind at once, or a solve that runs out of iterations must still come close to feasible |
| `design::solve_qp_admm` | H is only positive semidefinite (an LP has H = 0), or a set tolerance is accurate enough |
| `design::solve_miqp` | some variables must be integers |

Each call starts from the beginning. On a tick, hold a solver object instead, which keeps its factor of H and its last active set: `WarmStartActiveSetSolver::On<NV, NI, T>`. `MPC` and `MHE` hold their own.

Use `x` only when `success` is true. The method reaches feasibility at the last step, so the `x` of a solve that stopped early may violate the constraints: clamp it or reject it.

- `design::solve_qp(H, f, A, b, Aeq, beq, max_iterations);`: Solves a quadratic program under inequality and equality constraints.

```cpp
template<size_t NV, size_t NI, size_t NE, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr QPResult<NV, NI + (2 * NE), T> design::solve_qp(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>& f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>& b,
    const Matrix<NE, NV, T>& Aeq,
    const ColVec<NE, T>& beq,
    size_t max_iterations = 10 * (NV + NI + (2 * NE)));
```

The problem is

$$
\min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad
   A x \le b,\quad A_{eq}\, x = b_{eq}.
$$

The result has `NI + 2·NE` multipliers: after the `NI` of `A`, one for each side of each equality. The multiplier of equality `e` is `lambda(NI + e) − lambda(NI + NE + e)`, and may have either sign.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `H` | `Matrix<NV, NV, T>` | Hessian (NV × NV, symmetric positive definite). |
| `f` | `ColVec<NV, T>` | Linear cost (NV). |
| `A` | `Matrix<NI, NV, T>` | Constraint matrix (NI × NV), one constraint aᵢᵀx ≤ bᵢ per row. |
| `b` | `ColVec<NI, T>` | Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one. |
| `Aeq` | `Matrix<NE, NV, T>` | Equality constraint matrix (NE × NV). |
| `beq` | `ColVec<NE, T>` | Values of the equalities (NE), finite. |
| `max_iterations` | `size_t` | `solve_qp(H, f, A, b, max_iterations)`: Largest number of changes to the active set (default 10·(NV + NI)). `solve_qp(H, f, A, b, Aeq, beq, max_iterations)`: Largest number of changes to the active set (default 10·(NV + NI + 2·NE)). |

## Output arguments

Solution (`QPResult`) holding the minimizer, the multiplier of each row, the cost, the iterations used, and the `QPStatus`.

See `QPResult`.

## Errors

| QPStatus | Form | When |
| --- | --- | --- |
| `MaxIterations` |  | The budget ran out. `x` is the last point, and may violate the constraints. |
| `Infeasible` | `solve_qp(H, f, A, b, max_iterations)` | No `x` meets every constraint, with a certificate (Farkas). |
| `Infeasible` | `solve_qp(H, f, A, b, Aeq, beq, max_iterations)` | Also when the equalities contradict one another. |
| `Degenerate` |  | The active constraints are too close to dependent for the scalar type, and there is no certificate that the problem is infeasible. |
| `NotPositiveDefinite` |  | H did not factor. |
| `NonFinite` |  | An entry of the data is NaN or ±Inf, or the solve overflowed. `x`, `lambda`, and `objective` are zero. |

## Algorithm

The dual active-set method of Goldfarb and Idnani. It starts at the unconstrained minimum $x = -H^{-1} f$ and adds violated constraints one at a time, dropping an active one where its multiplier reaches zero. The multipliers stay nonnegative throughout, and `x` is feasible only at the end.

A change of the active set costs $O(N_V^2)$: triangular solves with the Cholesky factor of H, and an update of the orthogonal factors of the active normals. Those factors resolve a nearly dependent constraint in single precision, where a Cholesky factor of their Gram matrix does not.

With equalities, each one is a row with two equal limits, $b \le a^\top x \le b$, and the same method solves the larger problem. The two sides cannot both be violated, so at most one is active, and the multiplier changes sign when the other becomes the active one. An equality that the others imply stays out of the active set.

## Compare with MATLAB®

Compare with MATLAB®'s `quadprog(H, f, A, b)` with the `'active-set'` algorithm, and `mpcActiveSetSolver`.

Compare with MATLAB®'s `quadprog(H, f, A, b, Aeq, beq)`.

## References

- "A numerically stable dual method for solving strictly convex quadratic programs" (Goldfarb & Idnani, 1983), Mathematical Programming 27, https://doi.org/10.1007/BF02591962
- "Numerical Optimization" (Nocedal & Wright, 2006), §16.5

## See also

- `unbounded_bound()`, `WarmStartActiveSetSolver`
