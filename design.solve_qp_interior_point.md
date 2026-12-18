# design::solve_qp_interior_point

Solves a quadratic program in about the same number of steps however many constraints bind, typically 10 to 30. The Hessian must be positive definite.

Header <damp/design/qp.hpp>, Category QP solvers and safety filters

## Description

- `design::solve_qp_interior_point(H, f, A, b, max_iterations);`: Solves a quadratic program by an interior-point method.

```cpp
template<size_t NV, size_t NI, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr QPResult<NV, NI, T> design::solve_qp_interior_point(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>& f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>& b,
    size_t max_iterations = 50);
```

The problem is the one `design::solve_qp` solves,

$$
\min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b.
$$

A row whose bound is at or above `design::unbounded_bound()`/4 is skipped.

Pick it when many constraints bind at once, where an active-set method takes a step for each, or when a solve that runs out of iterations must still come close to feasible. `design::solve_qp` is otherwise the one to start with: it is exact, and its page compares the four QP solvers. To run this one on a tick, name it to a law: `MPC law{res, InteriorPointSolver{}}`.

```cpp
constexpr Matrix H{{1.0, -1.0}, {-1.0, 2.0}};
constexpr ColVec f{-2.0, -6.0};
constexpr Matrix A{{1.0, 1.0}, {-1.0, 2.0}, {2.0, 1.0}};
constexpr ColVec b{2.0, 2.0, 3.0};
constexpr auto kAnswer = design::solve_qp_interior_point(H, f, A, b); // x = [2/3, 4/3]
static_assert(kAnswer.success);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `H` | `Matrix<NV, NV, T>` | Hessian (NV × NV, symmetric positive definite). |
| `f` | `ColVec<NV, T>` | Linear cost (NV). |
| `A` | `Matrix<NI, NV, T>` | Constraint matrix (NI × NV), one constraint aᵢᵀx ≤ bᵢ per row. |
| `b` | `ColVec<NI, T>` | Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one. |
| `max_iterations` | `size_t` | Largest number of Newton steps (default 50). |

## Output arguments

Solution (`QPResult`) holding the minimizer, the multiplier of each row, the cost, the iterations used, and the `QPStatus`. A solution meets the optimality conditions to √ε of their terms.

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
| `MaxIterations` | The budget ran out. After the first few steps `x` is close to feasible. |
| `Infeasible` | The step length collapsed, below 1e-10 three times in a row. It is a heuristic, not a certificate, so an infeasible problem may end another way. |
| `Degenerate` | The matrix of a Newton step did not factor. |
| `NotPositiveDefinite` | H did not factor. |
| `NonFinite` | An entry of the data is NaN or ±Inf, or an iterate overflowed. `x`, `lambda`, and `objective` are zero. |

## Algorithm

Primal-dual path following: damped Newton steps on the perturbed optimality conditions, with slacks $s > 0$ and multipliers $\lambda > 0$,

$$
Hx + f + A^\top\lambda = 0,\quad Ax + s = b,\quad s_i\lambda_i = \sigma\mu,
$$

with the centering fixed at $\sigma = 0.1$ and a step of at most $\tau = 0.995$ of the way to the boundary. Each step solves one positive definite system of NV unknowns, $H + A^\top \mathrm{diag}(\lambda/s) A$.

## Compare with MATLAB®

Compare with MATLAB®'s mpcInteriorPointSolver / quadprog 'interior-point-convex'.

## References

- "Numerical Optimization" (Nocedal & Wright, 2006), §16.6 (predictor-corrector variants) and ch. 19 (interior methods)

## See also

- `design::solve_qp()`, `InteriorPointSolver`
