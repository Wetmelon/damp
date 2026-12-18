# design::solve_miqp

Solves a quadratic program in which the variables you mark must be integers. The Hessian must be positive definite.

Header <damp/design/qp.hpp>, Category QP solvers and safety filters

## Description

- `design::solve_miqp<MaxNodes>(H, f, A, b, is_integer, max_nodes, integer_tol);`: Solves a quadratic program whose marked variables must be integers.

```cpp
template<size_t MaxNodes = 64, size_t NV, size_t NI, typename T>
    requires damp::is_floating_point_v<T>
constexpr QPResult<NV, NI, T> design::solve_miqp(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>& f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>& b,
    const damp::array<bool, NV>& is_integer,
    size_t max_nodes = 16 * NV,
    T integer_tol = static_cast<T>(1.0e-6));
```

The problem is

$$
\min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b,\quad
   x_i \in \mathbb{Z} \;\text{ for each marked } i.
$$

Each step of the search solves the problem without the integer condition (a relaxation) with `design::solve_qp`, so it costs many times a plain QP. `iterations` is the number of relaxations solved.

The search may stop early, at `max_nodes` relaxations or when its stack of `MaxNodes` is full. It then returns the best integer point found so far, with the status `QPStatus::MaxIterations` and `success` true. Test `status` when you need the proven optimum, and `success` when any integer point will do.

```cpp
// The integer point nearest (2.4, 1.6) with x₀ + x₁ ≤ 3: x = [2, 1]
const auto H = Matrix<2, 2>::identity();
const ColVec f{-2.4, -1.6};
const Matrix A{{1.0, 1.0}};
const ColVec b{3.0};
const auto answer = design::solve_miqp(H, f, A, b, damp::array<bool, 2>{true, true});
```

For integer moves in an `MPC`, wrap this function in a solver of your own (`ActiveSetSolver` gives the call shape) that marks the moves Δu. Keep the law's input scaling at 1, with unbounded limits on `u` or a range of exactly 1, because a scaled move is no longer an integer.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `MaxNodes` | template argument, `size_t`, default `64` | Room for the subproblems that wait their turn. |
| `H` | `Matrix<NV, NV, T>` | Hessian (NV × NV, symmetric positive definite). |
| `f` | `ColVec<NV, T>` | Linear cost (NV). |
| `A` | `Matrix<NI, NV, T>` | Constraint matrix (NI × NV), one constraint aᵢᵀx ≤ bᵢ per row. |
| `b` | `ColVec<NI, T>` | Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one. |
| `is_integer` | `damp::array<bool, NV>` | Which variables must be integers, one flag per variable. |
| `max_nodes` | `size_t` | Largest number of relaxations solved (default 16·NV). |
| `integer_tol` | `T` | Distance from an integer that counts as one (default 1e-6). The relaxation's roundoff, 8·(NV + 1)·ε of the value and at most 0.25, is added to it. |

## Output arguments

Solution (`QPResult`) over the NV variables, with the multipliers of the relaxation that gave it for the NI rows of A.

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
| `MaxIterations` | The search stopped before it was complete. `success` is true when `x` holds an integer point. It is false when none was found. |
| `Infeasible` | No integer point meets every constraint. |
| `NotPositiveDefinite` | H did not factor. |
| `NonFinite` | An entry of the data or `integer_tol` is NaN or ±Inf. `x`, `lambda`, and `objective` are zero. |

## Algorithm

Depth-first branch and bound. The relaxation at each node bounds the cost of every integer point below it, so a node whose relaxation does not beat the best point so far is dropped. Otherwise the most fractional marked variable is split into two nodes, one at or below the integer under it and one at or above the integer over it, the nearer explored first.

## Compare with MATLAB®

Compare with MATLAB®'s mpc integer MV support (BranchBound options).

## References

- "Nonlinear and Mixed-Integer Optimization" (Floudas, 1995), ch. 5: branch and bound
- "Control of systems integrating logic, dynamics, and constraints" (Bemporad & Morari, 1999), Automatica 35(3): hybrid MPC

## See also

- `design::solve_qp()`
