# QP results and bounds

Defines the status and the result of a QP solve, and its constraints with a lower and an upper limit.

Header <damp/design/qp.hpp>, Category Model predictive control

## Overview

The one-shot solves (`design::solve_qp` and its siblings), the solvers an `MPC` or an `MHE` runs on each tick (`ActiveSetSolver`, `WarmStartActiveSetSolver`, `ADMMSolver`, and `InteriorPointSolver`), and `project_affine` answer with these, and an MPC's or an MHE's `last_qp_status()` is a `QPStatus`. They are in `damp::`, beside the runtimes that report them.

## QPResult

Holds the answer of a QP solve: the minimizer, the multipliers, the cost, and how it ended.

`as<float>()` converts it to another scalar.

Note

Compare with MATLAB®'s [x, fval, exitflag, ] = quadprog(...) outputs.

| Field | Type | Meaning |
| --- | --- | --- |
| `x` | `ColVec<NV, T>` | The minimizer; on a failed solve the last point reached, which may violate the constraints, or zero where there is none. |
| `lambda` | `ColVec<NI, T>` | Multipliers of the constraints, one per row: λᵢ ≥ 0, and 0 on a row that does not bind. |
| `objective` | `T` | The cost ½xᵀHx + fᵀx at x. |
| `iterations` | `size_t` | Iterations used, in the solver's own unit: active-set changes, ADMM iterations, Newton steps, or the relaxations of a mixed-integer solve. |
| `status` | `QPStatus` | How the solve ended (`QPStatus`). |
| `success` | `bool` | True when status is Success, and for a mixed-integer solve also when it stopped early with an integer point in x. |

- `as<U>();`: The same answer in the scalar `U`.

```cpp
template<typename U>
constexpr QPResult<NV, NI, U> as() const;
```

## ActiveSetResult

Result of an active-set QP solve that hands back its active set, not a multiplier per row.

The minimizer, the objective, the iterations, and the status, as `QPResult` has them, and the active sides with their multipliers: at most KMAX of them, no more than NV, where `QPResult` holds NI multipliers, zero but for these. A runtime that reads x and the status pays for neither the zero-fill nor the scan of the NI multipliers (`WarmStartActiveSetSolver::solve_active_set`); `dense()` forms the `QPResult`. A `NonFinite` result holds no solution: x, the objective, and the active set empty. On two-sided rows (`TwoSidedRows`) side i is the upper side of row i and NI + i its lower one.

| Field | Type | Meaning |
| --- | --- | --- |
| `x` | `ColVec<NV, T>` | Minimizer. |
| `objective` | `T` | ½xᵀHx + fᵀx at x. |
| `iterations` | `size_t` | Active-set changes performed. |
| `status` | `QPStatus` | Termination status. |
| `success` | `bool` | true iff status == Success. |
| `active` | `size_t` | Rows in the active set, ≤ KMAX. |
| `rows` | `damp::array<size_t, KMAX>` | Their indices, the first `active` entries. |
| `lambda` | `damp::array<T, KMAX>` | Their multipliers, λ ≥ 0. |

- `dense<NI>();`: Returns the same solve with a multiplier per row, zero off the active set: `QPResult`<NV, NI, T>; on two-sided rows, dense<2 * NI>() has one per side.

```cpp
template<size_t NI>
constexpr QPResult<NV, NI, T> dense() const;
```

## TwoSidedRows

The constraint rows of a QP with two-sided limits, l ≤ A·z ≤ u, each side with its own softness on the last variable.

Row i stands for its two sides,

$$
a_i^\top z \le u_i, \qquad -\sum_{c < N_V - 1} a_{ic} z_c + v_i\, z_{N_V-1} \le -l_i ,
$$

the lower side the upper's negation, its coefficient on the last variable moved by `lower_offset`, vᵢ = `lower_offset`(i) − A(i, last). Left out, `lower_offset` is 0, the plain row l ≤ aᵢᵀz ≤ u. With the last variable a slack ε, A(i, last) = −V⁺ and `lower_offset`(i) = −(V⁺ + V⁻) give lᵢ − V⁻ε ≤ aᵢᵀz ≤ uᵢ + V⁺ε. The bounds come apart from it, a Bounds whose ends at ∓`max()` leave a side out. `design::mpc` and `design::mhe` write their limits so, one row per limit, and `WarmStartActiveSetSolver` solves on it as it is.

`one_sided()` and `one_sided_bounds()` write the same constraints as rows aᵀz ≤ b, the upper sides then the lower ones: the call shape of the other solver policies.

| Field | Type | Meaning |
| --- | --- | --- |
| `A` | `Matrix<NI, NV, T>` | The rows, as the upper sides read them. |
| `lower_offset` | `ColVec<NI, T>` | What the lower sides' coefficients on the last variable have over −A(i, last): 0 for a plain row. |

- `lower_last(i);`: Returns the lower side of row `i` on the last variable: `lower_offset`(i) − A(i, last).

```cpp
constexpr T lower_last(size_t i) const;
```

- `as<U>();`: The rows in another scalar.

```cpp
template<typename U>
constexpr TwoSidedRows<NV, NI, U> as() const;
```

- `one_sided();`: Returns both sides as rows aᵀz ≤ b: row i the upper side of row i, row NI + i its lower side.

```cpp
constexpr Matrix<2 * NI, NV, T> one_sided() const;
```

- `one_sided_bounds(b);`: `b` as the bounds of `one_sided()`'s rows, [u; −l], an unbounded end unbounded.

```cpp
static constexpr ColVec<2 * NI, T> one_sided_bounds(const Bounds<NI, T>& b);
```

## QPStatus

Says how a QP solve ended, or that there was no solve (Refused).

| Value | Meaning |
| --- | --- |
| `Success` | Solved: x meets every constraint and no other point costs less, to the solver's tolerance. |
| `MaxIterations` | The iteration budget ran out: x may violate the constraints. |
| `Infeasible` | No x meets every constraint. |
| `Degenerate` | The numerics broke down: the active constraints are too close to dependent, or an interior-point step did not factor. |
| `NotPositiveDefinite` | H did not factor, so it is not positive definite (for ADMM, not positive semidefinite). |
| `Unbounded` | The cost decreases without bound on the feasible set: H d = 0, A d ≤ 0, fᵀd < 0 for some d (only ADMM reports it). |
| `NonFinite` | The data or an iterate holds a NaN or an infinity: no solution is reported (x, λ, and the objective zero). |
| `Refused` | No solve: a tick handed to an MHE or MPC that is not `valid()`, or an `ADMMSpec` out of its range. |
| `OutsideRange` | An explicit MPC's parameter lies outside the range its regions cover: x is the nearest region's law. |
| `BetweenRegions` | An explicit MPC's parameter lies in a gap between its regions, wider than their rounding tolerance: x is the nearest region's law. |

## Functions

- `unbounded_bound<T>();`: Returns the sentinel to write in a bound vector where a row has no limit.

```cpp
template<typename T>
constexpr T unbounded_bound();
```

Returns the sentinel to write in a bound vector where a row has no limit: the largest finite value of `T`. A QP then has the same size whichever of its limits are in use, and a limit switches on or off by its bound alone.

```cpp
const Matrix A{{1.0, 0.0}, {0.0, 1.0}};
const ColVec b{2.0, unbounded_bound<double>()}; // x₀ ≤ 2, and x₁ has no limit
```

The QP solvers, `project_affine`, `ActionGovernor`, and `design::maximal_invariant_set` skip a row whose bound is at or above a quarter of it, so a sentinel that has been scaled a little still counts. A lower limit, as in a `Bounds`, is absent at its negative. A `Bounds` end left out is already unbounded.

+Inf is not a sentinel. A solver refuses a bound that is NaN or ±Inf (`QPStatus::NonFinite`).

Returns: The largest finite value of T.
