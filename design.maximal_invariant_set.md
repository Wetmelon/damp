# design::maximal_invariant_set

Computes the largest set of states from which a closed loop keeps its limits at every later step.

Header <damp/design/invariant_set.hpp>, Category Model predictive control

## Overview

The loop is $x^+ = A x$ and its limits are the rows $G_0 x \le h_0$, for example a state's own limits and the command's, $-K x$ between its bounds. The set is a polytope $G x \le h$: a state inside it is inside the limits, and so is every state that follows it.

## Example

```cpp
// |x₀| ≤ 1 and |x₁| ≤ 1 on a stable loop
const Matrix A{{0.8, 0.5}, {0.0, 0.8}};
const Matrix G0{{1.0, 0.0}, {-1.0, 0.0}, {0.0, 1.0}, {0.0, -1.0}};
const ColVec h0{1.0, 1.0, 1.0, 1.0};
const auto set = design::maximal_invariant_set<64>(A, G0, h0); // adds ±(0.8·x₀ + 0.5·x₁) ≤ 1, …
```

## Description

- `design::maximal_invariant_set<NT_max>(A, G0, h0);`: Computes the largest set of states from which x⁺ = A x stays inside G₀ x ≤ h₀.

```cpp
template<size_t NT_max, size_t K_max = 32, size_t NX, size_t NG, typename T>
constexpr InvariantSetResult<NT_max, NX, NG, T, K_max> design::maximal_invariant_set(
    const Matrix<NX, NX, T>& A,
    const Matrix<NG, NX, T>& G0,
    const ColVec<NG, T>& h0);
```

A predictive controller can use it as its terminal set. `design::mpc` computes one itself when it is given an `InvariantSet`. Call this function for a set of your own.

A row with $h_{0,i} \ge$ `unbounded_bound()`/4 is no limit, and is left out. A row of zeros is left out too, unless its offset is negative: then no state meets it.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NT_max` | template argument, `size_t` | Room for the set's facets. A set that needs more ends `not_converged`. |
| `A` | `Matrix<NX, NX, T>` | Closed-loop state matrix of x⁺ = A x (NX × NX). Its eigenvalues should be inside the unit circle, which is not checked. A state that holds still, such as a constant target, may have an eigenvalue of 1. |
| `G0` | `Matrix<NG, NX, T>` | Normals of the limits G₀ (NG × NX), one per row. |
| `h0` | `ColVec<NG, T>` | Offsets of the limits h₀ (NG), ≥ `unbounded_bound()`/4 for a row without one. |

## Output arguments

The set (`InvariantSetResult`) as its facets `G` and `h` and their number `n_rows`. Use them only when `success` is true: the rows of a failed design are not an invariant set.

- `InvariantSetResult`: Holds the polytope G x ≤ h that `design::maximal_invariant_set` computed, and its status.

The first `n_rows` rows of `G` and `h` are the set's facets. The unused entries of `h` hold the unbounded sentinel (`unbounded_bound`), so a fixed-size QP can take all `NT_max` rows and skip them.

| Member | Meaning |
| --- | --- |
| `G` | Facet normals, one per row, the first `n_rows` in use. |
| `h` | Facet offsets, unbounded past the first `n_rows`. |
| `n_rows` | Number of facets; 0 when no row of G₀ is a limit. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the set failed. |

#### Functions

- `as<U>();`: The same set in the scalar `U`.

```cpp
template<typename U>
constexpr auto as() const;
```

## Errors

| DesignStatus | When |
| --- | --- |
| `non_finite_model` | An entry of `A` is NaN or ±Inf. |
| `invalid_parameter` | An entry of `G0` or `h0` is NaN or ±Inf. |
| `not_converged` | The limits leave no set with an interior, the set needs more than `NT_max` facets, or the iteration did not close in `K_max` steps. |

## Algorithm

The iteration of Gilbert and Tan. It starts from the rows of $G_0 x \le h_0$. Step k adds the rows of $G_0 A^k x \le h_0$ that the set so far does not already imply, and the first step that adds none ends it: the set is then invariant, and the largest one. Whether a row is implied is a small QP (`design::solve_qp`) that maximizes the row over the set, posed in units where the set has size 1, so the answer does not depend on the scale of $h_0$. The set is returned only when its Chebyshev radius, the radius of the largest ball inside it, is positive.

## Compare with MATLAB®

Compare with MATLAB®'s mpc TerminalSet / setTerminalSet.

## References

- "Linear Systems with State and Control Constraints: The Theory and Application of Maximal Output Admissible Sets" (Gilbert & Tan, 1991)

## See also

- `design::mpc()`, `design::InvariantSet`
