# design::balanced_reduction

Reduces a stable model to `NR` states, the ones that carry the most from input to output.

Header <damp/design/model_reduction.hpp>, Category Model checks and reduction

## Overview

The model is balanced, which orders its states by descending Hankel singular value $\sigma$, and the states after the first `NR` are eliminated.

## Example

```cpp
constexpr StateSpace sys{.A = {{-1.0, 0.0}, {0.0, -10.0}}, .B = {{1.0}, {1.0}}, .C = {{1.0, 0.1}}};
constexpr auto kReduced = design::balanced_reduction<1>(sys);
static_assert(kReduced.success); // kReduced.reduced, off by at most kReduced.error_bound
```

## Description

- `design::balanced_reduction<NR>(sys, method);`: Reduces a stable model to `NR` balanced states.

```cpp
template<size_t NR, StateSpaceModel Sys>
constexpr BalancedReductionResult<NR, Sys> design::balanced_reduction(
    const Sys& sys,
    ModelReductionMethod method = ModelReductionMethod::Truncate);
```

`method` says how:

- `ModelReductionMethod::Truncate`, the default, drops them. The frequency response then changes by at most $\lVert G - G_r \rVert_\infty \le 2 \sum_{k > N_R} \sigma_k$, which the result gives as `error_bound`. The DC gain changes too.

- `ModelReductionMethod::MatchDC` holds them at their steady state (residualization), so the DC gain stays exact.

`Truncate` also reduces a model that is not minimal. `MatchDC` needs the full balanced realization, and so a minimal model.

Balanced states mix the original ones. To eliminate chosen states and keep the others physical, use `design::eliminate_states`. `design::hankel_singular_values` gives the σ to pick `NR` from.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NR` | template argument, `size_t` | Number of states kept, from 1 to the model's own. |
| `sys` | `StateSpace` | Stable model, continuous or discrete. |
| `method` | `ModelReductionMethod` | How the other states are eliminated: `Truncate` (default) or `MatchDC`. |

## Output arguments

Reduction (`BalancedReductionResult`) holding the reduced model, the Hankel singular values kept, and the error bound. With `MatchDC` the bound is the same sum, given for information.

- `BalancedReductionResult`: Holds a reduced-order model from balanced truncation or residualization, and its error bound.

```cpp
struct Reduced {
    design::BalancedReductionResult<2, StateSpace<3, 1, 1>> plant{}; // a plant of three states, on two
};
```

| Member | Meaning |
| --- | --- |
| `reduced` | Reduced-order model. |
| `sigma_kept` | Hankel singular values of the states kept, in descending order. |
| `error_bound` | Twice the sum of the discarded σ: with Truncate, a bound on the largest gain error over frequency, ‖G − G_r‖∞. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the reduction is refused. |

#### Functions

- `as<U>();`: The same reduced model in the scalar `U`.

```cpp
template<typename U>
constexpr auto as() const;
```

## Errors

| DesignStatus | When |
| --- | --- |
| `non_finite_model` | An entry of the model is not finite. |
| `invalid_sample_time` | `sys.Ts` is negative or not finite. |
| `not_converged` | The model is not stable, or its Schur reduction or the SVD did not converge. |
| `singular` | The Hankel singular value of a state the method needs is lost to the roundoff of the largest (one of the first `NR` for `Truncate`, any of them for `MatchDC`), or `MatchDC` finds no steady state for the eliminated states. |

## Algorithm

With $L_c, L_o, U, \Sigma, V$ as in `design::balanced_realization` and the subscript 1 for the leading `NR` singular values and vectors, `Truncate` projects with $T_1 = L_c V_1 \Sigma_1^{-1/2}$ and $\Sigma_1^{-1/2} U_1^\top L_o^\top$ (square-root truncation), and so never divides by a small discarded σ. `MatchDC` forms the whole balanced realization and eliminates its trailing states with the equations of `design::eliminate_states`.

## Compare with MATLAB®

Compare with MATLAB®'s `balred(sys, NR, balredOptions('StateElimMethod', …))`, whose default is `MatchDC`.

## References

- "Singular perturbation approximation of balanced systems" (Liu & Anderson, 1989)
- "Truncated balanced realization of a stable non-minimal state-space system" (Tombs & Postlethwaite, 1987)
- "All optimal Hankel-norm approximations…" (Glover, 1984), Int. J. Control 39(6)

## See also

- `design::balanced_realization()`, `design::eliminate_states()`, `design::hankel_singular_values()`
