# design::balanced_realization

Transforms a stable model to balanced coordinates, where each state is as controllable as it is observable. There both Gramians equal the same diagonal matrix $\mathrm{diag}(\sigma)$ of the Hankel singular values, in descending order. A state with a small σ carries little from input to output, and `design::balanced_reduction` removes such states.

Header <damp/design/model_reduction.hpp>, Category Model checks and reduction

## Example

```cpp
constexpr StateSpace sys{.A = {{-1.0, 0.0}, {0.0, -10.0}}, .B = {{1.0}, {1.0}}, .C = {{1.0, 0.1}}};
constexpr auto kBalanced = design::balanced_realization(sys);
static_assert(kBalanced.success); // kBalanced.sigma in descending order, kBalanced.balanced the model
```

## Description

- `design::balanced_realization(sys);`: Transforms a stable model to balanced coordinates, its states in order of their Hankel singular values.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr BalancedRealizationResult<NX, NU, NY, T, NW, NV> design::balanced_realization(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

The original state is $x = T x_b$, with T in the result's `transform`. The model must be stable and minimal, and is continuous or discrete by its `Ts`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `sys` | `StateSpace<NX, NU, NY, T, NW, NV>` | Stable and minimal model, continuous or discrete. |

## Output arguments

Balanced realization (`BalancedRealizationResult`) holding the balanced model, its Hankel singular values, and the transform.

- `BalancedRealizationResult`: Holds a balanced realization: the model, its Hankel singular values, and the transform.

In balanced coordinates the Gramians equal $W_c = W_o = \mathrm{diag}(\sigma)$ where $\sigma$ are the Hankel singular values (descending). The original state maps as $x = T x_b$.

| Member | Meaning |
| --- | --- |
| `balanced` | The model in balanced coordinates. |
| `sigma` | Hankel singular values σ, in descending order. |
| `transform` | Balancing transform T: x = T·x_b, with x the original state and x_b the balanced one. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the realization is refused. |

#### Functions

- `as<U>();`: The same realization in the scalar `U`.

```cpp
template<typename U>
constexpr BalancedRealizationResult<NX, NU, NY, U, NW, NV> as() const;
```

## Errors

| DesignStatus | When |
| --- | --- |
| `non_finite_model` | An entry of the model is not finite. |
| `invalid_sample_time` | `sys.Ts` is negative or not finite. |
| `not_converged` | The model is not stable, or its Schur reduction or the SVD did not converge. |
| `singular` | The smallest Hankel singular value is lost to the roundoff of the largest, $\sigma_i \le 64 N_X \varepsilon\, \sigma_1$, so the model is not minimal. Make it minimal first with `design::minreal`, or reduce it as it is with `design::balanced_reduction` by truncation. |

## Algorithm

The square-root method. Hammarling's method gives the Cholesky factors of the Gramians, $W_c = L_c L_c^\top$ and $W_o = L_o L_o^\top$, directly. The Gramians are never formed, because the factorization of a computed one loses its small eigenvalues. The SVD $L_o^\top L_c = U \Sigma V^\top$ then gives the Hankel singular values and the transform $T = L_c V \Sigma^{-1/2}$, whose inverse is $\Sigma^{-1/2} U^\top L_o^\top$.

## Compare with MATLAB®

Compare with MATLAB®'s `[sysb, g] = balreal(sys)`.

## References

- "Principal Component Analysis in Linear Systems" (Moore, 1981), IEEE TAC 26(1), https://doi.org/10.1109/TAC.1981.1102568
- "Computation of system balancing transformations" (Laub et al., 1987), IEEE TAC 32(2)

## See also

- `design::hankel_singular_values()`, `design::balanced_reduction()`, `design::eliminate_states()`, `design::minreal()`
