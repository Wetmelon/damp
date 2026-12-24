# design::hankel_singular_values

Computes the Hankel singular values of a stable model, which measure how much each balanced state carries from input to output. Read them to pick the order `NR` of a `design::balanced_reduction`: truncation to `NR` states changes the frequency response by at most twice the sum of the values left out.

Header <damp/design/model_reduction.hpp>, Category Model checks and reduction

## Example

```cpp
constexpr StateSpace sys{.A = {{-1.0, 0.0}, {0.0, -10.0}}, .B = {{1.0}, {1.0}}, .C = {{1.0, 0.1}}};
constexpr auto kSigma = design::hankel_singular_values(sys);
static_assert(kSigma.has_value()); // (*kSigma)(1) is small: one state is enough
```

## Description

- `design::hankel_singular_values(sys);`: Computes the Hankel singular values of a stable model.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr damp::optional<ColVec<NX, T>> design::hankel_singular_values(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

They are in descending order and never negative. A model that is not minimal is accepted, and its extra values come out at the roundoff of the largest one.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `sys` | `StateSpace<NX, NU, NY, T, NW, NV>` | Stable model, continuous or discrete. |

## Output arguments

The values σ, or an empty optional when an entry of the model is not finite, its `Ts` is negative or not finite, the model is not stable, or its Schur reduction or the SVD did not converge. `design::balanced_realization` refuses the same models with a status that says which.

## Algorithm

The singular values of $L_o^\top L_c$, the product of the Gramians' Cholesky factors, as in `design::balanced_realization` but without forming the transform.

## Compare with MATLAB®

Compare with MATLAB®'s `hsv = hankelsv(sys)` / `hsvd(sys)`.

## See also

- `design::balanced_realization()`, `design::balanced_reduction()`
