# design::minreal_zpk

Cancels the zeros of a zero-pole-gain model that match one of its poles. Each zero cancels at most one pole, and the gain does not change.

Header <damp/systems/zpk.hpp>, Category Models

## Description

- `design::minreal_zpk(sys, tol);`: Cancels the matching pole-zero pairs of a zero-pole-gain model.

```cpp
template<size_t Nz, size_t Np, typename T = double>
constexpr ZPK<Nz, Np, T>::CancelResult design::minreal_zpk(
    const ZPK<Nz, Np, T>& sys,
    T tol = damp::sqrt(eps<T>()));
```

The result keeps the sizes `Nz` and `Np`, because the number of pairs is known only once the design has run. The remaining zeros and poles come first in their arrays, and each cancelled pair follows them as an equal zero and pole, so `to_transfer_function()` still gives the same transfer function. `n_cancelled` is the number of pairs.

```cpp
// (s + 1)(s + 2) / ((s + 1)(s + 3)): s + 1 cancels
constexpr ZPK<2, 2> sys{.zeros = {-1.0, -2.0}, .poles = {-1.0, -3.0}};
constexpr auto kReduced = design::minreal_zpk(sys); // n_cancelled = 1, zpk.zeros[0] = −2, zpk.poles[0] = −3
```

It works on the factors alone. `design::minreal` removes the uncontrollable and unobservable modes of a state-space model.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `sys` | `ZPK<Nz, Np, T>` | Model to reduce, continuous or discrete. |
| `tol` | `T` | Relative match tolerance, ≥ 0 (default √ε of the scalar type). A factor repeated k times comes out of a root solve spread by about the k-th root of ε, so a double or triple common factor needs a larger one (∛ε or more). Distinct roots closer than that then cancel too. |

## Output arguments

The model and the number of pairs cancelled (`ZPK::CancelResult`).

| Member | Meaning |
| --- | --- |
| `zpk` | The model, its remaining zeros and poles first and each cancelled pair after them as an equal zero and pole. |
| `n_cancelled` | Number of pole-zero pairs cancelled. |

## Algorithm

A zero z and a pole p match when

$$
|z - p| \le \mathrm{tol} \cdot \max(|z|, |p|) + 4 (N_z + N_p)\,\varepsilon R,
$$

with R the largest root magnitude of the model. Both terms scale with the unit of frequency. The first is relative to the pair, so two distinct slow roots do not cancel only because they are small. The second is the roundoff of roots computed from a model of size R, so a zero that came out at 1e-17 still cancels a pole at 0.

## Compare with MATLAB®

Compare with MATLAB®'s `minreal(zpk_sys)`, which works on the factors too.

## See also

- `design::minreal()`
