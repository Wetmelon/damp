# design::minreal

Reduces a model to a minimal realization, without the modes that its inputs cannot move or its outputs do not show. The transfer function $C(sI-A)^{-1}B + D$ does not change, because a removed mode contributes nothing to it. Continuous and discrete models, SISO and MIMO, reduce in the same way, and a `ZPK` cancels its matching pole-zero pairs.

Header <damp/design/minreal.hpp>, Category Model checks and reduction

## Example

```cpp
// Only the first state is driven, so the second one is removed
constexpr StateSpace sys{.A = {{-1.0, 0.0}, {0.0, -2.0}}, .B = {{1.0}, {0.0}}, .C = {{1.0, 1.0}}};
constexpr auto kMinimal = design::minreal(sys);
static_assert(kMinimal.success && kMinimal.order == 1);
constexpr auto kReduced = kMinimal.extract<1>(); // an optional<StateSpace<1, 1, 1>>
```

## Description

- `design::minreal(state_space, tol);`: Removes the uncontrollable and unobservable modes of a model.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr MinimalRealizationResult<NX, NU, NY, T, NW, NV> design::minreal(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T tol = damp::sqrt(eps<T>()));
```

The order is known only once the design has run, so the result's `system` keeps the original state dimension and holds the reduced model in its leading `order` states. `extract<NR>()` returns it as a `StateSpace` of `NR` states, or an empty optional when `NR` is not the order. A model that is already minimal comes back unchanged. Otherwise the new states are combinations of the original ones.

The answer does not depend on the units of the states. A mode reached only through couplings at or below `tol`, relative to the fastest rate $\|A\|_\infty$ of the balanced model, counts as uncontrollable or unobservable. When the model has noise inputs `G`, a state that only the process noise drives is kept, such as the disturbance state of an offset-free design.

This is not balanced truncation. `design::balanced_reduction` removes modes that are controllable and observable but carry little, and `design::eliminate_states` removes the states you name.

- `design::minreal(zpk, tol);`: Cancels the matching pole-zero pairs of a zero-pole-gain model.

```cpp
template<size_t Nz, size_t Np, typename T = double>
constexpr MinimalZPKResult<Nz, Np, T> design::minreal(
    const ZPK<Nz, Np, T>& sys,
    T tol = damp::sqrt(eps<T>()));
```

Cancels the zeros of a zero-pole-gain model that match one of its poles. Each zero cancels at most one pole, and the gain does not change. It works on the factors alone: a cancelled pair is a mode that the input does not move or the output does not show, as the state-space form removes.

The number of pairs is known only once the design has run, so the result's `zpk` keeps the sizes `Nz` and `Np`. The remaining zeros and poles come first in their arrays, and each cancelled pair follows them as an equal zero and pole, so `to_transfer_function()` still gives the same transfer function. `extract<NzR, NpR>()` returns the reduced model at its own size.

```cpp
// (s + 1)(s + 2) / ((s + 1)(s + 3)): s + 1 cancels
constexpr ZPK  sys{.zeros = {-1.0, -2.0}, .poles = {-1.0, -3.0}};
constexpr auto kMinimal = design::minreal(sys);
static_assert(kMinimal.success && kMinimal.n_cancelled == 1);
constexpr auto kReduced = kMinimal.extract<1, 1>(); // an optional<ZPK<1, 1>>: (s + 2)/(s + 3)
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `state_space` | `StateSpace<NX, NU, NY, T, NW, NV>` | Model to reduce, continuous or discrete. |
| `zpk` | `ZPK<Nz, Np, T>` | Model to reduce, continuous or discrete. |
| `tol` | `T` | `minreal(state_space, tol)`: Relative tolerance below which a coupling counts as none, > 0 (default √ε of the scalar type, as in MATLAB®'s minreal). `minreal(zpk, tol)`: Relative match tolerance, ≥ 0 (default √ε of the scalar type). A factor repeated k times comes out of a root solve spread by about the k-th root of ε, so a double or triple common factor needs a larger one (∛ε or more). Distinct roots closer than that then cancel too. |

## Output arguments

### `minreal(state_space, tol)`

Minimal realization (`MinimalRealizationResult`) holding the reduced model, its order, and the number of states removed.

- `MinimalRealizationResult`: Holds a minimal realization: the reduced model, its order, and the number of states removed.

`system` keeps the original state dimension. The leading `order` × `order` block of `A`, and the matching rows of `B` and columns of `C`, are the minimal realization, and the states after them are zero. `extract` gives the model at its own size.

| Member | Meaning |
| --- | --- |
| `system` | The reduced model in its leading `order` states, zero in the others. |
| `order` | Number of states kept: the dimension of the controllable and observable subspace. |
| `eliminated` | Number of states removed, NX − order. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the reduction is refused. |

#### Functions

- `as<U>();`: The same reduced model in the scalar `U`.

```cpp
template<typename U>
constexpr MinimalRealizationResult<NX, NU, NY, U, NW, NV> as() const;
```

- `extract<NR>();`: Returns the reduced model at its own size, a `StateSpace` of `NR` states.

```cpp
template<size_t NR>
constexpr damp::optional<StateSpace<NR, NU, NY, T, NW, NV>> extract() const;
```

Returns: The reduced model, or an empty optional when the reduction failed or `order` is not NR.

### `minreal(zpk, tol)`

The model and the number of pairs cancelled (`MinimalZPKResult`).

- `MinimalZPKResult`: Holds a zero-pole-gain model with its matching pole-zero pairs cancelled, and the number of pairs.

`zpk` keeps the sizes `Nz` and `Np`, because the number of pairs is known only once the design has run. The remaining zeros and poles come first in their arrays, and each cancelled pair follows them as an equal zero and pole, so `to_transfer_function()` still gives the same transfer function. `extract` gives the reduced model at its own size.

| Member | Meaning |
| --- | --- |
| `zpk` | The model: the remaining zeros and poles first, each cancelled pair after them as an equal zero and pole. |
| `n_cancelled` | Number of pole-zero pairs cancelled. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the reduction is refused. |

#### Functions

- `as<U>();`: The same reduced model in the scalar `U`.

```cpp
template<typename U>
constexpr MinimalZPKResult<Nz, Np, U> as() const;
```

- `extract<NzR, NpR>();`: Returns the reduced model at its own size, a `ZPK` of `NzR` zeros and `NpR` poles.

```cpp
template<size_t NzR, size_t NpR>
constexpr damp::optional<ZPK<NzR, NpR, T>> extract() const;
```

Returns: The remaining zeros and poles with the gain, or an empty optional when the reduction failed or did not cancel Nz − NzR pairs.

## Errors

| DesignStatus | When |
| --- | --- |
| `non_finite_model` | `minreal(state_space, tol)`: An entry of the model is not finite. `minreal(zpk, tol)`: A zero, a pole, or the gain is not finite. |
| `not_converged` | A singular value decomposition did not converge. |

## Algorithm

The model is projected onto its controllable and observable subspace. The controllable part comes from a block-Arnoldi staircase on $(A, B)$. Stair 0 is the range of $B$. Each later stair is $A / \|A\|_\infty$ applied to the directions the last one added, less what the basis already holds (classical Gram–Schmidt, run twice). An SVD of the stair sets its rank: the left singular vectors whose singular values exceed `tol` (for stair 0, `tol` times the largest) join the orthonormal basis, and the staircase stops at a stair that adds none. The same staircase on the dual $(A_c^\top, C_c^\top)$ of the controllable part gives its observable subspace.

The rank of the Krylov matrix $[B, AB, \dots] $ answers the same question in exact arithmetic, but its columns align with the dominant mode. It loses rank numerically from about ten states, or sooner for modes spread over decades. The staircase tests each stair on its own.

The states are balanced first by powers of two, $D^{-1}AD,\; D^{-1}B,\; CD$, which is exact in floating point. Without it, a pressure in Pa beside a position in m couples through entries a factor of $10^{13}$ apart, and that coupling reads as a cancellation. With noise inputs the staircase runs on $[B\;\;G] $, each block scaled to unit norm, so that a large noise gain cannot hide a small input.

A zero z and a pole p match when

$$
|z - p| \le \mathrm{tol} \cdot \max(|z|, |p|) + 4 (N_z + N_p)\,\varepsilon R,
$$

with R the largest root magnitude of the model. Both terms scale with the unit of frequency. The first is relative to the pair, so two distinct slow roots do not cancel only because they are small. The second is the roundoff of roots computed from a model of size R, so a zero that came out at 1e-17 still cancels a pole at 0. The matching is greedy: each zero, in order, takes the first pole it matches that no zero took before it.

## Compare with MATLAB®

Compare with MATLAB®'s minreal(sys, tol).

Compare with MATLAB®'s `minreal(zpk_sys)`, which works on the factors too.

## References

- "The Generalized Eigenstructure Problem in Linear System Theory" (Van Dooren, 1981), IEEE TAC 26(1)
- "Linear Systems" (Kailath, 1980), §6.4: the Kalman decomposition
- "Linear System Theory and Design" (Chen, 3rd ed.), §6.4–6.5

## See also

- `design::balanced_reduction()`, `design::eliminate_states()`
- `stability::is_controllable()`, `stability::is_observable()`
