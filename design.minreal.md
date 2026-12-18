# design::minreal

Reduces a model to a minimal realization, without the modes that its inputs cannot move or its outputs do not show. The transfer function $C(sI-A)^{-1}B + D$ does not change, because a removed mode contributes nothing to it. Continuous and discrete models, SISO and MIMO, reduce in the same way.

Header <damp/design/minreal.hpp>, Category Models

## Description

- `design::minreal(sys, tol);`: Removes the uncontrollable and unobservable modes of a model.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr MinimalRealizationResult<NX, NU, NY, T, NW, NV> design::minreal(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T tol = damp::sqrt(eps<T>()));
```

The order is known only once the design has run, so the result's `system` keeps the original state dimension and holds the reduced model in its leading `order` states. `extract<NR>()` returns it as a `StateSpace` of `NR` states, or an empty optional when `NR` is not the order. A model that is already minimal comes back unchanged. Otherwise the new states are combinations of the original ones.

```cpp
// Only the first state is driven, so the second one is removed
constexpr StateSpace sys{.A = {{-1.0, 0.0}, {0.0, -2.0}}, .B = {{1.0}, {0.0}}, .C = {{1.0, 1.0}}};
constexpr auto kMinimal = design::minreal(sys);
static_assert(kMinimal.success && kMinimal.order == 1);
constexpr auto kReduced = kMinimal.extract<1>(); // an optional<StateSpace<1, 1, 1>>
```

The answer does not depend on the units of the states. A mode reached only through couplings at or below `tol`, relative to the fastest rate $\|A\|_\infty$ of the balanced model, counts as uncontrollable or unobservable. When the model has noise inputs `G`, a state that only the process noise drives is kept, such as the disturbance state of an offset-free design.

This is not balanced truncation. `design::balanced_reduction` removes modes that are controllable and observable but carry little, and `design::eliminate_states` removes the states you name.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `sys` | `StateSpace<NX, NU, NY, T, NW, NV>` | Model to reduce, continuous or discrete. |
| `tol` | `T` | Relative tolerance below which a coupling counts as none, > 0 (default √ε of the scalar type, as in MATLAB®'s minreal). |

## Output arguments

Minimal realization (`MinimalRealizationResult`) holding the reduced model, its order, and the number of states removed.

| Member | Meaning |
| --- | --- |
| `system` | The reduced model in its leading `order` states, zero in the others. |
| `order` | Number of states kept: the dimension of the controllable and observable subspace. |
| `eliminated` | Number of states removed, NX − order. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the reduction is refused. |

## Errors

| DesignStatus | When |
| --- | --- |
| `bad_weights` | An entry of the model is not finite. |
| `not_converged` | A singular value decomposition did not converge. |

## Algorithm

The model is projected onto its controllable and observable subspace. The controllable part comes from a block-Arnoldi staircase on $(A, B)$. Stair 0 is the range of $B$. Each later stair is $A / \|A\|_\infty$ applied to the directions the last one added, less what the basis already holds (classical Gram–Schmidt, run twice). An SVD of the stair sets its rank: the left singular vectors whose singular values exceed `tol` (for stair 0, `tol` times the largest) join the orthonormal basis, and the staircase stops at a stair that adds none. The same staircase on the dual $(A_c^\top, C_c^\top)$ of the controllable part gives its observable subspace.

The rank of the Krylov matrix $[B, AB, \dots] $ answers the same question in exact arithmetic, but its columns align with the dominant mode. It loses rank numerically from about ten states, or sooner for modes spread over decades. The staircase tests each stair on its own.

The states are balanced first by powers of two, $D^{-1}AD,\; D^{-1}B,\; CD$, which is exact in floating point. Without it, a pressure in Pa beside a position in m couples through entries a factor of $10^{13}$ apart, and that coupling reads as a cancellation. With noise inputs the staircase runs on $[B\;\;G] $, each block scaled to unit norm, so that a large noise gain cannot hide a small input.

## Compare with MATLAB®

Compare with MATLAB®'s minreal(sys, tol).

## References

- "The Generalized Eigenstructure Problem in Linear System Theory" (Van Dooren, 1981), IEEE TAC 26(1)
- "Linear Systems" (Kailath, 1980), §6.4: the Kalman decomposition
- "Linear System Theory and Design" (Chen, 3rd ed.), §6.4–6.5

## See also

- `design::balanced_reduction()`, `design::eliminate_states()`, `design::minreal_zpk()`
- `stability::is_controllable()`, `stability::is_observable()`
