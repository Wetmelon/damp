# design::eliminate_states

Eliminates chosen states of a model, such as a motor's fast electrical pole, and keeps the others physical. The kept states stay in the model's own coordinates and their original order, so the reduced model still fits the sensors, weights, and observers written for them.

Header <damp/design/model_reduction.hpp>, Category Model checks and reduction

## Example

```cpp
// A DC motor, x = [current, speed], u = voltage, y = speed: eliminate the fast electrical pole
constexpr StateSpace motor{.A = {{-200.0, -2.0}, {50.0, -1.0}}, .B = {{100.0}, {0.0}}, .C = {{0.0, 1.0}}};
constexpr auto       kSpeed = design::eliminate_states<0>(motor); // one state, the speed, same DC gain
static_assert(kSpeed.has_value());
```

## Description

- `design::eliminate_states<Elim>(sys, method);`: Eliminates the listed states of a model and keeps the others as they are.

```cpp
template<size_t... Elim, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr damp::optional<StateSpace<NX - sizeof...(Elim), NU, NY, T, NW, NV>> design::eliminate_states(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    ModelReductionMethod method = ModelReductionMethod::MatchDC);
```

List the states to eliminate as template arguments, by their indices from 0: `design::eliminate_states<0, 2>(sys)`. An index past the model's states, one listed twice, or a list that keeps no state does not compile.

`method` says how:

- `ModelReductionMethod::MatchDC`, the default, holds them at their steady state, so the DC gain stays exact.

- `ModelReductionMethod::Truncate` drops them with their rows and columns.

The approximation is good when the eliminated states are stable and much faster than the kept ones. That is your judgment: it is not checked. `design::balanced_reduction` picks the states by Hankel singular value instead.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `Elim` | template argument, `size_t` | Indices of the states to eliminate, counted from 0: each below `NX` and listed once, with at least one state kept. Any other list does not compile. |
| `sys` | `StateSpace<NX, NU, NY, T, NW, NV>` | Model to reduce, continuous or discrete. |
| `method` | `ModelReductionMethod` | How the states are eliminated: `MatchDC` (default) or `Truncate`. |

## Output arguments

The reduced model as a `StateSpace`, or an empty optional when `MatchDC` finds no steady state for the eliminated states (an integrator is among them), or when `sys.Ts` is negative or not finite under `MatchDC`. `Truncate` always returns a model.

## Algorithm

With $x_1$ kept and $x_2$ eliminated, `MatchDC` sets $\dot x_2 = 0$ and substitutes the solution for $x_2$ (singular perturbation):

$$
A_r = A_{11} - A_{12} A_{22}^{-1} A_{21},\quad B_r = B_1 - A_{12} A_{22}^{-1} B_2,
$$

$$
C_r = C_1 - C_2 A_{22}^{-1} A_{21},\quad D_r = D - C_2 A_{22}^{-1} B_2.
$$

A discrete model sets $x_2^+ = x_2$, which puts $(I - A_{22})^{-1}$ in place of $-A_{22}^{-1}$. The noise input `G` is reduced as `B` is.

## Compare with MATLAB®

Compare with MATLAB®'s `modred(sys, elim, 'MatchDC'|'Truncate')`; MATLAB® indices are 1-based.

## References

- "Singular Perturbation Methods in Control: Analysis and Design" (Kokotović, Khalil & O'Reilly, 1986)

## See also

- `design::balanced_reduction()`
