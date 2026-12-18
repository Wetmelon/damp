# design::unbounded_bound

Returns the sentinel to write in a bound vector where a row has no limit: the largest finite value of `T`. A QP then has the same size whichever of its limits are in use, and a limit switches on or off by its bound alone.

Header <damp/design/qp_types.hpp>, Category QP solvers and safety filters

## Description

- `design::unbounded_bound<T>();`: Returns the sentinel to write in a bound vector where a row has no limit.

```cpp
template<typename T>
constexpr T design::unbounded_bound();
```

```cpp
const Matrix A{{1.0, 0.0}, {0.0, 1.0}};
const ColVec b{2.0, design::unbounded_bound<double>()}; // x₀ ≤ 2, and x₁ has no limit
```

The QP solvers, `design::project_affine`, `ActionGovernor`, and `design::maximal_invariant_set` skip a row whose bound is at or above a quarter of it, so a sentinel that has been scaled a little still counts. A lower limit, as in a `Bounds`, is absent at its negative. A `Bounds` end left out is already unbounded.

+Inf is not a sentinel. A solver refuses a bound that is NaN or ±Inf (`QPStatus::NonFinite`).

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `T` | template argument, `typename` | Scalar type of the bound vector (`float` or `double`). |

## Output arguments

The largest finite value of T.
