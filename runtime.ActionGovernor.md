# ActionGovernor

Projects a controller's command onto linear limits, a safety filter before the actuator, and holds the last safe command when the projection fails.

Header <damp/controllers/action_governor.hpp>, Category Nonlinear control

## Description

It goes between any controller and the actuator. Each tick, `governor(u_des)` returns the command nearest `u_des` that meets every row of $A u \le b$. A command that already meets them passes unchanged. Use it for limits that couple several inputs, or for the row of a control barrier function (`cbf_relative_degree_1`, `cbf_relative_degree_2`). For a separate interval per input, a law's own `ActuatorLimits` are enough.

```cpp
// u₀ + u₁ ≤ 1 around a law with two inputs
static constinit ActionGovernor governor{Matrix{{1.0F, 1.0F}}, ColVec{1.0F}};

const auto u = governor(law.step(x)); // each tick
law.back_calculate(u);                // the law's memory follows the command sent
```

A control barrier function gives a row that moves with the state: form it on each tick with `cbf_relative_degree_1`, or with `cbf_relative_degree_2` for a position limit when the command is a force, and give it to that call of `filter`.

```cpp
// ẋ = u kept at x ≤ 1: the barrier h = 1 − x gives the row u ≤ α·(1 − x)
static constinit ActionGovernor<1, 1> barrier; // one input, one row, given on each call

// each tick, x read and u_des the law's command:
const auto  row = cbf_relative_degree_1(ColVec{-1.0F}, 0.0F, 1.0F - x, 2.0F);
const float u = barrier.filter(ColVec{u_des}, row.A, row.b).u(0); // the last safe command if it fails
```

When the projection fails, for example because no command meets the rows or a number is not finite, the command is that of the last projection that succeeded, zero until the first. The desired command is never passed on as it was. `governor(u_des)` returns the command alone. Call `filter` instead to see whether the projection succeeded.

The rows may change on every tick: move them with `set_limits`, or give them to one call of `filter`.

## Construction

- `ActionGovernor(A, b);`: Projects onto the rows A u ≤ b.

```cpp
constexpr ActionGovernor(const Matrix<NI, NU, T>& A, const ColVec<NI, T>& b);
```

| Argument | Meaning |
| --- | --- |
| `A` | Constraint matrix (NI × NU), one constraint aᵢᵀu ≤ bᵢ per row. |
| `b` | Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one. |

## Object functions

- `limits();`: Returns the rows A u ≤ b in force.

```cpp
constexpr const Limits& limits() const;
```

- `set_limits(lim);`: Replaces the rows, A and b both.

```cpp
constexpr bool set_limits(const Limits& lim);
```

| Argument | Meaning |
| --- | --- |
| `lim` | The new rows. |

Returns: False, with nothing changed, when an entry of A or b is not finite. A row without a bound takes `unbounded_bound()`, not +Inf.

- `set_limits(b);`: Replaces the bounds b and keeps A, for limits that move with the state.

```cpp
constexpr bool set_limits(const ColVec<NI, T>& b);
```

| Argument | Meaning |
| --- | --- |
| `b` | The new bounds. |

Returns: False, with nothing changed, when an entry is not finite.

- `filter(u_des);`: Projects a command onto the rows in force, and returns it with how the projection ended.

```cpp
constexpr CommandProjectionResult<NU, T> filter(const ColVec<NU, T>& u_des);
```

A projection that succeeds becomes the new `last_safe()`.

| Argument | Meaning |
| --- | --- |
| `u_des` | The controller's command. |

Returns: The `CommandProjectionResult`. On a failure `success` is false and `u` is `last_safe()`, never `u_des`.

- `filter(u_des, b);`: Projects a command onto the rows in force with the bounds `b` in place of theirs, for this call alone.

```cpp
constexpr CommandProjectionResult<NU, T> filter(const ColVec<NU, T>& u_des, const ColVec<NI, T>& b);
```

The stored bounds do not change. Otherwise as `filter(u_des)`, the last safe command on a failure included.

| Argument | Meaning |
| --- | --- |
| `u_des` | The controller's command. |
| `b` | The bounds of this call. |

Returns: The `CommandProjectionResult`, as for `filter(u_des)`.

- `filter(u_des, A, b);`: Projects a command onto the rows `A` u ≤ `b` given here, for this call alone.

```cpp
constexpr CommandProjectionResult<NU, T> filter(const ColVec<NU, T>& u_des,
                                                const Matrix<NI, NU, T>& A,
                                                const ColVec<NI, T>& b);
```

The stored rows do not change. Otherwise as `filter(u_des)`, the last safe command on a failure included.

| Argument | Meaning |
| --- | --- |
| `u_des` | The controller's command. |
| `A` | The constraint matrix of this call. |
| `b` | The bounds of this call. |

Returns: The `CommandProjectionResult`, as for `filter(u_des)`.

- `operator()(ColVec<NU, T> u_des);`: Projects a command onto the rows in force, and returns the command to send.

```cpp
constexpr damp::conditional_t<NU == 1, T, ColVec<NU, T>> operator()(const ColVec<NU, T>& u_des);
```

On a failure it is the last safe command. Use `filter` to see whether the projection succeeded.

| Argument | Meaning |
| --- | --- |
| `u_des` | The controller's command. |

Returns: The command to send: a number with one input, as a law's is, else a `ColVec<NU, T>`.

- `operator()(T u_des);`: Projects the command of a one-input law, given as a number.

```cpp
constexpr T operator()(T u_des);
```

- `last_safe();`: Returns the command of the last projection that succeeded, zero until the first.

```cpp
constexpr const ColVec<NU, T>& last_safe() const;
```

- `as<U>();`: Returns a governor with the same rows in the scalar `U`, and no last safe command yet.

```cpp
template<typename U>
constexpr ActionGovernor<NU, NI, U> as() const;
```

A row without a bound keeps none, and a finite bound past the range of a narrower `U` loses its own. A NaN or ±Inf bound stays one, so the projection refuses it.

## Related functions

The functions of its header are on Safety filters.

## Returned types

### `Limits`

Holds the governor's limits, the rows of A u ≤ b.

| Field | Type | Meaning |
| --- | --- | --- |
| `A` | `Matrix<NI, NU, T>` | Constraint matrix, one constraint aᵢᵀu ≤ bᵢ per row. |
| `b` | `ColVec<NI, T>` | Bounds of the rows; a row at `unbounded_bound()` is skipped. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NU` | Number of inputs, 1 to 4 for a fast tick. |
| `NI` | Number of rows. |
| `T` | Scalar type (default `float`). |

## References

- "Control Barrier Functions: Theory and Applications" (Ames et al., 2019), ECC, https://doi.org/10.23919/ECC.2019.8796030

## See also

- `project_affine()`, `cbf_relative_degree_1()`, `cbf_relative_degree_2()`, `project_box()`
