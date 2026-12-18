# design::project_affine

Finds the command nearest a desired one that meets a set of linear inequalities, for example limits that couple several actuators or the row of a control barrier function.

Header <damp/controllers/action_governor.hpp>, Category QP solvers and safety filters

## Description

- `design::project_affine(u_des, A, b, max_iterations);`: Finds the command nearest a desired one that meets a set of linear inequalities.

```cpp
template<size_t NU, size_t NI, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr CommandProjectionResult<NU, T> design::project_affine(
    const ColVec<NU, T>& u_des,
    const Matrix<NI, NU, T>& A,
    const ColVec<NI, T>& b,
    size_t max_iterations = 10 * (NU + NI));
```

It solves

$$
\min_u\; \tfrac12 \|u - u_{\mathrm{des}}\|^2
   \quad\text{s.t.}\quad A u \le b.
$$

A command that already meets the inequalities is returned as it is. A row whose bound is at or above `design::unbounded_bound()`/4 is skipped. It is meant for a few inputs, 1 to 4.

When the projection fails, `success` is false and `u` is `u_des` as you gave it, which may violate the inequalities. Do not send it to the actuator. `ActionGovernor` runs this projection on each tick and returns the last safe command instead.

```cpp
constexpr Matrix A{{1.0, 1.0}}; // u₀ + u₁ ≤ 1
constexpr ColVec b{1.0};
constexpr auto kSafe = design::project_affine(ColVec{2.0, 2.0}, A, b);
static_assert(kSafe.success && kSafe.modified); // kSafe.u = [0.5, 0.5]
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `u_des` | `ColVec<NU, T>` | Desired command (NU). |
| `A` | `Matrix<NI, NU, T>` | Constraint matrix (NI × NU), one constraint aᵢᵀu ≤ bᵢ per row. |
| `b` | `ColVec<NI, T>` | Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one. |
| `max_iterations` | `size_t` | Largest number of changes to the active set (default 10·(NU + NI)). |

## Output arguments

Projection (`CommandProjectionResult`) holding the command, whether it was changed, and the `QPStatus`.

| Member | Meaning |
| --- | --- |
| `u` | The projected command. On a failure, the desired command as it was (`design::project_affine`) or the last safe one (`ActionGovernor::filter`). |
| `success` | True when status is Success: u meets every inequality. |
| `modified` | True when u differs from the desired command by more than roundoff, at any size of the command. |
| `status` | How the projection's QP ended (`design::QPStatus`). |

## Errors

| QPStatus | When |
| --- | --- |
| `Infeasible` | No command meets every inequality. |
| `MaxIterations` | The budget ran out. |
| `Degenerate` | The active constraints are too close to dependent for the scalar type. |
| `NonFinite` | An entry of `u_des`, `A`, or `b` is NaN or ±Inf. |

## Algorithm

The active set of `design::solve_qp` with $H = I$ and $f = -u_{\mathrm{des}}$. The factor of the identity is known, so a call has no factorization and no triangular solve.

## References

- "Control Barrier Functions: Theory and Applications" (Ames et al., 2019), ECC, https://doi.org/10.23919/ECC.2019.8796030

## See also

- `ActionGovernor`, `design::cbf_relative_degree_1()`, `design::solve_qp()`
