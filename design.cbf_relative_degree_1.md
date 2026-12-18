# design::cbf_relative_degree_1

Builds the inequality on the command that keeps a system in its safe set, from a control barrier function of relative degree one. For the system $\dot x = f(x) + g(x) u$, the barrier $h(x)$ is a function you choose that is positive or zero exactly where the state is safe. Relative degree one means that the command moves $\dot h$ directly: $L_g h$ is not zero.

Header <damp/controllers/action_governor.hpp>, Category QP solvers and safety filters

## Description

- `design::cbf_relative_degree_1(Lg_h, Lf_h, h, alpha);`: Builds the inequality on the command that keeps a system in its safe set.

```cpp
template<size_t NU, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr CBFConstraint<NU, T> design::cbf_relative_degree_1(
    const ColVec<NU, T>& Lg_h,
    T Lf_h,
    T h,
    T alpha = T{1});
```

Evaluate h and its two Lie derivatives at the state on each tick, and give the row to an `ActionGovernor` or to `design::project_affine`. Far inside the safe set the inequality leaves the command free. Near its edge it limits how fast h may fall.

```cpp
// ẋ = u, kept at x ≤ 1: h = 1 − x, so L_f h = 0 and L_g h = −1
const auto row = design::cbf_relative_degree_1(ColVec{-1.0}, 0.0, 1.0 - x, 2.0); // u ≤ 2·(1 − x)
const auto safe = governor.filter(ColVec{u_des}, row.A, row.b);                  // an ActionGovernor<1, 1, double>
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `Lg_h` | `ColVec<NU, T>` | Derivative of h along the input, L_g h (NU): entry i is the gradient of h times column i of g(x). |
| `Lf_h` | `T` | Derivative of h along the drift, L_f h: the gradient of h times f(x) [units of h per second]. |
| `h` | `T` | Value of the barrier h(x), ≥ 0 where the state is safe. |
| `alpha` | `T` | Rate α at which h may fall towards 0, relative to h [1/s], > 0 (default 1, not checked). |

## Output arguments

The row (`CBFConstraint`) as `A` (1 × NU) and `b`, the arguments of `design::project_affine`.

| Member | Meaning |
| --- | --- |
| `A` | The row of the inequality, −L_g h (1 × NU). |
| `b` | Its bound, L_f h + α·h. |

## Algorithm

The barrier condition

$$
\dot h(x,u) = L_f h(x) + L_g h(x)\, u \;\ge\; -\alpha\, h(x)
$$

keeps h from crossing 0, and is linear in u:

$$
\bigl(-L_g h\bigr)\, u \;\le\; L_f h + \alpha\, h.
$$

## References

- "Control Barrier Functions: Theory and Applications" (Ames et al., 2019), ECC, https://doi.org/10.23919/ECC.2019.8796030

## See also

- `ActionGovernor`, `design::project_affine()`
