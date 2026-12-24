# Safety filters

Projects a controller's command onto its limits, before the actuator.

Header <damp/controllers/action_governor.hpp>, Category Nonlinear

## Overview

A safety filter goes between any controller and the actuator: given a desired command $u_{\mathrm{des}}$, it returns the nearest $u$ that meets the limits. A command that already meets them passes unchanged. These run on each tick, and are in `damp::` with the runtimes.

- `project_box` clamps each input into its own interval of a `Bounds`, in closed form.

- `project_affine` projects onto linear inequalities $A u \le b$ that may couple the inputs: it solves $\min_u \tfrac12\|u - u_{\mathrm{des}}\|^2$ subject to them, by the active set of `design::solve_qp` (Goldfarb and Idnani), for a few inputs, 1 to 4. `ActionGovernor` runs it and holds the last safe command when it fails.

- `cbf_relative_degree_1` and `cbf_relative_degree_2` form the row of a control barrier function (CBF) on each tick, which keeps the state in a safe set $h(x) \ge 0$: of relative degree one when the command moves $\dot h$, and of relative degree two when it moves $\ddot h$, as on a position limit of a double integrator.

```cpp
using namespace damp;

// Box: clamp a 2-input command into [-1, 1] × [-2, 2]
constexpr Bounds<2, float> box{.lower = {-1.f, -2.f}, .upper = {1.f, 2.f}};
auto u = project_box(ColVec{1.5f, -3.f}, box); // → {1, -2}

// Affine half-space: u₀ + u₁ ≤ 1
constexpr Matrix A{{1.0, 1.0}};
constexpr ColVec b{1.0};
constexpr auto res = project_affine(ColVec{2.0, 2.0}, A, b);
static_assert(res.success); // res.u ≈ {0.5, 0.5}
```

## CommandProjectionResult

Holds a projected command, whether it was changed, and how the projection ended.

| Field | Type | Meaning |
| --- | --- | --- |
| `u` | `ColVec<NU, T>` | The projected command. On a failure, the desired command as it was (`project_affine`) or the last safe one (`ActionGovernor::filter`). |
| `success` | `bool` | True when status is Success: u meets every inequality. |
| `modified` | `bool` | True when u differs from the desired command by more than roundoff, at any size of the command. |
| `status` | `QPStatus` | How the projection's QP ended (`QPStatus`). |

- `as<U>();`: The same result in the scalar `U`.

```cpp
template<typename U>
constexpr CommandProjectionResult<NU, U> as() const;
```

## CBFConstraint

Holds one linear inequality A u ≤ b on the command, from a control barrier function.

`cbf_relative_degree_1` and `cbf_relative_degree_2` form it on each tick. Give `A` and `b` to `ActionGovernor::filter` or to `project_affine`.

| Field | Type | Meaning |
| --- | --- | --- |
| `A` | `Matrix<1, NU, T>` | The row of the inequality (1 × NU): −L_g h at relative degree one, −L_g L_f h at two. |
| `b` | `ColVec<1, T>` | Its bound: L_f h + α·h at relative degree one, L_f² h + (α₁ + α₂)·L_f h + α₁α₂·h at two. |

## Functions

- `project_box(u, bounds);`: Clamps each channel of a command into its interval of a `Bounds` box.

```cpp
template<size_t NU, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr ColVec<NU, T> project_box(const ColVec<NU, T>& u, const Bounds<NU, T>& bounds);
```

This is the nearest point of the box to `u`. A command inside the box is returned unchanged.

| Argument | Meaning |
| --- | --- |
| `u` | Desired command (NU). |
| `bounds` | Box [lower, upper] (NU). |

Returns: The command inside the box.

- `project_affine(u_des, A, b, max_iterations);`: Projects a command onto linear inequalities: finds the nearest command that meets them.

```cpp
template<size_t NU, size_t NI, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr CommandProjectionResult<NU, T> project_affine(
    const ColVec<NU, T>& u_des,
    const Matrix<NI, NU, T>& A,
    const ColVec<NI, T>& b,
    size_t max_iterations = 10 * (NU + NI));
```

Projects a desired command onto a set of linear inequalities: the projection is the command nearest it that meets them all, for example limits that couple several actuators or the row of a control barrier function. It is the safety filter of `ActionGovernor` as one call.

It solves

$$
\min_u\; \tfrac12 \|u - u_{\mathrm{des}}\|^2
   \quad\text{s.t.}\quad A u \le b.
$$

A command that already meets the inequalities is returned as it is. A row whose bound is at or above `unbounded_bound()`/4 is skipped. It is meant for a few inputs, 1 to 4.

When the projection fails, `success` is false and `u` is `u_des` as you gave it, which may violate the inequalities. Do not send it to the actuator. `ActionGovernor` runs this projection on each tick and returns the last safe command instead.

```cpp
constexpr Matrix A{{1.0, 1.0}}; // u₀ + u₁ ≤ 1
constexpr ColVec b{1.0};
constexpr auto kSafe = project_affine(ColVec{2.0, 2.0}, A, b);
static_assert(kSafe.success && kSafe.modified); // kSafe.u = [0.5, 0.5]
```

| Argument | Meaning |
| --- | --- |
| `u_des` | Desired command (NU). |
| `A` | Constraint matrix (NI × NU), one constraint aᵢᵀu ≤ bᵢ per row. |
| `b` | Bounds of the rows (NI), finite, or `unbounded_bound()` for a row without one. |
| `max_iterations` | Largest number of changes to the active set (default 10·(NU + NI)). |

Returns: Projection (`CommandProjectionResult`) holding the command, whether it was changed, and the `QPStatus`.

#### Errors

- `QPStatus::Infeasible`: no command meets every inequality.

- `QPStatus::MaxIterations`: the budget ran out.

- `QPStatus::Degenerate`: the active constraints are too close to dependent for the scalar type.

- `QPStatus::NonFinite`: an entry of `u_des`, `A`, or `b` is NaN or ±Inf.

#### Algorithm

The active set of `design::solve_qp` with $H = I$ and $f = -u_{\mathrm{des}}$. The factor of the identity is known, so a call has no factorization and no triangular solve.

#### References

- "Control Barrier Functions: Theory and Applications" (Ames et al., 2019), ECC, https://doi.org/10.23919/ECC.2019.8796030

#### See also

- `ActionGovernor`, `cbf_relative_degree_1()`, `cbf_relative_degree_2()`, `design::solve_qp()`

- `cbf_relative_degree_1(Lg_h, Lf_h, h, alpha);`: Builds the inequality on the command that keeps a system in its safe set.

```cpp
template<size_t NU, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr CBFConstraint<NU, T> cbf_relative_degree_1(
    const ColVec<NU, T>& Lg_h,
    T Lf_h,
    T h,
    T alpha = T{1});
```

Builds the inequality on the command that keeps a system in its safe set, from a control barrier function (CBF) of relative degree one and its two Lie derivatives. For the system $\dot x = f(x) + g(x) u$, the barrier $h(x)$ is a function you choose that is positive or zero exactly where the state is safe. Relative degree one means that the command moves $\dot h$ directly: $L_g h$ is not zero.

Evaluate h and its two Lie derivatives at the state on each tick, and give the row to an `ActionGovernor` or to `project_affine`. Far inside the safe set the inequality leaves the command free. Near its edge it limits how fast h may fall.

```cpp
// ẋ = u, kept at x ≤ 1: h = 1 − x, so L_f h = 0 and L_g h = −1
ActionGovernor<1, 1, double> governor; // one input, one row: the barrier's, given on each call

// each tick, x read and u_des the law's command:
const auto row = cbf_relative_degree_1(ColVec{-1.0}, 0.0, 1.0 - x, 2.0); // u ≤ 2·(1 − x)
const auto safe = governor.filter(ColVec{u_des}, row.A, row.b);                  // safe.u(0) to the actuator
```

| Argument | Meaning |
| --- | --- |
| `Lg_h` | Derivative of h along the input, L_g h (NU): entry i is the gradient of h times column i of g(x). |
| `Lf_h` | Derivative of h along the drift, L_f h: the gradient of h times f(x) [units of h per second]. |
| `h` | Value of the barrier h(x), ≥ 0 where the state is safe. |
| `alpha` | Rate α at which h may fall towards 0, relative to h [1/s], > 0 (default 1). It is not checked: at 0, h may not fall at all. |

Returns: The row (`CBFConstraint`) as `A` (1 × NU) and `b`, the arguments of `project_affine`.

#### Algorithm

The barrier condition

$$
\dot h(x,u) = L_f h(x) + L_g h(x)\, u \;\ge\; -\alpha\, h(x)
$$

keeps h from crossing 0, and is linear in u:

$$
\bigl(-L_g h\bigr)\, u \;\le\; L_f h + \alpha\, h.
$$

#### References

- "Control Barrier Functions: Theory and Applications" (Ames et al., 2019), ECC, https://doi.org/10.23919/ECC.2019.8796030

#### See also

- `ActionGovernor`, `project_affine()`, `cbf_relative_degree_2()`

- `cbf_relative_degree_2(LgLf_h, Lf2_h, Lf_h, h, alpha1, alpha2);`: Builds the inequality on the command that keeps a system in its safe set, from a barrier the command moves through its second derivative.

```cpp
template<size_t NU, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr CBFConstraint<NU, T> cbf_relative_degree_2(
    const ColVec<NU, T>& LgLf_h,
    T Lf2_h,
    T Lf_h,
    T h,
    T alpha1,
    T alpha2);
```

Builds the inequality on the command from an exponential control barrier function (ECBF) of relative degree two, for a barrier whose first derivative the command does not move: $L_g h = 0$, and $L_g L_f h$ is not zero. The common case is a limit on a position when the command is a force or an acceleration: on a double integrator $\ddot x = u$, the barrier $h = x_{\max} - x$ has $\dot h = -v$ and $\ddot h = -u$. A row of relative degree one cannot hold such a limit, since the command does not appear in $\dot h$.

Evaluate h, $L_f h$ (which is $\dot h$ here), and the derivatives of the second order at the state on each tick, and give the row to an `ActionGovernor` or to `project_affine`. The two rates place the poles of the approach to the edge at $-\alpha_1$ and $-\alpha_2$: far inside the safe set the command is free, and near its edge the state brakes onto it with no overshoot.

The state has to start with $\dot h + \alpha_1 h \ge 0$ as well as $h \ge 0$. At rest inside the limit it does. Moving toward the edge at the rate $|\dot h|$, it needs $\alpha_1 \ge |\dot h| / h$, or it may pass the edge before the row brakes it.

```cpp
// ẍ = u, kept at x ≤ 1: h = 1 − x, so L_f h = −v, L_f² h = 0, and L_g L_f h = −1
ActionGovernor<1, 1> governor; // one input, one row: the barrier's, given on each call

// each tick, x and v read and u_des the law's command:
const auto  row = cbf_relative_degree_2(ColVec{-1.0F}, 0.0F, -v, 1.0F - x, 5.0F, 5.0F); // u ≤ −10·v + 25·(1 − x)
const float u = governor.filter(ColVec{u_des}, row.A, row.b).u(0);                      // the last safe command if it fails
```

| Argument | Meaning |
| --- | --- |
| `LgLf_h` | Derivative of L_f h along the input, L_g L_f h (NU): how each input moves the second derivative of h. |
| `Lf2_h` | Second derivative of h along the drift, L_f² h [units of h per second squared]. |
| `Lf_h` | Derivative of h along the drift, L_f h, which is ḣ when L_g h = 0 [units of h per second]. |
| `h` | Value of the barrier h(x), ≥ 0 where the state is safe. |
| `alpha1` | Rate α₁ of the first stage, ḣ ≥ −α₁·h [1/s], > 0. Not checked: a NaN reaches `b`, which `project_affine` refuses. |
| `alpha2` | Rate α₂ of the second stage, which brings ḣ + α₁·h back to it [1/s], > 0. Not checked either. |

Returns: The row (`CBFConstraint`) as `A` (1 × NU) and `b`, the arguments of `project_affine`.

#### Algorithm

With $\psi_1 = \dot h + \alpha_1 h$, the condition $\dot\psi_1 + \alpha_2 \psi_1 \ge 0$ keeps $\psi_1 \ge 0$, which in turn keeps $h \ge 0$. It is

$$
\ddot h + (\alpha_1 + \alpha_2)\, \dot h + \alpha_1 \alpha_2\, h \;\ge\; 0,
   \qquad \ddot h = L_f^2 h + L_g L_f h\, u ,
$$

the exponential CBF condition with the gains $K_\alpha = [\alpha_1 \alpha_2,\; \alpha_1 + \alpha_2] $, whose poles are $-\alpha_1$ and $-\alpha_2$. It is linear in u:

$$
\bigl(-L_g L_f h\bigr)\, u \;\le\; L_f^2 h + (\alpha_1 + \alpha_2)\, L_f h + \alpha_1 \alpha_2\, h .
$$

The set it keeps the state in is $h \ge 0$ and $\psi_1 \ge 0$. The condition is of continuous time. With the command held over each tick of period $T_s$, a double integrator stays inside while both rates are below about $0.5/T_s$, and passes the edge a little nearer $1/T_s$: keep $\alpha_1 T_s$ and $\alpha_2 T_s$ well below 1.

#### References

- "Exponential Control Barrier Functions for Enforcing High Relative-Degree Safety-Critical Constraints" (Nguyen & Sreenath, 2016), ACC, https://doi.org/10.1109/ACC.2016.7524935

#### See also

- `ActionGovernor`, `project_affine()`, `cbf_relative_degree_1()`

## References

- "Control Barrier Functions: Theory and Applications" (Ames et al., 2019), ECC, https://doi.org/10.23919/ECC.2019.8796030

## See also

- `design::solve_qp`
