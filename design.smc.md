# design::smc

Designs a first-order sliding-mode controller for a SISO plant of relative degree two.

Header <damp/controllers/smc.hpp>, Category Nonlinear control

## Overview

The plant is $\ddot y = f + b_0 u$, where $f$ lumps the dynamics you do not model and the load. The law forces the tracking error onto the sliding surface $s = \lambda e + \dot e$ and keeps it there under a bounded disturbance and model error. The command is the relay $(k/b_0)\,\operatorname{sign}(s)$, or with a boundary layer $\varphi > 0$ the saturation $(k/b_0)\,\operatorname{sat}(s/\varphi)$, a linear ramp inside $|s| < \varphi$. Deploy as `Law<kRes, T>` or construct an `SMCController` from the result.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto kSmc = design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, kTs,
                                  design::ActuatorLimits{.lower = -2.0, .upper = 2.0});
static constinit Law<kSmc, float> smc; // each tick: u = smc.step(r, y);
```

## Description

- `design::smc(gains, Ts, opts...);`: Designs a first-order sliding-mode controller from the gains you choose, deployed at Ts.

```cpp
template<typename T, typename... Opts>
constexpr auto design::smc(const SMCGains<T>& gains, T Ts, const Opts&... opts);
```

SMC has no gain formula: you choose `lambda` and `k`, as below. This call checks the gains and deploys them at `Ts` with the limits among the options. The scalar type follows `Ts`, so braced gains need no template argument.

#### Choosing the gains

- `lambda` sets how fast the error decays on the surface. Start near the bandwidth you want, in rad/s. A larger one is faster and amplifies more measurement noise.

- `k` has to exceed the worst disturbance, the bound on `|f|` in `ÿ = f + b0·u`. Increase it until disturbances are rejected.

- `phi` is the width of the boundary layer. With `phi = 0` the law switches between `±k/b0`, and the command chatters. With `phi > 0` the switch is a linear ramp for `|s| < phi`, which gives a continuous command for a small steady-state error. Add one rather than lowering `k`.

- `b0` is the plant's input gain, negative for a reverse-acting plant. If you do not know it, take ±1 and put the scale into `k`.

For a continuous command without a boundary layer, see `design::stsmc`. On a first-order plant, `ẏ = f + b0·u`, the surface contains the command itself and the law settles off the reference: use `design::adrc` with `NX = 1`, or a PID.

A negative $b_0$ is a reverse-acting plant. The relay is scaled by $1/b_0$, so its command changes sign with $b_0$ and $b_0 u = k\,\operatorname{sat}(s/\varphi)$ either way. `design::adrc` takes a negative $b_0$ in the same way.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `gains` | `SMCGains<T>` | Sliding-mode parameters: λ [1/s], k, b₀, and φ. |
| `Ts` | `T` | Controller sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::smc

Clamps the command `step()` returns. The controller keeps only the last error, for the backward difference ė, so the clamp winds nothing up.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::smc

Limits the command's rate, which turns the relay's jumps between `±k/b₀` into ramps.

Read more about ActuatorRateLimits →

### Plant

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::smc

The loop's input and output where it works, `{.x = {}, .u, .y}`. The command is `u_op` plus the relay's share, and the limits are absolute.

Read more about OperatingPoint →

It takes no `Handover`: the offset that fades would act as a disturbance, and beside the load it can exceed `k`, which takes the loop off its surface. With an `ActuatorRateLimits` the command ramps from the input that `track()` took.

## Output arguments

Design result (`SMCResult`) holding the gains, initial limits, and sample period Ts.

- `SMCResult`: Holds a sliding-mode design deployed at a sample period: the gains, the limits the law starts with, and Ts.

The runtime differentiates the error by backward difference over T_s, and computes k/b₀, 1/T_s, and 1/φ when the gains are set. Use `.as<U>()` to deploy in another scalar.

| Member | Meaning |
| --- | --- |
| `gains` | Controller gains λ, k, b₀, and φ. |
| `limits` | Initial limits on the command and command rate. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `operating_point` | The loop's input and output at the operating point, `u_op` and `y_op`, on a design about one (an `OperatingPoint` option). |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr SMCResult<U, Parts> as() const;
```

- `to_continuous_transfer_function();`: Boundary-layer linearization C(s) = (k/(b₀φ))(s + λ), for analysis.

```cpp
constexpr TransferFunction<2, 1, T> to_continuous_transfer_function() const;
```

Inside |s| < φ the relay is sat(s/φ), so u = (k/b₀φ)(λe + ė) with e = r − y. Improper (relative degree −1). The zero TF for a failed design or one without a boundary layer.

The result runs as `SMCController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `lambda` or `k` is not finite and positive, `b0` is zero or not finite, `phi` is negative or not finite, a coefficient (`k/b0`, `1/Ts`, `1/phi`) overflows, or an `ActuatorLimits` or `ActuatorRateLimits` is not a box. |

## Algorithm

The sliding surface is a line in the plane of the error and its rate:

$$
s = \lambda e + \dot e = 0,\qquad e = r - y .
$$

On it the error decays as $e(0)\,e^{-\lambda t}$, so $\lambda$ sets the closed-loop speed once sliding. While $k$ exceeds the lumped disturbance's bound on $\ddot y$, the relay drives $s$ to 0 in finite time and holds it there. The hard $\operatorname{sign}(s)$ chatters. A boundary layer $\varphi > 0$ replaces it with $\operatorname{sat}(s/\varphi)$ inside $|s| < \varphi$, which gives a continuous command at the cost of a little steady-state accuracy. The runtime forms $\dot e$ by the backward difference `(e - e_prev) / Ts`, so noise on y goes straight into $s$: filter the measurement of a real sensor.

## References

- "Variable Structure Systems with Sliding Modes" (Utkin, 1977), IEEE TAC 22(2), https://doi.org/10.1109/TAC.1977.1101446
- "Applied Nonlinear Control" (Slotine & Li, 1991), Prentice Hall, ch. 7: the standard textbook treatment of the surface and boundary-layer design

## Examples

reaction_wheel

Single-axis reaction-wheel stabilization — one plant and many designs, from a PI cascade to an MPC, each within the motor's torque
