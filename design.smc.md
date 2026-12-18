# design::smc

Designs a first-order sliding-mode controller for a SISO plant $\ddot y = f + b_0 u$. It forces the tracking error onto the sliding surface $s = \lambda e + \dot e$ and keeps it there under a bounded disturbance and model error. The command is the relay $(k/b_0)\,\operatorname{sign}(s)$, or with a boundary layer $\varphi > 0$ the saturation $(k/b_0)\,\operatorname{sat}(s/\varphi)$, a linear ramp inside $|s| < \varphi$. Deploy as `Law<kRes, T>` or construct an `SMCController` from the result.

Header <damp/controllers/smc.hpp>, Category PID and single-loop control

## Description

- `design::smc(gains, Ts, opts...);`: Designs a first-order sliding-mode controller from the gains you choose, deployed at Ts.

```cpp
template<typename T, typename... Opts>
constexpr SMCResult<T> design::smc(const SMCGains<T>& gains, T Ts, const Opts&... opts);
```

SMC has no gain formula: you choose `lambda` and `k`, and `SMCController`'s documentation says how. This call checks the gains and deploys them at `Ts` with the limits among the options. The scalar type follows `Ts`, so braced gains need no template argument. An option other than one `ActuatorLimits` and one `ActuatorRateLimits`, each on one input, does not compile.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kSmc = design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, kTs,
                                  design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}});
static constinit Law<kSmc, float> smc; // each tick: u = smc.step(r, y);
```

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

- `ActuatorRateLimits`: Bounds how fast the command moves, per input, in the input's units per second.

#### On design::smc

Limits the command's rate, which turns the relay's jumps between `±k/b₀` into ramps.

Read more about ActuatorRateLimits →

## Output arguments

Design result (`SMCResult`) holding the gains, initial limits, and sample period Ts.

| Member | Meaning |
| --- | --- |
| `gains` | Controller gains λ, k, b₀, and φ. |
| `limits` | Initial limits on the command and command rate. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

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
