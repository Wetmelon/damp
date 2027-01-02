# design::stsmc

Designs a super-twisting controller, a sliding mode with a continuous command.

Header <damp/controllers/stsmc.hpp>, Category Nonlinear control

## Overview

It is a second-order sliding mode for a sliding variable of relative degree one, $\dot s = b_0 u + d$, and rejects a matched disturbance of bounded rate, $|\dot d| \le L$, with finite-time convergence. The discontinuity is under an integrator, so the command has none of the boundary-layer chattering of a first-order SMC. `step(r, y)` builds the sliding variable from `e = r - y` and `lambda`, and `step_sliding(s)` takes one you form yourself. Deploy as `Law<kRes, T>` or construct an `STSMCController` from the result.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto kSt = design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, kTs,
                                   design::ActuatorLimits{.lower = -1.0, .upper = 1.0});
static constinit Law<kSt, float> st; // each tick: u = st.step(r, y);
```

## Description

- `design::stsmc(spec, Ts, opts...);`: Designs a super-twisting controller from a bound on the matched disturbance's rate, deployed at Ts.

```cpp
template<typename T, typename... Opts>
constexpr auto design::stsmc(const STSMCSpec<T>& spec, T Ts, const Opts&... opts);
```

Give the plant's input gain `b0`, negative for a reverse-acting plant: `step(r, y)` assumes $\ddot y = f + b_0 u$, and the law divides its gains by $b_0$, as `design::smc` divides its relay. The limits are in the command's units, and `L` in the units of $\dot s$ per second, an acceleration per second for `step(r, y)`.

This overload takes the bound $L$ and sets $k_1 = 1.5\sqrt{L}$ and $k_2 = 1.1 L$, a standard sufficient choice (Levant; Moreno and Osorio). It multiplies both by the spec's `gain_factor`, at least 1, for robustness to model error. The scalar type follows `Ts` in both overloads, so braces need no template argument.

Set `k_lin > 0` for a noisy measurement, or for a higher-order or under-modelled actuator such as a hydraulic swash-plate stage. That selects the generalized super-twisting algorithm. Its linear damping terms, $k_{\text{lin}}\, s$, stiffen the convergence and make the loop less sensitive to the $|s|^{1/2}$ term, which amplifies sensor noise. It is the usual cure when the classic algorithm still chatters on real hardware.

- `design::stsmc(gains, Ts, opts...);`: Designs a super-twisting controller from the gains k₁ and k₂ you choose, deployed at Ts.

```cpp
template<typename T, typename... Opts>
constexpr auto design::stsmc(const STSMCGains<T>& gains, T Ts, const Opts&... opts);
```

Use this overload when you tune `k1` and `k2` yourself, without the disturbance bound: `design::stsmc({.k1 = 2.0, .k2 = 2.2, .b0 = 1.0, .lambda = 5.0}, kTs)`. It takes the same options as the `STSMCSpec` overload and is refused in the same way.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `STSMCSpec<T>` | Bound L on \|ḋ\|, plant input gain b₀, surface slope λ [1/s], linear gain `k_lin`, smoothed-sign half-width φ, and gain factor. |
| `gains` | `STSMCGains<T>` | Gains k₁ and k₂, plant input gain b₀, surface slope λ [1/s], linear gain `k_lin`, and smoothed-sign half-width φ. |
| `Ts` | `T` | Controller sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::stsmc

Clamps the command `step()` returns, and the integral state `v` holds against that clamp (conditional integration).

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::stsmc

Limits the command's rate, and `v` holds against that clamp too.

Read more about ActuatorRateLimits →

### Plant

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::stsmc

The loop's input and output where it works, `{.x = {}, .u, .y}`. The command is `u_op` plus the super-twisting terms, and the limits are absolute.

Read more about OperatingPoint →

It takes no `Handover`, as there is nothing left to fade: `track()` sets the integral `v` so that the next command is the input tracked, clamped into the actuator limits.

## Output arguments

Design result (`STSMCResult`) holding the gains, initial limits, and sample period Ts.

| Member | Meaning |
| --- | --- |
| `gains` | Controller gains k₁, k₂, λ, `k_lin`, and φ. |
| `limits` | Initial limits on the command and command rate. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `operating_point` | The loop's input and output at the operating point, `u_op` and `y_op`, on a design about one (an `OperatingPoint` option). |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr STSMCResult<U, Parts> as() const;
```

The result runs as `STSMCController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` |  | `Ts` is not finite and positive. |
| `invalid_parameter` | `stsmc(spec, Ts)` | `disturbance_bound` is not finite and positive, `b0` is zero or not finite, `gain_factor` is below 1 or not finite, `lambda`, `k_lin`, or `phi` is negative or not finite, a coefficient (`k1/b0`, `k2/b0`, `1/Ts`) overflows, or an `ActuatorLimits` or `ActuatorRateLimits` is not a box. |
| `invalid_parameter` | `stsmc(gains, Ts)` | `k1` or `k2` is not finite and positive, or `b0` is zero or not finite. |

## Algorithm

The control law is

$$
u = -\frac{k_1}{b_0}\left(|s|^{1/2}\operatorname{sign}(s) + k_{\text{lin}}\, s\right) + v,\qquad
   \dot v = -\frac{k_2}{b_0}\left(\operatorname{sign}(s) + 3 k_{\text{lin}} |s|^{1/2}\operatorname{sign}(s) + 2 k_{\text{lin}}^2 s\right),
$$

which is the classic super-twisting algorithm on $\dot s = b_0 u + d$ at $k_{\text{lin}} = 0$. The integral state $v$, in the command's units, is what makes $u$ continuous. The law forms $k_1/b_0$ and $k_2/b_0$ once, where the gains are set. The runtime updates it by explicit Euler, so keep the gains matched to the sample rate. Noise on $s$ is the main source of chattering on real hardware: if you differentiate a noisy signal to form $s$, filter it first, or supply $s$ directly.

## References

- "Sliding order and sliding accuracy in sliding mode control" (Levant, 2003)
- "Strict Lyapunov Functions for the Super-Twisting Algorithm" (Moreno & Osorio, 2012), IEEE TAC, https://doi.org/10.1109/TAC.2012.2186179

## See also

- `smc()` for the first-order (boundary-layer) sliding-mode controller

## Examples

reaction_wheel

Single-axis reaction-wheel stabilization — one plant and many designs, from a PI cascade to an MPC, each within the motor's torque
