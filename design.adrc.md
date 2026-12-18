# design::adrc

Designs a linear active disturbance rejection controller (ADRC) for a first- or second-order plant $y^{(n)} = f + b_0 u$. The template argument `NX` is the plant's order. An extended-state observer (ESO) estimates the output, its derivative, and the total disturbance $f$. A PD law on that estimate, with bandwidth $\omega_c$, cancels $\hat f$. The observer is the one `design::eso` gives, with its poles at $-\omega_o$. Deploy as `Law<kRes, T>` or construct an `ADRCController` from the result.

Header <damp/controllers/adrc.hpp>, Category PID and single-loop control

## Description

- `design::adrc<NX>(gains, Ts, opts...);`: Designs a linear ADRC law from controller and observer bandwidths and the plant gain, deployed at Ts.

```cpp
template<size_t NX, typename T, typename... Opts>
constexpr ADRCResult<NX, T> design::adrc(const ADRCGains<T>& gains, T Ts, const Opts&... opts);
```

Only plant orders `NX = 1` and `NX = 2` are supported, as in typical linear ADRC toolboxes and MATLAB®'s discrete ADRC. The scalar type follows `Ts`, so braced gains need no template argument. An option other than one `ActuatorLimits` and one `ActuatorRateLimits`, each on one input, does not compile.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kAdrc = design::adrc<2>({.wc = 10.0, .wo = 50.0, .b0 = 1.0}, kTs,
                                      design::ActuatorLimits{.lower = {-2.5}, .upper = {2.5}});
static constinit Law<kAdrc, float> adrc; // each tick: u = adrc.step(r, y);
```

A negative $b_0$ is a reverse-acting plant. The law divides the PD law's output $u_0$ by it, $u = (u_0 - \hat f)/b_0$, so $y^{(n)} = f - \hat f + u_0$ whatever its sign. The ESO never divides by $b_0$, and takes a negative one as `design::eso` does.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NX` | template argument, `size_t` | Plant order n (1 or 2; other values do not compile). |
| `gains` | `ADRCGains<T>` | Controller bandwidth ωc [rad/s], observer bandwidth ωo [rad/s], and plant input gain b₀. |
| `Ts` | `T` | Controller sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::adrc

Clamps the command `step()` returns. The ESO runs on the clamped command, so its disturbance estimate does not wind up behind the clamp.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, per input, in the input's units per second.

#### On design::adrc

Limits the command's rate, and the ESO runs on that clamped command too.

Read more about ActuatorRateLimits →

## Output arguments

Design result (`ADRCResult`) holding the bandwidths, PD gains, discrete ESO matrices, initial limits, and sample period Ts.

| Member | Meaning |
| --- | --- |
| `gains` | Controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀. |
| `beta` | Continuous ESO gains β, its poles at −ωo, for analysis. |
| `Kp` | PD proportional gain, before the tick divides by b₀: ωc for NX = 1, ωc² for NX = 2. |
| `Kd` | PD derivative gain, before the tick divides by b₀: 0 for NX = 1, 2·ωc for NX = 2. |
| `Phi` | State matrix Φ of the discrete (ZOH) ESO. |
| `Gamma` | Input vector Γ of the discrete (ZOH) ESO, on the previous command. |
| `L` | Current-estimator gain L of the discrete ESO, on the innovation: the reading less the predicted output. |
| `limits` | Initial limits on the command and command rate. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `ADRCController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `wc` or `wo` is not finite and positive, `b0` is zero, subnormal, or not finite, or an `ActuatorLimits` or `ActuatorRateLimits` is not a box. Also where `design::eso` refuses the observer: `wo * Ts` is below the machine epsilon of `T`, where the observer would never correct, or its gains do not fit in `T`. A refused design has zero gains, so the runtime cannot divide by an invalid `b0`. |

## Algorithm

The PD gains are stored before the division by b₀, which the runtime's law does:

$$
u = \frac{u_0 - \hat f}{b_0},\qquad
   K_p = \omega_c,\; K_d = 0 \;\; (n = 1),\qquad K_p = \omega_c^2,\; K_d = 2\omega_c \;\; (n = 2) .
$$

The runtime's ESO is the discrete one of Miklosovic, Radke, and Gao. It is the ESO's linear dynamics discretized by ZOH, in current-estimator form,

$$
\bar z_k = \Phi \hat z_{k-1} + \Gamma u_{k-1},\qquad \hat z_k = \bar z_k + L\,(y_k - \bar z_{k,0}),
$$

with its poles at $e^{-\omega_o T_s}$, the image of the continuous design's poles at $-\omega_o$.

## References

- "From PID to Active Disturbance Rejection Control" (Han, 2009)
- "Discrete implementation and generalization of the extended state observer" (Miklosovic, Radke & Gao, 2006), ACC: the current discrete ESO and its gains

## See also

- `design::eso` — the observer this law ticks
