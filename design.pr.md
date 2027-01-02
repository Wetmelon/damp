# design::pr

Designs a proportional-resonant (PR) controller, the AC counterpart of a PI.

Header <damp/controllers/pr.hpp>, Category Single-loop control

## Overview

Use it for a sine at a known frequency, such as a grid current in a stationary frame, where a PI would need the signal turned to DC by a Park transform first. It has a proportional term and a resonant term. With $\omega_c = 0$ the resonant term's gain is infinite at $\omega_0$, so a sinusoidal reference or disturbance at that frequency leaves no steady-state error. With a `design::Harmonics` option the controller is a bank, with one resonant term per listed harmonic of $\omega_0$. Deploy as `Law<kRes, T>` or construct a `PRController` from the result.

## Example

```cpp
constexpr double kTs = 1e-4;
// 50 Hz grid current controller at 10 kHz, clamped to the bus, unwinding over 2 ms
constexpr auto kCurrent = design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 10.0}, kTs,
                                     design::ActuatorLimits{.lower = -400.0, .upper = 400.0},
                                     design::AntiWindup{.tracking_time = 2e-3});
static constinit Law<kCurrent, float> current; // each tick: v = current.step(i_ref, i_meas);
// Fundamental plus 5th and 7th line harmonics, Kᵢ/h at h·ω₀
constexpr auto kBank = design::pr({.Kp = 0.5, .Ki = 200.0, .frequency = 50.0, .bandwidth = 5.0}, kTs,
                                  design::Harmonics{{1, 5, 7}});
```

## Description

- `design::pr(spec, Ts, opts...);`: Designs a proportional-resonant controller from its gains and resonant frequency, deployed at Ts.

```cpp
template<typename T = double, typename... Opts>
constexpr auto design::pr(const PRSpec<T>& spec, T Ts, const Opts&... opts);
```

Give all four numbers of the spec. The scalar type follows `Ts`, so a braced spec needs no template argument: `design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 10.0}, kTs)`. The ideal PR, $\omega_c = 0$, has its infinite gain only at $\omega_0$ and is fragile to a drift in the grid's frequency. In practice, prefer a non-ideal PR with a few rad/s of $\omega_c$.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `PRSpec<T>` | Proportional gain Kp, resonant gain Kᵢ, resonant frequency [Hz], and bandwidth ωc [rad/s]. |
| `Ts` | `T` | Controller sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::pr

Clamps the command `step()` returns, and the resonators hold against that clamp.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::pr

Limits the command's rate, and the resonators hold against that clamp too.

Read more about ActuatorRateLimits →

- `IntegralLimits`: Bounds the integral's own share of the command, per input, in the command's units.

#### On design::pr

Clamps the resonant terms' sum. The limits must contain 0, because a resonant term has no constant part. A bound the oscillation reaches clips it, so set it beyond the amplitude the law needs in steady state: it guards against the resonators winding up in an open loop or a fault.

Read more about IntegralLimits →

### Plant

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::pr

The loop's input and output where it works, `{.x = {}, .u, .y}`. The resonators hold no constant, so `u_op` passes beside them, and the command's limits are absolute. The `IntegralLimits` bound the resonators' sum alone, without `u_op`.

Read more about OperatingPoint →

### More

- `AntiWindup`: Sets how fast a law's integral term unwinds after a clamp.

#### On design::pr

Acts on the resonant terms. Its tracking time is `PRGains::tracking_time`, which `set_gains()` retunes.

Read more about AntiWindup →

- `Harmonics`: Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}`.

#### On design::pr

Gives one resonator per listed order (`PRResult::harmonics`), and the spec's gains are the fundamental's.

Read more about Harmonics →

- `Handover`: Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`.

#### On design::pr

After a `track(u, r, y)`, the first command is `u` clamped into the actuator limits, and the mismatch with the law's own decays by `exp(−Ts/fade_time)` each tick. A resonator holds no constant, so without it a constant `u` comes back short by about $(\omega_0 T_s)^2 u$. With a `u` at the resonance, the first command is the last sample tracked, and the fade takes the step to the next one.

Read more about Handover →

## Output arguments

Design result (`PRResult`) holding the gains (with the `AntiWindup`'s tracking time, or 0 without one), harmonic orders, initial limits, and sample period Ts.

- `PRResult`: Holds a proportional-resonant design deployed at a sample period: the gains, the harmonics it resonates at, the limits the law starts with, and Ts.

Produced by `design::pr`. The runtime, `PRController`, discretizes each resonant term by Tustin at its pre-warped frequency (`to_state_space` is the same model).

A design about an operating point (`Holds::point`) holds the loop's `u_op` and `y_op`, and one with a `design::Handover` (`Holds::handover`) its fade time; without them the result holds nothing for them.

| Member | Meaning |
| --- | --- |
| `gains` | Fundamental gains Kp, Kᵢ, ω₀, and ωc, plus anti-windup tracking time T_t. |
| `harmonics` | Harmonic order h of each resonator, with gain Kᵢ/h at h·ω₀ ({1} without Harmonics). |
| `limits` | Initial limits on the command, its rate, and the sum of the resonant terms. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `fade_time` | [s] `Handover::fade_time`, on a design that took a Handover. |
| `operating_point` | The loop's input and output at the operating point, `u_op` and `y_op`, on a design about one (an `OperatingPoint` option). |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr PRResult<U, NH, Parts> as() const;
```

- `resonator(i);`: Returns the continuous law of resonator `i`: its harmonic's resonant term, and Kp on the first.

```cpp
constexpr PRGains<T> resonator(size_t i) const;
```

- `to_continuous_state_space();`: Returns the continuous-time state-space model of the law, Kp + Σ R_h(s): the resonators in parallel.

```cpp
constexpr StateSpace<2 * NH, 1, 1, T> to_continuous_state_space() const;
```

State dimension 2·NH, resonator i in states 2i and 2i + 1. A failed design is the zero system.

- `to_continuous_transfer_function();`: Returns the continuous-time transfer function of the law: closed form for one resonator, of `to_continuous_state_space` for a bank. A failed design has the numerator 0.

```cpp
constexpr TransferFunction<(2 * NH) + 1, (2 * NH) + 1, T> to_continuous_transfer_function() const;
```

- `to_state_space();`: The law as a discrete state-space block from [r; y] to u, what `design::close_loop` and the margins close on the plant.

```cpp
constexpr StateSpace<2 * NH, 2, 1, T> to_state_space() const;
```

The runtime's tick on r − y, discretized the way `PRController` does: each resonator is rebuilt at its pre-warped frequency $\omega' = (2/T_s)\tan(\omega T_s/2)$ and mapped with $s = (2/T_s)(z-1)/(z+1)$, so each digital resonance sits exactly on its ω. The limits are not part of it. A failed design is the zero system.

The result runs as `PRController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | A gain or tracking time is out of domain, a `Harmonics` order is 0, orders are duplicated or not strictly increasing, a resonant frequency reaches or exceeds the Nyquist limit `π/Ts`, a resonator coefficient overflows at `Ts`, a limit is not a box, the resonant limits do not contain 0, or a `Handover`'s `fade_time` is not finite and positive. A refused design has zero gains. |

## Algorithm

Each resonant section is

$$
R(s) = \frac{2 K_i \omega_c\, s}{s^2 + 2 \omega_c s + \omega_0^2} \quad (\omega_c > 0),\qquad
   R(s) = \frac{K_i s}{s^2 + \omega_0^2} \quad (\omega_c = 0),
$$

and a harmonic bank forms $C(s) = K_p + \sum_h R_h(s)$ with gain $K_i/h$ at $h\omega_0$. The runtime discretizes each resonator by Tustin at its pre-warped frequency $\omega' = (2/T_s)\tan(\omega T_s/2)$, so each digital resonance is exactly at its $\omega$.

## Compare with MATLAB®

Compare with MATLAB®'s transfer-function form of the non-ideal law: `s = tf('s')` and `C = Kp + 2 * Ki * wc * s / (s^2 + 2 * wc * s + w0^2)`.

## References

- "Proportional-resonant controllers and filters for grid-connected voltage-source converters" (Teodorescu, Blaabjerg, Liserre & Loh, 2006), IEE Proc. Electric Power Applications 153(5), doi:10.1049/ip-epa:20060008
- "Stationary frame current regulation of PWM inverters with zero steady-state error" (Zmood & Holmes, 2003), IEEE Trans. Power Electronics 18(3), doi:10.1109/TPEL.2003.810852
