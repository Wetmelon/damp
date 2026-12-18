# design::pr

Designs a proportional-resonant (PR) controller, the AC counterpart of a PI. It has a proportional term and a resonant term. With $\omega_c = 0$ the resonant term's gain is infinite at $\omega_0$, so a sinusoidal reference or disturbance at that frequency leaves no steady-state error. With a `design::Harmonics` option the controller is a bank, with one resonant term per listed harmonic of $\omega_0$. Deploy as `Law<kRes, T>` or construct a `PRController` from the result.

Header <damp/controllers/pr.hpp>, Category PID and single-loop control

## Description

- `design::pr(spec, Ts, opts...);`: Designs a proportional-resonant controller from its gains and resonant frequency, deployed at Ts.

```cpp
template<typename T = double, typename... Opts>
constexpr PRResult<T, detail::pr_resonators<Opts...>> design::pr(
    const PRSpec<T>& spec,
    T Ts,
    const Opts&... opts);
```

Give all four numbers of the spec. The scalar type follows `Ts`, so a braced spec needs no template argument: `design::pr({.Kp = 1.0, .Ki = 200.0, .w0 = w, .wc = 10.0}, kTs)`. The ideal PR, $\omega_c = 0$, has its infinite gain only at $\omega_0$ and is fragile to a drift in the grid's frequency. In practice, prefer a non-ideal PR with a few rad/s of $\omega_c$.

```cpp
constexpr double kTs = 1e-4;
// 50 Hz grid current controller at 10 kHz, clamped to the bus, unwinding over 2 ms
constexpr auto kCurrent = design::pr({.Kp = 1.0, .Ki = 200.0, .w0 = 2.0 * pi * 50.0, .wc = 10.0}, kTs,
                                     design::ActuatorLimits{.lower = {-400.0}, .upper = {400.0}},
                                     design::AntiWindup{.tracking_time = 2e-3});
// Fundamental plus 5th and 7th line harmonics, Kᵢ/h at h·ω₀
constexpr auto kBank = design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = 2.0 * pi * 50.0, .wc = 5.0}, kTs,
                                  design::Harmonics{{1, 5, 7}});
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `PRSpec<T>` | Proportional gain Kp, resonant gain Kᵢ, resonant frequency ω₀, and bandwidth ωc. |
| `Ts` | `T` | Controller sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::pr

Clamps the command `step()` returns, and the resonators hold against that clamp.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, per input, in the input's units per second.

#### On design::pr

Limits the command's rate, and the resonators hold against that clamp too.

Read more about ActuatorRateLimits →

### More

- `AntiWindup`: Sets how fast a PID's integral term or a PR's resonant terms unwind after a clamp, and bounds them.

#### On design::pr

Acts on the resonant terms. Its tracking time is `PRGains::tracking_time`, which `set_gains()` retunes, and its `.limits` clamp the resonant terms' sum (`PRLimits::resonant`). Those limits must contain 0, because a resonant term has no constant part. A bound the oscillation reaches clips it, so set it beyond the amplitude the law needs in steady state: it guards against the resonators winding up in an open loop or a fault.

Read more about AntiWindup →

- `Harmonics`: Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}`.

#### On design::pr

Gives one resonator per listed order (`PRResult::harmonics`), and the spec's gains are the fundamental's.

Read more about Harmonics →

## Output arguments

Design result (`PRResult`) holding the gains (with the `AntiWindup`'s tracking time, or 0 without one), harmonic orders, initial limits, and sample period Ts.

| Member | Meaning |
| --- | --- |
| `gains` | Fundamental gains Kp, Kᵢ, ω₀, and ωc, plus anti-windup tracking time T_t. |
| `harmonics` | Harmonic order h of each resonator, with gain Kᵢ/h at h·ω₀ ({1} without Harmonics). |
| `limits` | Initial limits on the command, its rate, and the sum of the resonant terms. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `PRController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | A gain or tracking time is out of domain, a `Harmonics` order is 0, orders are duplicated or not strictly increasing, a resonant frequency reaches or exceeds the Nyquist limit `π/Ts`, a resonator coefficient overflows at `Ts`, a limit is not a box, or the resonant limits do not contain 0. A refused design has zero gains. |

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

- R. Teodorescu et al., "Proportional-resonant controllers and filters for grid-connected voltage-source converters," IEE Proc. Electr. Power Appl., 2006. DOI: 10.1049/ip-epa:20060008
- D. N. Zmood and D. G. Holmes, "Stationary frame current regulation of PWM inverters with zero steady-state error," IEEE Trans. Power Electron., 2003. DOI: 10.1109/TPEL.2003.810852
