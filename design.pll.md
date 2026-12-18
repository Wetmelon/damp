# design::pll

Designs a phase-locked loop (PLL) for grid and signal synchronization. Its loop filter is a PI from the per-unit phase error `sin(θ − θ̂)` to the frequency offset `Δf` about nominal, in Hz, and its phase integrates `2π(f + Δf)`. The design computes that PI from the linearized phase loop's natural frequency and damping ratio. Deploy the result as `Law<kRes, T>` or `PLL pll{res.as<float>()}`. The input option selects the runtime: `ThreePhasePLL`, `SinglePhasePLL`, or `DSOGIPLL`. Call `step(…)` to tick at the design's `Ts`, on the loop filter's fixed-rate coefficients, or `step(…, Ts)` to tick over a period you measure each time.

Header <damp/filters/pll.hpp>, Category PLLs and signal analysis

## Description

- `design::pll(spec, Ts, opts...);`: Designs a phase-locked loop about a nominal frequency, its PI loop filter computed from the phase loop's natural frequency and damping ratio.

```cpp
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr auto design::pll(const PLLSpec<T>& spec, T Ts, const Opts&... opts);
```

```cpp
constexpr double kTs = 1e-4;
constexpr auto kPll = design::pll({.frequency = 50.0, .bandwidth = 2.0 * damp::numbers::pi_v<double> * 10.0, .damping = 0.707}, kTs);
static constinit Law<kPll, float> pll; // a ThreePhasePLL on the design's constants
// each tick: pll.step(v_abc); theta = pll.phase();
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `PLLSpec<T>` | Nominal frequency [Hz], phase-loop natural frequency ωn [rad/s], and damping ratio ζ. |
| `Ts` | `T` | Sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `FrequencyLimits`: Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz.

#### On design::pll

The loop filter's output is clamped so that the frequency stays in them. Its integral holds against that clamp, back-calculated with the tracking time Tᵢ = Kp/Kᵢ. Without this option the limits are half the nominal frequency either side of it, 25 to 75 Hz about 50 Hz. The upper end is held to the highest frequency the input's front end runs at: 90 % of a quadrature generator's stability bound, or half the sample rate on a `ThreePhase` input.

Read more about FrequencyLimits →

### Inputpick one

- `SinglePhase`: Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis.
Read more about SinglePhase →

- `ThreePhase`: Locks a PLL to a balanced three-phase input, given as the phases [a, b, c].

#### On design::pll

The default, a balanced three-phase input.

Read more about ThreePhase →

- `PositiveSequence`: Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input.
Read more about PositiveSequence →

## Output arguments

Design result (`PLLResult`) holding the spec, Ts, frequency limits, PI loop filter, and input configuration.

| Member | Meaning |
| --- | --- |
| `gains` | Nominal frequency f, natural frequency ωn, and damping ζ. |
| `Ts` | Design sample period [s]. |
| `limits` | Band the frequency is clamped into [Hz], as given. |
| `loop_filter` | PI loop filter: Kp, Kᵢ, its tracking time Kp/Kᵢ, and its limits on Δf [Hz], the band less the nominal frequency. |
| `input` | What it locks to, with its front end's settings. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `DSOGIPLL`, `SinglePhasePLL`, `ThreePhasePLL`, or `PLL`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `frequency`, `bandwidth`, or `damping` is not finite and positive; `FrequencyLimits` has an end that is not finite, a lower end that is not positive, or nothing between its ends; the nominal frequency is above the upper end, or above what the front end runs at; a `SinglePhase` has an `integrator_leak` outside [0, 1/Ts]; or a `sogi_gain` is not finite and positive. |

## Algorithm

For a small phase error, e ≈ θ − θ̂, the linearized phase loop is

$$
\frac{2\pi(K_p s + K_i)}{s^2 + 2\pi K_p s + 2\pi K_i}.
$$

The gains $K_p = 2\zeta\omega_n / (2\pi)$ and $K_i = \omega_n^2 / (2\pi)$, per unit phase error, give it the characteristic polynomial $s^2 + 2\zeta\omega_n s + \omega_n^2$. This is a continuous-time design, which holds while $\omega_n T_s$ is small. The loop filter's tracking time is $T_i = K_p / K_i$, which back-calculates the integral when the frequency is at a limit.

## References

- "Grid Converters for Photovoltaic and Wind Power Systems" (Teodorescu, Liserre & Rodríguez, 2011), ch. 8: the linearized SRF-PLL and its PI tuning
