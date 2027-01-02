# design::pll

Designs a phase-locked loop (PLL), which locks onto the phase and the frequency of a sine, such as a grid's voltage.

Header <damp/filters/pll.hpp>, Category PLLs and tones

## Overview

Give it the nominal frequency, and the natural frequency $\omega_n$ and the damping $\zeta$ of its phase loop. An input option says what it locks to, and so which runtime runs it: `ThreePhasePLL` on balanced phases, the default, `SinglePhasePLL` with a `SinglePhase`, and `DSOGIPLL` with a `PositiveSequence`, on an unbalanced or distorted grid.

## Example

```cpp
constexpr double kTs = 1e-4;
constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]: settles in about 0.1 s
constexpr auto   kPll = design::pll({.frequency = 50.0, .omega_n = kWn, .damping_ratio = 0.707}, kTs);
static constinit Law<kPll, float> pll; // a ThreePhasePLL on the design's constants
// each tick: const auto i_dq = clarke_park_transform(i_abc, pll.step(v_abc)); // the currents in this sample's frame
```

## Description

- `design::pll(spec, Ts, opts...);`: Designs a phase-locked loop about a nominal frequency, its PI loop filter computed from the phase loop's natural frequency and damping ratio.

```cpp
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr auto design::pll(const PLLSpec<T>& spec, T Ts, const Opts&... opts);
```

The loop settles in about 4.6/(ζ·ωn) after a phase jump or a step in frequency. ωn = 2π·10 rad/s with ζ = 0.707 settles in about 0.1 s, a usual choice on a 50 or 60 Hz grid, and 2π·30 rad/s in about 35 ms. A slower loop passes over more of the grid's harmonics, and, on a `ThreePhase` input, over the ripple at twice the line frequency that an unbalance leaves. A faster one follows a phase jump sooner.

Deploy the result as `Law<kRes, T>`, or as `PLL pll{res.as<float>()}` to retune it at run time. `step(…)` ticks at the design's `Ts`, and `step(…, Ts)` over a period you measure each time. θ̂ is a `TurnPhase`, an angle held in turns on an integer count, which the Park transforms take as it is; `theta.to_radians()` reads it in [−π, π]. A step advances θ̂ at f̂ to its sample, corrects f̂ from the sample, and returns θ̂ of that sample, the angle that turns the sample's currents into the grid's frame. `phase()` reads it again, and `phase_after(dt)` gives the phase dt later, for a command applied then.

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

### Input (pick one)

- `ThreePhase`: Locks a PLL to a balanced three-phase input, given as the phases [a, b, c].

#### On design::pll

The default, a balanced three-phase input.

Read more about ThreePhase →

- `SinglePhase`: Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis.
Read more about SinglePhase →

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

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr PLLResult<U, Input> as() const;
```

The result runs as `PLL`, `ThreePhasePLL`, `DSOGIPLL`, or `SinglePhasePLL`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `frequency`, `omega_n`, or `damping_ratio` is not finite and positive, or the pair they set oscillates at or above the Nyquist frequency; `FrequencyLimits` has an end that is not finite, a lower end that is not positive, or nothing between its ends; the nominal frequency is above the upper end, or above what the front end runs at; a `SinglePhase` has an `integrator_leak` outside [0, 1/Ts]; or a `sogi_gain` is not finite and positive. |

## Algorithm

The loop filter is a PI from the per-unit phase error $e = \sin(\theta - \hat\theta)$ to the frequency's offset $\Delta f$ about nominal, in Hz, and the phase integrates $2\pi(f + \Delta f)$. For a small phase error, $e \approx \theta - \hat\theta$, the linearized phase loop is

$$
\frac{2\pi(K_p s + K_i)}{s^2 + 2\pi K_p s + 2\pi K_i}.
$$

The gains place its poles at $z = e^{s T_s}$, $s$ the roots of $s^2 + 2\zeta\omega_n s + \omega_n^2$, on the loop as it ticks at `Ts`:

$$
K_p = \frac{1 - z_1 z_2}{2\pi T_s},\qquad K_i = \frac{(1 - z_1)(1 - z_2)}{2\pi T_s^2},
$$

per unit phase error, which tend to $2\zeta\omega_n / (2\pi)$ and $\omega_n^2 / (2\pi)$ at a small $\omega_n T_s$. The loop filter's tracking time is $T_i = K_p / K_i$, which back-calculates the integral when the frequency is at a limit.

## References

- "Grid Converters for Photovoltaic and Wind Power Systems" (Teodorescu, Liserre & Rodríguez, 2011), ch. 8: the linearized SRF-PLL and its PI tuning

## Examples

grid_sync

Grid-tied converter — the grid and filter nameplate, the PLL and current-loop designs, and the float tick the firmware deploys
