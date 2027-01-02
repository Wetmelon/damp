# design::sogi_fll

Designs a second-order generalized integrator (SOGI) with a frequency loop that tunes the integrator's center frequency to the input's dominant tone.

Header <damp/filters/sogi.hpp>, Category PLLs and tones

## Overview

It gives the tone's frequency and the tone filtered, as an in-phase and quadrature pair. It needs only a starting guess, where a PLL needs a nominal frequency. Deploy the result as `Law<kRes, T>` or `SOGIFLL fll{res.as<float>()}`.

## Example

```cpp
constexpr double kTs = 1e-4;
constexpr auto kFll = design::sogi_fll({.frequency = 50.0}, kTs, design::FrequencyLimits{.lower = 45.0, .upper = 65.0});
static constinit Law<kFll, float> fll;
// each tick: fll.step(v); f = fll.frequency();
```

## Description

- `design::sogi_fll(spec, Ts, opts...);`: Designs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone from a starting guess.

```cpp
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr SOGIFLLResult<T> design::sogi_fll(const SOGIFLLSpec<T>& spec, T Ts, const Opts&... opts);
```

The frequency settles in about 4.6·α/Γ, with α the spec's `gain` and Γ its `fll_gain`: 3.3 s at the defaults. Raise Γ for a faster lock.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `SOGIFLLSpec<T>` | Starting frequency [Hz], the resonator's damping gain α, and the frequency loop's gain Γ [1/s]. |
| `Ts` | `T` | Sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `FrequencyLimits`: Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz.
Read more about FrequencyLimits →

## Output arguments

Design result (`SOGIFLLResult`) holding the spec, Ts, frequency limits, and status.

| Member | Meaning |
| --- | --- |
| `gains` | Starting frequency and both loops' gains. |
| `Ts` | Sample period [s]. |
| `limits` | Band the frequency is clamped into [Hz], as given. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr SOGIFLLResult<U> as() const;
```

The result runs as `SOGIFLL`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `frequency` or `gain` is not finite and positive, `fll_gain` is negative or not finite, or `FrequencyLimits` is not a band (an end is not finite, `.lower` is not positive, or `.lower` is not below `.upper`). Also refused are a band that lies wholly above the highest frequency the resonator is run at, and a starting `frequency` above the upper limit in force. |

## Algorithm

The frequency follows

$$
\dot\omega = -\Gamma\,\omega\,\frac{\varepsilon\, qv'}{v'^2 + qv'^2},
$$

where $\varepsilon = v - v'$ is the resonator's error and $qv'$ its quadrature output. The mean of their product vanishes at lock. The division by the tone's squared amplitude makes the lock dynamics independent of the input's level: near lock the frequency is a first-order lag of time constant $\alpha/\Gamma$, with $\alpha$ the resonator's damping gain. The resonator is the exact discrete one at the current $\omega$, stable for $\omega T_s < 2\arctan(1/\alpha)$. The upper limit is held to 90 % of that bound.

## References

- "Multiresonant Frequency-Locked Loops" (P. Rodriguez et al., 2011), IEEE TIE 58(1), https://doi.org/10.1109/TIE.2010.2042420
