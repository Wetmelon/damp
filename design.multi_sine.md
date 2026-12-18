# design::multi_sine

Designs a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose. Use it to excite a plant at several frequencies at once: the parallel bank of a `FrequencyResponseEstimator` then measures the response at all of them in one block. Deploy the result as `MultiSine excitation{res.as<float>()}`, and call `step()` once per tick. The signal does not end.

Header <damp/estimation/excitation/multi_sine.hpp>, Category Test signals

## Description

- `design::multi_sine(config, Ts);`: Designs a multi-sine from its table of tones, at the sample period Ts.

```cpp
template<size_t NTones, typename T = double>
constexpr MultiSineResult<NTones, T> design::multi_sine(
    const MultiSineConfig<NTones, T>& config,
    T Ts = T{0});
```

```cpp
constexpr double kTs = 1e-3;
constexpr design::MultiSineConfig<2> kTones{.tones = {{{.amplitude = 1.0, .freq_hz = 10.0}, {.amplitude = 0.5, .freq_hz = 20.0}}}};
constexpr auto kSines = design::multi_sine(kTones, kTs);
static constinit MultiSine excitation{kSines.as<float>()}; // MultiSine<2, float>
// each tick: u = excitation.step();
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `config` | `MultiSineConfig<NTones, T>` | The tones. |
| `Ts` | `T` | Sample period of `step()` [s], finite and ≥ 0. At 0 (the default) `step()` does not advance: evaluate the signal with `step(t)`. |

## Output arguments

Design result (`MultiSineResult`) holding the configuration, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `config` | The configuration, as given. |
| `success` | True when status == `DesignStatus::ok`. |
| `Ts` | Sample period of `step()` [s]; 0 is for step(t) alone. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `MultiSine`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is negative or not finite. |
| `invalid_parameter` | A tone's amplitude or frequency is negative or not finite, a phase is not finite, no tone has an amplitude above 0, or, when `Ts` is above 0, a frequency is not below the Nyquist frequency 1/(2·Ts). |

## Algorithm

The signal is

$$
u(t) = \sum_i A_i \sin(2\pi f_i t + \varphi_i).
$$
