# design::stepped_sine

Designs a stepped sine, which runs a sine at one frequency after another from a table. Use it to measure a plant's frequency response one frequency at a time, with `begin_bin()` and `push()` of a `FrequencyResponseEstimator`. Deploy the result as `SteppedSine excitation{res.as<float>()}`, and call `step()` once per tick until `done()`.

Header <damp/estimation/excitation/stepped_sine.hpp>, Category Test signals

## Description

- `design::stepped_sine(config, Ts);`: Designs a stepped sine from its table of frequencies, its amplitude, and its cycles per frequency, at the sample period Ts.

```cpp
template<size_t NFreq, typename T = double>
constexpr SteppedSineResult<NFreq, T> design::stepped_sine(
    const SteppedSineConfig<NFreq, T>& config,
    T Ts);
```

```cpp
constexpr double kTs = 1e-3;
constexpr design::SteppedSineConfig<3> kTable{.frequencies_hz = {10.0, 20.0, 40.0}, .amplitude = 0.5, .cycles_per_freq = 30};
constexpr auto kSine = design::stepped_sine(kTable, kTs);
static constinit SteppedSine excitation{kSine.as<float>()}; // SteppedSine<3, float>
// each tick, until excitation.done(): u = excitation.step();
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `config` | `SteppedSineConfig<NFreq, T>` | Frequencies, amplitude, cycles per frequency, and start phase. |
| `Ts` | `T` | Sample period of `step()` [s], finite and positive. |

## Output arguments

Design result (`SteppedSineResult`) holding the configuration, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `config` | The configuration, as given. |
| `success` | True when status == `DesignStatus::ok`. |
| `Ts` | Sample period of `step()` [s]. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `SteppedSine`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | A frequency is not finite and positive or is not below the Nyquist frequency 1/(2·Ts), `amplitude` is negative or not finite, `cycles_per_freq` is 0, or `phase_rad` is not finite. |

## Algorithm

At each frequency $f_i$ the signal is $u(t) = A \sin(2\pi f_i t + \varphi)$, its time counted from the first sample at that frequency. The generator moves to the next frequency at the first sample with $f_i t$ at or above `cycles_per_freq`.
