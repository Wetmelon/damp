# SOGIFLL

Runs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone.

Header <damp/filters/sogi.hpp>, Category PLLs and signal analysis

## Description

Call `step(v)` once per sample. It returns the tone's frequency `f̂` [Hz], and `in_phase()`, `quadrature()`, `amplitude()`, and `phase()` give the tone itself. A sample that is not finite is refused (`last_status()`), and the resonator and `f̂` hold. The loop needs a starting frequency, not the tone's own.

```cpp
constexpr double kTs = 1e-4;
constexpr auto kFll = design::sogi_fll({.frequency = 50.0}, kTs, design::FrequencyLimits{.lower = 45.0, .upper = 65.0});
static constinit Law<kFll, float> fll;
// each tick: f = fll.step(v); a = fll.amplitude();
```

Use it to lock to the line frequency of a single-phase grid as it drifts, or to follow a structure's vibration mode as temperature or payload moves it, and retune a notch from it. For a frequency you know, a `Goertzel` measures the amplitude and the phase at it.

`gains()` and `set_gains(spec)` read and retune the loop. `limits()` and `set_limits(lim)` read and move the band `f̂` is clamped into.

## Designs

| Design | What it does |
| --- | --- |
| `sogi_fll` | Designs a second-order generalized integrator (SOGI) with a frequency loop that tunes the integrator's center frequency to the input's dominant tone. |

## Construction

- `SOGIFLL();`: A tracker with no design to run: not `valid()` until it is assigned one.

```cpp
constexpr SOGIFLL();
```

- `SOGIFLL(result);`: From a design result in another scalar: converts it with .as<T>() and builds from that.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr SOGIFLL(const design::SOGIFLLResult<U>& result);
```

- `SOGIFLL(design);`: From its design, at its starting frequency clamped into the band. A failed design does not compile when constant-evaluated.

```cpp
constexpr SOGIFLL(const design::SOGIFLLResult<T>& design);
```

## Object functions

- `gains();`: The starting frequency and both loops' gains in force.

```cpp
constexpr design::SOGIFLLSpec<T> gains() const;
```

- `sample_time();`: [s] The period the design was made for.

```cpp
constexpr T sample_time() const;
```

- `set_gains(spec);`: Retunes both loops, the resonator and f̂ kept.

```cpp
constexpr bool set_gains(const design::SOGIFLLSpec<T>& spec);
```

The band's upper end moves with the stability bound of the new gain k, and f̂ is clamped into the band. A new starting frequency is the one the next `reset()` starts from.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, on a tracker that is not `valid()` or for a spec `design::sogi_fll` would refuse

- `set_gains(result);`: Installs another design, in any scalar: the starting frequency and both loops' gains.

```cpp
template<typename U>
    requires kHeld
constexpr bool set_gains(const design::SOGIFLLResult<U>& result);
```

The resonator, the tracked frequency, and the band stay. It starts a runtime that is not `valid()`, as one built from the design.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a failed design, one for another `sample_time()`, one that does not fit the band in force, or one this scalar cannot hold

- `limits();`: The band f̂ is clamped into [Hz], as given: its upper end is held to the stability bound besides.

```cpp
constexpr design::FrequencyLimits<T> limits() const;
```

- `set_limits(lim);`: Moves the band; f̂ is clamped into it at once.

```cpp
constexpr bool set_limits(const design::FrequencyLimits<T>& lim);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, on a tracker that is not `valid()`, for a band that is not one, or one that leaves the starting frequency above it

- `step(in);`: Advances the resonator and the frequency one sample, and returns the locked frequency f̂ [Hz].

```cpp
constexpr T step(T in);
```

A sample that is not finite, or any on a tracker that is not `valid()`, is refused (`last_status()`) and nothing changes.

| Argument | Meaning |
| --- | --- |
| `in` | Input sample. |

- `frequency();`: The locked frequency f̂ [Hz].

```cpp
constexpr T frequency() const;
```

- `in_phase();`: In-phase output v′: the input band-passed about the locked frequency.

```cpp
constexpr T in_phase() const;
```

- `quadrature();`: Quadrature output qv′, 90° behind the in-phase one.

```cpp
constexpr T quadrature() const;
```

- `amplitude();`: Estimated amplitude of the tone, √(v′² + qv′²) [units of the input].

```cpp
constexpr T amplitude() const;
```

- `phase();`: Estimated phase of the tone [rad], from −π to π: 0 at the peak of the in-phase output.

```cpp
constexpr T phase() const;
```

- `valid();`: False when it was built from a failed design (or default-constructed): every sample is refused.

```cpp
constexpr bool valid() const;
```

- `last_status();`: What the last step did with its sample: taken, or refused and everything held.

```cpp
constexpr UpdateStatus last_status() const;
```

- `reset();`: Clears the resonator and the last status, and restarts at the design's frequency.

```cpp
constexpr void reset();
```

- `reset(frequency);`: Clears the resonator and the last status, and restarts at `frequency` [Hz], clamped into the band.

```cpp
constexpr void reset(T frequency);
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |
| `Gains` | Where the gains and the band live: void, the default, for members, or the constants of a `constexpr` design's Law<kRes, T> (`detail::ConstantGainSet`). |

## Algorithm

Each tick steps the exact discrete resonator of `SOGI` at the current frequency, then the frequency by forward Euler, $\dot\omega = -\Gamma\,\omega\,\varepsilon\,qv' / (v'^2 + qv'^2)$ with $\varepsilon = v - v'$. `design::sogi_fll` gives the method.

## References

- "Multiresonant Frequency-Locked Loops" (P. Rodriguez et al., 2011), IEEE TIE 58(1), https://doi.org/10.1109/TIE.2010.2042420
