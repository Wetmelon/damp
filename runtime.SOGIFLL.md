# SOGIFLL

Runs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone.

Header <damp/filters/sogi.hpp>, Category PLLs and tones

## Description

Call `step(v)` once per sample. It returns the tone's frequency `f̂` [Hz], and `in_phase()`, `quadrature()`, `amplitude()`, and `phase()` give the tone itself. A sample that is not finite is refused (`last_status()`), and the resonator and `f̂` hold. The loop needs a starting frequency, not the tone's own.

```cpp
constexpr double kTs = 1e-4;
constexpr auto kFll = design::sogi_fll({.frequency = 50.0}, kTs, design::FrequencyLimits{.lower = 45.0, .upper = 65.0});
static constinit Law<kFll, float> fll;
// each tick: f = fll.step(v); a = fll.amplitude();
```

Use it to lock to the line frequency of a single-phase grid as it drifts, or to follow a structure's vibration mode as temperature or payload moves it, and retune a notch from it. For a frequency you know, a `Goertzel` measures the amplitude and the phase at it.

`gains()` and `set_gains(spec)` read and retune the loop. `frequency_limits()` and `set_limits(opts...)` read and move the band `f̂` is clamped into. Call them between ticks, from the context that runs them (Guide: Who owns a law).

## Designs

| Design | What it does |
| --- | --- |
| `sogi_fll` | Designs a second-order generalized integrator (SOGI) with a frequency loop that tunes the integrator's center frequency to the input's dominant tone. |

## Construction

- `SOGIFLL();`: Constructs a tracker with no design to run: it is not `valid()` until it is assigned one.

```cpp
constexpr SOGIFLL();
```

- `SOGIFLL(SOGIFLLResult<U> result);`: Constructs the tracker from a design in another scalar, converted with `as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr SOGIFLL(const design::SOGIFLLResult<U>& result);
```

- `SOGIFLL(SOGIFLLResult<T> result);`: Constructs the tracker from its design, at its starting frequency clamped into the band. A failed design does not compile when constant-evaluated.

```cpp
constexpr SOGIFLL(const design::SOGIFLLResult<T>& result);
```

## Object functions

- `step(in);`: Advances the resonator and the frequency one sample, and returns the locked frequency f̂ [Hz].

```cpp
constexpr T step(T in);
```

A sample that is not finite, or any on a tracker that is not `valid()`, is refused (`last_status()`) and nothing changes.

| Argument | Meaning |
| --- | --- |
| `in` | Input sample. |

- `reset();`: Clears the resonator and the last status, and restarts at the design's frequency.

```cpp
constexpr void reset();
```

- `reset(frequency);`: Clears the resonator and the last status, and restarts at `frequency` [Hz], clamped into the band.

```cpp
constexpr bool reset(T frequency);
```

Returns: True when it restarted. False, with nothing changed, for a frequency that is not finite.

- `gains();`: Returns the starting frequency and both loops' gains in force.

```cpp
constexpr design::SOGIFLLSpec<T> gains() const;
```

- `sample_time();`: Returns the period the design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `set_gains(spec);`: Retunes both loops, the resonator and f̂ kept.

```cpp
constexpr bool set_gains(const design::SOGIFLLSpec<T>& spec);
```

The band's upper end moves with the stability bound of the new gain α, and f̂ is clamped into the band. A new starting frequency is the one the next `reset()` starts from.

Returns: True when it is set. False, with nothing changed, on a tracker that is not `valid()` or for a spec `design::sogi_fll` would refuse.

- `set_gains(result);`: Installs another design, in any scalar: the starting frequency and both loops' gains.

```cpp
template<typename U>
constexpr bool set_gains(const design::SOGIFLLResult<U>& result);
```

The resonator, the tracked frequency, and the band stay. It starts a runtime that is not `valid()`, as one built from the design.

Returns: True when it is installed. False, with nothing changed, for a failed design, one for another `sample_time()`, one that does not fit the band in force, or one this scalar cannot hold.

- `frequency_limits();`: Returns the band f̂ is clamped into [Hz], as given: its upper end is also held to the stability bound.

```cpp
constexpr design::FrequencyLimits<T> frequency_limits() const;
```

- `set_limits(opts...);`: Moves the band f̂ is clamped into, at once.

```cpp
template<typename... Opts>
    requires(kHeld && sizeof...(Opts) > 0)
constexpr bool set_limits(const Opts&... opts);
```

It takes `FrequencyLimits`, as the design does.

| Argument | Meaning |
| --- | --- |
| `opts` | The new band. |

Returns: True when it is moved. False, with nothing changed, on a tracker that is not `valid()`, for a band that is not one, or for one that leaves the starting frequency above it.

- `frequency();`: Returns the locked frequency f̂ [Hz].

```cpp
constexpr T frequency() const;
```

- `in_phase();`: Returns the in-phase output v′: the input band-passed about the locked frequency.

```cpp
constexpr T in_phase() const;
```

- `quadrature();`: Returns the quadrature output qv′, 90° behind the in-phase one.

```cpp
constexpr T quadrature() const;
```

- `amplitude();`: Returns the tone's amplitude estimate, √(v′² + qv′²), in the input's units.

```cpp
constexpr T amplitude() const;
```

- `phase();`: Returns the tone's phase estimate [rad], from −π to π: 0 at the peak of the in-phase output.

```cpp
constexpr T phase() const;
```

- `valid();`: Returns false when it was built from a failed design, or default-constructed: every sample is then refused.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns what the last step did with its sample: taken, or refused and everything held.

```cpp
constexpr UpdateStatus last_status() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Gains` | Where the gains and the band live: void, the default, for members, or the constants of a `constexpr` design's Law<kRes, T>. |

## Algorithm

Each tick steps the exact discrete resonator of `SOGI` at the current frequency, then the frequency by forward Euler, $\dot\omega = -\Gamma\,\omega\,\varepsilon\,qv' / (v'^2 + qv'^2)$ with $\varepsilon = v - v'$. `design::sogi_fll` gives the method.

## References

- "Multiresonant Frequency-Locked Loops" (P. Rodriguez et al., 2011), IEEE TIE 58(1), https://doi.org/10.1109/TIE.2010.2042420
