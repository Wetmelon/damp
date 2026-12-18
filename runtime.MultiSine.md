# MultiSine

Generates a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose.

Header <damp/estimation/excitation/multi_sine.hpp>, Category Test signals

## Description

Call `step()` once per tick. The signal does not end, so `done()` is false and you decide when to stop. `step(t)` evaluates the signal at a time you give and does not move the internal time. Prefer `step()` on a long run: it keeps each tone's phase within one turn, where the argument of `step(t)` grows with the time.

```cpp
constexpr double kTs = 1e-3;
constexpr design::MultiSineConfig<2> kTones{.tones = {{{.amplitude = 1.0, .freq_hz = 10.0}, {.amplitude = 0.5, .freq_hz = 20.0}}}};
constexpr auto kSines = design::multi_sine(kTones, kTs);
static constinit MultiSine excitation{kSines.as<float>()}; // MultiSine<2, float>
// each tick: u = excitation.step();
```

## Designs

| Design | What it does |
| --- | --- |
| `multi_sine` | Designs a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose. |
| `schroeder_multi_sine` | Designs a multi-sine whose phases follow Schroeder's rule, which keeps the peak of the sum low. |

## Construction

- `MultiSine();`: A generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr MultiSine();
```

- `MultiSine(result);`: From a design result in another scalar: converts it with .as<T>() and builds from that.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr MultiSine(const design::MultiSineResult<NTones, U>& result);
```

- `MultiSine(design);`: From its design. A failed one does not compile when constant-evaluated; at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr MultiSine(const design::MultiSineResult<NTones, T>& design);
```

## Object functions

- `step(t);`: Returns the sum of the tones at the time `t`, and does not move the internal time.

```cpp
constexpr T step(T t) const;
```

| Argument | Meaning |
| --- | --- |
| `t` | Time [s]; a negative one reads as 0. |

- `step();`: Returns the sum of the tones at the internal time, and advances that time by Ts.

```cpp
constexpr T step();
```

- `done(t);`: False at any time `t`, since the signal does not end; true for a failed design.

```cpp
constexpr bool done(T t) const;
```

- `done();`: False, since the signal does not end; true for a failed design.

```cpp
constexpr bool done() const;
```

- `reset();`: Restarts every tone from its phase at time 0.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NTones` | Number of tones. |
| `T` | Scalar type (float for embedded deployment). |
