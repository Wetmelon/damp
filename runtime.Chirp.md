# Chirp

Generates a chirp, a sine whose frequency sweeps from one value to another over a set time.

Header <damp/estimation/excitation/chirp.hpp>, Category Test signals

## Description

Call `step()` once per tick: it returns the chirp's value until the sweep is over, then 0. `step(t)` evaluates the signal at a time you give and does not move the internal time. The sweep's coefficients are computed when the generator is built, so a sample divides by nothing.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kChirp = design::chirp({.amplitude = 0.5, .f_start_hz = 1.0, .f_end_hz = 100.0, .duration_s = 10.0}, kTs);
static constinit Chirp excitation{kChirp.as<float>()}; // Chirp<float>
// each tick, until excitation.done(): u = excitation.step();
```

## Designs

| Design | What it does |
| --- | --- |
| `chirp` | Designs a chirp, a sine whose frequency sweeps from one value to another over a set time. |

## Construction

- `Chirp();`: A generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr Chirp();
```

- `Chirp(result);`: From a design result in another scalar: converts it with .as<T>() and builds from that.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr Chirp(const design::ChirpResult<U>& result);
```

- `Chirp(design);`: From its design. A failed one does not compile when constant-evaluated; at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr Chirp(const design::ChirpResult<T>& design);
```

## Object functions

- `step(t);`: Returns the chirp's value at the time `t`, and does not move the internal time.

```cpp
constexpr T step(T t) const;
```

| Argument | Meaning |
| --- | --- |
| `t` | Time [s]; a negative one reads as 0. |

Returns: The chirp's value, or 0 from duration_s on

- `step();`: Returns the chirp's value at the internal time, and advances that time by Ts.

```cpp
constexpr T step();
```

- `done(t);`: True when the sweep is over at the time `t` [s], t ≥ duration_s, and for a failed design.

```cpp
constexpr bool done(T t) const;
```

- `done();`: True when the sweep is over at the internal time, and for a failed design.

```cpp
constexpr bool done() const;
```

- `reset();`: Restarts the chirp from time 0.

```cpp
constexpr void reset();
```

- `time();`: The internal time in seconds, k·Ts after k samples (a count, not a running sum of Ts).

```cpp
constexpr T time() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |
