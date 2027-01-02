# Chirp

Generates a chirp, a sine whose frequency sweeps from one value to another over a set time.

Header <damp/identification/excitation/chirp.hpp>, Category Test signals

## Description

Call `step()` once per tick: it returns the chirp's value until the sweep is over, then 0. `step(t)` evaluates the signal at a time you give and does not move the internal time. The sweep's coefficients are computed when the generator is built, so a sample divides by nothing.

## Designs

| Design | What it does |
| --- | --- |
| `chirp` | Designs a chirp, a sine whose frequency sweeps from one value to another over a set time. |

## Construction

- `Chirp();`: Constructs a generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr Chirp();
```

- `Chirp(ChirpResult<U> result);`: Constructs the generator from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr Chirp(const design::ChirpResult<U>& result);
```

- `Chirp(ChirpResult<T> result);`: Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr Chirp(const design::ChirpResult<T>& result);
```

## Object functions

- `step(t);`: Returns the chirp's value at the time `t`, and does not move the internal time.

```cpp
constexpr T step(T t) const;
```

| Argument | Meaning |
| --- | --- |
| `t` | Time [s]; a negative one reads as 0. |

Returns: The chirp's value, or 0 from duration on.

- `step();`: Returns the chirp's value at the internal time, and advances that time by Ts.

```cpp
constexpr T step();
```

- `done(t);`: Returns true when the sweep is over at the time `t` [s], t ≥ duration, and for a failed design.

```cpp
constexpr bool done(T t) const;
```

- `done();`: Returns true when the sweep is over at the internal time, and for a failed design.

```cpp
constexpr bool done() const;
```

- `reset();`: Restarts the chirp from time 0.

```cpp
constexpr void reset();
```

- `time();`: Returns the internal time in seconds, k·Ts after k samples (a count, not a running sum of Ts).

```cpp
constexpr T time() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |
