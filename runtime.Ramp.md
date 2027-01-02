# Ramp

Generates a ramp, which moves a command from 0 to a target at a constant rate and holds it there.

Header <damp/identification/excitation/ramp.hpp>, Category Test signals

## Description

Call `step()` once per tick: it returns the ramp's value, then the target. `done()` is true once the target has been held for `hold_at_end`, and `step()` goes on returning the target after that. `step(t)` evaluates the signal at a time you give and does not move the internal time.

## Designs

| Design | What it does |
| --- | --- |
| `ramp` | Designs a ramp, which moves a command from 0 to a target at a constant rate and holds it there. |

## Construction

- `Ramp();`: Constructs a generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr Ramp();
```

- `Ramp(RampResult<U> result);`: Constructs the generator from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr Ramp(const design::RampResult<U>& result);
```

- `Ramp(RampResult<T> result);`: Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr Ramp(const design::RampResult<T>& result);
```

## Object functions

- `step(t);`: Returns the ramp's value at the time `t`, and does not move the internal time.

```cpp
constexpr T step(T t) const;
```

| Argument | Meaning |
| --- | --- |
| `t` | Time [s]; a negative one reads as 0. |

Returns: The ramp's value, the target from `ramp_duration()` on.

- `step();`: Returns the ramp's value at the internal time, and advances that time by Ts.

```cpp
constexpr T step();
```

- `done(t);`: Returns true when the ramp and its hold are over at the time `t` [s], t ≥ `ramp_duration()` + `hold_at_end`, and for a failed design.

```cpp
constexpr bool done(T t) const;
```

- `done();`: Returns true when the ramp and its hold are over at the internal time, and for a failed design.

```cpp
constexpr bool done() const;
```

- `reset();`: Restarts the ramp from time 0.

```cpp
constexpr void reset();
```

- `ramp_duration();`: Returns the time the command takes to reach the target [s], |target| / rate; 0 for a failed design.

```cpp
constexpr T ramp_duration() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |
