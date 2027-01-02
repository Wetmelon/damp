# Impulse

Generates an impulse, a rectangular pulse of a set height and width, then 0.

Header <damp/identification/excitation/impulse.hpp>, Category Test signals

## Description

Call `step()` once per tick: it returns the height for the design's `width_samples` ticks, then 0.

## Designs

| Design | What it does |
| --- | --- |
| `impulse` | Designs an impulse, a rectangular pulse of a set height and width, then 0. |

## Construction

- `Impulse();`: Constructs a generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr Impulse();
```

- `Impulse(ImpulseResult<U> result);`: Constructs the generator from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr Impulse(const design::ImpulseResult<U>& result);
```

- `Impulse(ImpulseResult<T> result);`: Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr Impulse(const design::ImpulseResult<T>& result);
```

## Object functions

- `step();`: Returns the next sample of the impulse, and 0 once the pulse is over.

```cpp
constexpr T step();
```

- `done();`: Returns true once the pulse is over, and for a failed design.

```cpp
constexpr bool done() const;
```

- `reset();`: Restarts the impulse from its first sample.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |
