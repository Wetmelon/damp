# Impulse

Generates an impulse, a rectangular pulse of a set height and width, then 0.

Header <damp/estimation/excitation/impulse.hpp>, Category Test signals

## Description

Call `step()` once per tick: it returns the height for the design's `width_samples` ticks, then 0.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kPulse = design::impulse({.amplitude = 2.0, .width_s = 3e-3}, kTs);
static constinit Impulse excitation{kPulse.as<float>()}; // Impulse<float>
// each tick: u = excitation.step();
```

## Designs

| Design | What it does |
| --- | --- |
| `impulse` | Designs an impulse, a rectangular pulse of a set height and width, then 0. |

## Construction

- `Impulse();`: A generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr Impulse();
```

- `Impulse(design);`: From its design. A failed one does not compile when constant-evaluated; at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr Impulse(const design::ImpulseResult<T>& design);
```

## Object functions

- `step();`: Returns the next sample of the impulse, and 0 once the pulse is over.

```cpp
constexpr T step();
```

- `done();`: True once the pulse is over, and for a failed design.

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
