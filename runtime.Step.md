# Step

Generates a single step of a command, held for a set time or until the plant's output settles.

Header <damp/estimation/excitation/step.hpp>, Category Test signals

## Description

Call `step()` once per tick: it returns the level until the step ends, then 0. When the design has a `settle_rate_tol`, also call `observe(y)` each tick, after `step()`, with the plant's output. `settled()` then tells an output that settled from a step that ended at `max_hold_s`.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kStep = design::step({.amplitude = 2.0, .min_hold_s = 0.1, .max_hold_s = 5.0, .settle_rate_tol = 0.01}, kTs);
static constinit Step excitation{kStep.as<float>()}; // Step<float>
// each tick, until excitation.done(): u = excitation.step(); excitation.observe(y);
```

## Designs

| Design | What it does |
| --- | --- |
| `step` | Designs a single step of a command, held for a set time or until the plant's output settles. |

## Construction

- `Step();`: A generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr Step();
```

- `Step(result);`: From a design result in another scalar: converts it with .as<T>() and builds from that.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr Step(const design::StepResult<U>& result);
```

- `Step(design);`: From its design. A failed one does not compile when constant-evaluated; at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr Step(const design::StepResult<T>& design);
```

## Object functions

- `step();`: Returns the step's level and advances the internal time by Ts; returns 0 once `done()`.

```cpp
constexpr T step();
```

- `observe(y);`: Gives the plant's output to the settle detection, which may end the step.

```cpp
constexpr void observe(T y);
```

Call it once per tick, after `step()`. The rate needs two outputs, so the first call only stores one. It does nothing on a timed step (`settle_rate_tol` 0).

| Argument | Meaning |
| --- | --- |
| `y` | Plant output measured this tick. |

- `done();`: True once the step has ended, and for a failed design.

```cpp
constexpr bool done() const;
```

- `settled();`: True when the output settled or a timed step ran its time; false before the end and when the step ended at `max_hold_s`.

```cpp
constexpr bool settled() const;
```

- `reset();`: Restarts the step from time 0, the settle detection cleared.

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
