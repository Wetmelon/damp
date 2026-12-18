# StepTrain

Generates a step train, which alternates a command between two opposite levels for a set number of cycles.

Header <damp/estimation/excitation/step_train.hpp>, Category Test signals

## Description

Call `step()` once per tick: it returns `+amplitude` or `-amplitude` until the cycles are complete, then 0. `step(t)` evaluates the signal at a time you give and does not move the internal time.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kTrain = design::step_train({.amplitude = 0.5, .hold_s = 0.2, .cycles = 4}, kTs);
static constinit StepTrain excitation{kTrain.as<float>()}; // StepTrain<float>
// each tick, until excitation.done(): u = excitation.step();
```

## Designs

| Design | What it does |
| --- | --- |
| `step_train` | Designs a step train, which alternates a command between two opposite levels for a set number of cycles. |

## Construction

- `StepTrain();`: A generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr StepTrain();
```

- `StepTrain(result);`: From a design result in another scalar: converts it with .as<T>() and builds from that.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr StepTrain(const design::StepTrainResult<U>& result);
```

- `StepTrain(design);`: From its design. A failed one does not compile when constant-evaluated; at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr StepTrain(const design::StepTrainResult<T>& design);
```

## Object functions

- `step(t);`: Returns the step train's value at the time `t`, and does not move the internal time.

```cpp
constexpr T step(T t) const;
```

| Argument | Meaning |
| --- | --- |
| `t` | Time [s]; a negative one reads as 0. |

Returns: `+amplitude` or `-amplitude`, or 0 once the cycles are complete

- `step();`: Returns the step train's value at the internal time, and advances that time by Ts.

```cpp
constexpr T step();
```

- `done(t);`: True when the cycles are complete at the time `t` [s], t ≥ 2·cycles·hold_s, and for a failed design.

```cpp
constexpr bool done(T t) const;
```

- `done();`: True when the cycles are complete at the internal time, and for a failed design.

```cpp
constexpr bool done() const;
```

- `reset();`: Restarts the step train from time 0.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |
