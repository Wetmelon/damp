# StepTrain

Generates a step train, which alternates a command between two opposite levels for a set number of cycles.

Header <damp/identification/excitation/step_train.hpp>, Category Test signals

## Description

Call `step()` once per tick: it returns `+amplitude` or `-amplitude` until the cycles are complete, then 0. `step(t)` evaluates the signal at a time you give and does not move the internal time.

## Designs

| Design | What it does |
| --- | --- |
| `step_train` | Designs a step train, which alternates a command between two opposite levels for a set number of cycles. |

## Construction

- `StepTrain();`: Constructs a generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr StepTrain();
```

- `StepTrain(StepTrainResult<U> result);`: Constructs the generator from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr StepTrain(const design::StepTrainResult<U>& result);
```

- `StepTrain(StepTrainResult<T> result);`: Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr StepTrain(const design::StepTrainResult<T>& result);
```

## Object functions

- `step(t);`: Returns the step train's value at the time `t`, and does not move the internal time.

```cpp
constexpr T step(T t) const;
```

| Argument | Meaning |
| --- | --- |
| `t` | Time [s]; a negative one reads as 0. |

Returns: `+amplitude` or `-amplitude`, or 0 once the cycles are complete.

- `step();`: Returns the step train's value at the internal time, and advances that time by Ts.

```cpp
constexpr T step();
```

- `done(t);`: Returns true when the cycles are complete at the time `t` [s], t ≥ 2·cycles·hold, and for a failed design.

```cpp
constexpr bool done(T t) const;
```

- `done();`: Returns true when the cycles are complete at the internal time, and for a failed design.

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
