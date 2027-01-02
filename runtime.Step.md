# Step

Generates a single step of a command, held for a set time or until the plant's output settles.

Header <damp/identification/excitation/step.hpp>, Category Test signals

## Description

Call `step()` once per tick: it returns the level until the step ends, then 0. When the design has a `settle_rate_tol`, also call `observe(y)` each tick, after `step()`, with the plant's output. `settled()` then tells an output that settled from a step that ended at `max_hold`.

## Designs

| Design | What it does |
| --- | --- |
| `step` | Designs a single step of a command, held for a set time or until the plant's output settles. |

## Construction

- `Step();`: Constructs a generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr Step();
```

- `Step(StepResult<U> result);`: Constructs the generator from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr Step(const design::StepResult<U>& result);
```

- `Step(StepResult<T> result);`: Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr Step(const design::StepResult<T>& result);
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

- `done();`: Returns true once the step has ended, and for a failed design.

```cpp
constexpr bool done() const;
```

- `settled();`: Returns true when the output settled or a timed step ran its time; false before the end and when the step ended at `max_hold`.

```cpp
constexpr bool settled() const;
```

- `reset();`: Restarts the step from time 0, the settle detection cleared.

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
