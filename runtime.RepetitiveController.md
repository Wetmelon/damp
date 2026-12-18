# RepetitiveController

Runs a repetitive controller beside a base controller, and learns the correction that cancels a periodic error.

Header <damp/controllers/repetitive.hpp>, Category PID and single-loop control

## Description

It keeps one period of the error in a buffer. `step(e)` returns the correction to add to the base controller's command.

```cpp
constexpr double kTs = 1e-4;
static constexpr auto kRep = design::repetitive({.w0 = 2.0 * pi * 50.0}, kTs); // 50 Hz at 10 kHz
static constinit Law<kRep, float> rep;
// each tick:
const float base_u = base.step(r, y);
const float u = clamp(base_u + rep.step(r - y), lo, hi);
rep.back_calculate(u, base_u); // what the plant received, and the base's command
```

#### The buffer

`MaxPeriod` is the size of the buffer. It has to hold the design's period N and the half-width of its robustness filter. `Law<kRes, T>` of a `constexpr` design sizes it. The `::Dense` of a design made at start-up has the `MaxPeriod` its design call names. A constructor does not deduce it: name it, or take the `Law`'s. Beside the buffer, each sample costs one byte, which records how a clamp cut its command.

#### Clamping

It has no limits of its own, since it is clamped with the command it adds to. Report that clamp with `back_calculate(u_sat, u_ff)`, where `u_ff` is the base controller's command. The buffer then does not learn from a sample the actuator could not follow.

#### Handing over

While another source drives the plant (an operator, another law), call `track(u, e)` in place of `step(e)`. The buffer keeps what it learned and its place in the period.

#### A design that failed

A failed design, or one that does not fit in `MaxPeriod`, does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.

## Designs

| Design | What it does |
| --- | --- |
| `repetitive` | Designs a plug-in repetitive controller, which rejects a periodic reference or disturbance and all its harmonics with one delay loop. |
| `repetitive_binomial` | Designs a repetitive controller whose robustness filter is a zero-phase binomial filter of half-width `M`. |

## Construction

- `RepetitiveController();`: Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned.

```cpp
constexpr RepetitiveController();
```

- `RepetitiveController(result);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U, size_t P>
    requires(!damp::is_same_v<U, T>)
constexpr RepetitiveController(const design::RepetitiveResult<U, MaxQHalf, P>& result);
```

- `RepetitiveController(result);`: Runs a design of `design::repetitive` or `design::repetitive_binomial` whose period and filter fit the buffer.

```cpp
template<size_t P>
constexpr RepetitiveController(const design::RepetitiveResult<T, MaxQHalf, P>& result);
```

Any `MaxPeriod` the design named is accepted. A failed design, or one that does not fit, does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.

- `RepetitiveController(other);`: Copies a controller, with what it has learned, from another scalar or from a `Law<kRes, T>`.

```cpp
template<typename U, typename G>
    requires kHeld
constexpr RepetitiveController(const RepetitiveController<MaxPeriod, U, MaxQHalf, G>& other);
```

## Object functions

- `step(e);`: Runs one tick on the tracking error and returns the correction to add to the base controller's command.

```cpp
constexpr T step(T e);
```

| Argument | Meaning |
| --- | --- |
| `e` | The error, r − y. |

Returns: The correction; 0 on a controller that is not `valid()`

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, so that the buffer does not learn from a clamp.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

The error of a tick answers the command sent `m` ticks before it, where `m` is the phase lead, set to the plant's delay. Where a clamp cut that command off, and the error would push the next period's command further past the limit, the sample is stored without the error. An error that pulls the command back from the limit is learned as usual. Without this call, and with `Q = 1`, the buffer grows for as long as the clamp lasts.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to this correction before the clamp: the base controller's command. |

- `track(u, e);`: Takes the place of `step(e)` while another source drives the plant, and keeps what was learned in phase.

```cpp
constexpr void track(T u, T e);
```

The buffer moves on by one sample and does not learn `e`, since the correction is not acting on the plant. The first `step` after it returns the correction for its point of the period. `u` is recorded as the last command, so a `back_calculate` of it finds no clamp.

| Argument | Meaning |
| --- | --- |
| `u` | The correction applied, 0 for none. |
| `e` | The error, which is not learned. |

- `last_command();`: Returns the correction of the last `step()`, or the one the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `reset();`: Clears what was learned, and keeps the configuration.

```cpp
constexpr void reset();
```

- `config();`: Returns the configuration in force: the period, the learning gain, the filter's taps, and the phase lead.

```cpp
constexpr auto& config() const;
```

- `valid();`: Returns whether the controller runs a design.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a failed design or one that does not fit the buffer: `step()` then returns 0.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `MaxPeriod` | Size of the buffer [samples]: at least N plus the filter's half-width. |
| `T` | Scalar type (default: float). |
| `MaxQHalf` | Largest half-width of the zero-phase FIR robustness filter (0: a scalar Q). |
| `Gains` | Where the configuration lives: in the object (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it. |
