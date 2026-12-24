# RelayAutotuner

Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives.

Header <damp/estimation/relay_autotune.hpp>, Category Identification and adaptation

## Description

Run it in place of the loop's controller for the duration of the test. Call `step(y)` every tick and apply the command it returns. `step` returns a `RelayAutotuneOutput`: the command `.u`, the `.status`, and once the test is done, the ultimate gain `.Ku`, the ultimate period `.Tu`, and the static gain `.Ks`. The status is `Idle` before the first step, goes through `Warmup` and `Measuring`, and ends at `Done` or `Failed`. At `Done`, `.Ku` and `.Tu` are the plant's ultimate point, a `design::Ultimate` that `design::pid` tunes on: install its result with the PID's `set_gains(res)` and go back to the PID. Until you do, the relay goes on switching. At `Failed` the command is the bias. A reading that is not finite fails the test at once, so a lost sensor stops the relay. `reset()` starts the test again.

```cpp
constexpr double kTs = 0.02;
constexpr auto kTest = design::relay_test({.amplitude = 1.0, .hysteresis = 0.05}, kTs);
static constinit RelayAutotuner tuner{kTest.as<float>()}; // RelayAutotuner<float>
static constinit PIDController<float> pid{};             // no gains until the test gives them

// Each tick, y about the setpoint the test ran at (0 here): the relay until the test is done, then the PID it tuned
float control(float y) {
    if (pid.valid()) {
        return pid.step(0.0f, y);
    }
    const auto out = tuner.step(y);
    if (out.status == RelayAutotuneStatus::Done) {
        const auto res = design::pid(design::Ultimate{.Ku = out.Ku, .Tu = out.Tu}, static_cast<float>(kTs), design::LoopShape{.phase_margin = 45.0f});
        if (!pid.set_gains(res)) {
            tuner.reset(); // refused: test again
        }
    } else if (out.status == RelayAutotuneStatus::Failed) {
        tuner.reset();
    }
    return out.u;
}
```

A test about an `OperatingPoint` gives the same point to `design::pid`, whose PID then runs on absolute readings and commands (`design::relay_test`'s example, and `examples/control/relay_autotune/`).

With an asymmetric relay it also measures the static gain, `.Ks`, which `design::AMIGO` needs. A failed design does not compile when constant-evaluated. At run time its status is `Failed` from the start.

It drives a test and has no reference, so it is not a `SisoController` and does not go inside a `Cascade`.

## Designs

| Design | What it does |
| --- | --- |
| `relay_test` | Designs Åström and Hägglund's relay-feedback experiment, which finds a plant's ultimate point. |

## Construction

- `RelayAutotuner();`: Constructs a tuner with no design to run, to assign one to before its first `step()`.

```cpp
constexpr RelayAutotuner();
```

- `RelayAutotuner(result);`: Constructs the tuner from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr RelayAutotuner(const design::RelayTestResult<U>& result);
```

- `RelayAutotuner(design);`: Constructs the tuner from its design: a failed one does not compile when constant-evaluated, and at run time `status()` is Failed.

```cpp
constexpr RelayAutotuner(const design::RelayTestResult<T>& design);
```

## Object functions

- `step(y);`: Advances the test one sample, and returns the command to apply with the status and the results.

```cpp
constexpr RelayAutotuneOutput<T> step(T y);
```

| Argument | Meaning |
| --- | --- |
| `y` | Plant output measured this tick. |

Returns: The command `.u`, the status, and the measured Kᵤ, Tᵤ, and Kₛ, valid once Done.

- `reset();`: Starts the test again, all its data discarded; the status is Idle, or Failed on a failed design.

```cpp
constexpr void reset();
```

- `limits();`: Returns the box the command is clamped into.

```cpp
constexpr design::RelayLimits<T> limits() const;
```

- `set_limits(lim);`: Moves the box the command is clamped into, from the next step.

```cpp
constexpr bool set_limits(const design::RelayLimits<T>& lim);
```

Note

One context owns the test: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a box that is not one or that clips a relay level, which would no longer be the d that Kᵤ is computed from.

- `status();`: Returns the state of the test: `Idle`, `Warmup`, `Measuring`, `Done`, or `Failed`.

```cpp
constexpr RelayAutotuneStatus status() const;
```

- `Ku();`: Returns the ultimate gain Kᵤ [units of u per unit of y]; valid once Done.

```cpp
constexpr T Ku() const;
```

- `Tu();`: Returns the ultimate period Tᵤ [s]; valid once Done.

```cpp
constexpr T Tu() const;
```

- `Ks();`: Returns the static gain Kₛ [units of y per unit of u], of use with an asymmetric relay only; valid once Done.

```cpp
constexpr T Ks() const;
```

## Returned types

### `RelayAutotuneOutput`

Holds what one tick of a `RelayAutotuner` returns: the command to apply, and the result once there is one.

| Field | Type | Meaning |
| --- | --- | --- |
| `u` | `T` | Command to apply to the plant [units of u]. |
| `status` | `RelayAutotuneStatus` | State of the test. |
| `Ku` | `T` | Ultimate gain Kᵤ [units of u per unit of y]; valid once Done. |
| `Tu` | `T` | Ultimate period Tᵤ [s]; valid once Done. |
| `Ks` | `T` | Static gain Kₛ [units of y per unit of u], of use with an asymmetric relay only; valid once Done. |

### `RelayLimits`

Holds the limits a relay test takes at run time: the box its command is clamped into.

`auto l = tuner.limits(); l.actuator = …; tuner.set_limits(l);`. A design's result holds the box its runtime starts with in the same struct (`RelayTestResult::limits`).

| Field | Type | Meaning |
| --- | --- | --- |
| `actuator` | `Bounds<1, T>` | The command's box (`ActuatorLimits`; unbounded by default), which holds both relay levels. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |

## References

- "Automatic tuning of simple regulators with specifications on phase and amplitude margins" (Åström & Hägglund, 1984), Automatica 20(5). https://doi.org/10.1016/0005-1098(84)90014-1
