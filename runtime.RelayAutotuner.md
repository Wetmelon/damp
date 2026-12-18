# RelayAutotuner

Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives.

Header <damp/estimation/relay_autotune.hpp>, Category Identification

## Description

Run it in place of the loop's controller for the duration of the test. Call `step(y)` every tick and apply the `.u` it returns. Its `.status` goes from `Warmup` to `Measuring`, then to `Done` or `Failed`. At `Done`, `.Ku` and `.Tu` are the plant's ultimate point, a `design::Ultimate` that `design::pid` tunes on. Then go back to the controller: until you do, the relay goes on switching. At `Failed` the command is the bias. A reading that is not finite fails the test at once, so a lost sensor stops the relay. `reset()` starts the test again.

```cpp
constexpr double kTs = 0.02;
constexpr auto kTest = design::relay_test({.amplitude = 1.0, .hysteresis = 0.05}, kTs);
static constinit RelayAutotuner tuner{kTest.as<float>()}; // RelayAutotuner<float>
// each tick: const auto out = tuner.step(y); u = out.u;
// once out.status == RelayAutotuneStatus::Done:
const auto res = design::pid(design::Ultimate{.Ku = out.Ku, .Tu = out.Tu}, static_cast<float>(kTs), design::LoopShape{.phase_margin = 45.0f});
```

With an asymmetric relay it also measures the static gain, `.Ks`, which `design::AMIGO` needs. A failed design does not compile when constant-evaluated. At run time its status is `Failed` from the start.

It drives a test and has no reference, so it is not a `SisoController` and does not go inside a `Cascade`.

## Designs

| Design | What it does |
| --- | --- |
| `relay_test` | Designs Åström and Hägglund's relay-feedback experiment, which finds a plant's ultimate point. |

## Construction

- `RelayAutotuner();`: A tuner with no design to run, to assign one to before its first `step()`.

```cpp
constexpr RelayAutotuner();
```

- `RelayAutotuner(result);`: From a design result in another scalar: converts it with .as<T>() and builds from that.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr RelayAutotuner(const design::RelayTestResult<U>& result);
```

- `RelayAutotuner(design);`: From its design. A failed one does not compile when constant-evaluated; at run time `status()` is Failed.

```cpp
constexpr RelayAutotuner(const design::RelayTestResult<T>& design);
```

## Object functions

- `reset();`: Starts the test again, all its data discarded; the status is Idle, or Failed on a failed design.

```cpp
constexpr void reset();
```

- `step(y);`: Advances the test one sample, and returns the command to apply with the status and the results.

```cpp
constexpr RelayAutotuneOutput<T> step(T y);
```

| Argument | Meaning |
| --- | --- |
| `y` | Plant output measured this tick. |

Returns: The command `.u`, the status, and the measured Kᵤ, Tᵤ, and Kₛ, valid once Done

- `limits();`: The box the command is clamped into.

```cpp
constexpr design::RelayLimits<T> limits() const;
```

- `set_limits(lim);`: Moves the box the command is clamped into, from the next step.

```cpp
constexpr bool set_limits(const design::RelayLimits<T>& lim);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a box that is not one or that clips a relay level, which would no longer be the d that Kᵤ is computed from

- `status();`: The state of the test.

```cpp
constexpr RelayAutotuneStatus status() const;
```

- `Ku();`: The ultimate gain Kᵤ [units of u per unit of y]; valid once Done.

```cpp
constexpr T Ku() const;
```

- `Tu();`: The ultimate period Tᵤ [s]; valid once Done.

```cpp
constexpr T Tu() const;
```

- `Ks();`: The static gain Kₛ [units of y per unit of u], of use with an asymmetric relay only; valid once Done.

```cpp
constexpr T Ks() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |

## References

- "Automatic tuning of simple regulators with specifications on phase and amplitude margins" (Åström & Hägglund, 1984), Automatica 20(5). https://doi.org/10.1016/0005-1098(84)90014-1
