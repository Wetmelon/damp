# SmithPredictor

Runs a Smith predictor: a primary controller on the plant's output with the dead time taken out of the feedback.

Header <damp/controllers/smith_predictor.hpp>, Category Single-loop control

## Description

It runs the design's first-order model twice on the commands, without the delay (ŷ) and with it (ŷ_d). The primary controller ticks on y + ŷ − ŷ_d, the measurement as it would be without the dead time.

```cpp
constexpr double kTs = 0.1;
constexpr auto kRes = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 5.0}, kTs, design::InputDelay<20>{2.0});
static constinit SmithPredictor smith{kRes.as<float>()};
// each tick:
float u = smith.step(r, y);
```

#### The primary

`SmithPredictor smith{res}` runs the design's PID as a `PIController`, and refuses one with a derivative. For a full PID, name the primary or use `Law<kRes, T>`, whose primary has the terms the design needs. `SmithPredictor smith{primary, res}` runs any other SISO law, such as an ADRC, on the design's model, and the design's own PID is not used.

The predictor's command is its primary's, so the limits are the primary's: `actuator_limits()`, the other getters, and `set_limits()` forward to it. The gains are retuned through it too, `smith.primary().set_gains(g)`. The models run on the clamped command.

#### About an operating point

A design with an `OperatingPoint` runs about it, its primary's: r, y, the command, the limits, and the models' outputs are absolute, and the models and the commands in flight are held less the point inside. `set_operating_point(op)` moves it, and `reset()` leaves the models at rest there.

#### Handing over

While another source drives the plant (an operator, another law), call `track(u, r, y)` in place of `step(r, y)`. Both models run on u, and the primary tracks u at the prediction the next `step` forms.

#### A design that failed

A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.

## Designs

| Design | What it does |
| --- | --- |
| `smith_predictor` | Designs a Smith predictor, the dead-time compensator for a single loop whose delay spans many samples. |

## Construction

- `SmithPredictor();`: Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned.

```cpp
constexpr SmithPredictor();
```

- `SmithPredictor(SmithPredictorResult<U, M, Parts> result);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U, size_t M, Holds Parts>
    requires(!damp::is_same_v<U, T>) && (M <= N) && damp::constructible_from<Primary, const design::PIDResult<T, Parts>&>
constexpr SmithPredictor(const design::SmithPredictorResult<U, M, Parts>& result);
```

- `SmithPredictor(SmithPredictorResult<T, M, Parts> result);`: Runs a design of `design::smith_predictor`, its PID as the primary.

```cpp
template<size_t M, Holds Parts>
    requires(M <= N) && damp::constructible_from<Primary, const design::PIDResult<T, Parts>&>
constexpr SmithPredictor(const design::SmithPredictorResult<T, M, Parts>& result);
```

The primary has to be a PID type, and one of fewer terms refuses a design that needs more. A design of fewer delay states than `N` fits. A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.

- `SmithPredictor(primary, model);`: Runs a primary controller of your own on a design's model.

```cpp
template<size_t M, Holds Parts>
    requires(M <= N)
constexpr SmithPredictor(const Primary& primary,
                         const design::SmithPredictorResult<T, M, Parts>& model);
```

The models run about the primary's operating point, where it has one. A design about a point needs a primary about one, a PID designed with it: the point would be lost on another.

| Argument | Meaning |
| --- | --- |
| `primary` | The primary controller, any SISO law. The design's PID is not used. |
| `model` | The design whose model, delay, and sample period the predictor runs on. |

- `SmithPredictor(other);`: Copies a predictor, with its live state, from another scalar or from a `Law<kRes, T>`.

```cpp
template<typename U, typename PrimaryU, typename G>
constexpr SmithPredictor(const SmithPredictor<N, U, PrimaryU, G>& other);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(r, y)` | One tick: the primary on y + ŷ − ŷ_d, then both models on its command. |
| `track(u, r, y)` | In place of `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the law clamped the command: the models and the primary take it. |
| `actuator_limits()``actuator_rate_limits()``integral_limits()``disturbance_limits()``state_limits()` | The primary's limits, those it has. |
| `set_limits(opts...)` | Changes the primary's limits given, and keeps the others. |
| `operating_point()``set_operating_point(op)` | The point the predictor works about, its primary's, on a design about one; moves it at run time. |
| `primary()` | The primary controller. |
| `model_output()``delayed_model_output()` | ŷ, the model's output without the delay; ŷ_d, with it. |
| `last_command()``sample_time()` | The last command; the primary's sample period. |
| `saturated()` | The primary's, on one that has it: whether the last command is at a limit. |
| `valid()``reset()` | Whether the design and the primary run; clears the models (at rest at the point, about one), the commands, and the primary. |

- `step(r, y);`: Runs one tick and returns the command.

```cpp
constexpr T step(T r, T y);
```

The primary runs on `y + ŷ − ŷ_d`, then both models step on its command.

| Argument | Meaning |
| --- | --- |
| `r` | Reference. |
| `y` | Measurement of the plant, with its dead time. |

Returns: The command u; 0 on a predictor that is not `valid()`.

- `track(u, r, y);`: Takes the place of `step(r, y)` while another source drives the plant, so that the next command starts from `u`.

```cpp
constexpr void track(T u, T r, T y);
```

Both models step on `u`, then the primary tracks `u` at the prediction the next `step` forms from `y`. A `step` at the same `r` and `y` then returns what the primary's own `track` lands on: `u` clamped into its limits, for a primary with an integral or a `Handover`.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `r` | Reference. |
| `y` | Measurement. |

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, so that the models follow the plant and the primary does not wind up.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

The models take `u_sat` in place of the command just sent. Otherwise they would predict an output the plant never produces. The primary is told the same. `last_command()` keeps the command `step()` returned.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the law's command before the clamp. |

#### References

- "Advanced PID Control" (Åström & Hägglund, 2006), §7.5

- `actuator_limits();`: Returns the primary's limits on the command.

```cpp
constexpr auto actuator_limits() const;
```

- `actuator_rate_limits();`: Returns the primary's limits on the command's rate.

```cpp
constexpr auto actuator_rate_limits() const;
```

- `integral_limits();`: Returns the primary's limits on the integral term, on one that has it.

```cpp
constexpr auto integral_limits() const;
```

- `disturbance_limits();`: Returns the primary's limits on the disturbance estimate, on one that has it: an ADRC, or an LQG with a disturbance model.

```cpp
constexpr auto disturbance_limits() const;
```

- `state_limits();`: Returns the primary's limit on what its gain's outer terms ask of one state, on an LQ law.

```cpp
constexpr auto state_limits() const;
```

- `set_limits(opts...);`: Changes the primary's limits given, from the next tick on, and keeps the others.

```cpp
template<typename... Opts>
    requires requires(Primary& p, const Opts&... o) { p.set_limits(o...); }
constexpr bool set_limits(const Opts&... opts);
```

It takes the options that the primary's `set_limits` takes, `ActuatorLimits`, `ActuatorRateLimits`, and `IntegralLimits` on a PID, or `DisturbanceLimits` on an ADRC, and refuses them (false, nothing changed) as it does.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `opts` | The limits to change. |

- `operating_point();`: Returns the operating point the predictor works about, its primary's: `u_op` and `y_op`.

```cpp
constexpr auto operating_point() const;
```

- `set_operating_point(op);`: Moves the predictor to another operating point, from the next tick on.

```cpp
template<typename Point>
    requires(kPoint && requires(Primary& p, const Point& op) { p.set_operating_point(op); })
constexpr bool set_operating_point(const Point& op);
```

`op` is the plant's point, which the primary takes (its `.u`, 0 when left out, and its `.y`). The models and the commands in flight stay where they are, from the point, as the primary's integral does. Refused (false, nothing changed) for an entry that is not finite. Absent on a `constexpr` design's `Law<kRes, T>`, whose point is a constant of the type.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `primary();`: Returns the primary controller, to retune it or to read its state.

```cpp
constexpr Primary& primary();
```

- `model_output();`: Returns ŷ, the output of the model without the delay, in y's units (`y_op` at rest about a point).

```cpp
constexpr T model_output() const;
```

- `delayed_model_output();`: Returns ŷ_d, the output of the model with the delay, in y's units: the measurement itself where the model is exact.

```cpp
constexpr T delayed_model_output() const;
```

- `last_command();`: Returns the command of the last `step()`, or the input the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `sample_time();`: Returns the primary's sample period [s], at which the predictor ticks.

```cpp
constexpr T sample_time() const;
```

- `saturated();`: Returns the primary law's `saturated()`, on one that has it: whether the last command is at a limit.

```cpp
constexpr bool saturated() const;
```

- `reset();`: Clears the primary, the commands in flight, and both models.

```cpp
constexpr void reset();
```

- `valid();`: Returns whether the predictor and its primary run.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a failed design: `step()` then returns 0.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `N` | Delay states: the longest delay it holds, in samples, the `N` of the design's `InputDelay<N>`. |
| `T` | Scalar type (default: float). |
| `Primary` | The primary controller, any SISO law (default: a `PIController`). |
| `Gains` | Where the model lives: in the object (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it. |

## References

- "Closer control of loops with dead time" (Smith, 1957), Chem. Eng. Prog. 53(5)
- "Advanced PID Control" (Åström & Hägglund, 2006), §7.5 (Smith predictor)

## See also

- `design::smith_predictor`
- `SISOLaw`
