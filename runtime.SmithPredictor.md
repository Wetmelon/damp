# SmithPredictor

Runs a Smith predictor: a primary controller on the plant's output with the dead time taken out of the feedback.

Header <damp/controllers/smith_predictor.hpp>, Category PID and single-loop control

## Description

It runs the design's first-order model twice on the commands, without the delay (ŷ) and with it (ŷ_d). The primary controller ticks on y + ŷ − ŷ_d, the measurement as it would be without the dead time.

```cpp
constexpr double kTs = 0.1;
static constexpr auto kRes = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 5.0}, kTs, design::InputDelay<20>{2.0});
static constinit SmithPredictor smith{kRes.as<float>()};
// each tick:
float u = smith.step(r, y);
```

#### The primary

`SmithPredictor smith{res}` runs the design's PID as a `PIController`, and refuses one with a derivative. For a full PID, name the primary or use `Law<kRes, T>`, whose primary has the terms the design needs. `SmithPredictor smith{primary, res}` runs any other SISO law, such as an ADRC, on the design's model, and the design's own PID is not used.

The predictor's command is its primary's, so the limits are the primary's: `limits()` and `set_limits()` forward to it. The gains are retuned through it too, `smith.primary().set_gains(g)`. The models run on the clamped command.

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

- `SmithPredictor(result);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U, size_t M>
    requires(!damp::is_same_v<U, T>) && (M <= N) && damp::constructible_from<Primary, const design::PIDResult<T>&>
constexpr SmithPredictor(const design::SmithPredictorResult<U, M>& result);
```

- `SmithPredictor(result);`: Runs a design of `design::smith_predictor`, its PID as the primary.

```cpp
template<size_t M>
    requires(M <= N) && damp::constructible_from<Primary, const design::PIDResult<T>&>
constexpr SmithPredictor(const design::SmithPredictorResult<T, M>& result);
```

The primary has to be a PID type, and one of fewer terms refuses a design that needs more. A design of fewer delay states than `N` fits. A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.

- `SmithPredictor(primary, model);`: Runs a primary controller of your own on a design's model.

```cpp
template<size_t M>
    requires(M <= N)
constexpr SmithPredictor(const Primary& primary, const design::SmithPredictorResult<T, M>& model);
```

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
| `limits(), set_limits(lim)` | The primary's limits; changes them at run time. |
| `actuator_move()` | The primary's limits on one tick's move. |
| `primary()` | The primary controller. |
| `model_output(), delayed_model_output()` | ŷ, the model's output without the delay; ŷ_d, with it. |
| `model_pole(), model_gain(), model_gains(), delay_samples()` | The model: its pole a, its gain b, its gains with the delay, and the delay in whole samples. |
| `commands_in_flight(), ring_head()` | The last `N + 1` commands; the slot of the newest. |
| `last_command(), sample_time()` | The last command; the primary's sample period. |
| `valid(), reset()` | Whether the design and the primary run; clears the models, the commands, and the primary. |

### Declarations

- `step(r, y);`: Runs one tick and returns the command.

```cpp
constexpr T step(T r, T y);
```

The primary runs on `y + ŷ − ŷ_d`, then both models step on its command.

| Argument | Meaning |
| --- | --- |
| `r` | Reference. |
| `y` | Measurement of the plant, with its dead time. |

Returns: The command u; 0 on a predictor that is not `valid()`

- `track(u, r, y);`: Takes the place of `step(r, y)` while another source drives the plant, so that the next command starts from `u`.

```cpp
constexpr void track(T u, T r, T y);
```

Both models step on `u`, then the primary tracks `u` at the prediction the next `step` forms from `y`. A `step` at the same `r` and `y` then returns what the primary's own `track` lands on: `u` clamped into its limits, for a primary with an integral.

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

- `last_command();`: Returns the command of the last `step()`, or the input the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `limits();`: Returns the primary's limits, which are the predictor's: its command is the primary's.

```cpp
constexpr auto limits() const;
```

- `sample_time();`: Returns the primary's sample period [s], at which the predictor ticks.

```cpp
constexpr T sample_time() const;
```

- `actuator_move();`: Returns the primary's limits on one tick's move, `limits().actuator_rate` times Ts.

```cpp
constexpr Bounds<1, T> actuator_move() const;
```

- `set_limits(lim);`: Changes the primary's limits, from the next tick on.

```cpp
template<typename Limits>
    requires requires(Primary& p, const Limits& l) { p.set_limits(l); }
constexpr bool set_limits(const Limits& lim);
```

Refused (false, nothing changed) as the primary refuses them.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `reset();`: Clears the primary, the commands in flight, and both models.

```cpp
constexpr void reset();
```

- `valid();`: Returns whether the predictor and its primary run.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a failed design: `step()` then returns 0.

- `model_output();`: Returns ŷ, the output of the model without the delay, which the next tick adds to y.

```cpp
constexpr T model_output() const;
```

- `delayed_model_output();`: Returns ŷ_d, the output of the model with the delay: the measurement itself where the model is exact.

```cpp
constexpr T delayed_model_output() const;
```

- `model_pole();`: Returns the model's discrete pole a.

```cpp
constexpr T model_pole() const;
```

- `model_gain();`: Returns the gain of the model without the delay, b = K(1 − a).

```cpp
constexpr T model_gain() const;
```

- `model_gains();`: Returns the gains of the model with the delay.

```cpp
constexpr DelayedGains model_gains() const;
```

- `delay_samples();`: Returns the delay in whole samples, d.

```cpp
constexpr size_t delay_samples() const;
```

- `commands_in_flight();`: Returns the last `N + 1` commands, the newest in slot `ring_head()`.

```cpp
constexpr const damp::array<T, N + 1>& commands_in_flight() const;
```

- `ring_head();`: Returns the slot of the newest command in `commands_in_flight()`.

```cpp
constexpr size_t ring_head() const;
```

- `primary();`: Returns the primary controller, to retune it or to read its state.

```cpp
constexpr Primary& primary();
```

- `primary();`: Returns the primary controller, to retune it or to read its state.

```cpp
constexpr const Primary& primary() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `N` | Delay states: the longest delay it holds, in samples (the design's `InputDelay`<N>). |
| `T` | Scalar type (default: float). |
| `Primary` | The primary controller, any SISO law (default: a `PIController`). |
| `Gains` | Where the model lives: in the object (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it. |

## References

- O.J.M. Smith (1957); Åström & Hägglund (2006), §7.5

## See also

- `design::smith_predictor`
- `SisoLaw`
