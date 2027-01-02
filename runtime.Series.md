# Series

Runs a law, a filter on its command, and the actuator's limits, as `design::series` designs them.

Header <damp/controllers/series.hpp>, Category Cascade control

## Description

Call it as you call the law: `step(…)` with the arguments of the law's own `step`, `step(r, y)` on a SISO law and `step(r, x)` on an LQI. On a law with several commands the input is a `ColVec`, here and in `track`, `back_calculate`, and `last_command`.

```cpp
static constinit Law<kDrive, float> drive; // kDrive = design::series(kSpeed, kNotch, design::ActuatorLimits{…})
float u = drive.step(r, y);                // each period: the input for the plant, inside the limits
```

#### Anti-windup

The law learns once a tick what the clamp cut off, at the start of the next `step` or with `back_calculate`. Between the two, `law().i_term()` still shows the integral before that. An estimator in the law takes the input the plant received, and not the law's command ahead of the filter. Behind a filter that rings, give the law a tracking time of `Q/(π·f_c)` or more, or none (`design::series`, Tracking time).

#### Handing over

`track(u, …)` puts the filter at rest with its output at u, and the law tracks the command that holds it there, so the next `step` at the same arguments starts from u.

#### About an operating point

The filter runs on the law's command less the point's u, so at the point the plant gets that u whatever the filter's gain at DC is. The limits are absolute. That deviation is the law's command less `u_op`, as no law gives its own: without fast-math it is right to half an ulp of `u_op`, times the filter's gain.

`set_operating_point(op)` moves the law as its own `set_operating_point` does, and the filter keeps its memory of the command less the point's u. A PID with its proportional part on r − y leaves that difference where it was, so the input moves by the change of the point's u at once, as on the law alone. Another change of the law's command goes through the filter: an LQ law's, by its gain times the change of the point's x, and a PID's with a setpoint weight, by its gain times the change of the point's y. Where the LQ law alone would leave the input where it is, on a new point at rest on the plant, the filter's transient is then on the input.

## Designs

| Design | What it does |
| --- | --- |
| `series` | Puts a filter on a law's command, ahead of the actuator's limits, and keeps the law from winding up behind both. |

## Construction

- `Series();`: Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`.

```cpp
constexpr Series();
```

- `Series(result);`: Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`.

```cpp
template<class R>
constexpr Series(const R& result);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(…)` | One tick: the law, the filter on its command, then the limits. |
| `track(u, …)` | In place of `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the limits changed it. |
| `actuator_limits()``actuator_rate_limits()` | The limits after the filter; the law's own are `law().actuator_limits()`. |
| `set_limits(opts...)` | Changes the limits given, and keeps the others. |
| `last_command()` | The last input returned. |
| `saturated()` | Whether that input is at a limit, on it or on its rate, on one of its channels. |
| `last_status()` | What the law's filter did with the last reading (`UpdateStatus`), on a law that runs on one. |
| `operating_point()``set_operating_point(op)` | The law's point, and moves it. |
| `valid()``sample_time()` | Whether both run; their sample period. |
| `reset()` | The law and the filter at rest. |
| `set_gains(res)` | Installs another design of `design::series`, or nothing. |
| `law()``filter()` | The two parts: the law with its own functions, the filter to read, a `PerChannel` with several commands. |

- `step(m...);`: Runs one tick, the law, the filter on its command, and the limits, and returns the input for the plant.

```cpp
template<typename... M>
    requires((!kSiso || sizeof...(M) == 2) && requires(Inner& in, const M&... m) { in.step(m...); })
constexpr Command step(const M&... m);
```

| Argument | Meaning |
| --- | --- |
| `m` | What the law's own `step` takes: r and y, or `y_ref` and x. A SISO law's `step(r, y, dt)` is not here, as the filter runs at the design's sample period. |

Returns: The input, inside the limits: a number, or a `ColVec` on a law with several commands; 0 on a law that is not `valid()`.

- `track(u, m...);`: Takes the place of `step(…)` while another source drives the plant, so that the next input starts from `u`.

```cpp
template<typename... M>
    requires((!kSiso || sizeof...(M) == 2) && requires(Inner& in, Given u, const M&... m) { in.track(u, m...); })
constexpr void track(Given u, const M&... m);
```

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `m` | What the law's own `track` takes after its u: r and y, or `y_ref` and x. |

- `filter();`: Returns the filter, to read, or on a law with several commands the `PerChannel` of them. Change it with `set_gains(res)`, as the anti-windup reads its gain at DC.

```cpp
constexpr auto filter() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Store` | Where the two designs and the limits live, set by `Law<kRes, T>` or deduced from the design. |

## See also

- `design::series`
