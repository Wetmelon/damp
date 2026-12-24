# design::state_variable_filter

Designs a state-variable filter, which gives a signal's filtered value and its first and second derivatives without differentiating it. The derivatives are states of the filter, so quantization and noise on the signal are not differenced. Use it ahead of a regression whose equation holds derivatives, such as a belt, $F = k\,\delta + c\,\dot\delta$, or a mass, $F = m\,\ddot x + b\,\dot x$, with `design::rls` fitting the parameters online. The result runs on `StateVariableFilter`, which filters any number of signals with one design: `StateVariableFilter<NS, float> f{res}`.

Header <damp/estimation/state_variable_filter.hpp>, Category Identification and adaptation

## Example

```cpp
// F = k·δ + c·δ̇: filter δ and F, then fit the filtered force on [δ, δ̇]
constexpr double kTs = 1e-3;
constexpr auto kSvf = design::state_variable_filter({.corner = 20.0}, kTs);
static constinit StateVariableFilter<2, float> f{kSvf}; // a failed design does not compile
// each tick:
f.step({delta_um, force});
rls.update(ColVec{f[0].x, f[0].dx}, f[1].x);
```

## Description

- `design::state_variable_filter(spec, Ts);`: Designs a third-order state-variable filter with its triple pole at a given frequency, deployed at Ts.

```cpp
template<typename T = double>
constexpr StateVariableFilterResult<T> design::state_variable_filter(
    const StateVariableFilterSpec<T>& spec,
    T Ts);
```

Pass every signal of the equation through the same filter, both sides of it. A linear filter on both sides of $y = \phi^\top\theta$ leaves θ unchanged, so the regression runs on the filtered signals as they are. Put the corner above the dynamics you identify and below the frequencies where the sensor's noise is.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `StateVariableFilterSpec<T>` | The frequency of the filter's triple pole [Hz]. |
| `Ts` | `T` | The sample period [s], finite and positive. |

## Output arguments

The design, a `StateVariableFilterResult`, with the filter's discrete model.

| Member | Meaning |
| --- | --- |
| `gains` | Frequency of the filter's triple pole. |
| `Ad` | State matrix over one sample, for the states: the filtered signal, its first, and its second derivative. |
| `Bd` | Input vector over one sample. |
| `Ts` | Sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr StateVariableFilterResult<U> as() const;
```

- `to_state_space();`: The filter as a discrete state-space block from u to [x_f; ẋf; ẍf], the runtime's tick.

```cpp
constexpr StateSpace<3, 1, 3, T> to_state_space() const;
```

The result runs as `StateVariableFilter`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | Ts is not finite and positive. This is checked first. |
| `invalid_parameter` | `corner` is not finite and positive. |
| `bad_weights` | The cube of the pole's frequency in rad/s is past the scalar's range. |
| `not_converged` | The discrete model overflows the scalar. |

## Algorithm

Each signal passes through

$$
F(s) = \frac{\omega^3}{(s + \omega)^3}, \qquad \omega = 2\pi f_{\text{corner}},
$$

in companion form, whose three states are the filtered signal and its first and second derivatives:

$$
\dddot x_f = \omega^3 (u - x_f) - 3\omega^2\,\dot x_f - 3\omega\,\ddot x_f .
$$

The relative degree is 3, so no output feeds the raw sample through. The design discretizes this model by zero-order hold at Ts.

## References

- "Parameter estimation for continuous-time models — a survey" (Young, 1981), Automatica 17(1), §3 (the state-variable filter method)
