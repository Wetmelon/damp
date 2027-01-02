# design::state_variable_filter

Designs a state-variable filter, which gives a signal's filtered value and its first and second derivatives without differentiating it.

Header <damp/identification/state_variable_filter.hpp>, Category System identification

## Overview

The derivatives are states of the filter, so quantization and noise on the signal are not differenced. Use it ahead of a regression whose equation holds derivatives, such as a belt, $F = k\,\delta + c\,\dot\delta$, or a mass, $F = m\,\ddot x + b\,\dot x$, with `design::rls` fitting the parameters online. The result runs on `StateVariableFilter`, which filters any number of signals with one design: `StateVariableFilter<NS, float> f{res}`.

## Example

```cpp
// F = k·δ + c·δ̇: filter δ and F, then fit the filtered force on [δ, δ̇]
constexpr double kTs = 1e-3;
constexpr auto kSvf = design::state_variable_filter({.cutoff = 20.0}, kTs);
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

Pass every signal of the equation through the same filter, both sides of it. A linear filter on both sides of $y = \phi^\top\theta$ leaves θ unchanged, so the regression runs on the filtered signals as they are. Put the cutoff above the dynamics you identify and below the frequencies where the sensor's noise is, and below about a tenth of the sample rate where the regression uses the second derivative.

When one of the signals is the command a digital loop sends to the plant, pass it apart from the measured ones, `f.step({y}, {u})`: it is held over the period, where they move between their samples. For the gain and time constant of a first-order plant, `design::first_order_plant_estimator` needs no filter, because its regression is on the plant's exact sampled model.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `StateVariableFilterSpec<T>` | The frequency of the filter's triple pole [Hz]. |
| `Ts` | `T` | The sample period [s], finite and positive. |

## Output arguments

The design, a `StateVariableFilterResult`, with the filter's discrete model.

| Member | Meaning |
| --- | --- |
| `gains` | Its cutoff, the frequency of its triple pole. |
| `Ad` | State matrix over one sample, for the states: the filtered signal, its first, and its second derivative. |
| `Bd` | Input vector over one sample, for a signal held over it at the value it starts from. |
| `B_ramp` | What a signal that moves in a line over the sample adds, per unit it moves. |
| `Ts` | Sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr StateVariableFilterResult<U> as() const;
```

- `to_state_space();`: The filter as a discrete state-space block from a measured signal to [x_f; ẋf; ẍf], the runtime's `step(measured)`.

```cpp
constexpr StateSpace<3, 1, 3, T> to_state_space() const;
```

The result runs as `StateVariableFilter`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | Ts is not finite and positive. This is checked first. |
| `invalid_parameter` | `cutoff` is not finite and positive. |
| `non_finite_model` | The cube of the pole's frequency times `Ts`, in radians, is past the scalar's range. |
| `not_converged` | The discrete model overflows the scalar. |

## Algorithm

Each signal passes through

$$
F(s) = \frac{\omega^3}{(s + \omega)^3}, \qquad \omega = 2\pi f_{\text{cutoff}},
$$

in companion form, whose three states are the filtered signal and its first and second derivatives:

$$
\dddot x_f = \omega^3 (u - x_f) - 3\omega^2\,\dot x_f - 3\omega\,\ddot x_f .
$$

The relative degree is 3, so no output of $F(s)$ feeds the raw signal through. The design samples this model at Ts exactly for two inputs: one held over the period (zero-order hold, `Ad` and `Bd`), for a command, and one that moves in a line from each sample to the next (first-order, or triangle, hold, which adds `B_ramp`), for a measured signal:

$$
x_k = A_d\,x_{k-1} + B_d\,u_{k-1} + B_{ramp}\,(u_k - u_{k-1}).
$$

It is sampled with time counted in periods, so a design computed in float is right to a few ulps in every coefficient, the smallest, about $(\omega T_s)^3/6$, included.

Both give the states at the instant of the sample, so the two kinds of signal are in step. A measured signal taken as held would lag the command by half a period, which biases the regression.

## References

- "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §6.3.2 (the triangle hold)
- "Parameter estimation for continuous-time models — a survey" (Young, 1981), Automatica 17(1), §3 (the state-variable filter method)
