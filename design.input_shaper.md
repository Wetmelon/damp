# design::input_shaper

Designs an input shaper, a feedforward filter on a command that leaves a lightly damped mode, such as a swinging payload or a flexible gantry, at rest at the end of a move.

Header <damp/trajectory/input_shaper.hpp>, Category Trajectories

## Example

```cpp
constexpr auto kShaper = design::input_shaper({.omega_n = 12.0, .damping_ratio = 0.05}, kTs, design::ZVD{});
static constinit Law<kShaper, float> shaper;

const bool started = shaper.reset(position); // once: a shaper of an absolute position starts there
const float command = shaper.step(target);   // each tick
```

## Description

- `design::input_shaper(mode, Ts, shaper);`: Designs the shaper for one mode, sampled at Ts.

```cpp
template<typename T = double, class Shaper>
constexpr InputShaperResult<T> design::input_shaper(
    const FlexibleMode<T>& mode,
    T Ts,
    const Shaper& shaper);
```

The shaped command reaches a constant target exactly. Each impulse falls on the nearest sample.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `mode` | `FlexibleMode<T>` | The mode: its natural frequency [rad/s] and its damping ratio. |
| `Ts` | `T` | Sample time of the command [s], at most half a period of the mode. |
| `shaper` | `ZV`, `ZVD`, `ZVDD`, or `EI` | The sequence: `ZV{}`, `ZVD{}`, `ZVDD{}`, or `EI{.tolerance = V}`. |

## Output arguments

The design, an `InputShaperResult` with amplitudes that sum to 1 and delays in whole samples.

| Member | Meaning |
| --- | --- |
| `amplitudes` | Impulse amplitudes (sum to 1). |
| `times` | Impulse times [s]. |
| `delays` | Sample delays = round(times/Ts). |
| `count` | Number of active impulses. |
| `Ts` | Command sample time [s]. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `max_delay();`: Returns the longest delay in samples, the latency the shaper adds.

```cpp
constexpr size_t max_delay() const;
```

- `as<U>();`: Converts the design to another scalar type.

```cpp
template<typename U>
constexpr InputShaperResult<damp::remove_const_t<U>> as() const;
```

The result runs as `InputShaper`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | A Ts that is not positive and finite. |
| `invalid_parameter` | A natural frequency, a damping ratio, or a tolerance outside its range, or a half period under one sample. An `EI`'s tolerance is in its range up to half the mode's overshoot, K/2. |
| `not_converged` | The impulses of an `EI` were not found, or leave more than its tolerance. |

## Algorithm

`ZV`, `ZVD`, and `ZVDD` place their impulses half a damped period $\pi/(\omega_n\sqrt{1-\zeta^2})$ apart. With $K = e^{-\zeta\pi/\sqrt{1-\zeta^2}}$, their amplitudes go as the coefficients of $(1 + Kz)^n$ for n = 1, 2, and 3, exact at any damping.

`EI`'s amplitudes and times solve its conditions at the mode's own damping: the residual vibration

$$
V(\omega) = e^{-\zeta\omega t_3}\left|\sum_i A_i\,e^{\zeta\omega t_i}\,e^{j\omega\sqrt{1-\zeta^2}\,t_i}\right|
$$

equals the tolerance with zero slope at $\omega_n$, and is zero at one frequency below it and one above. An undamped mode's are $(1+V)/4,\ (1-V)/2,\ (1+V)/4$ half a period apart. Newton's method solves for a damped one's, from the shaper's expansion about `ZVD` at a small tolerance and then, where V is far from it, in steps of the tolerance. The number of steps is capped, and the residual at $\omega_n$ is then checked against V. No three impulses meet the conditions much past $V = K$.

## References

- "Preshaping Command Inputs to Reduce System Vibration" (Singer & Seering, 1990), https://doi.org/10.1115/1.2894142
- "Residual Vibration Reduction Using Vector Diagrams to Generate Shaped Inputs" (Singhose, Seering & Singer, 1994), https://doi.org/10.1115/1.2919428
- "Minimizing Structural Vibrations with Input Shaping" (Convolve, Inc., 1995), NASA CR-189439, the conditions of an `EI` with any number of humps, https://ntrs.nasa.gov/citations/19950024365

## Examples

input_shaper

Overhead crane: the trolley's move and the shaper that leaves the load hanging still, as the firmware deploys them
