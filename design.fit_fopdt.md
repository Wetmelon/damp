# design::fit_fopdt

Fits the model $K e^{-Ls}/(\tau s + 1)$ to a step test: the plant at rest, then the input stepped once and held while the output settles. Give it the record of a `Step` (or of any step you apply), from a few samples before the step to after the output has settled. The result's model and point go to `design::pid` as they are, and the law it designs runs in absolute units about the point the test started from.

Header <damp/estimation/fopdt_fit.hpp>, Category Identification and adaptation

## Example

```cpp
// t, u, y: damp::array<float, 600> recorded at 10 Hz, the input stepped from 20 % to 30 % at t = 5 s
const auto fit = design::fit_fopdt(t, u, y);
if (fit) {
    constexpr float kTs = 0.1f;
    const auto res = design::pid(fit.model, kTs, design::SIMC{.tau_c = fit.model.L}, fit.point); // fit.model.K, .L, .tau
}
```

## Description

- `design::fit_fopdt(t, u, y);`: Fits a first-order-plus-dead-time model to a recorded step test, the time, input, and output of each sample.

```cpp
template<typename T, size_t N>
constexpr FOPDTFitResult<T> design::fit_fopdt(const damp::array<T, N>& t,
                                              const damp::array<T, N>& u,
                                              const damp::array<T, N>& y);
```

The output before the step is the mean of the samples before it, and the output after it the mean of the last tenth of the record. The times may be spaced unevenly.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `t` | `damp::array<T, N>` | Times of the samples [s], increasing. |
| `u` | `damp::array<T, N>` | The input at each sample, held from that time to the next: one level, then the step. |
| `y` | `damp::array<T, N>` | The output measured at each sample. |

## Output arguments

The fit (`FOPDTFitResult`) the model, the point before the step, and the RMS residual.

| Member | Meaning |
| --- | --- |
| `model` | K, L, and τ fitted; K = 0 when the fit failed, which `design::pid` refuses. |
| `point` | The input and the output before the step, the point the model's deviations are about: `design::pid`'s `OperatingPoint`. |
| `rms_residual` | RMS of the output the model does not explain, in y's units. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the fit failed. |

#### Functions

- `as<U>();`: Returns the same fit in another scalar.

```cpp
template<typename U>
constexpr FOPDTFitResult<U> as() const;
```

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A sample is not finite, the times do not increase, the input is not one step (it does not move, it moves again, or it starts at the new level), the output does not move, the response is not a lag plus a delay (τ ≤ 0, or a dead time below 0 by more than a sample period), the record ends before L + 4τ after the step, when the output has not settled, or the gain K overflows, the output's move over a step too small for it. |

## Algorithm

The area method. With $s(t) = (y(t) - y_0)/(y_\infty - y_0)$ the normalized response from the step at $t_s$, and $K = (y_\infty - y_0)/\Delta u$,

$$
T_{ar} = L + \tau = \int_{t_s}^{\infty} \big(1 - s(t)\big)\,dt, \qquad
   \tau = e \int_{t_s}^{t_s + T_{ar}} s(t)\,dt, \qquad L = T_{ar} - \tau,
$$

by trapezoids on the samples. Both are integrals, so the noise on each sample averages out, where a method that reads two points of the curve (Smith's 28 % and 63 % times) takes it whole. Every sum runs on each sample's move from the first, $y_i - y_0$ formed once, so a record far from 0 (a small step on a large level, in float) fits as the same record shifted to start at 0.

## Compare with MATLAB®

Compare with MATLAB®'s procest with a 'P1D' model, which fits the same model by prediction error.

## References

- "PID Controllers: Theory, Design, and Tuning" (Åström & Hägglund, 1995), ch. 2: the area method
