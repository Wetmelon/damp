# design::esc

Designs an extremum-seeking controller, which drives an input û toward the extremum of an unknown input-to-objective map J(u). It uses only the measured J: no model and no derivative. It adds a small sinusoidal dither to the input, correlates the ripple in J with that dither to estimate the local gradient, and integrates the gradient to climb or descend the map. It is the principled form of perturb and observe. Deploy as `Law<kRes, T>` or construct an `ExtremumSeekingController` from the result.

Header <damp/controllers/esc.hpp>, Category PID and single-loop control

## Description

- `design::esc(spec, Ts, opts...);`: Designs an extremum-seeking controller from its dither, adaptation gain, and filter corners, deployed at Ts.

```cpp
template<typename T, typename... Opts>
constexpr ESCResult<T> design::esc(const ESCSpec<T>& spec, T Ts, const Opts&... opts);
```

The scalar type follows `Ts`, so a braced spec needs no template argument. The dither must be well resolved by the sample rate, not merely below Nyquist, or it cannot be demodulated cleanly. The design requires at least 8 samples per dither period, $\omega T_s \le \pi / 4$. Below that the gradient estimate degrades, and the separation of the high-pass corner, the dither, and Nyquist is lost.

Keep the high-pass corner `hp_omega` below the dither, so that the ripple passes at full size. The default is a fifth of it. The design accepts a higher corner: the law still finds the extremum, but a corner far above the dither attenuates the ripple and slows the seek. On a plant whose lag delays the ripple, a corner near the dither can be the faster choice, because the filter's phase lead offsets part of that lag.

An option other than one `ActuatorLimits` and one `OperatingPointLimits`, each on one input, does not compile. An `ActuatorRateLimits` is refused with its own message. The applied input $\hat u + a\sin(\omega t)$ moves by up to $a\omega T_s$ a tick for the dither alone, so a rate limit would clip the dither, and with it the ripple the gradient is read from. The gain `k` sets how fast the operating point seeks, and an `OperatingPointLimits` sets its range.

```cpp
constexpr double kTs = 1e-4;
constexpr auto kMppt = design::esc({.dither_amplitude = 0.02, .dither_omega = 628.0, .gain = 200.0, .u_init = 0.5}, kTs,
                                   design::ActuatorLimits{.lower = {0.2}, .upper = {0.8}});
static constinit Law<kMppt, float> mppt; // each tick: u = mppt.step(J);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `ESCSpec<T>` | Dither amplitude a and frequency ω, adaptation gain k, search direction, filter corners, initial operating point û₀, and demodulation phase φ. |
| `Ts` | `T` | Controller sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::esc

Clamps the input `step()` returns, û plus the dither. The operating point û, the law's memory, stays inside them too.

Read more about ActuatorLimits →

- `OperatingPointLimits`: Bounds an extremum-seeking controller's operating point û.
Read more about OperatingPointLimits →

## Output arguments

Design result (`ESCResult`) holding the resolved gains, search direction, demodulation phase, initial operating point, initial limits, and sample period Ts.

| Member | Meaning |
| --- | --- |
| `gains` | Dither, adaptation gain, and filter corners (with default `hp_omega` resolved). |
| `demod_phase` | Demodulation phase offset φ [rad], for the plant's phase lag. |
| `direction` | Search sign: +1 to maximize, −1 to minimize. |
| `u_init` | Initial operating point û₀. |
| `limits` | Initial limits on the applied input and operating point. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `ExtremumSeekingController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | A spec field is out of domain, a limit is not a box (an end not finite, or `lower > upper`), the dither has fewer than 8 samples per period, or a coefficient overflows at `Ts`. |

## Algorithm

$$
u = \hat u + a\sin(\omega t),\qquad
   \xi = \mathrm{HPF}(J)\,\sin(\omega t - \varphi),\qquad
   \dot{\hat u} = \pm k\,\mathrm{LPF}(\xi),
$$

with the sign + to maximize and − to minimize. The high-pass removes the operating point's DC from $J$, so only the dither's ripple remains. Multiplying that by the dither and averaging (the low-pass) gives a signal whose mean is proportional to $(\partial J / \partial u)\,(a/2)$. This works because the frequencies are separated: the dither $\omega$ is fast and the integrator (gain $k$) is slow. With the high-pass corner $\omega_h$ in the filter, the gradient on a map without lag is scaled by $1 / (1 + (\omega_h/\omega)^2)$ when the dither has many samples per period: 0.96 at the default corner, 0.5 at the dither.

## References

- Y. Tan, D. Nešić, I. Mareels, "On non-local stability properties of extremum seeking control," Automatica, 2006; K. B. Ariyur & M. Krstić, "Real-Time Optimization by Extremum-Seeking Control," Wiley, 2003.
- Y. Tan et al., "Extremum seeking control for discrete-time systems," IEEE TAC, 2002, https://doi.org/10.1109/9.983370
- "Extremum Seeking From 1922 To 2010" (Tan et al., 2010), §2.3: the filters' corners, and the scheme without them
