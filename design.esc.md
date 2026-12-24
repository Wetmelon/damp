# design::esc

Designs an extremum-seeking controller, which drives an input û toward the extremum of an unknown input-to-objective map J(u). It uses only the measured J: no model and no derivative. It adds a small sinusoidal dither to the input, correlates the ripple in J with that dither to estimate the local gradient, and integrates the gradient to climb or descend the map. Deploy as `Law<kRes, T>` or construct an `ExtremumSeekingController` from the result. A maximum power point tracker (MPPT) is the common case, which `design::esc_mppt` sets up.

Header <damp/controllers/esc.hpp>, Category Nonlinear

## Example

```cpp
// The supply-air setpoint u [°C] that minimizes a chiller plant's measured power J [kW]
constexpr double kTs = 1.0;                                   // [s]
constexpr double kDither = 2.0 * numbers::pi_v<double> / 100; // a 100 s period, well past the plant's settling
constexpr auto   kSeek = design::esc({.dither_amplitude = 0.3, .dither_omega = kDither, .gain = 0.005,
                                     .type = ExtremumType::Minimize, .u_init = 13.0},
                                    kTs, design::ActuatorLimits{.lower = {10.0}, .upper = {18.0}});
static constinit Law<kSeek, float> seek; // each tick, J read: u = seek.step(J);
```

## Description

- `design::esc(spec, Ts, opts...);`: Designs an extremum-seeking controller from its dither, adaptation gain, and filter corners, deployed at Ts.

```cpp
template<typename T, typename... Opts>
constexpr ESCResult<T> design::esc(const ESCSpec<T>& spec, T Ts, const Opts&... opts);
```

The scalar type follows `Ts`, so a braced spec needs no template argument. The dither must be well resolved by the sample rate, not merely below Nyquist, or it cannot be demodulated cleanly. The design requires at least 8 samples per dither period, $\omega T_s \le \pi / 4$. Below that the gradient estimate degrades, and the separation of the high-pass corner, the dither, and Nyquist is lost.

Keep the high-pass corner `hp_omega` below the dither, so that the ripple passes at full size. The default is a fifth of it. The design accepts a higher corner: the law still finds the extremum, but a corner far above the dither attenuates the ripple and slows the seek. On a plant whose lag delays the ripple, a corner near the dither can be the faster choice, because the filter's phase lead offsets part of that lag.

An option other than one `ActuatorLimits` and one `OperatingPointLimits`, each on one input, does not compile. An `ActuatorRateLimits` is refused with its own message. The applied input $\hat u + a\sin(\omega t)$ moves by up to $a\omega T_s$ a tick for the dither alone, so a rate limit would clip the dither, and with it the ripple the gradient is read from. The gain `k` sets how fast the operating point seeks, and an `OperatingPointLimits` sets its range.

#### Choosing the dither and the gain

The three rates are kept apart: the plant settles faster than the dither's period, and the operating point moves slower still.

- `dither_omega`: below the frequencies at which the plant and the measurement of J respond, so that the map is near its steady state at ω, and with at least 8 samples per period.

- `dither_amplitude`: large enough that the ripple in J stands above its noise, and small enough that the ripple costs little at the extremum. It stays on the input once converged.

- `gain`: the gradient estimate is about $(\partial J/\partial u)\,(a/2)$, and û moves at k times it. Keep û's move over one dither period small against `dither_amplitude`.

- `demod_phase`: where the plant lags at ω, that lag, from the input to the measured J, less the high-pass's lead $\arctan(\omega_h/\omega)$, about 0.2 rad at the default corner. The estimate scales with the cosine of the error, and changes sign past 90°.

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

- `ESCResult`: Holds an extremum-seeking design: the gains, the direction and demodulation phase, the initial operating point, the limits, and the Ts the runtime starts from.

Built by `esc` from an `ESCSpec`. The runtime computes the dither's rotation and the filters' coefficients at T_s from the gains (`detail::esc_gain_set`).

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

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr ESCResult<damp::remove_const_t<U>> as() const;
```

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

- "On non-local stability properties of extremum seeking control" (Tan, Nešić & Mareels, 2006), Automatica 42(6)
- "Real-Time Optimization by Extremum-Seeking Control" (Ariyur & Krstić, 2003), Wiley
- "Extremum seeking control for discrete-time systems" (Choi, Krstić, Ariyur & Lee, 2002), IEEE TAC 47(2), https://doi.org/10.1109/9.983370
- "Extremum Seeking From 1922 To 2010" (Tan et al., 2010), §2.3: the filters' corners, and the scheme without them
