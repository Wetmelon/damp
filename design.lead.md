# design::lead

Designs a first-order lead compensator $C(s) = K(s + z)/(s + p)$ with $z < p$. It adds phase at the crossover frequency, which raises the phase margin and improves the transient response. The largest phase advance, $\varphi_{\max}$, is at $\omega_c$, where the compensator's gain is 1. Deploy as `Law<kRes, T>` or construct a `LeadLagController` from the result. It accepts the same trailing options as `design::lead_lag`.

Header <damp/controllers/lead_lag.hpp>, Category PID and single-loop control

## Description

- `design::lead(spec, Ts, opts...);`: Designs a lead compensator that adds phase boost at crossover, deployed at Ts.

```cpp
template<typename T = double, typename... Opts>
constexpr LeadLagResult<T, 1> design::lead(const LeadSpec<T>& spec, T Ts, const Opts&... opts);
```

```cpp
constexpr double kTs = 1e-3;
constexpr auto kLead = design::lead({.phase_max = 0.6, .wc = 20.0}, kTs);
static constinit LeadLagController<float> lead{kLead};
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `LeadSpec<T>` | Desired phase boost φmax and target crossover frequency ωc. |
| `Ts` | `T` | Controller sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.
Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, per input, in the input's units per second.
Read more about ActuatorRateLimits →

## Output arguments

Single-section design result (`LeadLagResult`).

| Member | Meaning |
| --- | --- |
| `gains` | Parameters (K, z, p) for each section in series, starting from the input. |
| `limits` | Initial limits on the output and output rate. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `LeadLagController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | A spec field or limit is out of domain, or a discrete coefficient overflows at `Ts`. |

## Algorithm

The zero and the pole sit symmetrically about ωc in log frequency:

$$
\alpha = \frac{1 - \sin\varphi_{\max}}{1 + \sin\varphi_{\max}},\qquad z = \omega_c\sqrt{\alpha},\qquad
   p = \frac{\omega_c}{\sqrt{\alpha}},\qquad K = \frac{1}{\sqrt{\alpha}} .
$$

## References

- "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini), lead compensation

## See also

- `lag()` for the lag dual; `lead_lag()` for a lead and a lag in series
