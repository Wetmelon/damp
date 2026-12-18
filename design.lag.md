# design::lag

Designs a first-order lag compensator $C(s) = K(s + z)/(s + p)$ with $z > p$. It adds gain at low frequency, which reduces the steady-state error, without disturbing the crossover. Deploy as `Law<kRes, T>` or construct a `LeadLagController` from the result. It accepts the same trailing options as `design::lead_lag`.

Header <damp/controllers/lead_lag.hpp>, Category PID and single-loop control

## Description

- `design::lag(spec, Ts, opts...);`: Designs a lag compensator that raises the DC gain below a crossover, deployed at Ts.

```cpp
template<typename T = double, typename... Opts>
constexpr LeadLagResult<T, 1> design::lag(const LagSpec<T>& spec, T Ts, const Opts&... opts);
```

```cpp
constexpr double kTs = 1e-3;
constexpr auto kLag = design::lag({.dc_gain_boost = 10.0, .wc = 20.0}, kTs);
static constinit LeadLagController<float> lag{kLag};
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `LagSpec<T>` | Desired DC gain boost, crossover frequency ωc, and margin factor. |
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

For the margin factor m and the DC gain boost β:

$$
z = \frac{\omega_c}{m},\qquad p = \frac{z}{\beta},\qquad K = 1 .
$$

## References

- "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini), lag compensation

## See also

- `lead()` for phase boost at crossover
