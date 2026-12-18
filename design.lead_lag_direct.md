# design::lead_lag_direct

Builds one first-order section $C(s) = K(s + z)/(s + p)$ as given: a lead when $z < p$, a lag when $z > p$. Deploy as `Law<kRes, T>` or construct a `LeadLagController` from the result. It accepts the same trailing options as `design::lead_lag`.

Header <damp/controllers/lead_lag.hpp>, Category PID and single-loop control

## Description

- `design::lead_lag_direct(gains, Ts, opts...);`: Builds a first-order lead or lag section from the gain, zero, and pole you have, deployed at Ts.

```cpp
template<typename T = double, typename... Opts>
constexpr LeadLagResult<T, 1> design::lead_lag_direct(
    const LeadLagGains<T>& gains,
    T Ts,
    const Opts&... opts);
```

```cpp
constexpr double kTs = 1e-3;
constexpr auto kSection = design::lead_lag_direct({.K = 2.0, .z = 100.0, .p = 500.0}, kTs);
static constinit LeadLagController<float> section{kSection};
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `gains` | `LeadLagGains<T>` | Section gain K, zero z, and pole p, for C(s) = K(s + z)/(s + p). |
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
| `invalid_parameter` | A section parameter or limit is out of domain, or a discrete coefficient overflows at `Ts`. |
