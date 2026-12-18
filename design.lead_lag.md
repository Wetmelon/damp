# design::lead_lag

Designs a lead-lag compensator for classical loop shaping: first-order sections in series, $C(s) = \prod K_i(s + z_i)/(s + p_i)$. A lead section ($z < p$) adds phase at the crossover, which raises the phase margin and improves the transient response. A lag section ($z > p$) adds gain at low frequency, which reduces the steady-state error, without disturbing the crossover. Use `design::lead` or `design::lag` for a single section, or `design::lead_lag_direct` for a section whose gain, zero, and pole you have. Deploy as `Law<kRes, T>` or construct a `LeadLagController` from the result. The scalar type follows `Ts`, so a braced spec needs no template argument.

Header <damp/controllers/lead_lag.hpp>, Category PID and single-loop control

## Description

- `design::lead_lag(spec, Ts, opts...);`: Designs a lead and a lag in series at one crossover frequency, deployed at Ts.

```cpp
template<typename T = double, typename... Opts>
constexpr LeadLagResult<T, 2> design::lead_lag(const LeadLagSpec<T>& spec,
                                               T Ts,
                                               const Opts&... opts);
```

This function puts a lead and a lag in series at one crossover:

$$
C(s) = K_{\text{lead}}\,\frac{s + z_{\text{lead}}}{s + p_{\text{lead}}} \cdot \frac{s + z_{\text{lag}}}{s + p_{\text{lag}}} .
$$

Section 0 is the lead and section 1 the lag. The lag is last because the runtime runs the last section's recursion on the clamped output, and the lag's slow pole is the one that would wind up behind a clamp.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kLoop = design::lead_lag({.phase_max = 0.6, .wc = 20.0, .dc_gain_boost = 10.0}, kTs);
static constinit LeadLagController<float, 2> loop{kLoop};
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `LeadLagSpec<T>` | Lead phase boost φmax, crossover frequency ωc, lag DC gain boost, and margin factor. |
| `Ts` | `T` | Controller sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::lead_lag

Clamps the output `step()` returns. The last section's recursion runs on that clamped output, so a lag's slow pole holds at the clamp instead of charging toward its DC gain. The sections before the last run on their own outputs.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, per input, in the input's units per second.

#### On design::lead_lag

Limits the output's rate. The last section's recursion runs on that clamped output too.

Read more about ActuatorRateLimits →

## Output arguments

Two-section design result (`LeadLagResult`), the lead and then the lag, with the initial limits and Ts.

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

The lead's largest phase advance is at ωc, where its gain is 1. The lag's zero is the margin factor m below ωc, and its DC gain is the boost β:

$$
\alpha = \frac{1 - \sin\varphi_{\max}}{1 + \sin\varphi_{\max}},\qquad
   z_{\text{lead}} = \omega_c\sqrt{\alpha},\qquad p_{\text{lead}} = \frac{\omega_c}{\sqrt{\alpha}},\qquad
   K_{\text{lead}} = \frac{1}{\sqrt{\alpha}},
$$

$$
z_{\text{lag}} = \frac{\omega_c}{m},\qquad p_{\text{lag}} = \frac{z_{\text{lag}}}{\beta},\qquad
   K_{\text{lag}} = 1 .
$$

`LeadLagController` runs each section by Tustin at `Ts`, as `LeadLagResult::to_state_space()` does.

## References

- "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini), lead compensation
- "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini), lag compensation
