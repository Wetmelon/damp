# design::classical_dob

Designs a classical disturbance observer (Ohnishi's DOB, Pₙ⁻¹·Q), which adds to an existing controller an estimate of the disturbance at the plant's input. It forms that estimate from a nominal plant model and a low-pass Q filter, and subtracts it from the command. `design::dob` is the observer that takes a bandwidth and no plant model, and `design::eso` the extended-state observer (ADRC is that observer plus a PD law). The result runs on `ClassicalDOB`, `ClassicalDOB dob{res.as<float>()}` or `Law<kRes, float>`: each tick `u = dob.step(y, u_command)`.

Header <damp/estimation/dob.hpp>, Category Estimation

## Description

- `design::classical_dob<NQ>(sys, [Ts,] spec, opts...);`: Designs the classical disturbance observer of a continuous nominal plant sampled at Ts, with a Q filter of NQ first-order sections.

```cpp
template<size_t NQ = 1, size_t NX, typename T, size_t NW, size_t NV, typename Spec = detail::Unspelled, typename... Opts>
constexpr auto design::classical_dob(const StateSpace<NX, 1, 1, T, NW, NV>& plant,
                                     T Ts,
                                     const Spec& spec = Spec{},
                                     const Opts&... opts);

template<size_t NQ = 1, size_t NX, typename T, size_t NW, size_t NV, typename Spec = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Spec>)
constexpr auto design::classical_dob(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                                     const Spec& spec = Spec{},
                                     const Opts&... opts);
```

With d the disturbance at the plant's input,

$$
y = P\,(u + d), \qquad \hat d = Q\,(P_n^{-1} y - u) \approx Q\,d, \qquad
   u = u_{\text{command}} - \hat d ,
$$

and the estimate is exact at DC when $P = P_n$.

The plant is discretized by ZOH at Ts. Pₙ is the sampled plant with its one-sample delay removed, and the runtime supplies that delay by feeding Q the previous command. Q is NQ first-order sections with unity DC gain, $\bigl((1 - p)/(1 - p z^{-1})\bigr)^{NQ}$ with $p = e^{-\omega_q T_s}$.

The filter on y, Q·Pₙ⁻¹, has a pole at every zero of the sampled plant, so those zeros must lie inside the unit circle. Sampling adds zeros of its own:

- A plant of relative degree two has one near z = −1. For a pure double integrator it is on the unit circle, and the design is refused. For 1/(s(s+1)) it is just inside, z₀ = −0.997 at Ts = 0.01, and the design passes. The filter on y then amplifies noise near the Nyquist frequency by about 1/(1 − |z₀|), which more sections of Q attenuate.

- A plant of relative degree three or more has one outside, and the design is refused. Give such a plant a nominal model of lower order with the same DC gain.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kDob = design::classical_dob<2>(plant, kTs, design::ClassicalDOBSpec{.q_bandwidth = 200.0}, design::DisturbanceLimits{.lower = {-3.0}, .upper = {3.0}});
static constinit ClassicalDOB dob{kDob.as<float>()};
// each tick: u = dob.step(y, u_command);
```

#### Without `Ts`

Designs the classical disturbance observer of a discrete nominal plant at its own Ts, with the poles of Q at exp(−ωq·Ts).

It takes the plant's own model, at its own period, in place of the ZOH model at Ts. The rest is the sampled form's, its other errors included.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NQ` | template argument, `size_t`, default `1` | The number of first-order sections of Q (≥ 1). |
| `sys` | `StateSpace<NX, 1, 1, T, NW, NV>` | With `Ts`: The continuous SISO nominal plant, strictly proper (D = 0). Without `Ts`: The discrete SISO nominal plant, strictly proper (D = 0). |
| `Ts` | `T` | The period the observer runs at [s], finite and positive. |
| `spec` | `ClassicalDOBSpec` | The Q filter's corner, a `ClassicalDOBSpec`. |
| `opts` | `Opts...` | The options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `DisturbanceLimits`: Bounds the disturbance estimate d̂, per disturbance state, in d's units.
Read more about DisturbanceLimits →

## Output arguments

The design, a `ClassicalDOBResult`, with the filters Fy and Fu, the plant's polynomials, Q's step, and the limits.

| Member | Meaning |
| --- | --- |
| `gains` | Q-filter corner frequency ωq. |
| `fy_num` | Measurement filter Fy = Q·Pₙ⁻¹ numerator Qn·An (in z⁻¹). |
| `fy_den` | Measurement filter Fy denominator Qd·Bn (in z⁻¹). |
| `fu_num` | Input filter Fu = Q numerator Qn (in z⁻¹). |
| `fu_den` | Input filter Fu denominator Qd (in z⁻¹). |
| `pn_num` | Nominal plant numerator Bn (in z⁻¹, one-sample delay stripped); denominator of Pₙ⁻¹. |
| `pn_den` | Nominal plant denominator An (in z⁻¹); numerator of Pₙ⁻¹. |
| `q_step` | Per-section smoothing step 1 − p for each of the NQd − 1 Q sections: s ← s + (1 − p)·(x − s). |
| `Ts` | The period the filters run at [s]: the discrete plant's own, or the one a continuous plant was sampled at. |
| `limits` | Clamp box applied to d̂ (from `DisturbanceLimits`; unbounded if omitted). |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `ClassicalDOB`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | The plant is not continuous, or Ts is not finite and positive. Without `Ts`: The plant is not discrete. |
| `bad_weights` | An entry of the plant is not finite. |
| `invalid_parameter` | `q_bandwidth` is not finite and positive; the plant has feedthrough (D ≠ 0); or the `DisturbanceLimits` is not a box (an end is NaN or ±Inf, or the lower end is above the upper one). |
| `singular` | The sampled plant has no causal inverse, as a leading coefficient is zero to rounding. |
| `not_stabilizable` | A zero of the sampled plant is on or outside the unit circle, and would be a pole of the filter on y. |

## Algorithm

The runtime runs Pₙ⁻¹ in direct form II on the plant's polynomials, subtracts the previous command, then runs Q as its NQ first-order sections, each s ← s + (1 − p)·(x − s) with the design's step 1 − p. The result is that of the design's two filters, Fy(y) − Fu(u), to rounding. Q expanded to one direct form, $(1 - p z^{-1})^{NQ}$, would leave its DC gain to rounding in float for a slow Q of two sections or more, with $\omega_q T_s$ below about 10⁻².

## References

- "Disturbance Observer-Based Control" (S. Li et al., CRC Press, 2016)
- "Robust Motion Control by Disturbance Observer" (Ohnishi et al., 1996)
