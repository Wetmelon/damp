# Migrating to 0.6

Version 0.6 breaks the scaling of MPC weights, the calls of the digital filters, the options of the PLLs, and the default step response of an LQI. This page gives the old spelling and the new one, by topic. The [CHANGELOG](../CHANGELOG.md) has every entry, and [design_calls.md](design_calls.md) has the options of each design. If you are upgrading from 0.4, start with [the 0.5 notes](https://github.com/Wetmelon/damp/blob/v0.7.1/docs/migrating_0.5.md).

Check these first. The code compiles as before and **behaves differently**:

- an `MPCCost` or a soft limit, in a design that has limits;
- an `IntegralAction`, which now also adds steady-state feedforward of the reference by default;
- an `MHE`, whose window now grows from the first sample instead of starting full of copies of it;
- `Poles` on a plant with several inputs, which now gives a different gain with the same poles;
- a sampled notch or band-pass, which is now wider near Nyquist;
- `matlab::stepinfo`, which now measures from 0 by default and takes the initial value `yinit` as its fourth argument.

## An MPC's weights and soft limits are in the signals' units

The cost of `design::mpc` is now on each signal in its own units, as the cost of an LQR is, so a limit that does not bind leaves the law as it was ([#255](https://github.com/Wetmelon/damp/issues/255)). Up to 0.5.2, each weight was on its signal divided by the range of its limits, `s = upper − lower` (`s = 1` where an end was unbounded, or without a limit). A design whose ranges were all 1 or unbounded is unchanged. The softness of a `StateLimits` on an `MHE` is now in the state's units too, and the MHE's noise needs no change. To keep the response of any other 0.5 design, rescale its weights:

| 0.5 | 0.6 |
| --- | --- |
| `MPCCost{.Qy = q}` with `OutputLimits` of range `s_y` | `MPCCost{.Qy = q / (s_y * s_y)}`; for a matrix, divide entry `(i, j)` by `s_i · s_j`. Apply the same scaling to `TerminalCost::Qy` |
| `MPCCost{.Rdu = r, .Ru = p}` with `ActuatorLimits` of range `s_u` (e.g., `40 W`) | `MPCCost{.Rdu = r / (s_u * s_u), .Ru = p / (s_u * s_u)}` (e.g., `.Ru = 320.0` on `[0, 40] W` becomes `.Ru = 0.2`) |
| `.lower_ecr = {a}, .upper_ecr = {b}` on `OutputLimits`, or on the `StateLimits` of an MPC or an MHE (relative to the range `s`; default `1`) | `.softness = {.lower = {a * s}, .upper = {b * s}}`, in the signal's units. One end alone is `.softness = {.upper = {b * s}}`. The default is still `1`, now in those units, so give `s` where the range is not about 1 |
| `MPCCost{.ecr_weight = w}` | `MPCCost{.slack_weight = w}` |
| `mpc.last_slack()` and `mhe.last_slack()`, relative to the range of the limits | In the units of the limited signal |

## The QP behind an MPC or an MHE

The QP of an MPC or an MHE now holds each limit `l ≤ aᵀz ≤ u` as one row ([#349](https://github.com/Wetmelon/damp/issues/349)). `MPC law{res}` and `Law<kRes, T>` size it themselves. Code that names a QP solver or reads the QP's matrices changes:

| 0.5 | 0.6 |
| --- | --- |
| `MPC law{res, design::AdmmSolver<Ctl::NZ1, Ctl::NI1, T>{}}`, `design::AdmmSolver<NZ, NI, T>{settings}` | `MPC law{res, AdmmSolver{}}`, `AdmmSolver{settings}`: the law sizes the solver, and settings left out are the defaults in the law's scalar |
| `design::WarmStartActiveSetSolver<NZ, NI, T>` in an `MPC` or `MHE` type | `WarmStartActiveSetSolver` |
| `design::ActiveSetSolver`, `design::InteriorPointSolver`, `design::AdmmSettings` | Moved to `damp::` |
| Standalone `design::AdmmSolver<NV, NI, T>` or `design::WarmStartActiveSetSolver<NV, NI, T>` | `AdmmSolver<>::On<NV, NI, T>`, `WarmStartActiveSetSolver::On<NV, NI, T>` |
| Custom solver policy called with `(H, f, A, b, max_iterations)` | The same call, on one-sided rows `aᵀz ≤ b`, the upper sides then the lower ones. A solver with state sized on the QP holds it in a member template `On<NV, NI, T>` |
| `solver.solve_active_set(H, f, A, b, n)`, `solver.prepare(H, A)` | `solver.solve_active_set(H, f, rows, bounds, n)`, `solver.prepare(H, rows)` on a `design::TwoSidedRows` and a `Bounds`. `solver(H, f, A, b, n)` still takes one-sided rows `aᵀz ≤ b` |
| `res.mpc.A_con(i, j)`, `res.mpc.b_bound(i)`, and the same on an MHE | `res.mpc.A_con.A(i, j)`, with the slack coefficient of the lower side in `A_con.lower_last(i)`, and `b_bound.lower(i)`, `b_bound.upper(i)` |
| `res.mpc.B_map`, one row per QP row | One row per bounded output and state step, then the terminal rows |
| `mhe_res.H` | `mhe_res.hessian()`, formed on the call |
| `solver.refactor(factor)` on `design::WarmStartActiveSetSolver` | Removed: an `MHE` runs the solver on the factor of its own window. After `solver.reset()`, the next call factors `H` again |

The status of the QP now has one name on both runtimes, and `last_status()` is an `UpdateStatus` wherever a runtime has it ([#494](https://github.com/Wetmelon/damp/pull/494)):

| 0.5 | 0.6 |
| --- | --- |
| `mpc.last_status()` (returned `design::QPStatus`) | `mpc.last_qp_status()` |
| `mhe.last_status() == design::QPStatus::Success` | `mhe.last_qp_status() == design::QPStatus::Success`; `mhe.last_status()` is now `UpdateStatus::ok` when the update gave an estimate, and `UpdateStatus::refused` when the prediction stands |

## A design's state-space forms

The `to_state_space()` of a controller design is now its sampled law, from `[r; y]` to `u`. The methods that return the continuous law have `continuous` in their names ([#431](https://github.com/Wetmelon/damp/issues/431)):

| 0.5 | 0.6 |
| --- | --- |
| `to_ss()`, `to_tf()` on `PIDGains`, `PRGains`, `LeadLagGains`, PR/lead-lag/ADRC results, and `to_tf()` on the SMC result | `to_continuous_state_space()`, `to_continuous_transfer_function()` |
| `to_ss_2dof()` (`PIDGains`, ADRC), `to_tf_ff()` (`PIDGains`) | `to_continuous_state_space_2dof()`, `to_continuous_transfer_function_ff()` |
| `to_discrete_ss()` on PR or lead-lag (`e → u`) | `*select(res.to_state_space(), 0, 0)` (the `r → u` channel) |
| `lead_lag_result.to_discrete_ss(method)` | `discretize(res.to_continuous_state_space(), res.Ts, method)` |
| `to_ss()`, `to_tf()` on `SmithPredictorResult` | The same continuous methods on `res.primary_pid()`, the primary `C(s)` |

## The PLLs

The front-end settings of a PLL are now options of `design::pll`. The design checks them, and they are constants on a `Law` ([#405](https://github.com/Wetmelon/damp/issues/405)):

| 0.5 | 0.6 |
| --- | --- |
| `pll.integrator_leak = a;` (`SinglePhasePLL`) | `design::SinglePhase{.integrator_leak = a}` among the options of `design::pll`, from 0 to `1/Ts`. At run time, change it with `pll.set_gains(res)` and read it with `pll.input().integrator_leak` |
| `pll.sogi_gain = k;` (`DsogiPll`) | `design::PositiveSequence{.sogi_gain = k}`, finite and positive. At run time, change it with `pll.set_gains(res)` |
| `DsogiPll<T, MSTOGI>` | `design::PositiveSequence{.reject_dc = true}` |
| `SinglePhasePLL<T> pll{design::pll(…)}`, any PLL from one design | The design names its input: `design::SinglePhase{}`, `design::PositiveSequence{}`, or neither for `ThreePhasePLL`. A PLL does not compile on the design of another input |
| `ActuatorLimits{.lower = {-5.0}, .upper = {5.0}}` in `design::pll`, the offset from 50 Hz | `design::FrequencyLimits{.lower = 45.0, .upper = 55.0}`, the frequency itself in Hz |
| `pll.loop_filter.limits()`, `pll.loop_filter.set_limits(lim)` | `pll.limits()`, `pll.set_limits({.lower, .upper})`; `pll.loop_filter()` reads the PI |
| `res.nominal_frequency`, `pll.nominal_frequency()` | `res.gains.frequency`, `pll.gains().frequency` |
| `pll.step(x, 0)`, refused | Accepted, and nothing moves. A negative or non-finite period is refused |

## The filters

The design of every digital filter now takes a named spec, then `Ts` ([#206](https://github.com/Wetmelon/damp/issues/206)). The continuous forms take the same spec without `Ts`:

| 0.5 | 0.6 |
| --- | --- |
| `design::lowpass<N>(fc, kTs)`, `lowpass_sections`, `highpass_sections`, `lowpass_1st`, `highpass_1st` | `design::lowpass<N>({.cutoff = fc}, kTs)`, and the same for the others (`CutoffSpec`) |
| `design::butterworth_lowpass<N>(fc, kTs).sys` | `design::lowpass<N>({.cutoff = fc}, kTs).to_state_space()` |
| `design::butterworth_lowpass<N>(fc).sys` | `design::lowpass<N>(design::CutoffSpec{.cutoff = fc}).tf.to_state_space()`, an `optional` |
| `design::lowpass(tf, kTs)`, a continuous transfer function by Tustin | `design::to_coeffs(tf, kTs)` for order 1 or 2, run by `FirstOrderSection` or `Biquad`. For higher orders, `design::second_order_sections(to_transfer_function(*discretize(*tf.to_state_space(), kTs, DiscretizationMethod::Tustin)), kTs)`, run by `BiquadCascade` |
| `design::FirstOrderCoeffs`, `design::SecondOrderCoeffs`, `design::FirDesignResult` | `design::FirstOrderSectionResult`, `design::BiquadResult`, `design::FirResult` |
| `res.to_state_space(kTs)` on a filter design result | `res.to_state_space()`: the result holds its `Ts`. Give one built by hand its `Ts` too, `design::BiquadResult<T>{.b0 = …, .Ts = kTs}`: a runtime refuses one without it |
| `design::second_order_sections(tf)` | `design::second_order_sections(tf, kTs)` |
| `#include "damp/filters/biquad.hpp"` or `lowpass.hpp` for filter designs | `#include "damp/filters/iir_design.hpp"` (or `second_order_sections.hpp` for `design::second_order_sections`) |
| `design::lowpass_2nd(fc, Q, kTs)`, `highpass_2nd` | `design::lowpass_2nd({.cutoff = fc, .Q = Q}, kTs)` (`SecondOrderSpec`) |
| `design::notch(f0, Q, kTs)`, `bandpass`, `allpass` | `design::notch({.center = f0, .Q = Q}, kTs)` (`ResonanceSpec`) |
| `design::peaking(f0, Q, gain_db, kTs)`, `design::lowshelf(fc, gain_db, kTs, Q)`, `highshelf` | `design::peaking({.frequency = f0, .gain_db = gain_db, .Q = Q}, kTs)`, and the same for the shelves (`EqualizerSpec`) |
| `design::sogi(f0, alpha, kTs)`, `mstogi` | `design::sogi({.frequency = f0, .gain = alpha}, kTs)` (`SOGISpec`) |
| `design::pade_delay_1st(T_delay, kTs)`, `pade_delay_2nd` | `design::pade_delay_1st({.delay = T_delay}, kTs)` (`DelaySpec`) |
| `design::fir<M>(n, fc, kTs, type, window)` | `design::fir<M>({.taps = n, .cutoff = fc, .type = type, .window = window}, kTs)` (`FirSpec`) |
| `design::fir<M>(n, f_lo, f_hi, kTs, type, window)` | `design::fir<M>(design::FirBandSpec{.taps = n, .lower = f_lo, .upper = f_hi, .type = type, .window = window}, kTs)` |

A filter's runtime is now built from its design, or deployed as `Law<kRes, T>`. It ticks with `step()`, and `set_gains()` gives it a new design and keeps its delay line ([#206](https://github.com/Wetmelon/damp/issues/206), [#405](https://github.com/Wetmelon/damp/issues/405)):

| 0.5 | 0.6 |
| --- | --- |
| `y = filter(x)` on `LowPass`, `FirstOrderSection`, `Biquad`, `BiquadCascade`, `FirFilter`, `NlmsFilter`, `Delay`, `MedianFilter`, `MovingAverage`, `SOGI`, and `MSTOGI` | `y = filter.step(x)` (for `SOGI` and `MSTOGI`, `filter.step(x, {.frequency = f, .gain = alpha}, Ts)`) |
| `LowPass<N, T> lpf{fc, kTs};` | `LowPass lpf{design::lowpass<N>({.cutoff = fc}, kTs)};` |
| `biquad.set_coefficients(c)` | `biquad.set_gains(c)`. On a `BiquadCascade`, `cascade.set_gains(res)` sets every section, and `set_section(i, c)` sets one as before |
| `fir.init(des)` | `fir.set_gains(des)`, which keeps the delay line; `fir.reset()` clears it |
| `fir.init(coeffs, n)` | `fir.set_gains(design::FirResult<M, T>{…})`, with the coefficients in `.b`, their number in `.n_taps`, and the period in `.Ts` |
| `cascade.reset_identity()` | `cascade = BiquadCascade<NS, T>{};` |
| `nlms.coefficients()` | `nlms.coefficients(kTs)`, with the period of the filter that runs them |
| `SogiFll fll{f0, kTs, k, fll_gain, band};` | `SOGIFLL fll{design::sogi_fll({.frequency = f0, .gain = k, .fll_gain = fll_gain}, kTs, band)};` A band end that is not positive is now refused, where it used to mean the default. Leave it out for the default |
| `fll.step(x)` [rad/s], `fll.frequency_hz()`, `fll.frequency_rad()` (`SogiFll`) | `fll.step(x)` [Hz], `fll.frequency()` [Hz] |
| `design::state_variable_filter(w, kTs)`, `w` in rad/s | `design::state_variable_filter({.corner = w / (2π)}, kTs)`, in Hz |
| `filter.time_constant()` (`ComplementaryFilter`), `res.tau` (`ComplementaryResult`) | `filter.gains().tau`, `res.gains.tau` |
| `ComplementaryFilter<T, T> f{design::complementary({.tau = t})};` | `ComplementaryFilter<T, T> f{design::complementary({.tau = t}, design::ScalarEstimate{})};` |
| `SogiFll`, `DsogiPll`, `RlsGains`, `RlsLimits`, `RlsResult`, `RlsState`, `ClassicalDobSpec`, `ClassicalDobResult` | `SOGIFLL`, `DSOGIPLL`, `RLSGains`, `RLSLimits`, `RLSResult`, `RLSState`, `ClassicalDOBSpec`, `ClassicalDOBResult` |
| `RobustExactDifferentiator d{L, kTs, lambda0, lambda1};` | `RobustExactDifferentiator d{design::exact_differentiator({.second_derivative = L, .lambda0 = lambda0, .lambda1 = lambda1}, kTs)};` |
| `delay.init(n)`, `delay.init(seconds, kTs)` | `delay.set_delay(n)`, `delay.set_delay(seconds, kTs)`, which keep the samples held and return `false` past `MaxDelay − 1` samples, where `init(n)` clamped. `delay.reset()` clears the samples |
| `nlms.init(n, mu, eps)` | `nlms.set_gains({.taps = n, .step_size = mu, .regularization = eps})`, `[[nodiscard]] bool`: `false` out of range, where `init` clamped. The weights are kept if the length is the same; `nlms.reset()` clears them |
| `eskf.set_accel_gate(g);`, `eskf.set_measurement_noise(R);` (`ESKFOrientationFilter`) | The same calls, now `[[nodiscard]] bool`: `false` when the value is refused, with nothing changed |

## The measures of a response

The functions that measure a response have descriptive names, and their settling band is a named argument ([#364](https://github.com/Wetmelon/damp/issues/364)). `matlab::lsiminfo` is called as before. `matlab::stepinfo` now takes MATLAB®'s `yinit` before the threshold and measures from it, 0 unless given ([#505](https://github.com/Wetmelon/damp/issues/505)):

| 0.5 | 0.6 |
| --- | --- |
| `matlab::stepinfo(y, t, yfinal, 0.05)` | `matlab::stepinfo(y, t, yfinal, 0.0, 0.05)`. With `y.front()` as the fourth argument, the rise, the settling time, and the overshoot are measured as in 0.5. The old call still compiles, and reads `0.05` as `yinit` |
| `analysis::stepinfo(y, t, yfinal, 0.05)`, `analysis::stepinfo(sys, time)` | `analysis::step_info(y, t, y_final, {.fraction = 0.05})`, `analysis::step_info(sys, time)` |
| `analysis::lsiminfo(y, t, yfinal, 0.05)`, `analysis::LsimInfo<T>` | `analysis::response_info(y, t, y_final, {.fraction = 0.05})`, `analysis::ResponseInfo<T>` |

## Integral action tracks in feedforward

An `IntegralAction` now also tracks `y_ref` in feedforward, through the steady state of the model ([#391](https://github.com/Wetmelon/damp/issues/391)). The gain, the poles, and the rejection of a load are unchanged. A step in `y_ref` now steps the command at once, and the integrators correct only what the model misses. Set `.reference_weight = 0.0` for the response of 0.5.2:

| 0.5 | 0.6 |
| --- | --- |
| `design::IntegralAction{.Q = q}`, the integrators alone | `design::IntegralAction{.Q = q, .reference_weight = 0.0}` for the same response. The default, 1, adds the feedforward |
| `matlab::lqi`, `matlab::lqgtrack` | Unchanged: they pass a `.reference_weight` of 0 |
| `LQI<NX, NU, NI, T, NY>` and `LQGI<…>` written out | The same names. Written as a `StateFeedback<…>`, `NZ` is now `NI` |
| A `StateFeedbackResult` with integrators written out, `NZ = 0` | `NZ` is now `NI`; let `auto` deduce it |
| More integrators than inputs: a failed design | Does not compile |
| `SteadyStateTarget target{res.target}` | Now internal (`damp::detail`): the law holds and runs its own target, and `res.target` still has the maps |
| `#include "damp/design/steady_state_target.hpp"` | `#include "damp/design/tracked_outputs.hpp"` for `TrackedOutputs` |
| An output listed out of range or twice (`TrackedOutputs`, a disturbance model, an `IntegralAction`, `Measures`), or the full list of an MPC out of order: `DesignStatus::bad_weights` | `DesignStatus::bad_output_lists` |
| `res.target.target_r`, `law.target.target_r` | `res.target.target_y_ref`, `law.target.target_y_ref` |
| The outputs listed in the disturbance model, `InputDisturbance{.outputs = {0}, .walk = q}` | The same, or `TrackedOutputs{{0}}, InputDisturbance{.walk = q}` |

## A notch or a band-pass is center/Q wide

A sampled `design::notch` or `design::bandpass` is now `center/Q` wide at −3 dB for any center ([#504](https://github.com/Wetmelon/damp/issues/504)). In 0.5, the bandwidth narrowed toward Nyquist: by 1.6% with the center at a twentieth of the sample rate, and by a quarter at a fifth. A filter whose bandwidth reaches Nyquist is now refused (`invalid_parameter`). To keep the bandwidth of a 0.5 filter, raise its `Q` to `π·f₀·Ts / atan(sin(2π·f₀·Ts) / (2Q))`.

## A model inverse's preview

`design::output_inverse` now reports the output error that a preview too short causes ([#490](https://github.com/Wetmelon/damp/issues/490)):

| 0.5 | 0.6 |
| --- | --- |
| `res.truncation`, the weight of the first sample past the preview | `res.output_miss`, the largest output error for a unit step that enters at the end of the preview. It can exceed 1, so choose any threshold again |

## 0.6.1: the MARG filter's local field

`ESKFOrientationFilter::step` with a magnetometer has no defaults for gravity and the local field ([#516](https://github.com/Wetmelon/damp/issues/516)). The default field, level and of magnitude 1, matched no magnetometer, and pulled the tilt of a filter that read a real one:

| 0.6.0 | 0.6.1 |
| --- | --- |
| `filt.step(accel, gyro, mag, dt)` or `filt.step(accel, gyro, mag, dt, g_nav)` | `filt.step(accel, gyro, mag, dt, g_nav, m_nav)`, with `g_nav = gravity_nav(NavFrame::ENU, kStandardGravity<float>)` and `m_nav` the local field in the navigation frame, in the magnetometer's units |
