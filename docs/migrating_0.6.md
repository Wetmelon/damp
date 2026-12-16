# Migrating to 0.6

0.6 breaks the MPC's weights, the filters' calls, the PLLs' options and the default response of an LQI. This page lists the old spelling and the new one, by topic. The [CHANGELOG](../CHANGELOG.md) has every entry; [design_calls.md](design_calls.md) has each design's options. From 0.4, start with [migrating_0.5.md](migrating_0.5.md).

These compile as before and behave differently, so check them first:

- an `MPCCost` or a soft limit, where the design has limits;
- an `IntegralAction`, which now tracks in feedforward too;
- an `MHE`, whose window grows from its first sample instead of starting full of copies of it;
- `Poles` with several inputs, whose gain is another one with the same poles;
- a sampled notch or band-pass, which is wider near Nyquist;
- `matlab::stepinfo`, which measures from 0 and has a new fourth argument.

## An MPC's weights and soft limits are in the signals' units

`design::mpc`'s cost is on the signals in their own units, as an LQR's is, so a limit that does not bind leaves the law as it was ([#255](https://github.com/Wetmelon/damp/issues/255)). Until 0.5.2 each weight was on its signal over its limits' range s = upper − lower (s = 1 where an end was unbounded, or without a limit). A design whose ranges were all 1 or unbounded is unchanged. An MHE's `StateLimits` is as soft as an MPC's, in the state's units; its noise needs no change. To keep another design's loop, divide its weights:

| 0.5 | 0.6 |
| --- | --- |
| `MPCCost{.Qy = q}` beside `OutputLimits` of range s_y | `MPCCost{.Qy = q / (s_y * s_y)}`; for a matrix, entry (i, j) over s_i·s_j. The same for `TerminalCost::Qy` |
| `MPCCost{.Rdu = r, .Ru = p}` beside `ActuatorLimits` of range s_u, 40 W for one | `MPCCost{.Rdu = r / (s_u * s_u), .Ru = p / (s_u * s_u)}`: `.Ru = 320.0` on 0 … 40 W is `.Ru = 0.2` |
| `.lower_ecr = {a}, .upper_ecr = {b}` of an `OutputLimits`, or a `StateLimits` on an MPC or an MHE, over the range s; left out, 1 | `.softness = {{a * s}, {b * s}}`, the lower ends then the upper ones, in the signal's units; one end alone is `.softness = {.upper = {b * s}}`. Left out it is still 1, now of those units, so give s where s is not about 1 |
| `MPCCost{.ecr_weight = w}` | `MPCCost{.slack_weight = w}` |
| `mpc.last_slack()` and `mhe.last_slack()`, over the limits' range | in the units of the limited signal |

## The QP behind an MPC or an MHE

An MPC's and an MHE's QP holds each limit, l ≤ aᵀz ≤ u, as one row ([#349](https://github.com/Wetmelon/damp/issues/349)). `MPC law{res}` and `Law<kRes, T>` size it themselves; code that names the solver or reads the QP changes:

| 0.5 | 0.6 |
| --- | --- |
| `MPC law{res, design::AdmmSolver<Ctl::NZ1, Ctl::NI1, T>{}}`, `design::AdmmSolver<NZ, NI, T>{settings}` | `MPC law{res, AdmmSolver{}}`, `AdmmSolver{settings}`: the law sizes it, and left out the settings are the defaults in its scalar |
| `design::WarmStartActiveSetSolver<NZ, NI, T>` named in an `MPC` or `MHE` type | `WarmStartActiveSetSolver` |
| `design::ActiveSetSolver`, `design::InteriorPointSolver`, `design::AdmmSettings` | the same in `damp::` |
| `design::AdmmSolver<NV, NI, T> solver;` or `design::WarmStartActiveSetSolver<NV, NI, T> solver;` held on its own | `AdmmSolver<>::On<NV, NI, T>`, `WarmStartActiveSetSolver::On<NV, NI, T>` |
| A solver policy of your own, called with `(H, f, A, b, max_iterations)` | the same call, on rows aᵀz ≤ b, the upper sides then the lower ones; one with state sized on the QP holds it in a member template `On<NV, NI, T>` |
| `solver.solve_active_set(H, f, A, b, n)`, `solver.prepare(H, A)` | `solver.solve_active_set(H, f, rows, bounds, n)`, `solver.prepare(H, rows)`, on a `design::TwoSidedRows` and a `Bounds`; `solver(H, f, A, b, n)` takes rows aᵀz ≤ b as before |
| `res.mpc.A_con(i, j)`, `res.mpc.b_bound(i)`, and the MHE's | `res.mpc.A_con.A(i, j)` with the lower side's slack coefficient in `A_con.lower_last(i)`, and `b_bound.lower(i)`, `b_bound.upper(i)` |
| `res.mpc.B_map`, a row per QP row | a row per bounded output and state step, then the terminal rows |
| `mhe_res.H` | `mhe_res.hessian()`, formed on the call |
| `solver.refactor(factor)` on a `design::WarmStartActiveSetSolver` | gone: an `MHE` runs the solver on its window's own factor. `solver.reset()` factors a new H on the next call |

The QP's status has one name, and `last_status()` is an `UpdateStatus` wherever a runtime has it ([#494](https://github.com/Wetmelon/damp/pull/494)):

| 0.5 | 0.6 |
| --- | --- |
| `mpc.last_status()`, a `design::QPStatus` | `mpc.last_qp_status()` |
| `mhe.last_status() == design::QPStatus::Success` | `mhe.last_qp_status() == design::QPStatus::Success`; `mhe.last_status()` is `UpdateStatus::ok` when the update gave an estimate, `refused` when the prediction stands |

## A design's state-space forms

A controller design's `to_state_space()` is its sampled law, from [r; y] to u, and the continuous law's maps say that they are ([#431](https://github.com/Wetmelon/damp/issues/431)):

| 0.5 | 0.6 |
| --- | --- |
| `to_ss()`, `to_tf()` on `PIDGains`, `PRGains`, `LeadLagGains` and the PR, lead-lag and ADRC results, and `to_tf()` on an SMC's | `to_continuous_state_space()`, `to_continuous_transfer_function()` |
| `to_ss_2dof()` (`PIDGains`, ADRC), `to_tf_ff()` (`PIDGains`) | `to_continuous_state_space_2dof()`, `to_continuous_transfer_function_ff()` |
| `to_discrete_ss()` on a PR or a lead-lag, e to u | `*select(res.to_state_space(), 0, 0)`, the r → u channel |
| `lead_lag_result.to_discrete_ss(method)` | `discretize(res.to_continuous_state_space(), res.Ts, method)` |
| `to_ss()`, `to_tf()` on a Smith predictor's result | the same maps on `res.primary_pid()`, the primary's C(s) |

## The PLLs

A PLL's front-end settings are its design's, checked there and constants on a `Law` ([#405](https://github.com/Wetmelon/damp/issues/405)):

| 0.5 | 0.6 |
| --- | --- |
| `pll.integrator_leak = a;` (`SinglePhasePLL`) | `design::SinglePhase{.integrator_leak = a}` among `design::pll`'s options, from 0 to 1/Ts; at run time `pll.set_gains(res)` with the redesign, and `pll.input().integrator_leak` reads it |
| `pll.sogi_gain = k;` (`DsogiPll`) | `design::PositiveSequence{.sogi_gain = k}`, finite and positive; the same at run time |
| `DsogiPll<T, MSTOGI>` | `design::PositiveSequence{.reject_dc = true}` |
| `SinglePhasePLL<T> pll{design::pll(…)}`, any PLL from one design | the design names its input: `design::SinglePhase{}`, `design::PositiveSequence{}`, or none for `ThreePhasePLL`. Another input's design does not compile |
| `ActuatorLimits{.lower = {-5.0}, .upper = {5.0}}` in `design::pll`, about 50 Hz | `design::FrequencyLimits{.lower = 45.0, .upper = 55.0}`, the frequency itself |
| `pll.loop_filter.limits()`, `pll.loop_filter.set_limits(lim)` | `pll.limits()`, `pll.set_limits({.lower, .upper})`; `pll.loop_filter()` reads the PI |
| `res.nominal_frequency`, `pll.nominal_frequency()` | `res.gains.frequency`, `pll.gains().frequency` |
| `pll.step(x, 0)`, refused | taken, and nothing moves; a negative or non-finite period is refused |

## The filters

Every digital filter's design takes a named spec, then `Ts` ([#206](https://github.com/Wetmelon/damp/issues/206)). The continuous forms take the same spec without `Ts`:

| 0.5 | 0.6 |
| --- | --- |
| `design::lowpass<N>(fc, kTs)`, `lowpass_sections`, `highpass_sections`, `lowpass_1st`, `highpass_1st` | `design::lowpass<N>({.cutoff = fc}, kTs)`, and the same for the others (`CutoffSpec`) |
| `design::butterworth_lowpass<N>(fc, kTs).sys` | `design::lowpass<N>({.cutoff = fc}, kTs).to_state_space()` |
| `design::butterworth_lowpass<N>(fc).sys` | `design::lowpass<N>(design::CutoffSpec{.cutoff = fc}).tf.to_state_space()`, an optional |
| `design::lowpass(tf, kTs)`, a continuous transfer function by Tustin | `design::to_coeffs(tf, kTs)` for order 1 or 2, run by `FirstOrderSection` or `Biquad`. Above that, `design::second_order_sections(to_transfer_function(*discretize(*tf.to_state_space(), kTs, DiscretizationMethod::Tustin)), kTs)`, run by `BiquadCascade` |
| `design::FirstOrderCoeffs`, `design::SecondOrderCoeffs`, `design::FirDesignResult` | `design::FirstOrderSectionResult`, `design::BiquadResult`, `design::FirResult` |
| `res.to_state_space(kTs)` on a filter's design | `res.to_state_space()`: the result holds its `Ts`, as does one built by hand, `design::BiquadResult<T>{.b0 = …, .Ts = kTs}`, which a runtime refuses without |
| `design::second_order_sections(tf)` | `design::second_order_sections(tf, kTs)` |
| `#include "damp/filters/biquad.hpp"` or `lowpass.hpp` for a design | `#include "damp/filters/iir_design.hpp"`, or `second_order_sections.hpp` for `design::second_order_sections` |
| `design::lowpass_2nd(fc, Q, kTs)`, `highpass_2nd` | `design::lowpass_2nd({.cutoff = fc, .Q = Q}, kTs)` (`SecondOrderSpec`) |
| `design::notch(f0, Q, kTs)`, `bandpass`, `allpass` | `design::notch({.center = f0, .Q = Q}, kTs)` (`ResonanceSpec`) |
| `design::peaking(f0, Q, gain_db, kTs)`, `design::lowshelf(fc, gain_db, kTs, Q)`, `highshelf` | `design::peaking({.frequency = f0, .gain_db = gain_db, .Q = Q}, kTs)`, the shelves alike (`EqualizerSpec`) |
| `design::sogi(f0, alpha, kTs)`, `mstogi` | `design::sogi({.frequency = f0, .gain = alpha}, kTs)` (`SOGISpec`) |
| `design::pade_delay_1st(T_delay, kTs)`, `pade_delay_2nd` | `design::pade_delay_1st({.delay = T_delay}, kTs)` (`DelaySpec`) |
| `design::fir<M>(n, fc, kTs, type, window)` | `design::fir<M>({.taps = n, .cutoff = fc, .type = type, .window = window}, kTs)` (`FirSpec`) |
| `design::fir<M>(n, f_lo, f_hi, kTs, type, window)` | `design::fir<M>(design::FirBandSpec{.taps = n, .lower = f_lo, .upper = f_hi, .type = type, .window = window}, kTs)` |

A filter's runtime is built from its design, or deploys as `Law<kRes, T>`, and takes a redesign with `set_gains`, its delay line kept ([#206](https://github.com/Wetmelon/damp/issues/206), [#405](https://github.com/Wetmelon/damp/issues/405)):

| 0.5 | 0.6 |
| --- | --- |
| `y = filter(x)` on `LowPass`, `FirstOrderSection`, `Biquad`, `BiquadCascade`, `FirFilter`, `NlmsFilter`, `Delay`, `MedianFilter`, `MovingAverage`, `SOGI` and `MSTOGI` | `y = filter.step(x)`; `SOGI` and `MSTOGI` take `filter.step(x, {.frequency = f, .gain = alpha}, Ts)` |
| `LowPass<N, T> lpf{fc, kTs};` | `LowPass lpf{design::lowpass<N>({.cutoff = fc}, kTs)};` |
| `biquad.set_coefficients(c)` | `biquad.set_gains(c)`; on a `BiquadCascade`, `cascade.set_gains(res)` for every section, and `set_section(i, c)` as before |
| `fir.init(des)` | `fir.set_gains(des)`, which keeps the delay line; `fir.reset()` clears it |
| `fir.init(coeffs, n)` | `fir.set_gains(design::FirResult<M, T>{…})`, the coefficients in its `b`, their number in its `n_taps` and the period in its `Ts` |
| `cascade.reset_identity()` | `cascade = BiquadCascade<NS, T>{};` |
| `nlms.coefficients()` | `nlms.coefficients(kTs)`, the period of the filter that runs them |
| `SogiFll fll{f0, kTs, k, fll_gain, band};` | `SOGIFLL fll{design::sogi_fll({.frequency = f0, .gain = k, .fll_gain = fll_gain}, kTs, band)};` A band end that is not positive is refused, where it meant the default: leave it out |
| `fll.step(x)` [rad/s], `fll.frequency_hz()`, `fll.frequency_rad()` (`SogiFll`) | `fll.step(x)` [Hz], `fll.frequency()` [Hz] |
| `design::state_variable_filter(w, kTs)`, w in rad/s | `design::state_variable_filter({.corner = w / (2π)}, kTs)`, in Hz |
| `filter.time_constant()` (`ComplementaryFilter`), `res.tau` (`ComplementaryResult`) | `filter.gains().tau`, `res.gains.tau` |
| `ComplementaryFilter<T, T> f{design::complementary({.tau = t})};` | `ComplementaryFilter<T, T> f{design::complementary({.tau = t}, design::ScalarEstimate{})};` |
| `SogiFll`, `DsogiPll`, `RlsGains`, `RlsLimits`, `RlsResult`, `RlsState`, `ClassicalDobSpec`, `ClassicalDobResult` | `SOGIFLL`, `DSOGIPLL`, `RLSGains`, `RLSLimits`, `RLSResult`, `RLSState`, `ClassicalDOBSpec`, `ClassicalDOBResult` |
| `RobustExactDifferentiator d{L, kTs, lambda0, lambda1};` | `RobustExactDifferentiator d{design::exact_differentiator({.second_derivative = L, .lambda0 = lambda0, .lambda1 = lambda1}, kTs)};` |
| `delay.init(n)`, `delay.init(seconds, kTs)` | `delay.set_delay(n)`, `delay.set_delay(seconds, kTs)`, which keep the samples held and return false past `MaxDelay − 1` samples, where `init(n)` clamped; `delay.reset()` clears them |
| `nlms.init(n, mu, eps)` | `nlms.set_gains({.taps = n, .step_size = mu, .regularization = eps})`, `[[nodiscard]] bool`: false out of range, where `init` clamped. The weights are kept at the same length; `nlms.reset()` clears them |
| `eskf.set_accel_gate(g);`, `eskf.set_measurement_noise(R);` (`ESKFOrientationFilter`) | `[[nodiscard]] bool`: false where the value is refused, nothing changed |

## The measures of a response

The measures of a response have descriptive names, and their settling band is named ([#364](https://github.com/Wetmelon/damp/issues/364)). `matlab::lsiminfo` is called as before. `matlab::stepinfo` takes MATLAB®'s `yinit` before the threshold and measures from it, 0 unless given ([#505](https://github.com/Wetmelon/damp/issues/505)):

| 0.5 | 0.6 |
| --- | --- |
| `matlab::stepinfo(y, t, yfinal, 0.05)` | `matlab::stepinfo(y, t, yfinal, 0.0, 0.05)`; `y.front()` as the fourth argument measures the rise, the settling time and the overshoot as 0.5 did. The old call still compiles, with 0.05 as `yinit` |
| `analysis::stepinfo(y, t, yfinal, 0.05)`, `analysis::stepinfo(sys, time)` | `analysis::step_info(y, t, y_final, {.fraction = 0.05})`, `analysis::step_info(sys, time)` |
| `analysis::lsiminfo(y, t, yfinal, 0.05)`, `analysis::LsimInfo<T>` | `analysis::response_info(y, t, y_final, {.fraction = 0.05})`, `analysis::ResponseInfo<T>` |

## Integral action tracks in feedforward

An `IntegralAction` tracks y_ref in feedforward too, through the model's steady state ([#391](https://github.com/Wetmelon/damp/issues/391)). The gain, the poles and the rejection of a load are the same. A step in y_ref now steps the command at once, and the integrators carry only what the model misses. The response of 0.5.2 is `.reference_weight = 0.0`.

| 0.5 | 0.6 |
| --- | --- |
| `design::IntegralAction{.Q = q}`, the integrators alone | `design::IntegralAction{.Q = q, .reference_weight = 0.0}` for the same response; without it, the feedforward is added |
| `matlab::lqi`, `matlab::lqgtrack` | the same: they pass a weight of 0 |
| `LQI<NX, NU, NI, T, NY>` and `LQGI<…>` spelled out | the same names; as a `StateFeedback<…>`, NZ is NI |
| A `StateFeedbackResult` with integrators spelled out, NZ = 0 | NZ = NI: let it deduce |
| More integrators than inputs: a failed design | does not compile |
| `SteadyStateTarget target{res.target}` | internal: the law holds and runs its target, and `res.target` has the maps |
| `#include "damp/design/steady_state_target.hpp"` | `"damp/design/tracked_outputs.hpp"` for `TrackedOutputs` |
| An output listed out of range or twice (`TrackedOutputs`, a disturbance model, an `IntegralAction`, `Measures`), or an MPC's full list out of order: `DesignStatus::bad_weights` | `DesignStatus::bad_output_lists` |
| `res.target.target_r`, `law.target.target_r` | `res.target.target_y_ref`, `law.target.target_y_ref` |
| The outputs listed in the disturbance model, `InputDisturbance{.outputs = {0}, .walk = q}` | the same, or `TrackedOutputs{{0}}, InputDisturbance{.walk = q}` |

## A notch or a band-pass is center/Q wide

A sampled `design::notch` or `design::bandpass` is center/Q wide at −3 dB at any center ([#504](https://github.com/Wetmelon/damp/issues/504)). In 0.5 it narrowed toward Nyquist: by 1.6 % with the center at a twentieth of the sample rate, by a quarter at a fifth. One whose bandwidth reaches Nyquist is refused (`invalid_parameter`). To keep a filter as it was, raise its Q to π·f₀·Ts / atan(sin(2π·f₀·Ts) / (2Q)).

## A model inverse's preview

`design::output_inverse` reports what a preview too short costs at the output ([#490](https://github.com/Wetmelon/damp/issues/490)):

| 0.5 | 0.6 |
| --- | --- |
| `res.truncation`, the weight of the first sample past the preview | `res.output_miss`, the most the trajectory misses a unit step past the preview by. It can pass 1, so set any threshold again |
