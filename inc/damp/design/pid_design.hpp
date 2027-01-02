// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pid_design.hpp
 * @brief Designs a PID from a tuning rule on a model, or from gains you have, deployed at Ts:
 *        design::pid.
 *
 * @defgroup pid_design PID Design
 * @brief One design call: design::pid(model, Ts, rule, opts...) → PIDResult → PIDController
 *
 * The model is what you know of the plant: a first-order-plus-dead-time fit (FOPDT), a relay
 * test's ultimate point (Ultimate), or a continuous StateSpace or TransferFunction. The rule turns
 * it into gains, and Ts deploys them. A discrete StateSpace, or the closed inner loop of
 * design::close_loop, has its own period: pid(plant, rule, opts...). In place of the model and the
 * rule, gains you already have: Parallel{.Kp, .Ki, .Kd} or Standard{.Kp, .Ti, .Td}. The scalar is
 * the model's, or the gains', and Ts converts to it.
 *
 * The rules (SIMC, AMIGO, LoopShape, PolePlacement, Poles) and the models each takes are listed
 * on design::pid, and each rule's own doc says what it does.
 *
 * The options trail in any order, at most one of each kind (design/options.hpp), and set what the
 * rule does not: ActuatorLimits{.lower, .upper} (the command), ActuatorRateLimits{.lower, .upper} (its
 * rate, per second), IntegralLimits{.lower, .upper} (the I term), DerivativeFilter{.Tf}, SetpointWeights{.b, .c},
 * AntiWindup{.tracking_time}, the loop's delay, InputDelay<N>{θ}, and the filter on the reading,
 * MeasurementFilter{kLpf}. A rule that cannot use a model, an option twice or of another design, and
 * a rule among the options do not compile.
 *
 * @code
 * constexpr double kTs = 0.5;
 * constexpr auto kTemp = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::SIMC{.tau_c = 4.0},
 *                                    design::ActuatorLimits{.lower = 0.0, .upper = 100.0});
 * static constinit Law<kTemp, float> heater; // each tick: u = heater.step(r, y);
 * @endcode
 *
 * Every design reports through PIDResult::success and status, with zero gains when it fails:
 * invalid_sample_time for a Ts that is not finite and positive or a discrete StateSpace,
 * non_finite_model for a plant or a transfer function with an entry that is not finite, and
 * invalid_parameter for a model, rule, or option number outside its domain, a gain that is not
 * finite, or one whose per-tick coefficient (Kᵢ·Ts, K_d/(Ts + T_f), 1/T_t) overflows; LoopShape
 * and the placements add singular, not_placeable, and not_stabilizable.
 */

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"        // IWYU pragma: export
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/anti_windup.hpp"     // IWYU pragma: export
#include "damp/design/detail/pid_rules.hpp"
#include "damp/design/detail/pid_tuning.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/fopdt.hpp"              // IWYU pragma: export
#include "damp/design/handover.hpp"           // IWYU pragma: export
#include "damp/design/margins.hpp"            // IWYU pragma: export
#include "damp/design/measurement_filter.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/poles.hpp"            // IWYU pragma: export
#include "damp/design/setpoint_weights.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/identification/frequency_response_types.hpp" // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/transfer_function.hpp"

// Arduino.h defines PI as a macro, which would rewrite PIDMode::PI: set aside for this header.
#pragma push_macro("PI")
#undef PI

namespace damp {
namespace design {

// ============================================================================
// Models
// ============================================================================

/**
 * @struct Ultimate
 * @brief Specifies a relay test's ultimate point, the gain `.Ku` and the period `.Tu` at which the loop oscillates, and the plant's static gain `.K`.
 *
 * A relay test measures it: a `RelayAutotuner`, from `design::relay_test`, gives
 * `Ultimate{.Ku = out.Ku, .Tu = out.Tu}` once `out.status` is `RelayAutotuneStatus::Done`. The
 * plant's response at @f$\omega_u = 2\pi / T_u@f$ is @f$P(j\omega_u) = -1/K_u@f$, and `LoopShape`
 * fits the controller there. `AMIGO` also needs the static gain, `.K = out.Ks` from a biased relay
 * or the gain of a step test, and refuses `.K = 0`, which means not known.
 *
 * @tparam T Scalar type (deduced from Ku)
 */
template<typename T = double>
struct Ultimate {
    static_assert(damp::is_floating_point_v<T>, "Ultimate's numbers are floating-point: Ultimate{.Ku = 4.0, .Tu = 2.0}.");
    T                        Ku{}; ///< Ultimate gain K_u, > 0
    damp::type_identity_t<T> Tu{}; ///< Ultimate period T_u [s], > 0
    damp::type_identity_t<T> K{};  ///< Static gain K, which only AMIGO reads, > 0 there; 0 (default) means not known
};

/**
 * @struct Parallel
 * @brief Gives a PID the gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, in place of a model and a rule.
 *
 * Example: `design::pid(Parallel{.Kp = 4.0, .Ki = 8.0}, Ts, opts...)`. The scalar type is deduced
 * from `Kp`. The options add the derivative filter, the setpoint weights, the anti-windup, and the
 * limits.
 *
 * @tparam T Scalar type (deduced from Kp)
 */
template<typename T = double>
struct Parallel {
    static_assert(damp::is_floating_point_v<T>, "Parallel's gains are floating-point: Parallel{.Kp = 4.0, .Ki = 8.0}.");
    T                        Kp{}; ///< Proportional gain Kp
    damp::type_identity_t<T> Ki{}; ///< Integral gain Kᵢ [1/s]; 0 (default) is no integral
    damp::type_identity_t<T> Kd{}; ///< Derivative gain K_d [s]; 0 (default) is no derivative
};

/**
 * @struct Standard
 * @brief Gives a PID the gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d.
 *
 * Example: `design::pid(Standard{.Kp = 4.0, .Ti = 0.5, .Td = 0.0025}, Ts, opts...)`. `Ti = 0` means
 * no integral. A negative `Ti` or `Td` is refused with `DesignStatus::invalid_parameter`.
 *
 * @note Compare with MATLAB®'s pidstd(Kp, Ti, Td) (matlab::pidstd), whose filter N is a
 *       `DerivativeFilter{.Tf = Td / N}` here.
 * @tparam T Scalar type (deduced from Kp)
 */
template<typename T = double>
struct Standard {
    static_assert(damp::is_floating_point_v<T>, "Standard's gains are floating-point: Standard{.Kp = 4.0, .Ti = 0.5}.");
    T                        Kp{}; ///< Proportional gain Kp
    damp::type_identity_t<T> Ti{}; ///< Integral time Tᵢ [s], ≥ 0; 0 (default) is no integral
    damp::type_identity_t<T> Td{}; ///< Derivative time T_d [s], ≥ 0; 0 (default) is no derivative
};

// ============================================================================
// Rules
// ============================================================================

/**
 * @struct SIMC
 * @brief Tunes a PID on an FOPDT model by Skogestad's internal-model rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)), with the hold's half period in L.
 *
 * It has one tuning number, the closed-loop time constant @f$\tau_c@f$. Left out, `SIMC{}`, it is
 * @f$\tau_c = L@f$, Skogestad's own choice, fast with good robustness: a gain margin of about 3 and a
 * phase margin of about 60°, or 47° on a plant with a lag much longer than @f$8L@f$. A larger
 * @f$\tau_c@f$ is slower and more robust: 2 to 3 times L where the plant's gain or lag varies from
 * unit to unit. A smaller one is faster and less robust: `.tau_c = 0.0` has a gain margin of about 1.5.
 *
 * `L` is the loop's whole dead time here, as Skogestad counts it. The rule is a continuous one, so the
 * design adds to the model's `L` the half period, Ts/2, by which a command held over `Ts` lags one that
 * is not, and an `InputDelay` and a `MeasurementFilter` among the options add theirs. On a model with
 * no dead time of its own that sum may be Ts/2 alone, and @f$\tau_c@f$ left out then asks for the fastest
 * loop the period allows: give a `.tau_c` there. The default mode is PI, and `PIDMode::P` drops the
 * integral. `PIDMode::PD` and `PIDMode::PID` add a derivative gain @f$K_d = K_p L / 2@f$, which is
 * a dead-time heuristic and not part of SIMC.
 *
 * @see "Simple analytic rules for model reduction and PID controller tuning" (Skogestad, 2003),
 *      J. Process Control 13(4)
 *
 * @tparam T Scalar type of tau_c (converted to the model's scalar type)
 */
template<typename T = double>
struct SIMC {
    using option_kind = kind::Rule; ///< A rule: the argument after the model and Ts, never a trailing option
    // Left out, it keeps this mark, which detail::end_left_out reads: 0 is a τc a user may ask for.
    T       tau_c{-damp::numeric_limits<T>::max()}; ///< Closed-loop time constant τc [s], with τc + L > 0; left out, L, the loop's whole dead time
    PIDMode mode{PIDMode::PI};                      ///< Controller mode: P, PI (default), PD, or PID
};

/**
 * @brief Tunes a robust PI (M_s ≈ 1.4) on an FOPDT model, or on a relay test's ultimate point and static gain, by Åström and Hägglund's rule.
 *
 * It has no number to choose: the PI that maximizes the integral gain under a robustness bound,
 * the largest sensitivity @f$M_s \approx 1.4@f$, fitted over many plants. On an `FOPDT`,
 * @f[
 *   K_p = \frac{0.15}{K} + \Big(0.35 - \frac{L\tau}{(L + \tau)^2}\Big)\frac{\tau}{K L},\qquad
 *   T_i = 0.35 L + \frac{13 L \tau^2}{\tau^2 + 12 L\tau + 7 L^2} ,
 * @f]
 * with the half period by which a command held over `Ts` lags one that is not, Ts/2, added to
 * @f$L@f$, so a plant without a dead time has one here. On an `Ultimate` it first recovers the `FOPDT` with that
 * ultimate point and static gain, so it needs `.K`: that dead time has the hold in it, as the relay test ran through it. It gives a PI only, so it takes no
 * `DerivativeFilter`.
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §7.6 (AMIGO PI)
 */
struct AMIGO {
    using option_kind = kind::Rule; ///< A rule: the argument after the model and Ts, never a trailing option
};

/**
 * @struct LoopShape
 * @brief Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin.
 *
 * The fit is on the loop the firmware runs: the plant sampled at `Ts` by a zero-order hold, with the
 * states of an `InputDelay`, closed with the law as its tick computes it, the filter of a
 * `DerivativeFilter` in it. So `.crossover` and `.phase_margin` come out as asked at any `Ts`. A crossover
 * so near the Nyquist frequency that the hold and the delay leave no margin to give is refused with
 * `not_placeable`, and one at or above 0.99 of it with `invalid_parameter`. The closed loop is then
 * certified: every pole that the plant's output shows must be inside the unit circle, and a mode it
 * does not show must not grow. Otherwise the design returns `not_stabilizable`.
 *
 * With `SetpointWeights` other than 1, the crossover is raised so that the reference response keeps
 * the bandwidth of the 1-DOF design. A PID has @f$T_i = 4 T_d@f$.
 *
 * On a relay test's `Ultimate`, measured through the hold, the crossover is the ultimate frequency. Leave `.crossover` at 0: another
 * value is refused with `invalid_parameter`. The design moves the measured point onto the unit circle
 * at the phase margin, and the setpoint weights do not move the crossover. The loop is not certified,
 * because one point is all of the plant the design has. Use a PD or a PID there: a PI cannot add the
 * lead the point needs, and a P is K_u itself, on the stability boundary.
 *
 * On a measured frequency response, the table of a `FrequencyResponseEstimator`, `.crossover` lies between
 * two of the measured frequencies, and the setpoint weights do not move it. The loop is not certified there
 * either, because the design knows the plant at those points alone.
 *
 * @note Compare with MATLAB®'s pidtune(sys, type, wc, pidtuneOptions('PhaseMargin', pm)).
 * @tparam T Scalar type of crossover (converted to the model's scalar type)
 */
template<typename T = double>
struct LoopShape {
    using option_kind = kind::Rule;               ///< A rule: the argument after the model and Ts, never a trailing option
    T                        crossover{};         ///< Crossover ωc [rad/s], > 0; leave it at 0 (default) on an Ultimate, whose crossover is its ultimate frequency
    damp::type_identity_t<T> phase_margin{T{60}}; ///< Phase margin at the crossover [deg], in (0, 180); default 60
    PIDMode                  mode{PIDMode::PID};  ///< Controller mode: P, PI, PD, or PID (default)
};

/**
 * @struct PolePlacement
 * @brief Places the closed-loop poles of a first- or second-order plant in closed form: the roots of s² + 2ζωn·s + ωn² and, with ωᵢ > 0, the integrator's pole at −ωᵢ.
 *
 * On a first-order plant @f$b_0 / (a_1 s + a_0)@f$, a PI places the pair, and @f$\omega_i@f$ must be
 * 0. On a second-order plant @f$b_0 / (a_2 s^2 + a_1 s + a_0)@f$, a PD places the pair and its
 * derivative filter's pole at @f$-10\omega_n@f$. With @f$\omega_i > 0@f$ a PID places the integrator's
 * pole too. The derivative is on the measurement (`c = 0`), unless a `SetpointWeights` sets both
 * weights. The rule sets the derivative filter itself, so it takes no `DerivativeFilter`.
 *
 * The poles are placed at @f$z = e^{s T_s}@f$ on the plant sampled by a zero-order hold, so they are
 * where you ask at any `Ts`, as `state_feedback`'s `Poles` are. On a second-order plant, a pair faster
 * than about a seventh of the sample rate, in rad/s over Hz, leaves no room for the derivative filter:
 * its time constant is 0, and its pole falls where the others leave it.
 *
 * @tparam T Scalar type of omega_n (converted to the model's scalar type)
 */
template<typename T = double>
struct PolePlacement {
    using option_kind = kind::Rule;               ///< A rule: the argument after the model and Ts, never a trailing option
    T                        omega_n{};           ///< Natural frequency ωn of the placed pole pair [rad/s], > 0
    damp::type_identity_t<T> damping_ratio{T{1}}; ///< Damping ratio ζ of the pole pair, > 0; 1 (default) gives critical damping
    damp::type_identity_t<T> omega_i{T{0}};       ///< The integrator's pole at −ωᵢ [rad/s], ≥ 0, on a second-order plant only; 0 (default) gives a PD there
};

// ============================================================================
// Options
// ============================================================================

/**
 * @struct DerivativeFilter
 * @brief Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s).
 *
 * `Tf` is the filter's time constant @f$T_f@f$, and `Tf = 0` leaves the derivative unfiltered.
 * Choose it from the derivative time @f$T_d = K_d / K_p@f$: @f$T_f = T_d / N@f$, with N from 5 to
 * 20. A smaller N filters more of the sensor's noise and takes more of the derivative's phase lead.
 * `SIMC`, `LoopShape`, `Parallel`, and `Standard` take it. `AMIGO`, `PolePlacement`, and `Poles` refuse
 * it at compile time. A value that is negative or not finite is refused with
 * `DesignStatus::invalid_parameter`.
 *
 * @note Compare with MATLAB®'s pid(Kp, Ki, Kd, Tf), whose Tf is this T_f, and with pidstd's
 *       filter N, a `DerivativeFilter{.Tf = Td / N}` here.
 * @tparam T Scalar type (converted to the design's scalar type)
 */
template<typename T = double>
struct DerivativeFilter {
    using option_kind = kind::DerivativeFilter; ///< Design option kind
    T Tf{};                                     ///< Filter time constant T_f [s], ≥ 0; 0 (default) leaves the derivative unfiltered
};

/**
 * @brief Tunes a PID by `SIMC` or `AMIGO` on a first-order-plus-dead-time model, deployed at Ts.
 *
 * Designs a PID controller from what you know of the plant, or from gains you already have, deployed
 * at `Ts`. It is the law for most single loops, a temperature, a speed, a pressure, or a level. The
 * model is a first-order-plus-dead-time fit (`FOPDT`), a relay test's ultimate point (`Ultimate`),
 * or a `StateSpace` or `TransferFunction`. The rule after it turns the model into gains: `SIMC` or
 * `AMIGO` on an `FOPDT`, `LoopShape` or `AMIGO` on an `Ultimate`, and `LoopShape`, `PolePlacement`,
 * or `Poles` on a plant. In place of the model and the rule, `Parallel{.Kp, .Ki, .Kd}` or
 * `Standard{.Kp, .Ti, .Td}` gives the gains. The options set what the rule does not: the limits, the
 * derivative filter, the setpoint weights, the anti-windup, the loop's delay, the filter on the
 * reading, the plant's operating point, and the fade after a handover. The scalar type is the model's or the gains', and `Ts`
 * converts to it. Deploy a `constexpr` design as `Law<kRes, T>`, and one made at start-up as a
 * `PIDController`.
 *
 * A rule that cannot use the model, an option given twice or of another design, and a rule among the
 * options do not compile.
 *
 * This overload tunes an `FOPDT`, @f$K e^{-L s} / (\tau s + 1)@f$, the model a step test fits. The
 * rule is `SIMC`, from the closed-loop time constant @f$\tau_c@f$, the loop's dead time where you leave it
 * out, or `AMIGO`, which gives a PI.
 *
 * @code
 * constexpr double kTs = 0.5;
 * // A heater: 2.5 °C per % of power, a 4 s dead time, and a 30 s lag, the power clamped to 0–100 %.
 * // design::AMIGO{} in place of SIMC gives a robust PI with no number to choose.
 * constexpr auto kTemp = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::SIMC{.tau_c = 4.0},
 *                                    design::ActuatorLimits{.lower = 0.0, .upper = 100.0});
 * static constinit Law<kTemp, float> heater; // each tick: u = heater.step(r, y);
 * @endcode
 *
 * @param model First-order-plus-dead-time plant K·exp(−Ls)/(τs + 1).
 * @param Ts Controller sample period [s], finite and positive.
 * @param rule Tuning rule, `SIMC` or `AMIGO`.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref PIDResult) holding the gains, initial limits, and sample period Ts.
 *
 * @par Options
 * - `ActuatorLimits`: clamps the command `step()` returns, and the integral holds against that clamp.
 * - `ActuatorRateLimits`: limits the command's rate, and the integral holds against that clamp too.
 * - `DerivativeFilter`: the law's filter with `SIMC`, `Parallel`, and `Standard`. `LoopShape` fits the
 *   law with the filter in it, so the delivered loop meets the crossover and the phase margin. `AMIGO`
 *   (a PI), `PolePlacement` (which places its own filter pole), and `Poles` (exact for an unfiltered
 *   derivative) refuse it at compile time.
 * - `SetpointWeights`: both weights replace the rule's, so `PolePlacement`'s `c = 0` becomes the `c`
 *   you give, or 1 if you leave it out. On a plant, `LoopShape` raises the crossover so that the
 *   reference response keeps the bandwidth of the 1-DOF design. On an `Ultimate` the weights do not
 *   move the crossover.
 * - `IntegralLimits`: clamps the integral term I, in u's units. On a design about an operating point it
 *   bounds I alone, without `u_op`. A P and a PD have no such term and hold no limits.
 * - `AntiWindup`: acts on the integral term I. Its tracking time is `PIDGains::tracking_time`, which
 *   `set_gains()` retunes.
 * - `InputDelay`: the loop's delay θ in seconds, the design's alone: the law holds no delay states
 *   and costs nothing more. `SIMC` and `AMIGO` add it to the `FOPDT`'s `L`. `LoopShape` fits and
 *   certifies the loop on the plant sampled with the delay. Give what comes on top of the hold, which
 *   the design counts itself: `InputDelay{kTs}` for a loop ticked in a PWM interrupt, whose command
 *   takes effect at the next period. A relay test's `Ultimate`, which
 *   was measured through the delay, `PolePlacement`, and `Poles` refuse it at compile time, and
 *   so does an `OutputDelay`, with a message that names `InputDelay`.
 * - `MeasurementFilter`: the filter on the reading, in the loop the rule tunes. `SIMC` and `AMIGO`
 *   take it as a dead time, its low-frequency delay added to the `FOPDT`'s `L`: 1/(2π·fc) for a
 *   first-order low-pass, and its gain at DC multiplies `K`. `LoopShape` fits the loop on the plant's
 *   response times the filter's and certifies it with the filter's states, and a `Require` measures it
 *   so. A relay test's `Ultimate`, measured with the filter in the loop, `PolePlacement`, `Poles`, and
 *   gains you have refuse it at compile time.
 * - `OperatingPoint`: on a `StateSpace` plant, the point its deviation model is about; a
 *   linearization carries its own. The law reads the point's u and y, the loop's, and none of its x:
 *   `step(r, y)` takes r and y in y's units and returns u in u's, the command's limits are absolute, and the
 *   terms read `r − y_op` and `y − y_op`. At the point the command is `u_op`, so a P or a PD holds
 *   the plant there, and a PI or a PID starts from it with its integral at 0. Setpoint weights act
 *   on the deviation, `b·(r − y_op) − (y − y_op)`. An `FOPDT`, an `Ultimate`, or a
 *   `TransferFunction` from a step or relay test is a deviation model with no states: it takes the
 *   loop's point where the test ran, `OperatingPoint{.x = {}, .u = {u_op}, .y = {y_op}}`, `.u` 0 where left
 *   out, `.y` required, and an `.x` refused at compile time. Gains have no plant, and refuse a point
 *   at compile time.
 * - `Handover`: after a `track(u, r, y)`, the first command is `u` clamped into the actuator
 *   limits, and the mismatch with the law's own decays by `exp(−Ts/fade_time)` each tick. A P or a
 *   PD has nothing else to hand over from; a PI or a PID preloads its integral first, and the fade
 *   takes what an integral limit leaves.
 * - `Require`: on a plant or a `TransferFunction`, the plant sampled at `Ts` with the `InputDelay`'s
 *   states. On an `FOPDT`, its dead time L and the `InputDelay` are exact, the fraction of a period
 *   as `InputDelay` samples it and the whole periods a factor of the loop, not states, as
 *   `design::loop_margins` on an `FOPDT` measures it. On an `Ultimate`, `AMIGO` checks it on the
 *   FOPDT through the point that the rule assumes, a model and not the plant, and `LoopShape`
 *   refuses it at compile time, as gains you have do.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: an `FOPDT` with `K = 0`, `L < 0`, or `tau ≤ 0`, or a
 *   rule's number outside its domain. Also an option's number outside its domain: a delay that is
 *   negative, not finite, or longer than its `N * Ts`, a `Tf` or a
 *   tracking time that is negative or not finite, a setpoint weight that is not finite, or a limit
 *   that is not a box. Also a gain that is not finite, or one whose per-tick coefficient (`Ki * Ts`,
 *   `Kd / (Ts + Tf)`, `1 / T_t`) overflows. Also an operating point with an entry that is not
 *   finite, or a `Handover` whose `fade_time` is not finite and positive.
 * - `bad_filter`: a `MeasurementFilter` that is not stable, blocks DC (a high-pass), or leads at low
 *   frequency: no dead time stands for it.
 * - `invalid_sample_time`: also a `MeasurementFilter` designed at another period than `Ts`, or a
 *   continuous one on a discrete plant. One whose own design failed gives its status.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`, a loop the law does not hold
 *   `not_stabilizable`, and a count of its encirclements that did not finish `not_converged`.
 *
 * @par Algorithm
 * SIMC sets
 * @f[
 *   K_p = \frac{\tau}{K(\tau_c + L)},\qquad T_i = \min\big(\tau,\, 4(\tau_c + L)\big) .
 * @f]
 * @f$L@f$ is the loop's whole dead time: the model's, the hold's half period, an `InputDelay`'s, and a
 * `MeasurementFilter`'s. @f$\tau_c@f$ left out is that @f$L@f$, Skogestad's own choice (§3.4), so
 * @f$K_p = \tau / (2 K L)@f$ and @f$T_i = \min(\tau, 8L)@f$. A larger @f$\tau_c@f$ is slower and more robust.
 * The derivative of its PD or PID, @f$K_d = K_p L / 2@f$, is a
 * dead-time heuristic and not part of SIMC. AMIGO is the PI that Åström and Hägglund fitted to designs
 * which maximize the integral gain under a robustness constraint, @f$M_s \approx 1.4@f$:
 * @f[
 *   K_p = \frac{0.15}{K} + \Big(0.35 - \frac{L\tau}{(L + \tau)^2}\Big)\frac{\tau}{K L},\qquad
 *   T_i = 0.35 L + \frac{13 L \tau^2}{\tau^2 + 12 L\tau + 7 L^2} .
 * @f]
 * A `MeasurementFilter` @f$F(s)@f$ enters both rules as the dead time it is well below its cutoff,
 * @f[
 *   F(s) \approx F(0)\,e^{-\theta_f s},\qquad \theta_f = -F'(0)/F(0),
 * @f]
 * Skogestad's approximation of a small lag by a delay (§2.1). It is conservative, because a delay costs
 * a loop more than a lag of the same size. His half rule would move half of a first-order filter's lag
 * into @f$\tau@f$. Here the whole lag is dead time, so that the rule holds for any filter, a FIR's pure
 * delay included.
 *
 * @see design::state_feedback for a plant with several states to feed back, several inputs, or an
 *      unstable plant, which one PID per loop does not hold (State feedback)
 * @see "Simple analytic rules for model reduction and PID controller tuning" (Skogestad, 2003),
 *      J. Process Control 13(4)
 * @see "Revisiting the Ziegler–Nichols step response method for PID control" (Åström & Hägglund,
 *      2004), J. Process Control 14(6)
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §7.6 (AMIGO PI)
 */
template<typename T, typename Rule, typename... Opts>
[[nodiscard]] constexpr detail::required_t<detail::pid_result_t<T, detail::pid_model_point_t<T, Opts...>, Opts...>, 1, T, Opts...>
pid(const FOPDT<T>& model, damp::type_identity_t<T> Ts, const Rule& rule, const Opts&... opts) {
    const auto res = detail::pid_about(detail::pid_of(model, Ts, rule, opts...), detail::pid_model_point<T>(opts...));
    if constexpr (detail::option_count<kind::Require, Opts...> > 0) {
        const T dead = model.L + detail::delay_seconds<T>(opts...).value_or(T{0}); // the loop's delay, which SIMC and AMIGO add to L: the design refused one out of its domain
        return detail::required_by<1, T>(res, [&] { return detail::margins_on_fopdt(model, dead, res, detail::filter_of(opts...)); }, opts...);
    } else {
        return res;
    }
}

/**
 * @brief Tunes a PID from a relay test's ultimate point by `LoopShape` or `AMIGO`, deployed at Ts.
 *
 * `LoopShape` moves the measured point @f$P(j\omega_u) = -1/K_u@f$ onto the unit circle at
 * @f$-180^\circ + \text{PM}@f$ with a PD or a PID. The crossover is the ultimate frequency, so `.crossover`
 * stays 0. The loop is not certified, because one point is all of the plant the design has. `AMIGO`
 * recovers the FOPDT with that ultimate point and the static gain `.K` (> 0), then applies its PI
 * rule.
 *
 * @code
 * constexpr float kTs = 0.02f;
 * // tuner: a RelayAutotuner of design::relay_test, ticked in the loop in place of the law
 * const RelayAutotuneOutput<float> out = tuner.step(y);
 * if (out.status == RelayAutotuneStatus::Done) {
 * const auto res = design::pid(
 *     design::Ultimate{.Ku = out.Ku, .Tu = out.Tu}, kTs, design::LoopShape{.phase_margin = 45.0f});
 *
 *     if (!pid.set_gains(res)) { } // pid: the loop's PIDController<float>; refused, it keeps its gains
 * }
 * @endcode
 *
 * @param model Relay test's ultimate point K_u and T_u, and the static gain .K for AMIGO.
 * @param Ts Controller sample period [s], finite and positive.
 * @param rule Tuning rule, `LoopShape` or `AMIGO`.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref PIDResult) holding the gains, initial limits, and sample period Ts.
 *
 * @par Errors
 * - `invalid_parameter`: an `Ultimate` whose `Ku` or `Tu` is not finite and positive, a nonzero
 *   `LoopShape` `.crossover` on it, or `AMIGO` on one without `K` or with `K * Ku ≤ 1`.
 * - `not_placeable`: a PI under `LoopShape` at an `Ultimate`, as it cannot add the phase lead the point
 *   needs.
 * - `not_stabilizable`: a P under `LoopShape` at an `Ultimate`. It is K_u itself, which puts the loop
 *   on the stability boundary.
 * - `margins_not_met`: with a `Require` on `AMIGO`, the loop on the FOPDT through the point misses a
 *   margin it asks for (the result's `margins` say which); a `Require` field out of its domain is
 *   `invalid_parameter`.
 *
 * @par Algorithm
 * At the ultimate point, `LoopShape` is the phase-margin design of Åström and Hägglund's relay
 * autotuner. It takes the plant as direct-acting, because a relay test measures only the size of the
 * plant's response. `AMIGO` first recovers the FOPDT with the same static gain and ultimate point:
 * @f[
 *   \omega_u = \frac{2\pi}{T_u},\qquad \tau = \frac{\sqrt{(K K_u)^2 - 1}}{\omega_u},\qquad
 *   L = \frac{\pi - \arctan(\omega_u \tau)}{\omega_u} .
 * @f]
 *
 * @see "Automatic tuning of simple regulators with specifications on phase and amplitude margins"
 *      (Åström & Hägglund, 1984), Automatica 20(5)
 */
template<typename T, typename Rule, typename... Opts>
[[nodiscard]] constexpr detail::required_t<detail::pid_result_t<T, detail::pid_model_point_t<T, Opts...>, Opts...>, 1, T, Opts...>
pid(const Ultimate<T>& model, damp::type_identity_t<T> Ts, const Rule& rule, const Opts&... opts) {
    detail::check_ultimate_required<Rule, Opts...>();
    const auto res = detail::pid_about(detail::pid_of(model, Ts, rule, opts...), detail::pid_model_point<T>(opts...));
    if constexpr (detail::option_count<kind::Require, Opts...> > 0 && damp::is_same_v<Rule, AMIGO>) {
        const auto measure = [&] {
            // The design succeeded: there is one. Its dead time has the hold the relay test ran through, Ts/2, which the margins sample again
            const auto assumed = detail::fopdt_through_ultimate(model.K, model.Ku, model.Tu);
            return assumed ? detail::margins_on_fopdt(*assumed, damp::max(assumed->L - (res.Ts / T{2}), T{0}), res) : detail::refused<LoopMarginsResult<1, T>>(DesignStatus::invalid_parameter);
        };
        return detail::required_by<1, T>(res, measure, opts...);
    } else if constexpr (detail::option_count<kind::Require, Opts...> > 0) {
        return detail::required_t<detail::pid_result_t<T, detail::pid_model_point_t<T, Opts...>, Opts...>, 1, T, Opts...>{}; // the message says why
    } else {
        return res;
    }
}

/**
 * @brief Tunes a PID by `LoopShape` on a frequency response measured on the plant, for a crossover inside the table, deployed at Ts.
 *
 * It takes the table of a FrequencyResponseEstimator, so a plant needs no model. It reads the plant at the
 * crossover, between the two valid points next to it, and fits the law to the margin there, as it does on a
 * model. The estimator measures from the command to the reading, so the table already has the hold, the
 * loop's delay, and a filter on the reading in it.
 *
 * The loop is not certified: the points say nothing of the frequencies between and beyond them. Measure the
 * loop again with the law in it, as FrequencyResponseEstimator says, and read its margins with
 * `design::margins_from_frf`. The plant is taken as direct-acting, its output rising with its input. For
 * one that acts in reverse, push the input to the estimator with its sign changed, and negate the gains.
 *
 * @code
 * constexpr float kTs = 1e-3f;
 * // frf: a FrequencyResponseEstimator whose table holds the plant, from the command to the reading
 * if (frf.done()) {
 * const auto res = design::pid(frf.table(), kTs, design::LoopShape{.crossover = 60.0f, .phase_margin = 50.0f});
 *
 *     if (!pid.set_gains(res)) { } // pid: the loop's PIDController<float>; refused, it keeps its gains
 * }
 * @endcode
 *
 * @param response The plant's measured response, `frf.table()`: an array of FRFPoint, in any order. A point that is not `valid` is left out.
 * @param Ts Controller sample period [s], finite and positive: the one the response was measured at.
 * @param rule `LoopShape`. Its `.crossover` may stay 0 on a table of one point, which is then the crossover.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref PIDResult) holding the gains, initial limits, and sample period Ts.
 *
 * @par Errors
 * - `invalid_parameter`: a `.crossover` that is not finite and positive, that is above 0.99 of the Nyquist
 *   frequency, or that has no valid point of the table on each side of it: the design does not extrapolate.
 * - `not_placeable`: the law cannot add the phase that the margin asks for at that crossover.
 *
 * @par Algorithm
 * Between two points the magnitude is interpolated as a power of the frequency and the phase by the
 * logarithm of the frequency. The fit is that of the other forms of `LoopShape`, at the one point.
 *
 * @note Compare with MATLAB®'s pidtune on an frd model.
 */
template<size_t N, typename T, typename Rule, typename... Opts>
[[nodiscard]] constexpr detail::pid_result_t<T, detail::pid_model_point_t<T, Opts...>, Opts...>
pid(const damp::array<FRFPoint<T>, N>& response, damp::type_identity_t<T> Ts, const Rule& rule, const Opts&... opts) {
    detail::check_measured_required<Opts...>();
    return detail::pid_about(detail::pid_of(response, Ts, rule, opts...), detail::pid_model_point<T>(opts...));
}

/**
 * @brief Tunes a PID by `LoopShape`, `PolePlacement`, or `Poles` on a continuous state-space plant, deployed at Ts.
 *
 * Every rule designs on the plant sampled at `Ts` by a zero-order hold, as `state_feedback` does, so the
 * margin and the poles come out as asked at that `Ts`. `LoopShape` fits its frequency response, behind the
 * delay of an `InputDelay`, and certifies the closed loop. `PolePlacement` and
 * `Poles` take a plant of the order they place, with no finite zero and `D = 0`. For these two, a
 * plant of another order does not compile. The plant's noise channels (`G`, `H`) are not read.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kLoop = design::pid(plant, kTs, design::LoopShape{.crossover = 200.0});        // certified closed loop
 * // the loop's delay
 * constexpr auto kPwm = design::pid(plant, kTs, design::LoopShape{.crossover = 200.0}, design::InputDelay{kTs});
 * constexpr auto kPair = design::pid(plant, kTs, design::PolePlacement{.omega_n = 200.0}); // 1st- or 2nd-order plant
 * constexpr auto kZ = design::pid(plant, kTs, design::Poles{-200.0, -200.0});            // 1st-order plant, exact at Ts
 * @endcode
 *
 * @param plant Continuous plant with one input and one output: a StateSpace or a linearization. About a point, a linearization's or an OperatingPoint option's, the law takes and returns absolute values.
 * @param Ts Controller sample period [s], finite and positive.
 * @param rule Tuning rule, `LoopShape`, `PolePlacement`, or `Poles`.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref PIDResult) holding the gains, initial limits, and sample period Ts.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is discrete, or `Ts` is not finite and positive.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `not_at_rest`: a linearization at a point where its model is not at rest.
 * - `output_offset`: a linearization about no operating point whose output at the origin is not 0.
 * - `invalid_parameter`: under `PolePlacement` or `Poles`, a plant with a finite zero, with `D` not 0,
 *   or with no path from u to y. Also a rule's number outside its domain: a `LoopShape` `crossover ≤ 0` or a
 *   phase margin outside (0°, 180°), a `LoopShape` `crossover` above 0.99 of the Nyquist frequency, a
 *   `PolePlacement` `omega_n ≤ 0`, `damping_ratio ≤ 0`, or a pair that oscillates at or above it, or a `Poles` pole
 *   with Re(s) ≥ 0 or a complex one without its conjugate.
 * - `singular`: under `LoopShape`, the plant's response at `crossover` does not exist or is 0. Under `Poles`,
 *   the sampled plant's gain is 0.
 * - `not_placeable`: `LoopShape` cannot reach the crossover with gains of one sign, or `PolePlacement`
 *   needs `Kp ≤ 0` or `Kd < 0` (the plant is already faster or more damped than the poles you ask for,
 *   or a second-order plant's pair is too fast for `Ts`).
 * - `invalid_parameter`: an `InputDelay` that is negative, not finite, or longer than its `N * Ts`.
 * - `not_stabilizable`: the loop `LoopShape` fits, sampled at `Ts` with the `InputDelay`, is not
 *   stable on the modes the plant's output shows, or a mode the output does not show grows. A hidden
 *   mode that only integrates is not refused, such as the angle behind a speed reading, because the
 *   law does not move it.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 *
 * @par Algorithm
 * `LoopShape` chooses the law's response at the crossover, with the derivative filter inside the fit:
 * @f[
 *   |C P|(e^{j\omega_c T_s}) = 1,\qquad \arg (C P)(e^{j\omega_c T_s}) = -180^\circ + \text{PM} .
 * @f]
 * A PID has @f$T_i = 4 T_d@f$. With setpoint weights other than 1, it raises the crossover so that the
 * reference response keeps the −3 dB bandwidth of the 1-DOF design. The gains share one sign, and the
 * sign of the plant's low-frequency gain is tried first. The plant is the one that
 * `discretize(sys, Ts, InputDelay<N>{θ})` gives, with the delay's states and a `MeasurementFilter`'s, and
 * the law is the runtime's own, its backward-Euler integral and backward-difference derivative, in the
 * fit and in the certificate alike. Every eigenvalue of that loop that the
 * output shows is checked to be inside the unit circle.
 *
 * `PolePlacement` and `Poles` map their s-plane poles to the z-plane,
 * @f[
 *   z = e^{s T_s},
 * @f]
 * and match the closed loop to them, on the same sampled plant and law, so the placement is exact at
 * `Ts`. `PolePlacement`'s are the roots of @f$s^2 + 2\zeta\omega_n s + \omega_n^2@f$. On a first-order plant
 * that is a PI. On a second-order plant it is a PD or a PID, with the derivative filter's pole at
 * @f$-10\omega_n@f$ and the integrator's at @f$-\omega_i@f$.
 *
 * @note Compare with MATLAB®'s pidtune(sys, type, wc) for LoopShape (matlab::pidtune).
 * @see "Automatic tuning of simple regulators with specifications on phase and amplitude margins"
 *      (Åström & Hägglund, 1984), Automatica 20(5)
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), PD on 1/s²
 */
template<PlantModel P, typename Rule, typename... Opts>
[[nodiscard]] constexpr detail::required_t<detail::pid_plant_result_t<P, Opts...>, detail::plant_inputs<P>, detail::plant_scalar_t<P>, Opts...>
pid(const P& plant, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Rule& rule, const Opts&... opts) {
    return detail::required(detail::plant_of(plant), detail::pid_on_plant(plant, [&](const auto& sys) {
        using Result = detail::pid_result_t<detail::plant_scalar_t<P>, detail::NoPoint, Opts...>;
        if (const DesignStatus st = detail::plant_status(sys, Ts, detail::Domain::sampled); st != DesignStatus::ok) {
            return detail::refused<Result>(st);
        }
        return Result{detail::pid_of(sys, Ts, rule, opts...)};
    }, opts...),
                            opts...);
}

/**
 * @brief Tunes a PID by `LoopShape` or `Poles` on a discrete plant, deployed at the plant's sample period.
 *
 * The plant of an outer loop is one: the closed inner loop that `design::close_loop` gives, at the
 * outer loop's period. The design is on the runtime's own sampled law, its backward-Euler integral and
 * backward-difference derivative. So `LoopShape`'s crossover and phase margin are the sampled loop's,
 * the delay of the hold included, and the closed loop is certified at that period. `Poles` still takes
 * s-plane poles, as with `Ts`, and places them on a plant of one state. `SIMC`, `AMIGO`, and
 * `PolePlacement` take a continuous model and do not compile here.
 *
 * @code
 * constexpr auto kInner = design::close_loop(
 *     motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
 *
 * constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI});
 * @endcode
 *
 * @param plant Discrete plant with one input and one output: a StateSpace with its Ts, or a ClosedLoopModel.
 * @param rule Tuning rule, `LoopShape` or `Poles`.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref PIDResult) holding the gains, initial limits, and the plant's sample period Ts.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is continuous, and needs the overload that takes `Ts`.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `invalid_parameter`: a `LoopShape` `crossover` above 0.99 of the Nyquist frequency π/Ts.
 * - `not_stabilizable`: the loop `LoopShape` fits is not stable on the modes the plant's output shows,
 *   or a mode the output does not show grows. A hidden mode that only integrates is not refused, such
 *   as a motor's angle behind a closed current loop whose outer law reads the speed.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 *
 * @par Algorithm
 * `LoopShape`'s fit is the same, with the law and the plant on the unit circle,
 * @f[
 *   z = e^{j\omega T_s} .
 * @f]
 * There the integral is @f$T_s / (1 - z^{-1})@f$ and the derivative
 * @f$(1 - z^{-1}) / (T_s + T_f(1 - z^{-1}))@f$, and a PID keeps @f$T_i = 4 T_d@f$. Every eigenvalue of
 * the closed loop that the output shows is checked to be inside the unit circle. A reading is taken
 * before the tick's command, so a feedthrough `D` acts on the command of the tick before.
 */
template<PlantModel P, typename Rule, typename... Opts>
    requires(!damp::is_arithmetic_v<Rule>)
[[nodiscard]] constexpr detail::required_t<detail::pid_plant_result_t<P, Opts...>, detail::plant_inputs<P>, detail::plant_scalar_t<P>, Opts...>
pid(const P& plant, const Rule& rule, const Opts&... opts) {
    return detail::required(detail::plant_of(plant), detail::pid_on_plant(plant, [&](const auto& sys) {
        using Result = detail::pid_result_t<detail::plant_scalar_t<P>, detail::NoPoint, Opts...>;
        if (const DesignStatus st = detail::plant_status(sys, sys.Ts, detail::Domain::plant); st != DesignStatus::ok) {
            return detail::refused<Result>(st);
        }
        return Result{detail::pid_of(detail::SampledPlant{sys}, sys.Ts, rule, opts...)};
    }, opts...),
                            opts...);
}

/**
 * @brief Tunes a PID by `LoopShape`, `PolePlacement`, or `Poles` on a continuous transfer function, deployed at Ts.
 *
 * This is the continuous state-space overload for a transfer function. `LoopShape` takes any proper
 * transfer function with a pole, through its controllable realization. `PolePlacement` takes
 * `{.num = {b₀}, .den = {a₁, a₀}}` or `{.num = {b₀}, .den = {a₂, a₁, a₀}}`, and `Poles` the first of
 * these. A `TransferFunction` has no sample time, so it is read as continuous. It is refused as the
 * state-space overload is, and also where the leading denominator coefficient is 0.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kInertia = design::pid(TransferFunction{.num = {1.0}, .den = {0.05, 0.0, 0.0}}, kTs,
 *                                       design::PolePlacement{.omega_n = 8.0, .omega_i = 1.0});
 * @endcode
 *
 * @param tf Continuous plant transfer function num(s)/den(s).
 * @param Ts Controller sample period [s], finite and positive.
 * @param rule Tuning rule, `LoopShape`, `PolePlacement`, or `Poles`.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref PIDResult) holding the gains, initial limits, and sample period Ts.
 *
 * @par Errors
 * - `non_finite_model`: a coefficient is not finite.
 * - `invalid_parameter`: a transfer function whose leading denominator coefficient is 0.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 */
template<size_t NN, size_t ND, typename T, typename Rule, typename... Opts>
[[nodiscard]] constexpr detail::required_t<detail::pid_result_t<T, detail::pid_model_point_t<T, Opts...>, Opts...>, 1, T, Opts...>
pid(const TransferFunction<NN, ND, T>& tf, damp::type_identity_t<T> Ts, const Rule& rule, const Opts&... opts) {
    using Result = detail::required_t<detail::pid_result_t<T, detail::pid_model_point_t<T, Opts...>, Opts...>, 1, T, Opts...>;
    if (!detail::all_finite(tf.num) || !detail::all_finite(tf.den)) {
        return detail::refused<Result>(DesignStatus::non_finite_model);
    }
    const auto res = detail::pid_about(detail::pid_of(tf, Ts, rule, opts...), detail::pid_model_point<T>(opts...));
    if constexpr (detail::option_count<kind::Require, Opts...> > 0) {
        const auto sys = tf.to_state_space(); // den[0] = 0 refused the design: nothing to check
        return sys ? detail::required(*sys, res, opts...) : Result{res};
    } else {
        return res;
    }
}

/**
 * @brief Builds a PID from gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, deployed at Ts.
 *
 * The law's gains are the ones you give. The options add the derivative filter, the setpoint weights,
 * the anti-windup, and the limits. As on every overload, a gain that is not finite, or one whose
 * per-tick coefficient overflows at `Ts`, is refused with `DesignStatus::invalid_parameter`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kSpeed = design::pid(
 *     design::Parallel{.Kp = 4.0, .Ki = 8.0, .Kd = 0.02}, kTs,
 *     design::DerivativeFilter{.Tf = 1e-3},
 *     design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
 * static constinit Law<kSpeed, float> speed;
 * @endcode
 *
 * @param gains Gains Kp, Kᵢ, and K_d.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref PIDResult) holding the gains, initial limits, and sample period Ts.
 *
 * @note Compare with MATLAB®'s c2d(pid(Kp, Ki, Kd, Tf), Ts) (matlab::pid, matlab::c2d).
 */
template<typename T, typename... Opts>
[[nodiscard]] constexpr detail::pid_result_t<T, detail::NoPoint, Opts...> pid(const Parallel<T>& gains, damp::type_identity_t<T> Ts, const Opts&... opts) {
    detail::check_pid_options<detail::PidGains::given, Opts...>();
    return detail::pid_with(
        Ts,
        [&](const detail::PIDOptions<T>& /*o*/) { return detail::pid_gains_tuning(gains); },
        opts...
    );
}

/**
 * @brief Builds a PID from gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), deployed at Ts.
 *
 * The parallel gains are @f$K_i = K_p / T_i@f$ (0 when @f$T_i = 0@f$) and @f$K_d = K_p T_d@f$. The rest
 * is as on the `Parallel` overload.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kSpeed = design::pid(design::Standard{.Kp = 4.0, .Ti = 0.5, .Td = 0.0025}, kTs);
 * @endcode
 *
 * @param gains Gain Kp, integral time Tᵢ, and derivative time T_d.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref PIDResult) holding the gains, initial limits, and sample period Ts.
 *
 * @par Errors
 * - `invalid_parameter`: `Ti` or `Td` is negative, or a number is not finite.
 *
 * @note Compare with MATLAB®'s c2d(pidstd(Kp, Ti, Td), Ts) (matlab::pidstd, matlab::c2d).
 */
template<typename T, typename... Opts>
[[nodiscard]] constexpr detail::pid_result_t<T, detail::NoPoint, Opts...> pid(const Standard<T>& gains, damp::type_identity_t<T> Ts, const Opts&... opts) {
    detail::check_pid_options<detail::PidGains::given, Opts...>();
    return detail::pid_with(
        Ts,
        [&](const detail::PIDOptions<T>& /*o*/) { return detail::pid_gains_tuning(gains); },
        opts...
    );
}

/** @brief Refuses a model or gains without `Ts`: only a discrete plant gives its own. */
template<typename Model, typename... Rest>
    requires(detail::pid_needs_ts<Model> && !detail::gives_sample_time<Rest...>)
constexpr auto pid(const Model& model, const Rest&... rest) {
    detail::refuse_without_ts<Model, Rest...>();
    return pid(model, 0, rest...);
}

/**
 * @brief Converts a percent overshoot to the damping ratio of the second-order response that has
 *        it.
 *
 * Converts the overshoot you allow in a step response to a damping ratio, for a rule that takes
 * one, such as `design::PolePlacement`. It is the ratio of a second-order response with that
 * overshoot. A loop of higher order overshoots somewhat differently.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr double zeta = design::damping_ratio_from_overshoot_percent(5.0); // 0.69
 * // plant: a continuous first- or second-order SISO StateSpace
 * constexpr auto kPid = design::pid(plant, kTs, design::PolePlacement{.omega_n = 40.0, .damping_ratio = zeta});
 * @endcode
 *
 * @param overshoot_percent Overshoot of a step response in percent, at least 0 and below 100: 10 for 10 %.
 * @return Damping ratio ζ: 1 for an overshoot of 0 or less, and the value at 99.9 % for one of 100
 *         % or more. An overshoot that is not finite gives 0, which the rules refuse.
 *
 * @par Algorithm
 * With the overshoot @f$M@f$ as a fraction,
 * @f[
 *   M = e^{-\pi\zeta/\sqrt{1 - \zeta^2}}
 *   \quad\Longleftrightarrow\quad
 *   \zeta = \frac{-\ln M}{\sqrt{\pi^2 + \ln^2 M}} .
 * @f]
 */
template<typename T = double>
[[nodiscard]] constexpr T damping_ratio_from_overshoot_percent(T overshoot_percent) {
    constexpr T pi = damp::numbers::pi_v<T>;

    if (!damp::isfinite(overshoot_percent)) {
        return T{0};
    }
    if (overshoot_percent <= T{0}) {
        return T{1};
    }

    T os = overshoot_percent / T{100};
    if (os >= T{1}) {
        os = static_cast<T>(0.999);
    }

    const T log_os = damp::log(os);
    return -log_os / damp::sqrt((pi * pi) + (log_os * log_os));
}

/**
 * @brief Converts a damping ratio to the phase margin of the second-order loop that has it.
 *
 * Converts the damping ratio you want of the closed loop to a phase margin, for a rule that takes
 * one, such as `design::LoopShape`. It is exact for the standard second-order loop, and an
 * approximation for a loop dominated by one pair of poles.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr double zeta = design::damping_ratio_from_overshoot_percent(10.0); // 0.59
 * constexpr double pm = design::phase_margin_from_damping_ratio(zeta);        // 58.6 degrees
 * // plant: a continuous SISO StateSpace, its loop crossing at 40 rad/s with that margin
 * constexpr auto kPid = design::pid(plant, kTs, design::LoopShape{.crossover = 40.0, .phase_margin = pm});
 * @endcode
 *
 * @param damping_ratio Damping ratio ζ, finite and positive.
 * @return Phase margin [degrees], below 90. A ζ that is not finite and positive gives 0, which the rules refuse.
 *
 * @par Algorithm
 * For the open loop @f$L(s) = \omega_n^2 / (s(s + 2\zeta\omega_n))@f$,
 * @f[
 *   \mathrm{PM} = \arctan \frac{2\zeta}{\sqrt{\sqrt{1 + 4\zeta^4} - 2\zeta^2}} .
 * @f]
 * The difference under the root is computed as @f$1/(\sqrt{1 + 4\zeta^4} + 2\zeta^2)@f$, which
 * loses no digits at a large @f$\zeta@f$.
 */
template<typename T = double>
[[nodiscard]] constexpr T phase_margin_from_damping_ratio(T damping_ratio) {
    constexpr T pi = damp::numbers::pi_v<T>;

    if (!damp::finite_positive(damping_ratio)) {
        return T{0};
    }

    const T z2 = damping_ratio * damping_ratio;
    // √(1+4ζ⁴) − 2ζ² rewritten without the subtraction.
    const T inner = T{1} / (damp::sqrt(T{1} + (T{4} * z2 * z2)) + (T{2} * z2));
    const T pm_rad = damp::atan2(T{2} * damping_ratio, damp::sqrt(inner));
    return pm_rad * T{180} / pi;
}

} // namespace design
} // namespace damp

#pragma pop_macro("PI")
