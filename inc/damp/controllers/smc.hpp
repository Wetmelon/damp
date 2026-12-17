// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file smc.hpp
 * @brief Sliding-mode control: design::smc(gains, Ts, opts...) → SMCResult → SMCController
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export (limits() returns its limits types)
#include "damp/controllers/detail/sliding_mode.hpp"
#include "damp/controllers/law.hpp"        // IWYU pragma: export
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design::detail {

/** @brief The options design::smc takes. */
using smc_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits>;
} // namespace design::detail

namespace design {

/**
 * @struct SMCGains
 * @brief Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant
 *        input gain b₀, and boundary-layer thickness φ.
 *
 * Passed to `design::smc`, stored in `SMCResult::gains`, and retuned at run time with
 * `SMCController::gains()` and `set_gains()`. SMC has no gain formula: you choose `lambda` and `k`,
 * and `SMCController`'s documentation says how. Give each number by name:
 * `design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, Ts)`.
 *
 * @tparam T Scalar type (deduced from lambda when the type is named)
 */
template<typename T = double>
struct SMCGains {
    T                        lambda{}; ///< Sliding surface slope λ in s = λe + ė [1/s], > 0 (larger is faster but amplifies noise)
    damp::type_identity_t<T> k{};      ///< Switching gain k, > 0; choose it above the lumped disturbance's bound on ÿ
    damp::type_identity_t<T> b0{};     ///< Plant input gain b₀ in ÿ = f + b₀u, finite and nonzero (< 0 for a reverse-acting plant)
    damp::type_identity_t<T> phi{};    ///< Boundary-layer thickness φ, ≥ 0; 0 (default) is the hard relay sign(s), φ > 0 the saturation sat(s/φ)

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SMCGains<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct SMCLimits
 * @brief The limits of an SMC law: on its command and on the command's move
 *
 * Unbounded by default. design::smc sets them from an ActuatorLimits and an ActuatorRateLimits among its
 * options, and the law reads and changes them at run time with SMCController::limits and
 * set_limits.
 */
template<typename T = double>
struct SMCLimits {
    Bounds<1, T> actuator{};      ///< The command u [lower, upper]
    Bounds<1, T> actuator_rate{}; ///< The command's rate [lower, upper], in u's units per second

    /** @brief Whether every limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return actuator.valid() && actuator_rate.valid(); }

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SMCLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct SMCResult
 * @brief A sliding-mode design deployed at a sample period: the gains, the limits the law starts
 *        with, and T_s
 *
 * The runtime differentiates the error by backward difference over T_s, and computes k/b₀, 1/T_s
 * and 1/φ when the gains are set. Use `.as<U>()` to deploy in another scalar.
 *
 * @tparam T Scalar type (default: double)
 */
template<typename T = double>
struct [[nodiscard]] SMCResult {
    SMCGains<T>  gains{};                             ///< Controller gains λ, k, b₀, and φ
    SMCLimits<T> limits{};                            ///< Initial limits on the command and command rate
    T            Ts{T{0}};                            ///< Fixed-rate tick sample period [s]
    bool         success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SMCResult<U> as() const {
        return detail::convert<T, U>(*this);
    }

    /**
     * @brief Boundary-layer linearization C(s) = (k/(b₀φ))(s + λ), for analysis
     *
     * Inside |s| < φ the relay is sat(s/φ), so u = (k/b₀φ)(λe + ė) with e = r − y. Improper
     * (relative degree −1). The zero TF for a failed design or one without a boundary layer.
     */
    [[nodiscard]] constexpr TransferFunction<2, 1, T> to_continuous_transfer_function() const {
        TransferFunction<2, 1, T> tf{.num = {}, .den = {T{1}}};
        if (!success || !damp::finite_positive(gains.phi) || !damp::finite_positive(damp::abs(gains.b0))) {
            return tf;
        }
        const T g = gains.k / (gains.b0 * gains.phi);
        tf.num = {g, g * gains.lambda}; // g s + g λ
        return tf;
    }
};

/**
 * @brief Designs a first-order sliding-mode controller from the gains you choose, deployed at Ts.
 *
 * Designs a first-order sliding-mode controller for a SISO plant @f$\ddot y = f + b_0 u@f$. It
 * forces the tracking error onto the sliding surface @f$s = \lambda e + \dot e@f$ and keeps it there
 * under a bounded disturbance and model error. The command is the relay
 * @f$(k/b_0)\,\operatorname{sign}(s)@f$, or with a boundary layer @f$\varphi > 0@f$ the saturation
 * @f$(k/b_0)\,\operatorname{sat}(s/\varphi)@f$, a linear ramp inside @f$|s| < \varphi@f$. Deploy as
 * `Law<kRes, T>` or construct an `SMCController` from the result.
 *
 * SMC has no gain formula: you choose `lambda` and `k`, and `SMCController`'s documentation says
 * how. This call checks the gains and deploys them at `Ts` with the limits among the options. The
 * scalar type follows `Ts`, so braced gains need no template argument. An option other than one
 * `ActuatorLimits` and one `ActuatorRateLimits`, each on one input, does not compile.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kSmc = design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, kTs,
 *                                   design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}});
 * static constinit Law<kSmc, float> smc; // each tick: u = smc.step(r, y);
 * @endcode
 *
 * A negative @f$b_0@f$ is a reverse-acting plant. The relay is scaled by @f$1/b_0@f$, so its command
 * changes sign with @f$b_0@f$ and @f$b_0 u = k\,\operatorname{sat}(s/\varphi)@f$ either way.
 * `design::adrc` takes a negative @f$b_0@f$ in the same way.
 *
 * @param gains Sliding-mode parameters: λ [1/s], k, b₀, and φ.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref SMCResult) holding the gains, initial limits, and sample period Ts.
 *
 * @par Options
 * - `ActuatorLimits`: clamps the command `step()` returns. The controller keeps only the last error,
 *   for the backward difference ė, so the clamp winds nothing up.
 * - `ActuatorRateLimits`: limits the command's rate, which turns the relay's jumps between `±k/b₀`
 *   into ramps.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `lambda` or `k` is not finite and positive, `b0` is zero or not finite,
 *   `phi` is negative or not finite, a coefficient (`k/b0`, `1/Ts`, `1/phi`) overflows, or an
 *   `ActuatorLimits` or `ActuatorRateLimits` is not a box.
 *
 * @par Algorithm
 * The sliding surface is a line in the plane of the error and its rate:
 * @f[
 *   s = \lambda e + \dot e = 0,\qquad e = r - y .
 * @f]
 * On it the error decays as @f$e(0)\,e^{-\lambda t}@f$, so @f$\lambda@f$ sets the closed-loop speed
 * once sliding. While @f$k@f$ exceeds the lumped disturbance's bound on @f$\ddot y@f$, the relay
 * drives @f$s@f$ to 0 in finite time and holds it there. The hard @f$\operatorname{sign}(s)@f$
 * chatters. A boundary layer @f$\varphi > 0@f$ replaces it with
 * @f$\operatorname{sat}(s/\varphi)@f$ inside @f$|s| < \varphi@f$, which gives a continuous command at
 * the cost of a little steady-state accuracy. The runtime forms @f$\dot e@f$ by the backward
 * difference `(e - e_prev) / Ts`, so noise on y goes straight into @f$s@f$: filter the measurement
 * of a real sensor.
 *
 * @see "Variable Structure Systems with Sliding Modes" (Utkin, 1977), IEEE TAC 22(2),
 *      https://doi.org/10.1109/TAC.1977.1101446
 * @see "Applied Nonlinear Control" (Slotine & Li, 1991), Prentice Hall, ch. 7: the standard
 *      textbook treatment of the surface and boundary-layer design
 */
template<typename T, typename... Opts>
[[nodiscard]] constexpr SMCResult<T> smc(const SMCGains<T>& gains, T Ts, const Opts&... opts) {
    detail::check_siso_options<detail::smc_options, Opts...>();
    const SMCLimits<T> limits{.actuator = detail::siso_actuator_limits_of<T>(opts...), .actuator_rate = detail::siso_actuator_rate_limits_of<T>(opts...)};
    if (!damp::finite_positive(Ts)) {
        return detail::refused<SMCResult<T>>(DesignStatus::invalid_sample_time);
    }
    if (!limits.actuator.valid() || !limits.actuator_rate.valid() || !detail::smc_gain_set(gains.lambda, gains.k, gains.b0, gains.phi, Ts)) {
        return detail::refused<SMCResult<T>>(DesignStatus::invalid_parameter);
    }
    SMCResult<T> out{.gains = gains, .limits = limits, .Ts = Ts};
    detail::set_status(out, DesignStatus::ok);
    return out;
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief First-order sliding-mode controller (SMC) for a SISO plant.
 *
 * Sliding-mode control is a discontinuous nonlinear law: it forces the tracking
 * error onto a chosen line in the error/error-rate plane (the sliding surface)
 * and keeps it there under bounded disturbances and model error (finite-time
 * reachability of the surface when the switching gain bounds the lumped
 * disturbance).
 *
 * How it works, step by step. With error `e = r − y` and its rate `ė`, define
 * the sliding surface
 *
 * @f[ s = \lambda\,e + \dot e @f]
 *
 * `s = 0` is a line through the origin with slope `−λ`; on it the error decays as
 * @f$e(t) = e(0)\,e^{-\lambda t}@f$, so λ sets the closed-loop speed once
 * sliding. The surface @f$ (d/dt + \lambda)\,e @f$ is the relative-degree-2 case of
 * Slotine's @f$ (d/dt + \lambda)^{n-1} e @f$: for the plant @f$ \ddot y = f + b_0 u @f$
 * with input gain @f$ b_0 > 0 @f$ it obeys @f$ \dot s = -b_0 u + \ldots @f$, so the
 * relay (bang-bang) term that drives `s` to zero is
 *
 * @f[ u = +\frac{k}{b_0}\,\operatorname{sign}(s) @f]
 *
 * — positive error gives a positive command, the same sign as a PID on @f$ r - y @f$; with
 * @f$ b_0 < 0 @f$, a reverse-acting plant, k/b₀ turns it around, and @f$ b_0 u @f$ is the same.
 * On a first-order plant @f$ \dot y = f + b_0 u @f$ the surface itself contains
 * @f$ -b_0 u @f$ and the relay settles off the reference; use @ref ADRCController
 * (NX = 1) or a PID there.
 *
 * As long as the switching gain `k` exceeds the worst-case lumped disturbance,
 * `s` reaches 0 in finite time and stays there. The price of the hard `sign()`
 * is chattering — buzzing as `u` slams between ±k/b₀ every sample. The
 * @p phi boundary layer fixes that: inside a band `|s| < phi` the relay is
 * replaced by the saturation `sat(s/phi)` (a linear ramp through the layer, ±1
 * outside, so full switching gain is restored beyond it), trading a little
 * steady-state accuracy for a continuous command. For *continuous* control with no such
 * trade-off, see the super-twisting controller (@ref STSMCController),
 * which hides the discontinuity under an integrator.
 *
 * Picking the knobs (Arduino®-friendly):
 *  - `λ` — start near your desired bandwidth in rad/s; bigger is faster but
 *    amplifies measurement noise through `ė`.
 *  - `k` — increase until disturbances are rejected; if it buzzes, that's
 *    chattering — add a `phi` boundary layer rather than dropping `k`.
 *  - `b0` — your plant's input gain (ÿ = f + b0·u, < 0 for a reverse-acting
 *    plant); if unsure, set ±1 and fold the scaling into `k`.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, y) | one tick at the design's T_s |
 * | track(u, r, y) | in place of step while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | a clamp after the law: nothing winds up; the next move is from u_sat − u_ff |
 * | gains(), set_gains(g) | λ, k, b₀, φ in force (design::SMCGains); change them at run time |
 * | limits(), set_limits(lim) | the command's and its move's limits (design::SMCLimits); change them at run time |
 * | last_command(), sample_time(), valid(), reset() | the last command; T_s; whether the design ran; clear the rate's memory |
 *
 * The command's move from the last one is clamped into limits().actuator_rate·T_s, then the command
 * into limits().actuator. The law keeps only the last error, for the backward difference ė, so a clamp
 * winds nothing up: back_calculate records only the input applied, u_sat − u_ff, the base of the
 * next move. There is nothing to preload: track(u, r, y) keeps the last error current, so the step
 * after it at this r and y has ė = 0, no derivative kick, and records u as the command applied,
 * the base of the first move. A move limit turns the relay's jumps between ±k/b₀ into ramps.
 *
 * @note `ė` is estimated by backward difference `(e − e_prev)/Ts`, so a noisy `y`
 *       feeds noise straight into the surface — filter the measurement (or its
 *       derivative) on a real sensor. Ts comes from the design result: design
 *       at the loop's period.
 *
 * Example — regulate a position with a boundary layer to avoid actuator buzz:
 * @code
 * using namespace damp;
 * constexpr double kTs = 1e-3;
 * constexpr auto kSmc = design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, kTs);
 * static constinit SMCController ctrl{kSmc.as<float>()};
 * // In the loop:
 * float u = ctrl.step(r, y);
 * @endcode
 *
 * @tparam T     Scalar type (default: float)
 * @tparam Gains Where the gains live: void, the default, for members (settable), or the constants
 *               of a `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
 *
 * @see STSMCController for the chatter-free (second-order) sibling.
 * @see Utkin, "Variable Structure Systems with Sliding Modes," IEEE TAC 22(2),
 *      1977, https://doi.org/10.1109/TAC.1977.1101446
 * @see Slotine & Li, *Applied Nonlinear Control*, Prentice Hall, 1991 (ch. 7) —
 *      the standard textbook treatment of the surface/boundary-layer design.
 */
template<typename T = float, typename Gains = void>
class SMCController {
    using Store = detail::gain_store_t<Gains, detail::SMCGainSet<T>>; ///< The gains' storage
    using GainSet = Store::Set;                                       ///< The set it holds: its type says which terms
    static constexpr bool kHeld = !Store::constant;                   ///< The gains are members: set_gains changes them
    static constexpr bool kLayer = GainSet::boundary_layer;           ///< A boundary layer is held: the runtime's, or a design's with φ > 0
    using Fixed = detail::fixed_limits_t<Store>;                      ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>; ///< The limits are members: set_limits changes them
    using Command = detail::SisoCommand<T, GainSet::siso, Fixed>;     ///< The command's limits held, and its record

    template<typename, typename>
    friend class SMCController; // cross-precision converting ctor

public:
    constexpr SMCController() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr SMCController(const design::SMCResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : SMCController(result.template as<T>()) {}

    /**
     * @brief From the design result, which carries the gains, the limits and the sample time.
     *
     * A failed design, a T_s that is not finite and positive, a gain outside its domain or a limit
     * that is not a box is ill-formed under constant evaluation; at run time it leaves the
     * controller invalid (valid() false, output 0).
     */
    constexpr SMCController(const design::SMCResult<T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : cmd_(result.limits.actuator, result.limits.actuator_rate, result.Ts) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (!damp::finite_positive(result.Ts) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_sample_time);
        }
        valid_ = result.success && Command::admits(result.limits.actuator, result.limits.actuator_rate) && take(result.gains, result.Ts);
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a gain outside its domain, or a limit that is not a box
        }
    }

    /** @brief The same law, with its live state, in another scalar (or off a Law<kRes, T>'s gains, onto members). */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit SMCController(const SMCController<U, G>& other)
        : cmd_(other.cmd_, static_cast<T>(other.sample_time())),
          e_prev_(static_cast<T>(other.e_prev_)),
          first_(other.first_) {
        valid_ = other.valid_ && Command::admits(other.limits().actuator.template as<T>(), other.limits().actuator_rate.template as<T>())
              && take(other.gains().template as<T>(), static_cast<T>(other.sample_time()));
    }

    /**
     * @brief One tick: u = (k/b₀)·sign(λe + ė), e = r − y, its move clamped into limits().actuator_rate·T_s, then into limits().actuator
     *
     * The rate is the backward difference `ė = (e − e_prev)/Ts` over the design's Ts, zero on the
     * first tick (no derivative kick); the boundary layer φ > 0 softens the relay to sat(s/φ)
     * (smoother command, larger steady-state error).
     *
     * @param r Reference (setpoint)
     * @param y Measurement (plant output)
     * @return The command u, 0 when the law is invalid
     */
    [[nodiscard]] constexpr T step(T r, T y) {
        if (!valid_) {
            return T{0};
        }
        const T error = r - y;
        const T s = (k_->lambda * error) + rate(error); // λ weights the error against its rate
        // φ = 0: the hard relay. φ > 0: the saturation sat(s/φ), a linear ramp through |s| < φ.
        T relay = static_cast<T>(damp::sgn(s));
        if constexpr (kLayer) {
            if (k_->layer.inv_phi != T{0}) {
                relay = damp::clamp(s * k_->layer.inv_phi, T{-1}, T{1});
            }
        }
        return cmd_.emit(k_->relay * relay);
    }

    /**
     * @brief In place of step(@p r, @p y) while another source drives the plant, @p u the input applied
     *
     * The relay has no memory to preload: the last error is kept current, so the step after it at
     * this r and y has ė = 0 and no derivative kick, and @p u is recorded as the command applied,
     * the base of the first move.
     */
    constexpr void track(T u, T r, T y) {
        if (!valid_) {
            return;
        }
        static_cast<void>(rate(r - y));
        cmd_.hand_over(u);
    }

    /** @brief A clamp downstream: the law keeps only the last error, which no clamp winds up; the next move is from u_sat − u_ff, the law's share of what went out. */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) { cmd_.applied(u_sat, u_ff); }

    /** @brief The command the last step() returned, or the input the last track() recorded. */
    [[nodiscard]] constexpr T last_command() const { return cmd_.last(); }

    /** @brief False when default-constructed (no design: its T_s is a design's, so set_gains alone does not make it run) and when built from a design it refuses: step() returns 0. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Clear the rate's memory and the last command, the next move's base 0; keeps the gains and the limits. */
    constexpr void reset() {
        e_prev_ = T{0};
        cmd_.reset();
        first_ = true;
    }

    /** @brief The gains in force: the design's, or the last set_gains. */
    [[nodiscard]] constexpr design::SMCGains<T> gains() const {
        if constexpr (kLayer) {
            return {k_->lambda, k_->k, k_->b0, k_->layer.phi};
        } else {
            return {k_->lambda, k_->k, k_->b0, T{0}};
        }
    }

    /**
     * @brief Change the gains at run time; the next tick uses them
     *
     * Recomputes k/b₀ and 1/φ and keeps the last error. Refused (false, nothing changed) for λ or
     * k not finite and positive, b₀ zero or not finite, φ below 0 or not finite, a φ > 0 on a
     * `constexpr` design's Law designed with the hard relay, or a coefficient that overflows.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::SMCGains<T>& g)
        requires kHeld
    {
        return take(g, k_->Ts);
    }

    /** @brief The limits in force: the design's, or the last set_limits. */
    [[nodiscard]] constexpr design::SMCLimits<T> limits() const { return {.actuator = cmd_.actuator(), .actuator_rate = cmd_.actuator_rate()}; }

    /**
     * @brief Change the limits at run time; the next tick clamps into them. Refused (false, nothing changed) when an end is NaN or ±Inf, a lower end is above its upper one, or, on a `constexpr` design's ::Tunable, a limit its design left out bounds something (`::Dense` takes any). Absent on its Law, whose limits are constants of the type.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::SMCLimits<T>& lim)
        requires kLimitsHeld
    {
        return cmd_.set(lim.actuator, lim.actuator_rate, k_->Ts);
    }

    /** @brief Whether the law holds a limit on its command: the runtime does; a `constexpr` design's Law only where its design gives an ActuatorLimits. */
    static constexpr bool holds_actuator_limit = Command::holds_actuator;

    /** @brief Whether the law holds a limit on its command's move: the runtime does; a `constexpr` design's Law only where its design gives an ActuatorRateLimits. */
    static constexpr bool holds_move_limit = Command::holds_actuator_rate;

    /** @brief The limits on one tick's move at sample_time(): limits().actuator_rate·T_s, formed when the limit was set (unbounded where none is held). */
    [[nodiscard]] constexpr Bounds<1, T> actuator_move() const { return cmd_.actuator_move(); }

    /** @brief [s] The tick's sample period T_s. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

private:
    /** @brief Store @p g at the period @p Ts when it is in its domain; on a constexpr design's Law<kRes, T>, whose gains are the type's, only check it. */
    [[nodiscard]] constexpr bool take(const design::SMCGains<T>& g, T Ts) {
        const auto set = detail::smc_gain_set<kLayer, GainSet::siso>(g.lambda, g.k, g.b0, g.phi, Ts);
        if (!set) {
            return false;
        }
        if constexpr (kHeld) {
            k_.set = *set;
        }
        return true;
    }

    /** @brief The backward difference of the error @p e, 0 on the first tick; keeps @p e for the next. */
    [[nodiscard]] constexpr T rate(T e) {
        if (first_) {
            e_prev_ = e; // seed: this tick's rate is 0, no derivative kick
            first_ = false;
        }
        const T de = (e - e_prev_) * k_->inv_ts;
        e_prev_ = e;
        return de;
    }

    [[no_unique_address]] Store                                   k_{};          ///< The gains, T_s and the coefficients at it: members, or no storage on a constexpr design's Law<kRes, T>
    Command                                                       cmd_{};        ///< The command's limits and its move's (those held), the command the last step() returned or track() recorded, and the next move's base
    T                                                             e_prev_{};     ///< Previous error, for the backward-difference rate ė
    bool                                                          first_{true};  ///< Seed e_prev_ on the first tick (no derivative kick)
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false}; ///< From the design's success flag; gates step(); always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
SMCController(const design::SMCResult<T>&) -> SMCController<T>;

namespace detail {

/**
 * @brief An SMC design deploys as SMCController. The structure is the design's: one with the hard
 *        relay, φ = 0, holds no boundary layer, and its branch is no code. ::Tunable's set_gains
 *        refuses a φ > 0 there; ::Dense takes one.
 */
template<typename U>
struct law_family<design::SMCResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = SMCController<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        constexpr auto d = Res.template as<T>();
        return smc_gain_set<(Res.gains.phi != U{0}), siso_shape_of(Res.limits)>(d.gains.lambda, d.gains.k, d.gains.b0, d.gains.phi, d.Ts);
    }
};

} // namespace detail

} // namespace damp
