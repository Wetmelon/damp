// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file smc.hpp
 * @brief Designs and runs sliding-mode control: design::smc(gains, Ts, opts...) → SMCResult →
 *        SMCController.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export
#include "damp/controllers/detail/sliding_mode.hpp"
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/detail/siso_point.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/parts.hpp"
#include "damp/holds.hpp" // IWYU pragma: export (SMCController<float, void, Holds::point>)
#include "damp/law.hpp"   // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export (operating_point() returns one)
#include "damp/systems/transfer_function.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design::detail {

/** @brief The options design::smc takes. */
using smc_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits, kind::OperatingPoint>;
} // namespace design::detail

namespace design {

/**
 * @struct SMCGains
 * @brief Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant
 *        input gain b₀, and boundary-layer thickness φ.
 *
 * Passed to `design::smc`, stored in `SMCResult::gains`, and retuned at run time with
 * `SMCController::gains()` and `set_gains()`: the design takes the gains the runtime holds, so there is
 * no `SMCSpec`. SMC has no gain formula: you choose `lambda` and `k`,
 * and `design::smc` says how. Give each number by name:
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
 * @struct SMCResult
 * @brief Holds a sliding-mode design deployed at a sample period: the gains, the limits the law
 *        starts with, and Ts.
 *
 * The runtime differentiates the error by backward difference over T_s, and computes k/b₀, 1/T_s,
 * and 1/φ when the gains are set. Use `.as<U>()` to deploy in another scalar.
 *
 * @tparam T Scalar type (default: double)
 * @tparam Parts What the design holds beyond its gains and limits (damp::Holds): its operating point
 */
template<typename T = double, Holds Parts = Holds::none>
struct [[nodiscard]] SMCResult {
    static constexpr bool kPoint = detail::has(Parts, Holds::point); ///< The design is about an operating point
    using Point = detail::maybe<kPoint, OperatingPoint<0, 1, 1, T>, detail::SisoSlot::siso_design_point>;

    SMCGains<T>              gains{};                             ///< Controller gains λ, k, b₀, and φ
    detail::CommandLimits<T> limits{};                            ///< Initial limits on the command and command rate
    T                        Ts{T{0}};                            ///< Fixed-rate tick sample period [s]
    bool                     success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus             status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief The loop's input and output at the operating point, u_op and y_op, on a design about one (an OperatingPoint option) */
    [[no_unique_address]] Point operating_point{};

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr SMCResult<U, Parts> as() const {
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
 * Designs a first-order sliding-mode controller for a SISO plant of relative degree two. The plant is
 * @f$\ddot y = f + b_0 u@f$, where @f$f@f$ lumps the dynamics you do not model and the load. The law
 * forces the tracking error onto the sliding surface @f$s = \lambda e + \dot e@f$ and keeps it there
 * under a bounded disturbance and model error. The command is the relay
 * @f$(k/b_0)\,\operatorname{sign}(s)@f$, or with a boundary layer @f$\varphi > 0@f$ the saturation
 * @f$(k/b_0)\,\operatorname{sat}(s/\varphi)@f$, a linear ramp inside @f$|s| < \varphi@f$. Deploy as
 * `Law<kRes, T>` or construct an `SMCController` from the result.
 *
 * SMC has no gain formula: you choose `lambda` and `k`, as below. This call checks the gains and
 * deploys them at `Ts` with the limits among the options. The
 * scalar type follows `Ts`, so braced gains need no template argument.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kSmc = design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, kTs,
 *                                   design::ActuatorLimits{.lower = -2.0, .upper = 2.0});
 * static constinit Law<kSmc, float> smc; // each tick: u = smc.step(r, y);
 * @endcode
 *
 * @par Choosing the gains
 * - `lambda` sets how fast the error decays on the surface. Start near the bandwidth you want, in
 *   rad/s. A larger one is faster and amplifies more measurement noise.
 * - `k` has to exceed the worst disturbance, the bound on `|f|` in `ÿ = f + b0·u`. Increase it until
 *   disturbances are rejected.
 * - `phi` is the width of the boundary layer. With `phi = 0` the law switches between `±k/b0`, and
 *   the command chatters. With `phi > 0` the switch is a linear ramp for `|s| < phi`, which gives a
 *   continuous command for a small steady-state error. Add one rather than lowering `k`.
 * - `b0` is the plant's input gain, negative for a reverse-acting plant. If you do not know it, take
 *   ±1 and put the scale into `k`.
 *
 * For a continuous command without a boundary layer, see `design::stsmc`. On a first-order plant,
 * `ẏ = f + b0·u`, the surface contains the command itself and the law settles off the reference:
 * use `design::adrc` with `NX = 1`, or a PID.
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
 * - `OperatingPoint`: the loop's input and output where it works, `{.x = {}, .u, .y}`. The command is
 *   `u_op` plus the relay's share, and the limits are absolute.
 *
 * It takes no `Handover`: the offset that fades would act as a disturbance, and beside the load it can exceed `k`, which
 * takes the loop off its surface. With an `ActuatorRateLimits` the command ramps from the input that `track()` took.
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
    requires(!detail::design_option<T>)
constexpr SMCResult<T, detail::siso_parts<Opts...>> smc(const SMCGains<T>& gains, T Ts, const Opts&... opts) {
    using Result = SMCResult<T, detail::siso_parts<Opts...>>;
    detail::check_siso_options<detail::smc_options, Opts...>();
    static_cast<void>(detail::check_loop_point<Opts...>());
    const detail::CommandLimits<T> limits{.actuator = detail::siso_actuator_limits_of<T>(opts...), .actuator_rate = detail::siso_actuator_rate_limits_of<T>(opts...)};
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    if (!limits.valid() || !detail::smc_gain_set(gains.lambda, gains.k, gains.b0, gains.phi, Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{.gains = gains, .limits = limits, .Ts = Ts};
    if (!detail::take_loop_point(out, opts...)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    detail::set_status(out, DesignStatus::ok);
    return out;
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto smc(const SMCGains<T>& gains, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return smc(gains, T{0}, opts...);
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Runs a first-order sliding-mode controller, which drives the tracking error onto a line in
 *        the error and error-rate plane and holds it there.
 *
 * On that line, the sliding surface, the error decays at the rate you choose, under any disturbance
 * or model error that the switching gain exceeds.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * static constinit SMCController smc{design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, kTs).as<float>()};
 * // each tick:
 * float u = smc.step(r, y);
 * @endcode
 *
 * `design::smc` says how to choose the gains, and when to use another law.
 *
 * The error's rate is its backward difference, `(e − e_prev)/Ts`, so a noisy y puts its noise on
 * the surface. Filter the measurement on a real sensor.
 *
 * @par Limits
 * The command's move is clamped into `actuator_rate_limits()` times Ts, then the command into
 * `actuator_limits()`. The law keeps only the last error, so a clamp winds nothing up. A move limit
 * turns the jumps between `±k/b0` into ramps. The move is from the law's share of the input applied
 * last tick: its last command, `u_sat − u_ff` after a `back_calculate`, or the u a `track` handed
 * over from. After construction and `reset()` it is from 0.
 *
 * @par Operating point
 * A design about a point (an `OperatingPoint` option) gives a law whose command is `u_op` plus the relay's share, so at
 * rest at the point it is `u_op`. The command, the limits on it, `track`'s u, `back_calculate`'s arguments, and
 * `last_command()` are absolute. The error e = r − y has no point: `y_op` cancels in it, so the law holds
 * `y_op` for `operating_point()` alone.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, y) | one tick at the design's sample period |
 * | track(u, r, y) | in place of `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the law clamped the command |
 * | gains(), set_gains(g) | `lambda`, `k`, `b0`, and `phi` in force (`design::SMCGains`); changes them at run time |
 * | set_gains(res) | installs another design of `design::smc` at the same sample period, and keeps the limits and the memory |
 * | actuator_limits(), actuator_rate_limits() | the limits on the command and on its rate, as the design's options |
 * | set_limits(opts...) | changes the limits given, and keeps the others |
 * | last_command(), sample_time() | the last command; the sample period |
 * | saturated() | whether the last command is at a limit, on a law without an `ActuatorRateLimits` |
 * | operating_point(), set_operating_point(op) | the point the law works about, u_op and y_op, on a design about one; moves it at run time |
 * | valid(), reset() | whether the law runs; clears the last error and the last command |
 *
 * @par Algorithm
 * With @f$e = r - y@f$, the surface and the law are
 * @f[
 *   s = \lambda e + \dot e,\qquad u = \frac{k}{b_0}\,\operatorname{sat}(s/\phi),
 * @f]
 * where @f$\operatorname{sat}@f$ is the true sign for @f$\phi = 0@f$. On @f$s = 0@f$ the error
 * decays as @f$e(t) = e(0)\,e^{-\lambda t}@f$. The surface is the case of relative degree 2 of
 * Slotine's @f$(d/dt + \lambda)^{n-1} e@f$. For the plant @f$\ddot y = f + b_0 u@f$ it obeys
 * @f$\dot s = -b_0 u + \ldots@f$, so the term above drives it to 0 in finite time while @f$k@f$
 * exceeds the disturbance.
 *
 * @tparam T     Scalar type (default: float)
 * @tparam Gains Where the gains live: in the object (void, the default), or as `Law<kRes, T>` and
 *               its `::Tunable` name it
 *
 * @see "Variable Structure Systems with Sliding Modes" (Utkin, 1977), IEEE TAC 22(2),
 *      https://doi.org/10.1109/TAC.1977.1101446
 * @see "Applied Nonlinear Control" (Slotine & Li, 1991), Prentice Hall, ch. 7: the surface and the
 *      boundary layer
 * @tparam Parts What the law holds beyond its gains (damp::Holds; on its own members, a Law's design
 *               says): `Holds::point`, it works about an operating point
 */
template<typename T = float, typename Gains = void, Holds Parts = Holds::none>
class SMCController {
    using Store = detail::gain_store_t<Gains, detail::SMCGainSet<T, detail::SmcParts::layer, detail::SisoShape{.point = detail::has(Parts, Holds::point)}>>; ///< The gains' storage
    using GainSet = Store::Set;                                                                                                                              ///< The set it holds: its type says which terms
    static constexpr bool kHeld = !Store::constant;                                                                                                          ///< The gains are members: set_gains changes them
    static constexpr bool kLayer = GainSet::boundary_layer;                                                                                                  ///< A boundary layer is held: the runtime's, or a design's with φ > 0
    using Fixed = detail::fixed_limits_t<Store>;                                                                                                             ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>;                                                                                        ///< The limits are members: set_limits changes them
    using Command = detail::SisoCommand<T, GainSet::siso, Fixed>;                                                                                            ///< The command's limits held, and its record

    static constexpr bool kPoint = Command::holds_point; ///< The law works about an operating point

    template<typename, typename, Holds>
    friend class SMCController; // cross-precision converting ctor

    friend struct detail::Access; // the hooks the composites read

    /** @brief Whether the law holds a limit of the option kind @p Kind: the runtime does; a `constexpr` design's Law and its ::Tunable only where the design gives it. */
    template<typename Kind>
    static constexpr bool holds_limit = Command::template holds<Kind>;

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store   k_{};         ///< The gains, T_s, and the coefficients at it: members, or no storage on a constexpr design's Law<kRes, T>
    T                             e_prev_{};    ///< Previous error, for the backward-difference rate ė
    [[no_unique_address]] Command cmd_{};       ///< The command's limits and its move's (those held), the command the last step() returned or track() recorded, the next move's base, and the last tick's status
    bool                          first_{true}; ///< Seed e_prev_ on the first tick (no derivative kick)

    /** @brief From the design's success flag; gates step(); always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned. */
    constexpr SMCController() = default;

    /** @brief Runs a design in another scalar, converted to `T`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr SMCController(const design::SMCResult<U, Parts>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : SMCController(damp::as<T>(result)) {}

    /**
     * @brief Runs a design of `design::smc`, with the gains, the limits, and the sample period.
     *
     * A failed design, a gain out of its domain, or a limit that is not a box does not compile when
     * it is constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.
     */
    constexpr SMCController(const design::SMCResult<T, Parts>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : cmd_(result.limits.actuator, result.limits.actuator_rate, result.Ts) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (!damp::finite_positive(result.Ts) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_sample_time);
        }
        valid_ = result.success && Command::admits(result.limits.actuator, result.limits.actuator_rate) && take(result.gains, result.Ts);
        cmd_.start_about(result);
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a gain outside its domain, or a limit that is not a box
        }
    }

    /** @brief Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`. */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit SMCController(const SMCController<U, G, Parts>& other)
        : e_prev_(static_cast<T>(other.e_prev_)),
          cmd_(other.cmd_, static_cast<T>(other.sample_time())),
          first_(other.first_) {
        valid_ = other.valid_ && Command::admits(damp::as<T>(other.limits().actuator), damp::as<T>(other.limits().actuator_rate))
              && take(damp::as<T>(other.gains()), static_cast<T>(other.sample_time()));
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick and returns the command.
     *
     * The error's rate is 0 on the first tick, so it has no derivative kick.
     *
     * @param r Reference
     * @param y Measurement
     * @return The command u, inside the limits; 0 on a law that is not `valid()`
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
        return cmd_.emit(cmd_.absolute(k_->relay * relay));
    }

    /**
     * @brief Takes the place of `step(r, y)` while another source drives the plant.
     *
     * The law has no memory to preload. `track` keeps the last error current, so a `step` at the
     * same @p r and @p y has no derivative kick, and records @p u, so the first move is from it.
     *
     * @param u The input applied to the plant
     * @param r Reference
     * @param y Measurement
     */
    constexpr void track(T u, T r, T y) {
        if (!valid_) {
            return;
        }
        static_cast<void>(rate(r - y));
        cmd_.hand_over(u);
    }

    /**
     * @brief Records the input the plant received, where a stage after the law clamped its command.
     *
     * Nothing winds up, so this only sets where the next move starts from: `u_sat − u_ff`, the
     * law's share of what went out.
     *
     * @param u_sat The input the plant received
     * @param u_ff  What was added to the law's command before the clamp
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) { cmd_.applied(u_sat, u_ff); }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits on the command in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::ActuatorLimits<1, T> actuator_limits() const { return detail::limit_option<design::ActuatorLimits<1, T>>(limits()); }

    /** @brief Returns the limits on the command's rate in force, per second: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::ActuatorRateLimits<1, T> actuator_rate_limits() const { return detail::limit_option<design::ActuatorRateLimits<1, T>>(limits()); }

    /**
     * @brief Changes the limits given, from the next tick on, and keeps the others.
     *
     * It takes the options that the design takes, `ActuatorLimits` and `ActuatorRateLimits`: one or both,
     * in any order. An end left out is unbounded. To move one end, change it on what the getter returns:
     * `auto lim = law.actuator_limits(); lim.upper = 0.8f;`. Refused as a whole (false, nothing changed)
     * for an end that is NaN or ±Inf, or a lower end above its upper one. A limit that the design of a
     * `Law<kRes, T>::Tunable` left out does not compile, and `::Dense` takes it. A `Law<kRes, T>`,
     * whose limits are constants of the type, has no `set_limits`.
     *
     * @param opts The limits to change
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(kLimitsHeld && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::command_limit_kinds>(*this, opts...);
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the command of the last `step()`, or the input the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return cmd_.last(); }

    /**
     * @brief Returns whether the last command is at an end of `actuator_limits()`. A `back_calculate` does not change it, and after a `track` it says so of the input tracked.
     *
     * Absent on a law that holds an `ActuatorRateLimits`, as every `::Dense` one does: it does not keep where its last move started.
     */
    [[nodiscard]] constexpr bool saturated() const
        requires(!Command::holds_actuator_rate)
    {
        return cmd_.saturated();
    }

    /**
     * @brief Returns whether the law has a design it runs.
     *
     * False when default-constructed, and when built from a design it refuses: `step()` then
     * returns 0. `set_gains(g)` alone does not make it valid, since the sample period comes from a
     * design; `set_gains(res)` does.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Clears the last error and the last command, and keeps the gains and the limits. The next move is from 0. */
    constexpr void reset() {
        e_prev_ = T{0};
        cmd_.reset();
        first_ = true;
    }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns the gains in force: the design's, or the last ones `set_gains` took. */
    [[nodiscard]] constexpr design::SMCGains<T> gains() const {
        if constexpr (kLayer) {
            return {k_->lambda, k_->k, k_->b0, k_->layer.phi};
        } else {
            return {k_->lambda, k_->k, k_->b0, T{0}};
        }
    }

    /**
     * @brief Changes the gains, from the next tick on, and keeps the last error.
     *
     * Refused (false, nothing changed) for a `lambda` or a `k` that is not finite and positive, a
     * `b0` that is 0 or not finite, a `phi` that is below 0 or not finite, or a coefficient that
     * overflows. A `Law<kRes, T>::Tunable` also refuses a `phi > 0` on a design without a boundary
     * layer, which `::Dense` takes. A `Law<kRes, T>`, whose gains are constants of the type, has no
     * `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::SMCGains<T>& g)
        requires kHeld
    {
        return take(g, k_->Ts);
    }

    /**
     * @brief Installs another design of `design::smc`, in any scalar, from the next tick on.
     *
     * The limits, the last error, and the last command stay. A law that is not `valid()`, such
     * as one default-constructed, starts as one built from the design, with its limits and its
     * sample period.
     *
     * @return false, nothing changed, for a failed design, one at another sample period, or gains
     *         `set_gains(g)` refuses
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::SMCResult<U, Parts>& result) {
        const auto design = damp::as<T>(result);
        if (!detail::install_redesign(*this, design)) {
            return false;
        }
        if constexpr (kPoint) {
            cmd_.set_point(detail::siso_point_of<T>(design));
        }
        return true;
    }

    /** @brief Returns the sample period Ts [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    // ---- operating point ----------------------------------------------------------------

    /**
     * @brief Returns the operating point the law works about: the loop's u_op and y_op, the design's
     *        or the last one `set_operating_point` took.
     *
     * Present on a law whose design is about a point. The plant's x there is not the law's: it reads none of it.
     */
    [[nodiscard]] constexpr design::OperatingPoint<0, 1, 1, T> operating_point() const
        requires kPoint
    {
        return cmd_.point().as_operating_point();
    }

    /**
     * @brief Moves the law to another operating point, from the next tick on.
     *
     * @p op is the plant's point, as every runtime's `set_operating_point` takes it: the law takes
     * its `.u`, 0 when left out, and its `.y`, and not its `.x`. The error's memory and the limits stay where
     * they are, so at rest the command moves by the difference of the points' u. Refused (false,
     * nothing changed) for an entry that is not finite. Absent on a `constexpr` design's
     * `Law<kRes, T>`, whose point is a constant of the type, and on a law whose design took no point.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires(kPoint && kHeld)
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        const auto to = detail::siso_point_given<T>(op);
        if (to) {
            cmd_.set_point(*to);
        }
        return to.has_value();
    }

private:
    // ---- installing a design ------------------------------------------------------------

    /** @brief Store @p g at the period @p Ts when it is in its domain; on a constexpr design's Law<kRes, T>, whose gains are the type's, only check it. */
    [[nodiscard]] constexpr bool take(const design::SMCGains<T>& g, T Ts) {
        const auto set = detail::smc_gain_set<GainSet::parts, GainSet::siso>(g.lambda, g.k, g.b0, g.phi, Ts);
        if (!set) {
            return false;
        }
        if constexpr (kHeld) {
            k_.set = *set;
        }
        return true;
    }

    // ---- the tick -----------------------------------------------------------------------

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

    // ---- the limits it holds ------------------------------------------------------------

    /** @brief Returns the limits as the law stores them (detail::Access). */
    [[nodiscard]] constexpr detail::CommandLimits<T> limits() const { return cmd_.limits(); }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const detail::CommandLimits<T>& lim)
        requires kLimitsHeld
    {
        return cmd_.set(lim.actuator, lim.actuator_rate, k_->Ts);
    }

    /** @brief Returns the limits on one tick's move, the rate limits times Ts: unbounded where the law holds none. */
    [[nodiscard]] constexpr Bounds<1, T> actuator_move() const { return cmd_.actuator_move(); }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar and what it holds. */
template<typename T, Holds Parts>
SMCController(const design::SMCResult<T, Parts>&) -> SMCController<T, void, Parts>;

namespace detail {

/**
 * @brief An SMC design deploys as SMCController. The structure is the design's: one with the hard
 *        relay, φ = 0, holds no boundary layer, and its branch is no code. ::Tunable's set_gains
 *        refuses a φ > 0 there; ::Dense takes one.
 */
template<typename U, Holds Parts>
struct law_family<design::SMCResult<U, Parts>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = SMCController<T, Gains, Parts>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        constexpr auto d = damp::as<T>(Res);
        return smc_gain_set<part_if(Res.gains.phi != U{0}, SmcParts::layer), siso_shape_of(Res)>(d.gains.lambda, d.gains.k, d.gains.b0, d.gains.phi, d.Ts);
    }
};

} // namespace detail

} // namespace damp
