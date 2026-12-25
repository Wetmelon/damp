// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file stsmc.hpp
 * @brief Designs and runs super-twisting (second-order sliding-mode) control: design::stsmc(spec,
 *        Ts, opts...) → STSMCResult → STSMCController, continuous finite-time rejection of a
 *        Lipschitz matched disturbance.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/anti_windup.hpp"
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
#include "damp/holds.hpp" // IWYU pragma: export (STSMCController<float, void, Holds::point>)
#include "damp/law.hpp"   // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export (operating_point() returns one)
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design::detail {

/** @brief The options design::stsmc takes. */
using stsmc_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits, kind::OperatingPoint>;
} // namespace design::detail

namespace design {

/**
 * @struct STSMCGains
 * @brief Specifies a super-twisting controller's gains k₁ and k₂, plant input gain b₀, surface slope
 *        λ, linear gain k_lin, and smoothed-sign half-width φ.
 *
 * Passed to `design::stsmc` when you tune `k1` and `k2` yourself, stored in `STSMCResult::gains`,
 * and retuned at run time with `STSMCController::gains()` and `set_gains()`:
 * `design::stsmc({.k1 = 2.0, .k2 = 2.2, .b0 = 1.0, .lambda = 5.0}, Ts)`. `k1` and `k2` act on the
 * sliding variable's rate ṡ = b₀u + d, and the law divides them by `b0` to form its command.
 *
 * @tparam T Scalar type (deduced from k1 when the type is named)
 */
template<typename T = double>
struct STSMCGains {
    T                        k1{};     ///< Gain k₁ on √|s|·sign(s), in units of ṡ, > 0
    damp::type_identity_t<T> k2{};     ///< Integral gain k₂ on sign(s), in units of ṡ per second, > 0
    damp::type_identity_t<T> b0{};     ///< Plant input gain b₀ in ṡ = b₀u + d (ÿ = f + b₀u for step(r, y)), finite and nonzero (< 0 for a reverse-acting plant)
    damp::type_identity_t<T> lambda{}; ///< Slope λ of step(r, y)'s surface σ = −(λe + ė) [1/s], ≥ 0; 0 when you pass s to step_sliding(s) yourself
    damp::type_identity_t<T> k_lin{};  ///< Linear gain k_lin of the generalized algorithm, ≥ 0; 0 (default) is the classic algorithm
    damp::type_identity_t<T> phi{};    ///< Smoothed-sign half-width φ, ≥ 0; 0 (default) is the true sign. Exact for |s| ≥ φ, so |s| settles within about φ

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr STSMCGains<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct STSMCSpec
 * @brief Specifies a super-twisting controller by the bound L on the matched disturbance's rate, |ḋ| ≤ L.
 *
 * Passed to `design::stsmc`, which computes the gains by a standard sufficient choice (Levant;
 * Moreno and Osorio), @f$k_1 = 1.5\sqrt{L}@f$ and @f$k_2 = 1.1 L@f$, both multiplied by `gain_factor`:
 * `design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, Ts)`.
 *
 * The law runs on @f$\dot s = b_0 u + d@f$, with @f$b_0@f$ the plant's input gain, and divides its
 * gains by it: give `L` in units of @f$\dot s@f$ per second, an acceleration per second on a plant
 * @f$\ddot y = f + b_0 u@f$.
 *
 * @tparam T Scalar type (deduced from disturbance_bound when the type is named)
 */
template<typename T = double>
struct STSMCSpec {
    T                        disturbance_bound{}; ///< Upper bound L on disturbance rate |ḋ|, in units of ṡ per second, > 0
    damp::type_identity_t<T> b0{};                ///< Plant input gain b₀ in ṡ = b₀u + d (ÿ = f + b₀u for step(r, y)), finite and nonzero (< 0 for a reverse-acting plant)
    damp::type_identity_t<T> lambda{};            ///< Slope λ of step(r, y)'s surface [1/s], ≥ 0; 0 when you pass s to step_sliding(s) yourself
    damp::type_identity_t<T> k_lin{};             ///< Linear gain k_lin of the generalized algorithm, ≥ 0; 0 (default) is the classic algorithm
    damp::type_identity_t<T> phi{};               ///< Smoothed-sign half-width φ, ≥ 0; 0 (default) is the true sign
    damp::type_identity_t<T> gain_factor{T{1}};   ///< Factor on both k₁ and k₂, for robustness to model error, ≥ 1 (default 1)
};

/**
 * @struct STSMCResult
 * @brief Holds a super-twisting design deployed at a sample period: the gains, the limits the law
 *        starts with, and Ts.
 *
 * @see "Strict Lyapunov Functions for the Super-Twisting Algorithm" (Moreno & Osorio, 2012),
 *      IEEE TAC
 *
 * @tparam T     Scalar type (default: double)
 * @tparam Parts What the design holds beyond its gains and limits (damp::Holds): its operating point
 */
template<typename T = double, Holds Parts = Holds::none>
struct [[nodiscard]] STSMCResult {
    static constexpr bool kPoint = detail::has(Parts, Holds::point); ///< The design is about an operating point
    using Point = detail::maybe<kPoint, OperatingPoint<0, 1, 1, T>, detail::SisoSlot::siso_design_point>;

    STSMCGains<T>            gains{};                             ///< Controller gains k₁, k₂, λ, k_lin, and φ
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
    constexpr STSMCResult<U, Parts> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The gains deployed at @p Ts with the ActuatorLimits and ActuatorRateLimits among `opts`: refused as design::stsmc documents. */
template<typename T, typename... Opts>
constexpr STSMCResult<T, siso_parts<Opts...>> stsmc_deployed(const STSMCGains<T>& gains, T Ts, const Opts&... opts) {
    using Result = STSMCResult<T, siso_parts<Opts...>>;
    check_siso_options<stsmc_options, Opts...>();
    static_cast<void>(check_loop_point<Opts...>());
    const detail::CommandLimits<T> limits{.actuator = siso_actuator_limits_of<T>(opts...), .actuator_rate = siso_actuator_rate_limits_of<T>(opts...)};
    if (!damp::finite_positive(Ts)) {
        return refused<Result>(DesignStatus::invalid_sample_time);
    }
    if (!limits.valid() || !stsmc_gain_set(gains.k1, gains.k2, gains.b0, gains.lambda, gains.k_lin, gains.phi, Ts)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{.gains = gains, .limits = limits, .Ts = Ts};
    if (!take_loop_point(out, opts...)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    set_status(out, DesignStatus::ok);
    return out;
}

} // namespace detail

/**
 * @brief Designs a super-twisting controller from a bound on the matched disturbance's rate, deployed at Ts.
 *
 * Designs a super-twisting controller, a sliding mode with a continuous command. It is a
 * second-order sliding mode for a sliding variable of relative degree one, @f$\dot s = b_0 u + d@f$, and
 * rejects a matched disturbance of bounded rate, @f$|\dot d| \le L@f$, with finite-time convergence.
 * The discontinuity is under an integrator, so the command has none of the boundary-layer chattering
 * of a first-order SMC. `step(r, y)` builds the sliding variable from `e = r - y` and `lambda`, and
 * `step_sliding(s)` takes one you form yourself. Deploy as `Law<kRes, T>` or construct an
 * `STSMCController` from the result.
 *
 * Give the plant's input gain `b0`, negative for a reverse-acting plant: `step(r, y)` assumes
 * @f$\ddot y = f + b_0 u@f$, and the law divides its gains by @f$b_0@f$, as `design::smc` divides its
 * relay. The limits are in the command's units, and `L` in the units of @f$\dot s@f$ per second, an
 * acceleration per second for `step(r, y)`.
 *
 * This overload takes the bound @f$L@f$ and sets @f$k_1 = 1.5\sqrt{L}@f$ and @f$k_2 = 1.1 L@f$, a
 * standard sufficient choice (Levant; Moreno and Osorio). It multiplies both by the spec's
 * `gain_factor`, at least 1, for robustness to model error. The scalar type follows `Ts` in both
 * overloads, so braces need no template argument.
 *
 * Set `k_lin > 0` for a noisy measurement, or for a higher-order or under-modelled actuator such as
 * a hydraulic swash-plate stage. That selects the generalized super-twisting algorithm. Its linear
 * damping terms, @f$k_{\text{lin}}\, s@f$, stiffen the convergence and make the loop less sensitive
 * to the @f$|s|^{1/2}@f$ term, which amplifies sensor noise. It is the usual cure when the classic
 * algorithm still chatters on real hardware.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kSt = design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, kTs,
 *                                    design::ActuatorLimits{.lower = -1.0, .upper = 1.0});
 * static constinit Law<kSt, float> st; // each tick: u = st.step(r, y);
 * @endcode
 *
 * @param spec Bound L on |ḋ|, plant input gain b₀, surface slope λ [1/s], linear gain k_lin, smoothed-sign half-width φ, and gain factor.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref STSMCResult) holding the gains, initial limits, and sample period Ts.
 *
 * @par Options
 * - `ActuatorLimits`: clamps the command `step()` returns, and the integral state `v` holds against
 *   that clamp (conditional integration).
 * - `ActuatorRateLimits`: limits the command's rate, and `v` holds against that clamp too.
 * - `OperatingPoint`: the loop's input and output where it works, `{.x = {}, .u, .y}`. The command is
 *   `u_op` plus the super-twisting terms, and the limits are absolute.
 *
 * It takes no `Handover`, as there is nothing left to fade: `track()` sets the integral `v` so that the next command is
 * the input tracked, clamped into the actuator limits.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `disturbance_bound` is not finite and positive, `b0` is zero or not finite,
 *   `gain_factor` is below 1 or not finite, `lambda`, `k_lin`, or `phi` is negative or not finite, a
 *   coefficient (`k1/b0`, `k2/b0`, `1/Ts`) overflows, or an `ActuatorLimits` or `ActuatorRateLimits`
 *   is not a box.
 *
 * @par Algorithm
 * The control law is
 * @f[
 *   u = -\frac{k_1}{b_0}\left(|s|^{1/2}\operatorname{sign}(s) + k_{\text{lin}}\, s\right) + v,\qquad
 *   \dot v = -\frac{k_2}{b_0}\left(\operatorname{sign}(s) + 3 k_{\text{lin}} |s|^{1/2}\operatorname{sign}(s) + 2 k_{\text{lin}}^2 s\right),
 * @f]
 * which is the classic super-twisting algorithm on @f$\dot s = b_0 u + d@f$ at
 * @f$k_{\text{lin}} = 0@f$. The integral state @f$v@f$, in the command's units, is what makes
 * @f$u@f$ continuous. The law forms @f$k_1/b_0@f$ and @f$k_2/b_0@f$ once, where the gains are set. The runtime updates it by explicit Euler, so keep the
 * gains matched to the sample rate. Noise on @f$s@f$ is the main source of chattering on real
 * hardware: if you differentiate a noisy signal to form @f$s@f$, filter it first, or supply
 * @f$s@f$ directly.
 *
 * @see "Sliding order and sliding accuracy in sliding mode control" (Levant, 2003)
 * @see "Strict Lyapunov Functions for the Super-Twisting Algorithm" (Moreno & Osorio, 2012),
 *      IEEE TAC, https://doi.org/10.1109/TAC.2012.2186179
 * @see smc() for the first-order (boundary-layer) sliding-mode controller
 */
template<typename T, typename... Opts>
    requires(!detail::design_option<T>)
constexpr STSMCResult<T, detail::siso_parts<Opts...>> stsmc(const STSMCSpec<T>& spec, T Ts, const Opts&... opts) {
    const T    L = spec.disturbance_bound;
    const bool in_domain = damp::finite_positive(L) && damp::isfinite(spec.gain_factor) && spec.gain_factor >= T{1};
    const auto gains = in_domain ? STSMCGains<T>{
                                       .k1 = spec.gain_factor * static_cast<T>(1.5) * damp::sqrt(L),
                                       .k2 = spec.gain_factor * static_cast<T>(1.1) * L,
                                       .b0 = spec.b0,
                                       .lambda = spec.lambda,
                                       .k_lin = spec.k_lin,
                                       .phi = spec.phi,
                                   }
                                 : STSMCGains<T>{}; // refused below: k₁ = k₂ = 0
    return detail::stsmc_deployed(gains, Ts, opts...);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto stsmc(const STSMCSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return stsmc(spec, T{0}, opts...);
}

/**
 * @brief Designs a super-twisting controller from the gains k₁ and k₂ you choose, deployed at Ts.
 *
 * Use this overload when you tune `k1` and `k2` yourself, without the disturbance bound:
 * `design::stsmc({.k1 = 2.0, .k2 = 2.2, .b0 = 1.0, .lambda = 5.0}, kTs)`. It takes the same options as
 * the `STSMCSpec` overload and is refused in the same way.
 *
 * @param gains Gains k₁ and k₂, plant input gain b₀, surface slope λ [1/s], linear gain k_lin, and smoothed-sign half-width φ.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref STSMCResult) holding the gains, initial limits, and sample period Ts.
 *
 * @par Errors
 * - `invalid_parameter`: `k1` or `k2` is not finite and positive, or `b0` is zero or not finite.
 */
template<typename T, typename... Opts>
    requires(!detail::design_option<T>)
constexpr STSMCResult<T, detail::siso_parts<Opts...>> stsmc(const STSMCGains<T>& gains, T Ts, const Opts&... opts) {
    return detail::stsmc_deployed(gains, Ts, opts...);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto stsmc(const STSMCGains<T>& gains, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return stsmc(gains, T{0}, opts...);
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Runs a super-twisting controller, a sliding mode with a continuous command.
 *
 * It drives a sliding variable s to 0 in finite time against a disturbance whose rate is bounded.
 * It is for a sliding variable of relative degree 1, `ṡ = b0·u + d`, with b0 the design's input
 * gain. The switching term is integrated into the state v, so the command is continuous and needs no
 * boundary layer. The output is the sliding-mode part
 * alone: add a feedforward separately.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * static constinit STSMCController sta{design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0}, kTs).as<float>()}; // |ḋ| ≤ 2
 * // each tick, s your sliding variable:
 * float u = sta.step_sliding(s);
 * @endcode
 *
 * @par Ticks
 * - `step_sliding(s)` takes the sliding variable you form yourself.
 * - `step(r, y)` forms it from the error `e = r − y`, as `σ = −(λ·e + ė)` with ė the backward
 *   difference. This is the surface of an @ref SMCController, signed so that `σ̇ = b0·u + d` for
 *   the plant `ÿ = b0·u + d`.
 *
 * Each has its form of `track`: `track_sliding(u, s)` and `track(u, r, y)`.
 *
 * @par Limits and anti-windup
 * The command's move is clamped into `actuator_rate_limits()` times Ts, then the command into
 * `actuator_limits()`. Against those clamps, and one reported with `back_calculate`, v gives back
 * what the tick added, up to what the clamp cut off (conditional integration). The move is from the
 * law's share of the input applied last tick: its last command, `u_sat − u_ff` after a
 * `back_calculate`, or the u a `track` handed over from. After construction and `reset()` it is
 * from 0.
 *
 * @par Handing over
 * While another source drives the plant (an operator, another law), call `track` in place of the
 * tick. It preloads v so that the next tick, at the same s or the same r and y, returns u clamped
 * into `actuator_limits()`.
 *
 * @par Operating point
 * A design about a point (an `OperatingPoint` option) gives a law whose command is `u_op` plus the super-twisting terms, so at
 * rest at the point it is `u_op`. The command, the limits on it, `track`'s u, `back_calculate`'s arguments, and
 * `last_command()` are absolute. The error e = r − y has no point: `y_op` cancels in it, so the law holds
 * `y_op` for `operating_point()` alone.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, y), step_sliding(s) | one tick, on the error or on your sliding variable |
 * | track(u, r, y), track_sliding(u, s) | in place of each while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the law clamped the command |
 * | gains(), set_gains(g) | `k1`, `k2`, `b0`, `lambda`, `k_lin`, and `phi` in force (`design::STSMCGains`); changes them at run time |
 * | set_gains(res) | installs another design of `design::stsmc` at the same sample period, and keeps the limits and the memory |
 * | actuator_limits(), actuator_rate_limits() | the limits on the command and on its rate, as the design's options |
 * | set_limits(opts...) | changes the limits given, and keeps the others |
 * | integral_state() | the integral state v |
 * | last_command(), sample_time() | the last command; the sample period |
 * | saturated() | whether the last command is at a limit, on a law without an `ActuatorRateLimits` |
 * | operating_point(), set_operating_point(op) | the point the law works about, u_op and y_op, on a design about one; moves it at run time |
 * | valid(), reset() | whether the law runs; clears v, the last error, and the last command |
 *
 * @par Algorithm
 * @f[
 *   u = -\frac{k_1}{b_0}\bigl(|s|^{1/2}\operatorname{sign}(s) + k_{lin}\,s\bigr) + v,\qquad
 *   \dot v = -\frac{k_2}{b_0}\bigl(\operatorname{sign}(s) + 3 k_{lin}\,|s|^{1/2}\operatorname{sign}(s) + 2 k_{lin}^2\,s\bigr) .
 * @f]
 * With @f$k_{lin} = 0@f$ this is Levant's super-twisting algorithm. With @f$k_{lin} > 0@f$ the
 * generalized form adds linear damping, for a noisy plant or one of higher order. The state @f$v@f$
 * is updated by explicit Euler.
 *
 * @tparam T     Scalar type (default: float)
 * @tparam Gains Where the gains live: in the object (void, the default), or as `Law<kRes, T>` and
 *               its `::Tunable` name it
 * @see "Strict Lyapunov Functions for the Super-Twisting Algorithm" (Moreno & Osorio, 2012), IEEE
 *      TAC, https://doi.org/10.1109/TAC.2012.2186179
 * @tparam Parts What the law holds beyond its gains (damp::Holds; on its own members, a Law's design
 *               says): `Holds::point`, it works about an operating point
 */
template<typename T = float, typename Gains = void, Holds Parts = Holds::none>
class STSMCController {
    using Store = detail::gain_store_t<Gains, detail::STSMCGainSet<T, detail::SmcParts::layer | detail::SmcParts::linear, detail::SisoShape{.point = detail::has(Parts, Holds::point)}>>; ///< The gains' storage
    using GainSet = Store::Set;                                                                                                                                                           ///< The set it holds: its type says which terms
    static constexpr bool kHeld = !Store::constant;                                                                                                                                       ///< The gains are members: set_gains changes them
    using Fixed = detail::fixed_limits_t<Store>;                                                                                                                                          ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>;                                                                                                                     ///< The limits are members: set_limits changes them
    using Command = detail::SisoCommand<T, GainSet::siso, Fixed>;                                                                                                                         ///< The command's limits held, and its record
    static constexpr bool kLinear = GainSet::linear;                                                                                                                                      ///< k_lin is held: the runtime's, or a design's with k_lin > 0
    static constexpr bool kSmoothed = GainSet::smoothed;                                                                                                                                  ///< φ is held: the runtime's, or a design's with φ > 0

    static constexpr bool kPoint = Command::holds_point; ///< The law works about an operating point

    template<typename, typename, Holds>
    friend class STSMCController; // cross-precision converting ctor

    friend struct detail::Access; // the hooks the composites read

    /** @brief Whether the law holds a limit of the option kind @p Kind: the runtime does; a `constexpr` design's Law and its ::Tunable only where the design gives it. */
    template<typename Kind>
    static constexpr bool holds_limit = Command::template holds<Kind>;

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store k_{}; ///< The gains, T_s, and 1/T_s: members, or no storage on a constexpr design's Law<kRes, T>

    T v_{T{0}};      ///< The integral state v
    T v_base_{T{0}}; ///< v before the last tick added to it: what a clamp holds it back toward (the step is v − base)
    T e_prev_{T{0}}; ///< Previous error, for the (r, y) form's backward difference

    /**
     * @brief The command's limits and its move's (those held), which the integral state holds against,
     *        the command the last tick returned or track recorded, the next move's base, and the last
     *        tick's status
     */
    [[no_unique_address]] Command cmd_{};

    bool first_{true}; ///< Seed e_prev_ on the first (r, y) tick

    /** @brief From the design's success flag; gates both entry points; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a law with no design: `valid()` is false and both ticks return 0, until a design is assigned. */
    constexpr STSMCController() = default;

    /** @brief Runs a design in another scalar, converted to `T`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr STSMCController(const design::STSMCResult<U, Parts>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : STSMCController(damp::as<T>(result)) {}

    /**
     * @brief Runs a design of `design::stsmc`, with the gains, the limits, and the sample period.
     *
     * A failed design, a gain out of its domain, or a limit that is not a box does not compile when
     * it is constant-evaluated. At run time it leaves `valid()` false, and both ticks return 0.
     */
    constexpr STSMCController(const design::STSMCResult<T, Parts>& result) // NOLINT(google-explicit-constructor): assign-from-design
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
    constexpr explicit STSMCController(const STSMCController<U, G, Parts>& other)
        : v_(static_cast<T>(other.v_)),
          v_base_(static_cast<T>(other.v_base_)),
          e_prev_(static_cast<T>(other.e_prev_)),
          cmd_(other.cmd_, static_cast<T>(other.sample_time())),
          first_(other.first_) {
        valid_ = other.valid_ && Command::admits(damp::as<T>(other.limits().actuator), damp::as<T>(other.limits().actuator_rate))
              && take(damp::as<T>(other.gains()), static_cast<T>(other.sample_time()));
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick on the sliding variable @p s and returns the command.
     *
     * v advances by one explicit-Euler step of the sample period. The step enters the next command,
     * so behind a clamp v holds at most one step, `|k2/b0|·Ts`, past the limit.
     *
     * @param s The sliding variable, of relative degree 1: ṡ = b0·u + d
     * @return The command u, inside the limits; 0 on a law that is not `valid()`
     */
    [[nodiscard]] constexpr T step_sliding(T s) {
        if (!valid_) {
            return T{0};
        }
        return slide(s);
    }

    /**
     * @brief Runs one tick on the sliding variable of the error r − y and returns the command.
     *
     * It forms `σ = −(λ·e + ė)` with `e = r − y` and ė the backward difference, 0 on the first
     * tick, and calls `step_sliding(σ)`. For the plant `ÿ = b0·u + d` this surface obeys
     * `σ̇ = b0·u + (d − λ·ė − r̈)`, the sign `step_sliding` assumes, so a positive error gives a
     * command of the sign of b0, as on a PID. For another surface, call `step_sliding(s)` with your
     * own.
     *
     * @param r Reference
     * @param y Measurement
     * @return The command u, inside the limits; 0 on a law that is not `valid()`
     */
    [[nodiscard]] constexpr T step(T r, T y) {
        if (!valid_) {
            return T{0};
        }
        return slide(surface(r - y));
    }

    /**
     * @brief Takes the place of `step_sliding(s)` while another source drives the plant, so that
     *        the next command starts from @p u.
     *
     * It preloads v so that a `step_sliding` at the same @p s returns @p u clamped into
     * `actuator_limits()`, and records @p u, so the first move is from it.
     *
     * @param u The input applied to the plant
     * @param s The sliding variable
     */
    constexpr void track_sliding(T u, T s) {
        if (!valid_) {
            return;
        }
        preload(u, s);
    }

    /**
     * @brief Takes the place of `step(r, y)` while another source drives the plant, so that the
     *        next command starts from @p u.
     *
     * The last error moves as in a tick. Then v is preloaded so that a `step` at the same @p r and
     * @p y, where ė = 0, returns @p u clamped into `actuator_limits()`.
     *
     * @param u The input applied to the plant
     * @param r Reference
     * @param y Measurement
     */
    constexpr void track(T u, T r, T y) {
        if (!valid_) {
            return;
        }
        static_cast<void>(surface(r - y));
        preload(u, -(k_->lambda * (r - y))); // the next step's surface at this r and y: ė = 0
    }

    /**
     * @brief Records the input the plant received, so that v does not wind up against a clamp after
     *        the law.
     *
     * The clamp cut off `u_sat − (u + u_ff)`, with u the command of the last tick. v gives back
     * what that tick added, up to that excess. The next move is from `u_sat − u_ff`.
     *
     * @param u_sat The input the plant received
     * @param u_ff  What was added to the law's command before the clamp
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        detail::hold_against_clamp(v_, v_base_, cmd_.side_after(u_sat, u_ff), u_sat - (cmd_.last() + u_ff));
        cmd_.applied(u_sat, u_ff);
    }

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

    /** @brief Returns the command of the last tick, or the input the last `track` recorded. */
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

    /** @brief Returns the integral state v, in the command's units, which settles at −d/b₀: the command that cancels the disturbance d. */
    [[nodiscard]] constexpr T integral_state() const { return v_; }

    /**
     * @brief Returns whether the law has a design it runs.
     *
     * False when default-constructed, and when built from a design it refuses: both ticks then
     * return 0. `set_gains(g)` alone does not make it valid, since the sample period comes from a
     * design; `set_gains(res)` does.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Clears v, the last error, and the last command, and keeps the gains and the limits. The next move is from 0. */
    constexpr void reset() {
        v_ = T{0};
        v_base_ = T{0};
        cmd_.reset();
        e_prev_ = T{0};
        first_ = true;
    }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns the gains in force: the design's, or the last ones `set_gains` took. */
    [[nodiscard]] constexpr design::STSMCGains<T> gains() const {
        design::STSMCGains<T> g{.k1 = k_->k1, .k2 = k_->k2, .b0 = k_->b0, .lambda = k_->lambda};
        if constexpr (kLinear) {
            g.k_lin = k_->k_lin;
        }
        if constexpr (kSmoothed) {
            g.phi = k_->layer.phi;
        }
        return g;
    }

    /**
     * @brief Changes the gains, from the next tick on, and keeps v.
     *
     * Refused (false, nothing changed) for a `k1` or a `k2` that is not finite and positive, a `b0`
     * that is 0 or not finite, a `lambda`, a `k_lin`, or a `phi` that is below 0 or not finite, or a
     * coefficient (`k1/b0`, `k2/b0`) that overflows. A `Law<kRes, T>::Tunable` also
     * refuses a `k_lin` or a `phi` other than 0 where its design has 0, which `::Dense` takes. A
     * `Law<kRes, T>`, whose gains are constants of the type, has no `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::STSMCGains<T>& g)
        requires kHeld
    {
        return take(g, k_->Ts);
    }

    /**
     * @brief Installs another design of `design::stsmc`, in any scalar, from the next tick on.
     *
     * The limits, v, the last error, and the last command stay. A law that is not `valid()`, such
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
    [[nodiscard]] constexpr bool set_gains(const design::STSMCResult<U, Parts>& result) {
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
     * its `.u`, 0 when left out, and its `.y`, and not its `.x`. The integral and the limits stay where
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
    [[nodiscard]] constexpr bool take(const design::STSMCGains<T>& g, T Ts) {
        const auto set = detail::stsmc_gain_set<GainSet::parts, GainSet::siso>(g.k1, g.k2, g.b0, g.lambda, g.k_lin, g.phi, Ts);
        if (!set) {
            return false;
        }
        if constexpr (kHeld) {
            k_.set = *set;
        }
        return true;
    }

    // ---- the tick -----------------------------------------------------------------------

    /** @brief One tick on @p s: the command, then v's explicit-Euler step, held against what the clamp cut off. */
    [[nodiscard]] constexpr T slide(T s) {
        const T abs_s = damp::abs(s);
        // sign(s), optionally smoothed inside |s| < φ to trade a little accuracy for less
        // numerical chatter near s = 0; exact ±1 outside, so the full k₂ acts beyond the layer.
        const T sign_s = sign_of(s);
        const T sqrt_s = damp::sqrt(abs_s);

        const T          u_unsat = cmd_.absolute(-(k_->g1 * proportional(s, sign_s, sqrt_s)) + v_);
        const Clamped<T> u = cmd_.emit_with_side(u_unsat); // the move's box over T_s, then the input's

        // φ₂ = sign(s) + 3·k_lin·|s|^½·sign(s) + 2·k_lin²·s  (= classic sign(s) when k_lin = 0,
        // keeping the k₁ = 1.5√L / k₂ = 1.1L formulas valid). Explicit-Euler integral.
        T phi2 = sign_s;
        if constexpr (kLinear) {
            phi2 = sign_s + (T{3} * k_->k_lin * sqrt_s * sign_s) + (T{2} * k_->k_lin * k_->k_lin * s);
        }
        v_base_ = v_;
        v_ += -k_->g2 * phi2 * k_->Ts; // explicit-Euler integral
        detail::hold_against_clamp(v_, v_base_, u.side, u.value - u_unsat);
        return u.value;
    }

    /** @brief track's memory at @p s: v for a next tick at the same s that returns @p u clamped, and u the next move's base. */
    constexpr void preload(T u, T s) {
        const T sign_s = sign_of(s);
        v_ = cmd_.deviation(cmd_.saturate(u)) + (k_->g1 * proportional(s, sign_s, damp::sqrt(damp::abs(s))));
        v_base_ = v_;
        cmd_.hand_over(u);
    }

    /** @brief φ₁ = |s|^½·sign(s) + k_lin·s, the term k₁ multiplies; |s|^½·sign(s) alone on a law designed with the classic algorithm. */
    [[nodiscard]] constexpr T proportional(T s, T sign_s, T sqrt_s) const {
        if constexpr (kLinear) {
            return (sqrt_s * sign_s) + (k_->k_lin * s);
        } else {
            static_cast<void>(s);
            return sqrt_s * sign_s;
        }
    }

    /**
     * @brief sign(@p s), smoothed inside |s| < φ (damp::smooth_sign); the true sign on a law designed
     *        with it, and at φ = 0
     *
     * φ was checked and 1/φ formed where the gains were set: the tick scales s by it, no division.
     */
    [[nodiscard]] constexpr T sign_of(T s) const {
        if constexpr (kSmoothed) {
            if (k_->layer.phi > T{0}) {
                return detail::smooth_sign_scaled(s, k_->layer.inv_phi);
            }
        }
        return static_cast<T>(damp::sgn(s));
    }

    /** @brief σ = −(λe + ė) on the error @p e, ė its backward difference, 0 on the first tick (no derivative kick). */
    [[nodiscard]] constexpr T surface(T e) {
        if (first_) {
            e_prev_ = e; // seed: no first-tick derivative kick into the surface
            first_ = false;
        }
        const T de = (e - e_prev_) * k_->inv_ts;
        e_prev_ = e;
        return -((k_->lambda * e) + de);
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
STSMCController(const design::STSMCResult<T, Parts>&) -> STSMCController<T, void, Parts>;

namespace detail {

/**
 * @brief A super-twisting design deploys as STSMCController. The structure is the design's: one with
 *        the classic algorithm, k_lin = 0, has no linear terms in its tick, and one with the true
 *        sign, φ = 0, calls no smoothing. ::Tunable's set_gains refuses a k_lin or φ other than 0
 *        there; ::Dense takes them.
 */
template<typename U, Holds Parts>
struct law_family<design::STSMCResult<U, Parts>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = STSMCController<T, Gains, Parts>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        constexpr auto     d = damp::as<T>(Res);
        constexpr SmcParts kParts = part_if(Res.gains.k_lin != U{0}, SmcParts::linear) | part_if(Res.gains.phi != U{0}, SmcParts::layer);
        return stsmc_gain_set<kParts, siso_shape_of(Res)>(d.gains.k1, d.gains.k2, d.gains.b0, d.gains.lambda, d.gains.k_lin, d.gains.phi, d.Ts);
    }
};

} // namespace detail

} // namespace damp
