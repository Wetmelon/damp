// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file stsmc.hpp
 * @brief Super-twisting (second-order sliding-mode) control: design::stsmc(spec, Ts, opts...) →
 *        STSMCResult → STSMCController, continuous finite-time rejection of a Lipschitz matched
 *        disturbance
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/anti_windup.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export (limits() returns its limits types)
#include "damp/controllers/detail/sliding_mode.hpp"
#include "damp/controllers/law.hpp"        // IWYU pragma: export
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design::detail {

/** @brief The options design::stsmc takes. */
using stsmc_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits>;
} // namespace design::detail

namespace design {

/**
 * @struct STSMCGains
 * @brief Specifies a super-twisting controller's gains k₁ and k₂, surface slope λ, linear gain k_lin,
 *        and smoothed-sign half-width φ.
 *
 * Passed to `design::stsmc` when you tune `k1` and `k2` yourself, stored in `STSMCResult::gains`,
 * and retuned at run time with `STSMCController::gains()` and `set_gains()`:
 * `design::stsmc({.k1 = 2.0, .k2 = 2.2, .lambda = 5.0}, Ts)`.
 *
 * @tparam T Scalar type (deduced from k1 when the type is named)
 */
template<typename T = double>
struct STSMCGains {
    T                        k1{};     ///< Gain k₁ on √|s|·sign(s), > 0
    damp::type_identity_t<T> k2{};     ///< Integral gain k₂ on sign(s), > 0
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
 * Moreno and Osorio), @f$k_1 = 1.5\sqrt{L}@f$ and @f$k_2 = 1.1 L@f$, both multiplied by `gain_margin`:
 * `design::stsmc({.disturbance_bound = 2.0, .lambda = 5.0}, Ts)`.
 *
 * @tparam T Scalar type (deduced from disturbance_bound when the type is named)
 */
template<typename T = double>
struct STSMCSpec {
    T                        disturbance_bound{}; ///< Upper bound L on disturbance rate |ḋ|, > 0
    damp::type_identity_t<T> lambda{};            ///< Slope λ of step(r, y)'s surface [1/s], ≥ 0; 0 when you pass s to step_sliding(s) yourself
    damp::type_identity_t<T> k_lin{};             ///< Linear gain k_lin of the generalized algorithm, ≥ 0; 0 (default) is the classic algorithm
    damp::type_identity_t<T> phi{};               ///< Smoothed-sign half-width φ, ≥ 0; 0 (default) is the true sign
    damp::type_identity_t<T> gain_margin{T{1}};   ///< Robustness multiplier on both k₁ and k₂, ≥ 1 (default 1)
};

/**
 * @struct STSMCLimits
 * @brief The limits of a super-twisting law: on its command and on the command's move
 *
 * Unbounded by default. design::stsmc sets them from an ActuatorLimits and an ActuatorRateLimits among
 * its options, and the law reads and changes them at run time with STSMCController::limits and
 * set_limits.
 */
template<typename T = double>
struct STSMCLimits {
    Bounds<1, T> actuator{};      ///< The command u [lower, upper]: the integral state holds against it
    Bounds<1, T> actuator_rate{}; ///< The command's rate [lower, upper], in u's units per second: the integral state holds against it too

    /** @brief Whether every limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return actuator.valid() && actuator_rate.valid(); }

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr STSMCLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct STSMCResult
 * @brief A super-twisting design deployed at a sample period: the gains, the limits the law
 *        starts with, and T_s
 *
 * @see "Strict Lyapunov Functions for the Super-Twisting Algorithm" (Moreno & Osorio, 2012),
 *      IEEE TAC
 */
template<typename T = double>
struct [[nodiscard]] STSMCResult {
    STSMCGains<T>  gains{};                             ///< Controller gains k₁, k₂, λ, k_lin, and φ
    STSMCLimits<T> limits{};                            ///< Initial limits on the command and command rate
    T              Ts{T{0}};                            ///< Fixed-rate tick sample period [s]
    bool           success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus   status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr STSMCResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The gains deployed at @p Ts with the ActuatorLimits and ActuatorRateLimits among `opts`: refused as design::stsmc documents. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr STSMCResult<T> stsmc_deployed(const STSMCGains<T>& gains, T Ts, const Opts&... opts) {
    check_siso_options<stsmc_options, Opts...>();
    const STSMCLimits<T> limits{.actuator = siso_actuator_limits_of<T>(opts...), .actuator_rate = siso_actuator_rate_limits_of<T>(opts...)};
    if (!damp::finite_positive(Ts)) {
        return refused<STSMCResult<T>>(DesignStatus::invalid_sample_time);
    }
    if (!limits.actuator.valid() || !limits.actuator_rate.valid() || !stsmc_gain_set(gains.k1, gains.k2, gains.lambda, gains.k_lin, gains.phi, Ts)) {
        return refused<STSMCResult<T>>(DesignStatus::invalid_parameter);
    }
    STSMCResult<T> out{.gains = gains, .limits = limits, .Ts = Ts};
    set_status(out, DesignStatus::ok);
    return out;
}

} // namespace detail

/**
 * @brief Designs a super-twisting controller from a bound on the matched disturbance's rate, deployed at Ts.
 *
 * Designs a super-twisting controller, a second-order sliding mode, for a sliding variable of
 * relative degree 1, @f$\dot s = u + d@f$. It rejects a matched disturbance of bounded rate,
 * @f$|\dot d| \le L@f$, with finite-time convergence and a continuous command. The discontinuity is
 * under an integrator, so the command has none of the boundary-layer chattering of a first-order
 * SMC. `step(r, y)` builds the sliding variable from `e = r - y` and `lambda`, and
 * `step_sliding(s)` takes one you form yourself. Deploy as `Law<kRes, T>` or construct an
 * `STSMCController` from the result.
 *
 * This overload takes the bound @f$L@f$ and sets @f$k_1 = 1.5\sqrt{L}@f$ and @f$k_2 = 1.1 L@f$, a
 * standard sufficient choice (Levant; Moreno and Osorio). It multiplies both by the spec's
 * `gain_margin`, at least 1, for robustness to model error. The scalar type follows `Ts` in both
 * overloads, so braces need no template argument. An option other than one `ActuatorLimits` and one
 * `ActuatorRateLimits`, each on one input, does not compile.
 *
 * Set `k_lin > 0` for a noisy measurement, or for a higher-order or under-modelled actuator such as
 * a hydraulic swash-plate stage. That selects the generalized super-twisting algorithm. Its linear
 * damping terms, @f$k_{\text{lin}}\, s@f$, stiffen the convergence and make the loop less sensitive
 * to the @f$|s|^{1/2}@f$ term, which amplifies sensor noise. It is the usual cure when the classic
 * algorithm still chatters on real hardware.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kSt = design::stsmc({.disturbance_bound = 2.0, .lambda = 5.0}, kTs,
 *                                    design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
 * static constinit Law<kSt, float> st; // each tick: u = st.step(r, y);
 * @endcode
 *
 * @param spec Bound L on |ḋ|, surface slope λ [1/s], linear gain k_lin, smoothed-sign half-width φ, and gain margin.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref STSMCResult) holding the gains, initial limits, and sample period Ts.
 *
 * @par Options
 * - `ActuatorLimits`: clamps the command `step()` returns, and the integral state `v` holds against
 *   that clamp (conditional integration).
 * - `ActuatorRateLimits`: limits the command's rate, and `v` holds against that clamp too.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `disturbance_bound` is not finite and positive, `gain_margin` is below 1 or
 *   not finite, `lambda`, `k_lin` or `phi` is negative or not finite, or an `ActuatorLimits` or
 *   `ActuatorRateLimits` is not a box.
 *
 * @par Algorithm
 * The control law is
 * @f[
 *   u = -k_1\left(|s|^{1/2}\operatorname{sign}(s) + k_{\text{lin}}\, s\right) + v,\qquad
 *   \dot v = -k_2\left(\operatorname{sign}(s) + 3 k_{\text{lin}} |s|^{1/2}\operatorname{sign}(s) + 2 k_{\text{lin}}^2 s\right),
 * @f]
 * which is the classic super-twisting algorithm at @f$k_{\text{lin}} = 0@f$. The integral state
 * @f$v@f$ is what makes @f$u@f$ continuous. The runtime updates it by explicit Euler, so keep the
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
[[nodiscard]] constexpr STSMCResult<T> stsmc(const STSMCSpec<T>& spec, T Ts, const Opts&... opts) {
    const T    L = spec.disturbance_bound;
    const bool in_domain = damp::finite_positive(L) && damp::isfinite(spec.gain_margin) && spec.gain_margin >= T{1};
    const auto gains = in_domain ? STSMCGains<T>{
                                       .k1 = spec.gain_margin * static_cast<T>(1.5) * damp::sqrt(L),
                                       .k2 = spec.gain_margin * static_cast<T>(1.1) * L,
                                       .lambda = spec.lambda,
                                       .k_lin = spec.k_lin,
                                       .phi = spec.phi,
                                   }
                                 : STSMCGains<T>{}; // refused below: k₁ = k₂ = 0
    return detail::stsmc_deployed(gains, Ts, opts...);
}

/**
 * @brief Designs a super-twisting controller from the gains k₁ and k₂ you choose, deployed at Ts.
 *
 * Use this overload when you tune `k1` and `k2` yourself, without the disturbance bound:
 * `design::stsmc({.k1 = 2.0, .k2 = 2.2, .lambda = 5.0}, kTs)`. It takes the same options as the
 * `STSMCSpec` overload and is refused in the same way.
 *
 * @param gains Gains k₁ and k₂, surface slope λ [1/s], linear gain k_lin, and smoothed-sign half-width φ.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref STSMCResult) holding the gains, initial limits, and sample period Ts.
 *
 * @par Errors
 * - `invalid_parameter`: `k1` or `k2` is not finite and positive.
 */
template<typename T, typename... Opts>
[[nodiscard]] constexpr STSMCResult<T> stsmc(const STSMCGains<T>& gains, T Ts, const Opts&... opts) {
    return detail::stsmc_deployed(gains, Ts, opts...);
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Super-twisting controller (second-order sliding mode).
 *
 * Continuous-control sliding mode for systems of relative degree 1 in the
 * sliding variable (ṡ = u + d). The control law is
 *
 *     u   = −k₁·(|s|^½·sign(s) + k_lin·s) + v
 *     v̇   = −k₂·(sign(s) + 3·k_lin·|s|^½·sign(s) + 2·k_lin²·s)
 *
 * With k_lin = 0 this is the classic super-twisting algorithm (Levant):
 * `u = −k₁·|s|^½·sign(s) + v`, `v̇ = −k₂·sign(s)`. The integral state v is what
 * makes u continuous — finite-time rejection of a Lipschitz matched disturbance
 * with none of the first-order boundary-layer chattering. With k_lin > 0 the
 * generalized form adds linear damping for noisy / higher-order plants.
 *
 * Two entry points per step, each with its handover twin:
 *  - `step_sliding(s)`, `track_sliding(u, s)` — canonical: you form the sliding variable s yourself.
 *  - `step(r, y)`, `track(u, r, y)` — convenience: builds σ = −(λ·e + ė) on e = r − y (ė by
 *    backward difference) — `SMCController`'s surface, signed so that σ̇ = u + d for ÿ = u + d.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, y), step_sliding(s) | one tick at the design's T_s |
 * | track(u, r, y), track_sliding(u, s) | in place of each while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | a clamp after the law: v holds against it |
 * | gains(), set_gains(g) | k₁, k₂, λ, k_lin, φ in force (design::STSMCGains); change them at run time |
 * | limits(), set_limits(lim) | the command's and its move's limits (design::STSMCLimits); change them at run time |
 * | integral_state(), last_command(), sample_time(), valid(), reset() | v; the last command; T_s; whether the design ran; clear v and the rate's memory |
 *
 * The integral state is updated by explicit Euler. The output is the
 * sliding-mode control contribution; add any equivalent/feedforward control
 * separately. The command's move from the last one is clamped into limits().actuator_rate·T_s, then the
 * command into limits().actuator, and v holds against those clamps (conditional integration), as
 * against one reported with back_calculate. The move is from the law's share of the input applied
 * last tick: its last command, u_sat − u_ff after a back_calculate, or the u a track handed over
 * from (0 after construction and reset).
 *
 * While another source drives the plant, track(u, r, y) takes the place of step(r, y): the rate's
 * memory moves as the tick's, and v is preloaded so that step(r, y) at this r and y returns u
 * clamped into limits().actuator, u recorded as the command applied and the base of the first move.
 * track_sliding(u, s) does the same for step_sliding(s).
 *
 * Example: reject a sinusoidal load disturbance on an integrator plant
 * @code
 * using namespace damp;
 * constexpr double kTs = 1e-3;
 * // |ḋ| ≤ 2, 1 kHz loop; supply s directly.
 * constexpr auto art = design::stsmc({.disturbance_bound = 2.0}, kTs);
 * static constinit STSMCController u_st{art.as<float>()}; // a failed design does not compile
 * // In the loop: float u = u_st.step_sliding(s);  // s = your sliding variable
 * @endcode
 *
 * @tparam T     Scalar type (default: float)
 * @tparam Gains Where the gains live: void, the default, for members (settable), or the constants
 *               of a `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
 * @see "Strict Lyapunov Functions for the Super-Twisting Algorithm" (Moreno &
 *      Osorio, 2012), IEEE TAC, https://doi.org/10.1109/TAC.2012.2186179
 */
template<typename T = float, typename Gains = void>
class STSMCController {
    using Store = detail::gain_store_t<Gains, detail::STSMCGainSet<T>>; ///< The gains' storage
    using GainSet = Store::Set;                                         ///< The set it holds: its type says which terms
    static constexpr bool kHeld = !Store::constant;                     ///< The gains are members: set_gains changes them
    using Fixed = detail::fixed_limits_t<Store>;                        ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>;   ///< The limits are members: set_limits changes them
    using Command = detail::SisoCommand<T, GainSet::siso, Fixed>;       ///< The command's limits held, and its record
    static constexpr bool kLinear = GainSet::linear;                    ///< k_lin is held: the runtime's, or a design's with k_lin > 0
    static constexpr bool kSmoothed = GainSet::smoothed;                ///< φ is held: the runtime's, or a design's with φ > 0

    template<typename, typename>
    friend class STSMCController; // cross-precision converting ctor

public:
    constexpr STSMCController() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr STSMCController(const design::STSMCResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : STSMCController(result.template as<T>()) {}

    /**
     * @brief From the design result, which carries the gains, the limits and the sample time.
     *
     * A failed design, a T_s that is not finite and positive, a gain outside its domain or a limit
     * that is not a box is ill-formed under constant evaluation; at run time it leaves the
     * controller invalid (valid() false, output 0 from both entry points).
     */
    constexpr STSMCController(const design::STSMCResult<T>& result) // NOLINT(google-explicit-constructor): assign-from-design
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
    constexpr explicit STSMCController(const STSMCController<U, G>& other)
        : cmd_(other.cmd_, static_cast<T>(other.sample_time())),
          v_(static_cast<T>(other.v_)),
          v_base_(static_cast<T>(other.v_base_)),
          e_prev_(static_cast<T>(other.e_prev_)),
          first_(other.first_) {
        valid_ = other.valid_ && Command::admits(other.limits().actuator.template as<T>(), other.limits().actuator_rate.template as<T>())
              && take(other.gains().template as<T>(), static_cast<T>(other.sample_time()));
    }

    /**
     * @brief Super-twisting control from the sliding variable @p s (canonical form).
     *
     * Named distinctly from step(r, y) because both would otherwise be two-scalar overloads.
     * The integral state advances by one explicit-Euler step of the design's Ts. The command's
     * move is clamped into limits().actuator_rate·T_s, then the command into limits().actuator, and a step
     * of the integral state that pushes the command further past a limit it is on is taken back
     * (conditional integration): v holds against the
     * clamp where it ran on while s could not reach 0. The step enters the next command, so v
     * holds at most one step, k₂·Ts, past the limit, as it does for a clamp reported with
     * back_calculate.
     *
     * @param s Sliding variable
     */
    [[nodiscard]] constexpr T step_sliding(T s) {
        if (!valid_) {
            return T{0};
        }
        const T abs_s = damp::abs(s);
        // sign(s), optionally smoothed inside |s| < φ to trade a little accuracy for less
        // numerical chatter near s = 0; exact ±1 outside, so the full k₂ acts beyond the layer.
        const T sign_s = sign_of(s);
        const T sqrt_s = damp::sqrt(abs_s);

        const T          u_unsat = -(k_->k1 * proportional(s, sign_s, sqrt_s)) + v_;
        const Clamped<T> u = cmd_.emit_with_side(u_unsat); // the move's box over T_s, then the input's

        // φ₂ = sign(s) + 3·k_lin·|s|^½·sign(s) + 2·k_lin²·s  (= classic sign(s) when k_lin = 0,
        // keeping the k₁ = 1.5√L / k₂ = 1.1L formulas valid). Explicit-Euler integral.
        T phi2 = sign_s;
        if constexpr (kLinear) {
            phi2 = sign_s + (T{3} * k_->k_lin * sqrt_s * sign_s) + (T{2} * k_->k_lin * k_->k_lin * s);
        }
        v_base_ = v_;
        v_ += -k_->k2 * phi2 * k_->Ts; // explicit-Euler integral
        detail::hold_against_clamp(v_, v_base_, u.side, u.value - u_unsat);
        return u.value;
    }

    /**
     * @brief Convenience: build σ = −(λ·e + ė), e = r − y (ė via backward difference),
     * then apply STA to σ.
     * @note For a unit-gain plant ÿ = u + d the surface on the output error
     *       y − r obeys σ̇ = u + (d − λė − r̈), the canonical sign step_sliding
     *       assumes — so positive tracking error gives a positive command, as
     *       for PID / SMC. Scale u for a non-unit input gain, or use
     *       `step_sliding(s)` with a surface you sign yourself.
     */
    [[nodiscard]] constexpr T step(T r, T y) {
        if (!valid_) {
            return T{0};
        }
        return step_sliding(surface(r - y));
    }

    /**
     * @brief In place of step_sliding(@p s) while another source drives the plant, @p u the input applied
     *
     * Preloads v so that step_sliding(@p s) at this same s returns @p u clamped into
     * limits().actuator: v = sat(u) + k₁·(|s|^½·sign(s) + k_lin·s). @p u is recorded as the command
     * applied, so a back_calculate of it finds no excess, and the first step's move is from it.
     */
    constexpr void track_sliding(T u, T s) {
        if (!valid_) {
            return;
        }
        const T sign_s = sign_of(s);
        v_ = cmd_.saturate(u) + (k_->k1 * proportional(s, sign_s, damp::sqrt(damp::abs(s))));
        v_base_ = v_;
        cmd_.hand_over(u);
    }

    /**
     * @brief In place of step(@p r, @p y) while another source drives the plant, @p u the input applied
     *
     * The rate's memory moves as the tick's, then v is preloaded so that step(@p r, @p y) at this
     * same r and y, where ė = 0, returns @p u clamped into limits().actuator, as track_sliding does.
     */
    constexpr void track(T u, T r, T y) {
        if (!valid_) {
            return;
        }
        static_cast<void>(surface(r - y));
        track_sliding(u, -(k_->lambda * (r - y))); // the next step's surface at this r and y: ė = 0
    }

    /**
     * @brief Record the input the plant received, @p u_sat, when a stage after this law clamped
     *        its command, and the feedforward @p u_ff added to the command before that clamp
     *
     * The integral state gives back what the last tick added, as far as the clamp cut the
     * command off: u_sat − (u + u_ff), u the command the last tick returned. The next move is
     * from u_sat − u_ff, the law's share of what went out.
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        detail::hold_against_clamp(v_, v_base_, cmd_.side_after(u_sat, u_ff), u_sat - (cmd_.last() + u_ff));
        cmd_.applied(u_sat, u_ff);
    }

    /** @brief The command the last tick returned, or the input the last track recorded. */
    [[nodiscard]] constexpr T last_command() const { return cmd_.last(); }

    /** @brief Current value of the integral state v (the disturbance estimate, −d̂). */
    [[nodiscard]] constexpr T integral_state() const { return v_; }

    /** @brief False when default-constructed (no design: its T_s is a design's, so set_gains alone does not make it run) and when built from a design it refuses: both entry points return 0. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Clear v, the rate's memory and the last command, the next move's base 0; keeps the gains and the limits. */
    constexpr void reset() {
        v_ = T{0};
        v_base_ = T{0};
        cmd_.reset();
        e_prev_ = T{0};
        first_ = true;
    }

    /** @brief The gains in force: the design's, or the last set_gains. */
    [[nodiscard]] constexpr design::STSMCGains<T> gains() const {
        design::STSMCGains<T> g{k_->k1, k_->k2, k_->lambda, T{0}, T{0}};
        if constexpr (kLinear) {
            g.k_lin = k_->k_lin;
        }
        if constexpr (kSmoothed) {
            g.phi = k_->layer.phi;
        }
        return g;
    }

    /**
     * @brief Change the gains at run time; the next tick uses them
     *
     * Keeps v, so the command does not jump by the integral. Refused (false, nothing changed) for
     * k₁ or k₂ not finite and positive, a λ, k_lin or φ below 0 or not finite, or a k_lin or φ
     * other than 0 on a `constexpr` design's Law designed with the classic algorithm or the true sign.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::STSMCGains<T>& g)
        requires kHeld
    {
        return take(g, k_->Ts);
    }

    /** @brief The limits in force: the design's, or the last set_limits. */
    [[nodiscard]] constexpr design::STSMCLimits<T> limits() const { return {.actuator = cmd_.actuator(), .actuator_rate = cmd_.actuator_rate()}; }

    /**
     * @brief Change the limits at run time; the next tick clamps into them. Refused (false, nothing changed) when an end is NaN or ±Inf, a lower end is above its upper one, or, on a `constexpr` design's ::Tunable, a limit its design left out bounds something (`::Dense` takes any). Absent on its Law, whose limits are constants of the type.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::STSMCLimits<T>& lim)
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
    [[nodiscard]] constexpr bool take(const design::STSMCGains<T>& g, T Ts) {
        const auto set = detail::stsmc_gain_set<kLinear, kSmoothed, GainSet::siso>(g.k1, g.k2, g.lambda, g.k_lin, g.phi, Ts);
        if (!set) {
            return false;
        }
        if constexpr (kHeld) {
            k_.set = *set;
        }
        return true;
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

    [[no_unique_address]] Store                                   k_{};          ///< The gains, T_s and 1/T_s: members, or no storage on a constexpr design's Law<kRes, T>
    Command                                                       cmd_{};        ///< The command's limits and its move's (those held), which the integral state holds against, the command the last tick returned or track recorded, and the next move's base
    T                                                             v_{T{0}};      ///< The integral state v
    T                                                             v_base_{T{0}}; ///< v before the last tick added to it: what a clamp holds it back toward (the step is v − base)
    T                                                             e_prev_{T{0}}; ///< Previous error, for the (r, y) form's backward difference
    bool                                                          first_{true};  ///< Seed e_prev_ on the first (r, y) tick
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false}; ///< From the design's success flag; gates both entry points; always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
STSMCController(const design::STSMCResult<T>&) -> STSMCController<T>;

namespace detail {

/**
 * @brief A super-twisting design deploys as STSMCController. The structure is the design's: one with
 *        the classic algorithm, k_lin = 0, has no linear terms in its tick, and one with the true
 *        sign, φ = 0, calls no smoothing. ::Tunable's set_gains refuses a k_lin or φ other than 0
 *        there; ::Dense takes them.
 */
template<typename U>
struct law_family<design::STSMCResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = STSMCController<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        constexpr auto d = Res.template as<T>();
        return stsmc_gain_set<(Res.gains.k_lin != U{0}), (Res.gains.phi != U{0}), siso_shape_of(Res.limits)>(d.gains.k1, d.gains.k2, d.gains.lambda, d.gains.k_lin, d.gains.phi, d.Ts);
    }
};

} // namespace detail

} // namespace damp
