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
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/design/detail/siso_input_limits.hpp"
#include "damp/design/input_limits.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design::detail {

/** @brief The options design::smc takes. */
using smc_options = option_set<kind::InputLimits, kind::InputRateLimits>;
} // namespace design::detail

namespace design {

/**
 * @struct SMCGains
 * @brief The gains of a first-order sliding-mode law: the surface slope λ, the switching gain k,
 *        the plant's input gain b₀ and the boundary layer φ
 *
 * design::smc's input, the result's gains, and what SMCController::gains and set_gains read and
 * take. SMC has no gain formula: you pick λ and k (SMCController says how). The caller names
 * each number, `design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, Ts)`.
 *
 * @tparam T Scalar type (deduced from lambda when the type is named)
 */
template<typename T = double>
struct SMCGains {
    T                        lambda{}; ///< The sliding surface's slope λ in s = λe + ė [1/s], > 0: larger is faster and noisier
    damp::type_identity_t<T> k{};      ///< The switching gain k, > 0, above the lumped disturbance's bound on ÿ
    damp::type_identity_t<T> b0{};     ///< The plant's input gain b₀ in ÿ = f + b₀u, finite and nonzero; < 0 for a reverse-acting plant
    damp::type_identity_t<T> phi{};    ///< The boundary layer's thickness φ, ≥ 0; 0, the default, is the hard relay sign(s), and φ > 0 the saturation sat(s/φ)

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SMCGains<U> as() const {
        return SMCGains<U>{static_cast<U>(lambda), static_cast<U>(k), static_cast<U>(b0), static_cast<U>(phi)};
    }
};

/**
 * @struct SMCLimits
 * @brief The limits of an SMC law: on its command and on the command's move
 *
 * Unbounded by default. design::smc sets them from an InputLimits and an InputRateLimits among its
 * options, and the law reads and changes them at run time with SMCController::limits and
 * set_limits.
 */
template<typename T = double>
struct SMCLimits {
    Bounds<1, T> input{};      ///< The command u [lower, upper]
    Bounds<1, T> input_rate{}; ///< The command's rate [lower, upper], in u's units per second

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SMCLimits<U> as() const {
        return SMCLimits<U>{.input = input.template as<U>(), .input_rate = input_rate.template as<U>()};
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
    SMCGains<T>  gains{};                             ///< The gains λ, k, b₀ and φ
    SMCLimits<T> limits{};                            ///< The limits the law starts with: on the command and on its move
    T            Ts{T{0}};                            ///< The sample period of the tick [s]
    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SMCResult<U> as() const {
        return SMCResult<U>{gains.template as<U>(), limits.template as<U>(), static_cast<U>(Ts), success, status};
    }

    /**
     * @brief Boundary-layer linearization C(s) = (k/(b₀φ))(s + λ), for analysis
     *
     * Inside |s| < φ the relay is sat(s/φ), so u = (k/b₀φ)(λe + ė) with e = r − y. Improper
     * (relative degree −1). The zero TF for a failed design or one without a boundary layer.
     */
    [[nodiscard]] constexpr TransferFunction<2, 1, T> to_tf() const {
        TransferFunction<2, 1, T> tf{};
        if (!success || !damp::finite_positive(gains.phi) || !damp::finite_positive(damp::abs(gains.b0))) {
            return tf;
        }
        const T g = gains.k / (gains.b0 * gains.phi);
        tf.num = {g, g * gains.lambda}; // g s + g λ
        tf.den = {T{1}};
        return tf;
    }
};

/**
 * @brief A first-order sliding-mode law from the gains you pick, deployed at Ts.
 *
 * A first-order sliding-mode law for a SISO plant ÿ = f + b₀u. It forces the tracking error onto
 * the sliding surface s = λe + ė and keeps it there under a bounded disturbance and model error,
 * with the relay (k/b₀)·sign(s), or its saturation sat(s/φ) inside a boundary layer φ. The design
 * deploys as `Law<kRes, T>`, or as an SMCController built from the result.
 *
 * There is no synthesis: SMC is tuned by choosing λ and k (SMCController says how). The design
 * checks them and deploys them at the loop's period, with the limits among the options. The
 * scalar follows Ts, so braced gains need no template argument. An option other than an
 * InputLimits and an InputRateLimits, each once on one input, does not compile.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kSmc = design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, kTs,
 *                                   design::InputLimits{.lower = {-2.0}, .upper = {2.0}});
 * static constinit Law<kSmc, float> smc; // each tick: u = smc.step(r, y);
 * @endcode
 *
 * The relay is k/b₀ in u's units, so a b₀ < 0, a reverse-acting plant, turns it around: b₀u is
 * −k·sat(s/φ) either way, as design::adrc takes one.
 *
 * @param gains The gains λ [1/s], k, b₀ and φ.
 * @param Ts The law's sample period [s], finite and positive.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref SMCResult with the gains, the limits the law starts with and Ts.
 *
 * @par Options
 * - `InputLimits`: the command step returns is clamped into them. The law keeps only the last
 *   error, for the backward difference ė, so the clamp winds nothing up.
 * - `InputRateLimits`: a clamp on the command's move. Each tick the command is clamped into
 *   u_prev + [lower, upper]·Ts and the InputLimits, u_prev being the law's last command,
 *   back_calculate's u_sat − u_ff or track's u. A move limit turns the relay's jumps between
 *   ±k/b₀ into ramps.
 *
 * @par Errors
 * - `invalid_sample_time`: Ts is not finite and positive.
 * - `invalid_parameter`: λ or k not finite and positive, b₀ zero or not finite, φ below 0 or not
 *   finite, a coefficient (k/b₀, 1/T_s, 1/φ) that overflows, or an InputLimits or InputRateLimits
 *   that is not a box.
 *
 * @par Algorithm
 * With e = r − y, the surface s = λe + ė is a line on which the error decays as e(0)·e^{−λt}, so
 * λ sets the closed-loop speed once sliding. While k exceeds the
 * lumped disturbance's bound on ÿ, the relay drives s to 0 in finite time and holds it there. The
 * hard sign(s) chatters; the boundary layer replaces it with sat(s/φ) inside |s| < φ, trading a
 * little steady-state accuracy for a continuous command. The runtime forms ė by the backward
 * difference (e − e_prev)/Ts, so a noisy y feeds noise straight into the surface: filter the
 * measurement on a real sensor.
 *
 * @see "Variable Structure Systems with Sliding Modes" (Utkin, 1977), IEEE TAC 22(2),
 *      https://doi.org/10.1109/TAC.1977.1101446
 * @see "Applied Nonlinear Control" (Slotine & Li, 1991), Prentice Hall, ch. 7: the standard
 *      textbook treatment of the surface and boundary-layer design
 */
template<typename T, typename... Opts>
[[nodiscard]] constexpr SMCResult<T> smc(const SMCGains<T>& gains, T Ts, const Opts&... opts) {
    detail::check_siso_options<detail::smc_options, Opts...>();
    const SMCLimits<T> limits{.input = detail::siso_input_limits_of<T>(opts...), .input_rate = detail::siso_input_rate_limits_of<T>(opts...)};
    if (!damp::finite_positive(Ts)) {
        return detail::refused<SMCResult<T>>(DesignStatus::invalid_sample_time);
    }
    if (!limits.input.valid() || !limits.input_rate.valid() || !detail::smc_gain_set(gains.lambda, gains.k, gains.b0, gains.phi, Ts)) {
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
 * `e(t) = e(0)\,\mathrm{e}^{-\lambda t}`, so λ sets the closed-loop speed once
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
 * The command's move from the last one is clamped into limits().input_rate·T_s, then the command
 * into limits().input. The law keeps only the last error, for the backward difference ė, so a clamp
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
 *               of a `constexpr` design's Law<kRes, T> (detail::ConstantSMCGains)
 *
 * @see STSMCController for the chatter-free (second-order) sibling.
 * @see Utkin, "Variable Structure Systems with Sliding Modes," IEEE TAC 22(2),
 *      1977, https://doi.org/10.1109/TAC.1977.1101446
 * @see Slotine & Li, *Applied Nonlinear Control*, Prentice Hall, 1991 (ch. 7) —
 *      the standard textbook treatment of the surface/boundary-layer design.
 */
template<typename T = float, typename Gains = void>
class SMCController {
    using GainSet = damp::conditional_t<damp::is_same_v<Gains, void>, detail::SMCGainSet<T>, Gains>; ///< The gains' storage
    static constexpr bool kHeld = !GainSet::constant;                                                ///< The gains are members: set_gains changes them
    static constexpr bool kLayer = GainSet::boundary_layer;                                          ///< A boundary layer is held: the runtime's, or a design's with φ > 0
    using Fixed = detail::fixed_limits_t<GainSet>;                                                   ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>;                                ///< The limits are members: set_limits changes them
    using Command = detail::SisoCommand<T, GainSet::siso, Fixed>;                                    ///< The command's limits held, and its record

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
        : cmd_(result.limits.input, result.limits.input_rate, result.Ts) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (!damp::finite_positive(result.Ts) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_sample_time);
        }
        valid_ = result.success && Command::admits(result.limits.input, result.limits.input_rate) && take(result.gains, result.Ts);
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
        valid_ = other.valid_ && Command::admits(other.limits().input.template as<T>(), other.limits().input_rate.template as<T>())
              && take(other.gains().template as<T>(), static_cast<T>(other.sample_time()));
    }

    /**
     * @brief One tick: u = (k/b₀)·sign(λe + ė), e = r − y, its move clamped into limits().input_rate·T_s, then into limits().input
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
        const T s = (k_.lambda * error) + rate(error); // λ weights the error against its rate
        // φ = 0: the hard relay. φ > 0: the saturation sat(s/φ), a linear ramp through |s| < φ.
        T relay = static_cast<T>(damp::sgn(s));
        if constexpr (kLayer) {
            if (k_.layer.inv_phi != T{0}) {
                relay = damp::clamp(s * k_.layer.inv_phi, T{-1}, T{1});
            }
        }
        return cmd_.emit(k_.relay * relay);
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
            return {k_.lambda, k_.k, k_.b0, k_.layer.phi};
        } else {
            return {k_.lambda, k_.k, k_.b0, T{0}};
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
        return take(g, k_.Ts);
    }

    /** @brief The limits in force: the design's, or the last set_limits. */
    [[nodiscard]] constexpr design::SMCLimits<T> limits() const { return {.input = cmd_.input(), .input_rate = cmd_.input_rate()}; }

    /**
     * @brief Change the limits at run time; the next tick clamps into them. Refused (false, nothing changed) when an end is NaN or ±Inf, a lower end is above its upper one, or, on a `constexpr` design's ::Tunable, a limit its design left out bounds something (`::Dense` takes any). Absent on its Law, whose limits are constants of the type.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::SMCLimits<T>& lim)
        requires kLimitsHeld
    {
        return cmd_.set(lim.input, lim.input_rate, k_.Ts);
    }

    /** @brief Whether the law holds a limit on its command: the runtime does; a `constexpr` design's Law only where its design gives an InputLimits. */
    static constexpr bool holds_input_limit = Command::holds_input;

    /** @brief Whether the law holds a limit on its command's move: the runtime does; a `constexpr` design's Law only where its design gives an InputRateLimits. */
    static constexpr bool holds_move_limit = Command::holds_input_rate;

    /** @brief The limits on one tick's move at sample_time(): limits().input_rate·T_s, formed when the limit was set (unbounded where none is held). */
    [[nodiscard]] constexpr Bounds<1, T> input_move() const { return cmd_.input_move(); }

    /** @brief [s] The tick's sample period T_s. */
    [[nodiscard]] constexpr T sample_time() const { return k_.Ts; }

private:
    /** @brief Store @p g at the period @p Ts when it is in its domain; on a constexpr design's Law<kRes, T>, whose gains are the type's, only check it. */
    [[nodiscard]] constexpr bool take(const design::SMCGains<T>& g, T Ts) {
        const auto set = detail::smc_gain_set<kLayer, GainSet::siso>(g.lambda, g.k, g.b0, g.phi, Ts);
        if (!set) {
            return false;
        }
        if constexpr (kHeld) {
            k_ = *set;
        }
        return true;
    }

    /** @brief The backward difference of the error @p e, 0 on the first tick; keeps @p e for the next. */
    [[nodiscard]] constexpr T rate(T e) {
        if (first_) {
            e_prev_ = e; // seed: this tick's rate is 0, no derivative kick
            first_ = false;
        }
        const T de = (e - e_prev_) * k_.inv_ts;
        e_prev_ = e;
        return de;
    }

    [[no_unique_address]] GainSet                                 k_{};          ///< The gains, T_s and the coefficients at it: members, or no storage on a constexpr design's Law<kRes, T>
    Command                                                       cmd_{};        ///< The command's limits and its move's (those held), the command the last step() returned or track() recorded, and the next move's base
    T                                                             e_prev_{};     ///< Previous error, for the backward-difference rate ė
    bool                                                          first_{true};  ///< Seed e_prev_ on the first tick (no derivative kick)
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false}; ///< From the design's success flag; gates step(); always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
SMCController(const design::SMCResult<T>&) -> SMCController<T>;

namespace detail {

/** @brief Whether @p R is an SMC design result. */
template<typename R>
inline constexpr bool is_smc_result = false;

/** @brief design::smc's result. */
template<typename U>
inline constexpr bool is_smc_result<design::SMCResult<U>> = true;

/** @brief An SMC design (design::smc). */
template<const auto& Res>
concept smc_design = is_smc_result<design_t<Res>>;

} // namespace detail

/**
 * @brief Law<kRes, T> of an SMC design made at start-up: refused where it is constructed, with a message
 *        that names `Law<kRes, T>::Dense`, the runtime it runs as
 *
 * It has no structure and no constants to fold (detail::StartUpLaw): deploy it as
 * `Law<kRes, T>::Dense law{kRes.as<T>()};`.
 */
template<const auto& Res, typename T>
    requires detail::smc_design<Res>
struct Law<Res, T> : detail::StartUpLaw<Res, SMCController<T>> {};

/**
 * @brief Law<kRes, T> of a `constexpr` SMC design: the SMCController, its gains and limits
 *        constants of the type
 *
 * λ, k, b₀, φ, T_s, k/b₀, 1/T_s, 1/φ and the limits are constants of the type
 * (detail::ConstantSMCGains, detail::ConstantSisoLimits), in flash and folded into the tick: no
 * set_gains or set_limits. The structure is the design's: a design with the hard relay, φ = 0,
 * holds no boundary layer, and its branch is no code. A failed design, or one whose gains or T_s
 * its runtime refuses, does not compile wherever the Law is declared. Nothing is assigned to it.
 * Beside it:
 * - `Law<kRes, T>::Tunable`: the same law with its gains and limits members: set_gains retunes
 *   them at run time, refusing (false, nothing changed) a gain outside its domain or a φ > 0 on a
 *   design with φ = 0, and set_limits moves the limits it gives.
 * - `Law<kRes, T>::Dense`: the SMCController, every gain held: a boundary layer added at run
 *   time, a member a redesign assigns, `Law<kRes, T>::Dense law{kRes.as<T>()};`.
 */
template<const auto& Res, typename T>
    requires(detail::smc_design<Res> && detail::constant_design<Res>)
struct Law<Res, T> : detail::ConstantLaw<Res, SMCController<T, detail::ConstantSMCGains<Res, T>>> {
    using Tunable = detail::TunableLaw<Res, SMCController<T, detail::SMCGainSet<T, detail::ConstantSMCGains<Res, T>::boundary_layer, detail::ConstantSMCGains<Res, T>::siso>>>; ///< The same structure, its values members: set_gains and set_limits within it
    using Dense = SMCController<T>;                                                                                                                                             ///< The runtime with every gain held: the type of a member a redesign assigns

    static_assert(detail::constant_design_runs<Res.success, Res.status, (Res.Ts > 0)>());
    static_assert(detail::ConstantSMCGains<Res, T>::ok, "Law<kRes, T>: a gain of the SMC design is outside its domain, or a coefficient overflows at its Ts");
    static_assert(Res.limits.input.valid() && Res.limits.input_rate.valid(), "Law<kRes, T>: a limit of the SMC design is not a box (an end NaN or Inf, or a lower end above its upper one)");

    using detail::ConstantLaw<Res, SMCController<T, detail::ConstantSMCGains<Res, T>>>::operator=;
};

} // namespace damp
