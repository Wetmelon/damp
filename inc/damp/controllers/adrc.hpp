// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file adrc.hpp
 * @brief Active Disturbance Rejection Control: design::adrc<NX>(gains, Ts, opts...) → ADRCResult
 *        → ADRCController
 *
 * Linear ADRC: an extended-state observer (ESO) estimates the plant output, its derivatives
 * and the total disturbance f on the model y⁽ⁿ⁾ = f + b₀u, and a PD law on the estimate cancels
 * f̂. The observer is @ref design::eso / @ref ESO; this header is that observer plus the PD law.
 * The runtime's ESO is the discrete one of Miklosovic, Radke and Gao: the ESO's linear
 * dynamics discretized by ZOH, in current-estimator form, with its poles at the image
 * @f$e^{-\omega_o T_s}@f$ of the continuous design's poles at @f$-\omega_o@f$.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/adrc_gains.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export (limits() returns its limits types)
#include "damp/controllers/law.hpp"                 // IWYU pragma: export
#include "damp/design/actuator_limits.hpp"          // IWYU pragma: export
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zpk.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

/**
 * @struct ADRCGains
 * @brief Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant
 *        input gain b₀.
 *
 * Passed to `design::adrc`, for example `design::adrc<2>({.wc = 10.0, .wo = 50.0, .b0 = 1.0}, Ts)`,
 * stored in `ADRCResult::gains`, and retuned at run time with `ADRCController::gains()` and
 * `set_gains()`.
 *
 * @tparam T Scalar type (deduced from wc when the type is named)
 */
template<typename T = double>
struct ADRCGains {
    T                        wc{}; ///< Controller bandwidth ωc [rad/s], > 0
    damp::type_identity_t<T> wo{}; ///< Observer bandwidth ωo [rad/s], > 0 (as in design::eso)
    damp::type_identity_t<T> b0{}; ///< Plant input gain b₀ in y⁽ⁿ⁾ = f + b₀u, finite and nonzero (< 0 for a reverse-acting plant, as in design::eso)

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ADRCGains<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct ADRCLimits
 * @brief The limits of an ADRC law: on its command and on the command's move
 *
 * Unbounded by default. design::adrc sets them from an ActuatorLimits and an ActuatorRateLimits among
 * its options, and the law reads and changes them at run time with ADRCController::limits and
 * set_limits.
 */
template<typename T = double>
struct ADRCLimits {
    Bounds<1, T> actuator{};      ///< The command u [lower, upper]: the ESO runs on the clamped command
    Bounds<1, T> actuator_rate{}; ///< The command's rate [lower, upper], in u's units per second: the ESO runs on that clamp too

    /** @brief Whether every limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return actuator.valid() && actuator_rate.valid(); }

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ADRCLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct ADRCResult
 * @brief Active Disturbance Rejection Control design result
 *
 * Holds the bandwidths and the plant gain, the PD law's gains they give, and the discrete ESO the
 * runtime ticks: @f$\bar z_k = \Phi \hat z_{k-1} + \Gamma u_{k-1}@f$ and
 * @f$\hat z_k = \bar z_k + L(y_k - \bar z_{k,0})@f$. The continuous ESO gains @f$\beta@f$ are for
 * continuous-time analysis (`to_continuous_state_space()`,
 * `to_continuous_transfer_function()`). Call `.as<U>()` to convert to another scalar type.
 *
 * @see "From PID to Active Disturbance Rejection Control" (Han, 1998)
 * @see "Discrete implementation and generalization of the extended state observer"
 *      (Miklosovic, Radke & Gao, 2006), ACC
 */
template<size_t NX, typename T = double>
struct [[nodiscard]] ADRCResult {
    static_assert(NX == 1 || NX == 2, "ADRC supports 1st- and 2nd-order plants only");

    ADRCGains<T> gains{}; ///< Controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀

    ColVec<NX + 1, T> beta{}; ///< Continuous ESO gains β, its poles at −ωo, for analysis

    T Kp{}; ///< PD proportional gain, before the tick divides by b₀: ωc for NX = 1, ωc² for NX = 2
    T Kd{}; ///< PD derivative gain, before the tick divides by b₀: 0 for NX = 1, 2·ωc for NX = 2

    Matrix<NX + 1, NX + 1, T> Phi{};   ///< State matrix Φ of the discrete (ZOH) ESO
    ColVec<NX + 1, T>         Gamma{}; ///< Input vector Γ of the discrete (ZOH) ESO, on the previous command
    ColVec<NX + 1, T>         L{};     ///< Current-estimator gain L of the discrete ESO, on the innovation: the reading less the predicted output

    ADRCLimits<T> limits{};                            ///< Initial limits on the command and command rate
    T             Ts{0};                               ///< Fixed-rate tick sample period [s]
    bool          success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus  status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ADRCResult<NX, U> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief The observer this law ticks: @ref design::eso of the same ωo, b₀ and T_s. */
    [[nodiscard]] constexpr ESOResult<NX, T> as_eso() const {
        return {
            .wo = gains.wo,
            .b0 = gains.b0,
            .beta = beta,
            .Phi = Phi,
            .Gamma = Gamma,
            .L = L,
            .success = success,
            .status = status,
            .Ts = Ts,
        };
    }

    /**
     * @brief The law as a discrete state-space block from [r; y] to u, what design::close_loop and the
     *        margins close on the plant
     *
     * The runtime's tick: the ESO as a current estimator, then the PD law on its estimate less f̂, over
     * b₀. The state is ẑ(k|k) − L·y. The limits are not part of it. A failed design is the zero system.
     */
    [[nodiscard]] constexpr StateSpace<NX + 1, 2, 1, T> to_state_space() const {
        const T b0 = gains.b0;
        if (!success || !damp::finite_positive(damp::abs(b0))) {
            return {.Ts = Ts};
        }
        Matrix<1, NX + 1, T> G{};
        G(0, 0) = -Kp / b0;
        if constexpr (NX == 2) {
            G(0, 1) = -Kd / b0;
        }
        G(0, NX) = -T{1} / b0;
        const Matrix<1, 1, T> F{{Kp / b0}};
        return detail::estimator_law<1>(as_eso().to_state_space(), G, F, Matrix<1, 0, T>{});
    }

    /**
     * @brief Continuous linear ADRC as a 2-DOF compensator: u from [r; y]
     *
     * Continuous ESO + PD (unsaturated). State is the ESO [ẑ₁, (ẑ₂,) f̂].
     * Failed designs return a zero system.
     */
    [[nodiscard]] constexpr StateSpace<NX + 1, 2, 1, T> to_continuous_state_space_2dof() const {
        StateSpace<NX + 1, 2, 1, T> sys{};
        const T                     b0 = gains.b0;
        if (!success || !damp::finite_positive(damp::abs(b0))) {
            return sys;
        }
        if constexpr (NX == 1) {
            sys.A(0, 0) = -(beta[0] + Kp);
            sys.A(1, 0) = -beta[1];
            sys.B(0, 0) = Kp;
            sys.B(0, 1) = beta[0];
            sys.B(1, 1) = beta[1];
            sys.C(0, 0) = -Kp / b0;
            sys.C(0, 1) = -T{1} / b0;
            sys.D(0, 0) = Kp / b0;
        } else {
            sys.A(0, 0) = -beta[0];
            sys.A(0, 1) = T{1};
            sys.A(1, 0) = -(beta[1] + Kp);
            sys.A(1, 1) = -Kd;
            sys.A(2, 0) = -beta[2];
            sys.B(1, 0) = Kp;
            sys.B(0, 1) = beta[0];
            sys.B(1, 1) = beta[1];
            sys.B(2, 1) = beta[2];
            sys.C(0, 0) = -Kp / b0;
            sys.C(0, 1) = -Kd / b0;
            sys.C(0, 2) = -T{1} / b0;
            sys.D(0, 0) = Kp / b0;
        }
        return sys;
    }

    /**
     * @brief SISO loop map C(s) = −U/Y at r = 0
     *
     * Unity-negative-feedback convention (as a PID, a lead-lag or a PR):
     * u = C(s)(r − y). Bode / `series` / `feedback` consume this map.
     */
    [[nodiscard]] constexpr StateSpace<NX + 1, 1, 1, T> to_continuous_state_space() const {
        const auto                  full = to_continuous_state_space_2dof();
        StateSpace<NX + 1, 1, 1, T> sys{};
        sys.A = full.A;
        for (size_t i = 0; i < NX + 1; ++i) {
            sys.B(i, 0) = full.B(i, 1);
        }
        for (size_t j = 0; j < NX + 1; ++j) {
            sys.C(0, j) = -full.C(0, j);
        }
        sys.D(0, 0) = -full.D(0, 1);
        return sys;
    }

    /**
     * @brief Transfer function of @ref to_continuous_state_space (Leverrier)
     *
     * NX = 1: C(s) = (K_p β₂ + (K_p β₁ + β₂)s) / (b₀ s (s + β₁ + K_p)).
     */
    [[nodiscard]] constexpr TransferFunction<NX + 2, NX + 2, T> to_continuous_transfer_function() const {
        return ::damp::to_transfer_function(to_continuous_state_space());
    }
};

namespace detail {

/** @brief The options design::adrc takes. */
using adrc_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits>;

} // namespace detail

/**
 * @brief Designs a linear ADRC law from controller and observer bandwidths and the plant gain,
 *        deployed at Ts.
 *
 * Designs a linear active disturbance rejection controller (ADRC) for a first- or second-order
 * plant @f$y^{(n)} = f + b_0 u@f$. The template argument `NX` is the plant's order. An extended-state
 * observer (ESO) estimates the output, its derivative, and the total disturbance @f$f@f$. A PD law
 * on that estimate, with bandwidth @f$\omega_c@f$, cancels @f$\hat f@f$. The observer is the one
 * `design::eso` gives, with its poles at @f$-\omega_o@f$. Deploy as `Law<kRes, T>` or construct an
 * `ADRCController` from the result.
 *
 * Only plant orders `NX = 1` and `NX = 2` are supported, as in typical linear ADRC toolboxes and
 * MATLAB®'s discrete ADRC. The scalar type follows `Ts`, so braced gains need no template argument.
 * An option other than one `ActuatorLimits` and one `ActuatorRateLimits`, each on one input, does
 * not compile.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kAdrc = design::adrc<2>({.wc = 10.0, .wo = 50.0, .b0 = 1.0}, kTs,
 *                                       design::ActuatorLimits{.lower = {-2.5}, .upper = {2.5}});
 * static constinit Law<kAdrc, float> adrc; // each tick: u = adrc.step(r, y);
 * @endcode
 *
 * A negative @f$b_0@f$ is a reverse-acting plant. The law divides the PD law's output @f$u_0@f$ by it,
 * @f$u = (u_0 - \hat f)/b_0@f$, so @f$y^{(n)} = f - \hat f + u_0@f$ whatever its sign. The ESO never
 * divides by @f$b_0@f$, and takes a negative one as `design::eso` does.
 *
 * @tparam NX Plant order n (1 or 2; other values do not compile).
 * @param gains Controller bandwidth ωc [rad/s], observer bandwidth ωo [rad/s], and plant input gain b₀.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref ADRCResult) holding the bandwidths, PD gains, discrete ESO matrices,
 *         initial limits, and sample period Ts.
 *
 * @par Options
 * - `ActuatorLimits`: clamps the command `step()` returns. The ESO runs on the clamped command, so
 *   its disturbance estimate does not wind up behind the clamp.
 * - `ActuatorRateLimits`: limits the command's rate, and the ESO runs on that clamped command too.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `wc` or `wo` is not finite and positive, `b0` is zero, subnormal or not finite,
 *   or an `ActuatorLimits` or `ActuatorRateLimits` is not a box. Also where `design::eso` refuses the
 *   observer: `wo * Ts` is below the machine epsilon of `T`, where the observer would never correct,
 *   or its gains do not fit in `T`. A refused design has zero gains, so the runtime cannot divide by
 *   an invalid `b0`.
 *
 * @par Algorithm
 * The PD gains are stored before the division by b₀, which the runtime's law does:
 * @f[
 *   u = \frac{u_0 - \hat f}{b_0},\qquad
 *   K_p = \omega_c,\; K_d = 0 \;\; (n = 1),\qquad K_p = \omega_c^2,\; K_d = 2\omega_c \;\; (n = 2) .
 * @f]
 * The runtime's ESO is the discrete one of Miklosovic, Radke, and Gao. It is the ESO's linear
 * dynamics discretized by ZOH, in current-estimator form,
 * @f[
 *   \bar z_k = \Phi \hat z_{k-1} + \Gamma u_{k-1},\qquad \hat z_k = \bar z_k + L\,(y_k - \bar z_{k,0}),
 * @f]
 * with its poles at @f$e^{-\omega_o T_s}@f$, the image of the continuous design's poles at
 * @f$-\omega_o@f$.
 *
 * @see design::eso — the observer this law ticks
 * @see "From PID to Active Disturbance Rejection Control" (Han, 1998)
 * @see "Discrete implementation and generalization of the extended state observer"
 *      (Miklosovic, Radke & Gao, 2006), ACC: the current discrete ESO and its gains
 */
template<size_t NX, typename T, typename... Opts>
[[nodiscard]] constexpr ADRCResult<NX, T> adrc(const ADRCGains<T>& gains, T Ts, const Opts&... opts) {
    static_assert(NX == 1 || NX == 2, "ADRC supports 1st- and 2nd-order plants only");
    detail::check_siso_options<detail::adrc_options, Opts...>();
    const ADRCLimits<T> limits{.actuator = detail::siso_actuator_limits_of<T>(opts...), .actuator_rate = detail::siso_actuator_rate_limits_of<T>(opts...)};
    if (!damp::finite_positive(Ts)) {
        return detail::refused<ADRCResult<NX, T>>(DesignStatus::invalid_sample_time);
    }
    const T    wc = gains.wc;
    const bool ok = damp::finite_positive(wc) && damp::finite_positive(gains.wo) && detail::adrc_inverse_gain(gains.b0).has_value() && limits.actuator.valid()
                 && limits.actuator_rate.valid(); // b₀ either sign, not 0, and 1/b₀ finite
    if (!ok) {
        return detail::refused<ADRCResult<NX, T>>(DesignStatus::invalid_parameter);
    }

    const auto e = eso<NX>(ESOGains<T>{.wo = gains.wo, .b0 = gains.b0}, Ts);
    if (!e.success) {
        return detail::refused<ADRCResult<NX, T>>(e.status);
    }

    return ADRCResult<NX, T>{
        .gains = gains,
        .beta = e.beta,
        .Kp = (NX == 1) ? wc : (wc * wc),
        .Kd = (NX == 1) ? T{0} : (T{2} * wc),
        .Phi = e.Phi,
        .Gamma = e.Gamma,
        .L = e.L,
        .limits = limits,
        .Ts = e.Ts,
        .success = true,
        .status = DesignStatus::ok,
    };
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Active Disturbance Rejection Control (ADRC)
 *
 * Discrete ADRC with an extended-state observer (ESO) for SISO systems.
 * Supports both 1st-order and 2nd-order plant models.
 * Based on the work of Jingqing Han and Zhiqiang Gao. The observer is @ref ESO
 * (design::eso): one mat-vec per tick; this runtime adds the PD law that cancels f̂.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, y) | one tick at the design's T_s: the ESO, then the PD law on its estimate |
 * | track(u, r, y) | in place of step while another source drives the plant: the ESO runs on the input applied |
 * | back_calculate(u_sat, u_ff) | a clamp after the law: the ESO's next tick takes the input applied, and the next move is from it |
 * | gains(), set_gains(g) | ω_c, ω_o, b₀ in force (design::ADRCGains); change them at run time |
 * | limits(), set_limits(lim) | the command's and its move's limits (design::ADRCLimits); change them at run time |
 * | observer(), applied(), last_command(), sample_time(), valid(), reset() | the ESO state; the input it takes as applied; the last command; T_s; whether the design ran; clear the ESO |
 *
 * While another source drives the plant, track(u, r, y) takes the place of step(r, y): the ESO
 * ticks on y with the input applied over the last period, then holds u as applied over the next,
 * so its estimate follows the plant under the other source. Nothing is preloaded: f̂ stays the
 * estimate of the total disturbance. The first step after it returns the law's own command on
 * that current estimate, sat((K_p(r − ẑ₁) − K_d ẑ₂ − f̂)/b₀), with no kick from a stale one; it
 * is u when the plant rests at r under u (f̂ = −b₀u there).
 *
 * References:
 * - Han, J. (1998). From PID to Active Disturbance Rejection Control. IEEE Transactions on Industrial Electronics, 45(5), 900-906.
 * - Gao, Z. (2006). Active Disturbance Rejection Control: A Paradigm Shift in Feedback Control System Design. American Control Conference.
 *
 * @see "Discrete implementation and generalization of the extended state observer"
 *      (Miklosovic, Radke & Gao, 2006), ACC
 * @tparam NX    Plant order: 1 (1st-order) or 2 (2nd-order) only
 * @tparam T     Scalar type (default: float)
 * @tparam Gains Where the gains and the ESO's maps live: void, the default, for members (detail::ADRCGainSet,
 *               settable), or the constants of a `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
 */
// The default is void, not detail::ADRCGainSet<NX, T>: a default that names the parameters crashed clang 23 deducing through an alias (pid.hpp).
template<size_t NX, typename T = float, typename Gains = void>
class ADRCController {
    static_assert(NX == 1 || NX == 2, "ADRC supports 1st- and 2nd-order plants only");
    using Store = detail::gain_store_t<Gains, detail::ADRCGainSet<NX, T>>; ///< The gains' storage
    using GainSet = Store::Set;                                            ///< The set it holds: its type says which terms
    using Eso = Store::template sub<0, ESO<NX, T>>;                        ///< The ESO: its maps members, or on the design's constants
    static constexpr bool kHeld = !Store::constant;                        ///< The gains are members: set_gains changes them
    using Fixed = detail::fixed_limits_t<Store>;                           ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>;      ///< The limits are members: set_limits changes them
    using Command = detail::SisoCommand<T, GainSet::siso, Fixed>;          ///< The command's limits held, and its record

    template<size_t, typename, typename>
    friend class ADRCController; // cross-precision converting ctor

    /** @brief The runtime's observer of `result`: on its matrices, or the type's constants. */
    [[nodiscard]] static constexpr Eso observer_of(const design::ADRCResult<NX, T>& result) {
        if constexpr (!kHeld) {
            static_cast<void>(result);
            return Eso{};
        } else {
            return Eso{result.as_eso()};
        }
    }

    /** @brief The gains' storage for the gains @p g of a design or of another law's set @p r, or nothing on a constexpr design's Law<kRes, T>. */
    template<typename G, typename R>
    [[nodiscard]] static constexpr Store stored(const G& g, const R& r) {
        if constexpr (kHeld) {
            Store k{};
            k.set = detail::adrc_gain_set<NX, T, GainSet::siso>(g, r);
            return k;
        } else {
            static_cast<void>(g);
            static_cast<void>(r);
            return Store{};
        }
    }

public:
    constexpr ADRCController() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr ADRCController(const design::ADRCResult<NX, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : ADRCController(result.template as<T>()) {}

    /**
     * @brief From the design result, which carries the gains, the limits and the sample time.
     *
     * A failed design, one whose Ts is not finite and positive or whose limit is not a box is
     * ill-formed under constant evaluation; at run time it leaves the controller invalid
     * (valid() false, output 0).
     */
    constexpr ADRCController(const design::ADRCResult<NX, T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : k_(stored(result.gains, result)),
          cmd_(result.limits.actuator, result.limits.actuator_rate, result.Ts),
          eso_(observer_of(result)),
          valid_(result.success && damp::finite_positive(result.Ts) && detail::adrc_inverse_gain(result.gains.b0).has_value() && Command::admits(result.limits.actuator, result.limits.actuator_rate)) {
        if ((!result.success || !damp::finite_positive(result.Ts)) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.success ? design::DesignStatus::invalid_sample_time : result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // b₀ zero, not finite or subnormal, or a limit that is not a box
        }
    }

    /** @brief The same law, with its live state, in another scalar (or off a Law<kRes, T>'s gains and ESO maps, onto members). */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit ADRCController(const ADRCController<NX, U, G>& other)
        : k_(stored(*other.k_.operator->(), *other.k_.operator->())),
          cmd_(other.cmd_, static_cast<T>(other.k_->Ts)),
          eso_(other.eso_),
          valid_(other.valid_ && Command::admits(other.limits().actuator.template as<T>(), other.limits().actuator_rate.template as<T>())) {}

    /**
     * @brief Reference-tracking control step (Gao's linear ADRC).
     *
     * Runs the discrete extended-state observer one step (predict with the previously-applied
     * command, correct with y_k), then forms the control law
     *
     *     u = (Kp·(r − ẑ₁) − Kd·ẑ₂ − f̂) / b0
     *
     * where `f̂ = z_{NX+1}` is the ESO's total-disturbance estimate. Cancelling
     * `f̂` is what gives ADRC its disturbance rejection and (integral-free) zero
     * steady-state error. The two design knobs are the controller and observer
     * bandwidths `wc`/`wo` (see @ref design::adrc); there is no separate
     * integrator gain.
     *
     * The command's move from the last one is clamped into limits().actuator_rate·T_s, then the command
     * into limits().actuator, and the ESO takes that clamped command as the input applied, so its
     * disturbance estimate does not absorb what the limits cut off. If a stage after this law
     * clamps further, follow up with `back_calculate(u_sat)` so the next ESO tick uses what was
     * actually applied, and the next move is from it.
     *
     * A refused design emits zero and holds the ESO state, so the control law never divides by an
     * invalid b0 or runs without the observer.
     *
     * @param r  Reference (setpoint).
     * @param y  Measurement (plant output).
     * @return Control command `u`.
     */
    [[nodiscard]] constexpr T step(T r, T y) {
        if (!valid()) {
            return T{0};
        }

        const auto& z = eso_.step(y); // current estimator on the last applied command

        // --- Control law: PD on the estimated state, minus the disturbance.
        T u0 = k_->Kp * (r - z[0]);
        if constexpr (NX == 2) {
            u0 = u0 - (k_->Kd * z[1]); // a first-order law has no K_d: z[1] is its f̂
        }
        const T u = cmd_.emit((u0 - z[NX]) * k_->inv_b0); // cancel f̂ = z_{NX+1}, over b₀ by its reciprocal; the move's box, then the input's

        eso_.back_calculate(u);
        return u;
    }

    /**
     * @brief In place of step(@p r, @p y) while another source drives the plant, @p u the input applied
     *
     * The ESO ticks on @p y with the input applied over the last period, then takes @p u as the
     * input applied over the next, so its estimate stays current. Nothing is preloaded: the first
     * step after it returns the law's own command on that estimate (see the class), its move from
     * @p u. @p u is recorded as the command applied.
     */
    constexpr void track(T u, T r, T y) {
        if (!valid()) {
            return;
        }
        static_cast<void>(r);
        static_cast<void>(eso_.step(y));
        eso_.back_calculate(u);
        cmd_.hand_over(u);
    }

    /**
     * @brief Anti-windup hook for cascade-level saturation propagation.
     *
     * Overrides the stored command with the actually-realized value so
     * the next ESO tick reflects what the plant received, not what the
     * controller wanted. This is the natural ADRC anti-windup behavior:
     * the ESO's disturbance estimate self-corrects once it sees the true
     * input, without an explicit integrator unwind step.
     *
     * Same signature as the other laws' back_calculate. The ESO needs only the applied
     * input, and a feedforward added downstream is already part of @p u_sat, so @p u_ff
     * does not enter it. The move limit's next box is about u_sat − u_ff, the law's share of what
     * went out.
     *
     * @param u_sat Command actually applied after downstream clamping.
     * @param u_ff  Feedforward added to this law's command before the clamp.
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        eso_.back_calculate(u_sat, u_ff);
        cmd_.applied(u_sat, u_ff);
    }

    /** @brief A successful design with a finite b₀ ≠ 0 and a limit that is a box; gates step(), which returns 0 when it is false (default-constructed: no design, which set_gains alone does not install). */
    [[nodiscard]] constexpr bool valid() const { return valid_ && eso_.valid(); }

    /** @brief ESO state [ŷ, (ŷ̇,) f̂] — plot these when commissioning. */
    [[nodiscard]] constexpr const ColVec<NX + 1, T>& observer() const { return eso_.state(); }

    /** @brief The command the last step() returned, or the input the last track() recorded. */
    [[nodiscard]] constexpr T last_command() const { return cmd_.last(); }

    /** @brief The input the next ESO tick takes as applied: the last command, or what back_calculate recorded since. */
    [[nodiscard]] constexpr T applied() const { return eso_.last_command(); }

    /** @brief The gains in force: the design's, or the last set_gains. */
    [[nodiscard]] constexpr design::ADRCGains<T> gains() const { return design::ADRCGains<T>{.wc = k_->wc, .wo = k_->wo, .b0 = k_->b0}; }

    /**
     * @brief Change the gains at run time; the next tick uses them
     *
     * Recomputes the PD gains and the ESO's maps at sample_time() (design::adrc), and keeps the
     * estimate: a new b₀ moves f̂ by −Δb₀·u, u the input the ESO holds as applied, so the estimate
     * of y⁽ⁿ⁾ = f + b₀u and the next command at the same estimate do not jump. Refused (false,
     * nothing changed) for ω_c or ω_o not finite and positive, a b₀ zero, not finite or subnormal, or an observer design::eso
     * refuses at sample_time(). A `constexpr` design's Law<kRes, T>, whose gains and ESO maps are the
     * type's, has no set_gains.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::ADRCGains<T>& g)
        requires kHeld
    {
        const auto res = design::adrc<NX>(g, k_->Ts);
        if (!res.success) {
            return false;
        }
        const T u = eso_.last_command();
        auto    z = eso_.state();
        z[NX] = z[NX] - ((res.gains.b0 - k_->b0) * u); // f = y⁽ⁿ⁾ − b₀u: the same y⁽ⁿ⁾ under the new b₀
        Eso retuned{res.as_eso()};
        retuned.reset(z);
        retuned.back_calculate(u);
        eso_ = retuned;
        k_ = stored(res.gains, res);
        return true;
    }

    /** @brief The limits in force: the design's, or the last set_limits. */
    [[nodiscard]] constexpr design::ADRCLimits<T> limits() const { return {.actuator = cmd_.actuator(), .actuator_rate = cmd_.actuator_rate()}; }

    /**
     * @brief Change the limits at run time; the next tick clamps into them. Refused (false, nothing changed) when an end is NaN or ±Inf, a lower end is above its upper one, or, on a `constexpr` design's ::Tunable, a limit its design left out bounds something (`::Dense` takes any). Absent on its Law, whose limits are constants of the type.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::ADRCLimits<T>& lim)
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

    /** @brief Zero the ESO state, the held input and the last command, the next move's base 0. */
    constexpr void reset() {
        eso_.reset();
        cmd_.reset();
    }

    /** @brief Start the ESO from @p z0 with no held input: e.g. [y₀, 0, 0] avoids the first-command kick from ẑ = 0. The next move's base is 0. */
    constexpr void reset(const ColVec<NX + 1, T>& z0) {
        eso_.reset(z0);
        cmd_.reset();
    }

private:
    [[no_unique_address]] Store                                   k_{};          ///< ω_c, ω_o, b₀ and 1/b₀, K_p, K_d and T_s: members, or no storage on a constexpr design's Law<kRes, T>
    Command                                                       cmd_{};        ///< The command's limits and its move's (those held), the command the last step() returned or track() recorded, and the next move's base
    Eso                                                           eso_{};        ///< Discrete ESO (Miklosovic–Radke–Gao current estimator)
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false}; ///< Built from a design it runs; always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NX, typename T>
ADRCController(const design::ADRCResult<NX, T>&) -> ADRCController<NX, T>;

namespace detail {

/**
 * @brief An ADRC design deploys as ADRCController of its order, its ESO (the part) on the design's
 *        Φ, Γ and L: on the Law an exact 0 or 1 of a map is no code. ::Tunable's set_gains keeps
 *        the ESO's estimate, so a new b₀ does not bump the command.
 */
template<size_t NX, typename U>
struct law_family<design::ADRCResult<NX, U>> : gain_set_family {
    /** @brief The ESO's design. */
    template<size_t I>
        requires(I == 0)
    [[nodiscard]] static constexpr auto part(const design::ADRCResult<NX, U>& res) { return res.as_eso(); }
    template<const auto& Res, typename T, typename Gains>
    using runtime = ADRCController<NX, T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        constexpr auto set = adrc_gain_set<NX, T, siso_shape_of(Res.limits)>(Res.gains, Res.template as<T>());
        constexpr bool ok = adrc_inverse_gain(set.b0).has_value() && damp::isfinite(set.Kp) && damp::isfinite(Res.template as<T>().Kd);
        return ok ? damp::optional{set} : damp::nullopt;
    }
};

} // namespace detail

} // namespace damp
