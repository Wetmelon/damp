// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file adrc.hpp
 * @brief Active Disturbance Rejection Control: design::adrc(plant, Ts, gains, opts...) or
 *        design::adrc<NX>(gains, Ts, opts...) → ADRCResult → ADRCController
 *
 * Linear ADRC: an extended-state observer (ESO) estimates the plant output, its derivatives, and
 * the total disturbance f on the model y⁽ⁿ⁾ = f + b₀u, and a PD law on the estimate cancels
 * f̂. The observer is @ref design::eso / @ref ESO; this header is that observer plus the PD law.
 * The runtime's ESO is the discrete one of Miklosovic, Radke, and Gao: the ESO's linear
 * dynamics discretized by ZOH, in current-estimator form, with its poles at the image
 * @f$e^{-\omega_o T_s}@f$ of the continuous design's poles at @f$-\omega_o@f$.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/adrc_gains.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export (limits() returns its limits types)
#include "damp/design/actuator_limits.hpp"          // IWYU pragma: export
#include "damp/design/detail/sampled_loop.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/margins.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/law.hpp" // IWYU pragma: export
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
 * or on a plant, `design::adrc(plant, Ts, ADRCGains{.wc = 10.0, .wo = 50.0})`, where the order and a
 * `b0` left at 0 are the plant's. Stored in `ADRCResult::gains`, and retuned at run time with
 * `ADRCController::gains()` and `set_gains()`.
 *
 * Choose @f$\omega_c@f$ as the closed loop's bandwidth, and @f$\omega_o@f$ 3 to 10 times faster,
 * so that the estimate settles before the law acts on it; a faster observer passes more of the
 * sensor's noise to the command. @f$b_0@f$ is the gain from the input to the n-th derivative of the
 * output: @f$K_t / J@f$ for a motor's speed (n = 1) or angle (n = 2) from its current, with torque
 * constant @f$K_t@f$ and inertia @f$J@f$. Where @f$b_0@f$ differs from the plant's, the rest of
 * @f$b u@f$ is part of @f$f@f$, which the observer estimates: check how far it may differ in a SIL.
 *
 * @tparam T Scalar type (deduced from wc when the type is named)
 */
template<typename T = double>
struct ADRCGains {
    using option_kind = kind::ADRCGains; ///< The spec of design::adrc on a plant, the argument after the plant and Ts, never an option
    T                        wc{};       ///< Controller bandwidth ωc [rad/s], > 0
    damp::type_identity_t<T> wo{};       ///< Observer bandwidth ωo [rad/s], > 0 (as in design::eso)

    /**
     * @brief Plant input gain b₀ in y⁽ⁿ⁾ = f + b₀u, finite and nonzero (< 0 for a reverse-acting
     *        plant, as in design::eso); on a plant, left at 0 it is the plant's
     */
    damp::type_identity_t<T> b0{};

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ADRCGains<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct ADRCLimits
 * @brief Holds the limits of an ADRC law: on its command and on the command's move.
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
 * @brief Holds an ADRC design deployed at a sample period: the bandwidths, the PD gains, the ESO's
 *        matrices, the limits the law starts with, and Ts.
 *
 * Holds the bandwidths and the plant gain, the PD law's gains they give, and the discrete ESO the
 * runtime ticks: @f$\bar z_k = \Phi \hat z_{k-1} + \Gamma u_{k-1}@f$ and
 * @f$\hat z_k = \bar z_k + L(y_k - \bar z_{k,0})@f$. The continuous ESO gains @f$\beta@f$ are for
 * continuous-time analysis (`to_continuous_state_space()`,
 * `to_continuous_transfer_function()`). Call `.as<U>()` to convert to another scalar type.
 *
 * @see "From PID to Active Disturbance Rejection Control" (Han, 2009)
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
    constexpr ADRCResult<NX, U> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief The observer this law ticks: @ref design::eso of the same ωo, b₀, and T_s. */
    constexpr ESOResult<NX, T> as_eso() const {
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
     * Unity-negative-feedback convention (as a PID, a lead-lag, or a PR):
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
using adrc_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits, kind::Require>;

/** @brief The spec design::adrc takes after a plant and Ts. */
using adrc_spec = spec_set<kind::ADRCGains>;

} // namespace detail

namespace detail {

/** @brief design::adrc without a plant, its options checked (a Require among them is the plant's form's). */
template<size_t NX, typename T, typename... Opts>
constexpr ADRCResult<NX, T> adrc_of(const ADRCGains<T>& gains, T Ts, const Opts&... opts) {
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

} // namespace detail

/**
 * @brief Designs a linear ADRC law from controller and observer bandwidths and the plant gain,
 *        deployed at Ts.
 *
 * Designs a linear active disturbance rejection controller (ADRC), which estimates everything that
 * acts on a first- or second-order plant besides its own input, and cancels it. The plant is taken
 * as the chain @f$y^{(n)} = f + b_0 u@f$, where @f$f@f$, the total disturbance, holds the load, the
 * model's error, and the plant's own dynamics. An extended-state observer (ESO) estimates the
 * output, its derivative, and @f$f@f$, and a PD law on that estimate, with bandwidth
 * @f$\omega_c@f$, cancels @f$\hat f@f$. The observer is the one `design::eso` gives, with its poles
 * at @f$-\omega_o@f$. Use it on a plant you know only by its order and its input's gain @f$b_0@f$,
 * where a PID would need a model to tune: a constant load leaves no offset, with no integrator. The
 * template argument `NX` is the plant's order; on a plant, `adrc(plant, Ts, ADRCGains{…})`, the order
 * and @f$b_0@f$ are the plant's, and the loop is certified as it runs. Choose @f$\omega_c@f$ as the
 * closed loop's bandwidth and @f$\omega_o@f$ 3 to 10 times faster; `ADRCGains` says more. Deploy as
 * `Law<kRes, T>` or construct an `ADRCController` from the result.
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
 * - `invalid_parameter`: `wc` or `wo` is not finite and positive, `b0` is zero, subnormal, or not finite,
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
 * @see "From PID to Active Disturbance Rejection Control" (Han, 2009)
 * @see "Discrete implementation and generalization of the extended state observer"
 *      (Miklosovic, Radke & Gao, 2006), ACC: the current discrete ESO and its gains
 */
template<size_t NX, typename T, typename... Opts>
constexpr ADRCResult<NX, T> adrc(const ADRCGains<T>& gains, T Ts, const Opts&... opts) {
    static_assert(
        detail::option_count<kind::Require, Opts...> == 0,
        "An ADRC designed without a plant has no loop for a Require to check: give it the plant, adrc(plant, Ts, ADRCGains{...}, Require{...}), or measure "
        "its loop on one with design::loop_margins(plant, res)."
    );
    return detail::adrc_of<NX>(gains, Ts, opts...);
}


/**
 * @brief Designs a linear ADRC law on a continuous plant, its order and b₀ the plant's, and
 *        certifies the loop at Ts.
 *
 * The plant is the chain @f$y^{(n)} = f + b_0 u@f$ it acts as: a `StateSpace` of n states, its
 * @f$b_0 = C A^{n-1} B@f$, or a `TransferFunction` of relative degree n, its @f$b_0@f$ the ratio of
 * the leading coefficients. So the order is deduced, and a `b0` left at 0 in the gains is the
 * plant's; one given is used as given, a deliberate mismatch included. The law is the one the
 * form without a plant designs with those gains, and the loop the firmware runs is certified: the
 * plant sampled at `Ts`, closed with the law's tick (`ADRCResult::to_state_space`), every pole that
 * the plant's output shows inside the unit circle. A plant of another order does not compile.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kMotor = TransferFunction{.num = {20.0}, .den = {0.05, 1.0, 0.0}}; // 20/(s(0.05s + 1)): n = 2, b₀ = 400
 * constexpr auto kAdrc = design::adrc(kMotor, kTs, design::ADRCGains{.wc = 10.0, .wo = 50.0},
 *                                     design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}});
 * static constinit Law<kAdrc, float> adrc; // each tick: u = adrc.step(r, y);
 * @endcode
 *
 * @param plant Continuous SISO plant, a `StateSpace` of 1 or 2 states or a `TransferFunction` of relative degree 1 or 2.
 * @param Ts Controller sample period [s], finite and positive.
 * @param gains `ADRCGains`, its type named: the bandwidths ωc and ωo, and `b0` left at 0 for the plant's.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref ADRCResult) of the plant's order.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive, or the plant is discrete.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `invalid_parameter`: as without a plant, and for a `TransferFunction` with `den[0] = 0`, or a `StateSpace` whose relative degree is
 *   below its states (a feedthrough, or @f$C A^k B \neq 0@f$ for @f$k < n - 1@f$), so that it gives
 *   no @f$b_0@f$.
 * - `not_stabilizable`: the law does not hold the plant sampled at `Ts`.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 */
template<typename P, typename Spec = detail::Unspelled, typename... Opts>
    requires detail::ChainPlant<P>
[[nodiscard]] constexpr auto adrc(const P& plant, damp::type_identity_t<detail::chain_plant_scalar_t<P>> Ts, const Spec& gains = Spec{}, const Opts&... opts) {
    using T = detail::chain_plant_scalar_t<P>;
    constexpr bool   kFits = detail::adrc_spec::check<Spec>() && detail::chain_order_fits<P>();
    constexpr size_t kOrder = kFits ? detail::chain_plant<P>::order : 1;
    using Result = ADRCResult<kOrder, T>;
    using Out = detail::required_t<Result, 1, T, Opts...>;
    if constexpr (!kFits) {
        static_cast<void>(plant);
        static_cast<void>(Ts);
        static_cast<void>(gains);
        (static_cast<void>(opts), ...);
        return Out{}; // the message says why: nothing further
    } else {
        ADRCGains<T> g{.wc = static_cast<T>(gains.wc), .wo = static_cast<T>(gains.wo), .b0 = static_cast<T>(gains.b0)};
        if (const DesignStatus st = detail::chain_gains(plant, Ts, g); st != DesignStatus::ok) {
            detail::check_siso_options<detail::adrc_options, Opts...>();
            return Out{detail::refused<Result>(st)};
        }
        auto out = detail::adrc_of<kOrder>(g, Ts, opts...);
        if (!out.success) {
            return Out{out};
        }
        const auto sys = *detail::chain_realization(plant); // chain_gains refused a plant without one
        const auto model = detail::sampled_model(sys, Ts, detail::Domain::sampled);
        if (model.status != DesignStatus::ok) {
            return Out{detail::refused<Result>(model.status)};
        }
        if (!detail::held_command_certificate(model.law)(out.to_state_space())) {
            return Out{detail::refused<Result>(DesignStatus::not_stabilizable)};
        }
        return Out{detail::required(sys, out, opts...)};
    }
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Runs an active disturbance rejection controller (ADRC), which estimates the total
 *        disturbance on a first- or second-order plant and cancels it.
 *
 * An extended-state observer (@ref ESO) estimates the output, its rate (`NX = 2`), and the total
 * disturbance f̂: the load, the model error, and the plant's own dynamics together. A proportional
 * law (`NX = 1`) or a PD law (`NX = 2`) acts on that estimate and cancels f̂, so a constant load
 * leaves no offset and the law needs no integrator. The two gains to tune are the bandwidths `wc`
 * of the law and `wo` of the observer. `Law<kRes, float>` of a `constexpr` design is this type with
 * its gains and the ESO's matrices as constants of the type. Use `ADRCController` for a design made
 * at start-up.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * static constinit ADRCController adrc{design::adrc<2>({.wc = 20.0, .wo = 100.0, .b0 = 5.0}, kTs).as<float>()};
 * // each tick:
 * float u = adrc.step(r, y);
 * @endcode
 *
 * @par Limits
 * The command's move is clamped into `limits().actuator_rate` times Ts, then the command into
 * `limits().actuator`. The ESO takes the clamped command as the input applied, so f̂ does not
 * absorb what the limits cut off. Where a stage after the law clamps, call `back_calculate(u_sat)`,
 * so that the next tick of the ESO takes the input the plant received.
 *
 * The move is from the law's share of the input applied last tick: its last command, `u_sat − u_ff`
 * after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()`
 * it is from 0.
 *
 * @par Handing over
 * While another source drives the plant (an operator, another law), call `track(u, r, y)` in place
 * of `step(r, y)`. The ESO ticks with the input applied, so its estimate follows the plant. Nothing
 * is preloaded: the first `step` after it returns the law's own command on that current estimate.
 * It is u where the plant rests at r under u.
 *
 * @par A design that failed
 * A failed design does not compile when it is constant-evaluated. The same goes for a sample period
 * that is not positive, a gain out of its domain, or a limit that is not a box. At run time it
 * leaves `valid()` false, and `step()` returns 0.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, y) | one tick: the ESO, then the law on its estimate |
 * | track(u, r, y) | in place of `step` while another source drives the plant: the ESO runs on the input applied |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, which the next tick of the ESO takes |
 * | gains(), set_gains(g) | `wc`, `wo`, and `b0` in force (`design::ADRCGains`); changes them at run time |
 * | limits(), set_limits(lim) | the limits on the command and its move (`design::ADRCLimits`); changes them at run time |
 * | observer(), applied() | the ESO's estimate; the input its next tick takes as applied |
 * | last_command(), sample_time() | the last command; the sample period |
 * | valid(), reset(), reset(z0) | whether the law runs; clears the estimate and the last command; starts the estimate from z0 |
 *
 * @par Algorithm
 * @f[
 *   u = \frac{K_p (r - \hat z_1) - K_d \hat z_2 - \hat f}{b_0},\qquad \hat f = \hat z_{NX+1},
 * @f]
 * with @f$K_d = 0@f$ for @f$NX = 1@f$.
 *
 * @see "From PID to Active Disturbance Rejection Control" (Han, 2009), IEEE Transactions on
 *      Industrial Electronics 56(3)
 * @see "Active Disturbance Rejection Control: A Paradigm Shift in Feedback Control System Design"
 *      (Gao, 2006), ACC
 * @see "Discrete implementation and generalization of the extended state observer" (Miklosovic,
 *      Radke & Gao, 2006), ACC
 *
 * @tparam NX    Plant order: 1 or 2
 * @tparam T     Scalar type (default: float)
 * @tparam Gains Where the gains and the ESO's matrices live: in the object (void, the default), or
 *               as `Law<kRes, T>` and its `::Tunable` name it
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

    friend struct detail::Access; // the hooks Cascade and the composites read

    /** @brief Whether the law holds a limit on its command: the runtime does; a `constexpr` design's Law only where its design gives an ActuatorLimits. */
    static constexpr bool holds_actuator_limit = Command::holds_actuator;

    /** @brief Whether the law holds a limit on its command's move: the runtime does; a `constexpr` design's Law only where its design gives an ActuatorRateLimits. */
    static constexpr bool holds_move_limit = Command::holds_actuator_rate;

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store k_{};   ///< ω_c, ω_o, b₀ and 1/b₀, K_p, K_d, and T_s: members, or no storage on a constexpr design's Law<kRes, T>
    Command                     cmd_{}; ///< The command's limits and its move's (those held), the command the last step() returned or track() recorded, and the next move's base
    Eso                         eso_{}; ///< Discrete ESO (Miklosovic–Radke–Gao current estimator)

    /** @brief Built from a design it runs; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned. */
    constexpr ADRCController() = default;

    /** @brief Runs a design in another scalar, converted to `T`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr ADRCController(const design::ADRCResult<NX, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : ADRCController(damp::as<T>(result)) {}

    /**
     * @brief Runs a design of `design::adrc`, with the gains, the limits, and the sample period.
     *
     * A failed design, a sample period that is not finite and positive or a limit that is not a box
     * does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and
     * `step()` returns 0.
     */
    constexpr ADRCController(const design::ADRCResult<NX, T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : k_(stored(result.gains, result)),
          cmd_(result.limits.actuator, result.limits.actuator_rate, result.Ts),
          eso_(observer_of(result)),
          valid_(
              result.success && damp::finite_positive(result.Ts) && detail::adrc_inverse_gain(result.gains.b0).has_value()
              && Command::admits(result.limits.actuator, result.limits.actuator_rate)
          ) {
        if ((!result.success || !damp::finite_positive(result.Ts)) && damp::is_constant_evaluated()) {
            // constant-evaluated (constinit / constexpr): a failed design does not compile
            detail::refuse_failed_design(result.success ? design::DesignStatus::invalid_sample_time : result.status);
        }
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // b₀ zero, not finite, or subnormal, or a limit that is not a box
        }
    }

    /** @brief Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`. */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit ADRCController(const ADRCController<NX, U, G>& other)
        : k_(stored(*other.k_.operator->(), *other.k_.operator->())),
          cmd_(other.cmd_, static_cast<T>(other.k_->Ts)),
          eso_(other.eso_),
          valid_(other.valid_ && Command::admits(damp::as<T>(other.limits().actuator), damp::as<T>(other.limits().actuator_rate))) {}

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick, the ESO and then the law on its estimate, and returns the command.
     *
     * The ESO predicts with the input applied over the last period, then corrects with @p y. A law
     * that is not `valid()` returns 0 and holds the estimate.
     *
     * @param r Reference
     * @param y Measurement
     * @return The command u, inside the limits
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
     * @brief Takes the place of `step(r, y)` while another source drives the plant, and keeps the
     *        estimate current.
     *
     * The ESO ticks on @p y with the input applied over the last period, then takes @p u as the one
     * applied over the next. The first `step` after it returns the law's own command on that
     * estimate, its move from @p u.
     *
     * @param u The input applied to the plant
     * @param r Reference, which is not read
     * @param y Measurement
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
     * @brief Records the input the plant received, so that the estimate does not absorb a clamp
     *        after the law.
     *
     * The next tick of the ESO takes @p u_sat as the input applied, and f̂ corrects itself: there
     * is no integrator to unwind. A feedforward added after the law is already part of @p u_sat, so
     * the ESO does not read @p u_ff. The next move is from `u_sat − u_ff`.
     *
     * @param u_sat The input the plant received
     * @param u_ff  What was added to the law's command before the clamp
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        eso_.back_calculate(u_sat, u_ff);
        cmd_.applied(u_sat, u_ff);
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits in force: the design's, or the last ones `set_limits` took. */
    [[nodiscard]] constexpr design::ADRCLimits<T> limits() const { return {.actuator = cmd_.actuator(), .actuator_rate = cmd_.actuator_rate()}; }

    /**
     * @brief Changes the limits, from the next tick on.
     *
     * Refused (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its
     * upper one. A `Law<kRes, T>::Tunable` also refuses to bound what its design left unbounded,
     * which `::Dense` takes. A `Law<kRes, T>`, whose limits are constants of the type, has no
     * `set_limits`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::ADRCLimits<T>& lim)
        requires kLimitsHeld
    {
        return cmd_.set(lim.actuator, lim.actuator_rate, k_->Ts);
    }

    // ---- state --------------------------------------------------------------------------

    /**
     * @brief Returns whether the law has a design it runs.
     *
     * False when default-constructed, and when built from a design it refuses: `step()` then
     * returns 0. `set_gains` alone does not make it valid, since the sample period comes from a
     * design.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_ && eso_.valid(); }

    /** @brief Returns the ESO's estimate: the output, its rate (`NX = 2`), then the total disturbance f̂. Plot it when you commission the loop. */
    [[nodiscard]] constexpr const ColVec<NX + 1, T>& observer() const { return eso_.state(); }

    /** @brief Returns the command of the last `step()`, or the input the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return cmd_.last(); }

    /** @brief Returns the input the next tick of the ESO takes as applied: the last command, or the one `back_calculate` recorded after it. */
    [[nodiscard]] constexpr T applied() const { return eso_.last_command(); }

    /** @brief Clears the estimate, the input applied, and the last command. The next move is from 0. */
    constexpr void reset() {
        eso_.reset();
        cmd_.reset();
    }

    /**
     * @brief Starts the estimate from @p z0, with no input applied.
     *
     * Starting from the measured output, `[y0, 0, 0]`, avoids the kick of a first command on an
     * estimate of 0. The next move is from 0.
     *
     * @param z0 The estimate to start from: the output, its rate (`NX = 2`), then the total
     *           disturbance
     */
    constexpr void reset(const ColVec<NX + 1, T>& z0) {
        eso_.reset(z0);
        cmd_.reset();
    }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns the gains in force: the design's, or the last ones `set_gains` took. */
    [[nodiscard]] constexpr design::ADRCGains<T> gains() const { return design::ADRCGains<T>{.wc = k_->wc, .wo = k_->wo, .b0 = k_->b0}; }

    /**
     * @brief Changes the gains, from the next tick on, and keeps the estimate.
     *
     * A new `b0` moves f̂ so that the estimate of the plant's highest derivative stays the same, so
     * the command does not jump. Refused (false, nothing changed) for a `wc` or a `wo` that is not
     * finite and positive, a `b0` that is 0, subnormal, or not finite, or an observer that
     * `design::eso` refuses at the sample period. A `Law<kRes, T>`, whose gains are constants of
     * the type, has no `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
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

    /** @brief Returns the sample period Ts [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

private:
    // ---- installing a design ------------------------------------------------------------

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

    // ---- the limits it holds ------------------------------------------------------------

    /** @brief Returns the limits on one tick's move, `limits().actuator_rate` times Ts: unbounded where the law holds none. */
    [[nodiscard]] constexpr Bounds<1, T> actuator_move() const { return cmd_.actuator_move(); }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NX, typename T>
ADRCController(const design::ADRCResult<NX, T>&) -> ADRCController<NX, T>;

namespace detail {

/**
 * @brief An ADRC design deploys as ADRCController of its order, its ESO (the part) on the design's
 *        Φ, Γ, and L: on the Law an exact 0 or 1 of a map is no code. ::Tunable's set_gains keeps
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
        constexpr auto set = adrc_gain_set<NX, T, siso_shape_of(Res.limits)>(Res.gains, damp::as<T>(Res));
        constexpr bool ok = adrc_inverse_gain(set.b0).has_value() && damp::isfinite(set.Kp) && damp::isfinite(damp::as<T>(Res).Kd);
        return ok ? damp::optional{set} : damp::nullopt;
    }
};

} // namespace detail

} // namespace damp
