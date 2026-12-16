// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file rls.hpp
 * @brief Recursive least squares (RLS) for online identification: design::rls and its RLS runtime
 *
 * RLS for a linear-in-parameters regression @f$ y = \phi^\top \theta + e @f$ with NP parameters,
 * one update per sample; NP = 1 is the scalar case (a ColVec<1, T> regressor converts from T).
 *
 * Forgetting is a memory in seconds, τ: each update weighs the past by
 * @f$ \lambda = e^{-T_s/\tau} @f$, so the same τ means the same memory at any sample rate, and
 * τ left out (unbounded) never forgets, λ = 1. Forgetting divides P by λ every sample, so without
 * persistent excitation P would grow without bound (estimator windup): the covariance is capped at
 * its prior, tr P ≤ NP·p₀, by uniform rescaling (the bounded-trace algorithm).
 *
 * Persistent excitation (PE) is the caller's responsibility: without rich @f$\phi@f$ the
 * covariance stays large and @c valid() alone is not a confidence claim. Pair with
 * FirstOrderPlantEstimator::confidence or an external PE gate before acting on @c theta.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kRls = design::rls<2>({.memory = 0.5, .p0 = 1e4}, kTs, design::ParameterLimits{.lower = {0.0, -1.0}, .upper = {10.0, 1.0}});
 * static constinit RLS<2, float> rls{kRls}; // a failed design does not compile
 * // each sample: rls.update(phi, y);
 * @endcode
 *
 * @note Compare with MATLAB®'s recursiveLS / dsp.RLSFilter (forgetting form), whose forgetting
 *       factor is this λ, per sample.
 * @see "System Identification: Theory for the User" (Ljung, 1999), §11.2
 * @see parameter_estimation.hpp for grey-box extraction + AdaptationGate
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/law.hpp"        // IWYU pragma: export
#include "damp/design/actuator_limits.hpp" // box_of
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

/**
 * @struct RLSGains
 * @brief Tunes a recursive least-squares estimator by its memory τ and its prior covariance p₀.
 *
 * design::rls's input, `design::rls<2>({.memory = 0.5, .p0 = 1e4}, Ts)`, the result's gains, and
 * what RLS::gains and set_gains read and take.
 *
 * @tparam T Scalar type (deduced from memory when the type is named)
 */
template<typename T = double>
struct RLSGains {
    T                        memory{damp::numeric_limits<T>::max()}; ///< The memory τ [s]: how long the estimate remembers, each update weighing the past by λ = e^{−Ts/τ} (> 0; left out, max(): never forgets, λ = 1)
    damp::type_identity_t<T> p0{T{1}};                               ///< The prior covariance P₀ = p₀·I (> 0; large: a weak prior; default 1), and the cap on tr P/NP

    /** @brief The same gains in another scalar: an unbounded memory stays unbounded. */
    template<typename U>
    [[nodiscard]] constexpr RLSGains<U> as() const {
        static_assert(detail::member_count<RLSGains> == 2, "RLSGains: a member added here needs a line in as<U>()");
        const auto memory_u = Bounds<1, T>{.lower = ColVec<1, T>{T{0}}, .upper = ColVec<1, T>{memory}}.template as<U>().upper(0); // Bounds::as reads max()/4 and above as unbounded
        return RLSGains<U>{memory_u, static_cast<U>(p0)};
    }
};

/**
 * @struct ParameterLimits
 * @brief Projects a recursive least-squares estimate θ into a box after each update, per parameter.
 *
 * A bound the physics gives (a mass that is positive, a pole inside the unit circle) that the data
 * may not respect while it is poor. Written as ActuatorLimits are, flat, one entry per parameter:
 * `ParameterLimits{.lower = {0.0, -1.0}, .upper = {10.0, 1.0}}`; an end left out is unbounded.
 * Left out, θ is unbounded. The estimate it starts from is projected too. The runtime reads and
 * moves the box with limits() and set_limits() (RLSLimits::parameters). A count other than the
 * design's parameters does not compile. The design refuses an end that is NaN or ±Inf, or a lower
 * end above its upper one, with invalid_parameter.
 */
template<size_t NP = 1, typename T = double>
struct ParameterLimits {
    static constexpr size_t parameters = NP;   ///< The parameters it bounds
    using option_kind = kind::ParameterLimits; ///< Its kind of design option
    // An end left out keeps its default first entry, which detail::end_left_out reads as unbounded.
    T lower[NP] = {damp::numeric_limits<T>::max()};  ///< The lowest value per parameter [units of θ]; left out, unbounded
    T upper[NP] = {-damp::numeric_limits<T>::max()}; ///< The highest value per parameter [units of θ]; left out, unbounded
};

/**
 * @brief The limits an RLS takes at run time: the box it projects its estimate into
 *
 * `auto l = rls.limits(); l.parameters.upper(0) = …; rls.set_limits(l);`. A design's result holds
 * the box its runtime starts with in the same struct (RLSResult::limits).
 */
template<size_t NP, typename T = double>
struct RLSLimits {
    Bounds<NP, T> parameters{}; ///< The box θ is projected into after each update (ParameterLimits; unbounded by default)

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr RLSLimits<NP, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/**
 * @brief λ = e^{−Ts/τ}, the weight an update at period @p Ts gives the past, for a memory `memory`:
 *        1 for an unbounded memory (max()/4 and above, as Bounds reads an end)
 */
template<typename T>
[[nodiscard]] constexpr T forgetting_factor(T memory, T Ts) {
    if (memory >= damp::numeric_limits<T>::max() / T{4}) {
        return T{1};
    }
    return damp::exp(-Ts / memory);
}

/**
 * @brief Whether @p gains run at @p Ts on NP parameters: τ and p₀ finite and positive, λ normal
 *        (invertible(): 1/λ, which every update scales P by, finite), and the most an update can
 *        grow P before its cap, NP·p₀/λ, finite in T
 *
 * A memory so much shorter than Ts that λ underflows to 0 or the subnormals, or that one update's
 * division by it overflows the covariance, is refused.
 */
template<typename T>
[[nodiscard]] constexpr bool rls_tuning_valid(const design::RLSGains<T>& gains, T Ts, size_t parameters) {
    if (!damp::finite_positive(gains.memory) || !damp::finite_positive(gains.p0) || !damp::finite_positive(Ts)) {
        return false;
    }
    const T lambda = forgetting_factor(gains.memory, Ts);
    return damp::finite_positive(lambda) && invertible(lambda) && damp::isfinite((static_cast<T>(parameters) * gains.p0) / lambda);
}

/** @brief 1/λ, which every RLS update scales P by, formed where λ is set: 1 for a λ rls_tuning_valid refuses (a failed design's, which runs no update). */
template<typename T>
[[nodiscard]] constexpr T inverse_forgetting_factor(T lambda) {
    return invertible(lambda) ? (T{1} / lambda) : T{1};
}

} // namespace detail

namespace design {

/** @brief The tuning's checks under the designs' own detail: design::rls refuses a tuning, and forms λ, as the estimator's set_gains does. */
namespace detail {

using ::damp::detail::forgetting_factor;
using ::damp::detail::rls_tuning_valid;

/** @brief The options design::rls takes: the box it projects its estimate into and the estimate it starts from. */
using rls_options = option_set<kind::ParameterLimits, kind::InitialEstimate>;

} // namespace detail

/**
 * @brief Recursive least-squares design for NP parameters: its tuning, the forgetting factor at
 *        its period, the estimate it starts from, its box, and whether and why it failed
 *
 * @tparam NP Parameters
 * @tparam T  Scalar type: real from design::rls, complex through `.as<std::complex<…>>()` for a
 *            complex regression (whose runtime projects nothing)
 */
template<size_t NP, typename T = double>
struct [[nodiscard]] RLSResult {
    using scalar_type = scalar_type_t<T>; ///< The real scalar of T

    RLSGains<scalar_type>      gains{};                                 ///< The memory τ and the prior p₀
    scalar_type                lambda{scalar_type{1}};                  ///< λ = e^{−Ts/τ}, the weight each update gives the past (1: never forgets)
    scalar_type                Ts{0};                                   ///< The period between updates [s]
    ColVec<NP, T>              theta0{};                                ///< θ₀, the estimate the runtime starts from (InitialEstimate, projected into limits; 0 without one)
    RLSLimits<NP, scalar_type> limits{};                                ///< The box θ is projected into (ParameterLimits; unbounded without one)
    bool                       success{false};                          ///< status == DesignStatus::ok
    DesignStatus               status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief The same design in another scalar; refused with invalid_parameter when its tuning does
     *        not run in it (rls_tuning_valid: NP·p₀/λ past a narrower scalar's range)
     */
    template<typename U>
    [[nodiscard]] constexpr RLSResult<NP, damp::remove_const_t<U>> as() const {
        static_assert(detail::member_count<RLSResult> == 7, "RLSResult: a member added here needs a line in as<U>()");
        using out_t = damp::remove_const_t<U>;
        using out_scalar = scalar_type_t<out_t>;
        RLSResult<NP, out_t> out{
            .gains = gains.template as<out_scalar>(),
            .lambda = static_cast<out_scalar>(lambda),
            .Ts = static_cast<out_scalar>(Ts),
            .theta0 = theta0.template as<out_t>(),
            .limits = limits.template as<out_scalar>(),
        };
        const bool runs = !success || detail::rls_tuning_valid(out.gains, out.Ts, NP);
        return detail::set_status(out, runs ? status : DesignStatus::invalid_parameter);
    }
};

namespace detail {

/** @brief The box of the ParameterLimits among @p opts on NP parameters, in T (none: unbounded). */
template<size_t NP, typename T, typename... Opts>
[[nodiscard]] constexpr Bounds<NP, T> parameter_box_of(const Opts&... opts) {
    using Given = option_t<kind::ParameterLimits, ParameterLimits<NP, T>, Opts...>;
    if constexpr (Given::parameters != NP) {
        static_assert(Given::parameters == NP, "ParameterLimits bounds each parameter: one entry per parameter in each end given, .upper = {a, b} for two.");
        return Bounds<NP, T>{};
    } else {
        const auto o = option<kind::ParameterLimits>(ParameterLimits<NP, T>{}, opts...);
        return box_of<T>(o.lower, o.upper);
    }
}

/** @brief θ₀ of the InitialEstimate among @p opts on NP parameters, in T (none: 0). */
template<size_t NP, typename T, typename... Opts>
[[nodiscard]] constexpr ColVec<NP, T> initial_estimate_of(const Opts&... opts) {
    using Given = option_t<kind::InitialEstimate, InitialEstimate<NP, T>, Opts...>;
    ColVec<NP, T> theta0{};
    if constexpr (Given::parameters != NP) {
        static_assert(Given::parameters == NP, "InitialEstimate gives each parameter its starting value: one entry per parameter, InitialEstimate{{a, b}} for two.");
    } else {
        const auto o = option<kind::InitialEstimate>(InitialEstimate<NP, T>{}, opts...);
        for (size_t i = 0; i < NP; ++i) {
            theta0(i) = static_cast<T>(o.values[i]);
        }
    }
    return theta0;
}

/**
 * @brief design::rls without its option check, for the designs that forward to it
 *        (design::first_order_plant_estimator), which check their own options first
 */
template<size_t NP, typename T, typename... Opts>
[[nodiscard]] constexpr RLSResult<NP, T> rls_design(const RLSGains<T>& gains, T Ts, const Opts&... opts) {
    using Result = RLSResult<NP, T>;
    if (!damp::finite_positive(Ts)) {
        return refused<Result>(DesignStatus::invalid_sample_time);
    }
    const Bounds<NP, T> box = parameter_box_of<NP, T>(opts...);
    const ColVec<NP, T> theta0 = initial_estimate_of<NP, T>(opts...);
    if (!rls_tuning_valid(gains, Ts, NP) || !box.valid() || !mat::all_of(theta0, [](T v) { return damp::isfinite(v); })) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{
        .gains = gains,
        .lambda = forgetting_factor(gains.memory, Ts),
        .Ts = Ts,
        .theta0 = box.saturate(theta0),
        .limits = {box},
    };
    return set_status(out, DesignStatus::ok);
}

} // namespace detail

/**
 * @brief Designs a recursive least-squares estimator of NP parameters, updated every Ts.
 *
 * Recursive least squares for a linear-in-parameters regression @f$ y = \phi^\top \theta + e @f$
 * with NP parameters, one update per sample; NP = 1 is the scalar case (a ColVec<1, T> regressor
 * converts from T). Forgetting is a memory in seconds, τ: each update weighs the past by
 * @f$ \lambda = e^{-T_s/\tau} @f$, so the same τ means the same memory at any sample rate, and τ
 * left out (unbounded) never forgets, λ = 1. The result runs on RLS, `RLS<NP, float> rls{res}`,
 * one update(φ, y) per sample; a complex regression, y = φᴴθ, runs on a real design converted,
 * `RLS<NP, damp::complex<float>> rls{res}`, which projects nothing.
 *
 * The design computes λ from the memory and checks the tuning. The estimate starts from the
 * InitialEstimate (0 without one) with covariance p₀·I, and after each update is projected into
 * the ParameterLimits (unbounded without one).
 *
 * Persistent excitation (PE) is the caller's responsibility: without rich φ the covariance stays
 * large and valid() alone is not a confidence claim. Pair with FirstOrderPlantEstimator::confidence
 * or an external PE gate before acting on θ.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kRls = design::rls<2>({.memory = 0.5, .p0 = 1e4}, kTs, design::InitialEstimate{{2.0, 0.1}});
 * static constinit RLS<2, float> rls{kRls}; // a failed design does not compile
 * // each sample: rls.update(phi, y);
 * @endcode
 *
 * @tparam NP Parameters (≥ 1)
 * @param gains The tuning: the memory and the prior covariance.
 * @param Ts The period between updates, finite and positive [s]
 * @param opts The options, in any order, at most one of each kind, one entry per parameter.
 * @return The design, an @ref RLSResult, with λ, θ₀, the box and the status.
 *
 * @par Options
 * - `ParameterLimits`: the box θ is projected into after each update, and the estimate it starts
 *   from with it. A complex RLS projects nothing and has no limits().
 * - `InitialEstimate`: θ₀, the estimate it starts from and the one reset() returns to. A prior from
 *   a nameplate starts the estimate near the answer, and p₀ says how far the data may move it. It
 *   is projected into the ParameterLimits.
 *
 * @par Errors
 * - `invalid_sample_time`: a Ts that is not finite and positive.
 * - `invalid_parameter`: a τ or p₀ that is not finite and positive, a τ so short that λ underflows
 *   (to 0 or the subnormals) or NP·p₀/λ overflows, a ParameterLimits that is not a box (an end NaN
 *   or ±Inf, or a lower end above its upper one), or an InitialEstimate entry that is not finite.
 *
 * @par Algorithm
 * Each update takes the gain k, moves the estimate by k times the residual, projects it into the
 * box, and updates P, kept symmetric:
 * @f[
 *   k = \frac{P\phi}{\lambda + \phi^\top P \phi}, \qquad
 *   \theta \leftarrow \theta + k\,(y - \phi^\top \theta), \qquad
 *   P \leftarrow \frac{P - k \phi^\top P}{\lambda} .
 * @f]
 * Forgetting divides P by λ
 * every sample, so without persistent excitation P would grow without bound (estimator windup):
 * the covariance is capped at its prior, tr P ≤ NP·p₀, by uniform rescaling (the bounded-trace
 * algorithm).
 *
 * @note Compare with MATLAB®'s recursiveLS(NP, θ₀, 'ForgettingFactor', λ,
 *       'InitialParameterCovariance', p₀): its λ is per sample, this λ = e^{−Ts/τ}.
 * @see "System Identification: Theory for the User" (Ljung, 1999), §11.2
 */
template<size_t NP, typename T, typename... Opts>
    requires damp::floating_point<T>
[[nodiscard]] constexpr RLSResult<NP, T> rls(const RLSGains<T>& gains, T Ts, const Opts&... opts) {
    static_assert(NP >= 1, "design::rls<NP> estimates at least one parameter.");
    detail::rls_options::check<Opts...>();
    if constexpr (NP >= 1) {
        return detail::rls_design<NP>(gains, Ts, opts...);
    } else {
        return detail::refused<RLSResult<NP, T>>(DesignStatus::invalid_parameter); // refused above: one error, not the empty box's too
    }
}

} // namespace design

namespace detail {

/** @brief Real part of a real or complex scalar. */
template<typename T>
[[nodiscard]] constexpr scalar_type_t<T> real_part(const T& x) {
    if constexpr (is_complex_v<T>) {
        return x.real();
    } else {
        return x;
    }
}

/** @brief Whether a real or complex scalar is finite, read from its bits. */
template<typename T>
[[nodiscard]] constexpr bool finite_scalar(const T& x) {
    if constexpr (is_complex_v<T>) {
        return damp::isfinite(x.real()) && damp::isfinite(x.imag());
    } else {
        return damp::isfinite(x);
    }
}

} // namespace detail

/**
 * @brief An RLS runtime's state: the estimate, its covariance, and the last update's prediction,
 *        residual and gain
 */
template<size_t NP, typename T = float>
struct RLSState {
    ColVec<NP, T>     theta{};                                   ///< Estimate θ
    Matrix<NP, NP, T> covariance{Matrix<NP, NP, T>::identity()}; ///< P
    T                 predicted_output{};                        ///< φᵀθ before the last update
    T                 residual{};                                ///< y − φᵀθ of the last update
    ColVec<NP, T>     gain{};                                    ///< The last update's gain
    bool              initialized{false};                        ///< An update has run since construction or reset
};

namespace detail {

/** @brief An RLS's gains, limits and θ₀: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<size_t NP, typename T, bool Limited = true, bool Checked = false>
struct RLSGainSet {
    using scalar = scalar_type_t<T>;         ///< The real scalar of T
    static constexpr bool limited = Limited; ///< The box on θ is held
    static constexpr bool checked = Checked; ///< A `constexpr` design's, checked where its Law is declared: valid() is true

    design::RLSGains<scalar>                                  gains{};               ///< The memory τ and prior p₀
    scalar                                                    lambda{scalar{1}};     ///< λ = e^{−Ts/τ}
    scalar                                                    inv_lambda{scalar{1}}; ///< 1/λ, which each update scales P by
    scalar                                                    Ts{0};                 ///< [s] The design's period, for set_gains
    [[no_unique_address]] estimate_box_t<NP, scalar, Limited> limits{};              ///< The box θ is projected into: none where a `constexpr` design has no ParameterLimits
    ColVec<NP, T>                                             theta0{};              ///< The design's θ₀, for reset()
};

/** @brief The gain set of an RLS's design @p r, with the box @p Limited holds. */
template<bool Limited = true, bool Checked = false, size_t NP, typename T>
[[nodiscard]] constexpr RLSGainSet<NP, T, Limited, Checked> rls_gain_set(const design::RLSResult<NP, T>& r) {
    RLSGainSet<NP, T, Limited, Checked> set{.gains = r.gains, .lambda = r.lambda, .inv_lambda = inverse_forgetting_factor(r.lambda), .Ts = r.Ts, .theta0 = r.theta0};
    static_cast<void>(take_estimate_box(set.limits, r.limits.parameters)); // a design's box is one
    return set;
}

} // namespace detail

/**
 * @ingroup estimators
 * @brief Recursive least-squares runtime (NP parameters), from design::rls
 *
 * One update per sample, update(φ, y). A failed design does not compile when constant-evaluated,
 * the error naming its status; at run time valid() is false and every update is refused.
 *
 * | Member | What it is |
 * | --- | --- |
 * | update(φ, y) | one sample: refused, nothing changed, on a failed design, a regressor or reading that is not finite, or λ + φᵀPφ degenerate (last_status() says so) |
 * | output(φ) | the model's output φᵀθ, a query |
 * | gains(), set_gains(g) | the memory τ and prior p₀ in force (design::RLSGains): λ recomputed at the design's Ts |
 * | limits(), set_limits(lim) | the box θ is projected into (design::RLSLimits), on a real scalar |
 * | reset(), reset(θ₀) | back to the design's θ₀, or another, and P = p₀·I |
 *
 * A complex regression, y = φᴴθ, runs on a real design converted:
 * `RLS<NP, damp::complex<float>> rls{res};`, which projects nothing and has no limits().
 *
 * @tparam NP Parameters
 * @tparam T  Scalar type (float, double, or a complex one, which projects nothing)
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a `constexpr`
 *               design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<size_t NP, typename T = float, typename Gains = void>
class RLS {
    using Store = detail::gain_store_t<Gains, detail::RLSGainSet<NP, T>>; ///< The gains', the limits' and θ₀'s storage
    static constexpr bool kHeld = !Store::constant;                       ///< They are members: set_gains and set_limits change them

public:
    using scalar_type = scalar_type_t<T>; ///< The real scalar of T

    /** @brief An estimator with no design to run: not valid() until it is assigned one. */
    constexpr RLS() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr RLS(const design::RLSResult<NP, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : RLS(result.template as<T>()) {}

    /** @brief From its design. */
    constexpr RLS(const design::RLSResult<NP, T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : state_{.theta = design.theta0, .covariance = prior_covariance(design.gains.p0)},
          valid_(detail::design_runs(design.success, design.status, detail::rls_tuning_valid(design.gains, design.Ts, NP))) {
        if constexpr (kHeld) {
            k_.set = detail::rls_gain_set<Store::Set::limited, Store::Set::checked>(design);
        }
    }

    /**
     * @brief Update the estimate with one sample y = φᵀθ + noise
     *
     * Refused (last_status()), θ and P left as they were, if the design failed, the regressor or
     * the reading is not finite, or λ + φᵀPφ is degenerate (P has lost positive
     * semi-definiteness). A zero regressor is a valid sample that carries no information: θ is
     * unchanged. Taken is not a PE claim.
     */
    constexpr void update(const ColVec<NP, T>& phi, T y) {
        if (!valid_) {
            record(false);
            return;
        }

        const ColVec<NP, T> p_phi = state_.covariance * phi;
        const T             denom = static_cast<T>(k_->lambda) + dot(phi, p_phi);
        // denom ≥ λ > 0 while P ≥ 0 and φ is finite; otherwise skip without poisoning P or θ.
        if (!damp::finite_positive(detail::real_part(denom))) {
            record(false);
            return;
        }
        const bool finite = detail::correct_estimate(state_.theta, [this, &phi, &p_phi, y, denom](ColVec<NP, T>& theta) { // the residual and the step read one stored θ
            const T predicted = dot(phi, theta);
            const T residual = y - predicted;
            if (!detail::finite_scalar(residual)) {
                return false; // a reading that is not finite
            }
            state_.gain = p_phi * (T{1} / denom);
            state_.predicted_output = predicted;
            state_.residual = residual;
            theta += state_.gain * residual;
            theta = projected(theta);
            return true;
        });
        if (!finite) {
            record(false);
            return;
        }

        downdate_covariance(p_phi);
        state_.initialized = true;
        record(true);
    }

    /** @brief The model's output φᵀθ for the regressor @p phi: a query, which changes nothing (no time update). */
    [[nodiscard]] constexpr T output(const ColVec<NP, T>& phi) const {
        return dot(phi, state_.theta);
    }

    /** @brief Restart from the design's θ₀ and the prior covariance p₀·I. */
    constexpr void reset() { reset(k_->theta0); }

    /** @brief Restart from @p theta0, projected into the box, and the prior covariance p₀·I. */
    constexpr void reset(const ColVec<NP, T>& theta0) {
        state_ = RLSState<NP, T>{.theta = projected(theta0), .covariance = prior_covariance(k_->gains.p0)};
        last_status_ = UpdateStatus::ok;
    }

    /** @brief The memory τ and prior p₀ in force. */
    [[nodiscard]] constexpr design::RLSGains<scalar_type> gains() const { return k_->gains; }

    /**
     * @brief Retune the memory τ and the prior p₀: λ = e^{−Ts/τ} at the design's Ts
     *
     * θ and P are kept; the new p₀ caps tr P from the next update and is the prior of the next
     * reset. Refused (false, nothing changed) on an estimator that is not valid() and for a τ or
     * p₀ design::rls would refuse.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::RLSGains<scalar_type>& g)
        requires kHeld
    {
        if (!valid_ || !detail::rls_tuning_valid(g, k_->Ts, NP)) {
            return false;
        }
        k_.set.gains = g;
        k_.set.lambda = detail::forgetting_factor(g.memory, k_->Ts);
        k_.set.inv_lambda = detail::inverse_forgetting_factor(k_->lambda);
        return true;
    }

    /**
     * @brief Install another design, in any scalar: the memory τ, the prior p₀ and the θ₀ that reset() returns to
     *
     * θ, P and the box stay. It starts a runtime that is not valid(), as one built from the design.
     * @return false, nothing changed, for a failed design, one for another sample_time(), or one this scalar cannot hold
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::RLSResult<NP, U>& result) {
        const auto design = result.template as<T>();
        if (!detail::install_redesign(*this, design)) {
            return false;
        }
        k_.set.theta0 = design.theta0;
        return true;
    }

    /** @brief The box θ is projected into. */
    [[nodiscard]] constexpr design::RLSLimits<NP, scalar_type> limits() const
        requires(!is_complex_v<T>)
    {
        return {.parameters = detail::estimate_box<NP, scalar_type>(k_->limits)};
    }

    /**
     * @brief Move the box θ is projected into, from the next update (θ is not moved now)
     * @return false, nothing changed, for a box that is not one (an end NaN or ±Inf, or a lower
     *         end above its upper one)
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::RLSLimits<NP, scalar_type>& lim)
        requires(!is_complex_v<T> && kHeld)
    {
        return detail::take_estimate_box(k_.set.limits, lim.parameters);
    }

    /** @brief λ, the weight each update gives the past (1: never forgets). */
    [[nodiscard]] constexpr scalar_type forgetting_factor() const { return k_->lambda; }
    /** @brief [s] The period between updates the design was made for. */
    [[nodiscard]] constexpr scalar_type sample_time() const { return k_->Ts; }
    /** @brief θ, P and the last update's gain and residual. */
    [[nodiscard]] constexpr const auto& state() const { return state_; }
    /** @brief False when it was built from a failed design (or default-constructed). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /** @brief What the last update did: taken, or refused (θ and P unchanged). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

private:
    [[nodiscard]] static constexpr Matrix<NP, NP, T> prior_covariance(scalar_type p0) {
        return Matrix<NP, NP, T>::identity() * static_cast<T>(p0);
    }

    /**
     * @brief P ← s·(P − k pᴴ), p = P φ and k the gain: one rank-one update, its lower triangle
     *        computed and mirrored, so P is exactly symmetric (Hermitian) with no product of matrices
     *
     * s is 1/λ, or less where that would let P grow past its prior, tr P ≤ NP·p₀ (the bounded
     * trace: forgetting without excitation must not wind P up).
     */
    constexpr void downdate_covariance(const ColVec<NP, T>& p_phi) {
        Matrix<NP, NP, T>&   P = state_.covariance;
        const ColVec<NP, T>& k = state_.gain;
        ColVec<NP, T>        diagonal{detail::unfilled};
        scalar_type          tr{0};
        for (size_t i = 0; i < NP; ++i) {
            diagonal(i) = static_cast<T>(detail::real_part(P(i, i) - (k(i) * damp::conj(p_phi(i)))));
            tr += detail::real_part(diagonal(i));
        }
        const scalar_type tr_max = static_cast<scalar_type>(NP) * k_->gains.p0;
        const T           s = static_cast<T>(((tr * k_->inv_lambda) > tr_max) ? (tr_max / tr) : k_->inv_lambda); // 1/λ, formed where λ was set
        for (size_t i = 0; i < NP; ++i) {
            P(i, i) = s * diagonal(i);
            for (size_t j = 0; j < i; ++j) {
                const T v = s * (P(i, j) - (k(i) * damp::conj(p_phi(j))));
                P(i, j) = v;
                P(j, i) = damp::conj(v);
            }
        }
    }

    /** @brief @p theta projected into the box (a complex estimate is not). */
    [[nodiscard]] constexpr ColVec<NP, T> projected(const ColVec<NP, T>& theta) const {
        if constexpr (is_complex_v<T>) {
            return theta;
        } else {
            return detail::clamp_estimate(k_->limits, theta);
        }
    }

    /** @brief Keep an update's outcome for last_status(). */
    constexpr void record(bool taken) { last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused; }

    [[no_unique_address]] Store                                 k_{};                           ///< τ, p₀, λ and 1/λ, the design's period, the box on θ and θ₀: members, or no storage on a `constexpr` design's Law<kRes, T>
    RLSState<NP, T>                                             state_{};                       ///< θ, P and the last update's
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};                  ///< Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable
    UpdateStatus                                                last_status_{UpdateStatus::ok}; ///< What the last update did
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NP, typename T>
RLS(const design::RLSResult<NP, T>&) -> RLS<NP, T>;

namespace detail {

/** @brief design::rls's deploys as RLS: a box on θ the design leaves out (a ParameterLimits) is no clamp; ::Tunable's set_gains retunes the memory and the prior's cap, θ and P kept. */
template<size_t NP, typename U>
struct law_family<design::RLSResult<NP, U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = RLS<NP, T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = RLSGainSet<NP, T, bounds_anything(Res.limits.parameters), true>;
        const auto d = Res.template as<T>();
        return d.success ? damp::optional<Set>{rls_gain_set<Set::limited, true>(d)} : damp::nullopt;
    }
};

} // namespace detail

} // namespace damp
