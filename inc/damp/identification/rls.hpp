// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file rls.hpp
 * @brief Identifies the parameters of a linear regression online by recursive least squares (RLS):
 *        design::rls and its RLS runtime.
 *
 * RLS for a linear-in-parameters regression @f$ y = \phi^\top \theta + e @f$ with NP parameters,
 * one update per sample; NP = 1 is the scalar case (a ColVec<1, T> regressor converts from T).
 *
 * Forgetting is a memory in seconds, τ: each update weights the past by
 * @f$ \lambda = e^{-T_s/\tau} @f$, so the same τ means the same memory at any sample rate, and
 * τ left out (unbounded) never forgets, λ = 1. Forgetting divides P by λ every sample, so without
 * persistent excitation P would grow without bound (estimator windup): the covariance is capped at
 * its prior, tr P ≤ NP·p₀, by uniform rescaling (the bounded-trace algorithm).
 *
 * Persistent excitation (PE) is the caller's responsibility: without rich @f$\phi@f$ the
 * covariance stays large and @c valid() alone is not a confidence claim. Read tr P from
 * `state().covariance`, or gate the estimate with an `AdaptationGate`, before acting on `theta`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kRls = design::rls<2>(
 *     {.memory = 0.5, .p0 = 1e4}, kTs, design::ParameterLimits{.lower = {0.0, -1.0}, .upper = {10.0, 1.0}});
 *
 * static constinit RLS<2, float> rls{kRls}; // a failed design does not compile
 * // each sample: rls.update(phi, y);
 * @endcode
 *
 * @note Compare with MATLAB®'s recursiveLS / dsp.RLSFilter (forgetting form), whose forgetting
 *       factor is this λ, per sample.
 * @see "System Identification: Theory for the User" (Ljung, 1999), §11.2
 * @see parameter_estimation.hpp for a first-order plant's K and τ, and AdaptationGate
 */

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp" // limit_box
#include "damp/design/detail/field.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/estimate_box.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export
#include "damp/law.hpp"                      // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/** @brief The limits of a recursive least-squares estimator as it holds them: the box θ is projected into, unbounded by default. */
template<size_t NP, typename T = double>
struct RLSLimits {
    Bounds<NP, T> parameters{}; ///< Projection box applied to θ after each update (from ParameterLimits; unbounded by default)

    /** @brief Whether the limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return parameters.valid(); }

    /** @brief Returns the limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr RLSLimits<NP, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::RLSLimits;

} // namespace detail

/**
 * @struct RLSGains
 * @brief Specifies a recursive least-squares estimator's memory time constant τ and initial
 *        covariance scale p₀.
 *
 * Passed to `design::rls<NP>` (`design::rls<2>({.memory = 0.5, .p0 = 1e4}, Ts)`), stored in
 * `RLSResult::gains`, and retuned at run time via `RLS::gains()` and `set_gains()`.
 *
 * @tparam T Scalar type (deduced from memory when the type is named)
 */
template<typename T = double>
struct RLSGains {
    T                        memory{damp::numeric_limits<T>::max()}; ///< Memory time constant τ [s], > 0: each update weights the past by λ = exp(−Ts/τ) (default max(): no forgetting, λ = 1)
    damp::type_identity_t<T> p0{T{1}};                               ///< Initial covariance scale in P₀ = p₀·I, > 0 (large = weak prior; default 1); also sets the covariance trace cap tr(P)/NP ≤ p₀

    /** @brief Returns the same gains in another scalar: an unbounded memory stays unbounded. */
    template<typename U>
    [[nodiscard]] constexpr RLSGains<U> as() const {
        static_assert(detail::member_count<RLSGains> == 2, "RLSGains: a member added here needs a line in as<U>()");
        const auto memory_u = damp::as<U>(Bounds<1, T>{.lower = ColVec<1, T>{T{0}}, .upper = ColVec<1, T>{memory}}).upper(0); // Bounds::as reads max()/4 and above as unbounded
        return RLSGains<U>{memory_u, static_cast<U>(p0)};
    }
};

/**
 * @struct ParameterLimits
 * @brief Keeps an estimator's parameters θ inside bounds, one pair per parameter, after each update.
 *
 * Use it for a bound the physics gives, such as a positive mass or a pole inside the unit circle.
 * An estimate from poorly excited data may not respect such a bound on its own. Write each end as
 * a number for one parameter, or as a flat brace list with one entry per parameter, as in `ActuatorLimits`:
 * `ParameterLimits{.lower = {0.0, -1.0}, .upper = {10.0, 1.0}}`. An end you leave out is unbounded,
 * and without this option `θ` is unbounded. The initial estimate `θ₀` is projected into the same
 * box. The runtime reads the box with `parameter_limits()` and moves it with
 * `set_limits()`. A number of entries other than `NP` does not compile. An end that is
 * NaN or ±Inf, or a lower end above its upper one, fails the design with
 * `DesignStatus::invalid_parameter`.
 */
template<size_t NP = 1, typename T = double>
struct ParameterLimits {
    static constexpr size_t parameters = NP;   ///< Number of bounded parameters
    using option_kind = kind::ParameterLimits; ///< Design option kind

    [[no_unique_address]] detail::NamedEnds named{}; ///< Refuses an end without its name; nothing to set

    // detail::end_left_out reads an end left out as unbounded.
    detail::EndField<NP, T> lower = detail::no_end<NP, T>(damp::numeric_limits<T>::max());  ///< Lower bound per parameter [units of θ]; unbounded if omitted
    detail::EndField<NP, T> upper = detail::no_end<NP, T>(-damp::numeric_limits<T>::max()); ///< Upper bound per parameter [units of θ]; unbounded if omitted
};

// From the ends, each a braced list, a number for one entry, or `{}` for zeros (detail/field.hpp): the
// count, and the scalar both ends convert to.
template<size_t N, typename SL = double, detail::LimitEnd<N> U = detail::NotGiven>
ParameterLimits(const SL (&)[N], U = {}) -> ParameterLimits<N, detail::end_scalar_t<SL, U>>;
template<size_t N, detail::LimitEnd<N> L = detail::NotGiven, typename SU = double>
ParameterLimits(L, const SU (&)[N]) -> ParameterLimits<N, detail::end_scalar_t<SU, L>>;
template<size_t N, typename SL = double, typename SU = SL>
ParameterLimits(const SL (&)[N], const SU (&)[N]) -> ParameterLimits<N, damp::common_type_t<SL, SU>>;
template<detail::FieldNumber L, detail::LimitEnd<1> U = detail::NotGiven>
ParameterLimits(L, U = {}) -> ParameterLimits<1, detail::end_scalar_t<detail::field_scalar_t<L>, U>>;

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
 * @brief Holds a recursive least squares design for NP parameters: its tuning, the forgetting factor
 *        at its period, the estimate it starts from, its box, and whether and why it failed.
 *
 * @tparam NP Parameters
 * @tparam T  Scalar type: real from design::rls, complex through `.as<std::complex<…>>()` for a
 *            complex regression (whose runtime projects nothing)
 */
template<size_t NP, typename T = double>
struct [[nodiscard]] RLSResult {
    using scalar_type = scalar_type_t<T>; ///< The real scalar of T

    RLSGains<scalar_type>              gains{};                                 ///< Memory time constant τ and initial covariance scale p₀
    scalar_type                        lambda{scalar_type{1}};                  ///< Per-sample forgetting factor λ = exp(−Ts/τ) (1 means no forgetting)
    scalar_type                        Ts{0};                                   ///< Update sample period [s]
    ColVec<NP, T>                      theta0{};                                ///< Initial parameter estimate θ₀ (from InitialEstimate, projected into limits; 0 if omitted)
    detail::RLSLimits<NP, scalar_type> limits{};                                ///< Parameter projection box (from ParameterLimits; unbounded if omitted)
    bool                               success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus                       status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Returns the same design in another scalar; refused with invalid_parameter when its tuning does
     *        not run in it (rls_tuning_valid: NP·p₀/λ past a narrower scalar's range)
     */
    template<typename U>
    constexpr RLSResult<NP, damp::remove_const_t<U>> as() const {
        static_assert(detail::member_count<RLSResult> == 7, "RLSResult: a member added here needs a line in as<U>()");
        using out_t = damp::remove_const_t<U>;
        using out_scalar = scalar_type_t<out_t>;
        RLSResult<NP, out_t> out{
            .gains = damp::as<out_scalar>(gains),
            .lambda = static_cast<out_scalar>(lambda),
            .Ts = static_cast<out_scalar>(Ts),
            .theta0 = damp::as<out_t>(theta0),
            .limits = damp::as<out_scalar>(limits),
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
        static_assert(Given::parameters == NP, "ParameterLimits bounds each parameter: one entry per parameter in each end given, .upper = {a, b} for two, a bare number for one alone.");
        return Bounds<NP, T>{};
    } else {
        const auto o = option<kind::ParameterLimits>(ParameterLimits<NP, T>{}, opts...);
        return limit_box<NP, T>(o.lower, o.upper);
    }
}

/** @brief θ₀ of the InitialEstimate among @p opts on NP parameters, in T (none: 0). */
template<size_t NP, typename T, typename... Opts>
constexpr ColVec<NP, T> initial_estimate_of(const Opts&... opts) {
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
constexpr RLSResult<NP, T> rls_design(const RLSGains<T>& gains, T Ts, const Opts&... opts) {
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
 * @brief Designs a recursive least squares estimator for NP parameters, updated every Ts.
 *
 * Designs a recursive least squares (RLS) estimator for a linear-in-parameters regression
 * @f$y = \phi^\top \theta + e@f$ with `NP` parameters. `NP = 1` is the scalar case, where a
 * `ColVec<1, T>` regressor converts from `T`. You give the forgetting as a memory time constant
 * @f$\tau@f$ in seconds, and each update weights the past by @f$\lambda = e^{-T_s/\tau}@f$. The same
 * @f$\tau@f$ is then the same memory at any sample rate. If you leave `memory` out,
 * @f$\lambda = 1@f$ and the estimator never forgets. Deploy the result as
 * `RLS<NP, float> rls{res}` or `Law<kRes, float>`, and call `update(phi, y)` once per sample. A
 * complex regression @f$y = \phi^{\mathsf{H}} \theta@f$ runs on a real design converted,
 * `RLS<NP, damp::complex<float>> rls{res}`, which does not project its estimate.
 *
 * The design computes λ from `memory` and checks the tuning at `Ts`. The estimate starts from the
 * `InitialEstimate` (0 if omitted) with covariance `p0 * I`, and each update projects it into the
 * `ParameterLimits` (unbounded if omitted).
 *
 * Persistent excitation (PE) is the caller's responsibility. Without a sufficiently rich regressor
 * `φ`, the covariance stays large, and `valid()` alone says nothing about the estimate's accuracy.
 * Read its trace from `state().covariance` before you act on `θ`: it falls from `NP * p0` as the
 * data excites the parameters. An `AdaptationGate` turns that into a decision.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kRls = design::rls<2>({.memory = 0.5, .p0 = 1e4}, kTs, design::InitialEstimate{{2.0, 0.1}});
 * static constinit RLS<2, float> rls{kRls}; // a failed design does not compile
 * // each sample: rls.update(phi, y);
 * @endcode
 *
 * @tparam NP Number of estimated parameters (≥ 1).
 * @param gains Memory time constant τ and initial covariance scale p₀.
 * @param Ts Update sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind (sized to NP).
 * @return Design result (@ref RLSResult) holding λ, θ₀, limits, and status.
 *
 * @par Options
 * - `ParameterLimits`: the box `θ` is projected into after each update. The initial `θ₀` is
 *   projected into it too. A complex `RLS` projects nothing and has no `parameter_limits()`.
 * - `InitialEstimate`: the estimate `θ₀` the runtime starts from and `reset()` returns to, projected
 *   into the `ParameterLimits`. Use it to start from nameplate values. `p0` then sets how far the
 *   data may move the estimate from them.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `memory` or `p0` is not finite and positive, `memory` is so short that
 *   `λ` underflows (to 0 or the subnormals) or `NP * p0 / λ` overflows, `ParameterLimits` is not a
 *   box (an end is NaN or ±Inf, or a lower end is above its upper one), or `InitialEstimate` has an
 *   entry that is not finite.
 *
 * @par Algorithm
 * Each update computes the gain `k`, moves `θ` by `k` times the residual, projects it into the box,
 * and updates the covariance `P`, which stays symmetric:
 * @f[
 *   k = \frac{P\phi}{\lambda + \phi^\top P \phi}, \qquad
 *   \theta \leftarrow \theta + k\,(y - \phi^\top \theta), \qquad
 *   P \leftarrow \frac{P - k \phi^\top P}{\lambda} .
 * @f]
 * Forgetting divides `P` by λ on every sample, so without persistent excitation `P` would grow
 * without bound (estimator windup). The update therefore caps the covariance at its prior,
 * tr P ≤ NP·p₀, by rescaling `P` uniformly (the bounded-trace algorithm).
 *
 * The runtime carries a square root `S` of the covariance, `P = S Sᵀ`, updated in Potter's form. At rest
 * the excited direction's variance falls orders of magnitude below the other's, more than a `float` `P`
 * resolves, and `P` updated itself would lose its sign there. `S Sᵀ` cannot.
 *
 * @note Compare with MATLAB®'s recursiveLS(NP, θ₀, 'ForgettingFactor', λ,
 *       'InitialParameterCovariance', p₀). Its λ is given per sample, where this one is computed
 *       from the memory, λ = exp(−Ts/τ).
 * @see "System Identification: Theory for the User" (Ljung, 1999), §11.2
 * @see "Factorization Methods for Discrete Sequential Estimation" (Bierman, 1977), §V (Potter's square root)
 */
template<size_t NP, typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr RLSResult<NP, T> rls(const RLSGains<T>& gains, T Ts, const Opts&... opts) {
    static_assert(NP >= 1, "design::rls<NP> estimates at least one parameter.");
    detail::rls_options::check<Opts...>();
    if constexpr (NP >= 1) {
        return detail::rls_design<NP>(gains, Ts, opts...);
    } else {
        return detail::refused<RLSResult<NP, T>>(DesignStatus::invalid_parameter); // refused above: one error, not the empty box's too
    }
}

/** @brief Refuses a call without `Ts`. */
template<size_t NP, typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto rls(const RLSGains<T>& gains, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return rls<NP>(gains, T{0}, opts...);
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
 * @brief Holds an RLS runtime's state: the estimate, its covariance, and the last update's
 *        prediction, residual, and gain.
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

/** @brief An RLS's gains, limits, and θ₀: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<size_t NP, typename T, EstimateParts Parts = EstimateParts::box, Checked C = Checked::at_run_time>
struct RLSGainSet {
    using scalar_type = scalar_type_t<T>;         ///< The real scalar of T
    static constexpr EstimateParts parts = Parts; ///< What it holds beyond its gains: the box on θ, or none
    static constexpr Checked       checked = C;   ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    design::RLSGains<scalar_type> gains{};                    ///< The memory τ and prior p₀
    scalar_type                   lambda{scalar_type{1}};     ///< λ = exp(−Ts/τ)
    scalar_type                   inv_lambda{scalar_type{1}}; ///< 1/λ, which each update scales P by
    scalar_type                   Ts{0};                      ///< [s] The design's period, for set_gains

    /** @brief The box θ is projected into: none where a `constexpr` design has no ParameterLimits. */
    [[no_unique_address]] estimate_box_t<NP, scalar_type, Parts> limits{};

    ColVec<NP, T> theta0{}; ///< The design's θ₀, for reset()
};

/** @brief The gain set of an RLS's design @p r, with the box where @p Parts holds it. */
template<EstimateParts Parts = EstimateParts::box, Checked C = Checked::at_run_time, size_t NP, typename T>
[[nodiscard]] constexpr RLSGainSet<NP, T, Parts, C> rls_gain_set(const design::RLSResult<NP, T>& r) {
    RLSGainSet<NP, T, Parts, C> set{.gains = r.gains, .lambda = r.lambda, .inv_lambda = inverse_forgetting_factor(r.lambda), .Ts = r.Ts, .theta0 = r.theta0};
    static_cast<void>(take_estimate_box(set.limits, r.limits.parameters)); // a design's box is one
    return set;
}

} // namespace detail

/**
 * @ingroup identification
 * @brief Runs a recursive least squares estimator, which fits a linear regression's NP parameters to one sample at a time.
 *
 * The regression is y = φᵀθ. Call `update(φ, y)` once per sample with the regressor φ and the reading
 * y, and read the estimate in `state().theta`. `last_status()` says whether the update was taken.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kRls = design::rls<2>({.memory = 0.5, .p0 = 1e4}, kTs);
 * static constinit RLS<2, float> rls{kRls};
 * // each sample: rls.update(ColVec{x1, x2}, y); theta = rls.state().theta;
 * @endcode
 *
 * `valid()` only says that the design ran. The estimate is as good as the data: a regressor that does not
 * excite every parameter leaves the covariance `state().covariance` large.
 *
 * A complex regression, y = φᴴθ, runs on a real design converted:
 * `RLS<NP, damp::complex<float>> rls{res};`, which projects nothing and has no `parameter_limits()`.
 *
 * | Member | What it is |
 * | --- | --- |
 * | update(φ, y) | one sample: refused, nothing changed, on a failed design, and for a φ or a y that is not finite |
 * | output(φ) | the model's output φᵀθ |
 * | state() | the estimate `.theta`, its covariance `.covariance` (P), and the last update's `.predicted_output` (φᵀθ before it), `.residual`, and `.gain` |
 * | gains(), set_gains(g), set_gains(res) | the memory τ and the prior p₀ in force (design::RLSGains); change them, or install another design |
 * | parameter_limits(), set_limits(opts...) | the limits θ is projected into, as the option `ParameterLimits`, on a real scalar; changes them at run time |
 * | forgetting_factor(), sample_time() | λ, the weight an update gives the past; the design's Ts [s] |
 * | valid(), last_status() | whether the design runs; whether the last update was taken or refused |
 * | reset(), reset(θ₀) | back to the design's θ₀, or to another, with P = p₀·I: false, nothing changed, for a θ₀ that is not finite |
 *
 * @tparam NP    Number of parameters
 * @tparam T     Scalar type: float, double, or a complex one, which projects nothing
 * @tparam Gains Where the gains live: void, the default, for members; `Law<kRes, T>` names the constants
 *               of a `constexpr` design here
 *
 * @see "System Identification: Theory for the User" (Ljung, 1999), §11.2
 */
template<size_t NP, typename T = float, typename Gains = void>
class RLS {
    using Store = detail::gain_store_t<Gains, detail::RLSGainSet<NP, T>>; ///< The gains', the limits', and θ₀'s storage
    static constexpr bool kHeld = !Store::constant;                       ///< They are members: set_gains and set_limits change them

public:
    using scalar_type = scalar_type_t<T>; ///< The real scalar of T

    /** @brief Constructs an estimator with no design to run: not valid() until it is assigned one. */
    constexpr RLS() = default;

    /** @brief Constructs the estimator from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr RLS(const design::RLSResult<NP, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : RLS(damp::as<T>(result)) {}

    /** @brief Constructs the estimator from its design: a failed one does not compile when constant-evaluated, and the error names its status. */
    constexpr RLS(const design::RLSResult<NP, T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : state_{.theta = result.theta0, .covariance = prior_root(result.gains.p0)},
          valid_(detail::design_runs(result.success, result.status, detail::rls_tuning_valid(result.gains, result.Ts, NP))) {
        if constexpr (kHeld) {
            k_.set = detail::rls_gain_set<Store::Set::parts, Store::Set::checked>(result);
        }
    }

    /**
     * @brief Updates the estimate with one sample of y = φᵀθ.
     *
     * Refused (last_status()), θ and P unchanged, when the design failed, when the regressor or the reading
     * is not finite, or when φᵀPφ overflows. A regressor of zeros is a valid sample without information: θ
     * stays. An update that is taken does not mean that the data excites every parameter.
     *
     * @param phi Regressor φ
     * @param y   Reading
     */
    constexpr void update(const ColVec<NP, T>& phi, T y) {
        if (!valid_) {
            record(false);
            return;
        }

        const Matrix<NP, NP, T>& S = state_.covariance;
        const ColVec<NP, T>      a(S.conjugate_transpose() * phi);                  // Sᵀφ
        const scalar_type        denom = k_->lambda + detail::real_part(dot(a, a)); // λ + φᵀPφ ≥ λ > 0 while φ is finite
        if (!damp::finite_positive(denom)) {
            record(false); // skipped without poisoning S or θ
            return;
        }
        const ColVec<NP, T> p_phi = S * a;                                                                                         // Pφ
        const bool          finite = detail::correct_estimate(state_.theta, [this, &phi, &p_phi, y, denom](ColVec<NP, T>& theta) { // the residual and the step read one stored θ
            const T predicted = dot(phi, theta);
            const T residual = y - predicted;
            if (!detail::finite_scalar(residual)) {
                return false; // a reading that is not finite
            }
            state_.gain = p_phi * static_cast<T>(scalar_type{1} / denom);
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

        downdate_root(a, p_phi, denom);
        state_.initialized = true;
        record(true);
    }

    /** @brief Returns the model's output φᵀθ for the regressor `phi`, and changes nothing. */
    [[nodiscard]] constexpr T output(const ColVec<NP, T>& phi) const {
        return dot(phi, state_.theta);
    }

    /** @brief Restarts from the design's θ₀ and the prior covariance p₀·I. */
    constexpr void reset() { restart(k_->theta0); }

    /**
     * @brief Restarts from @p theta0, projected into the box, and the prior covariance p₀·I.
     *
     * A later reset() returns to the design's θ₀, not to this one.
     *
     * @param theta0 The parameters to start from.
     * @return True when it was taken. False, with nothing changed, for an entry that is not finite, which the
     *         projection would otherwise turn into a limit.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NP, T>& theta0) {
        if (!mat::all_of(theta0, [](const T& v) { return detail::finite_scalar(v); })) {
            return false;
        }
        restart(theta0);
        return true;
    }

    /** @brief Returns the memory τ and prior p₀ in force. */
    [[nodiscard]] constexpr design::RLSGains<scalar_type> gains() const { return k_->gains; }

    /**
     * @brief Retunes the memory τ and the prior p₀, with λ = exp(−Ts/τ) at the design's Ts.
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
     * @brief Installs another design, in any scalar: the memory τ, the prior p₀, and the θ₀ that reset() returns to.
     *
     * θ, P, and the box stay. It starts a runtime that is not valid(), as one built from the design.
     * @return false, nothing changed, for a failed design, one for another sample_time(), or one this scalar cannot hold.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::RLSResult<NP, U>& result) {
        const auto design = damp::as<T>(result);
        if (!detail::install_redesign(*this, design)) {
            return false;
        }
        k_.set.theta0 = design.theta0;
        return true;
    }

    /** @brief Returns the limits that θ is projected into, in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::ParameterLimits<NP, scalar_type> parameter_limits() const
        requires(!is_complex_v<T>)
    {
        return detail::limit_option<design::ParameterLimits<NP, scalar_type>>(limits());
    }

    /**
     * @brief Changes the limits that θ is projected into, from the next update (θ is not moved now).
     *
     * It takes `ParameterLimits`, as the design does. An end left out is unbounded. To move one entry,
     * change it on what the getter returns: `auto lim = rls.parameter_limits(); lim.lower[0] = 0.1f;`. Refused
     * (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one. A limit
     * that the design of a `Law<kRes, T>::Tunable` left out does not compile, and `::Dense` takes it.
     *
     * @param opts The new limits
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(!is_complex_v<T> && kHeld && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::option_set<design::kind::ParameterLimits>>(*this, opts...);
    }

    /** @brief Returns λ, the weight each update gives the past (1: never forgets). */
    [[nodiscard]] constexpr scalar_type forgetting_factor() const { return k_->lambda; }
    /** @brief Returns the period between updates the design was made for [s]. */
    [[nodiscard]] constexpr scalar_type sample_time() const { return k_->Ts; }
    /** @brief Returns the estimate and its covariance, `.theta` and `.covariance`, and the last update's `.predicted_output`, `.residual`, and `.gain`. */
    [[nodiscard]] constexpr RLSState<NP, T> state() const {
        RLSState<NP, T> out = state_;
        out.covariance = state_.covariance * state_.covariance.conjugate_transpose(); // P = S·Sᵀ
        return out;
    }
    /** @brief Returns false when it was built from a failed design (or default-constructed). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /** @brief Returns what the last update did: taken, or refused (θ and P unchanged). */
    constexpr UpdateStatus last_status() const { return last_status_; }

private:
    // ---- the limits it holds ------------------------------------------------------------

    friend struct detail::Access; // set_limits, on the limits as stored

    /** @brief Whether the box is held: the runtime holds it; a `constexpr` design's Law and its ::Tunable only where the design gives it (set_limits). */
    template<typename Kind>
    static constexpr bool holds_limit = detail::box_size<decltype(Store::Set::limits)> > 0;

    /** @brief Returns the limits as the estimator stores them (detail::Access). */
    [[nodiscard]] constexpr detail::RLSLimits<NP, scalar_type> limits() const { return {.parameters = detail::estimate_box<NP, scalar_type>(k_->limits)}; }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const detail::RLSLimits<NP, scalar_type>& lim)
        requires kHeld
    {
        return detail::take_estimate_box(k_.set.limits, lim.parameters);
    }

    // ---- the tick helpers ---------------------------------------------------------------

    /** @brief The root √p₀·I of the prior covariance that the estimate starts from. */
    static constexpr Matrix<NP, NP, T> prior_root(scalar_type p0) {
        return Matrix<NP, NP, T>::identity() * static_cast<T>(damp::sqrt(p0));
    }

    /**
     * @brief S ← √s·(S − β·(S a) aᴴ), a = Sᴴφ and S a = P φ: Potter's square root of
     *        P ← s·(P − P φ φᴴ P/denom), with β = 1/(denom + √(λ·denom)) and denom = λ + aᴴa
     *
     * P = S Sᴴ has no negative direction whatever the rounding. s is 1/λ, or less where that would let P
     * grow past its prior, tr P = ‖S‖² ≤ NP·p₀ (the bounded trace: forgetting without excitation must not
     * wind P up).
     */
    constexpr void downdate_root(const ColVec<NP, T>& a, const ColVec<NP, T>& p_phi, scalar_type denom) {
        Matrix<NP, NP, T>&  S = state_.covariance;
        const ColVec<NP, T> step = p_phi * static_cast<T>(scalar_type{1} / (denom + damp::sqrt(k_->lambda * denom)));
        scalar_type         tr{0};
        for (size_t i = 0; i < NP; ++i) {
            for (size_t j = 0; j < NP; ++j) {
                S(i, j) = S(i, j) - (step(i) * damp::conj(a(j)));
                tr += detail::real_part(T(S(i, j) * damp::conj(S(i, j))));
            }
        }
        const scalar_type tr_max = static_cast<scalar_type>(NP) * k_->gains.p0;
        S *= static_cast<T>(damp::sqrt(((tr * k_->inv_lambda) > tr_max) ? (tr_max / tr) : k_->inv_lambda)); // 1/λ, formed where λ was set
    }

    /** @brief θ at @p theta0, projected into the box, and P at the prior. */
    constexpr void restart(const ColVec<NP, T>& theta0) {
        state_ = RLSState<NP, T>{.theta = projected(theta0), .covariance = prior_root(k_->gains.p0)};
        last_status_ = UpdateStatus::ok;
    }

    /** @brief @p theta projected into the box (a complex estimate is not). */
    constexpr ColVec<NP, T> projected(const ColVec<NP, T>& theta) const {
        if constexpr (is_complex_v<T>) {
            return theta;
        } else {
            return detail::clamp_estimate(k_->limits, theta);
        }
    }

    /** @brief Keep an update's outcome for last_status(). */
    constexpr void record(bool taken) { last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused; }

    /** @brief τ, p₀, λ, and 1/λ, the design's period, the box on θ, and θ₀: members, or no storage on a `constexpr` design's Law<kRes, T>. */
    [[no_unique_address]] Store k_{};

    RLSState<NP, T> state_{}; ///< θ, the last update's, and in .covariance P's square root S, P = S·Sᵀ (state() forms P)

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

    UpdateStatus last_status_{UpdateStatus::ok}; ///< What the last update did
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
        using Set = RLSGainSet<NP, T, part_if(bounds_anything(Res.limits.parameters), EstimateParts::box), Checked::where_declared>;
        const auto d = damp::as<T>(Res);
        return d.success ? damp::optional<Set>{rls_gain_set<Set::parts, Checked::where_declared>(d)} : damp::nullopt;
    }
};

} // namespace detail

} // namespace damp
