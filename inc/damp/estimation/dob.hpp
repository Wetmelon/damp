// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file dob.hpp
 * @brief Disturbance observers: the innovation-driven DOB and the classical Pₙ⁻¹·Q DOB, each a
 *        design in design:: and its runtime
 *
 * Both take the design shape: `design::dob({.bandwidth, .leak_time}, Ts, opts...)` in normal units,
 * and `design::classical_dob<NQ>(plant, Ts, design::ClassicalDobSpec{.q_bandwidth}, opts...)` on the continuous nominal
 * plant (or `(sys, design::ClassicalDobSpec{.q_bandwidth}, opts...)` on a discrete one), each with a DisturbanceLimits that
 * the runtime reads and moves with limits() / set_limits().
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kDob = design::dob({.bandwidth = 50.0}, kTs);
 * static constinit DOB<float> dob{kDob.as<float>()}; // a failed design does not compile
 * // each tick: dob.update(y_model, y); u = dob.compensate(u_nominal);
 * @endcode
 */

#include "damp/backend.hpp" // damp::array
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/design/input_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zpk.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

/**
 * @struct DOBSpec
 * @brief A first-order disturbance observer's tuning, in normal units: design::dob's input, the
 *        result's gains, and what DOB::gains and set_gains read and take
 *
 * `design::dob({.bandwidth = 50.0, .leak_time = 2.0}, Ts)`. Each update is
 * d̂ ← (1 − leak)·d̂ + innovation_weight·ν, the innovation ν = y − ŷ the caller forms. When the caller's
 * prediction ŷ carries d̂, ν = d − d̂ and d̂ follows d as a first-order lag at the bandwidth,
 * the weight @f$1 - e^{-\omega_b T_s}@f$, its pole @f$e^{-\omega_b T_s}@f$ exact for a d held
 * over the period. The leak is a time constant, leak = 1 − e^{−Ts/τ}: with no innovation d̂ decays
 * as e^{−t/τ}.
 *
 * @tparam T Scalar type (deduced from bandwidth when the type is named)
 */
template<typename T = double>
struct DOBSpec {
    T                        bandwidth{};     ///< ω_b, the rate d̂ follows d at (finite, > 0) [rad/s]
    damp::type_identity_t<T> leak_time{T{0}}; ///< τ, the time constant d̂ decays with between innovations (0 or max(), the default 0: no leak, an integrator) [s]

    /** @brief The same tuning in another scalar: a leak time left unbounded stays unbounded. */
    template<typename U>
    [[nodiscard]] constexpr DOBSpec<U> as() const {
        const auto leak_u = Bounds<1, T>{.lower = ColVec<1, T>{T{0}}, .upper = ColVec<1, T>{leak_time}}.template as<U>().upper(0); // Bounds::as reads max()/4 and above as unbounded
        return DOBSpec<U>{static_cast<U>(bandwidth), leak_u};
    }
};

/**
 * @struct InnovationDeadband
 * @brief A deadband on a disturbance observer's innovation: one whose magnitude is below the
 *        threshold is taken as 0.
 *
 * Sensor noise and quantization then do not walk the estimate. Left out, there is no deadband.
 * The design refuses a threshold that is negative or not finite with invalid_parameter.
 */
template<typename T = double>
struct InnovationDeadband {
    using option_kind = kind::InnovationDeadband; ///< Its kind of design option
    T threshold{T{0}};                            ///< |ν| below this is taken as 0, ≥ 0 (default 0: none) [units of y]
};

/**
 * @brief The limits a disturbance observer takes at run time: the box it clamps d̂ into
 *
 * `auto l = dob.limits(); l.disturbance.upper(0) = …; dob.set_limits(l);`. A design's result holds
 * the box its runtime starts with in the same struct (DOBResult::limits, ClassicalDobResult::limits).
 */
template<typename T = double>
struct DOBLimits {
    Bounds<1, T> disturbance{}; ///< The box d̂ is clamped into after each update (DisturbanceLimits; unbounded by default)

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr DOBLimits<U> as() const {
        return {disturbance.template as<U>()};
    }
};

/**
 * @brief A first-order disturbance observer's design: its tuning, the per-sample innovation weight and leak it
 *        runs at Ts, its deadband and limits, and whether and why it failed
 */
template<typename T = double>
struct [[nodiscard]] DOBResult {
    DOBSpec<T>   gains{};                                 ///< The bandwidth ω_b and the leak time τ
    T            innovation_weight{};                     ///< 1 − e^{−ω_b·Ts}: the share of the innovation an update takes
    T            leak{};                                  ///< 1 − e^{−Ts/τ}: the share of d̂ an update forgets (0: an integrator)
    T            Ts{};                                    ///< The period between updates [s]
    T            deadband{};                              ///< InnovationDeadband::threshold (0: none)
    DOBLimits<T> limits{};                                ///< The box d̂ is clamped into (DisturbanceLimits; unbounded without one)
    T            steady_state_gain{};                     ///< innovation_weight/leak, d̂ per unit of a constant innovation not fed back; 0 for an integrator, which has none
    bool         success{false};                          ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr DOBResult<U> as() const {
        return DOBResult<U>{
            gains.template as<U>(),
            static_cast<U>(innovation_weight),
            static_cast<U>(leak),
            static_cast<U>(Ts),
            static_cast<U>(deadband),
            limits.template as<U>(),
            static_cast<U>(steady_state_gain),
            success,
            status,
        };
    }
};

} // namespace design

namespace detail {

/** @brief The leak time left unbounded: max()/4 and above, as Bounds reads an end, or 0. */
template<typename T>
[[nodiscard]] constexpr bool no_leak(T leak_time) {
    return leak_time == T{0} || leak_time >= damp::numeric_limits<T>::max() / T{4};
}

/**
 * @brief The per-sample innovation weight and leak of @p spec at @p Ts, each 1 − e^{−x} without the
 *        cancellation at small x (one_minus_exp_neg_over_x); nullopt for a bandwidth that is not
 *        finite and positive or a leak time that is negative or not finite
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<damp::pair<T, T>> dob_rates(const design::DOBSpec<T>& spec, T Ts) {
    if (!damp::finite_positive(spec.bandwidth) || !damp::finite_non_negative(spec.leak_time) || !damp::finite_positive(Ts)) {
        return damp::nullopt;
    }
    const T x = spec.bandwidth * Ts;
    const T gain = x * one_minus_exp_neg_over_x(x);
    T       leak{0};
    if (!no_leak(spec.leak_time)) {
        const T y = Ts / spec.leak_time;
        leak = y * one_minus_exp_neg_over_x(y);
    }
    if (!damp::isfinite(gain) || !damp::isfinite(leak)) {
        return damp::nullopt;
    }
    return damp::pair<T, T>{gain, leak};
}

} // namespace detail

namespace design {

/** @brief The DOB's per-sample rates under the designs' own detail: design::dob forms them as the observer's set_gains does. */
namespace detail {

using ::damp::detail::dob_rates;

/** @brief The options design::dob takes: the box it clamps d̂ into and its innovation deadband. */
using dob_options = option_set<kind::DisturbanceLimits, kind::InnovationDeadband>;

/** @brief The options design::classical_dob takes: the box it clamps d̂ into. */
using classical_dob_options = option_set<kind::DisturbanceLimits>;

/** @brief The box of the DisturbanceLimits among @p opts on one disturbance, in T (none: unbounded). */
template<typename T, typename... Opts>
[[nodiscard]] constexpr Bounds<1, T> disturbance_box_of(const Opts&... opts) {
    using Given = option_t<kind::DisturbanceLimits, DisturbanceLimits<1, T>, Opts...>;
    if constexpr (Given::disturbances != 1) {
        static_assert(Given::disturbances == 1, "A disturbance observer estimates one disturbance: DisturbanceLimits{.lower = {lo}, .upper = {hi}}, one entry at each end.");
        return Bounds<1, T>{};
    } else {
        const auto o = option<kind::DisturbanceLimits>(DisturbanceLimits<1, T>{}, opts...);
        return box_of<T>(o.lower, o.upper);
    }
}

} // namespace detail

/**
 * @brief A first-order disturbance observer updated every Ts, tuned in normal units by a bandwidth
 *        and a leak time.
 *
 * The innovation-driven disturbance observer: each update moves the estimate d̂ by a share of the
 * innovation ν = y − ŷ the caller forms, and when the caller's prediction ŷ carries d̂, d̂ follows
 * d as a first-order lag at the bandwidth. It takes no plant model, where design::classical_dob
 * inverts a nominal plant. The result runs on DOB, `DOB<float> dob{res.as<float>()}`: each tick
 * dob.update(y_model, y), then u = dob.compensate(u_nominal).
 *
 * Each update is d̂ ← (1 − leak)·d̂ + innovation_weight·ν. The weight comes from the bandwidth: d̂ follows d as a
 * first-order lag at @f$\omega_b@f$, exact for a d held over the period. The leak comes from a time
 * constant τ (none for τ = 0 or unbounded: an integrator).
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kDob = design::dob({.bandwidth = 50.0, .leak_time = 2.0}, kTs, design::DisturbanceLimits{.lower = {-5.0}, .upper = {5.0}});
 * static constinit DOB<float> dob{kDob.as<float>()}; // a failed design does not compile
 * // each tick: dob.update(y_model, y); u = dob.compensate(u_nominal);
 * @endcode
 *
 * @param spec The tuning DOBSpec{.bandwidth, .leak_time}: the bandwidth ω_b in rad/s, finite and > 0, and the leak time τ in seconds, ≥ 0 (0 or max(): none).
 * @param Ts The period between updates, finite and positive [s]
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref DOBResult, with the per-sample innovation weight and leak it runs at Ts.
 *
 * @par Options
 * - `DisturbanceLimits`: one disturbance, so one entry at each end (another count does not
 *   compile). d̂ is clamped into them after each update; at run time they are DOBLimits::disturbance,
 *   which limits() reads and set_limits() moves.
 *
 * @par Errors
 * - `invalid_sample_time`: a Ts that is not finite and positive.
 * - `invalid_parameter`: a bandwidth that is not finite and positive, a leak time that is negative
 *   or not finite, a gain or leak that is not finite at Ts, a DisturbanceLimits that is not a box
 *   (an end NaN or ±Inf, or a lower end above its upper one), or a deadband that is negative or not
 *   finite.
 *
 * @par Algorithm
 * The gain and the leak are
 * @f[
 *   \text{gain} = 1 - e^{-\omega_b T_s}, \qquad \text{leak} = 1 - e^{-T_s/\tau},
 * @f]
 * each formed as @f$1 - e^{-x}@f$ without the cancellation at small x; with both, the pole is
 * @f$e^{-T_s/\tau} - \text{gain}@f$.
 *
 * @see "Disturbance Observer-Based Control" (S. Li et al., CRC Press, 2016)
 */
template<typename T, typename... Opts>
    requires damp::floating_point<T>
[[nodiscard]] constexpr DOBResult<T> dob(const DOBSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::dob_options::check<Opts...>();
    using Result = DOBResult<T>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    const auto         rates = detail::dob_rates(spec, Ts);
    const Bounds<1, T> box = detail::disturbance_box_of<T>(opts...);
    const T            deadband = static_cast<T>(detail::option<kind::InnovationDeadband>(InnovationDeadband<T>{}, opts...).threshold);
    if (!rates || !box.valid() || !damp::finite_non_negative(deadband)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{
        .gains = spec,
        .innovation_weight = rates->first,
        .leak = rates->second,
        .Ts = Ts,
        .deadband = deadband,
        .limits = {box},
        .steady_state_gain = (rates->second > T{0}) ? (rates->first / rates->second) : T{0},
    };
    return detail::set_status(out, DesignStatus::ok);
}

/**
 * @struct ClassicalDobSpec
 * @brief The Q filter of a classical disturbance observer: design::classical_dob's spec, after the
 *        plant (and Ts), spelled: `ClassicalDobSpec{.q_bandwidth = 200.0}`
 *
 * Q is NQ first-order low-pass sections, each with its pole at e^{−ω_q·Ts} and unity DC gain,
 * Q(z) = ((1 − p)/(1 − p z⁻¹))^NQ, p = e^{−ω_q·Ts}; NQ is design::classical_dob's template
 * argument. The scalar is deduced from q_bandwidth, and the design converts it to the plant's.
 */
template<typename T = double>
struct ClassicalDobSpec {
    using option_kind = kind::ClassicalDobSpec; ///< Its kind: design::classical_dob's spec
    T q_bandwidth{};                            ///< ω_q, the corner of each of Q's sections (finite, > 0) [rad/s]
};

/** @brief ClassicalDobSpec{.q_bandwidth = w}: the scalar is w's, double for an integer (a guide, so clang deduces it inside a template too). */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
ClassicalDobSpec(T) -> ClassicalDobSpec<detail::literal_scalar_t<T>>;

namespace detail {

/** @brief Whether every coefficient of @p p is finite (both parts of a complex one). */
template<size_t N, typename T>
[[nodiscard]] constexpr bool finite_coefficients(const damp::array<T, N>& p) {
    for (size_t i = 0; i < N; ++i) {
        if constexpr (damp::is_floating_point_v<T>) {
            if (!damp::isfinite(p[i])) {
                return false;
            }
        } else if (!damp::isfinite(p[i].real()) || !damp::isfinite(p[i].imag())) {
            return false;
        }
    }
    return true;
}

/**
 * @brief True if p[0] is zero to rounding relative to the polynomial's largest
 * coefficient (scale-invariant: a plant gain in other units is not "zero").
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool leading_coefficient_negligible(const damp::array<T, N>& p) {
    scalar_type_t<T> scale{0};
    for (size_t i = 0; i < N; ++i) {
        scale = damp::max(scale, damp::abs(p[i]));
    }
    return !(damp::abs(p[0]) > static_cast<scalar_type_t<T>>(N) * eps<T>() * scale);
}

/**
 * @brief The z⁻¹ filter (c₀ + c₁z⁻¹ + …)/(d₀ + d₁z⁻¹ + …) as a TransferFunction in z
 *
 * Multiplying both by z^(N−1), N the longer length, keeps each array's order: highest power of z
 * first, as TransferFunction stores it. The shorter one is zero-padded at the end (its missing
 * z⁻ᵏ terms are the lowest powers of z).
 */
template<size_t NN, size_t ND, typename T>
[[nodiscard]] constexpr TransferFunction<(NN > ND ? NN : ND), (NN > ND ? NN : ND), T>
zinv_to_tf(const damp::array<T, NN>& num, const damp::array<T, ND>& den) {
    TransferFunction<(NN > ND ? NN : ND), (NN > ND ? NN : ND), T> tf{};
    for (size_t i = 0; i < NN; ++i) {
        tf.num[i] = num[i];
    }
    for (size_t i = 0; i < ND; ++i) {
        tf.den[i] = den[i];
    }
    return tf;
}

} // namespace detail

/**
 * @brief Design result for the classical Pn^-1·Q disturbance observer.
 *
 * Holds the two digital filters as z⁻¹ polynomials, Fy = Q·Pn^-1 (applied to the measurement y)
 * and Fu = Q (applied to the applied input u), for analysis: the disturbance estimate is
 * d_hat = Fy(y) − Fu(u). The runtime realizes the same d̂ as Q·(Pn⁻¹·y − u): Pn⁻¹ from the plant's
 * polynomials, then Q as its NQ first-order sections, each s ← s + (1 − p)·(x − s) with the step
 * 1 − p held as it was designed. The expanded (1 − p·z⁻¹)^NQ cannot hold its repeated pole near 1
 * in float, and Fy(y) − Fu(u) is the difference of two large outputs.
 *
 * @tparam NBn,NAn Nominal plant Pn = Bn/An sizes (z^-1)
 * @tparam NQn,NQd Q-filter = Qn/Qd sizes (z^-1)
 */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = double>
struct [[nodiscard]] ClassicalDobResult {

    static constexpr size_t NFyNum = NQn + NAn - 1; ///< Qn · An
    static constexpr size_t NFyDen = NQd + NBn - 1; ///< Qd · Bn

    damp::array<T, NFyNum> fy_num{};                                ///< Fy = Q·Pₙ⁻¹ numerator, Qn·An (z⁻¹)
    damp::array<T, NFyDen> fy_den{};                                ///< Fy denominator, Qd·Bn (z⁻¹)
    damp::array<T, NQn>    fu_num{};                                ///< Fu = Q numerator, Qn (z⁻¹)
    damp::array<T, NQd>    fu_den{};                                ///< Fu denominator, Qd (z⁻¹)
    damp::array<T, NBn>    pn_num{};                                ///< Pₙ numerator, Bn (z⁻¹, the one-sample delay removed): Pn⁻¹'s denominator
    damp::array<T, NAn>    pn_den{};                                ///< Pₙ denominator, An (z⁻¹): Pn⁻¹'s numerator
    T                      q_step{};                                ///< 1 − p: each of Q's NQd − 1 sections' step, s ← s + (1 − p)·(x − s)
    T                      Ts{};                                    ///< The period the filters run at, the plant's or the one it was sampled at [s]
    DOBLimits<T>           limits{};                                ///< The box d̂ is clamped into (DisturbanceLimits; unbounded without one)
    bool                   success{false};                          ///< status == DesignStatus::ok
    DesignStatus           status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ClassicalDobResult<NBn, NAn, NQn, NQd, damp::remove_const_t<U>> as() const {
        ClassicalDobResult<NBn, NAn, NQn, NQd, damp::remove_const_t<U>> out{};
        using O = damp::remove_const_t<U>;
        for (size_t i = 0; i < NFyNum; ++i) {
            out.fy_num[i] = static_cast<O>(fy_num[i]);
        }
        for (size_t i = 0; i < NFyDen; ++i) {
            out.fy_den[i] = static_cast<O>(fy_den[i]);
        }
        for (size_t i = 0; i < NQn; ++i) {
            out.fu_num[i] = static_cast<O>(fu_num[i]);
        }
        for (size_t i = 0; i < NQd; ++i) {
            out.fu_den[i] = static_cast<O>(fu_den[i]);
        }
        for (size_t i = 0; i < NBn; ++i) {
            out.pn_num[i] = static_cast<O>(pn_num[i]);
        }
        for (size_t i = 0; i < NAn; ++i) {
            out.pn_den[i] = static_cast<O>(pn_den[i]);
        }
        out.q_step = static_cast<O>(q_step);
        out.Ts = static_cast<O>(Ts);
        out.limits = limits.template as<O>();
        out.success = success;
        out.status = status;
        return out;
    }

    /**
     * @brief Q-filter Fu = Q as a discrete TF in z (the IIR's coefficients, the shorter array zero-padded)
     */
    [[nodiscard]] constexpr auto q_tf() const { return detail::zinv_to_tf(fu_num, fu_den); }

    /**
     * @brief Measurement filter Fy = Q·Pₙ⁻¹ as a discrete TF in z (as @ref q_tf)
     */
    [[nodiscard]] constexpr auto fy_tf() const { return detail::zinv_to_tf(fy_num, fy_den); }
};

namespace detail {

/**
 * @brief The classical DOB of a nominal plant and a Q filter given as z⁻¹ polynomials: Fy = Q·Pₙ⁻¹
 *        = (Qn·An)/(Qd·Bn) and Fu = Q = Qn/Qd, refused unless both are causal and stable
 *
 * Pₙ = Bn/An is the sampled plant with its one-sample ZOH delay removed, y[k+1] = a·y[k] + b·u[k]
 * being Bn = {b}, An = {1, −a}; the runtime supplies that delay by feeding the previous command
 * to Q. Q is NQd − 1 identical first-order sections, Qd = (1 − p·z⁻¹)^(NQd−1) and Qn = {(1 − p)^(NQd−1)},
 * whose step @p q_step = 1 − p the runtime runs them on. Refused with bad_weights for a coefficient
 * that is not finite, with singular for a leading coefficient of Bn, An or Qd that is zero to
 * rounding (no causal realization), and with not_stabilizable for a Bn or a Qd that is not
 * Schur-stable (every zero of Bn becomes a pole of Fy).
 */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = double>
[[nodiscard]] constexpr ClassicalDobResult<NBn, NAn, NQn, NQd, T> classical_dob_from(
    const damp::array<T, NBn>& Bn,
    const damp::array<T, NAn>& An,
    const damp::array<T, NQn>& Qn,
    const damp::array<T, NQd>& Qd,
    T                          q_step
) {
    static_assert(NQn == 1 && NQd >= 2, "Q is first-order sections, each (1 − p)/(1 − p·z⁻¹): one numerator coefficient and a denominator of degree NQ ≥ 1.");
    using Result = ClassicalDobResult<NBn, NAn, NQn, NQd, T>;
    if (!finite_coefficients(Bn) || !finite_coefficients(An) || !finite_coefficients(Qn) || !finite_coefficients(Qd) || !damp::isfinite(q_step)) {
        return refused<Result>(DesignStatus::bad_weights);
    }
    if (leading_coefficient_negligible(Bn) || leading_coefficient_negligible(An) || leading_coefficient_negligible(Qd)) {
        return refused<Result>(DesignStatus::singular); // not causally realizable
    }
    if (!schur_stable(Bn) || !schur_stable(Qd)) {
        return refused<Result>(DesignStatus::not_stabilizable); // Fy or Fu unstable
    }
    Result result{
        .fy_num = convolve_poly(Qn, An), // Q·Pn^-1 numerator
        .fy_den = convolve_poly(Qd, Bn), // Q·Pn^-1 denominator
        .fu_num = Qn,
        .fu_den = Qd,
        .pn_num = Bn,
        .pn_den = An,
        .q_step = q_step,
    };
    return set_status(result, DesignStatus::ok);
}

/** @brief classical_dob_from of a Q whose step is read from its first section's pole: 1 − p, p = −Qd[1]/NQ. */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = double>
[[nodiscard]] constexpr ClassicalDobResult<NBn, NAn, NQn, NQd, T>
classical_dob_from(const damp::array<T, NBn>& Bn, const damp::array<T, NAn>& An, const damp::array<T, NQn>& Qn, const damp::array<T, NQd>& Qd) {
    return classical_dob_from(Bn, An, Qn, Qd, T{1} + (Qd[1] / static_cast<T>(NQd - 1)));
}

/** @brief The coefficients of (1 − p·z⁻¹)^N, z⁻⁰ first: Q's denominator, N sections at the pole p. */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::array<T, N + 1> binomial_sections(T p) {
    damp::array<T, N + 1> c{};
    c[0] = T{1};
    for (size_t n = 0; n < N; ++n) {
        for (size_t k = n + 1; k > 0; --k) {
            c[k] -= p * c[k - 1];
        }
    }
    return c;
}

/**
 * @brief design::classical_dob once its call compiles: the options checked, the model
 *        sampled_model builds (@p sys in its own domain, or sampled at @p Ts by ZOH), its z⁻¹
 *        polynomials with the one-sample delay removed, the Q filter of NQ sections, then the kernel
 */
template<size_t NQ, Domain D, size_t NX, typename T, size_t NW, size_t NV, typename... Opts>
[[nodiscard]] constexpr ClassicalDobResult<NX, NX + 1, 1, NQ + 1, T>
classical_dob_with(const StateSpace<NX, 1, 1, T, NW, NV>& sys, T Ts, const ClassicalDobSpec<T>& spec, const Opts&... opts) {
    classical_dob_options::check<Opts...>();
    using Result = ClassicalDobResult<NX, NX + 1, 1, NQ + 1, T>;
    const auto m = sampled_model(sys, Ts, D);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    const Bounds<1, T> box = disturbance_box_of<T>(opts...);
    if (!damp::finite_positive(spec.q_bandwidth) || !box.valid() || m.law.D(0, 0) != T{0}) {
        return refused<Result>(DesignStatus::invalid_parameter); // a plant with feedthrough has no one-sample delay to remove
    }
    //! Pₙ(z) = num/den, z^NX first, num[0] = 0: in z⁻¹ with one delay removed, Bn = num[1…], An = den.
    const auto             tf = ::damp::ss2tf(m.law);
    damp::array<T, NX>     Bn{};
    damp::array<T, NX + 1> An{};
    for (size_t i = 0; i < NX; ++i) {
        Bn[i] = tf.num[i + 1];
    }
    for (size_t i = 0; i <= NX; ++i) {
        An[i] = tf.den[i];
    }
    const T x = spec.q_bandwidth * m.law.Ts;
    const T step = x * one_minus_exp_neg_over_x(x); // 1 − p, without the cancellation at a slow Q
    T       gain{1};
    for (size_t n = 0; n < NQ; ++n) {
        gain *= step;
    }
    Result out = classical_dob_from(Bn, An, damp::array<T, 1>{gain}, binomial_sections<NQ>(damp::exp(-x)), step);
    out.Ts = m.law.Ts;
    out.limits = {box};
    return out;
}


/** @brief The kinds design::classical_dob's spec takes: a ClassicalDobSpec, by its type. */
using classical_dob_spec = spec_set<kind::ClassicalDobSpec>;

/**
 * @brief design::classical_dob once the spec in its slot is read: a ClassicalDobSpec, in the
 *        plant's scalar. Anything else there, bare braces included, does not compile.
 */
template<size_t NQ, Domain D, size_t NX, typename T, size_t NW, size_t NV, typename Spec, typename... Opts>
[[nodiscard]] constexpr ClassicalDobResult<NX, NX + 1, 1, NQ + 1, T> classical_dob_spec_of(const StateSpace<NX, 1, 1, T, NW, NV>& sys, T Ts, const Spec& spec, const Opts&... opts) {
    if constexpr (!classical_dob_spec::check<Spec>()) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(spec);
        (static_cast<void>(opts), ...);
        return ClassicalDobResult<NX, NX + 1, 1, NQ + 1, T>{}; // the message says why: nothing further
    } else {
        return classical_dob_with<NQ, D>(sys, Ts, ClassicalDobSpec<T>{static_cast<T>(spec.q_bandwidth)}, opts...);
    }
}
} // namespace detail

/**
 * @brief The classical disturbance observer of a continuous nominal plant sampled at Ts, its Q
 *        filter NQ first-order sections.
 *
 * The classical Pₙ⁻¹·Q disturbance observer (Ohnishi's DOB) is a bolt-on for an existing
 * controller: it estimates the input-referred lumped disturbance from a nominal plant model and
 * a low-pass Q filter, and subtracts it from the command. It complements the innovation-driven
 * observer (design::dob, a bandwidth) with a plant model, and the extended-state observer
 * (`design::eso` / `ESO`; ADRC is that observer plus PD). The result runs on ClassicalDOB,
 * `ClassicalDOB dob{res.as<float>()}`: each tick u = dob.step(y, u_command).
 *
 * With d the input-referred disturbance,
 * @f[
 *   y = P\,(u + d), \qquad \hat d = Q\,(P_n^{-1} y - u) \approx Q\,d, \qquad
 *   u = u_{\text{command}} - \hat d ,
 * @f]
 * the estimate exact at DC when P = Pₙ.
 *
 * The plant is ZOH-discretized at Ts, Pₙ the sampled plant with its one-sample delay removed
 * (the runtime feeds Q the previous command), and Q is NQ first-order sections,
 * ((1 − p)/(1 − p z⁻¹))^NQ with @f$p = e^{-\omega_q T_s}@f$, unity DC gain. Fy = Q·Pₙ⁻¹ has a
 * pole at every zero of the sampled plant, so those must lie inside the unit circle. A ZOH plant
 * of relative degree two has a sampling zero near z = −1: on it for a pure double integrator
 * (refused), just inside for 1/(s(s+1)) (−0.997 at Ts = 0.01, passes, Fy then amplifies noise
 * near Nyquist by about 1/(1−|z₀|), which more sections of Q attenuate). Relative degree three or
 * more puts one outside (refused): such a plant needs a lower-order nominal model with the same
 * DC gain.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kDob = design::classical_dob<2>(plant, kTs, design::ClassicalDobSpec{.q_bandwidth = 200.0}, design::DisturbanceLimits{.lower = {-3.0}, .upper = {3.0}});
 * static constinit ClassicalDOB dob{kDob.as<float>()};
 * // each tick: u = dob.step(y, u_command);
 * @endcode
 *
 * @tparam NQ Q's first-order sections (≥ 1)
 * @param plant The SISO nominal plant, strictly proper: discrete, or continuous with `Ts`.
 * @param Ts The period the observer runs at, finite and positive [s]
 * @param spec The Q filter ClassicalDobSpec{.q_bandwidth}: each section's corner ω_q [rad/s]
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref ClassicalDobResult, with the filters Fy and Fu, Q's step and the limits.
 *
 * @par Options
 * - `DisturbanceLimits`: one disturbance, so one entry at each end (another count does not
 *   compile). d̂ is clamped into them after each update; at run time they are DOBLimits::disturbance,
 *   which limits() reads and set_limits() moves.
 *
 * @par Errors
 * - `invalid_sample_time`: a plant that is not continuous, or a Ts that is not finite and positive.
 * - `bad_weights`: a plant entry that is not finite.
 * - `invalid_parameter`: a q_bandwidth that is not finite and positive, a plant with feedthrough
 *   (D ≠ 0), or a DisturbanceLimits that is not a box.
 * - `singular`: a sampled plant with no causal inverse, a leading coefficient zero to rounding.
 * - `not_stabilizable`: a sampled zero on or outside the unit circle, which would be a pole of Fy.
 *
 * @par Algorithm
 * The runtime runs Pn⁻¹ in direct form II on the plant's polynomials, then Q as its NQ
 * first-order sections, each s ← s + (1 − p)·(x − s) with the design's step 1 − p: the result
 * is Fy(y) − Fu(u) to rounding. Q expanded to one direct form, (1 − p·z⁻¹)^NQ, would leave its
 * DC gain to rounding in float for a slow Q of two sections or more, with ω_q·Ts below about 10⁻².
 *
 * @see "Disturbance Observer-Based Control" (S. Li et al., CRC Press, 2016)
 * @see "Robust Motion Control by Disturbance Observer" (Ohnishi et al., 1996)
 */
template<size_t NQ = 1, size_t NX, typename T, size_t NW, size_t NV, typename Spec = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto classical_dob(const StateSpace<NX, 1, 1, T, NW, NV>& plant, damp::type_identity_t<T> Ts, const Spec& spec = Spec{}, const Opts&... opts) {
    static_assert(NQ >= 1, "design::classical_dob<NQ>: Q has at least one section.");
    return detail::classical_dob_spec_of<NQ, detail::Domain::sampled>(plant, Ts, spec, opts...);
}

/**
 * @brief The classical disturbance observer of a discrete nominal plant: its own Ts, and Q's poles
 *        at e^{−ω_q·Ts} as on the sampled form.
 *
 * The plant's own model, at its own period, in place of the ZOH model at Ts; the rest is the
 * sampled form's. Refused as the sampled form is otherwise.
 *
 * @tparam NQ Q's first-order sections (≥ 1)
 * @param sys The SISO nominal plant, strictly proper: discrete, or continuous with `Ts`.
 * @param spec The Q filter ClassicalDobSpec{.q_bandwidth}: each section's corner ω_q [rad/s]
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref ClassicalDobResult at the plant's period.
 *
 * @par Errors
 * - `invalid_sample_time`: a plant that is not discrete.
 */
template<size_t NQ = 1, size_t NX, typename T, size_t NW, size_t NV, typename Spec = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Spec>)
[[nodiscard]] constexpr auto classical_dob(const StateSpace<NX, 1, 1, T, NW, NV>& sys, const Spec& spec = Spec{}, const Opts&... opts) {
    static_assert(NQ >= 1, "design::classical_dob<NQ>: Q has at least one section.");
    return detail::classical_dob_spec_of<NQ, detail::Domain::plant>(sys, T{0}, spec, opts...);
}

} // namespace design

namespace detail {

/**
 * @brief Direct-Form-II IIR for a digital filter H(z⁻¹) = num / den, held monic: den[0] = 1
 *
 * monic() divides both polynomials through by den[0] once, where the filter is built, so a sample
 * through it divides by nothing.
 */
template<size_t Nnum, size_t Nden, typename T>
struct IirDF2 {
    static constexpr size_t Nstate = ((Nnum > Nden) ? Nnum : Nden) - 1; ///< Delay states

    damp::array<T, Nnum>   num{}; ///< Numerator (z⁻¹), over the denominator's leading coefficient
    damp::array<T, Nden>   den{}; ///< Denominator (z⁻¹), over its leading coefficient: den[0] = 1
    damp::array<T, Nstate> w{};   ///< w[0] = most recent state

    /**
     * @brief The filter @p n / @p d with both divided through by d[0]; nullopt for a d[0] it cannot
     *        divide by (zero, not finite or subnormal: invertible()) or a coefficient that overflows
     */
    [[nodiscard]] static constexpr damp::optional<IirDF2> monic(const damp::array<T, Nnum>& n, const damp::array<T, Nden>& d) {
        if (!invertible(d[0])) {
            return damp::nullopt;
        }
        IirDF2 f{};
        bool   finite = true;
        for (size_t i = 0; i < Nnum; ++i) {
            f.num[i] = n[i] / d[0];
            finite = finite && damp::isfinite(f.num[i]);
        }
        f.den[0] = T{1};
        for (size_t i = 1; i < Nden; ++i) {
            f.den[i] = d[i] / d[0];
            finite = finite && damp::isfinite(f.den[i]);
        }
        if (!finite) {
            return damp::nullopt;
        }
        return f;
    }

    /** @brief One sample through the filter (den[0] = 1: no division). */
    constexpr T step(T x) {
        T w0 = x;
        for (size_t i = 1; i < Nden; ++i) {
            w0 -= den[i] * w[i - 1];
        }
        T y = num[0] * w0;
        for (size_t i = 1; i < Nnum; ++i) {
            y += num[i] * w[i - 1];
        }
        for (size_t i = Nstate; i-- > 1;) {
            w[i] = w[i - 1];
        }
        if constexpr (Nstate > 0) {
            w[0] = w0;
        }
        return y;
    }

    /** @brief Zero the delay states. */
    constexpr void reset() { w = damp::array<T, Nstate>{}; }
};

} // namespace detail

/** @brief What a DOB holds between ticks: the estimate, the last innovation, and whether it has run. */
template<typename T = float>
struct DOBState {

    T    disturbance_hat{};  ///< d̂
    T    innovation{};       ///< The last innovation, after the deadband
    bool initialized{false}; ///< An update has run since construction or reset
};

/**
 * @brief Lightweight SISO disturbance observer runtime, from design::dob
 *
 * Each update(ŷ, y) takes the innovation ν = y − ŷ (0 inside the deadband) and runs
 * d̂ ← (1 − leak)·d̂ + innovation_weight·ν, then clamps d̂ into limits().disturbance; compensate(u) is u − d̂.
 *
 * | Member | What it is |
 * | --- | --- |
 * | update(ŷ, y) | one sample: refused, d̂ unchanged, on a failed design or an innovation that is not finite (last_status() says so) |
 * | compensate(u) | u − d̂ |
 * | gains(), set_gains(g) | the bandwidth and leak time in force (design::DOBSpec): the per-sample innovation weight and leak recomputed at the design's Ts |
 * | limits(), set_limits(lim) | the box d̂ is clamped into (design::DOBLimits) |
 *
 * A failed design does not compile when constant-evaluated, the error naming its status; at run
 * time valid() is false, every update is refused (last_status()) and compensate() passes the command through.
 *
 * @tparam T Scalar type (float or double)
 */
template<typename T = float>
class DOB {
public:
    using scalar_type = T; ///< The scalar

    /** @brief An observer with no design to run: not valid() until it is assigned one. */
    constexpr DOB() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr DOB(const design::DOBResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : DOB(result.template as<T>()) {}

    /** @brief From its design. */
    constexpr DOB(const design::DOBResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : gains_(design.gains),
          weight_(design.innovation_weight),
          leak_(design.leak),
          Ts_(design.Ts),
          deadband_(design.deadband),
          limits_(design.limits),
          valid_(detail::design_runs(design.success, design.status)) {}

    /**
     * @brief Update the disturbance estimate from the predicted and measured outputs
     *
     * Refused (last_status()), the estimate unchanged, when the design failed or the innovation is
     * not finite.
     */
    constexpr void update(T y_predicted, T y_measured) {
        T innovation = y_measured - y_predicted;
        if (!valid_ || !damp::isfinite(innovation)) {
            record(false); // a NaN or ±Inf would stay in d̂
            return;
        }
        if (damp::abs(innovation) < deadband_) {
            innovation = T{0};
        }
        state_.disturbance_hat = limits_.disturbance.saturate(ColVec<1, T>{((T{1} - leak_) * state_.disturbance_hat) + (weight_ * innovation)})(0);
        state_.innovation = innovation;
        state_.initialized = true;
        record(true);
    }

    /** @brief Disturbance-compensated command, u = u_nominal − d̂. */
    [[nodiscard]] constexpr T compensate(const T& u_nominal) const { return u_nominal - state_.disturbance_hat; }

    /** @brief Clear the estimate and the last innovation. */
    constexpr void reset() {
        state_ = DOBState<T>{};
        last_status_ = UpdateStatus::ok;
    }

    /** @brief The bandwidth ω_b and leak time τ in force. */
    [[nodiscard]] constexpr design::DOBSpec<T> gains() const { return gains_; }

    /**
     * @brief Retune the bandwidth and the leak time: the per-sample innovation weight and leak recomputed at the
     *        design's Ts, d̂ kept
     * @return false, nothing changed, on an observer that is not valid() or for a tuning design::dob
     *         would refuse
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::DOBSpec<T>& g) {
        const auto rates = detail::dob_rates(g, Ts_);
        if (!valid_ || !rates) {
            return false;
        }
        gains_ = g;
        weight_ = rates->first;
        leak_ = rates->second;
        return true;
    }

    /** @brief The box d̂ is clamped into. */
    [[nodiscard]] constexpr design::DOBLimits<T> limits() const { return limits_; }

    /**
     * @brief Move the box d̂ is clamped into; d̂ is clamped into it at once
     * @return false, nothing changed, for a box that is not one (an end NaN or ±Inf, or a lower end
     *         above its upper one)
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::DOBLimits<T>& lim) {
        if (!lim.disturbance.valid()) {
            return false;
        }
        limits_ = lim;
        state_.disturbance_hat = limits_.disturbance.saturate(ColVec<1, T>{state_.disturbance_hat})(0);
        return true;
    }

    /** @brief 1 − e^{−ω_b·Ts}, the share of the innovation an update takes: the per-sample weight gains() sets, not a gain of its own. */
    [[nodiscard]] constexpr T innovation_weight() const { return weight_; }
    /** @brief 1 − e^{−Ts/τ}, the share of d̂ an update forgets (0: an integrator). */
    [[nodiscard]] constexpr T leak() const { return leak_; }
    /** @brief An innovation smaller than this is taken as 0. */
    [[nodiscard]] constexpr T deadband() const { return deadband_; }
    /** @brief [s] The period between updates the design was made for. */
    [[nodiscard]] constexpr T sample_time() const { return Ts_; }
    /** @brief The estimate, the last innovation, and whether it has run. */
    [[nodiscard]] constexpr const auto& state() const { return state_; }
    /** @brief False when it was built from a failed design (or default-constructed). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /** @brief What the last update did: taken, or refused (d̂ unchanged). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

private:
    /** @brief Keep an update's outcome for last_status(). */
    constexpr void record(bool taken) { last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused; }

    design::DOBSpec<T>   gains_{};                       ///< The bandwidth and leak time
    T                    weight_{};                      ///< Per-sample innovation weight
    T                    leak_{};                        ///< Per-sample leak
    T                    Ts_{};                          ///< [s] The design's period, for set_gains
    T                    deadband_{};                    ///< |ν| below this is 0
    design::DOBLimits<T> limits_{};                      ///< The box d̂ is clamped into
    DOBState<T>          state_{};                       ///< d̂ and the last innovation
    bool                 valid_{false};                  ///< Built from a successful design
    UpdateStatus         last_status_{UpdateStatus::ok}; ///< What the last update did
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
DOB(const design::DOBResult<T>&) -> DOB<T>;

/**
 * @ingroup estimators
 * @brief Classical Pn^-1·Q disturbance observer runtime (bolt-on compensator), from design::classical_dob
 *
 * Drop it around an existing controller: feed it the measurement and your
 * controller's command each tick, and it returns the disturbance-compensated
 * command to apply. The Q·u path uses the command returned on the previous
 * tick, which is the one-sample plant delay classical_dob removes from Pn.
 *
 * It runs d̂ = Q·(Pn⁻¹·y − u_prev): Pn⁻¹ as a Direct-Form-II filter of the plant's polynomials, then
 * Q as its NQ first-order sections, each s ← s + (1 − p)·(x − s) with the design's step 1 − p. That
 * is the design's Fy(y) − Fu(u) to rounding, and keeps float's accuracy where the expanded
 * (1 − p·z⁻¹)^NQ would not: a slow Q (ω_q·T_s ≪ 1) of two or more sections.
 *
 * A failed design does not compile when constant-evaluated, the error naming its status; at run
 * time valid() is false and step() passes the command through. d̂ is clamped into
 * limits().disturbance (the design's DisturbanceLimits), which set_limits() moves.
 *
 * last_status() says what the last step did with its measurement: taken, or refused. A
 * measurement that is not finite (a NaN or ±Inf), or any on an observer that is not valid(), is
 * refused: both filters and d̂ stay as they were, and the step returns the command less the d̂ it
 * holds. A command that is not finite is returned as it is but never held for the Q·u path, so a
 * NaN cannot reach the filters' state.
 *
 * @tparam NBn,NAn,NQn,NQd Plant/Q sizes (must match the design result)
 * @tparam T Scalar type (float or double)
 */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = float>
class ClassicalDOB {
public:
    using result_type = design::ClassicalDobResult<NBn, NAn, NQn, NQd, T>; ///< The design it runs

    /** @brief An observer with no design to run: not valid() until it is assigned one. */
    constexpr ClassicalDOB() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr ClassicalDOB(const design::ClassicalDobResult<NBn, NAn, NQn, NQd, U>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : ClassicalDOB(design.template as<T>()) {}

    /**
     * @brief From its design: Pₙ⁻¹ divided through by the plant's leading coefficient here, once, so
     *        a tick divides by nothing
     *
     * A design whose Pₙ⁻¹ cannot be held so in T (a leading coefficient that underflows, a
     * coefficient that overflows) does not compile when constant-evaluated; at run time valid() is false.
     */
    constexpr ClassicalDOB(const result_type& design) // NOLINT(google-explicit-constructor): assign-from-design
        : q_step_(design.q_step),
          limits_(design.limits),
          valid_(detail::design_runs(design.success, design.status)) {
        const auto inverse = detail::IirDF2<NAn, NBn, T>::monic(design.pn_den, design.pn_num);
        if (inverse) {
            inverse_ = *inverse;
        } else if (valid_) {
            if (damp::is_constant_evaluated()) {
                detail::refuse_failed_design(design::DesignStatus::singular); // constant-evaluated: Pₙ⁻¹ has no monic form in T
            }
            valid_ = false;
        }
    }

    /**
     * @brief One tick: estimate d̂ from measurement @p y and return the command to apply,
     * u = u_command − d̂.
     *
     * The Q·u path takes the command returned on the previous tick, so apply the returned
     * value. d̂ is read back with @ref disturbance. A measurement that is not finite is refused
     * (last_status()): the filters and d̂ stay, and the command is u_command less the d̂ held.
     *
     * @param y         Measurement this tick
     * @param u_command Controller command this tick
     * @return u_command − d̂ (u_command unchanged when the design failed)
     */
    [[nodiscard]] constexpr T step(T y, T u_command) {
        if (!valid_) {
            last_status_ = UpdateStatus::refused;
            return u_command;
        }
        if (damp::isfinite(y)) {
            T x = inverse_.step(y) - u_prev_; // Pn⁻¹·y − u: what Q filters into d̂
            for (size_t i = 0; i < NQ; ++i) {
                q_[i] += q_step_ * (x - q_[i]);
                x = q_[i];
            }
            d_hat_ = limits_.disturbance.saturate(ColVec<1, T>{x})(0);
            last_status_ = UpdateStatus::ok;
        } else {
            last_status_ = UpdateStatus::refused; // the filters skip the sample: a NaN would stay in their state
        }
        const T u = u_command - d_hat_;
        hold(u);
        return u;
    }

    /**
     * @brief Record the input the plant received, @p u_sat, when a stage after the observer
     *        clamped the command step() returned
     *
     * The Q·u path takes @p u_sat on the next tick, so the estimate d̂ does not absorb what the
     * clamp cut off. Same signature as the laws' back_calculate: a feedforward added before the
     * clamp is already part of @p u_sat, so @p u_ff does not enter.
     */
    constexpr void back_calculate(T u_sat, [[maybe_unused]] T u_ff = T{0}) {
        if (valid_) {
            hold(u_sat);
        }
    }

    /** @brief The disturbance estimate d̂ of the last step, clamped into limits().disturbance. */
    [[nodiscard]] constexpr T disturbance() const { return d_hat_; }

    /** @brief The box d̂ is clamped into. */
    [[nodiscard]] constexpr design::DOBLimits<T> limits() const { return limits_; }

    /**
     * @brief Move the box d̂ is clamped into; d̂ is clamped into it at once (the filters' states are
     *        not: the box bounds the compensation, not what the filters have seen)
     * @return false, nothing changed, for a box that is not one
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::DOBLimits<T>& lim) {
        if (!lim.disturbance.valid()) {
            return false;
        }
        limits_ = lim;
        d_hat_ = limits_.disturbance.saturate(ColVec<1, T>{d_hat_})(0);
        return true;
    }
    /** @brief False when it was built from a failed design (or default-constructed). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /** @brief What the last step did with its measurement: taken, or refused (an observer that is not valid(), a measurement that is not finite). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Clear both filters, the estimate, the held command and the last status. */
    constexpr void reset() {
        inverse_.reset();
        q_ = damp::array<T, NQ>{};
        d_hat_ = T{0};
        u_prev_ = T{0};
        last_status_ = UpdateStatus::ok;
    }

private:
    /** @brief Hold @p u for the Q·u path when it is finite; a NaN or ±Inf command keeps the last one. */
    constexpr void hold(T u) {
        if (damp::isfinite(u)) {
            u_prev_ = u;
        }
    }

    static constexpr size_t NQ = NQd - 1; ///< Q's first-order sections

    detail::IirDF2<NAn, NBn, T> inverse_{};    ///< Pn⁻¹ = An/Bn on the measurement
    damp::array<T, NQ>          q_{};          ///< Each of Q's sections' state, the last one d̂ before its clamp
    T                           q_step_{T{0}}; ///< 1 − p, each section's step
    T                           d_hat_{T{0}};
    T                           u_prev_{T{0}};
    design::DOBLimits<T>        limits_{};
    UpdateStatus                last_status_{UpdateStatus::ok}; ///< What the last step did with its measurement
    bool                        valid_{false};
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T>
ClassicalDOB(const design::ClassicalDobResult<NBn, NAn, NQn, NQd, T>&) -> ClassicalDOB<NBn, NAn, NQn, NQd, T>;

} // namespace damp
