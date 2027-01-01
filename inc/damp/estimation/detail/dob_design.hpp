// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/estimation/dob.hpp"

/**
 * @file dob_design.hpp
 * @brief The design behind design::innovation_dob and design::dob: their per-sample rates, which
 *        set_gains forms too, the options they read, then the DOB's filters from the plant's
 *        polynomials in z⁻¹ and its Q filter
 */

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zpk.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

// the specs and the result, which dob.hpp defines
template<typename T>
struct InnovationDOBSpec;
template<typename T>
struct DOBSpec;
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T>
struct [[nodiscard]] DOBResult;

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
[[nodiscard]] constexpr damp::optional<damp::pair<T, T>> innovation_dob_rates(const design::InnovationDOBSpec<T>& spec, T Ts) {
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

/**
 * @brief The step 1 − p of each of Q's sections at @p Ts, p = e^{−ω_q·Ts}, without the cancellation at
 *        a slow Q (one_minus_exp_neg_over_x); nullopt for an ω_q or a Ts that is not finite and
 *        positive, or a product that is not: design::dob's and DOB::set_gains's one check
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<T> dob_step(const design::DOBSpec<T>& spec, T Ts) {
    const T x = spec.bandwidth * Ts;
    if (!damp::finite_positive(spec.bandwidth) || !damp::finite_positive(Ts) || !damp::finite_positive(x)) {
        return damp::nullopt;
    }
    return x * one_minus_exp_neg_over_x(x);
}

} // namespace detail

namespace design {

namespace detail {

// the per-sample rates under the designs' own detail: a design forms them as its observer's set_gains does
using ::damp::detail::dob_step;
using ::damp::detail::innovation_dob_rates;

/** @brief The options design::innovation_dob takes: the box it clamps d̂ into and its innovation deadband. */
using innovation_dob_options = option_set<kind::DisturbanceLimits, kind::InnovationDeadband>;

/** @brief The options design::dob takes: the box it clamps d̂ into. */
using dob_options = option_set<kind::DisturbanceLimits>;

/** @brief The box of the DisturbanceLimits among @p opts on one disturbance, in T (none: unbounded). */
template<typename T, typename... Opts>
[[nodiscard]] constexpr Bounds<1, T> disturbance_box_of(const Opts&... opts) {
    using Given = option_t<kind::DisturbanceLimits, DisturbanceLimits<1, T>, Opts...>;
    if constexpr (Given::disturbances != 1) {
        static_assert(Given::disturbances == 1, "A disturbance observer estimates one disturbance: DisturbanceLimits{.lower = lo, .upper = hi}, one entry at each end.");
        return Bounds<1, T>{};
    } else {
        const auto o = option<kind::DisturbanceLimits>(DisturbanceLimits<1, T>{}, opts...);
        return limit_box<1, T>(o.lower, o.upper);
    }
}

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

/**
 * @brief The DOB of a nominal plant and a Q filter given as z⁻¹ polynomials: Fy = Q·Pₙ⁻¹
 *        = (Qn·An)/(Qd·Bn) and Fu = Q = Qn/Qd, refused unless both are causal and stable
 *
 * Pₙ = Bn/An is the sampled plant with its one-sample ZOH delay removed, y[k+1] = a·y[k] + b·u[k]
 * being Bn = {b}, An = {1, −a}; the runtime supplies that delay by feeding the previous command
 * to Q. Q is NQd − 1 identical first-order sections, Qd = (1 − p·z⁻¹)^(NQd−1) and Qn = {(1 − p)^(NQd−1)},
 * whose step @p q_step = 1 − p the runtime runs them on. Refused with non_finite_model for a coefficient
 * that is not finite, with singular for a leading coefficient of Bn, An, or Qd that is zero to
 * rounding (no causal realization), and with not_stabilizable for a Bn or a Qd that is not
 * Schur-stable (every zero of Bn becomes a pole of Fy).
 */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = double>
constexpr DOBResult<NBn, NAn, NQn, NQd, T> dob_from(
    const damp::array<T, NBn>& Bn,
    const damp::array<T, NAn>& An,
    const damp::array<T, NQn>& Qn,
    const damp::array<T, NQd>& Qd,
    T                          q_step
) {
    static_assert(NQn == 1 && NQd >= 2, "Q is first-order sections, each (1 − p)/(1 − p·z⁻¹): one numerator coefficient and a denominator of degree NQ ≥ 1.");
    using Result = DOBResult<NBn, NAn, NQn, NQd, T>;
    if (!finite_coefficients(Bn) || !finite_coefficients(An) || !finite_coefficients(Qn) || !finite_coefficients(Qd) || !damp::isfinite(q_step)) {
        return refused<Result>(DesignStatus::non_finite_model);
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

/** @brief dob_from of a Q whose step is read from its first section's pole: 1 − p, p = −Qd[1]/NQ. */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = double>
constexpr DOBResult<NBn, NAn, NQn, NQd, T>
dob_from(const damp::array<T, NBn>& Bn, const damp::array<T, NAn>& An, const damp::array<T, NQn>& Qn, const damp::array<T, NQd>& Qd) {
    return dob_from(Bn, An, Qn, Qd, T{1} + (Qd[1] / static_cast<T>(NQd - 1)));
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
 * @brief design::dob once its call compiles: the options checked, the model
 *        sampled_model builds (@p sys in its own domain, or sampled at @p Ts by ZOH), its z⁻¹
 *        polynomials with the one-sample delay removed, the Q filter of NQ sections, then the kernel
 */
template<size_t NQ, Domain D, SISOModel Sys, typename... Opts>
constexpr DOBResult<Sys::states, Sys::states + 1, 1, NQ + 1, typename Sys::scalar>
dob_with(const Sys& sys, typename Sys::scalar Ts, const DOBSpec<typename Sys::scalar>& spec, const Opts&... opts) {
    constexpr size_t NX = Sys::states;
    using T = Sys::scalar;
    dob_options::check<Opts...>();
    using Result = DOBResult<NX, NX + 1, 1, NQ + 1, T>;
    const auto m = sampled_model(sys, Ts, D);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    const Bounds<1, T> box = disturbance_box_of<T>(opts...);
    const auto         step = dob_step(spec, m.law.Ts);
    if (!step || !box.valid() || m.law.D(0, 0) != T{0}) {
        return refused<Result>(DesignStatus::invalid_parameter); // a plant with feedthrough has no one-sample delay to remove
    }
    //! Pₙ(z) = num/den, z^NX first, num[0] = 0: in z⁻¹ with one delay removed, Bn = num[1…], An = den.
    const auto             tf = ::damp::to_transfer_function(m.law);
    damp::array<T, NX>     Bn{};
    damp::array<T, NX + 1> An{};
    for (size_t i = 0; i < NX; ++i) {
        Bn[i] = tf.num[i + 1];
    }
    for (size_t i = 0; i <= NX; ++i) {
        An[i] = tf.den[i];
    }
    T gain{1};
    for (size_t n = 0; n < NQ; ++n) {
        gain *= *step;
    }
    Result out = dob_from(Bn, An, damp::array<T, 1>{gain}, binomial_sections<NQ>(damp::exp(-spec.bandwidth * m.law.Ts)), *step);
    out.gains = out.success ? spec : DOBSpec<T>{};
    out.Ts = m.law.Ts;
    out.limits = {box};
    return out;
}


/** @brief The kinds design::dob's spec takes: a DOBSpec, by its type. */
using dob_spec = spec_set<kind::DOBSpec>;

/**
 * @brief design::dob once the spec in its slot is read: a DOBSpec, in the
 *        plant's scalar. Anything else there, bare braces included, does not compile.
 */
template<size_t NQ, Domain D, SISOModel Sys, typename Spec, typename... Opts>
constexpr DOBResult<Sys::states, Sys::states + 1, 1, NQ + 1, typename Sys::scalar> dob_spec_of(const Sys& sys, typename Sys::scalar Ts, const Spec& spec, const Opts&... opts) {
    constexpr size_t NX = Sys::states;
    using T = Sys::scalar;
    if constexpr (!dob_spec::check<Spec>()) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(spec);
        (static_cast<void>(opts), ...);
        return DOBResult<NX, NX + 1, 1, NQ + 1, T>{}; // the message says why: nothing further
    } else {
        return dob_with<NQ, D>(sys, Ts, DOBSpec<T>{static_cast<T>(spec.bandwidth)}, opts...);
    }
}

} // namespace detail
} // namespace design
} // namespace damp
