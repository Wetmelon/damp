// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file fopdt_fit.hpp
 * @brief Fits a first-order-plus-dead-time model to a recorded step test (design::fit_fopdt).
 *
 * The record is three arrays of fixed size, so the fit also runs on the target after a `Step` it ran,
 * or in a constant expression. Its model and its operating point go to `design::pid` as they are.
 */

#include "damp/backend.hpp"
#include "damp/design/fopdt.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export

namespace damp::design {

/**
 * @brief Holds an FOPDT fit: the model, the point the step started from, the residual, and
 *        whether and why the fit failed.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] FOPDTFitResult {
    FOPDT<T>                   model{};                                 ///< K, L, and τ fitted; K = 0 when the fit failed, which design::pid refuses
    OperatingPoint<0, 1, 1, T> point{};                                 ///< The input and the output before the step, the point the model's deviations are about: design::pid's OperatingPoint
    T                          rms_residual{};                          ///< RMS of the output the model does not explain, in y's units
    bool                       success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus               status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the fit failed

    /** @brief Returns true when the fit succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same fit in another scalar. */
    template<typename U>
    constexpr FOPDTFitResult<U> as() const {
        FOPDTFitResult<U> out{
            .model = {.K = static_cast<U>(model.K), .L = static_cast<U>(model.L), .tau = static_cast<U>(model.tau)},
            .point = damp::as<U>(point),
            .rms_residual = static_cast<U>(rms_residual),
        };
        return detail::set_status(out, status);
    }
};

namespace detail {

/** @brief Where a record's input steps, and the levels on either side. */
template<typename T>
struct StepEdge {
    size_t at{0}; ///< The first sample at the new level
    T      u0{};  ///< The input before the step
    T      du{};  ///< The step, u after less u before
    bool   ok{};  ///< The input holds one level, then another from `at` on
};

/** @brief The step in @p u: one level, then another, each held within 1% of the step. */
template<typename T, size_t N>
[[nodiscard]] constexpr StepEdge<T> step_edge(const damp::array<T, N>& u) {
    StepEdge<T> e{.u0 = u[0], .du = u[N - 1] - u[0]};
    const T     tol = damp::abs(e.du) / T{100};
    if (!(damp::abs(e.du) > T{0})) {
        return e;
    }
    while (e.at < N && damp::abs(u[e.at] - e.u0) <= tol) {
        ++e.at;
    }
    e.ok = e.at > 0 && e.at < N;
    for (size_t i = e.at; i < N && e.ok; ++i) {
        e.ok = damp::abs(u[i] - u[N - 1]) <= tol;
    }
    return e;
}

/**
 * @brief y[i] less the first sample y[0], formed once: the record's move from where it starts,
 *        which keeps the digits a far level (y ≈ 4096 in float) would round away from a sum of the samples
 */
template<typename T, size_t N>
[[nodiscard]] constexpr T moved(const damp::array<T, N>& y, size_t i) {
    return formed(y[i] - y[0]);
}

/** @brief The mean of y − y[0] over the samples [first, last). */
template<typename T, size_t N>
[[nodiscard]] constexpr T mean_move(const damp::array<T, N>& y, size_t first, size_t last) {
    T sum{};
    for (size_t i = first; i < last; ++i) {
        sum += moved(y, i);
    }
    return sum / static_cast<T>(last - first);
}

/** @brief ∫ s dt over [t[from], t_end] of s = (y − y0)/dy, by trapezoids, the last one cut at t_end by interpolation; @p m0 is y0 less y[0]. */
template<typename T, size_t N>
[[nodiscard]] constexpr T rise_area(const damp::array<T, N>& t, const damp::array<T, N>& y, size_t from, T m0, T dy, T t_end) {
    T area{};
    for (size_t i = from + 1; i < N && t[i - 1] < t_end; ++i) {
        const T s0 = (moved(y, i - 1) - m0) / dy;
        const T s1 = (moved(y, i) - m0) / dy;
        const T h = damp::min(t[i], t_end) - t[i - 1];
        const T s_end = s0 + ((s1 - s0) * (h / (t[i] - t[i - 1])));
        area += h * (s0 + s_end) / T{2};
    }
    return area;
}

} // namespace detail

/**
 * @brief Fits a first-order-plus-dead-time model to a recorded step test, the time, input, and output of each sample.
 *
 * Fits the model @f$K e^{-Ls}/(\tau s + 1)@f$ to a step test: the plant at rest, then the input
 * stepped once and held while the output settles. Give it the record of a `Step` (or of any step you
 * apply), from a few samples before the step to after the output has settled. The result's model and
 * point go to `design::pid` as they are, and the law it designs runs in absolute units about the
 * point the test started from.
 *
 * @code
 * // t, u, y: damp::array<float, 600> recorded at 10 Hz, the input stepped from 20 % to 30 % at t = 5 s
 * const auto fit = design::fit_fopdt(t, u, y);
 * if (fit) {
 *     constexpr float kTs = 0.1f;
 *     // fit.model.K, .L, .tau
 *     const auto res = design::pid(fit.model, kTs, design::SIMC{.tau_c = fit.model.L}, fit.point);
 * }
 * @endcode
 *
 * The output before the step is the mean of the samples before it, and the output after it the mean of
 * the last tenth of the record. The times may be spaced unevenly.
 *
 * @tparam T Scalar type, from the arrays
 * @tparam N Number of samples, from the arrays (≥ 4)
 * @param t Times of the samples [s], increasing.
 * @param u The input at each sample, held from that time to the next: one level, then the step.
 * @param y The output measured at each sample.
 * @return The fit (@ref FOPDTFitResult): the model, the point before the step, and the RMS residual.
 *
 * @par Errors
 * - `invalid_parameter`: a sample is not finite, the times do not increase, the input is not one step
 *   (it does not move, it moves again, or it starts at the new level), the output does not move, the
 *   response is not a lag plus a delay (τ ≤ 0, or a dead time below 0 by more than a sample period),
 *   the record ends before L + 4τ after the step, when the output has not settled, or the gain K
 *   overflows, the output's move over a step too small for it.
 *
 * @par Algorithm
 * The area method. With @f$s(t) = (y(t) - y_0)/(y_\infty - y_0)@f$ the normalized response from the
 * step at @f$t_s@f$, and @f$K = (y_\infty - y_0)/\Delta u@f$,
 * @f[
 *   T_{ar} = L + \tau = \int_{t_s}^{\infty} \big(1 - s(t)\big)\,dt, \qquad
 *   \tau = e \int_{t_s}^{t_s + T_{ar}} s(t)\,dt, \qquad L = T_{ar} - \tau,
 * @f]
 * by trapezoids on the samples. Both are integrals, so the noise on each sample averages out, where a
 * method that reads two points of the curve (Smith's 28 % and 63 % times) takes it whole. Every sum
 * runs on each sample's move from the first, @f$y_i - y_0@f$ formed once, so a record far from 0
 * (a small step on a large level, in float) fits as the same record shifted to start at 0.
 *
 * @note Compare with MATLAB®'s procest with a 'P1D' model, which fits the same model by prediction
 *       error.
 * @see "PID Controllers: Theory, Design, and Tuning" (Åström & Hägglund, 1995), ch. 2: the area
 *      method
 */
template<typename T, size_t N>
constexpr FOPDTFitResult<T> fit_fopdt(const damp::array<T, N>& t, const damp::array<T, N>& u, const damp::array<T, N>& y) {
    static_assert(damp::is_floating_point_v<T>, "fit_fopdt's record is floating-point");
    static_assert(N >= 4, "fit_fopdt needs a record of at least 4 samples: some before the step, and the response after it");
    using Result = FOPDTFitResult<T>;
    T spacing{};
    for (size_t i = 0; i < N; ++i) {
        if (!damp::isfinite(t[i]) || !damp::isfinite(u[i]) || !damp::isfinite(y[i]) || (i > 0 && !(t[i] > t[i - 1]))) {
            return detail::refused<Result>(DesignStatus::invalid_parameter);
        }
        spacing = (i > 0) ? damp::max(spacing, t[i] - t[i - 1]) : spacing;
    }
    const auto edge = detail::step_edge(u);
    if (!edge.ok) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    const size_t k = edge.at;
    const T      m0 = detail::mean_move(y, 0, k); // y0 and y∞ less y[0]: their difference never formed from absolute levels
    const T      m_inf = detail::mean_move(y, N - damp::max((N - k) / 10, size_t{1}), N);
    const T      dy = m_inf - m0;
    const T      t_s = t[k];
    if (!(damp::abs(dy) > T{0})) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    // T_ar = ∫(1 − s) dt over the record: the span less the area under s
    const T t_ar = (t[N - 1] - t_s) - detail::rise_area(t, y, k, m0, dy, t[N - 1]);
    const T tau = damp::numbers::e_v<T> * detail::rise_area(t, y, k, m0, dy, t_s + t_ar);
    const T L = t_ar - tau;
    // Finite first: a response divided by a step that rounds to almost nothing can overflow the areas
    if (!damp::finite_positive(t_ar) || !damp::finite_positive(tau) || L < -spacing || t[N - 1] - t_s < damp::max(L, T{0}) + (T{4} * tau)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    const T K = dy / edge.du;
    if (!damp::isfinite(K)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter); // a move of the output over a step that rounds to almost nothing
    }
    Result out{
        .model = {.K = K, .L = damp::max(L, T{0}), .tau = tau},
        .point = {.x = {}, .u = ColVec<1, T>{edge.u0}, .y = ColVec<1, T>{y[0] + m0}},
    };
    T sq{};
    for (size_t i = 0; i < N; ++i) {
        const T since = t[i] - t_s - out.model.L;
        const T rise = (since > T{0}) ? (T{1} - damp::exp(-since / tau)) : T{0};
        const T e = detail::moved(y, i) - (m0 + (dy * rise));
        sq += e * e;
    }
    out.rms_residual = damp::sqrt(sq / static_cast<T>(N));
    return detail::set_status(out, DesignStatus::ok);
}

} // namespace damp::design
