// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file ring_down_fit.hpp
 * @brief Fits a mode's natural frequency and damping ratio to a recorded free vibration
 *        (design::fit_ring_down).
 *
 * The record is an array of fixed size, so the fit also runs on the target after a move that left the
 * machine swinging, or in a constant expression.
 */

#include "damp/backend.hpp"
#include "damp/design/flexible_mode.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"

namespace damp::design {

/**
 * @brief Holds a ring-down fit: the mode, the level it swings about, the residual, and whether and why
 *        the fit failed.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] RingDownFitResult {
    FlexibleMode<T> mode{};                                  ///< ωn and ζ fitted: design::input_shaper's mode. ωn is 0 when the fit failed
    T               offset{};                                ///< The level the record swings about, in y's units
    T               amplitude{};                             ///< The swing's size at the first sample, in y's units; it decays as e^(−ζωn·t)
    T               rms_residual{};                          ///< RMS of what the mode does not explain, in y's units
    bool            success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus    status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the fit failed

    /** @brief Returns true when the fit succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same fit in another scalar. */
    template<typename U>
    constexpr RingDownFitResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief A decaying oscillation e^{−σs}·cos(ωs + φ) over a record, s from 0 at its first sample to 1 at its last. */
template<typename T>
struct RingDownRates {
    T sigma{}; ///< Decay, per record
    T omega{}; ///< Damped frequency [rad per record]; 0 where no oscillation was found
};

/**
 * @brief The rates read off the extremes of @p y, a start for the fit: the time between the first and the last of them,
 *        and how much smaller the last one is
 *
 * An extreme is the largest |y − @p level| between two crossings of the level. A crossing counts once y is @p share of the
 * largest swing past the level: noise below that makes none, and the extremes below it are left out.
 */
template<typename T, size_t N>
[[nodiscard]] constexpr RingDownRates<T> ring_down_extremes(const damp::array<T, N>& y, T level, T share) {
    T largest{};
    for (const T v : y) {
        largest = damp::max(largest, damp::abs(v - level));
    }
    const T band = share * largest;

    size_t     count = 0;
    bool       ended = false; // a swing fell below the band: what comes after it is noise
    T          first_at{}, first{}, last_at{}, last{}, gap{};
    const auto extreme = [&](size_t i, T size) {
        const T at = static_cast<T>(i);
        ended = ended || (count >= 3 && at - last_at > T{2} * gap);
        if (ended) {
            return;
        }
        if ((count == 1 && size > first) || (count == 2 && first_at == T{0})) { // the record's first sample is within a swing
            first_at = last_at;
            first = last;
            --count;
        }
        gap = at - last_at;
        last_at = at;
        last = size;
        if (count++ == 0) {
            first_at = last_at;
            first = last;
        }
    };
    T      side{}; // +1 or −1, the side of the level y is on; 0 until it is past the band
    T      peak{}; // the largest |y − level| on it
    size_t peak_at = 0;
    for (size_t i = 0; i < N; ++i) {
        const T v = y[i] - level;
        if (damp::abs(v) > band && side * v <= T{0}) { // past the level
            if (side != T{0}) {
                extreme(peak_at, peak);
            }
            side = (v > T{0}) ? T{1} : T{-1};
            peak = T{0};
        }
        if (side * v > peak) {
            peak = side * v;
            peak_at = i;
        }
    }
    if (side != T{0} && peak_at + 1 < N) {
        extreme(peak_at, peak);
    }
    if (count < 2) {
        return {};
    }
    const T span = (last_at - first_at) / static_cast<T>(N - 1);
    return {.sigma = damp::log(first / last) / span, .omega = damp::numbers::pi_v<T> * static_cast<T>(count - 1) / span};
}

/** @brief The linear part of the fit at given rates, and the Gauss-Newton step of the rates from there. */
template<typename T>
struct RingDownPoint {
    T                explained{}; ///< The part of Σy² that the level and the mode explain; 0 where the record cannot tell them apart
    Matrix<3, 1, T>  theta{};     ///< The level and the weights of e^{−σs}·cos ωs and e^{−σs}·sin ωs
    RingDownRates<T> step{};      ///< The step of σ and ω, in its own direction and at most half of ω long
};

/**
 * @brief Solves for the level, a, and b at @p rates, by least squares on @p y, and for the step of the rates
 *
 * The step comes from two regressors more, s·e^{−σs}·cos ωs and s·e^{−σs}·sin ωs: to first order, their weights p and q move σ
 * by −(ap + bq)/(a² + b²) and ω by (bp − aq)/(a² + b²).
 */
template<typename T, size_t N>
[[nodiscard]] constexpr RingDownPoint<T> ring_down_point(const damp::array<T, N>& y, const RingDownRates<T>& rates) {
    Matrix<5, 5, T> G{};
    Matrix<5, 1, T> b{};
    for (size_t i = 0; i < N; ++i) {
        const T            s = static_cast<T>(i) / static_cast<T>(N - 1);
        const T            decay = damp::exp(-rates.sigma * s);
        const T            c = decay * damp::cos(rates.omega * s);
        const T            d = decay * damp::sin(rates.omega * s);
        const ColVec<5, T> phi{T{1}, c, d, s * c, s * d};
        for (size_t r = 0; r < 5; ++r) {
            for (size_t k = 0; k < 5; ++k) {
                G(r, k) += phi[r] * phi[k];
            }
            b(r, 0) += phi[r] * y[i];
        }
    }
    const auto linear = mat::cholesky_solve(Matrix<3, 3, T>{mat::block<3, 3>(G, 0, 0)}, Matrix<3, 1, T>{mat::block<3, 1>(b, 0, 0)});
    const auto whole = mat::cholesky_solve(G, b);
    if (!linear || !whole) {
        return {};
    }
    RingDownPoint<T> out{.theta = *linear};
    for (size_t r = 0; r < 3; ++r) {
        out.explained += out.theta(r, 0) * b(r, 0);
    }
    const Matrix<5, 1, T>& w = *whole;
    const T                power = (w(1, 0) * w(1, 0)) + (w(2, 0) * w(2, 0));
    if (!damp::finite_positive(power) || !damp::isfinite(out.explained)) {
        return {};
    }
    const T sigma = -((w(1, 0) * w(3, 0)) + (w(2, 0) * w(4, 0))) / power;
    const T omega = ((w(2, 0) * w(3, 0)) - (w(1, 0) * w(4, 0))) / power;
    const T size = damp::max(damp::abs(sigma), damp::abs(omega));
    const T share = (size > rates.omega / T{2}) ? rates.omega / (T{2} * size) : T{1};
    out.step = {.sigma = share * sigma, .omega = share * omega};
    return out;
}

/**
 * @brief Where the fit starts: of the rates read off the extremes in six ways, those that explain the most of @p y
 *
 * The level is the mean of the record's second half, right where the swing has died down by then, or the middle between its
 * largest and smallest sample, right where it has hardly decayed. A small share keeps the extremes of a mode that is
 * gone after a period, and a large one keeps the crossings that noise makes out.
 */
template<typename T, size_t N>
[[nodiscard]] constexpr RingDownRates<T> ring_down_start(const damp::array<T, N>& y) {
    T mean{};
    T lowest = y[0];
    T highest = y[0];
    for (size_t i = 0; i < N; ++i) {
        mean += (i < N / 2) ? T{0} : y[i] / static_cast<T>(N - (N / 2));
        lowest = damp::min(lowest, y[i]);
        highest = damp::max(highest, y[i]);
    }
    RingDownRates<T> best{};
    T                explained{};
    for (const T level : {mean, (lowest + highest) / T{2}}) {
        for (const T share : {static_cast<T>(0.1), T{0.25}, T{0.5}}) {
            const auto rates = ring_down_extremes(y, level, share);
            if (!damp::finite_positive(rates.omega) || !damp::isfinite(rates.sigma)) {
                continue;
            }
            const T now = ring_down_point(y, rates).explained;
            if (now > explained) {
                explained = now;
                best = rates;
            }
        }
    }
    return best;
}

} // namespace detail

/**
 * @brief Fits a mode's natural frequency and damping ratio to a recorded free vibration.
 *
 * Measures how a machine vibrates on its own: a load that swings on a cable, or an arm that shakes
 * after a stop. Start it moving, with a quick move or a push, hold the input still, and record the
 * position, the angle, or the acceleration while it dies down. It is the test for a machine that
 * cannot run a sine sweep. The result's `.mode` goes to `design::input_shaper` as it is, and
 * `design::notch` takes its frequency in Hz, `omega_n` / 2π.
 *
 * @code
 * constexpr float kTs = 0.02f;
 * // angle: damp::array<float, 1000> recorded every kTs, from after the trolley has stopped
 * const auto fit = design::fit_ring_down(angle, kTs);
 * if (fit) {
 *     const auto shaper = design::input_shaper(fit.mode, kTs, design::ZVD{});
 * }
 * @endcode
 *
 * Record at least one whole period, and better ten. The record may start anywhere in a swing, its level
 * need not be 0, and it need not last until the vibration is gone. It holds one mode: where two of
 * similar size ring together, `rms_residual` is large beside `amplitude`, and a sweep with a
 * `FrequencyResponseEstimator` tells them apart.
 *
 * @tparam T Scalar type, from the array
 * @tparam N Number of samples, from the array (≥ 8)
 * @param y The vibration at each sample, in any unit.
 * @param Ts Time between two samples [s], finite and positive.
 * @return The fit (@ref RingDownFitResult): the mode, the level, the size of the swing, and the RMS residual.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a sample is not finite, the record shows no vibration (fewer than two extremes
 *   on opposite sides of its level, or a mode that explains less than half of what moves), or the
 *   vibration grows.
 * - `not_converged`: the search for the frequency and the decay did not settle within its 20 steps, as on a mode
 *   damped so well (ζ above about 0.3) that few swings stand out of the noise.
 *
 * @par Algorithm
 * The fit is least squares on every sample of
 * @f[
 *   y(t) = y_0 + e^{-\sigma t}\,(a\cos\omega_d t + b\sin\omega_d t), \qquad
 *   \omega_n = \sqrt{\omega_d^2 + \sigma^2}, \quad \zeta = \sigma/\omega_n .
 * @f]
 * It starts from the record's extremes: the time between them gives @f$\omega_d@f$, and the logarithmic
 * decrement from the first to the last gives @f$\sigma@f$. Gauss-Newton steps then refine both, with
 * @f$y_0@f$, @f$a@f$, and @f$b@f$ solved for at each step, as they enter linearly. The decrement alone reads a few
 * samples and takes the level as given, so the noise and an error in the level both move it. It makes at
 * most 27 passes over the record, and on most records about 12.
 *
 * @see "The Differentiation of Pseudo-Inverses and Nonlinear Least Squares Problems Whose Variables Separate"
 *      (Golub & Pereyra, 1973), SIAM J. Numer. Anal. 10(2): the linear parameters solved for at each step
 */
template<typename T, size_t N>
constexpr RingDownFitResult<T> fit_ring_down(const damp::array<T, N>& y, damp::type_identity_t<T> Ts) {
    static_assert(damp::is_floating_point_v<T>, "fit_ring_down's record is floating-point");
    static_assert(N >= 8, "fit_ring_down needs a record of at least 8 samples, over one period of the vibration or more");
    using Result = RingDownFitResult<T>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    // Each sample's move from the first, over the largest: a far level costs float no digits, and the squares stay in range
    damp::array<T, N> moved{};
    T                 scale{};
    for (size_t i = 0; i < N; ++i) {
        moved[i] = detail::formed(y[i] - y[0]);
        if (!damp::isfinite(moved[i])) {
            return detail::refused<Result>(DesignStatus::invalid_parameter);
        }
        scale = damp::max(scale, damp::abs(moved[i]));
    }
    if (!damp::finite_positive(scale)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    T mean{};
    for (T& v : moved) {
        v /= scale;
        mean += v / static_cast<T>(N);
    }

    detail::RingDownRates<T> rates = detail::ring_down_start(moved);
    if (!(rates.omega > T{0})) { // no start found: 0, never a NaN
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    const T settled = static_cast<T>(1e-3); // [rad] at the end of the record. The steps converge quadratically: one this small leaves about its square
    bool    converged = false;
    T       share{1}; // of the step that the next pass takes: less of it where the whole one made the fit worse
    auto    point = detail::ring_down_point(moved, rates);
    for (int pass = 0; pass < 20 && !converged; ++pass) {
        const detail::RingDownRates<T> trial{.sigma = rates.sigma + (share * point.step.sigma), .omega = rates.omega + (share * point.step.omega)};
        const auto                     next = detail::ring_down_point(moved, trial);
        converged = damp::max(damp::abs(point.step.sigma), damp::abs(point.step.omega)) <= settled;
        if (next.explained >= point.explained - (T{32} * eps<T>() * point.explained)) {
            rates = trial;
            point = next;
            share = T{1};
        } else {
            share /= T{4};
        }
    }
    if (!converged) {
        return detail::refused<Result>(DesignStatus::not_converged);
    }

    T unexplained{};
    T total{};
    for (size_t i = 0; i < N; ++i) {
        const T at = static_cast<T>(i) / static_cast<T>(N - 1);
        const T swing = (point.theta(1, 0) * damp::cos(rates.omega * at)) + (point.theta(2, 0) * damp::sin(rates.omega * at));
        const T e = moved[i] - (point.theta(0, 0) + (damp::exp(-rates.sigma * at) * swing));
        unexplained += e * e;
        total += (moved[i] - mean) * (moved[i] - mean);
    }
    // The noise puts an undamped mode's σ on either side of 0: three standard deviations of it below, the swing does grow
    const T noise = T{10} * damp::sqrt(unexplained / (total * static_cast<T>(N)));
    if (!damp::isfinite(noise) || unexplained > total / T{2} || rates.sigma < -(noise + static_cast<T>(0.01))) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    const T sigma = damp::max(rates.sigma, T{0});
    const T omega = damp::hypot(rates.omega, sigma);
    const T duration = static_cast<T>(N - 1) * Ts;
    Result  out{
        .mode = {.omega_n = omega / duration, .damping_ratio = sigma / omega},
        .offset = y[0] + (scale * point.theta(0, 0)),
        .amplitude = scale * damp::hypot(point.theta(1, 0), point.theta(2, 0)),
        .rms_residual = scale * damp::sqrt(unexplained / static_cast<T>(N)),
    };
    const bool usable = damp::finite_positive(out.mode.omega_n) && damp::isfinite(out.offset) && damp::isfinite(out.amplitude);
    return usable ? detail::set_status(out, DesignStatus::ok) : detail::refused<Result>(DesignStatus::invalid_parameter);
}

} // namespace damp::design
