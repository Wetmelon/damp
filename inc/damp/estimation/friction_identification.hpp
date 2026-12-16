// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file friction_identification.hpp
 * @brief Stribeck friction parameters from steady-velocity data.
 *
 * Run the axis at a set of constant speeds in both directions (a velocity loop is
 * enough) and record the steady force or torque it takes at each: that is the
 * friction curve. fit_friction returns its static part (Fc, Fs, vs, Fv) as
 * FrictionParams, ready for stribeck_force. LuGre also needs the presliding
 * stiffness σ₀ and damping σ₁, which steady-speed data do not show: they come
 * from a small-displacement experiment (with σ₀ = 0, LuGre outputs Fv·v only).
 *
 * @code
 * damp::array<double, 24> v = {...}, F = {...};      // speeds and steady torques, both directions
 * const auto fit = design::fit_friction(v, F);
 * if (fit.success) { const double F_ff = stribeck_force(fit.params, v_ref); }
 * @endcode
 *
 * The data are fixed-size arrays, so the fit also runs on the
 * target after a commissioning sweep, or in a constant expression.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/friction.hpp" // IWYU pragma: export

namespace damp::design {

/**
 * @brief Result of fit_friction.
 * @tparam T Scalar type.
 */
template<typename T = double>
struct [[nodiscard]] FrictionFitResult {
    FrictionParams<T> params{}; ///< Fc, Fs, vs, Fv fitted; σ₀, σ₁, vd left at 0 (not seen at steady speed)
    /**
     * @brief Direction-independent force in the data (gravity on a vertical axis, a sensor offset); equivalently an
     * asymmetric Coulomb level, Fc ± offset in the two directions. Not part of the friction.
     */
    T            offset{};
    T            rms_residual{};                          ///< RMS of the fit residual, in the force unit (the noise left over)
    bool         success{false};                          ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< ok; invalid_parameter: too few usable samples; singular: the speeds do not identify the curve

    /** @brief True when the fit succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same fit in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr FrictionFitResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The usable samples of a friction sweep: finite, sliding, the forces less their mean. */
template<typename T, size_t N>
struct FrictionSamples {
    damp::array<T, N> speed{};    ///< Speeds, the first n used
    damp::array<T, N> force{};    ///< Force − mean at each
    size_t            n{0};       ///< Usable samples
    size_t            n_pos{0};   ///< Those at a positive speed
    size_t            points{0};  ///< Distinct speeds, v and −v two of them
    size_t            levels{0};  ///< Distinct |speed|
    T                 mean{};     ///< Mean force. The offset is always fitted, so taking it out moves only the offset, and a large one (gravity) costs a float fit no digits
    T                 v_min{};    ///< Slowest |speed|
    T                 v_max{};    ///< Fastest |speed|
    T                 rounding{}; ///< Sum of squares that rounding of the forces as given can leave
};

/** @brief Gather the samples at a nonzero speed whose speed and force are finite. */
template<typename T, size_t N>
[[nodiscard]] constexpr FrictionSamples<T, N> friction_samples(const damp::array<T, N>& speed, const damp::array<T, N>& force) {
    FrictionSamples<T, N> s{};
    T                     f_max{};
    for (size_t i = 0; i < N; ++i) {
        const T v = speed[i];
        if (!damp::isfinite(v) || !damp::isfinite(force[i]) || v == T{0}) {
            continue;
        }
        const T a = damp::abs(v);
        bool    new_level = true;
        bool    new_point = true;
        for (size_t k = 0; k < s.n; ++k) {
            if (damp::abs(damp::abs(s.speed[k]) - a) <= T{64} * eps<T>() * a) {
                new_level = false;
                new_point = new_point && (s.speed[k] > T{0}) != (v > T{0});
            }
        }
        s.levels += new_level ? size_t{1} : size_t{0};
        s.points += new_point ? size_t{1} : size_t{0};
        s.v_min = (s.n == 0) ? a : damp::min(s.v_min, a);
        s.v_max = damp::max(s.v_max, a);
        f_max = damp::max(f_max, damp::abs(force[i]));
        s.speed[s.n] = v;
        s.force[s.n] = force[i];
        s.mean += force[i];
        ++s.n;
        s.n_pos += (v > T{0}) ? size_t{1} : size_t{0};
    }
    if (s.n > 0) {
        s.mean /= static_cast<T>(s.n);
    }
    for (size_t i = 0; i < s.n; ++i) {
        s.force[i] -= s.mean;
    }
    const T ulp = T{8} * eps<T>() * f_max;
    s.rounding = static_cast<T>(s.n) * ulp * ulp;
    return s;
}

/** @brief Linear part of the friction fit at one Stribeck speed: θ = [Fc, Fs − Fc, Fv·v_max, offset − mean]. */
template<typename T>
struct FrictionLinearFit {
    ColVec<4, T> theta{};   ///< The parameters
    T            ssr{};     ///< Sum of squared residuals
    bool         ok{false}; ///< A feasible fit was found
};

/** @brief The regressors of one sample: [sign(v), sign(v)·e^{−(v/vs)²}, v/v_max, 1]. */
template<typename T>
[[nodiscard]] constexpr ColVec<4, T> friction_regressor(T v, T vs, T v_max) {
    const T sign = (v > T{0}) ? T{1} : T{-1};
    return ColVec<4, T>{sign, sign * stribeck_shape(v / vs), v / v_max, T{1}};
}

/**
 * @brief Least squares for θ = [Fc, Fs − Fc, Fv·v_max, offset − mean] at Stribeck speed @p vs, the
 *        first three ≥ 0 and the second 0 without @p with_stribeck
 *
 * Three sign constraints: every active set is tried (eight 4×4 solves on the Gram matrix) and the
 * best feasible one kept, which is the exact non-negative solution. Each one's SSR is summed from
 * its residuals, not taken as yᵀy − θᵀb, whose cancellation hides a small one in float.
 */
template<typename T, size_t N>
[[nodiscard]] constexpr FrictionLinearFit<T> friction_linear_fit(const FrictionSamples<T, N>& s, T vs, bool with_stribeck) {
    Matrix<4, 4, T> G{};
    ColVec<4, T>    b{};
    for (size_t i = 0; i < s.n; ++i) {
        const auto phi = friction_regressor(s.speed[i], vs, s.v_max);
        for (size_t r = 0; r < 4; ++r) {
            for (size_t c = 0; c < 4; ++c) {
                G(r, c) += phi[r] * phi[c];
            }
            b[r] += phi[r] * s.force[i];
        }
    }

    FrictionLinearFit<T> best{};
    for (uint8_t set = 0; set < 8; ++set) { // bit k set: parameter k is free (k < 3); the offset always is
        if (!with_stribeck && (set & 2U) != 0) {
            continue;
        }
        const auto      is_free = [set](size_t k) { return k == 3 || ((set >> k) & 1U) != 0; };
        Matrix<4, 4, T> Gs = Matrix<4, 4, T>::identity();
        Matrix<4, 1, T> bs{};
        for (size_t r = 0; r < 4; ++r) {
            if (!is_free(r)) {
                continue;
            }
            bs(r, 0) = b[r];
            for (size_t c = 0; c < 4; ++c) {
                Gs(r, c) = is_free(c) ? G(r, c) : T{0};
            }
        }
        const auto x = mat::cholesky_solve(Gs, bs);
        if (!x) {
            continue;
        }
        const ColVec<4, T> theta{x.value()};
        bool               feasible = damp::isfinite(theta[3]);
        for (size_t k = 0; k < 3; ++k) {
            feasible = feasible && damp::finite_non_negative(theta[k]);
        }
        if (!feasible) {
            continue;
        }
        T ssr{};
        for (size_t i = 0; i < s.n; ++i) {
            const T e = s.force[i] - dot(friction_regressor(s.speed[i], vs, s.v_max), theta);
            ssr += e * e;
        }
        if (!best.ok || ssr < best.ssr) {
            best = {theta, ssr, true};
        }
    }
    return best;
}

/** @brief Log-spaced grid points over the vs search range. */
inline constexpr size_t kStribeckGrid = 25;

/**
 * @brief Bounded 1-D search for ln vs minimizing the fit residual: the grid lo + i·step, then a
 * golden-section refinement between the best grid point's neighbours (fixed iteration count).
 */
template<typename T, size_t N>
[[nodiscard]] constexpr T search_stribeck_speed(const FrictionSamples<T, N>& s, T lo, T step) {
    constexpr int golden_iterations = 40; // bracket shrinks to 0.618⁴⁰ ≈ 4·10⁻⁹ of a grid step pair
    const auto    ssr_at = [&](T log_vs) {
        const auto fit = friction_linear_fit(s, damp::exp(log_vs), true);
        return fit.ok ? fit.ssr : damp::numeric_limits<T>::max();
    };
    size_t best_i = 0;
    T      best_ssr = damp::numeric_limits<T>::max();
    for (size_t i = 0; i < kStribeckGrid; ++i) {
        const T ssr = ssr_at(lo + (step * static_cast<T>(i)));
        if (ssr < best_ssr) {
            best_ssr = ssr;
            best_i = i;
        }
    }
    T       a = lo + (step * static_cast<T>(best_i > 0 ? best_i - 1 : 0));
    T       c = lo + (step * static_cast<T>(best_i + 1 < kStribeckGrid ? best_i + 1 : kStribeckGrid - 1));
    const T r = static_cast<T>(0.6180339887498949); // golden ratio conjugate
    T       x1 = c - (r * (c - a));
    T       x2 = a + (r * (c - a));
    T       f1 = ssr_at(x1);
    T       f2 = ssr_at(x2);
    for (int k = 0; k < golden_iterations; ++k) {
        if (f1 < f2) {
            c = x2;
            x2 = x1;
            f2 = f1;
            x1 = c - (r * (c - a));
            f1 = ssr_at(x1);
        } else {
            a = x1;
            x1 = x2;
            f1 = f2;
            x2 = a + (r * (c - a));
            f2 = ssr_at(x2);
        }
    }
    if (damp::min(f1, f2) > best_ssr) {
        return lo + (step * static_cast<T>(best_i));
    }
    return (f1 < f2) ? x1 : x2;
}

} // namespace detail

/**
 * @brief Fit the steady friction curve F(v) = (Fc + (Fs − Fc)·e^{−(v/vs)²})·sign(v) + Fv·v + offset.
 *
 * For a fixed Stribeck speed @f$ v_s @f$ the curve is linear in @f$ F_c @f$,
 * @f$ F_s - F_c @f$, @f$ F_v @f$ and the offset, so those come from a least-squares solve
 * (with @f$ F_c,\ F_s - F_c,\ F_v \ge 0 @f$ enforced exactly). @f$ v_s @f$ is the one
 * nonlinear parameter: a 1-D search over it, a log-spaced grid from half the slowest to the
 * fastest measured speed, then a golden-section refinement around the best grid point — a
 * fixed number of evaluations, so the cost is bounded and there is nothing to diverge. The
 * error is least squares throughout, so zero-mean noise averages out; more points at low
 * speed sharpen @f$ v_s @f$.
 *
 * A Stribeck dip is reported only when the data resolve it: measured speeds on both sides
 * of @f$ v_s @f$, and a fit enough better than the curve without a dip to pay for its two
 * extra parameters (Bayesian information criterion). Otherwise — the dip is below the
 * slowest measurement, or what looks like one is noise — the curve has none:
 * @f$ F_s = F_c @f$. A resolved dip also needs measured speeds past @f$ 2 v_s @f$, where the
 * Stribeck term has fallen below 2 % of @f$ F_s - F_c @f$: without data in the Coulomb regime
 * @f$ F_c @f$ and @f$ F_v @f$ are not identifiable, and the fit fails (singular). On
 * dip-free data the noise draws that pass the information criterion (about 1/n of them)
 * report a dip, or fail when their @f$ v_s @f$ lies above half the fastest speed.
 *
 * Samples at zero speed or not finite are skipped (at rest the force is anything up to the
 * breakaway level, which is not a steady-sliding measurement).
 *
 * @param speed sliding speeds (both directions; any unit)
 * @param force steady friction force or torque at each speed (the effort to hold the speed)
 * @return @ref FrictionFitResult
 *
 * @par Errors
 * - `invalid_parameter`: fewer than two usable samples in a direction, or five in all.
 * - `singular`: one speed alone in each direction, which cannot tell Fc from Fv; a Stribeck dip with no speed
 *   past it, or on fewer than four speeds or five counted with their direction, which fit any vs; or a dip down
 *   to Fc = 0, which no friction model has.
 *
 * @see "Friction Models and Friction Compensation" (Olsson, Åström, Canudas de Wit, Gäfvert,
 *      Lischinsky, 1998), Eur. J. Control 4(3) — the static map and its steady-velocity identification
 */
template<typename T, size_t N>
[[nodiscard]] constexpr FrictionFitResult<T> fit_friction(const damp::array<T, N>& speed, const damp::array<T, N>& force) {
    using Result = FrictionFitResult<T>;
    const auto s = detail::friction_samples(speed, force);
    if (s.n_pos < 2 || s.n - s.n_pos < 2 || s.n < 5) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    if (s.points < 3) {
        return detail::refused<Result>(DesignStatus::singular); // one speed a direction: Fc, Fv and the offset from two forces
    }

    const T lo = damp::log(s.v_min / T{2});
    const T step = (damp::log(s.v_max) - lo) / static_cast<T>(detail::kStribeckGrid - 1);
    const T log_vs = detail::search_stribeck_speed(s, lo, step);

    // Keep the dip only if the data resolve it: vs above the search range's bottom, Fs > Fc, more
    // than rounding explained, and the two extra parameters (Fs − Fc, vs) earning their keep by the
    // Bayesian information criterion, n·ln(SSR₀/SSR₁) > 2·ln n; otherwise they are fitting noise.
    // One without data past 2·vs (where e^{−(v/vs)²} < 2 %) leaves Fc and Fv unidentified, and one on
    // fewer speeds than parameters (Fc, Fs, vs, Fv; with the offset, v and −v apart) leaves vs so: refuse.
    const T    vs = damp::exp(log_vs);
    const T    n = static_cast<T>(s.n);
    const T    edge = static_cast<T>(0.01) * step; // within 1% of a grid step of the range's bottom
    const auto with_dip = detail::friction_linear_fit(s, vs, true);
    const auto without = detail::friction_linear_fit(s, vs, false);
    const bool dip = with_dip.ok && !(log_vs - lo < edge) && with_dip.theta[1] > T{0} && without.ssr > s.rounding
                  && without.ssr > with_dip.ssr * damp::exp(T{2} * damp::log(n) / n);
    if (dip && (s.v_max < T{2} * vs || s.levels < 4 || s.points < 5)) {
        return detail::refused<Result>(DesignStatus::singular);
    }
    const auto& fit = dip ? with_dip : without;
    if (!fit.ok) {
        return detail::refused<Result>(DesignStatus::singular);
    }

    Result result{};
    result.params.Fc = fit.theta[0];
    result.params.Fs = dip ? fit.theta[0] + fit.theta[1] : fit.theta[0];
    result.params.vs = vs;
    result.params.Fv = fit.theta[2] / s.v_max;
    result.offset = fit.theta[3] + s.mean;
    result.rms_residual = damp::sqrt(fit.ssr / n);
    const bool usable = damp::isfinite(result.rms_residual) && damp::isfinite(result.offset) && result.params.valid();
    return detail::set_status(result, usable ? DesignStatus::ok : DesignStatus::singular);
}

} // namespace damp::design
