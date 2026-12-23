// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file input_shaper.hpp
 * @brief Designs and runs input shapers, which filter a command so that a flexible mode is left at rest: `design::input_shaper`, `InputShaper`.
 *
 * A shaper splits each move of the command into a few, timed to the mode so that the vibrations they start cancel. It
 * needs no sensor and no estimator, only the mode's frequency and damping: for a gantry, a crane's payload, or a
 * pick-and-place arm. It delays the command by its longest impulse:
 *
 * | Sequence | Impulses | Delay, in damped periods | Robustness to an error in the frequency |
 * | --- | --- | --- | --- |
 * | `design::ZV` | 2 | ½ | least |
 * | `design::ZVD` | 3 | 1 | good |
 * | `design::ZVDD` | 4 | 1½ | best |
 * | `design::EI` | 3 | 1, or a little less for a damped mode | better than ZVD's, for a small vibration that is always left |
 */

#include "damp/backend.hpp"
#include "damp/design/detail/binomial.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/filters/detail/ring.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/trajectory/trajectory_types.hpp"

namespace damp::design {

/**
 * @struct FlexibleMode
 * @brief Describes the second-order mode an input shaper leaves at rest.
 */
template<typename T = double>
struct FlexibleMode {
    T omega_n{T{0}};       ///< Natural frequency ωn [rad/s] (> 0): √(k/m) of a mass on a spring, √(g/L) of a load on a cable
    T damping_ratio{T{0}}; ///< Damping ratio ζ ∈ [0, 1): 0, left out, is an undamped mode
};

/**
 * @brief Shapes with 2 impulses, the shortest sequence that leaves the mode at rest: half a damped period long, and the least robust to an error in the frequency.
 *
 * ZV is short for zero vibration.
 */
struct ZV {
    static constexpr size_t impulses = 2; ///< Impulses of the sequence
};

/**
 * @brief Shapes with 3 impulses over one damped period, so the residual vibration's derivative in the frequency is zero too.
 *
 * ZVD is short for zero vibration and derivative.
 */
struct ZVD {
    static constexpr size_t impulses = 3; ///< Impulses of the sequence
};

/**
 * @brief Shapes with 4 impulses over a period and a half, so two derivatives of the residual vibration are zero: the most robust to the frequency, and the longest.
 *
 * ZVDD is short for zero vibration and two derivatives.
 */
struct ZVDD {
    static constexpr size_t impulses = 4; ///< Impulses of the sequence
};

/**
 * @brief Shapes with 3 impulses over about one damped period, and lets a small vibration through at the mode's frequency for a wider band around it.
 *
 * EI is short for extra-insensitive, to an error in the frequency.
 *
 * The vibration left peaks at the tolerance V at the mode's frequency, falls to zero at one frequency on each side of
 * it, and stays at most V over the whole band around them. Damping widens the band.
 *
 * V is at most half the mode's own overshoot to a step, @f$ e^{-\pi\zeta/\sqrt{1-\zeta^2}}/2 @f$: 0.5 at ζ = 0, 0.18 at
 * ζ = 0.3, 0.08 at ζ = 0.5, and 0.02 at ζ = 0.7. ZV, ZVD, and ZVDD take any damping.
 */
template<typename T = double>
struct EI {
    static constexpr size_t impulses = 3;    ///< Impulses of the sequence
    T                       tolerance{T{0}}; ///< Residual vibration V let through, as a fraction of the unshaped one: up to half the mode's overshoot, and given (0.05 is usual)
};

namespace detail {

/** @brief Whether @p S is an EI of some scalar. */
template<typename S>
inline constexpr bool is_ei = false;
template<typename T>
inline constexpr bool is_ei<EI<T>> = true;

/** @brief A spec design::input_shaper takes: ZV, ZVD, ZVDD, or EI. */
template<typename S>
concept ShaperSpec = damp::is_same_v<S, ZV> || damp::is_same_v<S, ZVD> || damp::is_same_v<S, ZVDD> || is_ei<S>;

/**
 * @brief The unknowns of an EI shaper: its impulses as angles φ = ωd·t of the mode, and its two zeros.
 *
 * An impulse's weight is its vibration at the mode's frequency, Aᵢ·e^(c·φᵢ) with c = ζ/√(1 − ζ²), over the first's:
 * (1, 2, 1) for a ZVD at any damping. The zeros are frequencies relative to the mode's. The weights are held as
 * logarithms and the upper zero as its inverse, in which Newton's method converges from further away.
 */
template<typename T>
struct EiShape {
    T log_weight2{0}; ///< Second impulse's weight, its logarithm
    T log_weight3{0}; ///< Third impulse's
    T phi2{0};        ///< Second impulse's angle [rad]
    T phi3{0};        ///< Third impulse's angle [rad]
    T low{0};         ///< The zero below the mode's frequency
    T high_inv{0};    ///< 1 over the zero above it

    /** @brief Whether its times increase and it has a zero on each side of the mode's frequency. */
    [[nodiscard]] constexpr bool ordered() const {
        return phi2 > T{0} && phi3 > phi2 && low > T{0} && low < T{1} && high_inv > T{0} && high_inv < T{1};
    }

    /** @brief ΣAᵢ on the weights' scale at the last impulse, e^(c·φ₃)·Σwᵢ·e^(−c·φᵢ), which the vibration left is a fraction of. */
    [[nodiscard]] constexpr T unshaped(T c) const {
        return damp::exp(c * phi3) + damp::exp(log_weight2 + (c * (phi3 - phi2))) + damp::exp(log_weight3);
    }
};

/** @brief ε² of the EI at a small V, whose zeros are at 1 ± ε: the ZVD's vibration there, (1 + c²)·(π·ε·K/(1 + K))² with K = e^(−π·c), is V. */
template<typename T>
[[nodiscard]] constexpr T ei_spread(T V, T c) {
    const T K = damp::exp(-damp::numbers::pi_v<T> * c);
    const T r = (T{1} + K) / (damp::numbers::pi_v<T> * K);
    return V * r * r / (T{1} + (c * c));
}

/** @brief The EI at a small V: the ZVD moved so that its double zero opens to 1 ± ε, with an error of O(ε⁴). A larger ε is a start for Newton's method. */
template<typename T>
[[nodiscard]] constexpr EiShape<T> ei_near_zvd(T e2, T c) {
    constexpr T kPi = damp::numbers::pi_v<T>;
    const T     q = kPi * kPi * e2;
    const T     d3 = c * ((T{2} * kPi * e2) - (c * q));
    const T     middle = T{1} + (c * kPi * e2 / T{2});
    const T     e = damp::sqrt(e2);
    return {
        .log_weight2 = damp::log(damp::max(T{2} + d3 - (q * (T{1} - (c * c))), static_cast<T>(0.1))),
        .log_weight3 = damp::log(damp::max(T{1} + d3, static_cast<T>(0.1))),
        .phi2 = kPi + (c * q / T{2}),
        .phi3 = (T{2} * kPi) - (c * q),
        .low = middle - e,
        .high_inv = T{1} / (middle + e),
    };
}

/** @brief e^(re + j·im). */
template<typename T>
[[nodiscard]] constexpr complex<T> ei_phasor(T re, T im) {
    const T    size = damp::exp(re);
    const auto sc = damp::sincos(im);
    return {size * sc.cos, size * sc.sin};
}

/** @brief The six conditions of an EI, f = 0, and their Jacobian in EiShape's order. */
template<typename T>
struct EiConditions {
    Matrix<6, 6, T> J{}; ///< ∂f over the unknowns
    ColVec<6, T>    f{}; ///< What each condition misses by

    /** @brief Fills rows @p row and row + 1: no vibration at w times the mode's frequency, the unknown @p zero, in which w's derivative is @p dw. */
    constexpr void vibration_zero(size_t row, size_t zero, const EiShape<T>& x, T c, T w, T dw) {
        const complex<T> j{T{0}, T{1}};
        const T          g = c * (w - T{1});
        const T          t1 = damp::exp(-g * x.phi3); // each term over e^(g·φ₃), so that none grows with w
        const complex<T> t2 = ei_phasor(x.log_weight2 + (g * (x.phi2 - x.phi3)), w * x.phi2);
        const complex<T> t3 = ei_phasor(x.log_weight3, w * x.phi3);
        const complex<T> sum = t2 + t3 + t1;

        damp::array<complex<T>, 6> d{t2, t3, t2 * complex<T>{g, w}, (j * t3 * w) - (g * (t2 + t1))};
        d[zero] = dw * ((t2 * complex<T>{c * (x.phi2 - x.phi3), x.phi2}) + (j * t3 * x.phi3) - (c * x.phi3 * t1));
        f[row] = sum.real();
        f[row + 1] = sum.imag();
        for (size_t i = 0; i < 6; ++i) {
            J(row, i) = d[i].real();
            J(row + 1, i) = d[i].imag();
        }
    }

    /** @brief Fills rows 4 and 5: at the mode's frequency the vibration is @p V and its slope is zero. Both are over the vibration allowed, for a V of any size. */
    constexpr void vibration_peak(const EiShape<T>& x, T c, T V) {
        const complex<T> j{T{0}, T{1}};
        const complex<T> p{c, T{1}};
        const complex<T> t2 = ei_phasor(x.log_weight2, x.phi2);
        const complex<T> t3 = ei_phasor(x.log_weight3, x.phi3);
        const complex<T> k2 = (p * x.phi2) - (c * x.phi3);
        const complex<T> sum = t2 + t3 + T{1};
        const complex<T> slope = (t2 * k2) + (j * t3 * x.phi3) - (c * x.phi3);

        const T allowed = V * x.unshaped(c);
        const T allowed2 = V * damp::exp(x.log_weight2 + (c * (x.phi3 - x.phi2)));
        const T allowed3 = V * damp::exp(x.log_weight3);

        const damp::array<complex<T>, 4> d_sum{t2, t3, j * t2, j * t3};
        const damp::array<complex<T>, 4> d_slope{t2 * k2, j * t3 * x.phi3, t2 * ((j * k2) + p), (t3 * complex<T>{-x.phi3, T{1}}) - (c * (t2 + T{1}))};
        const damp::array<T, 4>          d_allowed{allowed2, allowed3, -c * allowed2, c * (allowed - allowed3)};

        const complex<T> u = sum.conj() / allowed;
        const complex<T> v = slope.conj() / allowed;
        f[4] = (u * sum).real() - allowed;
        f[5] = (u * slope).real();
        for (size_t i = 0; i < 4; ++i) {
            J(4, i) = T{2} * ((u * d_sum[i]).real() - d_allowed[i]);
            J(5, i) = ((u * d_slope[i]) + (v * d_sum[i])).real();
        }
    }
};

/**
 * @brief Solves the EI's conditions at @p V by Newton's method from @p x: nullopt where the steps stop shrinking or leave the EIs.
 *
 * It stops at a step of @p enough. With 0 it stops one step after one of √ε or less, which leaves rounding.
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<EiShape<T>> ei_newton(EiShape<T> x, T c, T V, T enough) {
    T last{0};
    for (size_t i = 0; i < 10 && x.ordered(); ++i) {
        EiConditions<T> at{};
        const T         high = T{1} / x.high_inv;
        at.vibration_zero(0, 4, x, c, x.low, T{1});
        at.vibration_zero(2, 5, x, c, high, -high * high);
        at.vibration_peak(x, c, V);
        const auto step = mat::solve(at.J, at.f);
        if (!step) {
            return damp::nullopt;
        }
        T    size{0};
        bool finite = true;
        for (size_t k = 0; k < 6; ++k) {
            finite = finite && damp::isfinite((*step)(k, 0));
            size = damp::max(size, damp::abs((*step)(k, 0)));
        }
        const bool settled = i > 0 && last <= damp::sqrt(eps<T>());
        if (!finite || (i > 0 && !settled && size > static_cast<T>(0.7) * last)) {
            return damp::nullopt;
        }
        last = size;

        const T scale = T{2} / damp::max(size, T{2}); // no unknown moves by more than 2
        x.log_weight2 -= scale * (*step)(0, 0);
        x.log_weight3 -= scale * (*step)(1, 0);
        x.phi2 -= scale * (*step)(2, 0);
        x.phi3 -= scale * (*step)(3, 0);
        x.low -= scale * (*step)(4, 0);
        x.high_inv -= scale * (*step)(5, 0);
        if (settled || size <= enough) {
            return x.ordered() ? damp::optional<EiShape<T>>{x} : damp::nullopt;
        }
    }
    return damp::nullopt;
}

/**
 * @brief Solves for the EI of a mode with c = ζ/√(1 − ζ²) and a tolerance @p V up to half its overshoot, or returns nullopt.
 *
 * Newton's method starts from ei_near_zvd at the largest tolerance up to V that it is close at. From there it goes to V in
 * steps of the tolerance, each from the last one's solution, halved when one fails and up to doubled when one holds.
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<EiShape<T>> ei_shape(T c, T V) {
    constexpr T kNear = static_cast<T>(0.2); // the ε² the first solve starts at
    const T     e2 = ei_spread(V, c);
    if (e2 * (T{1} + (c * c)) * T{8} <= damp::sqrt(eps<T>())) {
        return ei_near_zvd(e2, c); // exact to rounding
    }
    damp::optional<EiShape<T>> solved{};
    T                          solved_at{0};
    T                          next = damp::min(V, V * (kNear / e2));
    for (size_t solves = 0; solves < 24; ++solves) {
        const bool       final = next >= V;
        const EiShape<T> start = solved ? *solved : ei_near_zvd(ei_spread(next, c), c);
        const auto       x = ei_newton(start, c, next, final ? T{0} : static_cast<T>(0.01));
        if (x && final) {
            return x;
        }
        if (x) {
            const T reach = next + (T{2} * (next - solved_at));
            solved = x;
            solved_at = next;
            next = damp::min(reach, V);
        } else {
            next = (solved_at + next) / T{2};
        }
    }
    return damp::nullopt;
}

/** @brief Whether an EI's impulses leave at most @p V of the unshaped vibration at the mode's frequency, to rounding. */
template<typename T>
[[nodiscard]] constexpr bool ei_holds(const EiShape<T>& x, T c, T V) {
    const T unshaped = x.unshaped(c);
    const T left = damp::abs(ei_phasor(x.log_weight2, x.phi2) + ei_phasor(x.log_weight3, x.phi3) + T{1});
    return left <= (V * unshaped) + (T{32} * eps<T>() * (T{1} + damp::exp(x.log_weight2) + damp::exp(x.log_weight3)));
}

} // namespace detail

/**
 * @brief Holds an input shaper's impulses, their amplitudes and delays.
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] InputShaperResult {

    static constexpr size_t kMaxImpulses = 4; ///< Impulses of the longest sequence, ZVDD

    damp::array<T, kMaxImpulses>      amplitudes{}; ///< Impulse amplitudes (sum to 1)
    damp::array<T, kMaxImpulses>      times{};      ///< Impulse times [s]
    damp::array<size_t, kMaxImpulses> delays{};     ///< Sample delays = round(times/Ts)

    size_t       count{0};                            ///< Number of active impulses
    T            Ts{T{0}};                            ///< Command sample time [s]
    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the longest delay in samples, the latency the shaper adds. */
    [[nodiscard]] constexpr size_t max_delay() const { return (count == 0) ? 0 : delays[count - 1]; }

    /** @brief Converts the design to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr InputShaperResult<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs the shaper for one mode, sampled at Ts.
 *
 * Designs an input shaper, a feedforward filter on a command that leaves a lightly damped mode, such as a
 * swinging payload or a flexible gantry, at rest at the end of a move.
 *
 * @code
 * constexpr auto kShaper = design::input_shaper({.omega_n = 12.0, .damping_ratio = 0.05}, kTs, design::ZVD{});
 * static constinit Law<kShaper, float> shaper;
 *
 * shaper.reset(position);                   // once: a shaper of an absolute position starts there
 * const float command = shaper.step(target); // each tick
 * @endcode
 *
 * The shaped command reaches a constant target exactly. Each impulse falls on the nearest sample.
 *
 * @tparam T      Scalar type
 * @param mode    The mode: its natural frequency [rad/s] and its damping ratio
 * @param Ts      Sample time of the command [s], at most half a period of the mode
 * @param shaper  The sequence: `ZV{}`, `ZVD{}`, `ZVDD{}`, or `EI{.tolerance = V}`
 * @return The design, an @ref InputShaperResult with amplitudes that sum to 1 and delays in whole samples.
 *
 * @par Errors
 * - `invalid_sample_time`: a Ts that is not positive and finite.
 * - `invalid_parameter`: a natural frequency, a damping ratio, or a tolerance outside its range, or a half period under one sample.
 *   An `EI`'s tolerance is in its range up to half the mode's overshoot, K/2.
 * - `not_converged`: the impulses of an `EI` were not found, or leave more than its tolerance.
 *
 * @par Algorithm
 * ZV, ZVD, and ZVDD place their impulses half a damped period @f$ \pi/(\omega_n\sqrt{1-\zeta^2}) @f$ apart. With
 * @f$ K = e^{-\zeta\pi/\sqrt{1-\zeta^2}} @f$, their amplitudes go as the coefficients of
 * @f$ (1 + Kz)^n @f$ for n = 1, 2, and 3, exact at any damping.
 *
 * EI's amplitudes and times solve its conditions at the mode's own damping: the residual vibration
 * @f[ V(\omega) = e^{-\zeta\omega t_3}\left|\sum_i A_i\,e^{\zeta\omega t_i}\,e^{j\omega\sqrt{1-\zeta^2}\,t_i}\right| @f]
 * equals the tolerance with zero slope at @f$ \omega_n @f$, and is zero at one frequency below it and one above. An
 * undamped mode's are @f$ (1+V)/4,\ (1-V)/2,\ (1+V)/4 @f$ half a period apart. Newton's method solves for a
 * damped one's, from the shaper's expansion about ZVD at a small tolerance and then, where V is far from it, in steps of
 * the tolerance. The number of steps is capped, and the residual at @f$ \omega_n @f$ is then checked against V. No
 * three impulses meet the conditions much past @f$ V = K @f$.
 *
 * @see "Preshaping Command Inputs to Reduce System Vibration" (Singer & Seering, 1990), https://doi.org/10.1115/1.2894142
 * @see "Residual Vibration Reduction Using Vector Diagrams to Generate Shaped Inputs" (Singhose, Seering & Singer, 1994), https://doi.org/10.1115/1.2919428
 * @see "Minimizing Structural Vibrations with Input Shaping" (Convolve, Inc., 1995), NASA CR-189439, the conditions of an EI with any number of humps, https://ntrs.nasa.gov/citations/19950024365
 */
template<typename T = double, detail::ShaperSpec Shaper>
[[nodiscard]] constexpr InputShaperResult<T> input_shaper(const FlexibleMode<T>& mode, T Ts, const Shaper& shaper) {
    static_assert(Shaper::impulses <= InputShaperResult<T>::kMaxImpulses);
    InputShaperResult<T> result{};
    const T              damping = mode.damping_ratio;
    const bool           in_domain = damp::finite_positive(mode.omega_n) && damp::finite_non_negative(damping) && (damping < T{1});
    const DesignStatus   inputs = detail::checked_status(damp::finite_positive(Ts), in_domain);
    if (inputs != DesignStatus::ok) {
        return detail::refused<InputShaperResult<T>>(inputs);
    }

    const T root = damp::sqrt(T{1} - (damping * damping));
    const T wd = mode.omega_n * root;
    const T half_period = damp::numbers::pi_v<T> / wd; // Td/2

    // Under one sample the impulses fall on the same one; past 2³¹ a delay no longer fits a 32-bit size_t.
    const T half_period_samples = half_period / Ts;
    if (!damp::isfinite(half_period_samples) || half_period_samples < T{1} || half_period_samples * T{3} > T{2147483648.0}) {
        return detail::refused<InputShaperResult<T>>(DesignStatus::invalid_parameter);
    }

    const T c = damping / root;
    const T K = damp::exp(-c * damp::numbers::pi_v<T>); // the mode's overshoot to a step
    result.count = Shaper::impulses;
    if constexpr (detail::is_ei<Shaper>) {
        const T V = static_cast<T>(shaper.tolerance);
        if (!damp::finite_positive(V) || V > K / T{2}) {
            return detail::refused<InputShaperResult<T>>(DesignStatus::invalid_parameter);
        }
        const auto x = detail::ei_shape(c, V);
        if (!x || !detail::ei_holds(*x, c, V)) {
            return detail::refused<InputShaperResult<T>>(DesignStatus::not_converged);
        }
        result.amplitudes = {T{1}, damp::exp(x->log_weight2 - (c * x->phi2)), damp::exp(x->log_weight3 - (c * x->phi3)), T{0}};
        result.times = {T{0}, x->phi2 / wd, x->phi3 / wd, T{0}};
    } else { // the n impulses of (1 + K·z⁻¹)ⁿ⁻¹
        T power{1};
        for (size_t i = 0; i < result.count; ++i) {
            result.amplitudes[i] = detail::binomial<T>(result.count - 1, i) * power;
            result.times[i] = static_cast<T>(i) * half_period;
            power *= K;
        }
    }

    // Normalize amplitudes to unity DC gain and compute integer sample delays.
    T sum = T{0};
    for (size_t i = 0; i < result.count; ++i) {
        sum += result.amplitudes[i];
    }
    for (size_t i = 0; i < result.count; ++i) {
        result.amplitudes[i] /= sum;
        result.delays[i] = static_cast<size_t>((result.times[i] / Ts) + static_cast<T>(0.5));
    }
    result.Ts = Ts;
    detail::set_status(result, DesignStatus::ok);
    return result;
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, detail::ShaperSpec Shaper>
constexpr auto input_shaper(const FlexibleMode<T>& mode, const Shaper& shaper) {
    detail::refuse_without_ts<T, Shaper>();
    return input_shaper(mode, T{0}, shaper);
}

} // namespace damp::design

namespace damp::detail {

/** @brief An InputShaper's impulses: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. None, in a shaper without a design. */
template<typename T>
struct ShaperSet {
    size_t                 count{0};     ///< Impulses in use
    damp::array<T, 4>      amplitudes{}; ///< Their amplitudes
    damp::array<size_t, 4> delays{};     ///< Their delays in samples, the last the longest
};

/** @brief The impulses of the design @p r: nullopt for a failed one, or one whose longest delay is past @p max_delay. */
template<typename T>
[[nodiscard]] constexpr damp::optional<ShaperSet<T>> shaper_set(const design::InputShaperResult<T>& r, size_t max_delay) {
    if (!r.success || r.max_delay() > max_delay) {
        return damp::nullopt;
    }
    return ShaperSet<T>{.count = r.count, .amplitudes = r.amplitudes, .delays = r.delays};
}

} // namespace damp::detail

namespace damp::trajectory {

namespace detail {
using ::damp::detail::gain_store_t; ///< The core's choice of a runtime's gain store, named once in the trajectory pack
using ::damp::detail::ring_back;    ///< The core's ring index, named once in the trajectory pack
using ::damp::detail::ring_next;    ///< The same
using ::damp::detail::shaper_set;   ///< A design's impulses, checked: its Law's family reads them too
using ::damp::detail::ShaperSet;    ///< The set they are
} // namespace detail

/**
 * @ingroup trajectory
 * @brief Shapes a command stream so that a flexible mode is left at rest.
 *
 * `step(command)` returns the shaped command each tick. The Law of a `constexpr` design sizes its delay line
 * from the design's longest delay:
 * @code
 * static constexpr auto kShaper = design::input_shaper({.omega_n = 12.0, .damping_ratio = 0.05}, kTs, design::ZVD{});
 * static constinit Law<kShaper, float> shaper;
 * @endcode
 * A design made at start-up, or a mode that moves, names the longest delay it may have:
 * `InputShaper<800, float> shaper{res.as<float>()};`. A design past that is refused, and the shaper then passes
 * the command through.
 *
 * @tparam MaxDelay Maximum impulse delay in samples the buffer can hold
 * @tparam T        Scalar type (float or double)
 * @tparam Gains    Where the impulses live: void, the default, for members, or the constants of a
 *                  `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<size_t MaxDelay, typename T = float, typename Gains = void>
class InputShaper {
    using Store = detail::gain_store_t<Gains, detail::ShaperSet<T>>; ///< The impulses' storage
    static constexpr bool kHeld = !Store::constant;                  ///< They are members: set_gains changes them

public:
    static constexpr size_t kBufferLength = MaxDelay + 1; ///< Samples of the delay line

    /** @brief Constructs a shaper with no design, which passes the command through. */
    constexpr InputShaper() = default;

    /**
     * @brief Constructs a shaper from its design, its delay line at 0 (see reset()).
     *
     * Under constant evaluation a failed design, or one whose longest delay exceeds
     * MaxDelay, does not compile; at run time either leaves the shaper a pass-through.
     */
    constexpr explicit InputShaper(const design::InputShaperResult<T>& design) {
        if constexpr (kHeld) {
            if (detail::design_runs(design.success, design.status)) {
                // invalid_parameter: the buffer cannot hold the longest delay, raise MaxDelay
                (void)detail::design_runs(set_gains(design), ::damp::design::DesignStatus::invalid_parameter);
            }
        } else {
            (void)detail::design_runs(design.success, design.status);
        }
    }

    /**
     * @brief Replaces the design, for a mode that moved (a payload picked up), and keeps the delay line.
     *
     * Refused (false, nothing changed) for a failed design or one whose longest delay exceeds MaxDelay.
     */
    [[nodiscard]] constexpr bool set_gains(const design::InputShaperResult<T>& design)
        requires kHeld
    {
        const auto set = detail::shaper_set(design, MaxDelay);
        if (!set) {
            return false;
        }
        k_.set = *set;
        return true;
    }

    /** @brief Shapes one sample of the command. */
    constexpr T step(T command) {
        if (!valid()) {
            return command;
        }
        buffer_[head_] = command;
        T out{0};
        for (size_t i = 0; i < k_->count; ++i) {
            out += k_->amplitudes[i] * buffer_[detail::ring_back(head_, k_->delays[i], MaxDelay)];
        }
        head_ = detail::ring_next(head_, MaxDelay);
        return out;
    }

    /** @brief Returns true when a design is installed: a shaper without one passes the command through. */
    [[nodiscard]] constexpr bool valid() const { return k_->count > 0; }

    /** @brief Clears the delay line to 0, which suits an incremental stream (a velocity, a delta). */
    constexpr void reset() { static_cast<void>(reset(T{0})); } // 0 is finite

    /**
     * @brief Fills the delay line with a command, so that it passes unchanged from the next sample.
     *
     * Seed an absolute position stream with the current position.
     *
     * @return True when it restarted. False, with nothing changed, for a command that is not finite.
     */
    [[nodiscard]] constexpr bool reset(T command) {
        if (!damp::isfinite(command)) {
            return false;
        }
        for (T& v : buffer_) {
            v = command;
        }
        head_ = 0;
        return true;
    }

private:
    damp::array<T, kBufferLength> buffer_{}; ///< The delay line, a ring
    size_t                        head_{0};  ///< Its next slot
    [[no_unique_address]] Store   k_{};      ///< The impulses: members, or no storage on a `constexpr` design's Law<kRes, T>
};

} // namespace damp::trajectory

namespace damp::detail {

/** @brief The longest delay of an input shaper's Law: the design's. One made at start-up has none to give the type, and does not compile. */
template<const auto& Res>
[[nodiscard]] consteval size_t shaper_capacity() {
    if constexpr (constant_design<Res>) {
        return Res.max_delay();
    } else {
        static_assert(
            constant_design<Res>,
            "Law<kRes, T> sizes an input shaper's delay line from a constexpr design. One made at start-up names the longest delay it may have: "
            "trajectory::InputShaper<MaxDelay, T> shaper{kRes.as<T>()};"
        );
        return 0;
    }
}

/** @brief An input shaper's design deploys as InputShaper, its delay line as long as the design's longest delay. */
template<typename U>
struct law_family<design::InputShaperResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = trajectory::InputShaper<shaper_capacity<Res>(), T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() { return shaper_set(damp::as<T>(Res), Res.max_delay()); }
};

} // namespace damp::detail
