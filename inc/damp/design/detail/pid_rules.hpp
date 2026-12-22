// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/pid_design.hpp"

/**
 * @file pid_rules.hpp
 * @brief The math of design::pid's rules: SIMC, AMIGO, the loop-shaping fit and its certificate,
 *        and the pole placements, each from a model's numbers to continuous gains or the reason
 *        there are none
 *
 * design::pid (design/pid_design.hpp) reads the model, the rule and the options, calls one of
 * these, and deploys the gains at Ts with the options' filter, weights, tracking time and limits.
 * Every function here takes scalars and systems, not the public model and rule types, and
 * refuses what it cannot tune through PIDTuning's status, with zero gains.
 */

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/detail/sampled_loop.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/shown_modes.hpp"
#include "damp/design/fopdt.hpp"
#include "damp/design/measurement_filter.hpp"
#include "damp/design/stability.hpp"
#include "damp/design/status.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zpk.hpp"

// Arduino.h defines PI as a macro, which would rewrite PIDMode::PI: set aside for this header.
#pragma push_macro("PI")
#undef PI

namespace damp::design::detail {

/** @brief A rule's continuous gains, or why it has none (zero gains). */
template<typename T>
struct PIDTuning {
    PIDGains<T>  gains{};                  ///< Kp, Ki, Kd, and the Tf, b, c a rule sets itself
    bool         success{true};            ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::ok}; ///< ok, or why the rule refused the model
};

/** @brief A rule's gains, accepted. */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> tuned(const PIDGains<T>& gains) {
    return PIDTuning<T>{.gains = gains};
}

/** @brief Refused because a model or rule number is outside its domain (K = 0, L < 0, τ ≤ 0, …). */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> pid_invalid() {
    return refused<PIDTuning<T>>(DesignStatus::invalid_parameter);
}

/** @brief A static gain K that is finite and nonzero (either sign). */
template<typename T>
[[nodiscard]] constexpr bool valid_static_gain(T K) {
    return damp::isfinite(K) && (K != T{0});
}

// ============================================================================
// SIMC
// ============================================================================

/**
 * @brief SIMC gains on the FOPDT model K·e^{−Ls}/(τs + 1)
 *
 * The SIMC PI rule, from the direct synthesis of a first-order closed loop e^{−Ls}/(τ_c s + 1):
 * @f[
 *   K_p = \frac{\tau}{K(\tau_c + L)}, \qquad T_i = \min\big(\tau,\ 4(\tau_c + L)\big), \qquad K_i = K_p/T_i .
 * @f]
 * τ_c is the one tuning number: τ_c = L is the rule's own choice, which design::pid gives where it is
 * left out, tight control with good robustness, and a larger τ_c is slower and more robust. The min keeps the integral fast enough
 * to reject an input disturbance on a lag-dominant plant (τ ≫ L). P mode is the PI's Kp without
 * the integrator. The derivative of the PD and PID modes, K_d = K_p·L/2, is not SIMC's (which adds
 * τ_D = τ₂ only for a second-order plant): it is a dead-time heuristic, and 0 at L = 0.
 *
 * Refused with invalid_parameter if K is 0 or not finite, L < 0, τ ≤ 0, τ_c + L ≤ 0, or a number
 * is not finite.
 *
 * @see "Simple analytic rules for model reduction and PID controller tuning" (Skogestad, 2003),
 *      J. Process Control 13(4)
 */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> simc_gains(T K, T L, T tau, T tau_c, PIDMode mode) {
    const T den = tau_c + L;
    if (!valid_static_gain(K) || !damp::finite_non_negative(L) || !damp::finite_positive(tau) || !damp::isfinite(tau_c)
        || !damp::finite_positive(den)) {
        return pid_invalid<T>();
    }
    PIDGains<T> g{};
    g.Kp = tau / (K * den);
    if (mode == PIDMode::PI || mode == PIDMode::PID) {
        const T Ti = (tau < T{4} * den) ? tau : T{4} * den; // both > 0
        g.Ki = g.Kp / Ti;
    }
    if (mode == PIDMode::PD || mode == PIDMode::PID) {
        g.Kd = g.Kp * L / T{2};
    }
    if (!damp::isfinite(g.Kp) || !damp::isfinite(g.Ki) || !damp::isfinite(g.Kd)) {
        return pid_invalid<T>();
    }
    return tuned(g);
}

// ============================================================================
// AMIGO
// ============================================================================

/**
 * @brief The AMIGO PI on the FOPDT model K·e^{−Ls}/(τs + 1)
 *
 * The PI rule Åström and Hägglund fitted to designs that maximize integral gain under a
 * robustness constraint (M_s ≈ 1.4) over a test batch of process models:
 * @f[
 *   K_p = \frac{0.15}{K} + \Big(0.35 - \frac{L\tau}{(L + \tau)^2}\Big)\frac{\tau}{K L}, \qquad
 *   T_i = 0.35 L + \frac{13 L \tau^2}{\tau^2 + 12 L\tau + 7 L^2}, \qquad K_i = K_p/T_i .
 * @f]
 * The bracket is at least 0.1 (Lτ/(L + τ)² ≤ ¼), so K_p and K_i take K's sign, and T_i > 0: a
 * reverse-acting plant (K < 0) gets the negated gains. The rule divides by L, so a plant with no
 * dead time has no AMIGO PI.
 *
 * Refused with invalid_parameter if K is 0 or not finite, L ≤ 0, τ ≤ 0, or a number is not finite.
 *
 * @see "Revisiting the Ziegler–Nichols step response method for PID control" (Åström & Hägglund,
 *      2004), J. Process Control 14(6)
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §7.6 (AMIGO PI)
 */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> amigo_pi(T K, T L, T tau) {
    if (!valid_static_gain(K) || !damp::finite_positive(L) || !damp::finite_positive(tau)) {
        return pid_invalid<T>();
    }
    const T LpT = L + tau;
    const T Kp = (static_cast<T>(0.15) / K) + ((static_cast<T>(0.35) - (L * tau / (LpT * LpT))) * tau / (K * L));
    const T Ti = (static_cast<T>(0.35) * L) + (T{13} * L * tau * tau / ((tau * tau) + (T{12} * L * tau) + (T{7} * L * L)));
    if (!damp::isfinite(Kp) || Kp == T{0} || !damp::finite_positive(Ti)) {
        return pid_invalid<T>();
    }
    const T Ki = Kp / Ti;
    if (!damp::isfinite(Ki)) {
        return pid_invalid<T>();
    }
    return tuned(PIDGains<T>{.Kp = Kp, .Ki = Ki});
}

/**
 * @brief The FOPDT with the static gain @p K and the ultimate point (@p Ku, @p Tu), the model
 *        AMIGO assumes on a relay test's Ultimate
 *
 * With ω_u = 2π/T_u, |P(jω_u)| = K/√(1 + ω_u²τ²) = 1/K_u and arg P(jω_u) = −π give
 * @f[
 *   \tau = \frac{\sqrt{(K K_u)^2 - 1}}{\omega_u}, \qquad L = \frac{\pi - \arctan(\omega_u \tau)}{\omega_u} .
 * @f]
 * A relay test measures |P|, so the plant is taken as direct-acting (K > 0). nullopt if K, K_u or
 * T_u is not finite and positive, or K·K_u ≤ 1 (no FOPDT has that ultimate point: K = 0, the static
 * gain not known, is refused here).
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §7.6 (AMIGO PI)
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<FOPDT<T>> fopdt_through_ultimate(T K, T Ku, T Tu) {
    if (!damp::finite_positive(K) || !damp::finite_positive(Ku) || !damp::finite_positive(Tu)) {
        return damp::nullopt;
    }
    const T wu = (T{2} * damp::numbers::pi_v<T>) / Tu;
    const T prod = K * Ku;
    if (!damp::isfinite(prod) || !(prod > T{1})) {
        return damp::nullopt; // no FOPDT has this ultimate point
    }
    const T tau = damp::sqrt((prod * prod) - T{1}) / wu;
    return FOPDT<T>{.K = K, .L = (damp::numbers::pi_v<T> - damp::atan(wu * tau)) / wu, .tau = tau};
}

/**
 * @brief The AMIGO PI from a relay test's ultimate point (K_u, T_u) and the static gain K: amigo_pi
 *        on the FOPDT with the same static gain and ultimate point (fopdt_through_ultimate)
 *
 * Refused with invalid_parameter where fopdt_through_ultimate finds no FOPDT.
 */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> amigo_from_ultimate(T K, T Ku, T Tu) {
    const auto m = fopdt_through_ultimate(K, Ku, Tu);
    return m ? amigo_pi(m->K, m->L, m->tau) : pid_invalid<T>();
}

// ============================================================================
// Loop shaping: a crossover and a phase margin
// ============================================================================

/** @brief What a LoopShape asks of the loop, with the options it reads: the derivative filter and the setpoint weights. */
template<typename T>
struct LoopSpec {
    T       crossover{};             ///< [rad/s] Loop crossover ωc (the 1-DOF design's)
    T       phase_margin_deg{T{60}}; ///< [deg] Phase margin at the crossover, in (0, 180)
    PIDMode mode{PIDMode::PID};      ///< P / PI / PD / PID
    T       Tf{T{0}};                ///< [s] Derivative filter (0: none)
    T       b{T{1}};                 ///< Proportional setpoint weight
    T       c{T{1}};                 ///< Derivative setpoint weight
    T       Ts{T{0}};                ///< [s] The sampled law's period on a discrete plant; 0: the continuous law
};

/** @brief The spec's scalar domain: 0 < PM < 180°, Tf ≥ 0, b and c finite (ωc is the caller's to check). */
template<typename T>
[[nodiscard]] constexpr bool valid_loop_spec(const LoopSpec<T>& spec) {
    return damp::finite_positive(spec.phase_margin_deg) && (spec.phase_margin_deg < T{180}) && damp::finite_non_negative(spec.Tf)
        && damp::isfinite(spec.b) && damp::isfinite(spec.c);
}

/** @brief Whether the setpoint weights change the tracking map T_yr, so the crossover is raised for it. */
template<typename T>
[[nodiscard]] constexpr bool weights_move_tracking(const PIDGains<T>& r) {
    const T    tol = T{64} * eps<T>(); // b, c are dimensionless weights
    const bool p_w = (damp::abs(r.b - T{1}) > tol) && (damp::abs(r.Kp) > T{0});
    const bool d_w = (damp::abs(r.c - T{1}) > tol) && (damp::abs(r.Kd) > T{0});
    if (!p_w && !d_w) {
        return false;
    }
    // I-P / I-PD with no integrator cannot hold a setpoint.
    if (!(damp::abs(r.Ki) > T{0}) && p_w && !(damp::abs(r.b) > tol)) {
        return false;
    }
    return true;
}

/** @brief What the integral and the filtered derivative of a PID are at jω, per unit of Kᵢ and K_d. */
template<typename T>
struct PIDFactors {
    damp::complex<T> integral{};   ///< h: 1/(jω), or T_s/(1 − z⁻¹) of the sampled law
    damp::complex<T> derivative{}; ///< g = 1/(h + T_f): jω/(1 + jωT_f), or (1 − z⁻¹)/(T_s + T_f(1 − z⁻¹))
};

/**
 * @brief The factors at ω > 0 of the continuous law (@p Ts = 0), or of the runtime's at z = e^{jωT_s}:
 *        its backward-Euler integral is h = T_s/2 − j(T_s/2)cot(ωT_s/2), and its derivative 1/(h + T_f)
 */
template<typename T>
[[nodiscard]] constexpr PIDFactors<T> pid_factors(T w, T Tf, T Ts) {
    if (Ts == T{0}) {
        const T wTf = w * Tf;
        const T den = T{1} + (wTf * wTf);
        return {.integral = {T{0}, -T{1} / w}, .derivative = {w * wTf / den, w / den}};
    }
    const T half = Ts / T{2};
    const auto [sn, cs] = damp::sincos(w * half);
    const T hi = half * cs / sn;
    const T re = half + Tf;
    const T den = (re * re) + (hi * hi);
    return {.integral = {half, -hi}, .derivative = {re / den, hi / den}};
}

/** @brief The law's response at ω > 0 with the setpoint weights @p b and @p c (1 and 1: the feedback channel), continuous or sampled at @p Ts. */
template<typename T>
[[nodiscard]] constexpr damp::complex<T> pid_response(const PIDGains<T>& g, T w, T Ts, T b, T c) {
    const auto f = pid_factors(w, g.Tf, Ts);
    return (damp::complex<T>{b * g.Kp, T{0}} + (g.Ki * f.integral)) + ((c * g.Kd) * f.derivative);
}

/** @brief The highest crossover or bandwidth a search on @p sys may try: just below Nyquist on a discrete plant, unbounded (the scalar's largest) on a continuous one. */
template<typename Plant>
[[nodiscard]] constexpr auto search_limit(const Plant& sys) {
    using T = damp::remove_cvref_t<decltype(sys.Ts)>;
    return (sys.Ts > T{0}) ? (static_cast<T>(0.99) * damp::numbers::pi_v<T> / sys.Ts) : damp::numeric_limits<T>::max();
}

/** @brief |T_yr(jω)|, T_yr = C_ff P/(1 + C_fb P), or nullopt where P is missing or a closed-loop pole sits on jω. */
template<typename Plant, typename T>
[[nodiscard]] constexpr damp::optional<T>
tracking_mag(const Plant& sys, const PIDGains<T>& pid, T w) {
    using Cplx = damp::complex<T>;
    if (!(w > T{0})) {
        return damp::nullopt;
    }
    const auto response = plant_response(sys, w);
    if (!response) {
        return damp::nullopt;
    }
    const Cplx P = *response;
    const Cplx L = pid_response(pid, w, sys.Ts, T{1}, T{1}) * P;
    const Cplx den = Cplx{T{1}, T{0}} + L;
    if (!(den.norm() > T{0})) { // closed-loop pole exactly on jω
        return damp::nullopt;
    }
    return damp::abs((pid_response(pid, w, sys.Ts, pid.b, pid.c) * P) / den);
}

/** @brief The −3 dB bandwidth of T_yr, by bisection on a log grid about @p w_hint, or nullopt if it has none there. */
template<typename Plant, typename T>
[[nodiscard]] constexpr damp::optional<T>
tracking_bandwidth(const Plant& sys, const PIDGains<T>& pid, T w_hint) {
    const T    w_ref = (w_hint > T{0}) ? w_hint : T{1};
    const auto mag_dc = tracking_mag(sys, pid, w_ref * static_cast<T>(1e-3));
    if (!mag_dc || !(*mag_dc > T{0})) {
        return damp::nullopt;
    }
    const T thresh = *mag_dc / damp::sqrt(T{2});
    T       lo = w_ref * static_cast<T>(1e-3);
    T       hi = damp::min(w_ref * static_cast<T>(1e3), search_limit(sys));
    auto    mag_hi = tracking_mag(sys, pid, hi);
    for (int k = 0; k < 8 && sys.Ts == T{0} && mag_hi && (*mag_hi >= thresh); ++k) {
        hi *= T{4};
        mag_hi = tracking_mag(sys, pid, hi);
        if (hi > (w_ref * static_cast<T>(1e6))) {
            return damp::nullopt;
        }
    }
    if (!mag_hi || (*mag_hi >= thresh)) {
        return damp::nullopt;
    }
    for (int k = 0; k < 16; ++k) {
        const T    mid = damp::sqrt(lo * hi);
        const auto m = tracking_mag(sys, pid, mid);
        if (!m || (*m >= thresh)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return damp::sqrt(lo * hi);
}

/**
 * @brief The law of @p spec with C(jω) = e^{j(−π + PM)}/P(jω), from the plant's response P at ω = spec.crossover
 *
 * The loop C·P then crosses the unit circle at ω with the phase margin PM: the plant's point at ω
 * is moved onto the unit circle at −π + PM. With the ultimate point P(jω_u) = −1/K_u this is the
 * phase-margin design of Åström and Hägglund's relay autotuner. The filtered derivative K_d·g,
 * g = jω/(1 + jωTf), enters the fit, so the delivered C_fb meets the crossover and the phase margin
 * for any Tf. With C = C_r + jC_i and g = g_r + j g_i:
 * - PI: K_p = C_r, Kᵢ = −C_i ω.
 * - PD: K_d = C_i/g_i, K_p = C_r − K_d g_r.
 * - PID, with Tᵢ = 4T_d (Kᵢ = K_p²/(4K_d)): (4ω g_i − g_r²)K_d² + (2C_r g_r − 4ω C_i)K_d − C_r² = 0,
 *   its positive root, and K_p = C_r − K_d g_r.
 *
 * The sampled law (spec.Ts > 0) has an integral h = h_r − j|h_i| with a real part (pid_factors). With
 * α = C_r + C_i h_r/|h_i| and β = g_r + g_i h_r/|h_i| its Kᵢ = −(C_i − K_d g_i)/|h_i|, its
 * K_p = α − β K_d, and the PID's quadratic is (4g_i/|h_i| − β²)K_d² + (2αβ − 4C_i/|h_i|)K_d − α² = 0:
 * the same forms, where the continuous law has h_r = 0 and 1/|h_i| = ω.
 * - P meets the crossover alone, K_p = 1/|P|; its phase margin is the plant's.
 *
 * Refused with singular if P is zero or not finite, and with not_placeable if the law cannot
 * realize C with positive gains (a PI cannot lead, a PD cannot lag, no law gives K_p ≤ 0).
 *
 * @see "Automatic tuning of simple regulators with specifications on phase and amplitude margins"
 *      (Åström & Hägglund, 1984), Automatica 20(5)
 */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> fit_to_response(damp::complex<T> P, const LoopSpec<T>& spec) noexcept {
    constexpr T pi = damp::numbers::pi_v<T>;
    const T     mag_P = damp::abs(P);
    if (!damp::finite_positive(mag_P)) {
        return refused<PIDTuning<T>>(DesignStatus::singular);
    }
    const T want = -pi + (spec.phase_margin_deg * pi / T{180}) - damp::arg(P);
    const auto [s, c] = damp::sincos(want);
    const T     Cr = c / mag_P;
    const T     Ci = s / mag_P;
    const auto  f = pid_factors(spec.crossover, spec.Tf, spec.Ts);
    const T     gr = f.derivative.real();
    const T     gi = f.derivative.imag();
    const T     inv_h = (spec.Ts == T{0}) ? spec.crossover : (T{1} / -f.integral.imag()); // 1/|h_i|
    const T     lean = f.integral.real() * inv_h;                                         // h_r/|h_i|
    const T     alpha = Cr + (Ci * lean);
    const T     beta = gr + (gi * lean);
    PIDGains<T> res{};
    switch (spec.mode) {
        case PIDMode::P:
            res.Kp = T{1} / mag_P;
            break;
        case PIDMode::PI:
            res.Kp = alpha;
            res.Ki = -Ci * inv_h;
            break;
        case PIDMode::PD:
            res.Kd = Ci / gi;
            res.Kp = Cr - (res.Kd * gr);
            break;
        case PIDMode::PID: {
            const T a = (T{4} * inv_h * gi) - (beta * beta); // > 0: continuous, ω²(4 + 3ω²Tf²)/(1 + ω²Tf²)²
            const T bb = (T{2} * alpha * beta) - (T{4} * inv_h * Ci);
            const T sq = damp::sqrt((bb * bb) + (T{4} * a * alpha * alpha));
            // Positive root of a Kd² + bb Kd − α² = 0, without cancellation for either sign of bb.
            res.Kd = (bb >= T{0}) ? ((T{2} * alpha * alpha) / (bb + sq)) : ((sq - bb) / (T{2} * a));
            res.Kp = alpha - (res.Kd * beta);
            res.Ki = (res.Kd > T{0}) ? ((res.Kp * res.Kp) / (T{4} * res.Kd)) : T{0};
        } break;
    }
    if (!damp::finite_positive(res.Kp) || !damp::finite_non_negative(res.Ki) || !damp::finite_non_negative(res.Kd)
        || ((spec.mode == PIDMode::PID) && !(res.Kd > T{0}))) {
        return refused<PIDTuning<T>>(DesignStatus::not_placeable);
    }
    res.Tf = spec.Tf;
    res.b = spec.b;
    res.c = spec.c;
    return tuned(res);
}

/**
 * @brief fit_to_response at spec.crossover with every gain of sign σ = ±1
 *
 * σ = −1 fits σ·P and negates the gains: the loop C·P is the same.
 */
template<typename Plant, typename T>
[[nodiscard]] constexpr PIDTuning<T>
fit_at_crossover(const Plant& sys, const LoopSpec<T>& spec, T sigma) noexcept {
    const auto P = plant_response(sys, spec.crossover);
    if (!P) {
        return refused<PIDTuning<T>>(DesignStatus::singular);
    }
    auto g = fit_to_response(*P * sigma, spec);
    if (g.success && (sigma < T{0})) {
        g.gains.Kp = -g.gains.Kp;
        g.gains.Ki = -g.gains.Ki;
        g.gains.Kd = -g.gains.Kd;
    }
    return g;
}

/**
 * @brief Routh–Hurwitz: every root of c[0] sⁿ + … + c[n] in the open left half plane
 *
 * Leading exact zeros are skipped. The polynomial is first rescaled in frequency, s = ω₀ s'
 * with ω₀ = |c[n]/c[0]|^{1/n} (cₖ → cₖ/ω₀ᵏ), so its roots have unit geometric mean magnitude
 * and the verdict does not depend on the time unit. A first-column entry must then exceed
 * N·64·ε times the largest entry of the two rows that form it, so a root on (or within
 * roundoff of) the imaginary axis fails, and so does a root at s = 0 (c[n] = 0).
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool hurwitz(const damp::array<T, N>& coeffs) {
    size_t lead = 0;
    while (lead < N && coeffs[lead] == T{0}) {
        ++lead;
    }
    if (lead >= N) {
        return false;
    }
    const size_t n = N - 1 - lead; // degree
    const T      sgn = (coeffs[lead] > T{0}) ? T{1} : T{-1};
    const T      tol = static_cast<T>(N) * T{64} * eps<T>();
    const T      ratio = damp::abs(coeffs[N - 1] / coeffs[lead]);
    if (!damp::finite_positive(ratio)) {
        return false; // a root at s = 0, or a coefficient out of range
    }
    const T           inv_w0 = (n > 0) ? (T{1} / damp::pow(ratio, T{1} / static_cast<T>(n))) : T{1};
    T                 wk = T{1}; // ω₀⁻ⁱ
    damp::array<T, N> r1{};      // sⁿ row: c[0], c[2], …
    damp::array<T, N> r2{};      // sⁿ⁻¹ row: c[1], c[3], …
    for (size_t i = 0; i <= n; ++i) {
        const T ci = sgn * coeffs[lead + i] * wk;
        wk *= inv_w0;
        if (!damp::isfinite(ci)) {
            return false;
        }
        if ((i % 2) == 0) {
            r1[i / 2] = ci;
        } else {
            r2[i / 2] = ci;
        }
    }
    for (size_t row = 0; row < n; ++row) {
        T scale = T{0};
        for (size_t k = 0; k < N; ++k) {
            scale = damp::max(scale, damp::max(damp::abs(r1[k]), damp::abs(r2[k])));
        }
        if (!(r1[0] > tol * scale) || !(r2[0] > tol * scale)) {
            return false;
        }
        damp::array<T, N> next{};
        for (size_t k = 0; (k + 1) < N; ++k) {
            next[k] = r1[k + 1] - ((r1[0] / r2[0]) * r2[k + 1]);
        }
        r1 = r2;
        r2 = next;
    }
    return true;
}

/**
 * @brief Closed-loop certificate: den_P·den_C + num_P·num_C is Hurwitz for C_fb = Kp + Kᵢ/s + Kd s/(1 + Tf s)
 *
 * The integrator and the filter factors enter only when Kᵢ ≠ 0 and Kd·Tf ≠ 0, so the
 * polynomial has no root that a pole-zero cancellation inside C would put on the axis.
 */
template<size_t NP, typename T>
[[nodiscard]] constexpr bool closed_loop_stable(const TransferFunction<NP, NP, T>& plant, const PIDGains<T>& g) {
    const bool        has_i = g.Ki != T{0};
    const bool        has_f = (g.Kd != T{0}) && (g.Tf > T{0});
    const T           Tf = has_f ? g.Tf : T{0};
    damp::array<T, 3> num{(g.Kp * Tf) + g.Kd, g.Kp + (g.Ki * Tf), g.Ki}; // (Kp Tf + Kd) s² + (Kp + Ki Tf) s + Ki
    damp::array<T, 3> den{Tf, T{1}, T{0}};                               // Tf s² + s
    if (!has_i) {                                                        // no integrator: divide both by s
        num = {T{0}, num[0], num[1]};
        den = {T{0}, Tf, T{1}};
    }
    damp::array<T, NP + 2> cl{};
    for (size_t i = 0; i < NP; ++i) {
        for (size_t j = 0; j < 3; ++j) {
            cl[i + j] += (plant.den[i] * den[j]) + (plant.num[i] * num[j]);
        }
    }
    return hurwitz(cl);
}

/**
 * @brief Raise the loop crossover so T −3 dB matches the 1-DOF target
 *
 * Keeps the sample whose bandwidth is closest to @p target. Each step is
 * clamped to [½, 2] so one update cannot jump the ridge where the gains change
 * sign. Every sample is fitted with gains of sign @p sigma, the sign of @p fitted.
 * The search stops at a crossover the law cannot realize or whose closed loop
 * fails the certificate @p stable, a test of the gains.
 */
template<typename Plant, typename T, typename Certificate>
[[nodiscard]] constexpr PIDTuning<T> raise_loop_for_tracking(
    const Plant&       sys,
    const Certificate& stable,
    const LoopSpec<T>& spec,
    PIDTuning<T>       fitted,
    T                  target,
    T                  sigma
) noexcept {
    T            w = spec.crossover;
    PIDTuning<T> best = fitted;
    bool         scored = false;
    T            best_rel = T{0};
    const auto   bw0 = tracking_bandwidth(sys, fitted.gains, spec.crossover);
    if (bw0 && (target > T{0})) {
        best_rel = damp::abs(*bw0 - target) / target;
        scored = true;
    }
    const T wmin = spec.crossover / T{4};
    const T wmax = damp::min(spec.crossover * T{64}, search_limit(sys));
    for (int i = 0; i < 8; ++i) {
        LoopSpec<T> s = spec;
        s.crossover = w;
        const auto r = fit_at_crossover(sys, s, sigma);
        if (!r.success || !stable(r.gains)) {
            break;
        }
        const auto bw = tracking_bandwidth(sys, r.gains, spec.crossover);
        if (!bw || !(target > T{0})) {
            break;
        }
        const T rel = damp::abs(*bw - target) / target;
        if (!scored || (rel < best_rel)) {
            best = r;
            best_rel = rel;
            scored = true;
        }
        if (rel < static_cast<T>(0.03)) {
            break;
        }
        const T next = damp::clamp(w * damp::clamp(target / *bw, T{0.5}, T{2}), wmin, wmax);
        if (!(damp::abs(next - w) > (w * static_cast<T>(1e-4)))) {
            break;
        }
        w = next;
    }
    return best;
}

/**
 * @brief The loop-shaping fit on @p sys, a SISO StateSpace or a FilteredPlant (loop_shape,
 *        loop_shape_sampled, loop_shape_deployed), the gains of sign @p first
 *        tried before the other, each kept when @p stable certifies its closed loop
 */
template<typename Plant, typename T, typename Certificate>
[[nodiscard]] constexpr PIDTuning<T>
fit_certified(const Plant& sys, const LoopSpec<T>& spec, T first, const Certificate& stable) {
    const damp::array<T, 2> signs{first, -first};
    PIDTuning<T>            fitted{};
    T                       sigma = first;
    for (const T s : signs) {
        auto g = fit_at_crossover(sys, spec, s);
        if (g.success && !stable(g.gains)) {
            g = refused<PIDTuning<T>>(DesignStatus::not_stabilizable);
        }
        if (g.success || (s == first)) { // on a double failure, report the plant sign's status
            fitted = g;
            sigma = s;
        }
        if (g.success) {
            break;
        }
    }
    if (!fitted.success || !weights_move_tracking(fitted.gains)) {
        return fitted;
    }
    LoopSpec<T> spec1 = spec;
    spec1.b = T{1};
    spec1.c = T{1};
    const auto one_dof = fit_at_crossover(sys, spec1, sigma);
    auto       target = tracking_bandwidth(sys, one_dof.gains, spec.crossover);
    if (!target) {
        target = spec.crossover;
    }
    return raise_loop_for_tracking(sys, stable, spec, fitted, *target, sigma);
}

/**
 * @brief The loop-shaping law on a continuous SISO plant: the crossover and phase margin of @p spec,
 *        certified on the continuous loop without a delay (matlab::pidtune's, which has no Ts;
 *        design::pid certifies the sampled loop, loop_shape_deployed)
 *
 * Chooses C_fb(jω) so |C_fb P| = 1 and arg(C_fb P) = −π + PM (fit_to_response), the PID with
 * Tᵢ = 4T_d. For 1-DOF (b = c = 1) that frequency is spec.crossover. When b or c is not 1, the loop
 * crossover is raised so the tracking map T_yr = C_ff P/(1 + C_fb P) has the same −3 dB bandwidth
 * as the 1-DOF design at spec.crossover; the search keeps the closest match and steps by at most 2×.
 *
 * The gains share one sign. The sign of the plant's low-frequency gain num(0) is tried first, so a
 * reverse-acting plant gets K_p, Kᵢ, K_d ≤ 0 (the fit on −P is the negated fit on P), and the
 * other sign is taken only when it alone gives a stable loop.
 *
 * The result is certified: every pole of the closed loop 1 + C_fb P lies in the open left half
 * plane (Routh–Hurwitz on the characteristic polynomial from ss2tf), but for a mode y does not show,
 * which the law does not move: it may sit on the axis, not grow (shown_modes, with the hidden modes
 * at −ωc).
 *
 * Refused with invalid_parameter if ωc ≤ 0, PM ∉ (0°, 180°), Tf < 0 or a number is not finite;
 * invalid_sample_time on a discrete plant; singular if P(jωc) is missing or 0; not_placeable if the
 * law cannot realize the crossover with gains of one sign; not_stabilizable if the fitted loop is
 * unstable. When neither sign gives a stable loop, the status is that of the plant's sign.
 */
template<size_t NX, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr PIDTuning<T> loop_shape(const damp::StateSpace<NX, 1, 1, T, NW, NV>& sys, const LoopSpec<T>& spec) noexcept {
    if (!damp::finite_positive(spec.crossover) || !valid_loop_spec(spec)) {
        return pid_invalid<T>();
    }
    if (!damp::isfinite(sys.Ts) || sys.Ts != T{0}) {
        return refused<PIDTuning<T>>(DesignStatus::invalid_sample_time);
    }
    const auto plant = ::damp::ss2tf(sys);
    const auto modes = shown_modes(StateSpace<NX, 1, 1, T>{.A = sys.A, .B = sys.B, .C = sys.C, .D = sys.D}, -spec.crossover);
    const auto shown = modes.partial ? ::damp::ss2tf(modes.shown) : plant;
    const T    first = (shown.num[NX] < T{0}) ? T{-1} : T{1}; // sign of num(0), den monic
    return fit_certified(sys, spec, first, [&](const PIDGains<T>& g) {
        return closed_loop_stable(plant, g) || (modes.partial && hidden_rest<TimeDomain::continuous>(modes) && closed_loop_stable(shown, g));
    });
}

/**
 * @brief The certificate of the sampled loop on the discrete plant @p sys: the gains' closed loop,
 *        with the runtime's own law at the plant's period, holds what it reads
 *
 * The law is PIDResult::to_state_space, its backward-Euler integral and backward-difference
 * derivative, exactly as the tick computes it, closed on the plant as held_command_certificate
 * closes a law.
 */
template<size_t NX, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr auto sampled_loop_certificate(const damp::StateSpace<NX, 1, 1, T, NW, NV>& sys) {
    return [holds = held_command_certificate(sys), Ts = sys.Ts](const PIDGains<T>& g) {
        const PIDResult<T> law{.gains = g, .Ts = Ts, .success = true, .status = DesignStatus::ok};
        return holds(law.to_state_space());
    };
}

/**
 * @brief The loop-shaping law on a discrete SISO plant: loop_shape with the sampled law, at the plant's period
 *
 * The fit, the bandwidth match of the setpoint weights and the certificate are on the runtime's own
 * law, its backward-Euler integral and backward-difference derivative (PIDResult::to_state_space),
 * so the crossover and the phase margin are the sampled loop's, exact at T_s. The certificate is
 * sampled_loop_certificate's. The gains' first sign is the plant's
 * numerator's at a real z just outside z = 1, its DC gain's, or an integrator's.
 *
 * Refused as loop_shape is, and with invalid_parameter for a crossover above 0.99 of Nyquist (search_limit).
 */
template<size_t NX, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr PIDTuning<T> loop_shape_sampled(const damp::StateSpace<NX, 1, 1, T, NW, NV>& sys, LoopSpec<T> spec) {
    if (!damp::finite_positive(spec.crossover) || !valid_loop_spec(spec) || spec.crossover > search_limit(sys)) {
        return pid_invalid<T>();
    }
    spec.Ts = sys.Ts;
    const T    near_one = T{1} + (static_cast<T>(1e-3) * spec.crossover * sys.Ts);
    const auto low = damp::eval_frf(sys, damp::complex<T>{near_one, T{0}});
    const T    first = (low && (*low)(0, 0).real() < T{0}) ? T{-1} : T{1};
    return fit_certified(sys, spec, first, sampled_loop_certificate(sys));
}

/** @brief What a filter on the reading is to a loop well below its cutoff: a gain and a dead time. */
template<typename T>
struct FilterLag {
    T gain{T{1}}; ///< Its gain at DC
    T delay{};    ///< [s] Its low-frequency delay, −F′(0)/F(0)
};

/**
 * @brief The gain at DC and the low-frequency delay of the filter @p sys, the dead time that SIMC and
 *        AMIGO see in its place, or nullopt for a filter with no such lag
 *
 * To first order in s, a filter is its gain at DC and a delay,
 * @f[
 *   F(s) \approx F(0)\,e^{-\theta_f s},\qquad \theta_f = -F'(0)/F(0),
 * @f]
 * 1/(2πf_c) for a first-order low-pass and the sum of the lags less that of the zeros for any other:
 * Skogestad's approximation of a small lag by a time delay. He notes that it is conservative, as a
 * delay costs a loop more than a lag of the same size, and his half rule moves half of the largest
 * neglected lag into τ to be less so. The filter keeps it whole: the rule then holds for a filter of
 * complex poles or of pure delay (a FIR), which has no list of lags to halve, and the plant's τ stays
 * the one measured. In the state-space model, with M = −A, or I − A times 1/T_s at a period, both are two solves:
 * F(0) = C M⁻¹B + D and θ_f = C M⁻²B/F(0).
 *
 * nullopt for a filter that is not stable, one that blocks DC (a high-pass), whose loop has no gain to
 * tune on, or one that leads at low frequency, which no dead time is.
 *
 * @see "Simple analytic rules for model reduction and PID controller tuning" (Skogestad, 2003),
 *      J. Process Control 13(4), §2.1
 */
template<size_t NF, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr damp::optional<FilterLag<T>> filter_lag(const damp::StateSpace<NF, 1, 1, T, NW, NV>& sys) {
    if (!stability::is_stable(sys)) {
        return damp::nullopt;
    }
    const bool discrete = sys.Ts != T{0};
    const auto M = discrete ? Matrix<NF, NF, T>(Matrix<NF, NF, T>::identity() - sys.A) : Matrix<NF, NF, T>(-sys.A);
    const auto x1 = mat::solve(M, sys.B);
    const auto x2 = x1 ? mat::solve(M, *x1) : x1;
    if (!x2) {
        return damp::nullopt;
    }
    //! Both are sums that may cancel: within rounding of their terms they are 0.
    const T tol = static_cast<T>(NF) * T{64} * eps<T>();
    const T through = damp::abs(sys.D(0, 0));
    T       gain = sys.D(0, 0);
    T       slope{0};
    T       gain_terms = through;
    T       slope_terms{0};
    for (size_t i = 0; i < NF; ++i) {
        gain += sys.C(0, i) * (*x1)(i, 0);
        slope += sys.C(0, i) * (*x2)(i, 0);
        gain_terms += damp::abs(sys.C(0, i) * (*x1)(i, 0));
        slope_terms += (damp::abs(sys.C(0, i)) + through) * damp::abs((*x2)(i, 0)); // C holds the feedthrough's share of b
    }
    if (!damp::isfinite(gain) || !damp::isfinite(slope) || !(damp::abs(gain) > tol * gain_terms)) {
        return damp::nullopt;
    }
    const T lag = (damp::abs(slope) > tol * slope_terms) ? (slope / gain) * (discrete ? sys.Ts : T{1}) : T{0};
    return damp::finite_non_negative(lag) ? damp::optional<FilterLag<T>>{FilterLag<T>{.gain = gain, .delay = lag}} : damp::nullopt;
}

/**
 * @brief The loop-shaping law at a relay test's ultimate point: P(jω_u) = −1/K_u at ω_u = 2π/T_u
 *
 * fit_to_response at the one point of the plant the test measured, the crossover there: the
 * phase-margin design of Åström and Hägglund's autotuner, which moves the ultimate point onto the
 * unit circle at −π + PM. The point is all of the plant the design has, so the closed loop is not
 * certified, the setpoint weights do not move the crossover (they are the law's as given), and the
 * plant is taken as direct-acting (a relay measures |P|). At −π a PI cannot add the lead
 * (not_placeable), and a P is K_u itself, the loop on the stability boundary (not_stabilizable):
 * the useful laws are a PD and a PID.
 *
 * Refused with invalid_parameter if K_u or T_u is not finite and positive, spec.crossover is not 0 (the
 * crossover is the ultimate frequency), PM ∉ (0°, 180°), Tf < 0 or a number is not finite.
 *
 * @see "Automatic tuning of simple regulators with specifications on phase and amplitude margins"
 *      (Åström & Hägglund, 1984), Automatica 20(5)
 */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> loop_shape_ultimate(T Ku, T Tu, LoopSpec<T> spec) noexcept {
    if (!damp::finite_positive(Ku) || !damp::finite_positive(Tu) || spec.crossover != T{0} || !valid_loop_spec(spec)) {
        return pid_invalid<T>();
    }
    if (spec.mode == PIDMode::P) {
        return refused<PIDTuning<T>>(DesignStatus::not_stabilizable); // K_u: the loop at the ultimate point
    }
    spec.crossover = (T{2} * damp::numbers::pi_v<T>) / Tu;
    return fit_to_response(damp::complex<T>{-T{1} / Ku, T{0}}, spec);
}

// ============================================================================
// Pole placement
// ============================================================================

/**
 * @brief The PI that places the roots of s² + 2ζω s + ω², at z = e^{s·Ts}, on a first-order plant
 *        b₀/(a₁ s + a₀) sampled at Ts by a zero-order hold
 *
 * A PI has two free gains, so it places exactly the two closed-loop poles of a first-order plant.
 * Sampled, the plant is b/(z − a), and the runtime's own law, its integral the backward-Euler one,
 * closes it with b·Kp = (1 − z₁z₂) − (1 − a) and b·Kᵢ·Ts = (1 − z₁)(1 − z₂) (sampled_pole_pair), the
 * gains sampled_placement gives for the same two poles. This is the kernel every loop in a motion cascade shares: (a₁, a₀) = (L, R) for a dq current
 * axis, (J, b_visc) for a velocity loop. The setpoint weight b leaves the poles fixed and only moves
 * the reference→output zero (b = 1 PI on error, b = 0 I-P).
 *
 * Refused with invalid_sample_time for a Ts that is not finite and positive; invalid_parameter if
 * b₀ = 0, a₁/b₀ ≤ 0, ω ≤ 0, ζ ≤ 0, ωᵢ ≠ 0 (a PI has no third pole), the pair is at or above
 * Nyquist, or a number is not finite; not_placeable if the placement needs K_p ≤ 0 (the plant pole
 * is already faster than the requested pair).
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §4.4 (setpoint weighting)
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §4.3 and §8.1: the
 *      zero-order hold's plant, and z = e^{s·Ts}
 */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> pole_pair_pi(const TransferFunction<1, 2, T>& plant, T omega, T zeta, T omega_i, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return refused<PIDTuning<T>>(DesignStatus::invalid_sample_time);
    }
    const T    b0 = plant.num[0];
    const auto pair = sampled_pole_pair(omega, zeta, Ts);
    if (!valid_static_gain(b0) || !pair || !damp::isfinite(omega_i) || omega_i != T{0}) {
        return pid_invalid<T>();
    }
    const T a1 = plant.den[0] / b0;
    const T a0 = plant.den[1] / b0;
    if (!damp::finite_positive(a1) || !damp::isfinite(a0)) {
        return pid_invalid<T>();
    }
    const T x = (a0 / a1) * Ts; // the sampled plant's pole is a = e^{−x}
    const T held = one_minus_exp_neg_over_x(x);
    const T b = (Ts / a1) * held;
    const T Kp = (pair->decay - (x * held)) / b;
    if (!damp::finite_positive(Kp)) {
        return refused<PIDTuning<T>>(DesignStatus::not_placeable);
    }
    return tuned(PIDGains<T>{.Kp = Kp, .Ki = pair->reach / (b * Ts)});
}

/**
 * @brief A second-order plant b₀/(a₂ s² + a₁ s + a₀) sampled at Ts by a zero-order hold, in
 *        δ = (z − 1)/Ts: (b1 δ + b0)/(δ² + a1 δ + a0)
 *
 * δ tends to s as Ts → 0, and the coefficients to the continuous plant's, with b1 of about b0·Ts/2, so
 * nothing here cancels at a fast rate as the coefficients in z do.
 *
 * @see "Digital Control and Estimation: A Unified Approach" (Middleton & Goodwin, 1990), ch. 3: the δ operator
 */
template<typename T>
struct DeltaPlant {
    T b1{}; ///< Numerator's δ
    T b0{}; ///< Numerator's constant
    T a1{}; ///< Denominator's δ
    T a0{}; ///< Denominator's constant
};

/** @brief DeltaPlant of b₀/(s² + a₁ s + a₀) at @p Ts, or nullopt where it does not discretize. */
template<typename T>
[[nodiscard]] constexpr damp::optional<DeltaPlant<T>> delta_plant(T b0, T a1, T a0, T Ts) {
    const Matrix<2, 2, T>        A{{T{0}, T{1}}, {-a0, -a1}};
    const StateSpace<2, 2, 2, T> integral{.A = A, .B = Matrix<2, 2, T>::identity(), .C = Matrix<2, 2, T>::identity()};
    const auto                   sampled = ::damp::discretize(integral, Ts); // B is ∫e^{As}ds over the period, S
    if (!sampled) {
        return damp::nullopt;
    }
    const Matrix<2, 2, T> S = sampled->B * (T{1} / Ts);
    const Matrix<2, 2, T> Ad = A * S; // (Φ − I)/Ts, without forming Φ − I
    const T               det = (S(0, 0) * S(1, 1)) - (S(0, 1) * S(1, 0));
    return DeltaPlant<T>{.b1 = b0 * S(0, 1), .b0 = b0 * det, .a1 = -(Ad(0, 0) + Ad(1, 1)), .a0 = a0 * det};
}

/**
 * @brief The PD or PID that places the closed-loop poles of a second-order plant b₀/(a₂ s² + a₁ s + a₀)
 *        sampled at Ts by a zero-order hold
 *
 * In δ = (z − 1)/Ts the runtime's law is K_p + Kᵢ Ts + Kᵢ/δ + K_d δ/(Fδ + 1), F = Tf + Ts: the
 * continuous law's form, with its backward-Euler integral and filter in Kᵢ Ts and F. On the plant
 * (β₁δ + β₀)/(δ² + α₁δ + α₀) (DeltaPlant), with f = 1/F and
 * N₂ = (K_p + Kᵢ Ts) + K_d f, N₁ = (K_p + Kᵢ Ts) f + Kᵢ, N₀ = Kᵢ f, the closed loop is
 * @f[
 *   (\delta^2 + \alpha_1\delta + \alpha_0)(\delta + f)\,\delta + (\beta_1\delta + \beta_0)(N_2\delta^2 + N_1\delta + N_0),
 * @f]
 * matched to the product of δ − (e^{s·Ts} − 1)/Ts over the pair s² + 2ζω s + ω², the integrator's
 * pole at −ωᵢ, and the filter's at −10ω: four linear equations in N₂, N₁, N₀, and f. ωᵢ = 0 is the
 * PD, the same without the integrator's δ. A pair so fast that the filter's pole would need Tf < 0
 * takes Tf = 0 and leaves that fourth pole where it falls, which must be inside the unit circle.
 *
 * A rigid inertia 1/(J s²) is `{.num = {1}, .den = {J, 0, 0}}`; a common load-holding choice is
 * ωᵢ = ω/8. The derivative is on the measurement (c = 0, no D kick on a reference step).
 *
 * Refused with invalid_sample_time for a Ts that is not finite and positive; invalid_parameter if
 * b₀ = 0, a₂/b₀ ≤ 0, ω ≤ 0, ζ ≤ 0, ωᵢ < 0, the pair is at or above Nyquist, or a number is not
 * finite; not_placeable if the placement needs K_p ≤ 0 or K_d < 0, or leaves the fourth pole
 * outside the unit circle (the plant is already faster or more damped, or the pair too fast for Ts).
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), PD on 1/s²
 */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> pole_placement_pid(const TransferFunction<1, 3, T>& plant, T omega, T zeta, T omega_i, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return refused<PIDTuning<T>>(DesignStatus::invalid_sample_time);
    }
    const T    gain = plant.num[0];
    const auto pair = sampled_pole_pair(omega, zeta, Ts);
    if (!valid_static_gain(gain) || !pair || !damp::finite_non_negative(omega_i)) {
        return pid_invalid<T>();
    }
    const T lead = plant.den[0] / gain;
    if (!damp::finite_positive(lead) || !damp::isfinite(plant.den[1] / gain) || !damp::isfinite(plant.den[2] / gain)) {
        return pid_invalid<T>();
    }
    const auto sampled = delta_plant(T{1} / lead, plant.den[1] / plant.den[0], plant.den[2] / plant.den[0], Ts);
    if (!sampled) {
        return pid_invalid<T>();
    }
    const auto& p = *sampled;
    const auto  root = [Ts](T w) { return w * one_minus_exp_neg_over_x(w * Ts); }; // (1 − e^{−w·Ts})/Ts: the pole at −w, in δ, negated
    // The pair in δ: δ² + s1 δ + s0, 1 − z₁ + 1 − z₂ = decay + reach
    const T    s1 = (pair->decay + pair->reach) / Ts;
    const T    s0 = pair->reach / (Ts * Ts);
    const T    wi = root(omega_i);
    const bool integral = omega_i > T{0};

    struct Match {
        T miss{}; ///< The leading equation's residual: 0 where the loop is placed
        T n[3]{}; ///< N₀, N₁, N₂ (a PD: the last two of them, from its constant up)
    };
    // The equations below the leading one give N for a filter's f and a fourth pole at −wf
    const auto match = [&](T f, T wf) {
        Match m{};
        if (integral) {
            const T c2 = s1 + wi; // (δ² + s1 δ + s0)(δ + wi) = δ³ + c2 δ² + c1 δ + c0
            const T c1 = s0 + (s1 * wi);
            const T c0 = s0 * wi;
            m.n[0] = (c0 * wf) / p.b0;
            m.n[1] = ((c0 + (c1 * wf)) - (p.b1 * m.n[0]) - (p.a0 * f)) / p.b0;
            m.n[2] = ((c1 + (c2 * wf)) - p.a0 - (p.a1 * f) - (p.b1 * m.n[1])) / p.b0;
            m.miss = (c2 + wf) - f - p.a1 - (p.b1 * m.n[2]);
        } else {
            m.n[1] = ((s0 * wf) - (p.a0 * f)) / p.b0;
            m.n[2] = ((s0 + (s1 * wf)) - p.a0 - (p.a1 * f) - (p.b1 * m.n[1])) / p.b0;
            m.miss = (s1 + wf) - f - p.a1 - (p.b1 * m.n[2]);
        }
        return m;
    };
    //! The residual is linear in f and in the fourth pole: its two values give the root.
    T       wf = root(T{10} * omega);
    const T at_wf = match(wf, wf).miss;
    const T at_zero = match(T{0}, wf).miss;
    T       f = wf * (at_zero / (at_zero - at_wf));
    if (!(f * Ts <= T{1})) {
        f = T{1} / Ts; // Tf = 0: the fourth pole falls where it may
        const T with = match(f, wf).miss;
        const T without = match(f, T{0}).miss;
        wf = wf * (without / (without - with));
        if (!(damp::abs(T{1} - (wf * Ts)) < T{1})) {
            return refused<PIDTuning<T>>(DesignStatus::not_placeable);
        }
    }
    if (!damp::finite_positive(f)) {
        return refused<PIDTuning<T>>(DesignStatus::not_placeable);
    }
    const Match m = match(f, wf);
    const T     Ki = m.n[0] / f;
    const T     through = (m.n[1] - Ki) / f; // K_p + Kᵢ Ts
    const T     Kp = through - (Ki * Ts);
    const T     Kd = (m.n[2] - through) / f;
    if (!damp::finite_positive(Kp) || !damp::finite_non_negative(Kd)) {
        return refused<PIDTuning<T>>(DesignStatus::not_placeable);
    }
    PIDGains<T> r{};
    r.Kp = Kp;
    r.Ki = Ki;
    r.Kd = Kd;
    r.c = T{0};                                                   // PI-D / PD on measurement
    r.Tf = (Kd > T{0}) ? damp::max((T{1} / f) - Ts, T{0}) : T{0}; // Kd = 0: the filter factor cancels from the loop
    return tuned(r);
}

/**
 * @brief 1 − z for z = e^{s·Ts}, without the cancellation of 1 − e^{σ} near z = 1:
 *        (1 − e^{σ}) + 2e^{σ}sin²(ω/2) − j·e^{σ}sin ω, σ + jω = s·Ts
 */
template<typename T>
[[nodiscard]] constexpr damp::complex<T> one_minus_z(damp::complex<T> s, T Ts) {
    const T sigma = s.real() * Ts;
    const T e = damp::exp(sigma);
    const T half = damp::sin(s.imag() * Ts / T{2});
    return damp::complex<T>{(-sigma * one_minus_exp_neg_over_x(-sigma)) + (T{2} * e * half * half), -(e * damp::sin(s.imag() * Ts))};
}

/** @brief The elementary symmetric functions of a few complex numbers: their sum, the sum of their products in pairs, and their product. */
template<typename T>
struct ElementarySymmetric {
    damp::complex<T> sum{};         ///< e₁
    damp::complex<T> pairs{};       ///< e₂
    damp::complex<T> product{T{1}}; ///< e_n: e₂ again for two numbers, e₃ for three
};

/** @brief The elementary symmetric functions of @p x (ElementarySymmetric). */
template<size_t N, typename T>
[[nodiscard]] constexpr ElementarySymmetric<T> elementary_symmetric(const damp::array<damp::complex<T>, N>& x) {
    ElementarySymmetric<T> e{};
    for (size_t i = 0; i < N; ++i) {
        e.sum += x[i];
        e.product *= x[i];
        for (size_t j = i + 1; j < N; ++j) {
            e.pairs += x[i] * x[j];
        }
    }
    return e;
}

/** @brief s-plane poles mapped to z = e^{s·Ts}, and the sum of their magnitudes, which scales the conjugate check. */
template<size_t NP, typename T>
struct SampledPoles {
    damp::array<damp::complex<T>, NP> z{};             ///< The poles in the z-plane
    T                                 magnitude{T{0}}; ///< Σ|zᵢ|
};

/** @brief @p poles at e^{s·Ts} (SampledPoles), or nullopt for one that is not finite or has Re(s) ≥ 0. */
template<size_t NP, typename T>
[[nodiscard]] constexpr damp::optional<SampledPoles<NP, T>> sampled_poles(const damp::array<damp::complex<T>, NP>& poles, T Ts) {
    SampledPoles<NP, T> out{};
    for (size_t i = 0; i < NP; ++i) {
        // Re(s) < 0: the loop is stable, and a z-plane value in [0, 1] read as s is refused.
        if (!damp::isfinite(poles[i].real()) || !damp::isfinite(poles[i].imag()) || !(poles[i].real() < T{0})) {
            return damp::nullopt;
        }
        const T er = damp::exp(poles[i].real() * Ts);
        const auto [sn, cs] = damp::sincos(poles[i].imag() * Ts);
        out.z[i] = damp::complex<T>{er * cs, er * sn};
        out.magnitude += er;
    }
    return out;
}

/** @brief sampled_placement's gains on the sampled plant G(z) = b/(z − a) itself, given as 1 − a and b. */
template<size_t NP, typename T>
    requires(NP == 2 || NP == 3)
[[nodiscard]] constexpr PIDTuning<T> place_sampled(T one_minus_a, T b, const damp::array<damp::complex<T>, NP>& poles, T Ts) {
    const auto sampled = sampled_poles(poles, Ts);
    if (!sampled) {
        return pid_invalid<T>();
    }
    const ElementarySymmetric<T> zs = elementary_symmetric(sampled->z); // σ, ρ, π
    const T                      scale = damp::max(T{1}, sampled->magnitude);
    const T                      tol = T{64} * static_cast<T>(NP) * eps<T>() * scale * scale * scale;
    if (damp::abs(zs.sum.imag()) > tol || damp::abs(zs.pairs.imag()) > tol || damp::abs(zs.product.imag()) > tol) {
        return pid_invalid<T>(); // a complex pole without its conjugate
    }
    if (!damp::isfinite(b) || !damp::isfinite(one_minus_a) || b == T{0}) {
        return refused<PIDTuning<T>>(DesignStatus::singular);
    }
    //! w = 1 − z and 1 − a, formed without the cancellation near 1, and the symmetric functions of w.
    damp::array<damp::complex<T>, NP> w{};
    for (size_t i = 0; i < NP; ++i) {
        w[i] = one_minus_z(poles[i], Ts);
    }
    const ElementarySymmetric<T> ws = elementary_symmetric(w); // e₁, e₂, e₃
    if constexpr (NP == 2) {
        const T Kp = ((ws.sum.real() - ws.pairs.real()) - one_minus_a) / b; // b Kp = a − π
        const T Ki = ws.pairs.real() / (b * Ts);                            // b Ki Ts = 1 + a − σ − b Kp = (1 − z₁)(1 − z₂)
        return tuned(PIDGains<T>{.Kp = Kp, .Ki = Ki});
    } else {
        const T Kd = -(zs.product.real() * Ts) / b;                                      // b Kd/Ts = −π
        const T Kp = ((ws.pairs.real() - (T{2} * ws.product.real())) - one_minus_a) / b; // b Kp = a − ρ + 2π
        const T Ki = ws.product.real() / (b * Ts);                                       // b Ki Ts = 1 − σ + ρ − π = (1 − z₁)(1 − z₂)(1 − z₃)
        return tuned(PIDGains<T>{.Kp = Kp, .Ki = Ki, .Kd = Kd});
    }
}

/**
 * @brief The PI (two poles) or PID (three) that places s-plane poles on a first-order plant sampled at Ts
 *
 * The poles are s-plane poles, mapped to z = e^{s·Ts} as design::state_feedback(plant, Ts, Poles{…}) maps them. The
 * plant b₀/(a₁ s + a₀) is ZOH-discretized to G(z) = b/(z − a), a = e^{−x}, x = a₀Ts/a₁,
 * b = (b₀Ts/a₁)(1 − e^{−x})/x (evaluated without cancellation at small x, and b = b₀Ts/a₁ for an
 * integrator). The gains are matched against the runtime's own sampled law, the backward-Euler
 * integral and (Tf = 0) the backward-difference derivative, so the placement is exact at that Ts:
 * - PI: C(z) = K_p + Kᵢ T_s z/(z − 1). (z − a)(z − 1) + b (K_p (z − 1) + Kᵢ T_s z) = z² − σ z + π
 *   gives b·K_p = a − π and b·Kᵢ·T_s = 1 + a − σ − b·K_p = (1 − z₁)(1 − z₂).
 * - PID: C(z) = K_p + Kᵢ T_s z/(z − 1) + (K_d/T_s)(z − 1)/z, closed loop of third order, matched
 *   to z³ − σ z² + ρ z − π: b·K_d/T_s = −π, b·K_p = a − ρ + 2π, b·Kᵢ·T_s = (1 − z₁)(1 − z₂)(1 − z₃).
 *
 * σ, ρ, π are the elementary symmetric functions of the z poles, real for a conjugate-closed set.
 * At a fast Ts or a slow pole every z and a are near 1, and a − π, 1 + a − σ − b·K_p cancel to
 * the digits that are left (in float, Kᵢ of a current loop with R·Ts/L = 10⁻³ kept three). The
 * gains are formed instead in w = 1 − z, each wᵢ = (1 − e^{σᵢ}) + 2e^{σᵢ}sin²(ωᵢ/2) − j·e^{σᵢ}sin ωᵢ
 * (σᵢ + jωᵢ = sᵢ·Ts) and 1 − a without cancellation (one_minus_exp_neg_over_x): with eₖ the
 * elementary symmetric functions of w, b·K_p = e₁ − e₂ − (1 − a) and b·Kᵢ·T_s = e₂ for the PI,
 * b·K_p = e₂ − 2e₃ − (1 − a) and b·Kᵢ·T_s = e₃ for the PID.
 * A pole product above the sampled plant pole (z₁z₂ > a for the PI) needs K_p < 0, and z₁z₂ = a
 * gives K_p = 0, an I-only law. The PID's K_d = −z₁z₂z₃·T_s/b is negative for every s-plane set on a
 * plant with b > 0.
 *
 * Refused with invalid_parameter if b₀ = 0, a₁ = 0, a coefficient or pole is not finite, a pole has
 * Re(s) ≥ 0 (so a z-plane value in [0, 1] read as s is refused), or a complex pole has no conjugate;
 * singular if the sampled gain b is zero. Ts is the caller's to check.
 */
template<size_t NP, typename T>
    requires(NP == 2 || NP == 3)
[[nodiscard]] constexpr PIDTuning<T> sampled_placement(
    const TransferFunction<1, 2, T>&         plant,
    const damp::array<damp::complex<T>, NP>& poles,
    T                                        Ts
) {
    const T b0 = plant.num[0];
    const T a1 = plant.den[0];
    const T a0 = plant.den[1];
    if (!valid_static_gain(b0) || !valid_static_gain(a1) || !damp::isfinite(a0)) {
        return pid_invalid<T>();
    }
    const T x = a0 * Ts / a1; // the sampled plant's pole is a = e^{−x}
    const T held = one_minus_exp_neg_over_x(x);
    return place_sampled(x * held, (b0 * Ts / a1) * held, poles, Ts);
}

/** @brief A SISO plant as the all-pole transfer function b₀/den(s), or why it is not one. */
template<size_t NX, typename T>
struct AllPoleTF {
    TransferFunction<1, NX + 1, T> tf{};                                    ///< b₀/den(s), den monic
    DesignStatus                   status{DesignStatus::invalid_parameter}; ///< ok, or why the plant is refused
};

/**
 * @brief The all-pole transfer function b₀/den(s) of a SISO state-space plant
 *
 * ss2tf gives the monic denominator. A numerator coefficient above the constant one is a finite
 * zero unless it is cancellation residue, below √ε times the size of the terms that formed it,
 * so the verdict does not depend on the units of the states. Noise channels (G, H) do not enter.
 * invalid_sample_time on a discrete plant; invalid_parameter if D ≠ 0, the plant has a finite
 * zero, or there is no gain from u to y.
 */
template<size_t NX, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr AllPoleTF<NX, T> all_pole_tf(const StateSpace<NX, 1, 1, T, NW, NV>& sys) {
    const StateSpace plant{.A = sys.A, .B = sys.B, .C = sys.C, .D = sys.D, .Ts = sys.Ts};
    if (!damp::isfinite(plant.Ts) || plant.Ts != T{0}) {
        return {.status = DesignStatus::invalid_sample_time};
    }
    if (plant.D(0, 0) != T{0}) {
        return {.status = DesignStatus::invalid_parameter};
    }
    const auto tf = ::damp::ss2tf(plant);
    const auto scale = leverrier_num_scale(plant);
    const T    tol = damp::sqrt(eps<T>());
    for (size_t j = 1; j < NX; ++j) {
        if (damp::abs(tf.num[j]) > (tol * scale[j])) {
            return {.status = DesignStatus::invalid_parameter}; // a finite zero
        }
    }
    if (!(damp::abs(tf.num[NX]) > (tol * scale[NX]))) {
        return {.status = DesignStatus::invalid_parameter}; // no path from u to y
    }
    return {.tf = {.num = {tf.num[NX]}, .den = tf.den}, .status = DesignStatus::ok};
}

} // namespace damp::design::detail

#pragma pop_macro("PI")
