// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// IWYU pragma: private

#pragma once

/**
 * @file weakening.hpp
 * @brief Finds the dq current that makes a torque inside a voltage and a current limit, for the synchronous and for the induction machine
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"

namespace damp::motor {

namespace detail {

using ::damp::detail::convert; ///< The core's as<U>() conversion, named once in the motor pack

/** @brief 2π: the radians of a turn, where the equations need an ω. */
template<typename T>
inline constexpr T two_pi = T{2} * damp::numbers::pi_v<T>;

/** @brief The largest voltage or current the searches below square: a limit left unbounded is taken as this one. */
template<typename T>
inline constexpr T largest_squared = static_cast<T>(damp::is_same_v<T, float> ? 1e15 : 1e150);

/** @brief √(I² − i²) for |i| ≤ I, and 0 past it: what a current circle leaves the other axis. */
template<typename T>
[[nodiscard]] constexpr T circle_rest(T i_max, T i) {
    return damp::sqrt(damp::max((i_max - i) * (i_max + i), T{0}));
}

/** @brief A function's value and its slope at one point. */
template<typename T>
struct ValueSlope {
    T value{}; ///< f(x)
    T slope{}; ///< f'(x)
};

/**
 * @brief The root between `below`, where f ≤ 0, and `above`, where f > 0, by at most 8 steps of Newton's method from x
 *
 * A step that leaves the bracket halves it instead.
 */
template<typename T, typename Fn>
[[nodiscard]] constexpr T bracketed_root(const Fn& f, T below, T above, T x) {
    for (int k = 0; k < 8; ++k) {
        const ValueSlope<T> at = f(x);
        const T             step = (damp::abs(at.slope) > T{0}) ? at.value / at.slope : above - below;
        if (!(damp::abs(step) > T{4} * damp::numeric_limits<T>::epsilon() * damp::abs(x))) {
            break;
        }
        (at.value > T{0} ? above : below) = x;
        const T next = x - step;
        x = (next > damp::min(below, above) && next < damp::max(below, above)) ? next : (below + above) / T{2};
    }
    return x;
}

/**
 * @brief The voltage of a synchronous machine in steady state at one speed, as a sum of squares, and the currents it admits
 *
 * With τ = i_q·(λ + ΔL·i_d) the torque over (m/2)·p, and ΔL = L_d − L_q, the cross terms of
 * v_d = R·i_d − ω·L_q·i_q and v_q = R·i_q + ω·(L_d·i_d + λ) add up to 2·R·ω·τ, the copper's and the
 * shaft's shares of the power. So
 *
 *     |v|² = X_d²·(i_d + h)² + X_q²·i_q² + E² + P·τ
 *
 * with X² = R² + ω²·L², h = ω²·L_d·λ/X_d², E = R·ω·λ/X_d, and P = 2·R·ω. On a curve of constant τ it is
 * convex in i_d, and for a given τ the voltage limit is an ellipse with upright axes: the two searches
 * below rest on that, and need no start of their own.
 *
 * Every torque here is ≥ 0. A caller mirrors a negative one, (i_q, ω, τ) → (−i_q, −ω, −τ), which keeps |v|.
 */
template<typename T>
struct SteadyVoltage {
    T lambda{}; ///< [Wb] magnet flux
    T dL{};     ///< [H] L_d − L_q
    T Xd2{};    ///< [Ω²] R² + ω²·L_d²
    T Xq2{};    ///< [Ω²] R² + ω²·L_q²
    T h{};      ///< [A] −h is the i_d of the least voltage
    T E2{};     ///< [V²] what is left there, without torque
    T P{};      ///< [V²/(Wb·A)] 2·R·ω

    constexpr SteadyVoltage(T R, T Ld, T Lq, T lambda_in, T omega)
        : lambda(lambda_in), dL(Ld - Lq), Xd2((R * R) + (omega * omega * Ld * Ld)), Xq2((R * R) + (omega * omega * Lq * Lq)), P(T{2} * R * omega) {
        if (Xd2 > T{0}) { // R = 0 at standstill takes no voltage at all
            const T e = omega * lambda;
            h = e * omega * Ld / Xd2;
            E2 = (e * R) * (e * R) / Xd2;
        }
    }

    /** @brief The torque of a current, over (m/2)·p. */
    [[nodiscard]] constexpr T torque(T i_d, T i_q) const { return i_q * (lambda + (dL * i_d)); }

    /** @brief |v|² at a current. */
    [[nodiscard]] constexpr T squared(T i_d, T i_q) const {
        return (Xd2 * (i_d + h) * (i_d + h)) + (Xq2 * i_q * i_q) + E2 + (P * torque(i_d, i_q));
    }

    /**
     * @brief The current of torque τ nearest to i_d, and below it, whose voltage fits; empty when none does
     *
     * |v|² less its i_q² term's curvature is a parabola below it that touches it, so each step to the
     * parabola's root stays short of the answer, and a parabola without a root says that there is none. Without
     * saliency the first step is the answer.
     */
    [[nodiscard]] constexpr damp::optional<DirectQuadrature<T>> weakened(T tau, T i_d, T v2) const {
        T i_q{};
        for (int k = 0;; ++k) {
            const T flux = lambda + (dL * i_d);
            if (tau > T{0}) {
                if (!(flux > T{0})) {
                    return damp::nullopt;
                }
                i_q = tau / flux;
            }
            const T excess = (Xd2 * (i_d + h) * (i_d + h)) + (Xq2 * i_q * i_q) + E2 + (P * tau) - v2;
            if (!(excess > T{0}) || k == 5) {
                return DirectQuadrature<T>{.d = i_d, .q = i_q};
            }
            const T half_slope = (Xd2 * (i_d + h)) - ((tau > T{0}) ? Xq2 * i_q * i_q * dL / flux : T{0});
            const T disc = (half_slope * half_slope) - (Xd2 * excess);
            if (!(half_slope > T{0}) || disc < T{0}) {
                return damp::nullopt;
            }
            i_d -= excess / (half_slope + damp::sqrt(disc));
        }
    }

    /** @brief A current on the limits, its torque, and how fast that torque's square grows with the room under the voltage limit. */
    struct Corner {
        DirectQuadrature<T> i{};     ///< [A] the current
        T                   tau{};   ///< [Wb·A] its torque, 0 when the limits share no current
        T                   slope{}; ///< [Wb²·A²/V²] d(τ²)/d(room)
    };

    /**
     * @brief The most torque on X_d²·(i_d + h)² + X_q²·i_q² ≤ room, inside the circle
     *
     * On the ellipse the torque is largest at the root of a quadratic in i_d + h. Where that point is outside the
     * circle it is `on_circle`, the circle's own best, if the room allows that, and else where the two meet, the root of another.
     */
    [[nodiscard]] constexpr Corner corner(T room, const DirectQuadrature<T>& on_circle, T i_max) const {
        if (!(room > T{0})) {
            return {};
        }
        const T magnet = (lambda - (dL * h)) * Xd2;
        const T root = damp::sqrt((magnet * magnet) + (T{8} * dL * dL * Xd2 * room));
        const T i_d = ((root > T{0}) ? T{2} * dL * room / (magnet + root) : T{0}) - h;
        const T i_q = damp::sqrt(damp::max(room - (Xd2 * (i_d + h) * (i_d + h)), T{0}) / Xq2);
        if (!((i_d * i_d) + (i_q * i_q) > i_max * i_max)) {
            const T flux = lambda + (dL * i_d);
            return {.i = {.d = i_d, .q = i_q}, .tau = i_q * flux, .slope = flux * flux / Xq2}; // at the best i_d, moving it adds nothing
        }
        if (!((Xd2 * (on_circle.d + h) * (on_circle.d + h)) + (Xq2 * on_circle.q * on_circle.q) > room)) {
            return {.i = on_circle, .tau = torque(on_circle.d, on_circle.q)};
        }
        const T a = Xd2 - Xq2;
        const T b = Xd2 * h;
        const T c = (b * h) + (Xq2 * i_max * i_max) - room;
        const T disc = (b * b) - (a * c);
        const T den = b + damp::sqrt(damp::max(disc, T{0}));
        const T met = (den > T{0}) ? -c / den : -i_max;
        if (disc < T{0} || damp::abs(met) > i_max) {
            return {}; // the whole circle is past the voltage
        }
        const T rest = circle_rest(i_max, met);
        const T flux = lambda + (dL * met);
        const T turn = (a * met) + b; // half of d(room)/d(i_d) along the circle
        return {.i = {.d = met, .q = rest}, .tau = rest * flux, .slope = (turn > T{0}) ? flux * ((dL * rest * rest) - (met * flux)) / turn : T{0}};
    }

    /**
     * @brief The current of the most torque inside |v|² ≤ v2 and |i| ≤ i_max, empty when no current fits
     *
     * `id_circle` is the i_d of the most torque on the circle, for where the voltage allows that.
     *
     * The torque's own share of the voltage, P·τ, makes the ellipse's size depend on the answer: τ = corner(v2 − E² − P·τ).τ.
     * The squares of both sides are close to lines in τ, without saliency and at a motor's top speed exactly so, and
     * Newton's method solves them.
     */
    [[nodiscard]] constexpr damp::optional<DirectQuadrature<T>> most_torque(T id_circle, T v2, T i_max) const {
        const DirectQuadrature<T> on_circle{.d = id_circle, .q = circle_rest(i_max, id_circle)};
        if (!(squared(on_circle.d, on_circle.q) > v2)) {
            return on_circle;
        }
        T high = torque(on_circle.d, on_circle.q);
        if (P > T{0}) { // driving: past this torque the ellipse misses the circle
            const T apart = damp::max(h - i_max, T{0});
            high = damp::clamp((v2 - E2 - (Xd2 * apart * apart)) / P, T{0}, high);
        }
        const auto at = [&](T tau) { return corner(v2 - E2 - (P * tau), on_circle, i_max); };
        const auto past = [&](T tau) {
            const Corner c = at(tau);
            return ValueSlope<T>{.value = (tau - c.tau) * (tau + c.tau), .slope = (T{2} * tau) + (P * c.slope)};
        };
        const Corner best = at(bracketed_root(past, T{0}, high, high));
        if (!(best.tau > T{0})) {
            return damp::nullopt;
        }
        return best.i;
    }

    /** @brief The longest current whose voltage can be inside v_max at all, or i_max: what stands in for a circle left unbounded. */
    [[nodiscard]] constexpr T reach(T v_max, T i_max) const {
        const T crossed = P * dL / T{2};                                              // R·ω·ΔL
        const T det = damp::sqrt(damp::max((Xd2 * Xq2) - (crossed * crossed), T{0})); // R² + ω²·L_d·L_q
        const T emf = damp::sqrt(E2 + (Xd2 * h * h));                                 // |ω|·λ
        return (det > T{0} && v_max < largest_squared<T>) ? damp::min(i_max, (v_max + emf) * damp::sqrt(Xd2 + Xq2) / det) : i_max;
    }
};

/** @brief A current inside both limits, and whether it makes less than the torque asked for. */
template<typename T>
struct LimitedCurrent {
    DirectQuadrature<T> i{};            ///< [A] the current
    bool                limited{false}; ///< a limit took torque away
};

/**
 * @brief The current of a synchronous machine for the torque τ ≥ 0: at the wished i_d while the voltage allows it, then at a lower one, and the most torque where none fits
 *
 * @param m         the machine at its speed
 * @param tau       [Wb·A] the torque over (m/2)·p, ≥ 0
 * @param id_wish   [A] the i_d to make it with where there is voltage to spare
 * @param id_circle [A] the i_d of the most torque of the whole current, where there is
 * @param v_max     [V] the voltage limit
 * @param i_max     [A] the current limit
 */
template<typename T>
[[nodiscard]] constexpr LimitedCurrent<T> limited_current(const SteadyVoltage<T>& m, T tau, T id_wish, T id_circle, T v_max, T i_max) {
    if (const auto i = m.weakened(tau, id_wish, v_max * v_max); i && !(i->abs() > i_max)) {
        return {.i = *i};
    }
    if (const auto most = m.most_torque(id_circle, v_max * v_max, i_max); most && !(m.torque(most->d, most->q) > static_cast<T>(1.01) * tau)) { // 1 %: a torque at the very limit may fail above by a rounding
        return {.i = *most, .limited = true};
    }
    return {.i = {.d = -damp::min(m.h, i_max), .q = T{0}}, .limited = true}; // past the top speed: the least voltage there is
}

/**
 * @brief The voltage of an induction machine in steady state at one rotor speed, by its ratio x = i_q/i_d
 *
 * The slip is x/T_r, so at a fixed x every current and voltage is proportional to i_d: |v|² = i_d²·f(x), with
 * f = (R_s − L·ω_e·x)² + (R_s·x + L_s·ω_e)², ω_e = ω_r + x/T_r, and L = σ·L_s. f is a polynomial of degree 4, and the torque
 * i_d·i_q = i_d²·x. One variable is left, the slip counted exactly. Every torque here is ≥ 0, as in `SteadyVoltage`.
 */
template<typename T>
struct SlipVoltage {
    T a0{}; ///< [Ω²] f's coefficients, from x⁰
    T a1{}; ///< [Ω²] of x
    T a2{}; ///< [Ω²] of x², > 0
    T a3{}; ///< [Ω²] of x³, < 0 while braking
    T a4{}; ///< [Ω²] of x⁴

    constexpr SlipVoltage(T Rs, T Ls, T L, T Tr, T omega_r) {
        const T slip = T{1} / Tr;
        const T q = Rs + (Ls * slip); // v_q = (q·x + L_s·ω_r)·i_d
        const T e = Ls * omega_r;
        const T d = L * omega_r; // v_d = (R_s − d·x − L·slip·x²)·i_d
        a0 = (Rs * Rs) + (e * e);
        a1 = T{2} * ((q * e) - (Rs * d));
        a2 = (q * q) + (d * d) - (T{2} * Rs * L * slip);
        a3 = T{2} * d * L * slip;
        a4 = L * slip * L * slip;
    }

    /** @brief |v|²/i_d². */
    [[nodiscard]] constexpr T f(T x) const { return a0 + (x * (a1 + (x * (a2 + (x * (a3 + (x * a4))))))); }

    /** @brief d f/dx. */
    [[nodiscard]] constexpr T df(T x) const { return a1 + (x * ((T{2} * a2) + (x * ((T{3} * a3) + (x * T{4} * a4))))); }

    /**
     * @brief The x of the most torque per volt, the pull-out point: the first one where f/x is least
     *
     * It is the first root of g(x) = 3·a4·x⁴ + 2·a3·x³ + a2·x² − a0, which is alone and below √(a0/a2) while driving.
     * Braking, a3 < 0 puts it above that. Near the slip that stops the frame's own rotation there can be two more: then
     * the bracket ends at g's first peak, which keeps the one of the lower slip.
     */
    [[nodiscard]] constexpr T pull_out() const {
        const auto g = [this](T x) {
            return ValueSlope<T>{
                .value = (x * x * (a2 + (x * ((T{2} * a3) + (x * T{3} * a4))))) - a0,
                .slope = x * ((T{2} * a2) + (x * ((T{6} * a3) + (x * T{12} * a4)))),
            };
        };
        const T x0 = damp::sqrt(a0 / a2);
        if (!(a3 < T{0})) {
            return bracketed_root(g, T{0}, x0, x0);
        }
        const T disc = (T{9} * a3 * a3) - (T{24} * a4 * a2);
        const T peak = (disc > T{0}) ? T{2} * a2 / (damp::sqrt(disc) - (T{3} * a3)) : T{0};
        const T high = (peak > x0 && g(peak).value > T{0}) ? peak : damp::max(x0, -(T{2} * a3) / (T{3} * a4));
        return bracketed_root(g, x0, high, high);
    }

    /** @brief The least x ≥ x_wish whose voltage fits at the torque i_d·i_q = product, empty when none does. */
    [[nodiscard]] constexpr damp::optional<T> weakened(T product, T x, T v2) const {
        for (int k = 0;; ++k) {
            const T excess = (product * f(x)) - (v2 * x);
            if (!(excess > T{0}) || k == 5) {
                return x;
            }
            const T slope = v2 - (product * df(x));
            const T curve = a2 + damp::min(x * ((T{3} * a3) + (x * T{6} * a4)), T{0}); // f's own here, or less: a step short of the root
            const T disc = (slope * slope) - (T{4} * product * curve * excess);
            if (!(slope > T{0}) || disc < T{0}) {
                return damp::nullopt;
            }
            x += T{2} * excess / (slope + damp::sqrt(disc));
        }
    }

    /** @brief The x of the most torque inside |v|² ≤ v2, |i| ≤ i_max, and i_d ≤ i_d_cap ≤ i_max/√2. */
    [[nodiscard]] constexpr T most_torque(T v2, T i_max, T i_d_cap) const {
        const T ratio = i_max / i_d_cap;
        const T x_current = damp::min(damp::sqrt((ratio - T{1}) * (ratio + T{1})), static_cast<T>(1e6)); // all of the current at i_d_cap
        const T cap2 = i_d_cap * i_d_cap;
        if (!(cap2 * f(x_current) > v2)) {
            return x_current;
        }
        const T i2 = i_max * i_max;
        const T x_volts = pull_out();
        if (!(v2 * (T{1} + (x_volts * x_volts)) > i2 * f(x_volts)) && !(v2 > cap2 * f(x_volts))) {
            return x_volts; // the voltage is the only limit there
        }
        // Where the voltage meets the cap, below x_current, or the current, above it: √f = √(c0 + c2·x²), whose left side is close to a line
        const bool capped = x_volts < x_current;
        const T    c0 = v2 / (capped ? cap2 : i2);
        const T    c2 = capped ? T{0} : c0;
        const auto past = [&](T x) {
            const T volts = damp::sqrt(f(x));
            const T most = damp::sqrt(c0 + (c2 * x * x));
            return ValueSlope<T>{.value = volts - most, .slope = (df(x) / (T{2} * volts)) - (c2 * x / most)};
        };
        return bracketed_root(past, x_volts, x_current, x_current);
    }
};

} // namespace detail

} // namespace damp::motor
