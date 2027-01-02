// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file phase_motor.hpp
 * @brief AC motors in the coordinates of their windings, for the tests of damp/motor/: coils with an inductance matrix that
 *        depends on the rotor's angle, a voltage across each, and the torque from the co-energy. No transform, and no dq. And the
 *        three legs of an inverter that drive them, each of which blanks between its two switches.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace damp::test {

inline constexpr double kPi = 3.14159265358979323846;

/** @brief One step of the classical Runge-Kutta method for ẋ = f(t, x), on a std::array. */
template<size_t N, typename F>
std::array<double, N> rk4(const F& f, double t, const std::array<double, N>& x, double h) {
    const auto along = [](const std::array<double, N>& a, const std::array<double, N>& d, double s) {
        std::array<double, N> out{};
        for (size_t i = 0; i < N; ++i) {
            out[i] = a[i] + (s * d[i]);
        }
        return out;
    };
    const auto            k1 = f(t, x);
    const auto            k2 = f(t + (h / 2), along(x, k1, h / 2));
    const auto            k3 = f(t + (h / 2), along(x, k2, h / 2));
    const auto            k4 = f(t + h, along(x, k3, h));
    std::array<double, N> out = x;
    for (size_t i = 0; i < N; ++i) {
        out[i] += h / 6 * (k1[i] + (2 * k2[i]) + (2 * k3[i]) + k4[i]);
    }
    return out;
}

/** @brief Solves L·i = b by elimination with pivots. */
template<size_t N>
std::array<double, N> solve(std::array<std::array<double, N>, N> L, std::array<double, N> b) {
    for (size_t c = 0; c < N; ++c) {
        size_t p = c;
        for (size_t r = c + 1; r < N; ++r) {
            p = std::abs(L[r][c]) > std::abs(L[p][c]) ? r : p;
        }
        std::swap(L[p], L[c]);
        std::swap(b[p], b[c]);
        for (size_t r = 0; r < N; ++r) {
            const double k = (r == c) ? 0.0 : L[r][c] / L[c][c];
            for (size_t j = c; j < N; ++j) {
                L[r][j] -= k * L[c][j];
            }
            b[r] -= k * b[c];
        }
    }
    for (size_t c = 0; c < N; ++c) {
        b[c] /= L[c][c];
    }
    return b;
}

/**
 * @brief Coils on a turning shaft: the flux linkages ψ = L(θ)·i + ψ_magnet(θ), ψ̇ = v − R·i, and the torque ∂W'/∂θ of the
 *        co-energy W' = ½·iᵀL(θ)i + iᵀψ_magnet(θ), by central differences
 *
 * @tparam Coils inductance(j, k, theta), magnet(k, theta), and resistance(k), with theta the electrical angle
 */
template<size_t N, typename Coils>
struct PhaseMotor {
    Coils  coils{};
    double pole_pairs{1};
    double J{1};
    double B{0};
    double load{0};

    using Currents = std::array<double, N>;
    using State = std::array<double, N + 2>; ///< the flux linkages, the shaft's angle [rad], and its speed [rad/s]

    [[nodiscard]] double co_energy(const Currents& i, double theta) const {
        double w = 0;
        for (size_t j = 0; j < N; ++j) {
            w += i[j] * coils.magnet(j, theta);
            for (size_t k = 0; k < N; ++k) {
                w += 0.5 * i[j] * coils.inductance(j, k, theta) * i[k];
            }
        }
        return w;
    }

    [[nodiscard]] double torque(const Currents& i, double theta) const {
        constexpr double d = 1e-4;
        const auto       slope = [&](double h) { return (co_energy(i, theta + h) - co_energy(i, theta - h)) / (2 * h); };
        return pole_pairs * ((4 * slope(d)) - slope(2 * d)) / 3; // fourth order
    }

    [[nodiscard]] Currents currents(const State& x) const {
        const double                         theta = pole_pairs * x[N];
        std::array<std::array<double, N>, N> L{};
        Currents                             psi{};
        for (size_t j = 0; j < N; ++j) {
            psi[j] = x[j] - coils.magnet(j, theta);
            for (size_t k = 0; k < N; ++k) {
                L[j][k] = coils.inductance(j, k, theta);
            }
        }
        return solve(L, psi);
    }

    /** @brief The state with the currents i at the shaft's angle and speed. */
    [[nodiscard]] State with_currents(const Currents& i, double angle, double speed) const {
        State x{};
        for (size_t j = 0; j < N; ++j) {
            x[j] = coils.magnet(j, pole_pairs * angle);
            for (size_t k = 0; k < N; ++k) {
                x[j] += coils.inductance(j, k, pole_pairs * angle) * i[k];
            }
        }
        x[N] = angle;
        x[N + 1] = speed;
        return x;
    }

    [[nodiscard]] State derivative(const State& x, const Currents& v) const {
        const Currents i = currents(x);
        State          dx{};
        for (size_t j = 0; j < N; ++j) {
            dx[j] = v[j] - (coils.resistance(j) * i[j]);
        }
        dx[N] = x[N + 1];
        dx[N + 1] = (torque(i, pole_pairs * x[N]) - load - (B * x[N + 1])) / J;
        return dx;
    }
};

/** @brief The stator of a synchronous machine of M phases: a leakage, the gap's even part, its second harmonic from the rotor's poles, and the magnets' sine. */
template<size_t M>
struct SynchronousCoils {
    double R{};
    double leakage{};
    double even{};   ///< L₀: a phase's inductance through the gap, its mean over the angle
    double second{}; ///< L₂: of cos 2θ, < 0 for magnets inside the rotor
    double flux{};

    [[nodiscard]] static double axis(size_t k) { return M == 2 ? kPi / 2 * static_cast<double>(k) : 2 * kPi / static_cast<double>(M) * static_cast<double>(k); }
    [[nodiscard]] double        inductance(size_t j, size_t k, double theta) const {
        return (j == k ? leakage : 0.0) + (even * std::cos(axis(j) - axis(k))) + (second * std::cos((2 * theta) - axis(j) - axis(k)));
    }
    [[nodiscard]] double magnet(size_t k, double theta) const { return flux * std::cos(theta - axis(k)); }
    [[nodiscard]] double resistance(size_t /*k*/) const { return R; }

    // What a dq model calls the same machine
    [[nodiscard]] constexpr double Ld() const { return leakage + (static_cast<double>(M) / 2 * (even + second)); }
    [[nodiscard]] constexpr double Lq() const { return leakage + (static_cast<double>(M) / 2 * (even - second)); }
};

/**
 * @brief The state after one PWM period of three legs on a star of windings, each leg's pulse centered in the period
 *
 * Both of a leg's switches are off for @p dead_time [s] after either one opens. The current then holds the leg where its diodes put it:
 * low for a current out of the leg, so the rising edge is late, and high for one into it, so the falling edge is. The sign is the
 * current's at that edge, ripple included. A leg at a duty of 0 or 1 does not switch.
 */
template<typename Coils>
typename PhaseMotor<3, Coils>::State pwm_period(
    const PhaseMotor<3, Coils>& motor, typename PhaseMotor<3, Coils>::State x, const std::array<double, 3>& duties, double v_dc, double dead_time, double Ts
) {
    enum Waits { rise,
                 delayed_rise,
                 fall,
                 delayed_fall,
                 nothing };
    std::array<double, 3> pole{};
    std::array<double, 3> edge{};
    std::array<Waits, 3>  waits{};
    for (size_t k = 0; k < 3; ++k) {
        const bool switches = duties[k] > 0 && duties[k] < 1;
        edge[k] = switches ? (1 - duties[k]) * Ts / 2 : Ts;
        waits[k] = switches ? rise : nothing;
        pole[k] = (duties[k] >= 1) ? v_dc : 0;
    }
    for (double t = 0; t < Ts;) {
        const auto   k = static_cast<size_t>(std::min_element(edge.begin(), edge.end()) - edge.begin());
        const double until = std::min(edge[k], Ts);
        const double star = (pole[0] + pole[1] + pole[2]) / 3; // of a balanced winding
        const int    steps = 1 + static_cast<int>((until - t) / 2.5e-5);
        for (int j = 0; j < steps && until > t; ++j) {
            x = rk4([&](double /*t*/, const auto& z) { return motor.derivative(z, {pole[0] - star, pole[1] - star, pole[2] - star}); }, 0.0, x, (until - t) / steps);
        }
        t = until;
        if (t >= Ts) {
            break;
        }
        const double i = motor.currents(x)[k];
        const bool   blanks = dead_time > 0 && ((waits[k] == rise && i > 0) || (waits[k] == fall && i < 0));
        if (blanks) {
            edge[k] = t + dead_time;
            waits[k] = (waits[k] == rise) ? delayed_rise : delayed_fall;
        } else if (waits[k] == rise || waits[k] == delayed_rise) {
            pole[k] = v_dc;
            edge[k] = (1 + duties[k]) * Ts / 2;
            waits[k] = fall;
        } else {
            pole[k] = 0;
            edge[k] = Ts;
            waits[k] = nothing;
        }
    }
    return x;
}

/** @brief An induction machine's three stator and three rotor windings, the rotor's shorted and with the stator's turns. */
struct InductionCoils {
    double Rs{};
    double Rr{};
    double leakage_s{};
    double leakage_r{};
    double mutual{}; ///< between two windings whose axes meet

    [[nodiscard]] static double axis(size_t k) { return 2 * kPi / 3 * static_cast<double>(k % 3); }
    [[nodiscard]] double        inductance(size_t j, size_t k, double theta) const {
        const double turn = ((j < 3) ? 0.0 : theta) - ((k < 3) ? 0.0 : theta);
        return (j == k ? (j < 3 ? leakage_s : leakage_r) : 0.0) + (mutual * std::cos(axis(j) - axis(k) + turn));
    }
    [[nodiscard]] double magnet(size_t /*k*/, double /*theta*/) const { return 0; }
    [[nodiscard]] double resistance(size_t k) const { return k < 3 ? Rs : Rr; }

    [[nodiscard]] double Lm() const { return 1.5 * mutual; }
    [[nodiscard]] double Ls() const { return Lm() + leakage_s; }
    [[nodiscard]] double Lr() const { return Lm() + leakage_r; }
};

} // namespace damp::test
