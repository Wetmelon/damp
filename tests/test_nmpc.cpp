// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <random>

#include "damp/control.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using design::ActuatorLimits;
using design::ActuatorRateLimits;
using design::DesignStatus;
using design::LQRCost;
using design::nmpc;
using design::OperatingPoint;
using design::QPIterations;
using design::StateLimits;

namespace {

/// A cart with a pendulum on it: x = [position, speed, angle from upright, its rate], u = the force
struct CartPole {
    template<typename T>
    constexpr ColVec<4, T> operator()(const ColVec<4, T>& x, const ColVec<1, T>& u) const {
        constexpr T M{0.5};
        constexpr T l = static_cast<T>(0.3);
        constexpr T g = static_cast<T>(9.81);
        constexpr T m = static_cast<T>(0.2);
        const auto [s, c] = damp::sincos(x[2]);
        const T per_mass = T{1} / (M + (m * s * s));
        const T a = (u[0] + (m * s * ((l * x[3] * x[3]) - (g * c)))) * per_mass;
        return {x[1], a, x[3], ((g * s) - (a * c)) / l};
    }
};

/// A planar multirotor: x = [x, z, tilt, and their rates], u = the thrust of the left and the right rotor, and a mass that may change
template<typename T = double>
struct Planar {
    T mass = static_cast<T>(0.5);

    template<typename U>
    [[nodiscard]] constexpr Planar<U> as() const {
        return {.mass = static_cast<U>(mass)};
    }
    constexpr ColVec<6, T> operator()(const ColVec<6, T>& x, const ColVec<2, T>& u) const {
        const auto [s, c] = damp::sincos(x[2]);
        const T thrust = (u[0] + u[1]) / mass;
        return {x[3], x[4], x[5], -(thrust * s), (thrust * c) - static_cast<T>(9.81), (u[1] - u[0]) * T{20}};
    }
};

/// Three carts on springs, with two forces: a linear plant
struct Springs {
    template<typename T>
    constexpr ColVec<4, T> operator()(const ColVec<4, T>& x, const ColVec<2, T>& u) const {
        const T pull = T{8} * (x[1] - x[0]);
        return {x[2], x[3], pull + u[0] - (x[2] * T{0.25}), (T{3} * x[0]) - pull + u[1]}; // unstable
    }
};

constexpr double kTs = 0.03;
constexpr auto   kUpright = OperatingPoint{.x = {0.0, 0.0, 0.0, 0.0}, .u = 0.0};
constexpr auto   kCost = LQRCost{.Q = diag(5.0, 0.1, 10.0, 0.1), .R = 0.05};
constexpr auto   kForce = ActuatorLimits{.lower = -5.0, .upper = 5.0};
constexpr auto   kTrack = StateLimits{.states = {0}, .lower = -0.3, .upper = 0.3};
constexpr auto   kSwingUp = nmpc<40>(CartPole{}, kTs, kCost, kUpright, kForce, kTrack);
static_assert(kSwingUp.success);

/// The plant a period on, by 10 steps, in double
template<typename F, size_t NX, size_t NU>
ColVec<NX, double> after(const F& f, ColVec<NX, double> x, const ColVec<NU, double>& u, double Ts) {
    for (int i = 0; i < 10; ++i) {
        x = detail::rk4_step<NX, NU, double>(f, x, u, Ts / 10.0);
    }
    return x;
}

template<size_t N, typename T>
double largest(const ColVec<N, T>& v) {
    double out = 0.0;
    for (size_t i = 0; i < N; ++i) {
        out = std::max(out, std::abs(static_cast<double>(v(i))));
    }
    return out;
}

/**
 * The same plan for a linear model as one QP on the inputs, written here without the recursion: min ½UᵀHU + fᵀU over the whole horizon, each
 * limit a row. In double, where its Hessian keeps enough digits.
 */
template<size_t NP, typename F, NMPCShape S>
ColVec<NP * S.nu, double> condensed(const design::NMPCResult<F, S, double>& res, const ColVec<S.nx, double>& x0, const ColVec<S.nu, double>& before, const ColVec<S.nx, double>& x_ref, const ColVec<S.nu, double>& u_ref) {
    constexpr size_t NX = S.nx;
    constexpr size_t NU = S.nu;
    constexpr size_t N = NP * NU;
    constexpr size_t kRows = NP * ((2 * NU) + (2 * NU) + (2 * S.nxc)); // one-sided: the box, the rate, the states

    const auto               m = detail::rk4_jacobian<NX, NU, double>(res.model, ColVec<NX, double>{}, ColVec<NU, double>{}, res.Ts);
    Matrix<NX, N, double>    G{};
    ColVec<NX, double>       free = x0;
    Matrix<N, N, double>     H{};
    ColVec<N, double>        f{};
    Matrix<kRows, N, double> A{};
    ColVec<kRows, double>    b{};
    size_t                   row = 0;
    const auto               limit = [&](const Matrix<1, N, double>& a, double lower, double upper) {
        for (size_t c = 0; c < N; ++c) {
            A(row, c) = a(0, c);
            A(row + 1, c) = -a(0, c);
        }
        b(row) = upper;
        b(row + 1) = -lower;
        row += 2;
    };
    for (size_t k = 0; k < NP; ++k) {
        Matrix<NU, N, double> E{};
        for (size_t i = 0; i < NU; ++i) {
            E(i, (k * NU) + i) = 1.0;
        }
        const ColVec<NX, double> ex = free - x_ref;
        H = H + (G.transpose() * (res.cost.Q * G)) + (E.transpose() * (res.cost.R * E)) + (G.transpose() * (res.cost.N * E)) + (E.transpose() * (res.cost.N.transpose() * G));
        f = f + (G.transpose() * (res.cost.Q * ex)) - (E.transpose() * (res.cost.R * u_ref)) - (G.transpose() * (res.cost.N * u_ref)) + (E.transpose() * (res.cost.N.transpose() * ex));
        for (size_t i = 0; i < NU; ++i) {
            Matrix<1, N, double> a{};
            a(0, (k * NU) + i) = 1.0;
            limit(a, res.limits.actuator.lower(i), res.limits.actuator.upper(i));
            if constexpr (S.ndu > 0) {
                const double from = k == 0 ? before(i) : 0.0;
                if (k > 0) {
                    a(0, ((k - 1) * NU) + i) = -1.0;
                }
                limit(a, (res.limits.actuator_rate.lower(i) * res.Ts) + from, (res.limits.actuator_rate.upper(i) * res.Ts) + from);
            }
        }
        G = (m.A * G) + (m.B * E);
        free = m.A * free;
        for (size_t i = 0; i < S.nxc; ++i) {
            const size_t         j = res.limited_states[i];
            Matrix<1, N, double> a{};
            for (size_t c = 0; c < N; ++c) {
                a(0, c) = G(j, c);
            }
            limit(a, res.limits.state.lower(i) - free(j), res.limits.state.upper(i) - free(j));
        }
    }
    H = H + (G.transpose() * (res.terminal * G));
    f = f + (G.transpose() * (res.terminal * (free - x_ref)));
    for (size_t r = row; r < kRows; ++r) {
        b(r) = 1.0; // no limit of this kind: 0 <= 1
    }
    const Matrix<N, N, double> symmetric = (H + H.transpose()) * 0.5;
    const auto                 qp = design::solve_qp(symmetric, f, A, b);
    REQUIRE(qp.status == QPStatus::Success);
    return qp.x;
}

} // namespace

TEST_SUITE("Nonlinear MPC") {
    TEST_CASE("a design and its ticks are constant-evaluated") {
        static constexpr auto kShort = nmpc<5>(CartPole{}, kTs, kCost, kUpright, kForce, kTrack);
        static_assert(kShort.success);
        constexpr auto kU = [] {
            Law<kShort, float> law{};
            const float        first = law.step({0.0F, 0.0F, 0.02F, 0.0F});
            const float        second = law.step({0.0F, 0.0F, 0.5F, 0.0F}); // far enough to reach the limit
            return ColVec{first, second, static_cast<float>(law.last_iterations())};
        }();
        static_assert(kU(0) > 0.3F && kU(0) < 2.0F); // the cart goes under the pendulum
        static_assert(kU(1) == 5.0F && kU(2) > 0.0F);
    }

    TEST_CASE("the step of the model and its Jacobians are the step's own, for a model with a Jacobian and without") {
        const ColVec     x{0.1, -0.4, 2.0, 3.0};
        const ColVec     u{1.5};
        const auto       m = detail::rk4_jacobian<4, 1, double>(CartPole{}, x, u, 0.05);
        const auto       of_x = [&](const ColVec<4, double>& at) { return detail::rk4_step<4, 1, double>(CartPole{}, at, u, 0.05); };
        const auto       of_u = [&](const ColVec<1, double>& at) { return detail::rk4_step<4, 1, double>(CartPole{}, x, at, 0.05); };
        const auto       A = detail::central_difference<4>(of_x, x, 1e-5);
        const auto       B = detail::central_difference<4>(of_u, u, 1e-5);
        constexpr double kClose = 1e-7;
        for (size_t i = 0; i < 4; ++i) {
            CHECK(std::abs(m.B(i, 0) - B(i, 0)) < kClose);
            for (size_t j = 0; j < 4; ++j) {
                CHECK(std::abs(m.A(i, j) - A(i, j)) < kClose);
            }
        }
    }

    TEST_CASE("near the point, and inside the limits, the law is the LQR of the same cost, and the QP takes no iteration") {
        const auto lqr = design::state_feedback(design::linearize(CartPole{}, kUpright), kTs, kCost);
        const auto res = nmpc<20>(CartPole{}, kTs, kCost, kUpright, kForce, kTrack);
        REQUIRE(lqr.success);
        REQUIRE(res.success);
        for (const double size : {1e-2, 1e-3}) {
            NMPC         law{res};
            const ColVec x{size, -size, size, 2.0 * size};
            const double u = law.step(x);
            const double linear = -(lqr.K * x)[0];
            CHECK(std::abs(u - linear) < (200.0 * size * size * size) + (2e-5 * std::abs(linear))); // the model's curve is of the third order there, and its step by RK4
            CHECK(law.last_iterations() == 0);
            CHECK_FALSE(law.saturated());
        }
    }

    TEST_CASE("on a linear plant the first plan is the optimum of the whole QP, at every limit") {
        constexpr OperatingPoint rest{.x = {0.0, 0.0, 0.0, 0.0}, .u = {0.0, 0.0}};
        static constexpr auto    res = nmpc<12>(
            Springs{}, 0.05, LQRCost{.Q = diag(20.0, 10.0, 1.0, 1.0), .R = diag(0.1, 0.2)}, rest, ActuatorLimits{.lower = {-3.0, -2.5}, .upper = {3.0, 4.0}},
            ActuatorRateLimits{.lower = {-30.0, -20.0}, .upper = {30.0, 20.0}},
            StateLimits{.states = {2, 1}, .lower = {-0.5, -2.0}, .upper = {0.5, 2.0}, .softness = {.lower = {0.0, 0.0}, .upper = {0.0, 0.0}}}
        );
        static_assert(res.success);
        std::mt19937                           gen(11);
        std::uniform_real_distribution<double> d(-1.0, 1.0);
        size_t                                 held = 0;
        for (int trial = 0; trial < 60; ++trial) {
            const ColVec x{0.25 * d(gen), 0.25 * d(gen), 0.4 * d(gen), 0.5 * d(gen)};
            const ColVec x_ref{0.1 * d(gen), 0.1 * d(gen), 0.0, 0.0};
            const ColVec u_ref{d(gen), d(gen)};
            const ColVec before{2.0 * d(gen), 2.0 * d(gen)};
            NMPC         law{res};
            law.track(before, x);
            const auto u = law.step(x_ref, u_ref, x);
            const auto whole = condensed<12>(res, x, before, x_ref, u_ref);
            REQUIRE(law.last_qp_status() == QPStatus::Success);
            for (size_t k = 0; k < 12; ++k) {
                for (size_t i = 0; i < 2; ++i) {
                    CHECK(law.planned_inputs()[k](i) == doctest::Approx(whole((k * 2) + i)).epsilon(1e-6));
                }
            }
            CHECK(u(0) == doctest::Approx(whole(0)).epsilon(1e-6));
            held += law.last_iterations() > 0 ? 1U : 0U;

            // the same plan in float
            Law<res, float> deployed;
            deployed.track(before.as<float>(), x.as<float>());
            CHECK(largest(ColVec<2, double>(deployed.step(x_ref.as<float>(), u_ref.as<float>(), x.as<float>()).as<double>() - u)) < 2e-4);
        }
        CHECK(held > 40); // most of them at a limit
    }

    TEST_CASE("a pendulum swings up from hanging, in float, inside the force and the track, from a cold start") {
        for (const double from : {0.0, 0.15, -0.2}) {
            Law<kSwingUp, float> law;
            ColVec               x{from, 0.0, numbers::pi_v<double>, 0.0};
            double               upright = 0.0;
            double               furthest = 0.0;
            for (int k = 0; k < 200; ++k) {
                const ColVec u{static_cast<double>(law.step(x.as<float>()))};
                REQUIRE(law.last_qp_status() == QPStatus::Success);
                CHECK(std::abs(u[0]) <= 5.0);
                x = after(CartPole{}, x, u, kTs);
                furthest = std::max(furthest, std::abs(x[0]));
                upright = std::abs(std::remainder(x[2], 2.0 * numbers::pi_v<double>)) > 0.05 ? k * kTs : upright;
            }
            CAPTURE(from);
            CHECK(upright < 2.5);
            CHECK(furthest < 0.302); // the limit is soft
            CHECK(std::abs(x[0]) < 1e-3);
        }
    }

    TEST_CASE("the plan in float is the plan in double, over a horizon on which the plant's fast mode grows 20,000 times") {
        // 1.5 s at 6.8 rad/s. The Hessian of a QP on the inputs grows with the square of that, past what a float resolves
        static constexpr auto res = nmpc<50>(CartPole{}, kTs, kCost, kUpright, kForce);
        static_assert(res.success);
        NMPC            wide{res};
        Law<res, float> law;
        ColVec          x{0.0, 0.0, 2.5, 0.0};
        for (int k = 0; k < 100; ++k) {
            const ColVec u{wide.step(x)};
            const ColVec f{static_cast<double>(law.step(x.as<float>()))};
            CHECK(std::abs(u[0] - f[0]) < 0.03); // of 5 N
            x = after(CartPole{}, x, u, kTs);
        }
        CHECK(std::abs(x[2]) < 0.05);
    }

    TEST_CASE("the plan converges on a state held still, and then follows the model exactly") {
        NMPC         law{kSwingUp};
        const ColVec x{0.1, 0.0, 1.0, 0.0};
        law.update(x);
        double last = law.control();
        double move = 1.0;
        for (int i = 0; i < 12; ++i) { // Newton steps of the same problem
            const double u = law.control();
            move = std::abs(u - last);
            last = u;
        }
        CHECK(move < 1e-9);
        double off = 0.0;
        for (size_t k = 0; k < 40; ++k) {
            const auto next = detail::rk4_step<4, 1, double>(CartPole{}, law.planned_states()[k], law.planned_inputs()[k], kTs);
            off = std::max(off, largest(ColVec<4, double>(next - law.planned_states()[k + 1])));
        }
        CHECK(off < 1e-8);
    }
}

TEST_SUITE("Nonlinear MPC of two inputs") {
    constexpr double kHover = 0.5 * 0.5 * 9.81;
    constexpr double kPeriod = 0.02;
    constexpr auto   kFlight = nmpc<40>(
        Planar<>{}, kPeriod, LQRCost{.Q = diag(40.0, 40.0, 2.0, 2.0, 2.0, 0.1), .R = diag(0.5, 0.5)}, OperatingPoint{.x = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, .u = {kHover, kHover}},
        ActuatorLimits{.lower = {0.0, 0.0}, .upper = {5.0, 5.0}}, StateLimits{.states = {2}, .lower = -0.6, .upper = 0.6}
    );
    static_assert(kFlight.success);

    TEST_CASE("a multirotor goes 3 m aside with its tilt and its thrusts inside their limits") {
        Law<kFlight, float> law;
        ColVec              x{-3.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double              tilt = 0.0;
        double              sank = 0.0;
        for (int k = 0; k < 250; ++k) {
            const ColVec u = law.step(x.as<float>()).as<double>();
            CHECK(std::min(u[0], u[1]) >= 0.0);
            CHECK(std::max(u[0], u[1]) <= 5.0);
            x = after(Planar<>{}, x, u, kPeriod);
            tilt = std::max(tilt, std::abs(x[2]));
            sank = std::max(sank, std::abs(x[1]));
        }
        CHECK(tilt > 0.5); // it uses what it has
        CHECK(tilt < 0.61);
        CHECK(sank < 0.5); // it gives up some height for the tilt
        CHECK(largest(x) < 2e-2);
    }

    TEST_CASE("it follows a planned circle, whose references it sees ahead") {
        // the inputs of the flat outputs are left to the law: the reference has the position and the speed alone
        constexpr double kRate = 1.5; // [rad/s]
        const auto       on_circle = [](double t) { return ColVec{std::cos(kRate * t) - 1.0, std::sin(kRate * t), 0.0, -kRate * std::sin(kRate * t), kRate * std::cos(kRate * t), 0.0}; };
        const auto       fly = [&](bool ahead) {
            Law<kFlight, float> law;
            ColVec              x = on_circle(0.0);
            double              off = 0.0;
            for (int k = 0; k < 400; ++k) {
                decltype(law)::StatePreview x_ref{};
                decltype(law)::InputPreview u_ref{};
                for (size_t i = 0; i < x_ref.size(); ++i) {
                    x_ref[i] = on_circle(kPeriod * (k + (ahead ? static_cast<double>(i) : 0.0))).as<float>();
                }
                for (auto& u : u_ref) {
                    u = ColVec{kHover, kHover}.as<float>();
                }
                x = after(Planar<>{}, x, ColVec<2, double>(law.step(x_ref, u_ref, x.as<float>()).as<double>()), kPeriod);
                if (k > 150) {
                    const auto at = on_circle(kPeriod * (k + 1));
                    off = std::max(off, std::hypot(x[0] - at[0], x[1] - at[1]));
                }
            }
            return off;
        };
        const double with = fly(true);
        const double without = fly(false);
        CHECK(with < 0.12);
        CHECK(without > 3.0 * with);
    }

    TEST_CASE("another mass is another hover, and the law takes both") {
        NMPC           law{kFlight.as<float>()};
        const Planar<> heavy{.mass = 0.7};
        const auto     settle = [&] {
            ColVec x{0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            for (int k = 0; k < 400; ++k) {
                x = after(heavy, x, ColVec<2, double>(law.step(x.as<float>()).as<double>()), kPeriod);
            }
            return x;
        };
        CHECK(settle()[1] < -0.02); // the lighter model's hover lets it sink
        CHECK(law.set_plant(damp::as<float>(heavy)));
        CHECK(law.set_operating_point(OperatingPoint{.x = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, .u = {1.4 * kHover, 1.4 * kHover}}));
        CHECK(law.operating_point().u(0) == doctest::Approx(1.4 * kHover));
        CHECK(std::abs(settle()[1]) < 1e-4);

        CHECK_FALSE(law.set_plant(Planar<float>{.mass = runtime_nan<float>()}));
        CHECK_FALSE(law.set_operating_point(OperatingPoint{.x = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, .u = {runtime_nan<double>(), 0.0}}));
        CHECK(std::abs(settle()[1]) < 1e-4); // nothing changed
    }
}

TEST_SUITE("Nonlinear MPC at run time") {
    TEST_CASE("a limit is changed by its option, and refused where it is no box or none of the design's") {
        NMPC law{kSwingUp.as<float>()};
        CHECK(law.actuator_limits().upper[0] == 5.0F);
        CHECK(law.state_limits().states[0] == 0);
        CHECK(law.set_limits(ActuatorLimits{.lower = -1.0, .upper = 2.0}));
        CHECK(law.actuator_limits().upper[0] == 2.0F);
        CHECK(law.step({0.0F, 0.0F, 0.15F, 0.0F}) == doctest::Approx(2.0F));
        CHECK(law.saturated());
        CHECK_FALSE(law.set_limits(ActuatorLimits{.lower = 1.0, .upper = -1.0}));
        CHECK_FALSE(law.set_limits(ActuatorLimits{.lower = -runtime_nan<double>(), .upper = 1.0}));
        CHECK_FALSE(law.set_limits(StateLimits{.states = {1}, .lower = -1.0, .upper = 1.0})); // another state
        CHECK(law.set_limits(StateLimits{.states = {0}, .lower = -1.0, .upper = 1.0}));
        CHECK(law.actuator_limits().upper[0] == 2.0F);
        CHECK(law.state_limits().upper[0] == 1.0F);
    }

    TEST_CASE("a limit on the rate holds between ticks, from the command that the plant received") {
        static constexpr auto res = nmpc<20>(CartPole{}, kTs, kCost, kUpright, kForce, ActuatorRateLimits{.lower = -40.0, .upper = 40.0});
        static_assert(res.success);
        Law<res, float> law;
        ColVec          x{0.0, 0.0, 0.2, 0.0};
        double          before = 0.0;
        for (int k = 0; k < 100; ++k) {
            const ColVec u{static_cast<double>(law.step(x.as<float>()))};
            CHECK(std::abs(u[0] - before) < (40.0 * kTs) + 1e-5);
            before = u[0];
            x = after(CartPole{}, x, u, kTs);
        }
        CHECK(largest(x) < 2e-2);

        law.reset();
        law.track(3.0F, ColVec{0.0F, 0.0F, 0.0F, 0.0F});
        CHECK(law.step({0.0F, 0.0F, -0.1F, 0.0F}) == doctest::Approx(3.0F - (40.0F * 0.03F))); // as fast as it may, from 3 N
        law.back_calculate(0.0F);
        CHECK(law.last_command() == 0.0F);
        CHECK(law.step({0.0F, 0.0F, -0.1F, 0.0F}) == doctest::Approx(-40.0F * 0.03F));
    }

    TEST_CASE("a redesign keeps the plan and the limits, and one of another period or that failed is refused") {
        NMPC law{kSwingUp.as<float>()};
        REQUIRE(law.set_limits(ActuatorLimits{.lower = -3.0, .upper = 3.0}));
        static_cast<void>(law.step({0.0F, 0.0F, 0.1F, 0.0F}));
        const auto softer = nmpc<40>(CartPole{}, kTs, LQRCost{.Q = diag(5.0, 0.1, 10.0, 0.1), .R = 5.0}, kUpright, kForce, kTrack);
        CHECK(law.set_gains(softer.as<float>()));
        CHECK(law.actuator_limits().upper[0] == 3.0F);
        CHECK_FALSE(law.set_gains(nmpc<40>(CartPole{}, 0.02, kCost, kUpright, kForce, kTrack).as<float>()));
        CHECK_FALSE(law.set_gains(nmpc<40>(CartPole{}, kTs, kCost, kUpright, kForce, StateLimits{.states = {1}, .lower = -1.0, .upper = 1.0}).as<float>()));
        CHECK_FALSE(law.set_gains(nmpc<40>(CartPole{}, kTs, LQRCost{.Q = diag(5.0, 0.1, 10.0, 0.1), .R = -1.0}, kUpright, kForce, kTrack).as<float>()));
        CHECK(law.valid());

        decltype(law) empty{};
        CHECK_FALSE(empty.valid());
        CHECK(empty.step({0.0F, 0.0F, 0.1F, 0.0F}) == 0.0F);
        CHECK(empty.set_gains(softer.as<float>()));
        CHECK(empty.valid());
        CHECK(empty.actuator_limits().upper[0] == 5.0F);
    }

    TEST_CASE("a plan on which the model has no finite numbers is dropped, and the next state starts another") {
        Law<kSwingUp, float> law;
        const ColVec         x{0.0F, 0.0F, 0.1F, 0.0F};
        const float          u = law.step(x);
        static_cast<void>(law.step({0.0F, 0.0F, runtime_nan<float>(), 0.0F}));
        CHECK(law.last_qp_status() == QPStatus::NonFinite);
        CHECK(law.last_command() == u); // held
        static_cast<void>(law.step(x));
        CHECK(law.last_qp_status() == QPStatus::Success);
        CHECK(damp::isfinite(law.last_command()));
        CHECK(damp::test::within_ulps(law.last_command(), u, 64.0F));
    }

    TEST_CASE("the design in the type, as a member, and by its type alone are one law") {
        Law<kSwingUp, float>                 folded;
        Law<kSwingUp, float>::Tunable        tunable;
        runtime_t<decltype(kSwingUp), float> named{kSwingUp.as<float>()};
        static_assert(sizeof(folded) < sizeof(tunable)); // the design takes no RAM
        ColVec x{0.0F, 0.0F, 3.0F, 0.0F};
        for (int k = 0; k < 20; ++k) {
            const float u = folded.step(x);
            CHECK(damp::test::within_ulps(tunable.step(x), u, 16384.0F, 5.0F));
            CHECK(damp::test::within_ulps(named.step(x), u, 16384.0F, 5.0F));
            x = detail::rk4_step<4, 1, float>(CartPole{}, x, ColVec{u}, 0.03F);
        }
        static_assert(law_crc<float>(kSwingUp) != law_crc<float>(nmpc<40>(CartPole{}, kTs, kCost, kUpright, kForce))); // a model without members has none to count
    }

    TEST_CASE("a design says what is wrong with it") {
        CHECK(nmpc<10>(CartPole{}, kTs, kCost, OperatingPoint{.x = {0.0, 0.0, 0.5, 0.0}, .u = 0.0}).status == DesignStatus::not_at_rest);
        CHECK(nmpc<10>(CartPole{}, kTs, LQRCost{.Q = diag(1.0, 1.0, 1.0, 1.0), .R = -1.0}, kUpright).status == DesignStatus::bad_weights);
        CHECK(nmpc<10>(CartPole{}, 0.0, kCost, kUpright).status == DesignStatus::invalid_sample_time);
        CHECK(nmpc<10>(CartPole{}, kTs, kCost, kUpright, ActuatorLimits{.lower = 1.0, .upper = -1.0}).status == DesignStatus::invalid_parameter);
        CHECK(nmpc<10>(CartPole{}, kTs, kCost, kUpright, StateLimits{.states = {4}, .lower = -1.0, .upper = 1.0}).status == DesignStatus::bad_index_lists);
        CHECK(nmpc<10>(CartPole{}, kTs, kCost, kUpright, QPIterations{.max_iterations = 0}).status == DesignStatus::invalid_parameter);
        CHECK(nmpc<10>(CartPole{}, kTs, design::BrysonWeights{.x_max = {0.1, 1.0, 0.1, 1.0}, .u_max = {5.0}}, kUpright).status == DesignStatus::ok);
    }

    TEST_CASE("it is the model that costs: without limits there is no QP to hold") {
        static constexpr auto res = nmpc<40>(CartPole{}, kTs, kCost, kUpright);
        static_assert(res.success);
        static_assert(sizeof(Law<res, float>) < sizeof(Law<kSwingUp, float>) / 2);
        Law<res, float> law;
        ColVec          x{0.0, 0.0, 1.0, 0.0};
        for (int k = 0; k < 150; ++k) {
            x = after(CartPole{}, x, ColVec{static_cast<double>(law.step(x.as<float>()))}, kTs);
        }
        CHECK(largest(x) < 1e-2);
        CHECK_FALSE(law.saturated());
    }
}
