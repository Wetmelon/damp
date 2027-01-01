// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_integral_limits.cpp
 * @brief IntegralLimits means one thing on every law (#701): the integral's own share of the command,
 *        without u_op, stays in its range on a PID, a PR, an LQI, and an LQGI, with either anti-windup,
 *        with several integrators and inputs, and with the integrators paired with inputs
 */

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/law.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using test::within_ulps;

namespace {

constexpr double                 kTs = 0.01;
constexpr design::IntegralLimits kShare{.lower = -0.3, .upper = 0.5};
constexpr design::AntiWindup     kUnwind{.tracking_time = 0.05};

/** @brief A reference that winds an integral up against each end of its range in turn. */
template<typename T>
T swing(int k) {
    return ((k / 400) % 2 == 0) ? T{4} : T{-4};
}

/** @brief @p share within [@p lower, @p upper] to a few ulps of the terms it is the sum of, @p scale. */
template<typename T>
bool inside(T share, T lower, T upper, T scale) {
    const T tol = T{16} * eps<T>() * scale;
    return share >= lower - tol && share <= upper + tol;
}

// ---- one input ------------------------------------------------------------------------

/** @brief The I term of a PID, or a PR's resonant sum: the command less u_op and the proportional term. */
template<typename Law, typename T>
void check_siso_share(Law law, T Kp, T u_op, T y_op) {
    bool at_lower = false;
    bool at_upper = false;
    T    y{0}; // about the point
    for (int k = 0; k < 2000; ++k) {
        const T r = swing<T>(k);
        const T u = law.step(y_op + r, y_op + y);
        const T share = (u - u_op) - (Kp * (r - y));
        const T scale = damp::abs(u_op) + (damp::abs(Kp) * T{16}) + damp::abs(y_op) * damp::abs(Kp);
        CHECK(inside(share, static_cast<T>(-0.3), T{0.5}, scale));
        at_lower = at_lower || share <= static_cast<T>(-0.29);
        at_upper = at_upper || share >= static_cast<T>(0.49);
        y = (static_cast<T>(0.9) * y) + (static_cast<T>(0.05) * (u - u_op)); // too weak to reach r: the integral winds up
    }
    CHECK(at_lower);
    CHECK(at_upper);
}

// ---- several integrators and inputs ---------------------------------------------------

/** @brief Two channels whose inputs drive both, by @p c. */
constexpr StateSpace<2, 2, 2> coupled(double c) {
    return {.A = Matrix{{-1.0, 0.0}, {0.0, -1.5}}, .B = Matrix{{1.0, c}, {c, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
}
constexpr design::LQRCost        kCost{.Q = diag(1.0, 1.0), .R = diag(0.1, 0.1)};
constexpr design::KalmanNoise    kNoise{.Q = diag(0.1, 0.1), .R = diag(1e-4, 1e-4)};
constexpr design::IntegralAction kBoth{.Q = diag(20.0, 20.0)};
constexpr design::IntegralAction kPaired{.Q = diag(20.0, 20.0), .paired_inputs = {0, 1}};
constexpr design::IntegralLimits kShares{.lower = {-0.3, -0.2}, .upper = {0.5, 0.4}};
constexpr design::OperatingPoint kPoint{.x = {5.0, 7.0}, .u = {40.0, -30.0}, .y = {5.0, 7.0}};

/** @brief The integrators' share of the command, −K_ξ·ξ, off the law's own gain. */
template<typename Law>
auto share_of(const Law& law) {
    const auto       K = law.gains();
    constexpr size_t NU = decltype(K)::rows();
    constexpr size_t NI = decltype(law.integral.xi)::rows();
    using T = damp::remove_cvref_t<decltype(K(0, 0))>;
    ColVec<NU, T> w{};
    for (size_t j = 0; j < NU; ++j) {
        for (size_t i = 0; i < NI; ++i) {
            w(j) -= K(j, decltype(K)::cols() - NI + i) * law.integral.xi(i);
        }
    }
    return w;
}

/** @brief Each input's share in its range at every command, and each range met. */
template<typename T, typename Law>
void check_shares(Law law, double c, const ColVec<2>& at, const design::IntegralLimits<2>& range = kShares) {
    const auto plant = discretize(coupled(c), kTs).value();
    bool       bound[2][2]{};
    ColVec<2>  x{};
    ColVec<2>  u_op = at(0) == 0.0 ? ColVec<2>{} : ColVec<2>(kPoint.u);
    for (int k = 0; k < 2400; ++k) {
        const ColVec<2> r{swing<double>(k), swing<double>(k + 200)};
        const auto      u = law.step(ColVec<2, T>(damp::as<T>(ColVec<2>(at + r))), ColVec<2, T>(damp::as<T>(ColVec<2>(at + x))));
        const auto      w = share_of(law);
        for (size_t j = 0; j < 2; ++j) {
            const T lower = static_cast<T>(range.lower[j]);
            const T upper = static_cast<T>(range.upper[j]);
            CHECK(inside(w(j), lower, upper, T{8}));
            bound[j][0] = bound[j][0] || w(j) <= lower + static_cast<T>(1e-3);
            bound[j][1] = bound[j][1] || w(j) >= upper - static_cast<T>(1e-3);
        }
        x = (plant.A * x) + (plant.B * (ColVec<2>(damp::as<double>(u)) - u_op));
    }
    CHECK((bound[0][0] && bound[0][1] && bound[1][0] && bound[1][1]));
}

/** @brief The three stores of the design @p Res, and the runtime from the result. */
template<const auto& Res, typename T>
void check_stores(double c, const ColVec<2>& at) {
    check_shares<T>(Law<Res, T>{}, c, at);
    check_shares<T>(typename Law<Res, T>::Tunable{}, c, at);
    check_shares<T>(typename Law<Res, T>::Dense{damp::as<T>(Res)}, c, at);
}

// one integrator, two inputs
constexpr StateSpace<1, 2, 1> kTwoForces{.A = Matrix{{-1.0}}, .B = Matrix{{1.0, 3.0}}, .C = Matrix{{1.0}}};
constexpr design::LQRCost     kOneCost{.Q = 1.0, .R = diag(0.1, 0.1)};

// named: inside a template clang deduces nothing from .Q (llvm/llvm-project#114870)
constexpr design::IntegralAction kOne{.Q = 20.0};
constexpr design::IntegralAction kOnePaired{.Q = 20.0, .paired_inputs = {0}};

} // namespace

TEST_SUITE("IntegralLimits") {
    TEST_CASE_TEMPLATE("A PID's I term and a PR's resonant sum stay in the range, about a point and about none", T, float, double) {
        constexpr design::FOPDT          model{.K = 0.5, .L = 0.01, .tau = 0.1};
        constexpr design::SIMC           rule{.tau_c = 0.5};
        constexpr design::PRSpec         spec{.Kp = 0.5, .Ki = 60.0, .frequency = 0.5, .bandwidth = 1.0};
        constexpr design::OperatingPoint far{.x = {}, .u = {3.0}, .y = {2.0}};
        const auto                       of = [](const auto& res) {
            REQUIRE(res.success);
            return damp::as<T>(res);
        };
        const T Kp = static_cast<T>(design::pid(model, kTs, rule).gains.Kp);
        check_siso_share(PIController<T>{of(design::pid(model, kTs, rule, kShare))}, Kp, T{0}, T{0});
        check_siso_share(PIController<T>{of(design::pid(model, kTs, rule, kShare, kUnwind))}, Kp, T{0}, T{0});
        check_siso_share(PIController<T, Holds::point>{of(design::pid(model, kTs, rule, kShare, far))}, Kp, T{3}, T{2});
        check_siso_share(PIController<T, Holds::point>{of(design::pid(model, kTs, rule, kShare, kUnwind, far))}, Kp, T{3}, T{2});
        check_siso_share(PRController{of(design::pr(spec, kTs, kShare))}, T{0.5}, T{0}, T{0});
        check_siso_share(PRController{of(design::pr(spec, kTs, kShare, kUnwind))}, T{0.5}, T{0}, T{0});
        check_siso_share(PRController{of(design::pr(spec, kTs, kShare, far))}, T{0.5}, T{3}, T{2});
    }

    TEST_CASE_TEMPLATE("An LQI of one input is the hand formula: ξ between lower/J and upper/J, J = −K_ξ", T, float, double) {
        constexpr StateSpace  plant{.A = Matrix{{-1.0}}, .B = Matrix{{0.5}}, .C = Matrix{{1.0}}};
        static constexpr auto kRes = design::state_feedback(plant, kTs, design::LQRCost{.Q = 1.0, .R = 0.1}, kOne, design::SetpointWeights{.b = 0.0}, kShare);
        static_assert(kRes.success);
        Law<kRes, T> law;
        const T      Kx = static_cast<T>(kRes.K(0, 0));
        const T      J = static_cast<T>(-kRes.K(0, 1));
        REQUIRE(J > T{0});
        const T lower = static_cast<T>(-0.3) / J;
        const T upper = static_cast<T>(0.5) / J;
        const T h = static_cast<T>(kTs);
        T       xi{0};
        T       e{0};
        T       x{0};
        for (int k = 0; k < 2000; ++k) {
            xi = damp::clamp(xi + (h * e), lower, upper);
            const T u_hand = (J * xi) - (Kx * x);
            const T u = law.step(swing<T>(k), x);
            CHECK(within_ulps(u, u_hand, T{64}, T{1}));
            e = swing<T>(k) - x;
            x = (static_cast<T>(0.99) * x) + (static_cast<T>(0.005) * u);
        }
    }

    TEST_CASE_TEMPLATE("Two integrators on two coupled inputs: each share stays in its own range", T, float, double) {
        const ColVec<2> none{};
        const ColVec<2> at(kPoint.y);
        SUBCASE("an LQI, conditional integration") {
            static constexpr auto kRes = design::state_feedback(coupled(0.5), kTs, kCost, kBoth, kShares);
            check_stores<kRes, T>(0.5, none);
        }
        SUBCASE("an LQI, back-calculation, about a point") {
            static constexpr auto kRes = design::state_feedback(coupled(0.5), kTs, kCost, kBoth, kShares, kUnwind, kPoint);
            check_stores<kRes, T>(0.5, at);
        }
        SUBCASE("an LQGI, inside an actuator's limits, about a point") {
            static constexpr auto kRes = design::state_feedback(
                coupled(0.5), kTs, kCost, kNoise, kBoth, kShares, kPoint, design::ActuatorLimits{.lower = {34.0, -36.0}, .upper = {46.0, -24.0}}
            );
            check_stores<kRes, T>(0.5, at);
        }
        SUBCASE("paired with inputs, conditional integration") {
            static constexpr auto kRes = design::state_feedback(coupled(0.5), kTs, kCost, kPaired, kShares);
            check_stores<kRes, T>(0.5, none);
        }
        SUBCASE("an LQGI paired with inputs, back-calculation, about a point") {
            static constexpr auto kRes = design::state_feedback(coupled(0.5), kTs, kCost, kNoise, kPaired, kShares, kUnwind, kPoint);
            check_stores<kRes, T>(0.5, at);
        }
    }

    TEST_CASE_TEMPLATE("Integrators paired against the gain's stronger terms keep the range, where the pairing's map alone grows without bound", T, float, double) {
        //! At c = 2 each input moves the other's channel more than its own: K_ξ's cross terms are 60 times
        //! the paired ones, and taking each share back through its own integrator alone diverged to Inf.
        static constexpr auto kRes = design::state_feedback(coupled(2.0), kTs, kCost, kPaired, design::IntegralLimits{.lower = {-0.5, -0.5}, .upper = {0.5, 0.5}});
        static_assert(kRes.success);
        LQI        law{damp::as<T>(kRes)};
        const auto plant = discretize(coupled(2.0), kTs).value();
        ColVec<2>  x{};
        for (int k = 0; k < 2400; ++k) {
            const auto u = law.step(ColVec<2, T>{swing<T>(k), swing<T>(k + 200)}, ColVec<2, T>(damp::as<T>(x)));
            const auto w = share_of(law);
            CHECK((inside(w(0), T{-0.5}, T{0.5}, T{64}) && inside(w(1), T{-0.5}, T{0.5}, T{64})));
            x = (plant.A * x) + (plant.B * ColVec<2>(damp::as<double>(u)));
        }
    }

    TEST_CASE("Paired with inputs, a share held at its limit leaves the other channel no error; through the pseudo-inverse it leaves the gain's coupling of the held one's") {
        const auto settle = [](const auto& action) {
            const auto res = design::state_feedback(coupled(0.5), kTs, kCost, action, design::IntegralLimits{.lower = {-0.3, -50.0}, .upper = {0.3, 50.0}});
            REQUIRE(res.success);
            LQI             law{res};
            const auto      plant = discretize(coupled(0.5), kTs).value();
            ColVec<2>       x{};
            const ColVec<2> load{-2.0, 0.0}; // more than input 0's integrator may carry
            for (int k = 0; k < 20000; ++k) {
                x = (plant.A * x) + (plant.B * ColVec<2>(law.step(ColVec{1.0, 1.0}, x) + load));
            }
            CHECK(std::abs(share_of(law)(0)) == doctest::Approx(0.3));
            return ColVec<2>(ColVec{1.0, 1.0} - x);
        };
        const auto paired = settle(kPaired);
        CHECK(std::abs(paired(0)) > 0.01); // held short
        CHECK(std::abs(paired(1)) < 1e-9);
        const auto spread = settle(kBoth);
        CHECK(std::abs(spread(0)) > 0.01);
        const auto K = design::state_feedback(coupled(0.5), kTs, kCost, kBoth).K;
        CHECK(spread(1) == doctest::Approx(-(K(1, 2) / K(1, 3)) * spread(0)).epsilon(1e-6));
    }

    TEST_CASE_TEMPLATE("With fewer integrators than inputs the share is the nearest one the integrators can make, and a pairing holds its own input's", T, float, double) {
        static constexpr design::IntegralLimits kRange{.lower = {-0.2, -5.0}, .upper = {0.2, 5.0}}; // input 0's, the one that moves less with ξ
        SUBCASE("through the pseudo-inverse: ξ + J⁺(sat(Jξ) − Jξ) by hand, short of input 0's range") {
            static constexpr auto kRes = design::state_feedback(kTwoForces, kTs, kOneCost, kOne, design::SetpointWeights{.b = 0.0}, kRange);
            static_assert(kRes.success);
            LQI          law{damp::as<T>(kRes)};
            const double J0 = -kRes.K(0, 1);
            const double J1 = -kRes.K(1, 1);
            const double norm = (J0 * J0) + (J1 * J1);
            double       xi = 0.0;
            double       past = 0.0;
            for (int k = 0; k < 400; ++k) { // a constant error, the plant held at 0
                static_cast<void>(law.step(T{1}, T{0}));
                if (k > 0) {
                    xi += kTs;
                    const double c0 = std::clamp(J0 * xi, -0.2, 0.2) - (J0 * xi);
                    const double c1 = std::clamp(J1 * xi, -5.0, 5.0) - (J1 * xi);
                    xi += ((J0 * c0) + (J1 * c1)) / norm;
                }
                CHECK(within_ulps(law.integral.xi(0), static_cast<T>(xi), T{256}));
                past = std::max(past, static_cast<double>(share_of(law)(0)) - 0.2);
            }
            CHECK(past > 0.0); // what IntegralLimits' Doxygen says: a share can stay past its range here
        }
        SUBCASE("paired with input 0: its share is in its range") {
            static constexpr auto kRes = design::state_feedback(
                kTwoForces, kTs, kOneCost, kOnePaired, design::SetpointWeights{.b = 0.0}, kRange
            );
            static_assert(kRes.success);
            LQI law{damp::as<T>(kRes)};
            for (int k = 0; k < 800; ++k) {
                static_cast<void>(law.step((k < 400) ? T{1} : T{-1}, T{0}));
                CHECK(inside(share_of(law)(0), static_cast<T>(-0.2), static_cast<T>(0.2), T{1}));
            }
            CHECK(within_ulps(share_of(law)(0), static_cast<T>(-0.2), T{16}));
        }
    }

    TEST_CASE_TEMPLATE("The range holds from the first command, through a retune, and a new range from the next; one that does not bind leaves ξ as it is", T, float, double) {
        const auto res = design::state_feedback(coupled(0.5), kTs, kCost, kBoth, design::IntegralLimits{.lower = {0.1, -0.2}, .upper = {0.5, 0.4}});
        REQUIRE(res.success);
        LQI law{damp::as<T>(res)};
        static_cast<void>(law.step(ColVec<2, T>{}, ColVec<2, T>{}));
        CHECK(within_ulps(share_of(law)(0), static_cast<T>(0.1), T{32})); // a range without 0: ξ starts in it
        for (int k = 0; k < 300; ++k) {
            static_cast<void>(law.step(ColVec<2, T>{T{1}, T{1}}, ColVec<2, T>{}));
        }
        CHECK(within_ulps(share_of(law)(0), T{0.5}, T{32}));

        auto K = law.gains();
        for (size_t j = 0; j < 2; ++j) {
            for (size_t i = 0; i < 4; ++i) {
                K(j, i) = K(j, i) * T{3}; // the same ξ asks three times the share
            }
        }
        REQUIRE(law.set_gains(K));
        static_cast<void>(law.step(ColVec<2, T>{T{1}, T{1}}, ColVec<2, T>{}));
        CHECK(within_ulps(share_of(law)(0), T{0.5}, T{32}));
        CHECK(within_ulps(share_of(law)(1), static_cast<T>(0.4), T{32}));

        REQUIRE(law.set_limits(design::IntegralLimits{.lower = {T{-1}, T{-1}}, .upper = {T{0.25}, T{0.125}}}));
        static_cast<void>(law.step(ColVec<2, T>{T{1}, T{1}}, ColVec<2, T>{}));
        CHECK(within_ulps(share_of(law)(0), T{0.25}, T{32}));
        CHECK(within_ulps(share_of(law)(1), T{0.125}, T{32}));

        for (int k = 1; k < 200; ++k) { // inside the range: not an ulp
            const ColVec<2, T> xi{static_cast<T>(0.0007) * static_cast<T>(k), static_cast<T>(-0.0011) * static_cast<T>(k)};
            law.integral.xi = xi;
            law.integral.hold_share(law.K, Bounds<2, T>{.lower = {T{-100}, T{-100}}, .upper = {T{100}, T{100}}});
            CHECK((law.integral.xi(0) == xi(0) && law.integral.xi(1) == xi(1)));
        }
    }

    TEST_CASE("track() leaves the share in the range, and the command short of the input tracked by what that takes") {
        const auto res = design::state_feedback(coupled(0.5), kTs, kCost, kPaired, kShares);
        REQUIRE(res.success);
        LQI law{res};
        for (int k = 0; k < 5; ++k) {
            law.track(ColVec{2.0, 0.1}, ColVec{0.0, 0.0}, ColVec{0.0, 0.0});
        }
        CHECK(share_of(law)(0) == doctest::Approx(0.5));
        CHECK(law.step(ColVec{0.0, 0.0}, ColVec{0.0, 0.0})(0) == doctest::Approx(0.5));
    }

    TEST_CASE("The designs refuse what set_limits refuses: an end not finite, a crossed range, a tracking time below 0, and on an LQ law a weight on a derivative") {
        using enum design::DesignStatus;
        const auto status = [](const auto&... opts) {
            const auto pid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs, opts...).status;
            const auto pr = design::pr({.Kp = 1.0, .Ki = 20.0, .frequency = 1.0, .bandwidth = 1.0}, kTs, opts...).status;
            CHECK(pid == pr);
            return pid;
        };
        const auto lq = [](const auto&... opts) { return design::state_feedback(coupled(0.5), kTs, kCost, kBoth, opts...).status; };
        auto       pi = PIController<double>{design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs)};
        auto       lqi = LQI{design::state_feedback(coupled(0.5), kTs, kCost, kBoth)};
        for (const double bad : {test::runtime_nan<double>(), test::runtime_inf<double>(), -test::runtime_inf<double>()}) {
            CHECK(status(design::IntegralLimits{.lower = bad, .upper = 1.0}) == invalid_parameter);
            CHECK(status(design::IntegralLimits{.lower = -1.0, .upper = bad}) == invalid_parameter);
            CHECK(status(design::AntiWindup{.tracking_time = bad}) == invalid_parameter);
            CHECK(lq(design::IntegralLimits{.lower = {-1.0, bad}, .upper = {1.0, 1.0}}) == invalid_parameter);
            CHECK(lq(design::AntiWindup{.tracking_time = bad}) == invalid_parameter);
            CHECK(lq(design::SetpointWeights{.b = bad}) == invalid_parameter);
            CHECK(lq(design::SetpointWeights{.b = 0.5, .c = bad}) == invalid_parameter);
            CHECK_FALSE(pi.set_limits(design::IntegralLimits{.lower = bad, .upper = 1.0}));
            CHECK_FALSE(lqi.set_limits(design::IntegralLimits{.lower = {-1.0, bad}, .upper = {1.0, 1.0}}));
        }
        CHECK(status(design::IntegralLimits{.lower = 1.0, .upper = -1.0}) == invalid_parameter);
        CHECK(lq(design::IntegralLimits{.lower = {-1.0, 2.0}, .upper = {1.0, 1.0}}) == invalid_parameter);
        CHECK(lq(design::AntiWindup{.tracking_time = -0.1}) == invalid_parameter);
        CHECK(lq(design::SetpointWeights{.b = 0.5, .c = 0.0}) == invalid_parameter);
        CHECK(lq(design::SetpointWeights{.b = 0.5}, kShares, kUnwind) == ok);
    }
}
