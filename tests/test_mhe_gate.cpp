// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// An MHE behind an InnovationGate (#549). A reading that the gate rejects, or that is not finite, leaves the
// window a sample short, so with no limit active the estimate, the NIS, and the status are those of a
// KalmanFilter with the same gate, on the same readings, from the same start.

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/qp_solvers.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/innovation_gate.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/law.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.1;

/// A damped cart, continuous: the position read, the force its input.
constexpr StateSpace kCart{.A = {{0.0, 1.0}, {0.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
/// The same with its speed read too.
constexpr StateSpace kBoth{.A = kCart.A, .B = kCart.B, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};

constexpr design::KalmanNoise      kNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = Matrix{{2.5e-3}}};
constexpr design::KalmanNoise      kNoiseBoth{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = Matrix{{2.5e-3, 0.0}, {0.0, 1e-2}}};
constexpr design::RecursiveArrival kArrival{};
constexpr design::InnovationGate   kGate{.max_nis = 9.0};
constexpr design::StateLimits      kSpeed{.states = {1}, .lower = -0.2, .upper = 0.2, .softness = {.lower = {0.0}, .upper = {0.0}}};

/// A repeatable error of a reading, about uniform in ±1.
constexpr double wobble(size_t k) {
    return (static_cast<double>((k * 7919U) % 101U) / 50.0) - 1.0;
}

/// Glitches alone and in a run longer than the window, and readings that are not finite.
double glitch(size_t k) {
    if (k % 31 == 17) {
        return runtime_nan<double>();
    }
    return (k % 23 == 11 || (k >= 120 && k < 130)) ? 4.0 : 0.0;
}

/// What an estimator with a gate has: update(y, gate) and nis().
template<typename Est>
concept Gated = requires(Est& e, const ColVec<Est::shape.ny, typename Est::Result::scalar>& y, const design::InnovationGate<typename Est::Result::scalar>& gate) {
    e.update(y, gate);
    e.nis();
};

/// How far an MHE is from a KalmanFilter with the same gate, past the first ticks: its estimate, its NIS relative to 1 + NIS, and its statuses.
struct Gap {
    double state{0.0};
    double nis{0.0};
    double likelihood{0.0};
    size_t rejected{0};
    size_t refused{0};
    size_t other_status{0};
};

template<typename Est, typename Filter>
Gap gap_to_filter(Est& est, Filter& kf, size_t from = 0) {
    using T = Est::Result::scalar;
    constexpr size_t NY = Est::shape.ny;
    const auto       sys = kf.model();
    auto             x_true = kf.state();
    Gap              gap{};
    for (size_t k = 0; k < 260; ++k) {
        const ColVec u{0.3 * damp::sin(0.7 * static_cast<double>(k))};
        x_true = (sys.A * x_true) + (sys.B * u);
        ColVec<NY> y = sys.C * x_true;
        for (size_t i = 0; i < NY; ++i) {
            y(i) += 0.05 * wobble(k + (13 * i));
        }
        y(0) += glitch(k);
        kf.step(y, u, kGate);
        est.step(ColVec<NY, T>{damp::as<T>(y)}, ColVec{static_cast<T>(u(0))});
        gap.rejected += (est.last_status() == UpdateStatus::rejected) ? 1U : 0U;
        gap.refused += (est.last_status() == UpdateStatus::refused) ? 1U : 0U;
        gap.other_status += (est.last_status() == kf.last_status()) ? 0U : 1U;
        if (k >= from) {
            gap.state = damp::max(gap.state, (damp::as<double>(est.state()) - kf.state()).norm());
            gap.nis = damp::max(gap.nis, damp::abs(static_cast<double>(est.nis()) - kf.nis()) / (1.0 + kf.nis()));
            gap.likelihood = damp::max(gap.likelihood, damp::abs(static_cast<double>(est.log_likelihood()) - kf.log_likelihood()) / (1.0 + kf.nis()));
        }
    }
    return gap;
}

/// Checks design::mhe<NH> behind the gate against design::kalman's filter with the same options, in double and in float.
template<size_t NH, typename Sys, typename Noise, typename... Opts>
void check_against_filter(const Sys& plant, const Noise& noise, size_t from, const Opts&... opts) {
    const auto res = design::mhe<NH>(plant, kTs, noise, kArrival, kGate, opts...);
    const auto kf_res = design::kalman(plant, kTs, noise, opts...);
    REQUIRE(res.success);
    REQUIRE(kf_res.success);
    const auto check = [&](auto est, double tol) {
        KalmanFilter kf{kf_res};
        const Gap    gap = gap_to_filter(est, kf, from);
        CHECK(gap.rejected >= 10);
        CHECK(gap.refused >= 8);
        CHECK(gap.other_status == 0);
        CHECK(gap.state < tol);
        CHECK(gap.nis < tol);
        CHECK(gap.likelihood < tol);
    };
    check(MHE{res}, 2e-5);
    check(MHE{res.template as<float>()}, 1e-4);
}

inline constexpr auto kLawRes = design::mhe<4>(kCart, kTs, kNoise, kSpeed, kArrival, kGate);
inline constexpr auto kLateRes = design::mhe<4>(kCart, kTs, kNoise, kArrival, kGate, design::OutputDelay{0.05});

} // namespace

TEST_SUITE("MHE innovation gate") {
    TEST_CASE("a gated MHE is a KalmanFilter with the same gate, through glitches and readings that are not finite") {
        constexpr size_t                    settled = 60; // from P∞ the two start a period apart
        constexpr design::InitialCovariance start{.P0 = Matrix{{0.5, 0.1}, {0.1, 0.3}}};
        check_against_filter<6>(kCart, kNoise, settled);
        check_against_filter<1>(kCart, kNoise, settled);
        check_against_filter<6>(kCart, kNoise, 0, start); // from the same P₀, on every tick
        check_against_filter<6>(kBoth, kNoiseBoth, 0, start);
        check_against_filter<6>(kCart, kNoise, settled, design::InputDelay{0.05});
        check_against_filter<6>(kCart, kNoise, settled, design::InputDisturbance{.walk = 1e-3});
        check_against_filter<6>(kCart, kNoise, settled, design::InputDelay{0.05}, design::InputDisturbance{.walk = 1e-3});
    }

    TEST_CASE("a late reading is weighed with the covariance of the state it is of") {
        constexpr size_t settled = 60;
        check_against_filter<6>(kCart, kNoise, settled, design::OutputDelay{0.1});
        check_against_filter<6>(kCart, kNoise, settled, design::OutputDelay{0.05});
        check_against_filter<6>(kCart, kNoise, settled, design::OutputDelay<4>{0.3}); // more delay states than it needs
        check_against_filter<6>(kCart, kNoise, settled, design::OutputDelay{0.05}, design::InputDelay{0.05}, design::InputDisturbance{.walk = 1e-3});
        //! One output on time and one late: a rejected sample leaves a gap in two window states
        check_against_filter<6>(kBoth, kNoiseBoth, settled, design::OutputDelay<2, ColVec<2>>{{0.0, 0.15}});
        check_against_filter<6>(kBoth, kNoiseBoth, settled, design::OutputDelay<2, ColVec<2>>{{0.0, 0.2}});
    }

    TEST_CASE_TEMPLATE("with a limit active, a solver that factors the Hessian itself gives the same estimate through the gaps", T, float, double) {
        const auto res = design::mhe<5>(kCart, kTs, kNoise, kSpeed, kArrival, kGate).as<T>();
        REQUIRE(res.success);
        MHE    est{res};
        MHE    whole{res, ActiveSetSolver{}};
        size_t limited = 0;
        size_t rejected = 0;
        T      worst{0};
        for (size_t k = 0; k < 200; ++k) {
            const T      t = static_cast<T>(k) * static_cast<T>(kTs);
            const T      y = (T{0.5} * damp::sin(T{0.5} * t)) + static_cast<T>((0.05 * wobble(k)) + glitch(k));
            const ColVec u{(T{0.125} * damp::cos(T{0.5} * t))};
            est.step(ColVec{y}, u);
            whole.step(ColVec{y}, u);
            CHECK(est.last_status() == whole.last_status());
            CHECK(damp::abs(est.state()(1)) <= static_cast<T>(0.2) * (T{1} + (T{4} * eps<T>())));
            limited += (damp::abs(est.state()(1)) > static_cast<T>(0.199)) ? 1U : 0U;
            rejected += (est.last_status() == UpdateStatus::rejected) ? 1U : 0U;
            worst = damp::max(worst, (est.state() - whole.state()).norm());
        }
        CHECK(limited > 20);
        CHECK(rejected > 5);
        CHECK(worst < (damp::is_same_v<T, float> ? static_cast<T>(1e-3) : static_cast<T>(1e-6)));
    }

    TEST_CASE("a rejected reading costs that reading alone: the prediction stands, and leaves the window as rejected") {
        constexpr auto res = design::mhe<3>(kCart, kTs, kNoise, kArrival, kGate);
        MHE            est{res};
        const ColVec   u{0.0};
        for (size_t k = 0; k < 20; ++k) {
            est.step(ColVec{0.0}, u);
        }
        est.predict(u);
        const auto predicted = est.state();
        est.update(ColVec{5.0});
        CHECK(est.last_status() == UpdateStatus::rejected);
        CHECK(est.nis() > 9.0);
        CHECK(within_ulps(est.innovation(), ColVec{5.0 - predicted(0)}, 4.0));
        CHECK(within_ulps(est.state(), predicted, 4.0, 1.0));
        CHECK(est.last_arrival_status() == UpdateStatus::ok);
        for (size_t k = 0; k < 4; ++k) {
            CHECK(est.last_arrival_status() == UpdateStatus::ok);
            est.step(ColVec{0.0}, u);
            CHECK(est.last_status() == UpdateStatus::ok);
        }
        CHECK(est.last_arrival_status() == UpdateStatus::rejected);
        est.step(ColVec{0.0}, u);
        CHECK(est.last_arrival_status() == UpdateStatus::ok);

        //! One that is not finite costs one tick too, and keeps the NIS of the last one weighed
        const double nis = est.nis();
        est.step(ColVec{runtime_nan<double>()}, u);
        CHECK(est.last_status() == UpdateStatus::refused);
        CHECK(est.nis() == nis);
        est.step(ColVec{0.0}, u);
        CHECK(est.last_status() == UpdateStatus::ok);
    }

    TEST_CASE("a plant that jumped is found again: the covariance grows while its readings are rejected") {
        MHE          est{design::mhe<4>(kCart, kTs, kNoise, kArrival, kGate)};
        KalmanFilter kf{design::kalman(kCart, kTs, kNoise)};
        size_t       rejected = 0;
        for (size_t k = 0; k < 330; ++k) {
            const ColVec y{(k < 30) ? 0.0 : 2.0};
            est.step(y, ColVec{0.0});
            kf.step(y, ColVec{0.0}, kGate);
            CHECK(est.last_status() == kf.last_status());
            rejected += (est.last_status() == UpdateStatus::rejected) ? 1U : 0U;
        }
        CHECK(rejected > 5); // longer than the window
        CHECK(est.last_status() == UpdateStatus::ok);
        CHECK(est.state()(0) == doctest::Approx(2.0).epsilon(1e-3));
    }

    TEST_CASE("an input that is not finite is forgotten once it has left the window") {
        MHE est{design::mhe<4>(kCart, kTs, kNoise, kArrival, kGate)};
        for (size_t k = 0; k < 20; ++k) {
            est.step(ColVec{0.0}, ColVec{0.0});
        }
        est.step(ColVec{0.0}, ColVec{runtime_nan<double>()});
        for (size_t k = 0; k < 12; ++k) {
            est.step(ColVec{0.0}, ColVec{0.0});
        }
        CHECK(est.last_status() == UpdateStatus::ok);
        CHECK(damp::abs(est.state()(0)) < 1e-6);
    }

    TEST_CASE("one reading takes a gate of its own, and a gate that is not a threshold refuses it") {
        MHE est{design::mhe<4>(kCart, kTs, kNoise, kArrival, kGate)};
        for (size_t k = 0; k < 20; ++k) {
            est.step(ColVec{0.0}, ColVec{0.0});
        }
        MHE strict = est;
        strict.step(ColVec{0.1}, ColVec{0.0});
        CHECK(strict.last_status() == UpdateStatus::ok);
        strict = est;
        strict.step(ColVec{0.1}, ColVec{0.0}, {.max_nis = 0.01});
        CHECK(strict.last_status() == UpdateStatus::rejected);
        strict = est;
        strict.predict(ColVec{0.0});
        strict.update(ColVec{5.0}, {.max_nis = 1e9});
        CHECK(strict.last_status() == UpdateStatus::ok);
        strict = est;
        strict.step(ColVec{0.0}, ColVec{0.0}, {.max_nis = 0.0});
        CHECK(strict.last_status() == UpdateStatus::refused);
        strict = est;
        strict.step(ColVec{0.0}, ColVec{0.0}, {.max_nis = runtime_nan<double>()});
        CHECK(strict.last_status() == UpdateStatus::refused);

        static_assert(Gated<MHE<kLawRes.shape, float>> && Gated<Law<kLawRes, float>>);
        static_assert(!Gated<decltype(MHE{design::mhe<4>(kCart, kTs, kNoise, kArrival)})>); // no gate, nothing to weigh a reading with
    }

    TEST_CASE("reset, reset(x0, P0), and set_state move the gate's covariance with the estimate's, as a KalmanFilter's") {
        const auto check = [](const auto&... opts) {
            MHE              est{design::mhe<5>(kCart, kTs, kNoise, kArrival, kGate, opts...)};
            KalmanFilter     kf{design::kalman(kCart, kTs, kNoise, opts...)};
            constexpr size_t N = decltype(est)::NXK;
            const auto       run = [&](size_t ticks) {
                for (size_t k = 0; k < ticks; ++k) {
                    const ColVec y{0.05 * wobble(k)};
                    const ColVec u{0.1};
                    est.step(y, u);
                    kf.step(y, u, kGate);
                }
            };
            const auto   same = [&](double tol) { return damp::abs(est.nis() - kf.nis()) < tol && (est.state() - kf.state()).norm() < tol; };
            ColVec<N>    x0{};
            Matrix<N, N> P0 = 0.25 * Matrix<N, N>::identity();
            if constexpr (decltype(est)::NXD > 0) {
                P0(N - 1, N - 1) = 0.0; // the input applied is known, and the MHE does not read its row
            }
            run(9);
            REQUIRE(est.reset(x0, P0));
            REQUIRE(kf.reset(x0, P0));
            CHECK(est.nis() == 0.0);
            CHECK(est.log_likelihood() == 0.0);
            run(3);
            CHECK(same(1e-5));
            run(20);
            x0(0) = 1.0;
            est.predict(ColVec{0.1}); // moved after a predict, whose period the covariance has taken
            kf.predict(ColVec{0.1});
            REQUIRE(est.set_state(x0));
            REQUIRE(kf.set_state(x0));
            est.update(ColVec{1.02});
            kf.update(ColVec{1.02}, kGate);
            CHECK(same(1e-5));
            run(20);
            est.reset();
            const auto fresh = MHE{design::mhe<5>(kCart, kTs, kNoise, kArrival, kGate, opts...)};
            auto       twin = fresh;
            est.step(ColVec{0.1}, ColVec{0.0});
            twin.step(ColVec{0.1}, ColVec{0.0});
            CHECK(est.nis() == twin.nis());
            CHECK(est.state() == twin.state());
        };
        check();
        check(design::InputDisturbance{.walk = 1e-3});
        check(design::InputDelay{0.05});
    }

    TEST_CASE("a redesign keeps the gate's covariance, in the units of the new design") {
        const auto design_at = [](double q) {
            return design::mhe<4>(kCart, kTs, design::KalmanNoise{.Q = q * kNoise.Q, .R = kNoise.R}, kArrival, kGate);
        };
        MHE est{design_at(1.0)};
        MHE left{design_at(1.0)};
        for (size_t k = 0; k < 25; ++k) {
            const ColVec y{(0.05 * wobble(k)) + ((k == 23) ? 4.0 : 0.0)};
            est.step(y, ColVec{0.1});
            left.step(y, ColVec{0.1});
        }
        REQUIRE(est.set_gains(design_at(300.0))); // other units
        REQUIRE(est.set_gains(design_at(1.0)));   // and back: nothing changed
        for (size_t k = 25; k < 40; ++k) {
            const ColVec y{0.05 * wobble(k)};
            est.step(y, ColVec{0.1});
            left.step(y, ColVec{0.1});
            CHECK(est.last_status() == left.last_status());
            CHECK(within_ulps(est.nis(), left.nis(), 64.0, 1.0));
            CHECK(within_ulps(est.state(), left.state(), 64.0, 1.0));
        }
        REQUIRE(est.set_gains(design_at(300.0)));
        est.step(ColVec{0.0}, ColVec{0.1});
        CHECK(est.last_status() == UpdateStatus::ok);
    }

    TEST_CASE_TEMPLATE("every store of the Law rejects the same readings, on time and late", T, float, double) {
        const auto check = [](auto law, auto tunable, auto dense) {
            size_t rejected = 0;
            for (size_t k = 0; k < 150; ++k) {
                const ColVec y{static_cast<T>((0.05 * wobble(k)) + glitch(k))};
                const ColVec u{static_cast<T>(0.1)};
                law.step(y, u);
                tunable.step(y, u);
                dense.step(y, u);
                CHECK(law.last_status() == tunable.last_status());
                CHECK(law.last_status() == dense.last_status());
                CHECK(within_ulps(law.nis(), dense.nis(), T{256}, T{1} + dense.nis()));
                CHECK(within_ulps(law.state(), tunable.state(), T{256}, T{1}));
                CHECK(within_ulps(law.state(), dense.state(), T{256}, T{1}));
                rejected += (law.last_status() == UpdateStatus::rejected) ? 1U : 0U;
            }
            CHECK(rejected > 5);
        };
        check(Law<kLawRes, T>{}, typename Law<kLawRes, T>::Tunable{}, typename Law<kLawRes, T>::Dense{kLawRes.as<T>()});
        check(Law<kLateRes, T>{}, typename Law<kLateRes, T>::Tunable{}, typename Law<kLateRes, T>::Dense{kLateRes.as<T>()});
    }

    TEST_CASE("about a far operating point in float the gate weighs deviations") {
        constexpr double                 far = 4096.0;
        constexpr design::OperatingPoint point{.x = {far, 0.0}, .u = {0.0}, .y = {far}};
        MHE                              about{design::mhe<4>(kCart, kTs, kNoise, kArrival, kGate, point).as<float>()};
        MHE                              by_hand{design::mhe<4>(kCart, kTs, kNoise, kArrival, kGate).as<float>()};
        for (size_t k = 0; k < 100; ++k) {
            volatile float read = static_cast<float>(far + (0.0625 * damp::floor(2.0 * wobble(k))) + ((k % 23 == 11) ? 4.0 : 0.0)); // exact in float
            const float    y = read;
            about.step(ColVec{y}, ColVec{0.125F});
            by_hand.step(ColVec{y - 4096.0F}, ColVec{0.125F});
            CHECK(about.last_status() == by_hand.last_status());
            CHECK(within_ulps(about.nis(), by_hand.nis(), 64.0F, 1.0F + by_hand.nis()));
        }
    }

    TEST_CASE("a first reading that is lost leaves the estimate at its start, with a gate and without") {
        const auto check = [](auto est) {
            est.update(ColVec{runtime_nan<double>()}); // no predict before it: the start is the state now
            CHECK(est.last_status() == UpdateStatus::refused);
            CHECK(within_ulps(est.state(), ColVec{1.0, 0.5}, 4.0));
        };
        constexpr design::InitialEstimate x0{1.0, 0.5};
        check(MHE{design::mhe<4>(kCart, kTs, kNoise, kArrival, kGate, x0)});
        check(MHE{design::mhe<4>(kCart, kTs, kNoise, x0)});
    }

    TEST_CASE("a threshold that is not finite and positive is refused, in the scalar it deploys in too") {
        const auto status = [](double max_nis) { return design::mhe<3>(kCart, kTs, kNoise, kArrival, design::InnovationGate{.max_nis = max_nis}).status; };
        CHECK(status(9.0) == design::DesignStatus::ok);
        CHECK(status(0.0) == design::DesignStatus::invalid_parameter);
        CHECK(status(-1.0) == design::DesignStatus::invalid_parameter);
        CHECK(status(runtime_nan<double>()) == design::DesignStatus::invalid_parameter);
        const auto wide = design::mhe<3>(kCart, kTs, kNoise, kArrival, design::InnovationGate{.max_nis = 1e300});
        CHECK(wide.success);
        CHECK_FALSE(wide.as<float>().success);
        CHECK(wide.as<float>().status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("the gate ticks at compile time") {
        constexpr auto after_glitch = [] {
            Law<kLawRes, double> est;
            for (size_t k = 0; k < 6; ++k) {
                est.step(ColVec{0.0}, ColVec{0.0});
            }
            est.step(ColVec{3.0}, ColVec{0.0});
            const UpdateStatus glitch_status = est.last_status();
            est.step(ColVec{0.0}, ColVec{0.0});
            return damp::array<UpdateStatus, 2>{glitch_status, est.last_status()};
        }();
        static_assert(after_glitch[0] == UpdateStatus::rejected && after_glitch[1] == UpdateStatus::ok);
    }
}
