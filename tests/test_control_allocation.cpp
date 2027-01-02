// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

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
using damp::test::within_ulps;
using design::ActuatorLimits;
using design::AllocationCost;
using design::control_allocation;
using design::DesignStatus;

namespace {

// A stage on four linear motors: x, y, and a moment
constexpr Matrix         kStage{{1.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 1.0}, {-0.2, 0.2, -0.2, 0.2}};
constexpr ActuatorLimits kMotors{.lower = {-20.0, -20.0, -20.0, -20.0}, .upper = {20.0, 20.0, 20.0, 20.0}};
constexpr auto           kShare = control_allocation(kStage, kMotors);
static_assert(kShare.success);

// The largest miss of an axis, as a share of its reach
template<size_t NU, size_t NW>
double miss(const design::ControlAllocationResult<NU, NW, double>& res, const ColVec<NU, double>& u, const ColVec<NW, double>& w) {
    const ColVec<NW, double> given{res.effectiveness * u};
    double                   worst = 0.0;
    for (size_t i = 0; i < NW; ++i) {
        worst = std::max(worst, std::abs(given(i) - w(i)) / (1000.0 * res.resolution(i)));
    }
    return worst;
}

} // namespace

TEST_SUITE("Control allocation") {
    TEST_CASE("a design and its ticks are constant-evaluated") {
        static_assert(kShare.share(0, 0) > 0.0);
        constexpr auto kU = [] {
            Law<kShare, float> share{};
            return share.step({10.0F, 0.0F, 0.0F});
        }();
        static_assert(damp::abs(kU(0) - 5.0F) < 1e-5F && damp::abs(kU(1) - 5.0F) < 1e-5F && damp::abs(kU(2)) < 1e-5F && damp::abs(kU(3)) < 1e-5F);
    }

    TEST_CASE("inside every limit the force is exact, and no command goes where it does nothing") {
        Law<kShare, float>     share{};
        const ColVec<3, float> w{12.0F, -6.0F, 1.0F};
        const auto             u = share.step(w);
        const ColVec<3, float> given{damp::as<float>(kStage) * u};
        CHECK(within_ulps(given, w, 8.0F, 20.0F));
        CHECK(std::abs(u(0) - u(1) - u(2) + u(3)) < 1e-5F); // the one combination that moves nothing
        CHECK_FALSE(share.saturated());
        CHECK(share.last_iterations() == 0);
        CHECK(share.achieved() == w); // bit for bit
        CHECK(share.last_command() == u);
    }

    TEST_CASE("where one actuator is at its limit, the others make up for it") {
        Law<kShare, float>     share{};
        const ColVec<3, float> w{20.0F, 10.0F, 8.5F}; // the least effort would take a motor past 20 N
        const auto             u = share.step(w);
        CHECK(share.saturated());
        CHECK(miss(kShare, damp::as<double>(u), damp::as<double>(w)) < 1e-4);
        CHECK(share.achieved() == w); // so a law's integrators go on
        CHECK(kShare.limits.contains(damp::as<double>(u)));
    }

    TEST_CASE("random machines: a force within reach is given, one that is not gets the nearest, and no command passes its limit") {
        std::mt19937                           rng(3);
        std::normal_distribution<double>       normal(0.0, 1.0);
        std::uniform_real_distribution<double> uniform(0.0, 1.0);
        for (int machine = 0; machine < 40; ++machine) {
            Matrix<3, 6, double>      B{};
            ActuatorLimits<6, double> limits{};
            for (size_t j = 0; j < 6; ++j) {
                for (size_t i = 0; i < 3; ++i) {
                    B(i, j) = normal(rng);
                }
                limits.lower[j] = -std::exp(normal(rng));
                limits.upper[j] = std::exp(normal(rng));
            }
            const auto res = control_allocation(B, limits);
            REQUIRE(res.success);
            ControlAllocation share{res.as<float>()};
            for (int k = 0; k < 40; ++k) {
                CAPTURE(machine);
                CAPTURE(k);
                ColVec<6, double> some{};
                for (size_t j = 0; j < 6; ++j) {
                    some(j) = limits.lower[j] + (uniform(rng) * (limits.upper[j] - limits.lower[j]));
                }
                const ColVec<3, double> within{B * some};
                const auto              u = damp::as<double>(share.step(damp::as<float>(within)));
                CHECK(miss(res, u, within) < 2e-3);
                CHECK(share.valid());

                // Three times as much, which is past most machines' reach: no point of the box is nearer, by the weights
                const ColVec<3, double> beyond{within * 3.0};
                const auto              most = damp::as<double>(share.step(damp::as<float>(beyond)));
                const auto              cost = [&](const ColVec<6, double>& v) {
                    const ColVec<3, double> e{(B * v) - beyond};
                    double                  sum = 0.0;
                    for (size_t i = 0; i < 3; ++i) {
                        sum += e(i) * e(i) / (1e6 * res.resolution(i) * res.resolution(i));
                    }
                    return sum;
                };
                Matrix<6, 6, double>  H = Matrix<6, 6, double>::identity() * 1e-9;
                ColVec<6, double>     f{};
                Matrix<12, 6, double> A{};
                ColVec<12, double>    b{};
                for (size_t r = 0; r < 6; ++r) {
                    for (size_t i = 0; i < 3; ++i) {
                        const double weight = 1.0 / (1e6 * res.resolution(i) * res.resolution(i));
                        f(r) -= B(i, r) * weight * beyond(i);
                        for (size_t c = 0; c < 6; ++c) {
                            H(r, c) += B(i, r) * weight * B(i, c);
                        }
                    }
                    A(r, r) = 1.0;
                    A(6 + r, r) = -1.0;
                    b(r) = limits.upper[r];
                    b(6 + r) = -limits.lower[r];
                }
                const auto nearest = design::solve_qp(H, f, A, b);
                REQUIRE(nearest.success);
                CHECK(std::sqrt(cost(most)) < std::sqrt(cost(nearest.x)) + 2e-3);
                for (size_t j = 0; j < 6; ++j) {
                    CHECK(static_cast<float>(u(j)) >= static_cast<float>(limits.lower[j]));
                    CHECK(static_cast<float>(u(j)) <= static_cast<float>(limits.upper[j]));
                    CHECK(static_cast<float>(most(j)) >= static_cast<float>(limits.lower[j]));
                    CHECK(static_cast<float>(most(j)) <= static_cast<float>(limits.upper[j]));
                }
            }
        }
    }

    TEST_CASE("what the cost weighs: the axis that gives way, and who does the work") {
        // 60 N along x is past the motors' 40, and a moment beside it costs more of x
        const ColVec<3, double> w{60.0, 0.0, 5.0};
        ControlAllocation       plain{kShare};
        ControlAllocation       moment_first{control_allocation(kStage, kMotors, AllocationCost{.Qy = diag(1.0, 1.0, 1e2)})};
        ControlAllocation       force_first{control_allocation(kStage, kMotors, AllocationCost{.Qy = diag(1e2, 1.0, 1.0)})};
        REQUIRE(moment_first.valid());
        REQUIRE(force_first.valid());
        static_cast<void>(plain.step(w));
        static_cast<void>(moment_first.step(w));
        static_cast<void>(force_first.step(w));
        CHECK(std::abs(moment_first.achieved()(2) - 5.0) < 0.02);
        CHECK(force_first.achieved()(0) > 39.9);
        CHECK(moment_first.achieved()(0) <= force_first.achieved()(0) + 1e-9);

        // Two motors on one axis, one of 30 N and one of 10: by their ranges they work at the same share of them
        constexpr Matrix kTwo{{1.0, 1.0}};
        constexpr auto   kUneven = control_allocation(kTwo, ActuatorLimits{.lower = {-30.0, -10.0}, .upper = {30.0, 10.0}});
        static_assert(kUneven.success);
        CHECK(kUneven.share(0, 0) == doctest::Approx(0.75));
        CHECK(kUneven.share(1, 0) == doctest::Approx(0.25));
        // whatever their units: the second one's command in percent of its range
        const auto percent = control_allocation(Matrix{{1.0, 0.1}}, ActuatorLimits{.lower = {-30.0, -100.0}, .upper = {30.0, 100.0}});
        CHECK(percent.share(0, 0) == doctest::Approx(0.75));
        CHECK(percent.share(1, 0) == doctest::Approx(2.5));
        // and with equal weights they take the same force
        constexpr auto kEven = control_allocation(kTwo, ActuatorLimits{.lower = {-30.0, -10.0}, .upper = {30.0, 10.0}}, AllocationCost{.Qy = {}, .Ru = diag(1.0, 1.0)});
        static_assert(kEven.success);
        CHECK(kEven.share(0, 0) == doctest::Approx(0.5));
        CHECK(kEven.share(1, 0) == doctest::Approx(0.5));
    }

    TEST_CASE("a motor that is lost has no room, and set_limits refuses what is no finite box") {
        Law<kShare, float>::Tunable share{};
        const ColVec<3, float>      w{12.0F, -6.0F, 1.0F};
        auto                        limits = share.actuator_limits();
        limits.lower[2] = 0.0F;
        limits.upper[2] = 0.0F;
        CHECK(share.set_limits(limits));
        const auto u = share.step(w);
        CHECK(u(2) == 0.0F);
        CHECK(miss(kShare, damp::as<double>(u), damp::as<double>(w)) < 1e-4);
        CHECK(share.achieved() == w);
        CHECK(share.saturated());

        auto bad = limits;
        bad.lower[0] = 30.0F;
        CHECK_FALSE(share.set_limits(bad));
        bad.lower[0] = runtime_nan<float>();
        CHECK_FALSE(share.set_limits(bad));
        CHECK_FALSE(share.set_limits(ActuatorLimits{.upper = {20.0F, 20.0F, 20.0F, 20.0F}})); // no lower end
        CHECK(share.actuator_limits().lower[2] == 0.0F);
        static_assert(![](auto law) { return requires { law.set_limits(kMotors); }; }(Law<kShare, float>{})); // constants of the type
    }

    TEST_CASE("a redesign for another position keeps the limits, and a failed one changes nothing") {
        ControlAllocation share{kShare.as<float>()};
        auto              limits = share.actuator_limits();
        limits.upper[0] = 10.0F;
        REQUIRE(share.set_limits(limits));
        Matrix moved = kStage;
        moved(2, 0) = -0.3;
        moved(2, 1) = 0.1;
        REQUIRE(share.set_gains(control_allocation(moved, kMotors)));
        CHECK(share.actuator_limits().upper[0] == 10.0F);
        const ColVec<3, float> w{5.0F, 3.0F, 1.0F};
        const auto             u = share.step(w);
        const ColVec<3, float> given{damp::as<float>(moved) * u};
        CHECK(within_ulps(given, w, 16.0F, 20.0F));

        CHECK_FALSE(share.set_gains(control_allocation(Matrix<3, 4, double>{}, kMotors)));
        CHECK(share.step(w) == u);

        ControlAllocation<4, 3, float> none{};
        CHECK_FALSE(none.valid());
        CHECK(none.step(w) == ColVec<4, float>{});
        CHECK(none.set_gains(kShare)); // the first design brings its limits
        CHECK(none.valid());
        CHECK(none.actuator_limits().upper[3] == 20.0F);
    }

    TEST_CASE("Law, ::Tunable, and ::Dense run the same allocation, and the Law holds its last tick alone") {
        Law<kShare, float>          constant{};
        Law<kShare, float>::Tunable tunable{};
        Law<kShare, float>::Dense   dense{kShare};
        for (const ColVec<3, float>& w : {ColVec<3, float>{1.0F, 2.0F, 0.5F}, ColVec<3, float>{50.0F, -10.0F, 3.0F}, ColVec<3, float>{20.0F, 20.0F, 7.0F}}) {
            const auto a = constant.step(w);
            const auto b = tunable.step(w);
            const auto c = dense.step(w);
            CHECK(within_ulps(a, b, 32.0F, 20.0F));
            CHECK(within_ulps(a, c, 32.0F, 20.0F));
        }
        static_assert(sizeof(Law<kShare, float>) < sizeof(Law<kShare, float>::Tunable));
        static_assert(sizeof(Law<kShare, float>::Tunable) < sizeof(Law<kShare, float>::Dense));
        constant.reset();
        CHECK(constant.last_command() == ColVec<4, float>{});
        CHECK_FALSE(constant.saturated());
    }

    TEST_CASE("the design says what it refuses") {
        CHECK(control_allocation(Matrix{{1.0, 1.0}, {0.0, 0.0}}, ActuatorLimits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}}).status == DesignStatus::singular); // an axis that nothing moves
        CHECK(control_allocation(Matrix{{1.0, 1.0}, {2.0, 2.0}}, ActuatorLimits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}}).status == DesignStatus::singular); // two that move together
        CHECK(control_allocation(Matrix{{1.0}, {2.0}}, ActuatorLimits{.lower = -1.0, .upper = 1.0}).status == DesignStatus::singular);                          // fewer actuators than axes
        CHECK(control_allocation(Matrix{{runtime_nan<double>(), 1.0}}, ActuatorLimits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}}).status == DesignStatus::invalid_parameter);
        CHECK(control_allocation(Matrix{{1.0, 1.0}}, ActuatorLimits{.lower = {-1.0, 1.0}, .upper = {1.0, 1.0}}).status == DesignStatus::invalid_parameter); // no range to weigh by
        CHECK(control_allocation(Matrix{{1.0, 1.0}}, ActuatorLimits{.upper = {1.0, 1.0}}).status == DesignStatus::invalid_parameter);                       // no lower end
        const ActuatorLimits pair{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}};
        CHECK(control_allocation(Matrix{{1.0, 1.0}}, pair, design::QPIterations{0}).status == DesignStatus::invalid_parameter);
        CHECK(control_allocation(Matrix{{1.0, 1.0}}, pair, AllocationCost{.Qy = -1.0}).status == DesignStatus::bad_weights);
        CHECK(control_allocation(Matrix{{1.0, 1.0}}, pair, AllocationCost{.Qy = {}, .Ru = diag(1.0, 0.0)}).status == DesignStatus::bad_weights);
        CHECK(control_allocation(Matrix{{1.0, 1.0}}, pair, AllocationCost{.Qy = runtime_nan<double>()}).status == DesignStatus::bad_weights);

        // The sizes, which the calls refuse at compile time (checks/refusals/allocation_*.cpp)
        static_assert(design::detail::allocation_bounded<4, ActuatorLimits<4>> && !design::detail::allocation_bounded<4, ActuatorLimits<3>> && !design::detail::allocation_bounded<4>);
        using ThreeAxes = AllocationCost<Matrix<3, 3>>;
        static_assert(design::detail::allocation_cost_fits<4, 3> && design::detail::allocation_cost_fits<4, 3, ThreeAxes> && !design::detail::allocation_cost_fits<4, 2, ThreeAxes>);
        static_assert(!design::detail::allocation_cost_fits<4, 3, AllocationCost<design::Unset, Matrix<3, 3>>>);
    }

    TEST_CASE("after a law with integrators: a lost motor and a load leave no error, and a push past the motors does not wind up") {
        // The stage's body, 10 kg and 0.5 kg·m², its three positions held by an LQI whose command is the force on each axis
        constexpr double kTs = 1e-3;
        constexpr auto   kBody = [] {
            StateSpace<6, 3, 3> sys{};
            for (size_t i = 0; i < 3; ++i) {
                sys.A(i, 3 + i) = 1.0;
                sys.C(i, i) = 1.0;
            }
            sys.B(3, 0) = 0.1;
            sys.B(4, 1) = 0.1;
            sys.B(5, 2) = 2.0;
            return sys;
        }();
        static constexpr auto kAxes = design::state_feedback(
            kBody, kTs, design::BrysonWeights{.y_max = {1e-3, 1e-3, 1e-3}, .u_max = {10.0, 10.0, 2.0}}, design::IntegralAction{.integral_max = ColVec{1e-5, 1e-5, 1e-5}}
        );
        static_assert(kAxes.success);
        Law<kAxes, float>           law{};
        Law<kShare, float>::Tunable share{};
        auto                        limits = share.actuator_limits();
        limits.lower[3] = 0.0F;
        limits.upper[3] = 0.0F;
        REQUIRE(share.set_limits(limits));

        // A load of 5 N on x, and a move of 50 mm along x that asks for far more than the motors give
        const auto run = [&](bool told) {
            law.reset();
            share.reset();
            ColVec<6, double> x{};
            double            most = 0.0;
            for (int k = 0; k < 4000; ++k) {
                const double            target = (k < 1000) ? 0.0 : 0.05;
                const auto              u = share.step(law.step(ColVec<3, float>{static_cast<float>(target), 0.0F, 0.0F}, damp::as<float>(x)));
                const ColVec<3, double> force{kStage * damp::as<double>(u)};
                if (told) {
                    law.back_calculate(share.achieved());
                }
                const ColVec<3, double> a{(force(0) - 5.0) / 10.0, force(1) / 10.0, force(2) / 0.5};
                for (size_t i = 0; i < 3; ++i) {
                    x(i) += (x(3 + i) * kTs) + (0.5 * a(i) * kTs * kTs);
                    x(3 + i) += a(i) * kTs;
                }
                most = std::max(most, x(0));
            }
            if (told) {
                CHECK(std::abs(x(0) - 0.05) < 1e-5);
                CHECK(std::abs(x(1)) < 1e-5);
                CHECK(std::abs(x(2)) < 1e-5);
            }
            return most - 0.05;
        };
        const double told = run(true);
        const double untold = run(false);
        CHECK(told < 0.5 * untold);
    }
}
