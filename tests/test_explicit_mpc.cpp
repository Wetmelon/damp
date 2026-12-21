// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// design::explicit_mpc against the online MPC it solves: the same command on θ drawn across the
// range, in double and in float, its statuses, and the refusals of an explicit law.

#include <cstddef>
#include <cstdint>

#include "damp/backend.hpp"
#include "damp/controllers/explicit_mpc.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/mpc_types.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/qp_types.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/law.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"

using namespace damp;

namespace {

constexpr double kTs = 0.1;

// Double integrator, ZOH-discretized at kTs, the state measured, the position the output.
constexpr StateSpace kDoubleIntegrator{
    .A = {{1.0, kTs}, {0.0, 1.0}},
    .B = {{0.5 * kTs * kTs}, {kTs}},
    .C = {{1.0, 0.0}},
    .Ts = kTs,
};

/** @brief A deterministic draw in [−1, 1] (a linear congruential generator), the same on every platform. */
struct Draw {
    uint32_t state{12345U};

    double operator()() {
        state = (1664525U * state) + 1013904223U;
        return (static_cast<double>(state >> 8U) / static_cast<double>(1U << 24U) * 2.0) - 1.0;
    }
};

/** @brief The position tracked, its command inside ±0.5 and its move inside ±2 per second. */
auto tracking_design() {
    return design::mpc<10, 2>(
        kDoubleIntegrator,
        design::MPCCost{.Rdu = 0.05},
        design::ActuatorLimits<1>{.lower = {-0.5}, .upper = {0.5}},
        design::ActuatorRateLimits<1>{.lower = {-2.0}, .upper = {2.0}},
        design::TrackedOutputs{}
    );
}

/** @brief The range of θ = [x; u_prev; y_ref] the tracking design is solved over. */
constexpr auto kTrackingRange = design::ExplicitRange{
    .state = Bounds{.lower = ColVec{-2.0, -2.0}, .upper = ColVec{2.0, 2.0}},
    .input = Bounds{.lower = ColVec{-0.5}, .upper = ColVec{0.5}},
    .reference = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
};

/** @brief The largest difference between the two laws' commands at @p n draws of θ inside the tracking range, and whether every lookup found its region. */
template<typename Online, typename Explicit, typename T>
T worst_difference(Online& online, Explicit& law, size_t n, bool& all_inside) {
    Draw draw{};
    T    worst{0};
    all_inside = true;
    for (size_t k = 0; k < n; ++k) {
        const ColVec<2, T> x{static_cast<T>(2.0 * draw()), static_cast<T>(2.0 * draw())};
        const ColVec<1, T> u_prev{static_cast<T>(0.5 * draw())};
        const T            r = static_cast<T>(draw());
        online.back_calculate(u_prev);
        law.back_calculate(u_prev);
        online.update(x);
        law.update(x);
        const T a = online.control(r);
        const T b = law.control(r);
        worst = damp::max(worst, damp::abs(a - b));
        all_inside = all_inside && law.last_qp_status() == QPStatus::Success;
    }
    return worst;
}

} // namespace

TEST_CASE("explicit MPC: the online MPC's command on θ across its range, in double") {
    const auto res = tracking_design();
    REQUIRE(res.success);
    const auto ex = design::explicit_mpc<64, 16>(res, kTrackingRange);
    REQUIRE(ex.success);
    CHECK(ex.regions.regions > 1);

    MPC  online{res};
    MPC  law{ex};
    bool inside = false;
    CHECK(worst_difference<decltype(online), decltype(law), double>(online, law, 2000, inside) <= 1e-9 * 0.5); // the input range's size
    CHECK(inside);
}

TEST_CASE("explicit MPC: the online MPC's command on θ across its range, in float") {
    const auto res = tracking_design();
    const auto ex = design::explicit_mpc<64, 16>(res, kTrackingRange);
    REQUIRE(ex.success);

    MPC  online{res.as<float>()};
    MPC  law{ex.as<float>()};
    bool inside = false;
    CHECK(worst_difference<decltype(online), decltype(law), float>(online, law, 2000, inside) <= 2e-4F * 0.5F); // a few hundred ε of the input range
}

TEST_CASE("explicit MPC: soft output limits, the slack in each region's map") {
    const auto res = design::mpc<8, 1>(
        kDoubleIntegrator,
        design::MPCCost{.Rdu = 0.1},
        design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}},
        design::OutputLimits<1>{.outputs = {0}, .lower = {-1.2}, .upper = {1.2}},
        design::TrackedOutputs{}
    );
    REQUIRE(res.success);
    const auto ex = design::explicit_mpc<96, 24>(
        res,
        design::ExplicitRange{
            .state = Bounds{.lower = ColVec{-1.5, -1.0}, .upper = ColVec{1.5, 1.0}},
            .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
            .reference = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
        }
    );
    REQUIRE(ex.success);

    MPC    online{res};
    MPC    law{ex};
    Draw   draw{};
    double worst = 0.0;
    double worst_slack = 0.0;
    for (size_t k = 0; k < 1000; ++k) {
        const ColVec x{1.5 * draw(), draw()};
        const ColVec u_prev{draw()};
        const double r = draw();
        online.back_calculate(u_prev);
        law.back_calculate(u_prev);
        online.update(x);
        law.update(x);
        worst = damp::max(worst, damp::abs(online.control(r) - law.control(r)));
        worst_slack = damp::max(worst_slack, damp::abs(online.last_slack() - law.last_slack()));
        CHECK(law.last_qp_status() == QPStatus::Success);
    }
    CHECK(worst <= 1e-8);
    CHECK(worst_slack <= 1e-8);
}

TEST_CASE("explicit MPC: past its range the law takes the nearest region and says so") {
    const auto ex = design::explicit_mpc<64, 16>(tracking_design(), kTrackingRange);
    REQUIRE(ex.success);
    MPC law{ex};
    law.update(ColVec{5.0, 0.0}); // past the state's range
    const double u = law.control(0.0);
    CHECK(law.last_qp_status() == QPStatus::OutsideRange);
    CHECK(u >= -0.5);
    CHECK(u <= 0.5);

    const auto table = ex.regions;
    CHECK(table.evaluate(ColVec{0.0, 0.0, 0.0, 0.0}).status == QPStatus::Success);
    CHECK(table.evaluate(ColVec{0.0, 0.0, 0.0, 3.0}).status == QPStatus::OutsideRange);
}

TEST_CASE("explicit MPC: regions past the capacity fail the design, and its law is not valid") {
    const auto ex = design::explicit_mpc<2, 16>(tracking_design(), kTrackingRange);
    CHECK_FALSE(ex.success);
    CHECK(ex.status == design::DesignStatus::not_converged);
    const MPC law{ex};
    CHECK_FALSE(law.valid());

    const auto few_facets = design::explicit_mpc<64, 2>(tracking_design(), kTrackingRange);
    CHECK(few_facets.status == design::DesignStatus::not_converged);
}

TEST_CASE("explicit MPC: a range that is not a box is refused") {
    auto range = kTrackingRange;
    range.input.lower = ColVec{0.5}; // lower = upper
    CHECK(design::explicit_mpc<64, 16>(tracking_design(), range).status == design::DesignStatus::invalid_parameter);
}

TEST_CASE("explicit MPC: the limits and the input target are the regions', fixed") {
    const auto ex = design::explicit_mpc<64, 16>(tracking_design(), kTrackingRange);
    REQUIRE(ex.success);
    MPC  law{ex};
    auto lim = law.limits();
    CHECK(law.set_limits(lim)); // the limits in force: nothing changes
    lim.actuator.upper = ColVec{0.4};
    CHECK_FALSE(law.set_limits(lim));
    CHECK(law.limits().actuator.upper(0) == 0.5);
    CHECK_FALSE(law.set_input_target(0.1));
}

TEST_CASE("explicit MPC: offset-free through a filter, d̂ in θ, the online MPC's commands in closed loop") {
    const auto res = design::mpc<10, 1>(
        kDoubleIntegrator,
        design::MPCCost{.Rdu = 0.05},
        design::ActuatorLimits<1>{.lower = {-0.5}, .upper = {0.5}},
        design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 0.01},
        design::InputDisturbance{.walk = 1.0}
    );
    REQUIRE(res.success);
    const auto ex = design::explicit_mpc<64, 16>(
        res,
        design::ExplicitRange{
            .state = Bounds{.lower = ColVec{-3.0, -3.0}, .upper = ColVec{3.0, 3.0}},
            .input = Bounds{.lower = ColVec{-0.5}, .upper = ColVec{0.5}},
            .disturbance = Bounds{.lower = ColVec{-0.3}, .upper = ColVec{0.3}},
            .reference = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
        }
    );
    REQUIRE(ex.success);
    MPC          online{res};
    MPC          law{ex};
    ColVec<2>    x{};
    const double load = 0.2; // an unmeasured input the filter learns
    double       worst = 0.0;
    for (size_t k = 0; k < 300; ++k) {
        const double r = (k < 150) ? 0.8 : -0.6;
        const ColVec y{x(0)};
        const double a = online.step(r, y);
        worst = damp::max(worst, damp::abs(a - law.step(r, y)));
        CHECK(law.last_qp_status() == QPStatus::Success);
        x = ColVec{x(0) + (kTs * x(1)) + (0.5 * kTs * kTs * (a + load)), x(1) + (kTs * (a + load))};
    }
    CHECK(worst <= 1e-9);
    CHECK(x(0) == doctest::Approx(-0.6).epsilon(1e-3)); // offset-free under the load
    CHECK(law.disturbance_estimate()(0) == doctest::Approx(load).epsilon(1e-3));
}

TEST_CASE("explicit MPC: about an operating point the range is absolute, and the commands the online MPC's") {
    const auto res = design::mpc<10, 2>(
        kDoubleIntegrator,
        design::MPCCost{.Rdu = 0.05},
        design::ActuatorLimits<1>{.lower = {-0.5}, .upper = {0.5}},
        design::TrackedOutputs{},
        design::OperatingPoint{.x = ColVec{4.0, 0.0}, .u = ColVec{0.0}, .y = ColVec{4.0}}
    );
    REQUIRE(res.success);
    const auto ex = design::explicit_mpc<64, 16>(
        res,
        design::ExplicitRange{
            .state = Bounds{.lower = ColVec{2.0, -2.0}, .upper = ColVec{6.0, 2.0}},
            .input = Bounds{.lower = ColVec{-0.5}, .upper = ColVec{0.5}},
            .reference = Bounds{.lower = ColVec{3.0}, .upper = ColVec{5.0}},
        }
    );
    REQUIRE(ex.success);
    MPC       online{res};
    MPC       law{ex};
    ColVec<2> x{4.0, 0.0};
    double    worst = 0.0;
    for (size_t k = 0; k < 200; ++k) {
        const double r = (k < 100) ? 4.8 : 3.4;
        const double a = online.step(r, x);
        worst = damp::max(worst, damp::abs(a - law.step(r, x)));
        CHECK(law.last_qp_status() == QPStatus::Success);
        x = ColVec{x(0) + (kTs * x(1)) + (0.5 * kTs * kTs * a), x(1) + (kTs * a)};
    }
    CHECK(worst <= 1e-9);
    CHECK(x(0) == doctest::Approx(3.4).epsilon(1e-3));
}

namespace {

// A regulator small enough for its regions to be found at compile time.
constexpr auto kRegulator = design::mpc<5, 1>(kDoubleIntegrator, design::MPCCost{.Rdu = 0.05}, design::ActuatorLimits<1>{.lower = {-0.5}, .upper = {0.5}});
constexpr auto kExplicitRegulator = design::explicit_mpc<8, 8>(
    kRegulator,
    design::ExplicitRange{
        .state = Bounds{.lower = ColVec{-2.0, -2.0}, .upper = ColVec{2.0, 2.0}},
        .input = Bounds{.lower = ColVec{-0.5}, .upper = ColVec{0.5}},
    }
);

} // namespace

TEST_CASE("explicit MPC: a design at compile time deploys as Law<kRes, T>, its table a constant of the type") {
    using L = Law<kExplicitRegulator, float>;
    static_assert(kExplicitRegulator.success);
    static_assert(kExplicitRegulator.regions.regions == 3); // u free, at its lower limit, and at its upper
    static constinit L          law{};
    static constinit L::Tunable tunable{};
    L::Dense                    dense{kExplicitRegulator.as<float>()};
    MPC                         online{kRegulator.as<float>()};

    //! The Law holds no table, ::Tunable the design's 3 regions and their facets, ::Dense its room of 8 × 8.
    using Table = decltype(kExplicitRegulator.regions)::as_t<float>;
    using Fitted = damp::remove_cvref_t<decltype(tunable.qp_solver())>;
    static_assert(Fitted::region_room == 3 && Fitted::facet_room < Table::facet_room);
    static_assert(sizeof(L) + sizeof(Fitted) <= sizeof(L::Tunable));
    static_assert(sizeof(L::Tunable) + sizeof(Table) <= sizeof(L::Dense) + sizeof(Fitted));
    CHECK(law.qp_solver().regions == 3);
    CHECK(tunable.qp_solver().regions == 3);

    Draw draw{};
    for (size_t k = 0; k < 200; ++k) {
        const ColVec<2, float> x{static_cast<float>(2.0 * draw()), static_cast<float>(2.0 * draw())};
        online.update(x);
        law.update(x);
        tunable.update(x);
        dense.update(x);
        const float u = law.control();
        CHECK(damp::abs(online.control() - u) <= 1e-4F);
        CHECK(tunable.control() == u); // the same table, held three ways
        CHECK(dense.control() == u);
        const auto held = online.applied();
        law.back_calculate(held);
        tunable.back_calculate(held);
        dense.back_calculate(held);
        online.back_calculate(held);
    }
}

namespace {

// The tracking design, its 21 regions found at compile time: within g++'s budget of 67 M operations.
constexpr auto kTracking = design::mpc<10, 2>(
    kDoubleIntegrator,
    design::MPCCost{.Rdu = 0.05},
    design::ActuatorLimits<1>{.lower = {-0.5}, .upper = {0.5}},
    design::ActuatorRateLimits<1>{.lower = {-2.0}, .upper = {2.0}},
    design::TrackedOutputs{}
);
constexpr auto kExplicitTracking = design::explicit_mpc<32, 16>(kTracking, kTrackingRange);

} // namespace

TEST_CASE("explicit MPC: a control horizon of 2, 21 regions, found at compile time, the online MPC's command in float") {
    static_assert(kExplicitTracking.success);
    static_assert(kExplicitTracking.regions.regions == 21);
    static constinit Law<kExplicitTracking, float> law{};
    MPC                                            online{kTracking.as<float>()};
    bool                                           inside = false;
    CHECK(worst_difference<decltype(online), decltype(law), float>(online, law, 2000, inside) <= 2e-4F * 0.5F);
    CHECK(inside);
}

TEST_CASE("explicit MPC: an InputDelay, its delay state in θ, the online MPC's commands in closed loop") {
    constexpr StateSpace continuous{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
    const auto           res = design::mpc<12, 1>(
        continuous, kTs, design::MPCCost{.Rdu = 0.05}, design::ActuatorLimits<1>{.lower = {-0.5}, .upper = {0.5}}, design::TrackedOutputs{}, design::InputDelay<1>{kTs}
    );
    REQUIRE(res.success);
    const auto ex = design::explicit_mpc<64, 16>(
        res,
        design::ExplicitRange{
            .state = Bounds{.lower = ColVec{-2.0, -2.0, -0.5}, .upper = ColVec{2.0, 2.0, 0.5}}, // the plant, then the input a period late
            .input = Bounds{.lower = ColVec{-0.5}, .upper = ColVec{0.5}},
            .reference = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
        }
    );
    REQUIRE(ex.success);
    MPC       online{res};
    MPC       law{ex};
    MPC       law_f{ex.as<float>()};
    ColVec<2> x{};
    double    late = 0.0; // the input the plant receives, a period after it was sent
    double    worst = 0.0;
    float     worst_f = 0.0F;
    for (size_t k = 0; k < 320; ++k) {
        const double r = (k < 160) ? 0.7 : -0.4;
        const double a = online.step(r, x);
        worst = damp::max(worst, damp::abs(a - law.step(r, x)));
        worst_f = damp::max(worst_f, damp::abs(static_cast<float>(a) - law_f.step(static_cast<float>(r), x.as<float>())));
        CHECK(law.last_qp_status() == QPStatus::Success);
        x = ColVec{x(0) + (kTs * x(1)) + (0.5 * kTs * kTs * late), x(1) + (kTs * late)};
        late = a;
    }
    CHECK(worst <= 1e-9);
    CHECK(worst_f <= 1e-4F);
    CHECK(x(0) == doctest::Approx(-0.4).epsilon(1e-3));
}

TEST_CASE("explicit MPC: InvariantSet terminal rows, the online MPC's command wherever its QP is feasible") {
    const auto res = design::mpc<3, 3>(
        kDoubleIntegrator, design::MPCCost{.Rdu = 0.1}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}}, design::InvariantSet<64>{}, design::TrackedOutputs{}
    );
    REQUIRE(res.success);
    REQUIRE(res.mpc.n_terminal > 0);
    const auto ex = design::explicit_mpc<48, 32>( // each terminal row a limit that may bind: a narrow range, 15 regions
        res, design::ExplicitRange{
                 .state = Bounds{.lower = ColVec{-0.3, -0.2}, .upper = ColVec{0.3, 0.2}},
                 .input = Bounds{.lower = ColVec{-0.3}, .upper = ColVec{0.3}},
                 .reference = Bounds{.lower = ColVec{-0.3}, .upper = ColVec{0.3}},
             }
    );
    INFO("status ", static_cast<int>(ex.status), ", regions ", ex.regions.regions);
    REQUIRE(ex.success);
    MPC    online{res};
    MPC    law{ex};
    Draw   draw{};
    double worst = 0.0;
    size_t feasible = 0;
    for (size_t k = 0; k < 1000; ++k) {
        const ColVec x{0.3 * draw(), 0.2 * draw()};
        const ColVec u_prev{0.3 * draw()};
        const double r = 0.3 * draw();
        online.back_calculate(u_prev);
        law.back_calculate(u_prev);
        online.update(x);
        law.update(x);
        const double a = online.control(r);
        const double b = law.control(r);
        if (online.last_qp_status() != QPStatus::Success) {
            continue; // past the terminal set's reach: no region there
        }
        ++feasible;
        worst = damp::max(worst, damp::abs(a - b));
        CHECK(law.last_qp_status() == QPStatus::Success);
    }
    CHECK(feasible > 500);
    CHECK(worst <= 1e-8);
}
