// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_mhe_constants.cpp
 * @brief Law<kRes, T> of a constexpr MHE holds the QP's data as constants of the type (#487): its
 *        estimates are those of ::Tunable and ::Dense from the first reading on, on each kind of window a
 *        tick solves, and it holds its window and the limits and the point in force, and nothing else of
 *        the design. The design holds the factor of every window it fills through.
 */

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {

/// A cart on a track: its position and speed, its position read.
constexpr double                 kTs = 0.05;
constexpr StateSpace<2, 1, 1>    kCart{.A = {{0.0, 1.0}, {0.0, -0.2}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
constexpr design::KalmanNoise    kNoise{.Q = Matrix{{1e-3, 0.0}, {0.0, 1e-1}}, .R = Matrix{{1e-4}}};
constexpr design::StateLimits    kSpeed{.states = {1}, .lower = {-0.4}, .upper = {0.4}};
constexpr design::OperatingPoint kRest{.x = ColVec{2.0, 0.0}, .u = ColVec{0.0}, .y = ColVec{2.0}};

constexpr auto kFree = design::mhe<6>(kCart, kTs, kNoise);
constexpr auto kLimited = design::mhe<6>(kCart, kTs, kNoise, kSpeed);
constexpr auto kLoad = design::mhe<6>(kCart, kTs, kNoise, kSpeed, design::InputDisturbance{.walk = 1e-1}, design::DisturbanceLimits{.lower = -0.3, .upper = 0.3});
constexpr auto kLoadFree = design::mhe<6>(kCart, kTs, kNoise, kSpeed, design::InputDisturbance{.walk = 1e-1});
constexpr auto kLate = design::mhe<6>(kCart, kTs, kNoise, kSpeed, design::OutputDelay<2>{0.07}, design::InputDelay{0.02});
constexpr auto kPoint = design::mhe<6>(kCart, kTs, kNoise, kSpeed, kRest);
constexpr auto kArrival = design::mhe<6>(kCart, kTs, kNoise, kSpeed, design::RecursiveArrival{});
static_assert(kFree.success && kLimited.success && kLoad.success && kLoadFree.success && kLate.success && kPoint.success && kArrival.success);

/// The three laws of one design in float, on the same readings.
template<const auto& Res>
struct Laws {
    Law<Res, float>                   constant{};
    typename Law<Res, float>::Tunable tunable{};
    typename Law<Res, float>::Dense   dense{Res.template as<float>()};

    /// The three estimates agree to rounding: the laws are compiled apart, and each ran from the first reading.
    void agree() const {
        for (size_t i = 0; i < constant.state().size(); ++i) {
            CAPTURE(i);
            CHECK(within_ulps(constant.state()(i), tunable.state()(i), 512.0F, 1.0F));
            CHECK(within_ulps(constant.state()(i), dense.state()(i), 512.0F, 1.0F));
        }
        CHECK(constant.last_status() == tunable.last_status());
        CHECK(constant.last_status() == dense.last_status());
        CHECK(constant.last_qp_status() == tunable.last_qp_status());
        CHECK(constant.last_qp_status() == dense.last_qp_status());
        CHECK(constant.last_arrival_status() == dense.last_arrival_status());
    }

    /// One period of each: the input @p u, then the reading @p y.
    void step(float y, float u) {
        all([&](auto& l) {
            static_cast<void>(l.step(ColVec{y}, ColVec{u}));
            return true;
        });
        agree();
    }

    /// The same call on each, which all three take or all three refuse.
    template<typename Call>
    bool all(const Call& call) {
        const bool taken = call(constant);
        CHECK(call(tunable) == taken);
        CHECK(call(dense) == taken);
        return taken;
    }
};

/// The force on the cart at tick @p k, and its position after it, about @p x0, with some noise on the reading.
struct Track {
    ColVec<2, double> x{0.0, 0.0};
    double            offset{0.0};

    /// The reading a period on under the force @p u and the load @p d.
    float next(size_t k, double u, double d = 0.0) {
        x(0) += kTs * x(1);
        x(1) += kTs * ((-0.2 * x(1)) + u + d);
        return static_cast<float>(offset + x(0) + (0.01 * damp::sin(2.3 * static_cast<double>(k))));
    }
};

/// Fifty periods of @p laws from the first reading, past its speed limits, and one reading refused on the way.
template<typename L>
size_t run(L& laws, Track track = {}, double load = 0.0) {
    size_t at_limit = 0;
    for (size_t k = 0; k < 50; ++k) {
        const double u = (k < 25) ? 1.2 : -1.2;
        const float  y = track.next(k, u, load);
        laws.step((k == 20) ? damp::test::runtime_nan<float>() : y, static_cast<float>(u));
        CHECK(laws.constant.last_status() == ((k >= 20 && k <= 26) ? UpdateStatus::refused : UpdateStatus::ok));
        at_limit += (damp::abs(laws.constant.state()(1)) > 0.39F) ? 1U : 0U;
    }
    return at_limit;
}

} // namespace

TEST_CASE("MHE constants: without a limit and at one, the Law estimates what ::Tunable and ::Dense do") {
    static constinit Law<kLimited, float> law; // built at compile time
    CHECK(law.valid());

    Laws<kFree> free;
    run(free);

    Laws<kLimited> laws;
    CHECK(run(laws) > 10);

    //! A narrower limit, from the next reading. One that is no box is refused, and nothing changed
    CHECK(laws.all([](auto& l) { return l.set_limits(design::StateLimits{.states = {1}, .lower = {-0.2F}, .upper = {0.2F}}); }));
    CHECK_FALSE(laws.all([](auto& l) { return l.set_limits(design::StateLimits{.states = {1}, .lower = {0.2F}, .upper = {-0.2F}}); }));
    CHECK(laws.constant.state_limits().upper[0] == 0.2F);
    run(laws);

    //! A restart keeps the limits, and fills the window again
    CHECK(laws.all([](auto& l) { return l.reset(ColVec{0.1F, 0.0F}); }));
    run(laws);
    laws.all([](auto& l) {
        l.reset();
        return l.valid();
    });
    run(laws);
    CHECK(laws.all([](auto& l) { return l.set_state(ColVec{0.3F, 0.1F}); }));
    laws.agree();
    CHECK(laws.constant.sample_time() == laws.dense.sample_time());
    CHECK(laws.constant.arrival_covariance() == laws.dense.arrival_covariance());
}

TEST_CASE("MHE constants: with a disturbance model, bounded or without its rows") {
    Laws<kLoad> laws;
    run(laws, {}, 0.6);
    CHECK(laws.all([](auto& l) { return l.set_limits(design::DisturbanceLimits{.lower = -0.1F, .upper = 0.1F}); }));
    run(laws, {}, 0.6);
    CHECK(damp::abs(laws.constant.disturbance_estimate()) <= 0.1F);

    Laws<kLoadFree> free; // its Law and ::Tunable have no rows on d̂, its ::Dense has them unbounded
    static_assert(!detail::limits_held<Law<kLoadFree, float>, design::DisturbanceLimits<1, float>>);
    static_assert(detail::limits_held<Law<kLoadFree, float>::Dense, design::DisturbanceLimits<1, float>>);
    run(free, {}, 0.2);
}

TEST_CASE("MHE constants: with a late reading and an input delay") {
    Laws<kLate> laws;
    for (size_t k = 0; k < 40; ++k) {
        laws.step(static_cast<float>(0.1 * damp::sin(0.3 * static_cast<double>(k))), (k < 20) ? 0.3F : -0.3F);
    }
    CHECK(laws.constant.window_state(0) == laws.constant.window_state(0));
}

TEST_CASE("MHE constants: about an operating point, which the Law still moves") {
    Laws<kPoint> laws;
    CHECK(laws.constant.state()(0) == 2.0F);
    run(laws, {.offset = 2.0});
    CHECK(laws.all([](auto& l) { return l.set_operating_point(design::OperatingPoint{.x = ColVec{3.0F, 0.0F}, .u = ColVec{0.0F}, .y = ColVec{3.0F}}); }));
    CHECK(laws.constant.operating_point().x(0) == 3.0F);
    laws.all([](auto& l) {
        l.reset();
        return true;
    });
    CHECK(laws.constant.state()(0) == 3.0F);
    run(laws, {.offset = 3.0});
}

TEST_CASE("MHE constants: with a RecursiveArrival, whose covariance and factor are memory") {
    Laws<kArrival> laws;
    run(laws);
    CHECK(laws.all([](auto& l) { return l.reset(ColVec{0.2F, 0.0F}, Matrix{{1.0F, 0.0F}, {0.0F, 1.0F}}); }));
    run(laws);
}

// ---- what is held where ------------------------------------------------------------------

namespace {

/// The bytes of a design's QP that no set_limits changes: its rows and its factor.
template<const auto& Res>
constexpr size_t kTables = [] {
    using Qp = decltype(Res.template as<float>());
    return sizeof(Qp::A_con) + sizeof(Qp::window) + sizeof(Qp::A) + sizeof(Qp::C) + sizeof(Qp::M_a) + sizeof(Qp::M_q) + sizeof(Qp::M_cy);
}();

/// The Law is its ::Tunable without them.
template<const auto& Res>
constexpr bool holds_no_table = sizeof(Law<Res, float>) + kTables<Res> <= sizeof(typename Law<Res, float>::Tunable);

} // namespace

TEST_CASE("MHE constants: the RAM is the window and the limits in force") {
    static_assert(holds_no_table<kFree> && holds_no_table<kLimited> && holds_no_table<kLoad>);
    static_assert(sizeof(Law<kLoadFree, float>) < sizeof(Law<kLoad, float>)); // no rows on d̂, so no bounds on it
    static_assert(holds_no_table<kLate> && holds_no_table<kPoint> && holds_no_table<kArrival>);

    //! The factor of the first state's block is memory with a RecursiveArrival alone
    static_assert(sizeof(Law<kLimited, float>) + sizeof(detail::HessianFactor<2, float>) < sizeof(Law<kArrival, float>));

    //! No spelling of a constexpr design keeps a design to assign to but ::Dense
    static_assert(!damp::is_same_v<Law<kLimited, float>, Law<kLimited, float>::Tunable>);
    static_assert(damp::is_same_v<Law<kLimited, float>::Dense, MHE<decltype(kLimited)::shape, float>>);
}

// ---- the windows it fills through ----------------------------------------------------------

namespace {

/// The updates that a run of @p res from its first reading refuses.
template<typename Res>
size_t refused(const Res& res) {
    using T = Res::scalar;
    MHE    est{res};
    size_t count = 0;
    for (size_t k = 0; k < 12; ++k) {
        static_cast<void>(est.step(ColVec{static_cast<T>(damp::sin(0.4 * static_cast<double>(k)))}, ColVec{T{0}}));
        count += (est.last_status() == UpdateStatus::ok) ? 0U : 1U;
    }
    return count;
}

} // namespace

TEST_CASE("An estimator solves every window it fills through: its design holds their factors, or is refused (#487)") {
    //! A design in double whose windows of 1 to 5 samples do not factor in float: their factors are the design's
    const StateSpace<2, 1, 1, double, 1, 1> plant{.A = {{-110.0, -54.0}, {210.0, 100.0}}, .B = {{360.0}, {800.0}}, .C = {{-1.1, -0.27}}, .G = {{3300.0}, {-1800.0}}};
    const auto                              res = design::mhe<5>(plant, 0.0075, design::KalmanNoise<1, 1>{.Q = 6.1e-5, .R = 7.7e-6});
    REQUIRE(res.success);
    REQUIRE(res.as<float>().success);
    CHECK(refused(res) == 0);
    CHECK(refused(res.as<float>()) == 0);

    //! One made in float, whose full window factors there and a shorter one does not
    const StateSpace<3, 1, 1, float, 1, 1> late{
        .A = {{-11.0F, -0.15F, -6.1F}, {0.41F, -0.27F, 0.48F}, {-3.2F, -0.22F, -1.1F}},
        .B = {{-2.0F}, {2.8F}, {1.1F}},
        .C = {{3.1F, 0.9F, 0.29F}},
        .G = {{-9800.0F}, {-19000.0F}, {2900.0F}}
    };
    const auto noise = design::KalmanNoise<1, 1, float>{.Q = 0.00049F, .R = 0.038F};
    CHECK(design::mhe<5>(late, 0.0043F, noise, design::OutputDelay<1, float>{0.00172F}).status == design::DesignStatus::singular);
    CHECK(refused(design::mhe<5>(damp::as<double>(late), 0.0043, noise.as<double>(), design::OutputDelay{0.00172})) == 0);
}
