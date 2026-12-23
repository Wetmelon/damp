// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// design::explicit_mpc against the online MPC it solves: the same command on θ drawn across the
// range, in double and in float, its statuses, and the refusals of an explicit law; and its table
// against a scan of every region's own facets.

#include <cstddef>
#include <cstdint>

#include "damp/backend.hpp"
#include "damp/controllers/explicit_mpc.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/mpc_types.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/detail/mp_qp.hpp"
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
        design::MPCCost{.Qy = {}, .Rdu = 0.05},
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

/** @brief The position kept in a soft band and tracked, its slack in each map. */
auto soft_design() {
    return design::mpc<8, 1>(
        kDoubleIntegrator,
        design::MPCCost{.Qy = {}, .Rdu = 0.1},
        design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}},
        design::OutputLimits<1>{.outputs = {0}, .lower = {-1.2}, .upper = {1.2}},
        design::TrackedOutputs{}
    );
}

/** @brief The range the soft design is solved over. */
constexpr auto kSoftRange = design::ExplicitRange{
    .state = Bounds{.lower = ColVec{-1.5, -1.0}, .upper = ColVec{1.5, 1.0}},
    .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
    .reference = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
};

/** @brief Offset-free through a filter, d̂ in θ. */
auto offset_free_design() {
    return design::mpc<10, 1>(
        kDoubleIntegrator,
        design::MPCCost{.Qy = {}, .Rdu = 0.05},
        design::ActuatorLimits<1>{.lower = {-0.5}, .upper = {0.5}},
        design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 0.01},
        design::InputDisturbance{.walk = 1.0}
    );
}

/** @brief The range the offset-free design is solved over. */
constexpr auto kOffsetFreeRange = design::ExplicitRange{
    .state = Bounds{.lower = ColVec{-3.0, -3.0}, .upper = ColVec{3.0, 3.0}},
    .input = Bounds{.lower = ColVec{-0.5}, .upper = ColVec{0.5}},
    .disturbance = Bounds{.lower = ColVec{-0.3}, .upper = ColVec{0.3}},
    .reference = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
};

/** @brief The position tracked about an operating point. */
auto point_design() {
    return design::mpc<10, 2>(
        kDoubleIntegrator,
        design::MPCCost{.Qy = {}, .Rdu = 0.05},
        design::ActuatorLimits<1>{.lower = {-0.5}, .upper = {0.5}},
        design::TrackedOutputs{},
        design::OperatingPoint{.x = ColVec{4.0, 0.0}, .u = ColVec{0.0}, .y = ColVec{4.0}}
    );
}

/** @brief The range of the design about a point, absolute. */
constexpr auto kPointRange = design::ExplicitRange{
    .state = Bounds{.lower = ColVec{2.0, -2.0}, .upper = ColVec{6.0, 2.0}},
    .input = Bounds{.lower = ColVec{-0.5}, .upper = ColVec{0.5}},
    .reference = Bounds{.lower = ColVec{3.0}, .upper = ColVec{5.0}},
};

/** @brief A period of input delay, its delay state in θ. */
auto delayed_design() {
    constexpr StateSpace continuous{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
    return design::mpc<12, 1>(
        continuous, kTs, design::MPCCost{.Qy = {}, .Rdu = 0.05}, design::ActuatorLimits<1>{.lower = {-0.5}, .upper = {0.5}}, design::TrackedOutputs{}, design::InputDelay<1>{kTs}
    );
}

/** @brief The range the delayed design is solved over. */
constexpr auto kDelayedRange = design::ExplicitRange{
    .state = Bounds{.lower = ColVec{-2.0, -2.0, -0.5}, .upper = ColVec{2.0, 2.0, 0.5}}, // the plant, then the input a period late
    .input = Bounds{.lower = ColVec{-0.5}, .upper = ColVec{0.5}},
    .reference = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
};

/** @brief Terminal rows of an invariant set, each a limit that may bind. */
auto terminal_design() {
    return design::mpc<3, 3>(
        kDoubleIntegrator, design::MPCCost{.Qy = {}, .Rdu = 0.1}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}}, design::InvariantSet<64>{}, design::TrackedOutputs{}
    );
}

/** @brief The range the terminal design is solved over: narrow, 15 regions, and not all of it in the QP's feasible set. */
constexpr auto kTerminalRange = design::ExplicitRange{
    .state = Bounds{.lower = ColVec{-0.3, -0.2}, .upper = ColVec{0.3, 0.2}},
    .input = Bounds{.lower = ColVec{-0.3}, .upper = ColVec{0.3}},
    .reference = Bounds{.lower = ColVec{-0.3}, .upper = ColVec{0.3}},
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

/** @brief What the reference scan finds at a θ: the region of the least violation, and that violation. */
struct Nearest {
    size_t region{0};
    double violation{0.0};
};

/** @brief The largest violation of the region @p reg's own facets at @p s, each row formed. */
template<typename Region, size_t NTH>
double violation_at(const Region& reg, const ColVec<NTH>& s) {
    double worst = -1e300;
    for (size_t f = 0; f < reg.facets; ++f) {
        double v = -reg.q(f);
        for (size_t i = 0; i < NTH; ++i) {
            v += reg.P(f, i) * s(i);
        }
        worst = damp::max(worst, v);
    }
    return worst;
}

/** @brief The scan the table replaces, on the partition's own rows: every facet of every region formed apart, in double. */
template<typename Partition, size_t NTH>
Nearest reference_scan(const Partition& part, const ColVec<NTH>& s) {
    Nearest out{.region = 0, .violation = 1e300};
    for (size_t r = 0; r < part.count; ++r) {
        const double worst = violation_at(part.regions[r], s);
        if (worst < out.violation) {
            out = Nearest{.region = r, .violation = worst};
        }
    }
    return out;
}

/** @brief A partition as the exploration finds it, before the table: its regions' own rows, on s with θ = mid + half·s. */
template<typename Partition, size_t NTH>
struct Explored {
    Partition   part{};
    ColVec<NTH> mid{};
    ColVec<NTH> half{};
};

/** @brief The partition under the table @p Table of the design @p res over @p range. */
template<typename Table, typename Res, typename Range>
constexpr auto explored(const Res& res, const Range& range) {
    using Z = design::detail::ExplicitSizes<Res>;
    static_assert(Z::NU == 1);
    const auto     box = design::detail::explicit_box(res, range);
    ColVec<Z::NTH> mid{};
    ColVec<Z::NTH> half{};
    for (size_t i = 0; i < Z::NTH; ++i) {
        mid(i) = (box.lower(i) + box.upper(i)) / 2.0;
        half(i) = (box.upper(i) - box.lower(i)) / 2.0;
    }
    damp::array<size_t, Z::NL> kept{}; // the first move, then the slack
    if constexpr (Z::NS > 0) {
        kept[Z::NU] = damp::remove_cvref_t<decltype(res.mpc)>::NMOVES;
    }
    const auto part = design::detail::explore_regions<Table::region_room, Table::facet_room, Z::NL>(design::detail::explicit_qp(res, mid, half), kept);
    return Explored<damp::remove_cvref_t<decltype(part)>, Z::NTH>{.part = part, .mid = mid, .half = half};
}

/**
 * @brief The table of @p ex against the reference scan of the partition it was made from, in the scalar T: the same
 *        region, status, and value at θ drawn in the range and past it, up to twice as far.
 */
template<typename T, typename Reference, typename Ex>
void check_table_in(const Reference& reference, const Ex& ex) {
    using Table = damp::remove_cvref_t<decltype(ex.regions)>;
    constexpr size_t NTH = Table::parameters;
    constexpr size_t NL = Table::outputs;
    const auto&      part = reference.part;
    const auto&      mid = reference.mid;
    const auto&      half = reference.half;
    REQUIRE(ex.success);
    REQUIRE(part.count == ex.regions.regions);

    // each hyperplane is held once: fewer of them than facets, two regions that meet sharing one
    size_t facets = 0;
    for (size_t r = 0; r < part.count; ++r) {
        CHECK(ex.regions.facet_count[r] == part.regions[r].facets);
        facets += part.regions[r].facets;
    }
    CHECK(ex.regions.plane_count < facets);

    const auto table = damp::as<T>(ex.regions);
    const auto tol = static_cast<double>(table.tolerance);
    const auto tie = damp::max(tol, 1e-10); // two copies of a hyperplane are merged up to 6·10⁻¹¹ apart
    Draw       draw{};
    size_t     regions_wrong = 0;
    size_t     statuses_wrong = 0;
    size_t     values_wrong = 0;
    size_t     past = 0;
    for (size_t k = 0; k < 3000; ++k) {
        const double   reach = (k % 3 == 2) ? 2.0 : 1.0; // one θ in three may lie past the range
        ColVec<NTH, T> theta{};
        ColVec<NTH>    s{};
        bool           in_range = true;
        for (size_t i = 0; i < NTH; ++i) {
            theta(i) = static_cast<T>(mid(i) + (reach * half(i) * draw()));
            s(i) = (static_cast<double>(theta(i)) - mid(i)) / half(i);
            in_range = in_range && damp::abs(s(i)) <= 1.0;
        }
        const Nearest near = reference_scan(part, s);
        const auto    answer = table.evaluate(theta);
        past += in_range ? 0U : 1U;

        // a region other than the scan's is right only where the two tie: past the range two regions may lie as
        // far under the same hyperplane, whose copies in the partition rounding sets apart
        const bool same = answer.region == near.region;
        regions_wrong += (same || violation_at(part.regions[answer.region], s) - near.violation <= tie) ? 0U : 1U;

        // the status, but for a violation within rounding of the tolerance
        const QPStatus expected = (near.violation <= tol) ? QPStatus::Success : (in_range ? QPStatus::BetweenRegions : QPStatus::OutsideRange);
        statuses_wrong += (answer.status == expected || damp::abs(near.violation - tol) <= tol) ? 0U : 1U;

        for (size_t l = 0; l < NL && same; ++l) {
            const auto& map = part.regions[near.region];
            double      value = map.g(l);
            double      size = damp::abs(map.g(l));
            for (size_t i = 0; i < NTH; ++i) {
                value += map.Fs(l, i) * s(i);
                size += damp::abs(map.Fs(l, i)) * (damp::abs(s(i)) + (damp::abs(mid(i)) / half(i)));
            }
            values_wrong += (damp::abs(static_cast<double>(answer.value(l)) - value) <= 32.0 * static_cast<double>(eps<T>()) * size) ? 0U : 1U;
        }
    }
    CHECK(past > 100);
    CHECK(regions_wrong == 0);
    CHECK(statuses_wrong == 0);
    CHECK(values_wrong == 0);
}

template<typename Reference, typename Ex>
void check_table(const Reference& reference, const Ex& ex) {
    check_table_in<double>(reference, ex);
    check_table_in<float>(reference, ex);
}

/** @brief The same on a design solved at run time over @p range, with room for NR_max regions of NF_max facets. */
template<size_t NR_max, size_t NF_max, typename Res, typename Range>
void check_design(const Res& res, const Range& range) {
    const auto ex = design::explicit_mpc<NR_max, NF_max>(res, range);
    check_table(explored<damp::remove_cvref_t<decltype(ex.regions)>>(res, range), ex);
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
    const auto res = soft_design();
    REQUIRE(res.success);
    const auto ex = design::explicit_mpc<96, 24>(res, kSoftRange);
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

TEST_CASE("explicit MPC: soft output limits over a sweep of plants and weights, the online MPC's command on each") {
    // the horizon's output rows are nearly parallel, and the facet LPs' tableaus then hold rounding a pivot must not take (#603)
    const auto check = [](double ts, double pole, double rdu) {
        CAPTURE(ts);
        CAPTURE(pole);
        CAPTURE(rdu);
        const StateSpace plant{.A = Matrix{{1.0, ts}, {0.0, pole}}, .B = Matrix{{0.5 * ts * ts}, {ts}}, .C = Matrix{{1.0, 0.0}}, .Ts = ts};
        const auto       res = design::mpc<8, 1>(
            plant,
            design::MPCCost{.Qy = {}, .Rdu = rdu},
            design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}},
            design::OutputLimits<1>{.outputs = {0}, .lower = {-1.2}, .upper = {1.2}},
            design::TrackedOutputs{}
        );
        REQUIRE(res.success);
        const auto ex = design::explicit_mpc<96, 24>(res, kSoftRange);
        REQUIRE(ex.success);
        MPC    online{res};
        MPC    law{ex};
        Draw   draw{};
        double worst = 0.0;
        for (size_t k = 0; k < 500; ++k) {
            const ColVec x{1.5 * draw(), draw()};
            const ColVec u_prev{draw()};
            const double r = draw();
            online.back_calculate(u_prev);
            law.back_calculate(u_prev);
            online.update(x);
            law.update(x);
            worst = damp::max(worst, damp::abs(online.control(r) - law.control(r)));
        }
        CHECK(worst <= 1e-8);
    };
    for (const double ts : {0.05, 0.1, 0.15, 0.2}) {
        for (const double pole : {0.85, 0.95, 1.0}) {
            for (const double rdu : {0.02, 0.1, 0.5}) {
                check(ts, pole, rdu);
            }
        }
    }
}

namespace {

/** @brief A plant, its soft design's limits and weight, and the range of the state it is solved over, drawn at random. */
struct SoftDraw {
    double ts{};
    double rdu{};
    double u_max{};
    double y_max{};
    double x0{};
    double x1{};
    double pole{};

    explicit SoftDraw(Draw& draw)
        : ts(0.1 * (1.2 + draw())), rdu(damp::pow(10.0, draw() - 1.0)), u_max(1.0 + (0.7 * draw())), y_max(1.0 + (0.4 * draw())), x0(1.5 + (0.5 * draw())), x1(1.0 + (0.5 * draw())), pole(0.9 + (0.1 * draw())) {}

    [[nodiscard]] auto range() const {
        return design::ExplicitRange{
            .state = Bounds{.lower = ColVec{-x0, -x1}, .upper = ColVec{x0, x1}},
            .input = Bounds{.lower = ColVec{-u_max}, .upper = ColVec{u_max}},
            .reference = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
        };
    }
};

/** @brief Checks that the drawn design at the horizons NP and NC is solved, and its law's command is the online MPC's, in double and in float. */
template<size_t NP, size_t NC, size_t NR_max>
void check_soft_design(const SoftDraw& d) {
    const StateSpace plant{.A = Matrix{{1.0, d.ts}, {0.0, d.pole}}, .B = Matrix{{0.5 * d.ts * d.ts}, {d.ts}}, .C = Matrix{{1.0, 0.0}}, .Ts = d.ts};
    const auto       res = design::mpc<NP, NC>(
        plant,
        design::MPCCost{.Qy = {}, .Rdu = d.rdu},
        design::ActuatorLimits<1>{.lower = {-d.u_max}, .upper = {d.u_max}},
        design::OutputLimits<1>{.outputs = {0}, .lower = {-d.y_max}, .upper = {d.y_max}},
        design::TrackedOutputs{}
    );
    REQUIRE(res.success);
    const auto ex = design::explicit_mpc<NR_max, 28>(res, d.range());
    REQUIRE(ex.success);

    MPC    online{res};
    MPC    law{ex};
    MPC    law_f{ex.template as<float>()};
    Draw   draw{};
    double worst = 0.0;
    double worst_f = 0.0;
    bool   inside = true;
    for (size_t k = 0; k < 300; ++k) {
        const ColVec x{d.x0 * draw(), d.x1 * draw()};
        const ColVec u_prev{d.u_max * draw()};
        const double r = draw();
        online.back_calculate(u_prev);
        law.back_calculate(u_prev);
        law_f.back_calculate(damp::as<float>(u_prev));
        online.update(x);
        law.update(x);
        law_f.update(damp::as<float>(x));
        const double u = online.control(r);
        worst = damp::max(worst, damp::abs(u - law.control(r)));
        worst_f = damp::max(worst_f, damp::abs(u - static_cast<double>(law_f.control(static_cast<float>(r)))));
        inside = inside && law.last_qp_status() == QPStatus::Success && law_f.last_qp_status() == QPStatus::Success;
    }
    CHECK(inside);
    CHECK(worst <= 1e-9 * d.u_max);
    CHECK(worst_f <= 1e-3 * d.u_max);
}

/** @brief The draw number @p k (from 0) of the sequence @p seed starts. */
SoftDraw soft_draw(uint32_t seed, size_t k) {
    Draw     draw{seed};
    SoftDraw d{draw};
    for (size_t i = 0; i < k; ++i) {
        d = SoftDraw{draw};
    }
    return d;
}

} // namespace

TEST_CASE("explicit MPC: random soft designs are solved, the online MPC's command in double and in float") {
    // With 2 moves and the slack, 3 tight output rows hold the plant at rest on its limit, and every output row is
    // then tight all over that region: rows whose p·s − q is rounding alone, which once read as facets (#615)
    Draw draw{777U};
    for (size_t k = 0; k < 60; ++k) {
        CAPTURE(k);
        const SoftDraw d{draw};
        check_soft_design<8, 1, 64>(d);
        check_soft_design<5, 2, 112>(d);
    }
}

TEST_CASE("explicit MPC: soft designs with a facet LP at the edge of its proof are solved") {
    check_soft_design<8, 1, 64>(soft_draw(999U, 82));     // a point that meets its rows to 1.3e-9 only
    check_soft_design<5, 3, 176>(soft_draw(777U, 3));     // multipliers that bound the radius to 1e-8 only
    check_soft_design<5, 3, 176>(soft_draw(12345U, 216)); // a facet infeasible by 1e-12, less than its certificate's rounding
}

TEST_CASE("explicit MPC: soft output limits at a short period, a region past every facet") {
    // A limit on u takes a multiplier 1e-9 of an output's a step past the facet it starts at. Read as 0, the region
    // past the facet was taken for the one before it and never found, and 0.3 % of the range lay in no region (#615)
    for (const double ts : {0.02, 0.025}) {
        for (const double u_max : {0.5, 0.7}) {
            CAPTURE(ts);
            CAPTURE(u_max);
            const StateSpace plant{.A = Matrix{{1.0, ts}, {0.0, 1.0}}, .B = Matrix{{0.5 * ts * ts}, {ts}}, .C = Matrix{{1.0, 0.0}}, .Ts = ts};
            const auto       res = design::mpc<5, 2>(
                plant,
                design::MPCCost{.Qy = {}, .Rdu = 0.05},
                design::ActuatorLimits<1>{.lower = {-u_max}, .upper = {u_max}},
                design::OutputLimits<1>{.outputs = {0}, .lower = {-0.85}, .upper = {0.85}},
                design::TrackedOutputs{}
            );
            REQUIRE(res.success);
            const auto ex = design::explicit_mpc<112, 28>(
                res,
                design::ExplicitRange{
                    .state = Bounds{.lower = ColVec{-1.0, -1.0}, .upper = ColVec{1.0, 1.0}},
                    .input = Bounds{.lower = ColVec{-u_max}, .upper = ColVec{u_max}},
                    .reference = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
                }
            );
            REQUIRE(ex.success);
            Draw   draw{};
            size_t outside = 0;
            for (size_t k = 0; k < 20000; ++k) {
                const ColVec theta{draw(), draw(), u_max * draw(), draw()};
                outside += (ex.regions.evaluate(theta).status != QPStatus::Success) ? 1U : 0U;
            }
            CHECK(outside == 0);
        }
    }
}

TEST_CASE("explicit MPC: the exploration's LPs hold on rows that nearly coincide, and prove their answers on the data") {
    // 1 ≤ s₁ ≤ 1.3 within a box, its lower side twice, each row tilted by the rounding of a region's solve: pivots on
    // entries of 1e-12 lose the answer from its first digit (#603)
    using Ball = design::detail::LargestBall<12, 4, double>;
    static constexpr double kLeast = 1e-13;
    static constexpr double kLen = 1.004987562112089; // of the row (−1, −0.1)
    static constexpr Matrix P{
        {9e-12, -1.0, 6e-16, -6e-15},
        {3e-12, -1.0, 2e-16, -2e-15},
        {-1.0 / kLen, -0.1 / kLen, -5e-18, 6e-17},
        {-1e-12, 1.0, -4e-17, 7e-16},
        {-1.0, 0.0, 0.0, 0.0}, // s₀ ≥ 1, past the row (−1, −0.1): it bounds nothing
        {1.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 1.0, 0.0},
        {0.0, 0.0, -1.0, 0.0},
        {0.0, 0.0, 0.0, 1.0},
        {0.0, 0.0, 0.0, -1.0},
        {0.0, 0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 0.0},
    };
    static constexpr size_t kRows = 10;
    static constexpr auto   offsets = [](double upper) {
        return ColVec{-0.999999999988, -0.999999999995, -2.0 / kLen, upper, -1.0, 3.0, 3.0, 0.0, 3.0, 0.0, 0.0, 0.0};
    };
    static constexpr auto check = [] {
        const auto q = offsets(1.3);
        Ball       ball{};
        const auto inner = ball.in_region(P, q, kRows, ColVec{2.5, 1.1, 1.0, 1.0}, kLeast);
        const auto face = ball.on_facet(P, q, kRows, 2, kLeast);
        const auto touched = ball.on_facet(P, q, kRows, 3, kLeast); // the region's ball lies on it
        const auto past = ball.on_facet(P, q, kRows, 4, kLeast);
        bool       holds = inner.proven && damp::abs(inner.radius - 0.15) < 1e-9;
        holds = holds && face.proven && damp::abs(face.radius - 0.15) < 1e-9;
        holds = holds && damp::abs(face.centre(0) + (0.1 * face.centre(1)) - 2.0) < 1e-9;
        holds = holds && touched.proven && damp::abs(touched.radius - 0.3) < 1e-9 && damp::abs(touched.centre(1) - 1.3) < 1e-9;
        holds = holds && past.proven && past.radius <= kLeast;

        // the same answers without the row that bounds nothing, and with the upper side taken out while the ball lies on it
        holds = holds && ball.relax(4) && damp::abs(ball.on_facet(P, q, kRows, 2, kLeast).radius - 0.15) < 1e-9;
        holds = holds && ball.relax(3);
        const auto wider = ball.on_facet(P, q, kRows, 2, kLeast);
        return holds && wider.proven && wider.radius > 0.5;
    };
    static_assert(check());
    CHECK(check());

    // s₁ ≤ 0.9 against s₁ ≥ 1: no point meets both, and the multipliers say so
    Ball       none{};
    const auto empty = none.in_region(P, offsets(0.9), kRows, ColVec{2.5, 1.0, 1.0, 1.0}, kLeast);
    CHECK(empty.proven);
    CHECK(empty.radius == doctest::Approx(-0.05));

    // an answer that does not hold on the data is no answer: the tableau is of other rows than the ones it is checked on
    Ball ball{};
    REQUIRE(ball.in_region(P, offsets(1.3), kRows, ColVec{2.5, 1.1, 1.0, 1.0}, kLeast).proven);
    CHECK_FALSE(ball.on_facet(P, offsets(1.2), kRows, 2, kLeast).proven); // a point past the upper side
    ColVec<12> reached = offsets(1.3);
    reached(4) = -2.0; // s₀ ≥ 2 now bounds the region, and no multipliers say that it does not
    CHECK_FALSE(ball.on_facet(P, reached, kRows, 4, kLeast).proven);
}

namespace {

/** @brief The point of a pyramid under its apex at 0 nearest to s − c, its K sides the rows [a, b, 1]·z ≤ 0: at the apex all K are tight, and 3 fix it. */
template<size_t K>
constexpr design::detail::ParametricQP<3, K, 3, double> pyramid(const Matrix<K, 3>& sides, const ColVec<3>& c) {
    design::detail::ParametricQP<3, K, 3, double> qp{};
    qp.H = Matrix<3, 3>::identity();
    qp.Fs = -Matrix<3, 3>::identity();
    qp.c = c;
    qp.G = sides;
    for (size_t i = 0; i < K; ++i) {
        qp.live[i] = true;
    }
    return qp;
}

/** @brief How many of 20000 points of the box no region of @p part holds, or one holds with another point than the QP's. */
template<size_t K, typename Partition>
size_t missed(const design::detail::ParametricQP<3, K, 3, double>& qp, const Partition& part) {
    Draw   draw{};
    size_t count = 0;
    for (size_t k = 0; k < 20000; ++k) {
        const ColVec  s{draw(), draw(), draw()};
        const Nearest near = reference_scan(part, s);
        const auto&   map = part.regions[near.region];
        const auto    apart = (map.Fs * s) + map.g - design::solve_qp(qp.H, ColVec<3>{(qp.Fs * s) + qp.c}, qp.G, qp.w).x;
        count += (near.violation > 1e-9 || apart.norm() > 1e-9) ? 1U : 0U;
    }
    return count;
}

} // namespace

TEST_CASE("explicit MPC: every region past a facet that several share is found") {
    // Past the apex the solver keeps 3 of the sides, and the regions of two such sets do not meet facet to facet. A
    // facet crossed at its centre alone left 1 point in 500 in no region, and the exploration said ok (#650)
    constexpr auto kept = damp::array<size_t, 3>{0, 1, 2};
    constexpr auto kFive = pyramid(Matrix{{0.9, 0.0, 1.0}, {0.0, 0.6, 1.0}, {-0.6, 0.3, 1.0}, {-0.2, -0.3, 1.0}, {0.2, -0.4, 1.0}}, ColVec{0.0, 0.2, 0.3});
    const auto     five = design::detail::explore_regions<24, 16>(kFive, kept);
    REQUIRE(five.status == design::DesignStatus::ok);
    CHECK(missed(kFive, five) == 0);

    static constexpr auto kAtCompileTime = design::detail::explore_regions<24, 16>(kFive, kept);
    static_assert(kAtCompileTime.status == design::DesignStatus::ok);
    CHECK(missed(kFive, kAtCompileTime) == 0);

    Draw draw{};
    for (size_t k = 0; k < 40; ++k) {
        CAPTURE(k);
        Matrix<8, 3> sides{};
        for (size_t i = 0; i < 8; ++i) {
            const double angle = 2.0 * damp::numbers::pi_v<double> * (static_cast<double>(i) + (0.4 * draw())) / 8.0;
            const double slope = 0.6 + (0.3 * draw());
            sides(i, 0) = slope * damp::cos(angle);
            sides(i, 1) = slope * damp::sin(angle);
            sides(i, 2) = 1.0;
        }
        const auto qp = pyramid(sides, ColVec{0.2 * draw(), 0.2 * draw(), 0.3});
        const auto part = design::detail::explore_regions<48, 16>(qp, kept);
        REQUIRE(part.status == design::DesignStatus::ok);
        CHECK(missed(qp, part) == 0);
    }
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
    const auto res = offset_free_design();
    REQUIRE(res.success);
    const auto ex = design::explicit_mpc<64, 16>(res, kOffsetFreeRange);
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
    CHECK(law.disturbance_estimate() == doctest::Approx(load).epsilon(1e-3));
}

TEST_CASE("explicit MPC: about an operating point the range is absolute, and the commands the online MPC's") {
    const auto res = point_design();
    REQUIRE(res.success);
    const auto ex = design::explicit_mpc<64, 16>(res, kPointRange);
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
constexpr auto kRegulator = design::mpc<5, 1>(kDoubleIntegrator, design::MPCCost{.Qy = {}, .Rdu = 0.05}, design::ActuatorLimits<1>{.lower = {-0.5}, .upper = {0.5}});
constexpr auto kRegulatorRange = design::ExplicitRange{
    .state = Bounds{.lower = ColVec{-2.0, -2.0}, .upper = ColVec{2.0, 2.0}},
    .input = Bounds{.lower = ColVec{-0.5}, .upper = ColVec{0.5}},
};
constexpr auto kExplicitRegulator = design::explicit_mpc<8, 8>(kRegulator, kRegulatorRange);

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
        const auto held = online.last_command();
        law.back_calculate(held);
        tunable.back_calculate(held);
        dense.back_calculate(held);
        online.back_calculate(held);
    }
}

namespace {

// The tracking design, its 21 regions found at compile time: within g++'s default budget.
constexpr auto kTracking = design::mpc<10, 2>(
    kDoubleIntegrator,
    design::MPCCost{.Qy = {}, .Rdu = 0.05},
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
    const auto res = delayed_design();
    REQUIRE(res.success);
    const auto ex = design::explicit_mpc<64, 16>(res, kDelayedRange);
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
    const auto res = terminal_design();
    REQUIRE(res.success);
    REQUIRE(res.mpc.n_terminal > 0);
    const auto ex = design::explicit_mpc<48, 32>(res, kTerminalRange);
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

TEST_CASE("explicit MPC: the table gives the region, status, and value of a scan of every region's own facets") {
    SUBCASE("a tracking law with a move limit") {
        check_design<64, 16>(tracking_design(), kTrackingRange);
    }
    SUBCASE("the same found at compile time") { // its partition too: the two may round a marginal facet apart
        static constexpr auto kExplored = explored<damp::remove_cvref_t<decltype(kExplicitTracking.regions)>>(kTracking, kTrackingRange);
        check_table(kExplored, kExplicitTracking);
    }
    SUBCASE("a regulator found at compile time") {
        static constexpr auto kExplored = explored<damp::remove_cvref_t<decltype(kExplicitRegulator.regions)>>(kRegulator, kRegulatorRange);
        check_table(kExplored, kExplicitRegulator);
    }
    SUBCASE("soft output limits") {
        check_design<96, 24>(soft_design(), kSoftRange);
    }
    SUBCASE("a disturbance in θ") {
        check_design<64, 16>(offset_free_design(), kOffsetFreeRange);
    }
    SUBCASE("about an operating point") {
        check_design<64, 16>(point_design(), kPointRange);
    }
    SUBCASE("a delay state in θ") {
        check_design<64, 16>(delayed_design(), kDelayedRange);
    }
    SUBCASE("terminal rows, part of the range infeasible") {
        check_design<48, 32>(terminal_design(), kTerminalRange);
    }
}

TEST_CASE("explicit MPC: a constexpr design's table is sized on its own hyperplanes, each held once") {
    using Room = damp::remove_cvref_t<decltype(kExplicitTracking.regions)>::as_t<float>;
    using Fitted = damp::remove_cvref_t<decltype(damp::declval<Law<kExplicitTracking, float>::Tunable>().qp_solver())>;
    static_assert(Fitted::plane_room == kExplicitTracking.regions.plane_count);
    static_assert(Fitted::plane_room < Room::plane_room);
    static_assert(sizeof(Fitted::Facet) <= sizeof(Room::Facet)); // the smallest index that holds its sides
    // the whole table is less than half of a row per facet
    static_assert(2 * sizeof(Fitted) < Fitted::region_room * Fitted::facet_room * (Fitted::parameters + 1) * sizeof(float));

    // room for one hyperplane fewer than the design has holds no region
    using Short = PiecewiseAffineLaw<Fitted::parameters, Fitted::outputs, Fitted::region_room, Fitted::facet_room, float, Fitted::plane_room - 1>;
    const auto none = Short::fitted(kExplicitTracking.regions.as<float>());
    CHECK(none.regions == 0);
    CHECK(none.evaluate(ColVec<4, float>{}).status == QPStatus::Refused);
}

TEST_CASE("explicit MPC: a range no limit binds in is one region, bounded by the range alone") {
    const auto ex = design::explicit_mpc<4, 16>(
        kRegulator, design::ExplicitRange{
                        .state = Bounds{.lower = ColVec{-0.01, -0.01}, .upper = ColVec{0.01, 0.01}},
                        .input = Bounds{.lower = ColVec{-0.01}, .upper = ColVec{0.01}},
                    }
    );
    REQUIRE(ex.success);
    CHECK(ex.regions.regions == 1);
    CHECK(ex.regions.plane_count == 6);
    CHECK(ex.regions.evaluate(ColVec{0.005, -0.005, 0.0}).status == QPStatus::Success);
    const auto past = ex.regions.evaluate(ColVec{0.02, 0.0, 0.0});
    CHECK(past.status == QPStatus::OutsideRange);
    CHECK(past.region == 0);
}

TEST_CASE("explicit MPC: hyperplanes that only nearly coincide stay apart, and copies that rounding parts are one") {
    using Table = PiecewiseAffineLaw<2, 1, 3, 6>;
    const Bounds box{.lower = ColVec{-1.0, -1.0}, .upper = ColVec{1.0, 1.0}};

    // three slabs of the box, s₀ ≤ a | b ≤ s₀ ≤ c | d ≤ s₀, each with its index for a value
    const auto table_of = [&](double a, double b, double c, double d) {
        design::detail::SPartition<2, 1, 3, 6, double> part{};
        part.count = 3;
        const auto facet = [&](size_t r, double p, double q) {
            auto& reg = part.regions[r];
            reg.P(reg.facets, 0) = p;
            reg.q(reg.facets) = q;
            ++reg.facets;
        };
        facet(0, 1.0, a);
        facet(1, -1.0, -b);
        facet(1, 1.0, c);
        facet(2, -1.0, -d);
        for (size_t r = 0; r < 3; ++r) {
            part.regions[r].g(0) = static_cast<double>(r);
        }
        return design::detail::region_table<Table>(part, box, ColVec{0.0, 0.0}, ColVec{1.0, 1.0});
    };

    //! The two boundaries, each held twice 10⁻¹³ apart, are two hyperplanes, and the slab between them, 10⁻⁶ wide, keeps its θ.
    const auto thin = table_of(0.0, 1e-13, 1e-6, 1e-6 + 1e-13);
    CHECK(thin.plane_count == 2);
    CHECK(thin.evaluate(ColVec{-1e-6, 0.0}).region == 0);
    CHECK(thin.evaluate(ColVec{5e-7, 0.0}).region == 1);
    CHECK(thin.evaluate(ColVec{2e-6, 0.0}).region == 2);
    CHECK(thin.as<float>().evaluate(ColVec{5e-7F, 0.0F}).region == 1);

    //! A chain: 0 and 4·10⁻¹¹ are one hyperplane, and 8·10⁻¹¹, as close to the second, is measured from the first.
    CHECK(table_of(0.0, 4e-11, 8e-11, 8e-11).plane_count == 2);
}
