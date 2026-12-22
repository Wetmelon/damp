// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <vector>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/trajectory/polynomial.hpp"
#include "damp/trajectory/spline.hpp"
#include "damp/trajectory/trajectory_player.hpp"
#include "damp/trajectory/trajectory_types.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "segment_probe.hpp"

using namespace damp;
using namespace damp::trajectory;

namespace {

// SplineResult::eval as it was before the binary search: advance k from 0 while the next
// knot is at or before t. The oracle the lookup must reproduce: the same segment, so the same values to rounding.
template<size_t NPts, size_t Order, typename T>
TrajectoryState<T> eval_by_linear_scan(const design::SplineResult<NPts, Order, T>& sp, T t) {
    constexpr size_t   kSegments = NPts - 1;
    constexpr size_t   kCoefficients = Order + 1;
    TrajectoryState<T> s{};
    if (!sp.success) {
        return s;
    }
    const T tc = damp::clamp(t, sp.knots[0], sp.knots[kSegments]);
    size_t  k = 0;
    while (k + 1 < kSegments && sp.knots[k + 1] <= tc) {
        ++k;
    }
    const T     tau = tc - sp.knots[k];
    const auto& c = sp.coeffs[k];
    T           b = c[kCoefficients - 1];
    T           b1{0};
    T           b2{0};
    T           b3{0};
    for (size_t i = kCoefficients - 1; i-- > 0;) {
        b3 = (b3 * tau) + b2;
        b2 = (b2 * tau) + b1;
        b1 = (b1 * tau) + b;
        b = (b * tau) + c[i];
    }
    const bool outside = (t < sp.start_time()) || (t >= sp.end_time()); // held: zero acceleration and jerk
    s.position = b;
    s.velocity = b1;
    s.acceleration = outside ? T{0} : (T{2} * b2);
    s.jerk = outside ? T{0} : (T{6} * b3);
    return s;
}

// The largest d-th-derivative terms over all segments, Σ|cⱼ|·j!/(j−d)!·h^(j−d) with h ≥ 1: what the
// rounding of a Horner evaluation of position, velocity, acceleration and jerk is measured against.
template<size_t NPts, size_t Order, typename T>
damp::array<T, 4> derivative_term_scales(const design::SplineResult<NPts, Order, T>& sp) {
    damp::array<T, 4> scale{};
    for (size_t k = 0; k + 1 < NPts; ++k) {
        const T h = damp::max(T{1}, sp.knots[k + 1] - sp.knots[k]);
        for (size_t d = 0; d < 4; ++d) {
            T s{0};
            for (size_t j = d; j < sp.coeffs[k].size(); ++j) {
                T term = damp::abs(sp.coeffs[k][j]);
                for (size_t m = 0; m < d; ++m) {
                    term *= static_cast<T>(j - m);
                }
                for (size_t m = d; m < j; ++m) {
                    term *= h;
                }
                s += term;
            }
            scale[d] = damp::max(scale[d], s);
        }
    }
    return scale;
}

// The same segment's Horner recurrences at two call sites agree to rounding of the segment's terms:
// a build that fuses multiply-adds contracts them differently, and how depends even on -mtune. A
// wrong segment is off by the jump in the jerk, far above that.
template<size_t NPts, size_t Order, typename T>
void check_same_segment(const design::SplineResult<NPts, Order, T>& sp, const TrajectoryState<T>& got, const TrajectoryState<T>& want) {
    const auto scale = derivative_term_scales(sp);
    const T    tol = T{8} * eps<T>();
    CHECK(damp::abs(got.position - want.position) <= tol * scale[0]);
    CHECK(damp::abs(got.velocity - want.velocity) <= tol * scale[1]);
    CHECK(damp::abs(got.acceleration - want.acceleration) <= tol * scale[2]);
    CHECK(damp::abs(got.jerk - want.jerk) <= tol * scale[3]);
}

template<size_t NPts, size_t Order, typename T>
void check_eval_matches_linear_scan(const design::SplineResult<NPts, Order, T>& sp) {
    REQUIRE(sp.success);
    const std::vector<T> starts(sp.knots.begin(), sp.knots.end() - 1);
    for (const T t : damp::test::segment_probe_times(starts, sp.end_time())) {
        CAPTURE(t);
        check_same_segment(sp, sp.eval(t), eval_by_linear_scan(sp, t));
    }
}

// Non-uniform, strictly increasing knot times tᵢ = 0.5·i + 0.05·i² + 1 and alternating waypoints.
template<size_t N>
damp::array<double, N> uneven_times() {
    damp::array<double, N> t{};
    for (size_t i = 0; i < N; ++i) {
        const double x = static_cast<double>(i);
        t[i] = 1.0 + (0.5 * x) + (0.05 * x * x);
    }
    return t;
}

template<size_t N>
damp::array<double, N> zigzag_points() {
    damp::array<double, N> p{};
    for (size_t i = 0; i < N; ++i) {
        p[i] = static_cast<double>(i % 3) - (0.25 * static_cast<double>(i));
    }
    return p;
}

// The d-th derivative of one segment's polynomial at local time tau.
template<typename Coeffs>
double seg_deriv(const Coeffs& c, double tau, size_t d) {
    double sum = 0.0;
    for (size_t j = d; j < c.size(); ++j) {
        double ff = 1.0; // falling factorial j·(j−1)···(j−d+1)
        for (size_t m = 0; m < d; ++m) {
            ff *= static_cast<double>(j - m);
        }
        double tp = 1.0; // τ^(j−d) as a product: GCC 15 -ffast-math folds std::pow(0.0, y) to 0, y = 0 included
        for (size_t m = d; m < j; ++m) {
            tp *= tau;
        }
        sum += static_cast<double>(c[j]) * ff * tp;
    }
    return sum;
}

// Largest jump in the d-th derivative across the interior knots, measured as the
// exact one-sided limits (left segment at its end vs right segment at 0).
template<typename Profile, size_t NPts>
double max_discontinuity(const Profile& sp, size_t d) {
    double worst = 0.0;
    for (size_t k = 1; k + 1 < NPts; ++k) {
        const double hL = static_cast<double>(sp.knots[k] - sp.knots[k - 1]);
        const double left = seg_deriv(sp.coeffs[k - 1], hL, d);
        const double right = seg_deriv(sp.coeffs[k], 0.0, d);
        worst = std::max(worst, std::abs(left - right));
    }
    return worst;
}

} // namespace

TEST_SUITE("spline") {

    TEST_CASE("cubic spline: interpolates every waypoint and is C² at interior knots") {
        const damp::array<double, 5> t{0.0, 1.0, 2.5, 3.0, 4.5};
        const damp::array<double, 5> p{0.0, 2.0, -1.0, 0.5, 3.0};
        const auto                   sp = design::cubic_spline<5>(t, p);
        REQUIRE(sp.success);

        for (size_t i = 0; i < 5; ++i) {
            CHECK(sp.eval(t[i]).position == doctest::Approx(p[i]).epsilon(1e-9));
        }
        // Position, velocity, acceleration continuous (cubic ⇒ C²).
        CHECK(max_discontinuity<decltype(sp), 5>(sp, 0) < 1e-9);
        CHECK(max_discontinuity<decltype(sp), 5>(sp, 1) < 1e-9);
        CHECK(max_discontinuity<decltype(sp), 5>(sp, 2) < 1e-9);
        CHECK(sp.duration == doctest::Approx(4.5));
    }

    TEST_CASE("cubic spline: clamped end velocities are honoured") {
        const damp::array<double, 4> t{0.0, 1.0, 2.0, 3.0};
        const damp::array<double, 4> p{0.0, 1.0, 1.0, 0.0};
        const auto                   sp = design::cubic_spline<4>(t, p, {.velocity = 0.5}, {.velocity = -0.7});
        REQUIRE(sp.success);
        CHECK(sp.eval(0.0).velocity == doctest::Approx(0.5));
        CHECK(sp.eval(3.0).velocity == doctest::Approx(-0.7));
    }

    TEST_CASE("quintic spline: interpolates and is jerk-continuous (C³+)") {
        const damp::array<double, 4> t{0.0, 1.2, 2.0, 3.4};
        const damp::array<double, 4> p{0.0, 1.5, -0.5, 2.0};
        const auto                   sp = design::quintic_spline<4>(t, p);
        REQUIRE(sp.success);

        for (size_t i = 0; i < 4; ++i) {
            CHECK(sp.eval(t[i]).position == doctest::Approx(p[i]).epsilon(1e-9));
        }
        // Quintic ⇒ velocity, acceleration AND jerk continuous.
        CHECK(max_discontinuity<decltype(sp), 4>(sp, 1) < 1e-9);
        CHECK(max_discontinuity<decltype(sp), 4>(sp, 2) < 1e-9);
        CHECK(max_discontinuity<decltype(sp), 4>(sp, 3) < 1e-8);
    }

    TEST_CASE("quintic spline: clamped end velocity and acceleration are honoured") {
        const damp::array<double, 3> t{0.0, 1.0, 2.0};
        const damp::array<double, 3> p{0.0, 1.0, 0.0};
        const auto                   sp = design::quintic_spline<3>(t, p, {.velocity = 0.2, .acceleration = 0.3}, {.velocity = -0.4, .acceleration = -0.6});
        REQUIRE(sp.success);
        CHECK(sp.eval(0.0).velocity == doctest::Approx(0.2));
        CHECK(sp.eval(0.0).acceleration == doctest::Approx(0.3));
        CHECK(sp.eval(2.0).velocity == doctest::Approx(-0.4));
        CHECK(sp.eval(2.0 - 1e-9).acceleration == doctest::Approx(-0.6)); // left limit: past the end it is held at 0
    }

    TEST_CASE("single-segment spline reduces to the boundary-value polynomial") {
        // NPts == 2 is exactly poly_trajectory's BVP.
        const damp::array<double, 2> t{0.0, 2.0};
        const damp::array<double, 2> p{1.0, 4.0};
        const auto                   sp = design::cubic_spline<2>(t, p, {.velocity = 0.3}, {.velocity = -0.5});
        const auto                   bvp = design::poly_trajectory<3>(
            TrajectoryBoundary<double>{1.0, 0.3}, TrajectoryBoundary<double>{4.0, -0.5}, 2.0
        );
        REQUIRE(sp.success);
        REQUIRE(bvp.success);
        for (double tt = 0.0; tt <= 2.0; tt += 0.25) {
            CHECK(sp.eval(tt).position == doctest::Approx(bvp.eval(tt).position).epsilon(1e-9));
            CHECK(sp.eval(tt).velocity == doctest::Approx(bvp.eval(tt).velocity).epsilon(1e-9));
        }
    }

    TEST_CASE("Trajectory plays a spline profile and reports done") {
        const damp::array<double, 3> t{0.0, 1.0, 2.0};
        const damp::array<double, 3> p{0.0, 1.0, 0.0};
        Trajectory                   traj(design::cubic_spline<3>(t, p));
        REQUIRE(traj.valid());
        CHECK(traj.duration() == doctest::Approx(2.0));

        TrajectoryState<double> s{};
        for (int i = 0; i < 20; ++i) {
            s = traj.step(0.1);
        }
        CHECK(traj.done());
        CHECK(s.position == doctest::Approx(0.0).epsilon(1e-9)); // last waypoint

        // Re-target: a new spline rewinds the clock.
        const damp::array<double, 3> t2{0.0, 2.0, 4.0};
        CHECK_FALSE(traj.set_profile(design::cubic_spline(t2, damp::array<double, 3>{0.0, damp::test::runtime_nan(), 0.0}))); // a failed design: the old one plays on
        CHECK(traj.done());
        CHECK(traj.set_profile(design::cubic_spline<3>(t2, p)));
        CHECK(traj.time() == doctest::Approx(0.0));
        CHECK(traj.duration() == doctest::Approx(4.0));
        CHECK_FALSE(traj.done());
    }

    TEST_CASE("constexpr construction and as<float> rebind") {
        constexpr damp::array<double, 3> t{0.0, 1.0, 2.0};
        constexpr damp::array<double, 3> p{0.0, 2.0, 0.0};
        constexpr auto                   sp = design::cubic_spline<3>(t, p);
        static_assert(sp.success, "cubic spline must solve at compile time");

        const auto spf = sp.as<float>();
        CHECK(spf.success);
        CHECK(static_cast<double>(spf.eval(1.0F).position) == doctest::Approx(2.0).epsilon(1e-5));
    }

    TEST_CASE("invalid times and non-finite inputs are rejected") {
        const damp::array<double, 3> t_bad{0.0, 1.0, 1.0}; // not strictly increasing
        const damp::array<double, 3> p{0.0, 1.0, 2.0};
        CHECK_FALSE(design::cubic_spline<3>(t_bad, p).success);
        CHECK_FALSE(design::quintic_spline<3>(t_bad, p).success);

        const double                 nan = damp::test::runtime_nan<double>();
        const double                 inf = damp::test::runtime_inf<double>();
        const damp::array<double, 3> t_ok{0.0, 1.0, 2.0};
        const damp::array<double, 3> p_closed{0.0, 1.0, 0.0};
        CHECK_FALSE(design::cubic_spline<3>(damp::array<double, 3>{0.0, nan, 2.0}, p).success);
        CHECK_FALSE(design::cubic_spline<3>(t_ok, damp::array<double, 3>{0.0, inf, 2.0}).success);
        CHECK_FALSE(design::cubic_spline<3>(t_ok, p, {.velocity = nan}, {.velocity = 0.0}).success);
        CHECK_FALSE(design::quintic_spline<3>(t_ok, p, {.velocity = 0.0, .acceleration = inf}, {.velocity = 0.0, .acceleration = 0.0}).success);
        CHECK_FALSE(design::periodic_cubic_spline(damp::array<double, 3>{0.0, nan, 2.0}, p_closed).success);
        CHECK_FALSE(design::periodic_cubic_spline(t_ok, p_closed, nan).success);
    }

    TEST_CASE("periodic cubic wraps derivatives C²") {
        const damp::array<double, 4> t{0.0, 0.3, 0.7, 1.0};
        const damp::array<double, 4> p{1.0, 2.0, 0.5, 1.0}; // closed
        const auto                   sp = design::periodic_cubic_spline(t, p);
        REQUIRE(sp.success);
        // Left limit at T vs right limit at 0 for velocity and acceleration.
        const double hL = sp.knots[3] - sp.knots[2];
        auto         d_end = [&](size_t der) {
            double      sum = 0.0;
            const auto& c = sp.coeffs[2];
            for (size_t j = der; j < c.size(); ++j) {
                double ff = 1.0;
                for (size_t m = 0; m < der; ++m) {
                    ff *= static_cast<double>(j - m);
                }
                sum += c[j] * ff * std::pow(hL, static_cast<double>(j - der));
            }
            return sum;
        };
        auto d0 = [&](size_t der) {
            // s^{(d)}(0) = d! c_d on first segment
            double ff = 1.0;
            for (size_t m = 2; m <= der; ++m) {
                ff *= static_cast<double>(m);
            }
            return (der == 0) ? sp.coeffs[0][0] : ff * sp.coeffs[0][der];
        };
        CHECK(d_end(1) == doctest::Approx(d0(1)).epsilon(1e-8));
        CHECK(d_end(2) == doctest::Approx(d0(2)).epsilon(1e-7));
    }

    // The same waypoints over knots `scale` times as long: the same spline at t·scale.
    template<size_t Order, typename T>
    void check_spline_time_scale(double scale, bool periodic) {
        const damp::array<double, 5> t1{0.0, 0.3, 0.7, 0.71, 2.0}; // segments of 0.01 to 1.29
        const damp::array<double, 5> p1{1.0, 2.0, 0.5, 1.5, 1.0};
        damp::array<T, 5>            t{};
        damp::array<T, 5>            p{};
        for (size_t i = 0; i < 5; ++i) {
            t[i] = static_cast<T>(t1[i] * scale);
            p[i] = static_cast<T>(p1[i]);
        }
        TrajectoryBoundary<double> s1{};
        TrajectoryBoundary<double> e1{};
        TrajectoryBoundary<T>      s{};
        TrajectoryBoundary<T>      e{};
        s1.velocity = 2.0;
        e1.velocity = -1.0;
        if constexpr (Order == 5) {
            s1.acceleration = 3.0;
            e1.acceleration = 4.0;
            s.acceleration = static_cast<T>(3.0 / (scale * scale));
            e.acceleration = static_cast<T>(4.0 / (scale * scale));
        }
        s.velocity = static_cast<T>(2.0 / scale);
        e.velocity = static_cast<T>(-1.0 / scale);
        CAPTURE(Order);
        CAPTURE(scale);
        CAPTURE(periodic);
        const auto want = periodic ? design::periodic_spline<Order>(t1, p1) : design::spline<Order>(t1, p1, s1, e1);
        const auto got = periodic ? design::periodic_spline<Order>(t, p) : design::spline<Order>(t, p, s, e);
        REQUIRE(want.success);
        REQUIRE(got.success);
        double worst[3]{};
        double size[3]{};
        for (int i = 0; i < 200; ++i) {
            const double at = 0.01 * i;
            const auto   a = got.eval(static_cast<T>(at * scale));
            const auto   b = want.eval(at);
            const double g[3] = {static_cast<double>(a.position), static_cast<double>(a.velocity) * scale, static_cast<double>(a.acceleration) * scale * scale};
            const double w[3] = {b.position, b.velocity, b.acceleration};
            for (size_t k = 0; k < 3; ++k) {
                worst[k] = std::max(worst[k], std::abs(g[k] - w[k]));
                size[k] = std::max(size[k], std::abs(w[k]));
            }
        }
        const double tol = 5000.0 * static_cast<double>(damp::eps<T>());
        CHECK(worst[0] <= tol * size[0]);
        CHECK(worst[1] <= tol * size[1]);
        CHECK(worst[2] <= tol * size[2]);
    }

    TEST_CASE_TEMPLATE("a spline is as accurate over milliseconds as over hours", T, float, double) {
        for (const double scale : {1e-5, 1e-3, 1.0, 1e3, 1e5}) {
            for (const bool periodic : {false, true}) {
                check_spline_time_scale<3, T>(scale, periodic);
                check_spline_time_scale<5, T>(scale, periodic);
            }
        }
    }

    // 65 waypoints over knots from 0.1 to 1.9 apart: through each, and every derivative it promises continuous, the wrap included.
    template<size_t Order, typename T>
    void check_long_spline(bool periodic) {
        constexpr size_t  N = 65;
        damp::array<T, N> t{};
        damp::array<T, N> p{};
        double            at = 3.0;
        for (size_t i = 0; i < N; ++i) {
            t[i] = static_cast<T>(at);
            at += 1.0 + (0.9 * std::sin(static_cast<double>(i * i)));
            p[i] = static_cast<T>(2.0 * std::sin(0.7 * static_cast<double>(i)));
        }
        p[N - 1] = periodic ? p[0] : p[N - 1];
        CAPTURE(Order);
        CAPTURE(periodic);
        const auto sp = periodic ? design::periodic_spline<Order>(t, p) : design::spline<Order>(t, p);
        REQUIRE(sp.success);
        const double tol = 5000.0 * static_cast<double>(damp::eps<T>());
        for (size_t i = 0; i < N; ++i) {
            CHECK(std::abs(static_cast<double>(sp.eval(t[i]).position - p[i])) <= tol);
        }
        for (size_t d = 1; d < Order; ++d) {
            double size = 0.0; // the largest d-th derivative at a knot
            for (const auto& c : sp.coeffs) {
                size = std::max(size, std::abs(seg_deriv(c, 0.0, d)));
            }
            CAPTURE(d);
            CHECK(max_discontinuity<decltype(sp), N>(sp, d) <= tol * size);
            if (periodic) {
                const double h = static_cast<double>(t[N - 1] - t[N - 2]);
                CHECK(std::abs(seg_deriv(sp.coeffs[N - 2], h, d) - seg_deriv(sp.coeffs[0], 0.0, d)) <= tol * size);
            }
        }
    }

    TEST_CASE_TEMPLATE("a spline through 65 waypoints", T, float, double) {
        for (const bool periodic : {false, true}) {
            check_long_spline<3, T>(periodic);
            check_long_spline<5, T>(periodic);
        }
        // Its working memory is linear in the waypoints.
        using design::detail::SplineEnds;
        using design::detail::SplineSystem;
        static_assert(sizeof(SplineSystem<65, 3, SplineEnds::clamped, T>) < 4 * sizeof(SplineSystem<17, 3, SplineEnds::clamped, T>));
        static_assert(sizeof(SplineSystem<65, 5, SplineEnds::periodic, T>) < 4 * sizeof(SplineSystem<17, 5, SplineEnds::periodic, T>));
    }

    TEST_CASE("eval's binary-search segment lookup picks the linear scan's segment") {
        // 1, 5, 8 and 16 segments (powers of two and not); probes at, beside and between the
        // knots, before the start and past the end.
        check_eval_matches_linear_scan(design::cubic_spline<2>(uneven_times<2>(), zigzag_points<2>()));
        check_eval_matches_linear_scan(design::cubic_spline<6>(uneven_times<6>(), zigzag_points<6>(), {.velocity = 0.5}, {.velocity = -1.0}));
        check_eval_matches_linear_scan(design::cubic_spline<17>(uneven_times<17>(), zigzag_points<17>()));
        check_eval_matches_linear_scan(design::quintic_spline<9>(uneven_times<9>(), zigzag_points<9>()));
        check_eval_matches_linear_scan(design::quintic_spline<6>(uneven_times<6>(), zigzag_points<6>(), {.velocity = 1.0, .acceleration = 0.0}, {.velocity = 0.0, .acceleration = -2.0}));
        check_eval_matches_linear_scan(design::cubic_spline<17>(uneven_times<17>(), zigzag_points<17>()).as<float>());
        check_eval_matches_linear_scan(design::quintic_spline<9>(uneven_times<9>(), zigzag_points<9>()).as<float>());
    }

    TEST_CASE("spline holds its end state past the move: zero acceleration and jerk") {
        const damp::array<double, 4> t{0.0, 1.0, 2.5, 4.0};
        const damp::array<double, 4> p{0.0, 1.0, 0.5, 2.0};
        const auto                   sp = design::cubic_spline(t, p);
        REQUIRE(sp.success);
        for (const double tt : {4.0, 100.0}) {
            const auto st = sp.eval(tt);
            CHECK(st.position == doctest::Approx(2.0));
            CHECK(st.acceleration == 0.0);
            CHECK(st.jerk == 0.0);
        }
        const auto before = sp.eval(-1.0);
        CHECK(before.position == doctest::Approx(0.0));
        CHECK(before.acceleration == 0.0);
        CHECK(before.jerk == 0.0);
        CHECK(sp.eval(0.0).acceleration != 0.0); // the right limit at the start

        Trajectory traj{sp};
        for (int k = 0; k < 5000; ++k) {
            (void)traj.step(1e-3);
        }
        CHECK(traj.done());
        CHECK(traj.step(1e-3).acceleration == 0.0);
    }

    TEST_CASE_TEMPLATE("knots that start away from 0: eval is on their clock, and Trajectory's starts at the move", T, float, double) {
        const damp::array<T, 4> t{T(-1.5), T(0.25), T(2), T(3.1)};
        const damp::array<T, 4> p{T(1), T(4), T(2), T(7)};
        const T                 tol = T{64} * eps<T>();
        const auto              check = [&](const auto& sp) {
            REQUIRE(sp.success);
            CHECK(sp.start_time() == t[0]);
            for (size_t i = 0; i < 4; ++i) {
                CHECK(damp::abs(sp.eval(t[i]).position - p[i]) <= tol * T{7});
                CHECK(sp.knots[i] == t[i]);
            }
            Trajectory traj{sp};
            CHECK(damp::abs(traj.duration() - T(4.6)) <= tol * T{5});
            CHECK(damp::abs(traj.eval(T{0}).position - p[0]) <= tol * T{7}); // the move's start
            CHECK(damp::abs(traj.eval(T(1.75)).position - p[1]) <= tol * T{7});
            for (int k = 0; k < 4600 + 5; ++k) {
                (void)traj.step(T(1e-3));
            }
            CHECK(traj.done());
            CHECK(damp::abs(traj.step(T(1e-3)).position - p[3]) <= tol * T{7});
            CHECK(traj.step(T(1e-3)).acceleration == T{0}); // at rest past the end
        };
        check(design::cubic_spline(t, p));
        check(design::quintic_spline(t, p));
    }

    TEST_CASE("a failed spline holds its first waypoint and names the cause") {
        const damp::array<double, 3> t{0.0, 1.0, 1.0}; // repeated knot
        const damp::array<double, 3> p{5.0, 6.0, 7.0};
        const auto                   sp = design::cubic_spline(t, p);
        CHECK_FALSE(sp.success);
        CHECK(sp.status == design::DesignStatus::invalid_parameter);
        Trajectory traj{sp};
        CHECK(traj.step(1e-3).position == doctest::Approx(5.0));
        CHECK(sp.eval(0.5).position == doctest::Approx(5.0));
    }
}
