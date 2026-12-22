// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <initializer_list>
#include <vector>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/segment.hpp"
#include "damp/trajectory/polynomial.hpp"
#include "damp/trajectory/scurve.hpp"
#include "damp/trajectory/spline.hpp"
#include "damp/trajectory/trajectory_player.hpp"
#include "damp/trajectory/trajectory_types.hpp"
#include "damp/trajectory/trapezoidal.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "move_oracle_cases.hpp"
#include "nonfinite.hpp"
#include "segment_probe.hpp"

using namespace damp;
using namespace damp::trajectory;

namespace {

// Numerically verify a planned profile: sample eval(t) finely and check
// boundary conditions, position/velocity continuity, that the endpoint is
// reached, and that the kinematic limits are respected.
struct Report {
    double pos_err_start{0}, vel_err_start{0};
    double pos_err_end{0}, vel_err_end{0};
    double max_pos_jump{0}, max_vel_jump{0};
    double max_speed{0}, max_growing{0}, max_falling{0}; // the greatest |a| while the speed grows, and while it falls
    bool   monotonic_through{true};
};

template<typename Profile>
Report verify(const Profile& p) {
    using S = decltype(p.start_position); // scalar type of the profile (float/double), no value_type alias needed
    Report       r{};
    const double Tf = p.duration;
    const int    N = 4000;
    const double dt = (Tf > 0.0) ? Tf / N : 0.0;

    auto s0 = p.eval(static_cast<S>(0));
    r.pos_err_start = std::abs(s0.position - p.start_position);
    r.vel_err_start = std::abs(s0.velocity - p.start_velocity);

    auto sf = p.eval(static_cast<S>(Tf));
    r.pos_err_end = std::abs(sf.position - p.end_position);
    r.vel_err_end = std::abs(sf.velocity - p.end_velocity);

    double prev_p = s0.position;
    double prev_v = s0.velocity;
    for (int k = 1; k <= N; ++k) {
        const double t = k * dt;
        const auto   st = p.eval(static_cast<S>(t));
        const double pp = st.position;
        const double vv = st.velocity;
        const double aa = std::abs(st.acceleration);
        r.max_pos_jump = std::max(r.max_pos_jump, std::abs(pp - prev_p));
        r.max_vel_jump = std::max(r.max_vel_jump, std::abs(vv - prev_v));
        r.max_speed = std::max(r.max_speed, std::abs(vv));
        if (std::abs(vv) > 1e-6 * (std::abs(p.start_velocity) + std::abs(p.peak_velocity))) { // at 0 only rounding says which
            double& most = (vv * st.acceleration > 0.0) ? r.max_growing : r.max_falling;
            most = std::max(most, aa);
        }
        prev_p = pp;
        prev_v = vv;
    }
    return r;
}

// ScurveResult::eval as it was before the binary search: advance i from 0 while the next
// segment starts at or before t. The oracle the lookup must reproduce bit for bit.
template<typename T>
TrajectoryState<T> scurve_eval_by_linear_scan(const design::ScurveResult<T>& p, T t) {
    TrajectoryState<T> s{};
    if (t <= T{0} || p.count == 0) {
        s.position = p.start_position;
        s.velocity = p.start_velocity;
        return s;
    }
    if (t >= p.duration) {
        s.position = p.end_position;
        s.velocity = p.end_velocity;
        return s;
    }
    size_t i = 0;
    while (i + 1 < p.count && t >= p.segments[i + 1].start_time) {
        ++i;
    }
    const design::ScurveSegment<T>& seg = p.segments[i];
    const T                         tau = t - seg.start_time;
    s.position = seg.position + (seg.velocity * tau) + (static_cast<T>(0.5) * seg.acceleration * tau * tau) + (seg.jerk * tau * tau * tau / T{6});
    s.velocity = seg.velocity + (seg.acceleration * tau) + (static_cast<T>(0.5) * seg.jerk * tau * tau);
    s.acceleration = seg.acceleration + (seg.jerk * tau);
    s.jerk = seg.jerk;
    return s;
}

template<typename T>
void check_scurve_matches_linear_scan(const design::ScurveResult<T>& p) {
    REQUIRE(p.success);
    REQUIRE(p.count > 0);
    std::vector<T> starts{};
    for (size_t i = 0; i < p.count; ++i) {
        starts.push_back(p.segments[i].start_time);
    }
    for (const T t : damp::test::segment_probe_times(starts, p.duration)) {
        CAPTURE(t);
        const TrajectoryState<T> got = p.eval(t);
        const TrajectoryState<T> want = scurve_eval_by_linear_scan(p, t);
        CHECK(got.position == want.position);
        CHECK(got.velocity == want.velocity);
        CHECK(got.acceleration == want.acceleration);
        CHECK(got.jerk == want.jerk);
    }
}

/// Time of an S-shaped change of speed by dv under an acceleration and a jerk limit.
double speed_change_time(double dv, double accel, double jerk) {
    const double m = std::abs(dv);
    return (m * jerk <= accel * accel) ? 2.0 * std::sqrt(m / jerk) : (m / accel) + (accel / jerk);
}

/// The time of the fastest S-shaped ramp between two speeds, and the distance it covers.
struct SpeedRamp {
    double time{0.0};
    double distance{0.0};
};

/// One that passes through a stop is integrated over the speed: dt = dv/a and dx = v dt, with a the greatest acceleration
/// that the limits on each side of the stop and the jerk allow at that speed.
SpeedRamp fastest_ramp(double v0, double v1, const TrajectoryLimits<double>& lim) {
    if (v0 * v1 >= 0.0) {
        const double t = speed_change_time(v1 - v0, (std::abs(v1) > std::abs(v0)) ? lim.max_acceleration : lim.max_deceleration, lim.max_jerk);
        return {.time = t, .distance = 0.5 * (v0 + v1) * t};
    }
    const double sign = (v1 > v0) ? 1.0 : -1.0;
    const double before = std::abs(v0);
    const double after = std::abs(v1);
    const double lower = std::min(lim.max_acceleration, lim.max_deceleration);
    const auto   greatest = [&](double v) {
        const double jerk_bound = 2.0 * lim.max_jerk * std::min({v + before, after - v, std::abs(v) + (0.5 * lower * lower / lim.max_jerk)});
        return std::min((v < 0.0) ? lim.max_deceleration : lim.max_acceleration, std::sqrt(jerk_bound));
    };
    SpeedRamp r{};
    const int n = 200;
    for (int i = 0; i < n; ++i) { // from each end to the stop, |v| = the end's·(1 − u²), which takes out the square root at that end
        const double u = (i + 0.5) / n;
        for (const double end : {-before, after}) {
            const double v = end * (1.0 - (u * u));
            const double dt = 2.0 * std::abs(end) * u / (greatest(v) * n);
            r.time += dt;
            r.distance += sign * v * dt;
        }
    }
    return r;
}

/// The least time, in steps, of a search over every move on a lattice: the speed is in steps of m, and the acceleration of
/// n, and `moves(m, n, visit)` gives each state that one step may go to, with the distance it covers. Every path is a move
/// inside the limits, so no least-time move takes longer.
struct LatticeState {
    int m{0};
    int n{0};
};

double fewest_steps(double h, LatticeState start, LatticeState end, int speeds, int accels, auto moves) {
    constexpr double    none = 1e300;
    const int           width = (2 * accels) + 1;
    const auto          at = [&](int m, int n) { return static_cast<size_t>(((m + speeds) * width) + n + accels); };
    const size_t        states = static_cast<size_t>(((2 * speeds) + 1) * width);
    std::vector<double> most(states, -none); // the greatest and the least distance to each state
    std::vector<double> least(states, none);
    most[at(start.m, start.n)] = 0.0;
    least[at(start.m, start.n)] = 0.0;
    for (int step = 0; step < 3000; ++step) {
        if (least[at(end.m, end.n)] <= h && h <= most[at(end.m, end.n)]) {
            return step;
        }
        std::vector<double> next_most(states, -none);
        std::vector<double> next_least(states, none);
        for (int m = -speeds; m <= speeds; ++m) {
            for (int n = -accels; n <= accels; ++n) {
                const size_t from = at(m, n);
                if (most[from] <= -none) {
                    continue;
                }
                moves(m, n, [&](int to_m, int to_n, double dx) {
                    const size_t to = at(to_m, to_n);
                    next_most[to] = std::max(next_most[to], most[from] + dx);
                    next_least[to] = std::min(next_least[to], least[from] + dx);
                });
            }
        }
        most.swap(next_most);
        least.swap(next_least);
    }
    return none;
}

/// The limits, the landing, and the joins of a planned move, on a fine sampling and on both sides of each phase's start.
template<typename T>
void check_least_time_profile(const auto& p, const TrajectoryLimits<T>& limits) {
    constexpr bool kJerkLimited = damp::is_same_v<damp::remove_cvref_t<decltype(p)>, design::ScurveResult<T>>;
    const auto     lim = limits.template as<double>();
    const double   tol = damp::is_same_v<T, float> ? 1e-3 : 1e-8;
    const double   v0 = std::abs(static_cast<double>(p.start_velocity));
    const double   speed = v0 + lim.max_velocity;
    const double   least = std::min(lim.max_acceleration, lim.max_deceleration);
    const double   most = std::max(lim.max_acceleration, lim.max_deceleration);
    const double   near_stop = tol * speed;
    const double   a_near_stop = kJerkLimited ? least + std::sqrt(2.0 * lim.max_jerk * near_stop) : most;
    const double   length = std::abs(static_cast<double>(p.end_position - p.start_position)) + (speed * static_cast<double>(p.duration));
    const auto     within = [&](const TrajectoryState<T>& s) {
        const double v = s.velocity;
        const double a = s.acceleration;
        const double limit = (std::abs(v) <= near_stop) ? a_near_stop : ((v * a > 0.0) ? lim.max_acceleration : lim.max_deceleration);
        CHECK(std::abs(a) <= limit * (1.0 + tol));
        CHECK(std::abs(v) <= std::max(lim.max_velocity, v0) * (1.0 + tol));
        CHECK((std::abs(v) <= lim.max_velocity * (1.0 + tol) || v * a <= tol * most * speed)); // past it only to brake
        CHECK(std::abs(static_cast<double>(s.jerk)) <= lim.max_jerk * (1.0 + tol));
    };
    for (int k = 0; k <= 300; ++k) {
        within(p.eval(p.duration * T(k) / T(300)));
    }
    for (size_t i = 0; i <= p.count; ++i) {
        const T    t = (i < p.count) ? p.segments[i].start_time : p.duration;
        const auto before = p.eval(t * (T{1} - (T{2} * damp::numeric_limits<T>::epsilon())));
        const auto after = p.eval(t);
        within(before);
        within(after);
        CHECK(static_cast<double>(damp::abs(after.position - before.position)) <= tol * length);
        CHECK(static_cast<double>(damp::abs(after.velocity - before.velocity)) <= tol * (speed + (most * static_cast<double>(p.duration))));
        if (kJerkLimited && i > 0) {
            CHECK(static_cast<double>(damp::abs(after.acceleration - before.acceleration)) <= tol * (most + (lim.max_jerk * static_cast<double>(p.duration))));
        }
    }
    CHECK(p.eval(p.duration).position == p.end_position);
    CHECK(p.eval(p.duration).velocity == p.end_velocity);
}

/// The S-curve lattice's axis, whose step of time and jerk are 1: the speed is m/2, and the acceleration n.
struct JerkLattice {
    int up{1};
    int down{1};
    int vmax{1};

    /// Twice the speed at which the jerk brings the acceleration to 0.
    static int settled(int m, int n) { return m + (n * std::abs(n)); }

    bool over_acceleration(int m, int n) const {
        const int both = std::min(up, down);
        const int limit = (m == 0) ? both : (((m > 0) == (n > 0)) ? up : down);
        return n != 0 && (std::abs(n) > limit || (m * n < 0 && n * n > (both * both) + std::abs(m)));
    }

    /// Whether an axis can come to the state and leave it inside the limits.
    bool holds(int m, int n) const {
        const int both = std::min(up, down);
        return std::abs(m) + (n * n) <= 2 * vmax && n * n <= (both * both) + std::abs(m) && !over_acceleration(m, n);
    }

    /// One step. From a state outside the limits the axis has one choice: the acceleration back under its limit, or the
    /// hardest braking, until the jerk can end it at max_velocity.
    void moves(int m, int n, auto visit) const {
        int forced = 2;
        if (over_acceleration(m, n) && std::abs(n) > ((m == 0) ? up : 0)) {
            forced = (n > 0) ? -1 : 1;
        } else if (const int s = settled(m, n); std::abs(s) > 2 * vmax) {
            const int brake = (s > 0) ? -1 : 1;
            for (const int j : {-brake, 0, brake}) {
                const int to_m = m + (2 * n) + j;
                const int to_n = n + j;
                if ((to_n * brake <= 0 || !over_acceleration(to_m, to_n)) && brake * settled(to_m, to_n) <= 2 * vmax) {
                    forced = j;
                }
            }
        }
        for (int j = -1; j <= 1; ++j) {
            const int  to_n = n + j;
            const int  to_m = m + (2 * n) + j;
            const bool turns = m * to_m < 0;
            const bool free = !over_acceleration(to_m, to_n) && std::abs(settled(to_m, to_n)) <= 2 * vmax
                           && (!turns || std::max(std::abs(n), std::abs(to_n)) <= std::min(up, down));
            if ((forced == 2) ? free : (j == forced)) {
                visit(to_m, to_n, (0.5 * (m + n)) + (j / 6.0));
            }
        }
    }
};

/// The ends, the joins, and the limits of a move between accelerating ends. A start outside a limit has until it is first
/// inside to come under it, at the jerk limit.
template<typename T>
void check_state_to_state(const design::ScurveResult<T>& p, const TrajectoryBoundary<T>& start, const TrajectoryBoundary<T>& end, const TrajectoryLimits<T>& limits) {
    const auto   lim = limits.template as<double>();
    const double tol = damp::is_same_v<T, float> ? 2e-3 : 1e-7;
    const double J = lim.max_jerk;
    const double least = std::min(lim.max_acceleration, lim.max_deceleration);
    const double most = std::max(lim.max_acceleration, lim.max_deceleration);
    const auto   settled = [&](double v, double a) { return v + (a * std::abs(a) / (2.0 * J)); };
    const double v0 = start.velocity;
    const double a0 = start.acceleration;
    const double speed = std::max({lim.max_velocity, std::abs(v0), std::abs(settled(v0, a0))});
    const double length = std::abs(static_cast<double>(end.position - start.position)) + (speed * static_cast<double>(p.duration));

    const auto near = [&](const TrajectoryState<T>& s, const auto& want) {
        CHECK(std::abs(static_cast<double>(s.position - want.position)) <= tol * length);
        CHECK(std::abs(static_cast<double>(s.velocity - want.velocity)) <= tol * speed);
        CHECK(std::abs(static_cast<double>(s.acceleration - want.acceleration)) <= tol * (most + std::abs(a0)));
    };
    TrajectoryState<T> at{.position = start.position, .velocity = start.velocity, .acceleration = start.acceleration};
    for (size_t i = 0; i < p.count; ++i) {
        near(p.segments[i].state(T(0)), at);
        at = p.segments[i].state(p.segments[i].duration);
    }
    near(at, end);
    for (const T t : {T(0), p.duration}) {
        const TrajectoryState<T>     s = p.eval(t);
        const TrajectoryBoundary<T>& want = (t > T(0)) ? end : start;
        CHECK(s.position == want.position);
        CHECK(s.velocity == want.velocity);
        CHECK(s.acceleration == want.acceleration);
    }

    bool accel_inside = false;
    bool speed_inside = false;
    for (int k = 0; k <= 400; ++k) {
        const auto   s = p.eval(p.duration * T(k) / T(400));
        const double v = s.velocity;
        const double a = s.acceleration;
        const bool   stops = std::abs(v) <= tol * speed; // where only rounding says which limit holds
        const double limit = stops ? least + std::sqrt(2.0 * J * tol * speed) : ((v * a > 0.0) ? lim.max_acceleration : lim.max_deceleration);
        const bool   under = std::abs(a) <= limit * (1.0 + tol);
        const bool   can_stop = v * a >= 0.0 || a * a <= ((least * least) + (2.0 * J * std::abs(v))) * (1.0 + tol);
        CHECK(std::abs(static_cast<double>(s.jerk)) <= J * (1.0 + tol));
        CHECK(std::abs(v) <= speed * (1.0 + tol));
        CHECK((under || !accel_inside));
        CHECK((under || stops || k == 0 || a * static_cast<double>(s.jerk) < 0.0)); // on its way back
        CHECK((std::abs(v) <= lim.max_velocity * (1.0 + tol) || !speed_inside));
        accel_inside = accel_inside || (under && can_stop && !stops);
        speed_inside = speed_inside || (std::abs(v) <= lim.max_velocity && std::abs(settled(v, a)) <= lim.max_velocity * (1.0 + tol));
    }
}

/// The fastest of a dense scan of double-S moves: ramp to a peak speed, hold it as long as the distance asks, ramp to
/// the end speed. `forward` says whether one of them that covers the distance never moves backward.
struct ScannedMove {
    double duration{1e300};
    bool   forward{false};
};

ScannedMove scan_double_s(double h, double v0, double v1, const TrajectoryLimits<double>& lim) {
    const auto          ramps = [&](double peak) { return fastest_ramp(v0, peak, lim).time + fastest_ramp(peak, v1, lim).time; };
    const auto          left = [&](double peak) { return h - fastest_ramp(v0, peak, lim).distance - fastest_ramp(peak, v1, lim).distance; }; // the distance the two ramps leave
    const double        vmax = lim.max_velocity;
    std::vector<double> peaks{};
    for (int i = 0; i <= 200; ++i) {
        peaks.push_back(vmax * ((i / 100.0) - 1.0));
    }
    for (const double center : {v0, v1, 0.0}) { // the distance turns at the end speeds
        for (int e = 0; e < 36; ++e) {
            for (const double side : {-1.0, 1.0}) {
                peaks.push_back(center + (side * vmax * std::pow(10.0, -e / 4.0)));
            }
        }
        peaks.push_back(center);
    }
    std::erase_if(peaks, [vmax](double v) { return std::abs(v) > vmax; });
    std::sort(peaks.begin(), peaks.end());

    ScannedMove best{};
    const auto  take = [&](double peak, double duration) {
        best.duration = std::min(best.duration, duration);
        best.forward = best.forward || std::min({peak, v0, v1}) >= 0.0;
    };
    for (size_t i = 0; i < peaks.size(); ++i) {
        const double peak = peaks[i];
        if (std::abs(peak) > 1e-9 * vmax && left(peak) / peak >= 0.0) {
            take(peak, ramps(peak) + (left(peak) / peak));
        }
        if (i > 0 && (left(peaks[i - 1]) > 0.0) != (left(peak) > 0.0)) {
            double     a = peaks[i - 1];
            double     b = peak;
            const bool sign = left(a) > 0.0;
            for (int it = 0; it < 60; ++it) {
                const double mid = 0.5 * (a + b);
                ((left(mid) > 0.0) == sign ? a : b) = mid;
            }
            take(a, ramps(a));
        }
    }
    return best;
}

} // namespace

TEST_SUITE("trajectory") {
    using Limits = TrajectoryLimits<double>;

    TEST_CASE("rest-to-rest symmetric long move: trapezoid reaches cruise") {
        const Limits lim{2.0, 5.0, 5.0};
        const auto   p = design::trapezoidal(0.0, 10.0, lim);
        REQUIRE(p.success);
        CHECK(p.cruise_time > 0.0);                     // long move has a cruise phase
        CHECK(p.peak_velocity == doctest::Approx(2.0)); // reaches Vmax
        const auto r = verify(p);
        CHECK(r.pos_err_start < 1e-9);
        CHECK(r.pos_err_end < 1e-6);
        CHECK(r.vel_err_end < 1e-6);
        CHECK(r.max_speed <= 2.0 + 1e-6);
        CHECK(r.max_growing <= 5.0 + 1e-6);
    }

    TEST_CASE("rest-to-rest short move: triangle never reaches Vmax") {
        const Limits lim{100.0, 5.0, 5.0}; // Vmax huge -> no cruise
        const auto   p = design::trapezoidal(0.0, 1.0, lim);
        REQUIRE(p.success);
        CHECK(p.cruise_time == doctest::Approx(0.0));
        CHECK(std::abs(p.peak_velocity) < 100.0);
        const auto r = verify(p);
        CHECK(r.pos_err_end < 1e-6);
        CHECK(r.vel_err_end < 1e-6);
        // symmetric: Ta == Td
        CHECK(p.accel_time == doctest::Approx(p.decel_time));
    }

    TEST_CASE("asymmetric limits: gentle accel, hard decel") {
        const Limits lim{2.0, 1.0, 8.0}; // Amax=1, Dmax=8
        const auto   p = design::trapezoidal(0.0, 10.0, lim);
        REQUIRE(p.success);
        CHECK(p.accel_time > p.decel_time); // slow accel takes longer than fast decel
        CHECK(p.segments[0].acceleration == doctest::Approx(1.0));
        CHECK(p.segments[p.count - 1].acceleration == doctest::Approx(-8.0));
        const auto r = verify(p);
        CHECK(r.pos_err_end < 1e-6);
        CHECK(r.vel_err_end < 1e-6);
        CHECK(r.max_growing <= 1.0 + 1e-6);
        CHECK(r.max_falling <= 8.0 + 1e-6);
        CHECK(r.max_speed <= 2.0 + 1e-6);
    }

    TEST_CASE("negative direction move") {
        const Limits lim{2.0, 5.0, 5.0};
        const auto   p = design::trapezoidal(5.0, -5.0, lim);
        REQUIRE(p.success);
        CHECK(p.peak_velocity < 0.0);
        const auto r = verify(p);
        CHECK(r.pos_err_end < 1e-6);
        CHECK(r.vel_err_end < 1e-6);
        CHECK(r.max_speed <= 2.0 + 1e-6);
    }

    TEST_CASE("arbitrary nonzero final velocity") {
        const Limits lim{5.0, 4.0, 4.0};
        const auto   p = design::trapezoidal({0.0, 0.0}, {8.0, 3.0}, lim);
        REQUIRE(p.success);
        const auto r = verify(p);
        CHECK(r.pos_err_start < 1e-9);
        CHECK(r.vel_err_start < 1e-9);
        CHECK(r.pos_err_end < 1e-6);
        CHECK(r.vel_err_end < 1e-6); // ends at Vf = 3, not 0
        CHECK(r.max_speed <= 5.0 + 1e-6);
    }

    TEST_CASE("nonzero initial velocity, both ends moving") {
        const Limits lim{6.0, 3.0, 5.0};
        const auto   p = design::trapezoidal({-2.0, 1.5}, {9.0, -1.0}, lim);
        REQUIRE(p.success);
        const auto r = verify(p);
        CHECK(r.pos_err_start < 1e-9);
        CHECK(r.vel_err_start < 1e-9);
        CHECK(r.pos_err_end < 1e-6);
        CHECK(r.vel_err_end < 1e-6);
        CHECK(r.max_speed <= 6.0 + 1e-6);
    }

    TEST_CASE("handbrake: initial speed exceeds Vmax toward target") {
        const Limits lim{2.0, 5.0, 5.0};
        const auto   p = design::trapezoidal({0.0, 4.0}, {10.0, 0.0}, lim); // Vi=4 > Vmax=2
        REQUIRE(p.success);
        const auto r = verify(p);
        CHECK(r.pos_err_end < 1e-6);
        CHECK(r.vel_err_end < 1e-6);
        // it must brake from 4 down to the cruise speed: first phase decelerates
        CHECK(p.segments[0].acceleration < 0.0);
    }

    TEST_CASE("invalid limits and out-of-range Vf report failure") {
        CHECK_FALSE(design::trapezoidal(0.0, 10.0, Limits{0.0, 5.0, 5.0}).success);
        CHECK_FALSE(design::trapezoidal(0.0, 10.0, Limits{2.0, -1.0, 5.0}).success);
        CHECK_FALSE(design::trapezoidal({0.0, 0.0}, {1.0, 99.0}, Limits{2.0, 5.0, 5.0}).success);
    }

    TEST_CASE("non-finite inputs are refused under -ffast-math") {
        const double nan = damp::test::runtime_nan<double>();
        const double inf = damp::test::runtime_inf<double>();
        const Limits lim{2.0, 5.0, 5.0, 30.0};

        // Trapezoidal
        CHECK_FALSE(design::trapezoidal({nan, 0.0}, {1.0, 0.0}, lim).success);
        CHECK_FALSE(design::trapezoidal({0.0, nan}, {1.0, 0.0}, lim).success);
        CHECK_FALSE(design::trapezoidal({0.0, 0.0}, {inf, 0.0}, lim).success);
        CHECK_FALSE(design::trapezoidal({0.0, 0.0}, {1.0, nan}, lim).success);
        CHECK_FALSE(design::trapezoidal(0.0, 1.0, Limits{nan, 5.0, 5.0}).success);
        CHECK_FALSE(design::trapezoidal(0.0, 1.0, Limits{2.0, inf, 5.0}).success);

        // S-curve
        CHECK_FALSE(design::scurve({nan, 0.0}, {1.0, 0.0}, lim).success);
        CHECK_FALSE(design::scurve({0.0, inf}, {1.0, 0.0}, lim).success);
        CHECK_FALSE(design::scurve({0.0, 0.0}, {1.0, nan}, lim).success);
        CHECK_FALSE(design::scurve(0.0, 1.0, Limits{2.0, 5.0, 5.0, nan}).success);
        CHECK_FALSE(design::scurve(0.0, 1.0, Limits{2.0, 5.0, 5.0, inf}).success);

        // Polynomial
        CHECK_FALSE(design::min_jerk(0.0, 1.0, nan).success);
        CHECK_FALSE(design::min_jerk(0.0, 1.0, inf).success);
        CHECK_FALSE(design::min_jerk(nan, 1.0, 1.0).success);
        CHECK_FALSE(design::min_jerk(0.0, inf, 1.0).success);

        // Runtime clock ignores NaN and ±Inf dt
        Trajectory traj{design::trapezoidal(0.0, 10.0, lim)};
        (void)traj.step(nan);
        (void)traj.step(inf);
        (void)traj.step(-inf);
        CHECK(traj.time() == 0.0);

        damp::array<Trajectory<design::TrapezoidalResult<double>>, 2> axes{
            Trajectory{design::trapezoidal(0.0, 2.0, lim)},
            Trajectory{design::trapezoidal(0.0, 6.0, lim)},
        };
        TrajectoryBank<2, Trajectory<design::TrapezoidalResult<double>>> bank{axes};
        (void)bank.step(nan);
        (void)bank.step(inf);
        (void)bank.step(-inf);
        CHECK(bank.time() == 0.0);
    }

    // Random moves over many decades of length unit: each plan succeeds, starts and ends where asked, and
    // moves continuously, whatever the unit (an absolute tolerance turned a float move of 1e-6 into a step).
    template<typename T>
    void check_random_moves(auto plan) {
        uint32_t   rng = 12345u;
        const auto uniform = [&rng] {
            rng = (rng * 1664525u) + 1013904223u;
            return static_cast<T>(rng >> 8) / static_cast<T>(1u << 24);
        };
        for (int trial = 0; trial < 4000; ++trial) {
            const T                   unit = damp::pow(T{10}, (T{12} * uniform()) - T{8}); // 1e-8 … 1e4
            const TrajectoryLimits<T> lim{unit * (T{0.5} + uniform()), unit * (T{1} + (T{5} * uniform())), unit * (T{1} + (T{5} * uniform())), unit * (T{10} + (T{50} * uniform()))};
            const bool                at_rest = (trial % 3) == 0;
            const bool                at_vmax = (trial % 7) == 0;
            const T                   x0 = unit * (uniform() - T{0.5});
            const T                   v0 = at_rest ? T{0} : (at_vmax ? lim.max_velocity : (unit * ((T{4} * uniform()) - T{2})));
            const T                   v1 = at_rest ? T{0} : (at_vmax ? lim.max_velocity : (lim.max_velocity * ((T{2} * uniform()) - T{1})));
            const T                   braking = ((v1 * v1) - (v0 * v0)) / (T{-2} * lim.max_deceleration); // one ramp alone covers it
            const T                   x1 = x0 + (((trial % 5) == 0) ? braking : (unit * T{3} * (uniform() - T{0.5}) * damp::pow(T{10}, T{-3} * uniform())));
            CAPTURE(trial);
            CAPTURE(unit);
            const auto p = plan(TrajectoryBoundary<T>{x0, v0}, TrajectoryBoundary<T>{x1, v1}, lim);
            REQUIRE(p.success);
            CHECK(p.eval(p.duration).position == x1);
            const T   speed = damp::abs(v0) + lim.max_velocity;
            const int steps = 200;
            const T   dt = p.duration / static_cast<T>(steps);
            T         gap{0};
            T         prev = p.eval(T{0}).position;
            for (int i = 1; i <= steps; ++i) {
                const T x = p.eval(dt * static_cast<T>(i)).position;
                gap = damp::max(gap, damp::abs(x - prev) - (speed * dt));
                prev = x;
            }
            CHECK(gap <= static_cast<T>(damp::is_same_v<T, float> ? 1e-3 : 1e-7) * (damp::abs(x0) + damp::abs(x1) + (speed * p.duration) + (speed * speed / lim.max_deceleration)));
        }
    }

    TEST_CASE("random trapezoidal and S-curve moves in any unit, float and double") {
        const auto trap = [](const auto& start, const auto& end, const auto& lim) { return design::trapezoidal(start, end, lim); };
        const auto curve = [](const auto& start, const auto& end, const auto& lim) { return design::scurve(start, end, lim); };
        check_random_moves<double>(trap);
        check_random_moves<float>(trap);
        check_random_moves<double>(curve);
        check_random_moves<float>(curve);
    }

    TEST_CASE("a float move far below 1 length unit is planned, not stepped") {
        const TrajectoryLimits<float> lim{1e-6f, 1e-5f, 1e-5f, 1e-4f};
        const auto                    trap = design::trapezoidal(0.0f, 1e-6f, lim);
        const auto                    curve = design::scurve(0.0f, 1e-6f, lim);
        REQUIRE(trap.success);
        REQUIRE(curve.success);
        CHECK(trap.duration == doctest::Approx(1.1f));
        CHECK(curve.duration > trap.duration);
        CHECK(curve.eval(0.5f * curve.duration).position == doctest::Approx(0.5e-6).epsilon(1e-3));
    }

    TEST_CASE("a failed design holds the start state and is refused mid-move") {
        const Limits lim{2.0, 5.0, 5.0, 30.0};
        const auto   bad = design::trapezoidal(1.0, 4.0, Limits{0.0, 5.0, 5.0});
        REQUIRE_FALSE(bad.success);
        CHECK(bad.eval(1.0).position == 1.0); // not the target
        CHECK(design::scurve(1.0, 4.0, Limits{0.0, 5.0, 5.0}).eval(1.0).position == 1.0);

        Trajectory traj{design::trapezoidal(0.0, 10.0, lim)};
        (void)traj.step(0.5);
        CHECK_FALSE(traj.set_profile(bad));
        CHECK(traj.valid());
        CHECK(traj.time() == 0.5);

        TrajectoryBank bank{damp::array{traj, Trajectory{design::trapezoidal(0.0, 2.0, lim)}}};
        (void)bank.step(0.5);
        CHECK_FALSE(bank.set_axis(0, Trajectory{bad}));
        CHECK_FALSE(bank.set_axis(2, traj));
        CHECK_FALSE(bank.set_axes(damp::array{traj, Trajectory{bad}}));
        CHECK(bank.valid());
        CHECK(bank.time() == 0.5);
    }

    TEST_CASE("every axis of a bank is at rest at its end, whatever its scale rounds to") {
        // t·k at the end may round below the axis's own duration, where it still decelerates.
        const TrajectoryLimits<float> lim{2.0f, 5.0f, 5.0f};
        for (int i = 1; i < 200; ++i) {
            TrajectoryBank bank{damp::array{Trajectory{design::trapezoidal(0.0f, 0.037f * static_cast<float>(i), lim)}, Trajectory{design::trapezoidal(0.0f, 8.3f, lim)}}};
            while (!bank.done()) {
                (void)bank.step(0.1f);
            }
            const auto s = bank.step(0.1f);
            CAPTURE(i);
            CHECK(s[0].acceleration == 0.0f);
            CHECK(s[1].acceleration == 0.0f);
        }
    }

    TEST_CASE("a trapezoid's acceleration at its start is its first phase's, and 0 before it") {
        const Limits lim{2.0, 5.0, 4.0};
        const auto   up = design::trapezoidal(0.0, 10.0, lim);
        REQUIRE(up.success);
        CHECK(up.eval(0.0).acceleration == 5.0);
        CHECK(up.eval(-0.1).acceleration == 0.0);
        CHECK(up.eval(-0.1).position == 0.0);
        const auto brake = design::trapezoidal({0.0, 2.0}, {0.5, 0.0}, lim); // 2²/(2·4) = 0.5: one braking ramp
        REQUIRE(brake.success);
        REQUIRE(brake.count == 1);
        CHECK(brake.eval(0.0).acceleration == -4.0);
        CHECK(brake.eval(-0.1).acceleration == 0.0);
    }

    TEST_CASE("an S-curve in units where the squared acceleration overflows float keeps its limits") {
        const TrajectoryLimits<float> lim{.max_velocity = 1e16f, .max_acceleration = 1e20f, .max_deceleration = 1e20f, .max_jerk = 1e25f};
        const auto                    p = design::scurve(0.0f, 1e13f, lim);
        REQUIRE(p.success);
        float worst = 0.0f;
        for (int i = 0; i <= 200; ++i) {
            worst = damp::max(worst, damp::abs(p.eval(p.duration * static_cast<float>(i) / 200.0f).acceleration));
        }
        CHECK(worst <= 1.0001e20f);
    }

    TEST_CASE("an end with a derivative the profile has no condition for is refused, not dropped") {
        const TrajectoryLimits<double> lim{2.0, 5.0, 5.0, 30.0};
        using enum design::DesignStatus;
        CHECK(design::trapezoidal({.position = 0.0, .velocity = 1.0}, {.position = 1.0}, lim).status == ok);
        CHECK(design::trapezoidal({.position = 0.0, .acceleration = 1.0}, {.position = 1.0}, lim).status == invalid_parameter);
        CHECK(design::scurve({.position = 0.0}, {.position = 1.0, .acceleration = 1.0}, lim).status == ok);
        CHECK(design::scurve({.position = 0.0}, {.position = 1.0, .jerk = 1.0}, lim).status == invalid_parameter);
        CHECK(design::scurve({.position = 0.0, .jerk = 1.0}, {.position = 1.0}, lim).status == invalid_parameter);
        const auto cubic = design::poly_trajectory<3>(TrajectoryBoundary<double>{.position = 2.0, .acceleration = 1.0}, TrajectoryBoundary<double>{.position = 1.0}, 1.0);
        CHECK(cubic.status == invalid_parameter);
        CHECK(cubic.eval(0.5).position == 2.0);
        const damp::array<double, 3> t{0.0, 1.0, 2.0};
        const damp::array<double, 3> p{0.0, 1.0, 3.0};
        CHECK(design::cubic_spline(t, p, {.velocity = 1.0}, {.velocity = 2.0}).status == ok);
        CHECK(design::cubic_spline(t, p, {.acceleration = 1.0}).status == invalid_parameter);
        CHECK(design::quintic_spline(t, p, {.acceleration = 1.0}).status == ok);
        CHECK(design::quintic_spline(t, p, {}, {.position = 3.0}).status == invalid_parameter); // the waypoint's
    }

    TEST_CASE("trivial move: already at target") {
        const Limits lim{2.0, 5.0, 5.0};
        const auto   p = design::trapezoidal(3.0, 3.0, lim);
        REQUIRE(p.success);
        CHECK(p.duration == doctest::Approx(0.0));
        CHECK(p.eval(0.0).position == doctest::Approx(3.0));
    }

    TEST_CASE("runtime step() walks the profile and reports done") {
        const Limits lim{2.0, 5.0, 5.0};
        const auto   p = design::trapezoidal(0.0, 10.0, lim).as<float>();
        Trajectory   traj(p);
        static_assert(damp::is_same_v<decltype(traj), Trajectory<design::TrapezoidalResult<float>>>);
        REQUIRE(traj.valid());
        CHECK(traj.profile().peak_velocity == doctest::Approx(2.0f)); // long move cruises at Vmax
        CHECK_FALSE(traj.done());
        const float dt = 1.0e-3f;
        for (int k = 0; k < 10000 && !traj.done(); ++k) {
            traj.step(dt);
        }
        CHECK(traj.done());
        CHECK(traj.eval(traj.duration()).position == doctest::Approx(10.0f).epsilon(0.001));
    }

    TEST_CASE("fuzz: random plans satisfy BCs, continuity, and limits") {
        // Simple LCG for reproducibility (no <random> dependence on platform).
        uint64_t seed = 0x1234567ull;
        auto     rnd = [&seed](double lo, double hi) {
            seed = (seed * 6364136223846793005ull) + 1442695040888963407ull;
            const double u = static_cast<double>(seed >> 11) / static_cast<double>(1ull << 53);
            return lo + ((hi - lo) * u);
        };
        for (int i = 0; i < 500; ++i) {
            const double Vmax = rnd(0.5, 10.0);
            const double Amax = rnd(0.5, 10.0);
            const double Dmax = rnd(0.5, 10.0);
            const Limits lim{Vmax, Amax, Dmax};
            const double Xi = rnd(-20.0, 20.0);
            const double Xf = rnd(-20.0, 20.0);
            const double Vi = rnd(-2.0 * Vmax, 2.0 * Vmax); // over-speed starts too
            const double Vf = rnd(-Vmax, Vmax);
            const auto   p = design::trapezoidal({Xi, Vi}, {Xf, Vf}, lim);
            REQUIRE_MESSAGE(p.success, "i=" << i);
            const auto   r = verify(p);
            const double pos_tol = 1e-4 * (1.0 + std::abs(Xf - Xi));
            const double vel_tol = 1e-4 * (1.0 + Vmax);
            CHECK_MESSAGE(r.pos_err_start < 1e-7, "i=" << i);
            CHECK_MESSAGE(r.vel_err_start < 1e-7, "i=" << i);
            CHECK_MESSAGE(r.pos_err_end < pos_tol, "i=" << i);
            CHECK_MESSAGE(r.vel_err_end < vel_tol, "i=" << i);
            // continuity: per-step jumps stay small relative to the profile scale
            CHECK_MESSAGE(r.max_vel_jump < ((Amax + Dmax) * (p.duration / 4000.0)) + 1e-6, "i=" << i);
            CHECK_MESSAGE(r.max_pos_jump < (std::max(Vmax, std::abs(Vi)) * (p.duration / 4000.0)) + 1e-6, "i=" << i);
            CHECK_MESSAGE(r.max_speed <= std::max(Vmax, std::abs(Vi)) + 1e-4, "i=" << i);
            CHECK_MESSAGE(r.max_growing <= Amax + 1e-4, "i=" << i);
            CHECK_MESSAGE(r.max_falling <= Dmax + 1e-4, "i=" << i);
        }
    }

    TEST_CASE("short move between moving ends covers exactly Xf - Xi") {
        const Limits lim{1.0, 1.0, 1.0};
        for (const auto& c : {damp::array<double, 4>{0.0, 0.5, 0.1, 0.0}, damp::array<double, 4>{0.0, -0.8, -0.2, 0.0}}) {
            const auto p = design::trapezoidal({c[0], c[1]}, {c[2], c[3]}, lim);
            REQUIRE(p.success);
            double dist = 0.0;
            for (size_t i = 0; i < p.count; ++i) {
                const auto& phase = p.segments[i];
                dist += (phase.velocity * phase.duration) + (0.5 * phase.acceleration * phase.duration * phase.duration);
            }
            CHECK(dist == doctest::Approx(c[2] - c[0]).epsilon(1e-9));
            const auto r = verify(p);
            CHECK(r.max_pos_jump < 1e-3);
        }
        CHECK(design::trapezoidal({0.0, 0.0}, {1.0, 2.0}, lim).status == design::DesignStatus::invalid_parameter); // |Vf| > Vmax
    }

    // ---- Polynomial families (fixed-time, derivative-optimal) ----------------

    TEST_CASE("min-jerk quintic matches the Flash-Hogan closed form") {
        const double p0 = 2.0, pf = 9.0, T = 3.0;
        const auto   p = design::min_jerk(p0, pf, T);
        REQUIRE(p.success);
        // Boundary conditions: rest-to-rest.
        CHECK(p.eval(0.0).position == doctest::Approx(p0));
        CHECK(p.eval(0.0).velocity == doctest::Approx(0.0));
        CHECK(p.eval(0.0).acceleration == doctest::Approx(0.0));
        CHECK(p.eval(T).position == doctest::Approx(pf));
        CHECK(p.eval(T).velocity == doctest::Approx(0.0));
        CHECK(p.eval(T).acceleration == doctest::Approx(0.0));
        // Closed form: p0 + (pf-p0)(10τ³ - 15τ⁴ + 6τ⁵), τ = t/T.
        for (int k = 0; k <= 20; ++k) {
            const double t = T * k / 20.0;
            const double tau = t / T;
            const double ref = p0 + ((pf - p0) * ((10 * tau * tau * tau) - (15 * tau * tau * tau * tau) + (6 * tau * tau * tau * tau * tau)));
            CHECK(p.eval(t).position == doctest::Approx(ref).epsilon(1e-9));
        }
    }

    TEST_CASE("min-accel cubic matches the closed form and has zero end velocities") {
        const double p0 = -1.0, pf = 4.0, T = 2.0;
        const auto   p = design::min_accel(p0, pf, T);
        REQUIRE(p.success);
        CHECK(p.eval(0.0).velocity == doctest::Approx(0.0));
        CHECK(p.eval(T).velocity == doctest::Approx(0.0));
        CHECK(p.eval(T).position == doctest::Approx(pf));
        for (int k = 0; k <= 20; ++k) {
            const double t = T * k / 20.0;
            const double tau = t / T;
            const double ref = p0 + ((pf - p0) * ((3 * tau * tau) - (2 * tau * tau * tau)));
            CHECK(p.eval(t).position == doctest::Approx(ref).epsilon(1e-9));
        }
    }

    TEST_CASE("min-snap septic zeroes velocity, acceleration and jerk at both ends") {
        const double p0 = 0.0, pf = 5.0, T = 4.0;
        const auto   p = design::min_snap(p0, pf, T);
        REQUIRE(p.success);
        for (double t : {0.0, T}) {
            CHECK(p.eval(t).velocity == doctest::Approx(0.0).epsilon(1e-9));
            CHECK(p.eval(t).acceleration == doctest::Approx(0.0).epsilon(1e-9));
            CHECK(p.eval(t).jerk == doctest::Approx(0.0).epsilon(1e-9));
        }
        CHECK(p.eval(0.0).position == doctest::Approx(p0));
        CHECK(p.eval(T).position == doctest::Approx(pf));
    }

    TEST_CASE("eval_jet agrees with eval on p…j and extends to snap") {
        const auto p = design::min_jerk(0.0, 1.0, 1.0);
        REQUIRE(p.success);
        const auto s = p.eval(0.3);
        const auto j = p.eval_jet<4>(0.3);
        CHECK(j.position() == doctest::Approx(s.position).epsilon(1e-12));
        CHECK(j.velocity() == doctest::Approx(s.velocity).epsilon(1e-12));
        CHECK(j.acceleration() == doctest::Approx(s.acceleration).epsilon(1e-12));
        CHECK(j.jerk() == doctest::Approx(s.jerk).epsilon(1e-12));
        CHECK(j.as_trajectory_state().position == doctest::Approx(s.position));
    }

    TEST_CASE("general BVP honors arbitrary nonzero boundary derivatives") {
        using B = TrajectoryBoundary<double>;
        const B      start{1.0, 2.0, -0.5, 0.0}; // p, v, a, (j unused for quintic)
        const B      end{6.0, -1.0, 0.25, 0.0};
        const double T = 2.5;
        const auto   p = design::poly_trajectory<5>(start, end, T);
        REQUIRE(p.success);
        const auto s0 = p.eval(0.0);
        const auto sf = p.eval(T);
        CHECK(s0.position == doctest::Approx(start.position));
        CHECK(s0.velocity == doctest::Approx(start.velocity));
        CHECK(s0.acceleration == doctest::Approx(start.acceleration));
        CHECK(sf.position == doctest::Approx(end.position));
        CHECK(sf.velocity == doctest::Approx(end.velocity));
        CHECK(p.eval(T - 1e-9).acceleration == doctest::Approx(end.acceleration)); // left limit: held at 0 from T on
    }

    TEST_CASE("velocity is the analytic derivative of position (finite difference)") {
        const auto p = design::min_jerk(0.0, 1.0, 1.5);
        REQUIRE(p.success);
        const double h = 1e-6;
        for (int k = 1; k < 20; ++k) {
            const double t = 1.5 * k / 20.0;
            const double fd = (p.eval(t + h).position - p.eval(t - h).position) / (2 * h);
            CHECK(p.eval(t).velocity == doctest::Approx(fd).epsilon(1e-5));
            const double fda = (p.eval(t + h).velocity - p.eval(t - h).velocity) / (2 * h);
            CHECK(p.eval(t).acceleration == doctest::Approx(fda).epsilon(1e-5));
        }
    }

    TEST_CASE("polynomial runtime walks the profile and clamps outside [0,T]") {
        const auto p = design::min_jerk(0.0, 10.0, 2.0).as<float>();
        Trajectory traj(p);
        REQUIRE(traj.valid());
        CHECK(traj.eval(-1.0f).position == doctest::Approx(0.0f));  // clamped to start
        CHECK(traj.eval(99.0f).position == doctest::Approx(10.0f)); // clamped to end
        const float dt = 1.0e-3f;
        for (int k = 0; k < 4000 && !traj.done(); ++k) {
            traj.step(dt);
        }
        CHECK(traj.done());
        CHECK(traj.eval(traj.duration()).position == doctest::Approx(10.0f).epsilon(0.001));
    }

    TEST_CASE("polynomial holds its end state past the move: zero acceleration and jerk") {
        const auto p = design::min_jerk(0.0, 1.0, 1.0);
        CHECK(p.eval(5.0).position == doctest::Approx(1.0));
        CHECK(p.eval(5.0).jerk == 0.0);
        CHECK(p.eval(1.0).acceleration == 0.0);
        CHECK(p.eval(-1.0).jerk == 0.0);
        CHECK(p.eval(0.0).jerk == doctest::Approx(60.0)); // the right limit at the start
    }

    TEST_CASE("a failed polynomial holds its start position") {
        const auto p = design::min_jerk(5.0, 6.0, 0.0);
        CHECK(p.status == design::DesignStatus::invalid_parameter);
        Trajectory traj{p};
        CHECK(traj.step(1e-3).position == doctest::Approx(5.0));
    }

    // The move over T and its derivatives are the move over 1 s at t/T, scaled by 1/Tᵏ. Ends with a value for every
    // derivative, scaled alike, so each power of T is there.
    template<size_t Order, typename T>
    void check_poly_duration(double duration) {
        constexpr size_t D = (Order + 1) / 2;
        Jet<D, T>        start{};
        Jet<D, T>        end{};
        Jet<D, double>   unit_start{};
        Jet<D, double>   unit_end{};
        for (size_t k = 0; k < D; ++k) {
            const double per = std::pow(duration, -static_cast<double>(k));
            unit_start.d[k] = 0.5 - (0.2 * static_cast<double>(k));
            unit_end.d[k] = 1.25 + (0.3 * static_cast<double>(k));
            start.d[k] = static_cast<T>(unit_start.d[k] * per);
            end.d[k] = static_cast<T>(unit_end.d[k] * per);
        }
        CAPTURE(Order);
        CAPTURE(duration);
        const auto p = design::poly_trajectory<Order, T>(start, end, static_cast<T>(duration));
        const auto unit = design::poly_trajectory<Order, double>(unit_start, unit_end, 1.0);
        REQUIRE(p.success);
        REQUIRE(unit.success);
        // At t = T the terms of the polynomial, up to its largest, cancel: that is the rounding left.
        double largest = 0.0;
        for (const double c : unit.coeffs) {
            largest = std::max(largest, std::abs(c));
        }
        const double tol = 8.0 * static_cast<double>(damp::eps<T>()) * largest * static_cast<double>(Order);
        for (int i = 0; i < 20; ++i) {
            const double u = static_cast<double>(i) / 20.0;
            const auto   got = trajectory::eval_jet<3>(p, static_cast<T>(u * duration));
            const auto   want = trajectory::eval_jet<3>(unit, u);
            for (size_t k = 0; k < 3; ++k) {
                CAPTURE(u);
                CAPTURE(k);
                const double scale = std::pow(duration, static_cast<double>(k));
                CHECK(std::abs((static_cast<double>(got.d[k]) * scale) - want.d[k]) <= tol * std::pow(static_cast<double>(Order), static_cast<double>(k)));
            }
        }
        const double at_end = static_cast<double>(p.eval(static_cast<T>(duration)).position);
        CHECK(std::abs(at_end - unit_end.d[0]) <= tol);
    }

    TEST_CASE_TEMPLATE("a polynomial of any order is as accurate over 1 ms as over 1000 s", T, float, double) {
        for (const double duration : {1e-3, 1e-2, 1.0, 1e3}) {
            check_poly_duration<3, T>(duration);
            check_poly_duration<5, T>(duration);
            check_poly_duration<7, T>(duration);
            check_poly_duration<9, T>(duration);
        }
    }

    TEST_CASE("a rest-to-rest nonic in float ends on its target at any duration") {
        for (const float duration : {1e-4f, 1e-3f, 1e-2f, 1.0f, 1e3f, 1e4f}) {
            CAPTURE(duration);
            const auto p = design::poly_trajectory<9, float>(Jet<5, float>{}, Jet<5, float>{.d = {1.0f}}, duration);
            REQUIRE(p.success);
            CHECK(damp::abs(p.eval(duration).position - 1.0f) <= 600.0f * damp::eps<float>()); // its terms reach 540
        }
    }

    TEST_CASE("a duration whose power the scalar cannot hold is refused") {
        const auto p = design::poly_trajectory<9, float>(Jet<5, float>{}, Jet<5, float>{.d = {1.0f}}, 1e-6f); // T⁻⁹ = 1e54
        CHECK(p.status == design::DesignStatus::not_converged);
        CHECK(p.duration == 0.0f);
        CHECK(design::poly_trajectory<9>(Jet<5, double>{}, Jet<5, double>{.d = {1.0}}, 1e-6).success);
    }

    TEST_CASE("degenerate duration reports failure") {
        CHECK_FALSE(design::min_jerk(0.0, 1.0, 0.0).success);
        CHECK_FALSE(design::poly_trajectory<3>(TrajectoryBoundary<double>{}, TrajectoryBoundary<double>{1.0}, -1.0).success);
    }

    // ---- Jerk-limited double-S (S-curve) -------------------------------------

    // Verify an S-curve profile by fine sampling: boundary conditions, that the
    // endpoint is reached, C² continuity (continuous acceleration, so the per-step
    // accel jump is bounded by Jmax·dt), and the v/a/jerk limits.
    struct ScReport {
        double pos_err_start{0}, vel_err_start{0}, pos_err_end{0}, vel_err_end{0};
        double accel_start{0}, accel_end{0};
        double max_speed{0}, max_accel{0}, max_jerk{0}, max_accel_jump{0};
    };
    auto verify_scurve = [](const auto& p) {
        ScReport     r{};
        const double Tf = p.duration;
        const int    N = 6000;
        const double dt = (Tf > 0.0) ? Tf / N : 0.0;
        const auto   s0 = p.eval(0.0);
        const auto   sf = p.eval(p.duration);
        r.pos_err_start = std::abs(s0.position - p.start_position);
        r.vel_err_start = std::abs(s0.velocity - p.start_velocity);
        r.pos_err_end = std::abs(sf.position - p.end_position);
        r.vel_err_end = std::abs(sf.velocity - p.end_velocity);
        double prev_a = p.eval(0.0).acceleration;
        for (int k = 1; k <= N; ++k) {
            const auto   st = p.eval(k * dt);
            const double aa = st.acceleration;
            r.max_speed = std::max(r.max_speed, std::abs(st.velocity));
            r.max_accel = std::max(r.max_accel, std::abs(aa));
            r.max_jerk = std::max(r.max_jerk, std::abs(st.jerk));
            r.max_accel_jump = std::max(r.max_accel_jump, std::abs(aa - prev_a));
            prev_a = aa;
        }
        r.accel_start = std::abs(s0.acceleration);
        r.accel_end = std::abs(static_cast<double>(p.eval(p.duration - 1e-9).acceleration));
        return r;
    };

    TEST_CASE("S-curve long move: reaches Vmax and Amax, C²") {
        const TrajectoryLimits<double> lim{2.0, 5.0, 5.0, 30.0};
        const auto                     p = design::scurve(0.0, 10.0, lim);
        REQUIRE(p.success);
        const auto r = verify_scurve(p);
        CHECK(r.pos_err_end < 1e-5);
        CHECK(r.vel_err_end < 1e-5);
        CHECK(r.accel_start < 1e-6);
        CHECK(r.accel_end < 1e-4);
        CHECK(r.max_speed <= 2.0 + 1e-4);
        CHECK(r.max_accel <= 5.0 + 1e-4);
        CHECK(r.max_jerk <= 30.0 + 1e-4);
        CHECK(r.max_accel_jump < (30.0 * (p.duration / 6000.0)) + 1e-6);
    }

    TEST_CASE("S-curve converges to the trapezoidal as Jmax grows") {
        const TrajectoryLimits<double> lim_s{2.0, 5.0, 5.0, 5.0e5};
        const TrajectoryLimits<double> lim_t{2.0, 5.0, 5.0};
        const auto                     ps = design::scurve(0.0, 10.0, lim_s);
        const auto                     pt = design::trapezoidal(0.0, 10.0, lim_t);
        REQUIRE(ps.success);
        REQUIRE(pt.success);
        CHECK(ps.duration == doctest::Approx(pt.duration).epsilon(0.005));
    }

    TEST_CASE("S-curve respects asymmetric accel vs decel limits") {
        const TrajectoryLimits<double> lim{3.0, 2.0, 8.0, 40.0}; // Amax=2, Dmax=8
        const auto                     p = design::scurve(0.0, 20.0, lim);
        REQUIRE(p.success);
        double max_a_accel = 0.0, max_a_decel = 0.0;
        bool   peaked = false;
        double prev_v = 0.0;
        for (int k = 0; k <= 4000; ++k) {
            const auto   st = p.eval(p.duration * k / 4000.0);
            const double v = st.velocity;
            if (v + 1e-9 < prev_v) {
                peaked = true;
            }
            if (!peaked) {
                max_a_accel = std::max(max_a_accel, std::abs(st.acceleration));
            } else {
                max_a_decel = std::max(max_a_decel, std::abs(st.acceleration));
            }
            prev_v = v;
        }
        CHECK(max_a_accel <= 2.0 + 1e-3);
        CHECK(max_a_decel <= 8.0 + 1e-3);
        CHECK(max_a_decel > 2.0 + 1e-3); // decel really exceeds the accel cap
    }

    TEST_CASE("S-curve very short move never reaches Amax (triangular accel)") {
        const TrajectoryLimits<double> lim{10.0, 5.0, 5.0, 20.0};
        const auto                     p = design::scurve(0.0, 0.05, lim);
        REQUIRE(p.success);
        const auto r = verify_scurve(p);
        CHECK(r.pos_err_end < 1e-5);
        CHECK(r.vel_err_end < 1e-5);
        CHECK(r.max_accel < 5.0); // plateau never reached
        CHECK(r.max_jerk <= 20.0 + 1e-4);
    }

    TEST_CASE("S-curve runtime walks the profile") {
        const TrajectoryLimits<double> lim{2.0, 5.0, 5.0, 30.0};
        const auto                     p = design::scurve(0.0, 10.0, lim).as<float>();
        Trajectory                     traj(p);
        REQUIRE(traj.valid());
        CHECK_FALSE(traj.done());
        for (int k = 0; k < 20000 && !traj.done(); ++k) {
            traj.step(1.0e-3f);
        }
        CHECK(traj.done());
        CHECK(traj.eval(traj.duration()).position == doctest::Approx(10.0f).epsilon(0.001));
    }

    TEST_CASE("S-curve invalid limits report failure") {
        CHECK_FALSE(design::scurve(0.0, 10.0, TrajectoryLimits<double>{2.0, 5.0, 5.0, 0.0}).success);
        CHECK_FALSE(
            design::scurve({0.0, 0.0}, {1.0, 99.0}, TrajectoryLimits<double>{2.0, 5.0, 5.0, 30.0}).success
        );
    }

    TEST_CASE("S-curve handbrake: |Vi| > Vmax still reaches endpoint") {
        const TrajectoryLimits<double> lim{2.0, 5.0, 5.0, 30.0};
        const auto                     p = design::scurve({0.0, 4.0}, {10.0, 0.0}, lim); // Vi=4 > Vmax=2
        REQUIRE(p.success);
        const auto r = verify_scurve(p);
        CHECK(r.pos_err_end < 1e-4);
        CHECK(r.vel_err_end < 1e-4);
        CHECK(r.max_jerk <= 30.0 + 1e-4);
        // Peak speed may temporarily exceed Vmax (handbrake from Vi) but ends at rest.
        CHECK(p.eval(p.duration).velocity == doctest::Approx(0.0));
    }

    TEST_CASE("S-curve eval's binary-search segment lookup reproduces the linear scan bit for bit") {
        // Seven phases (cruise reached), five (no acceleration plateau), a handbrake, float, and eleven (both ramps through a stop).
        const TrajectoryLimits<double> lim{2.0, 5.0, 4.0, 30.0};
        check_scurve_matches_linear_scan(design::scurve(0.0, 10.0, lim));
        check_scurve_matches_linear_scan(design::scurve(0.0, 0.3, lim));
        check_scurve_matches_linear_scan(design::scurve({0.0, 4.0}, {10.0, -1.0}, lim));
        check_scurve_matches_linear_scan(design::scurve({-1.0, 0.5}, {6.0, 0.0}, lim).as<float>());
        const auto turning = design::scurve({0.0, -2.0}, {5.0, -2.0}, lim);
        REQUIRE(turning.count == design::ScurveResult<double>::kMaxSegments);
        check_scurve_matches_linear_scan(turning);
    }

    TEST_CASE_TEMPLATE("segment_at finds the linear scan's segment within ⌈log₂ N⌉ halvings", T, float, double) {
        // Non-decreasing starts with repeated values, every count up to the capacity, probes at,
        // beside and between the starts and outside them. Each call of `start` is one halving.
        const auto check_capacity = [&]<size_t N>() {
            constexpr size_t  bound = damp::detail::ceil_log2(N);
            damp::array<T, N> starts{};
            for (size_t j = 0; j < N; ++j) {
                starts[j] = static_cast<T>((j / 2) * (j / 2)) * static_cast<T>(0.5); // 0, 0, 0.5, 0.5, 2, 2, …
            }
            for (size_t count = 0; count <= N; ++count) {
                const std::vector<T> used(starts.begin(), starts.begin() + static_cast<std::ptrdiff_t>((count > 0) ? count : 1));
                for (const T t : damp::test::segment_probe_times(used, used.back() + T{1})) {
                    size_t     calls = 0;
                    const auto start = [&](size_t j) {
                        ++calls;
                        return starts[j];
                    };
                    size_t scan = 0;
                    while (scan + 1 < count && starts[scan + 1] <= t) {
                        ++scan;
                    }
                    CAPTURE(N);
                    CAPTURE(count);
                    CAPTURE(t);
                    CHECK(damp::detail::segment_at<N>(count, t, start) == scan);
                    CHECK(calls <= bound);
                }
            }
        };
        check_capacity.template operator()<1>();
        check_capacity.template operator()<2>();
        check_capacity.template operator()<3>();
        check_capacity.template operator()<4>();
        check_capacity.template operator()<5>();
        check_capacity.template operator()<7>();
        check_capacity.template operator()<8>();
        check_capacity.template operator()<9>();
        check_capacity.template operator()<16>();
        check_capacity.template operator()<17>();
        check_capacity.template operator()<100>();
        static_assert(damp::detail::ceil_log2(1) == 0);
        static_assert(damp::detail::ceil_log2(2) == 1);
        static_assert(damp::detail::ceil_log2(7) == 3);
        static_assert(damp::detail::ceil_log2(8) == 3);
        static_assert(damp::detail::ceil_log2(9) == 4);
        static_assert(damp::detail::ceil_log2(100) == 7);
    }

    TEST_CASE("runtime step(dt<=0) is a no-op (units: dt in seconds)") {
        const Limits lim{2.0, 5.0, 5.0};
        const auto   p = design::trapezoidal(0.0, 10.0, lim);
        Trajectory   traj(p);
        const auto   s0 = traj.step(0.0);
        CHECK(traj.time() == doctest::Approx(0.0));
        CHECK(s0.position == doctest::Approx(0.0));
        traj.step(-1.0);
        CHECK(traj.time() == doctest::Approx(0.0));
        traj.step(1.0e-3); // 1 ms sample period
        CHECK(traj.time() == doctest::Approx(1.0e-3));

        const TrajectoryLimits<double> slim{2.0, 5.0, 5.0, 30.0};
        Trajectory                     straj(design::scurve(0.0, 5.0, slim));
        straj.step(0.0);
        CHECK(straj.time() == doctest::Approx(0.0));
        straj.step(2.0e-3);
        CHECK(straj.time() == doctest::Approx(2.0e-3));
    }

    TEST_CASE_TEMPLATE("runtime clock stops at the profile's duration", T, float, double) {
        const TrajectoryLimits<double> lim{2.0, 5.0, 5.0, 30.0};
        Trajectory                     traj(design::scurve(0.0, 10.0, lim).as<T>());
        REQUIRE(traj.valid());
        const T dt = static_cast<T>(1.0e-3);
        for (int k = 0; k < 20000; ++k) { // ~3.5x the duration
            traj.step(dt);
        }
        CHECK(traj.time() == traj.duration());
        CHECK(traj.done());
        const auto end = traj.eval(traj.duration());
        for (int k = 0; k < 3; ++k) {
            const auto s = traj.step(dt);
            CHECK(s.position == end.position);
            CHECK(s.velocity == end.velocity);
            CHECK(s.acceleration == end.acceleration);
        }
        traj.step(static_cast<T>(1.0e30)); // a huge dt still lands on the end
        CHECK(traj.time() == traj.duration());
        traj.reset();
        CHECK(traj.time() == T{0});
        CHECK_FALSE(traj.done());
    }

    TEST_CASE("runtime clock does not drift on a long float run") {
        const Limits lim{2.0, 5.0, 5.0};
        Trajectory   traj(design::trapezoidal(0.0, 10.0, lim).as<float>());
        REQUIRE(traj.valid());
        for (int k = 0; k < 10000000; ++k) { // 1e7 steps of 1 ms = 10⁴ s
            traj.step(1.0e-3f);
        }
        CHECK(traj.time() == traj.duration());
        CHECK(traj.done());
        CHECK(traj.step(1.0e-3f).position == traj.eval(traj.duration()).position);
    }

    TEST_CASE("S-curve fuzz: arbitrary Vi/Vf, asymmetric limits, C² and bounded") {
        uint64_t seed = 0xC0FFEEull;
        auto     rnd = [&seed](double lo, double hi) {
            seed = (seed * 6364136223846793005ull) + 1442695040888963407ull;
            const double u = static_cast<double>(seed >> 11) / static_cast<double>(1ull << 53);
            return lo + ((hi - lo) * u);
        };
        for (int i = 0; i < 400; ++i) {
            const double                   Vmax = rnd(0.5, 10.0);
            const double                   Amax = rnd(0.5, 10.0);
            const double                   Dmax = rnd(0.5, 10.0);
            const double                   Jmax = rnd(1.0, 50.0);
            const TrajectoryLimits<double> lim{Vmax, Amax, Dmax, Jmax};
            const double                   Xi = rnd(-20.0, 20.0);
            const double                   Xf = rnd(-20.0, 20.0);
            const double                   Vi = rnd(-Vmax, Vmax);
            const double                   Vf = rnd(-Vmax, Vmax);
            const auto                     p = design::scurve({Xi, Vi}, {Xf, Vf}, lim);
            REQUIRE_MESSAGE(p.success, "i=" << i);
            const auto   r = verify_scurve(p);
            const double pos_tol = 1e-3 * (1.0 + std::abs(Xf - Xi));
            CHECK_MESSAGE(r.pos_err_start < 1e-7, "i=" << i);
            CHECK_MESSAGE(r.vel_err_start < 1e-7, "i=" << i);
            CHECK_MESSAGE(r.pos_err_end < pos_tol, "i=" << i);
            CHECK_MESSAGE(r.vel_err_end < 1e-3 * (1.0 + Vmax), "i=" << i);
            CHECK_MESSAGE(r.max_speed <= Vmax + 1e-3, "i=" << i);
            CHECK_MESSAGE(r.max_accel <= std::max(Amax, Dmax) + 1e-3, "i=" << i);
            CHECK_MESSAGE(r.max_jerk <= Jmax + 1e-3, "i=" << i);
            CHECK_MESSAGE(r.max_accel_jump < (Jmax * (p.duration / 6000.0)) + 1e-4, "i=" << i);
        }
    }

    TEST_CASE_TEMPLATE("S-curve between equal forward speeds goes forward, at the trapezoid's time plus its jerk phases at most", T, float, double) {
        const TrajectoryLimits<T> lim{T(2), T(2), T(2), T(10)};
        for (const double h : {1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 0.01, 0.1, 0.5, 2.0, 20.0}) {
            for (const double v : {0.0, 0.1, 1.0, 2.0}) {
                CAPTURE(h);
                CAPTURE(v);
                const auto p = design::scurve({T(0), T(v)}, {T(h), T(v)}, lim);
                const auto trap = design::trapezoidal({T(0), T(v)}, {T(h), T(v)}, lim);
                REQUIRE(p.success);
                REQUIRE(trap.success);
                CHECK(p.duration <= trap.duration + T(0.4) + (T(1e-4) * p.duration)); // Amax/Jmax + Dmax/Jmax
                for (int k = 0; k <= 200; ++k) {
                    REQUIRE(p.eval(p.duration * T(k) / T(200)).velocity >= T(-1e-5));
                }
            }
        }
        // It took 1.863 s and backed up to -0.463 before it arrived.
        CHECK(design::scurve({T(0), T(1)}, {T(0.5), T(1)}, lim).duration < T(0.5));
    }

    TEST_CASE_TEMPLATE("S-curve is never slower than a double-S a scan finds, and backs up only where each of those does", T, float, double) {
        uint64_t   seed = 0x5EEDull;
        const auto rnd = [&seed](double lo, double hi) {
            seed = (seed * 6364136223846793005ull) + 1442695040888963407ull;
            return lo + ((hi - lo) * (static_cast<double>(seed >> 11) / static_cast<double>(1ull << 53)));
        };
        int forward = 0;
        for (int i = 0; i < 1000; ++i) {
            const double                   vmax = std::pow(10.0, rnd(-1.0, 1.0));
            const double                   amax = std::pow(10.0, rnd(-1.0, 1.5));
            const TrajectoryLimits<double> lim{vmax, amax, amax * std::pow(10.0, rnd(-1.0, 1.0)), std::pow(10.0, rnd(-1.0, 3.0))};
            const double                   v0 = (i % 10 == 0) ? 0.0 : (vmax * rnd(-1.0, 1.0) * ((i % 4 == 1) ? 3.0 : 1.0)); // some start past Vmax
            const double                   v1 = (i % 10 == 5) ? 0.0 : (vmax * rnd(-1.0, 1.0));
            const double                   direct = fastest_ramp(v0, v1, lim).distance;
            const double                   h = (i % 3 == 0) ? (rnd(-3.0, 3.0) * vmax * vmax / amax) : (direct * rnd(0.5, 1.6)); // half of them about the shortest direct ramp
            CAPTURE(i);
            const auto p = design::scurve({T(0), T(v0)}, {T(h), T(v1)}, lim.as<T>());
            REQUIRE(p.success);
            const ScannedMove best = scan_double_s(h, v0, v1, lim);
            CHECK(static_cast<double>(p.duration) <= best.duration * (damp::is_same_v<T, float> ? 1.01 : 1.002)); // the scan's integrals are good to 1e-3
            check_least_time_profile(p, lim.as<T>());
            if (v0 >= 0.0 && v1 >= 0.0 && best.forward) {
                ++forward;
                for (int k = 0; k <= 100; ++k) {
                    REQUIRE(static_cast<double>(p.eval(p.duration * T(k) / T(100)).velocity) >= -1e-3 * vmax);
                }
            }
        }
        CHECK(forward > 120);
    }

    TEST_CASE_TEMPLATE("a move slows down within max_deceleration and speeds up within max_acceleration, no slower than a search over every move", T, float, double) {
        uint64_t   seed = 0xB4A2Eull;
        const auto rnd = [&seed](int lo, int hi) {
            seed = (seed * 6364136223846793005ull) + 1442695040888963407ull;
            return lo + static_cast<int>((seed >> 33) % static_cast<uint64_t>(hi - lo + 1));
        };
        int through_a_stop = 0;
        int as_fast = 0; // of the search, to its steps
        for (int i = 0; i < 240; ++i) {
            // The lattice's units: a step of time, and for the S-curve a jerk of 1.
            const bool   curve = i % 2 == 0;
            const int    up = rnd(1, curve ? 7 : 12);
            const int    down = rnd(1, curve ? 7 : 12);
            const int    both = std::min(up, down);
            const int    vmax = rnd(10, 45);
            const bool   past = !curve && i % 3 == 0; // an S-curve from past max_velocity is held to the scan above
            const int    v0 = past ? ((vmax + (down * rnd(1, 4))) * ((rnd(0, 1) * 2) - 1)) : rnd(-vmax, vmax);
            const int    v1 = rnd(-vmax, vmax);
            const double h = static_cast<double>(rnd(-1000, 1000)) * 1.5e-3 * vmax * vmax / both;

            // One step of the S-curve: speeds in halves, so that they are whole numbers.
            const auto jerk_step = [&](int m, int n, auto visit) {
                for (int j = -1; j <= 1; ++j) {
                    const int  to_n = n + j;
                    const int  to_m = m + (2 * n) + j;
                    const int  limit = (to_m == 0) ? both : (((to_m > 0) == (to_n > 0)) ? up : down);
                    const bool turns = (m < 0 && to_m > 0) || (m > 0 && to_m < 0);
                    if (std::abs(to_m) <= 2 * vmax && std::abs(to_n) <= limit && (!turns || std::max(std::abs(n), std::abs(to_n)) <= both)) {
                        visit(to_m, to_n, (0.5 * (m + n)) + (j / 6.0));
                    }
                }
            };
            const auto accel_step = [&](int m, int n, auto visit) {
                const int  sign = (m > 0) ? 1 : -1;
                const bool over = std::abs(m) > vmax;
                for (int d = -std::max(up, down); d <= std::max(up, down); ++d) {
                    const int  to_m = m + d;
                    const bool grows = m == 0 || (m > 0) == (d > 0);
                    const bool turns = m * to_m < 0;
                    if (over ? (d == -sign * down) : (std::abs(to_m) <= vmax && std::abs(d) <= (turns ? both : (grows ? up : down)))) {
                        visit(to_m, n, m + (0.5 * d));
                    }
                }
            };
            const double steps = curve ? fewest_steps(h, {2 * v0}, {2 * v1}, 2 * vmax, std::max(up, down), jerk_step)
                                       : fewest_steps(h, {v0}, {v1}, std::max(vmax, std::abs(v0)), 0, accel_step);

            const double                   dt = std::pow(10.0, (i % 7) - 5.0); // to real units
            const double                   dv = std::pow(10.0, (i % 5) - 2.0);
            const TrajectoryLimits<double> lim{vmax * dv, up * dv / dt, down * dv / dt, dv / (dt * dt)};
            const auto                     limits = lim.as<T>();
            const TrajectoryBoundary<T>    start{T(0.0), T(v0 * dv)};
            const TrajectoryBoundary<T>    end{T(h * dv * dt), T(v1 * dv)};
            CAPTURE(i);
            CAPTURE(v0);
            CAPTURE(v1);
            CAPTURE(h);
            CAPTURE(up);
            CAPTURE(down);
            CAPTURE(vmax);
            const auto check = [&](const auto& p) {
                REQUIRE(p.success);
                check_least_time_profile(p, limits);
                CHECK(static_cast<double>(p.duration) <= dt * steps * (1.0 + (damp::is_same_v<T, float> ? 1e-4 : 1e-9)));
                as_fast += (static_cast<double>(p.duration) >= dt * (steps - 6.0)) ? 1 : 0;
                through_a_stop += (static_cast<double>(p.eval(T(0.5) * p.duration).velocity) * v0 < 0.0) ? 1 : 0;
            };
            if (curve) {
                check(design::scurve(start, end, limits));
            } else {
                check(design::trapezoidal(start, end, limits));
            }
        }
        CHECK(through_a_stop > 40);
        CHECK(as_fast > 230); // beside a direct ramp the steps are too coarse
    }

    TEST_CASE_TEMPLATE("a move between accelerating ends keeps every limit, no slower than a search over every move", T, float, double) {
        uint64_t   seed = 0x568ull;
        const auto rnd = [&seed](int lo, int hi) {
            seed = (seed * 6364136223846793005ull) + 1442695040888963407ull;
            return lo + static_cast<int>((seed >> 33) % static_cast<uint64_t>(hi - lo + 1));
        };
        int planned = 0;
        int refused = 0;
        int outside = 0; // starts past a limit
        int walked = 0;
        for (int i = 0; i < 1500; ++i) {
            const JerkLattice axis{.up = rnd(1, 6), .down = rnd(1, 6), .vmax = rnd(4, 20)};
            const int         both = std::min(axis.up, axis.down);
            const auto        any = [&](int speeds) {
                const int n = rnd(-6, 6);
                const int m = rnd(-speeds, speeds);
                return LatticeState{.m = m + ((m + n) % 2), .n = n}; // a step changes m by n, to parity
            };
            LatticeState start = any(2 * axis.vmax);
            LatticeState end = any(2 * axis.vmax);
            double       h = static_cast<double>(rnd(-1000, 1000)) * 3e-3 * axis.vmax * axis.vmax / both * std::pow(10.0, -0.1 * rnd(0, 20));
            if (i % 3 == 1) { // past max_velocity
                start.m += (start.m > 0) ? 2 * axis.vmax : -2 * axis.vmax;
            } else if (i % 3 == 2 && axis.holds(start.m, start.n)) { // a target that a short walk finds: most are near a direct ramp
                ++walked;
                end = start;
                h = 0.0;
                const int toward = rnd(-1, 1);
                for (int steps = rnd(1, 12); steps > 0; --steps) {
                    const int    wanted = (rnd(0, 2) == 0) ? toward : rnd(-1, 1);
                    LatticeState next = end;
                    double       dx = 0.0;
                    axis.moves(end.m, end.n, [&](int m, int n, double x) {
                        if (n - end.n == wanted && axis.holds(m, n)) {
                            next = {.m = m, .n = n};
                            dx = x;
                        }
                    });
                    end = next;
                    h += dx;
                }
            }

            const double                   dt = std::pow(10.0, (i % 7) - 5.0); // to real units
            const double                   dv = std::pow(10.0, (i % 5) - 2.0);
            const TrajectoryLimits<double> lim{axis.vmax * dv, axis.up * dv / dt, axis.down * dv / dt, dv / (dt * dt)};
            const auto                     limits = lim.as<T>();
            const TrajectoryBoundary<T>    from{.velocity = T(0.5 * start.m * dv), .acceleration = T(start.n * dv / dt)};
            const TrajectoryBoundary<T>    to{.position = T(h * dv * dt), .velocity = T(0.5 * end.m * dv), .acceleration = T(end.n * dv / dt)};
            CAPTURE(i);
            CAPTURE(start.m);
            CAPTURE(start.n);
            CAPTURE(end.m);
            CAPTURE(end.n);
            CAPTURE(h);
            CAPTURE(axis.up);
            CAPTURE(axis.down);
            CAPTURE(axis.vmax);
            const auto p = design::scurve(from, to, limits);
            if (!axis.holds(end.m, end.n)) {
                ++refused;
                CHECK(p.status == design::DesignStatus::invalid_parameter);
                continue;
            }
            REQUIRE(p.success);
            ++planned;
            outside += axis.holds(start.m, start.n) ? 0 : 1;
            check_state_to_state(p, from, to, limits);
            const int    a_most = std::max({axis.up, axis.down, std::abs(start.n)});
            const int    m_most = std::max(2 * axis.vmax, std::abs(start.m) + (start.n * start.n)) + (2 * a_most) + 2;
            const double steps = fewest_steps(h, start, end, m_most, a_most, [&](int m, int n, auto visit) { axis.moves(m, n, visit); });
            CHECK(static_cast<double>(p.duration) <= dt * steps * (1.0 + (damp::is_same_v<T, float> ? 1e-4 : 1e-9)) + (1e-9 * dt));
        }
        CHECK(planned > 600);
        CHECK(refused > 200);
        CHECK(outside > 200);
        CHECK(walked > 100);
    }

    TEST_CASE("ends at acceleration 0 give the double-S move") {
        const TrajectoryLimits<double> lim{2.0, 5.0, 4.0, 30.0};
        // its durations before the ends took an acceleration
        CHECK(design::scurve(0.0, 10.0, lim).duration == doctest::Approx(5.6).epsilon(1e-13));
        CHECK(design::scurve(0.0, 0.3, lim).duration == doctest::Approx(0.690832691319598).epsilon(1e-13));
        CHECK(design::scurve({0.0, -1.5}, {3.0, 1.0}, lim).duration == doctest::Approx(2.43279166666667).epsilon(1e-13));
        CHECK(design::scurve({0.0, 1.5}, {-0.4, -1.0}, lim).duration == doctest::Approx(1.1451399260243).epsilon(1e-13));
        CHECK(design::scurve(0.0, 10.0, lim).count == 7);
    }

    TEST_CASE("a start past max_velocity eases its braking where the target is too near for a cruise") {
        const TrajectoryLimits<double> lim{2.0, 5.0, 4.0, 30.0};
        const auto                     p = design::scurve({0.0, 4.0}, {2.35, 0.0}, lim);
        REQUIRE(p.success);
        CHECK(p.duration < 0.93 * 1.266667); // the time of the move that comes to acceleration 0 between
        for (int k = 1; k < 100; ++k) {
            CHECK(p.eval(p.duration * k / 100.0).acceleration < 0.0);
        }
        CHECK(design::scurve({0.0, 4.0}, {2.6, 0.0}, lim).duration == doctest::Approx(1.3).epsilon(1e-12)); // a cruise at 2 again
    }

    TEST_CASE_TEMPLATE("between an acceleration at both ends, a distance just past the direct moves' takes a move that turns back", T, float, double) {
        // From 1 to 1.2 at an acceleration of 2 at both ends. With the acceleration above 0 throughout, the move takes
        // 0.09 to 0.12 s, and one that brings it to 0 takes 0.68 s at least and covers 0.75, so between the two it backs up.
        const TrajectoryLimits<T>   lim{T(4), T(4), T(4), T(10)};
        const TrajectoryBoundary<T> start{.velocity = T(1), .acceleration = T(2)};
        const auto                  time = [&](double h) {
            const TrajectoryBoundary<T> end{.position = T(h), .velocity = T(1.2), .acceleration = T(2)};
            const auto                  p = design::scurve(start, end, lim);
            REQUIRE(p.success);
            check_state_to_state(p, start, end, lim);
            return static_cast<double>(p.duration);
        };
        CHECK(time(0.097) > 2.0);
        CHECK(time(0.1) == doctest::Approx(0.09).epsilon(0.02));
        CHECK(time(0.128) == doctest::Approx(0.116).epsilon(0.02));
        CHECK(time(0.13) > 2.0);
        CHECK(time(0.74) > 1.5);
        CHECK(time(0.752) == doctest::Approx(0.683).epsilon(0.002));
    }

    TEST_CASE("a target acceleration the axis cannot reach or leave inside its limits is refused") {
        const TrajectoryLimits<double> lim{2.0, 5.0, 3.0, 30.0};
        const auto                     status = [&](double v, double a) { return design::scurve({}, {1.0, v, a}, lim).status; };
        using enum design::DesignStatus;
        CHECK(status(1.0, 5.0) == ok);
        CHECK(status(1.0, 5.1) == invalid_parameter); // past max_acceleration
        CHECK(status(1.0, -3.0) == ok);
        CHECK(status(1.0, -3.1) == invalid_parameter); // past max_deceleration
        CHECK(status(2.0, 0.0) == ok);
        CHECK(status(2.0, 0.5) == invalid_parameter);  // it would pass max_velocity next
        CHECK(status(-2.0, 0.5) == invalid_parameter); // and here it would have, before
        CHECK(status(0.0, 3.0) == ok);
        CHECK(status(0.0, 3.1) == invalid_parameter); // a stop is passed at the lower of the two
        CHECK(status(0.05, 3.4) == ok);
        CHECK(status(0.05, 3.5) == invalid_parameter); // √(3² + 2·30·0.05) = 3.46
        CHECK(design::scurve({}, {1.0, 0.0, damp::test::runtime_nan<double>()}, lim).status == invalid_parameter);
        CHECK(design::scurve({0.0, 0.0, damp::test::runtime_nan<double>()}, {1.0}, lim).status == invalid_parameter);
        CHECK(design::scurve({0.0, 0.0, damp::test::runtime_inf<double>()}, {1.0}, lim).status == invalid_parameter);
    }

    TEST_CASE_TEMPLATE("a start with its acceleration past the limit brings it back at the jerk limit", T, float, double) {
        const TrajectoryLimits<T>   lim{T(2), T(5), T(3), T(30)};
        const TrajectoryBoundary<T> start{.velocity = T(0.5), .acceleration = T(8)};
        const TrajectoryBoundary<T> end{.position = T(3)};
        const auto                  p = design::scurve(start, end, lim);
        REQUIRE(p.success);
        CHECK(p.segments[0].jerk == T(-30));
        CHECK(p.segments[0].duration == doctest::Approx(0.1).epsilon(1e-5)); // 8 to 5
        CHECK(p.segments[1].acceleration == doctest::Approx(5.0).epsilon(1e-5));
        check_state_to_state(p, start, end, lim);
        CHECK(p.eval(T(-0.1)).acceleration == T(0));
        CHECK(p.eval(p.duration + T(0.1)).acceleration == T(0));
    }

    /// The state a player commands now, as the start of the next move.
    template<typename T>
    TrajectoryBoundary<T> as_start(const TrajectoryState<T>& s) {
        return {.position = s.position, .velocity = s.velocity, .acceleration = s.acceleration};
    }

    TEST_CASE_TEMPLATE("a target that changes on every tick moves the setpoint without a step, inside the limits", T, float, double) {
        uint64_t   seed = 0x0711ull;
        const auto rnd = [&seed](double lo, double hi) {
            seed = (seed * 6364136223846793005ull) + 1442695040888963407ull;
            return static_cast<T>(lo + ((hi - lo) * (static_cast<double>(seed >> 11) / static_cast<double>(1ull << 53))));
        };
        const T                     dt = T(1e-3);
        const T                     slack = T(1) + (damp::is_same_v<T, float> ? T(1e-4) : T(1e-9));
        const TrajectoryLimits<T>   lim{T(1), T(6), T(4), T(80)};
        const TrajectoryBoundary<T> past{.velocity = T(1.5)};
        const TrajectoryBoundary<T> not_finite{.position = damp::test::runtime_nan<T>()};

        Trajectory move{design::scurve<T>({}, {.position = T(0.1)}, lim)};
        auto       ref = move.eval(T(0));
        for (int k = 0; k < 20000; ++k) {
            CAPTURE(k);
            const TrajectoryBoundary<T> target{.position = rnd(-0.3, 0.3), .velocity = rnd(-0.8, 0.8), .acceleration = rnd(-3.0, 3.0)};
            const bool                  changes = k < 10000 || k % 40 == 0; // every tick, and then while each move is under way
            if (changes) {
                const auto p = design::scurve(as_start(ref), target, lim);
                REQUIRE(move.set_profile(p));
                CHECK(move.duration() == p.duration);
            } else {
                const T duration = move.duration();
                const T time = move.time();
                CHECK_FALSE(move.set_profile(design::scurve(as_start(ref), past, lim)));
                CHECK_FALSE(move.set_profile(design::scurve(as_start(ref), not_finite, lim)));
                CHECK(move.duration() == duration);
                CHECK(move.time() == time);
            }
            const auto next = move.step(dt);
            CHECK(damp::abs(next.acceleration - ref.acceleration) <= lim.max_jerk * dt * slack);
            CHECK(damp::abs(next.velocity - ref.velocity) <= lim.max_acceleration * dt * slack);
            CHECK(damp::abs(next.position - ref.position) <= lim.max_velocity * dt * slack + (T(4) * damp::numeric_limits<T>::epsilon()));
            CHECK(damp::abs(next.velocity) <= lim.max_velocity * slack);
            CHECK(damp::abs(next.acceleration) <= ((next.velocity * next.acceleration > T(0)) ? lim.max_acceleration : lim.max_deceleration) * slack);
            ref = next;
        }
    }

    TEST_CASE_TEMPLATE("a move planned again on its way to a stop is the rest of the same move", T, float, double) {
        const TrajectoryLimits<T>   lim{T(1), T(6), T(4), T(80)};
        const TrajectoryBoundary<T> end{.position = T(0.4)};
        const auto                  p = design::scurve<T>({.velocity = T(-0.3), .acceleration = T(2)}, end, lim);
        REQUIRE(p.success);
        for (int k = 1; k < 100; ++k) {
            CAPTURE(k);
            const T    t = p.duration * T(k) / T(100);
            const auto rest = design::scurve(as_start(p.eval(t)), end, lim);
            REQUIRE(rest.success);
            CHECK(rest.duration == doctest::Approx(p.duration - t).epsilon(damp::is_same_v<T, float> ? 2e-2 : 1e-5));
        }
    }

    TEST_CASE_TEMPLATE("moves chained through states that accelerate join without a step", T, float, double) {
        const TrajectoryLimits<T>           lim{T(1), T(6), T(4), T(80)};
        const TrajectoryBoundary<T>         ends[] = {{T(0.1), T(0.5), T(2)}, {T(0.3), T(0.6), T(-1.5)}, {T(0.35), T(-0.2), T(-2)}, {T(0)}};
        Trajectory<design::ScurveResult<T>> move{};
        TrajectoryState<T>                  ref{};
        for (const auto& end : ends) {
            REQUIRE(move.set_profile(design::scurve(as_start(ref), end, lim)));
            CHECK(move.eval(T(0)).acceleration == ref.acceleration);
            while (!move.done()) {
                ref = move.step(T(1e-3));
            }
            CHECK(ref.position == end.position);
            CHECK(ref.velocity == end.velocity);
            CHECK(ref.acceleration == end.acceleration);
        }
    }

    TEST_CASE_TEMPLATE("S-curve takes the time that Ruckig's least-time move takes", T, float, double) {
        for (const MoveOracleCase& c : kMoveOracleCases) {
            const TrajectoryLimits<double> lim{c.v_max, c.a_max, c.a_max, c.j_max};
            const auto                     p = design::scurve<T>({T(0), T(c.v0), T(c.a0)}, {T(c.h), T(c.v1), T(c.a1)}, lim.as<T>());
            CAPTURE(c.h);
            CAPTURE(c.v0);
            CAPTURE(c.duration);
            REQUIRE(p.success);
            CHECK(static_cast<double>(p.duration) == doctest::Approx(c.duration).epsilon(damp::is_same_v<T, float> ? 1e-5 : 1e-12));
        }
    }

    TEST_CASE_TEMPLATE("S-curve plans under limits decades apart, over distances of every scale", T, float, double) {
        uint64_t   seed = 0x2008ull;
        const auto rnd = [&seed](double lo, double hi) {
            seed = (seed * 6364136223846793005ull) + 1442695040888963407ull;
            return lo + ((hi - lo) * (static_cast<double>(seed >> 11) / static_cast<double>(1ull << 53)));
        };
        const auto decades = [&](double lo, double hi) { return std::pow(10.0, rnd(lo, hi)); };
        for (int i = 0; i < 4000; ++i) {
            CAPTURE(i);
            const double                   a_max = decades(-1.0, 1.5);
            const TrajectoryLimits<double> lim{decades(-1.0, 1.0), a_max, a_max * ((i % 4 == 0) ? 1.0 : decades(-1.0, 1.0)), decades(-1.0, 3.0)};
            const double                   least = std::min(lim.max_acceleration, lim.max_deceleration);
            const auto                     state = [&](double position, bool moves, double past) {
                const double v = moves ? (past * lim.max_velocity * rnd(-1.0, 1.0)) : 0.0;
                const double most = 0.99 * std::min(least, std::sqrt(2.0 * lim.max_jerk * std::max(0.0, lim.max_velocity - std::abs(v))));
                return TrajectoryBoundary<T>{.position = T(position), .velocity = T(v), .acceleration = T(moves ? rnd(-most, most) : 0.0)};
            };
            const auto   start = state(0.0, i % 5 != 0, (i % 7 == 1) ? 2.0 : 1.0); // some past max_velocity
            auto         end = state(0.0, i % 3 != 0, 1.0);
            const double time = (lim.max_velocity / least) + (least / lim.max_jerk);
            end.position = (i % 2 == 0) ? T(rnd(-1.0, 1.0) * lim.max_velocity * time * decades(-4.0, 0.7))
                                        : T(0.5 * static_cast<double>(start.velocity + end.velocity) * time * decades(-3.0, 0.0) * rnd(0.7, 1.3)); // about a direct ramp

            const auto p = design::scurve(start, end, lim.as<T>());
            REQUIRE(p.success);
            check_state_to_state(p, start, end, lim.as<T>());
        }
    }

    TEST_CASE("a move planned some ticks ahead takes over on its tick without a step") {
        const TrajectoryLimits<float> lim{1.0f, 6.0f, 4.0f, 80.0f};
        constexpr float               dt = 1e-3f;
        constexpr int                 kAhead = 5;
        Trajectory                    move{design::scurve<float>({}, {.position = 0.5f}, lim)};
        TrajectoryState<float>        ref{};
        for (int k = 0; k < 200; ++k) {
            ref = move.step(dt);
        }
        const auto planned = design::scurve<float>(as_start(move.eval(move.time() + (kAhead * dt))), {.position = -0.2f}, lim);
        for (int k = 0; k < kAhead; ++k) {
            ref = move.step(dt);
        }
        REQUIRE(move.set_profile(planned));
        const auto next = move.step(dt);
        CHECK(damp::abs(next.acceleration - ref.acceleration) <= 1.01f * lim.max_jerk * dt);
        CHECK(damp::abs(next.velocity - ref.velocity) <= 1.01f * lim.max_acceleration * dt);
        CHECK(next.position == doctest::Approx(ref.position + (dt * ref.velocity)).epsilon(1e-4));
    }

    TEST_CASE("a move that starts away from its target brakes at max_deceleration to the stop") {
        const TrajectoryLimits<double> lim{1.0, 4.0, 1.0, 20.0}; // it slowed at 4
        const auto                     trap = design::trapezoidal({0.0, -1.0}, {2.0, 0.0}, lim);
        REQUIRE(trap.success);
        CHECK(trap.segments[0].acceleration == 1.0);
        CHECK(trap.segments[0].duration == doctest::Approx(1.0));
        CHECK(trap.segments[1].velocity == 0.0);
        CHECK(trap.segments[1].acceleration == 4.0);

        const auto curve = design::scurve({0.0, -1.0}, {2.0, 0.0}, lim);
        REQUIRE(curve.success);
        CHECK(curve.segments[1].acceleration == doctest::Approx(1.0)); // held to the stop, and the jerk then takes it to 4
        CHECK(curve.segments[2].velocity == doctest::Approx(0.0));
        CHECK(curve.segments[2].jerk == 20.0);
        CHECK(curve.segments[3].acceleration == doctest::Approx(4.0));
    }

    // ---- Multi-axis coordination bank ----------------------------------------

    TEST_CASE("bank: axes with different move lengths arrive synchronized") {
        const Limits lim{2.0, 5.0, 5.0};
        // Three rest-to-rest moves of increasing distance -> increasing min-time.
        damp::array<Trajectory<design::TrapezoidalResult<double>>, 3> axes{
            Trajectory(design::trapezoidal(0.0, 2.0, lim)),
            Trajectory(design::trapezoidal(0.0, 6.0, lim)),
            Trajectory(design::trapezoidal(0.0, 12.0, lim)),
        };
        TrajectoryBank<3, Trajectory<design::TrapezoidalResult<double>>> bank(axes);
        REQUIRE(bank.valid());

        // T_sync is the slowest axis's native duration; that axis runs unscaled.
        const double slowest = axes[2].duration();
        CHECK(bank.duration() == doctest::Approx(slowest));
        CHECK(bank.scale(2) == doctest::Approx(1.0));
        CHECK(bank.scale(0) < bank.scale(1));
        CHECK(bank.scale(1) < bank.scale(2));

        // All axes reach their endpoints exactly at T_sync, and none before.
        const auto   mid = bank.eval(bank.duration() * 0.5);
        const auto   end = bank.eval(bank.duration());
        const double targets[3] = {2.0, 6.0, 12.0};
        for (size_t i = 0; i < 3; ++i) {
            CHECK(end[i].position == doctest::Approx(targets[i]));
            CHECK(end[i].velocity == doctest::Approx(0.0));
            CHECK(std::abs(mid[i].position - targets[i]) > 1e-3); // still moving at the midpoint
        }
    }

    TEST_CASE("bank: time-scaling keeps every axis within its own limits") {
        const Limits                                                  lim{2.0, 5.0, 5.0};
        damp::array<Trajectory<design::TrapezoidalResult<double>>, 2> axes{
            Trajectory(design::trapezoidal(0.0, 1.0, lim)),  // fast (short)
            Trajectory(design::trapezoidal(0.0, 20.0, lim)), // slow (long)
        };
        TrajectoryBank<2, Trajectory<design::TrapezoidalResult<double>>> bank(axes);
        REQUIRE(bank.valid());

        double    max_v0 = 0.0, max_a0 = 0.0;
        const int N = 2000;
        for (int k = 0; k <= N; ++k) {
            const auto st = bank.eval(bank.duration() * k / N);
            max_v0 = std::max(max_v0, std::abs(st[0].velocity));
            max_a0 = std::max(max_a0, std::abs(st[0].acceleration));
        }
        // The short axis is heavily slowed -> peak v/a well under the limits.
        CHECK(max_v0 <= 2.0 + 1e-9);
        CHECK(max_a0 <= 5.0 + 1e-9);
        CHECK(max_v0 < 2.0); // genuinely throttled, not just at the cap
    }

    TEST_CASE("bank: scaled velocity is the analytic derivative of scaled position") {
        const Limits                                                  lim{3.0, 4.0, 4.0};
        damp::array<Trajectory<design::TrapezoidalResult<double>>, 2> axes{
            Trajectory(design::trapezoidal(0.0, 5.0, lim)),
            Trajectory(design::trapezoidal(0.0, 15.0, lim)),
        };
        TrajectoryBank<2, Trajectory<design::TrapezoidalResult<double>>> bank(axes);
        const double                                                     h = 1e-6;
        for (int k = 1; k < 40; ++k) {
            const double t = bank.duration() * k / 40.0;
            const auto   sp = bank.eval(t + h);
            const auto   sm = bank.eval(t - h);
            const auto   s = bank.eval(t);
            for (size_t i = 0; i < 2; ++i) {
                const double fd = (sp[i].position - sm[i].position) / (2 * h);
                CHECK(s[i].velocity == doctest::Approx(fd).epsilon(1e-4));
            }
        }
    }

    TEST_CASE("bank: a stationary axis holds while the others move") {
        const Limits                                                  lim{2.0, 5.0, 5.0};
        damp::array<Trajectory<design::TrapezoidalResult<double>>, 2> axes{
            Trajectory(design::trapezoidal(3.0, 3.0, lim)), // no move
            Trajectory(design::trapezoidal(0.0, 8.0, lim)), // moves
        };
        TrajectoryBank<2, Trajectory<design::TrapezoidalResult<double>>> bank(axes);
        REQUIRE(bank.valid());
        CHECK(bank.scale(0) == doctest::Approx(0.0)); // zero-duration axis
        for (int k = 0; k <= 10; ++k) {
            const auto st = bank.eval(bank.duration() * k / 10.0);
            CHECK(st[0].position == doctest::Approx(3.0)); // held
            CHECK(st[0].velocity == doctest::Approx(0.0));
        }
        CHECK(bank.eval(bank.duration())[1].position == doctest::Approx(8.0));
    }

    TEST_CASE("bank: S-curve axes synchronize and step() walks to done") {
        const TrajectoryLimits<double>                           lim{2.0, 5.0, 5.0, 30.0};
        damp::array<Trajectory<design::ScurveResult<double>>, 2> axes{
            Trajectory(design::scurve(0.0, 4.0, lim)),
            Trajectory(design::scurve(0.0, 13.0, lim)),
        };
        TrajectoryBank<2, Trajectory<design::ScurveResult<double>>> bank(axes);
        REQUIRE(bank.valid());
        CHECK(bank.duration() == doctest::Approx(axes[1].duration())); // slowest

        int guard = 0;
        while (!bank.done() && guard++ < 100000) {
            bank.step(1.0e-3);
        }
        CHECK(bank.done());
        const auto end = bank.eval(bank.duration());
        CHECK(end[0].position == doctest::Approx(4.0).epsilon(1e-4));
        CHECK(end[1].position == doctest::Approx(13.0).epsilon(1e-4));
    }

    TEST_CASE_TEMPLATE("bank: clock stops at the synchronized duration", T, float, double) {
        const TrajectoryLimits<double>                      lim{2.0, 5.0, 5.0, 30.0};
        damp::array<Trajectory<design::ScurveResult<T>>, 2> axes{
            Trajectory(design::scurve(0.0, 4.0, lim).as<T>()),
            Trajectory(design::scurve(0.0, 13.0, lim).as<T>()),
        };
        TrajectoryBank<2, Trajectory<design::ScurveResult<T>>> bank(axes);
        REQUIRE(bank.valid());
        const T dt = static_cast<T>(1.0e-3);
        bank.step(T{0});
        bank.step(T{-1});
        CHECK(bank.time() == T{0});       // non-positive dt leaves the clock alone
        for (int k = 0; k < 30000; ++k) { // ~3x the synchronized duration
            bank.step(dt);
        }
        CHECK(bank.time() == bank.duration());
        CHECK(bank.done());
        const auto end = bank.eval(bank.duration());
        for (int k = 0; k < 3; ++k) {
            const auto s = bank.step(dt);
            for (size_t i = 0; i < 2; ++i) {
                CHECK(s[i].position == end[i].position);
                CHECK(s[i].velocity == end[i].velocity);
                CHECK(s[i].acceleration == end[i].acceleration);
            }
        }
        bank.step(static_cast<T>(1.0e30)); // a huge dt still lands on the end
        CHECK(bank.time() == bank.duration());
    }

    TEST_CASE("bank: clock does not drift on a long float run") {
        const Limits                                                 lim{2.0, 5.0, 5.0};
        damp::array<Trajectory<design::TrapezoidalResult<float>>, 2> axes{
            Trajectory(design::trapezoidal(0.0, 2.0, lim).as<float>()),
            Trajectory(design::trapezoidal(0.0, 10.0, lim).as<float>()),
        };
        TrajectoryBank<2, Trajectory<design::TrapezoidalResult<float>>> bank(axes);
        REQUIRE(bank.valid());
        for (int k = 0; k < 10000000; ++k) { // 1e7 steps of 1 ms = 10⁴ s
            bank.step(1.0e-3f);
        }
        CHECK(bank.time() == bank.duration());
        CHECK(bank.done());
        CHECK(bank.step(1.0e-3f)[1].position == bank.eval(bank.duration())[1].position);
    }

    TEST_CASE("bank: invalid if any axis failed to plan") {
        const Limits                                                  lim{2.0, 5.0, 5.0};
        damp::array<Trajectory<design::TrapezoidalResult<double>>, 2> axes{
            Trajectory(design::trapezoidal(0.0, 5.0, lim)),
            Trajectory(design::trapezoidal(0.0, 5.0, Limits{0.0, 5.0, 5.0})), // bad Vmax
        };
        TrajectoryBank<2, Trajectory<design::TrapezoidalResult<double>>> bank(axes);
        CHECK_FALSE(bank.valid());
    }

    TEST_CASE_TEMPLATE("S-curve: a move planned again from a point on its way takes the time that was left (#568)", T, float, double) {
        // What is left of a least-time move is one too, so this needs no search to compare with. At a target that
        // moves, rounding may put the point just past the last chance to meet it, and the axis comes round again:
        // there it is never sooner, and at a target at rest neither sooner nor later.
        uint64_t   seed = 0x568ull;
        const auto rnd = [&seed](double lo, double hi) {
            seed = (seed * 6364136223846793005ull) + 1442695040888963407ull;
            return lo + ((hi - lo) * (static_cast<double>(seed >> 11) / static_cast<double>(1ull << 53)));
        };
        const double tol = damp::is_same_v<T, float> ? 0.03 : 1e-4;
        for (int i = 0; i < 500; ++i) {
            CAPTURE(i);
            const TrajectoryLimits<double> lim{rnd(0.5, 5.0), rnd(0.5, 10.0), rnd(0.5, 10.0), rnd(2.0, 200.0)};
            const auto                     state = [&](double position) { // one the axis can both reach and leave
                const double v = rnd(-lim.max_velocity, lim.max_velocity);
                const double most = 0.98 * std::min({lim.max_acceleration, lim.max_deceleration, std::sqrt(2.0 * lim.max_jerk * (lim.max_velocity - std::abs(v)))});
                return TrajectoryBoundary<T>{.position = T(position), .velocity = T(v), .acceleration = T(rnd(-most, most))};
            };
            const bool                  at_rest = i % 2 == 0;
            const double                h = rnd(-10.0, 10.0);
            const TrajectoryBoundary<T> target = at_rest ? TrajectoryBoundary<T>{.position = T(h)} : state(h);
            const auto                  limits = lim.template as<T>();
            const auto                  move = design::scurve(state(0.0), target, limits);
            REQUIRE(move.success);
            for (const double part : {0.13, 0.37, 0.61, 0.86}) {
                CAPTURE(part);
                const T    t = T(part) * move.duration;
                const auto now = move.eval(t);
                const auto rest = design::scurve({.position = now.position, .velocity = now.velocity, .acceleration = now.acceleration}, target, limits);
                REQUIRE(rest.success);
                CHECK(t + rest.duration >= move.duration * T(1.0 - tol));
                if (at_rest) {
                    CHECK(t + rest.duration <= move.duration * T(1.0 + tol));
                }
            }
        }
    }
}
