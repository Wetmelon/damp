// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file scurve_average.hpp
 * @brief The moving average of an S-curve, which limits the snap: its phases, and the S-curve and the window that make it shortest
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/trajectory/detail/axis_limits.hpp"
#include "damp/trajectory/trajectory_types.hpp"

namespace damp::design::detail {

/** @brief What the choice of a window reads of an S-curve's phases. */
template<typename T>
struct ScurveJerks {
    T    apart{damp::numeric_limits<T>::max()}; ///< The least time between a jerk of one sign and the next one of the other [s]
    bool any{false};                            ///< Whether the axis has a jerk at all
    bool reverses{false};                       ///< Whether it passes through a stop
};

/** @brief The jerks of the S-curve @p move. */
template<typename Move>
[[nodiscard]] constexpr auto scurve_jerks(const Move& move) {
    using T = decltype(Move{}.duration);
    ScurveJerks<T> out{};
    T              quiet{0}; // since the last jerk
    T              last{0};
    T              slowest = move.start_velocity;
    T              fastest = move.start_velocity;
    for (size_t i = 0; i < move.count; ++i) {
        const auto& phase = move.segments[i];
        const auto  then = phase.state(phase.duration);
        slowest = damp::min(slowest, then.velocity);
        fastest = damp::max(fastest, then.velocity);
        if (phase.acceleration * then.acceleration < T{0}) { // the speed turns inside the phase
            const T turn = phase.state(-phase.acceleration / phase.jerk).velocity;
            slowest = damp::min(slowest, turn);
            fastest = damp::max(fastest, turn);
        }
        if (!(damp::abs(phase.jerk) > T{0})) {
            quiet += phase.duration;
            continue;
        }
        out.apart = (out.any && phase.jerk * last < T{0}) ? damp::min(out.apart, quiet) : out.apart;
        out.any = true;
        last = phase.jerk;
        quiet = T{0};
    }
    out.reverses = slowest * fastest < T{0};
    return out;
}

/** @brief An S-curve and the window it is averaged over. */
template<typename Move, typename T>
struct AveragedMove {
    Move move{};
    T    window{0};
    T    time{damp::numeric_limits<T>::max()}; ///< Of the averaged move
    bool reverses{false};
};

/**
 * @brief The S-curve of jerk @p jerk and the shortest window that keeps @p max_snap
 *
 * The averaged move's snap is the difference of the S-curve's jerks a window apart, over the window T. Where no two jerks of
 * opposite signs are that near, it is at most jerk/T, and otherwise 2·jerk/T.
 *
 * @p plan gives the S-curve for a jerk and a window, whose ends it takes up.
 */
template<typename T>
[[nodiscard]] constexpr auto average_at(const auto& plan, T jerk, T max_snap) {
    using Move = decltype(plan(jerk, jerk));
    for (const T share : {T{1}, T{2}}) {
        const T    window = share * jerk / max_snap;
        const Move move = plan(jerk, window);
        const auto jerks = scurve_jerks(move);
        if (!move.success || !(share > T{1} || jerks.apart >= window)) {
            continue;
        }
        return AveragedMove<Move, T>{.move = move, .window = window, .time = move.duration + window, .reverses = jerks.reverses};
    }
    return AveragedMove<Move, T>{};
}

/**
 * @brief The S-curve and the window of the shortest averaged move, of a jerk up to @p limits' max_jerk
 *
 * A lower jerk makes the S-curve longer and the window shorter. The best one is in closed form for each of the usual moves
 * from rest to rest of @p h: @f$ (\tfrac{2}{3} S \sqrt[3]{h/2})^{3/4} @f$ where the move only jerks,
 * @f$ (\tfrac{1}{2} S \sqrt{V})^{2/3} @f$ where it comes to max_velocity V, and @f$ \sqrt{A S} @f$ where it holds the
 * acceleration limit A, with S the snap limit. The best of those, and of max_jerk, starts a golden section search about it,
 * of a fixed number of steps.
 */
template<typename T>
[[nodiscard]] constexpr auto shortest_average(const auto& plan, T h, const AxisLimits<T>& limits, T max_snap) {
    const T    accel = damp::min(limits.max_acceleration, limits.max_deceleration);
    const T    only_jerks = static_cast<T>(2.0 / 3.0) * max_snap * damp::cbrt(damp::abs(h) * static_cast<T>(0.5));
    const T    to_speed = damp::cbrt(static_cast<T>(0.5) * max_snap * damp::sqrt(limits.max_velocity));
    const auto usable = [&](T jerk) { return damp::finite_positive(jerk) ? damp::min(jerk, limits.max_jerk) : limits.max_jerk; };

    auto       best = average_at(plan, limits.max_jerk, max_snap);
    T          at = limits.max_jerk;
    const auto attempt = [&](T jerk) {
        const auto tried = average_at(plan, jerk, max_snap);
        const T    time = tried.time;
        if (time < best.time) {
            best = tried;
            at = jerk;
        }
        return time;
    };
    for (const T jerk : {damp::sqrt(only_jerks) * damp::sqrt(damp::sqrt(only_jerks)), to_speed * to_speed, damp::sqrt(accel) * damp::sqrt(max_snap)}) {
        attempt(usable(jerk));
        attempt(usable(static_cast<T>(0.25) * jerk));
    }

    // Golden sections of a factor in the jerk, whose logarithm the time is flat in
    constexpr T golden = static_cast<T>(0.6180339887498949);
    T           low = at * static_cast<T>(0.25);
    T           width = damp::min(T{4} * at, limits.max_jerk) - low;
    T           lower = attempt(low + ((T{1} - golden) * width));
    T           upper = attempt(low + (golden * width));
    for (int i = 0; i < 8; ++i) {
        const bool keeps_low = lower < upper;
        low += keeps_low ? T{0} : ((T{1} - golden) * width);
        width *= golden;
        if (keeps_low) {
            upper = lower;
            lower = attempt(low + ((T{1} - golden) * width));
        } else {
            lower = upper;
            upper = attempt(low + (golden * width));
        }
    }
    return best;
}

/** @brief One end of the window as it goes along the S-curve's phases. */
template<typename Move, typename T>
struct WindowEdge {
    const Move* move{nullptr};
    size_t      phase{0};
    T           left{0};      ///< Of the phase, or of the wait before the first [s]
    bool        waits{false}; ///< Before the move

    /** @brief Whether it is past the move. */
    [[nodiscard]] constexpr bool done() const { return !waits && phase >= move->count; }
    /** @brief The jerk there. */
    [[nodiscard]] constexpr T jerk() const { return (waits || done()) ? T{0} : move->segments[phase].jerk; }

    /** @brief Goes on by @p step, to the next phase where what is left then is no more than @p rounding. */
    constexpr void advance(T step, T rounding) {
        left -= step;
        if (!done() && left <= rounding) {
            phase += waits ? 0 : 1;
            waits = false;
            left = done() ? damp::numeric_limits<T>::max() : move->segments[phase].duration;
        }
    }
};

/**
 * @brief Lays the average of @p averaged out in @p prof from its start, in phases of constant snap, and returns the state they end at, or nothing where they are too many or not finite
 *
 * A phase starts where either end of the window comes to a phase of the S-curve. Where the whole window has come into one, the state
 * is the average of that phase's first stretch, in closed form, so that no rounding adds up over a long phase, and a cruise
 * has an acceleration of exactly 0.
 *
 * The S-curve's positions count from the start. A window of 0 leaves it as it is, for one without a jerk.
 */
template<typename Profile, typename Move, typename T>
[[nodiscard]] constexpr damp::optional<TrajectoryState<T>> lay_out_average(Profile& prof, const AveragedMove<Move, T>& averaged) {
    const Move&         move = averaged.move;
    const T             window = averaged.window;
    WindowEdge<Move, T> lead{.move = &move, .left = (move.count > 0) ? move.segments[0].duration : damp::numeric_limits<T>::max()}; // an empty one is past from the start
    WindowEdge<Move, T> trail{.move = &move, .left = window, .waits = true};
    const T             rounding = T{8} * damp::eps<T>() * averaged.time;

    damp::remove_cvref_t<decltype(prof.segments[0])> seg{}; // no copy of an element: g++ 13.3 crashes on one that holds its defaults, in a constant expression
    size_t                                           n = 0;
    seg.position = prof.start_position;
    seg.velocity = prof.start_velocity;
    for (size_t steps = 0; !trail.done(); ++steps) { // each brings one end of the window to its next phase at least
        const T step = damp::min(lead.left, trail.left);
        if (!damp::isfinite(step) || n == Profile::kMaxSegments || steps > (2 * move.count) + 1) {
            return damp::nullopt;
        }
        if (!trail.waits && lead.phase == trail.phase && lead.phase < move.count) {
            const auto& phase = move.segments[lead.phase];
            const T     half = static_cast<T>(0.5) * window;
            const T     third = window / T{3};
            seg.position = prof.start_position + (phase.position + (half * (phase.velocity + (third * (phase.acceleration + (static_cast<T>(0.5) * half * phase.jerk))))));
            seg.velocity = phase.velocity + (half * (phase.acceleration + (third * phase.jerk)));
            seg.acceleration = phase.acceleration + (half * phase.jerk);
            seg.jerk = phase.jerk;
        }
        seg.snap = (window > T{0}) ? ((lead.jerk() - trail.jerk()) / window) : T{0};
        seg.duration = step;
        if (step > T{0}) {
            prof.segments[n] = seg;
            ++n;
            seg = seg.next();
        }
        lead.advance(step, rounding);
        trail.advance(step, rounding);
    }
    prof.count = n;
    prof.duration = seg.start_time;
    return seg.state(T{0});
}

} // namespace damp::design::detail
