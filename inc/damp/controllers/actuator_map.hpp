// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file actuator_map.hpp
 * @brief Inverts an actuator's dead zone and curve after a law, and holds the actuator's limits in
 *        its own unit: design::actuator_map → design::ActuatorMapResult → ActuatorMap.
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/detail/channels.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/controllers/per_channel.hpp" // IWYU pragma: export (design::per_channel, for a law with several commands)
#include "damp/design/actuator_limits.hpp"  // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export (last_status())
#include "damp/law.hpp"                      // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/toolbox/bounds.hpp"
#include "damp/toolbox/conditioning.hpp"
#include "damp/toolbox/lookup.hpp"
#include "damp/toolbox/scaling.hpp"

namespace damp {

namespace detail {

/**
 * @brief An actuator's inverse, from what a law asks for to the command that gives it, and the actuator itself back again
 *
 * The curve is kept with both columns increasing: where the output falls as the command rises, the points are in
 * reverse and the commands negated, with @ref sign −1. Without a curve, N = 0, the two units are one.
 */
template<size_t N, typename T>
struct ActuatorInverse {
    static constexpr size_t points = N; ///< The curve's points

    ColVec<N, T> command{};    ///< The curve's commands times sign, increasing
    ColVec<N, T> output{};     ///< What the actuator gives at each, increasing
    T            sign{T{1}};   ///< −1 where the output falls as the command rises
    T            lower{};      ///< The dead zone's lower edge, ≤ 0
    T            upper{};      ///< Its upper edge, ≥ 0
    T            step_width{}; ///< How wide the step across it is, ≥ 0

    /** @brief The same in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ActuatorInverse<N, U> as() const {
        return convert<T, U>(*this);
    }

    /** @brief Whether every number is finite, both columns increase strictly, and the dead zone holds 0. */
    [[nodiscard]] constexpr bool valid() const {
        bool ok = damp::isfinite(lower) && lower <= T{0} && damp::finite_non_negative(upper) && damp::finite_non_negative(step_width);
        for (size_t i = 0; i < N; ++i) {
            ok = ok && damp::isfinite(command[i]) && damp::isfinite(output[i]) && (i == 0 || (command[i] > command[i - 1] && output[i] > output[i - 1]));
        }
        return ok;
    }

    /** @brief Whether the bounded ends of @p limits, in the actuator's unit, are commands the curve covers: up to its ends past the dead zone's edges, which a soft inverse comes just short of. */
    [[nodiscard]] constexpr bool spans(const Bounds<1, T>& limits) const {
        if constexpr (N > 0) {
            const T one = inverse_deadband(sign * command[0], lower, upper);
            const T other = inverse_deadband(sign * command[N - 1], lower, upper);
            const T tol = T{8} * eps<T>() * damp::max(damp::abs(one), damp::abs(other));
            const T unbounded = damp::numeric_limits<T>::max() / T{4};
            return (limits.lower(0) <= -unbounded || limits.lower(0) >= damp::min(one, other) - tol) && (limits.upper(0) >= unbounded || limits.upper(0) <= damp::max(one, other) + tol);
        } else {
            static_cast<void>(limits);
            return true;
        }
    }

    /** @brief What the actuator can give of @p v: inside the curve's outputs. */
    [[nodiscard]] constexpr T within(T v) const {
        if constexpr (N > 0) {
            return damp::clamp(v, output[0], output[N - 1]);
        } else {
            return v;
        }
    }

    /** @brief The command that gives within(@p v). */
    [[nodiscard]] constexpr T command_for(T v) const {
        T x = v;
        if constexpr (N > 0) {
            x = sign * between(output, command, v);
        }
        return (step_width > T{0}) ? inverse_deadband_soft(x, (x > T{0}) ? upper : lower, step_width) : inverse_deadband(x, lower, upper);
    }

    /** @brief What the actuator gives at the command @p u: inside the dead zone, what the curve gives at 0. */
    [[nodiscard]] constexpr T output_at(T u) const {
        const T x = deadband(u, lower, upper);
        if constexpr (N > 0) {
            return between(command, output, sign * x);
        } else {
            return x;
        }
    }

private:
    /** @brief The line through the points (@p xs, @p ys) at @p x, which is held inside them. */
    [[nodiscard]] static constexpr T between(const ColVec<N, T>& xs, const ColVec<N, T>& ys, T x) {
        const T      at = damp::clamp(x, xs[0], xs[N - 1]);
        const size_t i = lut_segment(xs, at);
        return lerp(ys[i], ys[i + 1], inverse_lerp(xs[i], xs[i + 1], at));
    }
};

/** @brief The points of the curve of a command that goes to its actuator as it is, in place of a number of them. */
inline constexpr size_t kNoInverse = static_cast<size_t>(-1);

/** @brief The inverses of a law's actuators, by the points of their curves @p N: one, or one for each command, none where it goes out as it is (kNoInverse). */
template<typename T, size_t... N>
struct actuator_inverses {
    using type = ChannelValues<damp::conditional_t<N == kNoInverse, NoPart, ActuatorInverse<(N == kNoInverse ? size_t{0} : N), T>>...>; ///< One for each command
};

/** @brief One. */
template<typename T, size_t N>
struct actuator_inverses<T, N> {
    using type = ActuatorInverse<N, T>; ///< The inverse
};

/** @brief Whether the inverse @p map is valid, one that is none too. */
template<typename Map>
[[nodiscard]] constexpr bool inverse_valid(const Map& map) {
    if constexpr (damp::is_same_v<Map, NoPart>) {
        static_cast<void>(map);
        return true;
    } else {
        return map.valid();
    }
}

/** @brief Whether the inverse @p map spans the limits @p limits of its command, one that is none too. */
template<typename Map, typename T>
[[nodiscard]] constexpr bool inverse_spans(const Map& map, const Bounds<1, T>& limits) {
    if constexpr (damp::is_same_v<Map, NoPart>) {
        static_cast<void>(map);
        static_cast<void>(limits);
        return true;
    } else {
        return map.spans(limits);
    }
}

/** @brief Whether the inverse of every command in @p maps is valid. */
template<typename Maps, size_t... I>
[[nodiscard]] constexpr bool inverses_valid(const Maps& maps, damp::index_sequence<I...> /*commands*/) {
    return (inverse_valid(at_channel<I>(maps)) && ...);
}

/** @brief Whether the inverse of every command in @p maps spans its limits. */
template<typename Maps, size_t NU, typename T, size_t... I>
[[nodiscard]] constexpr bool inverses_span(const Maps& maps, const Bounds<NU, T>& limits, damp::index_sequence<I...> /*commands*/) {
    return (inverse_spans(at_channel<I>(maps), channel_box(limits, I)) && ...);
}

} // namespace detail

namespace design::detail {
using ::damp::detail::actuator_inverses;
using ::damp::detail::ActuatorInverse;
using ::damp::detail::inverses_span;
using ::damp::detail::inverses_valid;
using ::damp::detail::kNoInverse;
} // namespace design::detail

namespace design {

/**
 * @brief Gives the curve of an actuator whose gain varies: what it does, in the law's unit, at each of its own commands.
 *
 * Use it on `design::actuator_map` for a valve's flow against its coil current, a fan's thrust against its duty,
 * or a heater's power against its firing angle. Take the points from the data sheet or a bench test. Between
 * them the curve is a straight line, and past its ends the actuator is not commanded.
 *
 * The commands increase strictly. The outputs increase strictly too, or decrease strictly, as those of a
 * normally open valve do: the law then asks for a flow as before, and the command falls as it rises. A flat
 * piece has no inverse. Where it is a dead zone around 0, leave it out of the curve, count `.command` from its
 * edges, and give the edges as a `DeadZone`.
 *
 * The number of points comes from the braces, the same in both, two at least. A law with several commands takes a
 * `design::per_channel` of curves, one for each actuator.
 *
 * @code
 * constexpr design::ActuatorCurve kValve{.command = {0.0, 0.4, 0.8, 1.2}, .output = {0.0, 8.0, 21.0, 30.0}}; // [A], [L/min]
 * @endcode
 *
 * @tparam N The number of points
 * @tparam T The points' scalar
 */
template<size_t N, typename T = double>
struct ActuatorCurve {
    static_assert(N >= 2, "ActuatorCurve{.command = {...}, .output = {...}} has two points at least.");
    static constexpr size_t points = N;      ///< The number of points
    using option_kind = kind::ActuatorCurve; ///< Design option kind
    T command[N]{};                          ///< The actuator's commands, in its own unit, strictly increasing
    T output[N]{};                           ///< What it gives at each, in the law's unit, strictly increasing or strictly decreasing
};

/** @brief ActuatorCurve{.command = {…}, .output = {…}}: the number of points and the scalar from the braces, double for integers. */
template<size_t N, typename C, typename O>
ActuatorCurve(C (&&)[N], O (&&)[N]) -> ActuatorCurve<N, damp::conditional_t<damp::is_integral_v<decltype(C{} + O{})>, double, decltype(C{} + O{})>>;

/**
 * @brief Gives the edges of an actuator's dead zone, the commands around 0 that do not move it.
 *
 * Use it on `design::actuator_map` for the overlap of a valve's spool, or a motor's voltage below its static
 * friction. A positive command goes out raised by `.upper`, a negative one lowered by `.lower`, and 0 goes out as 0.
 *
 * The command then jumps across the zone each time the law's changes sign, which wears an actuator that rests
 * near 0 under a noisy law. A `.step_width` above 0 makes the jump a smooth step, about that wide: within it
 * the actuator gives less than the law asks for. Far from 0 the command comes short of the edge's whole step
 * by about w²/(2x²) of it at x past the edge, w the width: at the end of a curve to 1.0 past an edge at 0.2, with a
 * width of 0.05, 1.19975. The limits are the actuator's all the same, 1.2.
 *
 * A law with several commands takes a `design::per_channel` of dead zones, one for each actuator.
 *
 * @tparam T The edges' scalar
 */
template<typename T = double>
struct DeadZone {
    using option_kind = kind::DeadZone;    ///< Design option kind
    T                        lower{};      ///< The lower edge, in the actuator's unit, ≤ 0 (0 when left out)
    T                        upper{};      ///< The upper edge, in the actuator's unit, ≥ 0 (0 when left out)
    damp::type_identity_t<T> step_width{}; ///< How wide the step across it is, in the actuator's unit (0: a jump)
};

/**
 * @brief Holds a law's design, the actuator's inverse after it, and the actuator's limits, checked together.
 *
 * It deploys as a `Law`, as the law's design does. A loop that reads the law alone, such as
 * `design::loop_margins(plant, res.law)`, takes `law`.
 *
 * @tparam T     The law's scalar
 * @tparam Inner The law's design
 * @tparam N     The number of points of the actuator's curve, 0 without one, or of each command's on a law with several
 */
template<typename T, typename Inner, size_t... N>
struct [[nodiscard]] ActuatorMapResult {
    static constexpr size_t parts = 1;                                  ///< The law
    static constexpr size_t kReferences = detail::references_of<Inner>; ///< The references the law takes
    static constexpr size_t kCommands = sizeof...(N);                   ///< The commands the law gives

    Inner                                             law{};                                   ///< The law's design
    typename detail::actuator_inverses<T, N...>::type map{};                                   ///< The actuator: command_for(v), its inverse, and output_at(u), itself, or one for each command
    detail::CommandLimits<T, kCommands>               limits{};                                ///< The actuator's limits, in its own unit
    T                                                 Ts{};                                    ///< [s] The sample period
    bool                                              success{false};                          ///< status == DesignStatus::ok
    DesignStatus                                      status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The law's design, part 0. */
    template<size_t I>
        requires(I < parts)
    [[nodiscard]] constexpr const auto& part() const {
        return law;
    }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        ActuatorMapResult<U, decltype(damp::as<U>(law)), N...> out = detail::convert<T, U>(*this);
        const bool                                             runs = detail::inverses_valid(out.map, damp::make_index_sequence<kCommands>{}); // two points may meet in U
        return detail::set_composite_status(out, (status == DesignStatus::ok && !runs) ? DesignStatus::invalid_parameter : status);
    }
};

namespace detail {

/** @brief The options design::actuator_map takes. */
using actuator_map_options = option_set<kind::ActuatorCurve, kind::DeadZone, kind::ActuatorLimits, kind::ActuatorRateLimits>;

/** @brief Whether the options @p Opts say what the actuator does: its curve, its dead zone, or both. */
template<typename... Opts>
inline constexpr bool actuator_mapped = option_count<kind::ActuatorCurve, Opts...> + option_count<kind::DeadZone, Opts...> > 0;

/** @brief The inverse of the actuator that @p opts describe, in the scalar @p T, its curve with both columns increasing. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr auto actuator_inverse(const Opts&... opts) {
    constexpr size_t N = [] {
        if constexpr (option_count<kind::ActuatorCurve, Opts...> > 0) {
            return option_t<kind::ActuatorCurve, void, Opts...>::points;
        } else {
            return size_t{0};
        }
    }();
    ActuatorInverse<N, T> out{};
    if constexpr (N > 0) {
        const auto& curve = the<kind::ActuatorCurve>(opts...);
        const bool  rises = curve.output[N - 1] > curve.output[0];
        out.sign = rises ? T{1} : T{-1};
        for (size_t i = 0; i < N; ++i) {
            const size_t from = rises ? i : N - 1 - i;
            out.command[i] = out.sign * static_cast<T>(curve.command[from]);
            out.output[i] = static_cast<T>(curve.output[from]);
        }
    }
    if constexpr (option_count<kind::DeadZone, Opts...> > 0) {
        const auto& zone = the<kind::DeadZone>(opts...);
        out.lower = static_cast<T>(zone.lower);
        out.upper = static_cast<T>(zone.upper);
        out.step_width = static_cast<T>(zone.step_width);
    }
    (static_cast<void>(opts), ...);
    return out;
}

/** @brief The @p I-th command's part of the option of the kind @p Kind among @p opts: a per_channel's, or the option itself on a law with one command, and Through without one. */
template<typename Kind, size_t I, typename... Opts>
[[nodiscard]] constexpr auto actuator_part(const Opts&... opts) {
    if constexpr (option_count<Kind, Opts...> == 0) {
        (static_cast<void>(opts), ...);
        return Through{};
    } else {
        const auto given = the<Kind>(opts...);
        return part_of_channel<I>(given);
    }
}

/** @brief The curve's points of the @p I-th command's actuator, as @p Opts describe it: 0 with a dead zone alone, and kNoInverse with neither. */
template<size_t I, typename... Opts>
inline constexpr size_t actuator_points = [] {
    using Curve = decltype(actuator_part<kind::ActuatorCurve, I>(damp::declval<const Opts&>()...));
    using Zone = decltype(actuator_part<kind::DeadZone, I>(damp::declval<const Opts&>()...));
    if constexpr (OptionOf<Curve, kind::ActuatorCurve>) {
        return Curve::points;
    } else {
        return OptionOf<Zone, kind::DeadZone> ? size_t{0} : kNoInverse;
    }
}();

/** @brief The @p I-th command's inverse, as @p opts describe its actuator: none where they say nothing of it. */
template<typename T, size_t I, typename... Opts>
[[nodiscard]] constexpr auto inverse_of_command(const Opts&... opts) {
    if constexpr (actuator_points<I, Opts...> == kNoInverse) {
        (static_cast<void>(opts), ...);
        return NoPart{};
    } else {
        return actuator_inverse<T>(actuator_part<kind::ActuatorCurve, I>(opts...), actuator_part<kind::DeadZone, I>(opts...));
    }
}

/** @brief The design of design::actuator_map on the law @p law, each command's inverse as @p opts describe it. */
template<typename Inner, size_t... I, typename... Opts>
[[nodiscard]] constexpr auto mapped_law(const Inner& law, damp::index_sequence<I...> /*commands*/, const Opts&... opts) {
    using T = design_scalar_t<Inner>;
    using Result = ActuatorMapResult<T, Inner, actuator_points<I, Opts...>...>;

    Result     out{.law = law, .map = decltype(Result::map){inverse_of_command<T, I>(opts...)...}, .limits = command_limits_of<sizeof...(I), T>(opts...), .Ts = law_period(law)};
    const bool fits = inverses_valid(out.map, damp::index_sequence<I...>{}) && out.limits.valid() && inverses_span(out.map, out.limits.actuator, damp::index_sequence<I...>{});
    return set_composite_status(out, fits ? DesignStatus::ok : DesignStatus::invalid_parameter);
}

/** @brief check_channels of what @p Opts say of the actuators: the curves, the dead zones, or both. */
template<size_t N, typename... Opts>
consteval bool check_actuators() {
    bool fits = true;
    if constexpr (option_count<kind::ActuatorCurve, Opts...> > 0) {
        fits = fits && check_channels<N, option_t<kind::ActuatorCurve, void, Opts...>>();
    }
    if constexpr (option_count<kind::DeadZone, Opts...> > 0) {
        fits = fits && check_channels<N, option_t<kind::DeadZone, void, Opts...>>();
    }
    return fits;
}

} // namespace detail

/**
 * @brief Designs a law that commands an actuator through the inverse of its dead zone and its gain curve, inside the actuator's own limits.
 *
 * Puts the inverse of an actuator's dead zone, of its curve, or of both after a law. The law asks in its own
 * unit, such as a flow or a force, and the tick returns the actuator's command, such as a coil current or a duty,
 * so the law sees an actuator with a gain of 1. The limits are the actuator's, in its own unit. When one holds
 * the command, the law is told what the actuator gives there, in the law's unit, so its integral does not wind up.
 *
 * The law is any SISO law, an LQ law, an MPC, or a law with a filter, a feedforward, or terms beside it. On one with
 * several commands, list a curve, a dead zone, or both for each with `design::per_channel`, and `design::Through{}`
 * where an actuator has none. Put the map last: a filter or an added term after it would work in
 * the actuator's unit, across the curve, and `design::series`, `design::augment`, and `design::feedforward`
 * refuse such a law.
 *
 * The design of the law does not see the actuator. Where the curve and the edges are exact there is nothing
 * to see. Where they are off, the loop gain is off by the ratio of the slopes, the real curve's over the given
 * one's, at the point the actuator works at: leave that much gain margin. A plant whose own gain
 * varies over its range takes `design::schedule`.
 *
 * @code
 * constexpr double kTs = 1e-2;
 * constexpr auto   kFlow = design::pid(design::Parallel{.Kp = 4.0, .Ki = 10.0}, kTs); // asks for a flow [L/min]
 * constexpr auto   kValve = design::actuator_map(kFlow,
 *                                                design::ActuatorCurve{.command = {-1.0, -0.5, 0.0, 0.5, 1.0}, .output = {-30.0, -10.0, 0.0, 10.0, 30.0}},
 *                                                design::DeadZone{.lower = -0.2, .upper = 0.2},
 *                                                design::ActuatorLimits{.lower = -1.1, .upper = 1.1}); // the coil's current [A]
 *
 * static constinit Law<kValve, float> valve; // the law, the curve, and the limits are constants of the type
 * float amps = valve.step(r, y);             // each period: the PID, the inverse, the clamp
 *
 * // An LQI of two actuators: a curve and a dead zone on the first, a dead zone alone on the second
 * constexpr auto kValves = design::actuator_map(kLqi, design::per_channel(kCurve, design::Through{}), design::per_channel(kZone, kOtherZone),
 *                                               design::ActuatorLimits{.lower = {-1.1, -2.0}, .upper = {1.1, 2.0}});
 * @endcode
 *
 * @par Options
 * - `ActuatorCurve`: give it, a `DeadZone`, or both. With both, the curve's commands are counted from the dead
 *   zone's edges: a valve that opens at 0.2 A and is fully open at 1.2 A has a curve that ends at 1.0 A. On a law with
 *   several commands, give a `design::per_channel` of them, one for each.
 * - `DeadZone`: without a curve, the law asks in the actuator's unit already, past the dead zone. On a law with several
 *   commands, give a `design::per_channel` of them, one for each.
 * - `ActuatorLimits`: the actuator's, in its own unit, dead zone included. Give them here and not to the law. An MPC
 *   plans over limits of its own, in its unit, so give it both.
 * - `ActuatorRateLimits`: the actuator's, in its own unit per second. A step across a dead zone takes time under them.
 *
 * It takes no `Require`: one on the law's own design covers the loop that runs, where the curve and the edges are the
 * actuator's. Ask it for a `.gain_margin_db` that covers what they are off by.
 *
 * @par Errors
 * - `invalid_parameter`: the curve's commands do not increase strictly, its outputs are not strictly monotonic,
 *   a limit is past the curve's ends, a dead zone does not hold 0, a limit is not a box, or a number is not finite.
 * - Any status of the law's design that failed.
 *
 * @par Algorithm
 * With @f$g@f$ the curve and @f$d@f$ the dead zone, the actuator gives @f$g(d(u))@f$. For the law's
 * @f$v@f$, held inside the curve's outputs, the command is @f$u = d^{-1}(g^{-1}(v))@f$: the points are read
 * with their columns exchanged, so @f$g(g^{-1}(v)) = v@f$ to rounding, and the dead zone's edge is added.
 * Where the command that went out, @f$u_s@f$, is another one, the law is told that the plant received @f$g(d(u_s))@f$.
 *
 * @param law  The design of the law
 * @param opts Trailing options, in any order, at most one of each kind, and a curve or a dead zone among them
 * @return An @ref ActuatorMapResult, which holds the law's design, the inverse, and the limits
 *
 * @see "Adaptive Control of Systems with Actuator and Sensor Nonlinearities" (Tao & Kokotović, 1996): the inverse of a dead zone ahead of the actuator
 */
template<typename LawDesign, typename... Opts>
[[nodiscard]] constexpr auto actuator_map(const LawDesign& law, const Opts&... opts) {
    using Inner = detail::design_alone_t<LawDesign>;
    constexpr size_t kCommands = detail::stage_commands<Inner>;
    constexpr bool   kLaw = kCommands > 0;
    constexpr bool   kMap = detail::actuator_mapped<Opts...>;
    detail::check_map_last<Inner>();
    static_assert(
        kLaw || detail::has_actuator_map<Inner>,
        "design::actuator_map(law, opts...) takes a law's design first: a SISO law's, an LQ law's, an MPC's, or a composite law's."
    );
    static_assert(
        kMap,
        "design::actuator_map(law, opts...) inverts what its options describe: give it an ActuatorCurve{.command = {...}, .output = {...}}, "
        "a DeadZone{.lower = ..., .upper = ...}, or both, and on a law with several commands design::per_channel of either, one for each."
    );
    detail::check_command_options<kCommands, detail::actuator_map_options, Opts...>();
    if constexpr (kLaw && kMap) {
        if constexpr (detail::check_actuators<kCommands, Opts...>()) {
            return detail::mapped_law(detail::design_alone(law), damp::make_index_sequence<kCommands>{}, opts...);
        } else {
            return ActuatorMapResult<double, Inner, 0>{}; // the message says why: nothing further
        }
    } else {
        return ActuatorMapResult<double, Inner, 0>{}; // the message says why: nothing further
    }
}

} // namespace design

namespace detail {

/** @brief What an actuator's map reads of its design: the inverse, or each command's, and the period. */
template<typename Map, typename T, SisoShape Siso = SisoShape{}>
struct ActuatorMapSet {
    static constexpr SisoShape siso = Siso;            ///< The limits held
    static constexpr Checked   checked = Siso.checked; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true
    using Stage = Map;                                 ///< What the stage reads (StagedComposite)

    Map map{}; ///< The actuator's inverse, or each command's
    T   Ts{};  ///< [s] The sample period

    /** @brief The set of the design @p res, whose curves have as many points: nullopt for a curve whose points meet in T. */
    template<typename R>
        requires damp::is_same_v<decltype(damp::as<T>(damp::declval<const R&>().map)), Map>
    [[nodiscard]] static constexpr damp::optional<ActuatorMapSet> of(const R& res) {
        const ActuatorMapSet set{.map = damp::as<T>(res.map), .Ts = static_cast<T>(res.Ts)};
        return inverses_valid(set.map, damp::make_index_sequence<R::kCommands>{}) ? damp::optional{set} : damp::nullopt;
    }
};

} // namespace detail

/**
 * @brief Runs a law and the inverse of its actuator's dead zone and curve, inside the actuator's limits, as `design::actuator_map` designs them.
 *
 * Call it as you call the law: `step(…)` with the arguments of the law's own `step`, `step(r, y)` on a SISO
 * law and `step(r, x)` on an LQI. It returns the actuator's command, in the actuator's unit, and on a law with several
 * commands a `ColVec` of them.
 *
 * @code
 * static constinit Law<kValve, float> valve; // kValve = design::actuator_map(kFlow, design::ActuatorCurve{…}, …)
 * float amps = valve.step(r, y);             // each period: the coil's current, inside the limits
 * float flow = valve.output_at(amps);        // what the valve gives there, to plot
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(…) | one tick: the law, the inverse, then the limits |
 * | track(u, …) | in place of `step` while another source drives the actuator, u in its unit |
 * | back_calculate(u_sat, u_ff) | records the command the actuator received, in its unit, where a stage after the limits changed it |
 * | actuator_limits(), actuator_rate_limits() | the actuator's limits, in its unit; the law's own are `law().actuator_limits()` |
 * | set_limits(opts...) | changes the limits given, and keeps the other; refuses limits past the curve's ends |
 * | last_command() | the last command returned, in the actuator's unit |
 * | saturated() | whether that command is at a limit, on it or on its rate, on one of its channels |
 * | last_status() | what the law's filter did with the last reading (`UpdateStatus`), on a law that runs on one |
 * | output_at(u) | what the actuator gives at the command u, in the law's unit |
 * | operating_point(), set_operating_point(op) | the law's point, in the law's unit, and moves it |
 * | valid(), sample_time() | whether the law runs; its sample period |
 * | reset() | the law at rest |
 * | set_gains(res) | installs another design of `design::actuator_map` with as many points, or nothing |
 * | law() | the law, with its own functions |
 *
 * @par Anti-windup
 * The law learns once a tick what the actuator gave, at the start of the next `step` or with
 * `back_calculate`. Between the two, `law().i_term()` still shows the integral before that. An estimator in the
 * law takes what the actuator gave as the plant's input.
 *
 * @par Handing over
 * With `track(u, …)` the law tracks what the actuator gives at u, so the next `step` at the same arguments
 * starts from u. From a u inside the dead zone it starts from 0, where the actuator gives the same.
 *
 * @see design::actuator_map
 *
 * @tparam T     Scalar type, float or double
 * @tparam Store Where the design and the limits live, set by `Law<kRes, T>` or deduced from the design
 */
template<typename T, typename Store>
class ActuatorMap : public detail::StagedComposite<ActuatorMap<T, Store>, T, Store, 1, typename Store::Set::Stage> {
    using Core = detail::StagedComposite<ActuatorMap, T, Store, 1, typename Store::Set::Stage>;
    friend Core;                  // the stage: the inverse on each command
    friend struct detail::Access; // set_limits, on the map's take_limits
    using Inner = Core::Inner;    ///< The law
    using Given = Core::Given;    ///< An input as an argument

    static constexpr bool kSiso = Core::kSiso; ///< The law's tick is step(r, y)

    using Channels = damp::make_index_sequence<Core::kCommands>;

public:
    using Command = Core::Command; ///< The command: a number on a law with one, else a ColVec

    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`. */
    constexpr ActuatorMap() { this->rest(); }

    /** @brief Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`. */
    template<detail::composite_result R>
    constexpr ActuatorMap(const R& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Core(result) {
        this->rest();
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick, the law, the inverse, and the limits, and returns the actuator's command.
     *
     * @param m What the law's own `step` takes: r and y, or y_ref and x. A SISO law's `step(r, y, dt)` is not here.
     * @return The command in the actuator's unit, inside its limits: a number, or a `ColVec` on a law with several; 0 on a law that is not `valid()`
     */
    template<typename... M>
        requires((!kSiso || sizeof...(M) == 2) && requires(Inner& in, const M&... m) { in.step(m...); })
    [[nodiscard]] constexpr Command step(const M&... m) {
        if (!this->valid()) {
            return Command{};
        }
        this->settle();
        const Command asked = law().step(m...);
        const Command out = this->staged(asked);
        this->pending_ = true;
        return this->cmd_.emit(out);
    }

    /**
     * @brief Takes the place of `step(…)` while another source drives the actuator, so that the next command
     *        starts from @p u.
     *
     * @param u The command applied, in the actuator's unit
     * @param m What the law's own `track` takes after its u: r and y, or y_ref and x
     */
    template<typename... M>
        requires((!kSiso || sizeof...(M) == 2) && requires(Inner& in, Given u, const M&... m) { in.track(u, m...); })
    constexpr void track(Given u, const M&... m) {
        if (!this->valid()) {
            return;
        }
        this->settle();
        const Command asked = this->holding(u);
        law().track(asked, m...);
        this->handed_over(u, asked);
    }

    // ---- parts --------------------------------------------------------------------------

    using Core::law;

    /**
     * @brief Returns what the actuator gives at the command @p u, in the law's unit.
     *
     * Inside a dead zone that is what the curve gives at 0: 0 for a curve through the origin or none, and the
     * whole flow for a normally open valve.
     */
    [[nodiscard]] constexpr Command output_at(Given u) const { return outputs_at(u, Channels{}); }

private:
    /** @brief The inverse of the @p I-th command's actuator. */
    template<size_t I>
    [[nodiscard]] constexpr decltype(auto) map() const {
        return detail::at_channel<I>(this->data().map);
    }

    /** @brief Puts @p lim in force, or refuses it, as a limit past the curve's ends is: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const detail::CommandLimits<T, Core::kCommands>& lim)
        requires requires(Core& core) { detail::Access::take_limits(core, lim); }
    {
        return detail::inverses_span(this->data().map, lim.actuator, Channels{}) && detail::Access::take_limits(static_cast<Core&>(*this), lim);
    }

    /** @brief What the @p I-th actuator gives at the command @p u. */
    template<size_t I>
    [[nodiscard]] constexpr T one_output(T u) const {
        if constexpr (Core::template kPasses<I>) {
            return u;
        } else {
            return map<I>().output_at(u);
        }
    }

    /** @brief What the actuators give at the commands @p u. */
    template<size_t... I>
    [[nodiscard]] constexpr Command outputs_at(const Command& u, damp::index_sequence<I...> /*commands*/) const {
        return Command{one_output<I>(detail::at_channel<I>(u))...};
    }

    /** @brief The @p I-th actuator's command for what the law asks of it, @p asked. */
    template<size_t I>
    [[nodiscard]] constexpr T ahead(T asked) {
        auto& last = this->template record<I>();
        last.asked = asked;
        last.out = map<I>().command_for(asked);
        return last.out;
    }

    /** @brief What the law asks at the @p I-th actuator's command @p held. */
    template<size_t I>
    [[nodiscard]] constexpr T behind(T /*u*/, T held) {
        auto& last = this->template record<I>();
        last = {.asked = map<I>().output_at(held), .out = held};
        return last.asked;
    }

    /**
     * @brief What the law is told of its @p I-th command: what the actuator gave at @p u_sat, @p u_ff of it added after
     *        the map: what the law asked for, where nothing cut the command, past the rounding of the sum
     */
    template<size_t I>
    [[nodiscard]] constexpr detail::Told<T> told(T u_sat, T u_ff) {
        const auto& last = this->template record<I>();
        const T     sent = u_sat - u_ff;
        const T     tol = T{4} * eps<T>() * (damp::abs(u_sat) + damp::abs(u_ff));
        const T     at_sent = map<I>().output_at(sent);
        const T     given = (damp::abs(sent - last.out) > tol) ? at_sent : map<I>().within(last.asked);
        const T     added = (u_ff == T{0}) ? T{0} : map<I>().output_at(u_sat) - at_sent; // 0 on every tick: one curve read less
        return {.u_sat = given + added, .u_ff = added};
    }

    /** @brief The @p I-th actuator's command for the law's at rest, @p asked. */
    template<size_t I>
    [[nodiscard]] constexpr T start(T asked) {
        return ahead<I>(asked);
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T, typename Inner, size_t... N>
ActuatorMap(const design::ActuatorMapResult<T, Inner, N...>&)
    -> ActuatorMap<T, detail::dense_composite_store_t<design::ActuatorMapResult<T, Inner, N...>, T, detail::ActuatorMapSet<typename detail::actuator_inverses<T, N...>::type, T>>>;

namespace detail {

/** @brief A law with its actuator's inverse after it deploys as ActuatorMap. */
template<typename U, typename Inner, size_t... N>
struct law_family<design::ActuatorMapResult<U, Inner, N...>> : composite_family {
    template<typename T>
    using Inverses = actuator_inverses<T, N...>::type; ///< The actuators' inverses
    template<const auto& Res, typename T, typename Gains>
    using runtime = ActuatorMap<T, composite_store_t<Res, T, Gains, ActuatorMapSet<Inverses<T>, T>>>; ///< The runtime on a gain store
    /** @brief The inverse, on the design's limits. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return ActuatorMapSet<Inverses<T>, T, siso_shape_of(Res)>::of(Res);
    }
};

} // namespace detail

} // namespace damp
