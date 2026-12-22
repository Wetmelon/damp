// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file siso_command.hpp
 * @brief A one-input law's command: its limits (ActuatorLimits, ActuatorRateLimits), the clamp of each
 *        tick's command into them, and the record of the last command and of the input applied,
 *        the base of the next move, beside what its last tick did (TickStatus), and the operating point the
 *        command is about, where the design has one. Every SISO law holds one.
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/** @brief Which of a SISO law's command optional members an Off stands in for (Off, maybe). */
enum class SisoSlot : uint8_t {
    siso_actuator,      ///< SisoCommand's box on u (a design without an ActuatorLimits)
    siso_actuator_rate, ///< SisoCommand's box on u's rate (a design without an ActuatorRateLimits)
    siso_move_base,     ///< SisoCommand's base of the next move (no move limit held)
    siso_point,         ///< SisoCommand's operating point (a design about none, or one whose point is the type's)
    siso_design_point,  ///< A SISO result's operating_point (a design about none)
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::SisoSlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp {
namespace detail {

/**
 * @brief What every SISO law's structure says of its command and its design: which limits it holds,
 *        and whether its design was checked when the program was built
 *
 * The runtime holds both limits and checks its design at run time, the default. A `constexpr`
 * design's Law<kRes, T> and its ::Tunable take it from the design (siso_shape_of): a limit the
 * design leaves out (an ActuatorLimits or ActuatorRateLimits that bounds nothing, or none) is no code and
 * no RAM, and set_limits refuses to add it (false, nothing changed). Their design is checked where
 * the Law is declared, so valid() is true with no flag and no branch (Validity).
 */
struct SisoShape {
    bool    actuator{true};                ///< The ActuatorLimits' box on u
    bool    actuator_rate{true};           ///< The ActuatorRateLimits' box on u's rate, and its move a tick
    bool    point{false};                  ///< The operating point the law works about: only on a design about one
    Checked checked{Checked::at_run_time}; ///< Where its design is checked: where its Law is declared, a `constexpr` design's, valid() true
};

/** @brief Whether the SISO design @p R is about an operating point: its result holds the loop's u_op and y_op. */
template<typename R>
inline constexpr bool siso_about_point = requires(const R& r) { r.operating_point.u(0); r.operating_point.y(0); };

/** @brief The shape of the `constexpr` SISO design @p r: the boxes that bound something and its operating point, checked. */
template<typename R>
[[nodiscard]] constexpr SisoShape siso_shape_of(const R& r) {
    return {
        .actuator = bounds_anything(r.limits.actuator),
        .actuator_rate = bounds_anything(r.limits.actuator_rate),
        .point = siso_about_point<R>,
        .checked = Checked::where_declared
    };
}

/** @brief The operating point a SISO law works about: the loop's input and output there. */
template<typename T>
struct SisoPoint {
    T u{T{0}}; ///< u_op, what the command adds to the law's own terms
    T y{T{0}}; ///< y_op, what a law that reads r or y alone (a PID) takes them less

    /** @brief The point as the user reads it back, `operating_point()`: a SISO law reads none of the plant's x. */
    [[nodiscard]] constexpr design::OperatingPoint<0, 1, 1, T> as_operating_point() const {
        return design::OperatingPoint<0, 1, 1, T>{.x = {}, .u = ColVec{u}, .y = ColVec{y}};
    }
};

/** @brief The operating point of the SISO design @p r in the law's scalar @p T, u_op and y_op; the origin for a design about none. */
template<typename T, typename R>
[[nodiscard]] constexpr SisoPoint<T> siso_point_of(const R& r) {
    if constexpr (siso_about_point<R>) {
        return {.u = static_cast<T>(r.operating_point.u(0)), .y = static_cast<T>(r.operating_point.y(0))};
    } else {
        static_cast<void>(r);
        return {};
    }
}

/**
 * @brief The plant's point @p op as a SISO law's `set_operating_point` takes it: its `.u`, 0 when left
 *        out, and its `.y`, without which it does not compile; its `.x` unread. nullopt for an entry
 *        that is not finite.
 */
template<typename T, size_t GX, size_t GU, size_t GY, typename U>
[[nodiscard]] constexpr damp::optional<SisoPoint<T>> siso_point_given(const design::OperatingPoint<GX, GU, GY, U>& op) {
    static_assert(loop_point_fits<GU, GY>, "A single-loop law's point is the loop's input and output: give .y, one entry, as linearize's point holds it, and .u one, or none for 0.");
    if (!point_finite(op)) {
        return damp::nullopt;
    }
    SisoPoint<T> point{.y = static_cast<T>(op.y(0))};
    if constexpr (GU == 1) {
        point.u = static_cast<T>(op.u(0));
    }
    return point;
}

/** @brief @p u inside @p law's limits on its command, where it reports them: what a composite's refused tick returns. */
template<typename T, typename L>
[[nodiscard]] constexpr T saturated_by(const L& law, T u) {
    if constexpr (requires { law.limits().actuator.saturate(u); }) {
        return law.limits().actuator.saturate(u);
    } else {
        static_cast<void>(law);
        return u;
    }
}

/**
 * @brief What a law's last tick did, its last_status(), and the one check of every tick's arguments
 *        (#585): a NaN or ±Inf among them refuses the tick
 *
 * A refused tick changes nothing in the law and returns its last command, clamped into the limits in
 * force. Taken into an integral, a NaN would stay there: under -ffast-math the clamp turns it into a
 * limit, which the integral then holds for good.
 *
 * takes() reads each argument's own bits. One test of the error r − y, which the law forms anyway,
 * would not do: where a caller holds the reference at the reading, step(y, y), -ffast-math folds
 * y − y to 0 (g++ after its own fence too), and a NaN reading passes for a good one.
 *
 * A back_calculate belongs to the tick before it (reports()): after a refused one it records nothing,
 * as that command's clamp was reported on its own tick, and it leaves the status refused for the
 * caller to read after both.
 */
class TickStatus {
public:
    /** @brief Whether the tick runs, @p ok, kept as its status. */
    [[nodiscard]] constexpr bool runs(bool ok) {
        last_ = ok ? UpdateStatus::ok : UpdateStatus::refused;
        return ok;
    }

    /** @brief Whether the tick on @p x runs: every one finite, by its bits. */
    template<typename... X>
    [[nodiscard]] constexpr bool takes(X... x) {
        return runs((damp::isfinite(x) && ...));
    }

    /** @brief Whether a back_calculate(@p u_sat, @p u_ff) is recorded: both finite, and the tick before it not refused. */
    template<typename T>
    [[nodiscard]] constexpr bool reports(T u_sat, T u_ff) {
        return last_ == UpdateStatus::ok && takes(u_sat, u_ff);
    }

    /** @brief The last tick's status. */
    [[nodiscard]] constexpr UpdateStatus last() const { return last_; }

    /** @brief No tick has run. */
    constexpr void reset() { last_ = UpdateStatus::ok; }

private:
    UpdateStatus last_{UpdateStatus::ok}; ///< Taken, or refused
};

/** @brief Whether @p law runs: its valid(), or true for a law without one. */
template<typename L>
[[nodiscard]] constexpr bool runs(const L& law) {
    if constexpr (ReportsValidity<L>) {
        return law.valid();
    } else {
        static_cast<void>(law);
        return true;
    }
}

/** @brief The command @p law last gave, its last_command(), which at rest is where its first move starts (u_op about a point); 0 for a law that reports none. */
template<typename T, typename L>
[[nodiscard]] constexpr T last_command_of(const L& law) {
    if constexpr (ReportsCommand<L, T>) {
        return static_cast<T>(law.last_command());
    } else {
        static_cast<void>(law);
        return T{0};
    }
}

/** @brief Whether the law @p L holds a limit on its command: its holds_actuator_limit, or true for a law that does not say (detail::Access). */
template<typename L>
inline constexpr bool holds_actuator_limit_v = Access::holds_actuator_limit<L>;

/** @brief Whether the law @p L holds a limit on its command's move: its holds_move_limit, or true for a law that does not say (detail::Access). */
template<typename L>
inline constexpr bool holds_move_limit_v = Access::holds_move_limit<L>;

/**
 * @brief A `constexpr` SISO design's limits as constants of the type: what its Law<kRes, T>
 *        reads in place of limit members, in the runtime's scalar
 *
 * The command's box, its rate's box and the move a tick at the design's T_s, and the boxes of the
 * family's own memory where its result has one (a PID's integral, a PR's resonant sum, an ESC's
 * operating point; unbounded where it has none). A box the design leaves out stays unbounded, and
 * the law holds no clamp for it either (SisoShape). That Law has no set_limits: the limits are the
 * type's, as its gains are.
 *
 * @tparam Res A SISO design's result, `constexpr`
 * @tparam T   The runtime's scalar
 */
template<const auto& Res, typename T>
struct ConstantSisoLimits {
    static constexpr auto         design = damp::as<T>(Res);         ///< The design, in the runtime's scalar
    static constexpr Bounds<1, T> actuator = design.limits.actuator; ///< The box on u (ActuatorLimits)
    static constexpr Bounds<1, T> actuator_rate = [] {
        if constexpr (requires { design.limits.actuator_rate; }) {
            return design.limits.actuator_rate;
        } else {
            return Bounds<1, T>{};
        }
    }(); ///< The box on u's rate, per second (ActuatorRateLimits)
    static constexpr Bounds<1, T> actuator_move = move_box(actuator_rate, design.Ts); ///< The box on one tick's move at T_s
    static constexpr Bounds<1, T> integral = [] {
        if constexpr (requires { design.limits.integral; }) {
            return design.limits.integral;
        } else {
            return Bounds<1, T>{};
        }
    }(); ///< A PID's I term's (AntiWindup::limits)
    static constexpr Bounds<1, T> integral_about = [] {
        if constexpr (requires { design.operating_point.u(0); }) {
            return bounds_less(integral, ColVec<1, T>{design.operating_point.u(0)});
        } else {
            return integral;
        }
    }(); ///< The same less u_op on a design about an operating point: what the I term, a deviation from u_op, is clamped into
    static constexpr Bounds<1, T> resonant = [] {
        if constexpr (requires { design.limits.resonant; }) {
            return design.limits.resonant;
        } else {
            return Bounds<1, T>{};
        }
    }(); ///< A PR's resonant sum's (AntiWindup::limits)
    static constexpr Bounds<1, T> operating_point = [] {
        if constexpr (requires { design.limits.operating_point; }) {
            return design.limits.operating_point;
        } else {
            return Bounds<1, T>{};
        }
    }(); ///< An ESC's operating point's (OperatingPointLimits)
    static constexpr SisoPoint<T> point = siso_point_of<T>(design); ///< The point a design about one works about, u_op and y_op
};

/** @brief Where a SISO law's limits are: members (void), the default. */
template<typename Gains>
struct fixed_limits {
    using type = void; ///< Members
};

/** @brief A `constexpr` design's Law's gain store names its limits' constants (ConstantSisoLimits): its Limits. */
template<typename Gains>
    requires requires { typename Gains::Limits; }
struct fixed_limits<Gains> {
    using type = Gains::Limits; ///< Constants of the type
};

/** @brief void where a SISO law's limits are members, else the constants of the type they are: its gain store's Limits (fixed_limits). */
template<typename Gains>
using fixed_limits_t = fixed_limits<Gains>::type;

/**
 * @brief A one-input law's command: the box on u, the box on its rate per second and on one tick's
 *        move at the law's period, the last command, the base of the next move, and what the last tick did
 *
 * Each tick the law hands its unclamped command u to @ref emit, which clamps it into u_prev plus
 * the move box, then into the actuator box, and records it: the command the law returns. The
 * fixed-rate tick, step(r, y), reads the move box formed once at the law's T_s (MoveLimit), where
 * the limit or the period was set; step(r, y, dt) hands its measured dt and forms its own,
 * actuator_rate·dt (move_bound), an unbounded end left unbounded. Where u_prev lies outside the actuator
 * box (after a limit change) the two boxes do not meet and the actuator box wins, as on an LQ law
 * (StateFeedbackCore) and an MPC. The law compares what emit returned with the u it asked for, so
 * its memory (an integral, resonators, a last section, an ESO) holds against the move limit as
 * against the actuator box, its own clamp as one reported after it: a PID's or a super-twisting
 * law's integral on the side @ref emit_with_side reads off that comparison, a PR's resonators on
 * the excess, a last section or an ESO on the value.
 *
 * u_prev, the base of the move, is the law's share of the input applied last tick: the command it
 * emitted, or, after a clamp downstream, what @ref applied records, u_sat − u_ff; after a
 * @ref hand_over, the u another source applied; 0 after construction and @ref reset, or u_op on a law
 * about an operating point, as an LQ law's and an MPC's held input. The rate is in u's units per second, as an ActuatorRateLimits is, and is
 * what actuator_rate() reads back; an unbounded end (∓max(), the default) is never passed, so no sum
 * with it is formed.
 *
 * About an operating point (SisoShape::point) it holds the point, and the limits, the last command,
 * and the base stay absolute. The law hands @ref absolute of its own terms to @ref emit, and takes a
 * command that comes from outside them (a clamp's, a track's) as its @ref deviation, formed once.
 * Without a point both are the command as it is.
 *
 * Its storage is the boxes @p Shape holds and the last command: the actuator box; the rate box per second,
 * its move at T_s and the base of the next move. A box @p Shape leaves out is no member and no clamp,
 * reads back unbounded, and set() refuses one that bounds something. The runtime holds both, and a
 * law without a move limit there runs the same clamp with the move box unbounded: comparisons that
 * never pass. With @p Fixed (a `constexpr` design's Law, ConstantSisoLimits) the boxes are
 * constants of the type: no RAM for them, and no set().
 *
 * @tparam T     Scalar
 * @tparam Shape The limits held (SisoShape): both on the runtime, a `constexpr` design's on its Law
 * @tparam Fixed void, the limits members; or the constants of the type they are (ConstantSisoLimits)
 */
template<typename T, SisoShape Shape = SisoShape{}, typename Fixed = void>
class SisoCommand {
    template<typename, SisoShape, typename>
    friend class SisoCommand;

    static constexpr bool kFixed = !damp::is_same_v<Fixed, void>;       ///< The limits are constants of the type
    static constexpr bool kActuatorMember = Shape.actuator && !kFixed;  ///< The box on u is a member
    static constexpr bool kRateMember = Shape.actuator_rate && !kFixed; ///< The box on u's rate and its move are members

    using Actuator = maybe<kActuatorMember, Bounds<1, T>, SisoSlot::siso_actuator>;    ///< The box on u, where held as a member
    using Rate = maybe<kRateMember, MoveLimit<1, T>, SisoSlot::siso_actuator_rate>;    ///< The box on its rate and move, where held as a member
    using Base = maybe<Shape.actuator_rate, T, SisoSlot::siso_move_base>;              ///< The base of the next move, where a move limit is held
    using Point = maybe<(Shape.point && !kFixed), SisoPoint<T>, SisoSlot::siso_point>; ///< The operating point, where held as a member

public:
    static constexpr bool holds_actuator = Shape.actuator;           ///< The box on u is held
    static constexpr bool holds_actuator_rate = Shape.actuator_rate; ///< The box on u's rate is held
    static constexpr bool holds_point = Shape.point;                 ///< The law works about an operating point

private:
    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Actuator actuator_{}; ///< The limits on u (ActuatorLimits; default unbounded): none where Shape leaves them out or they are the type's

    /**
     * @brief The limits on u's rate per second (ActuatorRateLimits; default unbounded) and on one
     *        tick's move at T_s: none where Shape leaves them out or they are the type's
     */
    [[no_unique_address]] Rate rate_{};

    T                           last_{};  ///< The last command emitted, or the u the last hand_over recorded
    [[no_unique_address]] Base  base_{};  ///< u_prev: the base of the next move, where a move limit is held
    [[no_unique_address]] Point point_{}; ///< The operating point: none on a design about none, or where it is the type's
    TickStatus                  tick_{};  ///< What the last tick did

public:
    // ---- constructors -------------------------------------------------------------------

    constexpr SisoCommand() = default;

    /**
     * @brief The limits @p actuator on u and @p actuator_rate on its move, per second, over the law's
     *        period @p Ts [s], nothing emitted yet; a box @p Shape leaves out is not kept (admits says
     *        whether it bounds nothing), and with @p Fixed none is: they are the type's
     */
    constexpr SisoCommand(const Bounds<1, T>& actuator, const Bounds<1, T>& actuator_rate, T Ts) : actuator_(held_actuator(actuator)), rate_(held_rate(actuator_rate, Ts)) {}

    /**
     * @brief The same command in another scalar, at its law's period @p Ts in it: the limits (an
     *        unbounded end stays one), the move box formed again at @p Ts, the last command and the base,
     *        and the operating point
     */
    template<typename U, SisoShape OtherShape, typename OtherFixed>
    constexpr SisoCommand(const SisoCommand<U, OtherShape, OtherFixed>& o, T Ts)
        : actuator_(held_actuator(damp::as<T>(o.actuator()))),
          rate_(held_rate(damp::as<T>(o.actuator_rate()), Ts)),
          last_(static_cast<T>(o.last())),
          base_(held_base(static_cast<T>(o.base()))),
          tick_(o.tick_) {
        if constexpr (Shape.point && !kFixed) {
            const auto from = o.point();
            point_ = {.u = static_cast<T>(from.u), .y = static_cast<T>(from.y)};
        }
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief The limits on u (unbounded where none is held). */
    [[nodiscard]] constexpr Bounds<1, T> actuator() const {
        if constexpr (!Shape.actuator) {
            return Bounds<1, T>{};
        } else if constexpr (kFixed) {
            return Fixed::actuator;
        } else {
            return actuator_;
        }
    }

    /** @brief The limits on u's rate, in u's units per second (unbounded where none is held). */
    [[nodiscard]] constexpr Bounds<1, T> actuator_rate() const {
        if constexpr (!Shape.actuator_rate) {
            return Bounds<1, T>{};
        } else if constexpr (kFixed) {
            return Fixed::actuator_rate;
        } else {
            return rate_.rate;
        }
    }

    /** @brief The limits on one tick's move at the law's period: actuator_rate()·T_s (unbounded where none is held). */
    [[nodiscard]] constexpr Bounds<1, T> actuator_move() const {
        if constexpr (!Shape.actuator_rate) {
            return Bounds<1, T>{};
        } else if constexpr (kFixed) {
            return Fixed::actuator_move;
        } else {
            return rate_.move;
        }
    }

    /** @brief Both limits are boxes: every end finite (∓max() for none), no lower end above its upper one. */
    [[nodiscard]] constexpr bool valid() const { return actuator().valid() && actuator_rate().valid(); }

    /** @brief Whether the boxes @p actuator and @p actuator_rate fit the limits held: each a box, and none bounding something where @p Shape leaves it out. */
    [[nodiscard]] static constexpr bool admits(const Bounds<1, T>& actuator, const Bounds<1, T>& actuator_rate) {
        return actuator.valid() && actuator_rate.valid() && (Shape.actuator || !bounds_anything(actuator)) && (Shape.actuator_rate || !bounds_anything(actuator_rate));
    }

    /**
     * @brief The limits @p actuator and @p actuator_rate, the move box formed at the law's period @p Ts,
     *        both or neither: refused (false, nothing changed) when either is not a box
     *        (Bounds::valid), or bounds something where the structure @p Shape leaves it out. Absent
     *        where the limits are constants of the type (@p Fixed).
     */
    [[nodiscard]] constexpr bool set(const Bounds<1, T>& actuator, const Bounds<1, T>& actuator_rate, T Ts)
        requires(!kFixed)
    {
        if (!admits(actuator, actuator_rate)) {
            return false;
        }
        // Each built, then moved in: a copy assignment's self-test compares addresses, which g++
        // cannot evaluate on a `constinit` law under construction.
        actuator_ = held_actuator(actuator);
        rate_ = held_rate(actuator_rate, Ts);
        return true;
    }

    // ---- the operating point ------------------------------------------------------------

    /** @brief The operating point the law works about: a member, or a constant of the type. */
    [[nodiscard]] constexpr SisoPoint<T> point() const
        requires(Shape.point)
    {
        if constexpr (kFixed) {
            return Fixed::point;
        } else {
            return point_;
        }
    }

    /** @brief Works about @p point from the next tick on; the limits, the last command, and the base stay where they are. */
    constexpr void set_point(const SisoPoint<T>& point)
        requires(Shape.point && !kFixed)
    {
        point_ = point;
    }

    /** @brief Installs the point of the design @p r, and starts at rest on it (nothing on a design about none). */
    template<typename R>
    constexpr void start_about(const R& r) {
        if constexpr (Shape.point) {
            if constexpr (!kFixed) {
                point_ = siso_point_of<T>(r);
            }
            reset();
        } else {
            static_cast<void>(r);
        }
    }

    /** @brief The law's own terms @p v as a command: plus u_op, a sum with the point and no cancellation; as they are without one. */
    [[nodiscard]] constexpr T absolute(T v) const {
        if constexpr (Shape.point) {
            return v + point().u;
        } else {
            return v;
        }
    }

    /** @brief The command @p u as the law's own terms make it up: less u_op, formed once; as it is without a point. */
    [[nodiscard]] constexpr T deviation(T u) const {
        if constexpr (Shape.point) {
            return formed(u - point().u);
        } else {
            return u;
        }
    }

    // ---- the arguments ------------------------------------------------------------------

    /** @brief Whether the tick on @p x runs, every one finite, kept as its status; where it does not, the law returns held() and changes nothing (TickStatus). */
    template<typename... X>
    [[nodiscard]] constexpr bool takes(X... x) {
        return tick_.takes(x...);
    }

    /** @brief takes(@p x) over a measured period @p dt [s], finite and positive too. */
    template<typename... X>
    [[nodiscard]] constexpr bool takes_over(T dt, X... x) {
        return tick_.runs(damp::finite_positive(dt) && (damp::isfinite(x) && ...));
    }

    /** @brief What the last tick did. */
    [[nodiscard]] constexpr UpdateStatus status() const { return tick_.last(); }

    /** @brief What a refused tick returns: the last command, clamped into the actuator box in force. */
    [[nodiscard]] constexpr T held() const { return saturate(last_); }

    // ---- the command --------------------------------------------------------------------

    /** @brief @p u clamped into the actuator box alone: what a track hands over from, the move's base being u itself. */
    [[nodiscard]] constexpr T saturate(T u) const {
        if constexpr (Shape.actuator) {
            return actuator().saturate(u);
        } else {
            return u;
        }
    }

    /**
     * @brief The fixed-rate command: @p u clamped into its move's box about u_prev at the law's
     *        period, actuator_rate·T_s formed when the limit was set, then into the actuator box, which
     *        wins where the two do not meet; recorded as the last command and the next base
     */
    [[nodiscard]] constexpr T emit(T u) {
        if constexpr (Shape.actuator_rate) {
            const Bounds<1, T> m = actuator_move();
            return record(moved(u, m.lower(0), m.upper(0)));
        } else {
            return record(u);
        }
    }

    /** @brief The command over a measured period @p dt [s]: as emit(u), the move's box actuator_rate·dt formed for it. */
    [[nodiscard]] constexpr T emit(T u, T dt) {
        if constexpr (Shape.actuator_rate) {
            const Bounds<1, T> r = actuator_rate();
            return record(moved(u, move_bound(r.lower(0), dt), move_bound(r.upper(0), dt)));
        } else {
            static_cast<void>(dt);
            return record(u);
        }
    }

    /**
     * @brief emit(@p u), and the side its clamps cut it from: read off the command against @p u, as
     *        damp::clamp_with_side reads one clamp's (upper where it came down, lower where up,
     *        none where it is u itself, bit for bit), the net side where the move's box and the
     *        actuator box both bind
     */
    [[nodiscard]] constexpr Clamped<T> emit_with_side(T u) { return with_side(emit(u), u); }

    /** @brief emit(@p u, @p dt) and the side its clamps cut it from, as emit_with_side(@p u). */
    [[nodiscard]] constexpr Clamped<T> emit_with_side(T u, T dt) { return with_side(emit(u, dt), u); }

    // ---- the record ---------------------------------------------------------------------

    /** @brief The last command emitted, or the u the last hand_over recorded. */
    [[nodiscard]] constexpr T last() const { return last_; }

    /** @brief u_prev: the base of the next move, the law's share of the input applied last tick (the last command where no move limit is held). */
    [[nodiscard]] constexpr T base() const {
        if constexpr (Shape.actuator_rate) {
            return base_;
        } else {
            return last_;
        }
    }

    /**
     * @brief The side a clamp after the law cut its last command from: @p u_sat against that
     *        command plus @p u_ff, as the caller summed them (an operand comparison: none where
     *        nothing after the law clamped)
     */
    [[nodiscard]] constexpr ClampSide side_after(T u_sat, T u_ff) const { return with_side(u_sat, last_ + u_ff).side; }

    /**
     * @brief A clamp after the law: @p u_sat went out, @p u_ff of it added outside the law, so the
     *        next move is from u_sat − u_ff
     * @return Whether it was recorded: false, nothing changed, where either is not finite or the tick before it was refused
     */
    [[nodiscard]] constexpr bool applied(T u_sat, T u_ff) {
        if (!tick_.reports(u_sat, u_ff)) {
            return false;
        }
        if constexpr (Shape.actuator_rate) {
            base_ = u_sat - u_ff;
        }
        return true;
    }

    /** @brief Another source applied @p u (a track): the last command, and the base of the first move after it. */
    constexpr void hand_over(T u) {
        last_ = u;
        if constexpr (Shape.actuator_rate) {
            base_ = u;
        }
    }

    /** @brief Nothing emitted: the last command and the base where the law rests, u_op about an operating point, else 0. The limits and the point stay. */
    constexpr void reset() {
        if constexpr (Shape.point) {
            hand_over(point().u);
        } else {
            hand_over(T{0});
        }
        tick_.reset();
    }

private:
    // ---- the limits held ----------------------------------------------------------------

    /** @brief The box @p actuator as held: itself, or nothing where @p Shape leaves it out or it is a constant of the type. */
    [[nodiscard]] static constexpr Actuator held_actuator(const Bounds<1, T>& actuator) {
        if constexpr (kActuatorMember) {
            return actuator;
        } else {
            static_cast<void>(actuator);
            return Actuator{};
        }
    }

    /** @brief The rate box @p actuator_rate per second and its move at @p Ts as held, or nothing where @p Shape leaves them out or they are constants of the type. */
    [[nodiscard]] static constexpr Rate held_rate(const Bounds<1, T>& actuator_rate, T Ts) {
        if constexpr (kRateMember) {
            return MoveLimit<1, T>(actuator_rate, Ts);
        } else {
            static_cast<void>(actuator_rate);
            static_cast<void>(Ts);
            return Rate{};
        }
    }

    /** @brief The base @p u as held, or nothing where no move limit is held. */
    [[nodiscard]] static constexpr Base held_base(T u) { return held_or_off<Base>(u); }

    // ---- the clamp ----------------------------------------------------------------------

    /** @brief @p out, what clamps made of @p asked, and the side they cut it from (damp::clamp_side). */
    [[nodiscard]] static constexpr Clamped<T> with_side(T out, T asked) {
        return {out, damp::clamp_side(out, asked)};
    }

    /** @brief @p u with its move from u_prev clamped into [@p down, @p up] (an end never passed where it is unbounded). */
    [[nodiscard]] constexpr T moved(T u, T down, T up) const
        requires(Shape.actuator_rate)
    {
        T       out = u;
        const T move = u - base_; // an unbounded end is never passed, so no sum with ±max() is formed
        if (move > up) {
            out = base_ + up;
        } else if (move < down) {
            out = base_ + down;
        }
        return out;
    }

    /** @brief @p u clamped into the actuator box, recorded as the last command and the next base. */
    [[nodiscard]] constexpr T record(T u) {
        const T out = saturate(u);
        last_ = out;
        if constexpr (Shape.actuator_rate) {
            base_ = out;
        }
        return out;
    }
};

} // namespace detail
} // namespace damp
