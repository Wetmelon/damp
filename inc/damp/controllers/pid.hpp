// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pid.hpp
 * @brief The PID runtime, PIDController, and what it is built from: design::PIDGains,
 *        design::PIDLimits and design::PIDResult (designed by design::pid, design/pid_design.hpp)
 */


#include "damp/backend.hpp"
#include "damp/controllers/detail/anti_windup.hpp"
#include "damp/controllers/detail/handover_fade.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export (limits() returns its limits types)
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export (last_status())
#include "damp/holds.hpp"                    // IWYU pragma: export (PIController<float, Holds::point>)
#include "damp/law.hpp"                      // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export (operating_point() returns one)
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/** @brief Which of the PID's optional members an Off stands in for (Off, maybe). */
enum class PidSlot : uint8_t {
    pid_integral_limit,    ///< PIDIntegral's limits (a design without AntiWindup::limits)
    pid_integral_box,      ///< PIDIntegral's limits less u_op (a design about no point, or limits that are the type's)
    pid_tracking,          ///< PIDGainSet's tracking time (a structure without one: T_t = 0)
    pid_derivative_weight, ///< PIDGainSet's c (a structure that fixes it at 1 or 0)
    pid_filter,            ///< PIDGainSet's derivative filter (a structure without one: T_f = 0)
    pid_proportional,      ///< PIDGainSet's K_p (a structure without the P term)
    pid_setpoint_weight,   ///< PIDGainSet's b (a structure that fixes it at 1 or 0)
    pid_integral_gains,    ///< PIDGainSet's integral gains (a P or a PD)
    pid_derivative_gains,  ///< PIDGainSet's derivative gains (a P or a PI)
    pid_integral,          ///< PIDController's integral term (a P or a PD)
    pid_derivative,        ///< PIDController's derivative term (a P or a PI)
    pid_last_reference,    ///< PIDDerivative's last reference (a structure that fixes c at 1 or 0)
    pid_period,            ///< PIDController's last period (no back-calculation to charge it)
    pid_point,             ///< PIDGainSet's operating point (a design about none)
    pid_fade,              ///< PIDGainSet's handover fade (a design without a Handover)
    pid_fade_decay,        ///< HandoverFade's own factor (the PID's is in its gain set)
    pid_handover,          ///< PIDController's handover mismatch (a design without a Handover)
    pid_design_point,      ///< PIDResult::operating_point (a design about none)
    pid_design_fade_time,  ///< PIDResult::fade_time (a design without a Handover)
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::PidSlot;

} // namespace detail
} // namespace design
} // namespace damp

// Arduino.h defines PI as a macro, which would rewrite PIDMode::PI: set aside for this header.
#pragma push_macro("PI")
#undef PI

namespace damp {

/**
 * @brief Picks the terms a `PIDController` computes.
 *
 * A design with a gain the mode does not compute is refused.
 */
enum class PIDMode : uint8_t {
    P,   ///< Proportional
    PI,  ///< Proportional and integral
    PD,  ///< Proportional and filtered derivative
    PID, ///< Proportional, integral, and filtered derivative
};

namespace detail {

/** @brief Which tick a PID runs: the fixed-rate one at its design's T_s, on the factors formed there, or one over a measured period. */
enum class TickRate : uint8_t {
    fixed,    ///< step(r, y): the period is the design's T_s, and the factors and boxes formed at it are read as they are
    measured, ///< step(r, y, dt): the factors and the move's box are formed over the period dt
};

/**
 * @brief True when a PID gain set has no non-finite entry, a non-negative derivative filter, and a
 *        non-negative tracking time
 *
 * A Tf < 0 puts the filtered-derivative pole Tf/(Ts + Tf) outside the unit circle for
 * Tf < −Ts/2, and divides by zero at Tf = −Ts. A tracking time T_t < 0 would push the integral
 * further into the limit it is to unwind from.
 */
template<typename T>
[[nodiscard]] constexpr bool pid_gains_in_domain(T Kp, T Ki, T Kd, T Tf, T tracking_time, T b, T c) {
    return damp::isfinite(Kp) && damp::isfinite(Ki) && damp::isfinite(Kd) && damp::finite_non_negative(Tf)
        && damp::finite_non_negative(tracking_time) && damp::isfinite(b) && damp::isfinite(c);
}

/** @brief Whether @p wide computes every term @p narrow does: a PID covers each mode, a PI and a PD a P. */
[[nodiscard]] constexpr bool pid_mode_covers(PIDMode wide, PIDMode narrow) {
    const bool i = (narrow != PIDMode::PI && narrow != PIDMode::PID) || wide == PIDMode::PI || wide == PIDMode::PID;
    const bool d = (narrow != PIDMode::PD && narrow != PIDMode::PID) || wide == PIDMode::PD || wide == PIDMode::PID;
    return i && d;
}

/** @brief Whether @p Mode computes every term the gains ask for: no Kᵢ without an integral, no K_d without a derivative. */
template<PIDMode Mode, typename T>
[[nodiscard]] constexpr bool pid_mode_realizes(T Ki, T Kd) {
    constexpr bool has_i = (Mode == PIDMode::PI) || (Mode == PIDMode::PID);
    constexpr bool has_d = (Mode == PIDMode::PD) || (Mode == PIDMode::PID);
    return (has_i || Ki == T{0}) && (has_d || Kd == T{0});
}

/**
 * @brief The per-tick coefficients of a PID at a fixed sample period, computed once when the gains
 *        or the period are set, so the fixed-rate tick divides by nothing
 */
template<typename T>
struct PIDCoefficients {
    T ki_ts{T{0}};  ///< Kᵢ·T_s: the integral's increment per unit error
    T d_a{T{0}};    ///< T_f/(T_s + T_f): the filtered derivative's pole
    T d_b{T{0}};    ///< K_d/(T_s + T_f): its gain on Δ(c·r − y)
    T inv_tt{T{0}}; ///< 1/T_t, 0 for T_t = 0 (conditional integration)

    /** @brief Every coefficient finite (a gain times T_s, or 1/T_t, can overflow). */
    [[nodiscard]] constexpr bool finite() const {
        return damp::isfinite(ki_ts) && damp::isfinite(d_a) && damp::isfinite(d_b) && damp::isfinite(inv_tt);
    }
};

/**
 * @brief The coefficients of the gains @p Ki, @p Kd, @p Tf, @p tracking_time at the period @p Ts
 *
 * Backward-Euler integral, I ← I + Kᵢ·T_s·e, and filtered derivative,
 * D ← T_f/(T_s + T_f)·D + K_d/(T_s + T_f)·Δx. With K_d = 0 the derivative is off (both zero).
 * A @p Ts that is not positive (a law with no fixed period, ticked by step(r, y, dt) only) gives
 * no increment and no derivative.
 */
template<typename T>
[[nodiscard]] constexpr PIDCoefficients<T> pid_coefficients(T Ki, T Kd, T Tf, T tracking_time, T Ts) {
    PIDCoefficients<T> k{};
    if (tracking_time > T{0}) {
        k.inv_tt = T{1} / tracking_time;
    }
    if (!damp::finite_positive(Ts)) {
        return k;
    }
    k.ki_ts = Ki * Ts;
    if (Kd != T{0}) {
        const T den = Ts + Tf;
        k.d_a = Tf / den;
        k.d_b = Kd / den;
    }
    return k;
}

/** @brief What a PIDIntegral holds beyond I: each part a bit (detail/parts.hpp). */
enum class PIDIntegralParts : uint8_t {
    none = 0,         ///< I alone, unbounded
    limits = 1U << 0, ///< Limits I is clamped into: members, or the constants of the type a `constexpr` design's Law reads
    point = 1U << 1,  ///< An operating point: the members hold the limits absolute, and the box I is clamped into less u_op
};

/** @brief PIDIntegralParts is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<PIDIntegralParts> = true;

/**
 * @brief A PIDController's integral memory: its limits (with PIDIntegralParts::limits: members, or
 *        with @p Fixed the constants of the type a `constexpr` design's Law reads) and I
 *        (absent on a P or a PD)
 *
 * About an operating point (PIDIntegralParts::point) the members hold the limits absolute, as `limits()`
 * reads them, and the box I is clamped into, those less u_op, formed from them where the limit or the
 * point is set (hold): neither is formed from the other twice, so a point moved again and again leaves
 * the limits as set.
 */
template<typename T, PIDIntegralParts Parts = PIDIntegralParts::limits, typename Fixed = void>
struct PIDIntegral {
    static constexpr bool kLimited = has(Parts, PIDIntegralParts::limits);         ///< I is clamped into limits
    static constexpr bool kAbout = has(Parts, PIDIntegralParts::point);            ///< The law works about an operating point
    static constexpr bool kHeld = kLimited && damp::is_same_v<Fixed, void>;        ///< The limits are members
    using Limits = maybe<kHeld, Bounds<1, T>, PidSlot::pid_integral_limit>;        ///< The limits on I, where held as members
    using Box = maybe<(kHeld && kAbout), Bounds<1, T>, PidSlot::pid_integral_box>; ///< The limits less u_op, where held about a point

    [[no_unique_address]] Limits lim{};       ///< The limits (u's units), absolute: none where the structure leaves them out or they are the type's
    [[no_unique_address]] Box    about{};     ///< lim less u_op, the box I is clamped into on a law about an operating point
    T                            value{T{0}}; ///< The integral term I (u's units)
    T                            base{T{0}};  ///< I before the last tick added to it: what a clamp holds it back toward when T_t = 0 (the step is value − base)

    /** @brief @p v clamped into the limits on I, where held. */
    [[nodiscard]] constexpr T clamp(T v) const {
        if constexpr (kLimited) {
            return box().saturate(v);
        } else {
            return v;
        }
    }

    /** @brief The box the I term is clamped into: the limits less u_op on a law about an operating point, unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<1, T> box() const {
        if constexpr (!kLimited) {
            return Bounds<1, T>{};
        } else if constexpr (kHeld && kAbout) {
            return about;
        } else if constexpr (kHeld) {
            return lim;
        } else {
            return Fixed::integral_about;
        }
    }

    /** @brief Holds the absolute limits @p l, and about an operating point the box less @p u_op that I is clamped into. */
    constexpr void hold(const Bounds<1, T>& l, T u_op)
        requires kHeld
    {
        lim = l;
        if constexpr (kAbout) {
            about = bounds_less(l, ColVec<1, T>{u_op});
        } else {
            static_cast<void>(u_op);
        }
    }

    /** @brief The limits on I, absolute: the members, or the type's constants. */
    [[nodiscard]] constexpr Bounds<1, T> limits() const {
        if constexpr (!kLimited) {
            return Bounds<1, T>{};
        } else if constexpr (kHeld) {
            return lim;
        } else {
            return Fixed::integral;
        }
    }
};

/** @brief A PIDController's derivative memory (absent on a P or a PI). */
template<typename T, typename LastReference = T>
struct PIDDerivative {
    T    prev_x{T{0}}; ///< Previous c·r − y
    T    value{T{0}};  ///< The filtered derivative term D
    bool first{true};  ///< The next tick seeds prev_x (no derivative kick)

    [[no_unique_address]] LastReference prev_r{}; ///< Previous r, which a new c moves prev_x by: none where c is fixed
};

/** @brief A setpoint weight as a PID law's structure holds it: a member, or fixed by the design at an exact 1 or 0. */
enum class PIDWeight : uint8_t {
    held, ///< A member, which set_gains sets to any value
    one,  ///< 1: the term reads r − y, no multiply
    zero, ///< 0: the term reads −y alone
};

/**
 * @brief Which terms a PID law's tick computes and holds within its mode: each one held, a member
 *        set_gains sets, or left out at the value its design gave it
 *
 * The runtime holds every term, the default. A `constexpr` design's Law<kRes, T> and its ::Tunable
 * take theirs from the design (pid_structure): a term the design leaves out, an exact 0, or a
 * setpoint weight at an exact 1 or 0, costs no code and no RAM, under any floating-point flags, and
 * set_gains refuses a gain that would need it (false, nothing changed), as a matrix family's Law
 * refuses a nonzero where its design has an exact 0. The integral and the derivative themselves
 * are the mode's (PIDMode). Each flag is one term's or one limit's, read from the design result:
 * a limit the design leaves out (an ActuatorLimits, ActuatorRateLimits, or AntiWindup::limits that bounds
 * nothing, or none) is no code and no RAM too, and set_limits refuses to add it.
 */
struct PIDStructure {
    bool      proportional{true};   ///< The P term, K_p·(b·r − y): left out at K_p = 0
    PIDWeight b{PIDWeight::held};   ///< The P term's setpoint weight b
    PIDWeight c{PIDWeight::held};   ///< The D term's setpoint weight c (a PD or a PID)
    bool      filter{true};         ///< The derivative filter's pole T_f/(T_s + T_f): left out at T_f = 0, D = K_d/T_s·Δ(c·r − y) (a PD or a PID)
    bool      tracking{true};       ///< Back-calculation at 1/T_t: left out at T_t = 0, conditional integration alone (a PI or a PID)
    bool      integral_limit{true}; ///< The limits on the I term: left out where AntiWindup::limits bounds nothing (a PI or a PID)
    SisoShape siso{};               ///< The command's limits held, and whether the design was checked when the program was built
    bool      point{false};         ///< The design is about an operating point: the law reads y − y_op and r − y_op, and adds u_op to its command
    bool      handover{false};      ///< The design took a Handover: the command after a track fades from the input tracked
};

/** @brief The structure of a setpoint weight @p w as a design gives it: fixed at an exact 1 or 0, else held. */
template<typename U>
[[nodiscard]] constexpr PIDWeight pid_weight_of(U w) {
    if (w == U{1}) {
        return PIDWeight::one;
    }
    return (w == U{0}) ? PIDWeight::zero : PIDWeight::held;
}

/** @brief Whether the finite weight @p w fits the structure `s`: any value where it is held, else exactly the 1 or 0 it fixes. */
template<typename T>
[[nodiscard]] constexpr bool pid_weight_fits(PIDWeight s, T w) {
    return s == PIDWeight::held || (s == PIDWeight::one && w == T{1}) || (s == PIDWeight::zero && w == T{0});
}

/** @brief A setpoint weight's value: the member @p w where @p W holds it, else the 1 or 0 it fixes. */
template<PIDWeight W, typename T, typename Held>
[[nodiscard]] constexpr T pid_weight_value(const Held& w) {
    if constexpr (W == PIDWeight::held) {
        return w;
    } else {
        static_cast<void>(w);
        return (W == PIDWeight::one) ? T{1} : T{0};
    }
}

/** @brief w·r − y for the weight structure `W`: r − y at 1, −y at 0, the member @p w's product where it is held. */
template<PIDWeight W, typename T, typename Held>
[[nodiscard]] constexpr T pid_weighted(const Held& w, T r, T y) {
    if constexpr (W == PIDWeight::one) {
        static_cast<void>(w);
        return r - y;
    } else if constexpr (W == PIDWeight::zero) {
        static_cast<void>(w);
        static_cast<void>(r);
        return -y;
    } else {
        return (w * r) - y;
    }
}

/**
 * @brief A PIDController's gains, its fixed sample period, and the coefficients at it: the members
 *        a PIDController holds, or the constants of a `constexpr` design's Law<kRes, T>
 *
 * Only the terms @p Mode computes and the structure @p S holds have storage: every term on the
 * runtime, the design's on a `constexpr` design's Law<kRes, T>.
 */
template<typename T, PIDMode Mode, PIDStructure S = PIDStructure{}>
struct PIDGainSet {
    static constexpr PIDStructure structure = S; ///< The terms held

    /** @brief Back-calculation's tracking time and its reciprocal. */
    struct Tracking {
        T tt{T{0}};     ///< [s] Tracking time T_t (0: conditional integration)
        T inv_tt{T{0}}; ///< 1/T_t, 0 for T_t = 0
    };

    /** @brief The integral term's gain, tracking time, and their coefficients. */
    struct Integral {
        T Ki{T{0}};    ///< Continuous integral gain
        T ki_ts{T{0}}; ///< Kᵢ·T_s: the increment per unit error at the fixed rate

        /** @brief The tracking time: none where the structure leaves it out. */
        [[no_unique_address]] maybe<S.tracking, Tracking, PidSlot::pid_tracking> track{};
    };

    /** @brief The derivative filter's time constant and its pole. */
    struct Filter {
        T Tf{T{0}}; ///< [s] Filter time constant
        T a{T{0}};  ///< T_f/(T_s + T_f): the filter's pole at the fixed rate
    };

    using DerivativeWeight = maybe<S.c == PIDWeight::held, T, PidSlot::pid_derivative_weight>; ///< c, where held

    /** @brief The derivative term's gain, filter, setpoint weight, and coefficients. */
    struct Derivative {
        T Kd{T{0}}; ///< Derivative gain
        T b{T{0}};  ///< K_d/(T_s + T_f): its gain on Δ(c·r − y) at the fixed rate

        /** @brief Derivative setpoint weight: none where the structure fixes it. */
        [[no_unique_address]] DerivativeWeight c{held_or_off<DerivativeWeight>(T{1})};

        /** @brief The filter: none where the structure leaves it out. */
        [[no_unique_address]] maybe<S.filter, Filter, PidSlot::pid_filter> f{};
    };

    static constexpr bool kI = (Mode == PIDMode::PI) || (Mode == PIDMode::PID); ///< The mode integrates
    static constexpr bool kD = (Mode == PIDMode::PD) || (Mode == PIDMode::PID); ///< The mode differentiates

    using Proportional = maybe<S.proportional, T, PidSlot::pid_proportional>;              ///< K_p, where held
    using SetpointWeight = maybe<S.b == PIDWeight::held, T, PidSlot::pid_setpoint_weight>; ///< b, where held

    [[no_unique_address]] Proportional   Kp{};                                 ///< Proportional gain: none where the structure leaves the P term out
    [[no_unique_address]] SetpointWeight b{held_or_off<SetpointWeight>(T{1})}; ///< Proportional setpoint weight: none where the structure fixes it
    T                                    Ts{T{0}};                             ///< [s] The fixed-rate tick's period (0: none)

    [[no_unique_address]] maybe<kI, Integral, PidSlot::pid_integral_gains>     i{}; ///< The integral's gains: none on a P or a PD
    [[no_unique_address]] maybe<kD, Derivative, PidSlot::pid_derivative_gains> d{}; ///< The derivative's gains: none on a P or a PI

    /** @brief The operating point the law works about: the loop's input and output there. */
    struct Point {
        T u{T{0}}; ///< u_op, what the command adds to the terms
        T y{T{0}}; ///< y_op, what the reading and the reference are less
    };

    /** @brief The handover's fade: its time constant and its factor per tick at T_s. */
    struct Fade {
        T time{T{0}};  ///< [s] Handover::fade_time
        T decay{T{0}}; ///< exp(−T_s/fade_time)
    };

    [[no_unique_address]] maybe<S.point, Point, PidSlot::pid_point>  point{}; ///< The operating point: none on a design about none
    [[no_unique_address]] maybe<S.handover, Fade, PidSlot::pid_fade> fade{};  ///< The handover's fade: none without a Handover
};

} // namespace detail

namespace design {

/**
 * @struct PIDLimits
 * @brief Holds the limits of a PID law: on its command, on the command's move, and on its integral
 *        term.
 *
 * Unbounded by default. design::pid sets the ones a law starts with from its options (ActuatorLimits,
 * ActuatorRateLimits, AntiWindup::limits), and the law reads and changes them at run time with
 * PIDController::limits and PIDController::set_limits.
 *
 * @p actuator_rate bounds the command's rate, in u's units per second, as StateFeedbackLimits'
 * does: each tick's move u_k − u_{k−1} is at most actuator_rate·T_s, or actuator_rate·dt on
 * step(r, y, dt). @p integral clamps the integral term I, which enters u with unit gain, so it is in u's
 * units. That differs from StateFeedbackLimits::integral, which bounds the LQ integrators ξ ≈ ∫e dt
 * in the units of e times seconds.
 */
template<typename T = double>
struct PIDLimits {
    Bounds<1, T> actuator{};      ///< The command u [lower, upper]
    Bounds<1, T> actuator_rate{}; ///< The command's rate [lower, upper], in u's units per second
    Bounds<1, T> integral{};      ///< The integral term I, in u's units

    /** @brief Whether every limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return actuator.valid() && actuator_rate.valid() && integral.valid(); }

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PIDLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct PIDGains
 * @brief Holds a PID's continuous-time gains, its setpoint weights, its derivative filter, and its
 *        tracking time.
 *
 * The gains a design hands its runtime (PIDResult::gains), and the ones the runtime takes at run
 * time (PIDController::gains, set_gains), with the analysis maps of the continuous law:
 * to_continuous_transfer_function, to_continuous_transfer_function_ff, eval_fb, eval_ff,
 * to_continuous_state_space, and to_continuous_state_space_2dof. An aggregate: every field has a safe default
 * (no back-calculation, b = c = 1, unfiltered derivative), so name only the knobs you set —
 * `design::PIDGains{.Kp = 4.0, .Ki = 8.0}`. A design is design::pid's: a rule on a model, or the
 * gains you have, `design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, Ts, opts...)`, whose
 * options set the rest (DerivativeFilter, SetpointWeights, AntiWindup) and the limits
 * (ActuatorLimits), which are not gains. An output limit is enough for anti-windup: with
 * tracking_time = 0 the integral holds against the clamp (conditional integration), its own or one
 * reported with back_calculate. A tracking_time T_t > 0 unwinds it by back-calculation instead, a
 * share min(T_s/T_t, 1) of the clamp's excess each tick.
 *
 * Special cases:
 * - b=1, c=1: Standard PID (P and D on error)
 * - b=1, c=0: PI-D (D on measurement - no derivative kick)
 * - b=0, c=0: I-PD (P and D on measurement - no setpoint kick)
 *
 * @see Astrom & Hagglund, "Advanced PID Control" (2006), Sec. 4.4
 */
template<typename T = double>
struct [[nodiscard]] PIDGains {
    T Kp{};
    T Ki{};
    T Kd{};
    T tracking_time{T{0}}; ///< [s] Back-calculation tracking time T_t: a clamp's excess unwinds the integral by min(T_s/T_t, 1) of it each tick.
                           ///< 0 (default): no unwinding, I holds against a clamp (conditional integration). T_t = T_i = Kp/Ki is the usual choice.
    T b = T{1};            ///< Proportional setpoint weight (0=I-PD, 1=standard PID)
    T c = T{1};            ///< Derivative setpoint weight   (0=PI-D, 1=standard PID)
    T Tf = T{0};           ///< Derivative filter time constant (0 = unfiltered)

    /** @brief The same gains in another scalar. */
    template<typename U>
    constexpr PIDGains<U> as() const {
        return detail::convert<T, U>(*this);
    }

    /**
     * @brief Error-channel C(s) = Kp + Ki/s + Kd s/(1 + Tf s)
     *
     * Feedback law (y → −u at r = 0). Bode / series / feedback of L use this
     * map. Setpoint weights b, c do not appear. Tf = 0 is the ideal
     * (Kd s² + Kp s + Ki)/s.
     */
    [[nodiscard]] constexpr TransferFunction<3, 3, T> to_continuous_transfer_function() const {
        return TransferFunction<3, 3, T>{
            .num = {(Kp * Tf) + Kd, Kp + (Ki * Tf), Ki}, // (Kp Tf + Kd) s² + (Kp + Ki Tf) s + Ki
            .den = {Tf, T{1}, T{0}},                     // Tf s² + s
        };
    }

    /**
     * @brief Setpoint-channel C_ff(s) = b Kp + Ki/s + c Kd s/(1 + Tf s)
     *
     * Tracking is T_yr = C_ff P / (1 + C_fb P). Equals @ref to_continuous_transfer_function when b = c = 1.
     */
    [[nodiscard]] constexpr TransferFunction<3, 3, T> to_continuous_transfer_function_ff() const {
        return TransferFunction<3, 3, T>{
            .num = {(b * Kp * Tf) + (c * Kd), (b * Kp) + (Ki * Tf), Ki},
            .den = {Tf, T{1}, T{0}},
        };
    }

    /**
     * @brief Error-channel C_fb(jω) for L = C_fb P
     */
    [[nodiscard]] constexpr damp::complex<T> eval_fb(T w) const {
        return eval_channel(w, T{1}, T{1});
    }

    /**
     * @brief Setpoint-channel C_ff(jω) (P weight b, D weight c)
     */
    [[nodiscard]] constexpr damp::complex<T> eval_ff(T w) const {
        return eval_channel(w, b, c);
    }

    /**
     * @brief Error-channel realization C(s) = Kₚ + Kᵢ/s + K_d s/(1 + T_f s), the map of @ref to_continuous_transfer_function
     *
     * States: the integral of e, and the derivative filter state, as in @ref to_continuous_state_space_2dof
     * (its error column). With K_d = 0 the filter state has no input and no output.
     *
     * @return The realization, or nullopt when K_d ≠ 0 and T_f ≤ 0 (an unfiltered derivative is not proper)
     */
    [[nodiscard]] constexpr damp::optional<StateSpace<2, 1, 1, T>> to_continuous_state_space() const {
        const auto two = to_continuous_state_space_2dof();
        if (!two) {
            return damp::nullopt;
        }
        // e = r − y enters as −y at r = 0: negate the y column.
        StateSpace<2, 1, 1, T> out{};
        out.A = two->A;
        out.B(0, 0) = -two->B(0, 1);
        out.B(1, 0) = -two->B(1, 1);
        out.C = two->C;
        out.D(0, 0) = -two->D(0, 1);
        return out;
    }

    /**
     * @brief Two-degree-of-freedom realization u = K[r; y] with the setpoint weights, for analysis::gang_of_seven
     *
     * States: the integral of r − y, and the derivative filter state of c·r − y through
     * 1/(1 + T_f s). So u = b·Kₚ r − Kₚ y + Kᵢ x_I + (K_d/T_f)(c·r − y − x_D), the setpoint
     * channel @ref to_continuous_transfer_function_ff from r and the error channel
     * @ref to_continuous_transfer_function from −y. With K_d = 0 the filter state has no input and no output; it sits at −1/T_f (−1 when T_f = 0) and cancels
     * from every transfer function.
     *
     * @return The realization, or nullopt when K_d ≠ 0 and T_f ≤ 0 (an unfiltered derivative is not proper)
     */
    [[nodiscard]] constexpr damp::optional<StateSpace<2, 2, 1, T>> to_continuous_state_space_2dof() const {
        if ((Kd != T{0}) && !damp::finite_positive(Tf)) {
            return damp::nullopt;
        }
        StateSpace<2, 2, 1, T> out{};
        out.B(0, 0) = T{1};
        out.B(0, 1) = T{-1};
        out.C(0, 0) = Ki;
        out.D(0, 0) = b * Kp;
        out.D(0, 1) = -Kp;
        if (Kd == T{0}) {
            out.A(1, 1) = Tf > T{0} ? -T{1} / Tf : T{-1};
            return out;
        }
        const T a = T{1} / Tf;
        out.A(1, 1) = -a;
        out.B(1, 0) = c * a;
        out.B(1, 1) = -a;
        out.C(0, 1) = -Kd * a;
        out.D(0, 0) += c * Kd * a;
        out.D(0, 1) -= Kd * a;
        return out;
    }

private:
    [[nodiscard]] constexpr damp::complex<T> eval_channel(T w, T bp, T cd) const {
        using Cplx = damp::complex<T>;
        Cplx out{bp * Kp, T{0}};
        if ((w > T{0}) && (Ki != T{0})) {
            out = out + (Cplx{Ki, T{0}} / Cplx{T{0}, w});
        }
        if ((w > T{0}) && (Kd != T{0}) && (cd != T{0})) {
            const Cplx s{T{0}, w};
            out = out + ((cd * Kd) * s) / (Cplx{T{1}, T{0}} + (Tf * s));
        }
        return out;
    }
};

/**
 * @struct PIDResult
 * @brief Holds a PID design deployed at a sample period: the continuous gains, the limits the law
 *        starts with, and Ts.
 *
 * Produced by design::pid, and by matlab::c2d of continuous PIDGains. The runtime computes its
 * per-tick coefficients from the continuous gains and T_s (backward-Euler integral, filtered
 * derivative):
 * - @f$I \leftarrow I + K_i T_s\,e@f$, @f$u_I = I@f$ (same units as @f$u@f$), clamped into
 *   limits.integral
 * - @f$D \leftarrow a_d D + b_d\,\Delta(c r - y)@f$ with
 *   @f$a_d = T_f/(T_s+T_f)@f$, @f$b_d = K_d/(T_s+T_f)@f$
 *   (@f$T_f=0@f$ ⇒ raw @f$K_d/T_s@f$ difference)
 * - Back-calculation: @f$\Delta I = \min(T_s/T_t, 1)\,(u_{\mathrm{sat}}-u_{\mathrm{unsat}})@f$
 *
 * A design about an operating point (`Holds::point`) holds the loop's u_op and y_op, and one with a
 * design::Handover (`Holds::handover`) its fade time; without either the result holds nothing for it.
 *
 * @tparam T     Scalar
 * @tparam Parts What the design holds beyond its gains and limits (damp::Holds): its operating point, its Handover's fade time
 *
 * @see design::pid
 * @see Åström & Hägglund, "Advanced PID Control" (2006), Sec. 3.3
 */
template<typename T = double, Holds Parts = Holds::none>
struct [[nodiscard]] PIDResult {
    static constexpr bool kPoint = detail::has(Parts, Holds::point);       ///< The design is about an operating point
    static constexpr bool kHandover = detail::has(Parts, Holds::handover); ///< The design took a Handover
    using Point = detail::maybe<kPoint, OperatingPoint<0, 1, 1, T>, detail::PidSlot::pid_design_point>;
    using FadeTime = detail::maybe<kHandover, T, detail::PidSlot::pid_design_fade_time>;

    PIDGains<T>  gains{};                             ///< The continuous gains: Kp, Kᵢ, K_d, the filter's T_f, the setpoint weights b and c, and the tracking time T_t
    PIDLimits<T> limits{};                            ///< Initial limits on the command, its rate, and the integral term
    T            Ts{T{0}};                            ///< Fixed-rate tick sample period [s]
    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /**
     * @brief The loop's input and output at the plant's operating point, u_op and y_op, on a design
     *        about one (a linearization as the plant, or an OperatingPoint option)
     */
    [[no_unique_address]] Point operating_point{};

    [[no_unique_address]] FadeTime fade_time{}; ///< [s] Handover::fade_time, on a design that took a Handover

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr PIDResult<U, Parts> as() const {
        return detail::convert<T, U>(*this);
    }

    /**
     * @brief The law as a discrete state-space block from [r; y] to u, what design::close_loop and the
     *        margins close on the plant
     *
     * The runtime's tick, after its first, which takes no derivative. States: the integral term I, and
     * @f$ a_d D - b_d (c r - y) @f$, what the next tick's D adds to. An unfiltered derivative is the
     * runtime's difference over Ts, so the block exists for any T_f, where the continuous
     * PIDGains::to_continuous_state_space needs a filter. The state of a term the gains leave out (Kᵢ = 0, K_d = 0) sits at a pole of 0. The limits are not part of it. A failed
     * design is the zero system.
     */
    [[nodiscard]] constexpr StateSpace<2, 2, 1, T> to_state_space() const {
        StateSpace<2, 2, 1, T> out{.Ts = Ts};
        if (!success) {
            return out;
        }
        const T ki = gains.Ki * Ts;
        out.D(0, 0) = (gains.b * gains.Kp) + ki;
        out.D(0, 1) = -(gains.Kp + ki);
        if (gains.Ki != T{0}) {
            out.A(0, 0) = T{1};
            out.B(0, 0) = ki;
            out.B(0, 1) = -ki;
            out.C(0, 0) = T{1};
        }
        if (gains.Kd != T{0}) {
            const T span = Ts + gains.Tf;
            const T bd = gains.Kd / span;
            const T fed = (Ts / span) * bd; // (1 − a_d)·b_d
            out.A(1, 1) = gains.Tf / span;
            out.B(1, 0) = -gains.c * fed;
            out.B(1, 1) = fed;
            out.C(0, 1) = T{1};
            out.D(0, 0) += gains.c * bd;
            out.D(0, 1) -= bd;
        }
        return out;
    }
};


} // namespace design

namespace detail {

/**
 * @brief The structure of the PID design @p r in the mode `Mode`: each term its gains leave out,
 *        K_p = 0, a setpoint weight at an exact 1 or 0, T_f = 0, T_t = 0, left out; the D term's
 *        only with a derivative, the tracking time only with an integral, the others held
 *
 * The limits it leaves out too: the command's (siso_shape_of) and, with an integral, the I term's.
 * It is a checked design's: pid_structure describes a `constexpr` design's Law and ::Tunable.
 */
template<PIDMode Mode, typename U, Holds Parts>
[[nodiscard]] constexpr PIDStructure pid_structure(const design::PIDResult<U, Parts>& r) {
    const auto&  g = r.gains;
    PIDStructure s{};
    s.proportional = g.Kp != U{0};
    s.b = pid_weight_of(g.b);
    if constexpr (Mode == PIDMode::PD || Mode == PIDMode::PID) {
        s.c = pid_weight_of(g.c);
        s.filter = g.Tf != U{0};
    }
    if constexpr (Mode == PIDMode::PI || Mode == PIDMode::PID) {
        s.tracking = g.tracking_time != U{0};
        s.integral_limit = bounds_anything(r.limits.integral);
    }
    s.siso = siso_shape_of(r.limits);
    s.point = has(Parts, Holds::point);
    s.handover = has(Parts, Holds::handover);
    return s;
}

/** @brief The operating point of the design @p r as a PID law holds it, u_op and y_op, on the set @p Set: none on a design about none. */
template<typename Set, typename T, typename U, Holds Parts>
[[nodiscard]] constexpr auto pid_point_of(const design::PIDResult<U, Parts>& r) {
    if constexpr (has(Parts, Holds::point)) {
        return typename Set::Point{.u = static_cast<T>(r.operating_point.u(0)), .y = static_cast<T>(r.operating_point.y(0))};
    } else {
        static_cast<void>(r);
        return decltype(Set{}.point){};
    }
}

/** @brief The handover's fade of the design @p r as a PID law holds it, its time and its factor at T_s, on the set @p Set: none without a Handover. */
template<typename Set, typename T, typename U, Holds Parts>
[[nodiscard]] constexpr auto pid_fade_of(const design::PIDResult<U, Parts>& r) {
    if constexpr (has(Parts, Holds::handover)) {
        const T time = static_cast<T>(r.fade_time);
        return typename Set::Fade{.time = time, .decay = fade_decay(static_cast<T>(r.Ts), time)};
    } else {
        static_cast<void>(r);
        return decltype(Set{}.fade){};
    }
}

/**
 * @brief Whether the gains @p g, in their domain, fit the structure @p S in the mode `Mode`: every
 *        term it leaves out at the value it fixes (K_p = 0, b and c at their 1 or 0, T_f = 0 with
 *        a derivative, T_t = 0 with an integral)
 */
template<PIDMode Mode, PIDStructure S, typename T>
[[nodiscard]] constexpr bool pid_structure_admits(const design::PIDGains<T>& g) {
    constexpr bool has_i = (Mode == PIDMode::PI) || (Mode == PIDMode::PID);
    constexpr bool has_d = (Mode == PIDMode::PD) || (Mode == PIDMode::PID);
    const bool     p = (S.proportional || g.Kp == T{0}) && pid_weight_fits(S.b, g.b);
    const bool     d = !has_d || (pid_weight_fits(S.c, g.c) && (S.filter || g.Tf == T{0}));
    const bool     i = !has_i || S.tracking || g.tracking_time == T{0};
    return p && d && i;
}

/**
 * @brief The gain set of @p g at the fixed period @p Ts for @p Mode and the structure @p S, or
 *        nullopt when a gain is out of its domain, the mode does not compute it (K_d ≠ 0 on a PI,
 *        Kᵢ ≠ 0 on a P or a PD), the structure leaves it out (pid_structure_admits), or a
 *        coefficient overflows
 */
template<PIDMode Mode, PIDStructure S = PIDStructure{}, typename T>
[[nodiscard]] constexpr damp::optional<PIDGainSet<T, Mode, S>> pid_gain_set(const design::PIDGains<T>& g, T Ts) {
    if (!pid_gains_in_domain(g.Kp, g.Ki, g.Kd, g.Tf, g.tracking_time, g.b, g.c) || !pid_mode_realizes<Mode>(g.Ki, g.Kd) || !pid_structure_admits<Mode, S>(g)) {
        return damp::nullopt;
    }
    const auto k = pid_coefficients(g.Ki, g.Kd, g.Tf, g.tracking_time, Ts);
    if (!k.finite()) {
        return damp::nullopt;
    }
    using Set = PIDGainSet<T, Mode, S>;
    Set set{};
    if constexpr (S.proportional) {
        set.Kp = g.Kp;
    }
    if constexpr (S.b == PIDWeight::held) {
        set.b = g.b;
    }
    set.Ts = Ts;
    if constexpr (Set::kI) {
        set.i.Ki = g.Ki;
        set.i.ki_ts = k.ki_ts;
        if constexpr (S.tracking) {
            set.i.track = {.tt = g.tracking_time, .inv_tt = k.inv_tt};
        }
    }
    if constexpr (Set::kD) {
        set.d.Kd = g.Kd;
        set.d.b = k.d_b;
        if constexpr (S.c == PIDWeight::held) {
            set.d.c = g.c;
        }
        if constexpr (S.filter) {
            set.d.f = {.Tf = g.Tf, .a = k.d_a};
        }
    }
    return set;
}

} // namespace detail

namespace design::detail {
using ::damp::detail::pid_gain_set;
} // namespace design::detail

/**
 * @ingroup discrete_controllers
 * @brief Runs a PID controller with two degrees of freedom, or the P, the PI, or the PD within it.
 *
 * One type runs the four laws. `Mode` picks the terms the tick computes, and the aliases
 * `PController`, `PIController`, and `PDController` name the narrower ones. A law built from a
 * design runs on its gains, its limits, and its sample period. `Law<kRes, float>` of a `constexpr`
 * design is this type with its gains as constants of the type, so it holds only the terms the
 * design uses. Use `PIDController` for a design made at start-up, from a step or relay test the
 * target ran or from gains read from storage.
 *
 * @code
 * constexpr double kTs = 0.01;
 * static constinit PIDController pid{design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, kTs).as<float>()};
 * // each tick:
 * float u = pid.step(r, y);
 * @endcode
 *
 * @par Ticks
 * `step(r, y)` runs at the design's sample period Ts. Its coefficients are computed when the gains
 * and the limits are set, so it divides by nothing. `step(r, y, dt)` runs over a measured period
 * `dt`, for a loop with jitter or a variable rate. It takes one division where the law has a
 * derivative.
 *
 * A law ticked only by `step(r, y, dt)` needs no sample period. Default-construct it, then call
 * `set_gains` and `set_limits`. A `step(r, y)` then has no period to integrate or differentiate
 * over: the integral and the derivative hold, and a bounded move limit allows no move.
 *
 * @par Limits and anti-windup
 * The integral is clamped into `limits().integral`, then the command's move into
 * `limits().actuator_rate` times the period, then the command into `limits().actuator`. Against
 * those two clamps, and one reported with `back_calculate`, the integral gives back what the tick
 * added, up to what the clamp cut off (conditional integration). With a tracking time it unwinds
 * instead, by `min(Ts/tracking_time, 1)` of what the clamp cut off (back-calculation).
 *
 * The move is from the law's share of the input applied last tick: its last command, `u_sat − u_ff`
 * after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()`
 * it is from 0, or from the point's u on a design about an operating point.
 *
 * @par Changing gains and limits
 * Read the gains or the limits, change them, and set them. They take effect at the next tick:
 * @code
 * auto g = pid.gains();
 * g.Kp = 2.5f;
 * if (!pid.set_gains(g)) { } // refused: nothing changed
 * auto lim = pid.limits();
 * lim.actuator = {.lower = -v_bus, .upper = v_bus};
 * if (!pid.set_limits(lim)) { }
 * @endcode
 * The law holds the integral term in u's units, not the integral of the error, so a new `Ki`
 * changes its rate and not its value. Retuning does not bump the command.
 *
 * @par Handing over
 * While another source drives the plant (an operator, another law), call `track(u, r, y)` in place
 * of `step(r, y)`. It preloads the integral so that the first `step` starts from u. A P or a PD has
 * nothing to preload: `track` keeps its derivative memory current, so the first `step` has no kick.
 * With a `design::Handover{.fade_time}` among the design's options, the first `step` is u clamped
 * into the actuator limits, and the mismatch with the law's own command decays by
 * `exp(−Ts/fade_time)` each tick (`exp(−dt/fade_time)` over a measured `dt`). Without one the law
 * holds nothing for it.
 *
 * @par Operating point
 * A design about a point (a linearization as the plant, or an `OperatingPoint` option) gives a law
 * whose arguments, command, and limits are absolute. The terms read `r − y_op` and `y − y_op`, each
 * formed once, and the command is `u_op` plus the terms, so at the point it is `u_op`.
 * `i_term()` and `d_term()` are the terms, without `u_op`. Without a point the law holds none and
 * does no work for one.
 *
 * @par Angles
 * On an angle axis, pass the reference nearest to the measurement,
 * `pid.step(y + wrap_pi(r - y), y)`, so that the P and the I terms see the error the short way
 * round. With `c` other than 1 the D term also reads y, so unwrap y first with a
 * @ref PhaseUnwrapper. Keep `b = 1`: otherwise the P term holds `−Kp·(1 − b)·y`, which depends on
 * the absolute angle and not on the error.
 *
 * @par A design that failed
 * A failed design does not compile when it is constant-evaluated. The same goes for one with a gain
 * its mode does not compute, such as a `Kd` on a PI, a gain or a filter time out of its domain, a
 * sample period that is not positive, or a limit that is not a box. At run time it leaves `valid()`
 * false, and `step()` returns 0.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, y) | one tick at the design's sample period |
 * | step(r, y, dt) | one tick over a measured period `dt` [s] |
 * | track(u, r, y), track(u, r, y, dt) | in place of each `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the law clamped the command |
 * | gains(), set_gains(g) | the gains in force (`design::PIDGains`); changes them at run time |
 * | set_gains(res) | installs another design of `design::pid`, such as one on a relay test's point, at the same sample period |
 * | limits(), set_limits(lim) | the limits on the command, its move, and the integral (`design::PIDLimits`); changes them at run time |
 * | operating_point(), set_operating_point(op) | the point the law works about, u_op and y_op, on a design about one; moves it at run time |
 * | i_term(), d_term(), set_i_term(value) | the integral and the derivative terms, in u's units; sets the integral term |
 * | last_command(), sample_time() | the last command; the sample period |
 * | last_status() | whether the last tick was taken, or refused for a NaN or ±Inf argument |
 * | valid(), reset() | whether the law runs; clears the integral, the derivative, and the last command |
 *
 * @par Algorithm
 * At the sample period @f$T_s@f$, or at `dt` in its place,
 * @f[
 *   I \leftarrow I + K_i T_s\,e,\quad
 *   D \leftarrow \tfrac{T_f}{T_s + T_f} D + \tfrac{K_d}{T_s + T_f}\,\Delta(c r - y),\quad
 *   u = \mathrm{sat}\big(K_p(b r - y) + I + D\big) ,
 * @f]
 * with @f$e = r - y@f$. The first tick takes @f$\Delta = 0@f$, so the derivative has no kick.
 *
 * @note Compare with MATLAB®'s `pid(…)` then `c2d` (`matlab::pid`, `matlab::c2d`), which design the
 *       discrete law this runs.
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.3 to §4.4 (the PID's forms), and §3.5
 *      (anti-windup and bumpless transfer)
 *
 * @tparam T     Scalar
 * @tparam Mode  The terms the tick computes
 * @tparam Gains Where the gains live: in the object, every term held (void, the default), or as
 *               `Law<kRes, T>` and its `::Tunable` name it, which hold the terms of their design
 * @tparam Parts What the law holds beyond its gains (damp::Holds; on its own members, a Law's design says):
 *               `Holds::point`, it works about an operating point; `Holds::handover`, the command
 *               after a `track` fades from the input tracked (design::Handover)
 */
// The default is void, not detail::PIDGainSet<T, Mode>: a default that names T and Mode crashes clang 23 deducing through the PIController alias.
template<typename T = float, PIDMode Mode = PIDMode::PID, typename Gains = void, Holds Parts = Holds::none>
class PIDController {
    // the terms the mode computes
    static constexpr bool kI = (Mode == PIDMode::PI) || (Mode == PIDMode::PID); ///< The tick integrates
    static constexpr bool kD = (Mode == PIDMode::PD) || (Mode == PIDMode::PID); ///< The tick differentiates

    // the stores
    /** @brief The gains' storage. */
    using Store = detail::gain_store_t<
        Gains, detail::PIDGainSet<T, Mode, detail::PIDStructure{.point = detail::has(Parts, Holds::point), .handover = detail::has(Parts, Holds::handover)}>>;

    using GainSet = Store::Set;                  ///< The set it holds: its type says which terms
    using Fixed = detail::fixed_limits_t<Store>; ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)

    // what the law holds
    /** @brief The terms held: every one on the runtime, the design's on its Law and ::Tunable. */
    static constexpr detail::PIDStructure kS = GainSet::structure;

    static constexpr bool kHeld = !Store::constant;                           ///< The gains are members: set_gains changes them
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>;         ///< The limits are members: set_limits changes them
    static constexpr bool kIntegralLimit = kI && kS.integral_limit;           ///< The I term's limits are held
    static constexpr bool kTracking = kI && kS.tracking;                      ///< A tracking time is held: back_calculate unwinds the I term by it
    static constexpr bool kIntegralLimitHeld = kIntegralLimit && kLimitsHeld; ///< The I term's limits are members: set_limits changes them
    static constexpr bool kPoint = kS.point;                                  ///< The law works about an operating point
    static constexpr bool kHO = kS.handover;                                  ///< The command after a track fades from the input tracked

    /** @brief Whether the setpoint weight c is a member: a retune can change it. */
    static constexpr bool kWeightHeld = kD && kS.c == detail::PIDWeight::held;

    // the parts' types: each empty where the law has no such part
    using LastReference = detail::maybe<kWeightHeld, T, detail::PidSlot::pid_last_reference>;                  ///< The derivative's last reference, where c is a member
    using Command = detail::SisoCommand<T, kS.siso, Fixed>;                                                    ///< The command's limits held, and its record
    using Deriv = detail::maybe<kD, detail::PIDDerivative<T, LastReference>, detail::PidSlot::pid_derivative>; ///< The derivative term, where the mode has one
    using Period = detail::maybe<kTracking, T, detail::PidSlot::pid_period>;                                   ///< The last tick's period, where back-calculation charges it

    /** @brief The integral term, where the mode has one. */
    using Integral = detail::maybe<
        kI,
        detail::PIDIntegral<
            T, detail::part_if(kIntegralLimit, detail::PIDIntegralParts::limits) | detail::part_if(kPoint, detail::PIDIntegralParts::point), Fixed>,
        detail::PidSlot::pid_integral>;

    /** @brief The handover's mismatch, where the design took a Handover. */
    using Fade = detail::maybe<kHO, detail::HandoverFade<T, T, detail::Off<detail::PidSlot::pid_fade_decay>>, detail::PidSlot::pid_handover>;

    template<typename, PIDMode, typename, Holds>
    friend class PIDController;

    friend struct detail::Access; // the hooks Cascade and the composites read

    /** @brief Whether the law holds a limit on its command: the runtime does; a `constexpr` design's Law only where its design gives an ActuatorLimits. */
    static constexpr bool holds_actuator_limit = Command::holds_actuator;

    /** @brief Whether the law holds a limit on its command's move: the runtime does; a `constexpr` design's Law only where its design gives an ActuatorRateLimits. */
    static constexpr bool holds_move_limit = Command::holds_actuator_rate;

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store    k_{};    ///< The gains, T_s, and the coefficients at it: members, or no storage on a constexpr design's Law<kRes, T>
    [[no_unique_address]] Period   dt_{};   ///< [s] The last tick's period, which back_calculate's unwind charges (0: none): none without a tracking time
    [[no_unique_address]] Integral i_{};    ///< The integral term: no storage on a P or a PD
    [[no_unique_address]] Deriv    d_{};    ///< The derivative term: no storage on a P or a PI
    [[no_unique_address]] Fade     fade_{}; ///< The handover's mismatch: no storage without a Handover
    [[no_unique_address]] Command  cmd_{};  ///< The command's limits and its move's (those held), the last command step() returned or track() recorded, the next move's base, and the last tick's status

    /** @brief False with no gains (default-constructed) and when built from a design it refuses (step() returns 0); always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<kS.siso.checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /**
     * @brief Constructs a law with no gains: `valid()` is false and `step()` returns 0, until a
     *        design is assigned or `set_gains` takes gains.
     *
     * It has no sample period, so after `set_gains` it is ticked with `step(r, y, dt)`.
     */
    constexpr PIDController() noexcept = default;

    /** @brief Runs a design in another scalar, converted to `T`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr PIDController(const design::PIDResult<U, Parts>& r) // NOLINT(google-explicit-constructor): assign-from-design
        : PIDController(damp::as<T>(r)) {}

    /**
     * @brief Runs a design of `design::pid`, with its gains, its limits, and its sample period.
     *
     * A design can be assigned too: `PIController c = design::pid(model, kTs, rule).as<float>();`.
     * One the law refuses does not compile when it is constant-evaluated, and at run time leaves
     * `valid()` false.
     */
    constexpr PIDController(const design::PIDResult<T, Parts>& r) // NOLINT(google-explicit-constructor): assign-from-design
        : i_(integral_within(r.limits.integral)), cmd_(r.limits.actuator, r.limits.actuator_rate, r.Ts) {
        if (!r.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(r.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (!detail::pid_mode_realizes<Mode>(r.gains.Ki, r.gains.Kd) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(); // the mode cannot realize a gain: a PI's D term, a P's, or a PD's I term
        }
        if (!damp::finite_positive(r.Ts) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_sample_time);
        }
        valid_ = r.success && damp::finite_positive(r.Ts) && admits(r.limits) && take(r.gains, r.Ts);
        if constexpr (kHeld) {
            k_.set.point = detail::pid_point_of<GainSet, T>(r);
            k_.set.fade = detail::pid_fade_of<GainSet, T>(r);
        }
        rest();
        if constexpr (kIntegralLimitHeld) {
            hold_integral(i_.lim); // the design's limits, absolute, and less u_op the box I is clamped into
        }
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a non-finite gain, Tf or tracking_time below 0, or a limit that is not a box
        }
    }

    /**
     * @brief Copies a law, with its live state, from another scalar, from a `Law<kRes, T>`, or into
     *        a mode with more terms.
     *
     * A term @p o does not compute starts at rest. A PI copied into a PID keeps its integral, and
     * its derivative starts on the next tick with no kick. The terms @p o does not have get a gain
     * of 0.
     */
    template<typename U, PIDMode M, typename G, Holds P>
        requires(kHeld && detail::pid_mode_covers(Mode, M) && PIDController<U, M, G, P>::kPoint == kPoint && PIDController<U, M, G, P>::kHO == kHO)
    constexpr explicit PIDController(const PIDController<U, M, G, P>& o)
        : dt_(detail::held_or_off<Period>(static_cast<T>(o.period()))),
          i_(integral_within(damp::as<T>(o.limits().integral))),
          cmd_(o.cmd_, static_cast<T>(o.sample_time())) {
        using From = PIDController<U, M, G, P>;
        valid_ = o.valid_ && admits(damp::as<T>(o.limits())) && take(damp::as<T>(o.gains()), static_cast<T>(o.sample_time()));
        if constexpr (kPoint) {
            k_.set.point = {.u = static_cast<T>(o.k_->point.u), .y = static_cast<T>(o.k_->point.y)};
        }
        if constexpr (kIntegralLimitHeld) {
            hold_integral(i_.lim); // o's limits(), absolute, and less u_op the box I is clamped into
        }
        if constexpr (kHO) {
            k_.set.fade = {.time = static_cast<T>(o.k_->fade.time), .decay = static_cast<T>(o.k_->fade.decay)};
            fade_.offset = static_cast<T>(o.fade_.offset);
            fade_.pending = o.fade_.pending;
        }
        if constexpr (From::kI) {
            i_.value = static_cast<T>(o.i_.value);
            i_.base = static_cast<T>(o.i_.base);
        }
        if constexpr (From::kD) {
            d_.prev_x = static_cast<T>(o.d_.prev_x);
            d_.value = static_cast<T>(o.d_.value);
            d_.first = o.d_.first;
            if constexpr (kWeightHeld && From::kWeightHeld) {
                d_.prev_r = static_cast<T>(o.d_.prev_r);
            }
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick at the design's sample period and returns the command.
     *
     * @param r Reference
     * @param y Measurement
     * @return The command u, inside the limits; 0 on a law that is not `valid()`
     */
    [[nodiscard]] constexpr T step(T r, T y) {
        if (!valid_) {
            return T{0};
        }
        if (!cmd_.takes(r, y)) {
            return cmd_.held();
        }
        return tick<detail::TickRate::fixed>(r, y, ki_per(k_->Ts, true), fixed_derivative(), k_->Ts);
    }

    /**
     * @brief Runs one tick over the measured period @p dt and returns the command.
     *
     * The move limit is `limits().actuator_rate` times @p dt. A `back_calculate` after it counts
     * with that @p dt too. A @p dt that is not finite and positive refuses the tick, as a NaN reading
     * does: the state holds, and the last command goes out again.
     *
     * @param r  Reference
     * @param y  Measurement
     * @param dt Time since the last tick [s], finite and positive
     * @return The command u, inside the limits; 0 on a law that is not `valid()`
     */
    [[nodiscard]] constexpr T step(T r, T y, T dt) {
        if (!valid_) {
            return T{0};
        }
        if (!cmd_.takes_over(dt, r, y)) {
            return cmd_.held();
        }
        return tick<detail::TickRate::measured>(r, y, ki_per(dt, false), derivative_at(dt), dt);
    }

    /**
     * @brief Takes the place of `step(r, y)` while another source drives the plant, so that the
     *        next command starts from @p u.
     *
     * The derivative's memory moves as in a tick. Then the integral is preloaded so that a `step`
     * at the same @p r and @p y returns @p u clamped into the actuator limits. The integral limits
     * clamp it last, and leave the command short of @p u by what they took. With `Ki = 0` the
     * integral stays as it is. @p u is recorded as the command applied, so the first move is from
     * it.
     *
     * @param u The input applied to the plant
     * @param r Reference
     * @param y Measurement
     */
    constexpr void track(T u, T r, T y) {
        if (!valid_ || !cmd_.takes(u, r, y)) {
            return;
        }
        follow(u, r, y, ki_per(k_->Ts, true), fixed_derivative(), k_->Ts);
    }

    /**
     * @brief Takes the place of `step(r, y, dt)` while another source drives the plant.
     *
     * It is `track(u, r, y)` over the measured period @p dt. The preload is exact where the next
     * tick has the same @p dt. A @p dt that is not finite and positive refuses the tick: the state
     * holds, and @p u is not recorded.
     *
     * @param u  The input applied to the plant
     * @param r  Reference
     * @param y  Measurement
     * @param dt Time since the last tick [s], finite and positive
     */
    constexpr void track(T u, T r, T y, T dt) {
        if (!valid_ || !cmd_.takes_over(dt, u, r, y)) {
            return;
        }
        follow(u, r, y, ki_per(dt, false), derivative_at(dt), dt);
    }

    /**
     * @brief Records the input the plant received, so that the integral does not wind up against a
     *        clamp after the law.
     *
     * Call it in the same tick as `step()`, after the stage that clamps. The clamp cut off
     * `u_sat − (u + u_ff)`, with u the command `step()` returned. The integral gives back what the
     * last tick added, up to that excess. With a tracking time it unwinds by
     * `min(dt/tracking_time, 1)` of the excess instead, with dt the period of that tick. The next
     * move is from `u_sat − u_ff`. A P or a PD has nothing to wind up, and records only that.
     *
     * @param u_sat The input the plant received
     * @param u_ff  What was added to the law's command before the clamp
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        if (!valid_ || !cmd_.applied(u_sat, u_ff)) {
            return;
        }
        if constexpr (kI) {
            wind_back(cmd_.side_after(u_sat, u_ff), u_sat - (cmd_.last() + u_ff));
        }
    }

    // ---- limits -------------------------------------------------------------------------

    /**
     * @brief Returns the limits in force: the design's, or the last ones `set_limits` took.
     *
     * A limit the law does not hold reads unbounded, as does the integral's on a P or a PD.
     */
    [[nodiscard]] constexpr design::PIDLimits<T> limits() const {
        design::PIDLimits<T> lim{};
        lim.actuator = cmd_.actuator();
        lim.actuator_rate = cmd_.actuator_rate();
        if constexpr (kI) {
            lim.integral = i_.limits();
        }
        return lim;
    }

    /**
     * @brief Changes the limits, from the next tick on.
     *
     * The integral is clamped into its new limits at once. A P or a PD checks the integral's limits
     * and does not keep them. Refused (false, nothing changed) for an end that is NaN or ±Inf, or a
     * lower end above its upper one. A `Law<kRes, T>::Tunable` also refuses to bound what its
     * design left unbounded, which `::Dense` takes. A `Law<kRes, T>`, whose limits are constants of
     * the type, has no `set_limits`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::PIDLimits<T>& lim)
        requires kLimitsHeld
    {
        if (!admits(lim) || !cmd_.set(lim.actuator, lim.actuator_rate, k_->Ts)) {
            return false;
        }
        if constexpr (kIntegralLimit) {
            hold_integral(Bounds<1, T>(lim.integral)); // absolute, and less u_op the box I is clamped into
            const Bounds<1, T> box = i_.box();
            const Clamped<T>   held = damp::clamp_with_side(i_.value, box.lower(0), box.upper(0));
            i_.value = held.value;
            if (held.side != ClampSide::none) {
                i_.base = i_.value; // the clamp took it: nothing of the last step left to give back
            }
        }
        return true;
    }

    // ---- state --------------------------------------------------------------------------

    /**
     * @brief Returns whether the law runs.
     *
     * False when default-constructed, until a design is assigned or `set_gains` takes gains, and
     * when built from a design it refuses. `step()` then returns 0.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Returns what the last tick did: `ok`, or `refused` where an argument was NaN or ±Inf.
     *
     * A measured `dt` that is not positive refuses the tick too. A refused tick changes nothing in
     * the law, and `step` returns the last command, inside the limits in force. It stays `refused`
     * until the next `step` or `track` that is taken, or `reset()`, and a `back_calculate` in
     * between records nothing. A law that is not `valid()` reads `refused`.
     */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return valid_ ? cmd_.status() : UpdateStatus::refused; }

    /** @brief Returns the command of the last `step()`, or the input the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return cmd_.last(); }

    /** @brief Clears the integral, the derivative, and the last command, and keeps the gains and the limits. The next move is from 0, or from the point's u about an operating point. */
    constexpr void reset() {
        if constexpr (kI) {
            i_.value = T{0};
            i_.base = T{0};
        }
        if constexpr (kD) {
            d_ = Deriv{};
        }
        rest();
        set_period(T{0});
        if constexpr (kHO) {
            fade_.clear();
        }
    }

    /** @brief Returns the integral term, in u's units: 0 on a P or a PD. */
    [[nodiscard]] constexpr T i_term() const {
        if constexpr (kI) {
            return i_.value;
        } else {
            return T{0};
        }
    }

    /** @brief Sets the integral term to @p value, clamped into its limits: a preload, or a leak an outer loop applies. One that is NaN or ±Inf changes nothing. */
    constexpr void set_i_term(T value)
        requires kI
    {
        if (!damp::isfinite(value)) {
            return;
        }
        i_.value = i_.clamp(value);
        i_.base = i_.value;
    }

    /** @brief Returns the filtered derivative term, in u's units: 0 on a P or a PI. */
    [[nodiscard]] constexpr T d_term() const {
        if constexpr (kD) {
            return d_.value;
        } else {
            return T{0};
        }
    }

    // ---- gains --------------------------------------------------------------------------

    /**
     * @brief Returns the gains in force: the design's, or the last ones `set_gains` took.
     *
     * A term the mode does not compute reads at its default: `Ki = 0` and `tracking_time = 0` on a
     * P or a PD, and `Kd = 0`, `Tf = 0`, and `c = 1` on a P or a PI. A term a `Law<kRes, T>` leaves
     * out reads at the value its design gave it.
     */
    constexpr design::PIDGains<T> gains() const {
        design::PIDGains<T> g{};
        if constexpr (kS.proportional) {
            g.Kp = k_->Kp;
        }
        g.b = detail::pid_weight_value<kS.b, T>(k_->b);
        if constexpr (kI) {
            g.Ki = k_->i.Ki;
            if constexpr (kTracking) {
                g.tracking_time = k_->i.track.tt;
            }
        }
        if constexpr (kD) {
            g.Kd = k_->d.Kd;
            g.c = detail::pid_weight_value<kS.c, T>(k_->d.c);
            if constexpr (kS.filter) {
                g.Tf = k_->d.f.Tf;
            }
        }
        return g;
    }

    /**
     * @brief Changes the gains, from the next tick on.
     *
     * The integral term keeps its value, so the command does not jump. A law default-constructed,
     * or built from a refused design, is `valid()` after gains it takes, where its sample period is
     * finite and not negative and its limits are boxes.
     *
     * Refused (false, nothing changed) for:
     * - a gain that is not finite, or a `Tf` or a `tracking_time` below 0;
     * - a gain the mode does not compute, such as a `Kd` on a PI;
     * - a coefficient that overflows at the sample period;
     * - on a `Law<kRes, T>::Tunable`, a term its design left out, such as a `Tf` on a design
     *   without a derivative filter, or a `b` other than 1 on one at `b = 1`. `::Dense` takes it.
     *
     * A `Law<kRes, T>`, whose gains are constants of the type, has no `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::PIDGains<T>& g)
        requires kHeld
    {
        if (!take(g, k_->Ts)) {
            return false;
        }
        valid_ = valid_ || (damp::finite_non_negative(k_->Ts) && admits(limits())); // gains, a period, and limits: the whole law
        return true;
    }

    /**
     * @brief Installs another design of `design::pid`, in any scalar: its gains, and its operating point and handover where the law has them.
     *
     * The limits, the integral, and the last command stay, so the command does not jump; a design about
     * another operating point moves it by the difference of their u, as `set_operating_point` does. A law that is
     * not `valid()`, such as one default-constructed, starts as one built from the design, with its
     * limits and its sample period. A relay test's design goes in this way:
     * @code
     * if (out.status == RelayAutotuneStatus::Done) {
     * const auto res = design::pid(
     *     design::Ultimate{.Ku = out.Ku, .Tu = out.Tu}, kTs, design::LoopShape{.phase_margin = 45.0});
     *
     *     if (!pid.set_gains(res)) { } // refused: the loop keeps its gains
     * }
     * @endcode
     *
     * @return false, nothing changed, for a failed design, one at another sample period, or gains
     *         `set_gains(g)` refuses
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::PIDResult<U, Parts>& result) {
        const auto design = damp::as<T>(result);
        if (!detail::install_redesign(*this, design)) {
            return false;
        }
        if constexpr (kPoint) {
            const auto to = detail::pid_point_of<GainSet, T>(design);
            move_point(to.u, to.y);
        }
        if constexpr (kHO) {
            k_.set.fade = detail::pid_fade_of<GainSet, T>(design);
        }
        return true;
    }

    /** @brief Returns the sample period Ts [s]: 0 for a law with no fixed period. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    // ---- operating point ----------------------------------------------------------------

    /**
     * @brief Returns the operating point the law works about: the loop's u_op and y_op, the design's
     *        or the last one `set_operating_point` took.
     *
     * Present on a law whose design is about a point (a linearization as the plant, or an
     * `OperatingPoint` option). The plant's x there is not the law's: a PID reads none of it.
     */
    [[nodiscard]] constexpr design::OperatingPoint<0, 1, 1, T> operating_point() const
        requires kPoint
    {
        return design::OperatingPoint<0, 1, 1, T>{.x = {}, .u = ColVec{k_->point.u}, .y = ColVec{k_->point.y}};
    }

    /**
     * @brief Moves the law to another operating point, from the next tick on.
     *
     * @p op is the plant's point, as every runtime's `set_operating_point` takes it: the law reads
     * its `.u`, 0 when left out, and its `.y`, which it needs, and not its `.x`. The integral, the
     * derivative, and the limits stay where they are, so at rest the command moves by the difference of
     * the points' u. Refused (false, nothing changed) for an entry that is not finite. Absent on a `constexpr` design's `Law<kRes, T>`, whose point is a
     * constant of the type, and on a law whose design took no point.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires(kPoint && kHeld)
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        static_assert(GU <= 1 && GY <= 1, "The point is the plant's: a PID's plant has one input and one output, .u one entry and .y one.");
        static_assert(GY == 1, "A PID reads the point's y (the reading and the reference less y_op): give .y, as linearize's point holds it.");
        if (!detail::point_finite(op)) {
            return false;
        }
        T u{0};
        if constexpr (GU == 1) {
            u = static_cast<T>(op.u(0));
        }
        move_point(u, static_cast<T>(op.y(0)));
        return true;
    }

private:
    // ---- installing a design ------------------------------------------------------------

    /**
     * @brief Store @p g at the period @p Ts when it is in the domain, the mode computes it, the
     *        structure holds it, and no coefficient overflows; on a constexpr design's
     *        Law<kRes, T>, whose gains are the type's, only check it
     */
    [[nodiscard]] constexpr bool take(const design::PIDGains<T>& g, T Ts) {
        const auto set = detail::pid_gain_set<Mode, kS>(g, Ts);
        if (!set) {
            return false;
        }
        if constexpr (kHeld) {
            auto next = *set;
            next.point = k_->point; // the point and the fade are the design's, not the gains'
            next.fade = k_->fade;
            if constexpr (kWeightHeld) {
                d_.prev_x = d_.prev_x + ((next.d.c - k_->d.c) * d_.prev_r); // the last c·r − y at the new c: a retune is no step to differentiate
            }
            k_.set = next;
        }
        return true;
    }

    /**
     * @brief The integral term at rest within the limits @p lim (nothing on a P or a PD, no limits
     *        where the structure leaves them out): built, not assigned, so a constant initializer can
     *        copy the design's limits
     */
    [[nodiscard]] static constexpr Integral integral_within(const Bounds<1, T>& lim) {
        if constexpr (kIntegralLimitHeld) {
            return Integral{.lim = lim};
        } else {
            static_cast<void>(lim);
            return Integral{};
        }
    }

    /**
     * @brief Whether the limits @p lim fit the law: each a box, and none bounding something where
     *        its structure leaves the limit out (a `constexpr` design's Law); a P's or a PD's
     *        integral limits checked and not kept
     */
    [[nodiscard]] static constexpr bool admits(const design::PIDLimits<T>& lim) {
        const bool integral = lim.integral.valid() && (!kI || kIntegralLimit || !detail::bounds_anything(lim.integral));
        return integral && Command::admits(lim.actuator, lim.actuator_rate);
    }

    // ---- the tick -----------------------------------------------------------------------

    /** @brief Keep @p dt as the last tick's period, where back-calculation charges it. */
    constexpr void set_period(T dt) {
        if constexpr (kTracking) {
            dt_ = dt;
        } else {
            static_cast<void>(dt);
        }
    }

    /** @brief [s] The last tick's period: 0 where nothing charges it. */
    [[nodiscard]] constexpr T period() const {
        if constexpr (kTracking) {
            return dt_;
        } else {
            return T{0};
        }
    }

    /** @brief The filtered derivative's coefficients over one period. */
    struct Derivative {
        T a{T{0}}; ///< T_f/(dt + T_f): the pole
        T b{T{0}}; ///< K_d/(dt + T_f): the gain on Δ(c·r − y)
    };

    /** @brief The integral's increment per unit error over `dt`: the stored Kᵢ·T_s at the fixed rate, Kᵢ·dt at a measured one, 0 without an integral. */
    [[nodiscard]] constexpr T ki_per(T dt, bool fixed) const {
        if constexpr (kI) {
            return fixed ? k_->i.ki_ts : k_->i.Ki * dt;
        } else {
            static_cast<void>(dt);
            static_cast<void>(fixed);
            return T{0};
        }
    }

    /** @brief The derivative's pole and gain at the fixed rate, computed when the gains were set: no pole where the structure leaves the filter out. */
    [[nodiscard]] constexpr Derivative fixed_derivative() const {
        if constexpr (kD && kS.filter) {
            return Derivative{k_->d.f.a, k_->d.b};
        } else if constexpr (kD) {
            return Derivative{T{0}, k_->d.b};
        } else {
            return Derivative{};
        }
    }

    /** @brief The derivative's pole and gain over `dt`: one reciprocal shared by both, none without a derivative; K_d/dt and no pole without a filter. */
    [[nodiscard]] constexpr Derivative derivative_at(T dt) const {
        if constexpr (kD) {
            if (k_->d.Kd != T{0}) {
                if constexpr (kS.filter) {
                    const T inv = T{1} / (dt + k_->d.f.Tf);
                    return Derivative{k_->d.f.Tf * inv, k_->d.Kd * inv};
                } else {
                    return Derivative{T{0}, k_->d.Kd * (T{1} / dt)};
                }
            }
        }
        static_cast<void>(dt);
        return Derivative{};
    }

    /** @brief The P term, K_p·(b·r − y), b as the structure holds it; 0 where it leaves the term out. */
    [[nodiscard]] constexpr T proportional(T r, T y) const {
        if constexpr (kS.proportional) {
            return k_->Kp * detail::pid_weighted<kS.b>(k_->b, r, y);
        } else {
            static_cast<void>(r);
            static_cast<void>(y);
            return T{0};
        }
    }

    /**
     * @brief The derivative term over one period: D ← a·D + b·Δ(c·r − y), Δ zero on the first tick
     *        (no derivative kick); D ← b·Δ(c·r − y) where the structure leaves the filter out, and c
     *        as it holds it
     */
    constexpr void differentiate(T r, T y, Derivative k)
        requires kD
    {
        const T x = detail::pid_weighted<kS.c>(k_->d.c, r, y);
        if (d_.first) {
            d_.prev_x = x;
            d_.first = false;
        }
        if constexpr (kS.filter) {
            d_.value = (k.a * d_.value) + (k.b * (x - d_.prev_x));
        } else {
            d_.value = k.b * (x - d_.prev_x); // no pole: D is this tick's alone, held for d_term()
        }
        d_.prev_x = x;
        if constexpr (kWeightHeld) {
            d_.prev_r = r;
        }
    }

    /**
     * @brief One tick over a period `dt`: integral increment @p ki_dt per unit error, derivative
     *        coefficients @p k, the move's box the one formed at T_s at the fixed rate (@p Rate),
     *        else formed at dt
     */
    template<detail::TickRate Rate>
    [[nodiscard]] constexpr T tick(T r, T y, T ki_dt, Derivative k, T dt) {
        const Reading at = about(r, y);
        T             u_unsat = proportional(at.r, at.y);
        if constexpr (kD) {
            differentiate(at.r, at.y, k);
            u_unsat = u_unsat + d_.value;
        }
        if constexpr (kI) {
            i_.base = i_.value;
            i_.value = i_.clamp(i_.value + (ki_dt * (at.r - at.y)));
            u_unsat = u_unsat + i_.value;
        }
        if constexpr (kPoint) {
            u_unsat = u_unsat + k_->point.u; // the terms, then u_op: a sum with the point, no cancellation
        }
        if constexpr (kHO) {
            u_unsat = u_unsat + fade_.carried(u_unsat, fade_factor<Rate>(dt)); // a feedforward to the integral, not saturation
        }
        static_cast<void>(ki_dt);
        static_cast<void>(k);
        // the move's box over the period dt, then the input's
        const Clamped<T> u = (Rate == detail::TickRate::fixed) ? cmd_.emit_with_side(u_unsat) : cmd_.emit_with_side(u_unsat, dt);
        set_period(dt);
        if constexpr (kI) {
            wind_back(u.side, u.value - u_unsat);
        }
        return u.value;
    }

    /** @brief track's memory: the tick's derivative, then I for a next tick at (r, y) of the same period that returns u clamped, left as it is where Kᵢ = 0 since nothing would unwind it, and u the next move's base. */
    constexpr void follow(T u, T r, T y, T ki_dt, Derivative k, T dt) {
        const Reading at = about(r, y);
        T             next = proportional(at.r, at.y); // the next tick's P + D at this (r, y)
        if constexpr (kD) {
            differentiate(at.r, at.y, k);
            if constexpr (kS.filter) {
                next = next + (k.a * d_.value); // Δ(c·r − y) = 0 at the next tick: D only decays
            }
        }
        if constexpr (kI) {
            i_.value = (k_->i.Ki != T{0}) ? i_.clamp(from_point(cmd_.saturate(u)) - next - (ki_dt * (at.r - at.y))) : i_.value;
            i_.base = i_.value;
        }
        static_cast<void>(ki_dt);
        static_cast<void>(k);
        set_period(dt);
        hand_over(u);
    }

    /** @brief @p u recorded as the input applied, the next move's base, and with a Handover the input the next command fades from, clamped into the actuator limits. */
    constexpr void hand_over(T u) {
        cmd_.hand_over(u);
        if constexpr (kHO) {
            fade_.hand_over(cmd_.saturate(u));
        }
    }

    /** @brief A reading and a reference as the terms read them: each less y_op, formed once, about an operating point; as they are without one. */
    struct Reading {
        T r{T{0}}; ///< The reference
        T y{T{0}}; ///< The reading
    };

    /** @brief @p r and @p y as the terms read them (Reading). */
    [[nodiscard]] constexpr Reading about(T r, T y) const {
        if constexpr (kPoint) {
            return Reading{detail::formed(r - k_->point.y), detail::formed(y - k_->point.y)};
        } else {
            return Reading{r, y};
        }
    }

    /** @brief The handover mismatch's factor over a period @p dt: the design's exp(−T_s/fade_time) at the fixed rate (@p Rate), exp(−dt/fade_time) at a measured one. */
    template<detail::TickRate Rate>
    [[nodiscard]] constexpr T fade_factor(T dt) const
        requires kHO
    {
        if constexpr (Rate == detail::TickRate::fixed) {
            static_cast<void>(dt);
            return k_->fade.decay;
        } else {
            return detail::fade_decay(dt, k_->fade.time);
        }
    }

    /**
     * @brief Against a clamp that cut the command from @p side, by @p excess (u_sat − u_unsat): hold
     *        I back toward its base (conditional integration), or with T_t > 0 and Kᵢ ≠ 0 unwind
     *        min(dt/T_t, 1) of the excess; only the first where the structure leaves the tracking
     *        time out
     *
     * The clamp's side decides, where it compared its operands (damp::clamp_with_side), or
     * back_calculate compared the input applied with the command: with none, both are no-ops, the
     * excess unread. So is the hold when the last tick added nothing (Kᵢ = 0, no period: the base
     * is I), and the unwind when dt is 0. On a law
     * designed without a tracking time it is the hold alone, what careful hand-written C does.
     */
    constexpr void wind_back(ClampSide side, T excess)
        requires kI
    {
        if constexpr (kTracking) {
            if (k_->i.track.inv_tt != T{0} && k_->i.Ki != T{0}) {
                if (side != ClampSide::none) {
                    // The whole excess at most: past it an overshoot of the unsaturated value, past twice divergence.
                    i_.value = i_.clamp(i_.value + (damp::min(period() * k_->i.track.inv_tt, T{1}) * excess));
                }
                return;
            }
        }
        detail::hold_against_clamp(i_.value, i_.base, side, excess);
    }

    // ---- the limits it holds ------------------------------------------------------------

    /** @brief Returns the limits on one tick's move, `limits().actuator_rate` times Ts: unbounded where the law holds none. */
    [[nodiscard]] constexpr Bounds<1, T> actuator_move() const { return cmd_.actuator_move(); }

    /** @brief Holds the absolute limits @p lim on I, and about an operating point the box less u_op that I is clamped into, formed where the limit or the point is set. */
    constexpr void hold_integral(const Bounds<1, T>& lim)
        requires kIntegralLimitHeld
    {
        if constexpr (kPoint) {
            i_.hold(lim, k_->point.u);
        } else {
            i_.hold(lim, T{0});
        }
    }

    // ---- the operating point ------------------------------------------------------------

    /**
     * @brief Works about (@p u, @p y) from the next tick on, the limits where they are, and the last c·r − y and
     *        reference re-read about the new y_op, so the derivative sees no step
     */
    constexpr void move_point(T u, T y)
        requires(kPoint && kHeld)
    {
        if constexpr (kD) {
            const T dy = detail::formed(y - k_->point.y);
            d_.prev_x = d_.prev_x + ((T{1} - detail::pid_weight_value<kS.c, T>(k_->d.c)) * dy); // c·(r − y_op) − (y − y_op): 1 − c per unit of y_op
            if constexpr (kWeightHeld) {
                d_.prev_r = d_.prev_r - dy;
            }
        }
        k_.set.point.u = u;
        k_.set.point.y = y;
        if constexpr (kIntegralLimitHeld) {
            hold_integral(i_.lim); // the box less the new u_op, formed from the limits
        }
    }

    /** @brief The command's record at rest: the first move is from u_op about an operating point, from 0 without one. */
    constexpr void rest() {
        if constexpr (kPoint) {
            cmd_.reset(k_->point.u);
        } else {
            cmd_.reset();
        }
    }

    /** @brief The command @p u as the terms make it up: less u_op, formed once, about an operating point; as it is without one. */
    [[nodiscard]] constexpr T from_point(T u) const {
        if constexpr (kPoint) {
            return detail::formed(u - k_->point.u);
        } else {
            return u;
        }
    }
};

/**
 * @brief Deduce the runtime from its design, keeping its scalar: PIDController pid{res} is a PID;
 * through an alias the mode comes from the alias: PIController pi{res};
 */
template<typename T, Holds Parts, PIDMode Mode = PIDMode::PID>
PIDController(const design::PIDResult<T, Parts>&) -> PIDController<T, Mode, void, Parts>;

/** @brief Names the proportional controller, a `PIDController` without an integral or a derivative. */
template<typename T = float, Holds Parts = Holds::none>
using PController = PIDController<T, PIDMode::P, void, Parts>;

/** @brief Names the PI controller, a `PIDController` without a derivative. */
template<typename T = float, Holds Parts = Holds::none>
using PIController = PIDController<T, PIDMode::PI, void, Parts>;

/** @brief Names the PD controller, a `PIDController` without an integral. */
template<typename T = float, Holds Parts = Holds::none>
using PDController = PIDController<T, PIDMode::PD, void, Parts>;

namespace detail {

/** @brief The narrowest mode that computes every term of `g`: no integral at Kᵢ = 0, no derivative at K_d = 0. */
template<typename U>
[[nodiscard]] constexpr PIDMode narrowest_pid_mode(const design::PIDGains<U>& g) {
    const bool has_i = g.Ki != U{0};
    const bool has_d = g.Kd != U{0};
    if (has_i) {
        return has_d ? PIDMode::PID : PIDMode::PI;
    }
    return has_d ? PIDMode::PD : PIDMode::P;
}

/**
 * @brief A PID design deploys as PIDController. The structure is the design's, the narrowest mode its
 *        gains need and the terms within it they hold (PIDStructure): K_d = 0 is a PI, Kᵢ = 0 a PD,
 *        both a P, so the tick computes no term the design has not and stores none of its memory or
 *        gains, and K_p = 0 drops the P term, a setpoint weight at an exact 1 or 0 its multiply,
 *        T_f = 0 the derivative filter's pole (D is K_d/T_s·Δ(c·r − y)), T_t = 0 back-calculation
 *        (conditional integration alone). ::Tunable's set_gains refuses, changing nothing, a gain
 *        that leaves the structure; ::Dense, the full PID, takes it, and is built from either
 *        spelling, its state carried over.
 */
template<typename U, Holds Parts>
struct law_family<design::PIDResult<U, Parts>> : gain_set_family {
    /** @brief The terms the runtime on @p Gains computes: every one on its own members, else those the design's gains need. */
    template<const auto& Res, typename Gains>
    [[nodiscard]] static consteval PIDMode mode() {
        if constexpr (damp::is_same_v<Gains, void>) {
            return PIDMode::PID;
        } else {
            return narrowest_pid_mode(Res.gains);
        }
    }
    template<const auto& Res, typename T, typename Gains>
    using runtime = PIDController<T, mode<Res, Gains>(), Gains, Parts>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        constexpr PIDMode m = narrowest_pid_mode(Res.gains);
        using Set = PIDGainSet<T, m, pid_structure<m>(Res)>;
        auto set = pid_gain_set<m, pid_structure<m>(Res)>(damp::as<T>(Res.gains), static_cast<T>(Res.Ts));
        if (set) {
            set->point = pid_point_of<Set, T>(Res);
            set->fade = pid_fade_of<Set, T>(Res);
        }
        return set;
    }

    /** @brief The Law's own names. */
    template<const auto& Res, typename T>
    struct extras {
        static constexpr PIDMode kMode = narrowest_pid_mode(Res.gains); ///< The terms the tick computes
    };
};

} // namespace detail

} // namespace damp

#pragma pop_macro("PI")
