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
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export (limits() returns its limits types)
#include "damp/controllers/law.hpp"                 // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/toolbox/bounds.hpp"

// Arduino.h defines PI as a macro, which would rewrite PIDMode::PI: set aside for this header.
#pragma push_macro("PI")
#undef PI

namespace damp {

/**
 * @brief Compile-time selection of the PID control-law structure.
 *
 * Picks which terms PIDController computes: the P term always, the integral with PI and PID,
 * the filtered derivative with PD and PID. A design with a gain the mode does not compute is
 * refused.
 */
enum class PIDMode : uint8_t {
    P,
    PI,
    PD,
    PID,
};

namespace detail {

/**
 * @brief True when a PID gain set has no non-finite entry, a non-negative derivative filter and a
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

/**
 * @brief A PIDController's integral memory: its limits (where @p Limited: members, or with
 *        @p Fixed the constants of the type a `constexpr` design's Law reads) and I
 *        (absent on a P or a PD)
 */
template<typename T, bool Limited = true, typename Fixed = void>
struct PIDIntegral {
    static constexpr bool kHeld = Limited && damp::is_same_v<Fixed, void>;  ///< The limits are members
    using Limits = maybe<kHeld, Bounds<1, T>, OffSlot::pid_integral_limit>; ///< The limits on I, where held as members

    [[no_unique_address]] Limits lim{};       ///< The limits on I (u's units): none where the structure leaves them out or they are the type's
    T                            value{T{0}}; ///< The integral term I (u's units)
    T                            base{T{0}};  ///< I before the last tick added to it: what a clamp holds it back toward when T_t = 0 (the step is value − base)

    /** @brief @p v clamped into the limits on I, where held. */
    [[nodiscard]] constexpr T clamp(T v) const {
        if constexpr (Limited) {
            return limits().saturate(v);
        } else {
            return v;
        }
    }

    /** @brief The limits on I as limits() reports them: unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<1, T> limits() const {
        if constexpr (!Limited) {
            return Bounds<1, T>{};
        } else if constexpr (kHeld) {
            return lim;
        } else {
            return Fixed::integral;
        }
    }
};

/** @brief A PIDController's derivative memory (absent on a P or a PI). */
template<typename T>
struct PIDDerivative {
    T    prev_x{T{0}}; ///< Previous c·r − y
    T    value{T{0}};  ///< The filtered derivative term D
    bool first{true};  ///< The next tick seeds prev_x (no derivative kick)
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
 * take theirs from the design (pid_structure): a term the design leaves out, an exact 0 or a
 * setpoint weight at an exact 1 or 0, costs no code and no RAM, under any floating-point flags, and
 * set_gains refuses a gain that would need it (false, nothing changed), as a matrix family's Law
 * refuses a nonzero where its design has an exact 0. The integral and the derivative themselves
 * are the mode's (PIDMode). Each flag is one term's or one limit's, read from the design result:
 * a limit the design leaves out (an InputLimits, InputRateLimits or AntiWindup::limits that bounds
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
};

/** @brief The structure of a setpoint weight @p w as a design gives it: fixed at an exact 1 or 0, else held. */
template<typename U>
[[nodiscard]] constexpr PIDWeight pid_weight_of(U w) {
    if (w == U{1}) {
        return PIDWeight::one;
    }
    return (w == U{0}) ? PIDWeight::zero : PIDWeight::held;
}

/** @brief Whether the finite weight @p w fits the structure @p s: any value where it is held, else exactly the 1 or 0 it fixes. */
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

/** @brief w·r − y for the weight structure @p W: r − y at 1, −y at 0, the member @p w's product where it is held. */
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
 * @brief A PIDController's gains, its fixed sample period and the coefficients at it: the members
 *        a PIDController holds, or the constants of a `constexpr` design's Law<kRes, T>
 *
 * Only the terms @p Mode computes and the structure @p S holds have storage: every term on the
 * runtime, the design's on a `constexpr` design's Law<kRes, T>.
 */
template<typename T, PIDMode Mode, PIDStructure S = PIDStructure{}>
struct PIDGainSet {
    static constexpr bool         constant = false; ///< Members of the runtime, settable
    static constexpr PIDStructure structure = S;    ///< The terms held

    /** @brief Back-calculation's tracking time and its reciprocal. */
    struct Tracking {
        T tt{T{0}};     ///< [s] Tracking time T_t (0: conditional integration)
        T inv_tt{T{0}}; ///< 1/T_t, 0 for T_t = 0
    };

    /** @brief The integral term's gain, tracking time and their coefficients. */
    struct Integral {
        T                                                                        Ki{T{0}};    ///< Continuous integral gain
        T                                                                        ki_ts{T{0}}; ///< Kᵢ·T_s: the increment per unit error at the fixed rate
        [[no_unique_address]] maybe<S.tracking, Tracking, OffSlot::pid_tracking> track{};     ///< The tracking time: none where the structure leaves it out
    };

    /** @brief The derivative filter's time constant and its pole. */
    struct Filter {
        T Tf{T{0}}; ///< [s] Filter time constant
        T a{T{0}};  ///< T_f/(T_s + T_f): the filter's pole at the fixed rate
    };

    using DerivativeWeight = maybe<S.c == PIDWeight::held, T, OffSlot::pid_derivative_weight>; ///< c, where held

    /** @brief The derivative term's gain, filter, setpoint weight and coefficients. */
    struct Derivative {
        T                                                                  Kd{T{0}};                               ///< Derivative gain
        T                                                                  b{T{0}};                                ///< K_d/(T_s + T_f): its gain on Δ(c·r − y) at the fixed rate
        [[no_unique_address]] DerivativeWeight                             c{held_or_off<DerivativeWeight>(T{1})}; ///< Derivative setpoint weight: none where the structure fixes it
        [[no_unique_address]] maybe<S.filter, Filter, OffSlot::pid_filter> f{};                                    ///< The filter: none where the structure leaves it out
    };

    static constexpr bool kI = (Mode == PIDMode::PI) || (Mode == PIDMode::PID); ///< The mode integrates
    static constexpr bool kD = (Mode == PIDMode::PD) || (Mode == PIDMode::PID); ///< The mode differentiates

    using Proportional = maybe<S.proportional, T, OffSlot::pid_proportional>;              ///< K_p, where held
    using SetpointWeight = maybe<S.b == PIDWeight::held, T, OffSlot::pid_setpoint_weight>; ///< b, where held

    [[no_unique_address]] Proportional                                         Kp{};                                 ///< Proportional gain: none where the structure leaves the P term out
    [[no_unique_address]] SetpointWeight                                       b{held_or_off<SetpointWeight>(T{1})}; ///< Proportional setpoint weight: none where the structure fixes it
    T                                                                          Ts{T{0}};                             ///< [s] The fixed-rate tick's period (0: none)
    [[no_unique_address]] maybe<kI, Integral, OffSlot::pid_integral_gains>     i{};                                  ///< The integral's gains: none on a P or a PD
    [[no_unique_address]] maybe<kD, Derivative, OffSlot::pid_derivative_gains> d{};                                  ///< The derivative's gains: none on a P or a PI
};

} // namespace detail

namespace design {

/**
 * @struct PIDLimits
 * @brief The limits of a PID law: on its command, on the command's move and on its integral term
 *
 * Unbounded by default. design::pid sets the ones a law starts with from its options (InputLimits,
 * InputRateLimits, AntiWindup::limits), and the law reads and changes them at run time with
 * PIDController::limits and PIDController::set_limits.
 *
 * @p input_rate bounds the command's rate, in u's units per second, as StateFeedbackLimits'
 * does: each tick's move u_k − u_{k−1} is at most input_rate·T_s, or input_rate·dt on
 * step(r, y, dt). @p integral clamps the integral term I, which enters u with unit gain, so it is in u's
 * units. That differs from StateFeedbackLimits::integral, which bounds the LQ integrators ξ ≈ ∫e dt
 * in the units of e times seconds.
 */
template<typename T = double>
struct PIDLimits {
    Bounds<1, T> input{};      ///< The command u [lower, upper]
    Bounds<1, T> input_rate{}; ///< The command's rate [lower, upper], in u's units per second
    Bounds<1, T> integral{};   ///< The integral term I, in u's units

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PIDLimits<U> as() const {
        return PIDLimits<U>{.input = input.template as<U>(), .input_rate = input_rate.template as<U>(), .integral = integral.template as<U>()};
    }
};

/**
 * @struct PIDGains
 * @brief 2-DOF continuous-time PID gains, setpoint weights, derivative filter and tracking time
 *
 * The gains a design hands its runtime (PIDResult::gains), and the ones the runtime takes at run
 * time (PIDController::gains, set_gains), with the analysis maps of the continuous law: to_tf,
 * to_tf_ff, eval_fb, eval_ff, to_ss and to_ss_2dof. An aggregate: every field has a safe default
 * (no back-calculation, b = c = 1, unfiltered derivative), so name only the knobs you set —
 * `design::PIDGains{.Kp = 4.0, .Ki = 8.0}`. A design is design::pid's: a rule on a model, or the
 * gains you have, `design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, Ts, opts...)`, whose
 * options set the rest (DerivativeFilter, SetpointWeights, AntiWindup) and the limits
 * (InputLimits), which are not gains. An output limit is enough for anti-windup: with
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
    [[nodiscard]] constexpr auto as() const {
        return PIDGains<U>{
            static_cast<U>(Kp),
            static_cast<U>(Ki),
            static_cast<U>(Kd),
            static_cast<U>(tracking_time),
            static_cast<U>(b),
            static_cast<U>(c),
            static_cast<U>(Tf),
        };
    }

    /**
     * @brief Error-channel C(s) = Kp + Ki/s + Kd s/(1 + Tf s)
     *
     * Feedback law (y → −u at r = 0). Bode / series / feedback of L use this
     * map. Setpoint weights b, c do not appear. Tf = 0 is the ideal
     * (Kd s² + Kp s + Ki)/s.
     */
    [[nodiscard]] constexpr TransferFunction<3, 3, T> to_tf() const {
        return TransferFunction<3, 3, T>{
            .num = {(Kp * Tf) + Kd, Kp + (Ki * Tf), Ki}, // (Kp Tf + Kd) s² + (Kp + Ki Tf) s + Ki
            .den = {Tf, T{1}, T{0}},                     // Tf s² + s
        };
    }

    /**
     * @brief Setpoint-channel C_ff(s) = b Kp + Ki/s + c Kd s/(1 + Tf s)
     *
     * Tracking is T_yr = C_ff P / (1 + C_fb P). Equals @ref to_tf when b = c = 1.
     */
    [[nodiscard]] constexpr TransferFunction<3, 3, T> to_tf_ff() const {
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
     * @brief Error-channel realization C(s) = Kₚ + Kᵢ/s + K_d s/(1 + T_f s), the map of @ref to_tf
     *
     * States: the integral of e, and the derivative filter state, as in @ref to_ss_2dof
     * (its error column). With K_d = 0 the filter state has no input and no output.
     *
     * @return The realization, or nullopt when K_d ≠ 0 and T_f ≤ 0 (an unfiltered derivative is not proper)
     */
    [[nodiscard]] constexpr damp::optional<StateSpace<2, 1, 1, T>> to_ss() const {
        const auto two = to_ss_2dof();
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
     * channel @ref to_tf_ff from r and the error channel @ref to_tf from −y. With K_d = 0 the
     * filter state has no input and no output; it sits at −1/T_f (−1 when T_f = 0) and cancels
     * from every transfer function.
     *
     * @return The realization, or nullopt when K_d ≠ 0 and T_f ≤ 0 (an unfiltered derivative is not proper)
     */
    [[nodiscard]] constexpr damp::optional<StateSpace<2, 2, 1, T>> to_ss_2dof() const {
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
 * @brief A PID design deployed at a sample period: the continuous gains, the limits the law starts with, and T_s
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
 * @see design::pid
 * @see Åström & Hägglund, "Advanced PID Control" (2006), Sec. 3.3
 */
template<typename T = double>
struct [[nodiscard]] PIDResult {
    PIDGains<T>  gains{};                             ///< The continuous gains: Kp, Kᵢ, K_d, the filter's T_f, the setpoint weights b and c, and the tracking time T_t
    PIDLimits<T> limits{};                            ///< The limits the law starts with: on the command, on its move and on the integral term
    T            Ts{T{0}};                            ///< The sample period of the fixed-rate tick [s]
    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PIDResult<U> as() const {
        return PIDResult<U>{gains.template as<U>(), limits.template as<U>(), static_cast<U>(Ts), success, status};
    }
};


} // namespace design

namespace detail {

/**
 * @brief The structure of the PID design @p r in the mode @p Mode: each term its gains leave out,
 *        K_p = 0, a setpoint weight at an exact 1 or 0, T_f = 0, T_t = 0, left out; the D term's
 *        only with a derivative, the tracking time only with an integral, the others held
 *
 * The limits it leaves out too: the command's (siso_shape_of) and, with an integral, the I term's.
 * It is a checked design's: pid_structure describes a `constexpr` design's Law and ::Tunable.
 */
template<PIDMode Mode, typename U>
[[nodiscard]] constexpr PIDStructure pid_structure(const design::PIDResult<U>& r) {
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
    return s;
}

/**
 * @brief Whether the gains @p g, in their domain, fit the structure @p S in the mode @p Mode: every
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
 * @brief 2-DOF PID runtime: fixed-rate step(r, y), measured-period step(r, y, dt), gains and limits settable at run time
 *
 * One runtime for the four laws: @ref PIDMode picks the terms the tick computes (P, PI, PD, PID),
 * and the aliases PController, PIController and PDController name the narrower ones. A design
 * with a gain its mode does not compute (K_d ≠ 0 on a PI, Kᵢ ≠ 0 on a P or a PD), a failed
 * design, a non-finite gain, a T_f or tracking time below 0, a T_s that is not positive or a
 * limit that is not a box is refused at construction: ill-formed under constant evaluation
 * (`constinit` deploy); at run time it leaves the controller invalid (valid() false, output 0),
 * as every law does.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, y) | one tick at the design's T_s, on coefficients computed when the gains were set |
 * | step(r, y, dt) | one tick over a measured period dt [s] (jitter, a variable-rate loop) |
 * | track(u, r, y), track(u, r, y, dt) | in place of each step while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | a clamp after the law: the input the plant received |
 * | gains(), set_gains(g) | the continuous gains in force (design::PIDGains); change them at run time |
 * | limits(), set_limits(lim) | the command's, its move's and the integral's limits (design::PIDLimits); change them at run time |
 * | i_term(), d_term(), set_i_term(v) | the integral term I and the filtered derivative D, both in u's units |
 * | last_command(), sample_time(), valid(), reset() | the last command; T_s; whether the design ran; clear I, D and the last command |
 *
 * Control law, at T_s or at dt in its place:
 * @f[
 *   I \leftarrow I + K_i T_s\,e,\quad
 *   D \leftarrow \tfrac{T_f}{T_s + T_f} D + \tfrac{K_d}{T_s + T_f}\,\Delta(c r - y),\quad
 *   u = \mathrm{sat}\big(K_p(b r - y) + I + D\big)
 * @f]
 * The first tick seeds Δ with zero (no derivative kick). The integral is clamped into
 * limits().integral, the command's move from the last one into limits().input_rate·T_s, then the
 * command into limits().input, and the integral holds against those clamps (it gives back what
 * the tick added, up to what they cut off: conditional integration), or with a tracking time
 * T_t > 0 unwinds by back-calculation, ΔI = min(T_s/T_t, 1)·(u − u_unsat). The move is from the
 * law's share of the input applied last tick: its last command, or u_sat − u_ff after a
 * back_calculate, or the u a track handed over from (0 after construction and reset). The move
 * limit is a rate, in u's units per second: the move is at most input_rate·T_s on step(r, y), and
 * input_rate·dt on step(r, y, dt).
 * The fixed-rate tick divides by nothing and converts no rate: its coefficients are computed when
 * the gains are set, and 1/T_t with them, and its move box, input_rate·T_s, when the limits are
 * set. The measured tick takes one reciprocal, 1/(dt + T_f), for the derivative, and none without
 * one, and forms its move box at dt.
 *
 * Gains and limits are tunable at run time, get-modify-set, and take effect at the next tick:
 * @code
 * auto g = pid.gains();
 * g.Kp = 2.5f;
 * if (!pid.set_gains(g)) { } // refused: nothing changed
 * auto lim = pid.limits();
 * lim.input = {.lower = -v_bus, .upper = v_bus};
 * if (!pid.set_limits(lim)) { }
 * @endcode
 * The integral is held as the I term, in u's units, not as ∫e, so a new Kᵢ changes its rate
 * and not its value: retuning does not bump the command.
 *
 * While another source drives the plant (an operator, another law), track(u, r, y) takes the
 * place of step(r, y): the tick's derivative memory, then the integral preloaded so that
 * step(r, y) at this r and y returns u clamped into the input limits, and u recorded as the
 * command applied, the base of the first move. There is no mode: the law tracks for as long as
 * the caller calls track, and the first step after it hands over. A P or a PD has nothing to
 * preload; track keeps its derivative memory current, so the first step has no kick.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constinit auto c = PIDController{
 *     design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, kTs).as<float>()};
 * float u = c.step(r, y);
 * @endcode
 *
 * A law only ever ticked by step(r, y, dt) needs no T_s: default-construct it and set_gains,
 * set_limits. Default-constructed it has no gains, so it is not valid() and commands 0 until
 * set_gains takes some. Its step(r, y) then has no period to integrate or differentiate over: the
 * integral and the derivative hold, and a bounded move limit allows no move.
 *
 * Angle input: pass r′ = y + wrap_pi(r − y), the reference nearest the measurement,
 * `pid.step(y + wrap_pi(r - y), y)`, so P and I see the short-way error. With c ≠ 1
 * (derivative on measurement) D also reads y, so unwrap y first with @ref PhaseUnwrapper.
 * Keep b = 1 on an angle axis: with b ≠ 1, P carries −Kₚ(1 − b)·y, which depends on the
 * absolute angle and the turn count rather than on the error.
 *
 * MATLAB® equivalent: design with `pid(...)` then `c2d` (matlab::pid, matlab::c2d); runtime is the
 * discrete law.
 * A profiled PID takes its setpoint from a motion profile each tick (the motion pack's
 * trapezoidal profile, not yet public).
 * @see Åström & Hägglund, "Advanced PID Control" (2006), Sec. 3.3–4.4, §3.5 (anti-windup, bumpless transfer)
 *
 * @tparam T     Scalar
 * @tparam Mode  The terms the tick computes
 * @tparam Gains Where the gains live: void, the default, for members, every term held
 *               (detail::PIDGainSet, settable); the members of the terms a `constexpr` design holds
 *               (detail::PIDGainSet of its detail::PIDStructure, Law<kRes, T>::Tunable); or that design's
 *               constants (detail::ConstantPIDGains, Law<kRes, T>)
 */
// The default is void, not detail::PIDGainSet<T, Mode>: a default that names T and Mode crashes clang 23 deducing through the PIController alias.
template<typename T = float, PIDMode Mode = PIDMode::PID, typename Gains = void>
class PIDController {
    static constexpr bool kI = (Mode == PIDMode::PI) || (Mode == PIDMode::PID);                                       ///< The tick integrates
    static constexpr bool kD = (Mode == PIDMode::PD) || (Mode == PIDMode::PID);                                       ///< The tick differentiates
    using GainSet = damp::conditional_t<damp::is_same_v<Gains, void>, detail::PIDGainSet<T, Mode>, Gains>;            ///< The gains' storage
    static constexpr bool                 kHeld = !GainSet::constant;                                                 ///< The gains are members: set_gains changes them
    static constexpr detail::PIDStructure kS = GainSet::structure;                                                    ///< The terms held: every one on the runtime, the design's on its Law and ::Tunable
    using Fixed = detail::fixed_limits_t<GainSet>;                                                                    ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>;                                                 ///< The limits are members: set_limits changes them
    using Command = detail::SisoCommand<T, kS.siso, Fixed>;                                                           ///< The command's limits held, and its record
    static constexpr bool kIntegralLimit = kI && kS.integral_limit;                                                   ///< The I term's limits are held
    using Integral = detail::maybe<kI, detail::PIDIntegral<T, kIntegralLimit, Fixed>, detail::OffSlot::pid_integral>; ///< The integral term, where the mode has one
    using Deriv = detail::maybe<kD, detail::PIDDerivative<T>, detail::OffSlot::pid_derivative>;                       ///< The derivative term, where the mode has one
    using Period = detail::maybe<(kI && kS.tracking), T, detail::OffSlot::pid_period>;                                ///< The last tick's period, where back-calculation charges it

    template<typename, PIDMode, typename>
    friend class PIDController;

public:
    /** @brief No gains: not valid(), step() returns 0, until a design is assigned or set_gains takes gains (T_s 0: the measured tick's). */
    constexpr PIDController() noexcept = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr PIDController(const design::PIDResult<U>& r) // NOLINT(google-explicit-constructor): assign-from-design
        : PIDController(r.template as<T>()) {}

    /**
     * @brief From a design result. Non-explicit for assign-from-design:
     * `PIController c = design::pid(model, Ts, rule).as<float>();`
     */
    constexpr PIDController(const design::PIDResult<T>& r) // NOLINT(google-explicit-constructor): assign-from-design
        : cmd_(r.limits.input, r.limits.input_rate, r.Ts), i_(integral_within(r.limits.integral)) {
        if (!r.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(r.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (!detail::pid_mode_realizes<Mode>(r.gains.Ki, r.gains.Kd) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(); // the mode cannot realize a gain: a PI's D term, a P's or a PD's I term
        }
        if (!damp::finite_positive(r.Ts) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_sample_time);
        }
        valid_ = r.success && damp::finite_positive(r.Ts) && admits(r.limits) && take(r.gains, r.Ts);
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a non-finite gain, Tf or tracking_time below 0, or a limit that is not a box
        }
    }

    /**
     * @brief The same law, with its live state, in another scalar, off a Law<kRes, T>'s gains onto
     *        members, or into a mode with more terms
     *
     * A term @p o does not compute starts at rest: a PI made a PID keeps its integral, and its
     * derivative seeds on the next tick, with no kick. The gains @p o reads (0 for its missing
     * terms) are the new law's until a set_gains.
     */
    template<typename U, PIDMode M, typename G>
        requires(kHeld && detail::pid_mode_covers(Mode, M))
    constexpr explicit PIDController(const PIDController<U, M, G>& o)
        : cmd_(o.cmd_, static_cast<T>(o.sample_time())),
          h_(detail::held_or_off<Period>(static_cast<T>(o.period()))),
          i_(integral_within(o.limits().integral.template as<T>())) {
        using From = PIDController<U, M, G>;
        valid_ = o.valid_ && admits(o.limits().template as<T>()) && take(o.gains().template as<T>(), static_cast<T>(o.sample_time()));
        if constexpr (From::kI) {
            i_.value = static_cast<T>(o.i_.value);
            i_.base = static_cast<T>(o.i_.base);
        }
        if constexpr (From::kD) {
            d_.prev_x = static_cast<T>(o.d_.prev_x);
            d_.value = static_cast<T>(o.d_.value);
            d_.first = o.d_.first;
        }
    }

    /**
     * @brief False when default-constructed, until a design is assigned or set_gains takes gains,
     *        and when built from a design it refuses: step() returns 0
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief One fixed-rate tick at sample_time(): u from the reference @p r and the measurement @p y. */
    [[nodiscard]] constexpr T step(T r, T y) {
        if (!valid_) {
            return T{0};
        }
        return tick<true>(r, y, ki_per(k_.Ts, true), fixed_derivative(), k_.Ts);
    }

    /**
     * @brief One tick over the measured period @p dt [s]
     *
     * Kᵢ·dt and the derivative's coefficients for this dt, one reciprocal 1/(dt + T_f) shared by
     * both (none without a derivative). A @p dt that is not finite and positive holds the state
     * and returns the last command; a back_calculate after it is a no-op. A back_calculate after
     * a measured tick charges that tick's dt. The move is clamped into limits().input_rate·dt.
     */
    [[nodiscard]] constexpr T step(T r, T y, T dt) {
        if (!valid_) {
            return T{0};
        }
        if (!damp::finite_positive(dt)) {
            held();
            return cmd_.last();
        }
        return tick<false>(r, y, ki_per(dt, false), derivative_at(dt), dt);
    }

    /**
     * @brief In place of step(@p r, @p y) while another source drives the plant: the memory that starts the next command from @p u, the input applied
     *
     * The derivative memory moves as the tick's, then the integral is preloaded so that
     * step(@p r, @p y) at this same r and y returns @p u clamped into the input limits (the
     * setpoint weight b included), then clamped into the integral limits, which leaves the command
     * short of u by what that clamp took. @p u is recorded as the command applied, so a
     * back_calculate of it finds no excess, and the first step's move is from it. A P or a PD has
     * nothing to preload: its derivative memory is kept current, so the first step has no kick.
     */
    constexpr void track(T u, T r, T y) {
        if (!valid_) {
            return;
        }
        follow(u, r, y, ki_per(k_.Ts, true), fixed_derivative(), k_.Ts);
    }

    /**
     * @brief In place of step(@p r, @p y, @p dt): track(@p u, @p r, @p y) for the next measured tick
     *
     * The preload is exact for a next tick of the same @p dt. A @p dt that is not finite and
     * positive holds the state and records @p u.
     */
    constexpr void track(T u, T r, T y, T dt) {
        if (!valid_) {
            return;
        }
        if (!damp::finite_positive(dt)) {
            held();
            cmd_.hand_over(u);
            return;
        }
        follow(u, r, y, ki_per(dt, false), derivative_at(dt), dt);
    }

    /**
     * @brief Anti-windup after a downstream clamp: the integral holds against the excess
     *        u_sat − (u + u_ff), or with a tracking time unwinds by min(h/T_t, 1) of it, and the
     *        next move is from u_sat − u_ff
     *
     * Call after the stage that clamps the summed command, in the same tick as step(): @p u_sat
     * is what the plant received, @p u_ff whatever was added to this law's command before the
     * clamp, u the command step() returned (@ref last_command) and h that tick's period, T_s or
     * the measured dt. With T_t = 0 the integral gives back what the last tick added, up to the
     * excess. The move limit's next box is about u_sat − u_ff, the law's share of what went out.
     * A P or a PD has nothing to wind up: it records only that.
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        if constexpr (kI) {
            if (valid_) {
                wind_back(cmd_.side_after(u_sat, u_ff), u_sat - (cmd_.last() + u_ff));
            }
        }
        cmd_.applied(u_sat, u_ff);
    }

    /** @brief The command the last step() returned, or the input the last track() recorded. */
    [[nodiscard]] constexpr T last_command() const { return cmd_.last(); }

    /** @brief Clear the integral, the derivative and the last command, the next move's base 0; keeps the gains and the limits. */
    constexpr void reset() {
        if constexpr (kI) {
            i_.value = T{0};
            i_.base = T{0};
        }
        if constexpr (kD) {
            d_.prev_x = T{0};
            d_.value = T{0};
            d_.first = true;
        }
        cmd_.reset();
        set_period(T{0});
    }

    /**
     * @brief The continuous gains in force: the design's, or the last set_gains
     *
     * A term the mode does not compute reads at its default: Kᵢ = 0 and T_t = 0 on a P or a PD,
     * K_d = 0, T_f = 0 and c = 1 on a P or a PI. A term the structure leaves out reads at the value
     * its design gave it: K_p, T_f or T_t 0, b or c its 1 or 0.
     */
    [[nodiscard]] constexpr design::PIDGains<T> gains() const {
        design::PIDGains<T> g{};
        if constexpr (kS.proportional) {
            g.Kp = k_.Kp;
        }
        g.b = detail::pid_weight_value<kS.b, T>(k_.b);
        if constexpr (kI) {
            g.Ki = k_.i.Ki;
            if constexpr (kS.tracking) {
                g.tracking_time = k_.i.track.tt;
            }
        }
        if constexpr (kD) {
            g.Kd = k_.d.Kd;
            g.c = detail::pid_weight_value<kS.c, T>(k_.d.c);
            if constexpr (kS.filter) {
                g.Tf = k_.d.f.Tf;
            }
        }
        return g;
    }

    /**
     * @brief Change the gains at run time; the next tick uses them
     *
     * Recomputes the fixed-rate coefficients at sample_time() and keeps the integral I: it is the
     * I term, in u's units, so a new Kᵢ changes its rate and not its value, and the command does
     * not jump. Refused (false, nothing changed) for a non-finite gain, a Tf or a
     * tracking_time below 0 or not finite, a gain the mode does not compute (K_d ≠ 0 on a PI,
     * Kᵢ ≠ 0 on a P or a PD), one a `constexpr` design's Law left out (a T_f ≠ 0 on a law designed
     * without a filter, a b ≠ 1 on one designed at b = 1; detail::PIDStructure), or a coefficient
     * that overflows at sample_time().
     *
     * The gains are all a PID runs on, with T_s (0 for a law only ticked at a measured dt) and its
     * limits: a law default-constructed, or built from a refused design, is valid() after gains it
     * takes, when its T_s is finite and not negative and its limits are boxes.
     *
     * @code
     * auto g = pid.gains();
     * g.Kp = 2.5f;
     * if (!pid.set_gains(g)) { } // refused: nothing changed
     * @endcode
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::PIDGains<T>& g)
        requires kHeld
    {
        if (!take(g, k_.Ts)) {
            return false;
        }
        valid_ = valid_ || (damp::finite_non_negative(k_.Ts) && admits(limits())); // gains, a period and limits: the whole law
        return true;
    }

    /** @brief The limits in force: the design's, or the last set_limits (unbounded where none is held; the integral's on a P or a PD). */
    [[nodiscard]] constexpr design::PIDLimits<T> limits() const {
        design::PIDLimits<T> lim{};
        lim.input = cmd_.input();
        lim.input_rate = cmd_.input_rate();
        if constexpr (kI) {
            lim.integral = i_.limits();
        }
        return lim;
    }

    /**
     * @brief Change the limits at run time; the next tick clamps into them
     *
     * The integral is clamped into the new integral limits at once, and the next move is from the
     * last command as before. Refused (false, nothing changed) when an end is NaN or ±Inf, or a
     * lower end is above its upper one, and on a `constexpr` design's ::Tunable for a limit its design
     * left out that bounds something: it holds no code for it (the runtime, `::Dense`, takes any).
     * A P or a PD has no integral: its integral limits are checked and not kept. Absent on a
     * `constexpr` design's Law, whose limits are constants of the type, as its gains are.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::PIDLimits<T>& lim)
        requires kLimitsHeld
    {
        if (!admits(lim) || !cmd_.set(lim.input, lim.input_rate, k_.Ts)) {
            return false;
        }
        if constexpr (kIntegralLimit) {
            i_.lim = Bounds<1, T>(lim.integral);
            const Clamped<T> held = damp::clamp_with_side(i_.value, i_.lim.lower(0), i_.lim.upper(0));
            i_.value = held.value;
            if (held.side != ClampSide::none) {
                i_.base = i_.value; // the clamp took it: nothing of the last step left to give back
            }
        }
        return true;
    }

    /** @brief Whether the law holds a limit on its command: the runtime does; a `constexpr` design's Law only where its design gives an InputLimits. */
    static constexpr bool holds_input_limit = Command::holds_input;

    /** @brief Whether the law holds a limit on its command's move: the runtime does; a `constexpr` design's Law only where its design gives an InputRateLimits. */
    static constexpr bool holds_move_limit = Command::holds_input_rate;

    /** @brief The limits on one tick's move at sample_time(): limits().input_rate·T_s, formed when the limit was set (unbounded where none is held). */
    [[nodiscard]] constexpr Bounds<1, T> input_move() const { return cmd_.input_move(); }

    /** @brief The integral term I (u's units; 0 on a P or a PD). */
    [[nodiscard]] constexpr T i_term() const {
        if constexpr (kI) {
            return i_.value;
        } else {
            return T{0};
        }
    }

    /** @brief I ← @p value clamped into the integral limits: a preload, or a leak an outer loop applies. */
    constexpr void set_i_term(T value)
        requires kI
    {
        i_.value = i_.clamp(value);
        i_.base = i_.value;
    }

    /** @brief The filtered derivative term D (u's units; 0 on a P or a PI). */
    [[nodiscard]] constexpr T d_term() const {
        if constexpr (kD) {
            return d_.value;
        } else {
            return T{0};
        }
    }

    /** @brief [s] The fixed-rate tick's sample period T_s (0 for a law with no fixed period). */
    [[nodiscard]] constexpr T sample_time() const { return k_.Ts; }

private:
    /**
     * @brief Store @p g at the period @p Ts when it is in the domain, the mode computes it, the
     *        structure holds it and no coefficient overflows; on a constexpr design's
     *        Law<kRes, T>, whose gains are the type's, only check it
     */
    [[nodiscard]] constexpr bool take(const design::PIDGains<T>& g, T Ts) {
        const auto set = detail::pid_gain_set<Mode, kS>(g, Ts);
        if (!set) {
            return false;
        }
        if constexpr (kHeld) {
            k_ = *set;
        }
        return true;
    }

    /**
     * @brief The integral term at rest within the limits @p lim (nothing on a P or a PD, no limits
     *        where the structure leaves them out): built, not assigned, so a constant initializer can
     *        copy the design's limits
     */
    [[nodiscard]] static constexpr Integral integral_within(const Bounds<1, T>& lim) {
        if constexpr (kIntegralLimit && kLimitsHeld) {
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
        return integral && Command::admits(lim.input, lim.input_rate);
    }

    /** @brief Keep @p h as the last tick's period, where back-calculation charges it. */
    constexpr void set_period(T h) {
        if constexpr (kI && kS.tracking) {
            h_ = h;
        } else {
            static_cast<void>(h);
        }
    }

    /** @brief [s] The last tick's period: 0 where nothing charges it. */
    [[nodiscard]] constexpr T period() const {
        if constexpr (kI && kS.tracking) {
            return h_;
        } else {
            return T{0};
        }
    }

    /** @brief A measured tick that did not run (dt not finite and positive): no period, and nothing of the last step for a back_calculate to give back. */
    constexpr void held() {
        set_period(T{0});
        if constexpr (kI) {
            i_.base = i_.value;
        }
    }

    /** @brief The filtered derivative's coefficients over one period. */
    struct Derivative {
        T a{T{0}}; ///< T_f/(dt + T_f): the pole
        T b{T{0}}; ///< K_d/(dt + T_f): the gain on Δ(c·r − y)
    };

    /** @brief The integral's increment per unit error over @p h: the stored Kᵢ·T_s at the fixed rate, Kᵢ·h at a measured one, 0 without an integral. */
    [[nodiscard]] constexpr T ki_per(T h, bool fixed) const {
        if constexpr (kI) {
            return fixed ? k_.i.ki_ts : k_.i.Ki * h;
        } else {
            static_cast<void>(h);
            static_cast<void>(fixed);
            return T{0};
        }
    }

    /** @brief The derivative's pole and gain at the fixed rate, computed when the gains were set: no pole where the structure leaves the filter out. */
    [[nodiscard]] constexpr Derivative fixed_derivative() const {
        if constexpr (kD && kS.filter) {
            return Derivative{k_.d.f.a, k_.d.b};
        } else if constexpr (kD) {
            return Derivative{T{0}, k_.d.b};
        } else {
            return Derivative{};
        }
    }

    /** @brief The derivative's pole and gain over @p dt: one reciprocal shared by both, none without a derivative; K_d/dt and no pole without a filter. */
    [[nodiscard]] constexpr Derivative derivative_at(T dt) const {
        if constexpr (kD) {
            if (k_.d.Kd != T{0}) {
                if constexpr (kS.filter) {
                    const T inv = T{1} / (dt + k_.d.f.Tf);
                    return Derivative{k_.d.f.Tf * inv, k_.d.Kd * inv};
                } else {
                    return Derivative{T{0}, k_.d.Kd * (T{1} / dt)};
                }
            }
        }
        static_cast<void>(dt);
        return Derivative{};
    }

    /** @brief The P term, K_p·(b·r − y), b as the structure holds it; 0 where it leaves the term out. */
    [[nodiscard]] constexpr T proportional(T r, T y) const {
        if constexpr (kS.proportional) {
            return k_.Kp * detail::pid_weighted<kS.b>(k_.b, r, y);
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
        const T x = detail::pid_weighted<kS.c>(k_.d.c, r, y);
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
    }

    /**
     * @brief One tick over a period @p h: integral increment @p ki_h per unit error, derivative
     *        coefficients @p k, the move's box the one formed at T_s when @p Fixed, else formed at h
     */
    template<bool Fixed>
    [[nodiscard]] constexpr T tick(T r, T y, T ki_h, Derivative k, T h) {
        T u_unsat = proportional(r, y);
        if constexpr (kD) {
            differentiate(r, y, k);
            u_unsat = u_unsat + d_.value;
        }
        if constexpr (kI) {
            i_.base = i_.value;
            i_.value = i_.clamp(i_.value + (ki_h * (r - y)));
            u_unsat = u_unsat + i_.value;
        }
        static_cast<void>(ki_h);
        static_cast<void>(k);
        const Clamped<T> u = Fixed ? cmd_.emit_with_side(u_unsat) : cmd_.emit_with_side(u_unsat, h); // the move's box over the period h, then the input's
        set_period(h);
        if constexpr (kI) {
            wind_back(u.side, u.value - u_unsat);
        }
        return u.value;
    }

    /** @brief track's memory: the tick's derivative, then I for a next tick at (r, y) of the same period that returns u clamped, and u the next move's base. */
    constexpr void follow(T u, T r, T y, T ki_h, Derivative k, T h) {
        T next = proportional(r, y); // the next tick's P + D at this (r, y)
        if constexpr (kD) {
            differentiate(r, y, k);
            if constexpr (kS.filter) {
                next = next + (k.a * d_.value); // Δ(c·r − y) = 0 at the next tick: D only decays
            }
        }
        if constexpr (kI) {
            i_.value = i_.clamp(cmd_.saturate(u) - next - (ki_h * (r - y)));
            i_.base = i_.value;
        }
        static_cast<void>(ki_h);
        static_cast<void>(k);
        set_period(h);
        cmd_.hand_over(u);
    }

    /**
     * @brief Against a clamp that cut the command from @p side, by @p excess (u_sat − u_unsat): hold
     *        I back toward its base (conditional integration), or with T_t > 0 and Kᵢ ≠ 0 unwind
     *        min(h/T_t, 1) of the excess; only the first where the structure leaves the tracking
     *        time out
     *
     * The clamp's side decides, where it compared its operands (damp::clamp_with_side), or
     * back_calculate compared the input applied with the command: with none, both are no-ops, the
     * excess unread. So is the hold when the last tick added nothing (Kᵢ = 0, no period: the base
     * is I, as a measured tick that did not run leaves it), and the unwind when h is 0. On a law
     * designed without a tracking time it is the hold alone, what careful hand-written C does.
     */
    constexpr void wind_back(ClampSide side, T excess)
        requires kI
    {
        if constexpr (kS.tracking) {
            if (k_.i.track.inv_tt != T{0} && k_.i.Ki != T{0}) {
                if (side != ClampSide::none) {
                    // The whole excess at most: past it an overshoot of the unsaturated value, past twice divergence.
                    i_.value = i_.clamp(i_.value + (damp::min(period() * k_.i.track.inv_tt, T{1}) * excess));
                }
                return;
            }
        }
        detail::hold_against_clamp(i_.value, i_.base, side, excess);
    }


    [[no_unique_address]] GainSet                           k_{};          ///< The gains, T_s and the coefficients at it: members, or no storage on a constexpr design's Law<kRes, T>
    Command                                                 cmd_{};        ///< The command's limits and its move's (those held), the last command step() returned or track() recorded, and the next move's base
    [[no_unique_address]] Period                            h_{};          ///< [s] The last tick's period, which back_calculate's unwind charges (0: none): none without a tracking time
    [[no_unique_address]] Integral                          i_{};          ///< The integral term: no storage on a P or a PD
    [[no_unique_address]] Deriv                             d_{};          ///< The derivative term: no storage on a P or a PI
    [[no_unique_address]] detail::Validity<kS.siso.checked> valid_{false}; ///< False with no gains (default-constructed) and when built from a design it refuses (step() returns 0); always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/**
 * @brief Deduce the runtime from its design, keeping its scalar: PIDController pid{res} is a PID;
 * through an alias the mode comes from the alias: PIController pi{res};
 */
template<typename T, PIDMode Mode = PIDMode::PID>
PIDController(const design::PIDResult<T>&) -> PIDController<T, Mode>;

template<typename T = float>
using PController = PIDController<T, PIDMode::P>;

template<typename T = float>
using PIController = PIDController<T, PIDMode::PI>;

template<typename T = float>
using PDController = PIDController<T, PIDMode::PD>;

namespace detail {

/** @brief Whether @p R is a PID design result. */
template<typename R>
inline constexpr bool is_pid_result = false;

/** @brief design::pid's result. */
template<typename U>
inline constexpr bool is_pid_result<design::PIDResult<U>> = true;

/** @brief A PID design (design::pid). */
template<const auto& Res>
concept pid_design = is_pid_result<design_t<Res>>;

/** @brief The narrowest mode that computes every term of @p g: no integral at Kᵢ = 0, no derivative at K_d = 0. */
template<typename U>
[[nodiscard]] constexpr PIDMode narrowest_pid_mode(const design::PIDGains<U>& g) {
    const bool has_i = g.Ki != U{0};
    const bool has_d = g.Kd != U{0};
    if (has_i) {
        return has_d ? PIDMode::PID : PIDMode::PI;
    }
    return has_d ? PIDMode::PD : PIDMode::P;
}

} // namespace detail

/**
 * @brief Law<kRes, T> of a PID design made at start-up: refused where it is constructed, with a message
 *        that names `Law<kRes, T>::Dense`, the runtime it runs as
 *
 * It has no structure and no constants to fold (detail::StartUpLaw): deploy it as
 * `Law<kRes, T>::Dense law{kRes.as<T>()};`.
 */
template<const auto& Res, typename T>
    requires detail::pid_design<Res>
struct Law<Res, T> : detail::StartUpLaw<Res, PIDController<T>> {};

namespace detail {

/**
 * @brief A `constexpr` PID design's gains as constants of the type: what a PIDController reads in
 *        place of its gain members, in the runtime's scalar, at the mode the gains need
 *
 * Each member is static, so Law<kRes, T> stores none of them: the gains sit in flash and
 * fold into the tick. Its structure is the design's, as its ::Tunable's is, so a term the design
 * leaves out is no code under any floating-point flags. A result whose gains its mode refuses has
 * no set, which Law<kRes, T>'s static_assert reports.
 */
template<const auto& Res, typename T, PIDMode Mode>
struct ConstantPIDGains {
    static constexpr bool         constant = true;                      ///< The gains are the type's: set_gains is absent
    static constexpr PIDStructure structure = pid_structure<Mode>(Res); ///< The terms the design holds
    using Limits = ConstantSisoLimits<Res, T>;                          ///< The limits are the type's too: set_limits is absent

    static constexpr auto set = [] {
        const auto s = pid_gain_set<Mode, structure>(Res.gains.template as<T>(), static_cast<T>(Res.Ts));
        return s ? *s : PIDGainSet<T, Mode, structure>{};
    }(); ///< The gains at the design's T_s

    static constexpr bool ok = pid_gain_set<Mode, structure>(Res.gains.template as<T>(), static_cast<T>(Res.Ts)).has_value(); ///< The gains are in the mode's domain at T_s

    static constexpr auto Kp = set.Kp; ///< Proportional gain (empty where the P term is left out)
    static constexpr auto b = set.b;   ///< Proportional setpoint weight (empty where the structure fixes it)
    static constexpr T    Ts = set.Ts; ///< [s] The fixed-rate tick's period
    static constexpr auto i = set.i;   ///< The integral's gains (empty on a P or a PD)
    static constexpr auto d = set.d;   ///< The derivative's gains (empty on a P or a PI)
};

/**
 * @brief The runtimes a `constexpr` PID design deploys as: the narrowest mode its gains need and its
 *        structure, with its gains members (Law<kRes, T>::Tunable) or constants of the type (Law<kRes, T>)
 */
template<const auto& Res, typename T>
struct pid_runtime {
    static constexpr PIDMode      mode = narrowest_pid_mode(Res.gains);     ///< The terms the tick computes
    static constexpr PIDStructure structure = pid_structure<mode>(Res);     ///< The terms within them the design holds
    using Gains = ConstantPIDGains<Res, T, mode>;                           ///< The gains as constants of the type
    using members = PIDController<T, mode, PIDGainSet<T, mode, structure>>; ///< The design's structure, its gains members
    using constants = PIDController<T, mode, Gains>;                        ///< The design's structure, its gains constants of the type
};

} // namespace detail

/**
 * @brief Law<kRes, T> of a `constexpr` PID design: the PIDController of the narrowest mode its
 *        gains need and the terms they hold, its gains and limits constants of the type
 *
 * The structure is the design's. K_d = 0 is a PI, Kᵢ = 0 a PD, both a P, so the tick computes no
 * term the design has not and stores none of its memory or gains. Within the mode, a term the
 * design leaves out is no code and no RAM (detail::PIDStructure): K_p = 0 drops the P term, a
 * setpoint weight at an exact 1 or 0 its multiply, T_f = 0 the derivative filter's pole (D is
 * K_d/T_s·Δ(c·r − y)), T_t = 0 back-calculation (conditional integration alone). The gains, T_s,
 * the coefficients at it and the limits are constants of the type (detail::ConstantPIDGains,
 * detail::ConstantSisoLimits), in flash and folded into the tick: no RAM for them, and no
 * set_gains or set_limits. A failed design, one with no positive T_s or with a gain its mode
 * refuses does not compile wherever the Law is declared, and nothing is assigned to it.
 *
 * Two spellings sit beside it:
 * - `Law<kRes, T>::Tunable`: the same structure with its gains and limits members. set_gains
 *   changes them at run time and refuses, changing nothing, a gain that leaves the structure: one
 *   the mode does not compute (K_d ≠ 0 on a PI's), a T_f ≠ 0 on a law designed without a filter, a
 *   b ≠ 1 on one designed at b = 1; set_limits refuses a limit the design left out.
 * - `Law<kRes, T>::Dense`: the full PIDController, every term held, which any PID design fits: a
 *   retune that adds a term (a PI becoming a PID, a filter on an unfiltered derivative), a member a
 *   redesign assigns, `Law<kRes, T>::Dense law{kRes.as<T>()};`. It is built from either spelling,
 *   its state carried over.
 */
template<const auto& Res, typename T>
    requires(detail::pid_design<Res> && detail::constant_design<Res>)
struct Law<Res, T> : detail::ConstantLaw<Res, typename detail::pid_runtime<Res, T>::constants> {
    static constexpr PIDMode kMode = detail::pid_runtime<Res, T>::mode;                     ///< The terms the tick computes
    using Tunable = detail::TunableLaw<Res, typename detail::pid_runtime<Res, T>::members>; ///< The same structure, its values members: set_gains and set_limits within it
    using Dense = PIDController<T>;                                                         ///< The full PID, every term held, which any PID design fits

    static_assert(detail::constant_design_runs<Res.success, Res.status, (Res.Ts > 0)>());
    static_assert(detail::ConstantPIDGains<Res, T, kMode>::ok, "Law<kRes, T>: a gain of the PID design is not finite, a Tf or tracking_time is below 0, or a coefficient overflows at its Ts");
    static_assert(Res.limits.input.valid() && Res.limits.input_rate.valid() && Res.limits.integral.valid(), "Law<kRes, T>: a limit of the PID design is not a box (an end NaN or Inf, or a lower end above its upper one)");

    using detail::ConstantLaw<Res, typename detail::pid_runtime<Res, T>::constants>::operator=;
};

} // namespace damp

#pragma pop_macro("PI")
