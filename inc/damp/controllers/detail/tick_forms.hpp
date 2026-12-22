// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private: a public header that exports it provides its names

/**
 * @file tick_forms.hpp
 * @brief The tick forms of the matrix laws, StateFeedback's and MPC's: control, step and track over
 *        a reference y_ref, a planned trajectory (x_ref, u_ref) and a measured disturbance d, spelled
 *        once; and a law's command, a number when it has one input
 */

#include "damp/backend.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
#include "damp/matrix/colvec.hpp"

namespace damp {
namespace detail {

/** @brief A law's command on @p NU inputs: the number itself for one input, else a ColVec. */
template<size_t NU, typename T>
using command_t = reported_t<NU, T>;

/**
 * @brief An input @p u held by a law, as the law reports it: the number itself for one input, else
 *        a reference to @p u. Only on a member the law holds, never on a temporary.
 */
template<size_t NU, typename T>
[[nodiscard]] constexpr decltype(auto) held_command(const ColVec<NU, T>& u) {
    if constexpr (NU == 1) {
        return T{u(0)};
    } else {
        return (u);
    }
}

/** @brief What a law's ticks take beyond u, x_ref, d, and m, each a bit (detail/parts.hpp). */
enum class TickParts : uint8_t {
    none = 0,            ///< No reference: a regulator
    reference = 1U << 0, ///< A reference y_ref: the law holds outputs at it
};

/** @brief TickParts is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<TickParts> = true;

/** @brief Whether a tick's call gave a planned trajectory (x_ref, u_ref): TickForms passes columns of no entries in place of one left out. */
enum class Trajectory : uint8_t {
    left_out, ///< The form takes none: x_ref and u_ref have no entries
    given,    ///< The call gave x_ref and u_ref
};

/**
 * @brief What a law's ticks take, for TickForms: the sizes of u, x_ref, d and m, and its reference
 *
 * @tparam T          Scalar
 * @tparam NU         Inputs: the command, u_ref, and the input applied that track takes
 * @tparam NXR        The planned state x_ref: the plant's states
 * @tparam NXM        The planned state on the law's model: the plant's states, then its input delay states (NXR: none)
 * @tparam NM         Measured-disturbance inputs d (0: none, and no form takes d)
 * @tparam NIn        The measurement m: the state, or the outputs through a filter
 * @tparam Parts      What the ticks take: TickParts::reference, a reference y_ref (none: a regulator)
 * @tparam Reference_ What a held y_ref converts to: ColVec<NR, T>, or MPC's Reference
 * @tparam Preview_   The reference over a horizon a tick takes in its place (void: none)
 * @tparam DisturbancePreview_ The measured disturbance over a horizon a tick takes in the place of d (void: none)
 */
template<
    typename T, size_t NU, size_t NXR, size_t NXM, size_t NM, size_t NIn, TickParts Parts, typename Reference_, typename Preview_ = void, typename DisturbancePreview_ = void>
struct TickShape {
    using Scalar = T;                                                         ///< The scalar
    using Reference = Reference_;                                             ///< A held y_ref, and what a braced y_ref is
    static constexpr size_t nu = NU;                                          ///< Inputs
    static constexpr size_t nm = NM;                                          ///< Measured-disturbance inputs
    static constexpr size_t nin = NIn;                                        ///< The measurement's size
    static constexpr bool   has_reference = has(Parts, TickParts::reference); ///< The law takes y_ref

    using State = ColVec<NXR, T>;      ///< x_ref on the plant's states, and what a braced x_ref is
    using ModelState = ColVec<NXM, T>; ///< x_ref on the law's model

    /** @brief What a tick takes as x_ref: what converts to a State, or to a ModelState. */
    template<typename X>
    static constexpr bool state_arg = damp::convertible_to<const X&, State> || damp::convertible_to<const X&, ModelState>;

    /** @brief The one of the two a call's x_ref converts to. */
    template<typename X>
    using state_t = damp::conditional_t<damp::convertible_to<const X&, State>, State, ModelState>;

    /** @brief What a tick takes as y_ref: a held reference or what converts to one, or the law's Preview. */
    template<typename R>
    static constexpr bool reference_arg = damp::is_same_v<R, Preview_> || damp::convertible_to<const R&, Reference>;

    using Disturbance = ColVec<NM, T>; ///< d now, and what a braced d is

    /** @brief What a tick takes as d: its value now or what converts to one, or the law's DisturbancePreview. */
    template<typename D>
    static constexpr bool disturbance_arg = damp::is_same_v<D, DisturbancePreview_> || damp::convertible_to<const D&, Disturbance>;

    /** @brief A call's @p d as the runtime takes it: a DisturbancePreview or a Disturbance itself (no copy), else the Disturbance it converts to. */
    template<typename D>
    [[nodiscard]] static constexpr decltype(auto) disturbance_of(const D& d) {
        if constexpr (damp::is_same_v<D, DisturbancePreview_> || damp::is_same_v<D, Disturbance>) {
            return (d);
        } else {
            return to_disturbance(d);
        }
    }

private:
    [[nodiscard]] static constexpr Disturbance to_disturbance(const Disturbance& d) { return d; }
};

/**
 * @brief The tick forms of a matrix law @p Runtime, spelled once over what @p Shape says it takes
 *
 * A law takes y_ref when it holds outputs at a reference, d when its design has a measured
 * disturbance, and a planned trajectory (x_ref, u_ref) beside them in every form. Each form of
 * control has a step, which adds the measurement m last, and a track, which adds the input
 * applied u first: 2 × 2 × 2 forms of each, written here once for StateFeedback and MPC. The
 * forms of one law differ in their number of arguments, so a call names one.
 *
 * Every form forwards to the runtime's widest tick, in the order y_ref, x_ref, u_ref, d, m:
 * `tick_control<Given, X>(y_ref, x_ref, u_ref, d)`, `tick_step<Given, X>(y_ref, x_ref, u_ref, d, m)` and
 * `tick_track<Given, X>(u, y_ref, x_ref, u_ref, d, m)`, Given whether the call gave the trajectory
 * (Trajectory::given), y_ref an empty ColVec<0> on a regulator, d one without a measured disturbance,
 * and x_ref and u_ref one each where the call gave none: the type says so, and the tick builds, adds,
 * and tests no zeros. X is the type of x_ref, a State or, on a law with input delay states, a
 * ModelState: one form takes either, and a braced x_ref is a State. d is its value
 * now, a ColVec, or on a law with a preview of it the DisturbancePreview. The runtime keeps them
 * private and names this base a friend.
 *
 * The command is command_t: a number on a law with one input, as a SISO law's, and a ColVec
 * otherwise. u, u_ref and a one-entry y_ref, d or m take a number too, as a ColVec<1> does.
 */
template<typename Runtime, typename Shape>
struct TickForms {
private:
    using T = Shape::Scalar;                           ///< The scalar
    using Reference = Shape::Reference;                ///< A held y_ref
    using Disturbance = Shape::Disturbance;            ///< d now
    static constexpr size_t NU = Shape::nu;            ///< Inputs
    static constexpr size_t NM = Shape::nm;            ///< Measured-disturbance inputs
    static constexpr bool   kR = Shape::has_reference; ///< The law takes y_ref
    static constexpr bool   kD = NM > 0;               ///< The law takes d

    using None = ColVec<0, T>; ///< An argument the call did not give: no entries

    /** @brief A regulator called with N arguments where a law that takes y_ref has a form of N, @p Held of them without d or a trajectory. The regulator's own forms never have as many. */
    template<size_t N, size_t Held>
    static constexpr bool refused_reference = !kR && (N == Held + kD || N == Held + kD + 2);

    /** @brief x_ref as the runtime takes it: a State, or a ModelState. */
    template<typename X>
    using StateOf = Shape::template state_t<X>;

public:
    using Command = command_t<Shape::nu, typename Shape::Scalar>;   ///< The command: a number on a law with one input, else a ColVec
    using State = Shape::State;                                     ///< A planned state x_ref, one entry per state of the plant
    using ModelState = Shape::ModelState;                           ///< A planned state x_ref on the law's model: the plant's states, then NU per period of an InputDelay, the last input first (without one, State)
    using Measurement = ColVec<Shape::nin, typename Shape::Scalar>; ///< What update and step take: the plant's state on a law that measures it, else the readings y of its estimator

    // ---- no y_ref, no d: the regulator --------------------------------------------------

    /** @brief Returns the regulator's command at the last update: x* = 0, u* = 0 (about an operating point, at it). */
    [[nodiscard]] constexpr Command control()
        requires(!kR && !kD)
    {
        return control_of<Trajectory::left_out, None>(None{}, None{}, None{}, ColVec<NM, T>{});
    }

    /** @brief Returns the regulator's command about a planned trajectory (x*, u*), in x's and u's own units: absolute about an operating point. */
    template<typename X = State>
    [[nodiscard]] constexpr Command control(const X& x_ref, const ColVec<NU, T>& u_ref)
        requires(!kR && !kD && Shape::template state_arg<X>)
    {
        return control_of<Trajectory::given, StateOf<X>>(None{}, x_ref, u_ref, ColVec<NM, T>{});
    }

    /** @brief Runs one tick: predict(), update(@p m), then control(). */
    [[nodiscard]] constexpr Command step(const Measurement& m)
        requires(!kR && !kD)
    {
        return step_of<Trajectory::left_out, None>(None{}, None{}, None{}, ColVec<NM, T>{}, m);
    }

    /** @brief Runs one tick: predict(), update(@p m), then control(@p x_ref, @p u_ref). */
    template<typename X = State>
    [[nodiscard]] constexpr Command step(const X& x_ref, const ColVec<NU, T>& u_ref, const Measurement& m)
        requires(!kR && !kD && Shape::template state_arg<X>)
    {
        return step_of<Trajectory::given, StateOf<X>>(None{}, x_ref, u_ref, ColVec<NM, T>{}, m);
    }

    /** @brief Takes the place of step(m) while another source drives the plant: runs its predict() and update(m), then sets the memory from @p u, the input applied: the next command starts from it on a law with integrators or a design::Handover, and on an MPC. */
    constexpr void track(const ColVec<NU, T>& u, const Measurement& m)
        requires(!kR && !kD)
    {
        runtime().template tick_track<Trajectory::left_out, None>(u, None{}, None{}, None{}, ColVec<NM, T>{}, m);
    }

    /** @brief Takes the place of step(x_ref, u_ref, m) while another source drives the plant: runs its predict() and update(m), then sets the memory from @p u, the input applied: the next command starts from it on a law with integrators or a design::Handover, and on an MPC. */
    template<typename X = State>
    constexpr void track(const ColVec<NU, T>& u, const X& x_ref, const ColVec<NU, T>& u_ref, const Measurement& m)
        requires(!kR && !kD && Shape::template state_arg<X>)
    {
        runtime().template tick_track<Trajectory::given, StateOf<X>>(u, None{}, x_ref, u_ref, ColVec<NM, T>{}, m);
    }

    // ---- y_ref on a regulator: refused, with what to do about it ------------------------
    //
    // Deleted, not a static_assert, so `requires { law.step(y_ref, m); }` is still false on a regulator
    // (FeedbackLaw asks it). C++20 has no message on a deleted function: g++ and clang both quote the
    // declaration's line, so the comment on it is the message.

    /** @brief Refuses a y_ref on a regulator. */
    template<typename... A>
        requires(refused_reference<sizeof...(A), 1>)
    constexpr Command control(const A&...) = delete; // a regulator takes no y_ref: to hold outputs at one, add design::TrackedOutputs{} to the design's options ({i, ...} for some of them)

    /** @brief Refuses a y_ref on a regulator. */
    template<typename... A>
        requires(refused_reference<sizeof...(A), 2>)
    constexpr Command step(const A&...) = delete; // a regulator takes no y_ref: to hold outputs at one, add design::TrackedOutputs{} to the design's options ({i, ...} for some of them)

    /** @brief Refuses a y_ref on a regulator. */
    template<typename... A>
        requires(refused_reference<sizeof...(A), 3>)
    constexpr void track(const A&...) = delete; // a regulator takes no y_ref: to hold outputs at one, add design::TrackedOutputs{} to the design's options ({i, ...} for some of them)

    // ---- y_ref, no d --------------------------------------------------------------------

    /** @brief Returns the command that holds @p y_ref, at the last update. */
    template<typename R = Reference>
    [[nodiscard]] constexpr Command control(const R& y_ref)
        requires(kR && !kD && Shape::template reference_arg<R>)
    {
        return control_of<Trajectory::left_out, None>(y_ref, None{}, None{}, ColVec<NM, T>{});
    }

    /** @brief Returns the command of control(@p y_ref) about a planned trajectory (x*, u*), which adds to the target's steady state: a difference from it. */
    template<typename R = Reference, typename X = State>
    [[nodiscard]] constexpr Command control(const R& y_ref, const X& x_ref, const ColVec<NU, T>& u_ref)
        requires(kR && !kD && Shape::template reference_arg<R> && Shape::template state_arg<X>)
    {
        return control_of<Trajectory::given, StateOf<X>>(y_ref, x_ref, u_ref, ColVec<NM, T>{});
    }

    /** @brief Runs one tick: predict(), update(@p m), then control(@p y_ref). The basic call. */
    template<typename R = Reference>
    [[nodiscard]] constexpr Command step(const R& y_ref, const Measurement& m)
        requires(kR && !kD && Shape::template reference_arg<R>)
    {
        return step_of<Trajectory::left_out, None>(y_ref, None{}, None{}, ColVec<NM, T>{}, m);
    }

    /** @brief Runs one tick: predict(), update(@p m), then control(@p y_ref, @p x_ref, @p u_ref). */
    template<typename R = Reference, typename X = State>
    [[nodiscard]] constexpr Command step(const R& y_ref, const X& x_ref, const ColVec<NU, T>& u_ref, const Measurement& m)
        requires(kR && !kD && Shape::template reference_arg<R> && Shape::template state_arg<X>)
    {
        return step_of<Trajectory::given, StateOf<X>>(y_ref, x_ref, u_ref, ColVec<NM, T>{}, m);
    }

    /** @brief Takes the place of step(y_ref, m) while another source drives the plant: runs its predict() and update(m), then sets the memory from @p u, the input applied: the next command starts from it on a law with integrators or a design::Handover, and on an MPC. */
    template<typename R = Reference>
    constexpr void track(const ColVec<NU, T>& u, const R& y_ref, const Measurement& m)
        requires(kR && !kD && Shape::template reference_arg<R>)
    {
        runtime().template tick_track<Trajectory::left_out, None>(u, y_ref, None{}, None{}, ColVec<NM, T>{}, m);
    }

    /** @brief Takes the place of step(y_ref, x_ref, u_ref, m) while another source drives the plant: runs its predict() and update(m), then sets the memory from @p u, the input applied: the next command starts from it on a law with integrators or a design::Handover, and on an MPC. */
    template<typename R = Reference, typename X = State>
    constexpr void track(const ColVec<NU, T>& u, const R& y_ref, const X& x_ref, const ColVec<NU, T>& u_ref, const Measurement& m)
        requires(kR && !kD && Shape::template reference_arg<R> && Shape::template state_arg<X>)
    {
        runtime().template tick_track<Trajectory::given, StateOf<X>>(u, y_ref, x_ref, u_ref, ColVec<NM, T>{}, m);
    }

    // ---- no y_ref, d: the regulator under it --------------------------------------------

    /** @brief Returns the regulator's command under the measured disturbance @p d, about the steady state under d that holds every output at 0. */
    template<typename D = Disturbance>
    [[nodiscard]] constexpr Command control(const D& d)
        requires(!kR && kD && Shape::template disturbance_arg<D>)
    {
        return control_of<Trajectory::left_out, None>(None{}, None{}, None{}, Shape::disturbance_of(d));
    }

    /** @brief Returns the command of control(@p d) about a planned trajectory (x*, u*), to which the steady state's move under d adds. */
    template<typename X = State, typename D = Disturbance>
    [[nodiscard]] constexpr Command control(const X& x_ref, const ColVec<NU, T>& u_ref, const D& d)
        requires(!kR && kD && Shape::template state_arg<X> && Shape::template disturbance_arg<D>)
    {
        return control_of<Trajectory::given, StateOf<X>>(None{}, x_ref, u_ref, Shape::disturbance_of(d));
    }

    /** @brief Runs one tick: predict(), update(@p m), then control(@p d). */
    template<typename D = Disturbance>
    [[nodiscard]] constexpr Command step(const D& d, const Measurement& m)
        requires(!kR && kD && Shape::template disturbance_arg<D>)
    {
        return step_of<Trajectory::left_out, None>(None{}, None{}, None{}, Shape::disturbance_of(d), m);
    }

    /** @brief Runs one tick: predict(), update(@p m), then control(@p x_ref, @p u_ref, @p d). */
    template<typename X = State, typename D = Disturbance>
    [[nodiscard]] constexpr Command step(const X& x_ref, const ColVec<NU, T>& u_ref, const D& d, const Measurement& m)
        requires(!kR && kD && Shape::template state_arg<X> && Shape::template disturbance_arg<D>)
    {
        return step_of<Trajectory::given, StateOf<X>>(None{}, x_ref, u_ref, Shape::disturbance_of(d), m);
    }

    /** @brief Takes the place of step(d, m) while another source drives the plant: runs its predict() and update(m), then sets the memory from @p u, the input applied: the next command starts from it on a law with integrators or a design::Handover, and on an MPC. */
    template<typename D = Disturbance>
    constexpr void track(const ColVec<NU, T>& u, const D& d, const Measurement& m)
        requires(!kR && kD && Shape::template disturbance_arg<D>)
    {
        runtime().template tick_track<Trajectory::left_out, None>(u, None{}, None{}, None{}, Shape::disturbance_of(d), m);
    }

    /** @brief Takes the place of step(x_ref, u_ref, d, m) while another source drives the plant: runs its predict() and update(m), then sets the memory from @p u, the input applied: the next command starts from it on a law with integrators or a design::Handover, and on an MPC. */
    template<typename X = State, typename D = Disturbance>
    constexpr void track(const ColVec<NU, T>& u, const X& x_ref, const ColVec<NU, T>& u_ref, const D& d, const Measurement& m)
        requires(!kR && kD && Shape::template state_arg<X> && Shape::template disturbance_arg<D>)
    {
        runtime().template tick_track<Trajectory::given, StateOf<X>>(u, None{}, x_ref, u_ref, Shape::disturbance_of(d), m);
    }

    // ---- y_ref and d --------------------------------------------------------------------

    /** @brief Returns the command that holds @p y_ref under the measured disturbance @p d. */
    template<typename R = Reference, typename D = Disturbance>
    [[nodiscard]] constexpr Command control(const R& y_ref, const D& d)
        requires(kR && kD && Shape::template reference_arg<R> && Shape::template disturbance_arg<D>)
    {
        return control_of<Trajectory::left_out, None>(y_ref, None{}, None{}, Shape::disturbance_of(d));
    }

    /** @brief Returns the command of control(@p y_ref, @p d) about a planned trajectory (x*, u*): the reference and its feedforward come first, then the measured disturbance. */
    template<typename R = Reference, typename X = State, typename D = Disturbance>
    [[nodiscard]] constexpr Command control(const R& y_ref, const X& x_ref, const ColVec<NU, T>& u_ref, const D& d)
        requires(kR && kD && Shape::template reference_arg<R> && Shape::template state_arg<X> && Shape::template disturbance_arg<D>)
    {
        return control_of<Trajectory::given, StateOf<X>>(y_ref, x_ref, u_ref, Shape::disturbance_of(d));
    }

    /** @brief Runs one tick: predict(), update(@p m), then control(@p y_ref, @p d). */
    template<typename R = Reference, typename D = Disturbance>
    [[nodiscard]] constexpr Command step(const R& y_ref, const D& d, const Measurement& m)
        requires(kR && kD && Shape::template reference_arg<R> && Shape::template disturbance_arg<D>)
    {
        return step_of<Trajectory::left_out, None>(y_ref, None{}, None{}, Shape::disturbance_of(d), m);
    }

    /** @brief Runs one tick: predict(), update(@p m), then control(@p y_ref, @p x_ref, @p u_ref, @p d). */
    template<typename R = Reference, typename X = State, typename D = Disturbance>
    [[nodiscard]] constexpr Command step(const R& y_ref, const X& x_ref, const ColVec<NU, T>& u_ref, const D& d, const Measurement& m)
        requires(kR && kD && Shape::template reference_arg<R> && Shape::template state_arg<X> && Shape::template disturbance_arg<D>)
    {
        return step_of<Trajectory::given, StateOf<X>>(y_ref, x_ref, u_ref, Shape::disturbance_of(d), m);
    }

    /** @brief Takes the place of step(y_ref, d, m) while another source drives the plant: runs its predict() and update(m), then sets the memory from @p u, the input applied: the next command starts from it on a law with integrators or a design::Handover, and on an MPC. */
    template<typename R = Reference, typename D = Disturbance>
    constexpr void track(const ColVec<NU, T>& u, const R& y_ref, const D& d, const Measurement& m)
        requires(kR && kD && Shape::template reference_arg<R> && Shape::template disturbance_arg<D>)
    {
        runtime().template tick_track<Trajectory::left_out, None>(u, y_ref, None{}, None{}, Shape::disturbance_of(d), m);
    }

    /** @brief Takes the place of step(y_ref, x_ref, u_ref, d, m) while another source drives the plant: runs its predict() and update(m), then sets the memory from @p u, the input applied: the next command starts from it on a law with integrators or a design::Handover, and on an MPC. */
    template<typename R = Reference, typename X = State, typename D = Disturbance>
    constexpr void track(const ColVec<NU, T>& u, const R& y_ref, const X& x_ref, const ColVec<NU, T>& u_ref, const D& d, const Measurement& m)
        requires(kR && kD && Shape::template reference_arg<R> && Shape::template state_arg<X> && Shape::template disturbance_arg<D>)
    {
        runtime().template tick_track<Trajectory::given, StateOf<X>>(u, y_ref, x_ref, u_ref, Shape::disturbance_of(d), m);
    }

private:
    // ---- private helpers ----------------------------------------------------------------

    [[nodiscard]] constexpr Runtime& runtime() { return static_cast<Runtime&>(*this); }

    /** @brief The runtime's widest control, its command as Command. */
    template<Trajectory Given, typename X, typename R, size_t NUR, typename D>
    [[nodiscard]] constexpr Command control_of(const R& y_ref, const X& x_ref, const ColVec<NUR, T>& u_ref, const D& d) {
        if constexpr (NU == 1) {
            return runtime().template tick_control<Given, X>(y_ref, x_ref, u_ref, d)(0);
        } else {
            return runtime().template tick_control<Given, X>(y_ref, x_ref, u_ref, d);
        }
    }

    /** @brief The runtime's widest step, its command as Command. */
    template<Trajectory Given, typename X, typename R, size_t NUR, typename D>
    [[nodiscard]] constexpr Command step_of(const R& y_ref, const X& x_ref, const ColVec<NUR, T>& u_ref, const D& d, const Measurement& m) {
        if constexpr (NU == 1) {
            return runtime().template tick_step<Given, X>(y_ref, x_ref, u_ref, d, m)(0);
        } else {
            return runtime().template tick_step<Given, X>(y_ref, x_ref, u_ref, d, m);
        }
    }
};

} // namespace detail
} // namespace damp
