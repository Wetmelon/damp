// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file state_feedback_runtime.hpp
 * @brief StateFeedback: the runtime of every LQ design, and the Law that names it
 *
 * design::state_feedback(plant, [Ts,] spec, opts...) (state_feedback.hpp) → StateFeedbackResult
 * → StateFeedback, whichever options the design took. LQR, LQI, LQG and LQGI (lqr.hpp, lqi.hpp,
 * lqg.hpp, lqgi.hpp) name what the options produce: each is an alias of StateFeedback that takes
 * only its own kind of design.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_law.hpp" // IWYU pragma: export
#include "damp/controllers/detail/state_feedback_core.hpp"
#include "damp/controllers/detail/tick_forms.hpp"
#include "damp/controllers/law.hpp"                  // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp" // IWYU pragma: export
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"

namespace damp {

/**
 * @ingroup discrete_controllers
 * @brief The runtime of every LQ design, u = u* − K·(x̂ − x*) on the measured state or a filter's estimate: LQR, LQI, LQG and LQGI name its kinds
 *
 * Runs design::state_feedback, whichever options it took, with LQRCost, Poles or a Gain, and a gain K of
 * its own: `StateFeedback law{res.as<float>()}` deduces the law from the result, and
 * `Law<kRes, float>` names it for a struct member. The options pick the kind, and each kind's name
 * is an alias of this type that takes only that kind's design, so `LQG law{res}` refuses an LQI's:
 *
 * | The design's options | Kind | update(m) takes | y_ref |
 * | --- | --- | --- | --- |
 * | none | LQR | the plant state x | none: the regulator |
 * | TrackedOutputs | LQR | x | the tracked outputs, held through the steady-state target |
 * | IntegralAction | LQI | x | the integrated outputs |
 * | a filter (a KalmanNoise, ObserverPoles or an ObserverGain) | LQG | the reading y | none, or the tracked outputs with TrackedOutputs |
 * | a filter and a disturbance model | LQG | y | the controlled outputs, held without offset through the target under d̂ |
 * | a filter and an IntegralAction | LQGI | y | the integrated outputs |
 *
 * A MeasuredDisturbance, an InputDelay, an OutputDelay (with a filter), ActuatorLimits,
 * ActuatorRateLimits, a DemandLimit or a Handover adds to any kind and leaves it that kind. What the
 * law has follows from its design:
 *
 * | Member | What it is | Present |
 * | --- | --- | --- |
 * | update(m) | the measurement update: hold the state x, or the filter's with the reading y | always |
 * | control(…), step(…) | the command, u: a number T with one input (NU = 1), else a ColVec<NU, T> | the forms below |
 * | control(), step(m) | the regulator at the last update; one tick | no y_ref and no measured d |
 * | control(x_ref, u_ref), step(x_ref, u_ref, m) | the same about a planned trajectory (x*, u*), in x's and u's own units: absolute about an operating point | no y_ref and no measured d |
 * | control(y_ref), step(y_ref, m) | the law holding y_ref; one tick | y_ref: tracked outputs (NZ > 0) |
 * | control(y_ref, x_ref, u_ref), step(y_ref, x_ref, u_ref, m) | the same about (x*, u*), which adds to the target's steady state: a difference, with no point in it | y_ref |
 * | control([y_ref,] [x_ref, u_ref,] d), step([y_ref,] [x_ref, u_ref,] d, m) | each form under the measured disturbance d, after the reference and its feedforward | a MeasuredDisturbance (NM > 0), in place of the forms without d |
 * | track(u, …) | in place of each step while another source drives the plant: step's arguments with the input applied first | beside each step |
 * | predict(), back_calculate(u_sat, u_ff) | the time update on the input applied; the input a clamp after the law let through | always |
 * | limits(), set_limits(lim) | the limits in force (design::StateFeedbackLimits); change them at run time, false and nothing changed for an end NaN or ±Inf, a lower end above its upper one or a demand limit this law cannot hold, and on a ::Tunable for a limit its design left out | limits() always; set_limits but on a Law<kRes, T> |
 * | reset(), valid() | clear the integrators and the input memory; whether the design ran | always |
 * | gains() | K in force, dense, by value | always |
 * | set_gains(K), set_gains(res) | retune K alone (the integrators' maps recomputed); install a redesign of the same shape, the filter's model and gain and the tracking time included; false and nothing changed for a failed or continuous result, a K on a law that is not valid(), an entry that is not finite, a tracking time negative or not finite, an unwind that cannot be formed, and on a ::Tunable a nonzero where its design has an exact 0 | always but on a Law<kRes, T> |
 * | K | the gain on [x; ξ]: a Matrix, or on a `constexpr` design's Law<kRes, T> its nonzeros (read K(i, j)) | always |
 * | applied() | the input the next predict uses, as the command (a number with one input): the last command, or back_calculate's after it (no last_command(): no tick reads the command once applied() holds it) | the law keeps it: integrators, a filter or delay states |
 * | integral, tracking_time() | the integrators; their back-calculation tracking time, the design's (a redesign's through set_gains(res)) | NI > 0: LQI, LQGI |
 * | estimator, state_estimate() | the FixedGainObserver with the design's fixed gain; x̂ | a filter: LQG, LQGI |
 * | target | the steady-state target: equilibrium(y_ref) absolute about an operating point, y_ref in y's units: the design's res.target | NZ > 0 (a TrackedOutputs, an IntegralAction or a disturbance model; not on a `constexpr` design's Law whose .reference_weight is 0) or NM > 0 |
 * | disturbance_estimate() | d̂ | a disturbance model: an LQG with one |
 * | set_operating_point(op) | move the point the law works about, the limits kept absolute | a design about a point, but on a Law<kRes, T> |
 *
 * A design on a linearization, `design::state_feedback(design::linearize(f, h, design::OperatingPoint{…}), kTs, …)`, or with an OperatingPoint option runs about that point, and everything it
 * takes and reports is in absolute units: update takes the absolute state or reading, y_ref is in y's
 * units, a planned trajectory (x*, u*) without y_ref is absolute, the command, applied(), limits(),
 * state_estimate() and the target are absolute, and the limits clamp the command as it is. x_ref
 * and u_ref beside y_ref are a difference from the target, and d̂ is a difference too. Inside, the
 * law forms x − x_op, y − y_op (its filter) and u_op + δu (detail::StateFeedbackCore says how).
 *
 * A data member the design does not have is an empty type that takes no storage (`estimator` a
 * NoEstimator, the others a detail::Off), and a function it does not have does not compile.
 *
 * The forms of control, step and track are MPC's too, spelled once (detail::TickForms): a law
 * takes y_ref when it holds outputs at a reference, d when its design has a MeasuredDisturbance, and
 * a planned trajectory beside them in each form, and the forms of one law differ in their number
 * of arguments. On a law with one input (NU = 1) the command is a number, as a SISO law's: control
 * and step return T, and applied() reads one. u, u_ref, back_calculate's u_sat and u_ff, and a
 * one-entry y_ref, d or m take a number too, as a ColVec<1> does, so `float u = law.step(y_ref, x);` has
 * no `(0)`. With more inputs the command is a ColVec<NU, T>.
 *
 * The tick is step, predict then update then control, or the low-latency order update(m),
 * control, write, back_calculate, predict(): the trailing predict is the next sample's time update.
 * On a measured state without delay states predict is empty, and step(x) hands x straight to
 * the law without keeping it: a control() after a step() reads the state the last update() gave. The regulator is x* = 0 and u* = 0.
 *
 * The command is clamped into the design's ActuatorLimits, and its move into an ActuatorRateLimits
 * (unbounded by default, and for a gain K of its own); a DemandLimit bounds what the outer terms
 * ask of a state; the integrators are clamped into IntegralAction::limits, and d̂ into
 * StateFeedbackLimits::disturbance (a DisturbanceLimits among the design's options). limits() reads them and set_limits()
 * moves them at run time, as on an MPC. predict() holds the integrators against those clamps
 * (conditional integration, or back-calculation with a tracking_time) and moves the filter and the
 * delay states on the clamped command, so a clamp is not taken for a disturbance;
 * back_calculate(u_sat) before it reports a stage that clamps after the law. A failed or
 * continuous design does not compile when constant-evaluated (the error names its status, a
 * continuous one's invalid_sample_time); at run time valid() is false and control returns 0. A law
 * default-constructed (`Law<kRes, T>::Dense law;`) has no design: it is not valid() and control
 * returns 0 until a design is assigned or set_gains(res) installs one; an LQR, which runs on K
 * alone, takes set_gains(K) too.
 *
 * With integral action, xi integrates y_ref − Ci·y: on the measured state Ci·C·x, through a filter the
 * last update's reading; the law is u = u* − K·[x̂ − x*; xi]. With a disturbance model the filter is
 * on [x; d] and holds deviations from the target, which holds the controlled outputs at y_ref under d̂,
 * taken about (x*, u*). With a measured disturbance the target is the steady state under the d
 * the tick takes too, and a filter takes d as a known input after u.
 *
 * A design with an InputDelay (NID > 0) runs on [x; v(k−1); …; v(k−NID)]. On the measured state
 * update takes the plant state, and the law holds the delay states: predict shifts the input
 * back_calculate recorded (else the last command) into them, so it runs every tick. A filter carries
 * them as states of its model, shifted by its own predict. x_ref is the plant's; the delay states'
 * reference is u_ref.
 *
 * While another source drives the plant (an operator, another law), track(u, …) takes the place of
 * each step(…): its predict and update, then the memory that starts the next command from u. An
 * LQI's or LQGI's integrators are preloaded, a filter predicts with u, and a law with nothing to
 * preload hands over with its own command unless its design took a design::Handover, which fades
 * the mismatch (detail::StateFeedbackCore says how).
 *
 * @code
 * static constinit StateFeedback law{kRes.as<float>()}; // LQI law{…} is the same type, and refuses another kind's design
 * law.update(x);
 * u = law.control(y_ref);
 * @endcode
 *
 * Deducing through one of the five names (`LQG law{res}`) is C++20's deduction for alias
 * templates, which GCC has from 10 and Clang from 19.
 *
 * @note Compare with MATLAB®'s lqr / lqrd, lqi, lqg and lqgtrack.
 * @note Compare with Drake's LinearQuadraticRegulator(system, context, Q, R), u = u₀ − K(x − x₀) about
 *       the context, and python-control's create_statefbk_iosystem, u = u_d − K(x − x_d): the same law
 *       about the point.
 *
 * @tparam NX    Plant states
 * @tparam NU    Inputs
 * @tparam T     Scalar
 * @tparam NI    Integrators (0: none)
 * @tparam NY    Measured outputs (NX for a law without integrators or a filter)
 * @tparam Est   The filter: a FixedGainObserver, or NoEstimator for a measured state
 * @tparam NZ    Controlled outputs of the steady-state target: the size of y_ref (0: none)
 * @tparam Store Where the matrices live: detail::HeldGains (dense members), or a `constexpr` design's nonzeros, as members (Law<kRes, T>::Tunable) or constants of the type (Law<kRes, T>)
 * @tparam NID   Input delay states per input of the law's model, NID·NU after the plant's (0: none)
 * @tparam NM    Measured-disturbance inputs (0: none)
 * @tparam NDU   Inputs with a move limit (an ActuatorRateLimits: NU; 0: none)
 * @tparam HO    Whether the law fades the mismatch after a track (a Handover; false: none)
 * @tparam NYP   The operating point's outputs, the plant's NY, for a design about one (0: none)
 */
template<size_t NX, size_t NU, typename T = float, size_t NI = 0, size_t NY = NX, typename Est = NoEstimator, size_t NZ = 0, typename Store = detail::HeldGains, size_t NID = 0, size_t NM = 0, size_t NDU = 0, bool HO = false, size_t NYP = 0>
struct StateFeedback
    : private detail::StateFeedbackCore<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, HO, NYP>,
      public detail::TickForms<StateFeedback<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, HO, NYP>, typename detail::StateFeedbackCore<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, HO, NYP>::TickShape> {
    using Core = detail::StateFeedbackCore<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, HO, NYP>; ///< The shared implementation
    using Forms = detail::TickForms<StateFeedback, typename Core::TickShape>;                         ///< The tick forms, shared with MPC

    /** @brief No design: not valid(), control returns 0, until a design is assigned or set_gains installs one (an LQR's set_gains(K)). */
    constexpr StateFeedback() = default;

    /** @brief From a gain K on the measured state: valid() when every entry is finite (and the law has no move limit, whose period is a design's T_s). */
    constexpr explicit StateFeedback(const Matrix<NU, NX, T>& K_)
        requires(!Core::kEstimated && NI == 0 && NZ == 0 && NID == 0 && NM == 0 && !HO && damp::is_same_v<Store, detail::HeldGains>)
        : Core(K_) {}

    /**
     * @brief From design::state_feedback, any options and any scalar: the gain, and the filter,
     *        integrators, target and limits the result carries. On a `constexpr` design's
     *        Law<kRes, T> store the matrices are the type's: it takes the limits only.
     */
    template<detail::state_feedback_result R>
    constexpr StateFeedback(const R& result) : Core(result) {} // NOLINT

    using Core::estimator;
    using Core::integral;
    using Core::K;
    using Core::target;
    using Core::tracking_time;

    using Core::update;

    using Forms::control;
    using Forms::step;
    using Forms::track;

    using Core::applied;
    using Core::back_calculate;
    using Core::disturbance_estimate;
    using Core::gains;
    using Core::limits;
    using Core::operating_point;
    using Core::predict;
    using Core::reset;
    using Core::set_gains;
    using Core::set_limits;
    using Core::set_operating_point;
    using Core::state_estimate;
    using Core::valid;

private:
    friend Forms;

    // The widest tick, which every form of detail::TickForms forwards to: FF whether the call gave a
    // trajectory, absolute on a law without y_ref (the core's Trajectory) and a difference from the
    // target beside y_ref.

    template<bool FF, typename R>
    [[nodiscard]] constexpr ColVec<NU, T> tick_control(const R& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d) {
        if constexpr (NM > 0) {
            return Core::template control < FF && Core::NR == 0 > (y_ref, x_ref, u_ref, d);
        } else {
            return Core::template control < FF && Core::NR == 0 > (y_ref, x_ref, u_ref);
        }
    }

    template<bool FF, typename R>
    [[nodiscard]] constexpr ColVec<NU, T> tick_step(const R& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d, const ColVec<Core::NIn, T>& m) {
        if constexpr (NM > 0) {
            return Core::template step < FF && Core::NR == 0 > (y_ref, x_ref, u_ref, d, m);
        } else {
            return Core::template step < FF && Core::NR == 0 > (y_ref, x_ref, u_ref, m);
        }
    }

    template<bool FF, typename R>
    constexpr void tick_track(const ColVec<NU, T>& u, const R& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d, const ColVec<Core::NIn, T>& m) {
        if constexpr (NM > 0) {
            Core::template track<FF && Core::NR == 0>(u, y_ref, x_ref, u_ref, d, m);
        } else {
            Core::template track<FF && Core::NR == 0>(u, y_ref, x_ref, u_ref, m);
        }
    }
};

/** @brief StateFeedback law{res}: the sizes, scalar, filter and target of design::state_feedback's result. */
template<size_t NX, size_t NU, typename T, size_t NI, size_t NY, typename Observer, size_t NZ, size_t NID, size_t NM, size_t NDU, bool HO, size_t NYP>
StateFeedback(const design::StateFeedbackResult<NX, NU, T, NI, NY, Observer, NZ, NID, NM, NDU, HO, NYP>&)
    -> StateFeedback<NX, NU, T, NI, NY, detail::runtime_estimator_t<Observer, T>, NZ, detail::HeldGains, NID, NM, NDU, HO, NYP>;

/** @brief StateFeedback law{K}: the sizes of a gain matrix, on the measured state. */
template<size_t NU, size_t NX, typename T>
StateFeedback(const Matrix<NU, NX, T>&) -> StateFeedback<NX, NU, T>;

namespace detail {

/** @brief An estimator that runs a filter (a FixedGainObserver): the kinds LQG and LQGI. */
template<typename Est>
concept runs_filter = estimator_traits<Est>::present;

/**
 * @brief Every LQ design deploys as StateFeedback, on the nonzeros of its matrices and its filter's
 *        (LqStore, ObserverStore). ::Tunable's set_gains(K) retunes the gain and set_gains(res)
 *        installs a redesign of the same shape, each refused (false, nothing changed) when it needs
 *        a nonzero where the design has an exact 0.
 */
template<size_t NX, size_t NU, typename U, size_t NI, size_t NY, typename Observer, size_t NZ, size_t NID, size_t NM, size_t NDU, bool HO, size_t NYP>
struct law_family<design::StateFeedbackResult<NX, NU, U, NI, NY, Observer, NZ, NID, NM, NDU, HO, NYP>> {
    template<typename T, typename Est, typename Store>
    using with = StateFeedback<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, HO, NYP>; ///< StateFeedback with the filter @p Est on the store @p Store
    template<const auto& Res, typename T>
    using dense = with<T, runtime_estimator_t<Observer, T>, HeldGains>; ///< On dense members
    template<const auto& Res, typename T>
    using tunable = with<T, typename filter_on_design<Res, T, Observer, false>::type, LqStore<Res, T, false>>; ///< On the design's nonzeros, as members
    template<const auto& Res, typename T>
    using constant = with<T, typename filter_on_design<Res, T, Observer, true>::type, LqStore<Res, T, true>>; ///< On the design's nonzeros, as constants of the type
};

/** @brief The kinds of LQ design, each named by the alias of StateFeedback that runs it. */
enum class LQKind : unsigned char {
    lqr, ///< No filter, no integrators
    lqi, ///< Integrators, no filter
    lqg, ///< A filter and no integrators, with or without a disturbance model
    lqgi ///< A filter and integrators
};

/** @brief The sizes and the kind of an LQ design @p R, for the refusals of its alias (none for other types). */
template<typename R>
struct lq_design_of {};

/** @brief Those of design::state_feedback's result. */
template<size_t NX_, size_t NU_, typename U, size_t NI_, size_t NY_, typename Observer, size_t NZ_, size_t NID_, size_t NM_, size_t NDU_, bool HO_, size_t NYP_>
struct lq_design_of<design::StateFeedbackResult<NX_, NU_, U, NI_, NY_, Observer, NZ_, NID_, NM_, NDU_, HO_, NYP_>> {
    using Scalar = U;                                                                                                                  ///< The design's scalar
    using Est = runtime_estimator_t<Observer, U>;                                                                                      ///< The filter its law runs, NoEstimator for none
    static constexpr size_t NX = NX_;                                                                                                  ///< Plant states
    static constexpr size_t NU = NU_;                                                                                                  ///< Inputs
    static constexpr size_t NI = NI_;                                                                                                  ///< Integrators
    static constexpr size_t NY = NY_;                                                                                                  ///< Outputs
    static constexpr size_t NZ = NZ_;                                                                                                  ///< Outputs the target holds at y_ref
    static constexpr size_t NID = NID_;                                                                                                ///< Input delay states per input
    static constexpr size_t NM = NM_;                                                                                                  ///< Measured-disturbance inputs
    static constexpr size_t NDU = NDU_;                                                                                                ///< Inputs with a move limit
    static constexpr bool   HO = HO_;                                                                                                  ///< A handover fade
    static constexpr size_t NYP = NYP_;                                                                                                ///< The operating point's outputs (0: none)
    static constexpr size_t NXL = NX_ + (NID_ * NU_);                                                                                  ///< The law's model: the plant, then its input delay states
    static constexpr LQKind kind = !runs_filter<Est> ? (NI_ > 0 ? LQKind::lqi : LQKind::lqr) : (NI_ > 0 ? LQKind::lqgi : LQKind::lqg); ///< The alias that runs it
};

/** @brief The refusal of a design @p R of another kind by the alias of `Kind`: its message names the options that make a design that kind. */
template<typename R, LQKind Kind>
consteval bool refuse_lq_kind() {
    if constexpr (Kind == LQKind::lqr) {
        static_assert(sizeof(R) == 0, "LQR law{res}: res is not an LQR's design, which has no filter, IntegralAction or disturbance model among design::state_feedback's options. Name its kind, LQI (an IntegralAction), LQG (a KalmanNoise, ObserverPoles or ObserverGain, with or without a disturbance model) or LQGI (an IntegralAction and a filter), or deploy it as StateFeedback law{res}, which runs every kind.");
    } else if constexpr (Kind == LQKind::lqi) {
        static_assert(sizeof(R) == 0, "LQI law{res}: res is not an LQI's design, which has an IntegralAction{.Q = ...} and no filter among design::state_feedback's options. Give it those, or deploy it as StateFeedback law{res}, which runs every kind (LQGI: an IntegralAction and a filter).");
    } else if constexpr (Kind == LQKind::lqg) {
        static_assert(sizeof(R) == 0, "LQG law{res}: res is not an LQG's design, which has a filter among design::state_feedback's options, a KalmanNoise, ObserverPoles or an ObserverGain, with or without a disturbance model, and no IntegralAction (LQGI). Give it a filter, or deploy it as StateFeedback law{res}, which runs every kind.");
    } else if constexpr (Kind == LQKind::lqgi) {
        static_assert(sizeof(R) == 0, "LQGI law{res}: res is not an LQGI's design, which has an IntegralAction{.Q = ...} and a filter, a KalmanNoise, ObserverPoles or an ObserverGain, among design::state_feedback's options. Give it both, or deploy it as StateFeedback law{res}, which runs every kind.");
    }
    return true;
}

/**
 * @brief The store of a StateFeedback that @p Kind's alias deduced from @p R, a design of another
 *        kind: a law built with it does not compile, and its error names the options that make a
 *        design that kind
 *
 * `LQG law{res}` deduces, through a guide of StateFeedback less specialized than the design's own,
 * a law of LQG's shape on this store, so that a design of another kind is refused in words rather
 * than with a failed deduction. The law's constructor refuses it (refuse), not the type, so a test
 * of whether the alias deduces, `requires { LQG{res}; }`, is true, and the type it deduces has this
 * store (lq_kind_refused). It holds HeldGains' stores, so nothing else fails with it.
 */
template<typename R, LQKind Kind>
struct LQKindRefused : HeldGains {
    static constexpr bool lq_kind_refused = true; ///< A refusal: the law's constructor takes nothing from the design

    /** @brief Refuses the design, in words: the law's constructor calls it. */
    [[nodiscard]] static consteval bool refuse() { return refuse_lq_kind<R, Kind>(); }
};

/** @brief A design::state_feedback result not of the kind @p Kind. */
template<typename R, LQKind Kind>
concept lq_design_not_of = state_feedback_result<R> && (lq_design_of<R>::kind != Kind);

/** @brief The filter of a refused design's law of the shape of LQG or LQGI: a filter on the law's model (LQR and LQI have none). */
template<typename R, typename D = lq_design_of<R>>
using refused_lq_filter = FixedGainObserver<D::NXL, D::NU + D::NM, D::NY, typename D::Scalar, 0, HeldObserver<D::NXL, D::NU + D::NM, D::NY, typename D::Scalar, about_plant<(D::NYP > 0), D::NX, D::NU, D::NID>>>;

/** @brief The integrators of a refused design's law of the shape of LQI or LQGI: the design's, at least one. */
template<typename R>
inline constexpr size_t refused_lq_integrators = lq_design_of<R>::NI > 0 ? lq_design_of<R>::NI : 1;

} // namespace detail

// `LQR law{res}`, `LQI`, `LQG` and `LQGI` of a design of another kind: a law of that
// alias's shape on the store detail::LQKindRefused, which refuses it in words. Each guide is less
// specialized than the design's own, which StateFeedback law{res} and the alias of the design's
// own kind take; each deduces through one alias only.

/** @brief LQR law{res} of a design of another kind: refused, naming the options of each kind. */
template<detail::lq_design_not_of<detail::LQKind::lqr> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, 0, detail::lq_design_of<R>::NY, NoEstimator, 0, detail::LQKindRefused<R, detail::LQKind::lqr>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::HO, detail::lq_design_of<R>::NYP>;

/** @brief LQI law{res} of a design of another kind: refused, naming IntegralAction. */
template<detail::lq_design_not_of<detail::LQKind::lqi> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, detail::refused_lq_integrators<R>, detail::lq_design_of<R>::NY, NoEstimator, detail::refused_lq_integrators<R>, detail::LQKindRefused<R, detail::LQKind::lqi>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::HO, detail::lq_design_of<R>::NYP>;

/** @brief LQG law{res} of a design of another kind: refused, naming the filter's options. */
template<detail::lq_design_not_of<detail::LQKind::lqg> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, 0, detail::lq_design_of<R>::NY, detail::refused_lq_filter<R>, 0, detail::LQKindRefused<R, detail::LQKind::lqg>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::HO, detail::lq_design_of<R>::NYP>;

/** @brief LQGI law{res} of a design of another kind: refused, naming IntegralAction and the filter's options. */
template<detail::lq_design_not_of<detail::LQKind::lqgi> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, detail::refused_lq_integrators<R>, detail::lq_design_of<R>::NY, detail::refused_lq_filter<R>, detail::refused_lq_integrators<R>, detail::LQKindRefused<R, detail::LQKind::lqgi>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::HO, detail::lq_design_of<R>::NYP>;

} // namespace damp
