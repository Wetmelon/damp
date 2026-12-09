// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file state_feedback_runtime.hpp
 * @brief StateFeedback: the runtime of every LQ design, and the Law that names it
 *
 * design::state_feedback(plant, [Ts,] weights, opts...) (state_feedback.hpp) → StateFeedbackResult
 * → StateFeedback, whichever options the design took. LQR, LQI, LQG, LQGI and OFLQG (lqr.hpp,
 * lqi.hpp, lqg.hpp, lqgi.hpp, oflqg.hpp) name what the options produce: each is an alias of
 * StateFeedback that takes only its own kind of design.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_law.hpp" // IWYU pragma: export
#include "damp/controllers/detail/state_feedback_core.hpp"
#include "damp/controllers/law.hpp"                  // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp" // IWYU pragma: export
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"

namespace damp {

/**
 * @ingroup discrete_controllers
 * @brief The runtime of every LQ design, u = u* − K·(x̂ − x*) on the measured state or a filter's estimate: LQR, LQI, LQG, LQGI and OFLQG name its kinds
 *
 * Runs design::state_feedback, whichever options it took, with LQRWeights, Poles or a Gain, and a gain K of
 * its own: `StateFeedback law{res.as<float>()}` deduces the law from the result, and
 * `Law<kRes, float>` names it for a struct member. The options pick the kind, and each kind's name
 * is an alias of this type that takes only that kind's design, so `LQG law{res}` refuses an LQI's:
 *
 * | The design's options | Kind | update(m) takes | r |
 * | --- | --- | --- | --- |
 * | none | LQR | the plant state x | none: the regulator |
 * | TrackedOutputs | LQR | x | the tracked outputs, held through the steady-state target |
 * | IntegralAction | LQI | x | the integrated outputs |
 * | a filter (a KalmanNoise, ObserverPoles or an ObserverGain) | LQG | the reading y | none, or the tracked outputs with TrackedOutputs |
 * | a filter and an IntegralAction | LQGI | y | the integrated outputs |
 * | a filter and a disturbance model | OFLQG | y | the controlled outputs, held through the target under d̂ |
 *
 * A MeasuredDisturbance, an InputDelay, an OutputDelay (with a filter), InputLimits,
 * InputRateLimits, a DemandLimit or a Handover adds to any kind and leaves it that kind. What the
 * law has follows from its design:
 *
 * | Member | What it is | Present |
 * | --- | --- | --- |
 * | update(m) | the measurement update: hold the state x, or the filter's with the reading y | always |
 * | control(), step(m) | the regulator at the last update; one tick | no r and no measured d |
 * | control(x_ref, u_ref), step(x_ref, u_ref, m) | the same about a planned trajectory (x*, u*), in x's and u's own units: absolute about an operating point | no r and no measured d |
 * | control(r), step(r, m) | the law holding r; one tick | r: integrators (NI > 0) or a target (NZ > 0) |
 * | control(r, x_ref, u_ref), step(r, x_ref, u_ref, m) | the same about (x*, u*), which adds to the target's steady state (to the point on a law with integrators): a difference, with no point in it | r |
 * | control([r,] [x_ref, u_ref,] d), step([r,] [x_ref, u_ref,] d, m) | each form under the measured disturbance d, after the reference and its feedforward | a MeasuredDisturbance (NM > 0), in place of the forms without d |
 * | track(u, …) | in place of each step while another source drives the plant: step's arguments with the input applied first | beside each step |
 * | predict(), back_calculate(u_sat, u_ff) | the time update on the input applied; the input a clamp after the law let through | always |
 * | limits(), set_limits(lim) | the limits in force (design::StateFeedbackLimits); change them at run time, false and nothing changed for an end NaN or ±Inf, a lower end above its upper one or a demand limit this law cannot hold, and on a ::Tunable for a limit its design left out | limits() always; set_limits but on a Law<kRes, T> |
 * | reset(), valid(), getK() | clear the integrators and the input memory; whether the design ran; K, dense, by value | always |
 * | gains(), set_gains(K), set_gains(res) | K in force; retune K alone (integrators' unwind recomputed); install a redesign of the same shape, the filter's model and gain and the tracking time included; false and nothing changed for a failed or continuous result, a K on a law that is not valid(), an entry that is not finite, a tracking time negative or not finite, an unwind that cannot be formed, and on a ::Tunable a nonzero where its design has an exact 0 | always but on a Law<kRes, T> |
 * | K | the gain on [x; ξ]: a Matrix, or on a `constexpr` design's Law<kRes, T> its nonzeros (read K(i, j)) | always |
 * | applied() | the input the next predict uses: the last command, or back_calculate's after it (no last_command(): no tick reads the command once applied() holds it) | the law keeps it: integrators, a filter or delay states |
 * | integral, tracking_time() | the integrators; their back-calculation tracking time, the design's (a redesign's through set_gains(res)) | NI > 0: LQI, LQGI |
 * | estimator, state_estimate() | the FixedGainObserver with the design's fixed gain; x̂ | a filter: LQG, LQGI, OFLQG |
 * | target | the steady-state target: equilibrium(r) absolute about an operating point, r in y's units, as design::steady_state_target's | NZ > 0 (TrackedOutputs, OFLQG) or NM > 0 |
 * | disturbance_estimate() | d̂ | a disturbance model: OFLQG |
 * | set_operating_point(op) | move the point the law works about, the limits kept absolute | a design about a point, but on a Law<kRes, T> |
 *
 * A design on a linearization, `design::state_feedback(design::linearize(f, h, OperatingPoint{…}), kTs, …)`, or with an OperatingPoint option runs about that point, and everything it
 * takes and reports is in absolute units: update takes the absolute state or reading, r is in y's
 * units, a planned trajectory (x*, u*) without r is absolute, the command, applied(), limits(),
 * state_estimate() and the target are absolute, and the limits clamp the command as it is. x_ref
 * and u_ref beside r are a difference from the target, and d̂ is a difference too. Inside, the
 * law forms x − x_op, y − y_op (its filter) and u_op + δu (detail::StateFeedbackCore says how).
 *
 * A data member the design does not have is an empty type that takes no storage (`estimator` a
 * NoEstimator, the others a detail::Off), and a function it does not have does not compile.
 *
 * The tick is step, predict then update then control, or the low-latency order update(m),
 * control, write, back_calculate, predict(): the trailing predict is the next sample's time update.
 * On a measured state without delay states predict is empty, and step(x) hands x straight to
 * the law without keeping it: a control() after a step() reads the state the last update() gave. The regulator is x* = 0 and u* = 0.
 *
 * The command is clamped into the design's InputLimits, and its move into an InputRateLimits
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
 * With integral action, xi integrates r − Ci·y: on the measured state Ci·C·x, through a filter the
 * last update's reading; the law is u = u* − K·[x̂ − x*; xi]. With a disturbance model the filter is
 * on [x; d] and holds deviations from the target, which holds the controlled outputs at r under d̂,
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
 * u = law.control(r);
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
 * @tparam NZ    Controlled outputs of the steady-state target: the size of r without integrators (0: none)
 * @tparam Store Where the matrices live: detail::HeldGains (dense members), or a `constexpr` design's nonzeros, as members (Law<kRes, T>::Tunable) or constants of the type (Law<kRes, T>)
 * @tparam NID   Input delay states per input of the law's model, NID·NU after the plant's (0: none)
 * @tparam NM    Measured-disturbance inputs (0: none)
 * @tparam NDU   Inputs with a move limit (an InputRateLimits: NU; 0: none)
 * @tparam HO    Whether the law fades the mismatch after a track (a Handover; false: none)
 * @tparam NYP   The operating point's outputs, the plant's NY, for a design about one (0: none)
 */
template<size_t NX, size_t NU, typename T = float, size_t NI = 0, size_t NY = NX, typename Est = NoEstimator, size_t NZ = 0, typename Store = detail::HeldGains, size_t NID = 0, size_t NM = 0, size_t NDU = 0, bool HO = false, size_t NYP = 0>
struct StateFeedback : private detail::StateFeedbackCore<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, HO, NYP> {
    using Core = detail::StateFeedbackCore<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, HO, NYP>; ///< The shared implementation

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

    // ---- no r, no measured d: the regulator ------------------------------------------------

    /** @brief u = −K·x̂ at the last update: the regulator. */
    [[nodiscard]] constexpr ColVec<NU, T> control()
        requires(Core::NR == 0 && NM == 0)
    {
        return Core::control(ColVec<0, T>{}, ColVec<NX, T>{}, ColVec<NU, T>{});
    }

    /** @brief u = u* − K·(x̂ − x*) at the last update: feedforward from a planned trajectory (x*, u*), in absolute units about an operating point. */
    [[nodiscard]] constexpr ColVec<NU, T> control(const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref)
        requires(Core::NR == 0 && NM == 0)
    {
        return Core::template control<true>(ColVec<0, T>{}, x_ref, u_ref);
    }

    /** @brief One tick: predict(), update(@p m), then control(): the regulator. */
    [[nodiscard]] constexpr ColVec<NU, T> step(const ColVec<Core::NIn, T>& m)
        requires(Core::NR == 0 && NM == 0)
    {
        return Core::step(ColVec<0, T>{}, ColVec<NX, T>{}, ColVec<NU, T>{}, m);
    }

    /** @brief One tick: predict(), update(@p m), then control(@p x_ref, @p u_ref), the feedforward form. */
    [[nodiscard]] constexpr ColVec<NU, T> step(const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<Core::NIn, T>& m)
        requires(Core::NR == 0 && NM == 0)
    {
        return Core::template step<true>(ColVec<0, T>{}, x_ref, u_ref, m);
    }

    /** @brief In place of step(m) while another source drives the plant: its predict() and update(m), then the memory that starts the next command from @p u, the input applied. */
    constexpr void track(const ColVec<NU, T>& u, const ColVec<Core::NIn, T>& m)
        requires(Core::NR == 0 && NM == 0)
    {
        Core::track(u, ColVec<0, T>{}, ColVec<NX, T>{}, ColVec<NU, T>{}, m);
    }

    /** @brief In place of step(x_ref, u_ref, m) while another source drives the plant: its predict() and update(m), then the memory that starts the next command from @p u, the input applied. */
    constexpr void track(const ColVec<NU, T>& u, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<Core::NIn, T>& m)
        requires(Core::NR == 0 && NM == 0)
    {
        Core::template track<true>(u, ColVec<0, T>{}, x_ref, u_ref, m);
    }

    // ---- r, no measured d ------------------------------------------------------------------

    /** @brief The law holding @p r at the last update: on the integrated outputs, or the target's for the tracked or controlled outputs (under d̂ with a disturbance model). */
    [[nodiscard]] constexpr ColVec<NU, T> control(const ColVec<Core::NR, T>& r)
        requires(Core::NR > 0 && NM == 0)
    {
        return Core::control(r, ColVec<NX, T>{}, ColVec<NU, T>{});
    }

    /** @brief control(@p r) about the planned trajectory (x*, u*), which adds to the target's steady state (to the operating point on a law with integrators): a difference, no point in it. */
    [[nodiscard]] constexpr ColVec<NU, T> control(const ColVec<Core::NR, T>& r, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref)
        requires(Core::NR > 0 && NM == 0)
    {
        return Core::control(r, x_ref, u_ref);
    }

    /** @brief One tick: predict(), update(@p m), then control(@p r). The basic call. */
    [[nodiscard]] constexpr ColVec<NU, T> step(const ColVec<Core::NR, T>& r, const ColVec<Core::NIn, T>& m)
        requires(Core::NR > 0 && NM == 0)
    {
        return Core::step(r, ColVec<NX, T>{}, ColVec<NU, T>{}, m);
    }

    /** @brief One tick: predict(), update(@p m), then control(@p r, @p x_ref, @p u_ref), the feedforward form. */
    [[nodiscard]] constexpr ColVec<NU, T> step(const ColVec<Core::NR, T>& r, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<Core::NIn, T>& m)
        requires(Core::NR > 0 && NM == 0)
    {
        return Core::step(r, x_ref, u_ref, m);
    }

    /** @brief In place of step(r, m) while another source drives the plant: its predict() and update(m), then the memory that starts the next command from @p u, the input applied. */
    constexpr void track(const ColVec<NU, T>& u, const ColVec<Core::NR, T>& r, const ColVec<Core::NIn, T>& m)
        requires(Core::NR > 0 && NM == 0)
    {
        Core::track(u, r, ColVec<NX, T>{}, ColVec<NU, T>{}, m);
    }

    /** @brief In place of step(r, x_ref, u_ref, m) while another source drives the plant: its predict() and update(m), then the memory that starts the next command from @p u, the input applied. */
    constexpr void track(const ColVec<NU, T>& u, const ColVec<Core::NR, T>& r, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<Core::NIn, T>& m)
        requires(Core::NR > 0 && NM == 0)
    {
        Core::track(u, r, x_ref, u_ref, m);
    }

    // ---- no r, a measured d: the regulator under it ------------------------------------------

    /** @brief u = u_t(d) − K·(x̂ − x_t(d)): the regulator under the measured disturbance @p d, every output held at 0. */
    [[nodiscard]] constexpr ColVec<NU, T> control(const ColVec<NM, T>& d)
        requires(Core::NR == 0 && NM > 0)
    {
        return Core::control(ColVec<0, T>{}, ColVec<NX, T>{}, ColVec<NU, T>{}, d);
    }

    /** @brief control(@p d) about the planned trajectory (x*, u*), absolute about an operating point: the steady state's move under d adds to it. */
    [[nodiscard]] constexpr ColVec<NU, T> control(const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d)
        requires(Core::NR == 0 && NM > 0)
    {
        return Core::template control<true>(ColVec<0, T>{}, x_ref, u_ref, d);
    }

    /** @brief One tick: predict(), update(@p m), then control(@p d). */
    [[nodiscard]] constexpr ColVec<NU, T> step(const ColVec<NM, T>& d, const ColVec<Core::NIn, T>& m)
        requires(Core::NR == 0 && NM > 0)
    {
        return Core::step(ColVec<0, T>{}, ColVec<NX, T>{}, ColVec<NU, T>{}, d, m);
    }

    /** @brief One tick: predict(), update(@p m), then control(@p x_ref, @p u_ref, @p d). */
    [[nodiscard]] constexpr ColVec<NU, T> step(const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d, const ColVec<Core::NIn, T>& m)
        requires(Core::NR == 0 && NM > 0)
    {
        return Core::template step<true>(ColVec<0, T>{}, x_ref, u_ref, d, m);
    }

    /** @brief In place of step(d, m) while another source drives the plant: its predict() and update(m), then the memory that starts the next command from @p u, the input applied. */
    constexpr void track(const ColVec<NU, T>& u, const ColVec<NM, T>& d, const ColVec<Core::NIn, T>& m)
        requires(Core::NR == 0 && NM > 0)
    {
        Core::track(u, ColVec<0, T>{}, ColVec<NX, T>{}, ColVec<NU, T>{}, d, m);
    }

    /** @brief In place of step(x_ref, u_ref, d, m) while another source drives the plant: its predict() and update(m), then the memory that starts the next command from @p u, the input applied. */
    constexpr void track(const ColVec<NU, T>& u, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d, const ColVec<Core::NIn, T>& m)
        requires(Core::NR == 0 && NM > 0)
    {
        Core::template track<true>(u, ColVec<0, T>{}, x_ref, u_ref, d, m);
    }

    // ---- r and a measured d ------------------------------------------------------------------

    /** @brief The law holding @p r under the measured disturbance @p d: the target under d, after the reference. */
    [[nodiscard]] constexpr ColVec<NU, T> control(const ColVec<Core::NR, T>& r, const ColVec<NM, T>& d)
        requires(Core::NR > 0 && NM > 0)
    {
        return Core::control(r, ColVec<NX, T>{}, ColVec<NU, T>{}, d);
    }

    /** @brief control(@p r, @p d) about the planned trajectory (x*, u*): the reference and its feedforward, then the measured disturbance. */
    [[nodiscard]] constexpr ColVec<NU, T> control(const ColVec<Core::NR, T>& r, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d)
        requires(Core::NR > 0 && NM > 0)
    {
        return Core::control(r, x_ref, u_ref, d);
    }

    /** @brief One tick: predict(), update(@p m), then control(@p r, @p d). */
    [[nodiscard]] constexpr ColVec<NU, T> step(const ColVec<Core::NR, T>& r, const ColVec<NM, T>& d, const ColVec<Core::NIn, T>& m)
        requires(Core::NR > 0 && NM > 0)
    {
        return Core::step(r, ColVec<NX, T>{}, ColVec<NU, T>{}, d, m);
    }

    /** @brief One tick: predict(), update(@p m), then control(@p r, @p x_ref, @p u_ref, @p d). */
    [[nodiscard]] constexpr ColVec<NU, T> step(const ColVec<Core::NR, T>& r, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d, const ColVec<Core::NIn, T>& m)
        requires(Core::NR > 0 && NM > 0)
    {
        return Core::step(r, x_ref, u_ref, d, m);
    }

    /** @brief In place of step(r, d, m) while another source drives the plant: its predict() and update(m), then the memory that starts the next command from @p u, the input applied. */
    constexpr void track(const ColVec<NU, T>& u, const ColVec<Core::NR, T>& r, const ColVec<NM, T>& d, const ColVec<Core::NIn, T>& m)
        requires(Core::NR > 0 && NM > 0)
    {
        Core::track(u, r, ColVec<NX, T>{}, ColVec<NU, T>{}, d, m);
    }

    /** @brief In place of step(r, x_ref, u_ref, d, m) while another source drives the plant: its predict() and update(m), then the memory that starts the next command from @p u, the input applied. */
    constexpr void track(const ColVec<NU, T>& u, const ColVec<Core::NR, T>& r, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d, const ColVec<Core::NIn, T>& m)
        requires(Core::NR > 0 && NM > 0)
    {
        Core::track(u, r, x_ref, u_ref, d, m);
    }

    using Core::applied;
    using Core::back_calculate;
    using Core::disturbance_estimate;
    using Core::gains;
    using Core::getK;
    using Core::limits;
    using Core::predict;
    using Core::reset;
    using Core::set_gains;
    using Core::set_limits;
    using Core::set_operating_point;
    using Core::state_estimate;
    using Core::valid;
};

/** @brief StateFeedback law{res}: the sizes, scalar, filter and target of design::state_feedback's result. */
template<size_t NX, size_t NU, typename T, size_t NI, size_t NY, typename Observer, size_t NZ, size_t NID, size_t NM, size_t NDU, bool HO, size_t NYP>
StateFeedback(const design::StateFeedbackResult<NX, NU, T, NI, NY, Observer, NZ, NID, NM, NDU, HO, NYP>&)
    -> StateFeedback<NX, NU, T, NI, NY, detail::runtime_estimator_t<Observer, T>, NZ, detail::HeldGains, NID, NM, NDU, HO, NYP>;

/** @brief StateFeedback law{K}: the sizes of a gain matrix, on the measured state. */
template<size_t NU, size_t NX, typename T>
StateFeedback(const Matrix<NU, NX, T>&) -> StateFeedback<NX, NU, T>;

namespace detail {

/** @brief An estimator that runs a filter (a FixedGainObserver): the kinds LQG, LQGI and OFLQG. */
template<typename Est>
concept runs_filter = estimator_traits<Est>::present;

/** @brief A filter that estimates a disturbance too (ND > 0): the kind OFLQG. */
template<typename Est>
concept estimates_disturbance = estimator_traits<Est>::ND > 0;

/** @brief Every LQ design runs as StateFeedback: on dense members, or on a store of the design's nonzeros. */
template<size_t NX, size_t NU, typename U, size_t NI, size_t NY, typename Observer, size_t NZ, size_t NID, size_t NM, size_t NDU, bool HO, size_t NYP, typename T>
struct lq_runtime<design::StateFeedbackResult<NX, NU, U, NI, NY, Observer, NZ, NID, NM, NDU, HO, NYP>, T> {
    using type = StateFeedback<NX, NU, T, NI, NY, runtime_estimator_t<Observer, T>, NZ, HeldGains, NID, NM, NDU, HO, NYP>; ///< StateFeedback on dense members
    template<typename Est, typename Store>
    using on_store = StateFeedback<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, HO, NYP>; ///< StateFeedback with the filter @p Est on the store @p Store
};

/** @brief The kinds of LQ design, each named by the alias of StateFeedback that runs it. */
enum class LQKind : unsigned char {
    lqr,  ///< No filter, no integrators
    lqi,  ///< Integrators, no filter
    lqg,  ///< A filter, no integrators or disturbance model
    lqgi, ///< A filter and integrators
    oflqg ///< A filter and a disturbance model
};

/** @brief The sizes and the kind of an LQ design @p R, for the refusals of its alias (none for other types). */
template<typename R>
struct lq_design_of {};

/** @brief Those of design::state_feedback's result. */
template<size_t NX_, size_t NU_, typename U, size_t NI_, size_t NY_, typename Observer, size_t NZ_, size_t NID_, size_t NM_, size_t NDU_, bool HO_, size_t NYP_>
struct lq_design_of<design::StateFeedbackResult<NX_, NU_, U, NI_, NY_, Observer, NZ_, NID_, NM_, NDU_, HO_, NYP_>> {
    using Scalar = U;                                 ///< The design's scalar
    using Est = runtime_estimator_t<Observer, U>;     ///< The filter its law runs, NoEstimator for none
    static constexpr size_t NX = NX_;                 ///< Plant states
    static constexpr size_t NU = NU_;                 ///< Inputs
    static constexpr size_t NI = NI_;                 ///< Integrators
    static constexpr size_t NY = NY_;                 ///< Outputs
    static constexpr size_t NZ = NZ_;                 ///< Outputs the target holds at r
    static constexpr size_t NID = NID_;               ///< Input delay states per input
    static constexpr size_t NM = NM_;                 ///< Measured-disturbance inputs
    static constexpr size_t NDU = NDU_;               ///< Inputs with a move limit
    static constexpr bool   HO = HO_;                 ///< A handover fade
    static constexpr size_t NYP = NYP_;               ///< The operating point's outputs (0: none)
    static constexpr size_t NXL = NX_ + (NID_ * NU_); ///< The law's model: the plant, then its input delay states
    static constexpr LQKind kind = !runs_filter<Est>          ? (NI_ > 0 ? LQKind::lqi : LQKind::lqr)
                                 : estimates_disturbance<Est> ? LQKind::oflqg
                                                              : (NI_ > 0 ? LQKind::lqgi : LQKind::lqg); ///< The alias that runs it
};

/** @brief The refusal of a design @p R of another kind by the alias of @p Kind: its message names the options that make a design that kind. */
template<typename R, LQKind Kind>
consteval bool refuse_lq_kind() {
    if constexpr (Kind == LQKind::lqr) {
        static_assert(sizeof(R) == 0, "LQR law{res}: res is not an LQR's design, which has no filter, IntegralAction or disturbance model among design::state_feedback's options. Name its kind, LQI (an IntegralAction), LQG (a KalmanNoise, ObserverPoles or ObserverGain), LQGI (both) or OFLQG (a filter and a disturbance model), or deploy it as StateFeedback law{res}, which runs every kind.");
    } else if constexpr (Kind == LQKind::lqi) {
        static_assert(sizeof(R) == 0, "LQI law{res}: res is not an LQI's design, which has an IntegralAction{.Q = ...} and no filter among design::state_feedback's options. Give it those, or deploy it as StateFeedback law{res}, which runs every kind (LQGI: an IntegralAction and a filter).");
    } else if constexpr (Kind == LQKind::lqg) {
        static_assert(sizeof(R) == 0, "LQG law{res}: res is not an LQG's design, which has a filter among design::state_feedback's options, a KalmanNoise, ObserverPoles or an ObserverGain, and no IntegralAction (LQGI) or disturbance model (OFLQG). Give it a filter, or deploy it as StateFeedback law{res}, which runs every kind.");
    } else if constexpr (Kind == LQKind::lqgi) {
        static_assert(sizeof(R) == 0, "LQGI law{res}: res is not an LQGI's design, which has an IntegralAction{.Q = ...} and a filter, a KalmanNoise, ObserverPoles or an ObserverGain, among design::state_feedback's options. Give it both, or deploy it as StateFeedback law{res}, which runs every kind.");
    } else if constexpr (Kind == LQKind::oflqg) {
        static_assert(sizeof(R) == 0, "OFLQG law{res}: res is not an OFLQG's design, which has a filter, a KalmanNoise, ObserverPoles or an ObserverGain, and a disturbance model, InputDisturbance, OutputDisturbance, PlantDisturbance or CustomDisturbance, among design::state_feedback's options. Give it both, or deploy it as StateFeedback law{res}, which runs every kind.");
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

/** @brief The filter of a refused design's law of the shape of @p Kind: a filter on the law's model, with one disturbance state for OFLQG (LQG, LQGI and OFLQG; LQR and LQI have none). */
template<typename R, LQKind Kind, typename D = lq_design_of<R>>
using refused_lq_filter = FixedGainObserver<
    D::NXL + (Kind == LQKind::oflqg ? 1 : 0), D::NU + D::NM, D::NY, typename D::Scalar, (Kind == LQKind::oflqg ? 1 : 0),
    HeldObserver<D::NXL + (Kind == LQKind::oflqg ? 1 : 0), D::NU + D::NM, D::NY, typename D::Scalar, (D::NYP > 0)>>;

/** @brief The integrators of a refused design's law of the shape of LQI or LQGI: the design's, at least one. */
template<typename R>
inline constexpr size_t refused_lq_integrators = lq_design_of<R>::NI > 0 ? lq_design_of<R>::NI : 1;

/** @brief The outputs held at r of a refused design's law of the shape of OFLQG: the design's, at least one. */
template<typename R>
inline constexpr size_t refused_lq_tracked = lq_design_of<R>::NZ > 0 ? lq_design_of<R>::NZ : 1;

} // namespace detail

// `LQR law{res}`, `LQI`, `LQG`, `LQGI` and `OFLQG` of a design of another kind: a law of that
// alias's shape on the store detail::LQKindRefused, which refuses it in words. Each guide is less
// specialized than the design's own, which StateFeedback law{res} and the alias of the design's
// own kind take; each deduces through one alias only.

/** @brief LQR law{res} of a design of another kind: refused, naming the options of each kind. */
template<detail::lq_design_not_of<detail::LQKind::lqr> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, 0, detail::lq_design_of<R>::NY, NoEstimator, 0, detail::LQKindRefused<R, detail::LQKind::lqr>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::HO, detail::lq_design_of<R>::NYP>;

/** @brief LQI law{res} of a design of another kind: refused, naming IntegralAction. */
template<detail::lq_design_not_of<detail::LQKind::lqi> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, detail::refused_lq_integrators<R>, detail::lq_design_of<R>::NY, NoEstimator, 0, detail::LQKindRefused<R, detail::LQKind::lqi>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::HO, detail::lq_design_of<R>::NYP>;

/** @brief LQG law{res} of a design of another kind: refused, naming the filter's options. */
template<detail::lq_design_not_of<detail::LQKind::lqg> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, 0, detail::lq_design_of<R>::NY, detail::refused_lq_filter<R, detail::LQKind::lqg>, 0, detail::LQKindRefused<R, detail::LQKind::lqg>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::HO, detail::lq_design_of<R>::NYP>;

/** @brief LQGI law{res} of a design of another kind: refused, naming IntegralAction and the filter's options. */
template<detail::lq_design_not_of<detail::LQKind::lqgi> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, detail::refused_lq_integrators<R>, detail::lq_design_of<R>::NY, detail::refused_lq_filter<R, detail::LQKind::lqgi>, 0, detail::LQKindRefused<R, detail::LQKind::lqgi>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::HO, detail::lq_design_of<R>::NYP>;

/** @brief OFLQG law{res} of a design of another kind: refused, naming the filter's options and the disturbance models. */
template<detail::lq_design_not_of<detail::LQKind::oflqg> R>
StateFeedback(const R&) -> StateFeedback<detail::lq_design_of<R>::NX, detail::lq_design_of<R>::NU, typename detail::lq_design_of<R>::Scalar, 0, detail::lq_design_of<R>::NY, detail::refused_lq_filter<R, detail::LQKind::oflqg>, detail::refused_lq_tracked<R>, detail::LQKindRefused<R, detail::LQKind::oflqg>, detail::lq_design_of<R>::NID, detail::lq_design_of<R>::NM, detail::lq_design_of<R>::NDU, detail::lq_design_of<R>::HO, detail::lq_design_of<R>::NYP>;

} // namespace damp
