// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private: a public header that exports it provides its names

/**
 * @file state_feedback_design.hpp
 * @brief The design behind design::state_feedback: detail::designed, the gain on the plant or on its
 *        model with input delay states, then the filter and the target the options ask for
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/detail/lq_cost.hpp"
#include "damp/controllers/detail/placed_design.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/input_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/status.hpp"
#include "damp/design/steady_state_target.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/observer.hpp" // filter_design
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {
namespace detail {

/** @brief The gain on the law's state. */
template<typename Result, size_t NK, size_t NU, typename T>
[[nodiscard]] constexpr Result with_gain(Result out, const LQRResult<NK, NU, T>& lq) {
    out.K = lq.K;
    out.S = lq.S;
    out.e = lq.e;
    return set_status(out, lq.status);
}

/**
 * @brief The law on a measured state: the gain on [x; xi] for the cost of @p w, and the
 *        integrators @p integ (NI > 0), in the design's @p Result. A continuous plant with no Ts
 *        and no integrators gets the continuous law (CARE). @p model is the plant's model,
 *        sampled_model(sys, Ts, D), when the caller has sampled it already, else null.
 */
template<typename Result, Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NI>
[[nodiscard]] constexpr Result law_design(
    const StateSpace<NX, NU, NY, T, NW, NV>&   sys,
    T                                          Ts,
    const LQRCost<NX, NU, T>&                  w,
    const Integrators<NI, NY, T>&              integ,
    const SampledModel<NX, NU, NY, T, NW, NV>* model = nullptr
) {
    const auto& Ci = integ.Ci;
    if (!mat::cholesky(w.R).has_value()) {
        return refused<Result>(DesignStatus::bad_weights); // R not positive definite, on every route
    }
    if constexpr ((D == Domain::plant) && NI == 0) {
        if (sys.is_continuous()) {
            const auto lq = continuous_lqr(sys.A, sys.B, w.Q, w.R, w.N);
            return with_gain(Result{}, lq);
        }
    }
    const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, D);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    const T h = (D == Domain::plant) ? sys.Ts : Ts;
    if constexpr (NI == 0) {
        LQRCost<NX, NU, T> cd{w.Q, w.R, w.N};
        if constexpr (D == Domain::sampled) {
            const auto c = discretize_lqr_cost(sys.A, sys.B, w.Q, w.R, Ts, w.N);
            if (!c) {
                return refused<Result>(DesignStatus::bad_weights); // the plant was sampled: a non-finite weight
            }
            cd = *c;
        }
        return with_gain(Result{.Ts = h}, discrete_lqr(m.law.A, m.law.B, cd));
    } else {
        if (!mat::cholesky(integ.Q).has_value()) {
            return refused<Result>(DesignStatus::bad_weights); // an unweighted integrator: a mode at z = 1 the cost does not see
        }
        // Forward-Euler integrator xi += h·e (MATLAB®'s discrete lqi): xi ≈ ∫e dt, so its cost
        // means the same on either route. The runtime integrates e = r − Ci·(C·x + D·u), u the
        // input applied over the period, and so does this model on both routes.
        const auto              im = integral_model(m.law.A, m.law.B, m.law.C, m.law.D, Ci, h);
        LQRCost<NX + NI, NU, T> cd = stacked_weights(w, integ.Q);
        if constexpr (D == Domain::sampled) {
            const auto c = sampled_integral_cost(sys.A, sys.B, sys.C, sys.D, Ci, cd, Ts);
            if (!c) {
                return refused<Result>(DesignStatus::bad_weights); // the plant was sampled: a non-finite weight
            }
            cd = *c;
        }
        Result out{.Ts = h};
        out.integral = IntegralDesign<NI, NX, NU, NY, T>{Ci, Ci * sys.C, Ci * sys.D, h};
        return with_gain(out, discrete_lqr(im.A, im.B, cd));
    }
}

/**
 * @brief The law on a measured state of a continuous plant whose input arrives @p delay late:
 *        the gain on [x; v(k−1); …; v(k−N); ξ] for the continuous cost of @p w, exact (delayed_cost),
 *        and the integrators @p integ (NI > 0), in the design's @p Result. @p model is the delayed
 *        model, sampled_model(sys, Ts, Domain::sampled, delay), when the caller has sampled it
 *        already, else null.
 */
template<typename Result, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t N, typename S, size_t NI>
[[nodiscard]] constexpr Result delayed_law_design(
    const StateSpace<NX, NU, NY, T, NW, NV>&              sys,
    T                                                     Ts,
    const InputDelay<N, S>&                               delay,
    const LQRCost<NX, NU, T>&                             w,
    const Integrators<NI, NY, T>&                         integ,
    const SampledModel<NX + (N * NU), NU, NY, T, NW, NV>* model = nullptr
) {
    const auto& Ci = integ.Ci;
    if (!mat::cholesky(w.R).has_value()) {
        return refused<Result>(DesignStatus::bad_weights); // R not positive definite
    }
    if constexpr (NI > 0) {
        if (!mat::cholesky(integ.Q).has_value()) {
            return refused<Result>(DesignStatus::bad_weights); // an unweighted integrator
        }
    }
    const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, Domain::sampled, delay); // a continuous plant, a usable Ts, finite entries, a delay discretize takes
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    const auto& law = m.law;
    const auto  inputs = channel_delay_splits<NU>(delay.seconds, Ts, N); // as discretize accepted them
    const auto  cost = inputs ? delayed_cost(sys, law, *inputs, Ci, w, integ.Q, Ts) : damp::nullopt;
    if (!cost) {
        return refused<Result>(DesignStatus::bad_weights); // a non-finite weight on the sampled plant
    }
    Result out{.Ts = Ts};
    if constexpr (NI == 0) {
        return with_gain(out, discrete_lqr(law.A, law.B, *cost));
    } else {
        const auto im = integral_model(law.A, law.B, law.C, law.D, Ci, Ts);
        out.integral = IntegralDesign<NI, NX + (N * NU), NU, NY, T>{Ci, Ci * law.C, Ci * law.D, Ts};
        return with_gain(out, discrete_lqr(im.A, im.B, *cost));
    }
}

/**
 * @brief The gain of a design in its `Result`: the LQ gain of @p w (@p gain LQGain), on the plant
 *        (law_design) or on the model with the input delay states of @p delay
 *        (delayed_law_design), or the gain placed at @p gain's poles or given as @p gain on the
 *        same model (placed_or_given_law_design); with the integrators @p integ (NI > 0). @p model
 *        is the model of @p sys with @p delay, sampled_model(sys, Ts, D, delay): the law's, unless a
 *        late reading's delay states set it apart, and the law then samples its own.
 */
template<typename Result, Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NI, typename Delay, typename LawGain>
[[nodiscard]] constexpr Result gain_design(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const LQRCost<NX, NU, T>&                                                w,
    const Integrators<NI, NY, T>&                                            integ,
    const Delay&                                                             delay,
    const LawGain&                                                           gain,
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>& model
) {
    using In = damp::remove_cvref_t<decltype(input_delay_of(delay))>;
    const auto* law_model = [&] {
        if constexpr (damp::is_same_v<In, Delay>) {
            return &model;
        } else {
            static_cast<void>(model);
            return static_cast<const SampledModel<NX + delay_states<In, NU, NY>, NU, NY, T, NW, NV>*>(nullptr);
        }
    }();
    if constexpr (!damp::is_same_v<LawGain, LQGain>) {
        static_cast<void>(w); // placed at its poles or given: the weights are the LQ gain's
        return placed_or_given_law_design<Result, D, NI>(sys, Ts, gain, integ.Ci, input_delay_of(delay), law_model);
    } else if constexpr (damp::is_same_v<In, NoDelay>) {
        static_cast<void>(gain);
        static_cast<void>(delay);
        return law_design<Result, D>(sys, Ts, w, integ, law_model); // a late reading leaves the gain the plant's: only the filter carries it
    } else {
        static_cast<void>(gain);
        return delayed_law_design<Result>(sys, Ts, input_delay_of(delay), w, integ, law_model); // a delay only on the sampled form: check_delays
    }
}

/**
 * @brief The target of an LQ law with a measured disturbance, on the model of @p sys with @p delay,
 *        design::detail::steady_state_target's with the same options (held_target): under [d̂; d] holding
 *        at r the outputs its disturbance model or TrackedOutputs @p spec lists, else the steady
 *        state under d that holds at 0 the integrated outputs @p Ci (an LQI's, NI > 0, whose
 *        integrators then hold r) or every output (a regulator), with no map of r. Either holds
 *        at most NU outputs (check_held_outputs): a regulator on a plant with more outputs than
 *        inputs does not compile under a measured d, and lists the ones it holds at r = 0.
 *
 * The law is u = u_t − K·(x − x_t) about it: for a d held constant, as the MPC holds it over its
 * horizon, that is the LQ law in the deviation from the steady state under d, so no term beyond
 * the target is optimal. @p model is that model, sampled_model(sys, Ts, D, delay).
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, size_t NI, size_t NM, typename Delay>
[[nodiscard]] constexpr held_target_t<Spec, NX, NU, NY, NW, Delay, NM, T> measured_target(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const Spec&                                                              spec,
    const Matrix<NI, NY, T>&                                                 Ci,
    const damp::optional<Matrix<NX + delay_states<Delay, NU, NY>, NM, T>>&   Bm,
    const Delay&                                                             delay,
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>& model
) {
    if (!Bm) {
        return refused<held_target_t<Spec, NX, NU, NY, NW, Delay, NM, T>>(DesignStatus::bad_weights); // a non-finite B_d
    }
    return held_target<D>(sys, Ts, spec, delay, *Bm, Ci, &model);
}

/**
 * @brief @p law with the @p limits it runs within (the command's, its move's, the integrators' and
 *        the demand limit), the integrators' @p tracking_time and the fade time of @p handover (a
 *        Handover; Unset for none). A refused design ships none.
 * @return Refused with DesignStatus::invalid_parameter for a limit that is not a box (an end NaN
 *         or ±Inf, or a lower end above its upper one), a negative tracking time or a fade time
 *         that is not finite and positive; not_converged when the law has integrators and the
 *         pseudo-inverse of its gain on them, which both anti-windups move ξ through, has no SVD;
 *         else @p law, a failed one as it is
 */
template<typename Result, size_t NX, size_t NU, typename T, size_t NI, size_t NDU, typename Fade>
[[nodiscard]] constexpr Result with_limits(Result law, const StateFeedbackLimits<NX, NU, T, NI, 0, NDU>& limits, T tracking_time, const Fade& handover) {
    if (!law.success) {
        return law;
    }
    bool usable = limits.input.valid() && limits.input_rate.valid() && limits.integral.valid() && limits.demand.template valid<NX>() && damp::finite_non_negative(tracking_time);
    if constexpr (!is_unset<Fade>) {
        law.fade_time = static_cast<T>(handover.fade_time);
        usable = usable && damp::finite_positive(handover.fade_time) && damp::finite_positive(law.fade_time); // and still > 0 in the plant's scalar
    } else {
        static_cast<void>(handover);
    }
    if (!usable) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    law.limits.input = limits.input;
    law.limits.input_rate = limits.input_rate;
    law.limits.integral = limits.integral;
    law.limits.demand = limits.demand;
    if constexpr (NI > 0) {
        law.tracking_time = tracking_time;
        if (const auto maps = integrator_maps<NI>(law.K)) {
            law.integral.unwind = maps->unwind; // conditional integration and back-calculation both move ξ through it
            law.integral.unseen = maps->unseen; // conditional integration's directions of ξ no input sees: 0 at full column rank
        } else {
            return refused<Result>(DesignStatus::not_converged); // no SVD of the gain
        }
    }
    return law;
}

/**
 * @brief The state-feedback design: the law (the LQ gain of @p w, placed at @p gain's poles or
 *        given as `gain`: LQGain, PlacedPoles or a Gain) with the integrators @p integ (NI > 0) and its @p limits
 *        (with_limits), then the filter of @p filter (a KalmanNoise, the PlacedPoles of
 *        ObserverPoles, an ObserverGain's GivenGain, or Unset for none) and the target its options ask for: under the
 *        disturbance model @p offset_free, else on the outputs @p track lists (TrackedOutputs),
 *        under the measured disturbance @p measured (NM = 0: none); on the plant in its own domain
 *        (@p D plant) or sampled at @p Ts, with the delay states of @p delay, and the filter's d̂
 *        within @p disturbance_limits (a DisturbanceLimits; Unset for none), about the operating
 *        point @p point (point_of's: an OperatingPoint, or NoPoint). Absent stands for a
 *        disturbance model and a track left out. The result's type is worked out first and filled once.
 *
 * The point does not move the gain, the filter or the target's maps, which are the deviation
 * model's: the result carries it, the filter's on its own model (with_operating_point), the
 * target's offset that makes it absolute (target_at_point, as design::detail::steady_state_target's), and
 * r's map of y there (reference_map: the held outputs, or the integrated ones on a measured state).
 * @return The result; status the first failure: the gain's, the limits', the filter's, the target's,
 *         then invalid_parameter for a point with an entry that is not finite
 */
template<
    Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NI, size_t NDU, typename Filter, typename OffsetFree, typename Track, size_t NM,
    typename Delay, typename LawGain, typename Fade, typename DisturbanceBox, typename Point>
[[nodiscard]] constexpr auto designed(
    const StateSpace<NX, NU, NY, T, NW, NV>&          sys,
    T                                                 Ts,
    const LQRCost<NX, NU, T>&                         w,
    const Integrators<NI, NY, T>&                     integ,
    const StateFeedbackLimits<NX, NU, T, NI, 0, NDU>& limits,
    const Filter&                                     filter,
    const OffsetFree&                                 offset_free,
    const Track&                                      track,
    const MeasuredDisturbance<NX, NM, T>&             measured,
    const Delay&                                      delay,
    const LawGain&                                    gain,
    const Fade&                                       handover,
    const DisturbanceBox&                             disturbance_limits,
    const Point&                                      point
) {
    constexpr bool kEstimated = !is_unset<Filter>;
    constexpr bool kHeld = DisturbanceModel<OffsetFree> || OptionOf<Track, kind::TrackedOutputs>; // r is the target's
    constexpr bool kTarget = kHeld || (NM > 0);                                                   // a measured d moves every law's target
    const auto     spec = target_spec_of(offset_free, track);
    const auto     m = sampled_model(sys, Ts, D, delay);               // the law's, the filter's and the target's model, sampled once
    const auto     Bm = measured_channel<D>(sys, Ts, measured, delay); // d on the model, none on the input's delay states
    const auto     estimator = [&] {
        if constexpr (kEstimated) {
            const auto f = with_measured_inputs(filter_design<D>(sys, Ts, filter, spec, delay, &m), Bm); // d a known input after u
            if constexpr (has_point<Point>) {
                return with_operating_point<input_delay_states<Delay>>(f, point); // its readings and inputs absolute, about the point
            } else {
                return f;
            }
        } else {
            static_cast<void>(filter);
            return NoEstimator{};
        }
    }();
    constexpr size_t NZ = kHeld ? target_outputs<damp::remove_cvref_t<decltype(spec)>, NY> : 0;
    constexpr size_t NYL = (kEstimated || NI > 0) ? NY : NX; // what the law reads: y with a filter or integrators, else x
    using Result = StateFeedbackResult<NX, NU, T, NI, NYL, damp::remove_cvref_t<decltype(estimator)>, NZ, input_delay_states<Delay>, NM, NDU, !is_unset<Fade>, point_outputs<Point>>;

    Result       out = with_limits(gain_design<Result, D>(sys, Ts, w, integ, delay, gain, m), limits, integ.tracking_time, handover);
    DesignStatus status = out.status;
    out.limits.disturbance = disturbance_limits_of<Result::ND, T>(disturbance_limits);
    if (status == DesignStatus::ok && !out.limits.disturbance.valid()) {
        return refused<Result>(DesignStatus::invalid_parameter); // not a box: an end NaN or ±Inf, or a lower end above its upper one
    }
    out.observer = estimator;
    if constexpr (kEstimated) {
        status = (status == DesignStatus::ok) ? estimator.status : status;
    }
    const auto held = [&] {
        if constexpr (NZ > 0) {
            return held_selector<NY, T>(spec); // the outputs r holds, as a map of y
        } else {
            return Matrix<0, NY, T>{};
        }
    }();
    if constexpr (kTarget) {
        const auto target = [&] {
            if constexpr (NM == 0) {
                return target_design<D>(sys, Ts, spec, delay, Matrix<NX + delay_states<Delay, NU, NY>, 0, T>{}, &m);
            } else {
                return measured_target<D>(sys, Ts, spec, integ.Ci, Bm, delay, m);
            }
        }();
        if constexpr (has_point<Point>) {
            out.target = target_at_point<input_delay_states<Delay>>(target, held, point); // absolute about the point, as design::detail::steady_state_target's
        } else {
            out.target = target;
        }
        status = (status == DesignStatus::ok) ? out.target.status : status;
    } else {
        static_cast<void>(Bm);
    }
    if constexpr (has_point<Point>) {
        out.operating_point = point;
        if constexpr (Result::kPointReference && NI > 0) {
            out.reference_map = integ.Ci; // integrators on the measured state: r − y, y the model's there
        } else if constexpr (Result::kPointReference) {
            out.reference_map = held; // the target's held outputs
        }
        status = (status == DesignStatus::ok && !point_finite(point)) ? DesignStatus::invalid_parameter : status;
    } else {
        static_cast<void>(point);
    }
    return set_status(out, status);
}

} // namespace detail
} // namespace design
} // namespace damp
