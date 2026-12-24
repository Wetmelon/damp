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
#include "damp/controllers/detail/lq_cost.hpp"
#include "damp/controllers/detail/placed_design.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/anti_windup.hpp"
#include "damp/design/detail/config.hpp"
#include "damp/design/detail/disturbance_design.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/observer.hpp" // filter_design
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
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
 * @brief The input weight @p R as the LQ gain takes it: finite, positive definite for the gain of a
 *        continuous plant (@p continuous_gain: the CARE's gain divides by R), and positive
 *        semidefinite on a discrete or sampled plant, where the gain divides by R + BᵀSB, which
 *        detail::discrete_lqr checks (a singular R solves on dare_qz). The rest of the weights are
 *        detail::solve_dare's to check (riccati_weights_valid).
 */
template<size_t NU, typename T>
[[nodiscard]] constexpr bool input_weight_valid(const Matrix<NU, NU, T>& R, bool continuous_gain) {
    if (!mat::all_of(R, [](T v) { return damp::isfinite(v); })) {
        return false;
    }
    return continuous_gain ? mat::cholesky(R).has_value() : is_psd(R); // damp::detail's, named in design::detail by riccati_design.hpp
}

/**
 * @brief The law on a measured state: the gain on [x; xi] for the cost of @p w, and the
 *        integrators @p integ (NI > 0), in the design's @p Result. A continuous plant with no Ts
 *        and no integrators gets the continuous law (CARE). @p model is the plant's model,
 *        sampled_model(sys, Ts, D), when the caller has sampled it already, else null.
 */
template<typename Result, Domain D, StateSpaceModel Sys, size_t NI>
[[nodiscard]] constexpr Result law_design(
    const Sys&                                                                        sys,
    typename Sys::scalar                                                              Ts,
    const LQRCost<Sys::states, Sys::inputs, typename Sys::scalar>&                    w,
    const Integrators<NI, Sys::outputs, typename Sys::scalar>&                        integ,
    const SampledModel<Sys::states, Sys::inputs, Sys::outputs, typename Sys::scalar>* model = nullptr
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    using T = Sys::scalar;
    const auto& Ci = integ.Ci;
    if (!input_weight_valid(w.R, (D == Domain::plant) && NI == 0 && sys.is_continuous())) {
        return refused<Result>(DesignStatus::bad_weights); // R not finite, indefinite, or singular for a continuous gain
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
            const auto c = cost_per_step(sys.A, sys.B, w.Q, w.R, Ts, w.N);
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
        // means the same on either route. The runtime integrates e = y_ref − Ci·(C·x + D·u), u the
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
        out.integral = IntegralDesign<NI, NX, NU, Sys::outputs, T>{Ci, Ci * sys.C, Ci * sys.D, h};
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
template<typename Result, StateSpaceModel Sys, size_t N, typename S, size_t NI>
[[nodiscard]] constexpr Result delayed_law_design(
    const Sys&                                                                                            sys,
    typename Sys::scalar                                                                                  Ts,
    const InputDelay<N, S>&                                                                               delay,
    const LQRCost<Sys::states, Sys::inputs, typename Sys::scalar>&                                        w,
    const Integrators<NI, Sys::outputs, typename Sys::scalar>&                                            integ,
    const SampledModel<Sys::states + (N * Sys::inputs), Sys::inputs, Sys::outputs, typename Sys::scalar>* model = nullptr
) {
    constexpr size_t NU = Sys::inputs;
    using T = Sys::scalar;
    const auto& Ci = integ.Ci;
    if (!input_weight_valid(w.R, false)) {
        return refused<Result>(DesignStatus::bad_weights); // R not finite or indefinite: the gain is sampled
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
        out.integral = IntegralDesign<NI, Sys::states + (N * NU), NU, Sys::outputs, T>{Ci, Ci * law.C, Ci * law.D, Ts};
        return with_gain(out, discrete_lqr(im.A, im.B, *cost));
    }
}

/**
 * @brief The gain of a design in its `Result`: the LQ gain of @p w (@p gain LQGain), on the plant
 *        (law_design) or on the model with the input delay states of @p delay
 *        (delayed_law_design), or the gain placed at @p gain's poles or given as @p gain on the
 *        same model (placed_or_given_law_design); with the integrators @p integ (NI > 0). @p model
 *        is the model of @p sys with @p delay, sampled_model(sys, Ts, D, delay), which holds the law's
 *        (law_model).
 */
template<typename Result, Domain D, StateSpaceModel Sys, size_t NI, typename Delay, typename LawGain>
[[nodiscard]] constexpr Result gain_design(
    const Sys&                                                     sys,
    typename Sys::scalar                                           Ts,
    const LQRCost<Sys::states, Sys::inputs, typename Sys::scalar>& w,
    const Integrators<NI, Sys::outputs, typename Sys::scalar>&     integ,
    const Delay&                                                   delay,
    const LawGain&                                                 gain,
    const sampled_model_t<Sys, Delay>&                             model
) {
    using In = damp::remove_cvref_t<decltype(input_delay_of(delay))>;
    const auto law = law_model(sys, Ts, model, delay);
    if constexpr (!damp::is_same_v<LawGain, LQGain>) {
        static_cast<void>(w); // placed at its poles or given: the weights are the LQ gain's
        return placed_or_given_law_design<Result, D, NI>(sys, Ts, gain, integ.Ci, input_delay_of(delay), &law);
    } else if constexpr (damp::is_same_v<In, NoDelay>) {
        static_cast<void>(gain);
        return law_design<Result, D>(sys, Ts, w, integ, &law); // a late reading leaves the gain the plant's: only the filter carries it
    } else {
        static_cast<void>(gain);
        return delayed_law_design<Result>(sys, Ts, input_delay_of(delay), w, integ, &law); // a delay only on the sampled form: check_delays
    }
}

/**
 * @brief The target of an LQ law with a measured disturbance, on the model of @p sys with @p delay,
 *        design::detail::steady_state_target's with the same options (held_target): under [d̂; d] holding
 *        at y_ref the outputs its disturbance model, IntegralAction or TrackedOutputs @p spec lists, else
 *        the steady state under d that holds every output at 0 (a regulator), with no map of y_ref. Either holds
 *        at most NU outputs (check_held_outputs): a regulator on a plant with more outputs than
 *        inputs does not compile under a measured d, and lists the ones it holds at y_ref = 0.
 *
 * The law is u = u_t − K·(x − x_t) about it: for a d held constant, as the MPC holds it over its
 * horizon, that is the LQ law in the deviation from the steady state under d, so no term beyond
 * the target is optimal. @p model is that model, sampled_model(sys, Ts, D, delay), and @p channels
 * the disturbance model's channels on it (model_channels).
 */
template<Domain D, StateSpaceModel Sys, typename Spec, size_t NM, typename Delay, size_t NS>
[[nodiscard]] constexpr held_target_t<Spec, Sys, Delay, NM> measured_target(
    const Sys&                                                                                                            sys,
    typename Sys::scalar                                                                                                  Ts,
    const Spec&                                                                                                           spec,
    const damp::optional<Matrix<Sys::states + delay_states<Delay, Sys::inputs, Sys::outputs>, NM, typename Sys::scalar>>& Bm,
    const Delay&                                                                                                          delay,
    const sampled_model_t<Sys, Delay>&                                                                                    model,
    const Matrix<NS, Sys::outputs, typename Sys::scalar>&                                                                 corrected,
    const channels_t<Spec, Delay, Sys>&                                                                                   channels
) {
    if (!Bm) {
        return refused<held_target_t<Spec, Sys, Delay, NM>>(DesignStatus::non_finite_model); // a non-finite B_d
    }
    return held_target<D>(sys, Ts, spec, delay, *Bm, &model, corrected, &channels);
}

/**
 * @brief What the integrators alone bring the loop to: the steady state [x; u] of @p model under the
 *        gain @p K, per unit reference of each integrated output @p Ci·y, with no feedforward
 *
 * There u = −Kₓ·x − Kᵢ·ξ and Ci·y is the reference, so with @f$ A_c = A - B K_x @f$ and
 * @f$ C_c = C_i (C - D K_x) @f$
 * @f[
 *   \begin{bmatrix} A_c - I & -B K_i \\ C_c & -C_i D K_i \end{bmatrix}
 *   \begin{bmatrix} x \\ \xi \end{bmatrix} = \begin{bmatrix} 0 \\ I \end{bmatrix}.
 * @f]
 * The gain reads no delay state of a late reading, which come after the law's states.
 *
 * @return nullopt where the loop has no such steady state (a pole at 1)
 */
template<size_t NXE, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NK, size_t NI>
[[nodiscard]] constexpr damp::optional<Matrix<NXE + NU, NI, T>> integrators_steady_state(
    const StateSpace<NXE, NU, NY, T, NW, NV>& model, const Matrix<NU, NK, T>& K, const Matrix<NI, NY, T>& Ci
) {
    constexpr size_t   NXL = NK - NI;
    Matrix<NU, NXE, T> Kx{};
    mat::block<NU, NXL>(Kx, 0, 0) = mat::block<NU, NXL>(K, 0, 0);
    const Matrix<NU, NI, T>   Ki = mat::block<NU, NI>(K, 0, NXL);
    const Matrix<NXE, NXE, T> Ac = model.A - (model.B * Kx);
    const Matrix<NI, NXE, T>  Cc = Ci * Matrix<NY, NXE, T>(model.C - (model.D * Kx));
    const Matrix<NXE, NI, T>  Bi = -(model.B * Ki);
    const Matrix<NI, NI, T>   Di = -(Ci * Matrix<NY, NI, T>(model.D * Ki));
    Matrix<NXE + NI, NI, T>   rhs{};
    mat::block<NI, NI>(rhs, NXE, 0) = Matrix<NI, NI, T>::identity();
    const auto z = mat::solve(target_system(Ac, Bi, Cc, Di), rhs);
    if (!z) {
        return damp::nullopt;
    }
    const Matrix<NXE, NI, T> x = mat::block<NXE, NI>(z.value(), 0, 0);
    const Matrix<NI, NI, T>  xi = mat::block<NI, NI>(z.value(), NXE, 0);
    Matrix<NXE + NU, NI, T>  out{};
    mat::block<NXE, NI>(out, 0, 0) = x;
    mat::block<NU, NI>(out, NXE, 0) = -((Kx * x) + (Ki * xi));
    return out;
}

/**
 * @brief @p target with the share 1 − @p weight of the integrated references' feedforward left to the
 *        integrators (SetpointWeights::b), @p integrated the entry of y_ref
 *        each integrator reads: folded into target_y_ref, so the tick runs no product for it
 *
 * With every tracked output integrated the feedforward is the weight times the whole one. With some of
 * them, the integrators can supply only what their own gain Kᵢ drives, one direction of u per
 * integrator. So what is taken off is that share of the steady state they reach alone
 * (integrators_steady_state: the gain @p K on @p model, the integrated outputs @p Ci). The integrators
 * supply it exactly, and every output settles where it does at weight 1.
 *
 * @return Refused with DesignStatus::invalid_parameter for a weight that is not finite, and with
 *         singular for a loop the integrators bring to no steady state
 */
template<size_t NXE, size_t NU, size_t ND, size_t NZ, typename T, size_t NY, size_t NW, size_t NV, size_t NK, size_t NI>
constexpr SteadyStateTargetResult<NXE, NU, ND, NZ, T> integrators_share(
    SteadyStateTargetResult<NXE, NU, ND, NZ, T> target,
    const damp::array<size_t, NI>&              integrated,
    T                                           weight,
    const StateSpace<NXE, NU, NY, T, NW, NV>&   model,
    const Matrix<NU, NK, T>&                    K,
    const Matrix<NI, NY, T>&                    Ci
) {
    using Result = SteadyStateTargetResult<NXE, NU, ND, NZ, T>;
    if (!target.success) {
        return target;
    }
    if (!damp::isfinite(weight)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    if constexpr (NI == NZ) {
        target.target_y_ref = target.target_y_ref * weight;
    } else if (weight != T{1}) {
        const auto alone = integrators_steady_state(model, K, Ci);
        if (!alone) {
            return refused<Result>(DesignStatus::singular);
        }
        for (size_t i = 0; i < NI; ++i) {
            for (size_t k = 0; k < NXE + NU; ++k) {
                target.target_y_ref(k, integrated[i]) -= (T{1} - weight) * (*alone)(k, i);
            }
        }
    }
    return target;
}

/**
 * @brief @p law with the @p limits it runs within (the command's, its move's, the integrators' and
 *        the demand limit), the integrators' @p tracking_time, the fade time of @p handover (a
 *        Handover; Unset for none), and the inputs @p pairing pairs the integrators with (none by
 *        default). A refused design ships none.
 * @return Refused with DesignStatus::invalid_parameter for a limit that is not a box (an end NaN
 *         or ±Inf, or a lower end above its upper one), a negative tracking time or a fade time
 *         that is not finite and positive; not_converged when the law has integrators and the
 *         pseudo-inverse of its gain on them, which both anti-windups move ξ through, has no SVD;
 *         bad_index_lists for a pairing with an input out of range or listed twice, or one its
 *         integrator does not move (paired_map); else @p law, a failed one as it is
 */
template<typename Result, LqShape L, typename T, typename Fade, size_t NY = 0>
[[nodiscard]] constexpr Result with_limits(
    Result law, const StateFeedbackLimits<L, T>& limits, T tracking_time, const Fade& handover, const Integrators<L.ni, NY, T>& pairing = {}
) {
    constexpr size_t NI = L.ni;
    if (!law.success) {
        return law;
    }
    bool usable = limits.valid() && damp::finite_non_negative(tracking_time);
    if constexpr (!is_unset<Fade>) {
        law.fade_time = static_cast<T>(handover.fade_time);
        usable = usable && damp::finite_positive(handover.fade_time) && damp::finite_positive(law.fade_time); // and still > 0 in the plant's scalar
    } else {
        static_cast<void>(handover);
    }
    if (!usable) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    law.limits.actuator = limits.actuator;
    law.limits.actuator_rate = limits.actuator_rate;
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
        if (pairing.paired) {
            if (const auto map = paired_map(law.K, pairing.paired_inputs)) {
                law.integral.paired = *map; // both anti-windups take each input's excess off its own integrator
            } else {
                return refused<Result>(DesignStatus::bad_index_lists); // an input out of range or twice, or one its integrator does not move
            }
        }
    }
    return law;
}

/**
 * @brief designed()'s filter: @p filter's design on the sampled model @p m and the disturbance
 *        model's @p channels on it, the measured disturbance's channel @p Bm a known input after u,
 *        about @p point where the design takes one, starting at @p start (NoEstimator where @p filter
 *        is Unset: a measured state).
 */
template<Domain D, typename Sys, typename T, typename Filter, typename Spec, typename Delay, typename Model, typename Channels, typename Channel, typename Point, typename Start>
[[nodiscard]] constexpr auto designed_filter(
    const Sys& sys, T Ts, const Filter& filter, const Spec& spec, const Delay& delay, const Model& m, const Channels& channels, const Channel& Bm, const Point& point,
    const Start& start
) {
    if constexpr (!is_unset<Filter>) {
        const auto f = with_measured_inputs(filter_design<D>(sys, Ts, filter, spec, delay, &m, &channels), Bm); // d a known input after u
        if constexpr (has_point<Point>) {
            return with_start(with_operating_point<input_delay_states<Delay>>(f, point), start); // its readings and inputs absolute, about the point
        } else {
            return with_start(f, start);
        }
    } else {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(filter);
        static_cast<void>(spec);
        static_cast<void>(delay);
        static_cast<void>(m);
        static_cast<void>(channels);
        static_cast<void>(Bm);
        static_cast<void>(point);
        static_cast<void>(start);
        return NoEstimator{};
    }
}

/**
 * @brief designed()'s target, about no point: the steady state for @p spec's held outputs on the
 *        sampled model @p m, under the disturbance model's @p channels on it and the measured
 *        disturbance's channel @p Bm (NM > 0), its integrated entries @p share.integrated taken over
 *        by the integrators (integrators_share) where the law @p K designed (@p designed).
 */
template<Domain D, size_t NM, StateSpaceModel Sys, size_t NI, typename Spec, typename Delay, typename Model, typename Channels, typename Channel, typename Share, size_t NK>
[[nodiscard]] constexpr auto designed_target(
    const Sys& sys, typename Sys::scalar Ts, const Spec& spec, const Delay& delay, const Model& m, const Channels& channels, const Channel& Bm,
    const Share& share, const Integrators<NI, Sys::outputs, typename Sys::scalar>& integ, bool designed, const Matrix<Sys::inputs, NK, typename Sys::scalar>& K
) {
    using T = Sys::scalar;
    const auto whole = [&] {
        if constexpr (NM == 0) {
            static_cast<void>(Bm);
            return target_design<D>(sys, Ts, spec, delay, Matrix<Sys::states + delay_states<Delay, Sys::inputs, Sys::outputs>, 0, T>{}, &m, share.corrected, &channels);
        } else {
            return measured_target<D>(sys, Ts, spec, Bm, delay, m, share.corrected, channels);
        }
    }();
    if constexpr (NI > 0) {
        return designed ? integrators_share(whole, share.integrated, integ.reference_weight, m.law, K, integ.Ci) : whole;
    } else {
        static_cast<void>(integ);
        static_cast<void>(designed);
        static_cast<void>(K);
        return whole;
    }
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
 *        disturbance model and a track left out, and @p share says which tracked outputs the
 *        integrators and d̂ act on (offset_free_share). The result's type is worked out first and filled once.
 *
 * The point does not move the gain, the filter or the target's maps, which are the deviation
 * model's: the result carries it, the filter's on its own model (with_operating_point), the
 * target's offset that makes it absolute (target_at_point, as design::detail::steady_state_target's), and
 * y_ref's map of y there (reference_map: the held outputs, or the integrated ones on a measured state).
 * @return The result; status the first failure: the gain's, the limits', the filter's, the target's,
 *         then invalid_parameter for a point with an entry that is not finite
 */
template<
    Domain D, StateSpaceModel Sys, size_t NI, LqShape L, typename Filter, typename OffsetFree, typename Track, size_t NM, typename Delay,
    typename LawGain, typename Fade, typename DisturbanceBox, typename Point, typename Share, typename Start>
[[nodiscard]] constexpr auto designed(
    const Sys&                                                        sys,
    typename Sys::scalar                                              Ts,
    const LQRCost<Sys::states, Sys::inputs, typename Sys::scalar>&    w,
    const Integrators<NI, Sys::outputs, typename Sys::scalar>&        integ,
    const StateFeedbackLimits<L, typename Sys::scalar>&               limits,
    const Filter&                                                     filter,
    const OffsetFree&                                                 offset_free,
    const Track&                                                      track,
    const MeasuredDisturbance<Sys::states, NM, typename Sys::scalar>& measured,
    const Delay&                                                      delay,
    const LawGain&                                                    gain,
    const Fade&                                                       handover,
    const DisturbanceBox&                                             disturbance_limits,
    const Point&                                                      point,
    const Share&                                                      share,
    const Start&                                                      start
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    constexpr bool kEstimated = !is_unset<Filter>;
    constexpr bool kHeld = DisturbanceModel<OffsetFree> || OptionOf<Track, kind::TrackedOutputs>; // y_ref is the target's
    constexpr bool kTarget = kHeld || (NM > 0);                                                   // a measured d moves every law's target
    const auto     spec = target_spec_of(offset_free, track);
    const auto     m = sampled_model(sys, Ts, D, delay);                  // the law's, the filter's and the target's model, sampled once
    const auto     channels = model_channels<D>(spec, sys, m, Ts, delay); // the disturbance model's on it, the filter's and the target's
    const auto     Bm = measured_channel<D>(sys, Ts, measured, delay);    // d on the model, none on the input's delay states
    const auto     estimator = designed_filter<D>(sys, Ts, filter, spec, delay, m, channels, Bm, point, start);
    using Estimator = damp::remove_cvref_t<decltype(estimator)>;
    constexpr size_t  NZ = kHeld ? target_outputs<damp::remove_cvref_t<decltype(spec)>, NY> : 0;
    constexpr size_t  NYL = (kEstimated || NI > 0) ? NY : NX; // what the law reads: y with a filter or integrators, else x
    constexpr LqShape kShape{
        .nx = NX,
        .nu = Sys::inputs,
        .ni = NI,
        .ny = NYL,
        .nz = NZ,
        .nid = input_delay_states<Delay>,
        .nd = estimator_traits<lq_estimator_t<Estimator, T>>::ND, // the filter's disturbance states
        .nm = NM,
        .ndu = L.ndu,
        .nyp = point_outputs<Point>,
        .parts = part_if(!is_unset<Fade>, Holds::handover),
    };
    using Result = StateFeedbackResult<kShape, T, Estimator>;

    Result       out = with_limits(gain_design<Result, D>(sys, Ts, w, integ, delay, gain, m), limits, integ.tracking_time, handover, integ);
    DesignStatus status = out.status;
    out.limits.disturbance = disturbance_limits_of<Result::ND, T>(disturbance_limits);
    if (status == DesignStatus::ok && !out.limits.disturbance.valid()) {
        return refused<Result>(DesignStatus::invalid_parameter); // not a box: an end NaN or ±Inf, or a lower end above its upper one
    }
    out.estimator = estimator;
    if constexpr (kEstimated) {
        status = (status == DesignStatus::ok) ? estimator.status : status;
    }
    const auto held = [&] {
        if constexpr (NZ > 0) {
            return held_selector<NY, T>(spec); // the outputs y_ref holds, as a map of y
        } else {
            return Matrix<0, NY, T>{};
        }
    }();
    status = (status == DesignStatus::ok) ? share.status : status;
    if constexpr (Result::kReferences > 0) {
        out.tracked_map = tracked_map_of<kEstimated ? LawFilter::held : LawFilter::none>(held, sys);
    }
    if constexpr (Result::kSelected) {
        out.integrated_entries = share.integrated;
    }
    if constexpr (kTarget) {
        const auto target = designed_target<D, NM>(sys, Ts, spec, delay, m, channels, Bm, share, integ, out.success, out.K);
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
        if constexpr (Result::kPointReference) {
            out.reference_map = held; // the target's held outputs, which the integrators integrate, all or some (integrated_entries)
        }
        status = (status == DesignStatus::ok && !point_finite(point)) ? DesignStatus::invalid_parameter : status;
    } else {
        static_cast<void>(point);
    }
    return set_status(out, status);
}

/**
 * @brief @p action on the outputs @p track lists (a TrackedOutputs, or Absent): itself where it
 *        lists its own or @p track none
 */
template<typename TQ, size_t NL, typename TE, size_t NP, typename Track>
[[nodiscard]] constexpr auto integrating(const ::damp::design::IntegralAction<TQ, NL, TE, NP>& action, const Track& track) {
    constexpr size_t NZ = outputs_listed<Track>;
    if constexpr (NL == 0 && NZ > 0) {
        ::damp::design::IntegralAction<TQ, NZ, TE, NP> out{};
        out.Q = action.Q;
        out.integral_max = action.integral_max;
        for (size_t i = 0; i < NZ; ++i) {
            out.outputs[i] = track.outputs[i];
        }
        if constexpr (NP > 0) {
            for (size_t i = 0; i < NP; ++i) {
                out.paired_inputs[i] = action.paired_inputs[i];
            }
        }
        return out;
    } else {
        static_cast<void>(track);
        return action;
    }
}

/** @brief The options of @p Opts on integrators, IntegralLimits, AntiWindup, and SetpointWeights, have an IntegralAction beside them to act on, or there are none. */
template<typename... Opts>
inline constexpr bool integral_options_apply = option_count<kind::IntegralAction, Opts...> > 0
                                            || (option_count<kind::IntegralLimits, Opts...> + option_count<kind::AntiWindup, Opts...> + option_count<kind::SetpointWeights, Opts...>) == 0;

/**
 * @brief The compile-time check of the counts of an IntegralAction among @p Opts on a plant of @p NY
 *        outputs: a .Q, square, one integrator per output it lists, or per tracked one where it
 *        lists none
 * @return They fit, or there is no IntegralAction and no option on its integrators (integral_options_apply)
 */
template<size_t NY, typename... Opts>
consteval bool check_integrated() {
    using Action = option_t<kind::IntegralAction, Absent, Opts...>;
    if constexpr (damp::is_same_v<Action, Absent>) {
        static_assert(
            integral_options_apply<Opts...>,
            "IntegralLimits, AntiWindup, and SetpointWeights act on a law's integrators, and an LQ law has none without an IntegralAction: "
            "give IntegralAction{.Q = ...} beside them. An ActuatorLimits bounds the whole command."
        );
        return integral_options_apply<Opts...>;
    } else {
        constexpr size_t NI = Action::NI;
        constexpr size_t NL = Action::listed;
        constexpr size_t NP = Action::paired;
        constexpr size_t NT = outputs_listed<option_t<kind::TrackedOutputs, Absent, Opts...>>; // the outputs a TrackedOutputs beside it lists
        using Weight = damp::remove_cvref_t<decltype(Action{}.Q)>;
        using Tolerance = damp::remove_cvref_t<decltype(Action{}.integral_max)>;
        constexpr bool one = is_unset<Weight> || is_unset<Tolerance>;
        constexpr bool square = NI == 0 || !one || (is_unset<Weight> ? IntegralTolerance<Tolerance, NI> : SquareWeight<Weight, NI>);
        constexpr bool counted = NI == 0 || !square || NI <= NY;
        constexpr bool sized = NI == 0 || !square || !counted;
        constexpr bool listed = sized || NL == 0 || NL == NI;
        constexpr bool paired = sized || NP == 0 || NP == NI;
        constexpr bool tracked = sized || NL > 0 || NT == 0 || NI == NT;
        constexpr bool every = sized || NL > 0 || NT > 0 || NI == NY;
        static_assert(one, "IntegralAction weighs its integrators by .Q or by .integral_max, Bryson's rule: give one, not both.");
        static_assert(
            NI > 0 || !one,
            "IntegralAction::Q is the cost on the integrators: IntegralAction{.Q = ...}, a scalar for one, an NI x NI Matrix for more, "
            "or IntegralAction{.integral_max = ...}, the largest acceptable integral of each error, a scalar for one, a ColVec for more. "
            "Given one inside a template? There clang deduces nothing from a .Q set to a literal or a constant (llvm/llvm-project#114870): "
            "declare the option outside the template and pass it in, or name the type, IntegralAction<double>{.Q = ...} or IntegralAction<design::Unset, 0, double>{.integral_max = ...}."
        );
        static_assert(
            square,
            "IntegralAction::Q is NI x NI, one integrator per integrated output: a Matrix, or a scalar for one. "
            "IntegralAction::integral_max has one floating-point entry per integrator: a ColVec, or a scalar for one."
        );
        static_assert(counted, "IntegralAction::Q has one integrator per integrated output: at most one per measured output.");
        static_assert(listed, "IntegralAction::outputs lists one output per integrator: as many as Q's NI.");
        static_assert(paired, "IntegralAction::paired_inputs lists one input per integrator: as many as Q's NI.");
        static_assert(
            tracked,
            "An IntegralAction that lists no outputs integrates every output of the TrackedOutputs beside it, an integrator each, so its Q is NZ x NZ for the NZ listed there. "
            "To integrate fewer, list them, one per integrator: IntegralAction{.Q = ..., .outputs = {i, ...}}."
        );
        static_assert(
            every,
            "An IntegralAction that lists no outputs integrates every one, an integrator each, so its Q is NY x NY. "
            "To integrate fewer, list them, one per integrator: IntegralAction{.Q = ..., .outputs = {i, ...}}."
        );
        return one && NI > 0 && square && counted && listed && paired && tracked && every;
    }
}

/**
 * @brief The integrators of an IntegralAction as the design reads them, on a plant of NY outputs in
 *        its scalar `T`: Ci of the outputs it lists (every one, in order, when it lists none), its
 *        cost, tracking time, and the inputs it pairs them with; nullopt for an output out of range
 *        or listed twice. Its counts are check_integrated's.
 */
template<size_t NY, typename T, typename TQ, size_t NL, typename TE, size_t NP>
[[nodiscard]] constexpr auto integrators_of(const ::damp::design::IntegralAction<TQ, NL, TE, NP>& action) {
    constexpr size_t        NI = ::damp::design::IntegralAction<TQ, NL, TE, NP>::NI;
    damp::array<size_t, NI> outputs{};
    for (size_t i = 0; i < NI; ++i) {
        if constexpr (NL == 0) {
            outputs[i] = i; // left out: every output, in order
        } else {
            outputs[i] = action.outputs[i];
        }
    }
    const auto Ci = output_selector<NI, NY, T>(outputs);
    if (!Ci) {
        return damp::optional<Integrators<NI, NY, T>>{};
    }
    Integrators<NI, NY, T> integ{
        .Ci = *Ci,
        .Q = integral_weight<NI, T>(action.Q, action.integral_max),
    };
    if constexpr (NP > 0) {
        for (size_t i = 0; i < NI; ++i) {
            integ.paired_inputs[i] = action.paired_inputs[i];
        }
        integ.paired = true;
    }
    return damp::optional<Integrators<NI, NY, T>>{integ};
}

/**
 * @brief The options of a state-feedback design: a filter spec (a KalmanNoise, ObserverPoles, or an
 *        ObserverGain, one at most) makes it estimate the state, and y_ref, the tracked outputs' (TrackedOutputs), held in
 *        feedforward, with what it leaves taken out by integrators (IntegralAction), by an
 *        estimated d (a disturbance model), or by each on its own share of the tracked outputs. A spec among them is the spec given twice, refused with their own message.
 */
using state_feedback_options = option_set<
    kind::InputDelay,
    kind::OutputDelay,
    kind::IntegralAction,
    kind::IntegralLimits,
    kind::AntiWindup,
    kind::SetpointWeights,
    kind::Disturbance,
    kind::TrackedOutputs,
    kind::MeasuredDisturbance,
    one_of<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>,
    kind::ActuatorLimits,
    kind::ActuatorRateLimits,
    kind::DisturbanceLimits,
    kind::StateLimits,
    kind::Handover,
    kind::OperatingPoint,
    kind::InitialEstimate,
    kind::Require>;

/** @brief The integrators of a state-feedback design's options: an IntegralAction's NI, else none. */
template<typename... Opts>
consteval size_t integrator_count() {
    using Action = option_t<kind::IntegralAction, Unset, Opts...>;
    if constexpr (is_unset<Action>) {
        return 0;
    } else {
        return Action::NI;
    }
}

/** @brief The gain a design's spec asks for, @p kPoles the poles a placed one lists: the LQ gain of LQRCost. */
template<typename T, size_t kPoles>
[[nodiscard]] constexpr LQGain gain_spec_of(const LQGain& lq) {
    return lq;
}

/** @brief Poles: the gain placed there, in the plant's scalar. */
template<typename T, size_t kPoles, typename U>
[[nodiscard]] constexpr PlacedPoles<kPoles, T> gain_spec_of(const Poles<kPoles, U>& poles) {
    return {pole_list<T>(poles.poles)};
}

/** @brief JordanPoles: the gain placed there in that structure. */
template<typename T, size_t kPoles, size_t NB, typename U>
[[nodiscard]] constexpr PlacedPoles<kPoles, T> gain_spec_of(const JordanPoles<NB, U>& spec) {
    return placed_blocks<kPoles, T>(spec);
}

/** @brief Gain: the law's gain given, in the plant's scalar. */
template<typename T, size_t kPoles, size_t NU, size_t NK, typename U>
[[nodiscard]] constexpr Gain<NU, NK, T> gain_spec_of(const Gain<NU, NK, U>& given) {
    return {damp::as<T>(given.K)};
}

/**
 * @brief state_feedback_design_of once the options pass their checks: the options read by kind
 *        and the design on them (designed), its gain the LQ one, placed or given (@p gain), about
 *        the operating point @p point (an OperatingPoint, or NoPoint).
 */
template<Domain D, StateSpaceModel Sys, typename LawGain, typename Point, typename... Opts>
[[nodiscard]] constexpr auto state_feedback_counted(
    const Sys&                                                     sys,
    typename Sys::scalar                                           Ts,
    const LQRCost<Sys::states, Sys::inputs, typename Sys::scalar>& cost,
    const LawGain&                                                 gain,
    const Point&                                                   point,
    const Opts&... opts
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    constexpr bool   kFilter = (FilterSpec<Opts> || ...);
    constexpr size_t NI = integrator_count<Opts...>();
    constexpr size_t NDU = rate_limited_inputs<NU, Opts...>;
    const auto       filter = [&] {
        if constexpr (kFilter) {
            return filter_spec_of<Sys>(opts...);
        } else {
            return Unset{};
        }
    }();
    const auto offset_free = option<kind::Disturbance>(detail::Absent{}, opts...);
    const auto track = option<kind::TrackedOutputs>(detail::Absent{}, opts...);
    const auto measured = measured_of<NX, T>(opts...);
    const auto delay = delays_of(opts...);
    const auto handover = option<kind::Handover>(Unset{}, opts...);
    const auto disturbance_limits = option<kind::DisturbanceLimits>(Unset{}, opts...); // the filter's d̂, sized by its disturbance model
    const auto start = option<kind::InitialEstimate>(Unset{}, opts...);                // the filter's x̂₀
    static_assert(
        kFilter || option_count<kind::InitialEstimate, Opts...> == 0,
        "InitialEstimate starts the law's filter, which a filter spec (KalmanNoise, ObserverPoles or ObserverGain) gives: a law on the measured state estimates nothing."
    );
    detail::StateFeedbackLimits<LqShape{.nx = NX, .nu = NU, .ni = NI, .ndu = NDU}, T> limits{
        .actuator = actuator_limits_of<NU, T>(opts...),
        .demand = demand_terms_of<NX + NI, T>(opts...), // its outer terms may be the integrators
    };
    if constexpr (NDU > 0) {
        limits.actuator_rate = actuator_rate_limits_of<NU, T>(opts...);
    }
    const auto design = [&](const Integrators<NI, NY, T>& integ, const auto& tracked) {
        const auto share = offset_free_share<NY, T>(target_spec_of(offset_free, tracked), option<kind::IntegralAction>(detail::Absent{}, opts...), offset_free);
        if constexpr (kFilter) {
            return designed<D>(noise_model(sys), Ts, cost, integ, limits, filter, offset_free, tracked, measured, delay, gain, handover, disturbance_limits, point, share, start);
        } else {
            return designed<D>(sys, Ts, cost, integ, limits, filter, offset_free, tracked, measured, delay, gain, handover, disturbance_limits, point, share, start);
        }
    };
    if constexpr (option_count<kind::IntegralAction, Opts...> > 0) {
        const auto action = integrating(the<kind::IntegralAction>(opts...), track);
        limits.integral = integral_limits_of<NU, T>(opts...);
        auto integ = integrators_of<NY, T>(action);
        bool weighted = true; // a derivative's weight is a PID's: an LQ law has no derivative of y_ref to weight
        if (integ) {
            integ->tracking_time = tracking_time_of<T>(opts...);
            if constexpr (option_count<kind::SetpointWeights, Opts...> > 0) {
                const auto w = the<kind::SetpointWeights>(opts...);
                integ->reference_weight = static_cast<T>(w.b);
                weighted = damp::isfinite(w.c) && w.c == decltype(w.c){1};
            }
        }
        auto out = design(integ ? *integ : Integrators<NI, NY, T>{}, tracked_of(opts...));
        if (!integ) {
            out = refused<decltype(out)>(DesignStatus::bad_index_lists); // an integrated output out of range or listed twice
        } else if (!weighted) {
            out = refused<decltype(out)>(DesignStatus::invalid_parameter);
        }
        return out;
    } else {
        return design(Integrators<0, NY, T>{}, track);
    }
}

/**
 * @brief design::state_feedback in the plant's own domain (@p D plant) or at `Ts`: the LQ
 *        gain of @p lq (@p spec LQGain), placed at Poles or given as a Gain, on the
 *        measured state, or on a filter's estimate with a KalmanNoise, ObserverPoles, or an
 *        ObserverGain among @p opts, about the point @p plant carries or an OperatingPoint among
 *        @p opts gives (plant_of, point_of).
 */
template<Domain D, PlantModel P, typename Spec, typename... Opts>
[[nodiscard]] constexpr auto state_feedback_design_of(
    const P&                                                            plant,
    plant_scalar_t<P>                                                   Ts,
    const LQRCost<plant_states<P>, plant_inputs<P>, plant_scalar_t<P>>& lq,
    const Spec&                                                         spec,
    const Opts&... opts
) {
    using Sys = plant_t<P>;
    using T = Sys::scalar;
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    const auto&      sys = plant_of(plant);
    check_held_outputs<NU, NY, integrator_count<Opts...>(), Opts...>(); // the target's: at most NU held
    constexpr bool kSpecTwice = (GainSpec<Opts> || ...);
    static_assert(
        !kSpecTwice,
        "The spec given twice: LQRCost{...}, BrysonWeights{...}, Poles{...} or Gain{.K = ...} is the one argument after the plant (and Ts), "
        "state_feedback(plant, [Ts,] spec, opts...), never an option."
    );
    if constexpr (!kSpecTwice) {
        state_feedback_options::check<Opts...>(); // the rest, once the spec is refused with its own message: one filter
    }
    constexpr bool   kFilter = (FilterSpec<Opts> || ...);
    constexpr bool   kApart = state_feedback_options::apart<Opts...>;        // one filter: the option set's check says which two
    constexpr bool   kKalman = option_count<kind::KalmanNoise, Opts...> > 0; // a Kalman filter reads a disturbance model's walk
    constexpr bool   kModelFits = check_delays<D, Opts...>() && check_filtered<kFilter ? LawFilter::held : LawFilter::none, Opts...>()
                               && check_disturbance<Sys, kKalman ? Walk::read : Walk::unread, Opts...>() && check_point<P, Opts...>()
                               && check_integrated<NY, Opts...>();
    constexpr bool   kOptionsFit = kModelFits && kApart;
    constexpr size_t NI = integrator_count<Opts...>();
    using FilterOption = option_t<kind::ObserverGain, option_t<kind::ObserverPoles, Unset, Opts...>, Opts...>;
    constexpr bool kGainCount = gain_spec_sized<Spec, NX, NU, NI, Opts...>;      // Poles' count, a Gain's size
    constexpr bool kFilterCount = filter_spec_sized<FilterOption, Sys, Opts...>; // ObserverPoles' count, an ObserverGain's size
    if constexpr (!kGainCount || !kFilterCount || !kOptionsFit) {
        if constexpr (!kModelFits) {
            // the model's message says why; a size is checked on a model that fits, one error per misuse
        } else if constexpr (!kGainCount) {
            static_cast<void>(check_gain_spec_size<Spec, NX, NU, NI, Opts...>());
        } else if constexpr (!kFilterCount) {
            static_cast<void>(check_filter_spec_size<FilterOption, Sys, Opts...>());
        }
        static_cast<void>(spec);
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(lq);
        (static_cast<void>(opts), ...);
        return StateFeedbackResult<LqShape{.nx = NX, .nu = NU}, T>{}; // the message says which: nothing further
    } else {
        auto out = state_feedback_counted<D>(sys, Ts, lq, gain_spec_of<T, NX + NI>(spec), point_of(plant, opts...), opts...);
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            out = refused<decltype(out)>(model); // a linearization that failed: refused as any failed design
        }
        return out;
    }
}

/** @brief The kinds design::state_feedback's spec takes: LQRCost, BrysonWeights, Poles, or Gain, by its type. */
using state_feedback_spec = spec_set<kind::GainSpec, kind::BrysonWeights>;

/**
 * @brief BrysonWeights @p Weights sized to the plant: a tolerance per state (or per output) and per input,
 *        and none on the moves, which an LQ gain's cost does not weigh. A compile error otherwise, the
 *        sizes its template arguments.
 */
template<typename Weights, size_t kStates, size_t kInputs, size_t kOutputs, size_t kStatesGiven, size_t kInputsGiven, size_t kOutputsGiven>
consteval bool bryson_size() {
    if constexpr (!bryson_spelled<Weights>()) {
        return false; // the message says why
    } else {
        constexpr bool moves = bryson_weighs_moves<Weights>;
        constexpr bool states = kOutputsGiven > 0 || kStatesGiven == kStates;
        constexpr bool outputs = kOutputsGiven == 0 || kOutputsGiven == kOutputs;
        constexpr bool inputs = kInputsGiven == 0 || kInputsGiven == kInputs;
        static_assert(
            !moves,
            "BrysonWeights::du_max weighs the moves of the command, which design::mpc's cost does and an LQ gain's does not: "
            "leave it out here. An ActuatorRateLimits bounds how fast the command moves."
        );
        static_assert(states, "BrysonWeights::x_max lists one tolerance per state of the plant (the comparison: the plant's states == the entries given).");
        static_assert(outputs, "BrysonWeights::y_max lists one tolerance per output of the plant (the comparison: the plant's outputs == the entries given).");
        static_assert(inputs, "BrysonWeights::u_max lists one tolerance per input of the plant (the comparison: the plant's inputs == the entries given).");
        return !moves && states && outputs && inputs;
    }
}

/**
 * @brief design::state_feedback's two forms, once the spec in its slot is read: an LQRCost sized
 *        to the plant, in its scalar, for the LQ gain; Poles or a Gain for one placed or given.
 *        Anything else there, bare braces included, does not compile (state_feedback_spec). @p sys
 *        is a StateSpace or a linearization that carries its point (PlantModel).
 */
template<Domain D, PlantModel P, typename Spec, typename... Opts>
[[nodiscard]] constexpr auto state_feedback_spec_of(const P& sys, plant_scalar_t<P> Ts, const Spec& spec, const Opts&... opts) {
    using T = plant_scalar_t<P>;
    constexpr size_t NX = plant_states<P>;
    constexpr size_t NU = plant_inputs<P>;
    if constexpr (!state_feedback_spec::check<Spec>()) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(spec);
        (static_cast<void>(opts), ...);
        return StateFeedbackResult<LqShape{.nx = NX, .nu = NU}, T>{}; // the message says why: nothing further
    } else if constexpr (is_lq_cost<Spec>) {
        if constexpr (!lq_cost_size<NX, NU, Spec::states, Spec::inputs>()) {
            static_cast<void>(sys);
            static_cast<void>(Ts);
            (static_cast<void>(opts), ...);
            return StateFeedbackResult<LqShape{.nx = NX, .nu = NU}, T>{}; // the message says why: nothing further
        } else {
            return state_feedback_design_of<D>(sys, Ts, damp::as<T>(spec), LQGain{}, opts...);
        }
    } else if constexpr (is_bryson<Spec>) {
        if constexpr (!bryson_size<Spec, NX, NU, plant_outputs<P>, Spec::states, Spec::inputs, Spec::outputs>()) {
            static_cast<void>(sys);
            static_cast<void>(Ts);
            (static_cast<void>(opts), ...);
            return StateFeedbackResult<LqShape{.nx = NX, .nu = NU}, T>{}; // the message says why: nothing further
        } else {
            const auto& plant = plant_of(sys);
            const auto  lq = bryson_cost<NX, NU>(spec, plant.C, plant.D);
            auto        out = state_feedback_design_of<D>(sys, Ts, lq.cost, LQGain{}, opts...);
            if (!lq.valid) {
                out = refused<decltype(out)>(DesignStatus::bad_weights); // a tolerance NaN, −∞, or not positive
            }
            return out;
        }
    } else {
        return state_feedback_design_of<D>(sys, Ts, LQRCost<NX, NU, T>{}, spec, opts...);
    }
}

} // namespace detail
} // namespace design
} // namespace damp
