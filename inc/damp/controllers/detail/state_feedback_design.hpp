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
#include "damp/design/detail/disturbance_design.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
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
    return continuous_gain ? mat::cholesky(R).has_value() : is_psd(R); // damp::detail's, named in design::detail by riccati.hpp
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
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, size_t NM, typename Delay, size_t NS>
[[nodiscard]] constexpr held_target_t<Spec, NX, NU, NY, NW, Delay, NM, T> measured_target(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const Spec&                                                              spec,
    const damp::optional<Matrix<NX + delay_states<Delay, NU, NY>, NM, T>>&   Bm,
    const Delay&                                                             delay,
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>& model,
    const Matrix<NS, NY, T>&                                                 corrected,
    const channels_t<Spec, Delay, NX, NU, NY, T, NW>&                        channels
) {
    if (!Bm) {
        return refused<held_target_t<Spec, NX, NU, NY, NW, Delay, NM, T>>(DesignStatus::non_finite_model); // a non-finite B_d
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
template<
    Domain D, size_t NM, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NI, typename Spec, typename Delay, typename Model, typename Channels,
    typename Channel, typename Share, size_t NK>
[[nodiscard]] constexpr auto designed_target(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const Spec& spec, const Delay& delay, const Model& m, const Channels& channels, const Channel& Bm,
    const Share& share, const Integrators<NI, NY, T>& integ, bool designed, const Matrix<NU, NK, T>& K
) {
    const auto whole = [&] {
        if constexpr (NM == 0) {
            static_cast<void>(Bm);
            return target_design<D>(sys, Ts, spec, delay, Matrix<NX + delay_states<Delay, NU, NY>, 0, T>{}, &m, share.corrected, &channels);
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
    Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NI, LqShape L, typename Filter, typename OffsetFree, typename Track, size_t NM,
    typename Delay, typename LawGain, typename Fade, typename DisturbanceBox, typename Point, typename Share, typename Start>
[[nodiscard]] constexpr auto designed(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        Ts,
    const LQRCost<NX, NU, T>&                w,
    const Integrators<NI, NY, T>&            integ,
    const StateFeedbackLimits<L, T>&         limits,
    const Filter&                            filter,
    const OffsetFree&                        offset_free,
    const Track&                             track,
    const MeasuredDisturbance<NX, NM, T>&    measured,
    const Delay&                             delay,
    const LawGain&                           gain,
    const Fade&                              handover,
    const DisturbanceBox&                    disturbance_limits,
    const Point&                             point,
    const Share&                             share,
    const Start&                             start
) {
    constexpr bool kEstimated = !is_unset<Filter>;
    constexpr bool kHeld = DisturbanceModel<OffsetFree> || OptionOf<Track, kind::TrackedOutputs>; // y_ref is the target's
    constexpr bool kTarget = kHeld || (NM > 0);                                                   // a measured d moves every law's target
    const auto     spec = target_spec_of(offset_free, track);
    const auto     m = sampled_model(sys, Ts, D, delay);               // the law's, the filter's and the target's model, sampled once
    const auto     channels = model_channels(spec, sys, m, Ts, delay); // the disturbance model's on it, the filter's and the target's
    const auto     Bm = measured_channel<D>(sys, Ts, measured, delay); // d on the model, none on the input's delay states
    const auto     estimator = designed_filter<D>(sys, Ts, filter, spec, delay, m, channels, Bm, point, start);
    using Estimator = damp::remove_cvref_t<decltype(estimator)>;
    constexpr size_t  NZ = kHeld ? target_outputs<damp::remove_cvref_t<decltype(spec)>, NY> : 0;
    constexpr size_t  NYL = (kEstimated || NI > 0) ? NY : NX; // what the law reads: y with a filter or integrators, else x
    constexpr LqShape kShape{
        .nx = NX,
        .nu = NU,
        .ni = NI,
        .ny = NYL,
        .nz = NZ,
        .nid = input_delay_states<Delay>,
        .nd = estimator_traits<lq_estimator_t<Estimator, T>>::ND, // the filter's disturbance states
        .nm = NM,
        .ndu = L.ndu,
        .nyp = point_outputs<Point>,
        .nc = L.nc,
        .parts = part_if(!is_unset<Fade>, Holds::handover),
    };
    using Result = StateFeedbackResult<kShape, T, Estimator>;

    Result       out = with_limits(gain_design<Result, D>(sys, Ts, w, integ, delay, gain, m), limits, integ.tracking_time, handover, integ);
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
            return held_selector<NY, T>(spec); // the outputs y_ref holds, as a map of y
        } else {
            return Matrix<0, NY, T>{};
        }
    }();
    status = (status == DesignStatus::ok) ? share.status : status;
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

} // namespace detail
} // namespace design
} // namespace damp
