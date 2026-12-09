// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file state_feedback_types.hpp
 * @brief The types of an LQ design: what it is given (LQRWeights, Gain, IntegralAction;
 *        InputLimits and InputRateLimits in design/input_limits.hpp, Poles in design/poles.hpp, ObserverPoles and ObserverGain in estimation/observer.hpp)
 *        and what it hands its runtime
 *        (StateFeedbackResult, NoEstimator; the limits it takes at run time, StateFeedbackLimits, in
 *        design/input_limits.hpp)
 *
 * The design is design::state_feedback (state_feedback.hpp); the runtime is StateFeedback
 * (state_feedback_runtime.hpp), which LQR, LQI, LQG, LQGI and OFLQG (lqr.hpp, lqi.hpp, lqg.hpp,
 * lqgi.hpp, oflqg.hpp) alias, over detail/state_feedback_core.hpp.
 */

#include "damp/backend.hpp"
#include "damp/controllers/law.hpp"
#include "damp/design/detail/config.hpp"
#include "damp/design/input_limits.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/poles.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/design/steady_state_target.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/observer.hpp" // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

/**
 * @brief The estimator of a law that measures its state: none, an empty type, so a
 *        `[[no_unique_address]]` member of it takes no storage.
 */
struct NoEstimator {
    /** @brief The estimator in another scalar: still none. */
    template<typename U>
    using as_t = NoEstimator;

    /** @brief Any scalar: still nothing. */
    template<typename U>
    [[nodiscard]] constexpr NoEstimator as() const {
        return {};
    }
};

namespace detail {

/** @brief What an estimator type carries: none (NoEstimator). */
template<typename E>
struct estimator_traits {
    static constexpr bool   present = false; ///< A filter runs
    static constexpr size_t NXE = 0;         ///< Filter states before the disturbance
    static constexpr size_t ND = 0;          ///< Disturbance states
    static constexpr size_t NUK = 0;         ///< Inputs it takes: u, then a measured disturbance's
};

/** @brief A FixedGainObserver's sizes. */
template<size_t NXK, size_t NU, size_t NY, typename T, size_t ND_, typename Store>
struct estimator_traits<FixedGainObserver<NXK, NU, NY, T, ND_, Store>> {
    static constexpr bool   present = true;  ///< A filter runs
    static constexpr size_t NXE = NXK - ND_; ///< Filter states before the disturbance
    static constexpr size_t ND = ND_;        ///< Disturbance states
    static constexpr size_t NUK = NU;        ///< Inputs it takes: u, then a measured disturbance's
};

/** @brief The runtime of a design's filter half: none for a measured state. */
template<typename Filter, typename T>
struct runtime_estimator {
    using type = NoEstimator; ///< NoEstimator
};

/** @brief An ObserverResult, any kind, runs as the FixedGainObserver of its sizes (its fixed gain M), in the runtime's scalar @p T. */
template<size_t NXK, size_t NU, size_t NY, typename U, size_t NW, size_t NV, size_t ND, typename Spec, bool OP, typename T>
struct runtime_estimator<design::ObserverResult<NXK, NU, NY, U, NW, NV, ND, Spec, OP>, T> {
    using type = FixedGainObserver<NXK, NU, NY, T, ND, HeldObserver<NXK, NU, NY, T, OP>>; ///< The observer and the disturbance, about the design's point where it took one
};

/** @brief The runtime of a design's filter half (@p Filter: an ObserverResult or NoEstimator), in the scalar @p T. */
template<typename Filter, typename T>
using runtime_estimator_t = runtime_estimator<Filter, T>::type;

/** @brief The estimator @p E with its matrices as members: itself, or a FixedGainObserver on any store as the one of its sizes that holds them. */
template<typename E>
struct held_estimator {
    using type = E; ///< NoEstimator
};

/** @brief A FixedGainObserver on any store: the one of its sizes on members. */
template<size_t NXK, size_t NU, size_t NY, typename T, size_t ND, typename Store>
struct held_estimator<FixedGainObserver<NXK, NU, NY, T, ND, Store>> {
    using type = FixedGainObserver<NXK, NU, NY, T, ND, HeldObserver<NXK, NU, NY, T, Store::point>>; ///< The observer of these sizes, on members
};

/** @brief The estimator @p E on members: what a design's filter half runs as (runtime_estimator_t), whatever store @p E is on. */
template<typename E>
using held_estimator_t = held_estimator<E>::type;

/**
 * @brief (∂u/∂ξ)⁺: the pseudo-inverse of −K on the integrators, the last NI columns of @p K. A
 *        clamp's excess Δu moves ξ by its least-squares share, ∂u/∂ξ·Δξ ≈ Δu; empty when the SVD
 *        fails. design::state_feedback forms it for its result, and an LQ law's set_gains(K) for
 *        the K it takes.
 */
template<size_t NI, size_t NU, size_t NK, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NI, NU, T>> integrator_unwind(const Matrix<NU, NK, T>& K) {
    Matrix<NU, NI, T> du_dxi{};
    for (size_t i = 0; i < NU; ++i) {
        for (size_t j = 0; j < NI; ++j) {
            du_dxi(i, j) = -K(i, NK - NI + j);
        }
    }
    return mat::pseudo_inverse(du_dxi);
}

/**
 * @brief The share of a clamp's excess that back-calculation takes back per tick, min(@p h/@p tt, 1),
 *        for a tracking time @p tt > 0 at the integrators' step @p h; 0 for tt = 0 (conditional
 *        integration). Formed where the tracking time or the step is set, so the tick has no division.
 */
template<typename T>
[[nodiscard]] constexpr T tracking_share(T h, T tt) {
    return (tt > T{0}) ? damp::min(h / tt, T{1}) : T{0}; // the whole excess at most: past it, an overshoot
}

/**
 * @brief What a DemandLimit takes of K, per input: the gain k_s = K(i, s) on the state s it asks of,
 *        and 1/k_s, both 0 for an input that does not act on s and for a limit that is off
 *
 * An input acts on s when |k_s| > 4·eps·max|K(i, j)| over the limit's terms (the plant's states and
 * the integrators): a gain at rounding of its row's largest is no gain. Formed where K or the limit
 * is set (the design, set_gains, set_limits) and a constant of a `constexpr` design's Law, so the
 * tick multiplies by 1/k_s, with no division and no scan of the row. The tick's correction is
 * k_s·(clamp(demand) − demand), which the zeros of an input that does not act make 0.
 */
template<size_t NU, typename T>
struct DemandGains {
    ColVec<NU, T> k_s{};     ///< K(i, s), or 0
    ColVec<NU, T> inv_k_s{}; ///< 1/K(i, s), or 0
};

/**
 * @brief The DemandGains of @p K, NU × (NXL + NI) on the law's model (the plant, its delay states)
 *        and the integrators, for @p demand, whose N = NX + NI terms are the plant's states and the
 *        integrators
 */
template<size_t NXL, size_t NU, size_t NK, size_t N, typename T>
[[nodiscard]] constexpr DemandGains<NU, T> demand_gains(const Matrix<NU, NK, T>& K, const DemandTerms<N, T>& demand) {
    static_assert(NK >= NXL && N + NXL >= NK, "K is on the law's model and the integrators, the limit's terms on the plant's states and the integrators.");
    constexpr size_t   NX = N - (NK - NXL);
    DemandGains<NU, T> g{};
    const size_t       s = demand.state;
    if (s >= NX) {
        return g; // off
    }
    for (size_t i = 0; i < NU; ++i) {
        T row{0}; // the row's largest gain on the limit's terms
        for (size_t j = 0; j < N; ++j) {
            const size_t c = (j < NX) ? j : (NXL + (j - NX)); // the integrators sit after the delay states
            row = damp::max(row, damp::abs(K(i, c)));
        }
        const T k_s = K(i, s);
        if (damp::abs(k_s) > T{4} * eps<T>() * row) {
            g.k_s(i) = k_s;
            g.inv_k_s(i) = T{1} / k_s;
        }
    }
    return g;
}

/**
 * @brief What the reference reads at the operating point @p op: @p map·y_op, less on a law that
 *        integrates its measured state the integrated outputs' model there, Ci·C·x_op (@p Ci_x, on
 *        the law's model with each delay state at u_op) + Ci·D·u_op (@p Ci_u). The law subtracts it
 *        from r, so r is in y's units and the target or the integrators work about the point.
 *
 * design::state_feedback forms it for a `constexpr` design's Law, and the runtime where its point
 * is set (the design, set_gains(res), set_operating_point). NI = 0: a target's, map·y_op alone.
 */
template<size_t NID, size_t NR, size_t NYP, size_t NX, size_t NU, size_t NI, size_t NXL, typename T>
[[nodiscard]] constexpr ColVec<NR, T> point_reference(const Matrix<NR, NYP, T>& map, const OperatingPoint<NX, NU, NYP, T>& op, const Matrix<NI, NXL, T>& Ci_x, const Matrix<NI, NU, T>& Ci_u) {
    ColVec<NR, T> r = map * op.y;
    if constexpr (NI > 0) {
        static_assert(NI == NR && NXL == NX + (NID * NU), "The integrators' reference is theirs, on the law's model.");
        r -= (Ci_x * on_law_model<NID>(op.x, op.u)) + (Ci_u * op.u);
    } else {
        static_cast<void>(Ci_x);
        static_cast<void>(Ci_u);
    }
    return r;
}

} // namespace detail

namespace design {

/**
 * @brief The filter's traits and the integrators' unwind under the designs' own detail: a design
 *        sizes its result by the filter its law runs, and forms the unwind its law's set_gains does.
 */
namespace detail {

using ::damp::detail::estimator_traits;
using ::damp::detail::integrator_unwind;
using ::damp::detail::point_reference;
using ::damp::detail::runtime_estimator_t;

/**
 * @brief Integral action as a design reads it: integrators on r − Ci·y, Ci an NI × NY matrix, with
 *        their cost and tracking time. design::IntegralAction{…} makes one from the outputs it
 *        lists; matlab::lqi(sys, Q, R, Ci) takes any Ci. NI = 0: none.
 */
template<size_t NI, size_t NY, typename T>
struct Integrators {
    Matrix<NI, NY, T> Ci{};            ///< The integrated outputs: e = r − Ci·y
    Matrix<NI, NI, T> Q{};             ///< The cost on ξ ≈ ∫e dt (positive definite)
    T                 tracking_time{}; ///< [s] Back-calculation tracking time (0: conditional integration)
};

} // namespace detail

/**
 * @struct LQRWeights
 * @brief The cost of an LQ design (design::state_feedback): what to penalize and how much
 *
 * The weights Q, R and N, in the plant's own time domain: a cost integral on a continuous plant
 * (with a Ts argument it is discretized exactly), per step on a discrete one. Braces size it from
 * the call: `{.Q = Q, .R = R}`, a 1 × 1 weight there a bare scalar or braced (`.R = 0.5` or
 * `.R = {0.5}` for one input). Named, it takes its sizes from its fields, as inline:
 * `LQRWeights{.Q = diag(1.0, 0.1), .R = 0.5}` is LQRWeights<2, 1>, a scalar one input's weight
 * (or one state's, `.Q = 1.0`), and NU is 1 unless a field says otherwise. Q gives the scalar,
 * double for an integer. Integral action brings its own cost:
 * IntegralAction{.Q, …} among the options. The limits the law runs within are not the cost's:
 * InputLimits among the options.
 *
 * | Field | Penalizes | Size |
 * | --- | --- | --- |
 * | Q | the plant states x | NX × NX, positive semidefinite |
 * | R | the inputs u | NU × NU, positive definite |
 * | N | the cross term 2xᵀNu (default zero) | NX × NU |
 *
 * An R that is not positive definite is refused with DesignStatus::bad_weights.
 */
template<size_t NX, size_t NU = 1, typename T = double>
struct LQRWeights {
    using option_kind = kind::Weights; ///< Its kind of design option
    Matrix<NX, NX, T> Q{};             ///< On the plant states x (positive semidefinite)
    Matrix<NU, NU, T> R{};             ///< On the inputs u (positive definite)
    Matrix<NX, NU, T> N{};             ///< Cross term between x and u (default zero)
};

// Sizes from the fields, as KalmanNoise's: a Matrix gives its size, a scalar is 1 × 1, and a field
// in braces gives none (`.R = {0.5}` and `.R = {{0.5}}` are one input, the struct's NU = 1). Q gives
// the scalar, double for an integer, and R and N take it (type_identity_t). A guide reads the
// fields in order, not by name, so the guides on two matrices tell R from N by their shapes: a
// square one is R, one with Q's rows N (R left out), one with R's columns N (Q left out).

/** @brief LQRWeights{.Q = Q}: NX from Q, one input. */
template<size_t NX, typename T>
LQRWeights(Matrix<NX, NX, T>) -> LQRWeights<NX, 1, T>;
/** @brief LQRWeights{.N = N} alone, N not square: NX and NU from N. */
template<size_t NX, size_t NU, typename T>
    requires(NX != NU)
LQRWeights(Matrix<NX, NU, T>) -> LQRWeights<NX, NU, T>;
/** @brief LQRWeights{.Q = Q, .R = R}: NX from Q, NU from R. */
template<size_t NX, typename T, size_t NU = 1>
LQRWeights(Matrix<NX, NX, T>, Matrix<NU, NU, damp::type_identity_t<T>>) -> LQRWeights<NX, NU, T>;
/** @brief LQRWeights{.Q = Q, .R = r}: one input's weight, a scalar. */
template<size_t NX, typename T>
LQRWeights(Matrix<NX, NX, T>, damp::type_identity_t<T>) -> LQRWeights<NX, 1, T>;
/** @brief LQRWeights{.Q = q, .R = R}: one state's weight, a scalar. */
template<typename Q, size_t NU = 1>
    requires damp::is_arithmetic_v<Q>
LQRWeights(Q, Matrix<NU, NU, detail::literal_scalar_t<Q>>) -> LQRWeights<1, NU, detail::literal_scalar_t<Q>>;
/** @brief LQRWeights{.Q = q, .R = r}: one state, one input. */
template<typename Q>
    requires damp::is_arithmetic_v<Q>
LQRWeights(Q, detail::literal_scalar_t<Q>) -> LQRWeights<1, 1, detail::literal_scalar_t<Q>>;
/** @brief LQRWeights{.Q = Q, .N = N}, R left out: N has Q's rows and is not square. */
template<size_t NX, typename T, size_t NU>
    requires(NX != NU)
LQRWeights(Matrix<NX, NX, T>, Matrix<NX, NU, damp::type_identity_t<T>>) -> LQRWeights<NX, NU, T>;
/** @brief LQRWeights{.Q = Q, .N = {{…}}}, R left out: N's rows are Q's, its columns NU. */
template<size_t NX, typename T, size_t NU>
    requires(NX != NU)
LQRWeights(Matrix<NX, NX, T>, const damp::type_identity_t<T> (&)[NX][NU]) -> LQRWeights<NX, NU, T>;
/** @brief LQRWeights{.R = R, .N = N}, Q left out: N has R's columns and is not square. */
template<size_t NX, size_t NU, typename T>
    requires(NX != NU)
LQRWeights(Matrix<NU, NU, T>, Matrix<NX, NU, damp::type_identity_t<T>>) -> LQRWeights<NX, NU, T>;
/** @brief LQRWeights{.Q = Q, .R = R, .N = N}. */
template<size_t NX, typename T, size_t NU = 1>
LQRWeights(Matrix<NX, NX, T>, Matrix<NU, NU, damp::type_identity_t<T>>, Matrix<NX, NU, damp::type_identity_t<T>>) -> LQRWeights<NX, NU, T>;
/** @brief LQRWeights{.Q = Q, .R = r, .N = N}: one input's weight, a scalar. */
template<size_t NX, typename T>
LQRWeights(Matrix<NX, NX, T>, damp::type_identity_t<T>, damp::type_identity_t<Matrix<NX, 1, T>>) -> LQRWeights<NX, 1, T>;
/** @brief LQRWeights{.Q = q, .R = R, .N = N}: one state's weight, a scalar. */
template<typename Q, size_t NU = 1>
    requires damp::is_arithmetic_v<Q>
LQRWeights(Q, Matrix<NU, NU, detail::literal_scalar_t<Q>>, Matrix<1, NU, detail::literal_scalar_t<Q>>) -> LQRWeights<1, NU, detail::literal_scalar_t<Q>>;
/** @brief LQRWeights{.Q = q, .R = r, .N = n}: one state, one input, scalars. */
template<typename Q>
    requires damp::is_arithmetic_v<Q>
LQRWeights(Q, detail::literal_scalar_t<Q>, damp::type_identity_t<Matrix<1, 1, detail::literal_scalar_t<Q>>>) -> LQRWeights<1, 1, detail::literal_scalar_t<Q>>;

/**
 * @struct Gain
 * @brief The law's gain K, given: design::state_feedback's weights' slot, in place of LQRWeights
 *        or Poles
 *
 * `design::state_feedback(plant, Ts, Gain{.K = K}, opts…)` runs @c K as the law's gain,
 * u = −K·[x; v; ξ] about the target, and builds everything else from the plant and the options as
 * the LQ weights would: the target, the filter, the integrators and their anti-windup map (from
 * K), the limits, the delays and a disturbance model. The result and its runtime are the LQ
 * design's types, S zero.
 *
 * @c K is one row per input and one column per state of the law's model: the plant's states, then
 * the N·NU delay states of an InputDelay<N> ([v(k−1); …; v(k−N)], the commands still on their
 * way), then the integrators of an IntegralAction. Those are the columns of the LQ design's K
 * (StateFeedbackResult::state_gain(), delay_gain(), integral_gain()) and of set_gains(K). A
 * disturbance model's states and an OutputDelay's take none. Another size does not compile.
 *
 * @c K is the gain in the law's time domain: on the sampled form, state_feedback(plant, Ts, Gain,
 * …), the sampled law's gain at Ts, on the ZOH model; on a discrete plant, its gain; on a
 * continuous plant without Ts, the continuous gain (analysis, as the LQ design's CARE). The design
 * checks it as design::observer checks an ObserverGain: an entry that is not finite is refused
 * with invalid_parameter, and a closed loop A − B·K on the law's model (the delay states and the
 * integrators included) that is not Schur stable (Hurwitz for the continuous gain) with
 * not_stabilizable. Its eigenvalues are the result's closed-loop poles @c e.
 *
 * A gain tuned by hand, carried over from another tool or designed elsewhere (an H∞ or a
 * loop-shaping design) deploys this way with the runtime, the Law and the options of the others.
 * The size and the scalar are deduced from @c K: a Matrix gives its own, a scalar is 1 × 1.
 *
 * @tparam NU The inputs: the rows of K
 * @tparam NK The law's states: the columns of K
 * @tparam T  The scalar (the plant's, or converted to it)
 */
template<size_t NU, size_t NK, typename T = double>
struct Gain {
    using option_kind = kind::Weights;   ///< Its kind of design option
    static constexpr size_t inputs = NU; ///< The rows of K: the inputs
    static constexpr size_t states = NK; ///< The columns of K: the states of the law's model
    static_assert(damp::is_floating_point_v<T>, "A Gain's K is a Matrix of floating-point entries, or one floating-point number.");

    Matrix<NU, NK, T> K{}; ///< The law's gain: u = −K·[x; v; ξ]
};

/** @brief Gain{.K = K}: the size and the scalar from K. */
template<size_t NU, size_t NK, typename T>
Gain(Matrix<NU, NK, T>) -> Gain<NU, NK, T>;
/** @brief Gain{.K = k}: one input, one state. */
template<typename T>
    requires damp::is_floating_point_v<T>
Gain(T) -> Gain<1, 1, T>;

/** @brief The spec of a law's gain: LQRWeights for the LQ gain, Poles for a placed one, a Gain for one given. The weights are an argument, never an option. */
template<typename W>
concept GainSpec = OptionOf<W, kind::Weights>;

/** @brief The spec of a law's filter: a KalmanNoise for the Kalman gain, ObserverPoles for a placed one, an ObserverGain for one given. */
template<typename F>
concept FilterSpec = OptionOf<F, kind::KalmanNoise> || OptionOf<F, kind::ObserverPoles> || OptionOf<F, kind::ObserverGain>;

namespace detail {

/** @brief The gain of a design is the LQ one, from its weights. */
struct LQGain {};

/** @brief The demand limit among @p opts on the gain's terms (@p Terms, a DemandTerms), or off without one. */
template<typename Terms, typename... Opts>
[[nodiscard]] constexpr Terms demand_terms_of(const Opts&... opts) {
    if constexpr (option_count<kind::DemandLimit, Opts...> == 0) {
        return Terms{};
    } else {
        return Terms(the<kind::DemandLimit>(opts...));
    }
}

} // namespace detail

/**
 * @brief Integral action: integrators on r − y, with the cost and the limits that go with them.
 *        Among a design's trailing options it makes the law an LQI (an LQGI with a filter).
 *
 * The cost on the integrators is the action's own, so the design's LQRWeights are the same with
 * or without it: `state_feedback(plant, Ts, {.Q = Q, .R = {1.0}}, IntegralAction{.Q = 80.0})`.
 * `.Q`'s type is its value's: a floating-point scalar for one integrator, an NI × NI Matrix for
 * NI; the fields it sizes take braces.
 *
 * `.outputs` is an array, so its length is deduced from bare braces, as TrackedOutputs' is:
 * `IntegralAction{.Q = 80.0, .outputs = {1}}` integrates output 1, and NL, the count listed, is part
 * of the type. Left out (NL = 0, a specialization without the array), every output is integrated,
 * in order, one integrator each: that needs NI = NY, and a Q of another size with no list does not
 * compile, nor does a list whose length is not Q's NI.
 *
 * Inside a template, clang (18 to 23 at least) deduces nothing from a `.Q` set to a literal or a
 * constant (llvm/llvm-project#114870): `IntegralAction{.Q = 80.0}` there is `IntegralAction<>`, and
 * the design does not compile. Name the type there, `IntegralAction<double>{.Q = 80.0}` or
 * `IntegralAction<Matrix<2, 2>>{…}`, and with a list its length too,
 * `IntegralAction<double, double, 1>{.Q = 80.0, .outputs = {1}}`. The other options deduced from
 * their fields share it (docs/known_limitations.md).
 *
 * | Field | What it is | Size | Left out |
 * | --- | --- | --- | --- |
 * | Q | the cost on the discrete integral state ξ ≈ ∫(r − y) dt | NI × NI, positive definite | required |
 * | limits | limits on ξ, per integrator, a Bounds | NI | unbounded |
 * | tracking_time | the integrators' back-calculation tracking time T_t [s] | ≥ 0 | 0: conditional integration |
 * | outputs | the integrated outputs y = C·x + D·u, in that order (r follows it), last | NL = NI | every output (needs NI = NY) |
 *
 * Q is the cost on the Euler-integrated error ξ ≈ ∫e dt, not a block of a generic augmented Q.
 * LQRWeights' Q, R and N are the plant cost (Van Loan on a continuous plant); Q keeps that meaning
 * on both the continuous and discrete routes. The stacked DARE cost is block-diagonal in the two:
 * x–ξ cross terms are not a public weight. The closed loop still couples x and ξ, so raising Q
 * speeds the integral and moves the regulator poles too. A Q that is not positive definite is
 * refused with DesignStatus::bad_weights, and so are outputs out of range or listed twice.
 *
 * The law holds its integrators against the clamp of the InputLimits (and of an InputRateLimits),
 * with no back_calculate. limits is on ξ itself, in the units of ∫e dt (the error's times seconds):
 * through the gain, ξ moves input j by K(j, NX + i)·ξᵢ. The design refuses limits that are not a
 * box (an end NaN or ±Inf, or a lower end above its upper one) with DesignStatus::invalid_parameter.
 * The runtime moves them at run time with set_limits (StateFeedbackLimits::integral), and refuses
 * them as it refuses the InputLimits.
 *
 * tracking_time picks how the integrators meet a clamp, as PIDGains::tracking_time does. At 0, the default, an
 * integrator holds where integrating its error would push a clamped input further (conditional
 * integration): it stops, and keeps what it had. Above 0 it integrates as ever and is pulled toward
 * the value that would have asked for the input applied (back-calculation),
 * @f[
 *   \xi \leftarrow \xi + T_s\, e + \min\!\left(\tfrac{T_s}{T_t}, 1\right)
 *   \left(\tfrac{\partial u}{\partial \xi}\right)^{+} \left(u_{\text{applied}} - u_{\text{asked}}\right),
 * @f]
 * the pseudo-inverse spreading the excess over the integrators by least squares, the PID's ΔI on
 * one integrator. A tracking time up to Ts takes the whole excess each tick: the integrators track the clamp.
 * A longer one takes a share, never more than the whole: past that it would overshoot the
 * realizable command, and past twice it diverges.
 *
 * The two meet a clamp differently. Back-calculation recovers from a long one without the
 * overshoot of holding: on a cart-pole with its force limited, a step that overshot by 55% while
 * the integrators held settles without overshoot at a tracking time of Ts to 0.2 s. It also
 * unwinds what the integrators carry against a constant load, integrated back once the clamp lets
 * go, and it takes back each excursion of noise that reaches the clamp, from that side only: an LQI
 * at 96% of its limit with noise on its reading settles with an offset about 13 times holding's,
 * and a slow integrator gives back for seconds what a short clamp took from it. Holding keeps what
 * the integrators carry, which is why it is the default, as tracking_time = 0 is on a PID. It is a
 * member of the result, and the runtime reads it with `law.tracking_time()` and takes a new one with
 * the redesign set_gains(res) installs; one that is negative or not finite is refused, by the design
 * with DesignStatus::invalid_parameter and by set_gains with false, nothing changed. A tracking time
 * above 0 on a gain whose (∂u/∂ξ)⁺ cannot be formed (its SVD does not converge) is refused with
 * DesignStatus::not_converged.
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation and conditional
 *      integration
 * @tparam TQ The type of Q: a floating-point scalar for one integrator, a square Matrix for NI
 * @tparam T  The scalar of the limits and the tracking time
 * @tparam NL The outputs .outputs lists: NI, or 0 for none (every output, NI = NY)
 */
template<typename TQ = detail::Unset, typename T = detail::scalar_of_t<TQ>, size_t NL = 0>
struct IntegralAction {
    using option_kind = kind::IntegralAction;               ///< Its kind of design option
    static constexpr size_t NI = detail::weight_size<TQ>(); ///< Integrators
    static constexpr size_t listed = NL;                    ///< The outputs .outputs lists (0: none, every output)

    TQ                                                          Q{};             ///< On ξ ≈ ∫(r − y) dt (NI × NI, positive definite)
    damp::type_identity_t<Bounds<detail::weight_size<TQ>(), T>> limits{};        ///< Limits on ξ, per integrator, NI of them (default unbounded; sized from TQ, not NI: clang's deduction cannot read a member of the primary through the specialization)
    damp::type_identity_t<T>                                    tracking_time{}; ///< [s] Back-calculation tracking time (default 0: conditional integration)
    size_t                                                      outputs[NL]{};   ///< The integrated outputs, in order, one per integrator (an array, so bare braces give NL; last, as a CustomDisturbance's, so the other fields sit where the specialization without it has them)
};

/** @brief Integral action on every output, in order, one integrator each (NI = NY): no list. */
template<typename TQ, typename T>
struct IntegralAction<TQ, T, 0> {
    using option_kind = kind::IntegralAction;               ///< Its kind of design option
    static constexpr size_t NI = detail::weight_size<TQ>(); ///< Integrators
    static constexpr size_t listed = 0;                     ///< The outputs it lists: none, every output

    TQ                                                          Q{};             ///< On ξ ≈ ∫(r − y) dt (NI × NI, positive definite)
    damp::type_identity_t<Bounds<detail::weight_size<TQ>(), T>> limits{};        ///< Limits on ξ, per integrator, NI of them (default unbounded; sized from TQ, not NI: clang's deduction cannot read a member of the primary through the specialization)
    damp::type_identity_t<T>                                    tracking_time{}; ///< [s] Back-calculation tracking time (default 0: conditional integration)
};

/**
 * @brief Bumpless handover for a law with nothing to preload: the first command after track() is
 *        the input tracked, and the law's own takes over with the time constant fade_time. Among
 *        design::state_feedback's trailing options.
 *
 * While another source drives the plant (an operator, another law), the caller calls the law's
 * track(u, …) in place of step(…), u the input applied. An LQI or LQGI preloads its integrators so
 * that its first command is u, and an OFLQG at a steady state has learned the load into d̂; an LQR
 * or LQG has nothing to preload, and an OFLQG not at a steady state has a transient. With this
 * option the first step after a track stores the mismatch e = u − u_law and adds it to the command,
 * e decaying by exp(−Ts/fade_time) each tick. The sum is clamped into the input limits, and the
 * integrators take e as a feedforward, not as saturation. An LQI or LQGI takes it too, for what the
 * preload leaves: the least-squares remainder with fewer integrators than inputs, or a ξ held at
 * its limit. Without it the first step is the law's own command, and the law pays nothing for it:
 * no storage, no per-tick work. With it the law holds NU values, the factor and a flag, and adds e
 * to each command. design::mpc refuses it: an offset outside the QP would break its constraints,
 * and the MPC's handover is its held input, the base of its first move.
 *
 * | Field | What it is | Left out |
 * | --- | --- | --- |
 * | fade_time | [s] the time constant e decays with, finite and > 0 | required |
 *
 * A fade_time that is not finite and positive is refused with DesignStatus::invalid_parameter.
 */
struct Handover {
    using option_kind = kind::Handover; ///< Its kind of design option
    double fade_time{0};                ///< [s] The time constant the mismatch decays with: exp(−Ts/fade_time) per tick
};

/** @brief The integral action of a design: the integrated outputs, their maps of the state and the input, the per-sample step, and what back-calculation moves the integrators by. */
template<size_t NI, size_t NX, size_t NU, size_t NY, typename T = double>
struct IntegralDesign {
    Matrix<NI, NY, T> Ci{};     ///< The integrated outputs: e = r − Ci·y, y = C·x + D·u
    Matrix<NI, NX, T> Ci_x{};   ///< Ci·C: the integrated outputs as a map of the plant state (what a law that measures its state integrates)
    Matrix<NI, NU, T> Ci_u{};   ///< Ci·D: the integrated outputs' feedthrough of the input applied over the period
    T                 step{1};  ///< Per-sample integrator gain: the design's Ts (xi += Ts·e ≈ ∫e dt)
    Matrix<NI, NU, T> unwind{}; ///< (∂u/∂ξ)⁺, the pseudo-inverse of −K on the integrators: the move of ξ that back-calculation makes per unit of a clamp's excess

    /** @brief The same integral action in the scalar U. */
    template<typename U>
    [[nodiscard]] constexpr IntegralDesign<NI, NX, NU, NY, U> as() const {
        return {Ci.template as<U>(), Ci_x.template as<U>(), Ci_u.template as<U>(), static_cast<U>(step), unwind.template as<U>()};
    }
};

/**
 * @struct StateFeedbackResult
 * @brief A state-feedback design: the gain, and the parts the law's options add
 *
 * Its template arguments are the runtime's: StateFeedback deduces them from it, and so does the name of
 * its kind, LQR, LQI, LQG, LQGI or OFLQG, which refuses another kind's. The
 * gain is on the law's state [x; xi]: the plant, then the integrators (NI > 0).
 *
 * | Member | What it is | Present |
 * | --- | --- | --- |
 * | K, S, e | the gain, the Riccati solution (zero for a gain placed at Poles or given as a Gain), the closed-loop poles | always |
 * | state_gain(), delay_gain(), integral_gain() | K's columns on x, on the delay states (NID > 0) and on ξ (NI > 0) | always, and as noted |
 * | success, status, Ts | ok or why not; the law's sample time | always |
 * | limits | the limits the law starts with, its limits(): input (InputLimits), input_rate (InputRateLimits, NDU > 0), integral (IntegralAction::limits, NI > 0), demand (DemandLimit), disturbance (DisturbanceLimits, ND > 0) | always, default unbounded, the demand limit off |
 * | observer | the filter (design::observer's result: the Kalman one of a KalmanNoise, the one placed at ObserverPoles or given an ObserverGain) | lqg, lqgi, oflqg |
 * | integral | the integrated outputs Ci, Ci·C, Ci·D and the step | NI > 0 |
 * | tracking_time | the integrators' back-calculation tracking time (IntegralAction::tracking_time) | NI > 0, default 0 |
 * | target | the steady-state target (design::steady_state_target's result) | oflqg; lqr and lqg with TrackedOutputs (NZ > 0); any law with a MeasuredDisturbance (NM > 0) |
 * | fade_time | the handover's fade time (Handover::fade_time) | HO, a design with a Handover |
 * | operating_point | the point the model was linearized about, x, u and y (y the model's C·x + D·u where the point gave none) | NYP > 0: a linearization as the plant, or an OperatingPoint option |
 * | reference_map | r's map of y at the point: the target's held outputs, or a measured state's integrated ones (point_reference) | NYP > 0 with a target, or integrators on the measured state |
 *
 * With an operating point the gain, the filter and the target are the deviation model's, and the
 * law works in absolute units: x, y and r in, u out, x − x_op, y − y_op and u_op + δu formed inside
 * (StateFeedback).
 *
 * With a MeasuredDisturbance (NM > 0) the target is the steady state under it: target_d is [x_t; u_t]
 * per unit [d̂; d], the filter's disturbance then the measured one, and on a law whose r is not the
 * target's (a regulator, NZ = 0, holding every output at 0; an LQI or LQGI, its integrated outputs)
 * it has no target_r. The filter takes d as a known input after u: its model's B is [B, B_d].
 *
 * A design on a plant whose input arrives late (an InputDelay) is on the law's model
 * [x; v(k−1); …; v(k−NID)]: K, S, e, the integrated outputs, the filter's model and the target
 * cover the delay states. A measured-state runtime holds them, a filter carries them.
 *
 * @tparam NX     Plant states
 * @tparam NI     Integrators (0: none)
 * @tparam NY     Measured outputs (NX for a law without integrators or estimator)
 * @tparam Observer The filter's design: an ObserverResult of any kind, or NoEstimator for a measured state
 * @tparam NZ     Controlled outputs of the target (0: none)
 * @tparam NID    Delay states per input, the commands still on their way: NID·NU states after the plant's (0: none)
 * @tparam NM     Measured-disturbance inputs (MeasuredDisturbance; 0: none)
 * @tparam NDU    Inputs with a move limit: NU with an InputRateLimits (0: none)
 * @tparam HO     Whether the law fades the mismatch after a track (a Handover among the options; false: none)
 * @tparam NYP    The operating point's outputs, the plant's NY, for a design about one (0: none)
 *
 * @see "Optimal Control" (Anderson & Moore, 1990), §4 and §8
 */
template<size_t NX, size_t NU, typename T = double, size_t NI = 0, size_t NY = NX, typename Observer = NoEstimator, size_t NZ = 0, size_t NID = 0, size_t NM = 0, size_t NDU = 0, bool HO = false, size_t NYP = 0>
struct [[nodiscard]] StateFeedbackResult {
    using Filter = detail::estimator_traits<detail::runtime_estimator_t<Observer, T>>;
    static constexpr bool   kEstimated = Filter::present;         ///< A filter estimates the state
    static constexpr bool   kIntegral = NI > 0;                   ///< The law has integral action
    static constexpr bool   kTarget = (NZ > 0) || (NM > 0);       ///< The law has a steady-state target: held outputs, or a measured disturbance
    static constexpr bool   kHandover = HO;                       ///< The law fades the mismatch after a track (Handover)
    static constexpr size_t NXL = NX + (NID * NU);                ///< The law's model: the plant, then its delay states
    static constexpr size_t NK = NXL + NI;                        ///< The gain's state: the law's model and the integrators
    static constexpr size_t ND = Filter::ND;                      ///< Disturbance states of the filter
    static constexpr size_t NXF = kEstimated ? Filter::NXE : NXL; ///< The filter's model before d: the law's, then the delay states of late readings
    using Integral = detail::maybe<(NI > 0), IntegralDesign<NI, NXL, NU, NY, T>, detail::OffSlot::design_integral>;
    using Target = detail::maybe<kTarget, SteadyStateTargetResult<NXF, NU, ND + NM, NZ, T, (NYP > 0)>, detail::OffSlot::design_target>;
    using TrackingTime = detail::maybe<(NI > 0), T, detail::OffSlot::design_tracking_time>;
    using FadeTime = detail::maybe<HO, T, detail::OffSlot::design_fade_time>;
    static constexpr size_t kStates = NX;                                                  ///< Plant states
    static constexpr size_t kInputs = NU;                                                  ///< Inputs
    static constexpr size_t kInputDelays = NID;                                            ///< Input delay states per input
    static constexpr bool   kPoint = NYP > 0;                                              ///< The design runs about an operating point
    static constexpr size_t NR = (NI > 0) ? NI : NZ;                                       ///< The reference r: integrated or held outputs (0: none)
    static constexpr bool   kPointReference = kPoint && NR > 0 && !(NI > 0 && kEstimated); ///< r reads an offset at the point (point_reference): a target's, or integrators on the measured state
    using Point = detail::maybe<kPoint, OperatingPoint<NX, NU, NYP, T>, detail::OffSlot::design_point>;
    using PointMap = detail::maybe<kPointReference, Matrix<NR, NYP, T>, detail::OffSlot::design_point_map>;

    Matrix<NU, NK, T>                           K{};                                 ///< Optimal gain: u = −K·[x; xi]
    Matrix<NK, NK, T>                           S{};                                 ///< Riccati solution (positive semidefinite; zero for a gain placed at Poles or given as a Gain)
    damp::array<damp::complex<T>, NK>           e{};                                 ///< Closed-loop poles of the law's model
    bool                                        success{false};                      ///< status == DesignStatus::ok
    DesignStatus                                status{DesignStatus::not_converged}; ///< ok, or the first failure: the gain's, the limits', the filter's, the target's
    T                                           Ts{0};                               ///< Sample time of the law: 0 continuous (e in the s-plane), > 0 discrete
    [[no_unique_address]] Observer              observer{};                          ///< The filter (state_feedback with a KalmanNoise, ObserverPoles or an ObserverGain: LQG, LQGI, OFLQG)
    [[no_unique_address]] Integral              integral{};                          ///< The integral action (NI > 0)
    [[no_unique_address]] Target                target{};                            ///< The steady-state target (NZ > 0, or NM > 0: under the measured disturbance)
    StateFeedbackLimits<NX, NU, T, NI, ND, NDU> limits{};                            ///< The limits the law starts with, its limits() (default unbounded, the demand limit off)
    [[no_unique_address]] TrackingTime          tracking_time{};                     ///< [s] The integrators' back-calculation tracking time (IntegralAction::tracking_time; NI > 0, default 0)
    [[no_unique_address]] FadeTime              fade_time{};                         ///< [s] The handover's fade time (Handover::fade_time; HO)
    [[no_unique_address]] Point                 operating_point{};                   ///< The point the model was linearized about (NYP > 0): the law works in absolute units about it
    [[no_unique_address]] PointMap              reference_map{};                     ///< r's map of y at the point: the held outputs, or the integrated ones on a measured state (kPointReference)

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief K's columns on the plant's states x (NU × NX): u = −state_gain()·x − … */
    [[nodiscard]] constexpr Matrix<NU, NX, T> state_gain() const { return K.template block<NU, NX>(0, 0).to_matrix(); }

    /**
     * @brief K's columns on the delay states v(k−1) … v(k−NID) of a plant whose input arrives late
     *        (an InputDelay): the commands sent that have not reached it yet (NU × NID·NU; NID > 0).
     */
    [[nodiscard]] constexpr Matrix<NU, NID * NU, T> delay_gain() const
        requires(NID > 0)
    {
        return K.template block<NU, NID * NU>(0, NX).to_matrix();
    }

    /** @brief K's columns on the integrators ξ (NU × NI; NI > 0). */
    [[nodiscard]] constexpr Matrix<NU, NI, T> integral_gain() const
        requires(NI > 0)
    {
        return K.template block<NU, NI>(0, NXL).to_matrix();
    }

    /** @brief The same design in the scalar @p U: `res.as<float>()` for the embedded runtime. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        using Out = StateFeedbackResult<NX, NU, U, NI, NY, typename Observer::template as_t<U>, NZ, NID, NM, NDU, HO, NYP>;
        Out out{K.template as<U>(), S.template as<U>(), array_as<damp::complex<U>>(e), success, status, static_cast<U>(Ts), observer.template as<U>()};
        if constexpr (NI > 0) {
            out.integral = integral.template as<U>();
            out.tracking_time = static_cast<U>(tracking_time);
        }
        if constexpr (kTarget) {
            out.target = target.template as<U>();
        }
        if constexpr (HO) {
            out.fade_time = static_cast<U>(fade_time);
        }
        if constexpr (kPoint) {
            out.operating_point = operating_point.template as<U>();
        }
        if constexpr (kPointReference) {
            out.reference_map = reference_map.template as<U>();
        }
        out.limits = limits.template as<U>();
        return out;
    }

    /**
     * @brief Check if the closed loop is stable: every pole strictly inside the unit circle
     *        (Ts > 0), or strictly in the left half plane (Ts = 0). False for a failed design.
     */
    [[nodiscard]] constexpr bool is_stable() const {
        if (!success) {
            return false; // a failed design has no closed loop (e is zero)
        }
        for (size_t i = 0; i < NK; ++i) {
            if (Ts > T{0} ? (e[i].abs() >= T{1}) : (e[i].real() >= T{0})) {
                return false;
            }
        }
        return true;
    }

    /**
     * @brief The law as a discrete state-space block, for closing the loop in analysis
     *
     * The realization of the runtime's tick, by the law's features:
     *
     * | Law | State | Inputs | Output |
     * | --- | --- | --- | --- |
     * | measured state | none | x | u = −Kx |
     * | measured state, integrators | ξ | [r; x] | u |
     * | filter | x̂(k−1\|k−1) | y | u |
     * | filter, disturbance model (OFLQG) | [x̂; d̂](k−1\|k−1) | y | u |
     * | filter, integrators | [x̂(k\|k−1); ξ; u_prev] | [r; y] | u |
     *
     * With input delay states, x is the law's model [x; v(k−1); …], the state of the delayed plant the
     * loop closes on. With late readings (an OutputDelay) x̂ is the filter's model, their delay states
     * after the law's: the filter carries them and the gain reads none of them, as the runtime's.
     *
     * With integrators, @f$ u = -K_x x - K_i \xi @f$ reads the current ξ, then
     * @f$ \xi \leftarrow \xi + h(r - C_i (C x + D u)) @f$ (h = integral.step), the measurement
     * less the feedthrough of the input it was taken under standing in for C x with a filter. With a filter it is the
     * current estimator: predict with the last command, the measurement update with the
     * innovation gain M (ObserverResult::M), then the law,
     * @f[
     *   A_c = (I-MC)(A-BK) + MDK,\quad B_c = M,\quad C_c = -K A_c,\quad D_c = -KM.
     * @f]
     * With a disturbance model the target folds into the gain: at r = 0 the target for d̂ is
     * x_t = T_x d̂, u_t = T_u d̂ (SteadyStateTargetResult::target_d), so the law
     * u = u_t − K(x̂ − x_t) is the same current estimator on [x; d] with the gain
     * [K, −(T_u + K T_x)] on [x̂; d̂]. The steady-state target is a feedforward on r outside this
     * block, with TrackedOutputs and with a disturbance model alike: the block is the regulator
     * (r = 0). It closes on any plant its y is read from, one with another delay among them:
     * u = C_c s + D_c y, its sign included. The block is the
     * law within its limits: the limits on the command, its move and the integrators, and the demand limit, are not part of it. A
     * measured disturbance (NM > 0) is a feedforward outside it as r is: the block is the law at
     * d = 0, its filter on the plant's inputs alone. About an operating point it is the law in
     * deviations from it: u − u_op from y − y_op.
     */
    [[nodiscard]] constexpr auto to_ss() const {
        if constexpr (!kEstimated && NI == 0) {
            return StateSpace{.A = Matrix<0, 0, T>{}, .B = Matrix<0, NXL, T>{}, .C = Matrix<NU, 0, T>{}, .D = -K, .Ts = Ts};
        } else if constexpr (!kEstimated) {
            return integral_ss();
        } else if constexpr (NI == 0) {
            return estimator_ss();
        } else {
            return integral_estimator_ss();
        }
    }

private:
    /**
     * @brief The law with integrators on a measured state: u = C_c ξ + D_c [r; x], C_c = −K_i,
     *        D_c = [0, −K_x], and ξ ← ξ + h·(r − Ci·C·x − Ci·D·u): A_c = I − h·Ci·D·C_c,
     *        B_c = [hI, −h·Ci·C] − h·Ci·D·D_c.
     */
    [[nodiscard]] constexpr StateSpace<NI, NI + NXL, NU, T> integral_ss() const {
        const T                 h = integral.step;
        const Matrix<NU, NI, T> Cc = -K.template block<NU, NI>(0, NXL);
        Matrix<NU, NI + NXL, T> Dc{};
        Dc.template block<NU, NXL>(0, NI) = -K.template block<NU, NXL>(0, 0);
        Matrix<NI, NI + NXL, T> Bc{};
        Bc.template block<NI, NI>(0, 0) = Matrix<NI, NI, T>::identity() * h;
        Bc.template block<NI, NXL>(0, NI) = -integral.Ci_x * h;
        const Matrix<NI, NU, T> hCiD = integral.Ci_u * h;
        const Matrix<NI, NI, T> Ac = Matrix<NI, NI, T>::identity() - (hCiD * Cc);
        return {.A = Ac, .B = Matrix<NI, NI + NXL, T>(Bc - (hCiD * Dc)), .C = Cc, .D = Dc, .Ts = Ts};
    }

    /**
     * @brief The gain on the filter's state [x̂; ŵ; d̂]: K on the law's model, none on the late readings'
     *        delay states ŵ, and with a disturbance model −(T_u + K T_x) on d̂, the target's at r = 0 folded in.
     */
    [[nodiscard]] constexpr Matrix<NU, NXF + ND, T> filter_gain() const {
        if constexpr (NXF == NXL && ND == 0) {
            return K;
        } else {
            Matrix<NU, NXF + ND, T> Ks{};
            Ks.template block<NU, NXL>(0, 0) = K;
            if constexpr (ND > 0) {
                const Matrix<NXL, ND, T> Tx = target.target_d.template block<NXL, ND>(0, 0);
                const Matrix<NU, ND, T>  Tu = target.target_d.template block<NU, ND>(NXF, 0);
                Ks.template block<NU, ND>(0, NXF) = -(Tu + (K * Tx));
            }
            return Ks;
        }
    }

    /** @brief The filter's model on the plant's inputs: itself, or without the measured disturbance's columns of B and D after them (NM > 0). */
    [[nodiscard]] constexpr decltype(auto) commanded_model() const {
        if constexpr (NM == 0) {
            return (observer.sys);
        } else {
            constexpr size_t NF = NXF + ND;
            return StateSpace<NF, NU, NY, T>{
                .A = observer.sys.A,
                .B = observer.sys.B.template block<NF, NU>(0, 0).to_matrix(),
                .C = observer.sys.C,
                .D = observer.sys.D.template block<NY, NU>(0, 0).to_matrix(),
                .Ts = observer.sys.Ts,
            };
        }
    }

    /**
     * @brief The current-estimator law: the filter's estimate x̂(k−1|k−1) is the state, on the filter's
     *        model (the late readings' delay states after the law's, then d̂ with a disturbance model).
     */
    [[nodiscard]] constexpr StateSpace<NXF + ND, NY, NU, T> estimator_ss() const {
        constexpr size_t NF = NXF + ND;
        const auto&      sys = commanded_model();
        const auto       Kf = filter_gain();
        const auto       ImMC = Matrix<NF, NF, T>::identity() - (observer.M * sys.C);
        const auto       Ac = (ImMC * (sys.A - (sys.B * Kf))) + ((observer.M * sys.D) * Kf);
        return {.A = Ac, .B = observer.M, .C = -(Kf * Ac), .D = -(Kf * observer.M), .Ts = Ts};
    }

    /**
     * @brief The current-estimator law with integrators: the state is [x̂(k|k−1); ξ; u_prev], x̂ on the
     *        filter's model (the late readings' delay states after the law's, none of them read by
     *        the gain), the inputs [r; y] (to_ss()).
     */
    [[nodiscard]] constexpr StateSpace<NXF + NI + NU, NI + NY, NU, T> integral_estimator_ss() const {
        constexpr size_t        NS = NXF + NI + NU;
        const auto&             sys = commanded_model();
        const auto&             M = observer.M;
        Matrix<NU, NXF, T>      Kx{};
        const Matrix<NU, NI, T> Ki = K.template block<NU, NI>(0, NXL);
        Kx.template block<NU, NXL>(0, 0) = K.template block<NU, NXL>(0, 0);
        const auto ImMC = Matrix<NXF, NXF, T>::identity() - (M * sys.C);
        const auto MD = M * sys.D;
        const auto KxImMC = Kx * ImMC;
        const auto AmBKx = sys.A - (sys.B * Kx);
        const auto KxM = Kx * M;
        const T    h = integral.step;

        Matrix<NS, NS, T> Ac{};
        Ac.template block<NXF, NXF>(0, 0) = AmBKx * ImMC;
        Ac.template block<NXF, NI>(0, NXF) = -(sys.B * Ki);
        Ac.template block<NXF, NU>(0, NXF + NI) = -(AmBKx * MD);
        Ac.template block<NI, NI>(NXF, NXF) = Matrix<NI, NI, T>::identity();
        Ac.template block<NU, NXF>(NXF + NI, 0) = -KxImMC;
        Ac.template block<NU, NI>(NXF + NI, NXF) = -Ki;
        Ac.template block<NU, NU>(NXF + NI, NXF + NI) = Kx * MD;
        Matrix<NS, NI + NY, T> Bc{};
        Bc.template block<NI, NI>(NXF, 0) = Matrix<NI, NI, T>::identity() * h;
        Bc.template block<NXF, NY>(0, NI) = AmBKx * M;
        Bc.template block<NI, NY>(NXF, NI) = -integral.Ci * h;
        Bc.template block<NU, NY>(NXF + NI, NI) = -KxM;
        Matrix<NU, NS, T> Cc{};
        Cc.template block<NU, NXF>(0, 0) = -KxImMC;
        Cc.template block<NU, NI>(0, NXF) = -Ki;
        Cc.template block<NU, NU>(0, NXF + NI) = Kx * MD;
        Matrix<NU, NI + NY, T> Dc{};
        Dc.template block<NU, NY>(0, NI) = -KxM;
        //! ξ ← ξ + h·(r − Ci·y + Ci·D·u_prev − Ci·D·u): the measurement less the feedthrough of the
        //! input it was taken under, then the feedthrough of the input the law applies, u = C_c s + D_c [r; y].
        const Matrix<NI, NU, T> hCiD = integral.Ci_u * h;
        Ac.template block<NI, NU>(NXF, NXF + NI) = hCiD;
        const Matrix<NI, NS, T>      fed_a = hCiD * Cc;
        const Matrix<NI, NI + NY, T> fed_b = hCiD * Dc;
        for (size_t i = 0; i < NI; ++i) {
            for (size_t j = 0; j < NS; ++j) {
                Ac(NXF + i, j) -= fed_a(i, j);
            }
            for (size_t j = 0; j < NI + NY; ++j) {
                Bc(NXF + i, j) -= fed_b(i, j);
            }
        }
        return {.A = Ac, .B = Bc, .C = Cc, .D = Dc, .Ts = Ts};
    }
};

} // namespace design

namespace detail {

/** @brief Not a StateFeedbackResult. */
template<typename R>
struct is_state_feedback_result : damp::false_type {};

/** @brief A StateFeedbackResult. */
template<size_t NX, size_t NU, typename T, size_t NI, size_t NY, typename Observer, size_t NZ, size_t NID, size_t NM, size_t NDU, bool HO, size_t NYP>
struct is_state_feedback_result<design::StateFeedbackResult<NX, NU, T, NI, NY, Observer, NZ, NID, NM, NDU, HO, NYP>> : damp::true_type {};

/**
 * @brief A StateFeedbackResult of any sizes: what StateFeedback's constructor takes, so a parameter
 *        added to the result does not reach the constructor's signature.
 */
template<typename R>
concept state_feedback_result = is_state_feedback_result<R>::value;

} // namespace detail

} // namespace damp
