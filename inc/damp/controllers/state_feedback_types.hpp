// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file state_feedback_types.hpp
 * @brief The types of an LQ design: what it is given (LQRCost, Gain, IntegralAction; BrysonWeights in design/bryson_weights.hpp,
 *        ActuatorLimits and ActuatorRateLimits in design/actuator_limits.hpp, Poles in design/poles.hpp, ObserverPoles and ObserverGain in estimation/observer.hpp)
 *        and what it hands its runtime
 *        (StateFeedbackResult, NoEstimator; its LqShape in lq_shape.hpp; the limits it takes at run time, StateFeedbackLimits, in
 *        design/actuator_limits.hpp)
 *
 * The design is design::state_feedback (state_feedback.hpp); the runtime is StateFeedback
 * (state_feedback_runtime.hpp), which LQR, LQI, LQG, and LQGI (lqr.hpp, lqi.hpp, lqg.hpp,
 * lqgi.hpp) alias, over detail/state_feedback_core.hpp.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_parts.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/controllers/lq_shape.hpp"   // IWYU pragma: export
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/bryson_weights.hpp"  // IWYU pragma: export
#include "damp/design/detail/config.hpp"
#include "damp/design/handover.hpp" // IWYU pragma: export
#include "damp/design/lqr_cost.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/poles.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman_filter.hpp"
#include "damp/holds.hpp" // IWYU pragma: export (LqShape{…, .parts = Holds::handover})
#include "damp/law.hpp"
#include "damp/math/complex.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/svd.hpp"
#include "damp/systems/detail/law_block.hpp"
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
        static_assert(detail::member_count<NoEstimator> == 0, "NoEstimator: a member added here needs a line in as<U>()");
        return {};
    }
};

namespace design {
template<typename T>
struct ADRCGains; // adrc.hpp: what an ADRC's result records it was designed from
} // namespace design

namespace detail {

/**
 * @brief No ADRC gains, in a design of another family: one design::adrc tags as its own (rebuild_as) converts to
 *        gains of 0, which design::adrc then fills
 */
template<>
struct Off<LqSlot::design_adrc_gains> {
    /** @brief No gains: zeros. */
    template<typename T>
    constexpr operator design::ADRCGains<T>() const { // NOLINT(google-explicit-constructor): the conversion rebuild_as makes
        return {};
    }
};

/** @brief What an estimator type carries: none (NoEstimator). */
template<typename E>
struct estimator_traits {
    static constexpr bool   present = false; ///< A filter runs
    static constexpr size_t NXE = 0;         ///< Filter states before the disturbance
    static constexpr size_t ND = 0;          ///< Disturbance states
    static constexpr size_t NUK = 0;         ///< Inputs it takes: u, then a measured disturbance's
};

/** @brief A FixedGainObserver's sizes. */
template<ObserverShape S, typename T, typename StoreKind>
struct estimator_traits<FixedGainObserver<S, T, StoreKind>> {
    static constexpr bool   present = true; ///< A filter runs
    static constexpr size_t NXE = S.nxe();  ///< Filter states before the disturbance
    static constexpr size_t ND = S.nd;      ///< Disturbance states
    static constexpr size_t NUK = S.nu;     ///< Inputs it takes: u, then a measured disturbance's
};

/** @brief The runtime of a design's filter half, holding the anchor @p Anchor names: none for a measured state. */
template<typename Filter, typename T, ObserverParts Anchor>
struct runtime_estimator {
    using type = NoEstimator; ///< NoEstimator
};

/**
 * @brief An ObserverResult, any kind, runs as the FixedGainObserver of its sizes (its fixed gain M),
 *        in the runtime's scalar @p T. The law holds the box on d̂, so the filter's store leaves it
 *        out, and with d the store holds the anchor @p Anchor names: ObserverParts::anchor for an MPC,
 *        which poses its QP about its target, none for an LQ law. Without d both are moot, and the
 *        store is the default's type.
 */
template<ObserverShape S, typename U, typename Spec, FilterStart Init, typename T, ObserverParts Anchor>
struct runtime_estimator<design::ObserverResult<S, U, Spec, Init>, T, Anchor> {
    /** @brief The observer and the disturbance, about the design's point where it took one, holding its InitialEstimate's x̂₀. */
    using type = FixedGainObserver<fixed_gain_shape(S), T, HeldObserver<part_if(S.nd == 0, ObserverParts::box | ObserverParts::anchor) | part_if(S.nd > 0, Anchor)>>;
};

/** @brief The runtime of a design's filter half (`Filter`: an ObserverResult or NoEstimator), in the scalar @p T, anchored on a target with d: an MPC's. */
template<typename Filter, typename T>
using runtime_estimator_t = runtime_estimator<Filter, T, ObserverParts::anchor>::type;

/**
 * @brief The filter an LQ law runs, in the scalar @p T: runtime_estimator_t's with no anchor, since the law reads
 *        its estimate as it is and needs no work to move one each tick.
 */
template<typename Filter, typename T>
using lq_estimator_t = runtime_estimator<Filter, T, ObserverParts::none>::type;

/** @brief The estimator @p E with its matrices as members: itself, or a FixedGainObserver on any store as the one of its sizes that holds them. */
template<typename E>
struct held_estimator {
    using type = E; ///< NoEstimator
};

/** @brief A FixedGainObserver on any store: the one of its sizes on members. */
template<ObserverShape S, typename T, typename StoreKind>
struct held_estimator<FixedGainObserver<S, T, StoreKind>> {
    using type = FixedGainObserver<S, T, HeldObserver<part_if(S.nd == 0, ObserverParts::box | ObserverParts::anchor)>>; ///< The observer of these sizes, on members, about the same plant's point, with the same start; the law holds the box on d̂, and no anchor
};

/** @brief The estimator @p E on members: what an LQ design's filter half runs as (lq_estimator_t), whatever store @p E is on. */
template<typename E>
using held_estimator_t = held_estimator<E>::type;

/** @brief The maps an LQ law's anti-windup moves its integrators through, from ∂u/∂ξ = −K on them (integrator_maps). */
template<size_t NI, size_t NU, typename T>
struct IntegratorMaps {
    Matrix<NI, NU, T> unwind{}; ///< (∂u/∂ξ)⁺: a move of the inputs taken to ξ, its least-squares share
    Matrix<NI, NI, T> unseen{}; ///< I − (∂u/∂ξ)⁺·∂u/∂ξ, the projector on the directions of ξ no input sees: exactly 0 where ∂u/∂ξ has full column rank
};

/**
 * @brief (∂u/∂ξ)⁺ and I − (∂u/∂ξ)⁺·∂u/∂ξ, from one SVD of ∂u/∂ξ = −K on the integrators (the last
 *        NI columns of @p K); empty when the SVD fails. design::state_feedback forms them for its
 *        result, and an LQ law's set_gains(K) for the K it takes.
 *
 * A clamp's excess Δu moves ξ by its least-squares share through (∂u/∂ξ)⁺, ∂u/∂ξ·Δξ ≈ Δu. The
 * projector on the directions no input sees is V₂·V₂ᵀ, V₂ the right singular vectors of the
 * singular values the pseudo-inverse leaves out (the same rank, mat::rank_from_svd): at full column
 * rank there are none, and it is 0 exactly, not I − (∂u/∂ξ)⁺·∂u/∂ξ rounded, so a `constexpr`
 * design's Law has no term for it (conditional integration, StateFeedbackCore).
 */
template<size_t NI, size_t NU, size_t NK, typename T>
[[nodiscard]] constexpr damp::optional<IntegratorMaps<NI, NU, T>> integrator_maps(const Matrix<NU, NK, T>& K) {
    Matrix<NU, NI, T> du_dxi{};
    for (size_t i = 0; i < NU; ++i) {
        for (size_t j = 0; j < NI; ++j) {
            du_dxi(i, j) = -K(i, NK - NI + j);
        }
    }
    const auto s = mat::svd(du_dxi);
    const auto unwind = mat::pseudo_inverse_from_svd(s);
    const auto null = mat::null_space_from_svd(s);
    if (!unwind || !null) {
        return damp::nullopt;
    }
    IntegratorMaps<NI, NU, T> maps{.unwind = *unwind};
    for (size_t k = NI - null->dim; k < NI; ++k) { // the kernel's basis: V's last dim columns
        for (size_t r = 0; r < NI; ++r) {
            for (size_t c = 0; c < NI; ++c) {
                maps.unseen(r, c) += null->vectors(r, k) * null->vectors(c, k);
            }
        }
    }
    return maps;
}

/** @brief Whether @p m has an entry that is not 0. */
template<size_t R, size_t C, typename T>
[[nodiscard]] constexpr bool holds_any(const Matrix<R, C, T>& m) {
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            if (m(i, j) != T{0}) {
                return true;
            }
        }
    }
    return false;
}

/**
 * @brief The anti-windup map of integrators paired with inputs, from ∂u/∂ξ = −K on the integrators
 *        (the last NI columns of @p K): 1/(∂u/∂ξ)ⱼᵢ at (i, j) for the input j = @p inputs[i] paired
 *        with integrator i, 0 elsewhere; empty for an input out of range or paired twice, or one
 *        its integrator does not move. design::state_feedback forms it for an IntegralAction with
 *        .paired_inputs, and an LQ law's set_gains(K) for the K it takes, on the same pairing.
 *
 * An integrator moves its input when |(∂u/∂ξ)ⱼᵢ| > 4·eps·max|(∂u/∂ξ)ⱼₖ| over the integrators k, as
 * a DemandLimit's gain is read (demand_gains): a gain at rounding of its row's largest is no gain.
 */
template<size_t NI, size_t NU, size_t NK, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NI, NU, T>> paired_map(const Matrix<NU, NK, T>& K, const damp::array<size_t, NI>& inputs) {
    Matrix<NI, NU, T> map{};
    for (size_t i = 0; i < NI; ++i) {
        const size_t j = inputs[i];
        bool         twice = false;
        for (size_t k = 0; k < i; ++k) {
            twice = twice || (inputs[k] == j);
        }
        if (j >= NU || twice) {
            return damp::nullopt;
        }
        T row{0}; // the row's largest gain on the integrators
        for (size_t k = 0; k < NI; ++k) {
            row = damp::max(row, damp::abs(K(j, NK - NI + k)));
        }
        const T J = -K(j, NK - NI + i);
        if (!damp::isfinite(J) || !(damp::abs(J) > T{4} * eps<T>() * row)) {
            return damp::nullopt; // tested before the division: 1/0 is no constant expression on clang
        }
        const T g = T{1} / J;
        if (!damp::isfinite(g)) {
            return damp::nullopt;
        }
        map(i, j) = g;
    }
    return map;
}

/**
 * @brief The input each integrator is paired with, read off @p map, paired_map's: the column of
 *        each row's nonzero (0 for a row with none)
 */
template<size_t NI, size_t NU, typename T>
[[nodiscard]] constexpr damp::array<size_t, NI> pairing_of(const Matrix<NI, NU, T>& map) {
    damp::array<size_t, NI> inputs{};
    for (size_t i = 0; i < NI; ++i) {
        for (size_t j = 0; j < NU; ++j) {
            if (map(i, j) != T{0}) {
                inputs[i] = j;
            }
        }
    }
    return inputs;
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
template<size_t NXL, size_t NU, size_t NK, size_t N, typename T, size_t C>
[[nodiscard]] constexpr DemandGains<NU, T> demand_gains(const Matrix<NU, NK, T>& K, const DemandTerms<N, T, C>& demand) {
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
 *        from y_ref, so y_ref is in y's units and the target or the integrators work about the point.
 *
 * design::state_feedback forms it for a `constexpr` design's Law, and the runtime where its point
 * is set (the design, set_gains(res), set_operating_point). NI = 0: a target's, map·y_op alone.
 */
template<size_t NID, size_t NR, size_t NYP, size_t NX, size_t NU, size_t NI, size_t NXL, typename T>
constexpr ColVec<NR, T> point_reference(
    const Matrix<NR, NYP, T>& map, const design::OperatingPoint<NX, NU, NYP, T>& op, const Matrix<NI, NXL, T>& Ci_x, const Matrix<NI, NU, T>& Ci_u
) {
    ColVec<NR, T> y_ref = map * op.y;
    if constexpr (NI > 0) {
        static_assert(NI == NR && NXL == NX + (NID * NU), "The integrators' reference is theirs, on the law's model.");
        y_ref -= (Ci_x * on_law_model<NID>(op.x, op.u)) + (Ci_u * op.u);
    } else {
        static_cast<void>(Ci_x);
        static_cast<void>(Ci_u);
    }
    return y_ref;
}

} // namespace detail

namespace design {

/**
 * @brief The filter's traits and the integrators' unwind under the designs' own detail: a design
 *        sizes its result by the filter its law runs, and forms the unwind its law's set_gains does.
 */
namespace detail {

using ::damp::detail::estimator_traits;
using ::damp::detail::integrator_maps;
using ::damp::detail::lq_estimator_t;
using ::damp::detail::paired_map;
using ::damp::detail::point_reference;
using ::damp::detail::runtime_estimator_t;

/**
 * @brief Integral action as a design reads it: integrators on y_ref − Ci·y, Ci an NI × NY matrix, with
 *        their cost and tracking time. design::IntegralAction{…} makes one from the outputs it
 *        lists. NI = 0: none.
 */
template<size_t NI, size_t NY, typename T>
struct Integrators {
    Matrix<NI, NY, T>       Ci{};                ///< The integrated outputs: e = y_ref − Ci·y
    Matrix<NI, NI, T>       Q{};                 ///< The cost on ξ ≈ ∫e dt (positive definite)
    T                       tracking_time{};     ///< [s] Back-calculation tracking time (0: conditional integration)
    T                       reference_weight{1}; ///< The share of y_ref's feedforward beside the integrators
    damp::array<size_t, NI> paired_inputs{};     ///< The input paired with each integrator (where paired)
    bool                    paired{false};       ///< IntegralAction::paired_inputs was given
};

} // namespace detail

/**
 * @struct Gain
 * @brief Gives the state-feedback gain K directly, in place of an LQ cost or poles.
 *
 * `design::state_feedback(plant, kTs, Gain{.K = K}, opts…)` runs `K` as the law's gain,
 * `u = −K·[x; v; ξ]` about the target. The design builds the rest from the plant and the options as
 * it does for an LQ cost: the target, the filter, the integrators and their anti-windup map (from
 * `K`), the limits, the delays, and a disturbance model. The result and its runtime have the types
 * of an LQ design, with `S` zero. Use it for a gain tuned by hand, or one from another tool or
 * method (H∞, loop shaping).
 *
 * `K` has one row per input and one column per state of the law's model: the plant's states, then
 * the `N·NU` delay states of an `InputDelay<N>` (`[v(k−1); …; v(k−N)]`, the commands still on their
 * way), then the integrators of an `IntegralAction`. An LQ design's `K` has the same columns
 * (`state_gain()`, `delay_gain()`, and `integral_gain()` of the `StateFeedbackResult`), and so does
 * the one `set_gains(K)` takes. The states of a disturbance model and of an `OutputDelay` have no
 * column. A `K` of another size does not compile.
 *
 * `K` is in the time domain of the call. On `state_feedback(plant, Ts, Gain{…}, …)` it is the
 * discrete gain at `Ts`, on the ZOH model. On a discrete plant it is that plant's gain. On a
 * continuous plant without `Ts` it is the continuous gain, for analysis. The design checks it as
 * `design::observer` checks an `ObserverGain`. An entry that is not finite is refused with
 * `DesignStatus::invalid_parameter`. A closed loop `A − B·K`, delay states and integrators
 * included, that is not Schur stable (Hurwitz for the continuous gain) is refused with
 * `DesignStatus::not_stabilizable`. Its eigenvalues are the result's closed-loop poles `e`.
 *
 * The sizes and the scalar type are deduced from `K`: a `Matrix` gives its own, and a scalar is
 * `1 × 1`.
 *
 * @tparam NU Number of inputs (rows of K)
 * @tparam NK Number of states of the law's model (columns of K)
 * @tparam T  Scalar type (converted to the plant's scalar if needed)
 */
template<size_t NU, size_t NK, typename T = double>
struct Gain {
    using option_kind = kind::GainSpec;  ///< Design option kind
    static constexpr size_t inputs = NU; ///< Number of actuator inputs (rows of K)
    static constexpr size_t states = NK; ///< Number of controller states (columns of K)
    static_assert(damp::is_floating_point_v<T>, "A Gain's K is a Matrix of floating-point entries, or one floating-point number.");

    Matrix<NU, NK, T> K{}; ///< The law's gain, one row per input and one column per state of its model (NU × NK): u = −K·[x; v; ξ]
};

/** @brief Gain{.K = K}: the size and the scalar from K. */
template<size_t NU, size_t NK, typename T>
Gain(Matrix<NU, NK, T>) -> Gain<NU, NK, T>;
/** @brief Gain{.K = k}: one input, one state. */
template<typename T>
    requires damp::is_floating_point_v<T>
Gain(T) -> Gain<1, 1, T>;

/** @brief The spec of a law's gain: LQRCost for the LQ gain, Poles for a placed one, a Gain for one given. The spec is an argument, never an option. */
template<typename W>
concept GainSpec = OptionOf<W, kind::GainSpec>;

/** @brief The spec of a law's filter: a KalmanNoise for the Kalman gain, ObserverPoles for a placed one, an ObserverGain for one given. */
template<typename F>
concept FilterSpec = OptionOf<F, kind::KalmanNoise> || OptionOf<F, kind::ObserverPoles> || OptionOf<F, kind::ObserverGain>;

namespace detail {

/** @brief The gain of a design is the LQ one, from its cost. */
struct LQGain {};

/** @brief The caps of the demand limit among @p opts: a DemandLimits' count, else 1 (a DemandLimit, or none). */
template<typename... Opts>
[[nodiscard]] consteval size_t demand_cap_count() {
    using Demand = option_t<kind::DemandLimit, Unset, Opts...>;
    if constexpr (requires { Demand::count; }) {
        return Demand::count;
    } else {
        return 1;
    }
}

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
 * @brief Adds an integrator on each tracked output's error, with its own cost, limits, and
 *        anti-windup.
 *
 * Makes the law an LQI, or an LQGI with a filter. An integrator on each tracked output takes out a
 * constant load or model error, which a `TrackedOutputs` alone leaves as an offset (docs/guide.md,
 * "LQR with TrackedOutputs, or LQI"). The option carries the cost on its integrators, so the
 * design's `LQRCost` is the same with or without it.
 *
 * @code
 * // A mass on a spring: x = [position, speed], u = force [N], y = position [m]
 * constexpr double kTs = 0.01; // [s]
 * constexpr StateSpace plant{
 *     .A = Matrix{{0.0, 1.0}, {-1.0, -0.5}},
 *     .B = Matrix{{0.0}, {1.0}},
 *     .C = Matrix{{1.0, 0.0}},
 * };
 * // An integrator on the position: its cost, its limits [m·s], and back-calculation over 50 ms
 * static constexpr auto kRes = design::state_feedback(
 *     plant,
 *     kTs,
 *     design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1},
 *     design::IntegralAction{.Q = 80.0, .limits = {.lower = {-0.5}, .upper = {0.5}}, .tracking_time = 0.05},
 *     design::ActuatorLimits{.lower = {-1.2}, .upper = {1.2}}
 * );
 * static constinit Law<kRes, float> law; // each tick: u = law.step(y_ref, x);
 * @endcode
 *
 * @par Cost
 * `.Q` weights the Euler-integrated error @f$ \xi \approx \int e\,dt @f$, and means the same on a
 * continuous plant and on a discrete one. It is a floating-point scalar for one integrator, or an
 * `NI × NI` `Matrix` for `NI` of them. It is not a block of a generic augmented `Q`: `LQRCost`'s
 * `Q`, `R`, and `N` stay the plant's cost, and there is no cross term between `x` and `ξ`. The
 * closed loop still couples the two, so raising `.Q` speeds up the integral action and also moves
 * the regulator's poles. A `.Q` that is not positive definite is refused with
 * `DesignStatus::bad_weights`.
 *
 * `.integral_max` gives the same weight by Bryson's rule, as `BrysonWeights` does for the plant:
 * the largest acceptable @f$ \xi @f$ of each integrator, in the error's units times seconds, and
 * @f$ Q = \mathrm{diag}(1/\xi_{max}^2) @f$. It is a floating-point scalar for one integrator, or a
 * `ColVec` for several: `IntegralAction{.integral_max = 0.004}`. The design is the one of that
 * `.Q`, bit for bit. Give `.Q` or `.integral_max`: both does not compile. A tolerance that is not
 * finite and positive, +∞ included, leaves its integrator unweighted, refused with
 * `DesignStatus::bad_weights`.
 *
 * @par Outputs
 * `.outputs` lists the integrated outputs by zero-based index, one integrator each:
 * `IntegralAction{.Q = 80.0, .outputs = {1}}` integrates output 1. Left out, every tracked output
 * is integrated, in order: those of a `TrackedOutputs` beside it, else every output of the plant. A
 * `.Q` whose size is not the number of integrated outputs does not compile, and an output out of
 * range or listed twice is refused with `DesignStatus::bad_index_lists`. The fields it sizes take
 * braces.
 *
 * Beside a `TrackedOutputs`, the integrators are on every tracked output, in the order of `y_ref`,
 * or on the ones `.outputs` lists. `TrackedOutputs{{0, 1}}, IntegralAction{.Q = 5.0, .outputs = {0}}`
 * integrates output 0 and tracks output 1 in feedforward alone, where a load leaves an offset. With
 * no `TrackedOutputs` and no disturbance model, `.outputs` is itself the list of tracked outputs.
 *
 * A disturbance model can take the offset off the other tracked outputs. It then lists its own
 * outputs, none of them listed here. An output listed here that is not tracked, or that the model
 * lists too, is refused with `DesignStatus::bad_index_lists`. So is a list of every tracked output
 * in another order than that of `y_ref`, since integrator `i` then reads `y_ref(i)`.
 *
 * @par Limits and anti-windup
 * The integrators hold against the `ActuatorLimits` and the `ActuatorRateLimits` with no call to
 * `back_calculate()` (docs/guide.md, "Limits and anti-windup"). `.limits` bounds `ξ` itself, in the
 * units of @f$ \int e\,dt @f$ (the error's units times seconds). Integrator `i` moves input `j` by
 * `−integral_gain()(j, i)·ξᵢ`. Limits that are not a box (an end that is not finite, or a lower end
 * above its upper one) are refused with `DesignStatus::invalid_parameter`. At run time
 * `set_limits()` moves them (`StateFeedbackLimits::integral`). It refuses limits that are not a box
 * by returning `false`, with nothing changed.
 *
 * `.tracking_time` picks what the integrators do when a clamp cuts the command, as
 * `PIDGains::tracking_time` does. At 0, the default, it is conditional integration: the integrators
 * take only the part of their step that leaves each command at its clamp. Above 0 it is
 * back-calculation: the integrators take their whole step, and are pulled toward the value that
 * would have asked for the input applied.
 *
 * Which to use depends on what the integrators carry. Back-calculation recovers from a long clamp
 * without the overshoot of conditional integration: on a cart-pole with its force limited, a step
 * that overshot by 55% with conditional integration settles without overshoot at a tracking time of
 * `Ts` to 0.2 s. But back-calculation also unwinds what the integrators carry against a constant
 * load, and they integrate it back once the clamp lets go, which takes seconds with slow
 * integrators. It takes back each excursion of noise that reaches the clamp too, from that side
 * only: an LQI at 96% of its limit, with noise on its reading, settles with an offset about 13
 * times that of conditional integration. Conditional integration keeps what the integrators carry,
 * so it is the default, as it is on a PID.
 *
 * The tracking time is a member of the result. The runtime reads it with `law.tracking_time()` and
 * takes a new one from the redesign that `set_gains(res)` installs. A negative or non-finite one is
 * refused: the design returns `DesignStatus::invalid_parameter`, and `set_gains()` returns `false`
 * with nothing changed. A gain whose @f$ (\partial u / \partial \xi)^{+} @f$ cannot be formed (its
 * SVD does not converge) is refused with `DesignStatus::not_converged`, whatever the tracking time.
 *
 * @par Pairing inputs
 * `.paired_inputs` pairs each integrator with one input, by zero-based index, each input at most
 * once: `IntegralAction{.Q = Qi, .paired_inputs = {0, 1}}` pairs integrator 0 with input 0 and
 * integrator 1 with input 1. A clamp on an input then holds its own integrator alone, as on a PID.
 * An integrator whose input is free takes its whole step, so a free channel settles with no error
 * while another input stays on its limit with its reference out of reach. The pairing is the usual
 * loop pairing of decentralized control: pair each integrator with the input that moves its output
 * most (the relative gain array, or the plant's own channels). Left out, the clamps go to every
 * integrator through the pseudo-inverse (see Algorithm). An input out of range or listed twice, or
 * one its integrator does not move, is refused with `DesignStatus::bad_index_lists`.
 *
 * @par Reference weight
 * The law also tracks `y_ref` in feedforward: `u = u* − K·[x − x*; ξ]`, where `(x*, u*)` is the
 * steady state that holds the integrated outputs at `.reference_weight` times `y_ref`. The
 * integrators then carry the loads and what the model misses, not the reference. The feedforward is
 * outside the loop, so the poles, the margins, and the rejection of a load are the same at any
 * weight, and the outputs settle at `y_ref` at any weight. A step in `y_ref` steps the command at
 * once by the weight times the feedforward gain. A weight below 1 softens that step and leaves the
 * rest to the integrators, and 0 is MATLAB®'s `lqi`: the weight is a PID's setpoint weight `b`. The weight is folded into the target's map, so
 * it adds no multiplication to the tick, and an exact 0 in a `constexpr` design costs its `Law` no
 * code and no RAM. A weight that is not finite is refused with `DesignStatus::invalid_parameter`.
 *
 * Beside a `TrackedOutputs` with an output in feedforward alone, a `.reference_weight` below 1
 * leaves out only the part of the feedforward that the integrators can supply, so that output also
 * settles at `y_ref` at any weight. That part depends on the designed gain. With a weight other
 * than 1, retune such a law with a redesign, `set_gains(res)`, since `set_gains(K)` alone leaves an
 * offset on that output.
 *
 * @par Inside a template, with Clang
 * Inside a template, Clang (18 to 23 at least) deduces nothing from a `.Q` set to a literal or a
 * constant (llvm/llvm-project#114870). `IntegralAction{.Q = 80.0}` is then an `IntegralAction<>`,
 * and the design does not compile. Declare the option outside the template and pass it in, which
 * works with every field, `.outputs` and `.paired_inputs` included:
 * `constexpr design::IntegralAction kIntegral{.Q = 80.0, .paired_inputs = {1}};`. A `.Q` that
 * depends on the template's arguments deduces where it is. Without a list, naming the type of `.Q`
 * works too: `IntegralAction<double>{.Q = 80.0}`, and with `.integral_max` in its place,
 * `IntegralAction<Unset, double, 0, double>{.integral_max = 0.004}`: `.Q` left out, the scalar of the
 * limits, no list of outputs, and the type of `.integral_max`. Other options deduced from their fields have the
 * same limitation (docs/known_limitations.md).
 *
 * @par Algorithm
 * Conditional integration decides per input. The step of the integrators pushes the inputs by
 * @f$ (\partial u / \partial \xi)\, T_s e @f$. Where that push drives an input further past its
 * clamp, it is cut by the amount the command was already past it, down to nothing. A push away from
 * the clamp, or on an input that no clamp cut, is kept whole, so a limit on one input does not hold
 * a channel whose input is free. What the inputs keep goes back to the integrators through
 * @f$ (\partial u / \partial \xi)^{+} @f$, and a direction of `ξ` that no input sees keeps its
 * whole step.
 *
 * A command that the error holds on its limit then rests there, and what the integrators already
 * hold is never given up. With every push cut to nothing, `ξ` does not move. With one integrator
 * and one input, the integrator never moves against its error. With several, one may, to keep the
 * push on the free inputs whole. An input held on its limit for good leaves an error on a free
 * channel, the gain's own coupling of the held channel's error: with two channels,
 * @f$ e_1 = -(J_{10}/J_{11})\, e_0 @f$ for @f$ J = \partial u / \partial \xi @f$. Back-calculation
 * leaves the same error.
 *
 * Back-calculation moves the integrators by
 * @f[
 *   \xi \leftarrow \xi + T_s\, e + \min\!\left(\tfrac{T_s}{T_t}, 1\right)
 *   \left(\tfrac{\partial u}{\partial \xi}\right)^{+} \left(u_{\text{applied}} - u_{\text{asked}}\right),
 * @f]
 * where @f$ T_t @f$ is the tracking time. The pseudo-inverse spreads the excess over the
 * integrators by least squares, which for one integrator is the PID's back-calculation. A tracking
 * time up to @f$ T_s @f$ takes back the whole excess each tick, so the integrators track the clamp.
 * A longer one takes back a share of it. The share is capped at 1: a larger one would overshoot the
 * command the actuator can reach, and above 2 it would diverge.
 *
 * With `.paired_inputs`, conditional integration clips integrator `i`'s step @f$ T_s e_i @f$ by its
 * input's excess over @f$ J_{ji} @f$, between 0 and the step, and back-calculation takes that share
 * back from it alone. As on a PID, an integrator never moves against its error, so the other
 * integrators' steps can leave a held input's command past its limit, by their share of it, which
 * it has to come back through when the clamp lets go. A weak pairing, a small @f$ J_{ji} @f$, still
 * holds its integrator whenever its input is cut, and leaves more of the command to the others. An
 * input paired with no integrator holds none. A move limit's cut is an excess like the actuator's,
 * taken off the same integrator. A handover (`track()`) still preloads the integrators through
 * @f$ (\partial u / \partial \xi)^{+} @f$, which meets the command it takes over. A pairing whose
 * @f$ J_{ji} @f$ is at rounding of its row's largest entry is refused.
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation and conditional
 *      integration
 * @tparam TQ Type of Q: a floating-point scalar for one integrator, an NI × NI Matrix, or Unset where integral_max is given
 * @tparam T  Scalar type for limits and tracking_time
 * @tparam NL Number of outputs listed in .outputs (NI, or 0 to integrate every tracked output)
 * @tparam TE Type of integral_max: a floating-point scalar for one integrator, a ColVec of NI, or Unset where Q is given
 * @tparam NP Number of inputs listed in .paired_inputs (NI, or 0 for no pairing)
 */
template<typename TQ = Unset, typename T = detail::scalar_of_t<TQ>, size_t NL = 0, typename TE = Unset, size_t NP = 0>
struct IntegralAction {
    using option_kind = kind::IntegralAction;                      ///< Design option kind
    static constexpr size_t NI = detail::integral_count<TQ, TE>(); ///< Number of integrators
    static constexpr size_t listed = NL;                           ///< Number of outputs listed in .outputs (0 = all tracked outputs)
    static constexpr size_t paired = NP;                           ///< Number of inputs listed in .paired_inputs (0 = no pairing)

    TQ Q{};            ///< Cost weight on the integral state ξ ≈ ∫(y_ref − y) dt, positive definite: a scalar for one integrator, a square Matrix for more
    TE integral_max{}; ///< Largest acceptable ξ of each integrator [units of y·s], weighted Q = diag(1/integral_max²): a scalar for one, a ColVec for more

    // Sized from TQ and TE, not NI: clang's deduction cannot read a member of the primary through the specialization.
    /** @brief Per-integrator bounds on ξ in units of ∫e dt (default: unbounded). */
    damp::type_identity_t<Bounds<detail::integral_count<TQ, TE>(), T>> limits{};

    damp::type_identity_t<T> tracking_time{};     ///< Back-calculation tracking time T_t [s], ≥ 0 (default 0: conditional integration)
    damp::type_identity_t<T> reference_weight{1}; ///< Share of y_ref's steady-state feedforward in the command, finite: 1 (default) all of it, 0 none, the integrators alone

    // Arrays, so bare braces give NL and NP; last, as a CustomDisturbance's, so the other fields sit
    // where the specializations without them have them.
    size_t outputs[NL]{};       ///< Zero-based indices of the integrated outputs of y = C·x + D·u, one per integrator (left out: every tracked output, in order)
    size_t paired_inputs[NP]{}; ///< Zero-based index of the input paired with each integrator, each input at most once (left out: no pairing)
};

/** @brief Integral action on every tracked output, in order, one integrator each, paired with inputs. */
template<typename TQ, typename T, typename TE, size_t NP>
struct IntegralAction<TQ, T, 0, TE, NP> {
    using option_kind = kind::IntegralAction;                      ///< Design option kind
    static constexpr size_t NI = detail::integral_count<TQ, TE>(); ///< Number of integrators
    static constexpr size_t listed = 0;                            ///< Number of outputs listed in .outputs (0 = all tracked outputs)
    static constexpr size_t paired = NP;                           ///< Number of inputs listed in .paired_inputs (0 = no pairing)

    TQ Q{};            ///< Cost weight on the integral state ξ ≈ ∫(y_ref − y) dt, positive definite: a scalar for one integrator, a square Matrix for more
    TE integral_max{}; ///< Largest acceptable ξ of each integrator [units of y·s], weighted Q = diag(1/integral_max²): a scalar for one, a ColVec for more

    // Sized from TQ and TE, not NI: clang's deduction cannot read a member of the primary through the specialization.
    /** @brief Per-integrator bounds on ξ in units of ∫e dt (default: unbounded). */
    damp::type_identity_t<Bounds<detail::integral_count<TQ, TE>(), T>> limits{};

    damp::type_identity_t<T> tracking_time{};     ///< Back-calculation tracking time T_t [s], ≥ 0 (default 0: conditional integration)
    damp::type_identity_t<T> reference_weight{1}; ///< Share of y_ref's steady-state feedforward in the command, finite: 1 (default) all of it, 0 none, the integrators alone

    size_t paired_inputs[NP]{}; ///< Zero-based index of the input paired with each integrator, each input at most once (left out: no pairing)
};

/** @brief Integral action on the outputs it lists, with no pairing. */
template<typename TQ, typename T, size_t NL, typename TE>
struct IntegralAction<TQ, T, NL, TE, 0> {
    using option_kind = kind::IntegralAction;                      ///< Design option kind
    static constexpr size_t NI = detail::integral_count<TQ, TE>(); ///< Number of integrators
    static constexpr size_t listed = NL;                           ///< Number of outputs listed in .outputs (0 = all tracked outputs)
    static constexpr size_t paired = 0;                            ///< Number of inputs listed in .paired_inputs (0 = no pairing)

    TQ Q{};            ///< Cost weight on the integral state ξ ≈ ∫(y_ref − y) dt, positive definite: a scalar for one integrator, a square Matrix for more
    TE integral_max{}; ///< Largest acceptable ξ of each integrator [units of y·s], weighted Q = diag(1/integral_max²): a scalar for one, a ColVec for more

    // Sized from TQ and TE, not NI: clang's deduction cannot read a member of the primary through the specialization.
    /** @brief Per-integrator bounds on ξ in units of ∫e dt (default: unbounded). */
    damp::type_identity_t<Bounds<detail::integral_count<TQ, TE>(), T>> limits{};

    damp::type_identity_t<T> tracking_time{};     ///< Back-calculation tracking time T_t [s], ≥ 0 (default 0: conditional integration)
    damp::type_identity_t<T> reference_weight{1}; ///< Share of y_ref's steady-state feedforward in the command, finite: 1 (default) all of it, 0 none, the integrators alone

    size_t outputs[NL]{}; ///< Zero-based indices of the integrated outputs of y = C·x + D·u, one per integrator (left out: every tracked output, in order)
};

/** @brief Integral action on every tracked output, in order, one integrator each: no list and no pairing. */
template<typename TQ, typename T, typename TE>
struct IntegralAction<TQ, T, 0, TE, 0> {
    using option_kind = kind::IntegralAction;                      ///< Design option kind
    static constexpr size_t NI = detail::integral_count<TQ, TE>(); ///< Number of integrators
    static constexpr size_t listed = 0;                            ///< Number of outputs listed in .outputs (0 = all tracked outputs)
    static constexpr size_t paired = 0;                            ///< Number of inputs listed in .paired_inputs (0 = no pairing)

    TQ Q{};            ///< Cost weight on the integral state ξ ≈ ∫(y_ref − y) dt, positive definite: a scalar for one integrator, a square Matrix for more
    TE integral_max{}; ///< Largest acceptable ξ of each integrator [units of y·s], weighted Q = diag(1/integral_max²): a scalar for one, a ColVec for more

    // Sized from TQ and TE, not NI: clang's deduction cannot read a member of the primary through the specialization.
    /** @brief Per-integrator bounds on ξ in units of ∫e dt (default: unbounded). */
    damp::type_identity_t<Bounds<detail::integral_count<TQ, TE>(), T>> limits{};

    damp::type_identity_t<T> tracking_time{};     ///< Back-calculation tracking time T_t [s], ≥ 0 (default 0: conditional integration)
    damp::type_identity_t<T> reference_weight{1}; ///< Share of y_ref's steady-state feedforward in the command, finite: 1 (default) all of it, 0 none, the integrators alone
};


/**
 * @brief The integral action of a design: the integrated outputs, their maps of the state and the
 *        input, the per-sample step, and the maps the anti-windup moves the integrators through.
 *
 * The anti-windup moves ξ through `unwind`, (∂u/∂ξ)⁺: back-calculation per unit of a clamp's excess,
 * and conditional integration per unit of what the inputs keep. Conditional integration gives the
 * directions of ξ that no input sees their whole step, through the projector `unseen`, exactly 0
 * where ∂u/∂ξ has full column rank. With IntegralAction::paired_inputs both anti-windups move ξ
 * through `paired` in place of (∂u/∂ξ)⁺; without a pairing it is all 0.
 */
template<size_t NI, size_t NX, size_t NU, size_t NY, typename T = double>
struct IntegralDesign {
    Matrix<NI, NY, T> Ci{};     ///< The integrated outputs: e = y_ref − Ci·y, y = C·x + D·u
    Matrix<NI, NX, T> Ci_x{};   ///< Ci·C: the integrated outputs as a map of the plant state (what a law that measures its state integrates)
    Matrix<NI, NU, T> Ci_u{};   ///< Ci·D: the integrated outputs' feedthrough of the input applied over the period
    T                 step{1};  ///< Per-sample integrator gain: the design's Ts (xi += Ts·e ≈ ∫e dt)
    Matrix<NI, NU, T> unwind{}; ///< (∂u/∂ξ)⁺, the pseudo-inverse of −K on the integrators: the map the anti-windup moves ξ through
    Matrix<NI, NI, T> unseen{}; ///< I − (∂u/∂ξ)⁺·∂u/∂ξ, the projector on the directions of ξ no input sees
    Matrix<NI, NU, T> paired{}; ///< 1/(∂u/∂ξ)ⱼᵢ at (i, j) for the input j paired with integrator i (IntegralAction::paired_inputs)

    /** @brief The same integral action in the scalar U. */
    template<typename U>
    [[nodiscard]] constexpr IntegralDesign<NI, NX, NU, NY, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct StateFeedbackResult
 * @brief Holds a state-feedback design: the gain, and the parts the law's options add.
 *
 * Its shape (LqShape) and scalar are the runtime's: StateFeedback deduces them from it, and so does the
 * name of its kind, LQR, LQI, LQG, LQGI, or ADRC for design::adrc's (its shape's family, LqFamily::adrc), which refuses another kind's. The gain is on the law's
 * state [x; xi]: the plant, then the integrators (NI > 0).
 *
 * With an operating point (a linearization as the plant, or an OperatingPoint option) the gain,
 * the filter, and the target are the deviation model's, and the law works in absolute units: x, y,
 * and y_ref in, u out, x − x_op, y − y_op, and u_op + δu formed inside (StateFeedback).
 *
 * With a MeasuredDisturbance (NM > 0) the target is the steady state under it: target_d is [x_t; u_t]
 * per unit [d̂; d], the filter's disturbance then the measured one. A regulator's (NZ = 0) holds every
 * output at 0 under d and has no target_y_ref. The filter takes d as a known input after u: its model's
 * B is [B, B_d].
 *
 * A design on a plant whose input arrives late (an InputDelay) is on the law's model
 * [x; v(k−1); …; v(k−NID)]: K, S, e, the integrated outputs, the filter's model, and the target
 * cover the delay states. A measured-state runtime holds them, a filter carries them.
 *
 * @tparam Shape    The sizes and parts (LqShape): states, inputs, integrators, outputs, held outputs,
 *                  input delay states, the filter's disturbance states (Observer's), measured
 *                  disturbances, move limits, the operating point's outputs, demand caps, and a
 *                  Handover's fade
 * @tparam T        Scalar
 * @tparam Observer The filter's design: an ObserverResult of any kind, or NoEstimator for a measured state
 *
 * @see "Optimal Control" (Anderson & Moore, 1990), §4 and §8
 */
template<LqShape Shape, typename T = double, typename Observer = NoEstimator>
struct [[nodiscard]] StateFeedbackResult {
private:
    // the shape's sizes, by the names the body reads
    static constexpr size_t NX = Shape.nx;
    static constexpr size_t NU = Shape.nu;
    static constexpr size_t NI = Shape.ni;
    static constexpr size_t NY = Shape.ny;
    static constexpr size_t NZ = Shape.nz;
    static constexpr size_t NID = Shape.nid;
    static constexpr size_t NM = Shape.nm;
    static constexpr size_t NDU = Shape.ndu;
    static constexpr size_t NYP = Shape.nyp;
    static constexpr size_t NC = Shape.nc;

public:
    // the filter
    using Filter = detail::estimator_traits<detail::lq_estimator_t<Observer, T>>;
    static constexpr bool kEstimated = Filter::present; ///< A filter estimates the state

    // the sizes
    static constexpr size_t kStates = NX;                         ///< Plant states
    static constexpr size_t kInputs = NU;                         ///< Inputs
    static constexpr size_t kInputDelays = NID;                   ///< Input delay states per input
    static constexpr size_t kReferences = Shape.nr();             ///< The reference y_ref: the tracked outputs (0: none)
    static constexpr size_t NXL = Shape.nxl();                    ///< The law's model: the plant, then its delay states
    static constexpr size_t NK = Shape.nk();                      ///< The gain's state: the law's model and the integrators
    static constexpr size_t ND = Filter::ND;                      ///< Disturbance states of the filter
    static constexpr size_t NXE = kEstimated ? Filter::NXE : NXL; ///< The filter's model before d: the law's, then the delay states of late readings

    static_assert(ND == Shape.nd, "The shape's nd is the filter's disturbance states.");

    // what the law has
    static constexpr bool kIntegral = NI > 0;                          ///< The law has integral action
    static constexpr bool kTarget = (NZ > 0) || (NM > 0);              ///< The law has a steady-state target: held outputs, or a measured disturbance
    static constexpr bool kPoint = NYP > 0;                            ///< The design runs about an operating point
    static constexpr bool kSelected = kIntegral && NI < kReferences;   ///< The integrators are on some of the tracked outputs: `integrated_entries` says which
    static constexpr bool kPointReference = kPoint && kReferences > 0; ///< y_ref reads an offset at the point (point_reference): a target's, or integrators on the measured state

    /** @brief The law fades the mismatch after a track (Handover). */
    static constexpr bool kHandover = detail::has(Shape.parts, Holds::handover);

    // the parts' types: each empty where the design has no such part
    using Integral = detail::maybe<kIntegral, IntegralDesign<NI, NXL, NU, NY, T>, detail::LqSlot::design_integral>;
    using Target = detail::maybe<
        kTarget, detail::SteadyStateTargetResult<NXE, NU, ND + NM, NZ, T, detail::part_if(kPoint, detail::TargetParts::point)>, detail::LqSlot::design_target>;
    using TrackingTime = detail::maybe<kIntegral, T, detail::LqSlot::design_tracking_time>;
    using FadeTime = detail::maybe<kHandover, T, detail::LqSlot::design_fade_time>;
    using Point = detail::maybe<kPoint, OperatingPoint<NX, NU, NYP, T>, detail::LqSlot::design_point>;
    using PointMap = detail::maybe<kPointReference, Matrix<kReferences, NYP, T>, detail::LqSlot::design_point_map>;
    using Integrated = detail::maybe<kSelected, damp::array<size_t, NI>, detail::LqSlot::design_integrated>;
    using AdrcGains = detail::maybe<Shape.family == LqFamily::adrc, ADRCGains<T>, detail::LqSlot::design_adrc_gains>;

    // ---- members ------------------------------------------------------------------------

    Matrix<NU, NK, T>                 K{};                                 ///< Feedback gain u = −K·[x; v; ξ] (plant, delay states, integrators): optimal for LQRCost, placed for Poles, or a Gain's own
    Matrix<NK, NK, T>                 S{};                                 ///< Riccati solution, positive semidefinite (zero for Poles or a Gain)
    damp::array<damp::complex<T>, NK> e{};                                 ///< Closed-loop poles of the controller model (z-plane when Ts > 0, s-plane when Ts = 0)
    bool                              success{false};                      ///< True when status is DesignStatus::ok
    DesignStatus                      status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the first failure encountered (gain, limits, observer, or target)
    T                                 Ts{0};                               ///< Sample period [s]: 0 for continuous-time analysis (e in s-plane), > 0 for discrete-time

    [[no_unique_address]] Observer     observer{};           ///< Observer design result (ObserverResult) when KalmanNoise, ObserverPoles, or ObserverGain is provided, else empty NoEstimator
    [[no_unique_address]] Integral     integral{};           ///< Integral-action matrices (Ci, Ci·C, Ci·D, step, anti-windup maps), with an IntegralAction
    [[no_unique_address]] Target       target{};             ///< Steady-state target maps from y_ref and d to [x_t; u_t], with tracked outputs or a MeasuredDisturbance (absolute around an operating point)
    [[no_unique_address]] TrackingTime tracking_time{};      ///< Back-calculation tracking time of the integrators [s], from IntegralAction::tracking_time (with an IntegralAction; default 0)
    [[no_unique_address]] FadeTime     fade_time{};          ///< Handover fade time constant [s] from Handover::fade_time (when Handover is provided)
    [[no_unique_address]] Point        operating_point{};    ///< Operating point (x, u, y) of a design about one (y defaults to C·x + D·u if omitted); the runtime operates in absolute units around it
    [[no_unique_address]] PointMap     reference_map{};      ///< Map from y to y_ref's outputs (the target's, or the integrated ones on a measured state): y_ref at the point, on a law with y_ref
    [[no_unique_address]] Integrated   integrated_entries{}; ///< Index into y_ref read by each integrator in order (present when IntegralAction covers a strict subset of tracked outputs)
    [[no_unique_address]] AdrcGains    adrc_gains{};         ///< design::adrc's ωc, ωo, and b₀ as designed, b₀ the plant's where it was left at 0 (an ADRC's result alone)

    /** @brief Initial runtime limits (actuator, actuator_rate, integral, demand, disturbance; default unbounded, demand limit off). */
    StateFeedbackLimits<detail::lq_limits_shape<Shape>, T> limits{};

    // ---- status and scalar --------------------------------------------------------------

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in the scalar `U`: `res.as<float>()` for the embedded runtime. */
    template<typename U>
    constexpr StateFeedbackResult<Shape, U, typename Observer::template as_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }

    // ---- the gain's blocks --------------------------------------------------------------

    /** @brief K's columns on the plant's states x (NU × NX): u = −state_gain()·x − … */
    constexpr Matrix<NU, NX, T> state_gain() const { return mat::block<NU, NX>(K, 0, 0); }

    /**
     * @brief K's columns on the delay states v(k−1) … v(k−NID) of a plant whose input arrives late
     *        (an InputDelay): the commands sent that have not reached it yet (NU × NID·NU; NID > 0).
     */
    constexpr Matrix<NU, NID * NU, T> delay_gain() const
        requires(NID > 0)
    {
        return mat::block<NU, NID * NU>(K, 0, NX);
    }

    /** @brief K's columns on the integrators ξ (NU × NI; NI > 0). */
    constexpr Matrix<NU, NI, T> integral_gain() const
        requires(kIntegral)
    {
        return mat::block<NU, NI>(K, 0, NXL);
    }

    /** @brief The gain on y_ref the target gives, F = T_ur + K·T_xr (no column where the target holds no y_ref). */
    constexpr Matrix<NU, NZ, T> reference_gain() const {
        if constexpr (NZ == 0) {
            return {};
        } else {
            const Matrix<NXL, NZ, T> Tx = mat::block<NXL, NZ>(target.target_y_ref, 0, 0);
            const Matrix<NU, NZ, T>  Tu = mat::block<NU, NZ>(target.target_y_ref, NXE, 0);
            return Tu + (mat::block<NU, NXL>(K, 0, 0) * Tx);
        }
    }

    // ---- the closed loop and its state-space forms --------------------------------------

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
     * @brief The law as a discrete state-space block from [y_ref; y] to u, what design::close_loop and the
     *        margins close on the plant
     *
     * The realization of the runtime's tick, by the law's features, y_ref the references it takes (kReferences of
     * them, none for a regulator) and y what it reads:
     *
     * | Law | State | Inputs | Output |
     * | --- | --- | --- | --- |
     * | measured state | none | [y_ref; x] | u = F y_ref − Kx |
     * | measured state, integrators | ξ | [y_ref; x] | u |
     * | filter | x̂(k\|k) − M·y | [y_ref; y] | u |
     * | filter, disturbance model | [x̂(k\|k); d̂(k\|k)] − M·y | [y_ref; y] | u |
     * | filter, integrators | [x̂(k\|k−1); ξ; u_prev] | [y_ref; y] | u |
     * | filter, integrators, disturbance model | [x̂(k\|k−1); d̂(k\|k−1); ξ; u_prev] | [y_ref; y] | u |
     *
     * With input delay states, x is the law's model [x; v(k−1); …], the state of the delayed plant the
     * loop closes on. With late readings (an OutputDelay) x̂ is the filter's model, their delay states
     * after the law's: the filter carries them and the gain reads none of them, as the runtime's.
     *
     * With integrators, @f$ u = -K_x x - K_i \xi @f$ reads the current ξ, then
     * @f$ \xi \leftarrow \xi + h(y_{\mathrm{ref}} - C_i (C x + D u)) @f$ (h = integral.step), the measurement
     * less the feedthrough of the input it was taken under standing in for C x with a filter, and y_ref
     * its integrated entries. With a
     * filter it is the current estimator: predict with the last command, the measurement update with
     * the innovation gain M (ObserverResult::M), then the law.
     *
     * A steady-state target folds into the gains. For the outputs it holds at y_ref (a TrackedOutputs's, or
     * a disturbance model's) and the estimate d̂ it is @f$ x_t = T_{xr} y_{\mathrm{ref}} + T_{xd} \hat d @f$ and
     * @f$ u_t = T_{ur} y_{\mathrm{ref}} + T_{ud} \hat d @f$ (SteadyStateTargetResult::target_y_ref, target_d), so the law
     * @f$ u = u_t - K (\hat x - x_t) @f$ has the reference gain @f$ F = T_{ur} + K T_{xr} @f$ and, on
     * [x̂; d̂], the gain @f$ [K,\; -(T_{ud} + K T_{xd})] @f$. The block closes on any plant its y is
     * read from, one with another delay among them. It is the law within its limits: the limits on the
     * command, its move and the integrators, and the demand limit, are not part of it. A measured
     * disturbance (NM > 0) is a feedforward outside it: the block is the law at d = 0, its filter on
     * the plant's inputs alone. About an operating point it is the law in deviations from it: u − u_op
     * from y_ref and y less their values there.
     */
    [[nodiscard]] constexpr auto to_state_space() const {
        if constexpr (!kEstimated && NI == 0) {
            return StateSpace{.A = Matrix<0, 0, T>{}, .B = Matrix<0, NZ + NXL, T>{}, .C = Matrix<NU, 0, T>{}, .D = law_gain(), .Ts = Ts};
        } else if constexpr (!kEstimated) {
            return integral_ss();
        } else if constexpr (NI == 0) {
            const auto sys = detail::commanded_model<NU>(observer.sys);
            return detail::estimator_law<NY>(
                detail::current_estimator(sys.A, sys.B, sys.C, sys.D, observer.M, Ts),
                Matrix<NU, NXE + ND, T>(-filter_gain()),
                reference_gain(),
                Matrix<NU, 0, T>{}
            );
        } else {
            return integral_estimator_ss();
        }
    }

private:
    /**
     * @brief The law with integrators on a measured state: u = C_c ξ + D_c [y_ref; x], C_c = −K_i,
     *        D_c = [0, −K_x], and ξ ← ξ + h·(y_ref − Ci·C·x − Ci·D·u): A_c = I − h·Ci·D·C_c,
     *        B_c = [hI, −h·Ci·C] − h·Ci·D·D_c.
     */
    [[nodiscard]] constexpr StateSpace<NI, kReferences + NXL, NU, T> integral_ss() const {
        const T                          h = integral.step;
        const Matrix<NU, NI, T>          Cc = -mat::block<NU, NI>(K, 0, NXL);
        Matrix<NU, kReferences + NXL, T> Dc{};
        mat::block<NU, NXL>(Dc, 0, kReferences) = -mat::block<NU, NXL>(K, 0, 0);
        if constexpr (NZ > 0) {
            mat::block<NU, kReferences>(Dc, 0, 0) = reference_gain(); // y_ref's feedforward
        }
        Matrix<NI, kReferences + NXL, T> Bc{};
        mat::block<NI, kReferences>(Bc, 0, 0) = integrated_map() * h;
        mat::block<NI, NXL>(Bc, 0, kReferences) = -integral.Ci_x * h;
        const Matrix<NI, NU, T> hCiD = integral.Ci_u * h;
        const Matrix<NI, NI, T> Ac = Matrix<NI, NI, T>::identity() - (hCiD * Cc);
        return {.A = Ac, .B = Matrix<NI, kReferences + NXL, T>(Bc - (hCiD * Dc)), .C = Cc, .D = Dc, .Ts = Ts};
    }

    /** @brief The integrators' references as a map of y_ref: a 1 per row at its entry (integrated_entries), or y_ref itself, one integrator per reference. */
    constexpr Matrix<NI, kReferences, T> integrated_map() const {
        if constexpr (kSelected) {
            Matrix<NI, kReferences, T> map{};
            for (size_t i = 0; i < NI; ++i) {
                map(i, integrated_entries[i]) = T{1};
            }
            return map;
        } else {
            return Matrix<NI, kReferences, T>::identity();
        }
    }

    /**
     * @brief The gain on the filter's state [x̂; ŵ; d̂]: K on the law's model, none on the late readings'
     *        delay states ŵ, and with a disturbance model −(T_u + K T_x) on d̂, the target's at y_ref = 0 folded in.
     */
    constexpr Matrix<NU, NXE + ND, T> filter_gain() const {
        if constexpr (NXE == NXL && ND == 0 && NI == 0) {
            return K;
        } else {
            Matrix<NU, NXE + ND, T>  Ks{};
            const Matrix<NU, NXL, T> Kl = mat::block<NU, NXL>(K, 0, 0);
            mat::block<NU, NXL>(Ks, 0, 0) = Kl;
            if constexpr (ND > 0) {
                const Matrix<NXL, ND, T> Tx = mat::block<NXL, ND>(target.target_d, 0, 0);
                const Matrix<NU, ND, T>  Tu = mat::block<NU, ND>(target.target_d, NXE, 0);
                mat::block<NU, ND>(Ks, 0, NXE) = -(Tu + (Kl * Tx));
            }
            return Ks;
        }
    }

    /** @brief The static law on a measured state, [F, −K]. */
    constexpr Matrix<NU, NZ + NXL, T> law_gain() const {
        if constexpr (NZ == 0) {
            return -K;
        } else {
            return hcat(reference_gain(), Matrix<NU, NXL, T>(-K));
        }
    }

    /**
     * @brief The current-estimator law with integrators: the state is [x̂(k|k−1); ξ; u_prev], x̂ on the
     *        filter's model (the late readings' delay states after the law's, none of them read by
     *        the gain, and d̂ at the end with a disturbance model, its gain the target's: filter_gain()), the
     *        inputs [y_ref; y] (to_state_space()).
     */
    [[nodiscard]] constexpr StateSpace<NXE + ND + NI + NU, kReferences + NY, NU, T> integral_estimator_ss() const {
        constexpr size_t        NF = NXE + ND;
        constexpr size_t        NS = NF + NI + NU;
        const auto              sys = detail::commanded_model<NU>(observer.sys);
        const auto&             M = observer.M;
        const auto              Kx = filter_gain();
        const Matrix<NU, NI, T> Ki = mat::block<NU, NI>(K, 0, NXL);
        const auto              ImMC = Matrix<NF, NF, T>::identity() - (M * sys.C);
        const auto              MD = M * sys.D;
        const auto              KxImMC = Kx * ImMC;
        const auto              AmBKx = sys.A - (sys.B * Kx);
        const auto              KxM = Kx * M;
        const T                 h = integral.step;

        Matrix<NS, NS, T> Ac{};
        mat::block<NF, NF>(Ac, 0, 0) = AmBKx * ImMC;
        mat::block<NF, NI>(Ac, 0, NF) = -(sys.B * Ki);
        mat::block<NF, NU>(Ac, 0, NF + NI) = -(AmBKx * MD);
        mat::block<NI, NI>(Ac, NF, NF) = Matrix<NI, NI, T>::identity();
        mat::block<NU, NF>(Ac, NF + NI, 0) = -KxImMC;
        mat::block<NU, NI>(Ac, NF + NI, NF) = -Ki;
        mat::block<NU, NU>(Ac, NF + NI, NF + NI) = Kx * MD;
        Matrix<NS, kReferences + NY, T> Bc{};
        mat::block<NI, kReferences>(Bc, NF, 0) = integrated_map() * h;
        mat::block<NF, NY>(Bc, 0, kReferences) = AmBKx * M;
        mat::block<NI, NY>(Bc, NF, kReferences) = -integral.Ci * h;
        mat::block<NU, NY>(Bc, NF + NI, kReferences) = -KxM;
        Matrix<NU, NS, T> Cc{};
        mat::block<NU, NF>(Cc, 0, 0) = -KxImMC;
        mat::block<NU, NI>(Cc, 0, NF) = -Ki;
        mat::block<NU, NU>(Cc, 0, NF + NI) = Kx * MD;
        Matrix<NU, kReferences + NY, T> Dc{};
        mat::block<NU, NY>(Dc, 0, kReferences) = -KxM;
        if constexpr (NZ > 0) { // y_ref's feedforward, in the command and so in x̂ and the input remembered
            const Matrix<NU, NZ, T> Nr = reference_gain();
            mat::block<NU, kReferences>(Dc, 0, 0) = Nr;
            mat::block<NF, kReferences>(Bc, 0, 0) = sys.B * Nr;
            mat::block<NU, kReferences>(Bc, NF + NI, 0) = Nr;
        }
        //! ξ ← ξ + h·(y_ref − Ci·y + Ci·D·u_prev − Ci·D·u): the measurement less the feedthrough of the
        //! input it was taken under, then the feedthrough of the input the law applies, u = C_c s + D_c [y_ref; y].
        const Matrix<NI, NU, T> hCiD = integral.Ci_u * h;
        mat::block<NI, NU>(Ac, NF, NF + NI) = hCiD;
        const Matrix<NI, NS, T>               fed_a = hCiD * Cc;
        const Matrix<NI, kReferences + NY, T> fed_b = hCiD * Dc;
        for (size_t i = 0; i < NI; ++i) {
            for (size_t j = 0; j < NS; ++j) {
                Ac(NF + i, j) -= fed_a(i, j);
            }
            for (size_t j = 0; j < kReferences + NY; ++j) {
                Bc(NF + i, j) -= fed_b(i, j);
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
template<LqShape S, typename T, typename Observer>
struct is_state_feedback_result<design::StateFeedbackResult<S, T, Observer>> : damp::true_type {};

/** @brief An LQ law reads its filter's estimate as it is: its filter, on a `constexpr` design's store too, holds no anchor (lq_estimator_t). */
template<LqShape S, typename T, typename Observer>
inline constexpr bool law_anchors_filter<design::StateFeedbackResult<S, T, Observer>> = false;

/**
 * @brief A StateFeedbackResult of any sizes, or one with its margins (design::WithMargins): what
 *        StateFeedback's constructor takes, so a parameter added to the result does not reach the
 *        constructor's signature.
 */
template<typename R>
concept state_feedback_result = is_state_feedback_result<typename design_type_of<R>::type>::value;

} // namespace detail

} // namespace damp
