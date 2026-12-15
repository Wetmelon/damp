// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private: a public header that exports it provides its names

/**
 * @file lq_law.hpp
 * @brief Law<kRes, T> of an LQ design: the StateFeedback of the design's kind, on the nonzeros of
 *        a `constexpr` design's matrices (members, or constants of the type) or on dense members
 *
 * state_feedback_runtime.hpp specializes detail::lq_runtime for the designs StateFeedback runs.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/masked_gains.hpp"
#include "damp/controllers/law.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/** @brief The runtime an LQ design runs as, in the scalar @p T (specialized by state_feedback_runtime.hpp). */
template<typename R, typename T>
struct lq_runtime {};

/** @brief An LQ design: a result that has a runtime in lq_runtime. */
template<const auto& Res, typename T>
concept lq_design = requires { typename lq_runtime<detail::design_t<Res>, T>::type; };

} // namespace detail

/**
 * @brief Law<kRes, T> of an LQ design made at start-up: refused where it is constructed, with a message
 *        that names `Law<kRes, T>::Dense`, the runtime it runs as
 *
 * It has no structure and no constants to fold (detail::StartUpLaw): deploy it as
 * `Law<kRes, T>::Dense law{kRes.as<T>()};`.
 */
template<const auto& Res, typename T>
    requires detail::lq_design<Res, T>
struct Law<Res, T> : detail::StartUpLaw<Res, typename detail::lq_runtime<detail::design_t<Res>, T>::type> {};

namespace detail {

/**
 * @brief A design's demand limit @p D as constants of the type: what a Law<kRes, T> holds, in no
 *        storage. @p Box is the box the tick clamps into: D's own, or about an operating point D's
 *        less x_op on its state (detail::demand_box_about).
 */
template<const auto& D, const auto& Box>
struct ConstDemand {
    static constexpr bool   constant = true; ///< A constant of the type: set_limits takes only it
    static constexpr size_t state = D.state; ///< The state asked for (none: off)

    /** @brief Whether term @p j asks. */
    [[nodiscard]] static constexpr bool outer(size_t j) {
        return D.outer(j);
    }

    static constexpr auto lim = Box; ///< The most they may ask, as the tick clamps into it: a deviation from the operating point about one

    /** @brief The limit as a runtime that holds its matrices holds it, absolute: what limits() reports. */
    [[nodiscard]] static constexpr auto terms() {
        return D;
    }
};

/**
 * @brief A `constexpr` LQ design's matrices in the runtime's scalar: what the stores of its
 *        Law<kRes, T> and Law<kRes, T>::Tunable take their structure from (their exact zeros) and,
 *        for the constant one, their values
 */
template<const auto& Res, typename T>
struct LqMatrices {
    using Design = detail::design_t<Res>;                ///< The design's type: its constants say what it carries
    static constexpr auto design = Res.template as<T>(); ///< The design, in the runtime's scalar
    static constexpr auto kK = design.K;                 ///< K
    static constexpr auto kCi = [] {
        if constexpr (!Design::kIntegral) {
            return Matrix<0, 0, T>{};
        } else if constexpr (Design::kEstimated) {
            return design.integral.Ci; // on the measurement y
        } else {
            return design.integral.Ci_x; // on the measured state: Ci·C
        }
    }(); ///< The integrated outputs
    static constexpr auto kCiu = [] {
        if constexpr (Design::kIntegral) {
            return design.integral.Ci_u;
        } else {
            return Matrix<0, 0, T>{};
        }
    }(); ///< Their feedthrough
    static constexpr auto kUnwind = [] {
        if constexpr (Design::kIntegral) {
            return design.integral.unwind;
        } else {
            return Matrix<0, 0, T>{};
        }
    }(); ///< What back-calculation moves the integrators by
    static constexpr auto kUnseen = [] {
        if constexpr (Design::kIntegral) {
            return design.integral.unseen;
        } else {
            return Matrix<0, 0, T>{};
        }
    }(); ///< The integrators' directions no input sees, I − (∂u/∂ξ)⁺·∂u/∂ξ: all 0 where ∂u/∂ξ has full column rank
    static constexpr auto kTargetD = [] {
        if constexpr (Design::kTarget) {
            return design.target.target_d;
        } else {
            return Matrix<0, 0, T>{};
        }
    }(); ///< The target per unit d̂
    static constexpr auto kTargetR = [] {
        if constexpr (Design::kTarget) {
            return design.target.target_r;
        } else {
            return Matrix<0, 0, T>{};
        }
    }(); ///< The target per unit r
    static constexpr auto kTargetOffset = [] {
        if constexpr (Design::kTarget && Design::kPoint) {
            return Matrix<decltype(kTargetD)::rows(), 1, T>(design.target.offset);
        } else {
            return Matrix<0, 1, T>{};
        }
    }(); ///< The target's offset about the operating point (target_offset): what makes it absolute
    static constexpr auto kTargetReference = [] {
        if constexpr (requires { design.target.reference(0); }) {
            return Matrix<decltype(kTargetR)::cols(), 1, T>(design.target.reference);
        } else {
            return Matrix<0, 1, T>{};
        }
    }(); ///< r at the operating point, where the target anchors a filter (SteadyStateTargetResult::reference; empty otherwise)
    static constexpr auto kDemand = design.limits.demand;                        ///< The limit on what the outer terms ask of a state (off without one)
    static constexpr auto kDemandGains = demand_gains<Design::NXL>(kK, kDemand); ///< What the demand limit takes of K, per input: k_s and 1/k_s (0 where off, or where an input does not act)
    static constexpr auto kDemandBox = [] {
        if constexpr (Design::kPoint) {
            return demand_box_about(kDemand, design.operating_point.x);
        } else {
            return kDemand.lim;
        }
    }(); ///< The demand limit's box as the tick clamps into it: its ends, absolute, less the operating point's x on its state about one
    static constexpr bool kActuatorLimited = bounds_anything(design.limits.actuator); ///< The design bounds u: an ActuatorLimits that bounds something
    static constexpr bool kIntegralLimited = [] {
        if constexpr (Design::kIntegral) {
            return bounds_anything(design.limits.integral);
        } else {
            return false;
        }
    }(); ///< The design bounds its integrators: an IntegralAction with limits that bound something
    static constexpr bool kDisturbanceLimited = bounds_anything(design.limits.disturbance); ///< The design bounds d̂: a DisturbanceLimits that bounds something
    static constexpr T    kIntegratorStep = [] {
        if constexpr (Design::kIntegral) {
            return static_cast<T>(design.integral.step);
        } else {
            return T{1};
        }
    }(); ///< The integrators' per-sample gain, the design's Ts (1 without integrators)
    static constexpr T kTrackingTime = [] {
        if constexpr (Design::kIntegral) {
            return static_cast<T>(design.tracking_time);
        } else {
            return T{0};
        }
    }(); ///< [s] The integrators' tracking time, IntegralAction::tracking_time (0 without integrators)
    static constexpr T    kTrackingShare = tracking_share(kIntegratorStep, kTrackingTime); ///< The share of a clamp's excess back-calculation takes back per tick, min(Ts/T_t, 1) (0: conditional integration)
    static constexpr auto kMove = move_box(design.limits.actuator_rate, design.Ts);        ///< The box on one tick's move at T_s (empty without an ActuatorRateLimits)
    static constexpr T    kFadeDecay = [] {
        if constexpr (Design::kHandover) {
            return damp::exp(-design.Ts / design.fade_time);
        } else {
            return T{0};
        }
    }(); ///< The handover fade's factor per tick, exp(−Ts/fade_time) (0 without a Handover)
    static constexpr auto kPointX = [] {
        if constexpr (Design::kPoint && !Design::kEstimated) {
            return Matrix<Design::kStates, 1, T>(design.operating_point.x);
        } else {
            return Matrix<0, 1, T>{};
        }
    }(); ///< The operating point's x, on a measured state (a filter holds its own)
    static constexpr auto kPointU = [] {
        if constexpr (Design::kPoint) {
            return Matrix<Design::kInputs, 1, T>(design.operating_point.u);
        } else {
            return Matrix<0, 1, T>{};
        }
    }(); ///< The operating point's u
    static constexpr auto kPointR = [] {
        if constexpr (Design::kPointReference && Design::kIntegral) {
            return Matrix<Design::NR, 1, T>(point_reference<Design::kInputDelays>(design.reference_map, design.operating_point, design.integral.Ci_x, design.integral.Ci_u));
        } else if constexpr (Design::kPointReference && Design::ND == 0) {
            return Matrix<Design::NR, 1, T>(point_reference<Design::kInputDelays>(design.reference_map, design.operating_point, Matrix<0, Design::NXL, T>{}, Matrix<0, Design::kInputs, T>{}));
        } else {
            return Matrix<0, 1, T>{};
        }
    }(); ///< The reference at the point (point_reference): what a law takes off r, the integrators' on the measured state or a target's (none with a disturbance model, whose target holds it for its anchor: kTargetReference)
};

/**
 * @brief The store of a `constexpr` LQ design's Law<kRes, T>::Tunable: the nonzeros of each matrix its
 *        tick multiplies by, as members, every product masked by the design's zeros
 *
 * K, the integrated outputs and their feedthrough, and the target's maps hold the entries that
 * are not exactly 0 in the design, so a term the design does not have is no code and no storage.
 * set_gains replaces their values within that structure. The back-calculation map is dense: a new
 * K's pseudo-inverse need not keep the design's zeros. The projector on the integrators' directions
 * no input sees is on the design's structure: none, since every design's ∂u/∂ξ has full column rank,
 * so a set_gains whose K loses that rank is refused. The limits the design gives are members, as
 * on the dense runtime, and set_limits moves them; one it leaves out (an ActuatorLimits, an
 * IntegralAction's limits, a DisturbanceLimits, a DemandLimit) is no code and no storage, and
 * set_limits refuses to add it.
 */
template<const auto& Res, typename T>
struct MaskedGains : LqMatrices<Res, T> {
    using Matrices = LqMatrices<Res, T>;                                       ///< The design's matrices
    static constexpr bool constant = false;                                    ///< The values are members
    static constexpr bool checked = true;                                      ///< The design was checked where the Law is declared: valid() is true
    static constexpr bool actuator_limited = Matrices::kActuatorLimited;       ///< The box on u is held
    static constexpr bool integral_limited = Matrices::kIntegralLimited;       ///< The box on the integrators is held
    static constexpr bool disturbance_limited = Matrices::kDisturbanceLimited; ///< The box on d̂ is held

    template<size_t, size_t, typename>
    using K = MaskedOf<Matrices::kK>; ///< The gain
    template<size_t, size_t, typename>
    using Ci = MaskedOf<Matrices::kCi>; ///< The integrated outputs
    template<size_t, size_t, typename>
    using Ci_u = MaskedOf<Matrices::kCiu>; ///< Their feedthrough
    template<size_t R, size_t C, typename U>
    using Unwind = Matrix<R, C, U>; ///< What back-calculation moves the integrators by: dense, set_gains(K) recomputes it
    template<size_t, size_t, typename>
    using Unseen = MaskedOf<Matrices::kUnseen>; ///< The integrators' directions no input sees: on the design's structure (none at full column rank), set_gains(K) recomputes it within it
    template<size_t, size_t, typename>
    using TargetD = MaskedOf<Matrices::kTargetD>; ///< The target per unit d̂
    template<size_t, size_t, typename>
    using TargetR = MaskedOf<Matrices::kTargetR>; ///< The target per unit r
    template<size_t N, typename U>
    using TargetOffset = ColVec<N, U>; ///< The target's offset about the point: a member, which set_operating_point moves
    template<size_t N, typename U>
    using Demand = damp::conditional_t<Matrices::kDemand.state == detail::DemandTerms<N, U>::none, ConstDemand<Matrices::kDemand, Matrices::kDemandBox>, detail::DemandTerms<N, U>>; ///< The limit on what the outer terms ask of a state: a member where the design gives one, else off as a constant
    template<size_t N, typename U>
    using PointX = ColVec<N, U>; ///< The operating point's x: a member, which set_operating_point moves
    template<size_t N, typename U>
    using PointU = ColVec<N, U>; ///< The operating point's u
    template<size_t N, typename U>
    using PointR = ColVec<N, U>; ///< The reference at the point (point_reference): the integrators' on the measured state, or a target's
    template<size_t R, size_t C, typename U>
    using PointMap = Matrix<R, C, U>; ///< The reference's map of y
};

/**
 * @brief The store of a `constexpr` LQ design's Law<kRes, T>: the same structure, the
 *        nonzeros constants of the type
 *
 * Nothing of it takes RAM: every product reads the design's nonzeros as literals and has no term
 * for its zeros (detail::sparse_mul), and an entry of exactly 1 needs no multiply. The limits are
 * the design's too, constants of the type, and the law has no set_limits.
 */
template<const auto& Res, typename T>
struct ConstantGains : LqMatrices<Res, T> {
    using Matrices = LqMatrices<Res, T>;                                       ///< The design's matrices
    static constexpr bool constant = true;                                     ///< The matrices are constants of the type
    static constexpr bool checked = true;                                      ///< The design was checked where the Law is declared: valid() is true
    static constexpr bool actuator_limited = Matrices::kActuatorLimited;       ///< The box on u is held
    static constexpr bool integral_limited = Matrices::kIntegralLimited;       ///< The box on the integrators is held
    static constexpr bool disturbance_limited = Matrices::kDisturbanceLimited; ///< The box on d̂ is held

    template<size_t, size_t, typename>
    using K = ConstantMasked<Matrices::kK>; ///< The gain
    template<size_t, size_t, typename>
    using Ci = ConstantMasked<Matrices::kCi>; ///< The integrated outputs
    template<size_t, size_t, typename>
    using Ci_u = ConstantMasked<Matrices::kCiu>; ///< Their feedthrough
    template<size_t, size_t, typename>
    using Unwind = ConstantMasked<Matrices::kUnwind>; ///< What back-calculation moves the integrators by
    template<size_t, size_t, typename>
    using Unseen = ConstantMasked<Matrices::kUnseen>; ///< The integrators' directions no input sees: no code at full column rank
    template<size_t, size_t, typename>
    using TargetD = ConstantMasked<Matrices::kTargetD>; ///< The target per unit d̂
    template<size_t, size_t, typename>
    using TargetR = ConstantMasked<Matrices::kTargetR>; ///< The target per unit r
    /** @brief The target's stores about the point, which SteadyStateTarget reads by name: its offset and, where it anchors a filter, r at the point, constants of the type, an entry at 0 no code. */
    struct TargetPoint {
        using Offset = ConstantMasked<Matrices::kTargetOffset>;       ///< The target's offset about the point
        using Reference = ConstantMasked<Matrices::kTargetReference>; ///< The target's r at the point
    };
    template<size_t, typename>
    using TargetOffset = TargetPoint; ///< The target's offset about the point and its r there: constants of the type
    template<size_t, typename>
    using Demand = ConstDemand<Matrices::kDemand, Matrices::kDemandBox>; ///< The limit on what the outer terms ask of a state
    template<size_t, typename>
    using PointX = ConstantMasked<Matrices::kPointX>; ///< The operating point's x: constants of the type, an entry at 0 no code
    template<size_t, typename>
    using PointU = ConstantMasked<Matrices::kPointU>; ///< The operating point's u
    template<size_t, typename>
    using PointR = ConstantMasked<Matrices::kPointR>; ///< The reference at the point (point_reference): constants of the type
    template<size_t R, size_t C, typename U>
    using PointMap = Matrix<R, C, U>; ///< Unused: nothing moves the point of a Law<kRes, T>
};

/** @brief The filters of a `constexpr` design's Law and its ::Tunable: none for a measured state. */
template<const auto& Res, typename T, typename R = detail::design_t<Res>>
struct law_estimators {
    using masked = NoEstimator;   ///< Law<kRes, T>::Tunable's
    using constant = NoEstimator; ///< Law<kRes, T>'s
};

/** @brief A design with a filter, any kind, runs its FixedGainObserver on the design's nonzeros: NUK inputs, u and then a measured disturbance's. */
template<const auto& Res, typename T, size_t NX, size_t NU, typename U, size_t NI, size_t NY, size_t NXK, size_t NUK, size_t NW, size_t NV, size_t ND, typename Spec, auto OP, size_t NZ, size_t NID, size_t NM, size_t NDU, bool HO, size_t NYP>
struct law_estimators<Res, T, design::StateFeedbackResult<NX, NU, U, NI, NY, design::ObserverResult<NXK, NUK, NY, U, NW, NV, ND, Spec, OP>, NZ, NID, NM, NDU, HO, NYP>> {
    using masked = FixedGainObserver<NXK, NUK, NY, T, ND, MaskedObserver<Res, T, NXK - ND>>;     ///< Law<kRes, T>::Tunable's: the nonzeros as members
    using constant = FixedGainObserver<NXK, NUK, NY, T, ND, ConstantObserver<Res, T, NXK - ND>>; ///< Law<kRes, T>'s: the nonzeros as constants of the type
};

} // namespace detail

/**
 * @brief Law<kRes, T> of a `constexpr` LQ design: the StateFeedback of its kind on the nonzeros of
 *        the design's matrices, those and its limits constants of the type
 *
 * The structure is the design's: K, the integrated outputs, the target's maps and the filter's
 * model and gain hold the entries that are not exactly 0, and every product is masked by them
 * (detail::sparse_mul), so a zero is no code and no storage under any floating-point flags (a
 * delay state's column, a decoupled axis, a plant with an integrator, a measurement of a single
 * state). The nonzeros and the limits are constants of the type (detail::ConstantGains), in flash
 * and folded into the tick: no RAM for them and no set_gains or set_limits. A failed or
 * continuous design does not compile wherever the Law is declared, and nothing is assigned to it.
 *
 * Two spellings sit beside it:
 * - `Law<kRes, T>::Tunable`: the same structure with the values members (detail::MaskedGains):
 *   set_gains(K) retunes the gain and set_gains(res) installs a redesign of the same shape, each
 *   refused (false, nothing changed) when it needs a nonzero where the design has an exact 0, or an
 *   entry that is not finite; set_limits moves the limits the design gives.
 * - `Law<kRes, T>::Dense`: the StateFeedback on dense members, which any design of the same shape
 *   fits: a retune that needs a new nonzero, a member a redesign assigns,
 *   `Law<kRes, T>::Dense law{kRes.as<T>()};`.
 */
template<const auto& Res, typename T>
    requires(detail::lq_design<Res, T> && detail::constant_design<Res>)
struct Law<Res, T> : detail::ConstantLaw<Res, typename detail::lq_runtime<detail::design_t<Res>, T>::template on_store<typename detail::law_estimators<Res, T>::constant, detail::ConstantGains<Res, T>>> {
    using Tunable = detail::TunableLaw<Res, typename detail::lq_runtime<detail::design_t<Res>, T>::template on_store<typename detail::law_estimators<Res, T>::masked, detail::MaskedGains<Res, T>>>; ///< The same structure, its values members: set_gains and set_limits within it
    using Dense = detail::lq_runtime<detail::design_t<Res>, T>::type;                                                                                                                                ///< The runtime on dense members: the type of a member a redesign assigns

    static_assert(detail::constant_design_runs<Res.success, Res.status, (Res.Ts > 0)>()); // a failed or continuous design does not compile: the error names its status

    using detail::ConstantLaw<Res, typename detail::lq_runtime<detail::design_t<Res>, T>::template on_store<typename detail::law_estimators<Res, T>::constant, detail::ConstantGains<Res, T>>>::operator=;
};

} // namespace damp
