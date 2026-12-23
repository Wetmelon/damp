// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private: a public header that exports it provides its names

/**
 * @file lq_law.hpp
 * @brief The store of an LQ design's Law<kRes, T> and its ::Tunable: the nonzeros of a `constexpr`
 *        design's matrices, constants of the type or members
 *
 * state_feedback_runtime.hpp registers the designs StateFeedback runs (detail::law_family).
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/handover_fade.hpp"
#include "damp/controllers/detail/lq_demand.hpp"
#include "damp/controllers/detail/lq_parts.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/law.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/**
 * @brief A steady-state target folded for u = u_t − K·(x − x_t), whose input w = [d; y_ref] then costs
 *        one gain: u = N·w − K·(x − S·w), with S the entries of x_t that are w's own (exactly ±1)
 *        and N = T_u + K·(T_x − S)
 *
 * S stays in the deviation: a held output that is a state has x_t = y_ref there, and x − y_ref is formed
 * before K multiplies it, where K·x − N·y_ref would round at K·y_ref's resolution. It costs the one
 * addition N's entry would. Any other entry of x_t is a product that rounds at K·x_t's
 * resolution either way.
 */
template<size_t NX, size_t NU, size_t NW, typename T, size_t C = 1>
struct TargetFold {
    Matrix<NX, NW, T>     own{};   ///< S: x_t's entries on the plant's states that are w's own
    Matrix<NU, NW, T>     gain{};  ///< N = T_u + K·(T_x − S)
    Matrix<NU * C, NW, T> outer{}; ///< K_o·(T_x − S), K_o the columns of a demand limit's outer terms: what of N they ask, per cap (rows c·NU …) of its own terms
};

/** @brief TargetFold of the gain @p K and the maps @p Td and @p Tr ([x_t; u_t] per unit d and y_ref: the law's model, then u), with each of @p demand's caps' own outer terms. */
template<size_t NXL, size_t NU, size_t NK, size_t NT, size_t NM, size_t NZ, size_t NXI, typename T, size_t C>
[[nodiscard]] constexpr auto target_fold(const Matrix<NU, NK, T>& K, const Matrix<NT, NM, T>& Td, const Matrix<NT, NZ, T>& Tr, const DemandTerms<NXI, T, C>& demand) {
    static_assert(NT >= NXL + NU, "The target is on the law's model, then u.");
    constexpr size_t                  NX = NXI - (NK - NXL); // the terms are on the plant's states, then the integrators, K's last NK − NXL columns
    TargetFold<NX, NU, NM + NZ, T, C> f{};
    for (size_t w = 0; w < NM + NZ; ++w) {
        const auto entry = [&](size_t i) { return (w < NM) ? Td(i, w) : Tr(i, w - NM); };
        for (size_t j = 0; j < NU; ++j) {
            f.gain(j, w) = entry(NT - NU + j);
        }
        for (size_t i = 0; i < NXL; ++i) {
            const T x_t = entry(i);
            if (i < NX && (x_t == T{1} || x_t == T{-1})) {
                f.own(i, w) = x_t;
                continue;
            }
            for (size_t j = 0; j < NU; ++j) {
                f.gain(j, w) += K(j, i) * x_t;
                for (size_t c = 0; c < C; ++c) {
                    if (i < NX && demand.state < NXI && demand.own(c, i)) {
                        f.outer((c * NU) + j, w) += K(j, i) * x_t;
                    }
                }
            }
        }
    }
    return f;
}

/** @brief The entries @p E lists of a reference @p m, or those rows of a map to it, in E's order, each at a constant index. */
template<const auto& E, size_t R, size_t C, typename T, size_t... I>
constexpr Matrix<E.size(), C, T> listed_rows(const Matrix<R, C, T>& m, damp::index_sequence<I...> /*entries*/) {
    Matrix<E.size(), C, T> out{};
    for (size_t j = 0; j < C; ++j) {
        ((out(I, j) = m(damp::integral_constant<size_t, E[I]>::value, j)), ...);
    }
    return out;
}

/** @brief The entry of y_ref each integrator reads, of a `constexpr` design's list @p E: constants of the type. */
template<const auto& E>
struct IntegratedEntries {
    /** @brief Whether a redesign's list @p entries is this one: the tick's reads are the type's. */
    template<size_t N>
    [[nodiscard]] static constexpr bool fits(const damp::array<size_t, N>& entries, size_t /*references*/) {
        for (size_t i = 0; i < N; ++i) {
            if (entries[i] != E[i]) {
                return false;
            }
        }
        return true;
    }

    /** @brief Nothing to take: the design's list is the type's. */
    template<size_t N>
    constexpr void take(const damp::array<size_t, N>& /*entries*/) {}

    /** @brief The integrators' entries of a reference, or rows of a map to it, @p m. */
    template<size_t R, size_t C, typename T>
    [[nodiscard]] constexpr auto of(const Matrix<R, C, T>& m) const {
        return listed_rows<E>(m, damp::make_index_sequence<E.size()>{});
    }
};

/**
 * @brief A `constexpr` LQ design's matrices in the runtime's scalar: what the stores of its
 *        Law<kRes, T> and Law<kRes, T>::Tunable take their structure from (their exact zeros) and,
 *        for the constant one, their values
 */
template<const auto& Res, typename T>
struct LqMatrices {
    // the design, and the gain and the integrators
    using Design = detail::design_t<Res>;            ///< The design's type: its constants say what it carries
    static constexpr auto design = damp::as<T>(Res); ///< The design, in the runtime's scalar
    static constexpr auto kK = design.K;             ///< K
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
    static constexpr auto kIntegratedEntries = [] {
        if constexpr (Design::kSelected) {
            return design.integrated_entries;
        } else {
            return damp::array<size_t, 0>{};
        }
    }(); ///< The entry of y_ref each integrator reads (empty with one per reference)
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
    static constexpr auto kPairedMap = [] {
        if constexpr (Design::kIntegral) {
            return design.integral.paired;
        } else {
            return Matrix<0, 0, T>{};
        }
    }(); ///< The map of the integrators paired with inputs (IntegralAction::paired_inputs): all 0 without a pairing
    static constexpr bool kPaired = holds_any(kPairedMap); ///< The design pairs its integrators with inputs

    // the target
    static constexpr auto kTargetD = [] {
        if constexpr (Design::kTarget) {
            return design.target.target_d;
        } else {
            return Matrix<0, 0, T>{};
        }
    }(); ///< The target per unit d̂
    static constexpr auto kTargetR = [] {
        if constexpr (Design::kTarget) {
            return design.target.target_y_ref;
        } else {
            return Matrix<0, 0, T>{};
        }
    }(); ///< The target per unit y_ref
    static constexpr bool kFeedforward = holds_any(kTargetR); ///< y_ref moves the target: false where the design fixes the integrators' reference weight at 0
    static constexpr auto kTargetFold = [] {
        if constexpr (Design::kTarget) {
            return target_fold<Design::NXL>(kK, design.target.target_d, design.target.target_y_ref, design.limits.demand);
        } else {
            return TargetFold<0, 0, 0, T>{};
        }
    }(); ///< The target's maps folded on [d̂; d; y_ref] (TargetFold; empty without a target)
    static constexpr auto kTargetOwn = kTargetFold.own;   ///< The target's entries that are y_ref or d itself
    static constexpr auto kTargetGain = kTargetFold.gain; ///< The rest of the target, as a gain on [d; y_ref]
    static constexpr auto kTargetOuter = [] {
        if constexpr (holds_any(kTargetFold.outer)) {
            return kTargetFold.outer;
        } else {
            return Matrix<0, decltype(kTargetFold.outer)::cols(), T>{};
        }
    }(); ///< What of that gain a demand limit's outer terms ask (empty where nothing)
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
    }(); ///< y_ref at the operating point, where the target is under a filter's d̂ (SteadyStateTargetResult::reference; empty otherwise)

    // the limits
    static constexpr auto kDemand = design.limits.demand;                        ///< The limit on what the outer terms ask of a state (off without one)
    static constexpr auto kDemandGains = demand_gains<Design::NXL>(kK, kDemand); ///< What the demand limit takes of K, per input: k_s and 1/k_s (0 where off, or where an input does not act)
    static constexpr auto kDemandBox = [] {
        if constexpr (Design::kPoint) {
            return demand_box_about(kDemand, design.operating_point.x);
        } else {
            return kDemand.lim;
        }
    }(); ///< The demand limit's box as the tick clamps into it: its ends, absolute, less the operating point's x on its state about one
    static constexpr auto kActuatorBox = design.limits.actuator;            ///< The box on u (unbounded without an ActuatorLimits)
    static constexpr auto kIntegralBox = design.limits.integral;            ///< The range of the integrators' share of u (unbounded without an IntegralLimits)
    static constexpr auto kDisturbanceBox = design.limits.disturbance;      ///< The box on d̂ (unbounded without a DisturbanceLimits)
    static constexpr bool kActuatorLimited = bounds_anything(kActuatorBox); ///< The design bounds u: an ActuatorLimits that bounds something
    static constexpr bool kIntegralLimited = [] {
        if constexpr (Design::kIntegral) {
            return bounds_anything(kIntegralBox);
        } else {
            return false;
        }
    }(); ///< The design bounds its integrators' share of u: an IntegralLimits that bounds something
    static constexpr bool kDisturbanceLimited = bounds_anything(kDisturbanceBox); ///< The design bounds d̂: a DisturbanceLimits that bounds something

    // the scalars
    static constexpr T kIntegratorStep = [] {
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
    }(); ///< [s] The integrators' tracking time, AntiWindup::tracking_time (0 without integrators)
    static constexpr T    kTrackingShare = tracking_share(kIntegratorStep, kTrackingTime); ///< The share of a clamp's excess back-calculation takes back per tick, min(Ts/T_t, 1) (0: conditional integration)
    static constexpr T    kPeriod = design.Ts;                                             ///< [s] The law's period
    static constexpr auto kRate = MoveLimit(design.limits.actuator_rate, kPeriod);         ///< The move limit: its rate box per second and its box on one tick's move at T_s (empty without an ActuatorRateLimits)
    static constexpr T    kFadeDecay = [] {
        if constexpr (Design::kHandover) {
            return detail::fade_decay(design.Ts, design.fade_time);
        } else {
            return T{0};
        }
    }(); ///< The handover fade's factor per tick, exp(−Ts/fade_time) (0 without a Handover)

    // the operating point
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

    /**
     * @brief The reference at the point (point_reference): what a law takes off y_ref, the
     *        integrators' on the measured state or a target's (none with a disturbance model, whose
     *        target holds it: kTargetReference).
     */
    static constexpr auto kPointR = [] {
        if constexpr (Design::kPointReference && Design::kIntegral && !Design::kEstimated) {
            const auto map = [] {
                if constexpr (Design::kSelected) {
                    return IntegratedEntries<kIntegratedEntries>{}.of(design.reference_map);
                } else {
                    return design.reference_map;
                }
            }();
            return Matrix<decltype(map)::rows(), 1, T>(point_reference<Design::kInputDelays>(map, design.operating_point, design.integral.Ci_x, design.integral.Ci_u));
        } else if constexpr (Design::kPointReference && !Design::kIntegral && Design::ND == 0) {
            return Matrix<Design::kReferences, 1, T>(
                point_reference<Design::kInputDelays>(design.reference_map, design.operating_point, Matrix<0, Design::NXL, T>{}, Matrix<0, Design::kInputs, T>{})
            );
        } else {
            return Matrix<0, 1, T>{};
        }
    }();

    static constexpr auto kPointZ = [] {
        if constexpr (Design::kPointReference && Design::kIntegral) {
            return Matrix<Design::kReferences, 1, T>(
                point_reference<Design::kInputDelays>(design.reference_map, design.operating_point, Matrix<0, Design::NXL, T>{}, Matrix<0, Design::kInputs, T>{})
            );
        } else {
            return Matrix<0, 1, T>{};
        }
    }(); ///< The feedforward's reference at the point, beside integrators
};

/**
 * @brief The store of a `constexpr` LQ design's law on its nonzeros: the entries that are not
 *        exactly 0 of each matrix its tick multiplies by, constants of the type in Law<kRes, T>,
 *        members in its ::Tunable, every product masked by the design's zeros (detail::sparse_mul)
 *
 * K, the integrated outputs and their feedthrough, and the target's maps hold no entry that is
 * exactly 0 in the design, so a term the design does not have (a delay state's column, a decoupled
 * axis) is no code and no storage under any floating-point flags. A limit it leaves out (an
 * ActuatorLimits, an IntegralLimits, a DisturbanceLimits, a DemandLimit) is none either.
 *
 * As constants nothing of it takes RAM, and an entry of exactly 1 needs no multiply. As members,
 * set_gains replaces the values within the structure and set_limits moves the limits the design
 * gives. There the back-calculation map is dense: a new K's pseudo-inverse need not keep the
 * design's zeros. The projector on the integrators' directions no input sees stays on the
 * design's structure: none, since every design's ∂u/∂ξ has full column rank, so a set_gains whose K
 * loses that rank is refused.
 *
 * @tparam Where Where the matrices and limits live: members (::Tunable), or constants of the type (Law<kRes, T>)
 */
template<const auto& Res, typename T, Storage Where>
struct LqStore : LqMatrices<Res, T> {
    // what the store holds
    using Matrices = LqMatrices<Res, T>;                                          ///< The design's matrices
    static constexpr bool    constant = Where == Storage::constants;              ///< The matrices are constants of the type
    static constexpr Checked checked = Checked::where_declared;                   ///< The design was checked where the Law is declared: valid() is true
    static constexpr bool    feedforward = Matrices::kFeedforward;                ///< The target takes y_ref
    static constexpr bool    actuator_limited = Matrices::kActuatorLimited;       ///< The box on u is held
    static constexpr bool    integral_limited = Matrices::kIntegralLimited;       ///< The range of the integrators' share of u is held
    static constexpr bool    disturbance_limited = Matrices::kDisturbanceLimited; ///< The box on d̂ is held

    // the gain and the integrators
    template<size_t, size_t, typename>
    using K = OnDesign<Matrices::kK, Where>; ///< The gain
    template<size_t, size_t, typename>
    using Ci = OnDesign<Matrices::kCi, Where>; ///< The integrated outputs
    template<size_t, size_t, typename>
    using Ci_u = OnDesign<Matrices::kCiu, Where>; ///< Their feedthrough
    template<size_t>
    using Entries = IntegratedEntries<Matrices::kIntegratedEntries>; ///< The entry of y_ref each integrator reads: the design's, as constants
    template<size_t R, size_t C, typename U>
    using Unwind = damp::conditional_t<constant, ConstMatrix<Matrices::kUnwind>, Matrix<R, C, U>>; ///< What back-calculation moves the integrators by: dense as members, set_gains(K) recomputes it
    template<size_t, size_t, typename>
    using Unseen = OnDesign<Matrices::kUnseen, Where>; ///< The integrators' directions no input sees: none at full column rank
    template<size_t, size_t, typename>
    using Paired = OnDesign<Matrices::kPairedMap, Where>; ///< The map of the integrators paired with inputs: none without a pairing

    // the target
    template<size_t, size_t, typename>
    using TargetD = OnDesign<Matrices::kTargetD, Where>; ///< The target per unit d̂
    template<size_t, size_t, typename>
    using TargetR = OnDesign<Matrices::kTargetR, Where>;     ///< The target per unit y_ref
    using TargetOwn = ConstMatrix<Matrices::kTargetOwn>;     ///< A folded target's entries that are y_ref or d itself (TargetFold), on constants
    using TargetGain = ConstMatrix<Matrices::kTargetGain>;   ///< The rest of a folded target, a gain on [d; y_ref]
    using TargetOuter = ConstMatrix<Matrices::kTargetOuter>; ///< What of that gain a demand limit's outer terms ask

    /** @brief The target's stores about the point, which SteadyStateTarget reads by name: its offset and, where it is under a filter's d̂, y_ref at the point, constants of the type, an entry at 0 no code. */
    struct TargetPointStore {
        using Offset = ConstMatrix<Matrices::kTargetOffset>;       ///< The target's offset about the point
        using Reference = ConstMatrix<Matrices::kTargetReference>; ///< The target's y_ref at the point
    };
    template<size_t N, typename U>
    using TargetOffset = damp::conditional_t<constant, TargetPointStore, ColVec<N, U>>; ///< The target's offset about the point, and on constants its y_ref there: a member set_operating_point moves

    // the demand limit
    /** @brief The limit on what the outer terms ask of a state: a member on ::Tunable where the design gives one, else a constant (off). */
    template<size_t N, typename U>
    using Demand = damp::conditional_t<
        constant || Matrices::kDemand.state == DemandTerms<N, U>::none,
        ConstDemand<Matrices::kDemand, Matrices::kDemandBox, Matrices::kDemandGains>, DemandTerms<N, U, Matrices::kDemand.count>>;

    // the operating point
    template<size_t N, typename U>
    using PointX = damp::conditional_t<constant, ConstMatrix<Matrices::kPointX>, ColVec<N, U>>; ///< The operating point's x: constants, an entry at 0 no code, or a member set_operating_point moves
    template<size_t N, typename U>
    using PointU = damp::conditional_t<constant, ConstMatrix<Matrices::kPointU>, ColVec<N, U>>; ///< The operating point's u
    template<size_t N, typename U>
    using PointR = damp::conditional_t<constant, ConstMatrix<Matrices::kPointR>, ColVec<N, U>>; ///< The reference at the point (point_reference): the integrators' on the measured state, or a target's
    template<size_t N, typename U>
    using PointZ = damp::conditional_t<constant, ConstMatrix<Matrices::kPointZ>, ColVec<N, U>>; ///< The feedforward's reference at the point, beside integrators
    template<size_t R, size_t C, typename U>
    using PointMap = Matrix<R, C, U>; ///< The reference's map of y, which moves y_ref at the point (nothing moves it on constants)

    // the scalars
    template<typename>
    using Period = TypeConstant<Matrices::kPeriod>; ///< The law's period: the design's on every store, as set_gains(res) refuses another
    template<typename U>
    using IntegratorStep = damp::conditional_t<constant, TypeConstant<Matrices::kIntegratorStep>, HeldValue<U>>; ///< The integrators' per-sample gain: a constant, or a member set_gains(res) replaces
    template<typename U>
    using TrackingTime = damp::conditional_t<constant, TypeConstant<Matrices::kTrackingTime>, HeldValue<U>>; ///< The integrators' back-calculation tracking time
    template<typename U>
    using TrackingShare = damp::conditional_t<constant, TypeConstant<Matrices::kTrackingShare>, HeldValue<U>>; ///< The share of a clamp's excess back-calculation takes per tick
    template<typename U>
    using FadeDecay = damp::conditional_t<constant, TypeConstant<Matrices::kFadeDecay>, HeldValue<U>>; ///< The handover fade's factor per tick

    using Pairing = TypeConstant<Matrices::kPaired>; ///< Whether the integrators are paired with inputs: the design's, on constants and members alike

    // the limits
    template<size_t N, typename U>
    using ActuatorBox = damp::conditional_t<constant, TypeConstant<Matrices::kActuatorBox>, HeldValue<Bounds<N, U>>>; ///< The box on u: a constant, or a member set_limits moves
    template<size_t N, typename U>
    using IntegralBox = damp::conditional_t<constant, TypeConstant<Matrices::kIntegralBox>, HeldValue<Bounds<N, U>>>; ///< The range of the integrators' share of u
    template<size_t N, typename U>
    using DisturbanceBox = damp::conditional_t<constant, TypeConstant<Matrices::kDisturbanceBox>, HeldValue<Bounds<N, U>>>; ///< The box on d̂
    template<size_t N, typename U>
    using RateBox = damp::conditional_t<constant, TypeConstant<Matrices::kRate>, HeldValue<MoveLimit<N, U>>>; ///< The move limit: its rate per second, and its move at T_s
};

} // namespace detail

} // namespace damp
