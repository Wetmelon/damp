// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file steady_state_target.hpp
 * @brief The steady-state target a law ticks with: SteadyStateTarget and its maps,
 *        SteadyStateTargetResult
 *
 * The runtime half of the target, which the designs solve for (design/detail/target_design.hpp) on the
 * outputs a TrackedOutputs lists (design/tracked_outputs.hpp): a runtime that holds a target includes
 * this header, and so reaches no eigensolver, SVD, matrix function or discretization.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/detail/masked_gains.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

namespace design {

/**
 * @struct SteadyStateTargetResult
 * @brief The steady-state target's maps: the steady state and input [x_t; u_t], per unit
 *        disturbance and per unit reference.
 *
 * With a MeasuredDisturbance, target_d is per unit [d̂; d], the estimated disturbance's columns
 * then the measured one's NM, as every law's target is: SteadyStateTarget::equilibrium(y_ref, [d̂; d])
 * gives the (x_t, u_t) the law holds under that d.
 *
 * About an operating point (a law's design on a linearization, or with an OperatingPoint option)
 * the maps are the deviation model's and y_ref is in y's units: @c offset is the point on the target's
 * model less target_y_ref times the held outputs' y_op, so [x_t; u_t] = target_d·d + target_y_ref·y_ref +
 * offset is absolute, and at y_ref = y_op and d = 0 it is the point itself. A target that anchors a
 * filter (ND > 0) also holds @c reference, the held outputs' y_op: the anchor is the target's move
 * from the point, target_d·d + target_y_ref·(y_ref − reference), with no point in the sum.
 *
 * @tparam NX States of the filter's model before the disturbance (the plant, then the delay states of an InputDelay and an OutputDelay)
 * @tparam ND Disturbance columns: the disturbance model's states, then a MeasuredDisturbance's inputs (0: the target from y_ref alone)
 * @tparam NZ Controlled outputs (the listed measured outputs, or all of them)
 * @tparam OP Whether the target is about an operating point (offset; false: none)
 */
template<size_t NX, size_t NU, size_t ND, size_t NZ, typename T = double, bool OP = false>
struct [[nodiscard]] SteadyStateTargetResult {
    /** @brief The maps in another scalar: as<U>()'s type. */
    template<typename U>
    using as_t = SteadyStateTargetResult<NX, NU, ND, NZ, U, OP>;
    using Offset = detail::maybe<OP, ColVec<NX + NU, T>, detail::OffSlot::target_offset>;
    static constexpr bool kReference = OP && NZ > 0 && ND > 0; ///< The target holds y_ref at the point: about one, with a reference and a disturbance to anchor a filter under
    using Reference = detail::maybe<kReference, ColVec<NZ, T>, detail::OffSlot::target_reference>;

    Matrix<NX + NU, ND, T>          target_d{};                          ///< The steady state and input [x_t; u_t], per unit estimated disturbance d̂, then per unit measured disturbance d: one column each
    Matrix<NX + NU, NZ, T>          target_y_ref{};                      ///< The steady state and input [x_t; u_t], per unit reference y_ref: one column per controlled output
    bool                            success{false};                      ///< Whether the design succeeded: status == DesignStatus::ok
    DesignStatus                    status{DesignStatus::not_converged}; ///< ok, or why the target is refused
    [[no_unique_address]] Offset    offset{};                            ///< The steady state and input [x_t; u_t] at y_ref = 0 and d = 0 about an operating point (OP): the point less target_y_ref·y_op, so the target is absolute
    [[no_unique_address]] Reference reference{};                         ///< y_ref at the operating point, the held outputs' y_op, where the target anchors a filter (OP, ND > 0): what anchor() takes off y_ref

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The maps in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SteadyStateTargetResult<NX, NU, ND, NZ, U, OP> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/**
 * @brief The stores of a target's offset and of its y_ref at the operating point, from the target's
 *        store parameter @p S: the two @p S names (S::Offset and S::Reference, a `constexpr`
 *        design's constants of the type), else @p S itself for the offset and a column member
 *        for y_ref
 */
template<typename S, size_t NZ, typename T>
struct TargetPointStores {
    using Offset = S;                ///< The offset's store
    using Reference = ColVec<NZ, T>; ///< The store of y_ref at the point
};

/** @brief A store parameter that names both stores. */
template<typename S, size_t NZ, typename T>
    requires requires {
        typename S::Offset;
        typename S::Reference;
    }
struct TargetPointStores<S, NZ, T> {
    using Offset = S::Offset;       ///< The offset's store
    using Reference = S::Reference; ///< The store of y_ref at the point
};

} // namespace detail

/** @brief A state and the input at it: a steady state (SteadyStateTarget), or a point of a reference trajectory (OutputInverse). */
template<size_t NX, size_t NU, typename T>
struct TargetPoint {
    ColVec<NX, T> x{}; ///< x_t
    ColVec<NU, T> u{}; ///< u_t
};

/**
 * @brief The steady-state target at run time: (x_t, u_t) from the reference and the estimated
 *        disturbance, two matrix–vector products, and the re-anchoring of a FixedGainObserver on it.
 *
 * Shared by the laws that track through a target (an LQR, LQG or MPC with TrackedOutputs or a
 * disturbance model): equilibrium() for a law on the absolute state, anchor() for one on the
 * estimator's deviation (ND > 0).
 *
 * About an operating point (OP: a law's design on a linearization, or with an OperatingPoint
 * option) the target is absolute: y_ref is in y's units and equilibrium()
 * returns the state and input themselves, the offset added (SteadyStateTargetResult::offset).
 *
 * anchor() does not form that absolute target. The filter about the same point stores its anchor
 * less the point, so the anchor is the target's move from the point,
 * target_d·d̂ + target_y_ref·(y_ref − y_op), which anchor() forms with y_ref − y_op first (reference_at) and
 * hands over as it is (FixedGainObserver::anchor_from_point). target_y_ref·y_ref + offset would round
 * that move at x_op's resolution, 2.4e-4 in float at x_op = 4096, and a law's gain multiplies the
 * filter's deviation from the anchor. y_op is @c reference, held where the target anchors a
 * filter.
 *
 * @tparam NX States of the filter's model before the disturbance; ND Disturbance states;
 *            NZ Controlled outputs (0: a regulator's target, TargetR then any empty type)
 * @tparam OP Whether the target is about an operating point (offset; false: none)
 * @tparam OffsetStore The offset's store: a column member, y_ref at the point then a column member too; or a type that names
 *                     both stores, `Offset` and `Reference`, a `constexpr` design's constants of the type, their zeros no code
 *                     (detail::TargetPointStores)
 * @tparam InLaw Whether a law holds the target: the law's valid() then speaks for both, and the target keeps none
 */
template<
    size_t NX, size_t NU, size_t ND, size_t NZ, typename T = float, typename TargetD = Matrix<NX + NU, ND, T>, typename TargetR = Matrix<NX + NU, NZ, T>, bool OP = false,
    typename OffsetStore = ColVec<NX + NU, T>, bool InLaw = false>
struct SteadyStateTarget {
    using OffsetColumn = detail::TargetPointStores<OffsetStore, NZ, T>::Offset;       ///< The offset's store
    using ReferenceColumn = detail::TargetPointStores<OffsetStore, NZ, T>::Reference; ///< The store of y_ref at the point
    using Offset = detail::maybe<OP, OffsetColumn, detail::OffSlot::target_offset>;
    static constexpr bool kReference = OP && NZ > 0 && ND > 0 && !damp::is_same_v<ReferenceColumn, detail::Off<detail::OffSlot::target_reference>>; ///< The target holds y_ref at the point: about one, with a reference and a disturbance to anchor a filter under, where its store parameter keeps one (a law whose d is measured only reads none)
    using Reference = detail::maybe<kReference, ReferenceColumn, detail::OffSlot::target_reference>;

    [[no_unique_address]] TargetD   target_d{};     ///< [x_t; u_t] per unit d̂
    [[no_unique_address]] TargetR   target_y_ref{}; ///< [x_t; u_t] per unit y_ref
    [[no_unique_address]] Offset    offset{};       ///< [x_t; u_t] at y_ref = 0 and d = 0 about an operating point (OP): the point less target_y_ref·y_op, so the target is absolute
    [[no_unique_address]] Reference reference{};    ///< y_ref at the operating point, the held outputs' y_op, where the target anchors a filter (OP, ND > 0): what anchor() takes off y_ref

    constexpr SteadyStateTarget() = default;

    /**
     * @brief From a design's target, a law's res.target (any scalar), into the maps' stores: dense members,
     *        or the nonzeros of a `constexpr` design's (a constant store is the type's and takes
     *        none). A failed design does not compile when constant-evaluated.
     */
    template<typename U>
        requires(damp::constructible_from<TargetD, Matrix<NX + NU, ND, T>> && damp::constructible_from<TargetR, Matrix<NX + NU, NZ, T>>)
    constexpr SteadyStateTarget(const design::SteadyStateTargetResult<NX, NU, ND, NZ, U, OP>& result) // NOLINT
        : target_d(TargetD(result.target_d.template as<T>())), target_y_ref(TargetR(result.target_y_ref.template as<T>())) {
        if constexpr (OP) {
            offset = OffsetColumn(result.offset.template as<T>());
        }
        if constexpr (kReference) {
            reference = ReferenceColumn(result.reference.template as<T>());
        }
        if constexpr (!InLaw) {
            valid_ = result.success;
        }
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    /** @brief Whether the target was built from a design that succeeded: false for a default-constructed one, and for a refused design at run time, whose steady state is 0. A law's target has none: the law's valid() is it. */
    [[nodiscard]] constexpr bool valid() const
        requires(!InLaw)
    {
        return valid_;
    }

    /**
     * @brief The steady state (x_t, u_t) that holds z = @p y_ref under the disturbance @p d (a
     *        regulator's, NZ = 0: under d alone); absolute about an operating point, y_ref in y's units
     */
    [[nodiscard]] constexpr TargetPoint<NX, NU, T> equilibrium(const ColVec<NZ, T>& y_ref, const ColVec<ND, T>& d = ColVec<ND, T>{}) const {
        if constexpr (OP) {
            return split(detail::plus_column(moved(y_ref, d), offset)); // about the point: absolute
        } else {
            return split(moved(y_ref, d));
        }
    }

    /**
     * @brief The steady state's move with @p y_ref and @p d from where it is at y_ref = 0 and d = 0:
     *        equilibrium(y_ref, d) less the offset about an operating point, equilibrium(y_ref, d) itself
     *        without one. What a law adds to a planned trajectory of its own, absolute, under a
     *        measured disturbance.
     */
    [[nodiscard]] constexpr TargetPoint<NX, NU, T> shift(const ColVec<NZ, T>& y_ref, const ColVec<ND, T>& d = ColVec<ND, T>{}) const { return split(moved(y_ref, d)); }

    /**
     * @brief @p y_ref less its value at the operating point, the difference formed before the maps
     *        multiply it (detail::formed): the reference anchor() runs the target's move on. @p y_ref
     *        itself (no copy) where the target holds no reference.
     */
    [[nodiscard]] constexpr decltype(auto) reference_at(const ColVec<NZ, T>& y_ref) const {
        if constexpr (kReference) {
            return detail::formed(detail::minus_column(y_ref, reference));
        } else {
            return (y_ref);
        }
    }

    /**
     * @brief Move @p estimator's anchor to the target for @p y_ref about the reference point
     *        (@p x_ref, @p u_ref) under its d̂: x_a = x_t + x*, u_a = u_t + u*.
     *
     * @p y_ref is in y's units, absolute about an operating point, and the estimator is one about the
     * same point; x* and u* are a difference from the target, no point in them. About a point the
     * anchor is the target's move from it with y_ref − y_op (anchor_shift), handed over as it is: the
     * estimator's anchor, and the deviation a law's gain multiplies, are those of the same target
     * and filter on deviations by hand. anchor_state() and anchor_input() report
     * the anchor absolute. A target and an estimator of which one runs about a point and the other
     * not do not compile.
     */
    template<typename Estimator>
        requires(ND > 0)
    constexpr void anchor(
        Estimator&           estimator,
        const ColVec<NZ, T>& y_ref,
        const ColVec<NX, T>& x_ref = ColVec<NX, T>{},
        const ColVec<NU, T>& u_ref = ColVec<NU, T>{}
    ) const {
        static_assert(same_point<Estimator>(), "The target and the estimator are about the same operating point: give it to both designs (the law's design, whose res.target this is, and design::kalman or design::observer), or to neither.");
        if constexpr (OP) {
            static_cast<void>(anchor_shift(estimator, reference_at(y_ref), x_ref, u_ref));
        } else {
            const auto p = equilibrium(y_ref, estimator.disturbance_estimate());
            estimator.anchor(ColVec<NX, T>(p.x + x_ref), ColVec<NU, T>(p.u + u_ref), x_ref, u_ref);
        }
    }

    /**
     * @brief anchor(estimator, y_ref, x_ref, u_ref) under the measured disturbance @p d too: the target
     *        for @p y_ref under [d̂; d], its last NM columns d's, and the estimator's anchor input [u_a; d],
     *        its measured inputs after u (design::kalman with a MeasuredDisturbance), so its next
     *        predict moves the deviation by B_d·(d⁺ − d) as d changes.
     */
    template<typename Estimator, size_t NM>
        requires(NM > 0 && NM < ND)
    constexpr void anchor(Estimator& estimator, const ColVec<NZ, T>& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d) const {
        static_assert(same_point<Estimator>(), "The target and the estimator are about the same operating point: give it to both designs (the law's design, whose res.target this is, and design::kalman or design::observer), or to neither.");
        if constexpr (OP) {
            static_cast<void>(anchor_shift(estimator, reference_at(y_ref), x_ref, u_ref, d));
        } else {
            const auto               d_hat = estimator.disturbance_estimate();
            const auto               p = equilibrium(y_ref, detail::stacked(d_hat, d));
            const ColVec<NU + NM, T> u_a = detail::stacked(ColVec<NU, T>(p.u + u_ref), d);
            estimator.anchor(ColVec<NX, T>(p.x + x_ref), u_a, x_ref, detail::stacked(u_ref, ColVec<NM, T>{}));
        }
    }

    /**
     * @brief Move @p estimator's anchor to the target's move from the operating point with
     *        @p y_ref_move, a reference less its value at the point, about (@p x_ref, @p u_ref) under
     *        its d̂: anchor()'s work about a point, for a law that holds y_ref at the point itself
     *        (an MPC, whose QP reads y_ref − y_op too).
     *
     * x_a − x_op = x_t + x* and u_a − u_op = u_t + u*, with (x_t, u_t) = shift(y_ref_move, d̂): no
     * point in the sum, and the estimator takes it as it is (anchor_from_point). Without a point
     * @p y_ref_move is y_ref and this is anchor().
     *
     * @return The anchor as a move from the point, x_ref and u_ref added: what a law about the
     *         point is posed about
     */
    template<typename Estimator>
        requires(ND > 0)
    [[nodiscard]] constexpr TargetPoint<NX, NU, T> anchor_shift(
        Estimator&           estimator,
        const ColVec<NZ, T>& y_ref_move,
        const ColVec<NX, T>& x_ref = ColVec<NX, T>{},
        const ColVec<NU, T>& u_ref = ColVec<NU, T>{}
    ) const {
        TargetPoint<NX, NU, T> p = shift(y_ref_move, estimator.disturbance_estimate());
        p.x += x_ref;
        p.u += u_ref;
        estimator.anchor_from_point(p.x, p.u, x_ref, u_ref);
        return p;
    }

    /** @brief anchor_shift(estimator, y_ref_move, x_ref, u_ref) under the measured disturbance @p d too, as anchor()'s form with d: the estimator's anchor input is [u_a − u_op; d]. */
    template<typename Estimator, size_t NM>
        requires(NM > 0 && NM < ND)
    [[nodiscard]] constexpr TargetPoint<NX, NU, T> anchor_shift(Estimator& estimator, const ColVec<NZ, T>& y_ref_move, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d) const {
        TargetPoint<NX, NU, T> p = shift(y_ref_move, detail::stacked(estimator.disturbance_estimate(), d));
        p.x += x_ref;
        p.u += u_ref;
        estimator.anchor_from_point(p.x, detail::stacked(p.u, d), x_ref, detail::stacked(u_ref, ColVec<NM, T>{}));
        return p;
    }

private:
    [[no_unique_address]] detail::maybe<!InLaw, bool, detail::OffSlot::target_valid> valid_{}; ///< Whether a design that succeeded gave the maps (a law's target: no storage)

    /** @brief Whether @p Estimator runs about an operating point exactly when the target does: the anchor's units agree. */
    template<typename Estimator>
    [[nodiscard]] static constexpr bool same_point() {
        constexpr bool about = requires(const Estimator& e) { e.operating_point(); };
        return about == OP;
    }

    /** @brief target_d·@p d + target_y_ref·@p y_ref, stacked [x_t; u_t]: no offset. */
    [[nodiscard]] constexpr ColVec<NX + NU, T> moved(const ColVec<NZ, T>& y_ref, const ColVec<ND, T>& d) const {
        ColVec<NX + NU, T> s{};
        if constexpr (ND > 0 && NZ > 0) {
            s = (target_d * d) + (target_y_ref * y_ref);
        } else if constexpr (ND > 0) {
            static_cast<void>(y_ref);
            s = target_d * d; // no map of y_ref: TargetR may hold nothing
        } else if constexpr (NZ > 0) {
            static_cast<void>(d);
            s = target_y_ref * y_ref;
        } else {
            static_cast<void>(y_ref);
            static_cast<void>(d);
        }
        return s;
    }

    /** @brief [x_t; u_t] @p s as the state and the input. */
    [[nodiscard]] static constexpr TargetPoint<NX, NU, T> split(const ColVec<NX + NU, T>& s) {
        TargetPoint<NX, NU, T> p{};
        for (size_t i = 0; i < NX; ++i) {
            p.x(i) = s(i);
        }
        for (size_t i = 0; i < NU; ++i) {
            p.u(i) = s(NX + i);
        }
        return p;
    }
};

/** @brief Deduce the target from its design, keeping the result's scalar: SteadyStateTarget target{res.as<float>()}. */
template<size_t NX, size_t NU, size_t ND, size_t NZ, typename T, bool OP>
SteadyStateTarget(const design::SteadyStateTargetResult<NX, NU, ND, NZ, T, OP>&) -> SteadyStateTarget<NX, NU, ND, NZ, T, Matrix<NX + NU, ND, T>, Matrix<NX + NU, NZ, T>, OP>;

} // namespace damp
