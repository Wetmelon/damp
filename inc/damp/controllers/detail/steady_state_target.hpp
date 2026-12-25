// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file steady_state_target.hpp
 * @brief Internal steady-state target maps and runtime helper shared by LQ laws and MPC
 *
 * The runtime half of the target that designs solve for (design/detail/target_design.hpp) on the
 * outputs a TrackedOutputs lists (design/tracked_outputs.hpp): a runtime that holds a target includes
 * this header, and so reaches no eigensolver, SVD, matrix function or discretization.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_parts.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::detail {

/** @brief What a steady-state target holds beyond its maps (detail/parts.hpp). */
enum class TargetParts : uint8_t {
    none = 0,        ///< The maps alone: a target about no point
    point = 1U << 0, ///< An operating point: the offset that makes the target absolute, and y_ref at the point where the target anchors a filter
};

/** @brief TargetParts is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<TargetParts> = true;

/**
 * @brief The steady-state target's maps: the steady state and input [x_t; u_t], per unit
 *        disturbance and per unit reference.
 *
 * With a MeasuredDisturbance, target_d is per unit [d̂; d], the estimated disturbance's columns
 * then the measured one's NM. About an operating point (TargetParts::point) the maps are the deviation model's and
 * y_ref is in y's units: @c offset is the point on the target's model less target_y_ref times the
 * held outputs' y_op, and a target that anchors a filter (ND > 0) also holds @c reference, the held
 * outputs' y_op.
 *
 * @tparam NX States of the filter's model before the disturbance (the plant, then any delay states)
 * @tparam ND Disturbance columns: the disturbance model's states, then a MeasuredDisturbance's inputs
 * @tparam NZ Controlled outputs (the listed measured outputs, or all of them)
 * @tparam Parts What the target holds beyond its maps: TargetParts::point about an operating point (its offset)
 */
template<size_t NX, size_t NU, size_t ND, size_t NZ, typename T = double, TargetParts Parts = TargetParts::none>
struct [[nodiscard]] SteadyStateTargetResult {
    /** @brief The maps in another scalar: as<U>()'s type. */
    template<typename U>
    using as_t = SteadyStateTargetResult<NX, NU, ND, NZ, U, Parts>;
    static constexpr bool kPoint = has(Parts, TargetParts::point); ///< The target is about an operating point: it holds the offset
    using Offset = maybe<kPoint, ColVec<NX + NU, T>, LqSlot::target_offset>;
    static constexpr bool kReference = kPoint && NZ > 0 && ND > 0; ///< The target holds y_ref at the point: about one, with a reference and a disturbance to anchor a filter under
    using Reference = maybe<kReference, ColVec<NZ, T>, LqSlot::target_reference>;

    Matrix<NX + NU, ND, T> target_d{};                                  ///< The steady state and input [x_t; u_t], per unit estimated disturbance d̂, then per unit measured disturbance d: one column each
    Matrix<NX + NU, NZ, T> target_y_ref{};                              ///< The steady state and input [x_t; u_t], per unit reference y_ref: one column per controlled output
    bool                   success{false};                              ///< Whether the design succeeded: status == DesignStatus::ok
    design::DesignStatus   status{design::DesignStatus::not_converged}; ///< ok, or why the target is refused

    /**
     * @brief The steady state and input [x_t; u_t] at y_ref = 0 and d = 0 about an operating point
     *        (TargetParts::point): the point less target_y_ref·y_op, so the target is absolute.
     */
    [[no_unique_address]] Offset offset{};

    /**
     * @brief y_ref at the operating point, the held outputs' y_op, where the target anchors a filter
     *        (TargetParts::point, ND > 0): what anchor() takes off y_ref.
     */
    [[no_unique_address]] Reference reference{};

    /** @brief The plant's outputs held at y_ref, by index, in y_ref's order: what design::schedule compares. A law's runtime keeps none of it. */
    damp::array<size_t, NZ> outputs{};

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The maps in another scalar. */
    template<typename U>
    constexpr SteadyStateTargetResult<NX, NU, ND, NZ, U, Parts> as() const {
        return convert<T, U>(*this);
    }
};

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

/** @brief A steady state (x_t, u_t) returned by SteadyStateTarget. */
template<size_t NX, size_t NU, typename T>
struct SteadyTargetPoint {
    ColVec<NX, T> x{}; ///< x_t
    ColVec<NU, T> u{}; ///< u_t
};

/**
 * @brief The steady-state target at run time: (x_t, u_t) from the reference and the estimated
 *        disturbance, two matrix–vector products, and the re-anchoring of a FixedGainObserver on it.
 *
 * Internal helper shared by StateFeedbackCore and MPCCore: equilibrium() for a law on the absolute
 * state, anchor() / anchor_shift() for one on the estimator's deviation (ND > 0).
 */
template<
    size_t NX, size_t NU, size_t ND, size_t NZ, typename T = float, typename TargetD = Matrix<NX + NU, ND, T>, typename TargetR = Matrix<NX + NU, NZ, T>,
    TargetParts Parts = TargetParts::none, typename OffsetStore = ColVec<NX + NU, T>>
struct SteadyStateTarget {
    using OffsetColumn = TargetPointStores<OffsetStore, NZ, T>::Offset;       ///< The offset's store
    using ReferenceColumn = TargetPointStores<OffsetStore, NZ, T>::Reference; ///< The store of y_ref at the point
    static constexpr bool kPoint = has(Parts, TargetParts::point);            ///< The target is about an operating point: it holds the offset
    using Offset = maybe<kPoint, OffsetColumn, LqSlot::target_offset>;

    /**
     * @brief The target holds y_ref at the point: about one, with a reference and a disturbance to
     *        anchor a filter under, where its store parameter keeps one (a law whose d is measured
     *        only reads none).
     */
    static constexpr bool kReference = kPoint && NZ > 0 && ND > 0 && !damp::is_same_v<ReferenceColumn, Off<LqSlot::target_reference>>;
    using Reference = maybe<kReference, ReferenceColumn, LqSlot::target_reference>;

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] TargetD target_d{};     ///< [x_t; u_t] per unit d̂, then per unit measured d
    [[no_unique_address]] TargetR target_y_ref{}; ///< [x_t; u_t] per unit y_ref

    /**
     * @brief [x_t; u_t] at y_ref = 0 and d = 0 about an operating point (TargetParts::point): the
     *        point less target_y_ref·y_op, so the target is absolute.
     */
    [[no_unique_address]] Offset offset{};

    /**
     * @brief y_ref at the operating point, the held outputs' y_op, where the target anchors a filter
     *        (TargetParts::point, ND > 0): what anchor() takes off y_ref.
     */
    [[no_unique_address]] Reference reference{};

    // ---- constructors -------------------------------------------------------------------

    constexpr SteadyStateTarget() = default;

    /**
     * @brief From a design's target, a law's res.target (any scalar), into the maps' stores: dense members,
     *        or the nonzeros of a `constexpr` design's (a constant store is the type's and takes
     *        none). A failed design does not compile when constant-evaluated.
     */
    template<typename U>
        requires(damp::constructible_from<TargetD, Matrix<NX + NU, ND, T>> && damp::constructible_from<TargetR, Matrix<NX + NU, NZ, T>>)
    constexpr SteadyStateTarget(const SteadyStateTargetResult<NX, NU, ND, NZ, U, Parts>& result) // NOLINT
        : target_d(TargetD(damp::as<T>(result.target_d))), target_y_ref(TargetR(damp::as<T>(result.target_y_ref))) {
        if constexpr (kPoint) {
            offset = OffsetColumn(damp::as<T>(result.offset));
        }
        if constexpr (kReference) {
            reference = ReferenceColumn(damp::as<T>(result.reference));
        }
        if (!result.success && damp::is_constant_evaluated()) {
            refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    // ---- the target ---------------------------------------------------------------------

    /**
     * @brief The steady state (x_t, u_t) that holds z = @p y_ref under the disturbance @p d (a
     *        regulator's, NZ = 0: under d alone); absolute about an operating point, y_ref in y's units
     */
    [[nodiscard]] constexpr SteadyTargetPoint<NX, NU, T> equilibrium(const ColVec<NZ, T>& y_ref, const ColVec<ND, T>& d = ColVec<ND, T>{}) const {
        if constexpr (kPoint) {
            return split(plus_column(moved(y_ref, d), offset)); // about the point: absolute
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
    [[nodiscard]] constexpr SteadyTargetPoint<NX, NU, T> shift(const ColVec<NZ, T>& y_ref, const ColVec<ND, T>& d = ColVec<ND, T>{}) const { return split(moved(y_ref, d)); }

    /**
     * @brief @p y_ref less its value at the operating point, the difference formed before the maps
     *        multiply it (detail::formed): the reference anchor() runs the target's move on. @p y_ref
     *        itself (no copy) where the target holds no reference.
     */
    [[nodiscard]] constexpr decltype(auto) reference_at(const ColVec<NZ, T>& y_ref) const {
        if constexpr (kReference) {
            return formed(minus_column(y_ref, reference));
        } else {
            return (y_ref);
        }
    }

    // ---- a filter's anchor --------------------------------------------------------------

    /**
     * @brief Move @p estimator's anchor to the target for @p y_ref about the reference point
     *        (@p x_ref, @p u_ref) under its d̂: x_a = x_t + x*, u_a = u_t + u*.
     */
    template<typename Estimator>
        requires(ND > 0)
    constexpr void anchor(
        Estimator&           estimator,
        const ColVec<NZ, T>& y_ref,
        const ColVec<NX, T>& x_ref = ColVec<NX, T>{},
        const ColVec<NU, T>& u_ref = ColVec<NU, T>{}
    ) const {
        static_assert(same_point<Estimator>(),
                      "The target and the estimator are about the same operating point: give it to both designs "
                      "(the law's design, whose res.target this is, and design::kalman or design::observer), or to neither.");
        if constexpr (kPoint) {
            static_cast<void>(anchor_shift(estimator, reference_at(y_ref), x_ref, u_ref));
        } else {
            const auto p = equilibrium(y_ref, estimator.disturbance_estimate());
            estimator.anchor(ColVec<NX, T>(p.x + x_ref), ColVec<NU, T>(p.u + u_ref), x_ref, u_ref);
        }
    }

    /**
     * @brief anchor(estimator, y_ref, x_ref, u_ref) under the measured disturbance @p d too.
     */
    template<typename Estimator, size_t NM>
        requires(NM > 0 && NM < ND)
    constexpr void anchor(Estimator& estimator, const ColVec<NZ, T>& y_ref, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d) const {
        static_assert(same_point<Estimator>(),
                      "The target and the estimator are about the same operating point: give it to both designs "
                      "(the law's design, whose res.target this is, and design::kalman or design::observer), or to neither.");
        if constexpr (kPoint) {
            static_cast<void>(anchor_shift(estimator, reference_at(y_ref), x_ref, u_ref, d));
        } else {
            const ColVec<ND - NM, T> d_hat = estimator.disturbance_estimate();
            const auto               p = equilibrium(y_ref, stacked(d_hat, d));
            const ColVec<NU + NM, T> u_a = stacked(ColVec<NU, T>(p.u + u_ref), d);
            estimator.anchor(ColVec<NX, T>(p.x + x_ref), u_a, x_ref, stacked(u_ref, ColVec<NM, T>{}));
        }
    }

    /**
     * @brief Move @p estimator's anchor to the target's move from the operating point with
     *        @p y_ref_move, a reference less its value at the point, about (@p x_ref, @p u_ref) under
     *        its d̂.
     */
    template<typename Estimator>
        requires(ND > 0)
    [[nodiscard]] constexpr SteadyTargetPoint<NX, NU, T> anchor_shift(
        Estimator&           estimator,
        const ColVec<NZ, T>& y_ref_move,
        const ColVec<NX, T>& x_ref = ColVec<NX, T>{},
        const ColVec<NU, T>& u_ref = ColVec<NU, T>{}
    ) const {
        SteadyTargetPoint<NX, NU, T> p = shift(y_ref_move, estimator.disturbance_estimate());
        p.x += x_ref;
        p.u += u_ref;
        detail::Access::anchor_from_point(estimator, p.x, p.u, x_ref, u_ref);
        return p;
    }

    /** @brief anchor_shift(estimator, y_ref_move, x_ref, u_ref) under the measured disturbance @p d too. */
    template<typename Estimator, size_t NM>
        requires(NM > 0 && NM < ND)
    [[nodiscard]] constexpr SteadyTargetPoint<NX, NU, T> anchor_shift(
        Estimator& estimator, const ColVec<NZ, T>& y_ref_move, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d
    ) const {
        SteadyTargetPoint<NX, NU, T> p = shift(y_ref_move, stacked(ColVec<ND - NM, T>(estimator.disturbance_estimate()), d));
        p.x += x_ref;
        p.u += u_ref;
        detail::Access::anchor_from_point(estimator, p.x, stacked(p.u, d), x_ref, stacked(u_ref, ColVec<NM, T>{}));
        return p;
    }

private:
    // ---- private helpers ----------------------------------------------------------------

    /** @brief Whether @p Estimator runs about an operating point exactly when the target does: the anchor's units agree. */
    template<typename Estimator>
    [[nodiscard]] static constexpr bool same_point() {
        constexpr bool about = requires(const Estimator& e) { e.operating_point(); };
        return about == kPoint;
    }

    /** @brief target_d·@p d + target_y_ref·@p y_ref, stacked [x_t; u_t]: no offset. */
    constexpr ColVec<NX + NU, T> moved(const ColVec<NZ, T>& y_ref, const ColVec<ND, T>& d) const {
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
    [[nodiscard]] static constexpr SteadyTargetPoint<NX, NU, T> split(const ColVec<NX + NU, T>& s) {
        SteadyTargetPoint<NX, NU, T> p{};
        for (size_t i = 0; i < NX; ++i) {
            p.x(i) = s(i);
        }
        for (size_t i = 0; i < NU; ++i) {
            p.u(i) = s(NX + i);
        }
        return p;
    }
};

/** @brief Deduce the target from its design, keeping the result's scalar. */
template<size_t NX, size_t NU, size_t ND, size_t NZ, typename T, TargetParts Parts>
SteadyStateTarget(const SteadyStateTargetResult<NX, NU, ND, NZ, T, Parts>&) -> SteadyStateTarget<NX, NU, ND, NZ, T, Matrix<NX + NU, ND, T>, Matrix<NX + NU, NZ, T>, Parts>;

/**
 * @brief The [x̂; d̂] per unit of motion and reading, [x̂⁺ − x̂; ŷ], on a filter's model @p m whose last
 *        @p ND states are the disturbances: the pseudoinverse of [A − I, B_d; C, C_d], which
 *        FixedGainObserver::refit multiplies on a switch
 *
 * The matrix has full column rank where the design succeeded, so its QR gives it. 0, which leaves the
 * estimate where it is, where the scalar T loses that rank.
 */
template<size_t ND, StateSpaceModel Sys>
constexpr Matrix<Sys::states, Sys::states - ND + Sys::outputs, typename Sys::scalar> motion_inverse(const Sys& m) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    constexpr size_t        NXE = NX - ND;
    Matrix<NXE + NY, NX, T> motion{};
    mat::block<NXE, NX>(motion, 0, 0) = Matrix<NXE, NX, T>(mat::block<NXE, NX>(m.A, 0, 0));
    for (size_t i = 0; i < NXE; ++i) {
        motion(i, i) -= T{1};
    }
    mat::block<NY, NX>(motion, NXE, 0) = m.C;
    const auto qr = mat::qr_decompose(motion);
    const auto inverse = mat::solve(qr.R.upper_triangle(), Matrix<NX, NXE + NY, T>(qr.Q.transpose()));
    return inverse ? *inverse : Matrix<NX, NXE + NY, T>{};
}

} // namespace damp::detail

namespace damp::design::detail {
using ::damp::detail::SteadyStateTargetResult;
using ::damp::detail::TargetParts; // a design forms its target's parts, SteadyStateTargetResult<…, TargetParts::point>
} // namespace damp::design::detail
