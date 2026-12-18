// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file lq_parts.hpp
 * @brief The parts the LQ laws, the MPC, and their designs share: the applied-input record, a
 *        reference point on a law's model, and a target's offset about an operating point.
 */

#include "damp/backend.hpp"
#include "damp/detail/law.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/point_plant.hpp"
#include "damp/systems/operating_point.hpp"

namespace damp {
namespace detail {

/**
 * @brief A law's memory of the input applied this period: what its time update predicts with, and
 *        the base of its next move.
 *
 * The command is the input applied until a back_calculate says otherwise: each command writes it,
 * and a back_calculate after it overwrites it, so the time update takes it with no flag to test.
 * Back-calculation in the sense of anti-windup: the law learns the input that actually went out
 * (after the actuator's clamp, with any feedforward added outside it); its integrators compare it
 * with what they asked for, which they hold themselves with the feedforward added
 * (IntegralAction::asked), so the record keeps the feedforward only where a move limit's base, the
 * law's share u_sat − u_ff, reads it. The command itself is not kept: no tick reads it once the
 * applied input has replaced it. A command is once a period: a second one moves from the first.
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006): back-calculation anti-windup
 * @see "Computer-Controlled Systems" (Åström & Wittenmark, 1997): the observer driven by the
 *      applied input
 *
 * @tparam NU Inputs
 * @tparam T  Scalar
 * @tparam Feedforward Whether the law reads the feedforward back (its move's base): kept only then, and reset by each command
 */
template<size_t NU, typename T, bool Feedforward = true>
struct AppliedRecord {
    using HeldFeedforward = maybe<Feedforward, ColVec<NU, T>, OffSlot::applied_feedforward>; ///< u_ff, where the law reads it

    ColVec<NU, T>                         applied{};     ///< The input applied this period: the last command, or what back_calculate recorded after it
    [[no_unique_address]] HeldFeedforward feedforward{}; ///< The feedforward added outside the law with it (0 after a command)

    /** @brief The command @p u went out: the input applied, with no feedforward, until a back_calculate. */
    constexpr void emit(const ColVec<NU, T>& u) {
        applied = u;
        if constexpr (Feedforward) {
            feedforward = ColVec<NU, T>{};
        }
    }

    /** @brief Record the input that went out and the feedforward added to the command. */
    constexpr void record(const ColVec<NU, T>& u_sat, const ColVec<NU, T>& u_ff) {
        applied = u_sat;
        if constexpr (Feedforward) {
            feedforward = u_ff;
        } else {
            static_cast<void>(u_ff);
        }
    }
};

/** @brief The applied-input record of a law that keeps none (no filter or integrators to feed): an empty type. */
struct NoAppliedRecord {};

/**
 * @brief A reference point (@p x_ref, @p u_ref) on a law's model: x*, then u* in each of its NID
 *        delay states per input, the input that holds the point. Shared by the LQ and MPC runtimes.
 */
template<size_t NID, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr ColVec<NX + (NID * NU), T> on_law_model(const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref) {
    if constexpr (NID == 0) {
        static_cast<void>(u_ref);
        return x_ref;
    } else {
        ColVec<NX + (NID * NU), T> out{};
        for (size_t i = 0; i < NX; ++i) {
            out(i) = x_ref(i);
        }
        for (size_t i = NX; i < NX + (NID * NU); ++i) {
            out(i) = u_ref((i - NX) % NU);
        }
        return out;
    }
}

/**
 * @brief The offset of a steady-state target about the operating point @p op: [x_t; u_t] at d = 0
 *        and y_ref at the point, @p map·y_op, which makes target_d·d + target_y_ref·y_ref + offset absolute with y_ref
 *        in y's units. The point on the target's model (filter_point, @p NID input delay states per
 *        input) less @p target_y_ref·map·y_op, @p map the outputs y_ref holds (none: the point itself).
 *        design::detail::steady_state_target's and design::state_feedback's, and set_operating_point's at
 *        run time.
 */
template<size_t NID, size_t NS, size_t NZ, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr ColVec<NS, T> target_offset(const Matrix<NS, NZ, T>& target_y_ref, const Matrix<NZ, NY, T>& map, const design::OperatingPoint<NX, NU, NY, T>& op) {
    static_assert(NS >= NU, "The target is [x_t; u_t].");
    const auto    on_model = filter_point<NS - NU, NU, NID>(op);
    ColVec<NS, T> offset = stacked(on_model.x, on_model.u);
    if constexpr (NZ > 0) {
        offset -= target_y_ref * ColVec<NZ, T>(map * op.y);
    } else {
        static_cast<void>(target_y_ref);
        static_cast<void>(map);
    }
    return offset;
}

/** @brief A reference point @p ref on a filter's model of N states: the law's, then 0 on the delay states of late readings, which the law does not read. */
template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr ColVec<N, T> on_filter_model(const ColVec<M, T>& ref) {
    static_assert(M <= N, "The filter's model holds the law's.");
    if constexpr (N == M) {
        return ref;
    } else {
        ColVec<N, T> out{};
        for (size_t i = 0; i < M; ++i) {
            out(i) = ref(i);
        }
        return out;
    }
}

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::target_offset;

} // namespace detail
} // namespace design
} // namespace damp
