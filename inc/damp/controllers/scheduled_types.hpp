// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/scheduled.hpp"

/**
 * @file scheduled_types.hpp
 * @brief Defines what design::schedule takes and returns: the SwitchHysteresis option and the table, ScheduleResult.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {
namespace design {

/**
 * @struct SwitchHysteresis
 * @brief Keeps a table of MPC designs from switching back and forth where the scheduling variable
 *        moves about a boundary.
 *
 * The law of a table of `design::mpc` designs runs one design at a time, that of the nearest grid
 * point, so the boundary between two points is halfway between them. With a margin the law leaves
 * the design it runs only where the variable is past that boundary by more than the margin, so a
 * noisy or a slowly moving variable does not switch it on every tick. Take a margin above the
 * variable's noise.
 *
 * @code
 * // the design at 100 runs up to 160, and the one at 200 down to 140
 * static constexpr auto kTable = design::schedule({100.0, 200.0}, mpc_at, design::SwitchHysteresis{.margin = 10.0});
 * @endcode
 *
 * The margin is below half of the smallest gap between two neighbouring points
 * (`DesignStatus::invalid_parameter` otherwise), so at a grid point the law always runs that point's
 * design. Left out, it is 0 and the law switches at the boundary.
 *
 * A table whose gains are interpolated has no boundary, and does not take one.
 */
struct SwitchHysteresis {
    using option_kind = kind::SwitchHysteresis; ///< Design option kind
    double margin{0};                           ///< How far past the boundary the variable goes before the law switches, in its units; finite and ≥ 0 (0: at the boundary)
};

} // namespace design

namespace detail {

/**
 * @brief The index of the first grid point of @p points that a table does not run at in the scalar
 *        @p T: one that is not finite there, not above the one before it, two points T does not tell
 *        apart, or not far enough above it for the margin @p hysteresis on a switch, NP for none
 */
template<typename T, size_t NP, typename U>
[[nodiscard]] constexpr size_t grid_failure(const ColVec<NP, U>& points, U hysteresis) {
    const T margin = static_cast<T>(hysteresis);
    for (size_t i = 0; i < NP; ++i) {
        const T at = static_cast<T>(points(i));
        if (!damp::isfinite(at)) {
            return i;
        }
        if (i > 0) { // both finite: the comparisons are of numbers
            const T gap = at - static_cast<T>(points(i - 1));
            if (!(gap > T{0}) || !damp::finite_non_negative(margin) || (margin > T{0} && !(margin < T{0.5} * gap))) {
                return i;
            }
        }
    }
    return NP;
}

} // namespace detail

namespace design {
namespace detail {
using ::damp::detail::grid_failure;
} // namespace detail

/**
 * @brief Holds a table of designs over one scheduling variable, from design::schedule: the grid
 *        points, a design at each, and whether every one succeeded.
 *
 * Deploy it as `Law<kTable, T>`, whose `set_schedule(p)` interpolates the designs' gains about p, or
 * for `design::mpc` designs runs the one of the grid point nearest p. Every design has the type `design_fn` returns, so the same sizes and the same options' kinds.
 *
 * @tparam Design The type of each point's design, such as `PIDResult<double>`
 * @tparam NP     The number of grid points, at least 2
 * @tparam T      The scalar of the points
 */
template<typename Design, size_t NP, typename T = double>
struct [[nodiscard]] ScheduleResult {
    static_assert(NP >= 2, "design::schedule: a table needs two points or more; a table of one point is its design.");

    using point_design = Design;          ///< The type of each point's design
    using scalar = T;                     ///< The scalar of the points
    static constexpr size_t kPoints = NP; ///< The number of grid points

    ColVec<NP, T>           points{};                            ///< The scheduling variable at each grid point, strictly increasing
    damp::array<Design, NP> designs{};                           ///< The design at each grid point
    bool                    success{false};                      ///< status == DesignStatus::ok
    DesignStatus            status{DesignStatus::not_converged}; ///< ok, a failed point's own status, invalid_parameter for the points, or not_schedulable
    size_t                  failed_point{NP};                    ///< The index of the point that failed or differs from point 0 (NP: none)
    T                       hysteresis{0};                       ///< How far past the boundary between two points a table of MPC designs switches (a SwitchHysteresis; 0: at the boundary)

    /**
     * @brief Returns the table with its points and every design in another scalar: failed with
     *        `invalid_parameter` at the first point that is not finite in U or not above the one
     *        before it there, two points U does not tell apart, and with a design's own status
     *        where its `as<U>()` refuses it, as an MPC's whose Hessian does not factor in U.
     */
    template<typename U>
    constexpr ScheduleResult<damp::remove_cvref_t<decltype(damp::as<U>(damp::declval<const Design&>()))>, NP, U> as() const {
        ScheduleResult<damp::remove_cvref_t<decltype(damp::as<U>(damp::declval<const Design&>()))>, NP, U> out{};
        out.points = damp::as<U>(points);
        for (size_t i = 0; i < NP; ++i) {
            out.designs[i] = damp::as<U>(designs[i]);
        }
        out.success = success;
        out.status = status;
        out.failed_point = failed_point;
        out.hysteresis = static_cast<U>(hysteresis);
        const auto fail = [&out](size_t i, DesignStatus why) {
            out.success = false;
            out.status = why;
            out.failed_point = i;
            return out;
        };
        if (success) {
            if (const size_t i = detail::grid_failure<U>(points, hysteresis); i < NP) {
                return fail(i, DesignStatus::invalid_parameter); // two points that U does not tell apart, or one past its range
            }
            for (size_t i = 0; i < NP; ++i) {
                if (!out.designs[i].success) {
                    return fail(i, out.designs[i].status);
                }
            }
        }
        return out;
    }
};

} // namespace design

} // namespace damp
