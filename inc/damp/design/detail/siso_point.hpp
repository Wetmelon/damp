// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file siso_point.hpp
 * @brief The operating point a one-input law's design works about, the loop's u_op and y_op: its
 *        check, its value among the options, and the one a plant carries or gives
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/parts.hpp"
#include "damp/holds.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"

namespace damp::design::detail {

/** @brief Whether the OperatingPoint @p Given is a loop's with no plant's states: at most one `.u`, one `.y`, and no `.x`. */
template<typename Given>
inline constexpr bool is_loop_point = Given::states == 0 && loop_point_fits<Given::inputs, Given::outputs>;

/**
 * @brief The compile-time check of a point given with no states to place it on (a step test's model, a
 *        TransferFunction, or a spec or gains alone): the loop's `.u` and `.y`, `.y` given, and no `.x`
 * @return It passes, or no point is given
 */
template<typename... Opts>
consteval bool check_loop_point() {
    if constexpr (option_count<kind::OperatingPoint, Opts...> == 0) {
        return true;
    } else {
        using Given = option_t<kind::OperatingPoint, void, Opts...>;
        constexpr bool kStateless = Given::states == 0;
        constexpr bool kSiso = Given::inputs <= 1 && Given::outputs <= 1;
        constexpr bool kReads = !kSiso || Given::outputs == 1;
        static_assert(
            kStateless,
            "This design has no plant's states (a step test's model, a TransferFunction, or a spec or gains alone): "
            "its operating point is the loop's input and output there, OperatingPoint{.x = {}, .u = {u_op}, .y = {y_op}}, its .x empty."
        );
        static_assert(kSiso, "The point is the loop's: this law has one input and one output, .u one entry and .y one.");
        static_assert(
            kReads,
            "The point is the loop's input and output, and a deviation model does not say its y: give .y, OperatingPoint{.x = {}, .u = {u_op}, .y = {y_op}}."
        );
        return is_loop_point<Given>;
    }
}

/** @brief The type of the loop's point among @p Opts in the scalar @p T: NoPoint where none is given. */
template<typename T, typename... Opts>
using loop_point_t = damp::conditional_t<(option_count<kind::OperatingPoint, Opts...> > 0), OperatingPoint<0, 1, 1, T>, NoPoint>;

/** @brief The loop's point among @p opts (check_loop_point's), in @p T: `.u` left out is 0; NoPoint where none is given. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr loop_point_t<T, Opts...> loop_point(const Opts&... opts) {
    if constexpr (option_count<kind::OperatingPoint, Opts...> == 0) {
        (static_cast<void>(opts), ...);
        return NoPoint{};
    } else {
        using Given = option_t<kind::OperatingPoint, void, Opts...>;
        const Given                given = the<kind::OperatingPoint>(opts...);
        OperatingPoint<0, 1, 1, T> out{};
        if constexpr (Given::inputs == 1) {
            out.u = damp::as<T>(given.u);
        }
        if constexpr (Given::outputs == 1) {
            out.y = damp::as<T>(given.y);
        }
        return out;
    }
}

/** @brief The loop's point among @p opts written into the result @p out: false, a refusal, where an entry is not finite; nothing to write without one. */
template<typename Result, typename... Opts>
[[nodiscard]] constexpr bool take_loop_point(Result& out, const Opts&... opts) {
    if constexpr (option_count<kind::OperatingPoint, Opts...> > 0) {
        out.operating_point = loop_point<damp::remove_cvref_t<decltype(out.Ts)>>(opts...);
        return point_finite(out.operating_point);
    } else {
        static_cast<void>(out);
        (static_cast<void>(opts), ...);
        return true;
    }
}

/** @brief What a SISO design's result holds of the options @p Opts: a Handover's fade and an OperatingPoint's point. */
template<typename... Opts>
inline constexpr Holds siso_parts = part_if((option_count<kind::Handover, Opts...> > 0), Holds::handover) | part_if((option_count<kind::OperatingPoint, Opts...> > 0), Holds::point);

/** @brief siso_parts of a design on the plant @p P, which may carry a point of its own (a linearization about one). */
template<typename P, typename... Opts>
inline constexpr Holds siso_plant_parts = [] {
    if constexpr (PlantModel<P>) {
        return siso_parts<Opts...> | part_if(carries_point<P>(), Holds::point);
    } else {
        return siso_parts<Opts...>;
    }
}();

/** @brief The compile-time check of a one-input design's point on the plant @p P: check_point's on a StateSpace or a linearization, else check_loop_point's. */
template<typename P, typename... Opts>
consteval bool check_siso_plant_point() {
    if constexpr (PlantModel<P>) {
        return check_point<P, Opts...>();
    } else {
        return check_loop_point<Opts...>();
    }
}

/** @brief The point a one-input design on @p plant works about, whole (point_of), or the loop's among @p opts where the plant is no PlantModel (a TransferFunction); NoPoint for none. */
template<typename T, typename P, typename... Opts>
[[nodiscard]] constexpr auto siso_plant_point(const P& plant, const Opts&... opts) {
    if constexpr (PlantModel<P>) {
        return point_of(plant, opts...);
    } else {
        static_cast<void>(plant);
        return loop_point<T>(opts...);
    }
}

/**
 * @brief @p design called with @p opts, the OperatingPoint among them now the loop's u and y of the
 *        whole point @p point, wherever it came from: a linearization's reaches the design as an option
 */
template<typename Point, typename Design, typename... Opts>
[[nodiscard]] constexpr auto at_loop_point(const Point& point, const Design& design, const Opts&... opts) {
    if constexpr (!has_point<Point>) {
        static_cast<void>(point);
        return design(opts...);
    } else {
        using T = damp::remove_cvref_t<decltype(point.u(0))>;
        const OperatingPoint<0, 1, 1, T> loop{.x = {}, .u = point.u, .y = point.y};
        return call_without<kind::OperatingPoint>([&](const auto&... kept) { return design(kept..., loop); }, opts...);
    }
}

} // namespace damp::design::detail
