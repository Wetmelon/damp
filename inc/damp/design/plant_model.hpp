// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file plant_model.hpp
 * @brief PlantModel: what a design on a linear model takes as its plant, a StateSpace or a model
 *        linearized about a point (design::linearize's result), and the one place a design reads it
 *
 * A design on a model has two forms, fn(sys, …, opts...) and fn(plant, Ts, …, opts...), and the
 * plant in either is a PlantModel: a StateSpace, or a model that carries its own operating point
 * (LinearizationResult, and anything else with to_state_space(), operating_point, at_rest(),
 * success, and status). Each design reads it through design::detail::plant_of, point_of, and
 * model_status, so the forms stay two and the branching is here. A linearization that says it is
 * about no point (about_point false: design::linearize without an OperatingPoint) runs as its
 * StateSpace, about no point.
 *
 * A law or a filter about a point treats it as a rest point: it holds x_op with u_op and predicts
 * no motion there. A linearization knows whether that is so (its drift, the model's ẋ at the
 * point), and model_status refuses one that is not at rest, for every design that takes a
 * PlantModel. A StateSpace with an OperatingPoint option has no model to ask: the caller states
 * that the StateSpace is the deviation's about that point.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export
#include "damp/systems/state_space.hpp"

namespace damp::design {

namespace detail {

using ::damp::detail::is_state_space_v; // a StateSpace: the plant as it is
using ::damp::detail::point_finite;     // a point's: every entry finite, a design refuses one that is not with invalid_parameter

} // namespace detail

/**
 * @brief A model linearized about a point: its StateSpace from to_state_space(), the point as
 *        operating_point (an OperatingPoint{.x, .u, .y}), whether the model rests there as
 *        at_rest(), and success and status, as design::linearize's LinearizationResult has them
 */
template<typename P>
concept LinearizedModel = requires(const P& p) {
    p.to_state_space();
    p.operating_point;
    { p.at_rest() } -> damp::convertible_to<bool>;
    p.success;
    p.status;
} && detail::is_state_space_v<damp::remove_cvref_t<decltype(damp::declval<const P&>().to_state_space())>>;

/**
 * @brief The plant of a design on a linear model: a StateSpace, whose point is given as an
 *        OperatingPoint option (zero without one), or a LinearizedModel, which carries its own
 */
template<typename P>
concept PlantModel = detail::is_state_space_v<P> || LinearizedModel<P>;

namespace detail {

/** @brief No operating point: the design's model is about the origin, and its law works in its units as they are. */
struct NoPoint {
    /** @brief The same in any scalar: still none. */
    template<typename U>
    [[nodiscard]] constexpr NoPoint as() const {
        static_assert(detail::member_count<NoPoint> == 0, "NoPoint: a member added here needs a line in as<U>()");
        return {};
    }
};

/** @brief Whether @p P is an operating point a design took (not NoPoint). */
template<typename P>
inline constexpr bool has_point = !damp::is_same_v<damp::remove_cvref_t<P>, NoPoint>;

/** @brief Whether a design on the plant @p P runs about a point the plant carries: a linearized model's about_point, true where it does not say, false for a StateSpace (whose point is an option). */
template<typename P>
consteval bool carries_point() {
    if constexpr (is_state_space_v<P>) {
        return false;
    } else if constexpr (requires { P::about_point; }) {
        return P::about_point;
    } else {
        return true;
    }
}

/** @brief The StateSpace of a plant: itself, or a linearized model's to_state_space(). */
template<PlantModel P>
[[nodiscard]] constexpr decltype(auto) plant_of(const P& plant) {
    if constexpr (detail::is_state_space_v<P>) {
        return (plant);
    } else {
        return plant.to_state_space();
    }
}

/** @brief The StateSpace type of a plant @p P. */
template<PlantModel P>
using plant_t = damp::remove_cvref_t<decltype(plant_of(damp::declval<const P&>()))>;

/** @brief A StateSpace's sizes and scalar, read at compile time. */
template<typename S>
struct plant_shape {};

/** @brief A StateSpace's. */
template<size_t NX_, size_t NU_, size_t NY_, typename T_, size_t NW_, size_t NV_>
struct plant_shape<StateSpace<NX_, NU_, NY_, T_, NW_, NV_>> {
    static constexpr size_t NX = NX_; ///< States
    static constexpr size_t NU = NU_; ///< Inputs
    static constexpr size_t NY = NY_; ///< Outputs
    static constexpr size_t NW = NW_; ///< Process noise inputs
    static constexpr size_t NV = NV_; ///< Measurement noise inputs
    using T = T_;                     ///< Scalar
};

/** @brief The states of a plant @p P. */
template<PlantModel P>
inline constexpr size_t plant_states = plant_shape<plant_t<P>>::NX;

/** @brief The inputs of a plant @p P. */
template<PlantModel P>
inline constexpr size_t plant_inputs = plant_shape<plant_t<P>>::NU;

/** @brief The outputs of a plant @p P. */
template<PlantModel P>
inline constexpr size_t plant_outputs = plant_shape<plant_t<P>>::NY;

/** @brief The scalar of a plant @p P. */
template<PlantModel P>
using plant_scalar_t = plant_shape<plant_t<P>>::T;

/**
 * @brief Whether a plant's model is refused before any design runs on it: ok for a StateSpace; for
 *        a linearization its own status where it failed, and not_at_rest where its point is not
 *        an equilibrium of its model (at_rest(): the model's ẋ there against the rounding of its
 *        terms, or the RestTolerance linearize was given)
 *
 * Every design that takes a PlantModel calls it, so each refuses a point that is not at rest: its
 * law or filter would hold x_op with u_op, where the model moves. The linearization keeps the
 * tolerance it was given, so each design makes the decision linearize was told to. A StateSpace
 * has no model to ask, with or without an OperatingPoint option. A linearization about no point (at the origin,
 * carries_point false) is also refused, with output_offset, where its output there is not 0
 * (reads_zero()): its law reads y as it is, and would take that offset for a deviation.
 */
template<PlantModel P>
constexpr DesignStatus model_status(const P& plant) {
    if constexpr (detail::is_state_space_v<P>) {
        static_cast<void>(plant);
        return DesignStatus::ok;
    } else if (!plant.success) {
        return plant.status;
    } else if constexpr (!carries_point<P>()) {
        if (!plant.at_rest()) {
            return DesignStatus::not_at_rest;
        }
        return plant.reads_zero() ? DesignStatus::ok : DesignStatus::output_offset;
    } else {
        return plant.at_rest() ? DesignStatus::ok : DesignStatus::not_at_rest;
    }
}

/**
 * @brief The compile-time check of a plant's point, the same in every design that takes one: no
 *        OperatingPoint option beside a plant that carries its own, and a point given as an option
 *        of the plant's sizes, each field its count or left out.
 * @return They pass
 */
template<typename P, typename... Opts>
consteval bool check_point() {
    constexpr bool kOption = option_count<kind::OperatingPoint, Opts...> > 0;
    constexpr bool kOnce = detail::is_state_space_v<P> || !kOption;
    static_assert(
        kOnce,
        "A linearization's operating point is linearize's option, where its Jacobians are: give it there, "
        "design::fn(design::linearize(f, h, OperatingPoint{...}), kTs, ...), with no OperatingPoint option beside the plant."
    );
    if constexpr (kOnce && kOption) {
        using Given = option_t<kind::OperatingPoint, void, Opts...>;
        constexpr bool kSized = (Given::states == 0 || Given::states == plant_states<P>) && (Given::inputs == 0 || Given::inputs == plant_inputs<P>)
                             && (Given::outputs == 0 || Given::outputs == plant_outputs<P>);
        static_assert(kSized, "An OperatingPoint is the plant's: .x one entry per state, .u one per input, .y one per output, each one left out where it is zero (.y: C·x + D·u).");
        static_assert(plant_outputs<P> > 0, "An operating point's y is the plant's outputs: a plant with none takes no point.");
        return kSized && plant_outputs<P> > 0;
    } else {
        return kOnce;
    }
}

/**
 * @brief The point a design on @p plant runs about, whole, in the plant's scalar: a linearized
 *        model's own where it carries one (carries_point), NoPoint where it does not, else the
 *        OperatingPoint among @p opts, its fields left out filled (x and u zero, y the model's
 *        C·x + D·u there), else NoPoint
 */
template<PlantModel P, typename... Opts>
[[nodiscard]] constexpr auto point_of(const P& plant, const Opts&... opts) {
    using T = plant_scalar_t<P>;
    constexpr size_t NX = plant_states<P>;
    constexpr size_t NU = plant_inputs<P>;
    constexpr size_t NY = plant_outputs<P>;
    if constexpr (carries_point<P>()) {
        (static_cast<void>(opts), ...);
        return damp::as<T>(plant.operating_point);
    } else if constexpr (!detail::is_state_space_v<P>) {
        (static_cast<void>(opts), ...);
        static_cast<void>(plant);
        return NoPoint{}; // a linearization about no point: the plain design on its Jacobians
    } else if constexpr (option_count<kind::OperatingPoint, Opts...> == 0) {
        static_cast<void>(plant);
        return NoPoint{};
    } else {
        using Given = option_t<kind::OperatingPoint, void, Opts...>;
        const Given                   given = the<kind::OperatingPoint>(opts...);
        OperatingPoint<NX, NU, NY, T> out{};
        if constexpr (Given::states == NX) {
            out.x = damp::as<T>(given.x);
        }
        if constexpr (Given::inputs == NU) {
            out.u = damp::as<T>(given.u);
        }
        if constexpr (Given::outputs == NY) {
            out.y = damp::as<T>(given.y);
        } else {
            out.y = ColVec<NY, T>((plant.C * out.x) + (plant.D * out.u)); // the model's own output at the point
        }
        return out;
    }
}

/** @brief No point: nothing to refuse. */
[[nodiscard]] constexpr bool point_finite(const NoPoint& /*none*/) {
    return true;
}

/** @brief The outputs of a point a design took: the plant's NY, 0 for none (the size its result and runtime carry). */
template<typename Point>
inline constexpr size_t point_outputs = 0;

/** @brief An OperatingPoint's. */
template<size_t NX, size_t NU, size_t NY, typename T>
inline constexpr size_t point_outputs<OperatingPoint<NX, NU, NY, T>> = NY;

} // namespace detail
} // namespace damp::design
