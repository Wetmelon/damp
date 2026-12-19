// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file point_plant.hpp
 * @brief A plant's operating point on a filter's or a law's model, which holds more than the plant
 *        (delay states, a measured disturbance's input): PointPlant, filter_point, plant_point.
 */

#include "damp/backend.hpp"
#include "damp/holds.hpp"
#include "damp/systems/operating_point.hpp"

namespace damp {
namespace detail {

/**
 * @brief The plant behind a filter's model, for a filter about an operating point: what places the
 *        plant's point on the model (filter_point) and sizes the point the filter reports.
 *
 * A filter's sizes are its model's, which holds more than the plant with an input delay, a late
 * reading or a measured disturbance. So a filter about a point names its plant in its type: the
 * last parameter of design::ObserverResult, and of the stores HeldObserver and HeldKalman, is the
 * PointPlant of a design about a point and `false` for one about none (about_point, plant_about).
 */
struct PointPlant {
    size_t states{0};       ///< The plant's states
    size_t inputs{0};       ///< The plant's inputs, before a measured disturbance's
    size_t input_delays{0}; ///< Input delay states per input

    /** @brief Whether two points are of the same plant. */
    [[nodiscard]] friend constexpr bool operator==(const PointPlant&, const PointPlant&) = default;
};

/** @brief Whether @p About, the point parameter of a filter design or of a filter's store, names a plant: the PointPlant of a design about an operating point, `false` for one about none. */
template<auto About>
inline constexpr bool about_point = damp::is_same_v<damp::remove_cvref_t<decltype(About)>, PointPlant>;

/** @brief Whether @p About is a point parameter at all: `false`, or a PointPlant. */
template<auto About>
[[nodiscard]] consteval bool point_parameter() {
    if constexpr (about_point<About>) {
        return true;
    } else if constexpr (damp::is_same_v<damp::remove_cvref_t<decltype(About)>, bool>) {
        return !About;
    } else {
        return false;
    }
}

/** @brief The plant the point parameter @p About names; no plant (zeros) for a design about no point. */
template<auto About>
[[nodiscard]] consteval PointPlant plant_about() {
    if constexpr (about_point<About>) {
        return About;
    } else {
        return PointPlant{};
    }
}

/** @brief Whether the point parameters @p A and @p B agree: both about no point, or about a point of the same plant. */
template<auto A, auto B>
[[nodiscard]] consteval bool same_about() {
    if constexpr (about_point<A> && about_point<B>) {
        return A == B;
    } else {
        return !about_point<A> && !about_point<B>;
    }
}

/** @brief The point parameter of a filter about a point of the plant of these sizes where @p H holds one (Holds::point), of one about none (`false`) otherwise. */
template<Holds H, size_t NX, size_t NU, size_t NID>
inline constexpr auto about_plant = false;

/** @brief About a point: the plant's sizes. */
template<size_t NX, size_t NU, size_t NID>
inline constexpr PointPlant about_plant<Holds::point, NX, NU, NID> = PointPlant{.states = NX, .inputs = NU, .input_delays = NID};

/**
 * @brief A plant's operating point @p op on a filter's model of @p NXE states before its
 *        disturbance and @p NUK inputs, the plant @p plant: x, then the point's u in each of its
 *        delay states per input, then its y in each delay state of a late reading, which holds a
 *        reading already taken; the inputs u, then 0 for a measured disturbance's after them. An
 *        @p op without .x or without .u (@p GX or @p GU of 0) reads 0 there.
 */
template<size_t NXE, size_t NUK, size_t GX, size_t GU, size_t NY, typename T>
[[nodiscard]] constexpr design::OperatingPoint<NXE, NUK, NY, T> filter_point(const design::OperatingPoint<GX, GU, NY, T>& op, const PointPlant& plant) {
    const size_t                            nxl = plant.states + (plant.input_delays * plant.inputs);
    design::OperatingPoint<NXE, NUK, NY, T> out{};
    for (size_t i = 0; i < NXE; ++i) {
        if (i < plant.states) {
            if constexpr (GX > 0) {
                out.x(i) = (i < GX) ? op.x(i) : T{0};
            }
        } else if (i < nxl) {
            if constexpr (GU > 0) {
                out.x(i) = op.u((i - plant.states) % GU);
            }
        } else if constexpr (NY > 0) {
            out.x(i) = op.y((i - nxl) % NY);
        }
    }
    if constexpr (GU > 0) {
        for (size_t j = 0; j < GU && j < NUK; ++j) {
            out.u(j) = op.u(j);
        }
    }
    out.y = op.y;
    return out;
}

/**
 * @brief The plant's own point of the point @p on_model on a filter's model: its first @p NX
 *        states, its first @p NU inputs and its y, what filter_point placed there. What a filter
 *        about a point reports as its operating_point().
 */
template<size_t NX, size_t NU, size_t NXE, size_t NUK, size_t NY, typename T>
[[nodiscard]] constexpr design::OperatingPoint<NX, NU, NY, T> plant_point(const design::OperatingPoint<NXE, NUK, NY, T>& on_model) {
    static_assert(NX <= NXE && NU <= NUK, "The filter's model holds the plant's states and inputs first.");
    design::OperatingPoint<NX, NU, NY, T> out{};
    for (size_t i = 0; i < NX; ++i) {
        out.x(i) = on_model.x(i);
    }
    for (size_t j = 0; j < NU; ++j) {
        out.u(j) = on_model.u(j);
    }
    out.y = on_model.y;
    return out;
}

/**
 * @brief A plant's operating point @p op on a filter's model of @p NXE states before its
 *        disturbance and @p NUK inputs, @p NID delay states per input (filter_point on the
 *        PointPlant of these sizes). design::observer's and design::state_feedback's, and
 *        set_operating_point's at run time.
 */
template<size_t NXE, size_t NUK, size_t NID, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr design::OperatingPoint<NXE, NUK, NY, T> filter_point(const design::OperatingPoint<NX, NU, NY, T>& op) {
    constexpr size_t NXL = NX + (NID * NU);
    static_assert(NXE >= NXL && NUK >= NU && (NXE - NXL) % (NY > 0 ? NY : 1) == 0, "The filter's model holds the plant's, its input delay states, then its late readings'.");
    return filter_point<NXE, NUK>(op, PointPlant{.states = NX, .inputs = NU, .input_delays = NID});
}

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::about_plant;
using ::damp::detail::about_point;
using ::damp::detail::filter_point;
using ::damp::detail::plant_about;
using ::damp::detail::point_parameter;
using ::damp::detail::PointPlant;

} // namespace detail
} // namespace design
} // namespace damp
