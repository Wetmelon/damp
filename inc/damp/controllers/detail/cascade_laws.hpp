// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/cascade.hpp"

/**
 * @file cascade_laws.hpp
 * @brief What design::cascade reads of the two laws' designs: the arguments their ticks take, the
 *        outputs an inner law's references hold as a map of what it reads, and their values at an
 *        operating point
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {
namespace detail {

// ---- a law's design ---------------------------------------------------------------------

/** @brief What a law's tick takes after its reference: how many arguments, and which of them its reference is compared with. */
struct TickArguments {
    size_t count{1};       ///< How many: the measurement alone, or more, as a measured disturbance ahead of it
    size_t measurement{0}; ///< The measurement's place among them
};

/** @brief An LQ law's or an MPC's design: its references, whether a filter estimates its state, and the map to the outputs those references hold. */
template<typename R>
concept matrix_law_design = requires { R::kReferences; R::kEstimated; R::shape; };

/** @brief The design of a law with terms beside it (design::augment, design::feedforward) that takes the plant's y ahead of its law's own reading. */
template<typename R>
concept reads_output_first = requires(const R& r) { R::parts; r.law; r.terms; } && [] {
    using Inner = damp::remove_cvref_t<decltype(point_design(damp::declval<const R&>().law))>;
    if constexpr (matrix_law_design<Inner>) {
        using Reading = ColVec<(Inner::kEstimated ? Inner::shape.ny : Inner::shape.nx), double>;
        return !requires(typename law_dense<design_type<R>, double>::type & law, double r, const Reading & m) { law.step(r, m); };
    } else {
        return false;
    }
}();

/** @brief The design whose law holds the reference the law of @p r takes, and reads the measurement compared with it: a composite's law's, a cascade's outer law's, a table's first, an explicit MPC's online one, or itself. */
template<typename R>
[[nodiscard]] constexpr const auto& reference_design(const R& r) {
    if constexpr (reads_output_first<R>) {
        return r; // it compares r with the y it takes first
    } else if constexpr (requires { R::parts; r.law; }) {
        return reference_design(r.law);
    } else if constexpr (cascade_design<R>) {
        return reference_design(r.outer);
    } else if constexpr (explicit_design<R>) {
        return r.mpc;
    } else if constexpr (requires { r.designs[0]; }) {
        return reference_design(r.designs[0]);
    } else {
        return r;
    }
}

/** @brief The type of reference_design's of @p R. */
template<typename R>
using reference_design_t = damp::remove_cvref_t<decltype(reference_design(damp::declval<const R&>()))>;

/** @brief Whether the reference of the design @p R is held on a measured state, not on readings. */
template<typename R>
inline constexpr bool reads_state = [] {
    if constexpr (matrix_law_design<reference_design_t<R>>) {
        return !reference_design_t<R>::kEstimated;
    } else {
        return false;
    }
}();

/** @brief The entries of the measurement the reference of the design @p R is compared with. */
template<typename R>
inline constexpr size_t reading_size = [] {
    using Law = reference_design_t<R>;
    if constexpr (matrix_law_design<Law>) {
        return size_t{Law::kEstimated ? Law::shape.ny : Law::shape.nx};
    } else {
        return size_t{1};
    }
}();

/** @brief The arguments the tick of the design @p R's law takes after its reference. */
template<typename R>
inline constexpr TickArguments tick_arguments = [] {
    if constexpr (reads_output_first<R>) {
        return TickArguments{.count = 1 + tick_arguments<damp::remove_cvref_t<decltype(damp::declval<const R&>().law)>>.count, .measurement = 0};
    } else if constexpr (requires(const R& r) { R::parts; r.law; }) {
        return tick_arguments<damp::remove_cvref_t<decltype(damp::declval<const R&>().law)>>;
    } else if constexpr (cascade_design<R>) {
        constexpr TickArguments outer = tick_arguments<part_design_t<R, 0>>;
        constexpr size_t        given = (references_of<part_design_t<R, 1>> > R::kDriven) ? 1 : 0; // the references it does not drive
        return TickArguments{.count = given + outer.count + tick_arguments<part_design_t<R, 1>>.count, .measurement = given + outer.measurement};
    } else if constexpr (matrix_law_design<reference_design_t<R>>) {
        return (reference_design_t<R>::shape.nm > 0) ? TickArguments{.count = 2, .measurement = 1} : TickArguments{}; // d, then the measurement
    } else {
        return TickArguments{};
    }
}();

/** @brief The rows @p references of the map from the measurement the references of the design @p r are compared with to the outputs they hold: of the readings y, or of a measured state x. */
template<typename T, typename R, size_t ND>
constexpr Matrix<ND, reading_size<R>, T> tracked_of(const R& r, const damp::array<size_t, ND>& references) {
    Matrix<ND, reading_size<R>, T> out{};
    if constexpr (matrix_law_design<reference_design_t<R>>) {
        const auto& map = reference_design(r).tracked_map;
        for (size_t k = 0; k < ND; ++k) {
            for (size_t j = 0; j < reading_size<R>; ++j) {
                out(k, j) = (references[k] < references_of<R>) ? static_cast<T>(map(references[k], j)) : T{0};
            }
        }
    } else {
        static_cast<void>(r);
        static_cast<void>(references);
        out(0, 0) = T{1}; // a SISO law's reading is the output it holds
    }
    return out;
}

/** @brief Whether one of the outputs @p references of the design @p r hold is the input's too (D ≠ 0) on a law that measures the state, which then does not give it. */
template<typename R, size_t ND>
[[nodiscard]] constexpr bool tracked_feeds_through(const R& r, const damp::array<size_t, ND>& references) {
    bool feeds = false;
    if constexpr (reads_state<R>) {
        const auto& map = reference_design(r).tracked_map;
        for (size_t k = 0; k < ND; ++k) {
            for (size_t j = reading_size<R>; j < damp::remove_cvref_t<decltype(map)>::cols(); ++j) {
                feeds = feeds || (references[k] < references_of<R> && map(references[k], j) != 0);
            }
        }
    } else {
        static_cast<void>(r);
        static_cast<void>(references);
    }
    return feeds;
}

/** @brief Whether every point of the table @p r holds its references on the same map of a measured state: true for a design that is no table. */
template<typename R>
[[nodiscard]] constexpr bool one_tracked_map(const R& r) {
    if constexpr (requires { r.designs[0]; }) {
        if constexpr (reads_state<R>) {
            for (const auto& design : r.designs) {
                if (!(design.tracked_map == r.designs[0].tracked_map)) {
                    return false;
                }
            }
        }
        return true;
    } else {
        static_cast<void>(r);
        return true;
    }
}

/** @brief The design of the outer law @p r that holds the operating point its command is about: a composite's law's, a cascade's inner law's, a table's first, or itself. */
template<typename R>
[[nodiscard]] constexpr const auto& command_design(const R& r) {
    if constexpr (requires { R::parts; r.law; }) {
        return command_design(r.law);
    } else if constexpr (cascade_design<R>) {
        return command_design(r.inner);
    } else {
        return point_design(r);
    }
}

/** @brief Whether the law of the design @p R says where its command rests, `operating_point().u`, in the units of that command: behind its actuator's map it does not. */
template<typename R>
inline constexpr bool command_about_point = !has_actuator_map<R> && requires(const law_dense<design_type<R>, double>::type& law) { law.operating_point().u(0); };

/**
 * @brief Whether the command of @p outer rests where the references @p references of @p inner do, at the operating
 *        points the two were designed about: true where one of them is about none
 *
 * To rounding in the coarser of the two scalars, relative to the terms that sum to the reference.
 */
template<typename Outer, typename Inner, size_t ND>
[[nodiscard]] constexpr bool points_agree(const Outer& outer, const Inner& inner, const damp::array<size_t, ND>& references) {
    if constexpr (command_about_point<Outer> && reference_about_point<Inner>) {
        const auto&  from = point_design(inner);
        const auto   map = reference_from_y(from);
        const auto&  y = from.operating_point.y;
        const auto&  u = command_design(outer).operating_point.u;
        const double tol = 16.0 * damp::max(static_cast<double>(eps<damp::remove_cvref_t<decltype(u(0))>>()), static_cast<double>(eps<damp::remove_cvref_t<decltype(y(0))>>()));
        bool         agree = true;
        for (size_t k = 0; k < ND; ++k) {
            double rest = 0.0;
            double terms = 0.0;
            for (size_t j = 0; j < decltype(map)::cols() && references[k] < decltype(map)::rows(); ++j) {
                const double term = static_cast<double>(map(references[k], j)) * static_cast<double>(y(j));
                rest += term;
                terms += damp::abs(term);
            }
            agree = agree && damp::abs(static_cast<double>(u(k)) - rest) <= tol * (terms + damp::abs(static_cast<double>(u(k))));
        }
        return agree;
    } else {
        static_cast<void>(outer);
        static_cast<void>(inner);
        static_cast<void>(references);
        return true;
    }
}

// ---- a law's runtime --------------------------------------------------------------------

/** @brief The operating point of the runtime that holds the reference the law @p law takes: of a cascade's outer law, of a composite's law, or its own. */
template<typename L>
[[nodiscard]] constexpr auto reference_point_of(const L& law) {
    if constexpr (requires { law.outer(); law.inner(); }) {
        return reference_point_of(law.outer());
    } else if constexpr (requires { law.law(); }) {
        return reference_point_of(law.law());
    } else {
        return law.operating_point();
    }
}

/** @brief Whether a filter reads the measurement the reference of the design @p R is compared with, and refuses one that is not finite. */
template<typename R>
inline constexpr bool filter_reads = [] {
    if constexpr (matrix_law_design<reference_design_t<R>>) {
        return reference_design_t<R>::kEstimated;
    } else {
        return false;
    }
}();

/** @brief Whether the law @p law, the one a composite holds too, could not follow its reference for a limit inside it, not on its command: an LQ law's or an MPC's on a state or an output, or a cascade's own laws'. False for a law that does not say. */
template<typename L>
[[nodiscard]] constexpr bool reference_cut(const L& law) {
    if constexpr (Access::has_reference_cut<L>) {
        return Access::reference_cut(law);
    } else if constexpr (requires { law.law(); }) {
        return reference_cut(law.law());
    } else {
        static_cast<void>(law);
        return false;
    }
}

/** @brief Whether the filter of the law @p law, the one a composite holds too, rejected the last reading by its design's InnovationGate. False for a law without a gate, whose filter reports no NIS. */
template<typename L>
[[nodiscard]] constexpr bool reading_rejected(const L& law) {
    if constexpr (requires { law.estimator.nis(); }) {
        return law.last_status() == UpdateStatus::rejected;
    } else if constexpr (requires { law.law(); }) {
        return reading_rejected(law.law());
    } else {
        static_cast<void>(law);
        return false;
    }
}

/** @brief The @p I-th of a tick's arguments. */
template<size_t I, typename First, typename... Rest>
[[nodiscard]] constexpr const auto& nth_argument(const First& first, const Rest&... rest) {
    if constexpr (I == 0) {
        (static_cast<void>(rest), ...);
        return first;
    } else {
        static_cast<void>(first);
        return nth_argument<I - 1>(rest...);
    }
}

} // namespace detail

namespace design::detail {
using ::damp::detail::command_about_point;
using ::damp::detail::one_tracked_map;
using ::damp::detail::points_agree;
using ::damp::detail::reads_state;
using ::damp::detail::tracked_feeds_through;
} // namespace design::detail

} // namespace damp
