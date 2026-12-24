// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file driven_references.hpp
 * @brief Picks the inner references that an outer command drives: the DrivenReferences option of
 *        design::close_loop and design::cascade.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"

namespace damp::design {

/**
 * @brief Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}`.
 *
 * Lists zero-based indices into the inner law's reference vector `r`, each once. Entry `k` of the
 * outer command drives the `k`-th listed reference. The references you leave out stay yours to set:
 * the model of `design::close_loop` holds them where they are, and the law of `design::cascade` takes
 * them after its own reference. Without this option, the outer command drives every
 * reference, in order. Listing more indices than the inner law has references does not compile. An
 * index that is out of range or listed twice is refused with `DesignStatus::bad_index_lists`. The
 * count is deduced from `DrivenReferences{0, 2}` or `DrivenReferences{.references = {0, 2}}`.
 *
 * It picks among the inner law's references, where `InnerOutputs` and `OuterOutputs` pick among the
 * plant's outputs. An inner LQ law that holds a current and a flux at its references, with the
 * outer loop commanding the current alone, takes `DrivenReferences{0}`: the flux reference stays
 * where you set it. The cascade on the `design::close_loop` page shows the other options at work.
 *
 * @tparam N Number of driven inner references
 */
template<size_t N>
struct DrivenReferences {
    static_assert(N >= 1, "DrivenReferences lists at least one inner reference: DrivenReferences{0}.");
    static constexpr size_t listed = N;         ///< Number of listed references
    using option_kind = kind::DrivenReferences; ///< Design option kind
    size_t references[N]{};                     ///< Indices of the inner law's references, each once, in the outer command's order
};

/** @brief DrivenReferences{0, 2}: deduces N from the index list. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
DrivenReferences(I, Rest...) -> DrivenReferences<1 + sizeof...(Rest)>;
/** @brief DrivenReferences{{0, 2}} and DrivenReferences{.references = {0, 2}}: deduces N from braces. */
template<size_t N>
DrivenReferences(size_t (&&)[N]) -> DrivenReferences<N>;

} // namespace damp::design
