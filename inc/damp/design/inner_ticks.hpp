// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file inner_ticks.hpp
 * @brief InnerTicks, the inner loop's ticks per tick of the outer loop, an option of
 *        design::close_loop and the count a Cascade runs its outer law on
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"

namespace damp::design {

/**
 * @brief Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}`.
 *
 * This is a count, not a time. The closed-loop model of `design::close_loop` is at that many inner
 * periods, with the outer command held over those inner ticks, and a `Cascade` built with the same
 * count runs its outer law on that tick of the inner law's: the model is exact. Without it, the
 * outer loop runs at the inner period.
 */
struct InnerTicks {
    using option_kind = kind::InnerTicks; ///< Design option kind
    size_t per_outer_tick{1};             ///< Inner-loop ticks per outer-loop tick, at least 1 (default 1); 0 is refused with invalid_parameter
};

} // namespace damp::design
