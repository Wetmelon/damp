// expect-error: An option of a type this design does not take
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An option a design does not take, of a kind of its own (design/options.hpp,
// refuse_option).
#include "plants.hpp"

/** @brief An option of a kind no design takes. */
struct Unknown {
    using option_kind = struct UnknownKind;
};

constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost
#ifndef FIXED
                                             , Unknown{}
#endif
);
