// expect-error: This design takes no options
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An option given to a design that takes none (design/options.hpp, refuse_option).
#include "plants.hpp"

/** @brief An option of a kind no design takes. */
struct Unknown {
    using option_kind = struct UnknownKind;
};

constexpr auto kEso = design::eso(kCart, kTs, design::ESOGains{.bandwidth = 40.0, .b0 = 1.0}
#ifndef FIXED
                                  ,
                                  Unknown{}
#endif
);
