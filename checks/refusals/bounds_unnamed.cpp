// expect-error: a value without a name does not say which end it is for
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A box given as a number, which would set the lower end alone: the values from 12 up (detail/named_ends.hpp, NamedEnds).
#include "plants.hpp"

#ifdef FIXED
constexpr Bounds<1> kBox = Bounds<1>::symmetric(12.0);
#else
constexpr Bounds<1> kBox{12.0};
#endif
