// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// One trig function linked alone for a target, for its size and its instructions
// (tools/trig_report.py): FN is the function, LIBM the target's own in place of Damp's.

#include <cmath>

#include "damp/math/math.hpp"
#include "damp/math/trig.hpp"

namespace fn {

#if defined(LIBM)
inline float sin(float x) { return ::sinf(x); }
inline float cos(float x) { return ::cosf(x); }
inline float atan(float x) { return ::atanf(x); }
inline float asin(float x) { return ::asinf(x); }
#else
inline float sin(float x) { return damp::detail::fast_sin(x); }
inline float cos(float x) { return damp::detail::fast_cos(x); }
inline float atan(float x) { return damp::detail::fast_atan(x); }
inline float asin(float x) { return damp::detail::fast_asin(x); }
inline float sincos_turns(float t) {
    const auto [s, c] = damp::detail::sincos_turns(t);
    return s + c;
}
#endif

} // namespace fn

extern "C" float entry(float x) {
    return fn::FN(x);
}
