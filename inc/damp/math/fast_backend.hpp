// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file fast_backend.hpp
 * @brief The fast kernels of trig.hpp as a MathBackend base, over the std:: fallback
 *
 * The base of the backends that run Damp's own float and double kernels: damp_backend.hpp as it is,
 * and c29_backend.hpp for what the C29 backend leaves to them. It binds nothing itself.
 */

#include "damp/backend.hpp"
#include "damp/math/std_fallback.hpp"
#include "damp/math/trig.hpp"

namespace damp {

/**
 * @brief Math backend base on the detail::fast_* kernels, \<cmath\> for the rest
 *
 * Covers sin, cos, sincos, asin, acos, atan, atan2, sqrt, and nearbyint.
 * @tparam T Scalar type (float, double)
 */
template<typename T>
struct FastMathBackend : StdMathFallback<T> {
    static T                        sin(T x) { return detail::fast_sin(x); }
    static T                        cos(T x) { return detail::fast_cos(x); }
    static T                        asin(T x) { return detail::fast_asin(x); }
    static T                        acos(T x) { return detail::fast_acos(x); }
    static T                        atan(T x) { return detail::fast_atan(x); }
    static T                        atan2(T y, T x) { return detail::fast_atan2(y, x); }
    static detail::sincos_result<T> sincos(T x) { return detail::fast_sincos(x); }

    static T sqrt(T x) { return detail::fast_sqrt(x); }
    static T nearbyint(T x) { return detail::fast_nearbyint(x); }
};

} // namespace damp
