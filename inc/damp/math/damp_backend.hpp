// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp_backend.hpp
 * @brief Fast float and double math backend (trig.hpp) over the std:: fallback.
 *
 * Routes MathBackend to damp::detail::fast_* kernels from trig.hpp: sin, cos,
 * sincos, asin, acos, atan, atan2, sqrt, and nearbyint, for float and double. Those
 * kernels must not live as damp::sin/sqrt overloads — that would shadow the
 * constexpr public API in math.hpp and break compile-time design
 * (e.g. DARE → Cholesky → sqrt under DAMP_MATH_BACKEND_DAMP).
 */

// Not self-contained. Bound by math_backend.hpp after MathBackend\<T\> is declared.
#include "damp/math/fast_backend.hpp"
#include "damp/math/math_backend.hpp"

namespace damp {

template<>
struct MathBackend<float> : FastMathBackend<float> {};

template<>
struct MathBackend<double> : FastMathBackend<double> {};

} // namespace damp
