// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file linspace.hpp
 * @brief Builds sample axes for host analysis: linspace, geomspace, and arange.
 *
 * A logarithmic frequency grid takes endpoint values, geomspace(0.01, 100.0, n); matlab::logspace
 * takes decade exponents, as MATLAB®'s.
 *
 * @note Compare with NumPy's numpy.linspace / geomspace / arange.
 */

#include <cstddef>
#include <vector>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"

namespace damp {
namespace analysis {

/**
 * @brief Returns @p num evenly spaced values from @p start to @p end, both included: a time grid.
 *
 * @p num = 1 returns {start}; @p num = 0 returns an empty vector.
 *
 * @note Compare with NumPy's numpy.linspace(start, stop, num).
 */
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> linspace(T start, T end, size_t num) {
    std::vector<T> result;
    result.reserve(num);
    if (num == 1) {
        result.push_back(start);
    } else {
        T step = (end - start) / static_cast<T>(num - 1);
        for (size_t i = 0; i < num; ++i) {
            result.push_back(start + (static_cast<T>(i) * step));
        }
        if (num > 0) {
            result.back() = end; // exact, as NumPy's: the sum can round past it
        }
    }
    return result;
}

/** @brief Returns @p num evenly spaced values over a span {start, end}, both ends included. */
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> linspace(const damp::pair<T, T>& span, size_t num) {
    return linspace(span.first, span.second, num);
}

/**
 * @brief Returns @p num values spaced evenly on a log scale from @p start to @p end, both included: a frequency grid.
 *
 * @f$ x_i = \mathrm{start}\cdot (\mathrm{end}/\mathrm{start})^{i/(n-1)} @f$ for
 * @p num ≥ 2. Both endpoints must be strictly positive or both strictly negative.
 * Invalid inputs (including a zero endpoint or mixed signs) return an empty vector.
 *
 * @note Compare with NumPy's numpy.geomspace(start, stop, num).
 */
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> geomspace(T start, T end, size_t num) {
    std::vector<T> result;
    if (num == 0) {
        return result;
    }
    result.reserve(num);
    if (num == 1) {
        result.push_back(start);
        return result;
    }
    const bool both_pos = (start > T{0}) && (end > T{0});
    const bool both_neg = (start < T{0}) && (end < T{0});
    if (!damp::isfinite(start) || !damp::isfinite(end) || !(both_pos || both_neg)) {
        return result;
    }
    const T sign = both_neg ? T{-1} : T{1};
    const T log_s = damp::log(damp::abs(start));
    const T log_e = damp::log(damp::abs(end));
    const T step = (log_e - log_s) / static_cast<T>(num - 1);
    for (size_t i = 0; i < num; ++i) {
        result.push_back(sign * damp::exp(log_s + (static_cast<T>(i) * step)));
    }
    // Exact endpoints (NumPy guarantees these despite floating-point drift).
    result.front() = start;
    result.back() = end;
    return result;
}

/** @brief Returns @p num values spaced evenly on a log scale over a span {start, end}, both ends included. */
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> geomspace(const damp::pair<T, T>& span, size_t num) {
    return geomspace(span.first, span.second, num);
}

/**
 * @brief Returns the values from @p start up to @p stop, @p stop left out, @p step apart.
 *
 * Returns values @f$ \mathrm{start} + k\cdot\mathrm{step} @f$ for integer @f$ k \ge 0 @f$
 * while the result stays strictly before @p stop when @p step > 0 (strictly after
 * when @p step < 0). Zero step yields an empty vector.
 *
 * @note Compare with NumPy's numpy.arange(start, stop, step). Floating-point
 *       accumulation can differ slightly from NumPy's length formula on long ranges.
 */
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> arange(T start, T stop, T step) {
    std::vector<T> result;
    if (step == T{0} || !damp::isfinite(start) || !damp::isfinite(stop) || !damp::isfinite(step)) {
        return result;
    }
    if (step > T{0}) {
        if (!(start < stop)) {
            return result;
        }
        for (size_t k = 0;; ++k) {
            const T x = start + (static_cast<T>(k) * step);
            if (!(x < stop)) {
                break;
            }
            result.push_back(x);
        }
    } else {
        if (!(start > stop)) {
            return result;
        }
        for (size_t k = 0;; ++k) {
            const T x = start + (static_cast<T>(k) * step);
            if (!(x > stop)) {
                break;
            }
            result.push_back(x);
        }
    }
    return result;
}

/** @brief Returns the values from @p start up to @p stop, @p stop left out, 1 apart. */
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> arange(T start, T stop) {
    return arange(start, stop, T{1});
}

/** @brief Returns the values from 0 up to @p stop, @p stop left out, 1 apart. */
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> arange(T stop) {
    return arange(T{0}, stop, T{1});
}

} // namespace analysis
} // namespace damp
