// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file thermistor.hpp
 * @brief Converts the resistance of an NTC thermistor to a temperature, with coefficients fitted from a Beta model or three calibration points.
 *
 * The conversion has two parts. A design step (@ref damp::design) turns calibration
 * data (the Beta model or three points) into three Steinhart-Hart coefficients. A
 * `constexpr`, allocation-free runtime block (@ref damp::Thermistor) evaluates them
 * one sample at a time.
 *
 * @see toolbox/conditioning.hpp for the rest of the everyday signal-conditioning blocks.
 */


#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"

namespace damp {

namespace design {

/**
 * @struct ThermistorResult
 * @brief Holds the Steinhart-Hart coefficients of an NTC thermistor and whether the fit succeeded.
 *
 * Both the Beta model and a full Steinhart-Hart fit evaluate as
 * 1/T = a + b·ln(R) + c·ln(R)³, so one coefficient triple (a, b, c) describes either.
 * The Beta model has c = 0.
 *
 * @tparam T Scalar type (default: float)
 */
template<typename T = float>
struct [[nodiscard]] ThermistorResult {
    T    a{};            ///< Steinhart-Hart a.
    T    b{};            ///< Steinhart-Hart b.
    T    c{};            ///< Steinhart-Hart c (0 for a Beta-model fit).
    bool success{false}; ///< True if the inputs were finite and physical and the fit was not singular.

    /** @brief Returns true if the fit succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts the coefficients to scalar type U. */
    template<typename U>
    [[nodiscard]] constexpr ThermistorResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Fits the Beta model of an NTC thermistor from one calibration point and the material constant β.
 *
 * Designs the Steinhart-Hart coefficients of an NTC thermistor from its Beta model,
 * which takes one calibration point and the material constant β. Construct a
 * @ref Thermistor from the result to convert resistances to temperatures.
 *
 * The Beta model is
 *
 *     1/T = 1/T₀ + (1/β)·ln(R/R₀)
 *
 * where T₀ is a reference temperature [K] at which the thermistor reads R₀. It is
 * adequate over a moderate span. In Steinhart-Hart form it has c = 0,
 * a = 1/T₀ − (1/β)·ln(R₀) and b = 1/β.
 *
 * @par Errors
 * The result has `success` false, and zero coefficients, unless `r0`, `t0_K`, and `beta`
 * are all finite and positive.
 *
 * @param r0   Reference resistance [Ω] at temperature t0.
 * @param t0_K Reference temperature [K] (e.g. 298.15 for 25 °C).
 * @param beta Material constant β [K].
 * @return The coefficients as a @ref design::ThermistorResult in Steinhart-Hart form.
 *
 * @code
 * // 10 kΩ NTC, β = 3950, 25 °C reference:
 * const auto coeffs = design::thermistor_beta(10000.0f, 298.15f, 3950.0f);
 * @endcode
 */
template<typename T = float>
[[nodiscard]] constexpr ThermistorResult<T> thermistor_beta(T r0, T t0_K, T beta) {
    if (!(r0 > T{0}) || !(t0_K > T{0}) || !(beta > T{0}) || !damp::isfinite(r0 + t0_K + beta)) {
        return ThermistorResult<T>{};
    }
    const T b = T{1} / beta;
    return ThermistorResult<T>{
        .a = (T{1} / t0_K) - (b * damp::log(r0)),
        .b = b,
        .c = T{0},
        .success = true,
    };
}

/**
 * @brief Fits the Steinhart-Hart equation of an NTC thermistor to three calibration points.
 *
 * Designs the Steinhart-Hart coefficients of an NTC thermistor from three
 * (resistance, temperature) measurements, an accurate fit across a wide range.
 * Construct a @ref Thermistor from the result to convert resistances to temperatures.
 *
 * The equation is
 *
 *     1/T = a + b·ln(R) + c·ln(R)³
 *
 * Given three (resistance, temperature) measurements the three coefficients are
 * the unique solution of the linear system
 *
 *     ⎡1  ln(R₁)  ln(R₁)³⎤ ⎡a⎤   ⎡1/T₁⎤
 *     ⎢1  ln(R₂)  ln(R₂)³⎥ ⎢b⎥ = ⎢1/T₂⎥
 *     ⎣1  ln(R₃)  ln(R₃)³⎦ ⎣c⎦   ⎣1/T₃⎦
 *
 * which is solved with mat::solve. Spread the calibration points across the operating
 * range (low, middle, high) for the best accuracy over it.
 *
 * @par Errors
 * The result has `success` false, and zero coefficients, if a resistance or a
 * temperature is not finite and positive, or if the system is singular (for example,
 * two resistances are equal).
 *
 * @param p1 Calibration point {resistance [Ω], temperature [K]}.
 * @param p2 Calibration point {resistance [Ω], temperature [K]}.
 * @param p3 Calibration point {resistance [Ω], temperature [K]}.
 * @return The coefficients as a @ref design::ThermistorResult (check `success`).
 *
 * @see "Calibration curves for thermistors" (Steinhart & Hart, 1968), Deep-Sea Research 15(4)
 *
 * @code
 * // Three datasheet points: 32650 Ω @ 0 °C, 10000 Ω @ 25 °C, 3603 Ω @ 50 °C.
 * const auto coeffs = design::steinhart_hart({32650.0, 273.15},
 *                                            {10000.0, 298.15},
 *                                            { 3603.0, 323.15});
 * @endcode
 */
template<typename T = float>
[[nodiscard]] constexpr ThermistorResult<T>
steinhart_hart(damp::pair<T, T> p1, damp::pair<T, T> p2, damp::pair<T, T> p3) {
    for (const auto& p : {p1, p2, p3}) {
        if (!(p.first > T{0}) || !(p.second > T{0}) || !damp::isfinite(p.first + p.second)) {
            return ThermistorResult<T>{};
        }
    }
    const T l1 = damp::log(p1.first);
    const T l2 = damp::log(p2.first);
    const T l3 = damp::log(p3.first);

    // Solve [a b c]ᵀ from the 3×3 system  V·x = y,  rows [1, ln(R), ln(R)³].
    const Matrix<3, 3, T> V{
        {T{1}, l1, l1 * l1 * l1},
        {T{1}, l2, l2 * l2 * l2},
        {T{1}, l3, l3 * l3 * l3},
    };

    const Matrix<3, 1, T> y{
        {T{1} / p1.second},
        {T{1} / p2.second},
        {T{1} / p3.second},
    };

    const auto x = mat::solve(V, y);
    if (!x) {
        return ThermistorResult<T>{};
    }
    return ThermistorResult<T>{(*x)(0, 0), (*x)(1, 0), (*x)(2, 0), true};
}

} // namespace design

/**
 * @brief Converts the measured resistance of an NTC thermistor to a temperature.
 *
 * It uses the Steinhart-Hart relation 1/T = a + b·ln(R) + c·ln(R)³ with a fitted
 * @ref design::ThermistorResult (the Beta model is the case c = 0).
 *
 * Temperatures are in kelvin internally; @ref celsius returns degrees Celsius. Give
 * the Steinhart-Hart coefficients directly, or take them from
 * @ref design::thermistor_beta (Beta model) or @ref design::steinhart_hart (three-point fit).
 *
 * @code
 * // 10 kΩ NTC, β = 3950, 25 °C reference:
 * const Thermistor<float> ntc{design::thermistor_beta(10000.0f, 298.15f, 3950.0f)};
 * float temp_c = ntc.celsius(measured_ohms);
 *
 * // Or straight from datasheet Steinhart-Hart coefficients:
 * const Thermistor<float> ntc2{1.1e-3f, 2.3e-4f, 8.7e-8f};
 * @endcode
 *
 * @tparam T Scalar type (default: float)
 */
template<typename T = float>
class Thermistor {
public:
    /** @brief Constructs a thermistor with all coefficients 0. */
    constexpr Thermistor() = default;

    /** @brief Constructs a thermistor from Steinhart-Hart coefficients (c = 0 for a Beta model). */
    constexpr Thermistor(T a, T b, T c) : a_(a), b_(b), c_(c) {}

    /**
     * @brief Constructs a thermistor from a fit (see @ref design::thermistor_beta and @ref design::steinhart_hart).
     *
     * A failed fit does not compile when constant-evaluated.
     */
    constexpr explicit Thermistor(const design::ThermistorResult<T>& fit) : a_(fit.a), b_(fit.b), c_(fit.c) {
        if (!fit.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(); // constant-evaluated (constinit / constexpr): a failed fit does not compile
        }
    }

    /**
     * @brief Returns the temperature in kelvin for a measured resistance [Ω].
     *
     * A resistance past the model's hot end (R ≤ 0 or 1/T ≤ 0, for example a shorted
     * sensor), or one that is not finite (a NaN reading, +∞), reads as the largest finite
     * temperature, so over-temperature protection trips instead of seeing ±∞ or NaN.
     */
    [[nodiscard]] constexpr T kelvin(T resistance) const {
        if (!damp::finite_positive(resistance)) {
            return damp::numeric_limits<T>::max(); // a dead short: hottest reading
        }
        const T ln_r = damp::log(resistance);
        const T inv_t = a_ + (b_ * ln_r) + (c_ * ln_r * ln_r * ln_r);
        if (!(inv_t > damp::numeric_limits<T>::min())) {
            return damp::numeric_limits<T>::max();
        }
        return T{1} / inv_t;
    }

    /** @brief Returns the temperature in degrees Celsius for a measured resistance [Ω], with the limit cases of @ref kelvin. */
    [[nodiscard]] constexpr T celsius(T resistance) const {
        return kelvin(resistance) - static_cast<T>(273.15);
    }

private:
    T a_{0};
    T b_{0};
    T c_{0};
};

} // namespace damp
