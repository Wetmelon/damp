// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pade.hpp
 * @brief Padé approximations of a pure time delay, continuous and Tustin-discretized
 */

#include "damp/design/model_result.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zpk.hpp"

namespace damp {
namespace design {

/**
 * @struct DelaySpec
 * @brief Sets the time delay that a Padé approximation models.
 *
 * Pass it to `design::pade_delay_1st` and `design::pade_delay_2nd`, which model the delay as a transfer
 * function in s, for analysis. To delay a signal in the firmware, use a `Delay`. For a delay in the plant
 * that a law is designed for, give the law's design an `InputDelay` or an `OutputDelay`.
 */
template<typename T = double>
struct DelaySpec {
    T delay{}; ///< [s] The delay, finite and > 0
};

/** @brief DelaySpec{…}: the scalar is its first field's, double for an integer. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
DelaySpec(T) -> DelaySpec<detail::literal_scalar_t<T>>;

/**
 * @brief Approximates a time delay by a first-order transfer function in s.
 *
 * Approximates a time delay by a first-order rational transfer function (Padé). The gain is exactly 1 at
 * every frequency. The phase is within 5° of the delay's up to @f$\omega@f$·delay = 1 rad. `design::pade_delay_2nd`
 * is closer at higher frequencies.
 *
 * Use it to analyze a loop with a delay in s, where the delay itself is not a rational function. A design
 * at a sample time takes a delay of the plant exactly, as an `InputDelay` or an `OutputDelay`.
 *
 * @code
 * constexpr auto kDelay = design::pade_delay_1st(design::DelaySpec{.delay = 2e-3}); // kDelay.tf is H(s)
 * @endcode
 *
 * @param spec The delay [s], finite and positive.
 * @return The approximation in `tf`, a transfer function in s, or in z with `Ts`
 *         (@ref TransferFunctionResult).
 *
 * @par Errors
 * - `invalid_parameter`: the delay is not finite and positive.
 *
 * @par Algorithm
 * For a delay @f$\theta@f$,
 * @f[
 *   e^{-s\theta} \approx \frac{1 - s\theta/2}{1 + s\theta/2}.
 * @f]
 *
 * @note Compare with MATLAB®'s `pade(theta, 1)`.
 */
template<typename T = double>
constexpr TransferFunctionResult<2, 2, T> pade_delay_1st(const DelaySpec<T>& spec) {
    const T T_delay = spec.delay;
    if (!(T_delay > T{0}) || !damp::isfinite(T_delay)) {
        return detail::refused<TransferFunctionResult<2, 2, T>>(DesignStatus::invalid_parameter);
    }
    const T half_T = T_delay / T{2};
    return detail::designed(TransferFunction<2, 2, T>{
        {-half_T, T{1}}, // num: −(T/2)s + 1
        {half_T, T{1}}   // den: (T/2)s + 1
    });
}

/**
 * @brief Approximates a time delay by a first-order transfer function in z.
 *
 * With `Ts`, the approximation in s is discretized with the bilinear (Tustin) transform, without
 * prewarping. A delay of exactly one sample gives 1/z, the exact delay. For a delay in the firmware, use
 * a `Delay`, or `fractional_delay` for a fraction of a sample.
 *
 * @param spec The delay [s], finite and positive.
 * @param Ts The sample time [s], finite and positive.
 * @return The approximation as a transfer function in z, highest power first, in `tf`
 *         (@ref TransferFunctionResult). It does not hold `Ts`.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the delay is not finite and positive.
 * - `singular`: the delay and `Ts` are so extreme that the bilinear transform leaves the range of `T`.
 */
template<typename T = double>
constexpr TransferFunctionResult<2, 2, T> pade_delay_1st(const DelaySpec<T>& spec, T Ts) {
    const T T_delay = spec.delay;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<TransferFunctionResult<2, 2, T>>(DesignStatus::invalid_sample_time);
    }
    const auto tf_c = pade_delay_1st<T>(DelaySpec{.delay = T_delay});
    if (!tf_c.success) {
        return tf_c;
    }
    const auto sys_c_opt = tf_c.tf.to_state_space();
    if (!sys_c_opt) {
        return detail::refused<TransferFunctionResult<2, 2, T>>(DesignStatus::singular);
    }
    const auto sys_d_opt = discretize(*sys_c_opt, Ts, DiscretizationMethod::Tustin);
    if (!sys_d_opt) {
        return detail::refused<TransferFunctionResult<2, 2, T>>(DesignStatus::singular);
    }
    return detail::designed(::damp::to_transfer_function(*sys_d_opt));
}

/**
 * @brief Approximates a time delay by a second-order transfer function in s.
 *
 * Approximates a time delay by a second-order rational transfer function (Padé). The gain is exactly 1 at
 * every frequency. The phase is within 2° of the delay's up to @f$\omega@f$·delay = 2 rad. `design::pade_delay_1st`
 * has one state less.
 *
 * Use it to analyze a loop with a delay in s, where the delay itself is not a rational function. A design
 * at a sample time takes a delay of the plant exactly, as an `InputDelay` or an `OutputDelay`.
 *
 * @code
 * constexpr auto kDelay = design::pade_delay_2nd(design::DelaySpec{.delay = 2e-3}); // kDelay.tf is H(s)
 * @endcode
 *
 * @param spec The delay [s], finite and positive.
 * @return The approximation in `tf`, a transfer function in s, or in z with `Ts`
 *         (@ref TransferFunctionResult).
 *
 * @par Errors
 * - `invalid_parameter`: the delay is not finite and positive, or its square is out of the range of `T`.
 *
 * @par Algorithm
 * For a delay @f$\theta@f$,
 * @f[
 *   e^{-s\theta} \approx \frac{1 - s\theta/2 + (s\theta)^2/12}{1 + s\theta/2 + (s\theta)^2/12}.
 * @f]
 *
 * @note Compare with MATLAB®'s `pade(theta, 2)`.
 */
template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> pade_delay_2nd(const DelaySpec<T>& spec) {
    const T T_delay = spec.delay;
    const T T_sq_12 = T_delay * T_delay / T{12};
    if (!damp::finite_positive(T_delay) || !damp::finite_positive(T_sq_12)) {
        return detail::refused<TransferFunctionResult<3, 3, T>>(DesignStatus::invalid_parameter);
    }
    const T half_T = T_delay / T{2};
    return detail::designed(TransferFunction<3, 3, T>{
        {T_sq_12, -half_T, T{1}}, // num: (T²/12)s² − (T/2)s + 1
        {T_sq_12, half_T, T{1}}   // den: (T²/12)s² + (T/2)s + 1
    });
}

/**
 * @brief Approximates a time delay by a second-order transfer function in z.
 *
 * With `Ts`, the approximation in s is discretized with the bilinear (Tustin) transform, without
 * prewarping. For a delay in the firmware, use a `Delay`, or `fractional_delay` for a fraction of a
 * sample.
 *
 * @param spec The delay [s], finite and positive.
 * @param Ts The sample time [s], finite and positive.
 * @return The approximation as a transfer function in z, highest power first, in `tf`
 *         (@ref TransferFunctionResult). It does not hold `Ts`.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: the delay is not finite and positive, or its square is out of the range of `T`.
 * - `singular`: the delay and `Ts` are so extreme that the bilinear transform leaves the range of `T`.
 */
template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> pade_delay_2nd(const DelaySpec<T>& spec, T Ts) {
    const T T_delay = spec.delay;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<TransferFunctionResult<3, 3, T>>(DesignStatus::invalid_sample_time);
    }
    const auto tf_c = pade_delay_2nd<T>(DelaySpec{.delay = T_delay});
    if (!tf_c.success) {
        return tf_c;
    }
    const auto sys_c_opt = tf_c.tf.to_state_space();
    if (!sys_c_opt) {
        return detail::refused<TransferFunctionResult<3, 3, T>>(DesignStatus::singular);
    }
    const auto sys_d_opt = discretize(*sys_c_opt, Ts, DiscretizationMethod::Tustin);
    if (!sys_d_opt) {
        return detail::refused<TransferFunctionResult<3, 3, T>>(DesignStatus::singular);
    }
    return detail::designed(::damp::to_transfer_function(*sys_d_opt));
}

} // namespace design
} // namespace damp
