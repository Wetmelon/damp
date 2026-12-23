// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private: a public header that exports it provides its names

/**
 * @file continuous_noise.hpp
 * @brief The process noise of a filter on a continuous model (ExtendedKalmanFilter,
 *        UnscentedKalmanFilter): its checks and the factor of the half step the time update adds
 *        before and after the transition
 *
 * The noise is a KalmanNoise whose @c Q is a density Q_c on ẋ, integrated over the step by
 * the trapezoidal rule, Q_d = (Ts/2)(Φ Q_c Φᵀ + Q_c): half of Q_c·Ts before the transition and
 * half after. See ExtendedKalmanFilter for the rule and its error against Van Loan's integral.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp::detail {

/**
 * @brief Whether a filter on a continuous model runs: a Ts finite and positive and a process-noise
 *        density that factors. Otherwise it does not compile when constant-evaluated, the error
 *        naming invalid_sample_time or bad_weights.
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr bool continuous_filter_usable(T Ts, const Matrix<NX, NX, T>& Qc) {
    const bool sampled = damp::finite_positive(Ts);
    const bool factors = factorable_covariance(Qc);
    if (!(sampled && factors) && damp::is_constant_evaluated()) {
        refuse_failed_design(sampled ? design::DesignStatus::bad_weights : design::DesignStatus::invalid_sample_time);
    }
    return sampled && factors;
}

/**
 * @brief Γ with Γ Γᵀ = (Ts/2)·Q_c, lower triangular: the factor of half a step's process noise,
 *        which the time update of a filter on a continuous model adds before and after the transition
 *
 * Zero when Q_c does not factor (refused under constant evaluation) or Ts is not finite and
 * positive: the filter is then not valid and never reads it.
 */
template<size_t NX, typename T>
constexpr Matrix<NX, NX, T> half_step_noise_factor(const Matrix<NX, NX, T>& Qc, T Ts) {
    if (!damp::finite_positive(Ts)) {
        return {};
    }
    return process_noise_factor(Matrix<NX, NX, T>::identity(), Qc) * damp::sqrt(Ts * T{0.5});
}

/**
 * @brief half_step_noise_factor() into @p Gamma, for a setter: false, and Gamma unchanged, when Q_c
 *        is not positive semidefinite and finite. Q_c is factored once.
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr bool half_step_noise_factor(const Matrix<NX, NX, T>& Qc, T Ts, Matrix<NX, NX, T>& Gamma) {
    Matrix<NX, NX, T> W{};
    if (!process_noise_factor(Matrix<NX, NX, T>::identity(), Qc, W)) {
        return false;
    }
    Gamma = damp::finite_positive(Ts) ? Matrix<NX, NX, T>(W * damp::sqrt(Ts * T{0.5})) : Matrix<NX, NX, T>{};
    return true;
}

/**
 * @brief Γ for a step of @p dt from Γ for the sample time @p Ts: Γ·√(dt/Ts), the factor of
 *        (dt/2)·Q_c, with no factorization
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr Matrix<NX, NX, T> noise_factor_over(const Matrix<NX, NX, T>& Gamma, T dt, T Ts) {
    return Gamma * damp::sqrt(dt / Ts);
}

} // namespace damp::detail

/** @brief The smoother on a filter's log takes a continuous filter's step noise as the filter does (sim::smooth). */
namespace damp::sim::detail {

using ::damp::detail::half_step_noise_factor;

} // namespace damp::sim::detail
