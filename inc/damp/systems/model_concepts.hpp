// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file model_concepts.hpp
 * @brief Describes a nonlinear plant by your own equations, ẋ = f(x, u) and y = h(x, u), with their Jacobians if you have them.
 *
 * Nonlinear models have one shape, written once: Dynamics ẋ = f(x, u) and
 * Measurement y = h(x, u). The same objects drive design::linearize, design::trim, the
 * ExtendedKalmanFilter, the UnscentedKalmanFilter, and the sim::simulate* plants.
 * A model may carry its own Jacobians (AnalyticDynamics, AnalyticMeasurement);
 * without them the consumers take central differences. A DiscreteDynamics steps
 * xₖ₊₁ = f(xₖ, uₖ) instead, and a ResidualMeasurement forms its own innovation.
 */
// The static_asserts of tests/test_dynamics_model.cpp, test_discrete_model.cpp, test_ekf.cpp, and
// test_pattern_matrix.cpp pin these concepts.


#include "damp/backend.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

/**
 * @brief Models continuous-time nonlinear dynamics, ẋ = f(x, u): a callable returning ẋ as a
 *        ColVec<NX, T>.
 *
 * A lambda, a function, or a struct with operator(). The same object is the model of
 * design::linearize (A and B at an operating point), of ExtendedKalmanFilter and
 * UnscentedKalmanFilter (each holds it, reads NX and NU from its call operator, and integrates
 * it over its sample time with one RK4 step) and the
 * plant of the continuous sim::simulate* functions. Time does not enter: a time-varying
 * model carries t as a state or captures it.
 *
 * A model may also provide its Jacobians through a member jacobian(x, u) returning
 * DynamicsJacobian {A = ∂f/∂x, B = ∂f/∂u} (AnalyticDynamics). Every consumer uses them when
 * present and central differences otherwise.
 *
 * @code
 * // Damped pendulum about the upright, θ from vertical: θ̈ = (g/l)·sin θ − c·θ̇ + b·u
 * struct Pendulum {
 *     double g_over_l = 9.81, c = 0.5, b = 1.0;
 *     ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& u) const {
 *         return {x[1], (g_over_l * damp::sin(x[0])) - (c * x[1]) + (b * u[0])};
 *     }
 *     DynamicsJacobian<2, 1> jacobian(const ColVec<2>& x, const ColVec<1>&) const { // optional
 *         return {.A = {{0.0, 1.0}, {g_over_l * damp::cos(x[0]), -c}}, .B = {{0.0}, {b}}};
 *     }
 * };
 * static_assert(AnalyticDynamics<Pendulum, 2, 1, double>);
 * @endcode
 */
template<typename F, size_t NX, size_t NU, typename T>
concept Dynamics = requires(const F& f, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    { f(x, u) } -> damp::convertible_to<ColVec<NX, T>>;
};

/**
 * @brief Models a nonlinear measurement, y = h(x, u): a callable returning y as a ColVec<NY, T>.
 *
 * The sensor model of design::linearize (C and D) and of the EKF and UKF measurement updates.
 * A model may provide its Jacobians through a member jacobian(x, u) returning
 * MeasurementJacobian {C = ∂h/∂x, D = ∂h/∂u} (AnalyticMeasurement); otherwise the consumers
 * take central differences.
 */
template<typename H, size_t NX, size_t NU, size_t NY, typename T>
concept Measurement = requires(const H& h, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    { h(x, u) } -> damp::convertible_to<ColVec<NY, T>>;
};

/** @brief Analytic Jacobians of a Dynamics model at (x, u), returned by its jacobian(x, u). */
template<size_t NX, size_t NU, typename T = double>
struct DynamicsJacobian {
    Matrix<NX, NX, T> A{}; ///< ∂f/∂x
    Matrix<NX, NU, T> B{}; ///< ∂f/∂u
};

/** @brief Analytic Jacobians of a Measurement model at (x, u), returned by its jacobian(x, u). */
template<size_t NX, size_t NU, size_t NY, typename T = double>
struct MeasurementJacobian {
    Matrix<NY, NX, T> C{}; ///< ∂h/∂x
    Matrix<NY, NU, T> D{}; ///< ∂h/∂u
};

/**
 * @brief Provides a Dynamics' own Jacobians: f.jacobian(x, u) → DynamicsJacobian.
 *
 * A model whose jacobian(x, u) returns anything else is a compile error in the consumers,
 * not a silent fall-back to central differences.
 */
template<typename F, size_t NX, size_t NU, typename T>
concept AnalyticDynamics = Dynamics<F, NX, NU, T> && requires(const F& f, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    { f.jacobian(x, u) } -> damp::convertible_to<DynamicsJacobian<NX, NU, T>>;
};

namespace detail {

/** @brief A model that says it is discrete: a member sample_time(), the period of one step xₖ₊₁ = f(xₖ, uₖ). */
template<typename F>
concept declares_sample_time = requires(const F& f) { f.sample_time(); };

} // namespace detail

/**
 * @brief Models discrete-time nonlinear dynamics, xₖ₊₁ = f(xₖ, uₖ): a Dynamics whose member
 *        sample_time() gives the period of one step.
 *
 * The call is that of a Dynamics, and the member says which the model is. ExtendedKalmanFilter and
 * UnscentedKalmanFilter take such a model as it is, one evaluation per `predict`, with the period it gives
 * and a process noise that is a covariance per step. Its jacobian(x, u), if it has one, returns
 * DynamicsJacobian {A = ∂f/∂x, B = ∂f/∂u} of the step. design::linearize, design::trim, and the
 * sim::simulate* plants take a continuous model only, and refuse a discrete one at compile time. A lambda
 * gets the member from DiscreteModel: `DiscreteModel{f, kTs}`.
 */
template<typename F, size_t NX, size_t NU, typename T>
concept DiscreteDynamics = Dynamics<F, NX, NU, T> && requires(const F& f) {
    { f.sample_time() } -> damp::convertible_to<T>;
};

/**
 * @brief Returns C = ∂h/∂x from a Measurement's jacobian(x, u) as an NY × NX PatternMatrix, its zeros
 *        and ones known at compile time and the other entries computed at (x, u), or as a ConstMatrix.
 *
 * The EKF's update then has no term for a zero and no multiply for a one. A consumer that needs
 * D = ∂h/∂u (design::linearize) takes it by central differences.
 */
template<typename H, size_t NX, size_t NU, size_t NY, typename T>
concept PatternMeasurement = Measurement<H, NX, NU, NY, T> && requires(const H& h, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    requires detail::pattern_matrix_of<damp::remove_cvref_t<decltype(h.jacobian(x, u))>, NY, NX, T>;
};

/** @brief Provides a Measurement's own Jacobians: h.jacobian(x, u) → MeasurementJacobian. */
template<typename H, size_t NX, size_t NU, size_t NY, typename T>
concept AnalyticMeasurement = Measurement<H, NX, NU, NY, T> && requires(const H& h, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    { h.jacobian(x, u) } -> damp::convertible_to<MeasurementJacobian<NX, NU, NY, T>>;
};

/**
 * @brief Forms a Measurement's own innovation: h.residual(y, y_hat) → the reading's y less the
 *        predicted y_hat, as a ColVec<NY, T>.
 *
 * For a reading that wraps, a heading or a bearing, where y − ŷ near ±π is off by 2π. The
 * ExtendedKalmanFilter and UnscentedKalmanFilter updates take the innovation from it, and the UKF
 * takes the differences of its sigma points' images from it too. Without the member they subtract.
 *
 * @code
 * struct Bearing {
 *     constexpr ColVec<1, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>&) const {
 *         return {damp::atan2(x[1], x[0])};
 *     }
 *
 *     constexpr ColVec<1, float> residual(const ColVec<1, float>& y, const ColVec<1, float>& y_hat) const {
 *         return {wrap_pi(y[0] - y_hat[0])};
 *     }
 * };
 * @endcode
 */
template<typename H, size_t NY, typename T>
concept ResidualMeasurement = requires(const H& h, const ColVec<NY, T>& y) {
    { h.residual(y, y) } -> damp::convertible_to<ColVec<NY, T>>;
};

} // namespace damp
