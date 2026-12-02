// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file rls.hpp
 * @brief Recursive Least Squares (RLS) for online identification: design::rls_vector and its
 *        RlsVector runtime
 *
 * RLS for linear-in-parameters regression @f$ y = \phi^\top \theta + e @f$
 * with NP parameters; NP = 1 is the scalar case (a ColVec<1, T> regressor
 * converts from T). Updates fail closed (return false) when the design failed
 * or @f$ \lambda + \phi^\top P \phi \le 0 @f$ (P has lost positive
 * semi-definiteness). A zero regressor is a valid sample that carries no
 * information: θ is unchanged.
 *
 * Forgetting (λ < 1) divides P by λ every sample, so without persistent
 * excitation P grows without bound (estimator windup). The covariance is
 * therefore capped at its prior, tr P ≤ NP·p₀, by uniform rescaling (the
 * bounded-trace algorithm).
 *
 * Persistent excitation (PE) is the caller's responsibility: without rich
 * @f$\phi@f$ the covariance stays large and @c valid() alone is not a
 * confidence claim. Pair with FirstOrderPlantEstimator::confidence or an
 * external PE gate before acting on @c theta.
 *
 * @code
 * constexpr auto kRls = design::rls_vector(design::RlsConfig<double, 2>{.lambda = 0.995, .p0 = 1e4});
 * static constinit RlsVector<2, float> rls{kRls}; // a failed design does not compile
 * // each sample: (void)rls.update(phi, y);
 * @endcode
 *
 * @note Compare with MATLAB®'s recursiveLS / dsp.RLSFilter (forgetting form).
 * @see "System Identification: Theory for the User" (Ljung, 1999), §11.2
 * @see parameter_estimation.hpp for grey-box extraction + AdaptationGate
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

/**
 * @brief Common RLS configuration.
 * @tparam T  Scalar type (real or complex)
 * @tparam NP Number of parameters
 */
template<typename T = double, size_t NP = 1>
struct RlsConfig {

    using scalar_type = scalar_type_t<T>;

    scalar_type             lambda{scalar_type{1}};    ///< Forgetting factor per sample, in (0, 1]: 1 never forgets
    scalar_type             p0{scalar_type{1}};        ///< Prior covariance P₀ = p₀·I, > 0, and the cap on tr P / NP
    bool                    projection_enabled{false}; ///< Clamp θ into theta_lim after each update (real T only)
    Bounds<NP, scalar_type> theta_lim{};               ///< Per-parameter projection box (real T only; default unbounded)

    /** @brief True when every field is finite and in its domain, as design::rls_vector requires. */
    [[nodiscard]] constexpr bool valid() const {
        if (!damp::finite_positive(lambda)) {
            return false;
        }
        if (lambda > scalar_type{1}) {
            return false;
        }
        if (!damp::finite_positive(p0)) {
            return false;
        }
        if (projection_enabled && !theta_lim.valid()) {
            return false; // the box projection clamps to: finite ends, lower ≤ upper
        }
        return true;
    }
};

/**
 * @brief Vector RLS design for NP parameters: the configuration, the prior estimate, and whether
 *        and why it failed
 */
template<size_t NP, typename T = double>
struct [[nodiscard]] RlsVectorResult {

    RlsConfig<T, NP> config{};                                ///< The runtime starts from P₀ = p₀·I
    ColVec<NP, T>    theta0{};                                ///< Prior estimate θ₀
    bool             success{false};                          ///< status == DesignStatus::ok
    DesignStatus     status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        using out_t = damp::remove_const_t<U>;
        return RlsVectorResult<NP, out_t>{
            RlsConfig<out_t, NP>{
                static_cast<scalar_type_t<out_t>>(config.lambda),
                static_cast<scalar_type_t<out_t>>(config.p0),
                config.projection_enabled,
                config.theta_lim.template as<scalar_type_t<out_t>>(),
            },
            theta0.template as<out_t>(),
            success,
            status,
        };
    }
};

/**
 * @brief Build the vector RLS design: check the configuration and the prior estimate
 *
 * Refused with invalid_parameter for a λ outside (0, 1], a p₀ that is not finite and positive, a
 * projection box that is not one (RlsConfig::valid()), or a θ₀ that is not finite.
 *
 * @param config Forgetting, prior covariance and projection
 * @param theta0 Prior estimate θ₀ (zero by default)
 * @return The design, for RlsVector
 */
template<size_t NP, typename T = double>
[[nodiscard]] constexpr RlsVectorResult<NP, T> rls_vector(const RlsConfig<T, NP>& config, const ColVec<NP, T>& theta0 = ColVec<NP, T>{}) {
    RlsVectorResult<NP, T> result{.config = config, .theta0 = theta0};
    bool                   finite = true;
    for (size_t i = 0; i < NP; ++i) {
        if constexpr (is_complex_v<T>) {
            finite = finite && damp::isfinite(theta0[i].real()) && damp::isfinite(theta0[i].imag());
        } else {
            finite = finite && damp::isfinite(theta0[i]);
        }
    }
    return detail::set_status(result, (config.valid() && finite) ? DesignStatus::ok : DesignStatus::invalid_parameter);
}

} // namespace design

namespace detail {

/** @brief Real part of a real or complex scalar. */
template<typename T>
[[nodiscard]] constexpr scalar_type_t<T> real_part(const T& x) {
    if constexpr (is_complex_v<T>) {
        return x.real();
    } else {
        return x;
    }
}

} // namespace detail

/**
 * @brief Vector RLS runtime state for N parameters.
 */
template<size_t NP, typename T = float>
struct RlsVectorState {

    ColVec<NP, T>     theta{};                                   ///< Estimate θ
    Matrix<NP, NP, T> covariance{Matrix<NP, NP, T>::identity()}; ///< P
    T                 predicted_output{};                        ///< φᵀθ before the last update
    T                 residual{};                                ///< y − φᵀθ of the last update
    ColVec<NP, T>     gain{};                                    ///< The last update's gain
    bool              initialized{false};                        ///< An update has run since construction or reset
};

/**
 * @brief Vector runtime RLS estimator (NP parameters), from design::rls_vector
 *
 * A failed design does not compile when constant-evaluated, the error naming its status; at run
 * time valid() is false and every update returns false.
 */
template<size_t NP, typename T = float>
class RlsVector {
public:
    using scalar_type = scalar_type_t<T>;

    /** @brief An estimator with no design to run: not valid() until it is assigned one. */
    constexpr RlsVector() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr RlsVector(const design::RlsVectorResult<NP, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : RlsVector(result.template as<T>()) {}

    /** @brief From its design. */
    constexpr RlsVector(const design::RlsVectorResult<NP, T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : config_(design.config), state_{.theta = design.theta0, .covariance = prior_covariance(design.config)}, valid_(design.success) {
        if (!design.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    /**
     * @brief Update estimate using one sample y = phi^H * theta + noise.
     *
     * @return false if the design failed or information
     *         λ + φᵀ P φ is degenerate. On false the prior
     *         (theta, P) is left unchanged — not a PE claim of success.
     */
    [[nodiscard]] constexpr bool update(const ColVec<NP, T>& phi, T y) {
        if (!valid_) {
            return record(false);
        }

        const ColVec<NP, T> p_phi = state_.covariance * phi;
        const T             denom = static_cast<T>(config_.lambda) + dot(phi, p_phi);
        // denom ≥ λ > 0 while P ≥ 0; otherwise P is corrupt: skip without
        // poisoning P or theta.
        if (!damp::finite_positive(detail::real_part(denom))) {
            return record(false);
        }

        state_.gain = p_phi / denom;
        state_.predicted_output = dot(phi, state_.theta);
        state_.residual = y - state_.predicted_output;
        state_.theta += state_.gain * state_.residual;

        const auto phi_h = phi.conjugate_transpose();
        const auto one_over_lambda = T{1} / static_cast<T>(config_.lambda);
        state_.covariance = (state_.covariance - (state_.gain * phi_h * state_.covariance)) * one_over_lambda;

        if constexpr (!is_complex_v<T>) {
            if (config_.projection_enabled) {
                state_.theta = config_.theta_lim.saturate(state_.theta);
            }
        }

        // Keep covariance numerically symmetric/Hermitian after finite-precision updates.
        state_.covariance = (state_.covariance + state_.covariance.conjugate_transpose()) * static_cast<T>(0.5);

        // Anti-windup (bounded trace): forgetting without excitation must not
        // let P grow past its prior, tr P ≤ N·p₀.
        const scalar_type tr = detail::real_part(state_.covariance.trace());
        const scalar_type tr_max = static_cast<scalar_type>(NP) * config_.p0;
        if (tr > tr_max) {
            state_.covariance = state_.covariance * static_cast<T>(tr_max / tr);
        }
        state_.initialized = true;
        return record(true);
    }

    /** @brief The model's output φᵀθ for the regressor @p phi. */
    [[nodiscard]] constexpr T predict(const ColVec<NP, T>& phi) const {
        return dot(phi, state_.theta);
    }

    /** @brief Restart from @p theta0 and the prior covariance p₀·I. */
    constexpr void reset(const ColVec<NP, T>& theta0 = ColVec<NP, T>{}) {
        state_ = RlsVectorState<NP, T>{.theta = theta0, .covariance = prior_covariance(config_)};
        last_status_ = UpdateStatus::ok;
    }

    /** @brief The configuration it runs. */
    [[nodiscard]] constexpr const auto& config() const { return config_; }
    /** @brief θ, P and the last update's gain and residual. */
    [[nodiscard]] constexpr const auto& state() const { return state_; }
    /** @brief False when it was built from a failed design (or default-constructed). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /** @brief What the last update did: taken, or refused (update returned false: a failed design, or λ + φᵀPφ degenerate). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

private:
    [[nodiscard]] static constexpr Matrix<NP, NP, T> prior_covariance(const design::RlsConfig<T, NP>& config) {
        return Matrix<NP, NP, T>::identity() * static_cast<T>(config.p0);
    }

    design::RlsConfig<T, NP> config_{};
    RlsVectorState<NP, T>    state_{};
    bool                     valid_{false};
    UpdateStatus             last_status_{UpdateStatus::ok}; ///< What the last update did

    /** @brief Keep an update's outcome for last_status(), and pass it on. */
    constexpr bool record(bool taken) {
        last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused;
        return taken;
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NP, typename T>
RlsVector(const design::RlsVectorResult<NP, T>&) -> RlsVector<NP, T>;

} // namespace damp
