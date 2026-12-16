// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/estimation/state_variable_filter.hpp
 * @brief Regression front end: filtered signals and their derivatives without differentiating, design::state_variable_filter and its runtime
 *
 * Physical parameters usually sit in an equation with derivatives in it, e.g. a belt
 * @f$ F = k\,\delta + c\,\dot\delta @f$ or a mass @f$ F = m\,\ddot x + b\,\dot x @f$. It is
 * linear in the parameters, so recursive least squares (RLS) can fit it online,
 * but the derivatives of quantized encoder signals are mostly noise.
 *
 * The state-variable filter passes every signal of the regression through the same
 * stable filter
 * @f[
 *   F(s) = \frac{\omega^3}{(s + \omega)^3},
 * @f]
 * whose three internal states are the filtered signal and its first and second
 * derivatives. No numerical differentiation happens anywhere, and because the second
 * derivative is a state (relative degree 3), none of the outputs feeds the raw sample
 * through. Filtering both sides of @f$ y = \phi^\top \theta @f$ with the same linear
 * filter leaves θ unchanged, so the regression runs on the filtered quantities as is:
 *
 * @code
 * // F = k δ + c δ̇: filter δ and F, regress F_f on [δ_f, δ̇_f].
 * constexpr auto svf = design::state_variable_filter({.corner = 20.0}, kTs);
 * StateVariableFilter<2, float> f{svf};
 * f.step({delta_um, force});                       // δ in µm: see the note on scaling
 * rls.update(ColVec{f[0].x, f[0].dx}, f[1].x);
 * @endcode
 *
 * Choose the corner above the dynamics being identified and below where the sensor noise lives.
 * The filter is discretized by zero-order hold.
 *
 * @note Scale the regression, and size p₀ to it. RLS starts from a prior θ₀ with covariance
 *       p₀·I. Too small and the data never outweigh it (they need Σφ² ≫ 1/p₀: a 10⁻⁵ m belt
 *       stretch in metres is pulled to a quarter of its true stiffness at p₀ = 10⁶). Too large
 *       and φᵀPφ dwarfs λ, so the covariance update cancels away in float (a 10⁵ µm/s²
 *       acceleration with p₀ = 10⁶ loses the damping term). Pick units that put the regressors
 *       near 1–10⁵, and p₀ a few orders above the expected θ².
 *
 * `constexpr`, allocation-free, embeddable.
 *
 * @see "Parameter estimation for continuous-time models — a survey" (Young, 1981),
 *      Automatica 17(1), §3 (the state-variable filter method)
 * @see "System Identification: Theory for the User" (Ljung, 1999), §11.2 (RLS)
 * @see rls.hpp (RLS, design::rls), parameter_estimation.hpp (ParameterDriftMonitor, AdaptationGate)
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

namespace design {

/**
 * @struct StateVariableFilterSpec
 * @brief Sets a state-variable filter's corner, as in `design::state_variable_filter({.corner = 20.0}, kTs)`.
 */
template<typename T = double>
struct StateVariableFilterSpec {
    T corner{}; ///< [Hz] The triple pole: ω = 2π·corner, where the signal is 9 dB down (−3 dB is at half of it) (finite, > 0)

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr StateVariableFilterSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief StateVariableFilterSpec{.corner = f}: the scalar is f's, double for an integer. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
StateVariableFilterSpec(T) -> StateVariableFilterSpec<detail::literal_scalar_t<T>>;

/**
 * @brief Discretized state-variable filter (shared by every channel).
 * @tparam T Scalar type.
 */
template<typename T = double>
struct [[nodiscard]] StateVariableFilterResult {
    StateVariableFilterSpec<T> gains{};                                 ///< The filter's corner
    Matrix<3, 3, T>            Ad{};                                    ///< state update over one sample, states [x_f, ẋ_f, ẍ_f]
    ColVec<3, T>               Bd{};                                    ///< input coupling over one sample
    T                          Ts{};                                    ///< [s] The sample time
    bool                       success{false};                          ///< status == DesignStatus::ok
    DesignStatus               status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr StateVariableFilterResult<U> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief The filter as a discrete state-space block from u to [x_f; ẋ_f; ẍ_f], the runtime's tick. */
    [[nodiscard]] constexpr StateSpace<3, 1, 3, T> to_state_space() const {
        return StateSpace<3, 1, 3, T>{.A = Ad, .B = Matrix<3, 1, T>(Bd), .C = Ad, .D = Matrix<3, 1, T>(Bd), .Ts = Ts};
    }
};

/**
 * @brief Design the filter F(s) = ω³/(s + ω)³, ω = 2π·corner, sampled at @p Ts.
 *
 * Refused with invalid_parameter for a corner that is not finite and positive, with
 * invalid_sample_time for a Ts that is not, and with the discretization's status when the zero-order
 * hold of the companion form fails (an ω·Ts past the scalar's range).
 *
 * @param spec The corner [Hz]
 * @param Ts   [s] sample period
 * @return The design, for StateVariableFilter
 */
template<typename T = double>
[[nodiscard]] constexpr StateVariableFilterResult<T> state_variable_filter(const StateVariableFilterSpec<T>& spec, T Ts) {
    using Result = StateVariableFilterResult<T>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    const T omega = T{2} * damp::numbers::pi_v<T> * spec.corner;
    if (!damp::finite_positive(omega)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    // x⃛_f = ω³(u − x_f) − 3ω² ẋ_f − 3ω ẍ_f in companion form.
    StateSpace<3, 1, 1, T> cont{};
    cont.A(0, 1) = T{1};
    cont.A(1, 2) = T{1};
    cont.A(2, 0) = -(omega * omega * omega);
    cont.A(2, 1) = -T{3} * omega * omega;
    cont.A(2, 2) = -T{3} * omega;
    cont.B(2, 0) = omega * omega * omega;
    cont.C(0, 0) = T{1};
    const auto disc = discretize(cont, Ts, DiscretizationMethod::ZOH);
    if (!disc) {
        return detail::refused<Result>(disc.status == DesignStatus::ok ? DesignStatus::not_converged : disc.status);
    }
    Result r{.gains = spec, .Ad = disc->A, .Bd = {disc->B(0, 0), disc->B(1, 0), disc->B(2, 0)}, .Ts = Ts};
    return detail::set_status(r, DesignStatus::ok);
}

} // namespace design

/** @brief One signal after the state-variable filter: its filtered value and first two derivatives. */
template<typename T = float>
struct FilteredSignal {
    T x{};   ///< filtered signal
    T dx{};  ///< its first derivative
    T ddx{}; ///< its second derivative
};

/**
 * @brief State-variable filter over @p NS signals: filtered values and derivatives, no
 *        differentiation, from design::state_variable_filter
 *
 * A failed design does not compile when constant-evaluated, the error naming its status; at run
 * time valid() is false and step holds every channel at rest.
 *
 * last_status() says what the last step did with its sample: taken, or refused. A sample with a
 * signal that is not finite (a NaN or ±Inf), or any on a filter that is not valid(), is refused
 * whole: every channel holds where it was, so the channels of a regression stay in step and no
 * NaN enters a filter's state.
 *
 * @tparam NS Number of signals (every signal of the regression, both sides).
 * @tparam T  Scalar type.
 */
template<size_t NS, typename T = float>
class StateVariableFilter {
public:
    /** @brief A filter with no design to run: not valid() until it is assigned one. */
    constexpr StateVariableFilter() = default;

    /** @brief From its design, in any scalar. */
    template<typename U>
    constexpr StateVariableFilter(const design::StateVariableFilterResult<U>& design) { // NOLINT(google-explicit-constructor): assign-from-design
        static_cast<void>(detail::design_runs(design.success, design.status, set_gains(design)));
    }

    /** @brief The design in force, as set_gains takes it: a failed one where the filter is not valid(). */
    [[nodiscard]] constexpr design::StateVariableFilterResult<T> gains() const { return k_; }

    /** @brief [s] The period its design was made for. */
    [[nodiscard]] constexpr T sample_time() const { return k_.Ts; }

    /**
     * @brief Install another design, in any scalar, every channel's state kept; it starts a filter that had none
     * @return false, nothing changed, for a failed one, a coefficient that is not finite, or a Ts that is
     *         not finite and positive
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
    [[nodiscard]] constexpr bool set_gains(const design::StateVariableFilterResult<U>& result) {
        const auto design = result.template as<T>();
        const auto finite = [](T v) { return damp::isfinite(v); };
        if (!design.success || !damp::finite_positive(design.Ts) || !mat::all_of(design.Ad, finite) || !mat::all_of(design.Bd, finite)) {
            return false;
        }
        k_ = design;
        return true;
    }

    /** @brief Advance one sample with the raw signals @p u; one that is not finite, or any on a filter that is not valid(), is refused and every channel holds. Returns every signal after the filter, signals(). */
    constexpr const damp::array<FilteredSignal<T>, NS>& step(const ColVec<NS, T>& u) {
        if (!k_.success || !mat::all_of(u, [](T v) { return damp::isfinite(v); })) {
            last_status_ = UpdateStatus::refused; // every channel holds: they stay in step, and no NaN enters
            return s_;
        }
        last_status_ = UpdateStatus::ok;
        for (size_t i = 0; i < NS; ++i) {
            const T s0 = s_[i].x;
            const T s1 = s_[i].dx;
            const T s2 = s_[i].ddx;
            s_[i].x = (k_.Ad(0, 0) * s0) + (k_.Ad(0, 1) * s1) + (k_.Ad(0, 2) * s2) + (k_.Bd[0] * u[i]);
            s_[i].dx = (k_.Ad(1, 0) * s0) + (k_.Ad(1, 1) * s1) + (k_.Ad(1, 2) * s2) + (k_.Bd[1] * u[i]);
            s_[i].ddx = (k_.Ad(2, 0) * s0) + (k_.Ad(2, 1) * s1) + (k_.Ad(2, 2) * s2) + (k_.Bd[2] * u[i]);
        }
        return s_;
    }

    /** @brief Signal @p i after the filter. */
    [[nodiscard]] constexpr const FilteredSignal<T>& operator[](size_t i) const { return s_[i]; }

    /** @brief Every signal after the filter, as step returns them. */
    [[nodiscard]] constexpr const damp::array<FilteredSignal<T>, NS>& signals() const { return s_; }

    [[nodiscard]] constexpr bool valid() const { return k_.success; } ///< false if the design failed

    /** @brief What the last step did with its sample: taken, or refused (a filter that is not valid(), a signal that is not finite). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Restart every channel at rest at @p u0 (avoids a start-up transient in the regression), and forget the last status. */
    constexpr void reset(const ColVec<NS, T>& u0 = ColVec<NS, T>{}) {
        for (size_t i = 0; i < NS; ++i) {
            s_[i] = FilteredSignal<T>{.x = u0[i]};
        }
        last_status_ = UpdateStatus::ok;
    }

private:
    design::StateVariableFilterResult<T> k_{};                           ///< The design in force: a failed one, which every step refuses, until it takes one
    UpdateStatus                         last_status_{UpdateStatus::ok}; ///< What the last step did with its sample
    damp::array<FilteredSignal<T>, NS>   s_{};                           ///< Every signal after the filter
};

} // namespace damp
