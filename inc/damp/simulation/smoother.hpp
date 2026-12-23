// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file smoother.hpp
 * @brief Smooths a log with a Kalman filter: the estimate at each step from every reading, before and after it.
 *
 * `sim::smooth` runs a KalmanFilter, an ExtendedKalmanFilter, or an UnscentedKalmanFilter over a recorded
 * sequence of inputs and readings, then runs the Rauch–Tung–Striebel recursion back over what the filter
 * stored.
 */

#include <cstddef>
#include <vector>

#include "damp/backend.hpp"
#include "damp/estimation/detail/continuous_noise.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/dynamics.hpp"

namespace damp::sim {

/**
 * @brief Holds a smoothed log: the estimate and its covariance at each step, from every reading, and the filter's beside them.
 *
 * Every vector has one entry per step. `sim::write_csv` and `sim::write_npy` take it as they take a run, with
 * the time and the smoothed states as its columns.
 *
 * @tparam NX States of the filter.
 * @tparam T  Scalar type.
 */
template<size_t NX, typename T>
struct [[nodiscard]] SmoothingResult {
    std::vector<T>                 t{};          ///< [s] The time of each step, k·Ts
    std::vector<ColVec<NX, T>>     x{};          ///< The smoothed estimate, from every reading
    std::vector<Matrix<NX, NX, T>> P{};          ///< The covariance of the smoothed estimate's error
    std::vector<ColVec<NX, T>>     x_filtered{}; ///< The filter's estimate, from the readings up to that step
    std::vector<Matrix<NX, NX, T>> P_filtered{}; ///< The covariance of the filter's estimate's error

    /**
     * @brief false, with every vector empty, for a filter that is not valid() or stops being valid during the run, or an
     *        UnscentedKalmanFilter whose weights give its centre point a negative weight.
     */
    bool success{true};
};

namespace detail {

/** @brief What the backward pass reads of one step: the filtered and the predicted estimate and factor, and the transition between them. */
template<size_t NX, typename T>
struct SmoothingStep {
    ColVec<NX, T>     x_f{}; ///< Filtered estimate at k
    Matrix<NX, NX, T> S_f{}; ///< Its factor
    ColVec<NX, T>     x_p{}; ///< Predicted estimate at k + 1
    Matrix<NX, NX, T> S_p{}; ///< Its factor
    Matrix<NX, NX, T> Phi{}; ///< Φₖ: the transition from k to k + 1, at the filtered estimate
    Matrix<NX, NX, T> W{};   ///< A factor of the step's process noise, P_p = Φ P_f Φᵀ + W Wᵀ
};

/** @brief A filter on a linear model: KalmanFilter. */
template<typename F>
concept linear_filter = requires(const F& f) {
    f.model().A;
    f.measurement_noise(); // of the model's own reading, which a filter on a nonlinear model has none of
};

/** @brief A filter that draws sigma points: UnscentedKalmanFilter. */
template<typename F>
concept unscented_filter = requires(const F& f) { f.sigma_points(); };

/** @brief The lower-triangular factor of W Wᵀ + E Eᵀ, W read in full. */
template<size_t N, size_t M, typename T>
Matrix<N, N, T> factor_of(Matrix<N, N, T> W, Matrix<N, M, T> E) {
    detail::triangularize<detail::FactorShape::dense>(W, E);
    return W;
}

/** @brief Whether pivot @p j of the lower-triangular @p L is one to divide by: finite and above a few ulps of its row. */
template<size_t N, typename T>
[[nodiscard]] bool usable_pivot(const Matrix<N, N, T>& L, size_t j) {
    T row{0};
    for (size_t k = 0; k <= j; ++k) {
        row += L(j, k) * L(j, k);
    }
    const T pivot = L(j, j);
    return damp::isfinite(pivot) && damp::isfinite(row) && pivot > (static_cast<T>(4 * N) * damp::numeric_limits<T>::epsilon() * damp::sqrt(row));
}

/**
 * @brief The lower-triangular factor @p L with each column whose pivot is not usable_pivot() turned into the columns
 *        after it, so that such a column is 0, and the columns of @p D turned with those of L
 *
 * A state known exactly (a delay state, whose row is 0) leaves its column a pivot of 0, but the column may
 * still hold variance of the states after it: this folds them in with one Givens rotation per later column.
 * L Lᵀ, D Dᵀ, and D Lᵀ stay as they were, and the divisions below, which skip the column, then lose nothing.
 */
template<size_t N, size_t R, typename T>
void fold_null_columns(Matrix<N, N, T>& L, Matrix<R, N, T>& D) {
    for (size_t j = 0; j < N; ++j) {
        if (usable_pivot(L, j)) {
            continue;
        }
        L(j, j) = T{0};
        for (size_t i = j + 1; i < N; ++i) {
            const T r = damp::sqrt((L(i, i) * L(i, i)) + (L(i, j) * L(i, j)));
            if (!(r > T{0})) {
                continue;
            }
            const T    c = L(i, i) / r;
            const T    s = L(i, j) / r;
            const auto turn = [c, s](T& kept, T& folded) {
                const T a = kept;
                kept = (c * a) + (s * folded);
                folded = (c * folded) - (s * a);
            };
            for (size_t row = i + 1; row < N; ++row) {
                turn(L(row, i), L(row, j));
            }
            for (size_t row = 0; row < R; ++row) {
                turn(D(row, i), D(row, j));
            }
            L(i, i) = r;
            L(i, j) = T{0};
        }
    }
}

/** @brief X with X L = D for a lower-triangular L of fold_null_columns(); a column whose pivot is not usable_pivot() is 0, the direction L does not span. */
template<size_t R, size_t N, typename T>
Matrix<R, N, T> divide_by_lower(const Matrix<R, N, T>& D, const Matrix<N, N, T>& L) {
    Matrix<R, N, T> X{};
    for (size_t jj = N; jj-- > 0;) {
        if (!usable_pivot(L, jj)) {
            continue;
        }
        for (size_t r = 0; r < R; ++r) {
            T s = D(r, jj);
            for (size_t k = jj + 1; k < N; ++k) {
                s -= X(r, k) * L(k, jj);
            }
            X(r, jj) = s / L(jj, jj);
        }
    }
    return X;
}

/** @brief X with X Lᵀ = B for a lower-triangular L, guarded as divide_by_lower(). */
template<size_t R, size_t N, typename T>
Matrix<R, N, T> divide_by_upper(const Matrix<R, N, T>& B, const Matrix<N, N, T>& L) {
    Matrix<R, N, T> X{};
    for (size_t j = 0; j < N; ++j) {
        if (!usable_pivot(L, j)) {
            continue;
        }
        for (size_t r = 0; r < R; ++r) {
            T s = B(r, j);
            for (size_t k = 0; k < j; ++k) {
                s -= X(r, k) * L(j, k);
            }
            X(r, j) = s / L(j, j);
        }
    }
    return X;
}

/** @brief One step of @p filter's model from @p x with the input @p u: f(x, u) on a discrete model, else the filter's RK4 step. */
template<typename Filter, size_t NX, size_t NU, typename T>
ColVec<NX, T> model_step(const Filter& filter, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    if constexpr (Filter::discrete) {
        return ColVec<NX, T>(filter.model()(x, u));
    } else {
        return detail::rk4_step<NX, NU, T>(filter.model(), x, u, filter.sample_time());
    }
}

/**
 * @brief The UKF's step as its statistical linearization: Φ̄ = D·S̃⁻¹ from the sigma points' first differences D
 *        about S̃, the factor the filter draws them from, and W from the rest of its predicted covariance
 *
 * On a continuous model S̃ is the factor of P + Γ Γᵀ, Γ Γᵀ = Q_c·Ts/2, and the filter's predicted covariance is
 * D Dᵀ + E Eᵀ + w·m mᵀ + Γ Γᵀ, with D Dᵀ = Φ̄ (P + Γ Γᵀ) Φ̄ᵀ, so W Wᵀ = Φ̄ Γ Γᵀ Φ̄ᵀ + E Eᵀ + w·m mᵀ + Γ Γᵀ. On a
 * discrete model S̃ is P's own factor and all of Q_d comes after the step, Γ Γᵀ = Q_d: W Wᵀ = E Eᵀ + w·m mᵀ + Q_d.
 * Where S̃ is singular, the part of D that Φ̄ cannot carry, its columns fold_null_columns() leaves, is in W too.
 * The cross-covariance of the step is P Φ̄ᵀ, Särkkä's C. The points, γ, and the centre's weight are the
 * filter's own (UnscentedKalmanFilter::weights()).
 */
template<typename Filter, size_t NX, size_t NU, typename T>
[[nodiscard]] bool unscented_transition(
    const Filter& filter, const ColVec<NX, T>& x, const Matrix<NX, NX, T>& S, const ColVec<NU, T>& u, const Matrix<NX, NX, T>& Gamma, SmoothingStep<NX, T>& step
) {
    const auto w = filter.weights();
    const T    gamma = w.gamma;
    if (!damp::finite_non_negative(w.center)) {
        return false; // the centre's term is a downdate: no factor W of the step's noise
    }
    Matrix<NX, NX, T> drawn = S;
    if constexpr (!Filter::discrete) {
        detail::sqrt_add_noise(drawn, Gamma);
    }
    const auto                phi = [&](const ColVec<NX, T>& xi) { return model_step(filter, xi, u); };
    const ColVec<NX, T>       center = phi(x);
    Matrix<NX, NX, T>         D{};
    Matrix<NX, 4 * NX + 1, T> E{}; // [Φ̄Γ, E, √w·m, Γ, the rest of D], Φ̄Γ left 0 on a discrete model
    ColVec<NX, T>             m{};
    for (size_t j = 0; j < NX; ++j) {
        ColVec<NX, T> along{};
        for (size_t i = 0; i < NX; ++i) {
            along[i] = gamma * drawn(i, j);
        }
        const ColVec<NX, T> plus = phi(ColVec<NX, T>(x + along));
        const ColVec<NX, T> minus = phi(ColVec<NX, T>(x - along));
        for (size_t i = 0; i < NX; ++i) {
            D(i, j) = (plus[i] - minus[i]) / (T{2} * gamma);
            E(i, NX + j) = ((plus[i] + minus[i]) - (T{2} * center[i])) / (T{2} * gamma);
            m[i] += E(i, NX + j) / gamma;
        }
    }
    fold_null_columns(drawn, D);
    step.Phi = divide_by_lower(D, drawn);
    const Matrix<NX, NX, T> PhiGamma = step.Phi * Gamma;
    const T                 root = damp::sqrt(w.center);
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            E(i, j) = Filter::discrete ? T{0} : PhiGamma(i, j);
            E(i, NX + j) -= w.about_mean ? (m[i] / gamma) : T{0};
            E(i, (2 * NX) + 1 + j) = Gamma(i, j);
            E(i, (3 * NX) + 1 + j) = usable_pivot(drawn, j) ? T{0} : D(i, j);
        }
        E(i, 2 * NX) = root * m[i];
    }
    step.W = factor_of(Matrix<NX, NX, T>{}, E);
    return true;
}

/**
 * @brief Φₖ and W of a step of @p filter from @p x at its factor @p S with the input @p u, before its predict:
 *        false where none is defined (an UnscentedKalmanFilter whose centre weight is negative)
 */
template<typename Filter, size_t NX, size_t NU, typename T>
[[nodiscard]] bool transition(const Filter& filter, const ColVec<NX, T>& x, const Matrix<NX, NX, T>& S, const ColVec<NU, T>& u, SmoothingStep<NX, T>& step) {
    if constexpr (linear_filter<Filter>) {
        // P_p = A P Aᵀ + G Q Gᵀ
        const auto& sys = filter.model();
        step.Phi = sys.A;
        step.W = factor_of(Matrix<NX, NX, T>{}, detail::process_noise_factor(sys.G, filter.process_noise()));
        return true;
    } else {
        // Γ Γᵀ = Q_d all after the step on a discrete model, else Q_c·Ts/2 on each side of it
        const Matrix<NX, NX, T> Gamma = [&] {
            if constexpr (Filter::discrete) {
                return Matrix<NX, NX, T>(detail::process_noise_factor(Matrix<NX, NX, T>::identity(), filter.process_noise()));
            } else {
                return Matrix<NX, NX, T>(detail::half_step_noise_factor(filter.process_noise(), filter.sample_time()));
            }
        }();
        if constexpr (!unscented_filter<Filter>) {
            // The EKF's own Φ: ∂f/∂x of a discrete model, P_p = Φ P Φᵀ + Q_d; else the RK4 step's Jacobian with A
            // held at the step's start, P_p = Φ (P + Γ Γᵀ) Φᵀ + Γ Γᵀ.
            const Matrix<NX, NX, T> A = detail::dynamics_state_jacobian<NX, NU, T>(filter.model(), x, u, detail::default_jacobian_step<T>());
            if constexpr (Filter::discrete) {
                step.Phi = A;
                step.W = Gamma;
            } else {
                step.Phi = detail::rk4_transition(A, filter.sample_time());
                step.W = factor_of(Matrix<NX, NX, T>(step.Phi * Gamma), Gamma);
            }
            return true;
        } else {
            return unscented_transition(filter, x, S, u, Gamma, step);
        }
    }
}

/**
 * @brief One step back: the smoothed estimate and factor at k from those at k + 1
 *
 * G = P_f Φᵀ P_p⁻¹ by two triangular divisions by S_p, its null columns folded away first (a state known
 * exactly, so that P_p is singular), then the smoothed covariance in Joseph's form,
 * (I − GΦ) P_f (I − GΦ)ᵀ + G W Wᵀ Gᵀ + G P_s Gᵀ, which equals the textbook P_f + G (P_s − P_p) Gᵀ when
 * P_p = Φ P_f Φᵀ + W Wᵀ and is a sum of squares: its factor is that of the three blocks side by side.
 */
template<size_t NX, typename T>
void smooth_back(const SmoothingStep<NX, T>& s, const ColVec<NX, T>& x_next, const Matrix<NX, NX, T>& S_next, ColVec<NX, T>& x, Matrix<NX, NX, T>& S) {
    const Matrix<NX, NX, T> B = s.S_f * Matrix<NX, NX, T>(s.Phi * s.S_f).t(); // P_f Φᵀ
    Matrix<NX, NX, T>       S_p = s.S_p;
    Matrix<0, NX, T>        none{};
    fold_null_columns(S_p, none);
    const Matrix<NX, NX, T> G = divide_by_lower(divide_by_upper(B, S_p), S_p);
    x = s.x_f + ColVec<NX, T>(G * ColVec<NX, T>(x_next - s.x_p));
    const Matrix<NX, NX, T> I_GPhi = Matrix<NX, NX, T>::identity() - Matrix<NX, NX, T>(G * s.Phi);
    const Matrix<NX, NX, T> GW = G * s.W;
    const Matrix<NX, NX, T> GS = G * S_next;
    Matrix<NX, 2 * NX, T>   E{};
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            E(i, j) = GW(i, j);
            E(i, NX + j) = GS(i, j);
        }
    }
    S = factor_of(Matrix<NX, NX, T>(I_GPhi * s.S_f), E);
}

/**
 * @brief The forward pass: runs @p filter over the log, storing at each step what the backward pass reads; false where the
 *        filter is not valid() or stops being valid, or a step has no transition
 */
template<typename Filter, size_t NU, typename T, typename Readings, size_t NX>
[[nodiscard]] bool filter_forward(Filter& filter, const std::vector<ColVec<NU, T>>& u, const Readings& readings, std::vector<SmoothingStep<NX, T>>& steps) {
    const size_t N = u.size();
    for (size_t k = 0; k < N; ++k) {
        readings(filter, k);
        if (!filter.valid()) {
            return false;
        }
        SmoothingStep<NX, T>& s = steps[k];
        s.x_f = filter.state();
        s.S_f = filter.covariance_factor();
        if (k + 1 == N) {
            break;
        }
        if (!transition(filter, s.x_f, s.S_f, u[k], s)) {
            return false;
        }
        filter.predict(u[k]);
        if (!filter.valid()) {
            return false;
        }
        s.x_p = filter.state();
        s.S_p = filter.covariance_factor();
    }
    return true;
}

/** @brief The backward pass: the smoothed estimates and covariances from the forward pass's @p steps, at the period @p Ts. */
template<size_t NX, typename T>
SmoothingResult<NX, T> smooth_backward(const std::vector<SmoothingStep<NX, T>>& steps, T Ts) {
    const size_t           N = steps.size();
    SmoothingResult<NX, T> out{};
    out.t.resize(N);
    out.x.resize(N);
    out.P.resize(N);
    out.x_filtered.resize(N);
    out.P_filtered.resize(N);
    ColVec<NX, T>     x{};
    Matrix<NX, NX, T> S{};
    for (size_t k = N; k-- > 0;) {
        const SmoothingStep<NX, T>& s = steps[k];
        if (k + 1 == N) {
            x = s.x_f;
            S = s.S_f;
        } else {
            const ColVec<NX, T>     x_next = x;
            const Matrix<NX, NX, T> S_next = S;
            smooth_back(s, x_next, S_next, x, S);
        }
        out.t[k] = static_cast<T>(k) * Ts;
        out.x[k] = x;
        out.P[k] = covariance_of_factor(S);
        out.x_filtered[k] = s.x_f;
        out.P_filtered[k] = covariance_of_factor(s.S_f);
    }
    return out;
}

} // namespace detail

/**
 * @brief Smooths a log: runs a Kalman filter over its inputs and readings, then the Rauch–Tung–Striebel recursion back over them.
 *
 * Smoothing estimates the state at each step from every reading, those after it included. On a log it gives
 * the best reconstruction of what the plant did, for identification, tuning, or a post-mortem. The filter is
 * a KalmanFilter, an ExtendedKalmanFilter, or an UnscentedKalmanFilter, as the firmware runs it, at its
 * estimate and covariance before the first step. It is taken by value: the one passed is not changed.
 *
 * Each step k calls `readings(filter, k)`, which applies that step's readings with the filter's own updates,
 * any number of them and of any kind, then predicts with `u[k]`, the input the plant held from step k to
 * k + 1. The last step's input is not used. The smoothed estimate at the last step is the filter's.
 *
 * @code
 * // y[k] and u[k] read from a log at kTs; the angle is read on each step
 * ExtendedKalmanFilter ekf{Pendulum{}, kTs, {.Q = Qc}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
 * const auto smoothed = sim::smooth(ekf, u, [&](auto& f, size_t k) { f.update(angle, y[k], r); });
 * (void)sim::write_csv("pendulum_smoothed.csv", smoothed, {.x = {"theta", "omega"}});
 * @endcode
 *
 * @par Algorithm
 * The forward pass stores at each step the filtered estimate @f$\hat x_k@f$ and the factor of its
 * covariance @f$P_k@f$, the predicted @f$\hat x^-_{k+1}@f$ and @f$P^-_{k+1}@f$, the transition
 * @f$\Phi_k@f$, and a factor W of the step's process noise, @f$P^-_{k+1} = \Phi_k P_k \Phi_k^\top + W W^\top@f$.
 * The backward pass computes
 * @f[
 *   G_k = P_k \Phi_k^\top (P^-_{k+1})^{-1}, \qquad
 *   \hat x^s_k = \hat x_k + G_k (\hat x^s_{k+1} - \hat x^-_{k+1}),
 * @f]
 * @f[
 *   P^s_k = (I - G_k \Phi_k) P_k (I - G_k \Phi_k)^\top + G_k W W^\top G_k^\top + G_k P^s_{k+1} G_k^\top ,
 * @f]
 * which is @f$P_k + G_k (P^s_{k+1} - P^-_{k+1}) G_k^\top@f$ as a sum of squares: the factor of
 * @f$P^s_k@f$ is that of the three blocks side by side, by Householder reflections, as the filters keep
 * theirs, so it stays a covariance in float. A direction the predicted covariance does not span (a state
 * known exactly) takes no correction.
 *
 * - KalmanFilter: @f$\Phi_k@f$ is the model's A, and @f$W W^\top = G Q G^\top@f$.
 * - ExtendedKalmanFilter: @f$\Phi_k@f$ is the filter's own, the RK4 step's Jacobian at @f$\hat x_k@f$, and
 *   @f$W W^\top = \Phi_k \tfrac{T_s}{2} Q_c \Phi_k^\top + \tfrac{T_s}{2} Q_c@f$. On a discrete model
 *   (DiscreteModel) @f$\Phi_k = \partial f/\partial x@f$ at @f$\hat x_k@f$, from the model's jacobian(x, u) or
 *   central differences, and @f$W W^\top = Q_d@f$, the covariance per step.
 * - UnscentedKalmanFilter: the unscented smoother, with the cross-covariance @f$C_k = P_k \bar\Phi_k^\top@f$
 *   from the filter's own sigma points. @f$\bar\Phi_k = D \tilde S^{-1}@f$ is the step's statistical
 *   linearization, D the points' first differences about @f$\tilde S@f$, the factor they are drawn from, and W
 *   holds the rest of the predicted covariance, @f$Q_d@f$ among it on a discrete model, whose points
 *   are drawn from @f$P_k@f$ itself. This takes 2·NX + 1 steps of the model per step again.
 *
 * @see "Maximum likelihood estimates of linear dynamic systems" (Rauch, Tung & Striebel, 1965), AIAA Journal 3(8)
 * @see "Unscented Rauch–Tung–Striebel smoother" (Särkkä, 2008), IEEE TAC 53(3)
 * @see "Bayesian Filtering and Smoothing" (Särkkä, 2013), ch. 8 and 9
 *
 * @param filter   The filter, at its estimate and covariance before the first step.
 * @param u        The input of each step, held from that step to the next.
 * @param readings Callable `readings(filter, k)` that applies step k's readings with the filter's updates.
 * @return The smoothed estimates and covariances, the filter's beside them; empty, with `success` false, for a
 *         filter that is not valid() or stops being valid.
 */
template<typename Filter, size_t NU, typename T, typename Readings>
    requires requires(Filter& f, const ColVec<NU, T>& v, const Readings& r, size_t k) {
        f.predict(v);
        f.covariance_factor();
        r(f, k);
    }
[[nodiscard]] auto smooth(Filter filter, const std::vector<ColVec<NU, T>>& u, const Readings& readings) {
    using State = damp::remove_cvref_t<decltype(filter.state())>;
    constexpr size_t NX = State::rows();
    static_assert(damp::is_same_v<State, ColVec<NX, T>>, "the inputs' scalar is the filter's");
    T Ts{};
    if constexpr (detail::linear_filter<Filter>) {
        Ts = filter.model().Ts;
    } else {
        Ts = filter.sample_time();
    }
    std::vector<detail::SmoothingStep<NX, T>> steps(u.size());
    if (!detail::filter_forward(filter, u, readings, steps)) {
        return SmoothingResult<NX, T>{.success = false};
    }
    return detail::smooth_backward(steps, Ts);
}

} // namespace damp::sim
