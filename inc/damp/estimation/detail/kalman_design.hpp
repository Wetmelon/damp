// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/estimation/kalman.hpp"

/**
 * @file kalman_design.hpp
 * @brief The design behind design::kalman, which design::observer, design::mhe, and the laws with a filter
 *        share: the filter DARE, the model and the noise of a continuous plant sampled with its delays,
 *        then what the options add to the result: a disturbance model, a measured disturbance, a point,
 *        limits, and a start
 */

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/detail/config.hpp"
#include "damp/design/detail/disturbance_design.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/stability.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/kalman_filter.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/delay_split.hpp"
#include "damp/systems/detail/point_plant.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace design {

namespace detail {

/**
 * @brief The covariance that a process noise of density @p Qc on the inputs of @p G adds to the states of
 *        ẋ = @p A·x + @p G·w over @p Ts, on the bare matrices of the model a design samples. Empty when
 *        @p Ts is not finite and positive, or the integral overflows or is not finite.
 *
 * @f[
 *   Q_d = \int_0^{T_s} e^{A\tau} G Q_c G^\top e^{A^\top \tau}\, d\tau
 * @f]
 * (van_loan_integral), about @f$ G Q_c G^\top T_s @f$ for a short period. The exact form keeps the
 * correlation the dynamics build between states within a sample: a double integrator's position picks up
 * @f$ T_s^3/3 @f$ of the velocity noise. MATLAB®'s `kalmd` does this step inside.
 *
 * In float, a plant fast against @p Ts has the whole step in double, @f$ G Q_c G^\top @f$ included
 * (kFloatIntegralReach): a noise that drives the fast modes leaves rounding there that can pass what
 * a slow mode takes over the period, and Q_d is then no covariance.
 *
 * @see "Optimal State Estimation" (Simon, 2006), §8.1
 */
template<size_t NX, size_t NW, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>> noise_per_step(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NW, T>& G,
    const Matrix<NW, NW, T>& Qc,
    T                        Ts
) {
    if (!damp::finite_positive(Ts)) {
        return damp::nullopt; // a negative period integrates to a negative covariance
    }
    if constexpr (damp::is_same_v<T, float>) {
        if (mat::infinity_norm(A) * Ts > kFloatIntegralReach) {
            const auto wide = noise_per_step(damp::as<double>(A), damp::as<double>(G), damp::as<double>(Qc), static_cast<double>(Ts));
            return wide ? rounded_to_float(*wide) : damp::nullopt;
        }
    }
    const Matrix<NX, NX, T> W = G * Qc * G.t();
    return van_loan_integral(Matrix<NX, NX, T>(A.t()), W, Ts); // F = Aᵀ
}

/** @brief The error poles of a filter on @p sys with the innovation gain `M`: eig((I − M C) A) = eig(Aᵀ − (C A)ᵀ Mᵀ); zero when the eigenvalues do not converge. */
template<StateSpaceModel Sys>
[[nodiscard]] constexpr damp::array<damp::complex<typename Sys::scalar>, Sys::states>
filter_error_poles(const Sys& sys, const Matrix<Sys::states, Sys::outputs, typename Sys::scalar>& M) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    const auto e = stability::closed_loop_poles(
        Matrix<NX, NX, T>(sys.A.transpose()), Matrix<NX, NY, T>(Matrix<NY, NX, T>(sys.C * sys.A).transpose()), Matrix<NY, NX, T>(M.transpose())
    );
    return e ? *e : damp::array<damp::complex<T>, NX>{};
}

/**
 * @brief The status of a filter's model and noise: non_finite_model for a non-finite entry of A, B,
 *        C, D, G, or H, bad_weights for one of Q or R, else ok.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr DesignStatus filter_model_status(const StateSpace<NX, NU, NY, T, NW, NV>& sys, const Matrix<NW, NW, T>& Q, const Matrix<NV, NV, T>& R) {
    if (!finite_model(sys)) {
        return DesignStatus::non_finite_model;
    }
    const auto finite = [](T v) { return damp::isfinite(v); };
    return (mat::all_of(Q, finite) && mat::all_of(R, finite)) ? DesignStatus::ok : DesignStatus::bad_weights;
}

/**
 * @brief The steady-state predicted covariance of the filter with the predictor gain @p L, on factors
 *        (factored_sum()). Empty when a noise does not factor or the filter does not settle.
 *
 * The error moves as @f$ e_{k+1} = F e_k + G w_k - L v_k @f$, with @f$ F = A - L C @f$, so
 * @f[
 *   P = \sum_{j \ge 0} F^j W W^\top (F^j)^\top, \qquad W = [\, L R^{1/2} \;\; G Q^{1/2} \,] .
 * @f]
 * At the gain of a DARE solution X this is a step of Hewer's iteration (riccati_newton_polish()) from X:
 * the error left is of second order in X's.
 *
 * @param near An approximation of P
 * @see "An iterative technique for the computation of the steady state gains for the discrete
 *      optimal regulator" (Hewer, 1971)
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>> covariance_with_gain(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const Matrix<NW, NW, T>&                 Q,
    const Matrix<NY, NY, T>&                 R_eff,
    const Matrix<NX, NY, T>&                 L,
    const Matrix<NX, NX, T>&                 near
) {
    Matrix<NW, NW, T> Lq{};
    Matrix<NY, NY, T> Lr{};
    if (!factor_covariance(Q, Lq) || !factor_covariance(R_eff, Lr)) {
        return damp::nullopt;
    }
    Matrix<NX, NY + NW, T> W{};
    mat::block<NX, NY>(W, 0, 0) = L * Lr;
    mat::block<NX, NW>(W, 0, NY) = sys.G * Lq;
    return factored_sum(Matrix<NX, NX, T>(sys.A - (L * sys.C)), W, near);
}

/**
 * @brief Gives a filter's result the predicted covariance @p P and the gains M and L that follow from it
 *
 * M = P Cᵀ S⁻¹ by the solve S Mᵀ = C P, and L = A M.
 * @return How far M moved, squared: its largest entry in standard deviations of the state per one of the
 *         innovation. Empty, with the result as it was, for a singular S.
 */
template<ObserverShape S, typename T>
[[nodiscard]] constexpr damp::optional<T> take_covariance(KalmanResult<S, T>& result, const Matrix<S.nx, S.nx, T>& P, const Matrix<S.ny, S.ny, T>& R_eff) {
    const Matrix<S.ny, S.nx, T> CP = result.sys.C * P;
    const Matrix<S.ny, S.ny, T> innovation = CP * result.sys.C.t() + R_eff;
    const auto                  Mt = mat::solve(innovation, CP);
    if (!Mt) {
        return damp::nullopt;
    }
    T moved{0};
    for (size_t i = 0; i < S.nx; ++i) {
        for (size_t j = 0; j < S.ny && P(i, i) > T{0}; ++j) {
            const T step = (*Mt)(j, i) - result.M(i, j);
            moved = damp::max(moved, step * step * innovation(j, j) / P(i, i));
        }
    }
    result.P = P;
    result.M = Mt->transpose();
    result.L = result.sys.A * result.M; // the predictor gain: x̂[k+1|k] = A x̂[k|k]
    return moved;
}

/**
 * @brief Refines a filter's P and gains on factors (covariance_with_gain()) until the gain settles
 *
 * The DARE's X is right relative to its largest entry. That can be every digit of a variance much smaller, or of a
 * combination of states known far better than each, and a gain that reads one is then far off as well. Each step here
 * is one of Hewer's iteration: from close by, the error left is about the square of the gain's move, so a move within
 * √ε is the last, and from far off a step halves the error. Rounding can keep a gain moving by a little more, which
 * ends it too. One step is enough for nearly every design.
 *
 * @return ok, singular for an S that is, or not_converged where a step gives no covariance or the gain does not settle
 */
template<ObserverShape S, typename T>
constexpr DesignStatus settle_covariance(KalmanResult<S, T>& result, const Matrix<S.ny, S.ny, T>& R_eff) {
    constexpr int kSteps = 16;
    constexpr T   kRounding = static_cast<T>(0.01); // a tenth of a standard deviation, squared
    T             last = damp::numeric_limits<T>::max();
    for (int k = 0; k < kSteps; ++k) {
        const auto P = covariance_with_gain(result.sys, result.Q, R_eff, result.L, result.P);
        if (!P || !factorable_covariance(*P)) {
            return DesignStatus::not_converged;
        }
        const auto moved = take_covariance(result, *P, R_eff);
        if (!moved) {
            return DesignStatus::singular;
        }
        if (*moved <= eps<T>() || *moved >= last) {
            return (*moved <= kRounding) ? DesignStatus::ok : DesignStatus::not_converged;
        }
        last = *moved;
    }
    return DesignStatus::not_converged;
}

/** @brief The filter DARE on a discrete model: the plain steady-state Kalman design (see kalman). */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr KalmanResult<ObserverShape{.nx = NX, .nu = NU, .ny = NY, .nw = NW, .nv = NV}, T> kalman_plain(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const KalmanNoise<NW, NV, T>&            noise
) {
    const auto&                                                                      Q = noise.Q;
    const auto&                                                                      R = noise.R;
    KalmanResult<ObserverShape{.nx = NX, .nu = NU, .ny = NY, .nw = NW, .nv = NV}, T> result{sys, Q, R};

    // Filter DARE is discrete-time only (same gate as design::mhe).
    // Continuous plants would produce a wrong gain with success=true if we proceeded.
    if (!damp::finite_positive(sys.Ts)) {
        return set_status(result, DesignStatus::invalid_sample_time);
    }
    // The DARE never reads B or D, so a non-finite one would ship in result.sys with success.
    if (const DesignStatus st = filter_model_status(sys, Q, R); st != DesignStatus::ok) {
        return set_status(result, st);
    }

    // Compute effective noise covariances accounting for G and H. The result
    // dimensions (NX×NX and NY×NY) follow from the matrix ops, so let them deduce.
    const auto Q_eff = sys.G * Q * sys.G.t();
    const auto R_eff = sys.H * R * sys.H.t();

    // Solve filter DARE: P = A*P*A' + Q_eff - A*P*C'*(C*P*C' + R_eff)^{-1}*C*P*A'
    // No deadbeat shortcut on a small absolute R: a precise sensor is not a
    // perfect measurement, and M = C⁻¹ would ship with success == true.
    // The DARE handles R ≥ 0 (by QZ when R is singular).
    const auto sol = solve_dare(
        Matrix<NX, NX, T>(sys.A.transpose()), Matrix<NX, NY, T>(sys.C.transpose()), Matrix<NX, NX, T>(Q_eff), Matrix<NY, NY, T>(R_eff), Matrix<NX, NY, T>{}, DareMethod::Auto
    );
    if (sol.status != DesignStatus::ok) {
        return set_status(result, dual_status(sol.status));
    }
    // Without the DARE's round-off asymmetry: S = CPCᵀ + R must stay SPD.
    if (!take_covariance(result, Matrix<NX, NX, T>(static_cast<T>(0.5) * (sol.X + sol.X.transpose())), Matrix<NY, NY, T>(R_eff))) {
        return set_status(result, DesignStatus::singular); // singular innovation covariance S
    }

    // The recursive KalmanFilter runs on factors of P, Q, and R, so each has to be a covariance. The DARE takes
    // a Q and an R that are one to rounding relative to their largest entry, which can be all of a smaller one.
    if (!factorable_covariance(Q) || !factorable_covariance(R) || !factorable_covariance(R_eff)) {
        return set_status(result, DesignStatus::bad_weights);
    }
    if (const DesignStatus st = settle_covariance(result, Matrix<NY, NY, T>(R_eff)); st != DesignStatus::ok) {
        return set_status(result, st);
    }
    // S must factor as L Lᵀ with W = L⁻¹ finite: every runtime of the design whitens its readings with W, for
    // nis() and a gate, and one S that a solve takes by LU but that does not factor would leave none to use.
    if (!innovation_whitener(sys.C, result.P, sys.H, R)) {
        return set_status(result, DesignStatus::singular);
    }
    // Not sol.e, eig(A − L C): the same poles, but a late reading's delay states put several at 0, which
    // eig((I − M C) A) gives to roundoff and that form only to its square root (5·10⁻⁴ in float).
    result.e = filter_error_poles(sys, result.M);
    return set_status(result, DesignStatus::ok);
}

/** @brief A plant's states c, then its readings y = R c as states of their own (readings_as_states). */
template<size_t NC, size_t NG, size_t NY, typename T>
struct ReadingsAsStates {
    Matrix<NC + NY, NC + NY, T> A{};    ///< The motion of [c; y]
    Matrix<NC + NY, NG, T>      G{};    ///< Where the noise enters it
    damp::array<int, NY>        unit{}; ///< Reading i is held as y_i/2^unit[i]
};

/**
 * @brief The plant ċ = @p A c + @p G w with its readings y = @p R c as states of their own, whose noise over a
 *        time holds the covariance of the readings, and of each with c, as entries
 *
 * @f[
 *   \dot y_i = (R_i A - \lambda_i R_i)\, c + \lambda_i y_i + R_i G w .
 * @f]
 * R Q Rᵀ is a sum over the states. With states in units far apart, and a reading that the noise moves little,
 * its terms cancel, in float to no digit, and the noise of a late reading was then no covariance (#778).
 * R A and R G cancel too, but once, before anything is squared.
 *
 * λ_i is 0 but for a reading that is nearly a mode of the plant, R_i A ≈ λ R_i, the angle between the two taken
 * on the states' standard deviations over the period, from @p Q. R A c then cancels on every state again, and
 * what is left of it with λ y_i apart does not.
 *
 * Each reading is in a unit, a power of two, that keeps ‖R A‖ within ‖A‖: the integral's steps are as many as the plant's.
 */
template<size_t NC, size_t NG, size_t NY, typename T>
[[nodiscard]] constexpr ReadingsAsStates<NC, NG, NY, T> readings_as_states(
    const Matrix<NC, NC, T>& A,
    const Matrix<NC, NG, T>& G,
    const Matrix<NY, NC, T>& R,
    const Matrix<NC, NC, T>& Q
) {
    constexpr T                     kAlong = static_cast<T>(0.99); // cos² of the angle past which a reading is a mode
    ReadingsAsStates<NC, NG, NY, T> out{};
    mat::block<NC, NC>(out.A, 0, 0) = A;
    mat::block<NC, NG>(out.G, 0, 0) = G;
    const Matrix<NY, NC, T> RA = R * A;
    const Matrix<NY, NG, T> RG = R * G;
    const int               reach = mat::detail::binary_exponent(mat::infinity_norm(A));
    for (size_t i = 0; i < NY; ++i) {
        T along{0};
        T own{0};
        T flow{0};
        for (size_t c = 0; c < NC; ++c) {
            along += RA(i, c) * R(i, c) * Q(c, c);
            own += R(i, c) * R(i, c) * Q(c, c);
            flow += RA(i, c) * RA(i, c) * Q(c, c);
        }
        const T lambda = (own > T{0} && along * along > kAlong * flow * own) ? (along / own) : T{0};
        T       size{0};
        for (size_t c = 0; c < NC; ++c) {
            size += damp::abs(RA(i, c) - (lambda * R(i, c)));
        }
        out.unit[i] = damp::max(mat::detail::binary_exponent(size) - reach + 1, 0);
        for (size_t c = 0; c < NC; ++c) {
            out.A(NC + i, c) = mat::detail::scale_by_pow2(RA(i, c) - (lambda * R(i, c)), -out.unit[i]);
        }
        for (size_t c = 0; c < NG; ++c) {
            out.G(NC + i, c) = mat::detail::scale_by_pow2(RG(i, c), -out.unit[i]);
        }
        out.A(NC + i, NC + i) = lambda;
    }
    return out;
}

/**
 * @brief The process noise over one period on the model of a filter whose readings arrive late:
 *        on the continuous states c (the plant's, and d's with a disturbance) at the period's end,
 *        and on each late reading as its first delay state loads it (Van Loan)
 *
 * A late reading's first delay state loads R_i·c(s_i), s_i = Ts − τ_i into the period for a
 * fraction τ_i of a sample (0 for whole samples: c(k) itself, no new noise). With
 * n(t) = ∫₀ᵗ e^{A(t−η)} G w(η) dη and Q(t) its covariance, cov(n(Ts)) = Q(Ts),
 * cov(n(Ts), R_i n(s_i)) = e^{A(Ts−s_i)} Q(s_i) R_iᵀ and cov(R_i n(s_i), R_j n(s_j)) =
 * R_i e^{A(s_i−m)} Q(m) e^{Aᵀ(s_j−m)} R_jᵀ, m = min(s_i, s_j). The input's delay states and the
 * older readings take none. @p row maps each state of c to the model's, @p first the first
 * reading's delay state. In double where noise_per_step() is, so that the blocks agree.
 *
 * R_i Q(m) R_jᵀ is not formed as that product: the blocks are those of the noise on the plant with the
 * readings as states (readings_as_states).
 * @return nullopt on a non-finite entry or result
 */
template<size_t NQ, size_t NC, size_t NG, size_t NY, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NQ, NQ, T>> late_reading_noise(
    const Matrix<NC, NC, T>&              A,
    const Matrix<NC, NG, T>&              G,
    const Matrix<NG, NG, T>&              Qc,
    const Matrix<NY, NC, T>&              R,
    const damp::array<DelaySplit<T>, NY>& outputs,
    T                                     Ts,
    const damp::array<size_t, NC>&        row,
    size_t                                first
) {
    if constexpr (damp::is_same_v<T, float>) {
        if (mat::infinity_norm(A) * Ts > kFloatIntegralReach) {
            damp::array<DelaySplit<double>, NY> late{};
            for (size_t i = 0; i < NY; ++i) {
                late[i] = {.whole = outputs[i].whole, .fraction = static_cast<double>(outputs[i].fraction)};
            }
            const auto wide = late_reading_noise<NQ>(damp::as<double>(A), damp::as<double>(G), damp::as<double>(Qc), damp::as<double>(R), late, static_cast<double>(Ts), row, first);
            return wide ? rounded_to_float(*wide) : damp::nullopt;
        }
    }
    const auto Q_T = noise_per_step(A, G, Qc, Ts);
    if (!Q_T) {
        return damp::nullopt;
    }
    Matrix<NQ, NQ, T> Q{};
    for (size_t a = 0; a < NC; ++a) {
        for (size_t b = 0; b < NC; ++b) {
            Q(row[a], row[b]) = (*Q_T)(a, b);
        }
    }
    constexpr size_t NA = NC + NY;
    const auto       plant = readings_as_states(A, G, R, *Q_T);
    const auto       motion = [&plant](T over) { // e^{A·over} from its series, whose entries keep their digits in units far apart
        const auto m = van_loan(Matrix<NA, NA, T>(plant.A.t()), Matrix<NA, NA, T>{}, over);
        return m ? damp::optional<Matrix<NA, NA, T>>(m->Phi.t()) : damp::nullopt;
    };
    //! When each reading was taken, the noise up to then, and its covariance with the period's: worked
    //! out once for the readings that share a delay
    damp::array<T, NY>                 s{};
    damp::array<Matrix<NA, NA, T>, NY> Qs{};
    damp::array<Matrix<NA, NA, T>, NY> EQ{};
    for (size_t i = 0; i < NY; ++i) {
        s[i] = (outputs[i].fraction > T{0}) ? Ts - outputs[i].fraction : T{0};
        if (!(s[i] > T{0})) {
            continue; // whole samples: the reading loads c(k), which holds no new noise
        }
        size_t same = 0;
        while (same < i && s[same] != s[i]) {
            ++same;
        }
        if (same < i) {
            Qs[i] = Qs[same];
            EQ[i] = EQ[same];
            continue;
        }
        const auto held = noise_per_step(plant.A, plant.G, Qc, s[i]);
        const auto E = motion(Ts - s[i]);
        if (!held || !E) {
            return damp::nullopt;
        }
        Qs[i] = *held;
        EQ[i] = *E * *held;
    }
    for (size_t i = 0; i < NY; ++i) {
        if (!(s[i] > T{0})) {
            continue;
        }
        for (size_t a = 0; a < NC; ++a) {
            const T v = mat::detail::scale_by_pow2(EQ[i](a, NC + i), plant.unit[i]);
            Q(row[a], first + i) = v;
            Q(first + i, row[a]) = v;
        }
        for (size_t j = 0; j < NY; ++j) {
            if (!(s[j] > T{0})) {
                continue;
            }
            Matrix<NA, NA, T> M = (s[j] < s[i]) ? Qs[j] : Qs[i]; // Q(m), m the earlier of the two
            if (s[i] != s[j]) {                                  // the later one moved on from m
                const auto E = motion(damp::abs(s[i] - s[j]));
                if (!E) {
                    return damp::nullopt;
                }
                M = (s[i] > s[j]) ? Matrix<NA, NA, T>(*E * M) : Matrix<NA, NA, T>(M * E->t());
            }
            Q(first + i, first + j) = mat::detail::scale_by_pow2(M(NC + i, NC + j), plant.unit[i] + plant.unit[j]);
        }
    }
    return Q;
}

/**
 * @brief The discrete model a filter design is on and its noise, as sampled_filter_model() builds
 *        them from a continuous plant: what kalman_plain() designs the filter on, and design::mhe
 *        its window.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
struct FilterModel {
    StateSpace<NX, NU, NY, T, NW, NV> sys{};                    ///< The discrete model: the plant, then its delay states
    KalmanNoise<NW, NV, T>            noise{.Q = {}, .R = {}};  ///< Its noise: per step on the inputs of G, per reading on those of H
    DesignStatus                      status{DesignStatus::ok}; ///< ok, or why the plant, Ts, the delay, or the noise was refused
};

/**
 * @brief The model and the noise of the sampled-data Kalman design on a continuous plant (see
 *        kalman(sys, Ts, noise)): discretize(sys, Ts) or, with @p delay, discretize(sys, Ts,
 *        delay), its delay states after the plant's, and the noise over one period on it.
 *
 * - No delay: the plant's ZOH model and Q_d over the period (noise_per_step), G = I.
 * - An InputDelay: the process noise acts on the plant, not through the delay: Q_d is the plant's,
 *   the delay states take none, and G = [I; 0]. The delay states hold the inputs applied, which
 *   predict shifts in, so their covariance is zero and the readings do not move them.
 * - A late reading (PlantDelays with an OutputDelay), and its input too: the process noise acts
 *   over the period on the plant's state, and on each late reading up to when it was taken
 *   (late_reading_noise); the input's delay states and the older readings take none. The
 *   measurement noise is the reading's as it arrives.
 *
 * @p model is that model when the caller has sampled it already (sampled_model(sys, Ts,
 * Domain::sampled, delay), as a law's design has for its own), else null: it is sampled here.
 *
 * @return The model and its noise; status invalid_sample_time for a discrete plant or a Ts that
 *         is not finite and positive, sampled_model()'s or discretize's refusal of the plant or
 *         the delay, bad_weights for a noise entry that is not finite
 */
template<StateSpaceModel Sys, typename Delay = NoDelay>
[[nodiscard]] constexpr auto sampled_filter_model(
    const Sys&                                                                             sys,
    typename Sys::scalar                                                                   Ts,
    const KalmanNoise<Sys::process_noises, Sys::measurement_noises, typename Sys::scalar>& noise,
    const Delay&                                                                           delay = Delay{},
    const sampled_model_t<Sys, Delay>*                                                     model = nullptr
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    constexpr size_t NXE = NX + delay_states<Delay, NU, NY>;
    constexpr bool   kLate = output_delay_states<Delay> > 0;
    using Model = FilterModel<NXE, NU, NY, T, kLate ? NXE : NX, Sys::measurement_noises>;
    const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, Domain::sampled, delay);
    if (m.status != DesignStatus::ok) {
        return Model{.status = m.status};
    }
    Model out{.sys = {.A = m.law.A, .B = m.law.B, .C = m.law.C, .D = m.law.D, .H = sys.H, .Ts = Ts}, .noise = {.Q = {}, .R = noise.R}};
    if constexpr (!kLate) {
        const auto Qd = noise_per_step(sys.A, sys.G, noise.Q, Ts);
        if (!Qd) {
            return Model{.status = DesignStatus::bad_weights}; // a non-finite noise entry
        }
        out.sys.G = Matrix<NXE, NX, T>{};
        mat::block<NX, NX>(out.sys.G, 0, 0) = Matrix<NX, NX, T>::identity();
        out.noise.Q = *Qd;
    } else {
        const auto outputs = channel_delay_splits<NY>(delay.output.seconds, Ts, output_delay_states<Delay>);
        if (!outputs) {
            return Model{.status = DesignStatus::invalid_parameter};
        }
        damp::array<size_t, NX> row{};
        for (size_t i = 0; i < NX; ++i) {
            row[i] = i;
        }
        const auto Q = late_reading_noise<NXE>(sys.A, sys.G, noise.Q, sys.C, *outputs, Ts, row, NX + (input_delay_states<Delay> * NU));
        if (!Q) {
            return Model{.status = DesignStatus::bad_weights}; // a non-finite noise entry
        }
        out.sys.G = Matrix<NXE, NXE, T>::identity();
        out.noise.Q = *Q;
    }
    return out;
}

/**
 * @brief The sampled-data Kalman design on a continuous plant (see kalman(sys, Ts, noise)): the
 *        filter DARE on sampled_filter_model()'s model and noise, discretize(sys, Ts) or, with
 *        @p delay, discretize(sys, Ts, delay), so the filter carries the delay states. @p model
 *        is that model when the caller has sampled it already, else null.
 */
template<StateSpaceModel Sys, typename Delay = NoDelay>
[[nodiscard]] constexpr auto kalman_sampled(
    const Sys&                                                                             sys,
    typename Sys::scalar                                                                   Ts,
    const KalmanNoise<Sys::process_noises, Sys::measurement_noises, typename Sys::scalar>& noise,
    const Delay&                                                                           delay = Delay{},
    const sampled_model_t<Sys, Delay>*                                                     model = nullptr
) {
    const auto m = sampled_filter_model(sys, Ts, noise, delay, model);
    using Result = decltype(kalman_plain(m.sys, m.noise));
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    return kalman_plain(m.sys, m.noise);
}

/** @brief The filter's shape @p s with @p nd disturbance states, last among its states. */
[[nodiscard]] constexpr ObserverShape with_disturbance(ObserverShape s, size_t nd) {
    s.nd = nd;
    return s;
}

/** @brief The filter's shape @p s with @p nm measured inputs after its own. */
[[nodiscard]] constexpr ObserverShape with_inputs(ObserverShape s, size_t nm) {
    s.nu += nm;
    return s;
}

/** @brief A plain design result as the result of a design with options: its ND. */
template<size_t ND, ObserverShape S, typename T>
[[nodiscard]] constexpr auto with_disturbance_states(const KalmanResult<S, T>& result) {
    return KalmanResult<with_disturbance(S, ND), T>{result.sys, result.Q, result.R, result.L, result.M, result.P, result.e, result.success, result.status};
}

/** @brief A filter design with the channel @p Bm of NM > 0 measured inputs after u (with_measured_inputs): B and D widened, the gain kept. */
template<size_t NXE, size_t NM, ObserverShape S, typename T, typename Spec>
constexpr auto widened(const ObserverResult<S, T, Spec>& result, const damp::optional<Matrix<NXE, NM, T>>& Bm) {
    constexpr size_t                            NX = S.nx;
    constexpr size_t                            NU = S.nu;
    constexpr size_t                            NY = S.ny;
    constexpr size_t                            NW = S.nw;
    constexpr size_t                            NV = S.nv;
    ObserverResult<with_inputs(S, NM), T, Spec> out{
        .Q = result.Q,
        .R = result.R,
        .L = result.L,
        .M = result.M,
        .P = result.P,
        .e = result.e,
        .success = result.success,
        .status = result.status
    };
    out.sys = StateSpace<NX, NU + NM, NY, T, NW, NV>{.A = result.sys.A, .C = result.sys.C, .G = result.sys.G, .H = result.sys.H, .Ts = result.sys.Ts};
    mat::block<NX, NU>(out.sys.B, 0, 0) = result.sys.B;
    mat::block<NY, NU>(out.sys.D, 0, 0) = result.sys.D;
    if (Bm) {
        mat::block<NXE, NM>(out.sys.B, 0, NU) = *Bm;
    } else if (out.success) {
        out = refused<decltype(out)>(DesignStatus::non_finite_model); // a non-finite B_d
    }
    return out;
}

/**
 * @brief A filter design that takes a measured disturbance as NM known inputs after u: its model's
 *        B is [B, B_m] and D is [D, 0], B_m the disturbance's channel @p Bm on the model before
 *        the estimated disturbance (measured_channel; zero on d's rows, which do not move).
 *
 * The filter DARE reads neither B nor D, so M, L, and P are the design's without it: d is not
 * noise. A channel that is not finite (nullopt) refuses the design with DesignStatus::non_finite_model.
 * With none (NM = 0) the design is returned as it is.
 */
template<size_t NXE, size_t NM, ObserverShape S, typename T, typename Spec>
constexpr auto with_measured_inputs(const ObserverResult<S, T, Spec>& result, const damp::optional<Matrix<NXE, NM, T>>& Bm) {
    static_assert(NXE == S.nxe(), "The measured channel is on the filter's model before its disturbance states.");
    if constexpr (NM == 0) {
        static_cast<void>(Bm);
        return result;
    } else {
        return widened(result, Bm);
    }
}

/**
 * @brief A filter design about the plant's operating point @p point, which filter_point places on
 *        its model before the disturbance (@p NID input delay states per input): the same design,
 *        carrying it, its type naming the plant the point is of
 */
template<size_t NID, ObserverShape S, typename T, typename Spec, size_t NXP, size_t NUP>
constexpr auto with_operating_point(
    const ObserverResult<S, T, Spec>&        result,
    const OperatingPoint<NXP, NUP, S.ny, T>& point
) {
    ObserverResult<observer_shape_about(S, PointPlant{.states = NXP, .inputs = NUP, .input_delays = NID}), T, Spec> out{
        .sys = result.sys,
        .L = result.L,
        .M = result.M,
        .e = result.e,
        .success = result.success,
        .status = result.status,
        .operating_point = filter_point<S.nxe(), S.nu, NID>(point),
    };
    if constexpr (ObserverResult<S, T, Spec>::kKalman) {
        out.Q = result.Q;
        out.R = result.R;
        out.P = result.P;
    }
    return out;
}

/**
 * @brief The model and the noise of the Kalman design on [x; d]: the filter's model (the plant, its
 *        delay states when @p delay has any, then the ND disturbance states of @p spec), in the
 *        plant's own time domain (@p D plant) or sampled at @p Ts, and the process noise on it, d's
 *        random walk (the disturbance model's @c walk) with it: what kalman_design() designs the
 *        filter on, and design::mhe its window, as sampled_filter_model() is without a disturbance.
 *
 * On a discrete plant the process noise enters through G and d's walk through I on d (G on
 * [x; d] is [G 0; 0 I], the noise blkdiag(Q, Q_d)). On a continuous one it is one period of
 * ẋ = Ax + B_d d + Gw, ḋ = w_d (Van Loan, cross terms included), on a late reading what the plant
 * and d moved up to when it was taken (late_reading_noise), so G on the model is I. The model is
 * augmented_filter_model()'s, the one the placed and given filters estimate on; this adds its noise.
 * @p model is the model of @p sys with @p delay when the caller has sampled it already, else null,
 * and @p channels the disturbance's channels on it when the caller has worked them out, else null.
 *
 * @return The model and its noise; status sampled_model()'s refusal of the plant, Ts, or the delay,
 *         non_finite_model for an entry of the model that is not finite (the disturbance's channels
 *         included), bad_weights for a noise entry that is not, not_detectable when the augment is not
 *         (augment_detectable), bad_weights for a walk of d that is not positive definite (a d
 *         that never moves, whose mode the filter DARE cannot stabilize; an MHE's window, which
 *         regularizes its noise, would hold d̂ fixed), invalid_parameter for a late reading's delay
 *         it cannot split
 */
template<Domain D, StateSpaceModel Sys, typename Spec, typename Delay = NoDelay>
[[nodiscard]] constexpr auto disturbance_filter_model(
    const Sys&                                                                             sys,
    typename Sys::scalar                                                                   Ts,
    const KalmanNoise<Sys::process_noises, Sys::measurement_noises, typename Sys::scalar>& noise,
    const Spec&                                                                            spec,
    const Delay&                                                                           delay = Delay{},
    const sampled_model_t<Sys, Delay>*                                                     model = nullptr,
    const channels_t<Spec, Delay, Sys>*                                                    channels = nullptr
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    constexpr size_t NW = Sys::process_noises;
    using T = Sys::scalar;
    constexpr size_t ND = disturbance_states<Spec, NU, NY, NW>;
    static_assert(ND <= NY, "Estimating ND disturbances needs at least ND independent readings (ND <= NY).");
    const Matrix<ND, ND, T>& walk = spec.walk; // check_disturbance: ND x ND in T
    constexpr size_t         NXE = NX + delay_states<Delay, NU, NY>;
    constexpr size_t         NXK = NXE + ND;
    constexpr size_t         NWK = (D == Domain::plant) ? (NW + ND) : NXK;
    using Model = FilterModel<NXK, NU, NY, T, NWK, Sys::measurement_noises>;
    const auto am = augmented_filter_model<D>(sys, Ts, spec, delay, model, channels); // d on a late reading as it was when taken
    if (am.status != DesignStatus::ok) {
        return Model{.status = am.status}; // the plant, Ts, or the delay; a CustomDisturbance's B_d or C_d not finite: before the detectability test reads it
    }
    if (const DesignStatus st = filter_model_status(sys, noise.Q, noise.R); st != DesignStatus::ok) {
        return Model{.status = st}; // before the detectability test reads C
    }
    const auto& ch = am.channels;
    if (!augment_detectable(am.plant.A, am.plant.C, ch.Bd, ch.Cd)) {
        return Model{.status = DesignStatus::not_detectable};
    }
    if (!mat::all_of(walk, [](T v) { return damp::isfinite(v); }) || !mat::cholesky(walk)) {
        return Model{.status = DesignStatus::bad_weights}; // a d with no walk: its mode on the unit circle unexcited, which no filter learns
    }
    Matrix<NWK, NWK, T> Q{}; // on am.law's G: the plant's and I on d, or I on every state sampled
    if constexpr (D == Domain::plant) {
        //! The process noise through G, the disturbance's random walk on d
        mat::block<NW, NW>(Q, 0, 0) = noise.Q;
        mat::block<ND, ND>(Q, NW, NW) = walk;
    } else {
        //! One period of ẋ = Ax + B_d d + Gw, ḋ = w_d (Van Loan): the walk of d moves x within
        //! the period.
        constexpr size_t            NA = NX + ND;
        Matrix<NA, NA, T>           Ac{};
        Matrix<NA, NW + ND, T>      Gc{};
        Matrix<NW + ND, NW + ND, T> Qc{};
        mat::block<NX, NX>(Ac, 0, 0) = sys.A;
        mat::block<NX, ND>(Ac, 0, NX) = ch.Bd_c;
        mat::block<NX, NW>(Gc, 0, 0) = sys.G;
        mat::block<ND, ND>(Gc, NX, NW) = Matrix<ND, ND, T>::identity();
        mat::block<NW, NW>(Qc, 0, 0) = noise.Q;
        mat::block<ND, ND>(Qc, NW, NW) = walk;
        if constexpr (output_delay_states<Delay> == 0) {
            const auto Qd = noise_per_step(Ac, Gc, Qc, Ts);
            if (!Qd) {
                return Model{.status = DesignStatus::bad_weights}; // a non-finite noise entry: the model and the channels were checked
            }
            for (size_t i = 0; i < NA; ++i) {
                for (size_t j = 0; j < NA; ++j) {
                    Q((i < NX) ? i : (i - NX + NXE), (j < NX) ? j : (j - NX + NXE)) = (*Qd)(i, j);
                }
            }
        } else {
            //! A late reading also holds the noise up to when it was taken: [x; d] from it, the
            //! readings on x, and on d through C_d (none where an InputDisturbance rides a delayed u).
            const auto outputs = channel_delay_splits<NY>(delay.output.seconds, Ts, output_delay_states<Delay>);
            if (!outputs) {
                return Model{.status = DesignStatus::invalid_parameter};
            }
            Matrix<NY, NA, T> R{};
            mat::block<NY, NX>(R, 0, 0) = sys.C;
            mat::block<NY, ND>(R, 0, NX) = ch.Cd_c;
            damp::array<size_t, NA> row{};
            for (size_t i = 0; i < NA; ++i) {
                row[i] = (i < NX) ? i : (i - NX + NXE);
            }
            const auto Ql = late_reading_noise<NXK>(Ac, Gc, Qc, R, *outputs, Ts, row, NX + (input_delay_states<Delay> * NU));
            if (!Ql) {
                return Model{.status = DesignStatus::bad_weights}; // as without a late reading
            }
            Q = *Ql;
        }
    }
    return Model{.sys = am.law, .noise = {.Q = Q, .R = noise.R}};
}

/**
 * @brief The Kalman design, plain or on [x; d]: the filter's model (the plant, its input delay states
 *        when @p delay is an InputDelay, then the disturbance of @p spec, with its walk), in the
 *        plant's own time domain (@p D plant) or sampled at @p Ts. @p model is the model of @p sys
 *        with @p delay when the caller has sampled it already (sampled_model(sys, Ts, D, delay)),
 *        else null, and @p channels the disturbance's channels on it when the caller has worked
 *        them out (model_channels), else null.
 */
template<Domain D, StateSpaceModel Sys, typename Spec, typename Delay = NoDelay>
[[nodiscard]] constexpr auto kalman_design(
    const Sys&                                                                             sys,
    typename Sys::scalar                                                                   Ts,
    const KalmanNoise<Sys::process_noises, Sys::measurement_noises, typename Sys::scalar>& noise,
    const Spec&                                                                            spec,
    const Delay&                                                                           delay = Delay{},
    const sampled_model_t<Sys, Delay>*                                                     model = nullptr,
    const channels_t<Spec, Delay, Sys>*                                                    channels = nullptr
) {
    constexpr size_t ND = disturbance_states<Spec, Sys::inputs, Sys::outputs, Sys::process_noises>;
    if constexpr (ND == 0) {
        static_cast<void>(spec);
        static_cast<void>(channels); // no disturbance model: no channels
        if constexpr (D == Domain::plant) {
            static_cast<void>(Ts);
            static_cast<void>(model);
            return kalman_plain(sys, noise);
        } else {
            return kalman_sampled(sys, Ts, noise, delay, model);
        }
    } else {
        const auto m = disturbance_filter_model<D>(sys, Ts, noise, spec, delay, model, channels);
        using Result = decltype(with_disturbance_states<ND>(kalman_plain(m.sys, m.noise)));
        if (m.status != DesignStatus::ok) {
            return refused<Result>(m.status);
        }
        return with_disturbance_states<ND>(kalman_plain(m.sys, m.noise));
    }
}

/**
 * @brief The options design::observer takes after its gain spec: a disturbance model, a
 *        MeasuredDisturbance, an InputDelay, an OutputDelay, an OperatingPoint, a
 *        DisturbanceLimits, an InitialEstimate, and an InitialCovariance (with a KalmanNoise: with_start
 *        refuses it on a gain placed or given). A gain spec among them is refused with check_filter_options' own message.
 */
using observer_options = option_set<
    kind::InputDelay, kind::OutputDelay, kind::Disturbance, kind::MeasuredDisturbance, kind::OperatingPoint, needs<kind::DisturbanceLimits, kind::Disturbance>,
    kind::InitialEstimate, kind::InitialCovariance>;

/**
 * @brief A filter design @p res with the box of the DisturbanceLimits among @p opts on its ND
 *        disturbance states (disturbance_limits_of: one of another count does not compile), refused
 *        with invalid_parameter for a box that is not one
 */
template<typename... Opts, ObserverShape S, typename T, typename Spec>
constexpr ObserverResult<S, T, Spec> with_disturbance_limits(ObserverResult<S, T, Spec> res, const Opts&... opts) {
    const Bounds<S.nd, T> box = disturbance_limits_of<S.nd, T>(option<kind::DisturbanceLimits>(Unset{}, opts...));
    if (res.success && !box.valid()) {
        return refused<ObserverResult<S, T, Spec>>(DesignStatus::invalid_parameter);
    }
    res.limits.disturbance = box;
    return res;
}

/**
 * @brief A filter design @p result that starts where the InitialEstimate and the InitialCovariance among
 *        @p opts say: the result holds x̂₀ less its operating point's x (x0) and P₀ (P0), its type naming
 *        which it holds (detail::FilterStart, an enum); @p result itself with neither.
 *
 * The InitialEstimate has one entry per state of the model before d, as `reset(x0)` takes them, or one
 * per state, d̂₀ last; any other count does not compile. Its offset from the point is formed here, once,
 * at design time. The InitialCovariance is NX × NX, and only a Kalman design takes it. Refused with
 * invalid_parameter for an x̂₀ entry that is not finite, or a P₀ that is not positive semidefinite and
 * finite (the refusal of KalmanFilter::reset(x0, P0)).
 */
template<typename... Opts, ObserverShape S, typename T, typename Spec>
[[nodiscard]] constexpr auto with_start(const ObserverResult<S, T, Spec>& result, const Opts&... opts) {
    using Estimate = option_t<kind::InitialEstimate, Unset, Opts...>;
    using Covariance = option_t<kind::InitialCovariance, Unset, Opts...>;
    constexpr bool   kEstimate = !is_unset<Estimate>;
    constexpr bool   kCovariance = !is_unset<Covariance>;
    constexpr size_t NX = S.nx;
    constexpr size_t NXE = S.nxe();
    constexpr bool   kCount = [] {
        if constexpr (kEstimate) {
            return Estimate::parameters == NXE || Estimate::parameters == NX;
        } else {
            return true;
        }
    }();
    static_assert(
        kCount,
        "InitialEstimate gives the filter's start as reset(x0) takes it: one entry per state of the model "
        "(the plant's, then an InputDelay's delay states and an OutputDelay's late readings), "
        "absolute as state_estimate() reports it, then optionally one per disturbance state, d0 (left out: 0)."
    );
    constexpr bool kKalmanStart = !kCovariance || damp::is_same_v<Spec, kind::KalmanNoise>;
    static_assert(
        kKalmanStart,
        "InitialCovariance is the P0 the recursive KalmanFilter starts from, which propagates the noise: a gain placed or given has none. Design the filter with a KalmanNoise."
    );
    constexpr bool kSized = [] {
        if constexpr (kCovariance) {
            return Covariance::states == NX;
        } else {
            return true;
        }
    }();
    static_assert(
        kSized,
        "InitialCovariance's P0 is NX x NX on the filter's model: the plant's states, an InputDelay's delay states, an OutputDelay's late readings, "
        "then the disturbance states."
    );
    using Out = ObserverResult<S, T, Spec, part_if(kEstimate, FilterStart::estimate) | part_if(kCovariance && kKalmanStart, FilterStart::covariance)>;
    if constexpr (!kEstimate && !kCovariance) {
        return result;
    } else if constexpr (!kCount || !kKalmanStart || !kSized) {
        (static_cast<void>(opts), ...);
        return refused<Out>(DesignStatus::invalid_parameter); // the message says why: nothing further
    } else {
        Out  out{result.sys, result.Q, result.R, result.L, result.M, result.P, result.e, result.success, result.status, result.operating_point, result.limits};
        bool fine = true;
        if constexpr (kEstimate) {
            const auto o = option<kind::InitialEstimate>(Unset{}, opts...);
            for (size_t i = 0; i < Estimate::parameters; ++i) {
                const T v = static_cast<T>(o.values[i]);
                fine = fine && damp::isfinite(v);
                out.x0(i) = v;
            }
            if constexpr (Out::kPoint) {
                for (size_t i = 0; i < NXE; ++i) {
                    out.x0(i) = formed(out.x0(i) - result.operating_point.x(i)); // x̂₀ − x_op, formed once: reset() subtracts the anchor from it
                }
            }
        }
        if constexpr (kCovariance) {
            out.P0 = damp::as<T>(option<kind::InitialCovariance>(Unset{}, opts...).P0);
            fine = fine && factorable_covariance(out.P0);
        }
        return (result.success && !fine) ? refused<Out>(DesignStatus::invalid_parameter) : out;
    }
}

/**
 * @brief A filter design @p res on @p plant's StateSpace, about the point @p plant carries or an
 *        OperatingPoint among @p opts gives (point_of): the same design carrying it on its model
 *        (with_operating_point), refused with a failed linearization's status, and with
 *        invalid_parameter for a point that is not finite. design::observer's and design::kalman's,
 *        every form.
 */
template<typename... Opts, PlantModel P, typename R>
[[nodiscard]] constexpr auto filter_about(const P& plant, const R& res, const Opts&... opts) {
    static_cast<void>(check_point<P, Opts...>());
    const auto point = point_of(plant, opts...);
    const auto out = with_start(
        with_disturbance_limits(
            [&] {
        if constexpr (has_point<decltype(point)>) {
            return with_operating_point<input_delay_states<decltype(delays_of(opts...))>>(res, point);
        } else {
            return res;
        }
    }(),
            opts...
        ),
        opts...
    );
    if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
        return refused<damp::remove_cvref_t<decltype(out)>>(model); // a linearization that failed: refused as any failed design
    }
    if (out.success && !point_finite(point)) {
        return refused<damp::remove_cvref_t<decltype(out)>>(DesignStatus::invalid_parameter);
    }
    return out;
}

/** @brief The options design::kalman takes after its noise: design::observer's, as it is design::observer with a KalmanNoise. */
using kalman_options = observer_options;

/** @brief How many filter gain specs (a KalmanNoise, ObserverPoles, an ObserverGain) are among @p Opts. */
template<typename... Opts>
inline constexpr size_t filter_specs_in = option_count<kind::KalmanNoise, Opts...> + option_count<kind::ObserverPoles, Opts...> + option_count<kind::ObserverGain, Opts...>;

/**
 * @brief The compile-time check of a filter design's trailing options: none of a kind it does not
 *        take, none twice, and no gain spec among them, which is the argument after the plant.
 * @return They pass
 */
template<typename... Opts>
consteval bool check_filter_options() {
    constexpr bool kNoSpec = filter_specs_in<Opts...> == 0;
    static_assert(
        kNoSpec,
        "A filter's gain spec is the argument after the plant (and Ts), given once and not as an option: observer(plant, [Ts,] spec, opts...), "
        "the spec KalmanNoise{.Q = ..., .R = ...}, ObserverPoles{p, ...} or ObserverGain{.M = ...}; kalman(plant, [Ts,] KalmanNoise{...}, opts...)."
    );
    if constexpr (kNoSpec) {
        observer_options::check<Opts...>();
    }
    return kNoSpec && observer_options::known<Opts...> && observer_options::unique<Opts...> && observer_options::met<Opts...>;
}

/** @brief A filter design @p kf on @p sys with the measured disturbance @p measured as known inputs after u (with_measured_inputs); itself without one (NM = 0). */
template<Domain D, ObserverShape SK, typename Spec, StateSpaceModel Sys, size_t NM, typename Delay>
[[nodiscard]] constexpr auto measured_filter(
    const ObserverResult<SK, typename Sys::scalar, Spec>&             kf,
    const Sys&                                                        sys,
    typename Sys::scalar                                              Ts,
    const MeasuredDisturbance<Sys::states, NM, typename Sys::scalar>& measured,
    const Delay&                                                      delay
) {
    return with_measured_inputs(kf, measured_channel<D>(sys, Ts, measured, delay));
}

/** @brief The disturbance states of the disturbance model among @p Opts on the plant @p Sys (0 without one). */
template<StateSpaceModel Sys, typename... Opts>
inline constexpr size_t disturbance_states_in = disturbance_states<
    option_t<kind::Disturbance, detail::Absent, Opts...>, Sys::inputs, Sys::outputs, noise_inputs<Sys::states, Sys::process_noises>>;

/** @brief The KalmanNoise @p Noise in the scalar @p T: its sizes, which the plant's are compared to. */
template<typename Noise, typename T>
using noise_in_t = decltype(damp::as<T>(damp::declval<const Noise&>()));

/**
 * @brief Whether the KalmanNoise @p Noise is sized to the plant @p Sys, for design::kalman, design::observer
 *        and design::mhe alike: a compile error otherwise.
 */
template<StateSpaceModel Sys, typename Noise>
consteval bool check_noise_size() {
    constexpr bool sized = damp::is_same_v<noise_in_t<Noise, typename Sys::scalar>, plant_noise<Sys>>;
    static_assert(
        sized,
        "The KalmanNoise is sized to the plant: .Q NX x NX (or the columns of G when the plant names them), .R NY x NY (or the columns of H). "
        "A disturbance model's random walk is its own: InputDisturbance{.walk = ...}."
    );
    return sized;
}

/** @brief The KalmanNoise among @p Opts, checked against the size the plant @p Sys needs, in the plant's scalar. */
template<StateSpaceModel Sys, typename... Opts>
[[nodiscard]] constexpr plant_noise<Sys> noise_of(const Opts&... opts) {
    using Noise = option_t<kind::KalmanNoise, plant_noise<Sys>, Opts...>;
    if constexpr (check_noise_size<Sys, Noise>()) {
        return damp::as<typename Sys::scalar>(the<kind::KalmanNoise>(opts...));
    } else {
        (static_cast<void>(opts), ...);
        return plant_noise<Sys>{.Q = {}, .R = {}}; // the message says why: nothing further
    }
}

/** @brief The kinds design::kalman's and design::mhe's noise takes: a KalmanNoise, by its type. */
using kalman_spec = spec_set<kind::KalmanNoise>;

/**
 * @brief Whether @p Noise, the argument after the plant (and Ts) of design::kalman or design::mhe,
 *        is a KalmanNoise sized to the plant: a compile error otherwise, kalman_spec's for another
 *        type or bare braces, check_noise_size's for another size.
 */
template<StateSpaceModel Sys, typename Noise>
consteval bool noise_spec_fits() {
    if constexpr (!kalman_spec::check<Noise>()) {
        return false;
    } else {
        return check_noise_size<Sys, Noise>();
    }
}

/**
 * @brief The filter design of a KalmanNoise, design::kalman's and design::observer's: the
 *        steady-state Kalman gain of @p noise with the trailing options, in the plant's own domain
 *        (@p D plant) or at @p Ts.
 */
template<Domain D, StateSpaceModel Sys, typename... Opts>
[[nodiscard]] constexpr auto kalman_with(const Sys& sys, typename Sys::scalar Ts, const plant_noise<Sys>& noise, const Opts&... opts) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    constexpr bool kModelFits = check_filter_options<Opts...>() && check_delays<D, Opts...>() && check_disturbance<Sys, Walk::read, Opts...>();
    const auto     delay = delays_of(opts...);
    const auto     measured = measured_of<NX, T>(opts...);
    using Disturbance = option_t<kind::Disturbance, detail::Absent, Opts...>;
    if constexpr (!kModelFits) {
        static_cast<void>(noise);
        static_cast<void>(delay);
        static_cast<void>(measured);
        return KalmanResult<ObserverShape{.nx = NX, .nu = NU, .ny = NY}, T>{}; // the message says why: nothing further
    } else if constexpr (DisturbanceModel<Disturbance>) {
        const auto kf = kalman_design<D>(noise_model(sys), Ts, noise, the<kind::Disturbance>(opts...), delay);
        return measured_filter<D>(kf, sys, Ts, measured, delay);
    } else {
        return measured_filter<D>(kalman_design<D>(noise_model(sys), Ts, noise, detail::Absent{}, delay), sys, Ts, measured, delay);
    }
}

/**
 * @brief design::kalman once the noise in its slot is read: a KalmanNoise sized to the plant, in
 *        its scalar, designed by kalman_with; ObserverPoles or an ObserverGain there names
 *        design::observer, and anything else, bare braces included, kalman_spec's message.
 */
template<Domain D, StateSpaceModel Sys, typename Noise, typename... Opts>
[[nodiscard]] constexpr auto kalman_spec_of(const Sys& sys, typename Sys::scalar Ts, const Noise& noise, const Opts&... opts) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    constexpr bool kObserverSpec = OptionOf<Noise, kind::ObserverPoles> || OptionOf<Noise, kind::ObserverGain>;
    static_assert(
        !kObserverSpec,
        "design::kalman is design::observer with a KalmanNoise, the steady-state Kalman gain of the noise. "
        "A gain placed at ObserverPoles or given as an ObserverGain is design::observer(plant, [Ts,] spec, opts...)."
    );
    if constexpr (kObserverSpec) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(noise);
        (static_cast<void>(opts), ...);
        return KalmanResult<ObserverShape{.nx = NX, .nu = NU, .ny = NY}, T>{}; // the message says why: nothing further
    } else if constexpr (!noise_spec_fits<Sys, Noise>()) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(noise);
        (static_cast<void>(opts), ...);
        return KalmanResult<ObserverShape{.nx = NX, .nu = NU, .ny = NY}, T>{}; // the message says why: nothing further
    } else {
        return kalman_with<D>(sys, Ts, damp::as<T>(noise), opts...);
    }
}

} // namespace detail
} // namespace design
} // namespace damp
