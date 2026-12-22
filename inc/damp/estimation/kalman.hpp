// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file kalman.hpp
 * @brief Steady-state Kalman filter design (design::kalman). Its result (ObserverResult) and the
 *        recursive KalmanFilter are in kalman_filter.hpp, which this header exports
 *
 * design::kalman, design::observer's front end for a noise spec, solves the filter DARE for the
 * steady-state covariance P∞ and gains: the innovation gain M (MATLAB®'s Mx) and the predictor
 * gain L = A M (MATLAB®'s L). For a fixed (steady-state) gain, run the design on
 * FixedGainObserver (fixed_gain_observer.hpp), the fixed-gain observer the LQ and MPC laws hold:
 * `FixedGainObserver obs{design::kalman(sys, noise)}`. KalmanFilter propagates its covariance each
 * tick, for a reading whose R or C changes at run time, or one that arrives at no fixed rate.
 * A gain placed at error poles or given is design::observer's (observer.hpp), on the same model
 * and in the same result template, ObserverResult.
 *
 * @code
 * using namespace damp;
 * constexpr double     kTs = 0.01;
 * // position read
 * constexpr StateSpace kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
 * constexpr auto       kCartD = *discretize(kCart, kTs);
 * constexpr Matrix     kQd{{1e-8, 0.0}, {0.0, 1e-6}}; // the covariance a step adds
 * constexpr double     kSigma2 = 1e-4;                // each reading's variance [m²]
 * // discrete plant: Q a per-step covariance, R each reading's variance
 * constexpr auto kRes = design::kalman(kCartD, design::KalmanNoise{.Q = kQd, .R = kSigma2});
 * // continuous plant: Q a density, integrated over the period (Van Loan), R the same per-reading variance
 * constexpr auto kResC = design::kalman(
 *     kCart, kTs, design::KalmanNoise{.Q = Matrix{{0.0, 0.0}, {0.0, 1e-4}}, .R = kSigma2});
 *
 * // a filter on [x; d]: the disturbance model carries d's random walk, the noise is unchanged, and d̂ stays within ±2
 * constexpr auto kResD = design::kalman(
 *     kCartD,
 *     design::KalmanNoise{.Q = kQd, .R = kSigma2},
 *     design::InputDisturbance{.walk = Matrix{{1e-6}}},
 *     design::DisturbanceLimits{.lower = {-2.0}, .upper = {2.0}});
 *
 * // the fixed gain M (fixed_gain_observer.hpp); a failed design does not compile
 * static constinit FixedGainObserver obs{kRes.as<float>()};
 * static constinit KalmanFilter      filt{kRes.as<float>()}; // the recursive filter, P∞ its initial P
 * static constinit Law<kResD, float> load;                   // [x; d] on the design's constants
 *
 * // Each tick, with the position read and the force applied over the last period
 * float tick(float position, float u_last) {
 *     const ColVec y{position};
 *     const ColVec u{u_last};
 *     obs.predict(u);
 *     obs.update(y, {.max_nis = 6.63F}); // a reading past 1 % of good ones is rejected: obs.last_status()
 *     filt.predict(u);
 *     filt.update(y);
 *     load.predict(u);
 *     load.update(y);
 *     return load.disturbance_estimate(); // within ±2
 * }
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/detail/config.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/stability.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/kalman_filter.hpp"   // IWYU pragma: export
#include "damp/estimation/sqrt_covariance.hpp" // innovation_whitener
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/functions.hpp"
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

/** @brief The error poles of a filter on @p sys with the innovation gain `M`: eig((I − M C) A) = eig(Aᵀ − (C A)ᵀ Mᵀ); zero when the eigenvalues do not converge. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr damp::array<damp::complex<T>, NX> filter_error_poles(const StateSpace<NX, NU, NY, T, NW, NV>& sys, const Matrix<NX, NY, T>& M) {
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
[[nodiscard]] constexpr DesignStatus filter_model_status(const StateSpace<NX, NU, NY, T, NW, NV>& sys, const Matrix<NW, NW, T>& Q, const Matrix<NV, NV, T>& R) {
    if (!finite_model(sys)) {
        return DesignStatus::non_finite_model;
    }
    const auto finite = [](T v) { return damp::isfinite(v); };
    return (mat::all_of(Q, finite) && mat::all_of(R, finite)) ? DesignStatus::ok : DesignStatus::bad_weights;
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
    // Scrub DARE round-off asymmetry before gain solve (S = CPCᵀ + R must stay SPD).
    result.P = static_cast<T>(0.5) * (sol.X + sol.X.transpose());

    // S must factor as L Lᵀ with W = L⁻¹ finite: every runtime of the design whitens its readings with W, for
    // nis() and a gate, and one S that a solve takes by LU but that does not factor would leave none to use.
    if (!innovation_whitener(sys.C, result.P, sys.H, R)) {
        return set_status(result, DesignStatus::singular);
    }
    // Innovation gain: M = PCᵀS⁻¹ → solve S Mᵀ = CP
    const Matrix<NY, NY, T> S = sys.C * result.P * sys.C.t() + R_eff;
    const auto              M_opt = mat::solve(S, Matrix<NY, NX, T>(sys.C * result.P));
    if (!M_opt) {
        return set_status(result, DesignStatus::singular); // singular innovation covariance S
    }
    result.M = M_opt.value().transpose();
    result.L = sys.A * result.M; // the predictor gain: x̂[k+1|k] = A x̂[k|k]
    // Not sol.e, eig(A − L C): the same poles, but a late reading's delay states put several at 0, which
    // eig((I − M C) A) gives to roundoff and that form only to its square root (5·10⁻⁴ in float).
    result.e = filter_error_poles(sys, result.M);
    return set_status(result, DesignStatus::ok);
}

} // namespace detail

/**
 * @brief Computes the covariance that a continuous process noise adds to a sampled model over one period.
 *
 * Converts a process-noise density on a continuous plant to the covariance per step of its sampled model,
 * by Van Loan's method. `design::kalman`, `design::observer`, and `design::mhe` do this themselves on a
 * continuous plant. Use this function to give a design on a discrete plant its Q.
 *
 * Take the model from `discretize` at the same Ts:
 *
 * @code
 * // A double integrator: x = [position, speed], noise on the acceleration
 * constexpr double     kTs = 0.01;
 * constexpr StateSpace plant{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
 * constexpr Matrix     G{{0.0}, {1.0}};
 * constexpr Matrix     Qc{{0.5}}; // the acceleration's density [(m/s²)²·s]
 * constexpr auto       kPlantD = discretize(plant, kTs);                            // optional: the model
 * constexpr auto       kQd = design::discretize_process_noise(plant.A, G, Qc, kTs); // optional: its Q per step, 2 × 2
 * static_assert(kPlantD.has_value() && kQd.has_value());
 * @endcode
 *
 * The result is a full NX × NX covariance on the states, so the discrete model has G = I.
 *
 * @par Algorithm
 * For @f$ \dot x = A x + G w @f$ with white @f$ w @f$ of intensity (power spectral density)
 * @f$ Q_c @f$, the noise a sampled model accumulates over one period has covariance
 * @f[
 *   Q_d = \int_0^{T_s} e^{A\tau} G Q_c G^\top e^{A^\top \tau}\, d\tau .
 * @f]
 * One matrix exponential gives it exactly (Van Loan, 1978):
 * @f[
 *   \exp\!\left( \begin{bmatrix} -A & G Q_c G^\top \\ 0 & A^\top \end{bmatrix} T_s \right)
 *     = \begin{bmatrix} M_{11} & M_{12} \\ 0 & M_{22} \end{bmatrix}, \quad
 *   Q_d = M_{22}^\top M_{12}.
 * @f]
 * For a short period @f$ Q_d \approx G Q_c G^\top T_s @f$; the exact form keeps the
 * correlation the dynamics build between states within a sample (a double integrator's
 * position picks up @f$ T_s^3/3 @f$ of the velocity noise). It is computed without that
 * exponential, whose product cancels on a fast stable mode: by the integral's own series over a
 * fraction of the period, then doubled up to @f$ T_s @f$.
 *
 * @note Compare with MATLAB®'s kalmd(sys, Qn, Rn, Ts), which does this step inside.
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978),
 *      IEEE TAC 23(3), https://doi.org/10.1109/TAC.1978.1101743
 * @see "Optimal State Estimation" (Simon, 2006), §8.1
 * @see design::discretize_lqr_cost, the same construction for an LQR cost integral
 *
 * @param A  State matrix of the continuous plant (NX × NX).
 * @param G  Input matrix of the process noise (NX × NW).
 * @param Qc Density of the process noise on the inputs of G, (units of w)²·s, NW × NW, positive semidefinite.
 * @param Ts Sample period [s], finite and positive.
 * @return The covariance per step (NX × NX, symmetric), or `damp::nullopt` when an entry or the result is not
 *         finite, or when `Ts` is not finite and positive.
 */
template<size_t NX, size_t NW, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>> discretize_process_noise(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NW, T>& G,
    const Matrix<NW, NW, T>& Qc,
    T                        Ts
) {
    if (!damp::finite_positive(Ts)) {
        return damp::nullopt; // a negative period integrates to a negative covariance
    }
    //! Q_d = ∫₀^Ts e^{Aτ} G Q_c Gᵀ e^{Aᵀτ} dτ: the Van Loan integral with F = Aᵀ
    const Matrix<NX, NX, T> W = G * Qc * G.t();
    return detail::van_loan_integral(Matrix<NX, NX, T>(A.t()), W, Ts);
}

namespace detail {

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
 * reading's delay state.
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
    const auto Q_T = discretize_process_noise(A, G, Qc, Ts);
    if (!Q_T) {
        return damp::nullopt;
    }
    Matrix<NQ, NQ, T> Q{};
    for (size_t a = 0; a < NC; ++a) {
        for (size_t b = 0; b < NC; ++b) {
            Q(row[a], row[b]) = (*Q_T)(a, b);
        }
    }
    //! When each reading was taken, the noise up to then, and its covariance with the period's: worked
    //! out once for the readings that share a delay
    damp::array<T, NY>                 s{};
    damp::array<Matrix<NC, NC, T>, NY> Qs{};
    damp::array<Matrix<NC, NC, T>, NY> EQ{};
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
        const auto held = discretize_process_noise(A, G, Qc, s[i]);
        const auto E = mat::expm(Matrix<NC, NC, T>(A * (Ts - s[i])));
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
            T v{0};
            for (size_t c = 0; c < NC; ++c) {
                v += EQ[i](a, c) * R(i, c);
            }
            Q(row[a], first + i) = v;
            Q(first + i, row[a]) = v;
        }
        for (size_t j = 0; j < NY; ++j) {
            if (!(s[j] > T{0})) {
                continue;
            }
            Matrix<NC, NC, T> M = (s[j] < s[i]) ? Qs[j] : Qs[i]; // Q(m), m the earlier of the two
            if (s[i] != s[j]) {                                  // the later one moved on from m
                const auto E = mat::expm(Matrix<NC, NC, T>(A * damp::abs(s[i] - s[j])));
                if (!E) {
                    return damp::nullopt;
                }
                M = (s[i] > s[j]) ? Matrix<NC, NC, T>(*E * M) : Matrix<NC, NC, T>(M * E->t());
            }
            T v{0};
            for (size_t a = 0; a < NC; ++a) {
                for (size_t b = 0; b < NC; ++b) {
                    v += R(i, a) * M(a, b) * R(j, b);
                }
            }
            Q(first + i, first + j) = v;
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
 * - No delay: the plant's ZOH model and Q_d over the period (discretize_process_noise), G = I.
 * - An InputDelay: the process noise acts on the plant, not through the delay: Q_d is the plant's,
 *   the delay states take none, and G = [I; 0]. The delay states hold the inputs applied, which
 *   predict shifts in, so their covariance is zero and the readings do not move them.
 * - A late reading (PlantDelays with an OutputDelay), and its input too: the process noise acts
 *   over the period on the plant's state, and on each late reading up to when it was taken
 *   (late_reading_noise); the input's delay states and the older readings take none. The
 *   measurement noise is the reading's as it arrives.
 *
 * With a delay, @p model is the delayed model when the caller has sampled it already
 * (sampled_model(sys, Ts, Domain::sampled, delay), as a law's design has for its own), else null:
 * it is sampled here. Without one the model is the ZOH of A and B alone, G left out of the
 * exponential, which can round otherwise than a design's sampling of sys: @p model is not read.
 *
 * @return The model and its noise; status invalid_sample_time for a discrete plant or a Ts that
 *         is not finite and positive, sampled_model()'s or discretize's refusal of the plant or
 *         the delay, bad_weights for a noise entry that is not finite
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Delay = NoDelay>
[[nodiscard]] constexpr auto sampled_filter_model(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const KalmanNoise<NW, NV, T>&                                            noise,
    const Delay&                                                             delay = Delay{},
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr
) {
    constexpr size_t NXE = NX + delay_states<Delay, NU, NY>;
    if constexpr (damp::is_same_v<Delay, NoDelay>) {
        static_cast<void>(model);
        using Model = FilterModel<NX, NU, NY, T, NX, NV>;
        if (!damp::isfinite(sys.Ts) || sys.Ts != T{0} || !damp::finite_positive(Ts)) {
            return Model{.status = DesignStatus::invalid_sample_time}; // one discretization, at a valid Ts
        }
        if (!finite_model(sys)) {
            return Model{.status = DesignStatus::non_finite_model}; // G too, which the noise's discretization reads
        }
        const auto plant_d = ::damp::discretize(StateSpace{.A = sys.A, .B = sys.B, .C = sys.C, .D = sys.D}, Ts);
        if (!plant_d) {
            return Model{.status = plant_d.status}; // an overflow
        }
        const auto Qd = discretize_process_noise(sys.A, sys.G, noise.Q, Ts);
        if (!Qd) {
            return Model{.status = DesignStatus::bad_weights}; // a non-finite noise entry
        }
        return Model{
            .sys = {.A = plant_d->A, .B = plant_d->B, .C = sys.C, .D = sys.D, .G = Matrix<NX, NX, T>::identity(), .H = sys.H, .Ts = Ts},
            .noise = {.Q = *Qd, .R = noise.R},
        };
    } else if constexpr (OptionOf<Delay, kind::InputDelay>) {
        using Model = FilterModel<NXE, NU, NY, T, NX, NV>;
        const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, Domain::sampled, delay);
        if (m.status != DesignStatus::ok) {
            return Model{.status = m.status};
        }
        const auto Qd = discretize_process_noise(sys.A, sys.G, noise.Q, Ts);
        if (!Qd) {
            return Model{.status = DesignStatus::bad_weights}; // a non-finite noise entry
        }
        Model out{.sys = {.A = m.law.A, .B = m.law.B, .C = m.law.C, .D = m.law.D, .H = sys.H, .Ts = Ts}, .noise = {.Q = *Qd, .R = noise.R}};
        out.sys.G = Matrix<NXE, NX, T>{};
        mat::block<NX, NX>(out.sys.G, 0, 0) = Matrix<NX, NX, T>::identity();
        return out;
    } else {
        using Model = FilterModel<NXE, NU, NY, T, NXE, NV>;
        const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, Domain::sampled, delay);
        const auto outputs = channel_delay_splits<NY>(delay.output.seconds, Ts, output_delay_states<Delay>);
        if (m.status != DesignStatus::ok || !outputs) {
            return Model{.status = (m.status != DesignStatus::ok) ? m.status : DesignStatus::invalid_parameter};
        }
        damp::array<size_t, NX> row{};
        for (size_t i = 0; i < NX; ++i) {
            row[i] = i;
        }
        const auto Q = late_reading_noise<NXE>(sys.A, sys.G, noise.Q, sys.C, *outputs, Ts, row, NX + (input_delay_states<Delay> * NU));
        if (!Q) {
            return Model{.status = DesignStatus::bad_weights}; // a non-finite noise entry
        }
        return Model{
            .sys = {.A = m.law.A, .B = m.law.B, .C = m.law.C, .D = m.law.D, .G = Matrix<NXE, NXE, T>::identity(), .H = sys.H, .Ts = Ts},
            .noise = {.Q = *Q, .R = noise.R},
        };
    }
}

/**
 * @brief The sampled-data Kalman design on a continuous plant (see kalman(sys, Ts, noise)): the
 *        filter DARE on sampled_filter_model()'s model and noise, discretize(sys, Ts) or, with
 *        @p delay, discretize(sys, Ts, delay), so the filter carries the delay states. @p model
 *        is the delayed model when the caller has sampled it already, else null.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Delay = NoDelay>
[[nodiscard]] constexpr auto kalman_sampled(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const KalmanNoise<NW, NV, T>&                                            noise,
    const Delay&                                                             delay = Delay{},
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr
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
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename Delay = NoDelay>
[[nodiscard]] constexpr auto disturbance_filter_model(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const KalmanNoise<NW, NV, T>&                                            noise,
    const Spec&                                                              spec,
    const Delay&                                                             delay = Delay{},
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr,
    const channels_t<Spec, Delay, NX, NU, NY, T, NW>*                        channels = nullptr
) {
    constexpr size_t ND = disturbance_states<Spec, NU, NY, NW>;
    static_assert(ND <= NY, "Estimating ND disturbances needs at least ND independent readings (ND <= NY).");
    const Matrix<ND, ND, T>& walk = spec.walk; // check_disturbance: ND x ND in T
    constexpr size_t         NXE = NX + delay_states<Delay, NU, NY>;
    constexpr size_t         NXK = NXE + ND;
    constexpr size_t         NWK = (D == Domain::plant) ? (NW + ND) : NXK;
    using Model = FilterModel<NXK, NU, NY, T, NWK, NV>;
    const auto am = augmented_filter_model<D>(sys, Ts, spec, delay, model, channels); // d on a late reading as it was when taken
    if (am.status != DesignStatus::ok) {
        return Model{.status = am.status}; // the plant, Ts, or the delay; a CustomDisturbance's B_d or C_d not finite: before the detectability test reads it
    }
    if (const DesignStatus st = filter_model_status(am.plant, noise.Q, noise.R); st != DesignStatus::ok) {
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
            const auto Qd = discretize_process_noise(Ac, Gc, Qc, Ts);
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
            //! readings on x, and on d through C_d where d is held (an InputDisturbance's rides u).
            const auto outputs = channel_delay_splits<NY>(delay.output.seconds, Ts, output_delay_states<Delay>);
            if (!outputs) {
                return Model{.status = DesignStatus::invalid_parameter};
            }
            Matrix<NY, NA, T> R{};
            mat::block<NY, NX>(R, 0, 0) = sys.C;
            if constexpr (held_on_late_readings<Spec, Delay>) {
                mat::block<NY, ND>(R, 0, NX) = am.given.Cd;
            }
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
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename Delay = NoDelay>
[[nodiscard]] constexpr auto kalman_design(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const KalmanNoise<NW, NV, T>&                                            noise,
    const Spec&                                                              spec,
    const Delay&                                                             delay = Delay{},
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr,
    const channels_t<Spec, Delay, NX, NU, NY, T, NW>*                        channels = nullptr
) {
    constexpr size_t ND = disturbance_states<Spec, NU, NY, NW>;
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
    kind::InputDelay, kind::OutputDelay, kind::Disturbance, kind::MeasuredDisturbance, kind::OperatingPoint, kind::DisturbanceLimits, kind::InitialEstimate,
    kind::InitialCovariance>;

/**
 * @brief A filter design @p res with the box of the DisturbanceLimits among @p opts on its ND
 *        disturbance states (disturbance_limits_of: one without a disturbance model, or of another
 *        count, does not compile), refused with invalid_parameter for a box that is not one
 */
template<typename... Opts, ObserverShape S, typename T, typename Spec>
[[nodiscard]] constexpr ObserverResult<S, T, Spec> with_disturbance_limits(ObserverResult<S, T, Spec> res, const Opts&... opts) {
    const Bounds<S.nd, T> box = disturbance_limits_of<S.nd, T>(option<kind::DisturbanceLimits>(Unset{}, opts...));
    if (res.success && !box.valid()) {
        return refused<ObserverResult<S, T, Spec>>(DesignStatus::invalid_parameter);
    }
    res.limits.disturbance = box;
    return res;
}

/**
 * @brief A filter design @p res that starts where the InitialEstimate and the InitialCovariance among
 *        @p opts say: the result holds x̂₀ less its operating point's x (x0) and P₀ (P0), its type naming
 *        which it holds (detail::FilterStart, an enum); @p res itself with neither.
 *
 * The InitialEstimate has one entry per state of the model before d, as `reset(x0)` takes them, or one
 * per state, d̂₀ last; any other count does not compile. Its offset from the point is formed here, once,
 * at design time. The InitialCovariance is NX × NX, and only a Kalman design takes it. Refused with
 * invalid_parameter for an x̂₀ entry that is not finite, or a P₀ that is not positive semidefinite and
 * finite (the refusal of KalmanFilter::reset(x0, P0)).
 */
template<typename... Opts, ObserverShape S, typename T, typename Spec>
[[nodiscard]] constexpr auto with_start(const ObserverResult<S, T, Spec>& res, const Opts&... opts) {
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
        return res;
    } else if constexpr (!kCount || !kKalmanStart || !kSized) {
        (static_cast<void>(opts), ...);
        return refused<Out>(DesignStatus::invalid_parameter); // the message says why: nothing further
    } else {
        Out  out{res.sys, res.Q, res.R, res.L, res.M, res.P, res.e, res.success, res.status, res.operating_point, res.limits};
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
                    out.x0(i) = formed(out.x0(i) - res.operating_point.x(i)); // x̂₀ − x_op, formed once: reset() subtracts the anchor from it
                }
            }
        }
        if constexpr (kCovariance) {
            out.P0 = damp::as<T>(option<kind::InitialCovariance>(Unset{}, opts...).P0);
            fine = fine && factorable_covariance(out.P0);
        }
        return (res.success && !fine) ? refused<Out>(DesignStatus::invalid_parameter) : out;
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
    return kNoSpec && observer_options::known<Opts...> && observer_options::unique<Opts...>;
}

/** @brief A filter design @p kf on @p sys with the measured disturbance @p measured as known inputs after u (with_measured_inputs); itself without one (NM = 0). */
template<Domain D, ObserverShape SK, typename T, typename Spec, size_t NX, size_t NU, size_t NYP, size_t NW, size_t NV, size_t NM, typename Delay>
[[nodiscard]] constexpr auto measured_filter(
    const ObserverResult<SK, T, Spec>&        kf,
    const StateSpace<NX, NU, NYP, T, NW, NV>& sys,
    T                                         Ts,
    const MeasuredDisturbance<NX, NM, T>&     measured,
    const Delay&                              delay
) {
    return with_measured_inputs(kf, measured_channel<D>(sys, Ts, measured, delay));
}

/** @brief The disturbance states of the disturbance model among @p Opts (0 without one). */
template<size_t NX, size_t NU, size_t NY, size_t NW, typename... Opts>
inline constexpr size_t disturbance_states_in = disturbance_states<option_t<kind::Disturbance, detail::Absent, Opts...>, NU, NY, noise_inputs<NX, NW>>;

/** @brief The KalmanNoise @p Noise in the scalar @p T: its sizes, which the plant's are compared to. */
template<typename Noise, typename T>
using noise_in_t = decltype(damp::as<T>(damp::declval<const Noise&>()));

/**
 * @brief Whether the KalmanNoise @p Noise is sized to the plant, for design::kalman, design::observer
 *        and design::mhe alike: a compile error otherwise.
 */
template<size_t NX, size_t NY, typename T, size_t NW, size_t NV, typename Noise>
consteval bool check_noise_size() {
    constexpr bool sized = damp::is_same_v<noise_in_t<Noise, T>, plant_noise<NX, NY, T, NW, NV>>;
    static_assert(
        sized,
        "The KalmanNoise is sized to the plant: .Q NX x NX (or the columns of G when the plant names them), .R NY x NY (or the columns of H). "
        "A disturbance model's random walk is its own: InputDisturbance{.walk = ...}."
    );
    return sized;
}

/** @brief The KalmanNoise among @p Opts, checked against the size the plant needs, in the plant's scalar. */
template<size_t NX, size_t NY, typename T, size_t NW, size_t NV, typename... Opts>
[[nodiscard]] constexpr plant_noise<NX, NY, T, NW, NV> noise_of(const Opts&... opts) {
    using Noise = option_t<kind::KalmanNoise, plant_noise<NX, NY, T, NW, NV>, Opts...>;
    if constexpr (check_noise_size<NX, NY, T, NW, NV, Noise>()) {
        return damp::as<T>(the<kind::KalmanNoise>(opts...));
    } else {
        (static_cast<void>(opts), ...);
        return plant_noise<NX, NY, T, NW, NV>{.Q = {}, .R = {}}; // the message says why: nothing further
    }
}

/** @brief The kinds design::kalman's and design::mhe's noise takes: a KalmanNoise, by its type. */
using kalman_spec = spec_set<kind::KalmanNoise>;

/**
 * @brief Whether @p Noise, the argument after the plant (and Ts) of design::kalman or design::mhe,
 *        is a KalmanNoise sized to the plant: a compile error otherwise, kalman_spec's for another
 *        type or bare braces, check_noise_size's for another size.
 */
template<size_t NX, size_t NY, typename T, size_t NW, size_t NV, typename Noise>
consteval bool noise_spec_fits() {
    if constexpr (!kalman_spec::check<Noise>()) {
        return false;
    } else {
        return check_noise_size<NX, NY, T, NW, NV, Noise>();
    }
}

/**
 * @brief The filter design of a KalmanNoise, design::kalman's and design::observer's: the
 *        steady-state Kalman gain of @p noise with the trailing options, in the plant's own domain
 *        (@p D plant) or at @p Ts.
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename... Opts>
[[nodiscard]] constexpr auto kalman_with(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const plant_noise<NX, NY, T, NW, NV>& noise, const Opts&... opts) {
    constexpr bool kModelFits = check_filter_options<Opts...>() && check_delays<D, Opts...>() && check_disturbance<NX, NU, NY, T, NW, NV, Walk::read, Opts...>();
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
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Noise, typename... Opts>
[[nodiscard]] constexpr auto kalman_spec_of(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const Noise& noise, const Opts&... opts) {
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
    } else if constexpr (!noise_spec_fits<NX, NY, T, NW, NV, Noise>()) {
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

/**
 * @brief Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE
 *        for the process noise Q and the measurement noise R.
 *
 * Designs a steady-state Kalman filter, which estimates a plant's states from noisy readings with a constant
 * gain. Its innovation gain M minimizes the steady-state error covariance, for process noise of covariance Q
 * and measurement noise of covariance R. `design::kalman` is
 * `design::observer` with a KalmanNoise, under the name you would search for: the same design and the
 * same result, the Kalman kind of ObserverResult (KalmanResult). Run the result on FixedGainObserver,
 * which holds M and updates no covariance (`FixedGainObserver obs{res}`), or on KalmanFilter, which
 * starts from P∞ and propagates P each tick (`KalmanFilter filt{res}`).
 *
 * This form takes a discrete plant (Ts > 0), with Q the covariance added per step. There is no
 * continuous-time (Kalman–Bucy) design. For a continuous plant with a noise density, pass the sample
 * time as well: `kalman(sys, Ts, noise)` discretizes both.
 *
 * The noise is the argument after the plant, a KalmanNoise spelled and sized to the plant. Bare braces
 * and a noise of another size do not compile, and neither does a gain spec (a KalmanNoise,
 * ObserverPoles, or an ObserverGain) among the trailing options. To place the error poles or give the
 * gain, use `design::observer`, which does it on the same model.
 *
 * The plant is a StateSpace or a linearization, the result of `design::linearize`, which carries its
 * operating point. A design about a point, the linearization's or an OperatingPoint option's, keeps it
 * as the result's `operating_point`. Its runtime takes absolute readings and inputs and reports an
 * absolute estimate. A linearization that failed is refused with its own status.
 *
 * @code
 * // A cart sampled at kTs: x = [position, speed], u = force per unit mass, y = position
 * constexpr double     kTs = 0.01;
 * constexpr StateSpace kCart{
 *     .A = Matrix{{1.0, kTs}, {0.0, 1.0}}, .B = Matrix{{0.5 * kTs * kTs}, {kTs}}, .C = Matrix{{1.0, 0.0}}, .Ts = kTs};
 * // Q: the covariance the model's error adds per step; R: each position reading's variance [m²]
 * constexpr auto kRes = design::kalman(kCart, design::KalmanNoise{.Q = diag(1e-8, 1e-4), .R = 1e-6});
 * static constinit FixedGainObserver obs{kRes.as<float>()}; // the fixed gain M; a failed design does not compile
 * static constinit KalmanFilter      filt{kRes.as<float>()}; // or the recursive filter, from P∞
 *
 * // Each tick: the reading y, and the force u applied over the last period
 * ColVec<2, float> tick(float y, float u) {
 *     return obs.step(ColVec{y}, ColVec{u}); // predict with u, then correct with y: [position, speed]
 * }
 * @endcode
 *
 * @param sys The discrete plant, a StateSpace or a linearization that carries its operating point, with the noise entering through G and H.
 * @param noise The noise, a KalmanNoise sized to the plant: Q the process covariance per step, R the covariance of each sample's readings.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref ObserverResult of the Kalman kind (KalmanResult), on the plant and a disturbance model's d: the gains L and M, the error poles e, the covariance P, and the status.
 *
 * @par Options
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: the filter
 *   estimates [x; d], with ND integrating disturbances after the plant's state. The plant's process
 *   noise enters through G as without one, and the model's `walk` is the covariance of d's random walk
 *   per step, so G is blkdiag(G, I) on [x; d]. The readings must detect d, so ND ≤ NY, else it does not
 *   compile.
 * - `MeasuredDisturbance`: the known d is an input after u, and the model's D is [D, 0]. M, L, and P are
 *   those of the design without it, as d is not noise. Predict with [u; d].
 * - `OperatingPoint`: the result carries the point as `operating_point`, on the filter's model before
 *   the disturbance: the plant's x, each input delay state at the point's u, and each late reading's at
 *   its y. The runtime forms u − u_op and y − y_op itself, and its estimate is absolute
 *   (FixedGainObserver, KalmanFilter).
 * - `DisturbanceLimits`: the result holds the box as `limits.disturbance`, and both runtimes clamp d̂ into
 *   it, FixedGainObserver and the recursive KalmanFilter. M, L, and P are those of the design without it.
 * - `InitialEstimate`: x̂₀ of both runtimes, as their `reset(x0)` takes it: one entry per state of the
 *   model before the disturbance (the plant's, an InputDelay's delay states, and an OutputDelay's late
 *   readings), or one per state with d̂₀ last. The result holds it less the point, `x0`.
 * - `InitialCovariance`: P₀ of the recursive KalmanFilter, the result's `P0`, in place of P. The
 *   fixed-gain observer has no covariance and ignores it.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is not discrete (Ts ≤ 0). There is no continuous-time design.
 * - `non_finite_model`: an entry of A, B, C, D, G, or H is not finite. With a disturbance model, also
 *   a B_d or C_d that is not finite, and with a MeasuredDisturbance, a B_d that is not finite.
 * - `bad_weights`: an entry of Q or R is not finite; Q or R is not symmetric and positive
 *   semidefinite; or the process noise leaves a mode on the unit circle unexcited (GQGᵀ does not reach
 *   it, such as a constant bias with no noise on it), which has no stabilizing filter. With a
 *   disturbance model, also a `walk` that is not positive definite.
 * - `not_detectable`: (A, C) is not detectable, so no gain stabilizes the filter; or the readings do not
 *   detect the disturbance model's d. The rank of `[A − I, B_d; C, C_d]`, on the filter's model before d,
 *   is then below that model's states plus ND.
 * - `singular`: the innovation covariance S = C·P·Cᵀ + H·R·Hᵀ, which the gain inverts, is singular, or
 *   its Cholesky factor's inverse, which the runtimes whiten each reading with for the NIS, is not
 *   finite. A singular R alone is accepted: a reading, or a combination of readings, with no noise of its own.
 * - `not_converged`: the DARE does not converge.
 * - `invalid_parameter`: the operating point has an entry that is not finite, or the DisturbanceLimits is
 *   not a box (an end is NaN or ±Inf, or the lower end is above the upper one). An InitialEstimate
 *   entry that is not finite, or an InitialCovariance that is not positive semidefinite and finite.
 * - `not_at_rest`: the plant is a linearization whose point is not an equilibrium of its model
 *   (`LinearizationResult::drift`). The filter would predict no motion at x_op under u_op, where the
 *   model moves.
 * - `output_offset`: the plant is a linearization without an OperatingPoint, and its output at the
 *   origin, h(0, 0), is not 0. The filter, about no point, would take that offset for a deviation.
 *
 * @par Algorithm
 * The filter is designed for the discrete model
 * @f[
 *   x_{k+1} = A x_k + B u_k + G w_k, \qquad y_k = C x_k + D u_k + H v_k,
 * @f]
 * with @f$w \sim \mathcal{N}(0, Q)@f$ and @f$v \sim \mathcal{N}(0, R)@f$, where Q is `noise.Q` and R is
 * `noise.R`. The gain minimizes the steady-state error covariance
 * @f$P = E[(x - \hat x)(x - \hat x)^\top]@f$, the solution of the filter DARE
 * @f[
 *   P = A P A^\top + G Q G^\top - A P C^\top (C P C^\top + H R H^\top)^{-1} C P A^\top .
 * @f]
 * The innovation gain is then @f$M = P C^\top (C P C^\top + H R H^\top)^{-1}@f$ (MATLAB®'s Mx, the
 * current-form gain), and the predictor gain is L = A·M (MATLAB®'s L).
 *
 * The solve is the control-form `dare` on the dual, P = dare(Aᵀ, Cᵀ, GQGᵀ, HRHᵀ). Use `dare` with that
 * dual only when you need P alone, and this design when you need the estimator's gains.
 *
 * With a disturbance model the same DARE runs on the model on [x; d],
 * @f[
 *   x_{k+1} = A x_k + B u_k + B_d d_k, \qquad d_{k+1} = d_k + w_{d,k}, \qquad
 *   y_k = C x_k + C_d d_k + D u_k ,
 * @f]
 * with the process noise @f$\operatorname{blkdiag}(Q, \text{walk})@f$ through
 * @f$\operatorname{blkdiag}(G, I)@f$.
 *
 * @note Compare with MATLAB®'s kalman(sys, Q, R), whose outputs are [kest, L, P, Mx], and
 *       dlqe(A, G, C, Q, R), whose outputs are [M, P]; the latter is matlab::dlqe in matlab.hpp.
 *
 * @see dare — control-form DARE solver; filter form via dual (Aᵀ, Cᵀ, …)
 * @see design::state_feedback with a KalmanNoise — pairs this M with LQR’s K
 * @see "Optimal State Estimation" (Simon, 2006), §5.3–5.4
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 */
template<PlantModel P, typename Noise = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Noise>)
[[nodiscard]] constexpr auto kalman(const P& sys, const Noise& noise = Noise{}, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::kalman_spec_of<detail::Domain::plant>(detail::plant_of(sys), detail::plant_scalar_t<P>{0}, noise, opts...), opts...);
}

/**
 * @brief Designs the steady-state Kalman filter for a continuous plant sampled at Ts, discretizing
 *        the process-noise density with the plant (ZOH, Van Loan) and taking each reading's noise
 *        as a variance.
 *
 * This is the continuous-discrete (sampled-data) Kalman design. It discretizes the plant by ZOH at Ts,
 * and the process-noise density over one period by `discretize_process_noise` (Van Loan), then designs
 * the discrete filter as `kalman(sys, noise)` does. The result holds the discrete model and its noise:
 * `sys` is sampled at Ts with G = I, as Q_d is a full NX × NX covariance on the states, `Q` is Q_d, and
 * `R` is `noise.R`. It deploys as any other KalmanResult.
 *
 * On this form the two fields of the noise are not the same kind of number, and KalmanNoise gives the
 * reasons. `noise.Q` is a density, since the plant integrates the process noise between readings. The
 * same number means the same at any rate: never multiply it by Ts. `noise.R` is the covariance of each
 * sample's readings, since a reading is taken at an instant, with the variance its sensor gives it at
 * any rate. The design uses it as it is. Log the sensor at rest and take the variance, or give the
 * datasheet's noise density to `reading_variance` (σ² = ASD²·B, with B the noise bandwidth of the
 * configured sensor filter). MATLAB®'s kalmd uses R/Ts instead, which assumes an integrate-and-dump
 * sampler, a reading averaged over one period.
 *
 * The options are those of `kalman(sys, noise, opts…)` and mean the same, and this form also takes the
 * delays. Its errors past the discretization are the discrete form's.
 *
 * @code
 * // A heater: ẋ = −0.1·x + 0.05·u [K/s], x its temperature and u its power [W], read by a thermocouple
 * constexpr double     kTs = 0.01;
 * constexpr StateSpace kHeater{.A = Matrix{{-0.1}}, .B = Matrix{{0.05}}, .C = Matrix{{1.0}}};
 * // Q: a density [K²/s], integrated over each period; R: the reading's variance, 0.2 K RMS [K²]
 * constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 0.04};
 * constexpr auto kNow = design::kalman(kHeater, kTs, kNoise);
 * constexpr auto kDriven = design::kalman(kHeater, kTs, kNoise, design::InputDelay<3>{0.022}); // the power 22 ms late
 * constexpr auto kLate = design::kalman(kHeater, kTs, kNoise, design::OutputDelay<2>{0.015});  // the reading 15 ms late
 * @endcode
 *
 * @param sys The continuous plant, a StateSpace or a linearization that carries its operating point, with the noise entering through G and H.
 * @param Ts The filter's sample period [s], finite and positive.
 * @param noise The noise, a KalmanNoise sized to the plant: Q the process-noise density, never multiplied by Ts; R the covariance of each sample's readings, a variance and not a density.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref ObserverResult of the Kalman kind (KalmanResult), on the discretized plant, its delay states, and d (G = I; with an InputDelay alone, [I; 0]): L, M, e, P, and the status.
 *
 * @par Options
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: the process noise
 *   is one period of ẋ = Ax + Bu + B_d d + Gw, ḋ = w_d, with the density `noise.Q` on w and the model's
 *   `walk`, a density too, on w_d. The discretization (Van Loan) includes the cross terms, as the walk of
 *   d moves x within the period. G is then I on [x; d].
 * - `InputDelay`: the filter is on the model `discretize(sys, Ts, delay)`: the plant, then the delay
 *   states v(k−1) … v(k−N) of the inputs still on their way. The process noise acts on the plant and not
 *   through the delay, so Q_d is the plant's over the period, the delay states take none, and G is
 *   [I; 0]. The filter carries the delay states exactly: predict shifts the applied input in, their
 *   covariance is zero, and no reading moves them. An InputDisturbance is the exception: d adds to u on
 *   its way through them, so the readings correct them.
 * - `OutputDelay`: the filter is on the model `discretize(sys, Ts, OutputDelay)`, or
 *   `discretize(sys, Ts, InputDelay, OutputDelay)` with both: the plant, the input's delay states, then
 *   M delay states per output, which hold the readings already taken. The noise is exact on that model
 *   (Van Loan), with G = I. A reading taken s seconds into the period holds the process noise up to
 *   then, @f$C Q(s) C^\top@f$, and its covariance with the state at the period's end is
 *   @f$e^{A (T_s - s)} Q(s) C^\top@f$. A
 *   reading taken at a sample holds none. The measurement noise is on the reading as it arrives. An
 *   InputDisturbance adds to u, which the model carries into the late readings. The d of another
 *   disturbance model is a state of the plant held over the period, so each reading holds d as it was
 *   when the reading was taken: what the plant moved under it until then, C_d·d, and in the noise its
 *   walk up to then. The model, d last, is the delayed discretization of `[A, B_d; 0, 0]`, read through
 *   `[C, C_d]`.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is already discrete, or Ts is not finite and positive.
 * - `invalid_parameter`: `discretize` refuses the delay: it is negative, not finite, or longer than N
 *   samples.
 * - `non_finite_model`: an entry of A, B, C, D, G, or H is not finite.
 * - `bad_weights`: an entry of the noise is not finite.
 * - `not_converged`: the model overflows within one period.
 *
 * @note Compare with MATLAB®'s kalmd(sys, Qn, Rn, Ts), which passes Rn/Ts as the
 *       measurement variance; matlab::kalmd keeps that convention and forwards here.
 * @see "Stochastic Processes and Filtering Theory" (Jazwinski, 1970), ch. 7 (the continuous-discrete
 *      filter)
 * @see "Optimal State Estimation" (Simon, 2006), §8.1 (continuous and discrete white noise)
 */
template<PlantModel P, typename Noise = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto kalman(const P& sys, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Noise& noise = Noise{}, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::kalman_spec_of<detail::Domain::sampled>(detail::plant_of(sys), Ts, noise, opts...), opts...);
}

} // namespace design


} // namespace damp
