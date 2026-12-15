// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private: a public header that exports it provides its names

/**
 * @file placed_filter.hpp
 * @brief The filters design::observer designs beside the Kalman one, on the model the Kalman design
 *        would run: the gain placed at a list of error poles (placed_filter_design) or given
 *        (given_filter_design), for design::observer and the filters design::state_feedback and
 *        design::mpc take as ObserverPoles or an ObserverGain
 */

#include "damp/backend.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/stability.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp" // ObserverResult, finite_model
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/functions.hpp" // mat::one_norm (κ₁(A))
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/matrix/svd.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {
namespace detail {

/** @brief The poles of a placed gain or filter, in the plant's scalar: the gain's or the filter's, and the design adds 0 for the delay states. */
template<size_t N, typename T>
struct PlacedPoles {
    static constexpr size_t          listed = N; ///< The poles it lists
    damp::array<damp::complex<T>, N> poles{};    ///< The poles listed, in the time domain of the plant
};

/**
 * @brief A filter's poles list the count it places: the plant's states plus the disturbance
 *        states. A compile error otherwise, the two counts its template arguments.
 */
template<size_t kPolesExpected, size_t kPolesGiven>
consteval bool observer_pole_count() {
    static_assert(
        kPolesExpected == kPolesGiven,
        "ObserverPoles lists one pole per plant state and per state of the disturbance model (the comparison: that count == the poles listed). "
        "The delay states of an InputDelay and an OutputDelay take theirs at 0."
    );
    return kPolesExpected == kPolesGiven;
}

/**
 * @brief A filter's given gain is sized to its model: one row per state of the model the Kalman
 *        design would run (the plant's, the delay states', the disturbance's), one column per
 *        reading. A compile error otherwise, the sizes its template arguments.
 */
template<size_t kRowsExpected, size_t kColsExpected, size_t kRowsGiven, size_t kColsGiven>
consteval bool observer_gain_size() {
    static_assert(
        kRowsExpected == kRowsGiven && kColsExpected == kColsGiven,
        "ObserverGain::M is the innovation gain on the filter's model (the comparison: its rows and columns == the given M's): one row per plant state, "
        "then per delay state of an InputDelay and an OutputDelay, then per state of the disturbance model; one column per reading."
    );
    return kRowsExpected == kRowsGiven && kColsExpected == kColsGiven;
}

/** @brief The listed poles mapped into the model's domain, z = e^{s·Ts} on a sampled one (@p D sampled), then 0 for the @p NZ states placed deadbeat. */
template<size_t NZ, Domain D, size_t NP, typename T>
[[nodiscard]] constexpr damp::array<damp::complex<T>, NP + NZ> with_deadbeat(const damp::array<damp::complex<T>, NP>& listed, T Ts) {
    const auto                             mapped = (D == Domain::sampled) ? poles_s_to_z(listed, Ts) : listed;
    damp::array<damp::complex<T>, NP + NZ> out{};
    for (size_t i = 0; i < NP; ++i) {
        out[i] = mapped[i];
    }
    return out;
}

/** @brief A filter's gain placed on a discrete model: the predictor gain L, the innovation gain M with A M = L, the error poles eig((I − M C) A), and the status. */
template<size_t NX, size_t NY, typename T>
struct PlacedFilterGain {
    Matrix<NX, NY, T>                 L{};                                 ///< Predictor gain: e[k+1] = (A − L C) e[k]
    Matrix<NX, NY, T>                 M{};                                 ///< Innovation gain, A M = L: e[k|k] = (I − M C) A e[k−1|k−1]
    damp::array<damp::complex<T>, NX> e{};                                 ///< Error poles eig((I − M C) A), computed from M
    bool                              success{false};                      ///< status == DesignStatus::ok
    DesignStatus                      status{DesignStatus::not_converged}; ///< ok, or why the placement failed
};

/**
 * @brief Whether A M = L may be solved for the current-form gain: A invertible with
 *        κ₁(A) = ‖A‖₁ ‖A⁻¹‖₁ ≤ 1/√ε (see place_filter_gain).
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr bool solvable_for_innovation_gain(const Matrix<NX, NX, T>& A) {
    const auto A_inv = mat::solve(A, Matrix<NX, NX, T>::identity());
    if (!A_inv) {
        return false;
    }
    const T kappa = mat::one_norm(A) * mat::one_norm(*A_inv);
    return damp::isfinite(kappa) && kappa * damp::sqrt(eps<T>()) <= T{1};
}

/**
 * @brief The current-form gain of the placed predictor gain @p out.L: A M = L, or, on a
 *        numerically singular A, M placed on (A, C A) or else A⁺ L, with L = A M; e = eig((I − M C) A)
 *        either way (see place_filter_gain).
 */
template<size_t NX, size_t NY, typename T>
[[nodiscard]] constexpr PlacedFilterGain<NX, NY, T> with_innovation_gain(
    PlacedFilterGain<NX, NY, T>              out,
    const Matrix<NX, NX, T>&                 A,
    const Matrix<NY, NX, T>&                 C,
    const damp::array<damp::complex<T>, NX>& poles
) {
    //! eig((I − M C) A) = eig(Aᵀ − (C A)ᵀ Mᵀ), so Mᵀ is a state-feedback gain for (Aᵀ, (C A)ᵀ).
    const Matrix<NX, NX, T>           At = A.transpose();
    const Matrix<NX, NY, T>           CAt = Matrix<NY, NX, T>(C * A).transpose();
    damp::optional<Matrix<NX, NY, T>> M{};
    if (solvable_for_innovation_gain(A)) {
        M = mat::solve(A, out.L); // (I − M C) A = A⁻¹ (A − L C) A: the placed poles
    }
    if (M) {
        out.M = *M;
        out.e = stability::closed_loop_poles(At, CAt, Matrix<NY, NX, T>(M->transpose())); // the runtime's error poles
    } else {
        //! A numerically singular: place M directly, never dividing by A. A's (near) null space
        //! is (nearly) unobservable through C A: those modes stay at (near) z = 0.
        Matrix<NY, NX, T> Mt{};
        DesignStatus      status = place_gain(At, CAt, poles, Mt, out.e);
        if (status != DesignStatus::ok) {
            //! That pair is rank-deficient by construction, and a repeated pole at 0 (two or more
            //! delay states) reaches a rank test that reads roundoff. L places the poles, and an
            //! M with A M = L has them too: eig((I − M C) A) = eig(A − L C). A⁺L is such an M only
            //! where L lies in A's range, which a request on a pinned delay state's mode can leave.
            if (const auto A_pinv = mat::pseudo_inverse(A)) {
                const Matrix<NX, NY, T> M_L = *A_pinv * out.L;
                const T                 tol = T{64} * static_cast<T>(NX) * eps<T>() * ((A.norm() * M_L.norm()) + out.L.norm());
                const bool              solves = Matrix<NX, NY, T>((A * M_L) - out.L).norm() <= tol;
                const Matrix<NY, NX, T> from_L = M_L.transpose();
                if (solves) {
                    if (const auto e = matched_poles(At, CAt, from_L, poles)) {
                        Mt = from_L;
                        out.e = *e;
                        status = DesignStatus::ok;
                    }
                }
            }
        }
        if (status != DesignStatus::ok) {
            return refused<PlacedFilterGain<NX, NY, T>>(status); // a failed placement ships no gain
        }
        out.M = Mt.transpose();
        out.L = A * out.M;
    }
    return set_status(out, DesignStatus::ok);
}

/**
 * @brief The filter's gains placed on a discrete model (A, C): the predictor gain
 *        L = place(Aᵀ, Cᵀ, p)ᵀ, and the innovation gain M the runtime runs in the current form
 *
 * The predictor error e[k+1] = (A − L C) e[k] is placed by the dual of state-feedback placement:
 * eig(A − L C) = eig(Aᵀ − Cᵀ Lᵀ), so Lᵀ is a state-feedback gain for (Aᵀ, Cᵀ), placed by the robust
 * Kautsky–Nichols–Van Dooren routine (design::detail::place_gain). Multi-output (NY ≤ NX) for
 * free; the spectrum is assigned exactly and the eigenvector conditioning minimized. Complex
 * poles come as adjacent conjugate pairs, and the spectrum must be non-defective.
 *
 * The current form runs M, A M = L: then (I − M C) A = A⁻¹ (A − L C) A, so the current-form error
 * e[k|k] = (I − M C) A e[k−1|k−1] has the placed poles. The solve is taken only when
 * κ₁(A) = ‖A‖₁ ‖A⁻¹‖₁ ≤ 1/√ε (A⁻¹ from mat::solve(A, I)): its error in M is about κ₁(A)·ε
 * relative, amplified along the directions A nearly erases. Past that bound M keeps fewer than
 * half its digits, and the error puts large components into x̂[k|k], which the next predict
 * erases but u = −K x̂[k|k] reads. A singular or ill-conditioned A (a pure delay, a delay state, a
 * mode much faster than the sample rate) takes the direct placement instead, which never divides
 * by A: Mᵀ = place(Aᵀ, (C A)ᵀ, p), then L = A M. The modes in A's (near) null space are (nearly)
 * unobservable through C A, and the status is the one that placement reports, unless M = A⁺ L has
 * the requested poles: where that pair's rank deficit decides the placement (a pole at 0
 * repeated, on two or more delay states), any M with A M = L has them.
 *
 * A mode the plant forgets within a sample (an eigenvalue λ of A near 0) has a current-form error
 * pole near 0 for any bounded gain: request a pole near 0 for it. A slow pole requested for it
 * either takes a gain of order 1/|λ| or, once the mode is numerically unobservable through C A, is
 * refused with not_placeable. An exactly singular A pins those modes at z = 0.
 *
 * @c e holds the error poles the runtime has, eig((I − M C) A) computed from M. It equals
 * eig(A − L C) whenever L = A M, and differs from @p poles by the rounding of the placement (and
 * of the solve, about κ₁(A)·ε), which grows on a nearly defective spectrum or a nearly
 * unobservable mode.
 *
 * @note Compare with MATLAB®'s L = place(A', C', p)' and the current estimator's Mx = A \ L.
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 * @see "Robust pole assignment in linear state feedback" (Kautsky, Nichols & Van Dooren, 1985),
 *      International Journal of Control 41(5)
 *
 * @return L, M and e; status bad_weights for an entry of A or C that is not finite,
 *         invalid_parameter for a pole that is not finite, not_placeable for an unobservable mode
 *         or a spectrum that cannot be placed (a pole repeated more than NY times, complex poles
 *         not in adjacent conjugate pairs), singular for a rank-deficient C (or C A, on a
 *         numerically singular A)
 */
template<size_t NX, size_t NY, typename T>
[[nodiscard]] constexpr PlacedFilterGain<NX, NY, T> place_filter_gain(const Matrix<NX, NX, T>& A, const Matrix<NY, NX, T>& C, const damp::array<damp::complex<T>, NX>& poles) {
    static_assert(NY <= NX, "A filter cannot place more poles than states (NY <= NX).");
    const auto finite = [](T v) { return damp::isfinite(v); };
    if (!mat::all_of(A, finite) || !mat::all_of(C, finite)) {
        return refused<PlacedFilterGain<NX, NY, T>>(DesignStatus::bad_weights);
    }
    PlacedFilterGain<NX, NY, T> out{};
    Matrix<NY, NX, T>           Lt{};
    const DesignStatus          status = place_gain(Matrix<NX, NX, T>(A.transpose()), Matrix<NX, NY, T>(C.transpose()), poles, Lt, out.e);
    if (status != DesignStatus::ok) {
        return refused<PlacedFilterGain<NX, NY, T>>(status);
    }
    out.L = Lt.transpose();
    return with_innovation_gain(out, A, C, poles); // e again, from M
}

/** @brief The noise inputs of the filter's model as kalman_design gives them: the plant's or its states, then d's or none. */
template<Domain D, size_t ND, size_t NX, size_t NU, size_t NY, size_t NW, typename Delay>
inline constexpr size_t placed_noise_inputs = (ND > 0) ? ((D == Domain::plant) ? (NW + ND) : (NX + delay_states<Delay, NU, NY> + ND))
                                                       : ((D == Domain::plant) ? NW : ((output_delay_states<Delay> > 0) ? (NX + delay_states<Delay, NU, NY>) : NX));

/** @brief The states of the filter's model a design on this plant with @p Delay and @p ND disturbance states is on: the plant's, the delay states', then d's. */
template<size_t NX, size_t NU, size_t NY, size_t ND, typename Delay>
inline constexpr size_t filter_states = NX + delay_states<Delay, NU, NY> + ND;

/**
 * @brief The filter's model a design on @p sys with @p spec and @p delay estimates on, as
 *        kalman_design builds it: the plant, its delay states, then the disturbance's, with the noise
 *        inputs G the Kalman design gives it (none of the noise is read here). On readings that
 *        arrive late, a disturbance model's d reaches each as it was when the reading was taken (on_late_readings).
 *        @p model is the model of @p sys with @p delay when the caller has sampled it already
 *        (sampled_model(sys, Ts, D, delay)), else null, and @p channels a disturbance model's
 *        channels on it when the caller has worked them out (disturbance_channels), else null.
 */
template<Domain D, size_t ND, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename Delay>
[[nodiscard]] constexpr auto placed_filter_model(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const Spec&                                                              spec,
    const Delay&                                                             delay,
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr,
    const channels_t<Spec, Delay, NX, NU, NY, T, NW>*                        channels = nullptr
) {
    constexpr size_t                      NXK = NX + delay_states<Delay, NU, NY> + ND;
    constexpr size_t                      NWK = placed_noise_inputs<D, ND, NX, NU, NY, NW, Delay>;
    SampledModel<NXK, NU, NY, T, NWK, NV> out{};
    if constexpr (ND == 0) {
        static_cast<void>(spec);
        static_cast<void>(channels); // no disturbance model: no channels
        const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, D, delay);
        out.status = m.status;
        if (m.status != DesignStatus::ok) {
            return out;
        }
        out.law = StateSpace<NXK, NU, NY, T, NWK, NV>{.A = m.law.A, .B = m.law.B, .C = m.law.C, .D = m.law.D, .H = sys.H, .Ts = (D == Domain::plant) ? sys.Ts : Ts};
        if constexpr (D == Domain::plant) {
            out.law.G = m.law.G;
        } else {
            out.law.G = Matrix<NXK, NWK, T>{};
            for (size_t i = 0; i < NWK; ++i) {
                out.law.G(i, i) = T{1}; // the plant's, then a late reading's: kalman_sampled's
            }
        }
    } else {
        const auto am = augmented_filter_model<D>(sys, Ts, spec, delay, model, channels); // the model kalman_design adds its noise to
        out.status = am.status;
        out.law = am.law;
    }
    return out;
}

/**
 * @brief The filter at @p placed on the model of @p sys with @p spec and `delay`: the
 *        FixedGainObserver the Kalman design would run, its innovation gain M placed.
 *
 * The runtime's filter is the current estimator, x̂[k|k] = x̂[k|k−1] + M·(y − C·x̂[k|k−1] − D·u),
 * whose error after an update evolves as e[k|k] = (I − M·C)·A·e[k−1|k−1]. The poles are the
 * eigenvalues of (I − M·C)·A, which are those of the predictor error A − L·C, L = A·M, for any A.
 * The listed ones are the plant's and the disturbance's (s-plane on the sampled form, mapped to
 * z = e^{s·Ts}; z-plane on a discrete plant); the delay states take theirs at 0.
 *
 * An InputDelay's delay states hold the inputs already sent, which predict shifts in: M has no
 * rows on them, as the Kalman gain has none (their covariance is zero), and their error empties
 * in N periods. Their rows of A read no other state but d, which an InputDisturbance adds to u on
 * its way through them: v' = v − G_v·d with G_v = Σ_{j<N} Sʲ·A_vd (S the shift) removes it, so
 * in [c; v'] the error dynamics are block triangular, the core c = [x; late readings; d] on top
 * and the shift S, nilpotent, below. M places the core's (I − M_c·C_c)·A_c (place_filter_gain:
 * place on (Aᵀ, Cᵀ), then A M = L, or the direct placement on a singular A), and its rows on the
 * delay states are G_v·M_d, the correction of d they carry. The error poles are the core's, then
 * the shift's zeros. A late reading's delay states (OutputDelay) are in the core, placed at 0
 * with the rest: with several readings a pole is placed at most NY times, so two or more delay
 * states per reading are refused with not_placeable then.
 *
 * @p model is the model of @p sys with @p delay when the caller has sampled it already, else null,
 * and @p channels a disturbance model's channels on it when the caller has worked them out, else null.
 *
 * @return The ObserverResult of the placed kind on the Kalman design's model, M, L = A·M and the
 *         error poles e; status invalid_parameter for a pole that is not finite, the model's,
 *         then place_filter_gain's (not_placeable for an unobservable mode, singular for a
 *         rank-deficient C)
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NP, typename Spec, typename Delay = NoDelay>
[[nodiscard]] constexpr auto placed_filter_design(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const PlacedPoles<NP, T>&                                                placed,
    const Spec&                                                              spec,
    const Delay&                                                             delay = Delay{},
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr,
    const channels_t<Spec, Delay, NX, NU, NY, T, NW>*                        channels = nullptr
) {
    constexpr size_t ND = disturbance_states<Spec, NU, NY, NW>;
    static_assert(ND <= NY, "Estimating ND disturbances needs at least ND independent readings (ND <= NY).");
    constexpr size_t NVS = input_delay_states<Delay> * NU;  // the input's delay states, after the plant's
    constexpr size_t NWS = output_delay_states<Delay> * NY; // a late reading's, after those
    constexpr size_t NXK = NX + NVS + NWS + ND;
    constexpr size_t NC = NXK - NVS; // the core the gain is placed on: the plant, the late readings, d
    static_assert(NP == NX + ND, "The poles listed are the plant's and the disturbance's.");
    const auto m = placed_filter_model<D, ND>(sys, Ts, spec, delay, model, channels);
    using Filter = ObserverResult<NXK, NU, NY, T, placed_noise_inputs<D, ND, NX, NU, NY, NW, Delay>, NV, ND, kind::ObserverPoles>;
    if (!finite_poles(placed.poles)) {
        return refused<Filter>(DesignStatus::invalid_parameter);
    }
    if (m.status != DesignStatus::ok) {
        return refused<Filter>(m.status);
    }
    const auto&        A = m.law.A;
    const auto&        C = m.law.C;
    const auto         full = [](size_t c) { return (c < NX) ? c : (c + NVS); }; // a core state's index in the model
    Matrix<NVS, NC, T> Gv{};                                                     // v' = v − Gv·c, nonzero on d's columns alone
    if constexpr (NVS > 0) {
        Matrix<NVS, NVS, T> S{};
        Matrix<NVS, NC, T>  term{};
        for (size_t i = 0; i < NVS; ++i) {
            for (size_t j = 0; j < NVS; ++j) {
                S(i, j) = A(NX + i, NX + j);
            }
            for (size_t c = 0; c < NC; ++c) {
                term(i, c) = A(NX + i, full(c)); // zero but on d's columns: the shift reads only u and d
            }
        }
        Gv = term;
        for (size_t j = 1; j < input_delay_states<Delay>; ++j) {
            term = S * term;
            Gv = Gv + term; // Σ Sʲ·A_vc: S is nilpotent of order N
        }
    }
    Matrix<NC, NC, T> Ac{};
    Matrix<NY, NC, T> Cc{};
    for (size_t r = 0; r < NC; ++r) {
        for (size_t c = 0; c < NC; ++c) {
            T a = A(full(r), full(c));
            for (size_t i = 0; i < NVS; ++i) {
                a += A(full(r), NX + i) * Gv(i, c);
            }
            Ac(r, c) = a;
        }
    }
    for (size_t y = 0; y < NY; ++y) {
        for (size_t c = 0; c < NC; ++c) {
            T v = C(y, full(c));
            for (size_t i = 0; i < NVS; ++i) {
                v += C(y, NX + i) * Gv(i, c);
            }
            Cc(y, c) = v;
        }
    }
    const auto placed_core = place_filter_gain(Ac, Cc, with_deadbeat<NWS, D>(placed.poles, Ts));
    if (!placed_core.success) {
        return refused<Filter>(placed_core.status);
    }
    Filter                   out{.sys = m.law};
    const Matrix<NVS, NY, T> Mv = Gv * placed_core.M;
    for (size_t y = 0; y < NY; ++y) {
        for (size_t c = 0; c < NC; ++c) {
            out.M(full(c), y) = placed_core.M(c, y);
        }
        for (size_t i = 0; i < NVS; ++i) {
            out.M(NX + i, y) = Mv(i, y);
        }
    }
    out.L = A * out.M;
    for (size_t i = 0; i < NC; ++i) {
        out.e[i] = placed_core.e[i]; // the core's, then the shift's NVS poles at 0
    }
    return set_status(out, DesignStatus::ok);
}

/**
 * @brief The filter of the innovation gain @p M on the model of @p sys with @p spec and `delay`:
 *        the FixedGainObserver the Kalman design would run, its gain given, checked as a design
 *        checks its own
 *
 * The model is the one the Kalman design and the placed filter are on (placed_filter_model): the
 * plant, its delay states, then the disturbance's, and @p M one row per state of it. The gain is
 * checked by design::detail::given_gain_on on the dual, (Aᵀ, (C·A)ᵀ, Mᵀ): every entry finite, and
 * the error dynamics of the current form, (I − M·C)·A, Schur stable on the whole model, the delay
 * states and the disturbance's included. Their eigenvalues are the result's error poles.
 *
 * @return The ObserverResult of the given kind on that model, M, L = A·M and the error poles e;
 *         status the model's, invalid_parameter for an entry of M that is not finite,
 *         not_stabilizable for an error pole on or outside the unit circle, not_converged when
 *         the eigenvalues do not converge
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NXG, typename Spec, typename Delay = NoDelay>
[[nodiscard]] constexpr auto given_filter_design(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const Matrix<NXG, NY, T>&                                                M,
    const Spec&                                                              spec,
    const Delay&                                                             delay = Delay{},
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr,
    const channels_t<Spec, Delay, NX, NU, NY, T, NW>*                        channels = nullptr
) {
    constexpr size_t ND = disturbance_states<Spec, NU, NY, NW>;
    static_assert(ND <= NY, "Estimating ND disturbances needs at least ND independent readings (ND <= NY).");
    constexpr size_t NXK = filter_states<NX, NU, NY, ND, Delay>;
    static_assert(NXG == NXK, "The given gain is sized to the filter's model.");
    using Filter = ObserverResult<NXK, NU, NY, T, placed_noise_inputs<D, ND, NX, NU, NY, NW, Delay>, NV, ND, kind::ObserverGain>;
    const auto m = placed_filter_model<D, ND>(sys, Ts, spec, delay, model, channels);
    if (m.status != DesignStatus::ok) {
        return refused<Filter>(m.status);
    }
    const auto& A = m.law.A;
    const auto  checked = given_gain_on(Matrix<NXK, NXK, T>(A.transpose()), Matrix<NXK, NY, T>(Matrix<NY, NXK, T>(m.law.C * A).transpose()), Matrix<NY, NXK, T>(M.transpose()), m.law.Ts);
    if (!checked.success) {
        return refused<Filter>(checked.status);
    }
    Filter out{.sys = m.law, .M = M, .e = checked.e};
    out.L = A * M;
    return set_status(out, DesignStatus::ok);
}

} // namespace detail
} // namespace design
} // namespace damp
