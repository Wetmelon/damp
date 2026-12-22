// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pole_placement.hpp
 * @brief State-feedback pole placement: the kernels behind design::state_feedback's Poles, the
 *        placed filter of design::observer, and matlab::place / acker
 *
 * @defgroup pole_placement Robust pole placement
 * @brief Placement of any spectrum in any admissible Jordan structure, the eigenvectors of several inputs kept apart
 *
 * For a controllable pair (A, B) and a desired closed-loop spectrum, find a
 * state-feedback gain K such that the eigenvalues of (A − B·K) equal the desired
 * poles. The gain follows from the closed loop's eigenvectors V, K = −W·V⁻¹, and with several
 * inputs they are free within a subspace of NU dimensions each (Klein & Moore, 1977). That
 * freedom goes to the condition number of V, which bounds how far the placed poles move with A, B,
 * and K. Each eigenvector is first picked farthest from those before it, then re-chosen in turn,
 * given the others, while ‖V⁻¹‖_F falls (separate_eigenvectors). The poles are exact however far
 * the sweeps run: that takes only an invertible V.
 *
 * A pole repeated more times than its eigenvectors allow goes on as Jordan chains, the shortest
 * that the pair (A, B) admits, or in the structure JordanPoles gives. JordanPoles also asks for
 * the searched objectives (search_eigenvectors).
 *
 * Everything here is design::detail: the gain alone is not a law. A law placed at a spectrum is
 * design::state_feedback(sys, [Ts,] Poles{…}, opts…), the same placement on the law's model, with
 * every option of an LQ design (a target, limits, integrators, a filter, a disturbance model,
 * delays), which runs as LQR, LQI, LQG, or LQGI. A filter placed at its error poles is
 * design::observer(plant, [Ts,] ObserverPoles{p, …}). MATLAB®'s bare gain is matlab::place or matlab::acker,
 * a PlaceResult, which no runtime takes.
 *
 * ## Time domain
 *
 * The kernels take the plant as a StateSpace, and the domain follows it:
 *
 * | Call | Plant | Poles | Gain |
 * |------|-------|-------|------|
 * | `detail::place(sys, poles)` | continuous (`sys.Ts == 0`) | s-plane | continuous K for ẋ = (A − BK)x |
 * | `detail::place(sys, poles)` | discrete (`sys.Ts > 0`) | z-plane | discrete K for x⁺ = (A − BK)x |
 * | `detail::place(sys, poles, Ts)` | continuous, sampled at Ts | s-plane | discrete K on the ZOH model, poles mapped by z = e^{s·Ts} |
 *
 * A trailing `Ts` only means "this continuous plant, sampled at Ts". A discrete plant
 * with a trailing `Ts` is refused (DesignStatus::invalid_sample_time), so a discrete
 * model is never discretized a second time.
 *
 * @see "Robust pole assignment in linear state feedback" (Kautsky, Nichols & Van Dooren, 1985),
 *      Int. J. Control 41(5), https://doi.org/10.1080/00207178508933420
 * @see "Eigenvalue-generalized eigenvector assignment with state feedback" (Klein & Moore, 1977)
 */

#include "damp/backend.hpp"
#include "damp/design/poles.hpp"
#include "damp/design/stability.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

namespace design {

/**
 * @struct PlaceResult
 * @brief Pole-placement design result: the gain K, the achieved closed-loop poles e, and Ts
 *
 * The bare gain, what matlab::place and matlab::acker return: a law placed at the same poles,
 * which a runtime runs, is design::state_feedback(sys, [Ts,] Poles{…}, opts…)
 * (`static constinit Law<kRes, float> law;`).
 * `e` holds eig(A − BK) computed from the gain, not the requested poles; `Ts` is the law's
 * sample time (0 for a continuous gain).
 *
 * @tparam NX Number of states
 * @tparam NU Number of inputs
 * @tparam T  Scalar type
 */
template<size_t NX, size_t NU, typename T = double>
struct [[nodiscard]] PlaceResult {
    Matrix<NU, NX, T>                 K{};                                 ///< The gain: u = −Kx
    damp::array<damp::complex<T>, NX> e{};                                 ///< Achieved closed-loop poles, eig(A − BK)
    bool                              success{false};                      ///< status == DesignStatus::ok
    DesignStatus                      status{DesignStatus::not_converged}; ///< ok, or why the design failed
    T                                 Ts{0};                               ///< Sample time of the law: 0 continuous, > 0 discrete

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Whether the design succeeded and the closed loop is stable: every pole inside the unit circle (Ts > 0) or in the left half plane (Ts = 0). */
    [[nodiscard]] constexpr bool is_stable() const {
        if (!success) {
            return false;
        }
        for (size_t i = 0; i < NX; ++i) {
            if ((Ts > T{0}) ? (e[i].abs() >= T{1}) : (e[i].real() >= T{0})) {
                return false;
            }
        }
        return true;
    }

    template<typename U>
    constexpr PlaceResult<NX, NU, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief Relative tolerance of the pole tests below: 64·ε, so a verdict does not depend on the units. */
template<typename T>
[[nodiscard]] constexpr T pole_rel_tol() {
    return T{64} * eps<T>();
}

/** @brief a and b are the same requested eigenvalue: |a − b| ≤ 64·ε·max(|a|, |b|). */
template<typename T>
[[nodiscard]] constexpr bool same_eigenvalue(damp::complex<T> a, damp::complex<T> b) {
    return damp::abs(a - b) <= (pole_rel_tol<T>() * damp::max(damp::abs(a), damp::abs(b)));
}

/**
 * @brief a and b are one cluster: |a − b| ≤ √ε·max(|a|, |b|)
 *
 * Closer than this, a single-input eigenvector basis loses half the digits, and the computed
 * closed-loop eigenvalues spread as a Jordan chain's do.
 */
template<typename T>
[[nodiscard]] constexpr bool same_cluster(damp::complex<T> a, damp::complex<T> b) {
    return damp::abs(a - b) <= (damp::sqrt(eps<T>()) * damp::max(damp::abs(a), damp::abs(b)));
}

/** @brief λ is a real pole: |Im λ| ≤ 64·ε·|λ|. */
template<typename T>
[[nodiscard]] constexpr bool is_real_pole(damp::complex<T> lam) {
    return damp::abs(lam.imag()) <= (pole_rel_tol<T>() * damp::abs(lam));
}

/** @brief Every pole is real (is_real_pole). */
template<size_t N, typename T>
[[nodiscard]] constexpr bool all_real_poles(const damp::array<damp::complex<T>, N>& poles) {
    for (size_t i = 0; i < N; ++i) {
        if (!is_real_pole(poles[i])) {
            return false;
        }
    }
    return true;
}

/** @brief true if two requested poles are one cluster (same_cluster), equal ones included: with one input their eigenvectors are nearly parallel. */
template<size_t NX, typename T>
[[nodiscard]] constexpr bool has_clustered_poles(const damp::array<damp::complex<T>, NX>& poles) {
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = i + 1; j < NX; ++j) {
            if (same_cluster(poles[j], poles[i])) {
                return true;
            }
        }
    }
    return false;
}

/** @brief Every requested pole is finite. */
template<size_t N, typename T>
[[nodiscard]] constexpr bool finite_poles(const damp::array<damp::complex<T>, N>& poles) {
    for (size_t i = 0; i < N; ++i) {
        if (!damp::isfinite(poles[i].real()) || !damp::isfinite(poles[i].imag())) {
            return false;
        }
    }
    return true;
}

/** @brief The time domain of a loop of sample time @p Ts: continuous at 0. */
template<typename T>
[[nodiscard]] constexpr TimeDomain domain_of(T Ts) {
    return (Ts > T{0}) ? TimeDomain::discrete : TimeDomain::continuous;
}

/** @brief How far λ is inside the stability region of @p domain: 1 − |λ| discrete, −Re λ continuous. */
template<typename T>
[[nodiscard]] constexpr T stability_margin(damp::complex<T> lam, TimeDomain domain) {
    return (domain == TimeDomain::discrete) ? (T{1} - lam.abs()) : -lam.real();
}

/** @brief on_boundary_band of the closed loop @p Acl in @p domain: the roundoff of computing its eigenvalues. */
template<size_t NX, typename T>
[[nodiscard]] constexpr T stability_band(const Matrix<NX, NX, T>& Acl, TimeDomain domain) {
    const T norm = balanced_norm(Acl);
    return (domain == TimeDomain::discrete) ? on_boundary_band<TimeDomain::discrete, NX>(norm) : on_boundary_band<TimeDomain::continuous, NX>(norm);
}

/**
 * @brief The share by which a placed loop may miss its request (meets_request): 5%
 *
 * Nearly every random placement in double is within 0.1% or past 10%. In float, and on a very stiff
 * plant, the misses fill the range between.
 */
template<typename T>
inline constexpr T kPlacedShare = static_cast<T>(0.05);

/**
 * @brief The loop with its poles at @p found responds as the one with them at @p asked, within kPlacedShare
 *
 * With @f$ \varphi @f$ the loop's characteristic polynomial and @f$ \varphi^\star @f$ the requested one,
 * @f$ |\varphi/\varphi^\star - 1| @f$ on the stability boundary, at two frequencies of each requested pole:
 * the imaginary part and the rate |p|. A pole apart from the others is then judged on its miss
 * relative to its distance to the boundary, in continuous time or in discrete time alike: the poles are
 * given about s = 0 or z = 1, so a pole near z = 1 is judged on z − 1. Poles that are repeated or close
 * need no rule of their own: rounding spreads m of them by ε^{1/m} and leaves their polynomial, and so the
 * loop's response, as it was. A factor s − p counts as at least a tenth of |p|: the damping of a pole below
 * ζ = 0.1 is judged on the pole's size, as rounding moves it by a share of that.
 *
 * @param found  The loop's poles about s = 0 or z = 1, in the order of @p asked
 * @param asked  The requested poles about s = 0 or z = 1
 * @param domain Which of the two
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr bool meets_request(const damp::array<damp::complex<T>, NX>& found, const damp::array<damp::complex<T>, NX>& asked, TimeDomain domain) {
    using Cplx = damp::complex<T>;
    for (const Cplx& pole : asked) {
        for (const T rate : {damp::abs(pole.imag()), damp::abs(pole)}) {
            const T    chord = damp::min(rate, T{2}); // of the unit circle, from z = 1
            const Cplx s = (domain == TimeDomain::discrete) ? Cplx{-chord * chord / T{2}, chord * damp::sqrt(T{1} - (chord * chord / T{4}))} : Cplx{T{0}, rate};
            Cplx       loop{T{1}};
            Cplx       request{T{1}};
            for (size_t k = 0; k < NX; ++k) {
                const T size = damp::max(damp::abs(s - asked[k]), damp::abs(asked[k]) / T{10});
                if (size > T{0}) { // 0 for an integrator asked for, at its own frequency
                    loop *= (s - found[k]) / size;
                    request *= (s - asked[k]) / size;
                }
            }
            const T miss = damp::abs(loop - request);
            if (!damp::isfinite(miss) || miss > kPlacedShare<T>) {
                return false;
            }
        }
    }
    return true;
}

/**
 * @brief Certificate: eig(A − B·K) matches the requested poles
 *
 * Each requested pole claims the nearest unclaimed eigenvalue, and three tests hold it to the request:
 *
 * - The miss is one that rounding explains: within 64·NX·ε^{1/(m+1)}·(‖A‖ + ‖B‖‖K‖), m the number of
 *   requested poles in its cluster (same_cluster, itself included): a repeat, or poles too close for the
 *   eigensolver to tell apart from one. The exponent leaves room for the ε^{1/m} spread of a Jordan
 *   chain of order m and for an ill-conditioned eigenvector basis.
 * - An eigenvalue claimed by a stable pole is stable, farther inside than the roundoff of computing it
 *   (stability_band), as that room can reach past the stability boundary.
 * - The loop is the one asked for to a few percent (meets_request), as that room grows with ‖K‖: a mode
 *   that B reaches only by rounding, or one far slower than the plant's fastest, could otherwise come
 *   out anywhere (#639). Nor may ε‖B‖‖K‖, what the last digit of B·K moves the loop by, pass that share
 *   of the fastest rate asked for: a gain that size meets a request by chance.
 *
 * The eigenvalues are those of A − B·K as it is formed. Its rounding is that of B·K, which can move the
 * poles of a sound loop with a large gain, so where they miss they are computed once more, from
 * Qᵀ(A − c·I)Q − R(K·Q) with B = QR and c the mean of A's diagonal: the gain is then in the first NU rows
 * alone, which balancing scales down, and the poles of a fast-sampled loop keep their digits about z = 1.
 * A gain that misses both ways, an eigensolver that does not converge, or a non-finite gain fails.
 *
 * @return the eigenvalues, which are the placed loop's poles, or damp::nullopt when they miss
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<damp::array<damp::complex<T>, NX>> matched_poles(
    const Matrix<NX, NX, T>&                 A,
    const Matrix<NX, NU, T>&                 B,
    const Matrix<NU, NX, T>&                 K,
    const damp::array<damp::complex<T>, NX>& poles,
    TimeDomain                               domain
) {
    using Placed = damp::array<damp::complex<T>, NX>;
    const T moved = B.norm() * K.norm();
    const T size = A.norm() + moved;
    const T rest = (domain == TimeDomain::discrete) ? T{1} : T{0}; // z = 1 or s = 0
    Placed  asked{};
    T       rate{0};
    for (size_t i = 0; i < NX; ++i) {
        asked[i] = poles[i] - rest;
        rate = damp::max(rate, damp::abs(asked[i]));
    }
    if (!damp::isfinite(size) || (rate > T{0} && eps<T>() * moved > kPlacedShare<T> * rate)) {
        return damp::nullopt; // the last digit of B·K alone moves the loop by that much
    }
    const auto certified = [&](const Matrix<NX, NX, T>& loop, T center) -> damp::optional<Placed> { // loop = A − B·K − center·I, in some basis
        const auto ev = mat::compute_eigenvalues(loop);
        if (!ev.success) {
            return damp::nullopt;
        }
        const T               band = stability_band(loop, domain);
        Placed                achieved{};
        Placed                found{}; // about rest, in the order of the request
        damp::array<bool, NX> claimed{};
        for (size_t i = 0; i < NX; ++i) {
            size_t m = 0;
            size_t best = NX;
            T      best_d = T{0};
            for (size_t j = 0; j < NX; ++j) {
                m += static_cast<size_t>(same_cluster(poles[j], poles[i]));
                const auto at = ev.values[j] + (center - rest);
                const T    d = damp::abs(at - asked[i]);
                if (!claimed[j] && (best == NX || d < best_d)) {
                    best = j;
                    best_d = d;
                    found[i] = at;
                }
            }
            const T tol = T{64} * static_cast<T>(NX) * size * damp::exp(damp::log(eps<T>()) / static_cast<T>(m + 1));
            if (best == NX || !(best_d <= tol)) {
                return damp::nullopt;
            }
            achieved[best] = ev.values[best] + center;
            if (stability_margin(poles[i], domain) > T{0} && !(stability_margin(achieved[best], domain) > band)) {
                return damp::nullopt; // a stable pole asked, an unstable loop: within the tolerance and no use
            }
            claimed[best] = true;
        }
        return meets_request(found, asked, domain) ? damp::optional<Placed>(achieved) : damp::nullopt;
    };
    if (const auto e = certified(Matrix<NX, NX, T>(A - (B * K)), T{0})) {
        return e;
    }
    const auto        qr = mat::full_qr(B);
    const T           center = A.trace() / static_cast<T>(NX);
    Matrix<NX, NX, T> centered = A;
    for (size_t i = 0; i < NX; ++i) {
        centered(i, i) -= center;
    }
    return certified(Matrix<NX, NX, T>((qr.Q.transpose() * centered * qr.Q) - (qr.R * (K * qr.Q))), center);
}

/**
 * @brief Single-input gain from the requested characteristic polynomial (Ackermann)
 *
 * @f$ K = e_n^T\,\mathcal{C}^{-1}\,\varphi(A) @f$ with @f$ \varphi(A) = \prod_i (A - p_i I) @f$ and
 * 𝒞 the controllability matrix; @f$ e_n^T\mathcal{C}^{-1} @f$ is a solve with 𝒞ᵀ. All of it is evaluated
 * about the mean c of A's diagonal and in the time unit where every entry and pole is at most 1,
 * A′ = (A − c·I)/α and pᵢ′ = (pᵢ − c)/α, K = α·K′: the shift moves no entry of @f$ e_n^T\mathcal{C}^{-1} @f$,
 * and the rank test on 𝒞′ does not depend on the time unit. On a sampled plant, A ≈ I + Ts·A_c with
 * its poles near 1, that keeps the digits the powers of A and the coefficients of φ cancel: an ADRC's
 * gains come out to a few ε, where they lost up to all of float's digits. nullopt if 𝒞′ is
 * numerically rank-deficient (mat::rank): a mode that B reaches only below roundoff would need a gain
 * of order 1/ε. The imaginary part of the product is dropped, so a set that is not conjugate-closed
 * gives a gain that misses it (and fails matched_poles).
 *
 * @see "Der Entwurf linearer Regelungssysteme im Zustandsraum" (Ackermann, 1972)
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<1, NX, T>> ackermann_gain(
    const Matrix<NX, NX, T>&                 A,
    const Matrix<NX, 1, T>&                  B,
    const damp::array<damp::complex<T>, NX>& poles
) {
    using Cplx = damp::complex<T>;
    T center{0};
    for (size_t i = 0; i < NX; ++i) {
        center += A(i, i) / static_cast<T>(NX);
    }
    Matrix<NX, NX, T> As = A;
    T                 alpha{0};
    for (size_t i = 0; i < NX; ++i) {
        As(i, i) -= center;
        alpha = damp::max(alpha, damp::abs(poles[i] - Cplx{center}));
        for (size_t j = 0; j < NX; ++j) {
            alpha = damp::max(alpha, damp::abs(As(i, j)));
        }
    }
    if (!damp::finite_positive(alpha)) {
        alpha = T{1};
    }
    const T inv_alpha = T{1} / alpha;
    As = As * inv_alpha;
    const Matrix<NX, NX, T> Co = stability::controllability_matrix(As, B);
    if (mat::rank(Co) < NX) {
        return damp::nullopt;
    }
    Matrix<NX, 1, T> en{};
    en(NX - 1, 0) = T{1};
    const auto y = mat::solve(Matrix<NX, NX, T>(Co.transpose()), en); // yᵀ = e_nᵀ𝒞′⁻¹
    if (!y) {
        return damp::nullopt;
    }
    const Matrix<NX, NX, Cplx> Ac = damp::as<Cplx>(As);
    Matrix<1, NX, Cplx>        row = damp::as<Cplx>(Matrix<1, NX, T>(y->transpose())); // yᵀ·φ′(A′), a factor at a time
    for (size_t i = 0; i < NX; ++i) {
        row = Matrix<1, NX, Cplx>((row * Ac) - (row * ((poles[i] - Cplx{center}) * inv_alpha)));
    }
    return Matrix<1, NX, T>(mat::transform(row, [](const Cplx& z) { return z.real(); }) * alpha);
}

/**
 * @brief The poles of a gain or a filter to place, in the plant's scalar, with the Jordan structure
 *        asked of them
 *
 * @tparam N The poles: the gain's or the filter's, to which the design adds 0 for the delay states
 */
template<size_t N, typename T>
struct PlacedPoles {
    static constexpr size_t listed = N; ///< The poles it lists

    damp::array<damp::complex<T>, N> poles{};                               ///< The poles listed, in the time domain of the plant
    damp::array<size_t, N>           chain{};                               ///< The Jordan chain each pole belongs to, numbered from 1; 0: the design chooses the least defective structure of that pole
    JordanObjective                  objective{JordanObjective::Separated}; ///< What the free part of the eigenvectors is spent on
    T                                objective_weight{1};                   ///< Weight of the objective against ‖K‖² in [0, 1]
    bool                             counted{true};                         ///< The blocks given add up to N
};

/** @brief The blocks of @p spec (JordanPoles or ObserverJordanPoles) as the @p N poles the design places; `counted` is false when they add up to another number. */
template<size_t N, typename T, typename Spec>
[[nodiscard]] constexpr PlacedPoles<N, T> placed_blocks(const Spec& spec) {
    PlacedPoles<N, T> out{};
    size_t            k = 0;
    size_t            chain = 0;
    for (const auto& block : spec.blocks) {
        ++chain;
        for (size_t l = 0; l < block.size && k <= N; ++l, ++k) { // one past N says too many, whatever the size
            if (k < N) {
                out.poles[k] = damp::complex<T>(block.eigenvalue);
                out.chain[k] = chain;
            }
        }
    }
    out.counted = (k == N);
    out.objective = spec.objective;
    out.objective_weight = static_cast<T>(spec.objective_weight);
    return out;
}

/** @brief The same multiset of sizes: the first n entries of a and b, in any order. */
template<size_t N>
[[nodiscard]] constexpr bool same_block_orders(const damp::array<size_t, N>& a, const damp::array<size_t, N>& b, size_t n) {
    for (size_t i = 0; i < n && i < N; ++i) {
        size_t in_a = 0;
        size_t in_b = 0;
        for (size_t j = 0; j < n && j < N; ++j) {
            in_a += static_cast<size_t>(a[j] == a[i]);
            in_b += static_cast<size_t>(b[j] == a[i]);
        }
        if (in_a != in_b) {
            return false;
        }
    }
    return true;
}

/**
 * @brief The eigenvectors a pole λ allows, and the map to the next vector of a Jordan chain
 *
 * A closed-loop eigenvector x at λ with u = −K·x solves [A − λI, B]·[x; u] = 0: x = X·k, u = U·k
 * for a k of NU entries, X with orthonormal columns. A chain goes on from x with the solution of
 * [A − λI, B]·[x⁺; u⁺] = c·x: x⁺ = X·k + Mx·x and u⁺ = U·k + Mu·x, with Mx's range orthogonal to
 * X's. The scale c, a power of two, puts Mx near norm 1, so a chain's vectors stay of one size
 * whatever the unit of time (x⁺ is of size |x|/|A − λI| at c = 1).
 */
template<size_t NX, size_t NU, typename E>
struct Eigenspace {
    E                 lambda{};        ///< The pole (Im λ ≥ 0)
    size_t            multiplicity{0}; ///< How often it is placed
    bool              pair{false};     ///< Placed with its conjugate
    Matrix<NX, NU, E> X{};             ///< The eigenvectors, orthonormal columns
    Matrix<NU, NU, E> U{};             ///< Their inputs
    Matrix<NX, NX, E> Mx{};            ///< The next chain vector per unit of the last (multiplicity > 1)
    Matrix<NU, NX, E> Mu{};            ///< Its input
};

/**
 * @brief The Eigenspace of λ, from one QR factorization of [A − λI, B]ᴴ
 *
 * Reachability gives the pencil full row rank at every λ, an eigenvalue of A included, so its
 * kernel and right inverse need no special case. The columns of B are scaled to A − λI by powers
 * of two first, so inputs in small or large units cost no digits.
 *
 * @return nullopt when the pencil loses rank (λ is a mode the inputs do not reach)
 * @see "Eigenvalue-generalized eigenvector assignment with state feedback" (Klein & Moore, 1977)
 */
template<typename E, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<Eigenspace<NX, NU, E>> eigenspace_at(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, E lambda, size_t multiplicity) {
    constexpr size_t     NS = NX + NU;
    Matrix<NS, NX, E>    SH{};
    const T              size = A.norm() + damp::abs(lambda);
    damp::array<int, NU> e{};
    for (size_t c = 0; c < NU; ++c) {
        const T col = mat::detail::scaled_norm2<T>(NX, [&](size_t i) { return damp::abs(B(i, c)); });
        e[c] = mat::detail::binary_exponent(size) - mat::detail::binary_exponent(col);
        for (size_t i = 0; i < NX; ++i) {
            SH(NX + c, i) = E{mat::detail::scale_by_pow2(B(i, c), e[c])};
        }
    }
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            SH(j, i) = damp::conj(E{A(i, j)} - ((i == j) ? lambda : E{0}));
        }
    }
    const auto              qr = mat::full_qr(SH);
    Eigenspace<NX, NU, E>   out{.lambda = lambda, .multiplicity = multiplicity};
    const Matrix<NX, NU, E> Nx = mat::block<NX, NU>(qr.Q, 0, NX);
    const Matrix<NU, NU, E> Nu = mat::block<NU, NU>(qr.Q, NX, NX);
    const auto              thin = mat::qr_decompose(Nx);
    const auto              Ut = mat::solve(Matrix<NU, NU, E>(thin.R.transpose()), Matrix<NU, NU, E>(Nu.transpose())); // U·R = N_u
    if (!Ut) {
        return damp::nullopt;
    }
    out.X = thin.Q;
    out.U = Ut->transpose();
    if (multiplicity > 1) {
        const auto MH = mat::solve(Matrix<NX, NX, E>(mat::block<NX, NX>(qr.R, 0, 0)), Matrix<NS, NX, E>(mat::block<NS, NX>(qr.Q, 0, 0)).conjugate_transpose());
        if (!MH) {
            return damp::nullopt;
        }
        const Matrix<NS, NX, E> M = MH->conjugate_transpose();
        const Matrix<NX, NX, E> Mx = mat::block<NX, NX>(M, 0, 0);
        const Matrix<NU, NX, E> in_space = out.X.conjugate_transpose() * Mx;
        out.Mx = Mx - (out.X * in_space);
        out.Mu = Matrix<NU, NX, E>(mat::block<NU, NX>(M, NX, 0)) - (out.U * in_space);
        const int unit = -mat::detail::binary_exponent(out.Mx.norm()); // any multiple of x continues its chain
        mat::detail::scale_entries(out.Mx, unit);
        mat::detail::scale_entries(out.Mu, unit);
    }
    for (size_t r = 0; r < NU; ++r) { // back to B's own units: u = 2^e·u_scaled
        for (size_t c = 0; c < NU; ++c) {
            out.U(r, c) = mat::detail::scale_by_pow2(out.U(r, c), e[r]);
        }
        for (size_t c = 0; c < NX; ++c) {
            out.Mu(r, c) = mat::detail::scale_by_pow2(out.Mu(r, c), e[r]);
        }
    }
    return out;
}

/**
 * @brief The eigenvector structure of a placed loop: one vector per pole with Im λ ≥ 0, each a
 *        parameter k away from its Eigenspace
 *
 * V·Λ = A·V + B·W with Λ the Jordan form, so K = −W·V⁻¹ places it whatever the parameters, as long
 * as V is invertible. The parameters are what a placement with several inputs is free to choose.
 *
 * @tparam E T for a real spectrum, damp::complex<T> for one with pairs, whose conjugate vectors fill
 *           the columns beside their own
 */
template<size_t NX, size_t NU, typename E>
struct Eigenstructure {
    static constexpr size_t kParts = damp::is_floating_point_v<E> ? 1 : 2; ///< A parameter entry's real numbers
    static constexpr size_t kMaxFlat = kParts * NU * NX;                   ///< The most real numbers the parameters are
    using Flat = damp::array<scalar_type_t<E>, kMaxFlat>;                  ///< The parameters as real numbers, kParts·NU a vector

    damp::array<Eigenspace<NX, NU, E>, NX> space{};    ///< One per distinct pole
    size_t                                 spaces{0};  ///< How many
    damp::array<size_t, NX>                of{};       ///< Vector p's Eigenspace
    damp::array<size_t, NX>                after{};    ///< The vector p follows in its chain, NX for an eigenvector
    damp::array<size_t, NX>                column{};   ///< Vector p's column of V (a pair's conjugate is the next one)
    damp::array<Matrix<NU, 1, E>, NX>      k{};        ///< Vector p's parameter
    damp::array<bool, NX>                  alone{};    ///< Vector p is an eigenvector no chain goes on from
    size_t                                 vectors{0}; ///< How many vectors
    size_t                                 columns{0}; ///< Columns of V they fill
    damp::array<size_t, NU>                degrees{};  ///< Degrees of the loop's invariant polynomials, the largest first: the i-th takes the i-th longest chain of every pole

    /** @brief The parameters a search moves, as real numbers. */
    [[nodiscard]] constexpr Flat flat() const {
        Flat theta{};
        for (size_t p = 0; p < vectors; ++p) {
            for (size_t r = 0; r < NU; ++r) {
                const size_t at = ((p * NU) + r) * kParts;
                if constexpr (kParts == 1) {
                    theta[at] = k[p](r, 0);
                } else {
                    theta[at] = k[p](r, 0).real();
                    theta[at + 1] = k[p](r, 0).imag();
                }
            }
        }
        return theta;
    }

    /** @brief The parameters back from @p theta: a real pole's vector stays real, and so does K. */
    [[nodiscard]] constexpr damp::array<Matrix<NU, 1, E>, NX> parameters(const Flat& theta) const {
        damp::array<Matrix<NU, 1, E>, NX> out{};
        for (size_t p = 0; p < vectors; ++p) {
            for (size_t r = 0; r < NU; ++r) {
                const size_t at = ((p * NU) + r) * kParts;
                if constexpr (kParts == 1) {
                    out[p](r, 0) = theta[at];
                } else {
                    out[p](r, 0) = E{theta[at], space[of[p]].pair ? theta[at + 1] : scalar_type_t<E>{0}};
                }
            }
        }
        return out;
    }

    /** @brief V and W for the parameters @p ks: linear in them. */
    constexpr void assemble(const damp::array<Matrix<NU, 1, E>, NX>& ks, Matrix<NX, NX, E>& V, Matrix<NU, NX, E>& W) const {
        for (size_t p = 0; p < vectors; ++p) {
            assemble_vector(p, ks[p], V, W);
        }
    }

    /** @brief Vector p's columns of V and W, those of the vector it follows written already. */
    constexpr void assemble_vector(size_t p, const Matrix<NU, 1, E>& kp, Matrix<NX, NX, E>& V, Matrix<NU, NX, E>& W) const {
        const auto&      s = space[of[p]];
        Matrix<NX, 1, E> x = s.X * kp;
        Matrix<NU, 1, E> u = s.U * kp;
        if (after[p] < NX) {
            const Matrix<NX, 1, E> last = vector_of(V, after[p]);
            x = Matrix<NX, 1, E>(x + (s.Mx * last));
            u = Matrix<NU, 1, E>(u + (s.Mu * last));
        }
        write(V, p, x);
        write(W, p, u);
    }

    /** @brief Vector p, from its column of @p V. */
    constexpr Matrix<NX, 1, E> vector_of(const Matrix<NX, NX, E>& V, size_t p) const {
        Matrix<NX, 1, E> x{};
        for (size_t i = 0; i < NX; ++i) {
            x(i, 0) = V(i, column[p]);
        }
        return x;
    }

    /** @brief Vector p into its column of @p M, its conjugate into the next for a pair. */
    template<size_t R>
    constexpr void write(Matrix<R, NX, E>& M, size_t p, const Matrix<R, 1, E>& v) const {
        for (size_t i = 0; i < R; ++i) {
            M(i, column[p]) = v(i, 0);
            if (space[of[p]].pair) {
                M(i, column[p] + 1) = damp::conj(v(i, 0));
            }
        }
    }
};

/** @brief An orthonormal basis of the vectors chosen so far, which the next one is picked away from. */
template<size_t NX, typename E>
struct ChosenSpan {
    Matrix<NX, NX, E> Q{};     ///< Orthonormal columns
    size_t            size{0}; ///< How many

    /** @brief The part of each column of @p v outside the span, by two Gram–Schmidt passes. */
    template<size_t C>
    constexpr Matrix<NX, C, E> outside(Matrix<NX, C, E> v) const {
        for (int pass = 0; pass < 2; ++pass) {
            for (size_t q = 0; q < size; ++q) {
                for (size_t c = 0; c < C; ++c) {
                    E dot{0};
                    for (size_t i = 0; i < NX; ++i) {
                        dot += damp::conj(Q(i, q)) * v(i, c);
                    }
                    for (size_t i = 0; i < NX; ++i) {
                        v(i, c) -= dot * Q(i, q);
                    }
                }
            }
        }
        return v;
    }

    /** @brief Adds @p v, unless it is already in the span. */
    constexpr void add(const Matrix<NX, 1, E>& v) {
        const Matrix<NX, 1, E> rest = outside(v);
        const auto             n = rest.norm();
        if (size < NX && n > scalar_type_t<E>{0}) {
            for (size_t i = 0; i < NX; ++i) {
                Q(i, size) = rest(i, 0) / n;
            }
            ++size;
        }
    }

    /** @brief How far @p v (and its conjugate, for a @p pair) is from the span: the length outside it per unit of v, or for a pair the root of the area the two leave outside. */
    [[nodiscard]] constexpr scalar_type_t<E> distance(const Matrix<NX, 1, E>& v, bool pair) const {
        using T = scalar_type_t<E>;
        const T size_v = v.norm();
        if (!(size_v > T{0})) {
            return T{0};
        }
        const Matrix<NX, 1, E> a = outside(v);
        const T                na = a.norm() / size_v;
        if (!pair) {
            return na;
        }
        ChosenSpan with = *this;
        with.add(v);
        const Matrix<NX, 1, E> b = mat::transform(v, [](const E& z) { return damp::conj(z); });
        return damp::sqrt(na * (with.outside(b).norm() / size_v));
    }
};

/** @brief An eigenvector picked away from a span: its parameter and its distance (ChosenSpan::distance). */
template<size_t NU, typename E>
struct FarthestEigenvector {
    Matrix<NU, 1, E> k{};         ///< x = X·k, of unit length
    scalar_type_t<E> distance{0}; ///< From the span
};

/**
 * @brief The eigenvector of @p s farthest from @p span, and its distance
 *
 * For a real pole, the direction of X the span covers least, by one power step from the best
 * column. For a pair the vector must leave its own conjugate too (a real one would not), so the
 * columns of X and their sums cᵢ + i·cⱼ are compared.
 *
 * The head of a chain of @p length vectors is judged by the last one it leads to, Mx^(length−1)·X·k,
 * and by that vector's length outside the span: a head whose chain ends early (Mx·x = 0 at a pole
 * the state x is uncoupled at) leads to a zero one.
 */
template<size_t NX, size_t NU, typename E>
[[nodiscard]] constexpr FarthestEigenvector<NU, E> farthest_eigenvector(const Eigenspace<NX, NU, E>& s, const ChosenSpan<NX, E>& span, size_t length = 1) {
    using T = scalar_type_t<E>;
    Matrix<NX, NU, E> last = s.X;
    for (size_t l = 1; l < length; ++l) {
        last = Matrix<NX, NU, E>(s.Mx * last);
    }
    Matrix<NU, 1, E> best{};
    T                far = T{-1};
    const auto       consider = [&](const Matrix<NU, 1, E>& k) {
        const Matrix<NX, 1, E> x = last * k;
        const T                d = span.distance(x, s.pair) * ((length > 1) ? x.norm() : T{1});
        if (d > far) {
            far = d;
            best = k;
        }
    };
    for (size_t c = 0; c < NU; ++c) {
        Matrix<NU, 1, E> k{};
        k(c, 0) = E{1};
        consider(k);
        if constexpr (!damp::is_floating_point_v<E>) {
            for (size_t j = 0; j < NU && s.pair; ++j) {
                if (j != c) {
                    Matrix<NU, 1, E> both{};
                    both(c, 0) = E{damp::numbers::sqrt2_v<T> / T{2}};
                    both(j, 0) = E{T{0}, damp::numbers::sqrt2_v<T> / T{2}};
                    consider(both);
                }
            }
        }
    }
    if (!s.pair && NU > 1) {
        const Matrix<NX, NU, E> R = span.outside(last);
        const Matrix<NU, 1, E>  k = R.conjugate_transpose() * Matrix<NX, 1, E>(R * best);
        if (const T n = k.norm(); n > T{0}) {
            consider(Matrix<NU, 1, E>(k * E{T{1} / n}));
        }
    }
    return {best, far};
}

/** @brief A distinct pole of a request, with Im λ ≥ 0, and the chains asked at it. */
template<size_t NU, typename T>
struct PlacedPole {
    damp::complex<T>        lambda{};        ///< The pole
    size_t                  multiplicity{0}; ///< How often it is placed
    bool                    pair{false};     ///< Placed with its conjugate
    size_t                  chains{0};       ///< Chains asked, 0: free
    damp::array<size_t, NU> orders{};        ///< Their lengths, the longest first
};

/** @brief The distinct poles of a request, the most repeated first. */
template<size_t NX, size_t NU, typename T>
struct DistinctPoles {
    damp::array<PlacedPole<NU, T>, NX> poles{}; ///< The poles
    size_t                             size{0}; ///< How many
};

/**
 * @copybrief DistinctPoles
 *
 * Each pole listed belongs to one group, the first that takes it, so the multiplicities add up to
 * NX: same_eigenvalue is not transitive, and poles a few ε apart could otherwise count in two.
 * @return nullopt for a pair without its conjugate or with other chains at it, or more chains at a pole than inputs
 */
template<size_t NU, size_t NX, typename T>
[[nodiscard]] constexpr damp::optional<DistinctPoles<NX, NU, T>> distinct_poles(const PlacedPoles<NX, T>& request) {
    damp::array<bool, NX> claimed{};
    const auto            gather = [&request, &claimed](damp::complex<T> lambda, PlacedPole<NU, T>& g) {
        damp::array<size_t, NU> ids{};
        bool                    free = false;
        g.lambda = lambda;
        for (size_t i = 0; i < NX; ++i) {
            if (claimed[i] || !same_eigenvalue(request.poles[i], lambda)) {
                continue;
            }
            claimed[i] = true;
            ++g.multiplicity;
            free = free || request.chain[i] == 0;
            size_t at = 0;
            while (at < g.chains && ids[at] != request.chain[i]) {
                ++at;
            }
            if (at == g.chains && !free) {
                if (g.chains == NU) {
                    return false; // more chains than eigenvectors
                }
                ids[g.chains++] = request.chain[i];
            }
            if (!free) {
                ++g.orders[at];
            }
        }
        g.chains = free ? 0 : g.chains;
        return true;
    };
    DistinctPoles<NX, NU, T> out{};
    for (size_t i = 0; i < NX; ++i) {
        if (claimed[i]) {
            continue;
        }
        const damp::complex<T> lambda = request.poles[i];
        const bool             pair = !is_real_pole(lambda);
        PlacedPole<NU, T>      at{};
        PlacedPole<NU, T>      conjugate{};
        if (!gather((pair && lambda.imag() < T{0}) ? damp::conj(lambda) : lambda, at)) {
            return damp::nullopt;
        }
        if (pair) {
            at.pair = true;
            if (
                !gather(damp::conj(at.lambda), conjugate) || conjugate.multiplicity != at.multiplicity || conjugate.chains != at.chains
                || !same_block_orders(at.orders, conjugate.orders, at.chains)
            ) {
                return damp::nullopt; // a real K mirrors the structure at λ onto λ̄
            }
        }
        size_t to = out.size++; // most repeated first
        for (; to > 0 && out.poles[to - 1].multiplicity < at.multiplicity; --to) {
            out.poles[to] = out.poles[to - 1];
        }
        for (size_t c = 1; c < NU; ++c) { // the longest chain first (the rest are 0)
            for (size_t d = c; d > 0 && at.orders[d - 1] < at.orders[d]; --d) {
                damp::swap(at.orders[d - 1], at.orders[d]);
            }
        }
        out.poles[to] = at;
    }
    return out;
}

/**
 * @brief The structure of the placed loop and a first choice of its eigenvectors, each the farthest
 *        from those before it
 *
 * A pole repeated m times takes up to NU eigenvectors. Where that is not enough, or where fewer
 * are independent of the vectors already chosen, its chains go on: the shortest one whose next
 * vector leaves the span, so the structure is the least defective one the pair (A, B) admits (its
 * controllability indices bound how many chains can be long: Rosenbrock's theorem). Poles given a
 * structure take that one, the longest chain first and each whole before the next, so the order its
 * blocks are listed in does not matter. The most repeated pole is placed first, as it has the least
 * room. Whether the pair admits a structure it was given is for admits_structure to say.
 *
 * @return nullopt for a structure that cannot be: a pair without its conjugate or with other
 *         chains at it, more chains at a pole than inputs, a mode the inputs do not reach
 */
template<typename E, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<Eigenstructure<NX, NU, E>> choose_eigenstructure(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const PlacedPoles<NX, T>& request) {
    const auto distinct = distinct_poles<NU>(request);
    if (!distinct) {
        return damp::nullopt;
    }
    const auto&               groups = distinct->poles;
    Eigenstructure<NX, NU, E> out{};
    ChosenSpan<NX, E>         span{};
    Matrix<NX, NX, E>         V{};
    Matrix<NU, NX, E>         W{};
    out.after.fill(NX);
    const T near = damp::sqrt(eps<T>()); // a vector this close to the span adds nothing to it
    for (size_t g = 0; g < distinct->size; ++g) {
        E lambda{};
        if constexpr (damp::is_floating_point_v<E>) {
            lambda = groups[g].lambda.real();
        } else {
            lambda = groups[g].pair ? groups[g].lambda : E{groups[g].lambda.real(), T{0}};
        }
        const auto space = eigenspace_at<E>(A, B, lambda, groups[g].multiplicity);
        if (!space) {
            return damp::nullopt;
        }
        auto& s = out.space[g];
        s = *space;
        s.pair = groups[g].pair;
        out.spaces = g + 1;

        damp::array<size_t, NU> tail{};   // each chain's last vector
        damp::array<size_t, NU> length{}; // and its length
        size_t                  chains = 0;
        for (size_t t = 0; t < s.multiplicity; ++t) {
            const size_t p = out.vectors++;
            out.of[p] = g;
            out.column[p] = out.columns;
            out.columns += s.pair ? 2 : 1;
            const bool given = groups[g].chains > 0;
            bool       head = given ? (chains == 0 || length[chains - 1] == groups[g].orders[chains - 1]) : (chains < NU);
            if (head) {
                const auto pick = farthest_eigenvector(s, span, given ? groups[g].orders[chains] : 1);
                head = given || chains == 0 || pick.distance > near;
                out.k[p] = pick.k;
            }
            if (head) {
                tail[chains] = p;
                length[chains++] = 1;
                out.alone[p] = true;
            } else {
                out.k[p] = Matrix<NU, 1, E>{};
                size_t to = given ? chains - 1 : chains;
                T      best = T{-1};
                for (size_t c = 0; c < chains && !given; ++c) {
                    const T    far = span.distance(Matrix<NX, 1, E>(s.Mx * out.vector_of(V, tail[c])), s.pair);
                    const bool leaves = far > near;
                    if (to == chains || (leaves && (!(best > near) || length[c] < length[to])) || (!leaves && far > best)) {
                        best = far;
                        to = c;
                    }
                }
                out.after[p] = tail[to];
                out.alone[tail[to]] = false;
                tail[to] = p;
                ++length[to];
            }
            out.assemble_vector(p, out.k[p], V, W);
            const Matrix<NX, 1, E> x = out.vector_of(V, p);
            span.add(x);
            if (s.pair) {
                span.add(mat::transform(x, [](const E& z) { return damp::conj(z); }));
            }
        }
        for (size_t c = 0; c < chains; ++c) {
            size_t longer = 0;
            for (size_t d = 0; d < chains; ++d) {
                longer += static_cast<size_t>(length[d] > length[c] || (length[d] == length[c] && d < c));
            }
            out.degrees[longer] += s.pair ? 2 * length[c] : length[c];
        }
    }
    return out;
}

/** @brief The units a placement works in: x = D·x̃ and u = S·ũ, with D = diag(2^states) and S = diag(2^−inputs). */
template<size_t NX, size_t NU>
struct PlacementUnits {
    damp::array<int, NX> states{}; ///< The exponents of D
    damp::array<int, NU> inputs{}; ///< The exponents of S⁻¹
};

/** @brief (D⁻¹·A·D, D⁻¹·B·S): (A, B) in @p units, exact. */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr stability::detail::BalancedPair<NX, NU, T> in_units(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const PlacementUnits<NX, NU>& units) {
    stability::detail::BalancedPair<NX, NU, T> out{.e = units.states, .A = mat::detail::balanced(A, units.states)};
    for (size_t i = 0; i < NX; ++i) {
        for (size_t c = 0; c < NU; ++c) {
            out.B(i, c) = mat::detail::scale_by_pow2(B(i, c), -units.inputs[c] - units.states[i]);
        }
    }
    return out;
}

/** @brief K = S·K̃·D⁻¹, the gain in the plant's units of @p scaled, placed in @p units. */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NU, NX, T>> gain_in_plant_units(const damp::optional<Matrix<NU, NX, T>>& scaled, const PlacementUnits<NX, NU>& units) {
    if (!scaled) {
        return damp::nullopt;
    }
    Matrix<NU, NX, T> K{};
    for (size_t r = 0; r < NU; ++r) {
        for (size_t c = 0; c < NX; ++c) {
            K(r, c) = mat::detail::scale_by_pow2((*scaled)(r, c), -units.inputs[r] - units.states[c]);
        }
    }
    return K;
}

/** @brief K̃ = S⁻¹·K·D, the gain @p K on the plant in @p units: gain_in_plant_units back. */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr Matrix<NU, NX, T> gain_in_units(const Matrix<NU, NX, T>& K, const PlacementUnits<NX, NU>& units) {
    Matrix<NU, NX, T> scaled{};
    for (size_t r = 0; r < NU; ++r) {
        for (size_t c = 0; c < NX; ++c) {
            scaled(r, c) = mat::detail::scale_by_pow2(K(r, c), units.inputs[r] + units.states[c]);
        }
    }
    return scaled;
}

/** @brief The exponent of a zero entry, or of a path that is not there: below any sum of the exponents of entries. */
inline constexpr int kNoPath = -(1 << 28);

/** @brief mat::detail::binary_exponent of @p x, kNoPath for 0. */
template<typename T>
[[nodiscard]] constexpr int path_exponent(T x) {
    return (x == T{0}) ? kNoPath : mat::detail::binary_exponent(x);
}

/** @brief The path_exponent of each coupling of A, the link j → i at [i][j]; none on the diagonal, which reaches no other state. */
template<size_t NX, typename T>
[[nodiscard]] constexpr damp::array<damp::array<int, NX>, NX> coupling_links(const Matrix<NX, NX, T>& A) {
    damp::array<damp::array<int, NX>, NX> links{};
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            links[i][j] = (i == j) ? kNoPath : path_exponent(A(i, j));
        }
    }
    return links;
}

/**
 * @brief The rate at which A's couplings feed each other: the largest mean exponent of a loop of
 *        @p links, to the nearest integer, kNoPath where no loop closes (a chain of integrators)
 *
 * A change of the states' units cancels around a loop, so the rate is the plant's alone. By Karp's
 * theorem it is @f$ \max_v \min_k (d_n(v) - d_k(v))/(n - k) @f$, with d_k(v) the strongest path of k links to v.
 *
 * @see "A characterization of the minimum cycle mean in a digraph" (Karp, 1978)
 */
template<size_t NX>
[[nodiscard]] constexpr int loop_rate(const damp::array<damp::array<int, NX>, NX>& links) {
    damp::array<damp::array<int, NX>, NX + 1> path{}; // path[k][v]: k links, from any state
    for (size_t k = 1; k <= NX; ++k) {
        path[k].fill(kNoPath);
        for (size_t i = 0; i < NX; ++i) {
            for (size_t j = 0; j < NX; ++j) {
                if (links[i][j] > kNoPath && path[k - 1][j] > kNoPath) {
                    path[k][i] = damp::max(path[k][i], links[i][j] + path[k - 1][j]);
                }
            }
        }
    }
    int rate = kNoPath;
    for (size_t v = 0; v < NX; ++v) {
        if (path[NX][v] == kNoPath) {
            continue;
        }
        int mean = -kNoPath;
        for (size_t k = 0; k < NX; ++k) {
            if (path[k][v] > kNoPath) {
                const int twice = 2 * static_cast<int>(NX - k);
                const int sum = (2 * (path[NX][v] - path[k][v])) + (twice / 2); // sum/twice, rounded down, is the nearest integer
                mean = damp::min(mean, (sum >= 0) ? (sum / twice) : -((twice - 1 - sum) / twice));
            }
        }
        rate = damp::max(rate, mean);
    }
    return rate;
}

/**
 * @brief How far the poles are moved: the exponent of the mean distance from each of @p poles to
 *        the entry of A's diagonal nearest to it that no other took, kNoPath for 0
 *
 * Neither depends on the states' units. On a chain of integrators, continuous or sampled, it is the
 * bandwidth asked, in A's units of time.
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr int pole_rate(const Matrix<NX, NX, T>& A, const damp::array<damp::complex<T>, NX>& poles) {
    damp::array<bool, NX> taken{};
    T                     mean{0};
    for (size_t i = 0; i < NX; ++i) {
        size_t nearest = NX;
        T      best{0};
        for (size_t j = 0; j < NX; ++j) {
            const T d = damp::abs(poles[i] - damp::complex<T>{A(j, j)});
            if (!taken[j] && (nearest == NX || d < best)) {
                nearest = j;
                best = d;
            }
        }
        taken[nearest] = true;
        mean += best / static_cast<T>(NX);
    }
    return path_exponent(mean);
}

/**
 * @brief The units a placement on (A, B) works in: each state in the unit of the strongest path that
 *        reaches it from an input, each input in the unit of the largest entry of its column then
 *
 * A path is the product of its links, each relative to 2^rate, the larger of loop_rate and
 * @p moved, the pole_rate of the poles to place. No loop then makes a path stronger, and the links
 * that carry the inputs through the states are of the size of the distance the poles move, so the
 * vectors of a chain of integrators, 1, λ, λ², …, are of one size whatever the bandwidth. Balancing A
 * alone does not do that: the ends of a chain have no row or no column to balance against.
 *
 * The units come from the plant and the poles alone: other units of the states move every path to a
 * state alike, so (A, B) in the units found is the same pair, bit for bit where the change is by powers of
 * two, and so is the gain, in its units. After any other change the scales, powers of two so that
 * they are exact, may differ by one, and a gain with several inputs is near the first and not equal
 * to it: the scales weigh the eigenvectors it is free to choose.
 *
 * The inputs are taken one after another, each beside those whose states it also reaches, at the
 * median of the scales that would make it as strong as they are at a state. So their units do not count
 * either, but between inputs that share no state: nothing in the plant relates those, and a gain
 * that couples them (a complex pair placed across them) follows their units.
 *
 * A state no input reaches is held to the unit in which it couples into the reached ones at the rate.
 *
 * @see "Balancing a Matrix for Calculation of Eigenvalues and Eigenvectors" (Parlett & Reinsch, 1969)
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr PlacementUnits<NX, NU> reach_units(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, int moved = kNoPath) {
    const auto links = coupling_links(A);
    const int  fastest = damp::max(loop_rate(links), moved);
    const int  rate = (fastest > kNoPath) ? fastest : 0;

    damp::array<damp::array<int, NX>, NU> path{}; // [c][i]: the strongest from input c to state i
    for (size_t c = 0; c < NU; ++c) {
        for (size_t i = 0; i < NX; ++i) {
            path[c][i] = path_exponent(B(i, c));
        }
        for (size_t sweep = 1; sweep < NX; ++sweep) {
            for (size_t i = 0; i < NX; ++i) {
                for (size_t j = 0; j < NX; ++j) {
                    if (path[c][j] > kNoPath && links[i][j] > kNoPath) {
                        path[c][i] = damp::max(path[c][i], path[c][j] + links[i][j] - rate);
                    }
                }
            }
        }
    }

    PlacementUnits<NX, NU> out{};
    out.states.fill(kNoPath);
    damp::array<bool, NU> taken{};
    for (size_t n = 0; n < NU; ++n) {
        size_t next = NU;
        int    scale = 0;
        for (size_t c = 0; c < NU; ++c) {
            damp::array<int, NX> beside{}; // the scales at which it is as strong as the inputs taken, in order
            size_t               shared = 0;
            for (size_t i = 0; i < NX && !taken[c]; ++i) {
                if (path[c][i] > kNoPath && out.states[i] > kNoPath) {
                    size_t at = shared++;
                    for (; at > 0 && beside[at - 1] > out.states[i] - path[c][i]; --at) {
                        beside[at] = beside[at - 1];
                    }
                    beside[at] = out.states[i] - path[c][i];
                }
            }
            if (shared > 0) {
                next = c;
                scale = beside[(shared - 1) / 2];
                break;
            }
            if (next == NU && !taken[c]) {
                next = c; // shares no state with them: taken as it is, once no other does
            }
        }
        taken[next] = true;
        for (size_t i = 0; i < NX; ++i) {
            if (path[next][i] > kNoPath) {
                out.states[i] = damp::max(out.states[i], path[next][i] + scale);
            }
        }
    }

    damp::array<bool, NX> reached{};
    for (size_t i = 0; i < NX; ++i) {
        reached[i] = out.states[i] > kNoPath;
    }
    for (size_t sweep = 1; sweep < NX; ++sweep) {
        for (size_t j = 0; j < NX; ++j) {
            for (size_t i = 0; i < NX && !reached[j]; ++i) {
                if (links[i][j] > kNoPath && out.states[i] > kNoPath) {
                    const int held = out.states[i] + rate - links[i][j];
                    out.states[j] = (out.states[j] > kNoPath) ? damp::min(out.states[j], held) : held;
                }
            }
        }
    }
    for (size_t i = 0; i < NX; ++i) {
        out.states[i] = (out.states[i] > kNoPath) ? out.states[i] : 0;
    }
    for (size_t c = 0; c < NU; ++c) {
        int peak = kNoPath;
        for (size_t i = 0; i < NX; ++i) {
            if (B(i, c) != T{0}) {
                peak = damp::max(peak, path_exponent(B(i, c)) - out.states[i]);
            }
        }
        out.inputs[c] = (peak > kNoPath) ? peak : 0;
    }
    return out;
}

/** @brief admits_structure (below) on @p pair as it is, in the units the placement places in (place_eigenstructure), which may be the caller's, not the reach_units of the pair. */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool admits_structure(const stability::detail::BalancedPair<NX, NU, T>& pair, const damp::array<size_t, NU>& degrees) {
    if (degrees[0] == NX) {
        return true; // one chain at each pole
    }
    const auto found = stability::detail::controllable_subspace(pair.A, pair.B, T{4} * static_cast<T>(NX) * eps<T>());
    size_t     asked = 0;
    for (size_t j = 0; j < NU; ++j) {
        asked += degrees[j];
        size_t indices = NX - found.dim;
        for (size_t stair = 0; stair < NX; ++stair) {
            indices += damp::min(found.stairs[stair], j + 1);
        }
        if (asked < indices) {
            return false;
        }
    }
    return true;
}

/**
 * @brief Whether a gain on (A, B) can give the loop invariant polynomials of these @p degrees, the
 *        largest first (Eigenstructure::degrees)
 *
 * By Rosenbrock's theorem one can where @f$ \deg\psi_1 + \dots + \deg\psi_j \ge \kappa_1 + \dots + \kappa_j @f$
 * for every j, with κ the controllability indices of the pair, the largest first. The ranks
 * @f$ \rho_s @f$ of the staircase's steps give them, @f$ \kappa_1 + \dots + \kappa_j = \sum_s \min(\rho_s, j) @f$
 * (stability::detail::controllable_subspace), whatever the poles.
 *
 * Each rank is read against rounding, 4·NX·ε, in the reach_units, so the states' and inputs'
 * units do not count. The independence of the eigenvectors cannot decide it: with units 10⁴ apart,
 * their rounding alone makes the vectors of an inadmissible structure independent (#496).
 *
 * States the staircase does not reach beyond rounding count to the longest chain, the case that
 * admits the least, so a pair too close to call is refused.
 *
 * @see "State-Space and Multivariable Theory" (Rosenbrock, 1970)
 * @see "The generalized eigenstructure problem in linear system theory" (Van Dooren, 1981)
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool admits_structure(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const damp::array<size_t, NU>& degrees) {
    return admits_structure(in_units(A, B, reach_units(A, B)), degrees);
}

/** @brief Replaces column @p c of V by @p x in P = V⁻¹ (Sherman–Morrison). @return false, with P spoiled, where V would lose rank. */
template<size_t NX, typename E>
[[nodiscard]] constexpr bool replace_column(Matrix<NX, NX, E>& P, size_t c, const Matrix<NX, 1, E>& x) {
    using T = scalar_type_t<E>;
    const Matrix<NX, 1, E> y = P * x;
    if (!(damp::abs(y(c, 0)) > eps<T>() * y.norm())) {
        return false;
    }
    for (size_t j = 0; j < NX; ++j) {
        P(c, j) = P(c, j) / y(c, 0);
    }
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX && i != c; ++j) {
            P(i, j) -= y(i, 0) * P(c, j);
        }
    }
    return true;
}

/** @brief The parameter k of the unit x = X·k nearest to row @p c of P = V⁻¹, the direction orthogonal to every column of V but c; nullopt where X holds none of it. */
template<size_t NX, size_t NU, typename E>
[[nodiscard]] constexpr damp::optional<Matrix<NU, 1, E>> nearest_parameter(const Matrix<NX, NU, E>& X, const Matrix<NX, NX, E>& P, size_t c) {
    using T = scalar_type_t<E>;
    Matrix<NU, 1, E> k{};
    for (size_t r = 0; r < NU; ++r) {
        for (size_t i = 0; i < NX; ++i) {
            k(r, 0) += damp::conj(X(i, r)) * damp::conj(P(c, i));
        }
    }
    const T n = k.norm();
    if (!damp::finite_positive(n)) {
        return damp::nullopt;
    }
    return Matrix<NU, 1, E>(k * E{T{1} / n});
}

/**
 * @brief The parameter k of column @p c's eigenvector x = X·k, |x| = 1, that leaves ‖V⁻¹‖_F smallest
 *        with the other columns as they are; nullopt where its normal equations fail
 *
 * With P = V⁻¹ and p its row c, the new inverse has the rows p/(p·x) and Pᵢ − (Pᵢ·x/(p·x))·p.
 * Scaled to p·X·z = 1, z = k/(p·x), the squared norm is a quadratic in z, so the best z solves
 * NU linear equations under that one constraint: with M = P·X less its row c and gᵢ = Pᵢ·pᴴ/|p|²,
 * (MᴴM + I)·z = Mᴴg + μ·(p·X)ᴴ.
 */
template<size_t NX, size_t NU, typename E>
[[nodiscard]] constexpr damp::optional<Matrix<NU, 1, E>> best_parameter(const Matrix<NX, NU, E>& X, const Matrix<NX, NX, E>& P, size_t c) {
    using T = scalar_type_t<E>;
    const Matrix<NX, NU, E> M = P * X;
    T                       p2{0};
    for (size_t j = 0; j < NX; ++j) {
        const T a = damp::abs(P(c, j));
        p2 += a * a;
    }
    Matrix<NU, NU, E> H = Matrix<NU, NU, E>::identity();
    Matrix<NU, 2, E>  rhs{}; // Mᴴg and (p·X)ᴴ
    for (size_t i = 0; i < NX; ++i) {
        E g{0};
        for (size_t j = 0; j < NX && i != c; ++j) {
            g += P(i, j) * damp::conj(P(c, j));
        }
        for (size_t r = 0; r < NU; ++r) {
            const E m = damp::conj(M(i, r));
            if (i == c) {
                rhs(r, 1) = m;
                continue;
            }
            rhs(r, 0) += m * g / p2;
            for (size_t q = 0; q < NU; ++q) {
                H(r, q) += m * M(i, q);
            }
        }
    }
    const auto y = mat::solve(H, rhs);
    if (!y) {
        return damp::nullopt;
    }
    E free{0};
    E along{0};
    for (size_t r = 0; r < NU; ++r) {
        free += M(c, r) * (*y)(r, 0);
        along += M(c, r) * (*y)(r, 1);
    }
    const E          mu = (E{1} - free) / along;
    Matrix<NU, 1, E> k{};
    for (size_t r = 0; r < NU; ++r) {
        k(r, 0) = (*y)(r, 0) + (mu * (*y)(r, 1));
    }
    const T n = k.norm();
    if (!damp::finite_positive(n)) {
        return damp::nullopt;
    }
    return Matrix<NU, 1, E>(k * E{T{1} / n});
}

/**
 * @brief Turns each free eigenvector away from all the others, sweep by sweep, while ‖V⁻¹‖_F falls
 *
 * A vector of a real pole goes to its best place given the others (best_parameter). A pair's
 * turns together with its conjugate, to the direction λ allows nearest to row c of V⁻¹, which is
 * orthogonal to every other column: the choice of Kautsky, Nichols & Van Dooren's Method 0. A
 * change is kept only when it lowers ‖V⁻¹‖_F, so every sweep lowers κ_F(V) = ‖V‖_F·‖V⁻¹‖_F, the
 * columns being of unit length. V⁻¹ is updated in place, O(NX²) a vector, where Method 0 factors
 * the other columns anew. The sweeps end when one lowers ‖V⁻¹‖_F by less than 1%, and after 20.
 *
 * @see "Robust pole assignment in linear state feedback" (Kautsky, Nichols & Van Dooren, 1985), §3 (Method 0)
 * @see "Approaches to robust pole assignment" (Byers & Nash, 1989), the same measure minimized over all the vectors at once
 */
template<size_t NX, size_t NU, typename E>
constexpr void separate_eigenvectors(Eigenstructure<NX, NU, E>& s, Matrix<NX, NX, E>& V, Matrix<NU, NX, E>& W, Matrix<NX, NX, E>& P) {
    using T = scalar_type_t<E>;
    constexpr int max_sweeps = 20;
    T             size = P.norm();
    for (int sweep = 0; sweep < max_sweeps && NU > 1; ++sweep) {
        const T before = size;
        for (size_t p = 0; p < s.vectors; ++p) {
            if (!s.alone[p]) {
                continue; // the vectors after it in its chain follow from it
            }
            const auto&  space = s.space[s.of[p]];
            const size_t c = s.column[p];
            const auto   k = space.pair ? nearest_parameter(space.X, P, c) : best_parameter(space.X, P, c);
            if (!k) {
                continue;
            }
            const Matrix<NX, 1, E> x = space.X * *k;
            Matrix<NX, NX, E>      turned = P;
            if (!replace_column(turned, c, x) || (space.pair && !replace_column(turned, c + 1, mat::transform(x, [](const E& z) { return damp::conj(z); })))) {
                continue;
            }
            const T turned_size = turned.norm();
            if (turned_size < size) {
                P = turned;
                size = turned_size;
                s.k[p] = *k;
                s.write(V, p, x);
                s.write(W, p, Matrix<NU, 1, E>(space.U * *k));
            }
        }
        if (!(size < static_cast<T>(0.99) * before)) {
            break;
        }
    }
}

/** @brief ‖M‖²_F, real or complex, with no square root to undo. */
template<size_t R, size_t C, typename E>
[[nodiscard]] constexpr scalar_type_t<E> squared_norm(const Matrix<R, C, E>& M) {
    scalar_type_t<E> sum{0};
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            const auto a = damp::abs(M(i, j));
            sum += a * a;
        }
    }
    return sum;
}

/** @brief Re⟨G, D⟩ = Re Σ conj(gᵢⱼ)·dᵢⱼ: the slope of a function with gradient G along D. */
template<size_t R, size_t C, typename E>
[[nodiscard]] constexpr scalar_type_t<E> slope_along(const Matrix<R, C, E>& G, const Matrix<R, C, E>& D) {
    scalar_type_t<E> sum{0};
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            if constexpr (damp::is_floating_point_v<E>) {
                sum += G(i, j) * D(i, j);
            } else {
                sum += (G(i, j).real() * D(i, j).real()) + (G(i, j).imag() * D(i, j).imag());
            }
        }
    }
    return sum;
}

/** @brief A placed structure's V, W, and P = V⁻¹ at one choice of the parameters. */
template<size_t NX, size_t NU, typename E>
struct PlacedBasis {
    Matrix<NX, NX, E> V{}; ///< Eigenvectors and chain vectors
    Matrix<NU, NX, E> W{}; ///< Their inputs
    Matrix<NX, NX, E> P{}; ///< V⁻¹

    /** @brief P from V. @return false where V is singular */
    [[nodiscard]] constexpr bool invert() {
        const auto inverse = mat::solve(V, Matrix<NX, NX, E>::identity());
        if (inverse) {
            P = *inverse;
        }
        return inverse.has_value();
    }

    /** @brief Divides column @p c of V and W by @p n, and row c of P = V⁻¹ by 1/n. */
    constexpr void scale_vector(size_t c, scalar_type_t<E> n) {
        for (size_t i = 0; i < NX; ++i) {
            V(i, c) /= n;
            P(c, i) *= n;
        }
        for (size_t r = 0; r < NU; ++r) {
            W(r, c) /= n;
        }
    }

    /** @brief κ_F(V), in the units placed in, which already take the states' out of it: a state no vector holds beyond rounding counts as one. */
    [[nodiscard]] constexpr scalar_type_t<E> condition() const { return V.norm() * P.norm(); }

    /** @brief Whether the columns are independent beyond rounding: 64·ε·condition() < 1. */
    [[nodiscard]] constexpr bool independent() const {
        using T = scalar_type_t<E>;
        return T{64} * eps<T>() * condition() < T{1};
    }
};

/**
 * @brief Draws the parameters of every vector of @p s, the ones inside a chain included, and keeps
 *        the draw of the smallest PlacedBasis::condition
 *
 * The chosen heads, with zero parameters after them, reach a structure whose chains are as long as
 * the pair's controllability indices. One with a longer chain than that (a single chain on two
 * inputs) crosses from one input's states to another's, which takes a nonzero parameter inside the
 * chain. det V is a polynomial in the parameters, so where a structure is admissible almost every
 * draw places it; the draws are of a fixed sequence, so a design repeats.
 *
 * @param best The condition to beat, 0 for none: that of @p basis where it was inverted
 * @return false, with @p s and @p basis as they were, where no draw beats it or every one leaves V
 *         singular to rounding: the structure is too close to one the pair does not admit
 * @see "Eigenvalue-generalized eigenvector assignment with state feedback" (Klein & Moore, 1977)
 */
template<size_t NX, size_t NU, typename E>
[[nodiscard]] constexpr bool draw_parameters(Eigenstructure<NX, NU, E>& s, PlacedBasis<NX, NU, E>& basis, scalar_type_t<E> best) {
    using T = scalar_type_t<E>;
    bool       drawn = false;
    uint32_t   state = 1;
    const auto draw = [&state] { // uniform on [−1, 1)
        state = (state * 1664525U) + 1013904223U;
        return (static_cast<T>(state >> 16U) / T{32768}) - T{1};
    };
    damp::array<Matrix<NU, 1, E>, NX> k{};
    for (int tries = 0; tries < 8; ++tries) {
        for (size_t p = 0; p < s.vectors; ++p) {
            for (size_t r = 0; r < NU; ++r) {
                if constexpr (damp::is_floating_point_v<E>) {
                    k[p](r, 0) = draw();
                } else {
                    const T re = draw();
                    k[p](r, 0) = E{re, s.space[s.of[p]].pair ? draw() : T{0}};
                }
            }
            const T n = k[p].norm();
            k[p] = Matrix<NU, 1, E>(k[p] * E{(n > T{0}) ? T{1} / n : T{0}});
        }
        PlacedBasis<NX, NU, E> next{};
        s.assemble(k, next.V, next.W);
        if (!next.invert() || !next.independent()) {
            continue;
        }
        const T condition = next.condition();
        if (!(best > T{0}) || condition < best) {
            drawn = true;
            best = condition;
            basis = next;
            s.k = k;
        }
    }
    return drawn;
}

/**
 * @brief What a search minimizes, f = w·R + (1 − w)·‖K‖²_F, as a function of a placed structure's V and W
 *
 * R is ‖V‖²_F + ‖V⁻¹‖²_F, the Byers–Nash proxy of κ_F(V) (ConditionNumber), or the squared
 * departure from normality ‖A − B·K‖²_F − Σ|λᵢ|² (DepartureFromNormality), a closed form since the
 * closed-loop eigenvalues are the ones placed.
 *
 * The basis is placed on a scaled pair, x = D·x̃ and u = S·ũ with D = diag(2^states) and S =
 * diag(2^−inputs), and f is measured in the plant's own units: on V = D·Ṽ, W = S·W̃, and V⁻¹ = Ṽ⁻¹·D⁻¹,
 * whose gradients are D and S times those in the plant's units. Scaling by powers of two is exact.
 */
template<size_t NX, size_t NU, typename E>
struct SearchedObjective {
    using T = scalar_type_t<E>;            ///< The real scalar
    Matrix<NX, NX, E>    A{};              ///< The plant's, in its own units
    Matrix<NX, NU, E>    B{};              ///< The plant's, in its own units
    damp::array<int, NX> states{};         ///< The exponents of D
    damp::array<int, NU> inputs{};         ///< The exponents of S⁻¹
    T                    weight{1};        ///< w
    T                    lambda2{0};       ///< Σ|λᵢ|²
    bool                 condition{false}; ///< R is the condition number's proxy, else the departure

    /** @brief @p b, placed on the scaled pair, in the plant's units. */
    [[nodiscard]] constexpr PlacedBasis<NX, NU, E> in_plant_units(const PlacedBasis<NX, NU, E>& b) const {
        PlacedBasis<NX, NU, E> out{};
        for (size_t i = 0; i < NX; ++i) {
            for (size_t j = 0; j < NX; ++j) {
                out.V(i, j) = b.V(i, j) * mat::detail::scale_by_pow2(T{1}, states[i]);
                out.P(i, j) = b.P(i, j) * mat::detail::scale_by_pow2(T{1}, -states[j]);
            }
        }
        for (size_t r = 0; r < NU; ++r) {
            for (size_t j = 0; j < NX; ++j) {
                out.W(r, j) = b.W(r, j) * mat::detail::scale_by_pow2(T{1}, -inputs[r]);
            }
        }
        return out;
    }

    /** @brief f at @p b. */
    [[nodiscard]] constexpr T value(const PlacedBasis<NX, NU, E>& scaled) const {
        const auto              b = in_plant_units(scaled);
        const Matrix<NU, NX, E> F = b.W * b.P; // −K
        const T                 robust = condition ? squared_norm(b.V) + squared_norm(b.P)
                                                   : damp::max(squared_norm(Matrix<NX, NX, E>(A + (B * F))) - lambda2, T{0});
        return (weight * robust) + ((T{1} - weight) * squared_norm(F));
    }

    /** @brief f's gradients with respect to V and to W at @p b, by the adjoint. */
    [[nodiscard]] constexpr damp::pair<Matrix<NX, NX, E>, Matrix<NU, NX, E>> gradients(const PlacedBasis<NX, NU, E>& scaled) const {
        const auto              b = in_plant_units(scaled);
        const Matrix<NX, NX, E> Ph = b.P.conjugate_transpose();
        const Matrix<NU, NX, E> F = b.W * b.P;
        Matrix<NU, NX, E>       GF = F * E{T{2} * (T{1} - weight)}; // ∂f/∂F
        Matrix<NX, NX, E>       GV{};
        if (condition) {
            GV = (b.V * E{T{2} * weight}) - (Matrix<NX, NX, E>(Ph * b.P) * Ph * E{T{2} * weight});
        } else {
            GF = GF + (B.conjugate_transpose() * Matrix<NX, NX, E>(A + (B * F)) * E{T{2} * weight});
        }
        Matrix<NU, NX, E> GW = GF * Ph;
        GV = GV - (F.conjugate_transpose() * GW);
        for (size_t j = 0; j < NX; ++j) { // back to the scaled pair's: D·GV and S·GW
            for (size_t i = 0; i < NX; ++i) {
                GV(i, j) = GV(i, j) * mat::detail::scale_by_pow2(T{1}, states[i]);
            }
            for (size_t r = 0; r < NU; ++r) {
                GW(r, j) = GW(r, j) * mat::detail::scale_by_pow2(T{1}, -inputs[r]);
            }
        }
        return {GV, GW};
    }
};

/** @brief BFGS's estimate of the inverse Hessian of a function of up to N numbers. */
template<size_t N, typename T>
struct InverseHessian {
    Matrix<N, N, T> H{};    ///< The estimate; flat: GCC 15 with FMA warns maybe-uninitialized on nested arrays here
    size_t          dof{0}; ///< The numbers in use

    /** @brief The identity: the next direction is the steepest descent. */
    constexpr void reset() {
        for (size_t i = 0; i < dof; ++i) {
            for (size_t k = 0; k < dof; ++k) {
                H(i, k) = (i == k) ? T{1} : T{0};
            }
        }
    }

    /** @brief The direction −H·g, or −g from a reset where that does not descend, and the slope along it. */
    [[nodiscard]] constexpr damp::pair<damp::array<T, N>, T> descent(const damp::array<T, N>& g) {
        damp::array<T, N> p{};
        T                 slope = T{0};
        for (size_t i = 0; i < dof; ++i) {
            for (size_t k = 0; k < dof; ++k) {
                p[i] -= H(i, k) * g[k];
            }
            slope += g[i] * p[i];
        }
        if (slope >= T{0}) {
            reset();
            slope = T{0};
            for (size_t i = 0; i < dof; ++i) {
                p[i] = -g[i];
                slope -= g[i] * g[i];
            }
        }
        return {p, slope};
    }

    /** @brief The BFGS update from the step @p s and the gradient's change @p y, skipped where the curvature along the step is not positive beyond rounding. */
    constexpr void update(const damp::array<T, N>& s, const damp::array<T, N>& y) {
        T sy = T{0};
        T ss = T{0};
        T yy = T{0};
        for (size_t i = 0; i < dof; ++i) {
            sy += s[i] * y[i];
            ss += s[i] * s[i];
            yy += y[i] * y[i];
        }
        if (!(sy > (eps<T>() * damp::sqrt(ss * yy)))) {
            return;
        }
        damp::array<T, N> Hy{};
        T                 yHy = T{0};
        for (size_t i = 0; i < dof; ++i) {
            for (size_t k = 0; k < dof; ++k) {
                Hy[i] += H(i, k) * y[k];
            }
            yHy += y[i] * Hy[i];
        }
        const T rho = T{1} / sy;
        const T coef = rho * (T{1} + (rho * yHy));
        for (size_t i = 0; i < dof; ++i) {
            for (size_t k = 0; k < dof; ++k) {
                H(i, k) += (coef * s[i] * s[k]) - (rho * ((Hy[i] * s[k]) + (s[i] * Hy[k])));
            }
        }
    }
};

/**
 * @brief Minimizes @p objective over the parameters of @p s by BFGS, from those it holds, with
 *        @p basis theirs
 *
 * V and W are linear in the parameters, so the gradient is analytic and costs no inverse beyond the
 * accepted step's. The line search is Armijo's, from the unit step. The objective is not convex: the
 * result is the local minimum below the start, or where the search is after 200 steps. K does not
 * depend on the length of a lone eigenvector, so a search for the departure, which that length
 * does not move either, puts each back to unit length after a step: left to drift, the lengths
 * spread by decades and the steps shrink.
 *
 * @see "A unified method for optimal arbitrary pole placement" (Schmid, Ntogramatzidis, Nguyen &
 *      Pandey, 2014), Automatica 50(8), §4
 */
template<size_t NX, size_t NU, typename E>
constexpr void search_eigenvectors(const SearchedObjective<NX, NU, E>& objective, Eigenstructure<NX, NU, E>& s, PlacedBasis<NX, NU, E>& basis) {
    using T = scalar_type_t<E>;
    using Structure = Eigenstructure<NX, NU, E>;
    using Theta = typename Structure::Flat;
    constexpr size_t kPerVector = NU * Structure::kParts;
    constexpr int    kMaxSteps = 200;
    const size_t     dof = s.vectors * kPerVector;
    //! V and W are linear in θ: their slopes are the V and W of a unit parameter.
    damp::array<Matrix<NX, NX, E>, Structure::kMaxFlat> dV{};
    damp::array<Matrix<NU, NX, E>, Structure::kMaxFlat> dW{};
    for (size_t j = 0; j < dof; ++j) {
        Theta unit{};
        unit[j] = T{1};
        s.assemble(s.parameters(unit), dV[j], dW[j]);
    }
    const auto gradient = [&](const PlacedBasis<NX, NU, E>& b) {
        const auto [GV, GW] = objective.gradients(b);
        Theta g{};
        for (size_t j = 0; j < dof; ++j) {
            g[j] = slope_along(GV, dV[j]) + slope_along(GW, dW[j]);
        }
        return g;
    };
    const auto unit_lengths = [&](Theta& theta, Theta& grad) {
        for (size_t p = 0; p < s.vectors; ++p) {
            if (!s.alone[p]) {
                continue;
            }
            const T n = s.parameters(theta)[p].norm();
            for (size_t i = p * kPerVector; i < (p + 1) * kPerVector; ++i) {
                theta[i] /= n;
                grad[i] *= n;
            }
            for (size_t c = s.column[p]; c < s.column[p] + (s.space[s.of[p]].pair ? 2 : 1); ++c) {
                basis.scale_vector(c, n);
            }
        }
    };

    Theta                                  theta = s.flat();
    Theta                                  grad = gradient(basis);
    T                                      f0 = objective.value(basis);
    InverseHessian<Structure::kMaxFlat, T> hessian{.dof = dof};
    hessian.reset();
    const T c1 = static_cast<T>(1e-4);   // Armijo's share of the slope
    const T ftol = T{64} * eps<T>();     // relative to 1 + |f|: the rounding of f
    const T gtol = damp::sqrt(eps<T>()); // likewise
    for (int iter = 0; iter < kMaxSteps; ++iter) {
        T gnorm2 = T{0};
        for (size_t i = 0; i < dof; ++i) {
            gnorm2 += grad[i] * grad[i];
        }
        if (damp::sqrt(gnorm2) < (gtol * (T{1} + damp::abs(f0)))) {
            return;
        }
        const auto             descent = hessian.descent(grad);
        T                      step = T{1};
        bool                   accepted = false;
        Theta                  theta_new{};
        T                      f_new = f0;
        PlacedBasis<NX, NU, E> next{};
        for (size_t ls = 0; ls < 40 && !accepted; ++ls) {
            for (size_t i = 0; i < dof; ++i) {
                theta_new[i] = theta[i] + (step * descent.first[i]);
            }
            s.assemble(s.parameters(theta_new), next.V, next.W);
            if (next.invert()) {
                f_new = objective.value(next);
                accepted = f_new <= (f0 + (c1 * step * descent.second));
            }
            step *= static_cast<T>(0.5);
        }
        if (!accepted) {
            return; // no step lowers f beyond its rounding
        }
        Theta moved{};
        Theta turned = gradient(next);
        Theta grad_new = turned;
        for (size_t i = 0; i < dof; ++i) {
            moved[i] = theta_new[i] - theta[i];
            turned[i] -= grad[i];
        }
        hessian.update(moved, turned);
        const T f_prev = f0;
        theta = theta_new;
        grad = grad_new;
        f0 = f_new;
        basis = next;
        if (!objective.condition) {
            unit_lengths(theta, grad);
        }
        s.k = s.parameters(theta);
        if ((f_prev - f0) <= (ftol * (damp::abs(f_prev) + T{1}))) {
            return;
        }
    }
}

/**
 * @brief The gain that places @p request on (A, B); nullopt for a
 *        structure that cannot be placed
 *
 * Placed on (A, B) in @p units, x = D·x̃ and u = S·ũ, by default the reach_units, and
 * returned in the plant's units, K = S·K̃·D⁻¹, exact for powers of two. In the plant's units, float
 * refused up to a third of the structures of random plants whose states' units were 10⁶ apart
 * (#510). A searched objective is still measured in the plant's units (SearchedObjective).
 *
 * The structure, refused where the pair does not admit the one given (admits_structure), and its
 * eigenvectors (choose_eigenstructure), or parameters drawn for it where those are dependent, or
 * so nearly that half the digits go, κ_F(V) > 1/√ε (draw_parameters), turned apart (separate_eigenvectors), then searched for
 * the objective asked, if any. From there the search starts in a good basin: from the canonical
 * parameter (the first kernel vector of each pole) it stopped in local minima with κ(V) up to 4000
 * times the sweeps' on random plants with real poles.
 *
 * @tparam E T for a real spectrum, damp::complex<T> for one with pairs
 */
template<typename E, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NU, NX, T>> place_eigenstructure(
    const Matrix<NX, NX, T>&      plant_A,
    const Matrix<NX, NU, T>&      plant_B,
    const PlacedPoles<NX, T>&     request,
    const PlacementUnits<NX, NU>& units
) {
    const auto  pair = in_units(plant_A, plant_B, units);
    const auto& A = pair.A;
    const auto& B = pair.B;
    auto        s = choose_eigenstructure<E>(A, B, request);
    if (!s) {
        return damp::nullopt;
    }
    bool given = false;
    for (size_t i = 0; i < NX; ++i) {
        given = given || request.chain[i] != 0;
    }
    given = given && NU > 1;                            // with one input, one chain at each pole is the only structure
    if (given && !admits_structure(pair, s->degrees)) { // in the units placed in: the caller's, where it gave its own
        return damp::nullopt;
    }
    PlacedBasis<NX, NU, E> basis{};
    s->assemble(s->k, basis.V, basis.W);
    const bool inverted = basis.invert();
    const bool apart = inverted && basis.independent();
    if (!apart || damp::sqrt(eps<T>()) * basis.condition() > T{1}) {
        const bool drawn = NU > 1 && draw_parameters(*s, basis, inverted ? basis.condition() : T{0});
        if (!apart && !drawn && (!inverted || given)) {
            return damp::nullopt; // dependent vectors: a mode the inputs do not reach, or a structure too close to inadmissible
        }
    }
    separate_eigenvectors(*s, basis.V, basis.W, basis.P);
    //! Independent to rounding alone: a mode the inputs barely reach, whose gain would be of order 1/ε.
    //! A chain's vectors carry the units of time (λ to its powers), so their condition number does not say that.
    const bool chained = [&s] {
        bool any = false;
        for (size_t p = 0; p < s->vectors; ++p) {
            any = any || s->after[p] < NX;
        }
        return any;
    }();
    if (!chained && !basis.independent()) {
        return damp::nullopt;
    }
    if (request.objective != JordanObjective::Separated) {
        SearchedObjective<NX, NU, E> objective{
            .A = damp::as<E>(plant_A),
            .B = damp::as<E>(plant_B),
            .states = units.states,
            .inputs = units.inputs,
            .weight = request.objective_weight,
            .condition = request.objective == JordanObjective::ConditionNumber
        };
        for (size_t i = 0; i < NX; ++i) {
            const T m = damp::abs(request.poles[i]);
            objective.lambda2 += m * m;
        }
        search_eigenvectors(objective, *s, basis);
    }
    //! K = −W·V⁻¹ as the solution of Vᵀ·Kᵀ = −Wᵀ, whose imaginary part is rounding.
    const auto Kt = mat::solve(Matrix<NX, NX, E>(basis.V.transpose()), Matrix<NX, NU, E>(basis.W.transpose()));
    if (!Kt) {
        return damp::nullopt;
    }
    Matrix<NU, NX, T> K{};
    for (size_t i = 0; i < NU; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            if constexpr (damp::is_floating_point_v<E>) {
                K(i, j) = -(*Kt)(j, i);
            } else {
                K(i, j) = -(*Kt)(j, i).real();
            }
        }
    }
    return gain_in_plant_units(damp::optional<Matrix<NU, NX, T>>(K), units);
}

/**
 * @brief The placement kernel behind design::state_feedback's Poles and JordanPoles and
 *        design::observer's: K with eig(A − B·K) = the poles, in the structure asked
 *
 * place_eigenstructure in real arithmetic for a real spectrum, in complex otherwise. With one input
 * the gain is unique, so free poles that form a cluster (same_cluster), repeats included, whose
 * eigenvectors are nearly parallel, take the Ackermann gain first: in float it is 3 to 20 times
 * closer than the chain's. Either way falls back on the other where it misses the request. The result,
 * back in the plant's units, is certified against the request in @p domain on the plant in @p units
 * (matched_poles), whose tolerance and rounding follow the units: in the plant's own, they would decide
 * which requests are certified. Its status is invalid_parameter for a request
 * that is none whatever the plant (a pole that is not finite, blocks that do not add up to the
 * poles, a weight outside [0, 1], or one with no search to weigh), singular for a rank-deficient B, not_placeable otherwise.
 *
 * Both ways place on (A, B) in @p units, and B's rank is read there, so a B of full rank does not
 * read as singular for its units alone. The units are the reach_units but where the caller knows
 * them better: the current-form filter places on (A, C·A), whose states are in the units C reads
 * them in (with_innovation_gain), so a mode that A forgets is not taken for a state in a small unit.
 */
template<size_t NX, size_t NU, typename T>
constexpr PlaceResult<NX, NU, T> place_gain(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const PlacedPoles<NX, T>& request, TimeDomain domain, const PlacementUnits<NX, NU>& units) {
    static_assert(NU <= NX, "place requires NU <= NX (no more inputs than states)");
    using Result = PlaceResult<NX, NU, T>;
    const T    weight = request.objective_weight;
    const bool weighted = damp::finite_non_negative(weight) && weight <= T{1} && (request.objective != JordanObjective::Separated || weight == T{1});
    if (!request.counted || !finite_poles(request.poles) || !weighted) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    //! B's rank in the units the eigenvectors are placed in (place_eigenstructure), so that the
    //! units the plant came in do not make a B of full rank read as singular.
    const auto pair = in_units(A, B, units);
    if (mat::rank(pair.B) < NU) {
        return refused<Result>(DesignStatus::singular); // rank-deficient B (C for an observer)
    }
    bool given = false;
    for (size_t i = 0; i < NX; ++i) {
        given = given || request.chain[i] != 0;
    }
    const auto certified = [&](const damp::optional<Matrix<NU, NX, T>>& K) -> damp::optional<Result> {
        const auto e = K ? matched_poles(pair.A, pair.B, gain_in_units(*K, units), request.poles, domain) : damp::nullopt;
        if (!e) {
            return damp::nullopt;
        }
        Result out{.K = *K, .e = *e};
        return set_status(out, DesignStatus::ok);
    };
    const auto through_eigenvectors = [&] {
        return certified(all_real_poles(request.poles) ? place_eigenstructure<T>(A, B, request, units) : place_eigenstructure<damp::complex<T>>(A, B, request, units));
    };
    const auto through_polynomial = [&]() -> damp::optional<Result> {
        if constexpr (NU == 1) {
            if (!given) {
                return certified(gain_in_plant_units(ackermann_gain(pair.A, pair.B, request.poles), units));
            }
        }
        return damp::nullopt;
    };
    const bool polynomial_first = NU == 1 && has_clustered_poles(request.poles);
    if (const auto out = polynomial_first ? through_polynomial() : through_eigenvectors()) {
        return *out;
    }
    if (const auto out = polynomial_first ? through_eigenvectors() : through_polynomial()) {
        return *out;
    }
    return refused<Result>(DesignStatus::not_placeable);
}

/** @brief place_gain in the reach_units of (A, B) and the poles. */
template<size_t NX, size_t NU, typename T>
constexpr PlaceResult<NX, NU, T> place_gain(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const PlacedPoles<NX, T>& request, TimeDomain domain) {
    return place_gain(A, B, request, domain, reach_units(A, B, pole_rate(A, request.poles)));
}

/** @brief z = e^{s·Ts} for one complex pole. */
template<typename T>
[[nodiscard]] constexpr damp::complex<T> pole_s_to_z(damp::complex<T> s, T Ts) {
    const T er = damp::exp(s.real() * Ts);
    const auto [sn, cs] = damp::sincos(s.imag() * Ts);
    return damp::complex<T>{er * cs, er * sn};
}

/** @brief Map each s-plane pole to z = e^{s·Ts}. */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::array<damp::complex<T>, N> poles_s_to_z(const damp::array<damp::complex<T>, N>& poles_s, T Ts) {
    damp::array<damp::complex<T>, N> z{};
    for (size_t i = 0; i < N; ++i) {
        z[i] = pole_s_to_z(poles_s[i], Ts);
    }
    return z;
}

/**
 * @brief The ZOH model of a continuous plant at Ts, for the trailing-Ts design forms.
 *
 * Refuses a discrete plant (it is already sampled), and a Ts that is not positive
 * and finite, with DesignStatus::invalid_sample_time. Writes the sampled plant to
 * @p out on success.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr DesignStatus sample_plant(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        Ts,
    StateSpace<NX, NU, NY, T, NW, NV>&       out
) {
    if (!damp::isfinite(sys.Ts) || sys.Ts != T{0} || !(Ts > T{0}) || !damp::isfinite(Ts)) {
        return DesignStatus::invalid_sample_time;
    }
    const auto sampled = discretize(sys, Ts, DiscretizationMethod::ZOH);
    if (!sampled) {
        return DesignStatus::singular;
    }
    out = *sampled;
    return DesignStatus::ok;
}

} // namespace detail

namespace detail {

/** @brief place() on a plant whose domain is already the law's: K, e, and Ts from sys. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr PlaceResult<NX, NU, T> place_on(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const PlacedPoles<NX, T>&                placed
) {
    PlaceResult<NX, NU, T> out{};
    out.Ts = sys.Ts;
    if (!sys.is_discrete() && !sys.is_continuous()) {
        return set_status(out, DesignStatus::invalid_sample_time); // no time domain
    }
    out = place_gain(sys.A, sys.B, placed, domain_of(sys.Ts));
    out.Ts = sys.Ts;
    return out;
}

/**
 * @brief A gain given rather than placed, checked as a design checks its own: K with its poles
 *        eig(A − B·K), refused unless the loop it closes is stable
 *
 * The check a given gain takes in place of a placement's certificate (matched_poles): every
 * entry of A, B, and K finite, then the eigenvalues of A − B·K inside the stability region of
 * the domain, |λ| < 1 at @p Ts > 0 (Schur), Re λ < 0 at @p Ts = 0 (Hurwitz), each farther inside
 * than the roundoff of computing it (on_boundary_band, the band an LQ design's certificate
 * takes): a pole on the boundary would otherwise pass or fail by the last bit, with or without
 * fused multiply-adds. A filter's given innovation gain M is the dual, (A, B, K) =
 * (Aᵀ, (C·A)ᵀ, Mᵀ): eig(Aᵀ − (C·A)ᵀ·Mᵀ) are the eigenvalues of (I − M·C)·A, the error dynamics
 * of the current form.
 *
 * @return K, e = eig(A − B·K), and Ts; status invalid_parameter for an entry that is not finite
 *         (e zero), not_converged when the eigenvalues do not converge, not_stabilizable for a
 *         pole outside the stability region or on its boundary to roundoff (e the poles found)
 */
template<size_t NX, size_t NU, typename T>
constexpr PlaceResult<NX, NU, T> given_gain_on(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const Matrix<NU, NX, T>& K, T Ts) {
    PlaceResult<NX, NU, T> out{.K = K, .Ts = Ts};
    const auto             finite = [](T v) { return damp::isfinite(v); };
    if (!mat::all_of(A, finite) || !mat::all_of(B, finite) || !mat::all_of(K, finite) || !damp::finite_non_negative(Ts)) {
        return set_status(out, DesignStatus::invalid_parameter);
    }
    const Matrix<NX, NX, T> Acl = A - (B * K);
    const auto              eigen = mat::compute_eigenvalues(Acl);
    if (!eigen.success) {
        return set_status(out, DesignStatus::not_converged); // poles not known: not certified
    }
    out.e = eigen.values;
    const T band = stability_band(Acl, domain_of(Ts));
    for (size_t i = 0; i < NX; ++i) {
        const T margin = stability_margin(out.e[i], domain_of(Ts));
        if (!damp::isfinite(margin) || !(margin > band)) {
            return set_status(out, DesignStatus::not_stabilizable);
        }
    }
    return set_status(out, DesignStatus::ok);
}

/**
 * @ingroup pole_placement
 * @brief Robust pole placement: the gain K with eig(A − B·K) at @p poles, in the domain of @p sys
 *
 * A continuous plant takes s-plane poles and gives a continuous gain; a discrete plant
 * takes z-plane poles and gives a discrete gain. Multi-input (NU ≤ NX): the freedom
 * beyond the spectrum goes to eigenvector conditioning.
 * Complex poles come as adjacent conjugate pairs, named as complex values
 * (`place(sys, {damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}})`); a real pole
 * converts implicitly (`place(sys, {-1.0, -2.0})`). A pole repeated more than NU times takes
 * Jordan chains; with one input the repeat is one chain and the gain the unique (Ackermann) gain.
 *
 * The bare gain of matlab::place and matlab::acker; a law is design::state_feedback(sys, [Ts,]
 * Poles{…}, opts…), whose placement is place_on on the law's model.
 *
 * Two poles are the same pole when they agree to 64·ε relative to their magnitude, so
 * distinct poles are never merged, whatever their units. For a single input, nearly
 * repeated poles (agreeing to √ε relative) take the Ackermann gain. The achieved
 * eig(A − BK) is checked against the request before the design is reported as a success.
 *
 * Status: invalid_parameter if a pole is non-finite; not_placeable if the spectrum cannot
 * be assigned (an uncontrollable mode, a pole without its conjugate) or the
 * achieved poles miss the request by more than 5% (matched_poles); singular if B is rank-deficient.
 *
 * @param sys   Plant; only A and B are used
 * @param poles Desired closed-loop eigenvalues, adjacent conjugate pairs
 * @return PlaceResult with K, e = eig(A − BK), and Ts = sys.Ts
 *
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr PlaceResult<NX, NU, T> place(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const damp::array<damp::complex<T>, NX>& poles
) {
    return detail::place_on(sys, PlacedPoles<NX, T>{.poles = poles});
}

/**
 * @ingroup pole_placement
 * @brief Pole placement for a continuous plant sampled at `Ts`: s-plane poles, discrete gain
 *
 * ZOH-discretizes @p sys at @p Ts, maps each pole to z = e^{s·Ts}, and places on the
 * sampled pair, so the gain deploys at Ts with the closed-loop poles chosen in rad/s.
 * A discrete @p sys is refused with DesignStatus::invalid_sample_time (it is already
 * sampled; pass z-plane poles to place(sys, poles) instead), as is Ts ≤ 0 or non-finite.
 *
 * @param sys   Continuous plant (sys.Ts == 0)
 * @param poles Desired continuous closed-loop poles (s-plane), adjacent conjugate pairs
 * @param Ts    [s] Sample period of the law
 * @return PlaceResult with the discrete K, e = eig(A_d − B_d K) (z-plane) and Ts
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr PlaceResult<NX, NU, T> place(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const damp::array<damp::complex<T>, NX>& poles,
    T                                        Ts
) {
    StateSpace<NX, NU, NY, T, NW, NV> sampled{};
    const DesignStatus                status = detail::sample_plant(sys, Ts, sampled);
    if (status != DesignStatus::ok) {
        return detail::refused<PlaceResult<NX, NU, T>>(status);
    }
    if (!detail::finite_poles(poles)) { // before the map, which takes Re s = −∞ to a deadbeat z = 0
        return detail::refused<PlaceResult<NX, NU, T>>(DesignStatus::invalid_parameter);
    }
    return detail::place_on(sampled, PlacedPoles<NX, T>{.poles = detail::poles_s_to_z(poles, Ts)});
}

} // namespace detail

} // namespace design

} // namespace damp
