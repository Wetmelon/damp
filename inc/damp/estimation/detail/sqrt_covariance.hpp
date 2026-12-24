// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file sqrt_covariance.hpp
 * @brief The square-root covariance kernel of the recursive Kalman filters: a filter carries the
 *        lower-triangular factor S of its covariance, P = S Sᵀ, and never the covariance itself
 *
 * A covariance stored as P holds its eigenvalues to eps·‖P‖. Once cond(P) passes about 1/eps the
 * small ones are rounding noise before any update runs, whatever formula the update uses. A prior
 * much wider than a reading's noise does that on the first tick: on a state plus a sensor bias,
 * from P₀/R ≈ 10⁵ in float (10⁹ in double), the Joseph-form filter's P went indefinite within a
 * few ticks (the third at 10⁶) and all but a dozen of 20 000 readings were refused. The factor
 * has the square root of that condition number, so the same arithmetic holds twice the range:
 * the float filter on S runs that problem to P₀/R = 10¹² with the output error of the double one.
 *
 * | Step | Function | Method |
 * | --- | --- | --- |
 * | P₀, Q, R → factor | factor_covariance(), process_noise_factor(), reading_noise_factor() | Cholesky that takes a zero pivot, and a P that only rounding makes indefinite; once, where each is set |
 * | R of a tick → factor | tick_noise_factor() | the same Cholesky, on R as it is |
 * | A P Aᵀ + G Q Gᵀ | sqrt_time_update() | Householder triangularization of [A S, G Q½], in S's own storage |
 * | (I − K C) P | sqrt_measurement_update() | Carlson's triangular update, one whitened scalar reading at a time |
 * | (I − K C) P, C S given | sqrt_measurement_update_on_factor() | the same, on a reading already on the factor (the UKF's) |
 * | P − v vᵀ | cholesky_downdate() | hyperbolic rotations, refused when the result is not positive definite |
 *
 * Every function is in place on fixed-size storage, with loops bounded by the template sizes, and
 * `constexpr`.
 *
 * @see "Discrete square root filtering: a survey of current techniques" (Kaminski, Bryson &
 *      Schmidt, 1971), IEEE TAC 16(6), https://doi.org/10.1109/TAC.1971.1099816
 * @see "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal
 *      11(9), https://doi.org/10.2514/3.6907
 * @see "Factorization Methods for Discrete Sequential Estimation" (Bierman, 1977), ch. IV
 *      (Householder orthogonal transformations) and ch. V (sequential square root data processing)
 * @see "Kalman Filtering: Theory and Practice Using MATLAB" (Grewal & Andrews, 2015), §7.4–7.5
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/innovation_gate.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/pattern_matrix.hpp"

namespace damp::detail {

/**
 * @brief What a filter's last update made of its reading: the NIS, the product of the rows'
 *        innovation standard deviations, and the reading's size, for nis() and log_likelihood()
 *
 * Taken from the terms Carlson's update forms row by row: with ν̃_m the whitened innovation of row m
 * as the rows before it leave it, s_m the scale that whitened it, and α_m = 1 + ‖f_m‖² its
 * innovation variance there, the reading's innovation covariance S has det S = Π_m α_m/s_m², and
 * its NIS is Σ_m ν̃_m²/α_m: the innovations of the rows taken in turn are independent, each of
 * variance α_m. The product of the standard deviations √α_m/s_m is kept as its reciprocal, which
 * the update forms with a multiply a row; log_likelihood() takes its one logarithm when it is read.
 */
template<typename T>
struct InnovationFit {
    T nis{0};        ///< νᵀ S⁻¹ ν, the normalized innovation squared
    T inv_spread{1}; ///< 1/√det S: the product of the reciprocals of the rows' innovation standard deviations
    T entries{0};    ///< The reading's size n, held as a scalar: 0 before any reading

    /**
     * @brief The Gaussian log-likelihood of the reading, −½(NIS + log det S + n·log 2π): 0 before any
     *        reading, and without its log det S term when det S is past the scalar's range (inv_spread not finite and positive)
     */
    [[nodiscard]] constexpr T log_likelihood() const {
        constexpr T kLogTwoPi = static_cast<T>(1.8378770664093454836);
        const T     spread = damp::finite_positive(inv_spread) ? damp::log(inv_spread) : T{0}; // −½ log det S
        return spread - (T{0.5} * (nis + (entries * kLogTwoPi)));
    }
};

/**
 * @brief The whitener W = L⁻¹ of a Kalman design's innovation covariance S = C P Cᵀ + H R Hᵀ = L Lᵀ,
 *        lower triangular: a reading's NIS is ‖W ν‖², with no division on the tick, and 1/√det S is
 *        the product of W's diagonal. Empty where S does not factor or W is not finite, which
 *        design::kalman refuses (`singular`), so a FixedGainObserver of a successful design has one.
 */
template<size_t NX, size_t NY, typename T, size_t NV>
[[nodiscard]] constexpr damp::optional<Matrix<NY, NY, T>> innovation_whitener(
    const Matrix<NY, NX, T>& C,
    const Matrix<NX, NX, T>& P,
    const Matrix<NY, NV, T>& H,
    const Matrix<NV, NV, T>& R
) {
    const auto L = mat::cholesky(Matrix<NY, NY, T>(quadratic_form(C, P) + quadratic_form(H, R)));
    if (!L) {
        return damp::nullopt;
    }
    Matrix<NY, NY, T> W{};
    for (size_t j = 0; j < NY; ++j) {
        for (size_t i = j; i < NY; ++i) { // column j of L⁻¹: L w = e_j, by forward substitution
            T s = (i == j) ? T{1} : T{0};
            for (size_t k = j; k < i; ++k) {
                s -= (*L)(i, k) * W(k, j);
            }
            W(i, j) = s / (*L)(i, i);
        }
    }
    if (!mat::all_of(W, [](T v) { return damp::isfinite(v); })) {
        return damp::nullopt;
    }
    return W;
}

/** @brief The tag for an update with no InnovationGate: what the update forms then costs nothing for one. */
struct NoGate {};

/**
 * @brief The covariance P = S Sᵀ of a lower-triangular factor S, exactly symmetric
 *
 * Forming P rounds it to eps·‖P‖: read it for display and checks, and keep computing on S.
 *
 * @param S Lower-triangular factor (the strict upper triangle is not read)
 * @return P = S Sᵀ
 */
template<size_t N, typename T>
constexpr Matrix<N, N, T> covariance_of_factor(const Matrix<N, N, T>& S) {
    Matrix<N, N, T> P{detail::unfilled};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            T s{0};
            for (size_t k = 0; k <= j; ++k) {
                s += S(i, k) * S(j, k);
            }
            P(i, j) = s;
            P(j, i) = s;
        }
    }
    return P;
}

/**
 * @brief The lower-triangular factor S of a positive semidefinite P, P = S Sᵀ, with a zero column
 *        where a pivot vanishes
 *
 * The Cholesky recursion in state order, for a covariance that may be singular: all zeros, a state
 * known exactly (a delay state, whose row and column are zero), or states that are exact
 * combinations of earlier ones. mat::cholesky() refuses those, since a solve cannot use them; a
 * factor can.
 *
 * Pivot j is @f$ d_j = p_{jj} - \sum_{k<j} s_{jk}^2 @f$, and its rounding is
 * @f$ (j+1)\,\varepsilon\,(|p_{jj}| + \sum_{k<j} s_{jk}^2) @f$. A pivot above that is a column
 * like any other, however small against the rest of P: the test is relative to the state's own
 * variance, so it does not depend on the states' units. A pivot within that band, or negative by
 * no more than @f$ 64 N \varepsilon \max_i |p_{ii}| @f$ (the roundoff of whatever computed P), is
 * a zero: its column is zero, and the entries it leaves out have to vanish with it,
 * @f$ r_{ij}^2 \le 4\,\tau_j\,(|p_{ii}| + \tau) @f$ for the band @f$ \tau_j @f$ of the pivot. A
 * pivot more negative than that, a left-out entry larger than that, or an entry that is not
 * finite means P is not a covariance, and it is refused.
 *
 * There is no pivoting: the factor has to be triangular in the state's own order. Each pivot's
 * test is therefore against the states before it only, as in mat::cholesky(). Each pivot's
 * reciprocal is taken once, for a caller that scales by it (reading_noise_factor()); the entries
 * below the pivot are divided by it, as mat::cholesky()'s are.
 *
 * @param P Symmetric positive semidefinite matrix (only the lower triangle is read)
 * @param S The factor, lower triangular with a non-negative diagonal; written only on success
 * @param inv_pivot 1/S(j, j) for each pivot, 0 for a zero one; written only on success
 * @return false if P has a non-finite entry or is indefinite by more than roundoff: S is unchanged
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §4.2
 * @see "Analysis of the Cholesky Decomposition of a Semi-definite Matrix" (Higham, 1990), in
 *      Reliable Numerical Computation: the factorization with complete pivoting, an order a
 *      triangular factor of the state cannot take
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool semidefinite_factor(const Matrix<N, N, T>& P, Matrix<N, N, T>& S, damp::array<T, N>& inv_pivot) {
    T top{0};
    for (size_t i = 0; i < N; ++i) {
        if (!damp::isfinite(P(i, i))) {
            return false;
        }
        top = damp::max(top, damp::abs(P(i, i)));
    }
    const T           floor = static_cast<T>(N) * T{64} * eps<T>() * top; // roundoff of the computation that produced P
    Matrix<N, N, T>   L{};
    damp::array<T, N> inv_l{};
    for (size_t j = 0; j < N; ++j) {
        T d = P(j, j);
        T mag = damp::abs(P(j, j));
        for (size_t k = 0; k < j; ++k) {
            d -= L(j, k) * L(j, k);
            mag += L(j, k) * L(j, k);
        }
        if (!damp::isfinite(d)) {
            return false; // a NaN or ±Inf below the diagonal reaches its row's pivot
        }
        const T    own = static_cast<T>(j + 1) * eps<T>() * mag; // rounding of the pivot's own terms
        const T    band = damp::max(own, floor);
        const bool zero = !(d > own);
        if (zero && (d < -band)) {
            return false; // indefinite
        }
        const T ljj = zero ? T{0} : damp::sqrt(d);
        const T inv = zero ? T{0} : (T{1} / ljj); // for the caller: ljj ≥ √min, so 1/ljj is finite
        L(j, j) = ljj;
        inv_l[j] = inv;
        for (size_t i = j + 1; i < N; ++i) {
            T r = P(i, j);
            for (size_t k = 0; k < j; ++k) {
                r -= L(i, k) * L(j, k);
            }
            if (!zero) {
                L(i, j) = r / ljj; // divided, not multiplied by inv: a factor's rounding compounds in what reads it
            } else if (!damp::isfinite(r) || ((r * r) > (T{4} * band * (damp::abs(P(i, i)) + floor)))) {
                return false; // a zero variance with a covariance: indefinite
            }
        }
    }
    S = L;
    inv_pivot = inv_l;
    return true;
}

/** @brief semidefinite_factor() without the pivots' reciprocals. */
template<size_t N, typename T>
[[nodiscard]] constexpr bool semidefinite_factor(const Matrix<N, N, T>& P, Matrix<N, N, T>& S) {
    damp::array<T, N> inv_pivot{};
    return semidefinite_factor(P, S, inv_pivot);
}

/**
 * @brief Whether every entry of @p P is finite and P is symmetric to the rounding of the computation that
 *        produced it: what a P₀ must be past its lower triangle, which semidefinite_factor() reads alone
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool symmetric_finite(const Matrix<N, N, T>& P) {
    T top{0};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            if (!damp::isfinite(P(i, j))) {
                return false;
            }
            top = damp::max(top, damp::abs(P(i, j)));
        }
    }
    const T band = static_cast<T>(N) * T{64} * eps<T>() * top; // semidefinite_factor()'s floor
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < i; ++j) {
            if (damp::abs(P(i, j) - P(j, i)) > band) {
                return false;
            }
        }
    }
    return true;
}

/**
 * @brief @p P with each variance raised by N·256·ε of itself, what is taken where P does not factor as it is
 *
 * semidefinite_factor() takes the states in their own order, without pivoting. On a P of rank 2 or more with
 * dependent states, a pivot that should be 0 can come out as a few eps, and the column divided by it
 * then leaves a later variance negative by far more than its rounding: about 1 % of the singular
 * covariances @f$ V V^\top @f$ of three states or more, in float and in double. Raising the variances
 * lifts every eigenvalue of the correlation matrix by N·256·ε, so a P that rounding made indefinite factors
 * and one that is indefinite does not. It is relative to each state's own variance, whatever the units,
 * and a state known exactly keeps its 0. The size is the one the Riccati solvers take for a weight's
 * rounding (is_psd()), which they measure on the largest variance.
 */
template<size_t N, typename T>
constexpr Matrix<N, N, T> with_raised_variances(Matrix<N, N, T> P) {
    for (size_t i = 0; i < N; ++i) {
        P(i, i) += static_cast<T>(N) * T{256} * eps<T>() * P(i, i);
    }
    return P;
}

/**
 * @brief @p S the factor of @p P: false, with S not to be read, where P is not a covariance (symmetric_finite,
 *        then semidefinite_factor of P, or where only rounding makes it indefinite, with_raised_variances)
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool factor_covariance(const Matrix<N, N, T>& P, Matrix<N, N, T>& S) {
    return symmetric_finite(P) && (semidefinite_factor(P, S) || semidefinite_factor(with_raised_variances(P), S));
}

/**
 * @brief The factor a filter starts from: of @p P when it is a covariance; otherwise refused under
 *        constant evaluation, and the identity at run time
 *
 * The same rule as a failed design handed to a runtime: it does not compile where it is
 * constant-evaluated, and at run time the filter starts from P = I.
 */
template<size_t N, typename T>
constexpr Matrix<N, N, T> covariance_factor_or_identity(const Matrix<N, N, T>& P) {
    Matrix<N, N, T> S{};
    if (factor_covariance(P, S)) {
        return S;
    }
    if (damp::is_constant_evaluated()) {
        refuse_failed_design(design::DesignStatus::bad_weights); // constinit / constexpr: a P₀ that is not a covariance does not compile
    }
    return Matrix<N, N, T>::identity();
}

/**
 * @brief Start a filter's factor from `P0`: @p S its factor and true when P₀ is a covariance;
 *        otherwise S the identity and false at run time, refused under constant evaluation
 *
 * What ExtendedKalmanFilter and UnscentedKalmanFilter do at construction.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool start_factor(const Matrix<N, N, T>& P0, Matrix<N, N, T>& S) {
    if (factor_covariance(P0, S)) {
        return true;
    }
    S = covariance_factor_or_identity(P0); // the identity at run time; a refusal when constant-evaluated
    return false;
}

/** @brief Whether @p P is a covariance a filter can factor: every entry finite, symmetric (symmetric_finite), and positive semidefinite. */
template<size_t N, typename T>
[[nodiscard]] constexpr bool factorable_covariance(const Matrix<N, N, T>& P) {
    Matrix<N, N, T> S{};
    return factor_covariance(P, S);
}

/**
 * @brief Whether a filter runs on @p P (a P₀, a process, or a reading noise): factorable_covariance,
 *        refused with bad_weights when it is not and the filter is constant-evaluated
 *
 * The rule of a failed design handed to a runtime: it does not compile where it is
 * constant-evaluated, and at run time the filter is not valid() and changes nothing.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool runnable_covariance(const Matrix<N, N, T>& P) {
    const bool ok = factorable_covariance(P);
    if (!ok && damp::is_constant_evaluated()) {
        refuse_failed_design(design::DesignStatus::bad_weights); // constinit / constexpr: a noise or P₀ that is not a covariance does not compile
    }
    return ok;
}

/**
 * @brief Apply row @p i's reflection of triangularize() to the rows below it: row k ← row k − s·v,
 *        with column i's sign turned when @p flip
 *
 * A row the reflection does not move (its product with v is exactly zero: a state known exactly,
 * a delay state) is left as it is.
 */
template<size_t N, size_t M, typename T>
constexpr void reflect_rows_below(Matrix<N, N, T>& W, Matrix<N, M, T>& E, size_t i, size_t width, T v0, T beta, bool flip) {
    for (size_t k = i + 1; k < N; ++k) {
        T dot = W(k, i) * v0;
        for (size_t j = i + 1; j < N; ++j) {
            dot += W(k, j) * W(i, j);
        }
        for (size_t j = 0; j < width; ++j) {
            dot += E(k, j) * E(i, j);
        }
        if (dot == T{0}) {
            if (flip) {
                W(k, i) = -W(k, i);
            }
            continue;
        }
        const T s = dot * beta;
        const T wki = W(k, i) - (s * v0);
        W(k, i) = flip ? -wki : wki;
        for (size_t j = i + 1; j < N; ++j) {
            W(k, j) -= s * W(i, j);
        }
        for (size_t j = 0; j < width; ++j) {
            E(k, j) -= s * E(i, j);
        }
    }
}

/** @brief The shape of the factor a triangularization reads beside W: dense, or zero above its diagonal (lower triangular or trapezoidal). */
enum class FactorShape : uint8_t {
    dense, ///< Read in full
    lower, ///< E(i, j) = 0 for j > i, and not read there: the factor process_noise_factor() returns for NW ≥ NX
};

/**
 * @brief [W E] Θ = [S 0] for an orthogonal Θ: W becomes the lower-triangular S with
 *        S Sᵀ = W Wᵀ + E Eᵀ, by Householder reflections, in place
 *
 * Row i's reflection acts on columns i… of W and on E, and maps the row onto its diagonal entry;
 * it is then applied to the rows below. The vector is the row itself with its first entry
 * replaced by @f$ x_0 + \operatorname{sign}(x_0)\,\mu @f$, @f$ \mu = \lVert\text{row}\rVert @f$,
 * so nothing cancels and nothing is copied, and the column's sign is chosen so the diagonal is
 * @f$ +\mu @f$.
 *
 * Householder and not modified Gram–Schmidt, for three reasons. It runs in the storage of W and E
 * with no second array, where Gram–Schmidt keeps the orthogonalized rows beside the factor. A row
 * that is zero (a state known exactly, a delay state) is no reflection; Gram–Schmidt divides
 * by its norm. And its error is a backward error of a few eps on each row of [W E] relative to
 * that row's own norm, so a state in small units keeps its digits beside one in large units.
 *
 * Squares of the entries are summed, as P's own entries would be, so the factor's range is the
 * square root of the scalar's: a row whose squares underflow (below 1e-19 in float) is taken as
 * zero.
 *
 * Cost: one square root per row and one division per row but the last, and about ⅔N³ + M N²
 * multiply-adds, or N³ for a lower-trapezoidal E with M = N.
 *
 * @tparam Shape E's: `lower` where E(i, j) is zero for j > i and is not read there, the factor
 *               process_noise_factor() returns for NW ≥ NX
 * @param W N × N, read in full; on return lower triangular with a non-negative diagonal
 * @param E N × M; overwritten with the reflections' workspace
 * @param load load(E, i) at the start of step i: ColumnsInPlace, or ColumnsFrom Γ for a
 *             trapezoidal E, whose columns are read one more at each step
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §5.1.2–5.1.3 and §5.2.2
 * @see "Accuracy and Stability of Numerical Algorithms" (Higham, 2002), §19.3 (error analysis of
 *      Householder computations)
 */
template<FactorShape Shape, size_t N, size_t M, typename T, typename Load>
constexpr void triangularize(Matrix<N, N, T>& W, Matrix<N, M, T>& E, const Load& load) {
    for (size_t i = 0; i < N; ++i) {
        load(E, i);
        const size_t width = ((Shape == FactorShape::lower) && (i + 1 < M)) ? (i + 1) : M; // E's columns row i reaches
        T            tail{0};
        for (size_t j = i + 1; j < N; ++j) {
            tail += W(i, j) * W(i, j);
        }
        for (size_t j = 0; j < width; ++j) {
            tail += E(i, j) * E(i, j);
        }
        const T    x0 = W(i, i);
        const bool flip = !(x0 < T{0}); // the plain reflection leaves −sign(x₀)·μ on the diagonal
        if (!(tail >= damp::numeric_limits<T>::min())) {
            // Nothing to annihilate: the row is its diagonal entry already.
            if (!flip) {
                for (size_t k = i; k < N; ++k) {
                    W(k, i) = -W(k, i);
                }
            }
        } else {
            const T mu = damp::sqrt((x0 * x0) + tail);
            if (i + 1 < N) {
                const T v0 = flip ? (x0 + mu) : (x0 - mu);
                reflect_rows_below(W, E, i, width, v0, T{1} / (mu * damp::abs(v0)), flip); // β = 2 / vᵀv
            }
            W(i, i) = mu;
        }
        for (size_t j = 0; j < N; ++j) {
            W(i, j) = (j > i) ? T{0} : W(i, j); // N entries, not a run of variable length (a memset call per row)
        }
    }
}

/** @brief E as it is: triangularize() on an E whose every column is in place. */
struct ColumnsInPlace {
    template<size_t N, size_t M, typename T>
    constexpr void operator()(Matrix<N, M, T>& /*E*/, size_t /*i*/) const {}
};

/**
 * @brief Column i of a lower-trapezoidal E, its rows i…, from Γ: what `triangularize<FactorShape::lower>()` reads
 *        first at its step i, loaded there, so E is never copied whole
 *
 * A trapezoidal E is read a column at a time: step i reaches columns 0 … i, and column i's rows
 * from i on only. Copied whole, Γ was a library call per row, or one for the whole array (a memcpy
 * of a constant Γ out of flash); a column is strided, a fixed number of loads and stores.
 */
template<size_t N, size_t M, typename T>
struct ColumnsFrom {
    const Matrix<N, M, T>& gamma; ///< Γ, lower trapezoidal

    constexpr void operator()(Matrix<N, M, T>& E, size_t i) const {
        if (i < M) {
            for (size_t k = i; k < N; ++k) {
                E(k, i) = gamma(k, i);
            }
        }
    }
};

/** @brief triangularize() on an E already in place. */
template<FactorShape Shape, size_t N, size_t M, typename T>
constexpr void triangularize(Matrix<N, N, T>& W, Matrix<N, M, T>& E) {
    triangularize<Shape>(W, E, ColumnsInPlace{});
}

/** @brief Columns of the process-noise factor of an NX-state model with NW noise inputs: NW when there are fewer inputs than states, else NX. */
template<size_t NX, size_t NW>
inline constexpr size_t noise_factor_columns = damp::min(NW, NX);

/** @brief Whether process_noise_factor() returns a lower-triangular factor (NW ≥ NX) or the dense G Q½ (NW < NX). */
template<size_t NX, size_t NW>
inline constexpr bool noise_factor_is_triangular = (NW >= NX);

/**
 * @brief process_noise_factor() into @p Gamma, for a setter: false, and Gamma unchanged, when G is
 *        not finite or Q is not symmetric, positive semidefinite, and finite. Q is factored once.
 */
template<size_t NX, size_t NW, typename T>
[[nodiscard]] constexpr bool process_noise_factor(const Matrix<NX, NW, T>& G, const Matrix<NW, NW, T>& Q, Matrix<NX, noise_factor_columns<NX, NW>, T>& Gamma) {
    Matrix<NW, NW, T> Lq{};
    const bool        finite_G = mat::all_of(G, [](T v) { return damp::isfinite(v); });
    if (!finite_G || !factor_covariance(Q, Lq)) {
        return false;
    }
    Matrix<NX, NW, T> GL = G * Lq;
    if constexpr (noise_factor_is_triangular<NX, NW>) {
        Matrix<NX, NX, T> W{};
        triangularize<FactorShape::dense>(W, GL);
        Gamma = W;
    } else {
        Gamma = GL;
    }
    return true;
}

/**
 * @brief A factor Γ of the process noise on the state, Γ Γᵀ = G Q Gᵀ, for sqrt_time_update()
 *
 * Q is factored by factor_covariance(), so a singular Q is taken as it is: a noise input with no
 * variance, or a model whose G has zero rows for its delay states. With fewer noise inputs
 * than states Γ is G Q½, NX × NW and dense. Otherwise it is triangularized once to NX × NX lower
 * triangular, which is all the time update reads and costs it a third less.
 *
 * Computed once, where Q is set, never in a tick. A Q that is not positive semidefinite or not
 * finite is refused under constant evaluation; at run time Γ is zero and the filter adds no
 * process noise.
 *
 * @param G Process-noise input matrix (NX × NW)
 * @param Q Process-noise covariance on the inputs of G (NW × NW, positive semidefinite)
 * @return Γ: NX × noise_factor_columns<NX, NW>
 */
template<size_t NX, size_t NW, typename T>
constexpr Matrix<NX, noise_factor_columns<NX, NW>, T> process_noise_factor(const Matrix<NX, NW, T>& G, const Matrix<NW, NW, T>& Q) {
    Matrix<NX, noise_factor_columns<NX, NW>, T> Gamma{};
    if (!process_noise_factor(G, Q, Gamma) && damp::is_constant_evaluated()) {
        refuse_failed_design(design::DesignStatus::bad_weights); // constinit / constexpr: a Q that is not a covariance does not compile
    }
    return Gamma;
}

/** @brief The columns c ≥ @p J of row @p R of pattern @p P that are not zero: the terms of that row times column J of a lower-triangular matrix. */
template<const auto& P, size_t R, size_t J>
inline constexpr auto nonzero_columns_from = [] {
    using Pattern = damp::remove_cvref_t<decltype(P)>;
    struct Columns {
        size_t                               n{0};
        damp::array<size_t, Pattern::cols()> col{};
    };
    Columns out{};
    for (size_t c = J; c < Pattern::cols(); ++c) {
        if (P(R, c) != PatternEntry::zero) {
            out.col[out.n] = c;
            ++out.n;
        }
    }
    return out;
}();

/** @brief Row @p R of @p F times column @p J of the lower-triangular `S`: a term for each nonzero of the row at or below the diagonal of that column, and nothing else. */
template<size_t R, size_t J, const auto& P, typename V, size_t N, typename T, size_t... I>
[[nodiscard]] constexpr T pattern_row_times_factor_column(const PatternMatrix<P, T, V>& F, const Matrix<N, N, T>& S, damp::index_sequence<I...> /*nonzeros*/) {
    if constexpr (sizeof...(I) == 0) {
        static_cast<void>(F);
        static_cast<void>(S);
        return T{0};
    } else {
        return (... + F.template times<R, nonzero_columns_from<P, R, J>.col[I]>(S(nonzero_columns_from<P, R, J>.col[I], J)));
    }
}

/** @brief Row @p R of @p F times column @p J of the lower-triangular @p S, over the row's nonzeros at or below the diagonal. */
template<size_t R, size_t J, const auto& P, typename V, size_t N, typename T>
[[nodiscard]] constexpr T pattern_row_times_factor_column(const PatternMatrix<P, T, V>& F, const Matrix<N, N, T>& S) {
    return pattern_row_times_factor_column<R, J>(F, S, damp::make_index_sequence<nonzero_columns_from<P, R, J>.n>{});
}

// The pattern products below fold over the pattern in function templates whose parameters are the
// data, not in lambdas (pattern_matrix.hpp): none reads a closure's captures through a pointer.

/** @brief Column @p J of A S into S, its rows `I`: the column computed whole first, since every row reads it. */
template<size_t J, const auto& P, typename V, size_t N, typename T, size_t... I>
constexpr void times_factor_column_in_place(const PatternMatrix<P, T, V>& A, Matrix<N, N, T>& S, damp::index_sequence<I...> /*rows*/) {
    T column[N]; // written before it is read
    ((column[I] = pattern_row_times_factor_column<I, J>(A, S)), ...);
    for (size_t i = 0; i < N; ++i) {
        S(i, J) = column[i];
    }
}

/** @brief Columns @p J of A S into S. */
template<const auto& P, typename V, size_t N, typename T, size_t... J>
constexpr void times_factor_columns_in_place(const PatternMatrix<P, T, V>& A, Matrix<N, N, T>& S, damp::index_sequence<J...> /*columns*/) {
    (times_factor_column_in_place<J>(A, S, damp::make_index_sequence<N>{}), ...);
}

/** @brief Row @p M of C S into @p CS, its entries @p K. */
template<size_t M, const auto& P, typename V, size_t NX, size_t NY, typename T, size_t... K>
constexpr void reading_row_times_factor(const PatternMatrix<P, T, V>& C, const Matrix<NX, NX, T>& S, Matrix<NY, NX, T>& CS, damp::index_sequence<K...> /*columns*/) {
    ((CS(M, K) = pattern_row_times_factor_column<M, K>(C, S)), ...);
}

/** @brief Rows @p M of C S into @p CS. */
template<const auto& P, typename V, size_t NX, size_t NY, typename T, size_t... M>
constexpr void reading_rows_times_factor(const PatternMatrix<P, T, V>& C, const Matrix<NX, NX, T>& S, Matrix<NY, NX, T>& CS, damp::index_sequence<M...> /*rows*/) {
    (reading_row_times_factor<M>(C, S, CS, damp::make_index_sequence<NX>{}), ...);
}

/**
 * @brief @p S ← A S in place for a lower-triangular S: column j of the product reads column j of S
 *        only, so one column of scratch is all it takes
 *
 * The result is dense; triangularize() makes it a factor again.
 */
template<size_t N, typename T>
constexpr void times_factor_in_place(const Matrix<N, N, T>& A, Matrix<N, N, T>& S) {
    for (size_t j = 0; j < N; ++j) {
        T column[N]; // written before it is read
        for (size_t i = 0; i < N; ++i) {
            T s{0};
            for (size_t k = j; k < N; ++k) {
                s += A(i, k) * S(k, j);
            }
            column[i] = s;
        }
        for (size_t i = 0; i < N; ++i) {
            S(i, j) = column[i];
        }
    }
}

/** @brief @p S ← A S in place for an A whose zeros and ones are known at compile time: no term for a zero, no multiply for a one. */
template<const auto& P, typename V, size_t N, typename T>
constexpr void times_factor_in_place(const PatternMatrix<P, T, V>& A, Matrix<N, N, T>& S) {
    static_assert(P.rows() == N && P.cols() == N, "A S takes a square A of S's size.");
    times_factor_columns_in_place(A, S, damp::make_index_sequence<N>{});
}

/**
 * @brief Time update of the factor: S ← the lower-triangular factor of A S Sᵀ Aᵀ + Γ Γᵀ
 *
 * The pre-array [A S, Γ] is triangularized by orthogonal reflections (triangularize()), so the
 * sum A P Aᵀ + G Q Gᵀ is never formed and cannot lose a small eigenvalue to a large one. A S is
 * written over S a column at a time, and the reflections run on a copy of Γ: the stack is NX
 * scalars and that copy, 0.7 kB at twelve states in float on a Cortex-M4F against the 1.8 kB of
 * the covariance form's products.
 *
 * Cost for NX states, Γ lower triangular (NW ≥ NX): ½NX³ multiply-adds for A S and NX³ for the
 * triangularization, with NX square roots and divisions.
 *
 * @tparam Shape Γ's: `lower` where it is lower triangular (noise_factor_is_triangular), else `dense`
 * @param S Factor of the covariance, lower triangular; updated in place
 * @param A State transition matrix, dense or on a pattern (its zeros then cost nothing in A S)
 * @param Gamma Factor of the process noise on the state, from process_noise_factor()
 *
 * @see "Discrete square root filtering: a survey of current techniques" (Kaminski, Bryson &
 *      Schmidt, 1971), IEEE TAC 16(6)
 */
template<FactorShape Shape, size_t NX, size_t NQ, typename T, typename AMatrix>
constexpr void sqrt_time_update(Matrix<NX, NX, T>& S, const AMatrix& A, const Matrix<NX, NQ, T>& Gamma) {
    times_factor_in_place(A, S);
    if constexpr (Shape == FactorShape::lower) {
        Matrix<NX, NQ, T> E{detail::unfilled}; // the reflections overwrite it: Γ's columns, loaded as they are reached
        triangularize<FactorShape::lower>(S, E, ColumnsFrom<NX, NQ, T>{Gamma});
    } else {
        Matrix<NX, NQ, T> E{Gamma}; // the reflections overwrite it: a dense Γ is read whole by the first
        triangularize<FactorShape::dense>(S, E);
    }
}

/**
 * @brief S ← the lower-triangular factor of S Sᵀ + Γ Γᵀ, for a lower-triangular Γ and any S: the time
 *        update with A = I, [S, Γ] triangularized in place with no product
 *
 * The half of a step's process noise a filter on a continuous model adds before its transition
 * (ExtendedKalmanFilter), and what an MHE's readings say of a state added to the weight of its prior
 * (first_state_factor). Cost: NX³ multiply-adds and NX square roots.
 */
template<size_t NX, typename T>
constexpr void sqrt_add_noise(Matrix<NX, NX, T>& S, const Matrix<NX, NX, T>& Gamma) {
    Matrix<NX, NX, T> E{detail::unfilled}; // the reflections overwrite it: Γ's columns, loaded as they are reached
    triangularize<FactorShape::lower>(S, E, ColumnsFrom<NX, NX, T>{Gamma});
}

/** @brief @p CS = C S for a lower-triangular S and a dense C. */
template<size_t NX, size_t NY, typename T>
constexpr void reading_times_factor(const Matrix<NY, NX, T>& C, const Matrix<NX, NX, T>& S, Matrix<NY, NX, T>& CS) {
    for (size_t m = 0; m < NY; ++m) {
        for (size_t k = 0; k < NX; ++k) {
            T s{0};
            for (size_t i = k; i < NX; ++i) {
                s += C(m, i) * S(i, k);
            }
            CS(m, k) = s;
        }
    }
}

/** @brief @p CS = C S for a lower-triangular S and a C whose zeros and ones are known at compile time. */
template<const auto& P, typename V, size_t NX, size_t NY, typename T>
constexpr void reading_times_factor(const PatternMatrix<P, T, V>& C, const Matrix<NX, NX, T>& S, Matrix<NY, NX, T>& CS) {
    static_assert(PatternMatrix<P, T, V>::NR == NY && PatternMatrix<P, T, V>::NC == NX, "C is NY × NX.");
    reading_rows_times_factor(C, S, CS, damp::make_index_sequence<NY>{});
}

/**
 * @brief What whiten_reading() reads of a reading's noise factor L besides L: the reciprocal of each
 *        pivot and where the perfect rows end, taken once where L is set and not on every update
 */
template<size_t NY, typename T>
struct ReadingNoiseScale {
    damp::array<T, NY> inv_pivot{};    ///< 1/L(m, m) for a row with noise of its own; 0 for a perfect row, whose pivot is 0
    size_t             perfect_end{0}; ///< One past the last perfect row: every row from it on has noise of its own
};

/** @brief One past the last zero on the diagonal of a noise factor `L`: ReadingNoiseScale::perfect_end. */
template<size_t NY, typename T>
[[nodiscard]] constexpr size_t perfect_rows_end(const Matrix<NY, NY, T>& L) {
    size_t end = 0;
    for (size_t m = 0; m < NY; ++m) {
        if (!(L(m, m) > T{0})) {
            end = m + 1;
        }
    }
    return end;
}

/** @brief The scale of a noise factor @p L (lower triangular, a non-negative diagonal): ReadingNoiseScale. */
template<size_t NY, typename T>
[[nodiscard]] constexpr ReadingNoiseScale<NY, T> reading_noise_scale(const Matrix<NY, NY, T>& L) {
    ReadingNoiseScale<NY, T> out{};
    for (size_t m = 0; m < NY; ++m) {
        out.inv_pivot[m] = (L(m, m) > T{0}) ? (T{1} / L(m, m)) : T{0};
    }
    out.perfect_end = perfect_rows_end(L);
    return out;
}

/**
 * @brief A reading's noise covariance R factored for sqrt_measurement_update(): R = L Lᵀ, the
 *        reciprocals of L's pivots, and whether R is a covariance at all
 *
 * L is semidefinite_factor()'s, so R may be singular: a row of the reading with no noise of its
 * own, a perfect measurement, has a zero on L's diagonal. An R that is not positive semidefinite
 * or not finite has no factor: @c valid is false, and an update with it is refused. Where R is
 * set once (a filter's own reading, a `constexpr` design's), so are the reciprocals: an update
 * multiplies by them, and a ConstantKalman's are constants of its type.
 */
template<size_t NY, typename T>
struct [[nodiscard]] ReadingNoiseFactor {
    Matrix<NY, NY, T>        L{};          ///< Lower-triangular factor of R; a zero column for a row with no noise of its own
    ReadingNoiseScale<NY, T> scale{};      ///< L's pivots' reciprocals, and where its perfect rows end
    bool                     valid{false}; ///< R is positive semidefinite and finite

    /** @brief The same factor in another scalar, its reciprocals taken in that scalar. */
    template<typename U>
    constexpr ReadingNoiseFactor<NY, U> as() const {
        static_assert(detail::member_count<ReadingNoiseFactor> == 3, "ReadingNoiseFactor: a member added here needs a line in as<U>()");
        const Matrix<NY, NY, U> Lu = damp::as<U>(L);
        return {Lu, reading_noise_scale(Lu), valid};
    }
};

/** @brief The factor of a covariance R given on the tick (positive semidefinite; only its lower triangle is read), or an invalid one when R is indefinite or not finite. */
template<size_t NY, typename T>
constexpr ReadingNoiseFactor<NY, T> tick_noise_factor(const Matrix<NY, NY, T>& R) {
    ReadingNoiseFactor<NY, T> out{.L = Matrix<NY, NY, T>(unfilled)};
    out.valid = semidefinite_factor(R, out.L, out.scale.inv_pivot); // the reciprocals the factorization took
    if (out.valid) {                                                // L is written then, and only then
        out.scale.perfect_end = perfect_rows_end(out.L);
    }
    return out;
}

/** @brief The factor of the covariance R of a model's own reading, taken once where R is set: tick_noise_factor(), and where only rounding makes R indefinite, of with_raised_variances. */
template<size_t NY, typename T>
constexpr ReadingNoiseFactor<NY, T> reading_noise_factor(const Matrix<NY, NY, T>& R) {
    const auto out = tick_noise_factor(R);
    return out.valid ? out : tick_noise_factor(with_raised_variances(R));
}

/**
 * @brief The size of the terms row @p m of C S is summed from, ‖|C_m|·|S|‖: what a perfect row's
 *        ‖f‖ is measured against, so that "zero" is the rounding of those terms and not a literal
 */
template<size_t NX, typename T, typename CMatrix>
[[nodiscard]] constexpr T reading_row_reach(const CMatrix& C, const Matrix<NX, NX, T>& S, size_t m) {
    T sum{0};
    for (size_t k = 0; k < NX; ++k) {
        T column{0};
        for (size_t i = k; i < NX; ++i) {
            column += damp::abs(C(m, i)) * damp::abs(S(i, k));
        }
        sum += column * column;
    }
    return damp::sqrt(sum);
}

/** @brief reading_row_reach() of a C and a factor S, row by row: what a perfect row's test reads, as a function object. */
template<typename CMatrix, size_t NX, typename T>
struct FactorRowReach {
    const CMatrix&           C; ///< The reading's C
    const Matrix<NX, NX, T>& S; ///< The factor

    [[nodiscard]] constexpr T operator()(size_t m) const { return reading_row_reach(C, S, m); }
};

/** @brief Row sizes given as a vector, reach[m]: the UnscentedKalmanFilter's, from its sigma points. */
template<size_t NY, typename T>
struct GivenRowReach {
    const ColVec<NY, T>& reach; ///< The size of the terms each row was summed from

    [[nodiscard]] constexpr T operator()(size_t m) const { return reach[m]; }
};

/**
 * @brief The scale of row @p m of a reading that has no noise of its own: 1/√(eps·‖f‖²), its noise
 *        taken at the rounding of its own prior variance ‖f‖² = c̃ P c̃ᵀ
 *
 * A perfect measurement would set the variance of what it reads to zero. It is given the rounding
 * of that variance instead, eps times the prior, and is then a reading like any other, with
 * α = 1 + 1/eps: Carlson's update needs no special case. The estimate takes the reading to
 * within eps of the innovation, and the factor keeps √eps of the prior standard deviation there,
 * well above the rounding of its own entries, so a later reading still finds a variance to
 * divide by and not that rounding.
 *
 * @param terms The size of the terms f was summed from (reading_row_reach(), and the rows
 *              subtracted from it)
 * @return false if ‖f‖ is not finite, or is zero to the rounding of those terms, within
 *         64·(NX + NY)·eps of their size: no noise and no prior variance, C P Cᵀ + R singular
 */
template<size_t NX, size_t NY, typename T>
[[nodiscard]] constexpr bool perfect_row_scale(const Matrix<NY, NX, T>& CS, size_t m, T terms, T& scale) {
    T norm2{0};
    for (size_t k = 0; k < NX; ++k) {
        norm2 += CS(m, k) * CS(m, k);
    }
    const T norm = damp::sqrt(norm2);
    const T rounding = T{64} * static_cast<T>(NX + NY) * eps<T>() * terms;
    if (!damp::isfinite(norm2) || !(norm > rounding)) {
        return false;
    }
    scale = T{1} / (damp::sqrt(eps<T>()) * norm);
    return true;
}

/**
 * @brief Row @p m of CS and of ν less the rows before it through L: the returned ν(m) − Σ L(m, j) ν(j),
 *        and CS(m, ·) − Σ L(m, j) CS(j, ·) in place
 *
 * A zero of L (an uncorrelated pair, every pair of a diagonal R) is no term: one test per pair, and
 * none per entry. The rows before m are finite, as whiten_reading() has tested them, so leaving out
 * a product with zero changes nothing.
 */
template<size_t NX, size_t NY, typename T>
[[nodiscard]] constexpr T subtract_earlier_rows(Matrix<NY, NX, T>& CS, const ColVec<NY, T>& nu, const Matrix<NY, NY, T>& L, size_t m) {
    T v = nu[m];
    for (size_t j = 0; j < m; ++j) {
        const T l = L(m, j);
        if (l == T{0}) {
            continue;
        }
        v -= l * nu[j];
        for (size_t k = 0; k < NX; ++k) {
            CS(m, k) -= l * CS(j, k);
        }
    }
    return v;
}

/** @brief Row @p m scaled to unit noise by @p scale, ν(m) = v·scale: false if its 1 + ‖f‖² is not finite. */
template<size_t NX, size_t NY, typename T>
[[nodiscard]] constexpr bool scale_whitened_row(Matrix<NY, NX, T>& CS, ColVec<NY, T>& nu, size_t m, T v, T scale) {
    nu[m] = v * scale;
    T alpha{1};
    for (size_t k = 0; k < NX; ++k) {
        CS(m, k) *= scale;
        alpha += CS(m, k) * CS(m, k);
    }
    return damp::isfinite(alpha);
}

/**
 * @brief Whiten a reading in place with the factor L of its noise: each row of CS and of ν less the
 *        rows before it through L, then scaled to unit noise
 *
 * The whitened reading has unit, uncorrelated noise, so its rows can be taken one at a time. A
 * row with a positive pivot is multiplied by the pivot's reciprocal, taken where L was set
 * (ReadingNoiseScale). A row with a zero pivot has no noise left once the earlier rows are
 * subtracted, a perfect measurement, and is scaled by perfect_row_scale(). Up to the last perfect
 * row the sizes of the rows' terms are followed, for that row's test; past it no row reads them,
 * so a reading with no perfect row (any positive definite R) follows none.
 *
 * @param CS    C S on entry, C̃ S on return
 * @param nu    The innovation on entry, whitened on return
 * @param L     Factor of the reading's noise covariance (ReadingNoiseFactor::L)
 * @param scale L's pivots' reciprocals and where its perfect rows end (reading_noise_scale(L))
 * @param row_reach row_reach(m): the size of the terms row m of C S was summed from
 *                  (reading_row_reach() for a C and S), called for a perfect row's test only
 * @param row_scale The scale each row was whitened by, s_m: 1/L(m, m), or a perfect row's
 * @return false if a perfect row has no prior variance either, or if a row's 1 + ‖f‖² is not
 *         finite: a NaN or ±Inf in C, or an innovation variance past the scalar's range. CS and ν
 *         are scratch; nothing of the filter is written.
 */
template<size_t NX, size_t NY, typename T, typename Reach>
[[nodiscard]] constexpr bool whiten_reading(
    Matrix<NY, NX, T>&              CS,
    ColVec<NY, T>&                  nu,
    const Matrix<NY, NY, T>&        L,
    const ReadingNoiseScale<NY, T>& scale,
    const Reach&                    row_reach,
    T (&row_scale)[NY]
) {
    T reach[NY]; // the size of each whitened row's terms, up to the last perfect row: written before it is read
    for (size_t m = 0; m < NY; ++m) {
        const bool followed = m < scale.perfect_end; // a perfect row at m or past it reads this row's terms
        T          terms{0};
        if (followed) {
            terms = static_cast<T>(row_reach(m));
            for (size_t j = 0; j < m; ++j) {
                terms += damp::abs(L(m, j)) * reach[j];
            }
        }
        const T v = subtract_earlier_rows(CS, nu, L, m);
        T       s = scale.inv_pivot[m];
        if (followed && !(L(m, m) > T{0}) && !perfect_row_scale(CS, m, terms, s)) { // a perfect row is a followed one
            return false;                                                           // nothing to learn from it: no noise and no prior variance
        }
        if (followed) {
            reach[m] = terms * s;
        }
        row_scale[m] = s;
        if (!scale_whitened_row(CS, nu, m, v, s)) {
            return false;
        }
    }
    return true;
}

/**
 * @brief Carlson's rotation for one row of a whitened reading (carlson_update()): its coefficients,
 *        where they end, and the row's innovation standard deviation
 *
 * The coefficients are arrays of the caller's, written whole by carlson_row(): a row's are read
 * twice by a gated update, once for the reading and once for the factor.
 */
template<size_t NX, typename T>
struct CarlsonRow {
    T(&b)
    [NX]; ///< √(α_{k+1}/α_k); 1 on a column f does not move
    T(&c)
    [NX];               ///< f_k/√(α_{k+1} α_k); 0 on a column f does not move
    size_t top{0};      ///< One past the last column f moves
    T      inv_root{1}; ///< 1/√α₀: the reciprocal of the row's innovation standard deviation, whitened
};

/** @brief Carlson's coefficients for row @p m of @p CS into @p row, taken from the last column to the first (carlson_update()). */
template<size_t NX, size_t NY, typename T>
constexpr void carlson_row(const Matrix<NY, NX, T>& CS, size_t m, CarlsonRow<NX, T>& row) {
    T alpha{1};
    T root{1};
    T inv_root{1};
    row.top = 0;
    for (size_t k = NX; k-- > 0;) {
        const T f = CS(m, k);
        if (f == T{0}) {
            row.b[k] = T{1}; // an exact zero of f is the identity on its column: no square root
            row.c[k] = T{0};
            continue;
        }
        if (row.top == 0) {
            row.top = k + 1;
        }
        const T alpha_k = alpha + (f * f);
        const T root_k = damp::sqrt(alpha_k);
        const T inv_root_k = T{1} / root_k;
        row.b[k] = root * inv_root_k;
        row.c[k] = (f * inv_root_k) * inv_root;
        alpha = alpha_k;
        root = root_k;
        inv_root = inv_root_k;
    }
    row.inv_root = inv_root;
}

/** @brief Row @p m's Carlson rotation applied to the factor and the estimate: S ← S T, x̂ += P c̃ᵀ·@p gain. */
template<size_t NX, size_t NY, typename T>
constexpr void carlson_factor(Matrix<NX, NX, T>& S, ColVec<NX, T>& x, const Matrix<NY, NX, T>& CS, size_t m, const CarlsonRow<NX, T>& row, T gain) {
    const size_t top = row.top;
    for (size_t i = 0; i < NX; ++i) {
        T e{0};
        for (size_t k = ((i + 1 < top) ? (i + 1) : top); k-- > 0;) {
            const T old = S(i, k);
            S(i, k) = (row.b[k] * old) - (row.c[k] * e);
            e += old * CS(m, k);
        }
        x[i] += e * gain;
    }
}

/** @brief Row @p m's Carlson rotation applied to the rows of the reading after it, which move with the factor, and to their innovations. */
template<size_t NX, size_t NY, typename T>
constexpr void carlson_later_rows(Matrix<NY, NX, T>& CS, ColVec<NY, T>& nu, size_t m, const CarlsonRow<NX, T>& row, T gain) {
    for (size_t r = m + 1; r < NY; ++r) {
        T e{0};
        for (size_t k = row.top; k-- > 0;) {
            const T old = CS(r, k);
            CS(r, k) = (row.b[k] * old) - (row.c[k] * e);
            e += old * CS(m, k);
        }
        nu[r] -= e * gain;
    }
}

/**
 * @brief Carlson's triangular update for row @p m of a whitened reading: S ← S T with
 *        T Tᵀ = I − f fᵀ/α, f = Sᵀc̃ᵀ the row of @p CS and α = 1 + fᵀf
 *
 * With @f$ \alpha_k = 1 + \sum_{j \ge k} f_j^2 @f$, taken from the last column to the first,
 * @f[
 *   s^+_{ik} = \sqrt{\tfrac{\alpha_{k+1}}{\alpha_k}}\, s_{ik}
 *              - \frac{f_k}{\sqrt{\alpha_{k+1}\alpha_k}} \sum_{j>k} s_{ij} f_j ,
 * @f]
 * and the sum, run to the first column, is row i of P c̃ᵀ: the gain is that over α₀. Each column
 * is one plane rotation of [√α, f; ·, S] with the gain column left unscaled, so the update is an
 * orthogonal triangularization at three multiplies an entry. S stays lower triangular, and its
 * diagonal is only ever scaled by a factor in (0, 1]: no entry of the factor is the difference of
 * two covariances.
 *
 * The same T is applied to the rows of CS after m, which are the later readings' f on the updated
 * factor, and their innovations move with the estimate. Neither part reads the other's result, so
 * a gated update applies the later rows of every row first, for the NIS, and the factor after
 * (carlson_row(), carlson_later_rows(), and carlson_factor(), the same arithmetic in two passes).
 *
 * Columns past the last nonzero of f are left alone: a reading of the leading states only costs
 * its own columns.
 *
 * @return 1/√α₀, for the reading's NIS and its spread (InnovationFit)
 */
template<size_t NX, size_t NY, typename T>
constexpr T carlson_update(Matrix<NX, NX, T>& S, ColVec<NX, T>& x, Matrix<NY, NX, T>& CS, ColVec<NY, T>& nu, size_t m) {
    T      b[NX]; // √(α_{k+1}/α_k)
    T      c[NX]; // f_k/√(α_{k+1} α_k)
    T      alpha{1};
    T      root{1};
    T      inv_root{1};
    size_t top = 0; // one past the last column f moves
    for (size_t k = NX; k-- > 0;) {
        const T f = CS(m, k);
        if (f == T{0}) {
            b[k] = T{1}; // an exact zero of f is the identity on its column: no square root
            c[k] = T{0};
            continue;
        }
        if (top == 0) {
            top = k + 1;
        }
        const T alpha_k = alpha + (f * f);
        const T root_k = damp::sqrt(alpha_k);
        const T inv_root_k = T{1} / root_k;
        b[k] = root * inv_root_k;
        c[k] = (f * inv_root_k) * inv_root;
        alpha = alpha_k;
        root = root_k;
        inv_root = inv_root_k;
    }
    const T gain = nu[m] * (inv_root * inv_root); // ν̃/α₀
    for (size_t i = 0; i < NX; ++i) {
        T e{0};
        for (size_t k = ((i + 1 < top) ? (i + 1) : top); k-- > 0;) {
            const T old = S(i, k);
            S(i, k) = (b[k] * old) - (c[k] * e);
            e += old * CS(m, k);
        }
        x[i] += e * gain;
    }
    for (size_t r = m + 1; r < NY; ++r) {
        T e{0};
        for (size_t k = top; k-- > 0;) {
            const T old = CS(r, k);
            CS(r, k) = (b[k] * old) - (c[k] * e);
            e += old * CS(m, k);
        }
        nu[r] -= e * gain;
    }
    return inv_root;
}

/** @brief Row @p m's terms of the reading's InnovationFit: ν̃²/α₀ to the NIS, s/√α₀ to the reciprocal spread. */
template<typename T>
constexpr void fit_row(InnovationFit<T>& fit, T whitened, T inv_root, T row_scale) {
    const T z = whitened * inv_root;
    fit.nis += z * z;
    fit.inv_spread *= row_scale * inv_root;
}

/**
 * @brief Measurement update of the factor and the estimate with a reading already on the factor:
 *        its innovation ν, CS = C S, and the factor L of its noise covariance
 *
 * sqrt_measurement_update() past forming C S: the reading whitened with L (whiten_reading()) and
 * its rows taken one at a time by Carlson's update (carlson_update()). A filter with no C enters
 * here with C S formed its own way: the UnscentedKalmanFilter's is the central difference of its
 * sigma points, the statistically linearized reading.
 *
 * Every refusal is decided before anything is written, as sqrt_measurement_update() documents:
 * an innovation that is not finite, a NaN or ±Inf in CS, an innovation variance past the range
 * of T, or a perfect row with no prior variance.
 *
 * @param S     Factor of the covariance, lower triangular; updated in place
 * @param x     Estimate; corrected in place
 * @param nu    Innovation y − ŷ (NY rows)
 * @param CS    The reading on the factor, C S: scratch, overwritten (by reference, not copied in)
 * @param L     Lower-triangular factor of the reading's noise covariance; a zero on its diagonal
 *              for a row with no noise of its own
 * @param scale L's pivots' reciprocals and where its perfect rows end (reading_noise_scale(L))
 * @param reach reach(m): the size of the terms row m of CS was summed from, for a perfect row's test
 * @return false if the reading cannot be used: S and x are unchanged
 */
template<size_t NX, size_t NY, typename T, typename Reach>
[[nodiscard]] constexpr bool sqrt_measurement_update_on_factor(
    Matrix<NX, NX, T>&              S,
    ColVec<NX, T>&                  x,
    const ColVec<NY, T>&            nu,
    Matrix<NY, NX, T>&              CS,
    const Matrix<NY, NY, T>&        L,
    const ReadingNoiseScale<NY, T>& scale,
    const Reach&                    reach
) {
    InnovationFit<T> fit{}; // not kept: dead where the caller reads no fit
    return sqrt_measurement_update_on_factor(S, x, nu, CS, L, scale, reach, fit, NoGate{}) == UpdateStatus::ok;
}

/**
 * @brief sqrt_measurement_update_on_factor() that also keeps the reading's InnovationFit, and
 *        rejects it when an InnovationGate is given and its NIS passes the gate's threshold
 *
 * Without a gate (@p gate a NoGate) each row is applied as it is formed, as in the form above, and
 * the fit adds a multiply-add and a multiply a row. With one, Carlson's rotation of every row is
 * applied first to the rows of the reading after it alone, which is all the NIS reads, and the
 * factor and the estimate are rotated only once the reading has passed: each row's coefficients
 * are then formed again from its row of CS, which the first pass left as the second reads it, at
 * NX more square roots and divisions a row and no copy of the factor.
 *
 * @param fit  Written when the reading is taken or rejected; unchanged when it is refused
 * @param gate The gate, InnovationGate, or NoGate. A gate whose threshold is not finite and
 *             positive refuses the reading.
 * @return ok when taken; refused, or rejected by the gate, with S and x unchanged
 */
template<size_t NX, size_t NY, typename T, typename Reach, typename Gate>
constexpr UpdateStatus sqrt_measurement_update_on_factor(
    Matrix<NX, NX, T>&              S,
    ColVec<NX, T>&                  x,
    const ColVec<NY, T>&            nu,
    Matrix<NY, NX, T>&              CS,
    const Matrix<NY, NY, T>&        L,
    const ReadingNoiseScale<NY, T>& scale,
    const Reach&                    reach,
    InnovationFit<T>&               fit,
    const Gate&                     gate
) {
    constexpr bool kGated = !damp::is_same_v<Gate, NoGate>;
    if constexpr (kGated) {
        if (!damp::finite_positive(gate.max_nis)) {
            return UpdateStatus::refused; // a gate that takes nothing, or every reading
        }
    }
    if (!mat::all_of(nu, [](T v) { return damp::isfinite(v); })) {
        return UpdateStatus::refused; // a NaN or ±Inf reading: the estimate would take it
    }
    ColVec<NY, T> whitened = nu;
    T             row_scale[NY]; // written whole by whiten_reading()
    if (!whiten_reading(CS, whitened, L, scale, reach, row_scale)) {
        return UpdateStatus::refused;
    }
    InnovationFit<T>  seen{.entries = static_cast<T>(NY)};
    T                 b[NX]; // written whole by carlson_row() for each row
    T                 c[NX];
    CarlsonRow<NX, T> row{b, c};
    if constexpr (kGated) {
        for (size_t m = 0; m < NY; ++m) {
            carlson_row(CS, m, row);
            carlson_later_rows(CS, whitened, m, row, whitened[m] * (row.inv_root * row.inv_root));
            fit_row(seen, whitened[m], row.inv_root, row_scale[m]);
        }
        fit = seen;
        if (!(seen.nis <= gate.max_nis)) {
            return UpdateStatus::rejected; // nothing of the filter written
        }
        for (size_t m = 0; m < NY; ++m) {
            carlson_row(CS, m, row);
            carlson_factor(S, x, CS, m, row, whitened[m] * (row.inv_root * row.inv_root));
        }
    } else {
        for (size_t m = 0; m < NY; ++m) {
            const T w = whitened[m]; // as the rows before it leave it: carlson_update moves only the later ones
            fit_row(seen, w, carlson_update(S, x, CS, whitened, m), row_scale[m]);
        }
        fit = seen;
    }
    return UpdateStatus::ok;
}

/**
 * @brief Measurement update of the factor and the estimate with a reading of innovation ν, output
 *        matrix C and noise covariance R = L Lᵀ
 *
 * The reading is whitened with R's factor, ν̃ = L⁻¹ν and C̃ = L⁻¹C, so a full R is handled, and
 * its rows are then taken one at a time by Carlson's update (carlson_update()). CS = C̃ S is formed
 * once: each row's update is applied to the rows after it, so no row is formed twice.
 *
 * R may be singular. A row with no noise of its own, a perfect measurement (R = 0, or a
 * zero-variance row), is taken at the rounding of its own prior variance (perfect_row_scale()):
 * the estimate then reads C x̂ = y to within eps of the innovation, and what the row reads keeps
 * eps times its prior variance in the factor.
 *
 * Chosen against the two other factored updates, in float, on priors up to P₀/R = 10¹² and
 * (NX, NY) = (2, 1), (6, 3), and (12, 4). All three hold the covariance to the same accuracy: a
 * median error of 2·10⁻⁵ of the covariance itself at twelve states, and of 0.2 to 0.5 of it on
 * the first ticks of the widest prior. The array update, a triangularization of the whole
 * pre-array [[L, C S], [0, S]], takes 1.4 times the tick's run time and an (NX + NY)² array:
 * 1.1 kB of stack against 0.48 kB at (12, 4) on a Cortex-M4F. Bierman's U-D update takes no
 * square root and about the same stack; with its time update the tick runs 1.6 times faster at two
 * states and 1.35 times slower at twelve. It carries U and D, not a factor S, and that time
 * update orthogonalizes a copy of the whole NX × (NX + NW) pre-array, 1.4 kB against 0.7 kB at
 * twelve states.
 *
 * Every refusal is decided before anything is written, so a refused reading leaves @p S and
 * @p x bit for bit: an R that is not positive semidefinite or not finite (@p noise is not
 * valid), an innovation that is not finite (a NaN or ±Inf reading), a NaN or ±Inf in C, an
 * innovation variance past the range of T, or a perfect row whose prior variance is zero as
 * well, to the rounding of the terms it is summed from: a perfect reading of a state known
 * exactly. That last one is the singular C P Cᵀ + R the covariance form refused; with any noise,
 * or any prior variance, C P Cᵀ + R is positive definite by construction. Perfect rows that read
 * the same thing twice are both taken, the second against the rounding the first left.
 *
 * Cost for NX states and NY readings: about 2·NY·NX² multiply-adds, NY·NX square roots and
 * divisions (Carlson's, one per column a row moves; the noise's pivots are multiplied by their
 * reciprocals), and NY × NX + 2·NX + NY scalars of stack: 0.5 kB for the whole update at (12, 4) in
 * float on a Cortex-M4F, against the 4.6 kB of the Joseph form. A reading with a perfect row
 * costs ½·NX² more multiply-adds for each row up to it.
 *
 * @param S     Factor of the covariance, lower triangular; updated in place
 * @param x     Estimate; corrected in place
 * @param nu    Innovation y − ŷ (NY rows)
 * @param C     Output matrix of the reading, dense or on a pattern
 * @param L     Lower-triangular factor of the reading's noise covariance (a valid one)
 * @param scale L's pivots' reciprocals and where its perfect rows end (reading_noise_scale(L))
 * @return false if the reading cannot be used: S and x are unchanged
 *
 * @see "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal 11(9)
 * @see "Factorization Methods for Discrete Sequential Estimation" (Bierman, 1977), ch. V
 */
template<size_t NX, size_t NY, typename T, typename CMatrix>
[[nodiscard]] constexpr bool sqrt_measurement_update(
    Matrix<NX, NX, T>& S, ColVec<NX, T>& x, const ColVec<NY, T>& nu, const CMatrix& C, const Matrix<NY, NY, T>& L, const ReadingNoiseScale<NY, T>& scale
) {
    Matrix<NY, NX, T> CS{detail::unfilled};
    reading_times_factor(C, S, CS);
    return sqrt_measurement_update_on_factor(S, x, nu, CS, L, scale, FactorRowReach<CMatrix, NX, T>{C, S});
}

/** @brief sqrt_measurement_update() with the reading's noise factored by reading_noise_factor(): false, and nothing changed, when it is not valid. */
template<size_t NX, size_t NY, typename T, typename CMatrix>
[[nodiscard]] constexpr bool sqrt_measurement_update(Matrix<NX, NX, T>& S, ColVec<NX, T>& x, const ColVec<NY, T>& nu, const CMatrix& C, const ReadingNoiseFactor<NY, T>& noise) {
    if (!noise.valid) {
        return false; // R is not a covariance
    }
    Matrix<NY, NX, T> CS{detail::unfilled};
    reading_times_factor(C, S, CS);
    return sqrt_measurement_update_on_factor(S, x, nu, CS, noise.L, noise.scale, FactorRowReach<CMatrix, NX, T>{C, S});
}

/**
 * @brief sqrt_measurement_update() with the reading's noise factored by reading_noise_factor(), its
 *        InnovationFit kept in @p fit, and an optional gate (sqrt_measurement_update_on_factor())
 *
 * @return ok when taken; refused (an R that is not valid among the causes), or rejected by the
 *         gate, with S and x unchanged
 */
template<size_t NX, size_t NY, typename T, typename CMatrix, typename Gate>
constexpr UpdateStatus sqrt_measurement_update(
    Matrix<NX, NX, T>&               S,
    ColVec<NX, T>&                   x,
    const ColVec<NY, T>&             nu,
    const CMatrix&                   C,
    const ReadingNoiseFactor<NY, T>& noise,
    InnovationFit<T>&                fit,
    const Gate&                      gate
) {
    if (!noise.valid) {
        return UpdateStatus::refused; // R is not a covariance
    }
    Matrix<NY, NX, T> CS{detail::unfilled};
    reading_times_factor(C, S, CS);
    return sqrt_measurement_update_on_factor(S, x, nu, CS, noise.L, noise.scale, FactorRowReach<CMatrix, NX, T>{C, S}, fit, gate);
}

/**
 * @brief Rank-one downdate of a factor: S ← the lower-triangular factor of S Sᵀ − v vᵀ, refused
 *        when that is not positive definite along every column v moves
 *
 * Column k is one hyperbolic rotation of the pair (S's column k, v): with
 * @f$ r = \sqrt{(s_{kk} - v_k)(s_{kk} + v_k)} @f$, @f$ c = r/s_{kk} @f$, and
 * @f$ \sigma = v_k/s_{kk} @f$, the column becomes @f$ (s_{ik} - \sigma v_i)/c @f$ below r and
 * v becomes @f$ c\,v_i - \sigma s^+_{ik} @f$. A column where v is exactly zero is the identity and is
 * left alone, so a state known exactly (a zero column) passes when v does not reach it.
 *
 * A downdate is the subtraction that a factor otherwise never takes, and it is the one step whose
 * result can fail to be a covariance: |v_k| ≥ s_kk is refused before anything is written, and so
 * is a result that is not finite. The filters reach it only where the unscented transform's
 * weights leave no other choice (UnscentedKalmanFilter with κ < 0 and β < α²).
 *
 * Cost: N²/2 multiply-adds and N square roots.
 *
 * @param S Lower-triangular factor; written only on success
 * @param v The vector taken out
 * @return false if S Sᵀ − v vᵀ is not positive definite along a column v moves, or not finite: S is unchanged
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §6.5 (updating and downdating a Cholesky factor)
 * @see "The effects of rounding error on an algorithm for downdating a Cholesky factorization"
 *      (Stewart, 1979), IMA J. Appl. Math. 23(2)
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool cholesky_downdate(Matrix<N, N, T>& S, ColVec<N, T> v) {
    Matrix<N, N, T> W = S;
    for (size_t k = 0; k < N; ++k) {
        const T vk = v[k];
        if (vk == T{0}) {
            continue; // the identity on column k
        }
        const T skk = W(k, k);
        const T r2 = (skk - damp::abs(vk)) * (skk + damp::abs(vk));
        if (!damp::finite_positive(r2) || !damp::finite_positive(skk)) {
            return false; // |v_k| ≥ s_kk: S Sᵀ − v vᵀ is not positive definite along this column
        }
        const T r = damp::sqrt(r2);
        const T c = r / skk;
        const T sigma = vk / skk;
        W(k, k) = r;
        for (size_t i = k + 1; i < N; ++i) {
            const T sik = (W(i, k) - (sigma * v[i])) / c;
            v[i] = (c * v[i]) - (sigma * sik);
            W(i, k) = sik;
        }
    }
    if (!mat::all_of(W, [](T e) { return damp::isfinite(e); })) {
        return false;
    }
    S = W;
    return true;
}

} // namespace damp::detail

/** @brief design::kalman refuses what its runtimes do not factor, and forms a covariance on its factor as they do. */
namespace damp::design::detail {

using ::damp::detail::covariance_of_factor;
using ::damp::detail::factor_covariance;
using ::damp::detail::factorable_covariance; // a noise or an InitialCovariance that is not a covariance
using ::damp::detail::FactorShape;
using ::damp::detail::innovation_whitener;
using ::damp::detail::semidefinite_factor;
using ::damp::detail::times_factor_in_place;
using ::damp::detail::triangularize;

} // namespace damp::design::detail

/** @brief The smoother on a filter's log works on the filter's factors as the filters do (sim::smooth). */
namespace damp::sim::detail {

using ::damp::detail::covariance_of_factor;
using ::damp::detail::FactorShape;
using ::damp::detail::process_noise_factor;
using ::damp::detail::sqrt_add_noise;
using ::damp::detail::triangularize;

} // namespace damp::sim::detail
