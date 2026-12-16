// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trim.hpp
 * @brief Trim: the operating point where a nonlinear model rests (design-time)
 *
 * design::trim finds x and u where ẋ = f(x, u) is 0 (or a given ẋ), with some states and inputs
 * held at known values and some outputs y = h(x, u) at targets: the point design::linearize then
 * linearizes about. The point in and out is one OperatingPoint.
 *
 * @code
 * // The pendulum held still at 0.5 rad: θ fixed, θ̇ and τ found
 * constexpr auto held = design::trim(pendulum, design::OperatingPoint{.x = {0.5, 0.0}}, design::FixedStates{0});
 * constexpr auto lin = design::linearize(pendulum, held.operating_point);
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/design/linearization.hpp" // IWYU pragma: export (JacobianStep, and the linearization a trim feeds)
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp" // IWYU pragma: export
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export

namespace damp::design {

/**
 * @struct FixedStates
 * @brief Holds the listed states at the point's values during a trim, as in `FixedStates{0, 2}`.
 *
 * The others are free, and the trim moves them from the point's values, its guess. Left out (or
 * `FixedStates{}`), none is fixed. An index past the states or listed twice is refused with
 * DesignStatus::bad_weights.
 *
 * @tparam N States listed
 */
template<size_t N = 0>
struct FixedStates {
    static constexpr size_t listed = N;    ///< States listed
    using option_kind = kind::FixedStates; ///< Its kind of design option
    size_t states[N]{};                    ///< Indices of the states held at the point's values, each once
};

/** @brief No state fixed: no list. */
template<>
struct FixedStates<0> {
    static constexpr size_t listed = 0;    ///< States listed
    using option_kind = kind::FixedStates; ///< Its kind of design option
};

/** @brief FixedStates{0, 2}: N from the indices, as TrackedOutputs{…} takes its count. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
FixedStates(I, Rest...) -> FixedStates<1 + sizeof...(Rest)>;
/** @brief FixedStates{{0, 2}} and FixedStates{.states = {0, 2}}: N from the braces. */
template<size_t N>
FixedStates(size_t (&&)[N]) -> FixedStates<N>;

/**
 * @struct FixedInputs
 * @brief Holds the listed inputs at the point's values during a trim, as in `FixedInputs{0}`.
 *
 * The others are free, and the trim moves them from the point's values, its guess. Left out (or
 * `FixedInputs{}`), none is fixed. An index past the inputs or listed twice is refused with
 * DesignStatus::bad_weights.
 *
 * @tparam N Inputs listed
 */
template<size_t N = 0>
struct FixedInputs {
    static constexpr size_t listed = N;    ///< Inputs listed
    using option_kind = kind::FixedInputs; ///< Its kind of design option
    size_t inputs[N]{};                    ///< Indices of the inputs held at the point's values, each once
};

/** @brief No input fixed: no list. */
template<>
struct FixedInputs<0> {
    static constexpr size_t listed = 0;    ///< Inputs listed
    using option_kind = kind::FixedInputs; ///< Its kind of design option
};

/** @brief FixedInputs{0}: N from the indices. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
FixedInputs(I, Rest...) -> FixedInputs<1 + sizeof...(Rest)>;
/** @brief FixedInputs{{0, 1}} and FixedInputs{.inputs = {0, 1}}: N from the braces. */
template<size_t N>
FixedInputs(size_t (&&)[N]) -> FixedInputs<N>;

/**
 * @struct StateDerivative
 * @brief Gives the ẋ a trim solves for, such as a steady climb or a constant drift, in place of
 *        rest.
 *
 * `StateDerivative{0.0, 1.5}`, one entry per state, the count from the list and the scalar from
 * its first entry (double for an integer), or `StateDerivative{{0.0, 1.5}}`. Left out, ẋ = 0.
 * Another count than the model's states does not compile; an entry that is not finite is
 * refused with DesignStatus::invalid_parameter.
 *
 * The point found is then not at rest, on purpose: design::linearize there keeps that ẋ as its
 * drift, and a design that builds a law or a filter about the point refuses the linearization
 * (DesignStatus::not_at_rest). Its Jacobians are for analysis, or for a law about a trajectory.
 */
template<size_t NX = 1, typename T = double>
struct StateDerivative {
    static constexpr size_t states = NX;       ///< The states it gives
    using option_kind = kind::StateDerivative; ///< Its kind of design option
    T values[NX] = {};                         ///< ẋ, one entry per state
};

/** @brief StateDerivative{0.0, 1.5}: NX from the list, the scalar from its first entry (double for an integer). */
template<typename P, typename... Rest>
    requires(damp::is_arithmetic_v<P> && (damp::is_arithmetic_v<Rest> && ...))
StateDerivative(P, Rest...) -> StateDerivative<1 + sizeof...(Rest), damp::conditional_t<damp::is_integral_v<P>, double, P>>;
/** @brief StateDerivative{{0.0, 1.5}} and StateDerivative{.values = {…}}: NX and the scalar from the braces. */
template<size_t NX, typename T>
StateDerivative(T (&&)[NX]) -> StateDerivative<NX, T>;

/**
 * @brief A trim's result: the point it found, how many steps it took, and whether it is one
 */
template<size_t NX, size_t NU, size_t NY, typename T = double>
struct [[nodiscard]] TrimResult {
    OperatingPoint<NX, NU, NY, T> operating_point{};                   ///< x and u found, and y = h(x, u) there (no y without h)
    size_t                        iterations{0};                       ///< Levenberg–Marquardt steps taken
    bool                          success{false};                      ///< status == DesignStatus::ok
    DesignStatus                  status{DesignStatus::not_converged}; ///< ok, or why the trim failed

    /** @brief True when the trim succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same result in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr TrimResult<NX, NU, NY, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The options design::trim takes: the point (the guess and the known values), what is held, the outputs held at .y, ẋ, the step and the tolerance on rest. */
using trim_options = option_set<kind::OperatingPoint, kind::FixedStates, kind::FixedInputs, kind::TrackedOutputs, kind::StateDerivative, kind::JacobianStep, kind::RestTolerance>;

/** @brief The Levenberg–Marquardt steps a trim takes at most. */
inline constexpr size_t kTrimIterations = 100;

/** @brief The indices a TrackedOutputs lists (0: every output). */
template<typename O>
inline constexpr size_t tracked_listed = 0;

/** @brief A TrackedOutputs' count. */
template<size_t NZ>
inline constexpr size_t tracked_listed<TrackedOutputs<NZ>> = NZ;

/**
 * @brief The outputs a trim holds at the point's .y: those a TrackedOutputs lists, every output
 *        for TrackedOutputs{} or for a .y given without one, else none
 */
template<size_t NY, typename P, typename... Opts>
consteval size_t trim_tracked() {
    if constexpr (option_count<kind::TrackedOutputs, Opts...> > 0) {
        constexpr size_t kListed = tracked_listed<option_t<kind::TrackedOutputs, void, Opts...>>;
        return kListed > 0 ? kListed : NY;
    } else {
        return P::outputs > 0 ? NY : 0;
    }
}

/** @brief Mark each index of @p list in @p mask. @return false for an index past N or listed twice. */
template<size_t N, size_t M>
[[nodiscard]] constexpr bool mark_listed(damp::array<bool, N>& mask, const size_t (&list)[M]) {
    for (size_t i = 0; i < M; ++i) {
        if (list[i] >= N || mask[list[i]]) {
            return false;
        }
        mask[list[i]] = true;
    }
    return true;
}

/** @brief The known values and the structure of a trim: the guess, the targets, what is held and which outputs are tracked. */
template<size_t NX, size_t NU, size_t NY, size_t NZ, typename T>
struct TrimProblem {
    ColVec<NX, T>                          x{};         ///< The state: the fixed entries' values, the free ones' guess
    ColVec<NU, T>                          u{};         ///< The input: the fixed entries' values, the free ones' guess
    ColVec<NX, T>                          xdot{};      ///< The ẋ solved for
    ColVec<NY, T>                          y{};         ///< The outputs' targets
    damp::array<bool, NX>                  fixed_x{};   ///< The states held
    damp::array<bool, NU>                  fixed_u{};   ///< The inputs held
    damp::array<size_t, (NZ > 0 ? NZ : 1)> tracked{};   ///< The outputs held at y, NZ of them
    T                                      epsilon{};   ///< The central-difference step
    ColVec<NX + NZ, T>                     tolerance{}; ///< What each equation's residual may be at a point certified, past its rounding: a RestTolerance's drift, then its output of each output held (0 without one)
};

/**
 * @brief The free entries of a trim and the solver over them: its residual, its Jacobian and the
 *        scale of each equation
 *
 * v = [x; u] has NX + NU entries; the unknowns are its entries not held, NX + NZ of them, as many
 * as the equations r = [f(x, u) − ẋ; h(x, u)ᵢ − yᵢ for the tracked i].
 */
template<size_t NX, size_t NU, size_t NY, size_t NZ, typename T, typename F, typename H>
struct TrimSystem {
    static constexpr size_t NE = NX + NZ; ///< Equations and unknowns

    const F&                              f;       ///< The dynamics
    const H&                              h;       ///< The measurement (unread when NZ = 0)
    const TrimProblem<NX, NU, NY, NZ, T>& problem; ///< The known values
    damp::array<size_t, NE>               free{};  ///< The entries of v = [x; u] the trim moves

    /** @brief vᵢ: x's entries, then u's. */
    [[nodiscard]] static constexpr T entry(const ColVec<NX, T>& x, const ColVec<NU, T>& u, size_t i) { return i < NX ? x[i] : u[i - NX]; }

    /** @brief r(x, u): f − ẋ, then the tracked outputs less their targets. */
    [[nodiscard]] constexpr ColVec<NE, T> residual(const ColVec<NX, T>& x, const ColVec<NU, T>& u) const {
        ColVec<NE, T>       r{};
        const ColVec<NX, T> xdot = f(x, u);
        for (size_t i = 0; i < NX; ++i) {
            r[i] = xdot[i] - problem.xdot[i];
        }
        if constexpr (NZ > 0) {
            const ColVec<NY, T> y = h(x, u);
            for (size_t k = 0; k < NZ; ++k) {
                r[NX + k] = y[problem.tracked[k]] - problem.y[problem.tracked[k]];
            }
        }
        return r;
    }

    /**
     * @brief ∂r/∂v over all of v (NE × (NX + NU)), from the model's jacobian(x, u) or central
     *        differences, as design::linearize takes them
     */
    [[nodiscard]] constexpr Matrix<NE, NX + NU, T> jacobian(const ColVec<NX, T>& x, const ColVec<NU, T>& u) const {
        Matrix<NE, NX + NU, T>            J{};
        const DynamicsJacobian<NX, NU, T> fj = dynamics_jacobian<NX, NU, T>(f, x, u, problem.epsilon);
        for (size_t i = 0; i < NX; ++i) {
            for (size_t c = 0; c < NX + NU; ++c) {
                J(i, c) = c < NX ? fj.A(i, c) : fj.B(i, c - NX);
            }
        }
        if constexpr (NZ > 0) {
            const MeasurementJacobian<NX, NU, NY, T> hj = measurement_jacobian<NX, NU, NY, T>(h, x, u, problem.epsilon);
            for (size_t k = 0; k < NZ; ++k) {
                const size_t row = problem.tracked[k];
                for (size_t c = 0; c < NX + NU; ++c) {
                    J(NX + k, c) = c < NX ? hj.C(row, c) : hj.D(row, c - NX);
                }
            }
        }
        return J;
    }

    /**
     * @brief The size of the terms that form each equation: Σ |∂rᵢ/∂vⱼ|·max(|vⱼ|, 1) over all of v
     *        (term_sizes), and the target's magnitude, in the equation's units
     */
    [[nodiscard]] constexpr ColVec<NE, T> scale(const Matrix<NE, NX + NU, T>& J, const ColVec<NX, T>& x, const ColVec<NU, T>& u) const {
        ColVec<NE, T> s = term_sizes<NE, NX, NU, T>(J, x, u);
        for (size_t i = 0; i < NE; ++i) {
            s[i] += (i < NX) ? damp::abs(problem.xdot[i]) : damp::abs(problem.y[problem.tracked[i - NX]]);
        }
        return s;
    }
};

/**
 * @brief Whether an equation is within its tolerance (a RestTolerance's) but not at the rounding of
 *        its terms: one a trim holds once no step lowers the merit, so the others can finish
 *        (@p r and @p s finite, @p tol finite and ≥ 0, which the caller ensures)
 */
template<size_t NE, typename T>
[[nodiscard]] constexpr bool held_back(const ColVec<NE, T>& r, const ColVec<NE, T>& s, const ColVec<NE, T>& tol) {
    for (size_t i = 0; i < NE; ++i) {
        if (damp::abs(r[i]) <= tol[i] && damp::abs(r[i]) > eps<T>() * s[i]) {
            return true;
        }
    }
    return false;
}

/**
 * @brief Σ (wᵢ·eᵢ)², eᵢ = max(|rᵢ| − slackᵢ, 0): the merit a Levenberg–Marquardt step decreases
 *
 * The slack is 0 but on an equation a trim holds within its tolerance, which then counts only
 * past it: its residual, which no step lowers, would otherwise absorb the others' progress in the
 * sum's rounding.
 */
template<size_t NE, typename T>
[[nodiscard]] constexpr T weighted_merit(const ColVec<NE, T>& r, const ColVec<NE, T>& w, const ColVec<NE, T>& slack) {
    T sum{0};
    for (size_t i = 0; i < NE; ++i) {
        const T e = damp::max(damp::abs(r[i]) - slack[i], T{0});
        sum += (w[i] * e) * (w[i] * e);
    }
    return sum;
}

/** @brief The rows of WJ a step holds, as the first count columns of an orthogonal Q: none of it depends on μ. */
template<size_t NE, typename T>
struct HeldRows {
    Matrix<NE, NE, T> Q{};      ///< Orthogonal, its first count columns spanning the held rows; the identity when none is held
    Matrix<NE, NE, T> WJQ{};    ///< WJ·Q
    size_t            count{0}; ///< The held rows that are independent
};

/** @brief The HeldRows of @p held in @p WJ, each row what the ones before it leave of it, to √ε of its size (lm_step). */
template<size_t NE, typename T>
[[nodiscard]] constexpr HeldRows<NE, T> hold_rows(const Matrix<NE, NE, T>& WJ, const damp::array<bool, NE>& held) {
    HeldRows<NE, T>   out{.Q = Matrix<NE, NE, T>::identity(), .WJQ = WJ};
    Matrix<NE, NE, T> Jh_t{}; // an orthonormal basis of the held rows, as leading columns
    for (size_t i = 0; i < NE; ++i) {
        if (!held[i]) {
            continue;
        }
        ColVec<NE, T> row{};
        for (size_t k = 0; k < NE; ++k) {
            row[k] = WJ(i, k);
        }
        ColVec<NE, T> rest = row;
        for (int pass = 0; pass < 2; ++pass) { // Gram–Schmidt, twice for orthogonality
            rest = rest - (Jh_t * ColVec<NE, T>(Jh_t.transpose() * rest));
        }
        const T left = rest.norm();
        if (left > damp::sqrt(eps<T>()) * row.norm()) {
            for (size_t k = 0; k < NE; ++k) {
                Jh_t(k, out.count) = rest[k] / left;
            }
            ++out.count;
        }
    }
    if (out.count > 0) {
        out.Q = mat::full_qr(Jh_t).Q;
        out.WJQ = WJ * out.Q;
    }
    return out;
}

/**
 * @brief The Levenberg–Marquardt step δ of the weighted system: the least-squares solution of
 *        [W·J; μ·D] δ = [−W·r; 0] by Householder QR, so JᵀJ is never formed, with J_h·δ = 0 on the
 *        equations @p held
 *
 * A held equation is a constraint, not a row with a zero right-hand side: the damping would trade
 * a little of it, of order μ², for the others' progress, and on the edge of a staircase that
 * moves the held output by a whole stair. With J_hᵀ = Q·[R; 0], δ = Q·z is a step that leaves the
 * held equations alone where the first entries of z, one per independent held equation, are 0: each
 * such row of W·J·Q is set to the unit row of its entry, whose column is zero elsewhere, and the rest
 * is the same least-squares problem in the other entries of z (the null-space method).
 *
 * A held row that adds no direction to those before it (an output flat to the differences, two that
 * read the same thing) is one less entry of z to fix: the column Q would give it is an arbitrary
 * direction, which the others may need. Such a row is what the ones before it leave of it, to √ε of
 * its size, the accuracy of a differenced Jacobian.
 *
 * @return δ, or nullopt when R is singular (D has a zero, which the caller avoids)
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §6.2.3 (equality constraints by the null space)
 */
template<size_t NE, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NE, 1, T>> lm_step(const HeldRows<NE, T>& h, const ColVec<NE, T>& Wr, const ColVec<NE, T>& D, T mu, const damp::array<bool, NE>& held) {
    Matrix<2 * NE, NE, T> M{};
    Matrix<2 * NE, 1, T>  b{};
    size_t                at = 0; // the entry of z the next held equation takes
    for (size_t i = 0; i < NE; ++i) {
        if (held[i]) {
            if (at < h.count) {
                M(i, at) = T{1};
                ++at;
            }
        } else {
            for (size_t k = h.count; k < NE; ++k) {
                M(i, k) = h.WJQ(i, k);
            }
            b(i, 0) = -Wr[i];
        }
        for (size_t k = h.count; k < NE; ++k) {
            M(NE + i, k) = mu * D[i] * h.Q(i, k);
        }
    }
    const auto              qr = mat::qr_decompose(M);
    const Matrix<NE, NE, T> R = qr.R;
    const Matrix<NE, 1, T>  rhs = qr.Q.transpose() * b;
    auto                    z = mat::solve(R.upper_triangle(), rhs);
    if (z && h.count > 0) {
        for (size_t k = 0; k < h.count; ++k) {
            (*z)(k, 0) = T{0}; // exactly, not to the solve's rounding
        }
        z = Matrix<NE, 1, T>(h.Q * *z);
    }
    return z;
}

/**
 * @brief The trim of a checked problem: Levenberg–Marquardt on the free entries, then the
 *        residual certified
 *
 * See design::trim for the method and its limits.
 */
template<size_t NX, size_t NU, size_t NY, size_t NZ, typename T, typename F, typename H>
[[nodiscard]] constexpr TrimResult<NX, NU, NY, T> trim_solve(const F& f, const H& h, const TrimProblem<NX, NU, NY, NZ, T>& problem) {
    using Result = TrimResult<NX, NU, NY, T>;
    using System = TrimSystem<NX, NU, NY, NZ, T, F, H>;
    constexpr size_t NE = System::NE;
    System           sys{f, h, problem};
    size_t           n_free = 0;
    for (size_t c = 0; c < NX + NU; ++c) {
        if (!(c < NX ? problem.fixed_x[c] : problem.fixed_u[c - NX])) {
            sys.free[n_free++] = c; // the counts are checked at compile time and the lists here, so NE are free
        }
    }
    const auto    finite = [](T v) { return damp::isfinite(v); };
    ColVec<NX, T> x = problem.x;
    ColVec<NU, T> u = problem.u;
    ColVec<NE, T> r = sys.residual(x, u);
    auto          J = sys.jacobian(x, u);
    ColVec<NE, T> s = sys.scale(J, x, u);
    if (!mat::all_of(r, finite) || !mat::all_of(s, finite)) {
        return refused<Result>(DesignStatus::bad_weights); // the model is not finite at the guess
    }
    constexpr T   kMu0 = T{1} / T{32}; // √λ, Marquardt's λ₀ ≈ 10⁻³ relative to D
    ColVec<NE, T> D{};                 // Moré's scaling: each column's largest norm so far
    T             mu = kMu0;
    bool          stalled = false;
    bool          holding = false; // past the point where no step lowers the merit: each equation within its RestTolerance held, the others on to their rounding
    size_t        k = 0;
    for (;; ++k) {
        // Every equation at the rounding of its terms; once holding, one within its tolerance is done too
        if (k == kTrimIterations || stalled || residual_within(r, s, T{1}, holding ? problem.tolerance : ColVec<NE, T>{})) {
            break;
        }
        ColVec<NE, T> w{}; // the merit's weights at this iterate: each equation in units of its terms
        for (size_t i = 0; i < NE; ++i) {
            w[i] = (s[i] > T{0}) ? T{1} / s[i] : T{1};
        }
        Matrix<NE, NE, T>     WJ{};
        ColVec<NE, T>         Wr{};
        ColVec<NE, T>         slack{}; // a held equation's tolerance, which its merit counts past
        damp::array<bool, NE> held{};  // the equations no step changes, to first order (lm_step)
        for (size_t i = 0; i < NE; ++i) {
            held[i] = holding && damp::abs(r[i]) <= problem.tolerance[i];
            slack[i] = held[i] ? problem.tolerance[i] : T{0};
            Wr[i] = w[i] * r[i];
            for (size_t j = 0; j < NE; ++j) {
                WJ(i, j) = w[i] * J(i, sys.free[j]);
            }
        }
        for (size_t j = 0; j < NE; ++j) {
            T col{0};
            for (size_t i = 0; i < NE; ++i) {
                col += WJ(i, j) * WJ(i, j);
            }
            D[j] = damp::max(D[j], damp::sqrt(col));
        }
        ColVec<NE, T> Dk = D;
        for (size_t j = 0; j < NE; ++j) {
            Dk[j] = (D[j] > T{0}) ? D[j] : T{1}; // a column no equation reads yet: unit scale
        }
        const auto rows = hold_rows(WJ, held);
        const T    merit = weighted_merit(r, w, slack);
        bool       accepted = false;
        while (!accepted && mu * mu * eps<T>() <= T{1}) { // λ = μ² up to 1/ε, past which δ is below rounding
            const auto delta = lm_step(rows, Wr, Dk, mu, held);
            if (delta) {
                ColVec<NX, T> xt = x;
                ColVec<NU, T> ut = u;
                bool          negligible = true;
                for (size_t j = 0; j < NE; ++j) {
                    const size_t c = sys.free[j];
                    const T      step = (*delta)(j, 0);
                    negligible = negligible && damp::abs(step) <= eps<T>() * damp::max(damp::abs(System::entry(x, u, c)), T{1});
                    if (c < NX) {
                        xt[c] += step;
                    } else {
                        ut[c - NX] += step;
                    }
                }
                const ColVec<NE, T> rt = sys.residual(xt, ut);
                if (mat::all_of(rt, finite) && weighted_merit(rt, w, slack) < merit) {
                    x = xt;
                    u = ut;
                    r = rt;
                    accepted = true;
                    stalled = negligible;
                    mu = (mu * mu > eps<T>()) ? mu / T{4} : mu;
                    break;
                }
            }
            mu = mu * T{4};
        }
        if (accepted) {
            J = sys.jacobian(x, u);
            s = sys.scale(J, x, u);
            if (!mat::all_of(s, finite)) {
                break;
            }
        }
        // No step decreases the merit, or the one taken is below rounding: an equation within its
        // tolerance but not its rounding (a staircase's step) can pull every step its way and leave
        // the others short, so hold it and finish them. Near the edge of a step it can also keep each
        // step helping a little up to the cap, so half the steps spent says the same. Otherwise x and
        // u stay, and so do J and s.
        if ((!accepted || stalled || k >= kTrimIterations / 2) && !holding && held_back(r, s, problem.tolerance)) {
            holding = true;
            stalled = false;
            mu = kMu0;
        } else if (!accepted) {
            break;
        }
    }
    Result out{.iterations = k};
    out.operating_point.x = x;
    out.operating_point.u = u;
    if constexpr (NY > 0) {
        out.operating_point.y = h(x, u);
    }
    const bool certified = mat::all_of(x, finite) && mat::all_of(u, finite) && residual_within(r, s, trim_certificate<NX, NU, T>, problem.tolerance)
                        && mat::all_of(out.operating_point.y, finite);
    return set_status(out, certified ? DesignStatus::ok : DesignStatus::not_converged);
}

/** @brief No measurement: trim(f, opts...), whose outputs none are. */
struct NoMeasurement {};

/** @brief The outputs of a trim's measurement: what h returns, none without one. */
template<bool kMeasured, typename H, size_t NX, size_t NU, typename T>
consteval size_t trim_outputs() {
    if constexpr (kMeasured) {
        return measurement_outputs<H, NX, NU, T>();
    } else {
        return 0;
    }
}

/** @brief The states a StateDerivative among @p Opts gives, 0 without one. */
template<typename... Opts>
inline constexpr size_t derivative_states = [] {
    if constexpr (option_count<kind::StateDerivative, Opts...> == 0) {
        return size_t{0};
    } else {
        return option_t<kind::StateDerivative, void, Opts...>::states;
    }
}();

/**
 * @brief The first of a trim's compile-time refusals its sizes meet, 0 for none: one error per
 *        misuse, each with its message (trim_sized)
 */
template<size_t NX, size_t NU, size_t NY, size_t NZ, bool kMeasured, typename Point, typename... Opts>
consteval int trim_refusal() {
    constexpr size_t kFixedX = listed_by<kind::FixedStates, Opts...>;
    constexpr size_t kFixedU = listed_by<kind::FixedInputs, Opts...>;
    if constexpr (!kMeasured && (option_count<kind::TrackedOutputs, Opts...> > 0 || Point::outputs > 0)) {
        return 1;
    } else if constexpr (Point::outputs > 0 && Point::outputs != NY) {
        return 2;
    } else if constexpr (option_count<kind::StateDerivative, Opts...> > 0 && derivative_states<Opts...> != NX) {
        return 3;
    } else if constexpr (kFixedX > NX || kFixedU > NU) {
        return 4;
    } else if constexpr (kFixedX + kFixedU + NZ != NU) {
        return 5;
    } else {
        return 0;
    }
}

/** @brief trim at known sizes: the counts checked at compile time, the lists and the values at run time, then the solve. */
template<size_t NX, size_t NU, typename T, bool kMeasured, typename F, typename H, typename... Opts>
[[nodiscard]] constexpr auto trim_sized(const F& dynamics, const H& output, const Opts&... opts) {
    using Point = option_t<kind::OperatingPoint, OperatingPoint<>, Opts...>;
    constexpr size_t NY = trim_outputs<kMeasured, H, NX, NU, T>();
    constexpr size_t NZ = trim_tracked<NY, Point, Opts...>();
    constexpr int    kRefusal = trim_refusal<NX, NU, NY, NZ, kMeasured, Point, Opts...>();
    static_assert(kRefusal != 1, "Outputs held at targets need the measurement: design::trim(f, h, OperatingPoint{..., .y = {...}}, ...).");
    static_assert(kRefusal != 2, "The OperatingPoint's .y has another size than the measurement's outputs: one target per output, the ones not held unread.");
    static_assert(kRefusal != 3, "StateDerivative gives ẋ, one entry per state: StateDerivative{0.0, 1.5, ...}.");
    static_assert(kRefusal != 4, "FixedStates or FixedInputs lists more entries than the model has states or inputs.");
    static_assert(
        kRefusal != 5,
        "A trim solves as many unknowns as equations: the states and inputs not held, against ẋ's NX equations and one per output held. So the states held "
        "(FixedStates), the inputs held (FixedInputs) and the outputs held (a .y, or TrackedOutputs) number the model's inputs between them."
    );
    using Result = TrimResult<NX, NU, NY, T>;
    using Tolerance = option_t<kind::RestTolerance, RestTolerance<>, Opts...>;
    if constexpr (kRefusal != 0 || !tolerance_fits<Tolerance, NX, NY>()) { // the tolerance's sizes refused as linearize refuses them
        return Result{};
    } else {
        const Point                    point = option<kind::OperatingPoint>(OperatingPoint<>{}, opts...);
        const RestTolerance<NX, NY, T> tolerance = rest_tolerance_of<NX, NY, T>(opts...);
        TrimProblem<NX, NU, NY, NZ, T> problem{
            .x = entries_or_zeros<NX, T>(point.x),
            .u = entries_or_zeros<NU, T>(point.u),
            .y = entries_or_zeros<NY, T>(point.y),
            .epsilon = jacobian_step_of<T>(opts...),
        };
        if constexpr (option_count<kind::StateDerivative, Opts...> > 0) {
            const auto xdot = the<kind::StateDerivative>(opts...);
            for (size_t i = 0; i < NX; ++i) {
                problem.xdot[i] = static_cast<T>(xdot.values[i]);
            }
        }
        bool lists = true;
        if constexpr (listed_by<kind::FixedStates, Opts...> > 0) {
            lists = mark_listed(problem.fixed_x, the<kind::FixedStates>(opts...).states);
        }
        if constexpr (listed_by<kind::FixedInputs, Opts...> > 0) {
            lists = mark_listed(problem.fixed_u, the<kind::FixedInputs>(opts...).inputs) && lists;
        }
        if constexpr (NZ > 0 && option_count<kind::TrackedOutputs, Opts...> > 0 && tracked_listed<option_t<kind::TrackedOutputs, void, Opts...>> > 0) {
            const auto            held = the<kind::TrackedOutputs>(opts...);
            damp::array<bool, NY> seen{};
            if (!mark_listed(seen, held.outputs)) {
                return refused<Result>(DesignStatus::bad_output_lists);
            }
            for (size_t k = 0; k < NZ; ++k) {
                problem.tracked[k] = held.outputs[k];
            }
        } else {
            for (size_t k = 0; k < NZ; ++k) {
                problem.tracked[k] = k;
            }
        }
        if (!damp::finite_positive(problem.epsilon) || !tolerance_valid(tolerance)) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
        const auto finite = [](T v) { return damp::isfinite(v); };
        if (!lists) {
            return refused<Result>(DesignStatus::bad_weights); // an index past its field, or listed twice
        }
        for (size_t i = 0; i < NX; ++i) {
            problem.tolerance[i] = tolerance.drift[i];
        }
        if constexpr (NZ > 0) {
            for (size_t k = 0; k < NZ; ++k) {
                problem.tolerance[NX + k] = tolerance.output[problem.tracked[k]]; // each output held against its own, its index checked above
            }
        }
        if (!mat::all_of(problem.x, finite) || !mat::all_of(problem.u, finite) || !mat::all_of(problem.y, finite) || !mat::all_of(problem.xdot, finite)) {
            return refused<Result>(DesignStatus::invalid_parameter); // a guess or a target not finite, as every design refuses a point that is not
        }
        return trim_solve<NX, NU, NY, NZ, T>(dynamics, output, problem);
    }
}

/**
 * @brief trim once its options are checked: the sizes and the counts at compile time, the lists
 *        and the values at run time, then the solve
 */
template<bool kMeasured, typename F, typename H, typename... Opts>
[[nodiscard]] constexpr auto trim_checked(const F& dynamics, const H& output, const Opts&... opts) {
    using Point = option_t<kind::OperatingPoint, OperatingPoint<>, Opts...>;
    using Sizes = ModelSizes<F, Point>;
    if constexpr (!Sizes::known()) {
        return TrimResult<1, 1, 0>{}; // refused at compile time above: no second error
    } else {
        constexpr size_t NX = Sizes::states;
        constexpr size_t NU = Sizes::inputs;
        using T = Sizes::scalar;
        constexpr bool kDynamics = Dynamics<F, NX, NU, T>;
        static_assert(kDynamics, "The model is ẋ = f(x, u): a function or callable that takes x and u as ColVecs and returns ẋ, a ColVec of x's size.");
        constexpr bool kOutput = !kMeasured || requires(const H& h, const ColVec<NX, T>& x, const ColVec<NU, T>& u) { h(x, u); };
        static_assert(kOutput, "The second argument is the measurement y = h(x, u), a function or callable that takes x and u as ColVecs, or the first option.");
        if constexpr (!kDynamics || !kOutput) {
            return TrimResult<NX, NU, 0, T>{};
        } else {
            return trim_sized<NX, NU, T, kMeasured>(dynamics, output, opts...);
        }
    }
}

} // namespace detail

/**
 * @brief Finds an operating point of a nonlinear model, the x and u where ẋ = f(x, u) is 0, holding
 *        the given states and inputs and the given outputs at their targets.
 *
 * @code
 * // The pendulum held still at 0.5 rad: θ fixed, θ̇ and τ found (τ = −m g ℓ sin θ)
 * const auto held = design::trim(pendulum, design::OperatingPoint{.x = {0.5, 0.0}}, design::FixedStates{0});
 * // A heater's steady state at 60 °C on its sensor: the power found, the temperature too
 * const auto hot = design::trim(heater, sensor, design::OperatingPoint{.x = {}, .u = {}, .y = {60.0}});
 * @endcode
 *
 * The point is the OperatingPoint option: the values of the entries held (FixedStates,
 * FixedInputs), a guess for the others, and in .y the targets of the outputs held (every output
 * with a .y, or those a TrackedOutputs lists). A field left out is zero, and without a point the
 * guess is the origin. The trim solves r = [f(x, u) − ẋ; yᵢ − targetᵢ] = 0 for the free entries,
 * ẋ = 0 or a StateDerivative. It is square: as many free entries as equations, which the sizes
 * decide, so a count that differs does not compile. The fixed states, the fixed inputs and the
 * outputs held number the model's inputs between them.
 *
 * The method is Levenberg–Marquardt: from the guess, each step solves the least-squares problem
 * [W·J; μ·D] δ = [−W·r; 0] by Householder QR, never forming JᵀJ, and is taken when it lowers
 * ‖W·r‖, μ falling by 4 when it does and rising by 4 when it does not. J = ∂r/∂(free entries)
 * comes from the model's jacobian(x, u) or central differences, as design::linearize takes it.
 * W weighs each equation by the size of its terms at the current point (sᵢ below), so equations
 * in different units count alike and an equation whose terms grow along the way (a cube) does
 * not hold the step back, and D scales each unknown by its column's largest norm so far (Moré),
 * so the step does not depend on the unknowns' units. It stops when the residual reaches the rounding of
 * its terms, when a step changes nothing at the rounding of the entries, when no step lowers the
 * merit (μ² past 1/ε), or after 100 steps; with a RestTolerance, an equation within it is held
 * where no step lowers the merit, and the others go on (Options).
 *
 * Its answer is certified: every equation's |rᵢ| is within 64·(NX + NU)·ε of sᵢ =
 * Σⱼ |∂rᵢ/∂vⱼ|·max(|vⱼ|, 1) + |targetᵢ|, the size of the terms that form it at the point found,
 * or within a RestTolerance's entry for it, whichever is larger. Otherwise the result is
 * not_converged, with the last iterate in it: a local minimum of the merit that is no root (a
 * model with no equilibrium where asked, a guess in another basin), or a model whose evaluation
 * rounds past the size of its terms (large constants that cancel, a state carried on a large
 * offset): that rounding is not in s, and a RestTolerance states how much of it is rest.
 *
 * It finds one point, the one Levenberg–Marquardt reaches from the guess; a model with several
 * (a pendulum hanging or upright) gives the one near the guess. It does not bound the entries.
 * The scale's floor of one unit per entry is linearize's: state small coordinates in units where
 * they are of order one.
 *
 * The point of a trim that converged with ẋ = 0 is at rest, to the certificate's bound, and
 * design::linearize there gives a model a design takes (LinearizationResult::at_rest allows twice
 * that bound, and a RestTolerance as given: pass linearize the one the trim took). Two points are
 * not at rest, and a design that builds a law or a filter about one refuses its linearization
 * with DesignStatus::not_at_rest: the last iterate of a trim that is
 * not_converged, whose residual is the model's ẋ there, and the point of a trim with a
 * StateDerivative, which moves by it. The linearization reads the model again at the point it is
 * given, so it does not carry the trim's status: test the trim's own `success`, which says why.
 *
 * @see "An Algorithm for Least-Squares Estimation of Nonlinear Parameters" (Marquardt, 1963),
 *      SIAM J. Appl. Math. 11(2): the damped step and the rule for λ
 * @see "The Levenberg-Marquardt Algorithm: Implementation and Theory" (Moré, 1978), Lecture
 *      Notes in Mathematics 630: the scaling D and the step by QR of [J; √λ·D]
 * @see "Numerical Methods for Unconstrained Optimization and Nonlinear Equations" (Dennis &
 *      Schnabel, 1983), §7.2: stopping on the residual and on the step
 * @note Compare with MATLAB®'s findop with an operspec (Simulink Control Design®), and with
 *       python-control's find_operating_point: FixedStates and FixedInputs are an operspec's Known
 *       flags, the point's .y and TrackedOutputs its output specifications. Both stop on their
 *       solvers' tolerances (optimset's, scipy.optimize.root's); here the search stops at the
 *       residual's rounding and the certificate decides, which a RestTolerance widens.
 *
 * @par Options
 * - `RestTolerance`: widens the certificate, each ẋ equation by its .drift and each output held
 *   by its .output, against yᵢ − targetᵢ. It does not end the search, which goes on to the
 *   residual's rounding as without one, so the point is as near the root as the model resolves,
 *   not at the tolerance's edge. Where no step lowers the merit and an equation is within its
 *   tolerance but not its rounding (a staircase's step, which pulls every step its way), the trim
 *   holds it there and takes the others on to their rounding: its steps leave the equation held
 *   alone (a constraint of the step, to first order), and its merit counts that equation only past its tolerance. Give linearize the
 *   same tolerance: the point certified is then at rest.
 *
 * @param dynamics Continuous dynamics ẋ = f(x, u) (Dynamics)
 * @param output   Measurement y = h(x, u) (Measurement), whose outputs .y holds
 * @param opts     OperatingPoint (the guess and the values held), FixedStates, FixedInputs,
 *                 TrackedOutputs, StateDerivative, JacobianStep and RestTolerance, each at most
 *                 once
 * @return The point found, a @ref TrimResult with x, u and y = h(x, u) there.
 *
 * @par Errors
 * - `invalid_parameter`: a guess, a target or a ẋ that is not finite, a JacobianStep that is not finite
 *   and positive, or a RestTolerance entry that is negative or not finite.
 * - `bad_weights`: a model value at the guess that is not finite, or a FixedStates or FixedInputs index
 *   past its field or listed twice.
 * - `bad_output_lists`: a TrackedOutputs index past the outputs or listed twice.
 * - `not_converged`: the residual is not certified.
 */
template<typename F, typename H, typename... Opts>
    requires(!detail::design_option<H>)
[[nodiscard]] constexpr auto trim(const F& dynamics, const H& output, const Opts&... opts) {
    detail::trim_options::check<Opts...>();
    return detail::trim_checked<true>(dynamics, output, opts...);
}

/**
 * @brief Finds an operating point of nonlinear dynamics, the x and u where ẋ = f(x, u) is 0, with
 *        no outputs held.
 *
 * The options are those of trim(dynamics, output, opts...) but TrackedOutputs and a .y, which
 * need the measurement. The result's point has no y.
 */
template<typename F, typename... Opts>
    requires detail::starts_with_option<Opts...>
[[nodiscard]] constexpr auto trim(const F& dynamics, const Opts&... opts) {
    detail::trim_options::check<Opts...>();
    return detail::trim_checked<false>(dynamics, detail::NoMeasurement{}, opts...);
}

} // namespace damp::design
