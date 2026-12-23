// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/trim.hpp"

/**
 * @file trim_design.hpp
 * @brief The solver behind design::trim: the options it takes and the checks of a call, the problem they
 *        give, and the Levenberg–Marquardt steps on its free entries, with their certificate
 */

#include "damp/backend.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/design/trim_types.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/model_concepts.hpp"
#include "damp/systems/operating_point.hpp"

namespace damp::design {

namespace detail {

/** @brief The options design::trim takes: the point (the guess and the known values), what is held, the outputs held at .y, ẋ, the step, and the tolerance on rest. */
using trim_options = option_set<kind::OperatingPoint, kind::FixedStates, kind::FixedInputs, kind::TrackedOutputs, kind::StateDerivative, kind::JacobianStep, kind::RestTolerance>;

/** @brief The Levenberg–Marquardt steps a trim takes at most. */
inline constexpr size_t kTrimIterations = 100;

/**
 * @brief The outputs a trim holds at the point's .y: those a TrackedOutputs lists, every output
 *        for TrackedOutputs{} or for a .y given without one, else none
 */
template<size_t NY, typename P, typename... Opts>
consteval size_t trim_tracked() {
    if constexpr (option_count<kind::TrackedOutputs, Opts...> > 0) {
        constexpr size_t kListed = listed_by<kind::TrackedOutputs, Opts...>;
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

/** @brief The known values and the structure of a trim: the guess, the targets, what is held, and which outputs are tracked. */
template<size_t NX, size_t NU, size_t NY, size_t NZ, typename T>
struct TrimProblem {
    ColVec<NX, T>                          x{};       ///< The state: the fixed entries' values, the free ones' guess
    ColVec<NU, T>                          u{};       ///< The input: the fixed entries' values, the free ones' guess
    ColVec<NX, T>                          xdot{};    ///< The ẋ solved for
    ColVec<NY, T>                          y{};       ///< The outputs' targets
    damp::array<bool, NX>                  fixed_x{}; ///< The states held
    damp::array<bool, NU>                  fixed_u{}; ///< The inputs held
    damp::array<size_t, (NZ > 0 ? NZ : 1)> tracked{}; ///< The outputs held at y, NZ of them
    T                                      epsilon{}; ///< The central-difference step

    /**
     * @brief What each equation's residual may be at a point certified, past its rounding: a
     *        RestTolerance's drift, then its output of each output held (0 without one).
     */
    ColVec<NX + NZ, T> tolerance{};
};

/**
 * @brief The free entries of a trim and the solver over them: its residual, its Jacobian, and the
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
    constexpr ColVec<NE, T> residual(const ColVec<NX, T>& x, const ColVec<NU, T>& u) const {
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
    constexpr Matrix<NE, NX + NU, T> jacobian(const ColVec<NX, T>& x, const ColVec<NU, T>& u) const {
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
    constexpr ColVec<NE, T> scale(const Matrix<NE, NX + NU, T>& J, const ColVec<NX, T>& x, const ColVec<NU, T>& u) const {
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
[[nodiscard]] constexpr damp::optional<Matrix<NE, 1, T>> lm_step(
    const HeldRows<NE, T>&       h,
    const ColVec<NE, T>&         Wr,
    const ColVec<NE, T>&         D,
    T                            mu,
    const damp::array<bool, NE>& held
) {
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
constexpr TrimResult<NX, NU, NY, T> trim_solve(const F& f, const H& h, const TrimProblem<NX, NU, NY, NZ, T>& problem) {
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
        return refused<Result>(DesignStatus::non_finite_model); // the model is not finite at the guess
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
template<ModelOutput Output, typename H, size_t NX, size_t NU, typename T>
consteval size_t trim_outputs() {
    if constexpr (Output == ModelOutput::measurement) {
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
template<size_t NX, size_t NU, size_t NY, size_t NZ, ModelOutput Output, typename Point, typename... Opts>
consteval int trim_refusal() {
    constexpr size_t kFixedX = listed_by<kind::FixedStates, Opts...>;
    constexpr size_t kFixedU = listed_by<kind::FixedInputs, Opts...>;
    if constexpr (Output != ModelOutput::measurement && (option_count<kind::TrackedOutputs, Opts...> > 0 || Point::outputs > 0)) {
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

/**
 * @brief A trim's problem as its options give it: the OperatingPoint's guess and targets, ẋ's
 *        target (StateDerivative), and the Jacobian's step; trim_sized sets the lists and the tolerance
 */
template<size_t NX, size_t NU, size_t NY, size_t NZ, typename T, typename... Opts>
[[nodiscard]] constexpr TrimProblem<NX, NU, NY, NZ, T> trim_problem(const Opts&... opts) {
    using Point = option_t<kind::OperatingPoint, OperatingPoint<>, Opts...>;
    const Point                    point = option<kind::OperatingPoint>(OperatingPoint<>{}, opts...);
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
    return problem;
}

/**
 * @brief Marks on @p problem the states and the inputs a trim holds, its FixedStates and FixedInputs
 * @return false where either lists an index past its field, or one twice
 */
template<size_t NX, size_t NU, size_t NY, size_t NZ, typename T, typename... Opts>
[[nodiscard]] constexpr bool mark_fixed(TrimProblem<NX, NU, NY, NZ, T>& problem, const Opts&... opts) {
    bool lists = true;
    if constexpr (listed_by<kind::FixedStates, Opts...> > 0) {
        lists = mark_listed(problem.fixed_x, the<kind::FixedStates>(opts...).states);
    }
    if constexpr (listed_by<kind::FixedInputs, Opts...> > 0) {
        lists = mark_listed(problem.fixed_u, the<kind::FixedInputs>(opts...).inputs) && lists;
    }
    return lists;
}

/**
 * @brief Sets on @p problem the outputs a trim holds at their targets: its TrackedOutputs, or the
 *        first NZ outputs without one
 * @return false where TrackedOutputs lists an index past the outputs, or one twice
 */
template<size_t NX, size_t NU, size_t NY, size_t NZ, typename T, typename... Opts>
[[nodiscard]] constexpr bool mark_tracked(TrimProblem<NX, NU, NY, NZ, T>& problem, const Opts&... opts) {
    if constexpr (NZ > 0 && listed_by<kind::TrackedOutputs, Opts...> > 0) {
        const auto            held = the<kind::TrackedOutputs>(opts...);
        damp::array<bool, NY> seen{};
        if (!mark_listed(seen, held.outputs)) {
            return false;
        }
        for (size_t k = 0; k < NZ; ++k) {
            problem.tracked[k] = held.outputs[k];
        }
    } else {
        for (size_t k = 0; k < NZ; ++k) {
            problem.tracked[k] = k;
        }
    }
    return true;
}

/** @brief trim at known sizes: the counts checked at compile time, the lists, and the values at run time, then the solve. */
template<size_t NX, size_t NU, typename T, ModelOutput Output, typename F, typename H, typename... Opts>
[[nodiscard]] constexpr auto trim_sized(const F& dynamics, const H& output, const Opts&... opts) {
    using Point = option_t<kind::OperatingPoint, OperatingPoint<>, Opts...>;
    constexpr size_t NY = trim_outputs<Output, H, NX, NU, T>();
    constexpr size_t NZ = trim_tracked<NY, Point, Opts...>();
    constexpr int    kRefusal = trim_refusal<NX, NU, NY, NZ, Output, Point, Opts...>();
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
        const RestTolerance<NX, NY, T> tolerance = rest_tolerance_of<NX, NY, T>(opts...);
        TrimProblem<NX, NU, NY, NZ, T> problem = trim_problem<NX, NU, NY, NZ, T>(opts...);
        const bool                     lists = mark_fixed(problem, opts...);
        if (!mark_tracked(problem, opts...)) {
            return refused<Result>(DesignStatus::bad_index_lists);
        }
        if (!damp::finite_positive(problem.epsilon) || !tolerance_valid(tolerance)) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
        const auto finite = [](T v) { return damp::isfinite(v); };
        if (!lists) {
            return refused<Result>(DesignStatus::bad_index_lists); // an index past its field, or listed twice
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
 * @brief trim once its options are checked: the sizes and the counts at compile time, the lists,
 *        and the values at run time, then the solve
 */
template<ModelOutput Output, typename F, typename H, typename... Opts>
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
        constexpr bool kContinuous = !DiscreteDynamics<F, NX, NU, T>;
        static_assert(kContinuous, "design::trim takes a continuous model ẋ = f(x, u): this one is a discrete step xₖ₊₁ = f(xₖ, uₖ), as its sample_time() says.");
        constexpr bool kOutput = Output != ModelOutput::measurement || requires(const H& h, const ColVec<NX, T>& x, const ColVec<NU, T>& u) { h(x, u); };
        static_assert(kOutput, "The second argument is the measurement y = h(x, u), a function or callable that takes x and u as ColVecs, or the first option.");
        if constexpr (!kDynamics || !kContinuous || !kOutput) {
            return TrimResult<NX, NU, 0, T>{};
        } else {
            return trim_sized<NX, NU, T, Output>(dynamics, output, opts...);
        }
    }
}

} // namespace detail

} // namespace damp::design
