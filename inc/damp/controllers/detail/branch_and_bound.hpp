// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

// IWYU pragma: private, include "damp/design/qp.hpp"

/**
 * @file branch_and_bound.hpp
 * @brief The branch and bound of design::solve_miqp on a factored Hessian (detail::branch_and_bound),
 *        and the solver of an MPC with an IntegerInputs, which runs it each tick (detail::IntegerSolver)
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/active_set.hpp"
#include "damp/controllers/detail/integer_values.hpp"
#include "damp/design/qp_types.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/** @brief A subproblem of branch_and_bound() that waits its turn: the integers' box, and the active set to start from. */
template<size_t NV, typename T, typename Row>
struct BranchNode {
    Bounds<NV, T>        box{};         ///< The box on the integer variables, as offsets from x₀
    damp::array<Row, NV> hint{};        ///< The active sides of the relaxation it was split from
    size_t               hint_count{0}; ///< How many sides `hint` holds
};

/** @brief The active-set changes a relaxation takes at most, on @p NV variables and @p NI two-sided rows with a box row per variable: 10·(3·NV + 2·NI). */
template<size_t NV, size_t NI>
inline constexpr size_t relaxation_iterations = 10 * (NV + (2 * (NI + NV)));

/**
 * @brief What branch_and_bound() works in, too large for a tick's stack: the rows with a box row per variable
 *        below them, and the subproblems that wait. Nothing in it is kept from one search to the next.
 */
template<size_t MaxNodes, size_t NV, size_t NI, typename T>
struct BranchWorkspace {
    static constexpr size_t NR = NI + NV; ///< The rows, then a box row per variable
    using Row = QPSides<NV, NR, T, Sided::two>::Row;
    using Node = BranchNode<NV, T, Row>;

    TwoSidedRows<NV, NR, T>     rows{};  ///< The caller's rows, then the identity
    damp::array<Node, MaxNodes> stack{}; ///< The subproblems, the next one last
};

/**
 * @brief The minimizer of ½xᵀHx + fᵀx on two-sided rows, with the marked variables integer, by
 *        depth-first branch and bound on one factor of H
 *
 * design::solve_miqp has the method and its statuses. What the nodes share is formed once: the factor
 * @p L, the rows with a two-sided row lᵥ ≤ xᵥ ≤ uᵥ per variable below them, and the rows' norms. A node
 * writes its box into the bounds of those last rows, so a variable branched on both sides, or fixed
 * (l = u), is one row. A node's solve starts with its parent's active sides held (HintUse::hold), whose
 * bounds it shares: a variable is split where it is fractional, so on none of its own bounds.
 *
 * The search runs about x₀, the root relaxation rounded on the integer variables: each relaxation
 * then sees an integer bound at the scale of its offset from x₀ rather than of x. In float a bound at
 * 1e4 lies inside the active-set solver's slack tolerance ((NV+1)·64·ε of the row's magnitude) and
 * would never bind.
 *
 * @tparam MaxNodes   Room for the subproblems that wait their turn
 * @param work        Room for the search, a law's member or a design's local; what it holds is overwritten
 * @param L           The factor of @p H: HessianFactor, or another with its substitutions
 * @param H           The Hessian
 * @param f           The linear cost
 * @param rows        The constraint rows
 * @param b           Their bounds
 * @param is_integer  Which variables must be integers
 * @param max_nodes   The relaxations allowed, each of at most relaxation_iterations active-set changes
 * @param integer_tol Distance from an integer that counts as one
 * @return The best integer point, its cost, the relaxations solved, and the active sides of @p rows with
 *         their multipliers: side i the upper one of row i, NI + i its lower one. Where no integer point
 *         was found, x is the root relaxation's, its marked variables not integers.
 */
template<size_t MaxNodes, size_t NV, size_t NI, typename T, typename Factor>
constexpr ActiveSetResult<NV, NV, T> branch_and_bound(
    BranchWorkspace<MaxNodes, NV, NI, T>& work,
    const Factor&                         L,
    const Matrix<NV, NV, T>&              H,
    const ColVec<NV, T>&                  f,
    const TwoSidedRows<NV, NI, T>&        rows,
    const Bounds<NI, T>&                  b,
    const damp::array<bool, NV>&          is_integer,
    size_t                                max_nodes,
    T                                     integer_tol
) {
    using Workspace = BranchWorkspace<MaxNodes, NV, NI, T>;
    using Relaxation = ActiveSetResult<NV, NV, T>;
    using Row = Workspace::Row;
    using Node = Workspace::Node;
    constexpr size_t NR = Workspace::NR;
    constexpr T      big = unbounded_bound<T>();
    constexpr size_t max_iterations = relaxation_iterations<NV, NI>;
    // Integral within integer_tol plus the roundoff of the value (a float relaxation on a bound
    // is off by its ulp). The cap keeps a half-integer fractional at any magnitude.
    constexpr T roundoff = static_cast<T>(8 * (NV + 1)) * eps<T>();

    Relaxation result{};
    if (!damp::isfinite(integer_tol)) {
        result.status = QPStatus::NonFinite; // a NaN tolerance could read every relaxation as integral
        return result;
    }

    // The most fractional marked variable, or NV when x is integral.
    const auto most_fractional = [&](const ColVec<NV, T>& x) {
        size_t var = NV;
        T      worst{0};
        for (size_t v = 0; v < NV; ++v) {
            const T frac = damp::abs(x(v) - round_scalar(x(v)));
            if (is_integer[v] && frac > damp::max(worst, integer_tol + damp::min(roundoff * damp::abs(x(v)), T{0.25}))) {
                worst = frac;
                var = v;
            }
        }
        return var;
    };

    // The rows with the boxes below them, unbounded until a branch tightens one.
    TwoSidedRows<NV, NR, T>& all = work.rows;
    Bounds<NR, T>            bounds{};
    for (size_t i = 0; i < NI; ++i) {
        for (size_t v = 0; v < NV; ++v) {
            all.A(i, v) = rows.A(i, v);
        }
        all.lower_offset(i) = rows.lower_offset(i);
        bounds.lower(i) = b.lower(i);
        bounds.upper(i) = b.upper(i);
    }
    for (size_t v = 0; v < NV; ++v) {
        all.A(NI + v, v) = T{1};
    }
    const auto sides = two_sided(all, bounds);
    const auto norms = QPRows<NR, T>::of(sides);

    // The active sides of the caller's rows, the boxes' left out.
    const auto on_rows = [](Relaxation relaxed) {
        size_t kept = 0;
        for (size_t a = 0; a < relaxed.active && a < NV; ++a) {
            const size_t side = relaxed.rows[a];
            if (side % NR < NI) {
                relaxed.rows[kept] = (side < NR) ? side : (side - NV);
                relaxed.lambda[kept] = relaxed.lambda[a];
                ++kept;
            }
        }
        relaxed.active = kept;
        return relaxed;
    };

    Relaxation root = gi_active_set(L, f, sides, norms, max_iterations, damp::array<Row, NV>{}, 0);
    root.iterations = 1;
    result.iterations = 1;
    if (!root.success) {
        const bool proven = (root.status == QPStatus::NonFinite || root.status == QPStatus::Infeasible);
        result.status = proven ? root.status : QPStatus::MaxIterations;
        result.x = root.x;
        return result;
    }
    const size_t first = most_fractional(root.x);
    if (first == NV) {
        return on_rows(root);
    }

    // The problem in the offsets from x₀.
    ColVec<NV, T> x0{};
    for (size_t v = 0; v < NV; ++v) {
        x0(v) = is_integer[v] ? round_scalar(root.x(v)) : T{0};
    }
    const ColVec<NV, T> fs{f + (H * x0)};
    for (size_t i = 0; i < NI; ++i) {
        T ax{0};
        for (size_t v = 0; v < NV; ++v) {
            ax += rows.A(i, v) * x0(v);
        }
        if (b.upper(i) < big / T{4}) {
            bounds.upper(i) = b.upper(i) - ax;
        }
        if (b.lower(i) > -big / T{4}) {
            bounds.lower(i) = b.lower(i) - (ax - (rows.lower_offset(i) * x0(NV - 1)));
        }
    }

    damp::array<Node, MaxNodes>& stack = work.stack;
    size_t                       depth = 0;
    bool                         truncated = false;

    // Two children of a node: x ≤ ⌊value⌋ and x ≥ ⌊value⌋ + 1 on one variable, the nearer on top.
    const auto branch = [&](const Node& node, const Relaxation& at, size_t var) {
        if (depth + 2 > MaxNodes) {
            truncated = true;
            return;
        }
        Node down{.box = node.box};
        for (size_t a = 0; a < at.active && a < NV; ++a) {
            down.hint[a] = static_cast<Row>(at.rows[a]);
        }
        down.hint_count = at.active;
        Node    up = down;
        const T fl = floor_scalar(at.x(var));
        down.box.upper(var) = fl;
        up.box.lower(var) = fl + T{1};
        const bool down_first = at.x(var) - fl < T{0.5};
        stack[depth++] = down_first ? up : down;
        stack[depth++] = down_first ? down : up;
    };
    result.x = root.x; // until an integer point replaces it
    root.x = root.x - x0;
    branch(Node{}, root, first);

    T best = big;
    while (depth > 0 && result.iterations < max_nodes) {
        const Node node = stack[--depth];
        for (size_t v = 0; v < NV; ++v) {
            bounds.lower(NI + v) = node.box.lower(v);
            bounds.upper(NI + v) = node.box.upper(v);
        }
        Relaxation relaxed = gi_active_set<HintUse::hold>(L, fs, sides, norms, max_iterations, node.hint, node.hint_count);
        if ((relaxed.success && relaxed.iterations == 0) || relaxed.status == QPStatus::Degenerate) {
            // The parent's point meets the new bound within the slack tolerance, so nothing moved and the
            // same variable would be split again; or the path from it ran into near-dependent sides. From
            // the unconstrained minimizer the bound joins on the way, and the path is another one.
            relaxed = gi_active_set(L, fs, sides, norms, max_iterations - relaxed.iterations, node.hint, 0); // the two within one relaxation's changes
        }
        relaxed.iterations = ++result.iterations;
        if (relaxed.status == QPStatus::NonFinite) {
            return relaxed; // it holds no point
        }
        if (!relaxed.success) {
            // Only a proven-infeasible relaxation prunes soundly; a budget or
            // degeneracy stop leaves the subtree unexplored, so the result can no
            // longer claim optimality (or infeasibility).
            truncated = truncated || (relaxed.status != QPStatus::Infeasible);
            continue;
        }
        if (relaxed.objective >= best) {
            continue; // bound: cannot beat the incumbent
        }
        // Offsets from the integral x₀ keep integrality.
        const size_t var = most_fractional(relaxed.x);
        if (var < NV) {
            branch(node, relaxed, var);
        } else {
            best = relaxed.objective;
            result = on_rows(relaxed); // the new incumbent
        }
    }

    truncated = truncated || (depth > 0);
    if (!result.success) {
        result.status = truncated ? QPStatus::MaxIterations : QPStatus::Infeasible;
        return result;
    }
    // Anytime: the incumbent is a valid integer-feasible point even when
    // the search was truncated (it just may not be proven optimal).
    result.status = truncated ? QPStatus::MaxIterations : QPStatus::Success;
    result.x = result.x + x0; // back from the offsets
    result.objective = dot(result.x, ColVec<NV, T>((static_cast<T>(0.5) * (H * result.x)) + f));
    return result;
}

/** @brief The room a tick's search of an MPC with an IntegerInputs works in: @p NB of its NV variables are integers, and twice NB subproblems and two more can wait. */
template<size_t NV, size_t NI, size_t NB, typename T>
using IntegerSearch = BranchWorkspace<(2 * NB) + 2, NV, NI, T>;

/**
 * @brief The solver of an MPC with an IntegerInputs: branch_and_bound() on a kept factor of H, on NV
 *        variables, of which @p NB are integers, and NI two-sided rows
 *
 * It stands where detail::TickSolver does on another MPC, and keeps the factor and which variables are
 * integers from one tick to the next. Its x holds exact integers on those: the solver's are within its
 * tolerance of them. Where the search stopped with no integer point, they are the root relaxation's,
 * rounded. The law keeps the room for the search (IntegerSearch) beside it, so sizeof counts it, and a
 * table of designs (design::schedule) holds the factors alone.
 *
 * The tolerance is √ε, above what a float relaxation leaves on a variable that no row pins, since a
 * smaller one splits on the roundoff. Twice NB subproblems and two more have room to wait: a search
 * that goes deeper, on inputs with many levels, stops as one out of its budget does.
 */
template<size_t NV, size_t NI, size_t NB, typename T>
class IntegerSolver {
public:
    /** @brief Factor @p H, and take which variables are integers. */
    constexpr void prepare(const Matrix<NV, NV, T>& H, const damp::array<bool, NV>& is_integer) {
        is_integer_ = is_integer;
        auto factor = factor_hessian(H);
        if (factor) {
            factor_ = damp::move(*factor); // moved: a copy's self-assignment test is not constant on a constinit law
        }
    }

    /** @brief The tick's solve, inside @p b, in at most @p max_nodes relaxations, in the room @p work. H is the one prepare() took: a design's, which factors. */
    [[nodiscard]] constexpr ActiveSetResult<NV, NV, T> solve(
        IntegerSearch<NV, NI, NB, T>& work, const Matrix<NV, NV, T>& H, const ColVec<NV, T>& f, const TwoSidedRows<NV, NI, T>& rows, const Bounds<NI, T>& b, size_t max_nodes
    ) const {
        constexpr T tol = damp::sqrt(eps<T>());
        auto        result = branch_and_bound(work, factor_, H, f, rows, b, is_integer_, max_nodes, tol);
        for (size_t v = 0; v < NV; ++v) {
            result.x(v) = is_integer_[v] ? round_scalar(result.x(v)) : result.x(v);
        }
        return result;
    }

private:
    HessianFactor<NV, T>  factor_{};     // chol(H), with its diagonal's reciprocals
    damp::array<bool, NV> is_integer_{}; // the integer moves
};

} // namespace detail

namespace design::detail {

using ::damp::detail::branch_and_bound;
using ::damp::detail::BranchWorkspace;

} // namespace design::detail

} // namespace damp
