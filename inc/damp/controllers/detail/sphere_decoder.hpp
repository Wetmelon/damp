// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

// IWYU pragma: private, include "damp/controllers/mpc.hpp"

/**
 * @file sphere_decoder.hpp
 * @brief The solver of an MPC whose every input takes integer values (detail::SphereDecoder): a depth-first
 *        search of the integer plans about the relaxation, by partial sums of the cost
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

/**
 * @brief A Hessian's factor from its last variable up, H = NᵀDN with N unit lower triangular: what
 *        SphereDecoder sums the cost by, and with the substitutions of HessianFactor, as H = FFᵀ with F = Nᵀ√D
 */
template<size_t NV, typename T>
struct ReverseFactor {
    Matrix<NV, NV, T> N{};        ///< The strict lower triangle of N, 0 above it and on its diagonal
    ColVec<NV, T>     half{};     ///< ½D
    ColVec<NV, T>     inv_root{}; ///< 1/√D

    /** @brief Factors @p H, which is positive definite. */
    constexpr void factor(const Matrix<NV, NV, T>& H) {
        for (size_t jj = NV; jj > 0; --jj) {
            const size_t j = jj - 1;
            T            d = H(j, j);
            for (size_t k = j + 1; k < NV; ++k) {
                d -= T{2} * half(k) * N(k, j) * N(k, j);
            }
            half(j) = T{0.5} * d;
            inv_root(j) = T{1} / damp::sqrt(d);
            for (size_t i = 0; i < j; ++i) {
                T h = H(j, i);
                for (size_t k = j + 1; k < NV; ++k) {
                    h -= T{2} * half(k) * N(k, j) * N(k, i);
                }
                N(j, i) = h / d;
            }
        }
    }

    /** @brief F⁻¹·@p rhs, by backward substitution on Nᵀ */
    constexpr ColVec<NV, T> forward(const ColVec<NV, T>& rhs) const {
        ColVec<NV, T> out = rhs;
        for (size_t kk = NV; kk > 0; --kk) {
            const size_t k = kk - 1;
            for (size_t i = 0; i < k; ++i) {
                out(i) -= N(k, i) * out(k);
            }
            out(k) *= inv_root(k);
        }
        return out;
    }

    /** @brief F⁻ᵀ·@p rhs, by forward substitution on N */
    constexpr ColVec<NV, T> backward(const ColVec<NV, T>& rhs) const {
        ColVec<NV, T> out{};
        for (size_t i = 0; i < NV; ++i) {
            T sum = rhs(i) * inv_root(i);
            for (size_t j = 0; j < i; ++j) {
                sum -= N(i, j) * out(j);
            }
            out(i) = sum;
        }
        return out;
    }
};

/**
 * @brief The solver of an MPC whose every input takes integer values: the minimizer of ½xᵀHx + fᵀx on
 *        NI two-sided rows with its first @p NB variables integer, the moves, and where NV = NB + 1 the
 *        last one free, the slack of the soft rows, by an exact sphere decoder
 *
 * With x̂ the minimizer without the integer condition, the relaxation, λ ≥ 0 the multipliers of its active
 * sides aₛᵀx ≤ βₛ, and e = x − x̂, the cost of any x is
 * @f[
 *   J(x) = J(\hat x) + \tfrac{1}{2} e^\top H e + \sum_s \lambda_s (\beta_s - a_s^\top x) ,
 * @f]
 * where no term is below 0 for an x that meets the rows. H = NᵀDN (ReverseFactor) makes the quadratic the
 * sum of ½dᵥ(eᵥ + Σ_{j<v} Nᵥⱼeⱼ)², and a side is counted at the last variable it reads, so the terms up to
 * variable v need no variable after it. The search fixes the variables in turn, the first move first, and
 * takes at each the integers the rows leave, the one with the least cost first. It turns back where the
 * terms so far reach the cost of the best plan it has, as every plan below costs at least as much. A node
 * is a few products, where one of branch_and_bound() is a QP, and the search goes no deeper than NV, so a
 * few vectors are all the room it takes.
 *
 * The usual decoder searches about the minimizer without the rows. Where that is far outside them, as on a
 * large step, its sums tell the plans inside hardly apart, and it visits most of them. Counted from the
 * relaxation, the sums have what the rows cost.
 *
 * The search runs about z₀, the relaxation rounded, whose offsets a float holds whole.
 *
 * @see "Multistep Finite Control Set Model Predictive Control for Power Electronics" (Geyer and Quevedo,
 *      2014), IEEE Transactions on Power Electronics 29(12)
 * @see "Lattice Basis Reduction: Improved Practical Algorithms and Solving Subset Sum Problems" (Schnorr
 *      and Euchner, 1994), Mathematical Programming 66, on the order the integers are taken in
 */
template<size_t NV, size_t NI, size_t NB, typename T>
class SphereDecoder {
    static_assert(NB == NV || NB + 1 == NV, "The variables are the integer moves, and the slack.");
    using Sides = QPSides<NV, NI, T, Sided::two>;

public:
    /** @brief Factor @p H, and read from @p rows what no tick changes: their norms, and the last variable of each. */
    constexpr void prepare(const Matrix<NV, NV, T>& H, const TwoSidedRows<NV, NI, T>& rows) {
        factor_.factor(H);
        norms_ = QPRows<NI, T>::of(two_sided(rows, Bounds<NI, T>{}));
        for (size_t r = 0; r < NI; ++r) {
            last_[r] = 0;
            for (size_t c = 1; c < NV; ++c) {
                last_[r] = (rows.A(r, c) != T{0} || (c + 1 == NV && rows.lower_last(r) != T{0})) ? c : last_[r];
            }
            inv_upper_(r) = reciprocal_or_zero(rows.A(r, last_[r]));
            inv_lower_(r) = reciprocal_or_zero((last_[r] + 1 < NV) ? -rows.A(r, last_[r]) : rows.lower_last(r));
        }
    }

    /** @brief The tick's solve, inside @p b, in at most @p max_nodes nodes. H and the rows are the ones prepare() took. */
    constexpr ActiveSetResult<NV, NV, T> solve(const Matrix<NV, NV, T>& H, const ColVec<NV, T>& f, const TwoSidedRows<NV, NI, T>& rows, const Bounds<NI, T>& b, size_t max_nodes) const {
        constexpr T big = unbounded_bound<T>();

        const Sides                                    sides = two_sided(rows, b);
        constexpr damp::array<typename Sides::Row, NV> no_hint{};
        ActiveSetResult<NV, NV, T>                     result = gi_active_set(factor_, f, sides, norms_, 10 * (NV + (2 * NI)), no_hint, 0);
        result.iterations = 0;
        if (!result.success) {
            return result;
        }

        Tree tree{.rows = rows};
        T    x_max{1};
        for (size_t v = 0; v < NV; ++v) {
            tree.z0(v) = (v < NB) ? round_scalar(result.x(v)) : T{0};
            tree.e0(v) = tree.z0(v) - result.x(v);
            x_max = damp::max(x_max, damp::abs(result.x(v)) + T{1});
        }
        for (size_t r = 0; r < NI; ++r) {
            T at{0};
            for (size_t c = 0; c < NV; ++c) {
                at += rows.A(r, c) * tree.z0(c);
            }
            tree.upper(r) = (b.upper(r) < big / T{4}) ? b.upper(r) - at : big;
            tree.lower(r) = (b.lower(r) > -big / T{4}) ? b.lower(r) - at : -big;
            tree.roundoff(r) = T{64} * norms_.weight(r) * x_max;
        }
        if constexpr (NI > 0) {
            for (size_t a = 0; a < result.active && a < NV; ++a) {
                const size_t        v = last_[Sides::row(result.rows[a])];
                const ColVec<NV, T> normal = sides.normal(result.rows[a]);
                for (size_t c = 0; c <= v; ++c) {
                    tree.price(v, c) -= result.lambda[a] * normal(c);
                }
            }
        }

        ColVec<NV, T>          best_z{};
        T                      best = big;
        bool                   whole = true; // the search came to its end
        damp::array<Level, NV> level{};
        size_t                 v = 0;
        level[0] = enter(tree, 0, T{0});
        while (true) {
            const auto [taken, z, cost] = level[v].take(factor_.half(v), tree.e0(v));
            if (!taken || !(cost < best)) { // none left here, or each one left costs more
                if (v == 0) {
                    break;
                }
                --v;
                continue;
            }
            if (result.iterations >= max_nodes) {
                whole = false;
                break;
            }
            ++result.iterations;
            tree.z(v) = z;
            tree.e(v) = z + tree.e0(v);
            if (v + 1 < NV) {
                ++v;
                level[v] = enter(tree, v, cost);
            } else {
                best = cost;
                best_z = tree.z;
            }
        }

        result.success = best < big;
        result.active = 0; // the multipliers are the relaxation's
        if (whole) {
            result.status = result.success ? QPStatus::Success : QPStatus::Infeasible;
        } else {
            result.status = QPStatus::MaxIterations;
        }
        if (result.success) {
            result.x = tree.z0 + best_z;
            result.objective = dot(result.x, ColVec<NV, T>((T{0.5} * (H * result.x)) + f));
        } else {
            for (size_t i = 0; i < NB; ++i) {
                result.x(i) = tree.z0(i);
            }
        }
        return result;
    }

private:
    /** @brief A variable's value, where one is left, and the cost's terms up to it. */
    struct Taken {
        bool any{false}; ///< There was one left
        T    z{};        ///< Its offset from z₀
        T    cost{};     ///< The terms up to this variable
    };

    /** @brief One variable on the branch: what the ones before it make of its terms, and the values left to take, as offsets from z₀. */
    struct Level {
        T before{};  ///< The terms of the variables before it, with their part of the sides' of this one
        T shift{};   ///< Σ_{j<v} Nᵥⱼeⱼ
        T slope{};   ///< The sides' terms per unit of it
        T center{};  ///< The value of the least cost, no integer
        T below{};   ///< The next one at or under the center
        T above{};   ///< The next one over it
        T lowest{};  ///< The least the rows leave
        T highest{}; ///< The largest

        /** @brief Takes the one nearest the center, so of the least cost, of those left. */
        constexpr Taken take(T half, T e0) {
            const bool down = below >= lowest && (!(above <= highest) || center - below <= above - center);
            if (!down && !(above <= highest)) {
                return {}; // none left: above may be the largest number of T, whose cost is past it
            }
            const T z = down ? below : above;
            (down ? below : above) += down ? T{-1} : T{1};
            const T e = z + e0;
            return {true, z, (before + (slope * e)) + (half * (e + shift) * (e + shift))};
        }
    };

    /** @brief A solve's data about z₀, and the branch it is on. */
    struct Tree {
        const TwoSidedRows<NV, NI, T>& rows;       ///< The rows
        ColVec<NV, T>                  z0{};       ///< The relaxation rounded, and 0 for the slack
        ColVec<NV, T>                  e0{};       ///< z₀ − x̂
        ColVec<NI, T>                  lower{};    ///< The rows' lower bounds on z
        ColVec<NI, T>                  upper{};    ///< Their upper ones
        ColVec<NI, T>                  roundoff{}; ///< What a row may be past its bound by roundoff
        Matrix<NV, NV, T>              price{};    ///< −Σλₛaₛ over the active sides whose last variable is the row's
        ColVec<NV, T>                  z{};        ///< x − z₀ on the branch
        ColVec<NV, T>                  e{};        ///< x − x̂ on it
    };

    /** @brief Variable @p v under the branch of @p tree, whose terms so far are @p cost: its terms, and the values that the rows it is the last variable of leave. */
    constexpr Level enter(const Tree& tree, size_t v, T cost) const {
        constexpr T big = unbounded_bound<T>();

        Level out{.before = cost, .slope = tree.price(v, v), .lowest = -big, .highest = big};
        for (size_t j = 0; j < v; ++j) {
            out.shift += factor_.N(v, j) * tree.e(j);
            out.before += tree.price(v, j) * tree.e(j);
        }
        out.center = -(out.shift + (out.slope * factor_.inv_root(v) * factor_.inv_root(v))) - tree.e0(v);

        // a·z ≤ room, on the side whose coefficient on v is a = 1/inv
        const auto keep = [&](T inv, T room, T roundoff) {
            if (inv == T{0}) {
                if (room < -roundoff) { // the hard side of a soft row, which the moves are past
                    out.lowest = big;
                    out.highest = -big;
                }
                return;
            }
            const T end = room * inv;
            const T give = (v < NB) ? damp::min(roundoff * damp::abs(inv), T{0.25}) : T{0};
            if (inv > T{0}) {
                out.highest = damp::min(out.highest, end + give);
            } else {
                out.lowest = damp::max(out.lowest, end - give);
            }
        };
        for (size_t r = 0; r < NI; ++r) {
            if (last_[r] != v) {
                continue;
            }
            T at{0};
            for (size_t j = 0; j < v; ++j) {
                at += tree.rows.A(r, j) * tree.z(j);
            }
            if (tree.upper(r) < big) {
                keep(inv_upper_(r), tree.upper(r) - at, tree.roundoff(r));
            }
            if (tree.lower(r) > -big) {
                keep(inv_lower_(r), at - tree.lower(r), tree.roundoff(r));
            }
        }

        if (v < NB) {
            const T under = floor_scalar(out.center);
            out.below = damp::min(under, floor_scalar(out.highest));
            out.above = damp::max(under + T{1}, -floor_scalar(-out.lowest));
        } else if (out.lowest <= out.highest) { // the slack: its one value
            out.below = damp::clamp(out.center, out.lowest, out.highest);
            out.lowest = out.below;
            out.above = big;
            out.highest = -big;
        } else {
            out.above = big;
        }
        return out;
    }

    /** @brief 1/@p a, and 0 for 0. */
    [[nodiscard]] static constexpr T reciprocal_or_zero(T a) { return (a == T{0}) ? T{0} : T{1} / a; }

    ReverseFactor<NV, T>    factor_{};    // H
    QPRows<NI, T>           norms_{};     // the rows', for the relaxation
    damp::array<size_t, NI> last_{};      // the last variable each row reads
    ColVec<NI, T>           inv_upper_{}; // 1 over its coefficient on that one, on its upper side, 0 for none
    ColVec<NI, T>           inv_lower_{}; // and on its lower side
};

} // namespace detail

} // namespace damp
