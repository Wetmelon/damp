// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file lq_demand.hpp
 * @brief The StateLimits of an LQ law, a part detail::StateFeedbackCore composes
 *        (state_feedback_core.hpp): detail::LqDemand, the clamp of the reference of one state, which
 *        the gain's outer terms ask for, per input, and the limit as a law holds it
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_parts.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/**
 * @brief A design's limit on a state @p D (DemandTerms) as constants of the type: what a Law<kRes, T> holds, in no
 *        storage. @p Box is the box the tick clamps into: D's own, or about an operating point D's
 *        less x_op on its state (detail::demand_box_about). @p G is what it takes of the design's K
 *        (DemandGains).
 */
template<const auto& D, const auto& Box, const auto& G>
struct ConstDemand {
    static constexpr bool   constant = true; ///< A constant of the type: set_limits takes only it
    static constexpr size_t state = D.state; ///< The state asked for (none: off)

    /** @brief Whether term @p j asks. */
    [[nodiscard]] static constexpr bool outer(size_t j) {
        return D.outer(j);
    }

    static constexpr auto lim = Box; ///< The range of the state's reference, as the tick clamps into it: a deviation from the operating point about one
    static constexpr auto gains = G; ///< What the limit takes of K, per input: k_s and 1/k_s, 0 where off or where an input does not act

    /** @brief The limit as a runtime that holds its matrices holds it, absolute: what limits() reports. */
    [[nodiscard]] static constexpr auto terms() {
        return D;
    }
};

/** @brief The column of K, on a law of @p NX plant states and @p NXL before the integrators, that a limit's term @p j reads: the plant's states, then the integrators after the delay states. */
template<size_t NX, size_t NXL>
[[nodiscard]] constexpr size_t demand_column(size_t j) {
    return (j < NX) ? j : (NXL + (j - NX));
}

/**
 * @brief The StateLimits of an LQ law: the reference of one state, x*_s and what the outer terms of
 *        the gain ask, clamped per input, and the limit as the law holds it
 *
 * Per input, with k_s its gain on the limit's state s: the outer terms make o = K_outer·z, and ask
 * d = −o/k_s of s beside its own reference x*_s. The command moves by k_s·(clamp(r) − r), r = x*_s + d,
 * 0 where r is inside the box. A design's own limit is structure on its Law: K splits by its mask
 * into the outer terms' columns and the others, the two products are the row's terms once, and k_s
 * and 1/k_s are constants of the type, an input that does not act on s no code at all (the
 * specialization on ConstDemand). A limit held as a member (::Tunable with one, ::Dense: this form)
 * takes its outer terms at run time, and k_s and 1/k_s from where K or the limit was set (refresh,
 * detail::DemandGains), 0 for an input that does not act. No division and no read of K at an index
 * the compiler does not know.
 *
 * x*_s is added only where the tick can move it (z's moves<C>, by its type): by its x_ref, or by a
 * target's steady state. Elsewhere it is the operating point's, which the box is about, and r is d.
 *
 * About a folded target (TargetFold) the command at the reference has the target's gain on
 * [d; y_ref] in it, and the target's outer share is k_s times what of it reaches r: what the outer
 * terms ask, and the entries of x_t on s that z does not hold (no entries where nothing does). A law
 * that holds its matrices forms its target, and has none.
 *
 * About an operating point the limit's ends are values of x_s, and a limit held as a member
 * clamps into its box less x_op on that state, which the law forms where the limit or the point
 * is set (place, detail::demand_box_about); a `constexpr` design's box is the type's.
 *
 * StateFeedbackCore ticks it: its command forms each input's command and what it asked before
 * the clamp here (command). What it needs of the law comes as arguments: the gain's store, z, the
 * deviation K multiplies read in place, and on a folded target its outer share.
 *
 * @tparam S     The law's shape (LqShape): the limit's terms are the plant's states, then the
 *               integrators, K's columns the law's model (the plant, then its input delay states)
 *               and the integrators, and about an operating point (S.nyp > 0) the box is placed
 * @tparam T     Scalar
 * @tparam Limit The limit as the store holds it: DemandTerms, a member (this form), or ConstDemand, constants of the type
 */
template<LqShape S, typename T, typename Limit>
struct LqDemand {
    static constexpr size_t NX = S.nx;           ///< Plant states
    static constexpr size_t NXL = S.nxl();       ///< The law's model: the columns of K before the integrators'
    static constexpr size_t NI = S.ni;           ///< Integrators (0: none)
    static constexpr size_t NU = S.nu;           ///< Inputs
    static constexpr size_t NK = S.nk();         ///< K's columns: the law's model, then the integrators
    static constexpr bool   kNone = false;       ///< One may be set
    static constexpr bool   kPlaced = S.nyp > 0; ///< The box it clamps into is the limit's less the operating point's x, formed where the limit or the point moves (place)

    using Terms = DemandTerms<NX + NI, T>;                        ///< The limit as the law's StateFeedbackLimits holds it
    using Box = maybe<kPlaced, Bounds<1, T>, LqSlot::demand_box>; ///< The box less x_op, where the law is about a point

    static_assert(damp::is_same_v<Limit, Terms>, "A limit on a state held as a member is a DemandTerms on the plant's states and the integrators.");

private:
    /** @brief The columns of a limit's terms, which its outer terms are among: every column but the delay states'. */
    static constexpr damp::array<bool, NK> kTermColumns = [] {
        damp::array<bool, NK> c{};
        for (size_t j = 0; j < NX + NI; ++j) {
            c[demand_column<NX, NXL>(j)] = true;
        }
        return c;
    }();

    /** @brief The entries of z (@p Z, read in place) at the limit's outer terms, 0 at its other terms: a choice made at run time. */
    template<typename Z>
    struct OuterTerms {
        const Z*     z{};      ///< z
        const Limit* demand{}; ///< The limit, whose outer terms are the ones read

        /** @brief z's entry @p C where it is an outer term, else 0. */
        template<size_t C>
        [[nodiscard]] constexpr T at() const {
            static_assert(C < NX || C >= NXL, "A delay state is none of a limit's outer terms.");
            constexpr size_t j = (C < NX) ? C : (NX + (C - NXL));
            return demand->outer(j) ? static_cast<T>(detail::column_entry<C>(*z)) : T{0};
        }
    };

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Limit              terms_{}; ///< The limit, absolute about an operating point (default off)
    [[no_unique_address]] DemandGains<NU, T> gains_{}; ///< What it takes of K: k_s and 1/k_s per input (refresh)
    [[no_unique_address]] Box                box_{};   ///< Its box less x_op on its state, the deviation the tick clamps into (place; none without a point, where it is the limit's own box)

public:
    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Input @p I's command: u_a − K·z, z read through @p z, into @p asked, and into @p u with
     *        the reference of the limit's state clamped
     *
     * @param asked        The command before the clamp, by input: its entry @p I is written
     * @param u            The command with that reference clamped: its entry @p I is written
     * @param u_a          Input @p I's command at the reference, absolute
     * @param K            The law's gain store
     * @param z            [x − x*; ξ], what K multiplies, read in place at K's columns
     * @param target_outer None here: a law that holds its matrices folds no target
     */
    template<size_t I, typename KS, typename Z, size_t NO>
    constexpr void command(ColVec<NU, T>& asked, ColVec<NU, T>& u, T u_a, const KS& K, const Z& z, const ColVec<NO, T>& target_outer) const {
        static_cast<void>(target_outer);
        // K·z once, for both branches: with a copy in each, g++ -Os makes it a call and keeps z's pieces in memory for it (#506)
        asked(I) = u_a - detail::store_row_times<I, detail::every_column<NK>>(K, z);
        if (terms_.state >= NX) { // no limit set: a branch on the law's configuration, never on its data
            u(I) = asked(I);
            return;
        }
        T r = -detail::store_row_times<I, kTermColumns>(K, OuterTerms<Z>{&z, &terms_}) * gains_.inv_k_s(I);
        if constexpr (Z::template moves<0>) { // an x_ref or a target, on every state
            r += z.reference_about_point(terms_.state);
        }
        u(I) = asked(I) + (gains_.k_s(I) * (box().saturate(r) - r));
    }

    // ---- the limit ----------------------------------------------------------------------

    /** @brief The limit as limits() reports it, absolute. */
    [[nodiscard]] constexpr Terms terms() const { return terms_; }

    /** @brief Take a design's limit @p d (any scalar); refresh and place follow, with K and the point. */
    template<typename U>
    constexpr void take(const DemandTerms<NX + NI, U>& d) {
        terms_ = damp::as<T>(d);
    }

    /** @brief Hold the limit @p d from now on, as set_limits takes it: always true here; refresh and place follow. */
    [[nodiscard]] constexpr bool set(const Terms& d) {
        terms_ = Limit(d);
        return true;
    }

    /** @brief What the limit takes of the gain store @p K, formed again where K or the limit moved (detail::demand_gains). */
    template<typename KS>
    constexpr void refresh(const KS& K) {
        gains_ = detail::demand_gains<NXL>(detail::dense_of(K), terms_);
    }

    /** @brief The box the tick clamps into about an operating point whose x is @p x_op: the limit's ends, absolute values of x_s, less x_op on that state (detail::demand_box_about). */
    constexpr void place(const ColVec<NX, T>& x_op)
        requires kPlaced
    {
        box_ = detail::demand_box_about(terms_, x_op);
    }

private:
    // ---- private helpers ----------------------------------------------------------------

    /** @brief The box the tick clamps the reference into: the limit's own, or about an operating point the one less x_op (place). */
    [[nodiscard]] constexpr const Bounds<1, T>& box() const {
        if constexpr (kPlaced) {
            return box_;
        } else {
            return terms_.lim;
        }
    }
};

/**
 * @brief LqDemand of a design's own limit, constants of the type (ConstDemand): a `constexpr`
 *        design's Law, and its ::Tunable where the design gives none
 *
 * K splits by the limit's mask into the outer terms' columns and the others, each a masked
 * product, and k_s, 1/k_s, and the box (about the operating point where the design is) are the
 * type's: an input that does not act on the limit's state, or a limit that is off, is no code.
 * It holds nothing.
 */
template<LqShape S, typename T, const auto& D, const auto& B, const auto& G>
struct LqDemand<S, T, ConstDemand<D, B, G>> {
    static constexpr size_t NX = S.nx;     ///< Plant states
    static constexpr size_t NXL = S.nxl(); ///< The law's model: the columns of K before the integrators'
    static constexpr size_t NI = S.ni;     ///< Integrators (0: none)
    static constexpr size_t NU = S.nu;     ///< Inputs
    using Limit = ConstDemand<D, B, G>;    ///< The limit, constants of the type

    static constexpr size_t NK = S.nk();                ///< K's columns: the law's model, then the integrators
    static constexpr bool   kNone = Limit::state >= NX; ///< Its design gives no limit, and set_limits takes none
    static constexpr bool   kPlaced = false;            ///< Its box about the operating point is the type's

    using Terms = DemandTerms<NX + NI, T>; ///< The limit as the law's StateFeedbackLimits holds it

private:
    /** @brief The columns of the limit's outer terms (none where it is off). */
    static constexpr damp::array<bool, NK> kOuterColumns = [] {
        damp::array<bool, NK> c{};
        for (size_t j = 0; j < NX + NI && Limit::state < NX; ++j) {
            c[demand_column<NX, NXL>(j)] = Limit::outer(j);
        }
        return c;
    }();

    /** @brief The columns kOuterColumns does not take. */
    static constexpr damp::array<bool, NK> kInnerColumns = [] {
        damp::array<bool, NK> c{};
        for (size_t j = 0; j < NK; ++j) {
            c[j] = !kOuterColumns[j];
        }
        return c;
    }();

public:
    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Input @p I's command: u_a − K·z, z read through @p z, into @p asked, and into @p u with
     *        the reference of the limit's state clamped
     *
     * @param asked        The command before the clamp, by input: its entry @p I is written
     * @param u            The command with that reference clamped: its entry @p I is written
     * @param u_a          Input @p I's command at the reference, absolute, a folded target's command in it
     * @param K            The law's gain store
     * @param z            [x − x*; ξ], what K multiplies, read in place at K's columns
     * @param target_outer k_s times what a folded target adds to the reference beside x*_s, per input (no entries where nothing)
     */
    template<size_t I, typename KS, typename Z, size_t NO>
    static constexpr void command(ColVec<NU, T>& asked, ColVec<NU, T>& u, T u_a, const KS& K, const Z& z, const ColVec<NO, T>& target_outer) {
        static_cast<void>(target_outer);
        if constexpr (Limit::gains.inv_k_s(I) == T{0}) {
            asked(I) = u_a - detail::store_row_times<I, detail::every_column<NK>>(K, z); // no limit, or this input does not act on its state
            u(I) = asked(I);
        } else {
            const T outer = detail::store_row_times<I, kOuterColumns>(K, z);
            asked(I) = u_a - (detail::store_row_times<I, kInnerColumns>(K, z) + outer);
            T asks = -outer;
            if constexpr (NO > 0) {
                asks += target_outer(I); // −K_outer·(z − x_t) + k_s·x_t(s)
            }
            T r = asks * Limit::gains.inv_k_s(I);
            if constexpr (Z::template moves<Limit::state>) {
                r += z.template reference_about_point<Limit::state>();
            }
            u(I) = asked(I) + (Limit::gains.k_s(I) * (Limit::lim.saturate(r) - r));
        }
    }

    // ---- the limit ----------------------------------------------------------------------

    /** @brief The limit as limits() reports it, absolute. */
    [[nodiscard]] static constexpr Terms terms() { return Limit::terms(); }

    /** @brief Nothing to take: the design's limit is the type's. */
    template<typename U>
    static constexpr void take(const DemandTerms<NX + NI, U>& /*d*/) {}

    /** @brief Whether set_limits' @p d is the type's own limit: no other has code. */
    [[nodiscard]] static constexpr bool set(const Terms& d) { return d.same(terms()); }

    /** @brief Nothing to form: what the limit takes of K is the type's. */
    template<typename KS>
    static constexpr void refresh(const KS& /*K*/) {}
};

} // namespace detail
} // namespace damp
