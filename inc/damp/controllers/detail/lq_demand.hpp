// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file lq_demand.hpp
 * @brief The demand limit of an LQ law, a part detail::StateFeedbackCore composes
 *        (state_feedback_core.hpp): detail::LqDemand, the clamp of what the gain's outer terms ask
 *        of one state, per input, and the limit as a law holds it
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_parts.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/**
 * @brief A design's demand limit @p D as constants of the type: what a Law<kRes, T> holds, in no
 *        storage. @p Box is the box the tick clamps into: D's own, or about an operating point D's
 *        less x_op on its state (detail::demand_box_about). @p G is what it takes of the design's K
 *        (DemandGains).
 */
template<const auto& D, const auto& Box, const auto& G>
struct ConstDemand {
    static constexpr bool   constant = true; ///< A constant of the type: set_limits takes only it
    static constexpr size_t state = D.state; ///< The state asked for (none: off)
    static constexpr size_t count = D.count; ///< Its caps: 1 for a DemandLimit, innermost first for DemandLimits

    /** @brief Whether term @p j asks (one cap). */
    [[nodiscard]] static constexpr bool outer(size_t j)
        requires(count == 1)
    {
        return D.outer(j);
    }

    /** @brief Whether term @p j is cap @p c's own. */
    [[nodiscard]] static constexpr bool own(size_t c, size_t j) {
        return D.own(c, j);
    }

    /** @brief The cap whose sum cap @p c's clamped share counts in, count for none. */
    [[nodiscard]] static constexpr size_t parent(size_t c) {
        return D.parent(c);
    }

    static constexpr auto lim = Box; ///< The most each cap's terms may ask, as the tick clamps into it: a deviation from the operating point about one
    static constexpr auto gains = G; ///< What the limit takes of K, per input: k_s and 1/k_s, 0 where off or where an input does not act

    /** @brief The limit as a runtime that holds its matrices holds it, absolute: what limits() reports. */
    [[nodiscard]] static constexpr auto terms() {
        return D;
    }
};

/** @brief The column of K, on a law of @p NX plant states and @p NXL before the integrators, that a demand limit's term @p j reads: the plant's states, then the integrators after the delay states. */
template<size_t NX, size_t NXL>
[[nodiscard]] constexpr size_t demand_column(size_t j) {
    return (j < NX) ? j : (NXL + (j - NX));
}

/**
 * @brief What nested caps move one input's demand on s by: each cap's sum, @p demand its own
 *        terms' share and then the clamped sums of the caps inside it, clamped into its box in
 *        @p box, innermost first, less the same sums unclamped, over the outermost caps
 *
 * A cap's parent (@p caps, DemandTerms or ConstDemand) is after it, so its sum is whole when
 * the loop reaches it. Slot NC gathers the outermost caps. Where no cap binds, each clamp hands
 * its sum through and the two gathers are the same sums in the same order: the excess is 0
 * exactly, as k_s·(clamp(d) − d) is for one cap.
 */
template<size_t NC, typename T, typename Caps>
[[nodiscard]] constexpr T nested_excess(const ColVec<NC, T>& demand, const Bounds<NC, T>& box, const Caps& caps) {
    damp::array<T, NC + 1> clamped{};
    damp::array<T, NC + 1> whole{};
    for (size_t c = 0; c < NC; ++c) {
        clamped[c] = demand(c);
        whole[c] = demand(c);
    }
    for (size_t c = 0; c < NC; ++c) {
        const size_t p = caps.parent(c);
        clamped[p] += damp::clamp(clamped[c], box.lower(c), box.upper(c));
        whole[p] += whole[c];
    }
    return clamped[NC] - whole[NC];
}

/**
 * @brief The demand limit of an LQ law (DemandLimit, DemandLimits): what the outer terms of the
 *        gain ask of one state, clamped per input, and the limit as the law holds it
 *
 * Per input, with k_s its gain on the state s the limit asks of: the outer terms make
 * o = K_outer·z, and ask d = −o/k_s of s; the command moves by k_s·(clamp(d) − d), 0 where d is
 * inside the box, so that the outer terms ask clamp(d) (k_s·clamp(d) for −o). A design's own
 * limit is structure on its Law: K splits by its mask into the outer terms' columns and the
 * others, the two products are the row's terms once, and k_s and 1/k_s are constants of the type,
 * an input that does not act on s no code at all (the specialization on ConstDemand). A limit held
 * as a member (::Tunable with one, ::Dense: this form) takes its outer terms at run time, and k_s
 * and 1/k_s from where K or the limit was set (refresh, detail::DemandGains), 0 for an input that
 * does not act. No division and no read of K at an index the compiler does not know.
 *
 * About a folded target (TargetFold) the command at the reference has the target's gain on
 * [d; y_ref] in it, and the target's outer share is what of it the outer terms ask (no entries
 * where they ask none): a law that holds its matrices forms its target, and has none.
 *
 * Nested caps (DemandLimits, NC > 1) ask per cap: each cap's own terms make its share of d,
 * the clamped sums of the caps inside it add to it, and the command moves by k_s times what
 * the outermost clamps took off (nested_excess). On a `constexpr` design's Law each cap's own
 * columns are a masked product and the target's outer share holds a share per cap, rows c·NU + i.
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
    static constexpr size_t NC = Limit::count;   ///< Its caps: 1 for a DemandLimit or none, more for nested DemandLimits
    static constexpr size_t NK = S.nk();         ///< K's columns: the law's model, then the integrators
    static constexpr bool   kPlaced = S.nyp > 0; ///< The box it clamps into is the limit's less the operating point's x, formed where the limit or the point moves (place)

    using Terms = DemandTerms<NX + NI, T, NC>;                     ///< The limit as limits() reports it and set_limits() takes it
    using Box = maybe<kPlaced, Bounds<NC, T>, LqSlot::demand_box>; ///< The box less x_op, where the law is about a point

    static_assert(damp::is_same_v<Limit, Terms>, "A demand limit held as a member is a DemandTerms on the plant's states and the integrators.");

private:
    /** @brief The columns of a demand limit's terms, which its outer terms are among: every column but the delay states'. */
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
            static_assert(C < NX || C >= NXL, "A delay state is none of a demand limit's terms.");
            constexpr size_t j = (C < NX) ? C : (NX + (C - NXL));
            return demand->outer(j) ? static_cast<T>(detail::column_entry<C>(*z)) : T{0};
        }
    };

    /** @brief The entries of z (@p Z, read in place) at cap @p cap's own terms of the limit, 0 at its other terms: a choice made at run time. */
    template<typename Z>
    struct OwnTerms {
        const Z*     z{};      ///< z
        const Limit* demand{}; ///< The limit, whose cap's own terms are the ones read
        size_t       cap{};    ///< The cap, innermost first

        /** @brief z's entry @p C where it is the cap's own term, else 0. */
        template<size_t C>
        [[nodiscard]] constexpr T at() const {
            static_assert(C < NX || C >= NXL, "A delay state is none of a demand limit's terms.");
            constexpr size_t j = (C < NX) ? C : (NX + (C - NXL));
            return demand->own(cap, j) ? static_cast<T>(detail::column_entry<C>(*z)) : T{0};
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
     *        what the outer terms ask of the limit's state clamped
     *
     * @param asked        The command before the clamp, by input: its entry @p I is written
     * @param u            The command with the outer terms' demand clamped: its entry @p I is written
     * @param u_a          Input @p I's command at the reference, absolute
     * @param K            The law's gain store
     * @param z            [x − x*; ξ], what K multiplies, read in place at K's columns
     * @param target_outer None here: a law that holds its matrices folds no target
     */
    template<size_t I, typename KS, typename Z, size_t NO>
    constexpr void command(ColVec<NU, T>& asked, ColVec<NU, T>& u, T u_a, const KS& K, const Z& z, const ColVec<NO, T>& target_outer) const {
        static_cast<void>(target_outer);
        if (terms_.state >= NX) { // no limit set: a branch on the law's configuration, never on its data
            asked(I) = u_a - detail::store_row_times<I, detail::every_column<NK>>(K, z);
            u(I) = asked(I);
            return;
        }
        if constexpr (NC > 1) {
            asked(I) = u_a - detail::store_row_times<I, detail::every_column<NK>>(K, z);
            ColVec<NC, T> demand{};
            for (size_t c = 0; c < NC; ++c) {
                demand(c) = -detail::store_row_times<I, kTermColumns>(K, OwnTerms<Z>{&z, &terms_, c}) * gains_.inv_k_s(I);
            }
            u(I) = asked(I) + (gains_.k_s(I) * nested_excess(demand, box(), terms_));
        } else {
            const T outer = detail::store_row_times<I, kTermColumns>(K, OuterTerms<Z>{&z, &terms_});
            asked(I) = u_a - detail::store_row_times<I, detail::every_column<NK>>(K, z);
            const T demand = -outer * gains_.inv_k_s(I);
            u(I) = asked(I) + (gains_.k_s(I) * (box().saturate(demand) - demand));
        }
    }

    // ---- the limit ----------------------------------------------------------------------

    /** @brief The limit as limits() reports it, absolute. */
    [[nodiscard]] constexpr Terms terms() const { return terms_; }

    /** @brief Take a design's limit @p d (any scalar); refresh and place follow, with K and the point. */
    template<typename U>
    constexpr void take(const DemandTerms<NX + NI, U, NC>& d) {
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

    /** @brief The box the tick clamps a demand into: the limit's own, or about an operating point the one less x_op (place). */
    [[nodiscard]] constexpr const Bounds<NC, T>& box() const {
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

    static constexpr size_t NC = Limit::count; ///< Its caps: 1 for a DemandLimit or none, more for nested DemandLimits
    static constexpr size_t NK = S.nk();       ///< K's columns: the law's model, then the integrators
    static constexpr bool   kPlaced = false;   ///< Its box about the operating point is the type's

    using Terms = DemandTerms<NX + NI, T, NC>; ///< The limit as limits() reports it and set_limits() takes it

private:
    /** @brief The columns of the limit's outer terms (none where it is off, or with nested caps). */
    static constexpr damp::array<bool, NK> kOuterColumns = [] {
        damp::array<bool, NK> c{};
        if constexpr (NC == 1) {
            for (size_t j = 0; j < NX + NI && Limit::state < NX; ++j) {
                c[demand_column<NX, NXL>(j)] = Limit::own(0, j);
            }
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

    /** @brief The columns of nested cap @p Cap's own terms, innermost first. */
    template<size_t Cap>
    static constexpr damp::array<bool, NK> kOwnColumns = [] {
        damp::array<bool, NK> c{};
        for (size_t j = 0; j < NX + NI && Limit::state < NX; ++j) {
            c[demand_column<NX, NXL>(j)] = Limit::own(Cap, j);
        }
        return c;
    }();

    /** @brief The columns no cap takes as its own. */
    static constexpr damp::array<bool, NK> kFreeColumns = [] {
        damp::array<bool, NK> c{};
        for (size_t j = 0; j < NK; ++j) {
            c[j] = true;
        }
        for (size_t k = 0; k < NC; ++k) {
            for (size_t j = 0; j < NX + NI && Limit::state < NX; ++j) {
                c[demand_column<NX, NXL>(j)] = c[demand_column<NX, NXL>(j)] && !Limit::own(k, j);
            }
        }
        return c;
    }();

public:
    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Input @p I's command: u_a − K·z, z read through @p z, into @p asked, and into @p u with
     *        what the outer terms ask of the limit's state clamped
     *
     * @param asked        The command before the clamp, by input: its entry @p I is written
     * @param u            The command with the outer terms' demand clamped: its entry @p I is written
     * @param u_a          Input @p I's command at the reference, absolute, a folded target's command in it
     * @param K            The law's gain store
     * @param z            [x − x*; ξ], what K multiplies, read in place at K's columns
     * @param target_outer What of a folded target's command the outer terms ask, rows c·NU + i per cap (no entries where they ask none)
     */
    template<size_t I, typename KS, typename Z, size_t NO>
    static constexpr void command(ColVec<NU, T>& asked, ColVec<NU, T>& u, T u_a, const KS& K, const Z& z, const ColVec<NO, T>& target_outer) {
        static_cast<void>(target_outer);
        if constexpr (Limit::gains.inv_k_s(I) == T{0}) {
            asked(I) = u_a - detail::store_row_times<I, detail::every_column<NK>>(K, z); // no limit, or this input does not act on its state
            u(I) = asked(I);
        } else if constexpr (NC > 1) {
            ColVec<NC, T> own{};
            own_rows<I>(own, K, z, damp::make_index_sequence<NC>{});
            T capped = own(0);
            for (size_t c = 1; c < NC; ++c) {
                capped += own(c);
            }
            asked(I) = u_a - (detail::store_row_times<I, kFreeColumns>(K, z) + capped);
            ColVec<NC, T> demand{};
            for (size_t c = 0; c < NC; ++c) {
                T asks = -own(c);
                if constexpr (NO > 0) {
                    asks += target_outer((c * NU) + I); // −K_own·(z − x_t)
                }
                demand(c) = asks * Limit::gains.inv_k_s(I);
            }
            u(I) = asked(I) + (Limit::gains.k_s(I) * nested_excess(demand, Limit::lim, Limit{}));
        } else {
            const T outer = detail::store_row_times<I, kOuterColumns>(K, z);
            asked(I) = u_a - (detail::store_row_times<I, kInnerColumns>(K, z) + outer);
            T asks = -outer;
            if constexpr (NO > 0) {
                asks += target_outer(I); // −K_outer·(z − x_t)
            }
            const T demand = asks * Limit::gains.inv_k_s(I);
            u(I) = asked(I) + (Limit::gains.k_s(I) * (Limit::lim.saturate(demand) - demand));
        }
    }

    // ---- the limit ----------------------------------------------------------------------

    /** @brief The limit as limits() reports it, absolute. */
    [[nodiscard]] static constexpr Terms terms() { return Limit::terms(); }

    /** @brief Nothing to take: the design's limit is the type's. */
    template<typename U>
    static constexpr void take(const DemandTerms<NX + NI, U, NC>& /*d*/) {}

    /** @brief Whether set_limits' @p d is the type's own limit: no other has code. */
    [[nodiscard]] static constexpr bool set(const Terms& d) { return d.same(terms()); }

    /** @brief Nothing to form: what the limit takes of K is the type's. */
    template<typename KS>
    static constexpr void refresh(const KS& /*K*/) {}

private:
    // ---- private helpers ----------------------------------------------------------------

    /** @brief Row @p I of @p K over each cap's own columns times @p z, into @p own, each at the columns of the type. */
    template<size_t I, typename KS, typename Z, size_t... Cap>
    static constexpr void own_rows(ColVec<NC, T>& own, const KS& K, const Z& z, damp::index_sequence<Cap...> /*caps*/) {
        ((own(Cap) = detail::store_row_times<I, kOwnColumns<Cap>>(K, z)), ...);
    }
};

} // namespace detail
} // namespace damp
