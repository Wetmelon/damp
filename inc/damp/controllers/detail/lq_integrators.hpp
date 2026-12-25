// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file lq_integrators.hpp
 * @brief The integral action of an LQ law, a part detail::StateFeedbackCore composes
 *        (state_feedback_core.hpp): detail::LqIntegrators, the integrators, what they integrate,
 *        and the anti-windup that holds them against a clamp
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/lq_parts.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/**
 * @brief The integral action of an LQ law: the integrators, what they integrate, the maps the
 *        anti-windup moves them through, and the tick that integrates them
 *
 * It holds the integrators, the integrated outputs Ci (on the measurement) and their feedthrough
 * Ci·D, the per-sample step, the error and the unclamped command held for the next predict, with
 * an estimator the measurement held from the last update (NYH = NY; 0: none), the maps the
 * anti-windup moves them through, the tracking time and its share, and whether they are paired
 * with inputs. Each is the store's (@p Store): a matrix dense, or on a `constexpr` design's
 * structure as members or as constants of the type; a scalar a member (HeldValue) or a constant
 * of the type (TypeConstant).
 *
 * StateFeedbackCore ticks it: predict integrates (integrate) and moves the command asked with ξ
 * (move_asked), and track preloads ξ (preload). What it needs of the law comes as arguments: the
 * gain's store, whose integrator columns are ∂u/∂ξ = −K, the input applied, and the range of the
 * integrators' share of the command, ∂u/∂ξ·ξ (StateFeedbackLimits::integral), which it holds where the
 * store bounds the integrators (hold_share).
 * It installs a design's integral action itself (admits, take), and re-forms its maps from a gain
 * set_gains(K) takes (take_gain).
 *
 * @tparam S     The law's shape (LqShape): its integrators (a law has the part where S.ni > 0),
 *               its model (the columns of K before the integrators'), its inputs, and its outputs
 * @tparam Est   The law's estimator: with a filter the integrators read the measurement y, which
 *               the part holds from the last update; on a measured state they read the law's state
 * @tparam T     Scalar
 * @tparam Store Where the matrices and scalars live: HeldGains, or a `constexpr` design's LqStore
 */
template<LqShape S, typename Est, typename T, typename Store>
struct LqIntegrators {
    // the sizes
    static constexpr size_t NI = S.ni;                                       ///< Integrators
    static constexpr size_t NXL = S.nxl();                                   ///< The law's model: the columns of K before the integrators'
    static constexpr size_t NU = S.nu;                                       ///< Inputs
    static constexpr size_t NYH = estimator_traits<Est>::present ? S.ny : 0; ///< The measurement held from the last update: NY with a filter (0: none)
    static constexpr size_t NCi = (NYH > 0) ? S.ny : NXL;                    ///< Ci's columns, what the integrators read: the measurement y with a filter, else the law's state
    static constexpr size_t NK = S.nk();                                     ///< K's columns: the law's model, then the integrators

    // the stores
    using KStore = Store::template K<NU, NK, T>;           ///< The gain's store: dense, its nonzeros as members, or constants of the type
    using CiStore = Store::template Ci<NI, NCi, T>;        ///< The integrated outputs' store
    using CiuStore = Store::template Ci_u<NI, NU, T>;      ///< Their feedthrough's store
    using UnwindStore = Store::template Unwind<NI, NU, T>; ///< The back-calculation map's store
    using UnseenStore = Store::template Unseen<NI, NI, T>; ///< The store of N, the integrators' directions no input sees
    using PairedStore = Store::template Paired<NI, NU, T>; ///< The store of the map of the integrators paired with inputs

    using HeldY = maybe<(NYH > 0), ColVec<NYH, T>, LqSlot::held_y>; ///< The measurement held from the last update, where a filter reads it

    // the scalars' slots
    using Step = Store::template IntegratorStep<T>;         ///< The per-sample gain's slot
    using TrackingTime = Store::template TrackingTime<T>;   ///< The tracking time's slot
    using TrackingShare = Store::template TrackingShare<T>; ///< The back-calculation share's slot
    using Pairing = Store::Pairing;                         ///< The slot of whether they are paired with inputs

private:
    /** @brief The integrators' columns of K, the last NI: the ones ∂u/∂ξ = −K reads (command_move). */
    static constexpr damp::array<bool, NK> kIntegratorColumns = [] {
        damp::array<bool, NK> c{};
        for (size_t j = NXL; j < NK; ++j) {
            c[j] = true;
        }
        return c;
    }();

    /** @brief A move of the integrators, read at K's columns: at integrator i's column, entry i of the move (command_move). */
    struct IntegratorMove {
        const ColVec<NI, T>* dxi{}; ///< The move of ξ

        /** @brief The move's entry at K's column @p C, one of the integrators'. */
        template<size_t C>
        [[nodiscard]] constexpr T at() const {
            static_assert(C >= NXL, "Only the integrators' columns of K read a move of ξ.");
            return (*dxi)(C - NXL);
        }
    };

public:
    // ---- members ------------------------------------------------------------------------

    ColVec<NI, T>                  xi{};   ///< Integral of the tracking error
    [[no_unique_address]] CiStore  Ci{};   ///< Integrated outputs: e = y_ref − Ci·(measurement)
    [[no_unique_address]] CiuStore Ci_u{}; ///< Ci·D: the integrated outputs' feedthrough of the input

    /** @brief Per-sample integrator gain: the design's Ts (xi += Ts·e ≈ ∫e dt), 0 before one; a constant of the type on a `constexpr` design's Law, which holds none. */
    [[no_unique_address]] Step step{};

    /**
     * @brief Error held from control for the next predict, before the input's feedthrough (after a
     *        predict, the feedthrough Ci·D·u of the input it took: a second integrates 0).
     */
    ColVec<NI, T> e{};

    [[no_unique_address]] HeldY y{}; ///< Measurement from the last update (with an estimator)

    /**
     * @brief The law's last command before its limits, and the feedforward a back_calculate reported
     *        added outside it: what the applied input is compared with (moved with ξ by each predict,
     *        to the command asked at the new ξ).
     */
    ColVec<NU, T> asked{};

    /**
     * @brief (∂u/∂ξ)⁺: what back-calculation moves ξ by per unit of a clamp's excess, and conditional
     *        integration per unit of what the inputs keep of the push (dense, or a constant of a
     *        Law<kRes, T>).
     */
    [[no_unique_address]] UnwindStore unwind{};

    /**
     * @brief N = I − (∂u/∂ξ)⁺·∂u/∂ξ, the directions of ξ no input sees, which conditional integration
     *        gives their whole step (on a `constexpr` design's store none where ∂u/∂ξ has full column
     *        rank).
     */
    [[no_unique_address]] UnseenStore unseen{};

    /**
     * @brief With integrators paired with inputs, 1/(∂u/∂ξ)ⱼᵢ at (i, j) for the input j paired with
     *        integrator i: what both anti-windups move ξ by per unit of a clamp's excess in place of
     *        (∂u/∂ξ)⁺ (on a `constexpr` design's store none without a pairing).
     */
    [[no_unique_address]] PairedStore paired{};

private:
    [[no_unique_address]] TrackingTime  tracking_time_{};  ///< [s] The back-calculation tracking time (0, the default: conditional integration; up to Ts: the whole excess each tick)
    [[no_unique_address]] TrackingShare tracking_share_{}; ///< min(Ts/T_t, 1), the share of the excess back-calculation takes per tick, formed where T_t or Ts is set (0 at T_t = 0)
    [[no_unique_address]] Pairing       pairing_{};        ///< The integrators are paired with inputs: the design's, or the last redesign's

public:
    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief The command asked moved with the integrators from @p from to where they are, by
     *        ∂u/∂ξ·Δξ (command_move): the command at the new ξ and the state the last control met
     *
     * Both anti-windups keep the command asked so. A back_calculate before the next control
     * compares the input it reports with it, and so does a second predict (a missed tick): the
     * law's own command at the new ξ is no clamp, and an excess is what the command at the new ξ
     * is past the clamp. Left at the old ξ's, it read a report of the new ξ's command as a clamp
     * of ∂u/∂ξ·Δξ, which held part of a conditional step, and a back-calculation took the old
     * excess back again (#403). Δξ is the move ξ made, its share's range held; with one input and one
     * integrator its command's move is one multiply. step() and track() leave it out
     * (StateFeedbackCore::time_update): their control replaces the command asked. @p K is the
     * law's gain.
     */
    constexpr void move_asked(const KStore& K, const ColVec<NI, T>& from) {
        asked = ColVec<NU, T>(asked + command_move(K, ColVec<NI, T>(xi - from)));
    }

    /**
     * @brief Integrate the held error less the applied input's feedthrough Ci·D·u, the share of the
     *        command held in its range (hold_share), against a clamp (the input and move limits, the demand limit, or
     *        one back_calculate reported): the integrators take the part of their step h·e whose
     *        push on each input that input's excess leaves, never more than the push and never
     *        against it (conditional integration), or with a tracking time T_t > 0
     *        the whole step, less min(Ts/T_t, 1) of the excess through (∂u/∂ξ)⁺ (back-calculation,
     *        design::AntiWindup)
     *
     * The excess is the applied input less the command asked (with any feedforward a
     * back_calculate reported): negative where a clamp cut input j off from above, positive from
     * below. Where no clamp cut, the applied input is the command asked itself, bit for bit: each
     * limit hands its input through where it does not bind (the demand limit adds
     * k_s·(clamp(d) − d), an exact 0, the input and move limits select it), and the two are stored
     * and read back from memory, out of the compiler's reach, so their difference is 0 exactly on
     * every target and under any floating-point flags, not a rounding of two formulas. Neither
     * anti-windup decides on it: both take it in proportion, so an excess that rounds to a few
     * ulps moves the integrators by as little.
     *
     * The held error is left at the feedthrough Ci·D·u of the input just applied, as
     * StateFeedbackCore::point_error() starts it: a second predict before the next control (a
     * missed tick) integrates what a back_calculate in between moved that feedthrough by,
     * −h·Ci·D·Δu, and 0 without one, not −h·Ci·D·u. The same product forms both, so with no
     * report between them the second difference is 0 on the same operands.
     *
     * @param K       The law's gain, whose integrator columns are ∂u/∂ξ = −K
     * @param applied The input applied over the period: back_calculate's, else the last command
     * @param range   The range of ∂u/∂ξ·ξ, per input, which it holds where the store bounds the integrators
     * @param read    False where the law's filter refused the reading the error is of: the integrators
     *                take no error over the period, whatever input was applied, and still give back an excess
     */
    constexpr void integrate(const KStore& K, const ColVec<NU, T>& applied, const Bounds<NU, T>& range, bool read = true) {
        const ColVec<NI, T> fed(Ci_u * applied); // no code where D = 0 on a `constexpr` design's Law: the product is masked
        const ColVec<NI, T> err = read ? ColVec<NI, T>(e - fed) : ColVec<NI, T>{};
        const T             h = step.value();
        if constexpr (TrackingTime::constant) {
            if constexpr (TrackingTime::value() > T{0}) { // the design's choice: the other is no code
                unwind_against_clamp(applied, err, h);
            } else {
                integrate_within_clamp(K, applied, err, h);
            }
        } else if (tracking_time_.value() > T{0}) {
            unwind_against_clamp(applied, err, h);
        } else {
            integrate_within_clamp(K, applied, err, h);
        }
        hold_share(K, range); // held or not: a range narrowed at run time pulls ξ in
        e = fed;              // the period's error taken: a predict before the next control integrates 0, as point_error()'s start
    }

    /**
     * @brief Preload the integrators for a track: ξ moved through (∂u/∂ξ)⁺ so the command before the
     *        clamps is @p from, exactly with at least as many integrators as inputs, the least-squares ξ
     *        with fewer, then their share of the command held in its range @p range (hold_share)
     */
    constexpr void preload(const KStore& K, const ColVec<NU, T>& from, const Bounds<NU, T>& range) {
        xi += ColVec<NI, T>(unwind * ColVec<NU, T>(from - asked));
        hold_share(K, range);
    }

    /**
     * @brief Move ξ so that the integrators' share of the command, w = ∂u/∂ξ·ξ, is in its range
     *        @p range, per input (design::IntegralLimits), where the store bounds the integrators
     *
     * What the share is past the range, c = sat(w) − w, comes off ξ through a map the anti-windup has:
     * @f[ \xi \leftarrow \xi + \left(\tfrac{\partial u}{\partial \xi}\right)^{+} c. @f]
     * - With at least as many integrators as inputs, ∂u/∂ξ·(∂u/∂ξ)⁺ = I: the share lands on the range
     *   on each input past it, and the others' shares stay.
     * - With fewer, the integrators cannot move one input's share alone: the share is the one nearest
     *   sat(w) in least squares that they can make, which can stay past a range.
     * - With integrators paired with inputs, each input's c comes off its own integrator first, over
     *   (∂u/∂ξ)ⱼᵢ, so an integrator whose input's share is inside its range keeps its step. That moves the
     *   other inputs' shares by the gain's cross terms, so (∂u/∂ξ)⁺ then takes what is still past a range:
     *   the pairing's map alone, repeated each tick, leaves the range by those terms, and grows without
     *   bound where they outweigh the pairing's own.
     *
     * c is formed as the clamp of 0 into [lower − w, upper − w], so it is an exact 0 where the range does
     * not bind, also where a multiply-add fuses w's product into the difference: a range that never binds
     * leaves ξ as it is, bit for bit. No division and nothing kept: a new gain, or a new range, holds from
     * the next call on.
     */
    constexpr void hold_share(const KStore& K, const Bounds<NU, T>& range) {
        if constexpr (Store::integral_limited) {
            if constexpr (Pairing::constant) {
                if constexpr (Pairing::value()) {
                    take_past_range(K, paired, range);
                }
            } else if (pairing_.value()) {
                take_past_range(K, paired, range);
            }
            take_past_range(K, unwind, range);
        } else {
            static_cast<void>(K);
            static_cast<void>(range);
        }
    }

    /** @brief The integrators' share of the command, w = ∂u/∂ξ·ξ, per input: what hold_share holds in its range. */
    [[nodiscard]] constexpr ColVec<NU, T> share(const KStore& K) const { return command_move(K, xi); }

    // ---- the design ---------------------------------------------------------------------

    /** @brief [s] The back-calculation tracking time in force: the design's, or the last redesign's. */
    [[nodiscard]] constexpr T tracking_time() const { return tracking_time_.value(); }

    /** @brief Whether the integrators are paired with inputs (design::IntegralAction::paired_inputs): the design's, or the last redesign's. */
    [[nodiscard]] constexpr bool paired_with_inputs() const { return pairing_.value(); }

    /** @brief Take a design's per-sample step @p h and tracking time @p t_t [s], and the share back-calculation takes, formed from them (held stores only). */
    constexpr void take_timing(T h, T t_t)
        requires(!Step::constant)
    {
        step.set(h);
        tracking_time_.set(t_t);
        tracking_share_.set(tracking_share(step.value(), tracking_time_.value()));
    }

    /**
     * @brief Whether a design's integral action @p integral and tracking time @p t_t fit the part:
     *        every matrix finite and on a masked store zero off its mask, its pairing the store's
     *        where that is a constant of the type, its step finite and positive, and @p t_t finite
     *        and ≥ 0, all in the part's scalar
     */
    template<size_t NY, typename U>
    [[nodiscard]] static constexpr bool admits(const design::IntegralDesign<NI, NXL, NU, NY, U>& integral, U t_t) {
        return store_admits<CiStore>(outputs_of(integral)) && store_admits<CiuStore>(damp::as<T>(integral.Ci_u))
            && store_admits<UnwindStore>(damp::as<T>(integral.unwind)) && damp::finite_positive(static_cast<T>(integral.step))
            && store_admits<UnseenStore>(damp::as<T>(integral.unseen)) // on a masked store: within the design's structure
            && store_admits<PairedStore>(damp::as<T>(integral.paired))
            && admits_pairing(holds_any(integral.paired)) // on a `constexpr` design's store its design's pairing, or its lack
            && damp::finite_non_negative(static_cast<T>(t_t));
    }

    /** @brief Take a design's integral action @p integral and tracking time @p t_t, which admits() has checked fit (held stores only). */
    template<size_t NY, typename U>
    constexpr void take(const design::IntegralDesign<NI, NXL, NU, NY, U>& integral, U t_t)
        requires(!Store::constant)
    {
        Ci = CiStore(outputs_of(integral));
        Ci_u = CiuStore(damp::as<T>(integral.Ci_u));
        unwind = UnwindStore(damp::as<T>(integral.unwind));
        unseen = UnseenStore(damp::as<T>(integral.unseen));
        paired = PairedStore(damp::as<T>(integral.paired));
        take_pairing(holds_any(integral.paired));
        take_timing(static_cast<T>(integral.step), static_cast<T>(t_t)); // admits(): finite and ≥ 0
    }

    /**
     * @brief Re-form the maps the anti-windup moves the integrators through from a new gain
     *        @p K_new on [x; ξ]: (∂u/∂ξ)⁺ and N (integrator_maps), and with integrators paired with
     *        inputs their map on the same pairing (paired_map) (held stores only)
     * @return False, nothing changed, when the pseudo-inverse cannot be formed, the pairing's map
     *         cannot be formed on @p K_new, or a map has no place in its store (on a `constexpr`
     *         design's ::Tunable, an N that is not 0: ∂u/∂ξ lost its full column rank)
     */
    [[nodiscard]] constexpr bool take_gain(const Matrix<NU, NK, T>& K_new)
        requires(!Store::constant)
    {
        const auto maps = integrator_maps<NI>(K_new);
        if (!maps || !store_admits<UnwindStore>(maps->unwind) || !store_admits<UnseenStore>(maps->unseen)) {
            return false;
        }
        Matrix<NI, NU, T> on_pairing{};
        if (paired_with_inputs()) { // the same pairing on the new K
            const auto map = paired_map(K_new, pairing_of(dense_of(paired)));
            if (!map || !store_admits<PairedStore>(*map)) {
                return false;
            }
            on_pairing = *map;
        }
        paired = PairedStore(on_pairing);
        unwind = UnwindStore(maps->unwind);
        unseen = UnseenStore(maps->unseen);
        return true;
    }

private:
    // ---- the anti-windup ----------------------------------------------------------------

    /** @brief What the integrators' share of the command is past @p range, taken off ξ through @p map, (∂u/∂ξ)⁺ or the pairing's (hold_share). */
    template<typename Map>
    constexpr void take_past_range(const KStore& K, const Map& map, const Bounds<NU, T>& range) {
        const ColVec<NU, T> w = share(K);
        ColVec<NU, T>       cut{};
        for (size_t j = 0; j < NU; ++j) {
            cut(j) = damp::max(range.lower(j) - w(j), damp::min(range.upper(j) - w(j), T{0}));
        }
        xi += ColVec<NI, T>(map * cut);
    }

    /**
     * @brief Back-calculation: the integrators advance by h·e and take back min(Ts/T_t, 1) of the
     *        excess, the applied input less the command asked, through (∂u/∂ξ)⁺
     *
     * The excess is the last command's, asked at the ξ before this predict; predict() then moves
     * the command asked with ξ (move_asked). A second predict before the next control takes back
     * what the command at the new ξ is still past the clamp:
     * at T_t ≤ Ts with at least as many integrators as inputs, nothing more after the first
     * predict's step, so the command rests on the limit, where the old excess taken again put it
     * as far past the limit's other side.
     */
    constexpr void unwind_against_clamp(const ColVec<NU, T>& applied, const ColVec<NI, T>& err, T h) {
        xi = ColVec<NI, T>((xi + (h * err)) + (tracking_share_.value() * excess_taken(applied)));
    }

    /**
     * @brief Conditional integration: the integrators advance by the part of their step h·e whose
     *        push on each input leaves that input at the clamp it was past, decided per input:
     *        never more and never backward, and an input no clamp cut takes the whole push
     *
     * The step is decided on the command it moves, not held whole or taken whole. The last
     * command, asked at ξ, was past a limit by an excess εⱼ on input j (the applied input less the
     * asked: εⱼ < 0 where a clamp cut it from above). The whole step's push on input j is
     * pⱼ = (∂u/∂ξ·h·e)ⱼ, and the input keeps pⱼ + εⱼ of it, kept between 0 and pⱼ: pⱼ + cⱼ, with the
     * cut cⱼ = clamp(εⱼ, −pⱼ, 0) (between −pⱼ and 0, whichever way pⱼ points). What the inputs keep
     * goes back to ξ through (∂u/∂ξ)⁺, and a direction of ξ no input sees keeps its whole step:
     * @f[ \Delta\xi = \left(\tfrac{\partial u}{\partial \xi}\right)^{+} (p + c) + N\,h\,e,
     *     \qquad N = I - \left(\tfrac{\partial u}{\partial \xi}\right)^{+} \tfrac{\partial u}{\partial \xi}. @f]
     * Per input:
     * - no clamp cut: εⱼ = 0 exactly, so cⱼ = 0, the whole push;
     * - the push leads the command away from the clamp: cⱼ = 0, the whole push;
     * - the push leads into the clamp further than the command was past it: the excess comes off
     *   it, so the next command at this state asks for the limit plus the rest, and sits on it;
     * - an excess larger than the push: the input's push is held whole, pⱼ + cⱼ = 0 exactly, and
     *   what was held before is never given up (a jump of another term through the limit does not
     *   reset it, as back-calculation of a short tracking time would).
     *
     * N, the projector on the directions of ξ no input sees, is formed where (∂u/∂ξ)⁺ is (the
     * design and set_gains, detail::integrator_maps), from the same SVD, and is exactly 0 where
     * ∂u/∂ξ has full column rank. Every design's has: a direction of ξ that moved no input would
     * hold an integrator's mode at 1, which no stabilizing gain leaves, so N has a nonzero only
     * after a set_gains(K) of such a K. With every input held, then, p + c is 0 entry by entry and
     * ξ does not move, exactly. Written as h·e + (∂u/∂ξ)⁺·c, the same in exact arithmetic, a held tick
     * moved ξ by (I − (∂u/∂ξ)⁺·∂u/∂ξ)·h·e rounded: about cond(∂u/∂ξ)·ε·|h·e|, the same every tick
     * while y_ref stays out of reach, a drift of 0.014 over 20000 ticks at cond 1000 in float with both
     * inputs on their limits. The price is on the free tick: its step is (∂u/∂ξ)⁺·∂u/∂ξ·h·e + N·h·e,
     * h·e to rounding (cond(∂u/∂ξ)·ε of it), no longer exactly; at rest, e = 0, it is 0 exactly.
     *
     * With as many integrators as inputs and ∂u/∂ξ of full rank, the push on input j after the cut
     * is pⱼ + cⱼ: an input that is free takes its whole push, whatever the others' clamps, and the
     * integrators move however that needs, an integrator past its own step or against it. A last
     * clamp of each integrator into [0, h·eᵢ] would put back the coupling this rule removes, and
     * there is none. (∂u/∂ξ)⁺ maps what the inputs keep by least squares where it cannot be met
     * exactly: with fewer integrators than inputs a held input still takes part of the push (the
     * integrators cannot move one input alone).
     *
     * Clipping each integrator's step after the excess was taken through (∂u/∂ξ)⁺ (#389) let the
     * excess of an input held on its limit take from the step of an integrator whose input was
     * free: the free channel kept a steady error that depended on how the law got there (#393),
     * 4 times back-calculation's on a coupled 2 × 2 law, and on one integrator with two inputs it
     * held the integrator with the second input free. Per input, a steady state with input j held
     * and the others free has (∂u/∂ξ·e)ₖ = 0 on each free input k: the gain's own cross-coupling of
     * the held channel's error, e₁ = −(J₁₀/J₁₁)·e₀ on two, back-calculation's steady state too.
     * Clearing it needs a pairing of integrators with inputs, which the gain does not carry:
     * design::IntegralAction::paired_inputs gives one, and with it each integrator holds against its own
     * input's clamp alone (hold_paired), and back-calculation takes each input's excess off its own
     * integrator (excess_taken).
     *
     * Holding the whole step whenever the last command was clamped, and taking it whole whenever it
     * was not, made the command hunt across its limit (#362): taking the part the excess leaves keeps
     * the unclamped command at the limit plus one step's push, less what the feedback fell since,
     * so the command rests on the limit while the error drives it there and leaves it once the
     * push no longer covers the fall. It is the PID's hold (detail::hold_against_clamp), per input.
     *
     * With one input and one integrator the rule is the clip in ξ, h·e + ε/(∂u/∂ξ) between 0 and
     * h·e, to rounding, its held step 0 exactly. The tick makes NU × NI products over the stores:
     * the push ∂u/∂ξ·h·e (command_move), (∂u/∂ξ)⁺ of what the inputs keep, and N·h·e, which is no code on a
     * `constexpr` design's Law or ::Tunable whose ∂u/∂ξ has full column rank (N on the design's
     * structure, all of it 0) and NI × NI multiply-adds on ::Dense. predict() then moves the
     * command asked with ξ (move_asked), one more NU × NI product; step() leaves it out.
     *
     * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: conditional integration
     * @see "Conditioning technique, a general anti-windup and bumpless transfer method" (Hanus,
     *      Kinnaert & Henrotte, 1987): the controller state moved so it asks for the input applied
     * @see "Conditioning technique for multiinput multioutput processes with input saturation"
     *      (Walgama & Sternby, 1993): the conditioning in several inputs, each one's realizable
     *      input, and the windup one saturation leaves on the others
     */
    constexpr void integrate_within_clamp(const KStore& K, const ColVec<NU, T>& applied, const ColVec<NI, T>& err, T h) {
        if constexpr (Pairing::constant) {
            if constexpr (Pairing::value()) { // the design's pairing, or its lack: the other is no code
                hold_paired(applied, ColVec<NI, T>(h * err));
            } else {
                clip_per_input(K, applied, ColVec<NI, T>(h * err));
            }
        } else if (pairing_.value()) {
            hold_paired(applied, ColVec<NI, T>(h * err));
        } else {
            clip_per_input(K, applied, ColVec<NI, T>(h * err));
        }
    }

    /**
     * @brief Conditional integration per input, through (∂u/∂ξ)⁺ and N: the integrators move by
     *        what the inputs keep of the push of the step @p h_e (integrate_within_clamp)
     */
    constexpr void clip_per_input(const KStore& K, const ColVec<NU, T>& applied, const ColVec<NI, T>& h_e) {
        const ColVec<NU, T> push = command_move(K, h_e);
        ColVec<NU, T>       kept{};
        for (size_t j = 0; j < NU; ++j) {
            const T back = -push(j);
            const T up = damp::max(back, T{0});                                             // the cut's ends are 0 and −pⱼ: up the upper, back − up the lower, exactly
            kept(j) = push(j) + damp::max(back - up, damp::min(up, applied(j) - asked(j))); // pⱼ + cⱼ: 0 exactly where the input is held whole
        }
        ColVec<NI, T> dxi(unwind * kept);
        if constexpr (detail::store_holds_any<UnseenStore>()) { // none on a `constexpr` design's Law of full column rank
            dxi += ColVec<NI, T>(unseen * h_e);
        }
        xi += dxi;
    }

    /**
     * @brief Conditional integration on integrators paired with inputs: integrator i takes its
     *        step hᵢ·eᵢ in @p h_e, less its input's excess over (∂u/∂ξ)ⱼᵢ, kept between 0 and the step
     *        (design::IntegralAction::paired_inputs)
     *
     * Each integrator is the one-input, one-integrator rule on its own input, the PID's hold
     * (detail::hold_against_clamp): held whole while its input's excess covers the push of its
     * step, the whole step on a free input, and never against its error. A free channel's
     * integrator then takes its whole step whatever the other inputs' clamps, so with another
     * input held for good it settles where its own error is 0. Another integrator's step can move
     * a held input further past its limit: its integrator holds, and does not take that back.
     */
    constexpr void hold_paired(const ColVec<NU, T>& applied, const ColVec<NI, T>& h_e) {
        const ColVec<NI, T> cut = excess_paired(applied);
        for (size_t i = 0; i < NI; ++i) {
            const T up = damp::max(h_e(i), T{0}); // the step's ends are 0 and h_e: up the upper, h_e − up the lower, exactly
            xi(i) += damp::max(h_e(i) - up, damp::min(up, h_e(i) + cut(i)));
        }
    }

    /** @brief The change of ξ that takes the last command onto the input applied: (∂u/∂ξ)⁺ times the excess, the applied input less the command asked (0 where no clamp cut). */
    constexpr ColVec<NI, T> excess_in_xi(const ColVec<NU, T>& applied) const {
        return ColVec<NI, T>(unwind * ColVec<NU, T>(applied - asked));
    }

    /** @brief The excess taken to the integrators paired with inputs: each input's, over its integrator's (∂u/∂ξ)ⱼᵢ, on that integrator alone (design::IntegralAction::paired_inputs). */
    constexpr ColVec<NI, T> excess_paired(const ColVec<NU, T>& applied) const {
        return ColVec<NI, T>(paired * ColVec<NU, T>(applied - asked));
    }

    /** @brief What back-calculation moves ξ by per unit of its share: the excess through the pairing where the integrators are paired with inputs, else through (∂u/∂ξ)⁺. */
    constexpr ColVec<NI, T> excess_taken(const ColVec<NU, T>& applied) const {
        if constexpr (Pairing::constant) {
            if constexpr (Pairing::value()) {
                return excess_paired(applied);
            } else {
                return excess_in_xi(applied);
            }
        } else {
            return pairing_.value() ? excess_paired(applied) : excess_in_xi(applied);
        }
    }

    // ---- the command's move -------------------------------------------------------------

    /**
     * @brief ∂u/∂ξ·@p dxi: the move of the command a move of the integrators by dxi makes, −@p K's
     *        integrator columns times it, each input's row over the entries the gain's store holds
     *        (a `constexpr` design's zeros no code), with no read of K at an index the compiler does
     *        not know
     */
    static constexpr ColVec<NU, T> command_move(const KStore& K, const ColVec<NI, T>& dxi) {
        ColVec<NU, T> out{};
        command_move_rows(out, K, IntegratorMove{&dxi}, damp::make_index_sequence<NU>{});
        return out;
    }

    /** @brief command_move()'s inputs @p I. */
    template<size_t... I>
    static constexpr void command_move_rows(ColVec<NU, T>& out, const KStore& K, const IntegratorMove& move, damp::index_sequence<I...> /*inputs*/) {
        ((out[I] = -detail::store_row_times<I, kIntegratorColumns>(K, move)), ...);
    }

    // ---- the design ---------------------------------------------------------------------

    /** @brief The integrated outputs of @p integral in the part's scalar, on what the integrators read: the measurement y with a filter, the law's state (Ci·C) without. */
    template<size_t NY, typename U>
    static constexpr Matrix<NI, NCi, T> outputs_of(const design::IntegralDesign<NI, NXL, NU, NY, U>& integral) {
        if constexpr (NYH > 0) {
            return damp::as<T>(integral.Ci);
        } else {
            return damp::as<T>(integral.Ci_x);
        }
    }

    /** @brief Whether a design that pairs its integrators with inputs, or does not (@p design_pairs), fits the store: any where it holds the pairing, its own design's where that is a constant of the type. */
    [[nodiscard]] static constexpr bool admits_pairing(bool design_pairs) {
        if constexpr (Pairing::constant) {
            return design_pairs == Pairing::value();
        } else {
            static_cast<void>(design_pairs);
            return true;
        }
    }

    /** @brief Take a design's pairing, @p design_pairs, where the store holds it (no code where it is the store's design's). */
    constexpr void take_pairing(bool design_pairs) {
        if constexpr (Pairing::constant) {
            static_cast<void>(design_pairs);
        } else {
            pairing_.set(design_pairs);
        }
    }
};

} // namespace detail
} // namespace damp
