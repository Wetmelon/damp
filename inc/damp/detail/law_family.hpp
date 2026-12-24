// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file law_family.hpp
 * @brief What a family of designs registers to deploy as Law<kRes, T> (detail::law_family), and the
 *        stores its runtime reads its gains through
 *
 * Law<kRes, T> is written once, in damp/law.hpp, for every family. A family says which
 * runtime its design runs as on each spelling, by specializing law_family for its result:
 *
 * | Member | What it is |
 * | --- | --- |
 * | `dense<Res, T>` | `Law<kRes, T>::Dense`: the runtime on dense members |
 * | `tunable<Res, T>` | `Law<kRes, T>::Tunable`'s base: the design's structure, its values members |
 * | `constant<Res, T>` | `Law<kRes, T>`'s base: the design's structure, its values constants of the type |
 * | `part<I>(res)` | optional: the design of the I-th law the runtime holds and builds through its own family (a Smith predictor's PID, a composite's parts). An LQG's filter is not one: the LQ store holds its matrices itself |
 * | `extras<Res, T>` | optional: names the Law and its ::Tunable have beside the runtime's (an observer's `Recursive`) |
 * | `members<Res>` | optional, true: the design's data stay members on every spelling, so the Law is its `tunable` (an MPC on the measured state, an MHE) |
 *
 * A family whose gains are scalars in one set (the SISO laws) derives from gain_set_family and gives
 * two members in place of the first three: `runtime<Res, T, Gains>`, the runtime on a gain store, and `gain_set<Res, T>()`, the checked set on the design's structure. Its
 * runtime reads the set through its gain store, `k_->Kp`: a MemberGainSet, a TunableGainSet or a ConstantGainSet.
 *
 * A family of matrices writes one store template, `Store<Res, T, Storage Where>`, each matrix
 * OnDesign<kM, Where>, beside the dense one.
 *
 * A law that holds another takes its type from its own store, `Store::template sub<I, Dense>`:
 * the part's own runtime on the same spelling, through the part's own family (law_runtime of its
 * law_part). So a store names one type per part, and a composite nests: a composite law is a
 * family whose gain set is the operator's own data, over its parts (detail/composite.hpp).
 */

#include "damp/backend.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/detail/named_constant.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {
namespace detail {

/** @brief The runtimes a design result deploys as (law_family.hpp): none, for a result no family has registered. */
template<typename Design>
struct law_family {};

/** @brief The family of the design @p Res. */
template<const auto& Res>
using law_family_of = law_family<design_t<Res>>;

/**
 * @brief The base of a law_family whose gains are one set of scalars: it gives
 *        `runtime<Res, T, Gains>`, its runtime on a gain store (void: the runtime's own, every term
 *        held as members), and `gain_set<Res, T>()`, an optional of the design's set on its
 *        structure, in the runtime's scalar
 */
struct gain_set_family {};

/** @brief A design whose family's gains are one set of scalars (gain_set_family). */
template<const auto& Res>
concept gain_set_design = damp::is_base_of_v<gain_set_family, law_family_of<Res>>;

/** @brief `Law<kRes, T>::Dense`: the runtime the design @p Res runs as on dense members (no type: no family deploys it). */
template<const auto& Res, typename T>
struct law_dense {};

/** @brief The family's. */
template<const auto& Res, typename T>
    requires requires { typename law_family_of<Res>::template dense<Res, T>; }
struct law_dense<Res, T> {
    using type = law_family_of<Res>::template dense<Res, T>; ///< The runtime
};

/** @brief A gain set's: every term held, as members. */
template<const auto& Res, typename T>
    requires gain_set_design<Res>
struct law_dense<Res, T> {
    using type = law_family_of<Res>::template runtime<Res, T, void>; ///< The runtime
};

/** @brief A design some family deploys as a Law. */
template<const auto& Res, typename T>
concept law_design = requires { typename law_dense<Res, T>::type; };

/** @brief The design @p Res as its Law and everything below it name it: itself, where it is made at start-up and has no numbers to name it by. */
template<const auto& Res, typename T>
[[nodiscard]] consteval const auto& law_named() {
    return Res;
}

/** @brief The result alone of a design with a Require, without the margins it met, which no Law reads. */
template<const auto& Res>
inline constexpr design_t<Res> result_alone = Res;

/**
 * @brief A `constexpr` one: by the name that holds its type and its numbers (named), which no other
 *        file's kRes has
 *
 * An overload, not an `if constexpr` in one function, which clang refuses as Law's default argument
 * where @p Res is a `static constexpr` local of a function template.
 */
template<const auto& Res, typename T>
    requires(law_design<Res, T> && constant_design<Res>)
[[nodiscard]] consteval const auto& law_named() {
    if constexpr (damp::is_same_v<design_t<Res>, damp::remove_cvref_t<decltype(Res)>>) {
        return named<Res>();
    } else {
        return named<result_alone<Res>>();
    }
}

/** @brief A design whose data stay members on every spelling (law_family's `members`): its Law is its ::Tunable. */
template<const auto& Res>
concept member_law_design = requires { requires law_family_of<Res>::template members<Res>; };

/** @brief The design of the @p I-th law that @p Res's runtime holds, named: what that law's own family reads. */
template<const auto& Res, size_t I>
inline constexpr auto law_part = law_family_of<Res>::template part<I>(Res);

/**
 * @brief Where a store holds a `constexpr` design's values: members of the runtime, its ::Tunable's,
 *        or constants of the type, its Law<kRes, T>'s
 */
enum class Storage : uint8_t {
    members,   ///< Members of the runtime, on the design's structure: set_gains and set_limits retune them (::Tunable)
    constants, ///< Constants of the type, in flash and folded into the tick (Law<kRes, T>)
};

/** @brief The runtime the design @p Res runs as on its structure, its values held @p Where: members, or constants of the type (a member_law_design's members on either). */
template<const auto& Res, typename T, Storage Where>
struct law_runtime {
    using type = law_family_of<Res>::template tunable<Res, T>; ///< `Law<kRes, T>::Tunable`'s base
};

/** @brief The same, on constants: `Law<kRes, T>`'s base. */
template<const auto& Res, typename T>
    requires(!gain_set_design<Res> && !member_law_design<Res>)
struct law_runtime<Res, T, Storage::constants> {
    using type = law_family_of<Res>::template constant<Res, T>; ///< `Law<kRes, T>`'s base
};

/** @brief A matrix @p M of a `constexpr` design in its Law's store: constants of the type (ConstMatrix), or in its ::Tunable's, the nonzeros as members (MaskedOf). */
template<const auto& M, Storage Where>
using OnDesign = damp::conditional_t<Where == Storage::constants, ConstMatrix<M>, MaskedOf<M>>;

/**
 * @brief A runtime's gain set as a member, read as `k_->Kp`: the runtime's own, every term held
 *
 * @tparam GainSet The family's set: the gains and the coefficients at T_s, and as constants of its
 *                 type which terms it holds
 */
template<typename GainSet>
struct MemberGainSet {
    static constexpr bool constant = false; ///< Members of the runtime, settable
    using Set = GainSet;                    ///< The set held
    template<size_t I, typename Member>
    using sub = Member; ///< A law the runtime holds: on members

    Set set{}; ///< The gains

    /** @brief The set. */
    [[nodiscard]] constexpr const Set* operator->() const { return &set; }
};

template<const auto& Res, typename T>
struct ConstantSisoLimits;

/**
 * @brief A `constexpr` design's gain set as constants of the type: what a runtime reads in place of
 *        its member, in the runtime's scalar
 *
 * It is empty: the set is static, so Law<kRes, T> stores none of it, and the gains sit in flash and
 * fold into the tick. The structure is the design's, as its ::Tunable's is. A design whose gains its
 * set refuses has none (ok), which Law<kRes, T> reports.
 */
template<const auto& Res, typename T>
struct ConstantGainSet {
    static constexpr bool constant = true; ///< The gains are the type's: set_gains is absent

    /** @brief The set, if its gains are in their domain. */
    static constexpr auto opt = law_family_of<Res>::template gain_set<Res, T>();

    static constexpr bool ok = opt.has_value();       ///< The gains are in their domain at the design's T_s
    using Set = damp::remove_cvref_t<decltype(*opt)>; ///< The set on the design's structure
    static constexpr Set set = ok ? *opt : Set{};     ///< The gains
    using Limits = ConstantSisoLimits<Res, T>;        ///< A SISO law's limits, the type's too (siso_command.hpp): set_limits is absent
    template<size_t I, typename Member>
    using sub = law_runtime<law_part<Res, I>, T, Storage::constants>::type; ///< A law the runtime holds: on its own design's constants

    /** @brief The set. */
    [[nodiscard]] constexpr const Set* operator->() const { return &set; }
};

/** @brief A `constexpr` design's gain set as a member, on the design's structure: its ::Tunable's store. A law its runtime holds is on its own design's structure, as members. */
template<const auto& Res, typename T>
struct TunableGainSet : MemberGainSet<typename ConstantGainSet<Res, T>::Set> {
    template<size_t I, typename Member>
    using sub = law_runtime<law_part<Res, I>, T, Storage::members>::type; ///< A law the runtime holds
};

/** @brief A gain set's runtime on the design's structure: its set a member, or constants of the type. */
template<const auto& Res, typename T, Storage Where>
    requires gain_set_design<Res>
struct law_runtime<Res, T, Where> {
    using type = law_family_of<Res>::template runtime<Res, T, damp::conditional_t<Where == Storage::constants, ConstantGainSet<Res, T>, TunableGainSet<Res, T>>>; ///< The runtime
};

/** @brief A runtime's gain store from its template parameter: void, the default, for every term held as members, @p Full; else the store given. */
template<typename Gains, typename Full>
using gain_store_t = damp::conditional_t<damp::is_same_v<Gains, void>, MemberGainSet<Full>, Gains>;

/** @brief No names beside the runtime's: a family without `extras`. */
struct NoLawExtras {};

/** @brief The names the Law of @p Res has beside its runtime's: its family's `extras`, or none. */
template<const auto& Res, typename T>
struct law_extras {
    using type = NoLawExtras; ///< None
};

/** @brief The family's. */
template<const auto& Res, typename T>
    requires requires { typename law_family_of<Res>::template extras<Res, T>; }
struct law_extras<Res, T> {
    using type = law_family_of<Res>::template extras<Res, T>; ///< The family's
};

template<const auto& Res, typename T, size_t I>
consteval void law_parts_run();

/**
 * @brief Whether the `constexpr` design @p Res a Law is declared with runs: it succeeded, at a
 *        positive T_s where it has one, its gains are in their domain in the runtime's scalar, an
 *        MPC's QP factors in it, and its limits are boxes. Anything else does not compile, and the
 *        error says which.
 */
template<const auto& Res, typename T>
[[nodiscard]] consteval bool law_runs() {
    static_assert(constant_design_checked<Res>());
    if constexpr (gain_set_design<Res>) {
        static_assert(ConstantGainSet<Res, T>::ok,
                      "Law<kRes, T>: a gain of the design is outside its domain in the runtime's scalar, "
                      "or a coefficient the tick reads overflows at its Ts.");
    }
    if constexpr (requires { requires law_family_of<Res>::refused_by_scalar; }) {
        static_assert(converted_design_runs<Res, T>());
    }
    if constexpr (requires { Res.limits.valid(); }) {
        static_assert(Res.limits.valid(),
                      "Law<kRes, T>: a limit of the design is not a box (an end NaN or Inf, or a lower end "
                      "above its upper one), or a limit on a law's memory does not hold 0.");
    }
    if constexpr (requires { law_family_of<Res>::template part<0>(Res); }) {
        law_parts_run<Res, T, 0>();
    }
    return true;
}

/** @brief law_runs of each law @p Res's holds, from the @p I-th on. */
template<const auto& Res, typename T, size_t I>
consteval void law_parts_run() {
    static_assert(law_runs<law_part<Res, I>, T>(), "Law<kRes, T>: a part of the design does not run; the error above names why.");
    if constexpr (requires { law_family_of<Res>::template part<I + 1>(Res); }) {
        law_parts_run<Res, T, I + 1>();
    }
}

} // namespace detail
} // namespace damp
