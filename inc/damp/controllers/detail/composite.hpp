// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file composite.hpp
 * @brief What every composite law shares: a design result made of parts' results, the runtime that
 *        holds each part on its own store, and its registration as a Law (detail::composite_family)
 *
 * A composite is a family whose one set of scalars is the operator's own checked data (a weight, a
 * clamp's box; NoOperatorData for none) and whose held laws are its parts, so it deploys through
 * law_family.hpp as every family does, and a composite is a part as any law is. An operator writes:
 *
 * - its result, an aggregate of the parts' results and its data, with `parts`, their number,
 *   `part<I>()`, a reference to the I-th, `success`, `status` and `as<U>()` (composite_result).
 *   Its design call ends in set_composite_status(result, own), own its own check's status.
 * - its data's set, `Set<T, C>`, with `checked`, and `of(result)`, an optional of the set from a result of
 *   any scalar, empty where a value leaves its domain in T.
 * - its runtime, `class Op : public CompositeCore<T, Store, N>`, with the tick, `track`,
 *   `back_calculate` and accessors named for its parts, each `decltype(auto)` on part<I>(). The
 *   core has the rest. A deduction guide names dense_composite_store_t, for `Op law{res}`.
 * - its law_family, derived from composite_family: `runtime`, on composite_store_t, and `gain_set`
 *   where it has data.
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/detail/channels.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/** @brief A composite's design: its parts' results by index, their number, and its own status. */
template<typename R>
concept composite_result = requires(const R& res) {
    R::parts;
    res.template part<0>();
    res.success;
    res.status;
};

/** @brief The type of the @p I-th part's design in the composite result @p R. */
template<typename R, size_t I>
using part_design_t = damp::remove_cvref_t<decltype(damp::declval<const R&>().template part<I>())>;

/** @brief The design @p r as a composite or a table holds it, what a Law runs: without the margins it met, one designed with a Require. */
template<typename R>
[[nodiscard]] constexpr const design_type_of<R>::type& design_alone(const R& r) {
    return r;
}

/** @brief The type of design_alone's of @p R. */
template<typename R>
using design_alone_t = design_type_of<R>::type;

/** @brief A part the design leaves out: its result and its runtime at once, empty, so it takes no RAM and no code. */
struct NoPart {
    static constexpr bool                 success = true;                    ///< There is nothing to fail
    static constexpr design::DesignStatus status = design::DesignStatus::ok; ///< Ok

    /** @brief Itself: it holds no scalar. */
    template<typename U>
    [[nodiscard]] constexpr NoPart as() const {
        return {};
    }
};

/** @brief A part left out runs as itself, on every spelling. */
template<>
struct law_family<NoPart> {
    template<const auto& Res, typename T>
    using dense = NoPart; ///< Nothing
    template<const auto& Res, typename T>
    using tunable = NoPart; ///< Nothing
    template<const auto& Res, typename T>
    using constant = NoPart; ///< Nothing
};

/**
 * @brief Set the status of the composite @p result: its first part's failure, in the order of its
 *        parts, or else @p own, the operator's own check's
 */
template<composite_result R>
constexpr R& set_composite_status(R& result, design::DesignStatus own) {
    design::DesignStatus status = design::DesignStatus::ok;
    [&]<size_t... I>(damp::index_sequence<I...> /*parts*/) {
        ((status = (status == design::DesignStatus::ok && !result.template part<I>().success) ? result.template part<I>().status : status), ...);
    }(damp::make_index_sequence<R::parts>{});
    return set_status(result, status == design::DesignStatus::ok ? own : status);
}

/** @brief The set of an operator with no data of its own. */
template<typename T, Checked C = Checked::at_run_time>
struct NoOperatorData {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    /** @brief Nothing to take from @p result. */
    template<typename R>
    [[nodiscard]] static constexpr damp::optional<NoOperatorData> of(const R& /*result*/) {
        return NoOperatorData{};
    }
};

/** @brief The @p I-th type of a pack. */
template<size_t I, typename First, typename... Rest>
struct nth_type {
    using type = nth_type<I - 1, Rest...>::type; ///< The type
};

/** @brief The first. */
template<typename First, typename... Rest>
struct nth_type<0, First, Rest...> {
    using type = First; ///< The type
};

/** @brief A composite's ::Dense store: the operator's data @p Set as a member, and each part on its own family's ::Dense, @p Parts. */
template<typename Set, typename... Parts>
struct DenseParts : MemberGainSet<Set> {
    template<size_t I, typename Member>
    using sub = nth_type<I, Parts...>::type; ///< The I-th part's runtime
};

/** @brief The @p I-th part's ::Dense runtime in the composite design @p Res: of the part itself, or of its type where @p Res is made at start-up. */
template<const auto& Res, size_t I, typename T>
struct dense_part {
    using type = law_dense<design_type<part_design_t<design_t<Res>, I>>, T>::type; ///< The runtime
};

/** @brief Of a `constexpr` composite: the part, whose values may size its runtime (a repetitive law's buffer). */
template<const auto& Res, size_t I, typename T>
    requires constant_design<Res>
struct dense_part<Res, I, T> {
    using type = law_dense<law_part<Res, I>, T>::type; ///< The runtime
};

/** @brief A composite runtime's store on the gain store @p Gains: itself, a `constexpr` design's. */
template<const auto& Res, typename T, typename Gains, typename Set, typename Index = damp::make_index_sequence<design_t<Res>::parts>>
struct composite_store {
    using type = Gains; ///< The store
};

/** @brief On no gain store, ::Dense: DenseParts. */
template<const auto& Res, typename T, typename Set, size_t... I>
struct composite_store<Res, T, void, Set, damp::index_sequence<I...>> {
    using type = DenseParts<Set, typename dense_part<Res, I, T>::type...>; ///< The store
};

/** @brief The store a composite's runtime takes for the design @p Res on @p Gains, its data's set on ::Dense @p Set. */
template<const auto& Res, typename T, typename Gains, typename Set = NoOperatorData<T>>
using composite_store_t = composite_store<Res, T, Gains, Set>::type;

/** @brief The ::Dense store of any composite result of type @p R: what its runtime's deduction guide names. */
template<typename R, typename T, typename Set = NoOperatorData<T>>
using dense_composite_store_t = composite_store_t<design_type<R>, T, void, Set>;

/** @brief The base of a composite's law_family: its parts, and no data of the operator's unless the family's own gain_set gives it. */
struct composite_family : gain_set_family {
    /** @brief The @p I-th part's design. */
    template<size_t I, composite_result R>
        requires(I < R::parts)
    [[nodiscard]] static constexpr auto part(const R& res) {
        return res.template part<I>();
    }
    /** @brief The operator's set: none. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return NoOperatorData<T, Checked::where_declared>::of(Res);
    }
};

/** @brief A part whose set_gains takes a redesign of type @p D, as every family's does but a Smith predictor's, or that has none to take, as its redesign has none to give. */
template<typename P, typename D>
concept takes_design = (damp::is_same_v<P, NoPart> && damp::is_empty_v<D>) || requires(P& law, const D& design) { law.set_gains(design); };

/** @brief Install the redesign @p design in the part @p law, as its set_gains(res) does: false, nothing changed, for a design that failed or one the law refuses. */
template<typename P, typename D>
    requires takes_design<P, D>
[[nodiscard]] constexpr bool retune_part(P& law, const D& design) {
    if constexpr (damp::is_same_v<P, NoPart>) {
        static_cast<void>(law);
        return design.success;
    } else {
        return law.set_gains(design);
    }
}

/**
 * @brief Whether the runtime @p P holds nothing: NoPart, or a law without memory on a `constexpr`
 *        design's constants (a static gain)
 */
template<typename P>
inline constexpr bool holds_nothing = damp::is_empty_v<P>;

/** @brief One part of a composite, a base of its core told apart by the composite's @p Store and its index @p I, so parts of one type, at any level, are different bases. */
template<typename Store, size_t I, typename P>
struct PartSlot {
    P part{}; ///< The part

    constexpr PartSlot() = default;
    /** @brief The part from its design: in the design's scalar where @p P takes it, else in @p T. */
    template<typename T, typename D>
    constexpr PartSlot(T /*scalar*/, const D& design) : part{design_for<P, T>(design)} {}

    /** @brief The part. */
    [[nodiscard]] constexpr P& get() { return part; }
    /** @brief The part. */
    [[nodiscard]] constexpr const P& get() const { return part; }
};

/**
 * @brief A part that holds nothing: not stored, and made where it is used
 *
 * `[[no_unique_address]]` alone would not do: two subobjects of one type need two addresses, and
 * the empty members the laws share (Validity<Checked::where_declared>, an Off) would move an empty part past the
 * others and cost a word.
 */
template<typename Store, size_t I, typename P>
    requires holds_nothing<P>
struct PartSlot<Store, I, P> {
    constexpr PartSlot() = default;
    /** @brief Its design is in its type. */
    template<typename T, typename D>
    constexpr PartSlot(T /*scalar*/, const D& /*design*/) {}

    /** @brief The part. */
    [[nodiscard]] constexpr P get() const { return P{}; }
};

/**
 * @brief What every composite's runtime has beside its tick: its parts, each on its own store, the
 *        operator's data and the contract that does not depend on the operator
 *
 * | Member | What it is |
 * | --- | --- |
 * | `part<I>()` | the I-th part, which keeps its own family's accessors and retuning rules |
 * | `valid()` | the composite's design ran and every part runs |
 * | `reset()` | every part's; an operator with memory resets it too |
 * | `actuator_limits()` and a getter per other kind it has, `set_limits(opts...)` | the output part's, with its period and last_command() |
 * | `set_gains(res)` | a redesign of every part and the operator's data, all or nothing |
 *
 * An operator with a clamp of its own (a sum, a filter on the command) has no output part, @p Output
 * = N, and gives its limits, set_limits(), and last_command() itself. A tick commands 0 on a composite that is
 * not valid().
 *
 * @tparam T      Scalar type
 * @tparam Store  The composite's store: composite_store_t
 * @tparam N      The number of parts
 * @tparam Output The part whose command is the composite's: the last, or N for none
 */
template<typename T, typename Store, size_t N, size_t Output = N - 1, typename Index = damp::make_index_sequence<N>>
class CompositeCore;

/** @brief The core over its parts' indices. */
template<typename T, typename Store, size_t N, size_t Output, size_t... I>
class CompositeCore<T, Store, N, Output, damp::index_sequence<I...>> : PartSlot<Store, I, typename Store::template sub<I, void>>... {
    template<size_t J>
    using Part = Store::template sub<J, void>; ///< The J-th part's runtime

    static constexpr bool kHeld = !Store::constant; ///< The operator's data are members, and the parts retune
    static constexpr bool kOutput = Output < N;     ///< One part's command is the composite's

    /** @brief The output part's type; the first's where there is none, which no member then names. */
    using OutputPart = Part<(kOutput ? Output : 0)>;

public:
    constexpr CompositeCore() = default;

    /**
     * @brief From a composite's design, in any scalar: each part from its own, and the operator's data
     *
     * A failed design does not compile under constant evaluation; at run time the composite is left
     * not valid().
     */
    template<composite_result R>
        requires(R::parts == N)
    constexpr explicit CompositeCore(const R& result)
        : PartSlot<Store, I, Part<I>>(T{0}, result.template part<I>())..., valid_(result.success) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if constexpr (kHeld) {
            if (result.success && !install(result)) {
                valid_ = false;
                if (damp::is_constant_evaluated()) {
                    detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // the operator's data leave their domain in T
                }
            }
        }
    }

    /** @brief The @p J-th part: a reference, or by value one that holds nothing (an accessor returns decltype(auto)). */
    template<size_t J>
    [[nodiscard]] constexpr decltype(auto) part() {
        return static_cast<PartSlot<Store, J, Part<J>>&>(*this).get();
    }
    /** @brief The @p J-th part, read only. */
    template<size_t J>
    [[nodiscard]] constexpr decltype(auto) part() const {
        return static_cast<const PartSlot<Store, J, Part<J>>&>(*this).get();
    }

    /** @brief Whether the composite's design succeeded and every part runs, one without a valid() counted as running; false when default-constructed (no design). */
    [[nodiscard]] constexpr bool valid() const { return valid_ && (detail::runs(part<I>()) && ...); }

    /** @brief Reset every part. */
    constexpr void reset() {
        const auto reset_one = [](auto&& law) {
            if constexpr (requires { law.reset(); }) {
                law.reset();
            }
        };
        (reset_one(part<I>()), ...);
    }

    /**
     * @brief Install a redesign of the composite: each part's design, as the part's set_gains(res)
     *        takes it, and the operator's data, or nothing
     *
     * The limits (set_limits) and the memory stay, as on each part's set_gains(res).
     *
     * Refused (false, nothing changed) for a failed design, one that a part refuses (on a
     * `constexpr` design's ::Tunable, one that needs a term or a nonzero its design left out), or
     * one at another period than a part's own. Every part is set on a copy first, which
     * replaces this one's once all of them took, so the call needs the parts' size in stack. Absent on a
     * `constexpr` design's Law, and where a part has no set_gains (a Smith predictor:
     * retune through the part).
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<composite_result R>
        requires(kHeld && R::parts == N && (takes_design<Part<I>, part_design_t<R, I>> && ...))
    [[nodiscard]] constexpr bool set_gains(const R& result) {
        CompositeCore redesigned{*this};
        if (!redesigned.redesign(result)) {
            return false;
        }
        *this = redesigned;
        return true;
    }

    /** @brief Returns the output part's limits on the command. */
    [[nodiscard]] constexpr auto actuator_limits() const
        requires(kOutput && requires(const OutputPart& law) { law.actuator_limits(); })
    {
        return part<Output>().actuator_limits();
    }

    /** @brief Returns the output part's limits on the command's rate. */
    [[nodiscard]] constexpr auto actuator_rate_limits() const
        requires(kOutput && requires(const OutputPart& law) { law.actuator_rate_limits(); })
    {
        return part<Output>().actuator_rate_limits();
    }

    /** @brief Returns the output part's limits on the integral term, on one that has it. */
    [[nodiscard]] constexpr auto integral_limits() const
        requires(kOutput && requires(const OutputPart& law) { law.integral_limits(); })
    {
        return part<Output>().integral_limits();
    }

    /** @brief Returns the output part's limits on the disturbance estimate, on one that has it: an ADRC, or an LQG with a disturbance model. */
    [[nodiscard]] constexpr auto disturbance_limits() const
        requires(kOutput && requires(const OutputPart& law) { law.disturbance_limits(); })
    {
        return part<Output>().disturbance_limits();
    }

    /** @brief Returns the output part's limit on what its gain's outer terms ask of one state, on an LQ law. */
    [[nodiscard]] constexpr auto state_limits() const
        requires(kOutput && requires(const OutputPart& law) { law.state_limits(); })
    {
        return part<Output>().state_limits();
    }

    /**
     * @brief Changes the output part's limits given, and keeps the others; refused (false, nothing changed) as it refuses them.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(kOutput && requires(OutputPart& law, const Opts&... o) { law.set_limits(o...); })
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return part<Output>().set_limits(opts...);
    }

    /** @brief The output part's last command, or the input its last track() recorded. */
    [[nodiscard]] constexpr auto last_command() const
        requires(kOutput && requires(const OutputPart& law) { law.last_command(); })
    {
        return part<Output>().last_command();
    }

    /** @brief Whether the output part's last command is at a limit of its own, on a law that says it. */
    [[nodiscard]] constexpr bool saturated() const
        requires(kOutput && requires(const OutputPart& law) { law.saturated(); })
    {
        return part<Output>().saturated();
    }

    /** @brief What the output part's filter did with the last reading, on a law that runs on one. */
    constexpr UpdateStatus last_status() const
        requires(kOutput && ReportsUpdateStatus<OutputPart>)
    {
        return part<Output>().last_status();
    }

    /** @brief [s] The output part's sample period: what its move limit, a rate, moves over. */
    [[nodiscard]] constexpr T sample_time() const
        requires(kOutput && requires(const OutputPart& law) { law.sample_time(); })
    {
        return part<Output>().sample_time();
    }

protected:
    /** @brief set_gains in place, on a copy that the caller installs or drops: false, some of the parts changed, where the design failed or a part refuses. */
    template<composite_result R>
    [[nodiscard]] constexpr bool redesign(const R& result) {
        if (!result.success || !(retune<I>(result) && ...) || !install(result)) {
            return false;
        }
        valid_ = true;
        return true;
    }

    /** @brief The operator's data: members, or constants of a `constexpr` design's Law. */
    [[nodiscard]] constexpr const typename Store::Set& data() const { return *k_.operator->(); }
    /** @brief The operator's data, for a setter of its own (an operating point) to change: members alone. */
    [[nodiscard]] constexpr typename Store::Set& data()
        requires kHeld
    {
        return k_.set;
    }

private:
    friend struct Access; // the hooks the composites read

    /** @brief The output part's limits on one tick's move, formed where the limit was set. */
    [[nodiscard]] constexpr auto actuator_move() const
        requires(kOutput && Access::has_actuator_move<OutputPart>)
    {
        return Access::actuator_move(part<Output>());
    }

    /** @brief Whether the composite holds a limit of the option kind @p Kind: its output part does, or with none true, as for a law that does not say: an operator whose own clamp can be left out says it itself (Access::holds_limit). */
    template<typename Kind>
    static constexpr bool holds_limit = !kOutput || Access::holds_limit<OutputPart, Kind>;

    /** @brief The output part's limits as it stores them. */
    [[nodiscard]] constexpr auto limits() const
        requires(kOutput && Access::has_limits<OutputPart>)
    {
        return Access::limits(part<Output>());
    }

    /** @brief retune_part of the @p J-th part from @p result's. */
    template<size_t J, typename R>
    [[nodiscard]] constexpr bool retune(const R& result) {
        auto&& law = part<J>();
        return detail::retune_part(law, result.template part<J>());
    }

    /** @brief Store the operator's data from @p result: false, nothing changed, where they leave their domain in T. */
    template<typename R>
    [[nodiscard]] constexpr bool install(const R& result) {
        const auto set = Store::Set::of(result);
        if (!set) {
            return false;
        }
        k_.set = *set;
        return true;
    }

    /** @brief The flag of a `constexpr` design, always true: Validity<Checked::where_declared> as a type of this core's own, as a part's beside it would cost a word (PartSlot). */
    struct AlwaysValid {
        constexpr explicit AlwaysValid(bool /*runs*/) {}
        constexpr AlwaysValid& operator=(bool /*runs*/) { return *this; }
        constexpr              operator bool() const { return true; } // NOLINT(google-explicit-constructor, hicpp-explicit-conversions): it reads as the bool it stands for
    };
    using Valid = damp::conditional_t<Store::Set::checked == Checked::where_declared, AlwaysValid, Validity<Checked::at_run_time>>; ///< The flag's type

    [[no_unique_address]] Store k_{};          ///< The operator's data
    [[no_unique_address]] Valid valid_{false}; ///< The composite's design succeeded; always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/** @brief The commands the runtime @p L gives in the scalar @p T: 1 for one whose back_calculate takes a number, as many as its Command holds for another, and 0 for one that has neither. */
template<typename L, typename T>
inline constexpr size_t commands_given = [] {
    if constexpr (requires(L& law, T u) { law.back_calculate(u, u); }) {
        return size_t{1};
    } else if constexpr (requires { L::Command::rows(); }) {
        return L::Command::rows();
    } else {
        return size_t{0};
    }
}();

/**
 * @brief What a composite with a clamp of its own has beside its tick: the law, part 0, whose commands it
 *        changes, the limits on the inputs the plant gets, and the record of the last ones (Series, Sum, ActuatorMap,
 *        Feedforward)
 *
 * On a law with one command each of these is a number, as that law's own is, and on one with several a ColVec, each
 * channel with a clamp and a record of its own (command_record).
 *
 * The parts learn once a tick what the clamp cut off (@ref pending_): at the start of the next step, or with
 * back_calculate. Told of this clamp on the tick, and of a later one after it, a law with a tracking time would
 * unwind twice. The operator's data names the limits held (`siso`) and the period (`Ts`).
 *
 * @tparam Op The operator, `class Op : public ClampedComposite<Op, …>`, with two private members its friend, this
 *            class, calls: `report(u_sat, u_ff)`, which tells the parts what the plant received, and `rest()`, the
 *            record of a law that has run no tick
 */
template<typename Op, typename T, typename Store, size_t N>
class ClampedComposite : public CompositeCore<T, Store, N, N> {
    using Core = CompositeCore<T, Store, N, N>;
    using Fixed = fixed_limits_t<Store>; ///< void, the limits members; or the constants of the type they are

protected:
    using Inner = damp::remove_cvref_t<decltype(damp::declval<Core&>().template part<0>())>; ///< The law

    static constexpr size_t kCommands = commands_given<Inner, T>;                              ///< The law's commands
    static constexpr bool   kSiso = SisoController<Inner, T>;                                  ///< The law's tick is step(r, y)
    static constexpr bool   kPoint = requires(const Inner& in) { in.operating_point().u(0); }; ///< The law is about an operating point

    using Record = command_record<kCommands, T, Store::Set::siso, Fixed>::type;                                                ///< The limits held, and the record of the input returned
    using Given = damp::conditional_t<kCommands == 1, T, const damp::conditional_t<kCommands == 1, T, ColVec<kCommands, T>>&>; ///< An input as a member function takes it: a number by value

    [[no_unique_address]] Record cmd_{};          ///< The limits, and the last input returned
    bool                         pending_{false}; ///< The parts have not learned what became of their last commands

public:
    using Command = reported_t<kCommands, T>; ///< The command: a number on a law with one, else a ColVec

    constexpr ClampedComposite() = default;

    /** @brief From the composite's design. */
    template<composite_result R>
    constexpr explicit ClampedComposite(const R& result) : Core(result), cmd_(limited(result)) {}

    /** @brief The limits on the input the plant gets: the design's, or the last ones set_limits took. */
    [[nodiscard]] constexpr design::ActuatorLimits<kCommands, T> actuator_limits() const { return limit_option<design::ActuatorLimits<kCommands, T>>(limits()); }

    /** @brief The limits on that input's rate, per second: the design's, or the last ones set_limits took. */
    [[nodiscard]] constexpr design::ActuatorRateLimits<kCommands, T> actuator_rate_limits() const { return limit_option<design::ActuatorRateLimits<kCommands, T>>(limits()); }

    /**
     * @brief Changes the limits given, ActuatorLimits, ActuatorRateLimits, or both, from the next tick on, and
     *        keeps the others: false, nothing changed, for a limit that is not a box, or one the operator
     *        refuses (its take_limits). One a ::Tunable's design left out does not compile.
     */
    template<typename... Opts>
        requires(damp::is_same_v<Fixed, void> && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return set_limit_options<command_limit_kinds>(static_cast<Op&>(*this), opts...);
    }

    /** @brief The input of the last step, or the one the last track recorded. */
    [[nodiscard]] constexpr Command last_command() const { return cmd_.last(); }

    /** @brief Whether that input is at an end of actuator_limits(), or was cut by actuator_rate_limits(), on one of its channels. The law's own limits are law().saturated()'s. */
    [[nodiscard]] constexpr bool saturated() const { return cmd_.saturated(); }

    /** @brief What the law's filter did with the last reading, on a law that runs on one. */
    constexpr UpdateStatus last_status() const
        requires ReportsUpdateStatus<Inner>
    {
        return law().last_status();
    }

    /** @brief [s] The sample period. */
    [[nodiscard]] constexpr T sample_time() const { return this->data().Ts; }

    /** @brief Record the input the plant received, where a stage after the limits changed it: the parts learn of both clamps at once. */
    constexpr void back_calculate(Given u_sat, Given u_ff = Command{}) {
        if (this->valid()) {
            cmd_.applied(u_sat, u_ff);
            tell(u_sat, u_ff);
        }
    }

    /** @brief Every part's reset, and the input at rest. */
    constexpr void reset() {
        Core::reset();
        cmd_.reset();
        rest();
    }

    /**
     * @brief Install another design of the operator, from the next tick on, as CompositeCore's: the limits
     *        (set_limits) and the memory stay, and a law that is not valid() starts with the design's limits
     */
    template<composite_result R>
        requires requires(Core& core, const R& r) { core.set_gains(r); }
    [[nodiscard]] constexpr bool set_gains(const R& result) {
        return changed([&](Op& next) {
            const bool runs = next.valid();
            if (!next.redesign(result)) {
                return false;
            }
            if (!runs) {
                next.cmd_ = limited(result);
                next.rest();
            }
            return true;
        });
    }

    /** @brief The operating point the law works about, as the law's own does. */
    [[nodiscard]] constexpr auto operating_point() const
        requires kPoint
    {
        return law().operating_point();
    }

    /**
     * @brief Move the law to another operating point, from the next tick on, as its own set_operating_point does; the
     *        other parts keep their memory, deviations from the point
     */
    template<typename Point>
        requires(kPoint && requires(Inner& in, const Point& op) { in.set_operating_point(op); })
    [[nodiscard]] constexpr bool set_operating_point(const Point& op) {
        return changed([&](Op& next) { return next.law().set_operating_point(op); });
    }

    /** @brief The law, with its own functions: its gains, its limits, an estimator. */
    [[nodiscard]] constexpr decltype(auto) law() { return this->template part<0>(); }
    /** @brief The law, read only. */
    [[nodiscard]] constexpr decltype(auto) law() const { return this->template part<0>(); }

protected:
    /** @brief The parts are told of their last commands, once: what the limits made of them, where back_calculate has not said. */
    constexpr void settle() {
        if (pending_) {
            tell(cmd_.last(), Command{});
        }
    }

    /**
     * @brief @p change(a copy) in place of this, the parts told of their last commands first, on the gains and
     *        about the point those were formed with: false, nothing changed, the clamp still pending, where it refuses
     */
    template<typename Change>
    [[nodiscard]] constexpr bool changed(const Change& change) {
        Op next{static_cast<const Op&>(*this)};
        next.settle();
        if (!change(next)) {
            return false;
        }
        static_cast<Op&>(*this) = next;
        return true;
    }

    /** @brief The @p I-th input @p u less the operating point's, formed once; as it is without a point. */
    template<size_t I = 0>
    [[nodiscard]] constexpr T deviation(T u) const {
        if constexpr (kPoint) {
            return formed(u - law().operating_point().u(I));
        } else {
            return u;
        }
    }

    /** @brief The deviation @p v of the @p I-th input plus the operating point's u; as it is without a point. */
    template<size_t I = 0>
    [[nodiscard]] constexpr T absolute(T v) const {
        if constexpr (kPoint) {
            return v + law().operating_point().u(I);
        } else {
            return v;
        }
    }

private:
    friend struct Access; // the hooks the composites read

    /** @brief The operator's report, which leaves nothing pending. */
    constexpr void tell(Given u_sat, Given u_ff) {
        pending_ = false;
        static_cast<Op&>(*this).report(u_sat, u_ff);
    }

    /** @brief The operator's record of no tick. */
    constexpr void rest() {
        pending_ = false;
        static_cast<Op&>(*this).rest();
    }

    /** @brief The limits of the design @p result, nothing sent yet. */
    template<typename R>
    [[nodiscard]] static constexpr Record limited(const R& result) {
        return Record{damp::as<T>(result.limits.actuator), damp::as<T>(result.limits.actuator_rate), static_cast<T>(result.Ts)};
    }

    /** @brief Whether the limit of the option kind @p Kind is held. */
    template<typename Kind>
    static constexpr bool holds_limit = Record::template holds<Kind>;

    /** @brief The limits as the operator stores them. */
    [[nodiscard]] constexpr CommandLimits<T, kCommands> limits() const { return cmd_.limits(); }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const CommandLimits<T, kCommands>& lim)
        requires damp::is_same_v<Fixed, void>
    {
        return cmd_.set(lim.actuator, lim.actuator_rate, this->data().Ts);
    }

    /** @brief The limits on one tick's move, formed where the limit was set. */
    [[nodiscard]] constexpr Bounds<kCommands, T> actuator_move() const { return cmd_.actuator_move(); }
};

/** @brief What a clamp cut off, @p cut, as far as it goes down to @p lower or up to @p upper. */
template<typename T>
[[nodiscard]] constexpr T toward(T cut, T lower, T upper) {
    return damp::clamp(cut, damp::min(lower, T{0}), damp::max(upper, T{0}));
}

/** @brief What a stage between a law and the limits holds of one channel from one tick to the next. */
template<typename T>
struct StageRecord {
    T asked{}; ///< The law's last command, or the one its last track() took
    T out{};   ///< What the stage made of it, before the limits
};

/** @brief What a law is told of one of its commands: the input the plant received, and the part of it that is not the law's. */
template<typename T>
struct Told {
    T u_sat{}; ///< The input
    T u_ff{};  ///< What was added to the law's command, or taken off it by the stage after it
};

/** @brief The records of a stage whose data are @p Data, of one channel. */
template<typename T, typename Data>
struct stage_records {
    using type = StageRecord<T>; ///< One
};

/** @brief Of several, by the data of each: none for one that goes through as it is, NoPart. */
template<typename T, typename Index, typename... V>
struct stage_records<T, ChannelSlots<Index, V...>> {
    using type = ChannelValues<damp::conditional_t<damp::is_same_v<V, NoPart>, NoPart, StageRecord<T>>...>; ///< One each
};

/**
 * @brief A law, a stage on each of its commands, and the limits after it: the tick after the law, the handover, and the
 *        reports, each channel's by the operator's own functions (Series, ActuatorMap)
 *
 * The law is told of all its commands at once, by one back_calculate, so what a cut on one of them does to an
 * integrator that several share is the law's own map. A channel that goes through as it is (design::Through) has no
 * record, and the law is told of it as without the operator.
 *
 * @tparam Op     The operator, with, private and this class its friend, for the I-th channel:
 *                - `ahead<I>(asked)`: the input for the law's command, before the limits
 *                - `behind<I>(u, held)`: the law's command that holds the input at @p u, @p held inside the limits
 *                - `told<I>(u_sat, u_ff)`: what the law is told of the input that the plant received
 *                - `start<I>(asked)`: the input at the law's command at rest
 * @tparam Data   What the stage reads of its design, as its Set holds it: a ChannelValues on a law with several commands, in which
 *                a NoPart is a channel that goes through as it is, for which none of the four is called
 */
template<typename Op, typename T, typename Store, size_t N, typename Data>
class StagedComposite : public ClampedComposite<Op, T, Store, N> {
    using Clamped = ClampedComposite<Op, T, Store, N>;
    friend Clamped; // report() and rest()
    using Channels = damp::make_index_sequence<Clamped::kCommands>;

    static constexpr bool kOne = Clamped::kCommands == 1; ///< The law has one command, a number

    [[no_unique_address]] stage_records<T, Data>::type records_{}; ///< Each channel's last command

public:
    using Command = Clamped::Command;
    using Clamped::Clamped;
    using Clamped::law;

protected:
    using Clamped::cmd_;
    using Clamped::pending_;
    using Given = Clamped::Given;

    /** @brief The @p I-th channel goes through as it is. */
    template<size_t I>
    static constexpr bool kPasses = damp::is_same_v<damp::remove_cvref_t<decltype(at_channel<I>(damp::declval<const Data&>()))>, NoPart>;

    /** @brief The @p I-th channel's record. */
    template<size_t I>
    [[nodiscard]] constexpr decltype(auto) record() {
        return at_channel<I>(records_);
    }

    /** @brief The law's command @p asked through the stage: the input before the limits. */
    [[nodiscard]] constexpr Command staged(Given asked) {
        if constexpr (kOne) {
            return op().template ahead<0>(asked);
        } else {
            return each_ahead(asked, Channels{});
        }
    }

    /** @brief The law's command that holds the input at @p u, inside the limits: what the law tracks. */
    [[nodiscard]] constexpr Command holding(Given u) {
        if constexpr (kOne) {
            return op().template behind<0>(u, cmd_.saturate(u));
        } else {
            return each_behind(u, cmd_.saturate(u), Channels{});
        }
    }

    /** @brief The rest of a track: the plant got @p u, not the command @p asked that the law tracked. */
    constexpr void handed_over(Given u, Given asked) {
        cmd_.hand_over(u);
        if constexpr (kOne) {
            static_cast<void>(asked);
            pending_ = true;
        } else {
            report_tracked(u, asked, Channels{}); // told now, as a channel that goes through keeps no record of it
        }
    }

    /** @brief The record of a law that has run no tick: the input at rest, on 0 or the operating point's u. */
    constexpr void rest() {
        if constexpr (kOne) {
            cmd_.hand_over(op().template start<0>(this->absolute(T{0})));
        } else {
            cmd_.hand_over(each_start(Channels{}));
        }
    }

private:
    [[nodiscard]] constexpr Op& op() { return static_cast<Op&>(*this); }

    /** @brief The law is told that the plant received @p u_sat, @p u_ff of it added after the operator: of all its commands at once. */
    constexpr void report(Given u_sat, Given u_ff) {
        if constexpr (kOne) {
            const Told<T> told = op().template told<0>(u_sat, u_ff);
            law().back_calculate(told.u_sat, told.u_ff);
        } else {
            report_each(u_sat, u_ff, Channels{});
        }
    }

    /** @brief ahead of the @p I-th channel. */
    template<size_t I>
    [[nodiscard]] constexpr T one_ahead(T asked) {
        if constexpr (kPasses<I>) {
            return asked;
        } else {
            return op().template ahead<I>(asked);
        }
    }

    /** @brief behind of the @p I-th channel. */
    template<size_t I>
    [[nodiscard]] constexpr T one_behind(T u, T held) {
        if constexpr (kPasses<I>) {
            static_cast<void>(u);
            return held;
        } else {
            return op().template behind<I>(u, held);
        }
    }

    /** @brief told of the @p I-th channel. */
    template<size_t I>
    [[nodiscard]] constexpr Told<T> one_told(T u_sat, T u_ff) {
        if constexpr (kPasses<I>) {
            return {.u_sat = u_sat, .u_ff = u_ff};
        } else {
            return op().template told<I>(u_sat, u_ff);
        }
    }

    /** @brief What the law is told of the @p I-th channel after it tracked @p asked and the plant got @p u: that it asked for no more. */
    template<size_t I>
    [[nodiscard]] constexpr Told<T> one_tracked(T u, T asked) {
        if constexpr (kPasses<I>) {
            return {.u_sat = u, .u_ff = u - asked};
        } else {
            static_cast<void>(asked); // the stage's record has it
            return op().template told<I>(u, T{0});
        }
    }

    /** @brief start of the @p I-th channel. */
    template<size_t I>
    [[nodiscard]] constexpr T one_start(T asked) {
        if constexpr (kPasses<I>) {
            return asked;
        } else {
            return op().template start<I>(asked);
        }
    }

    /** @brief Each channel's ahead. */
    template<size_t... I>
    [[nodiscard]] constexpr Command each_ahead(const Command& asked, damp::index_sequence<I...> /*channels*/) {
        return Command{one_ahead<I>(asked(I))...};
    }
    /** @brief Each channel's behind. */
    template<size_t... I>
    [[nodiscard]] constexpr Command each_behind(const Command& u, const Command& held, damp::index_sequence<I...> /*channels*/) {
        return Command{one_behind<I>(u(I), held(I))...};
    }
    /** @brief Each channel's start. */
    template<size_t... I>
    [[nodiscard]] constexpr Command each_start(damp::index_sequence<I...> /*channels*/) {
        return Command{one_start<I>(this->template absolute<I>(T{0}))...};
    }
    /** @brief Each channel's told. */
    template<size_t... I>
    constexpr void report_each(const Command& u_sat, const Command& u_ff, damp::index_sequence<I...> /*channels*/) {
        const damp::array<Told<T>, sizeof...(I)> told{one_told<I>(u_sat(I), u_ff(I))...};
        law().back_calculate(Command{told[I].u_sat...}, Command{told[I].u_ff...});
    }
    /** @brief Each channel's one_tracked. */
    template<size_t... I>
    constexpr void report_tracked(const Command& u, const Command& asked, damp::index_sequence<I...> /*channels*/) {
        const damp::array<Told<T>, sizeof...(I)> told{one_tracked<I>(u(I), asked(I))...};
        law().back_calculate(Command{told[I].u_sat...}, Command{told[I].u_ff...});
    }
};

/** @brief A cascade's design (design::cascade): its outer law, its inner law, and the ticks between them. */
template<typename R>
concept cascade_design = requires(const R& r) { R::parts; r.outer; r.inner; r.inner_ticks; };

/** @brief An explicit MPC's design, which holds the online one it solves. */
template<typename R>
concept explicit_design = requires(const R& r) { r.regions; r.mpc.mpc; };

/** @brief The law's design @p r that holds the operating point its reference is about: a composite's law's, a cascade's outer law's, a table's first, a Smith predictor's PID, or itself. */
template<typename R>
[[nodiscard]] constexpr const auto& point_design(const R& r) {
    if constexpr (requires { R::parts; r.law; }) {
        return point_design(r.law);
    } else if constexpr (cascade_design<R>) {
        return point_design(r.outer);
    } else if constexpr (explicit_design<R>) {
        return r.mpc;
    } else if constexpr (requires { r.designs[0]; }) {
        return point_design(r.designs[0]);
    } else if constexpr (requires { r.pid; }) {
        return r.pid;
    } else {
        return r;
    }
}

/** @brief The references the law of the design @p R takes: an LQ law's or an MPC's kReferences, a table's its designs', 1 for a SISO law's, and 0 for anything else. */
template<typename R>
inline constexpr size_t references_of = [] {
    if constexpr (requires { R::kReferences; }) {
        return R::kReferences;
    } else if constexpr (explicit_design<R>) {
        return references_of<damp::remove_cvref_t<decltype(damp::declval<const R&>().mpc)>>;
    } else if constexpr (requires(const R& r) { r.designs[0]; }) {
        return references_of<damp::remove_cvref_t<decltype(damp::declval<const R&>().designs[0])>>;
    } else if constexpr (requires { typename law_dense<design_type<R>, double>::type; }) {
        return SisoController<typename law_dense<design_type<R>, double>::type, double> ? size_t{1} : size_t{0};
    } else {
        return size_t{0};
    }
}();

/** @brief A disturbance observer's design: its step(y, u) takes two numbers as a law's does, and is no law's. */
template<typename R>
concept observer_design = requires(const R& r) { r.pn_num; r.q_step; r.limits.disturbance; };

/** @brief Whether the design @p R is of a law with its actuator's map after it (design::actuator_map), a prefilter ahead of the two or none: its command is in the actuator's unit. */
template<typename R>
inline constexpr bool has_actuator_map = [] {
    if constexpr (requires(const R& r) { R::parts; r.map; }) {
        return true;
    } else if constexpr (cascade_design<R>) {
        return has_actuator_map<damp::remove_cvref_t<decltype(damp::declval<const R&>().inner)>>; // the command is the inner law's
    } else if constexpr (requires(const R& r) { R::parts; r.law; }) {
        return has_actuator_map<damp::remove_cvref_t<decltype(damp::declval<const R&>().law)>>;
    } else {
        return false;
    }
}();

/** @brief Whether the design @p R is of a law with one command: its back_calculate takes a number, and it is no observer. A law with its actuator's map has none to give (has_actuator_map). */
template<typename R>
inline constexpr bool one_command = [] {
    if constexpr (has_actuator_map<R>) {
        return false;
    } else if constexpr (requires(const R& r) { R::parts; r.law; }) {
        return one_command<damp::remove_cvref_t<decltype(damp::declval<const R&>().law)>>; // a composite's is its law's
    } else if constexpr (observer_design<R>) {
        return false;
    } else if constexpr (requires { typename law_dense<design_type<R>, double>::type; }) {
        return requires(typename law_dense<design_type<R>, double>::type& law, double u) { law.back_calculate(u, u); };
    } else {
        return false;
    }
}();

/** @brief The commands the law of the design @p R gives: 1 for one whose back_calculate takes a number, a law with its actuator's map too, as many as its Command holds for another, and 0 for what is no law, an add-on or a filter, which tells no limit on its command. */
template<typename R>
inline constexpr size_t commands_of = [] {
    if constexpr (observer_design<R> || requires(const R& r) { r.gains.lead_samples; }) {
        return size_t{0}; // a repetitive controller, an add-on whose buffer needs the design itself
    } else if constexpr (requires { typename law_dense<design_type<R>, double>::type; }) {
        using Runtime = law_dense<design_type<R>, double>::type;
        return ReadsLimits<Runtime> ? commands_given<Runtime, double> : size_t{0};
    } else {
        return size_t{0};
    }
}();

/** @brief The map from the plant's y to the references of the law's design @p r: an LQ law's or an MPC's, or 1; no column on a design about no point. */
template<typename R>
[[nodiscard]] constexpr auto reference_from_y(const R& r) {
    if constexpr (requires { r.reference_map(0, 0); r.operating_point.y(0); }) {
        return r.reference_map;
    } else if constexpr (siso_about_point<R>) {
        return Matrix<1, 1, damp::remove_cvref_t<decltype(r.operating_point.y(0))>>::identity();
    } else {
        return NoPart{};
    }
}

/** @brief Whether the law's design @p R is about an operating point its reference has a value at. */
template<typename R>
inline constexpr bool reference_about_point = !damp::is_same_v<decltype(reference_from_y(point_design(damp::declval<const R&>()))), NoPart>;

/**
 * @brief The references at the operating point of a law about one, which an operator on them takes them less, and the
 *        map that moves them with the point (Prefilter, Feedforward)
 *
 * @tparam NR The references: with one, `rest` is a number
 * @tparam NY The plant's outputs
 */
template<typename T, size_t NR, size_t NY, Checked C = Checked::at_run_time>
struct PointReference {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    Matrix<NR, NY, T> from_y{}; ///< The references' outputs in y
    reported_t<NR, T> rest{};   ///< The references at the point: from_y·y_op

    /** @brief The set of the design @p res: nullopt for a point that is not finite in T. */
    template<typename R>
    [[nodiscard]] static constexpr damp::optional<PointReference> of(const R& res) {
        const auto&    at = point_design(res);
        PointReference set{.from_y = damp::as<T>(reference_from_y(at))};
        set.move_to(damp::as<T>(at.operating_point.y));
        bool finite = true;
        for (size_t i = 0; i < NR; ++i) {
            finite = finite && damp::isfinite(ColVec<NR, T>(set.rest)(i));
        }
        return finite ? damp::optional{set} : damp::nullopt;
    }

    /** @brief The references at the point whose outputs are @p y. */
    constexpr void move_to(const ColVec<NY, T>& y) {
        if constexpr (NR == 1) {
            rest = ColVec<1, T>(from_y * y)(0);
        } else {
            rest = ColVec<NR, T>(from_y * y);
        }
    }
};

/** @brief The references at the point of the law's design @p R: none about no point. */
template<typename R, typename T, Checked C = Checked::at_run_time>
struct point_reference_set {
    using type = NoOperatorData<T, C>; ///< Nothing
};

/** @brief About one: its PointReference. */
template<typename R, typename T, Checked C>
    requires reference_about_point<R>
struct point_reference_set<R, T, C> {
    using Map = decltype(reference_from_y(point_design(damp::declval<const R&>()))); ///< From y to the references
    using type = PointReference<T, Map::rows(), Map::cols(), C>;                     ///< The set
};

/** @brief point_reference_set's type. */
template<typename R, typename T, Checked C = Checked::at_run_time>
using point_reference_t = point_reference_set<R, T, C>::type;

} // namespace detail

namespace design::detail {
using ::damp::detail::cascade_design;
using ::damp::detail::commands_of;
using ::damp::detail::design_alone;
using ::damp::detail::design_alone_t;
using ::damp::detail::design_type;
using ::damp::detail::explicit_design;
using ::damp::detail::has_actuator_map;
using ::damp::detail::law_dense;
using ::damp::detail::NoPart;
using ::damp::detail::observer_design;
using ::damp::detail::one_command;
using ::damp::detail::point_design;
using ::damp::detail::reference_about_point;
using ::damp::detail::reference_from_y;
using ::damp::detail::references_of;
using ::damp::detail::set_composite_status;
using ::damp::detail::siso_about_point;

/** @brief The sample period of the design @p r: an MPC's its QP's, an explicit MPC's its online design's, a filter's its model's, and a table's its designs'. */
template<typename R>
[[nodiscard]] constexpr auto law_period(const R& r) {
    if constexpr (requires { r.Ts; }) {
        return r.Ts;
    } else if constexpr (explicit_design<R>) {
        return law_period(r.mpc);
    } else if constexpr (requires { r.mpc.Ts; }) {
        return r.mpc.Ts;
    } else if constexpr (requires { r.sys.Ts; }) {
        return r.sys.Ts;
    } else {
        return law_period(r.designs[0]);
    }
}

/** @brief Refuses the law's design @p Inner where its actuator's map is on it already: the map goes last, and a composite after it would work in the actuator's unit. */
template<typename Inner>
constexpr void check_map_last() {
    static_assert(
        !has_actuator_map<Inner>,
        "Put design::actuator_map last: this law has its actuator's map on it already, so its command is in the actuator's unit. Give the map the law with its filter, "
        "its feedforward, or its terms, actuator_map(series(law, filter), ActuatorCurve{...}, ActuatorLimits{...})."
    );
}

/** @brief The compile-time check of the options of an operator on a law with @p N commands: a one-input law's (check_siso_options), or on several the kinds and one of each, as command_limits_of checks the entries. */
template<size_t N, typename Options, typename... Opts>
consteval void check_command_options() {
    if constexpr (N <= 1) {
        check_siso_options<Options, Opts...>();
    } else {
        Options::template check<Opts...>();
    }
}

/** @brief The limits among @p opts on @p N commands, in the scalar @p T: unbounded without one. */
template<size_t N, typename T, typename... Opts>
[[nodiscard]] constexpr CommandLimits<T, N> command_limits_of(const Opts&... opts) {
    if constexpr (N == 1) {
        return {.actuator = siso_actuator_limits_of<T>(opts...), .actuator_rate = siso_actuator_rate_limits_of<T>(opts...)};
    } else {
        return {.actuator = actuator_limits_of<N, T>(opts...), .actuator_rate = actuator_rate_limits_of<N, T>(opts...)};
    }
}

/** @brief The commands of the law's design @p R that an operator with limits after it works on: 1 for a law with one, as many as it has, and 0 for what is no law, or one with its actuator's map on it. */
template<typename R>
inline constexpr size_t stage_commands = one_command<R> ? size_t{1} : (has_actuator_map<R> ? size_t{0} : ((commands_of<R> > 1) ? commands_of<R> : size_t{0}));

/** @brief The scalar of the design @p R, its sample period's, which its runtime is deduced in. */
template<typename R>
using design_scalar_t = damp::remove_cvref_t<decltype(law_period(damp::declval<const R&>()))>;

/** @brief Whether the periods @p a and @p b [s] are one, to the rounding of the scalar with fewer digits: a filter may be designed in float beside a law in double. */
template<typename A, typename B>
[[nodiscard]] constexpr bool same_period(A a, B b) {
    using T = damp::conditional_t<(sizeof(A) < sizeof(B)), A, B>;
    const T first = static_cast<T>(a);
    const T second = static_cast<T>(b);
    return damp::abs(first - second) <= T{8} * eps<T>() * second;
}
} // namespace design::detail

} // namespace damp
