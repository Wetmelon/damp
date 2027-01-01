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

/** @brief The design @p r as a composite holds it, what a Law runs: without the margins it met, one designed with a Require. */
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

/** @brief A cascade's design (design::cascade): its outer law, its inner law, and the ticks between them. */
template<typename R>
concept cascade_design = requires(const R& r) { R::parts; r.outer; r.inner; r.inner_ticks; };

/** @brief The law's design @p r that holds the operating point its reference is about: a cascade's outer law's, a Smith predictor's PID, or itself. */
template<typename R>
[[nodiscard]] constexpr const auto& point_design(const R& r) {
    if constexpr (cascade_design<R>) {
        return point_design(r.outer);
    } else if constexpr (requires { r.pid; }) {
        return r.pid;
    } else {
        return r;
    }
}

/** @brief The references the law of the design @p R takes: an LQ law's or an MPC's kReferences, 1 for a SISO law's, and 0 for anything else. */
template<typename R>
inline constexpr size_t references_of = [] {
    if constexpr (requires { R::kReferences; }) {
        return R::kReferences;
    } else if constexpr (requires { typename law_dense<design_type<R>, double>::type; }) {
        return SISOController<typename law_dense<design_type<R>, double>::type, double> ? size_t{1} : size_t{0};
    } else {
        return size_t{0};
    }
}();

/** @brief A disturbance observer's design: its step(y, u) takes two numbers as a law's does, and is no law's. */
template<typename R>
concept observer_design = requires(const R& r) { r.pn_num; r.q_step; r.limits.disturbance; };

/** @brief The commands the law of the design @p R gives: 1 for one whose back_calculate takes a number, as many as its Command holds for another, and 0 for what is no law, an add-on or a filter, which tells no limit on its command. */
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

} // namespace detail

namespace design::detail {
using ::damp::detail::cascade_design;
using ::damp::detail::commands_of;
using ::damp::detail::design_alone;
using ::damp::detail::design_alone_t;
using ::damp::detail::design_type;
using ::damp::detail::law_dense;
using ::damp::detail::NoPart;
using ::damp::detail::point_design;
using ::damp::detail::reference_about_point;
using ::damp::detail::reference_from_y;
using ::damp::detail::references_of;
using ::damp::detail::set_composite_status;
using ::damp::detail::siso_about_point;

/** @brief The sample period of the design @p r: an MPC's its QP's, and a filter's its model's. */
template<typename R>
[[nodiscard]] constexpr auto law_period(const R& r) {
    if constexpr (requires { r.Ts; }) {
        return r.Ts;
    } else if constexpr (requires { r.mpc.Ts; }) {
        return r.mpc.Ts;
    } else {
        return r.sys.Ts;
    }
}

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
