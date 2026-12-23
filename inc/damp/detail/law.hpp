// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/law.hpp"

/**
 * @file law.hpp
 * @brief What Law<kRes, T> is built from, for every family: the optional members (maybe, Off), a
 *        value held or a constant of the type (HeldValue, TypeConstant), the validity flag, the
 *        design a Law runs (design_t, design_for), and the Law on constants, on members, and of a
 *        design made at start-up. Law itself is damp/law.hpp.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {
namespace detail {

/**
 * @brief An absent optional feature: an empty type, so a `[[no_unique_address]]` member of it takes
 *        no storage. The slot is the unique tag, a value of an enum the family declares in its own
 *        header (PidSlot, LqSlot, …), so a new family adds no value here. Two Off of the same slot
 *        must not be members of one object.
 */
template<auto Slot>
struct Off {};

/**
 * @brief Feature when @p present, else Off<slot> (no storage under `[[no_unique_address]]`).
 *
 * Alias the result (`using HeldY = maybe<…>`) so the member declaration is the short name.
 */
template<bool present, typename Feature, auto slot>
using maybe = damp::conditional_t<present, Feature, Off<slot>>;

/**
 * @brief A value a store holds as a member, which a set_gains or a redesign replaces: read with
 *        value(), as a constant of the type (TypeConstant) is, so the code that reads it has no
 *        branch on where it lives
 *
 * A store names one such slot per value (HeldGains' `TrackingTime<T>`, and LqStore's, a
 * TypeConstant on a `constexpr` design's Law), as it names a store type per matrix.
 */
template<typename V>
struct HeldValue {
    static constexpr bool constant = false; ///< A member: set() replaces it

    /** @brief Zero, the value's type's. */
    constexpr HeldValue() = default;

    /** @brief @p v. */
    constexpr explicit HeldValue(const V& v) : held_(v) {}

    /** @brief The value. */
    [[nodiscard]] constexpr const V& value() const { return held_; }

    /** @brief Hold @p v from now on. */
    constexpr void set(const V& v) { held_ = v; }

private:
    V held_{}; ///< The value
};

/**
 * @brief A constant of the type, @p V, a `constexpr` design's: read with value(), as HeldValue is,
 *        and empty, so a `[[no_unique_address]]` member of it takes no storage
 *
 * @p V has static storage (a constant of a store, as ConstMatrix's matrix is), so two values are
 * two types, and two slots of one object never share one.
 */
template<const auto& V>
struct TypeConstant {
    static constexpr bool constant = true; ///< The type's: nothing replaces it, and a choice on it is made at compile time

    /** @brief The value. */
    [[nodiscard]] static constexpr const auto& value() { return V; }
};

/**
 * @brief Where a law's design is checked: at run time, which its runtime keeps the answer of, or
 *        where its Law is declared, a `constexpr` design's, whose valid() is the constant true
 */
enum class Checked : uint8_t {
    at_run_time,    ///< The runtime checks its design and keeps the answer: valid() reports it
    where_declared, ///< A `constexpr` design's Law<kRes, T> or ::Tunable: a failed design does not compile
};

/**
 * @brief Whether a law runs, as its tick tests it: a flag the runtime sets from its design, or,
 *        checked where declared (@p C), always true in no storage and no code
 *
 * The runtime checks its design at run time and keeps the answer: valid() reports it and the tick
 * returns 0 when it is false. It starts false: a runtime default-constructed has no design to run
 * until one is assigned, or a set_gains installs everything it runs on. A `constexpr` design's
 * Law<kRes, T> and ::Tunable are checked where they are declared, a failed design not compiling,
 * so their flag is the constant true and the tick's test folds away. It reads and assigns as the
 * bool it stands for.
 */
template<Checked C>
struct Validity {
    bool value{false}; ///< Whether the law runs

    /** @brief The flag at @p runs. */
    constexpr explicit Validity(bool runs = false) : value(runs) {}

    /** @brief Set to @p runs. */
    constexpr Validity& operator=(bool runs) {
        value = runs;
        return *this;
    }

    /** @brief Whether the law runs. */
    constexpr operator bool() const { return value; } // NOLINT(google-explicit-constructor, hicpp-explicit-conversions): it reads as the bool it stands for
};

/** @brief A `constexpr` design's: always true, no storage. */
template<>
struct Validity<Checked::where_declared> {
    /** @brief Checked where the law is declared: nothing to keep. */
    constexpr explicit Validity(bool /*runs*/ = false) {}

    /** @brief Nothing to set: the design was checked where the law is declared. */
    constexpr Validity& operator=(bool /*runs*/) { return *this; }

    /** @brief True. */
    constexpr operator bool() const { return true; } // NOLINT(google-explicit-constructor, hicpp-explicit-conversions): it reads as the bool it stands for
};

/** @brief A design that says what period it is for: its Ts, or its model's (a filter's design). */
template<typename Result>
concept periodic_design = requires(const Result& d) { d.Ts; } || requires(const Result& d) { d.sys.Ts; };

/** @brief [s] The period the design @p design is for, in the scalar @p T. */
template<typename T, periodic_design Result>
[[nodiscard]] constexpr T design_period(const Result& design) {
    if constexpr (requires { design.Ts; }) {
        return static_cast<T>(design.Ts);
    } else {
        return static_cast<T>(design.sys.Ts);
    }
}

/** @brief What a redesign is to the runtime its set_gains(res) was called on (redesign_on). */
enum class Redesign : uint8_t {
    refused, ///< Not one it runs: nothing changed
    started, ///< The runtime had no design, and runs on this one now
    retunes, ///< It runs already, and this is for its period: set_gains(res) installs the gains
};

/**
 * @brief The rule of every set_gains(res), before a gain is installed
 *
 * A runtime that is not valid() has no limits and no memory to keep: it starts on the design, as one
 * built from it, its limits and its period included. A running one keeps both, so it takes only a
 * design for the period it runs at: its memory is in samples, and what ticks it does not change.
 * @return refused, nothing changed, for a failed design, one the runtime is not valid() on, one for
 *         another sample_time() than a running one's, where the design has a period, or one in another
 *         frame() than a running one's, where the runtime has a navigation frame
 */
template<typename Runtime, typename Result>
[[nodiscard]] constexpr Redesign redesign_on(Runtime& runtime, const Result& design) {
    if (!design.success) {
        return Redesign::refused;
    }
    if (!runtime.valid()) {
        const Runtime started{design};
        if (!started.valid()) {
            return Redesign::refused;
        }
        runtime = started;
        return Redesign::started;
    }
    if constexpr (periodic_design<Result>) {
        if (design_period<decltype(runtime.sample_time())>(design) != runtime.sample_time()) {
            return Redesign::refused;
        }
    }
    if constexpr (requires { design.frame == runtime.frame(); }) {
        if (design.frame != runtime.frame()) {
            return Redesign::refused;
        }
    }
    return Redesign::retunes;
}

/**
 * @brief set_gains(res) of a runtime that set_gains(g) retunes: the gains of @p design, in the
 *        runtime's scalar, by the rule of redesign_on
 * @return false, nothing changed, for a design redesign_on refuses, or one set_gains(g) does
 */
template<typename Runtime, typename Result>
[[nodiscard]] constexpr bool install_redesign(Runtime& runtime, const Result& design) {
    const Redesign redesign = redesign_on(runtime, design);
    return (redesign == Redesign::retunes) ? runtime.set_gains(design.gains) : redesign == Redesign::started;
}

/**
 * @brief The initial value of a maybe<…> member or a slot `M`: @p value where it holds one (M is
 *        the value's type, or HeldValue of it), the empty Off or TypeConstant where it holds none.
 *        A member that starts at other than its type's zero (a setpoint weight at 1) is initialized
 *        with it.
 */
template<typename M, typename V>
[[nodiscard]] constexpr M held_or_off(V value) {
    if constexpr (damp::is_same_v<M, V>) {
        return value;
    } else if constexpr (damp::is_same_v<M, HeldValue<V>>) {
        return M{value};
    } else {
        static_cast<void>(value);
        return M{};
    }
}

/** @brief Entries @p I of @p in into @p out from @p Offset on, at constant indices. */
template<size_t Offset, size_t NOut, size_t NIn, typename T, size_t... I>
constexpr void put_entries_at(ColVec<NOut, T>& out, const ColVec<NIn, T>& in, damp::index_sequence<I...> /*entries*/) {
    ((out(Offset + I) = in(I)), ...);
}

/** @brief The first @p N entries of @p in into @p out from @p Offset on: at constant indices up to kConstantIndexEntries (core.hpp), a loop past it. */
template<size_t Offset, size_t N, size_t NOut, size_t NIn, typename T>
constexpr void put_entries(ColVec<NOut, T>& out, const ColVec<NIn, T>& in) {
    static_assert(Offset + N <= NOut && N <= NIn, "The entries fit both vectors.");
    if constexpr (NOut <= kConstantIndexEntries) {
        put_entries_at<Offset>(out, in, damp::make_index_sequence<N>{});
    } else {
        for (size_t i = 0; i < N; ++i) {
            out(Offset + i) = in(i);
        }
    }
}

/** @brief Entries @p I of @p in added to @p out's from @p Offset on, at constant indices. */
template<size_t Offset, size_t NOut, size_t NIn, typename T, size_t... I>
constexpr void add_entries_at(ColVec<NOut, T>& out, const ColVec<NIn, T>& in, damp::index_sequence<I...> /*entries*/) {
    ((out(Offset + I) += in(I)), ...);
}

/** @brief The first @p N entries of @p in added to @p out's from @p Offset on: at constant indices up to kConstantIndexEntries (core.hpp), a loop past it. */
template<size_t Offset, size_t N, size_t NOut, size_t NIn, typename T>
constexpr void add_entries(ColVec<NOut, T>& out, const ColVec<NIn, T>& in) {
    static_assert(Offset + N <= NOut && N <= NIn, "The entries fit both vectors.");
    if constexpr (NOut <= kConstantIndexEntries) {
        add_entries_at<Offset>(out, in, damp::make_index_sequence<N>{});
    } else {
        for (size_t i = 0; i < N; ++i) {
            out(Offset + i) += in(i);
        }
    }
}

/** @brief The law's state [x; xi] from the state @p x and the integrators @p tail. */
template<size_t NX, size_t NI, typename T>
constexpr ColVec<NX + NI, T> stacked(const ColVec<NX, T>& x, const ColVec<NI, T>& tail) {
    ColVec<NX + NI, T> z{};
    put_entries<0, NX>(z, x);
    put_entries<NX, NI>(z, tail);
    return z;
}

/** @brief What a law or an estimator reports of @p N entries, such as its command or its disturbance estimate: the number itself for one, else a ColVec. */
template<size_t N, typename T>
using reported_t = damp::conditional_t<N == 1, T, ColVec<N, T>>;

/** @brief The leading N entries of `z`: the plant part of a law's or a filter's state. */
template<size_t N, size_t M, typename T>
constexpr ColVec<N, T> leading(const ColVec<M, T>& z) {
    static_assert(N <= M, "The leading part is at most the whole vector.");
    ColVec<N, T> x{};
    put_entries<0, N>(x, z);
    return x;
}

/** @brief The design of type @p D known by its type alone, as an object to name where a family takes a design: what a design made at start-up gives, whose values no type can hold. */
template<typename D>
struct DesignType {};

/** @brief The one object of it. */
template<typename D>
inline constexpr DesignType<D> design_type{};

/** @brief The type of a design object: its own. */
template<typename R>
struct design_type_of {
    using type = R; ///< The type
};

/** @brief A DesignType's: the design it stands for. */
template<typename D>
struct design_type_of<DesignType<D>> {
    using type = D; ///< The type
};

/** @brief The type of the design @p Res that a Law runs, without its const: the result type its runtime is looked up by. */
template<const auto& Res>
using design_t = design_type_of<damp::remove_cvref_t<decltype(Res)>>::type;

/** @brief Whether a design's numbers can be part of a type: it is `constexpr`, not initialized at start-up. */
template<const auto& Res>
concept constant_design = requires { typename damp::bool_constant<(Res.success || true)>; }; // reads it: a discarded read would pass for any object

/**
 * @brief Whether the design @p Res a Law runs on constants succeeded: a failed one does not compile,
 *        and the first error names its status and what it means in words.
 *
 * The design is a template argument so that each refusal is a static_assert with its own message:
 * a status read at run time can only be named through the function a refusal calls
 * (refuse_failed_design), which a compiler reports after a "non-constant condition" error.
 */
template<const auto& Res>
[[nodiscard]] consteval bool constant_design_runs() {
    using enum design::DesignStatus;
    if constexpr (Res.success) {
        return true;
    } else if constexpr (Res.status == not_stabilizable) {
        static_assert(Res.success, "Law<kRes, T>: kRes failed, DesignStatus::not_stabilizable: (A, B) cannot be stabilized, or the closed loop failed its stability test.");
    } else if constexpr (Res.status == not_detectable) {
        static_assert(Res.success, "Law<kRes, T>: kRes failed, DesignStatus::not_detectable: (A, C) cannot be detected, or the model with its disturbance states cannot.");
    } else if constexpr (Res.status == not_converged) {
        static_assert(Res.success,
                      "Law<kRes, T>: kRes failed, DesignStatus::not_converged: an iteration cap was reached, "
                      "the Schur form did not split, or a result overflowed the scalar.");
    } else if constexpr (Res.status == singular) {
        static_assert(Res.success,
                      "Law<kRes, T>: kRes failed, DesignStatus::singular: B, R + B'SB or an innovation "
                      "covariance is rank-deficient, or the target has no unique steady state.");
    } else if constexpr (Res.status == bad_weights) {
        static_assert(Res.success,
                      "Law<kRes, T>: kRes failed, DesignStatus::bad_weights: a weight is not symmetric, Q or R is not positive semidefinite (R positive definite for a "
                      "continuous plant's gain), a weight or noise entry is not finite, or a BrysonWeights or IntegralAction tolerance is not finite and positive.");
    } else if constexpr (Res.status == not_placeable) {
        static_assert(Res.success, "Law<kRes, T>: kRes failed, DesignStatus::not_placeable: pole placement cannot assign the poles given.");
    } else if constexpr (Res.status == invalid_sample_time) {
        static_assert(Res.success,
                      "Law<kRes, T>: kRes failed, DesignStatus::invalid_sample_time: Ts is 0 or not finite, given with a discrete plant, or missing where the "
                      "design needs one. A continuous plant's design takes one, design::fn(plant, kTs, ...); a discrete plant's takes none.");
    } else if constexpr (Res.status == invalid_parameter) {
        static_assert(Res.success, "Law<kRes, T>: kRes failed, DesignStatus::invalid_parameter: a scalar input is outside its domain, or a limit is not a box.");
    } else if constexpr (Res.status == bad_index_lists) {
        static_assert(Res.success,
                      "Law<kRes, T>: kRes failed, DesignStatus::bad_index_lists: a list of indices (a TrackedOutputs, an .outputs, a limit's .states or .outputs, an "
                      "IntegralAction's .paired_inputs) lists an index the plant does not have, or one twice, or pairs an integrator with an input it does not move, "
                      "an IntegralAction's or a disturbance model's .outputs lists an output the TrackedOutputs does not, or both list the same one. Each lists its "
                      "own share of the tracked outputs: TrackedOutputs{{0, 1}}, IntegralAction{.Q = ..., .outputs = {0}}, InputDisturbance{{1}}. An IntegralAction "
                      "on every tracked output follows the TrackedOutputs' order, or leaves .outputs out.");
    } else if constexpr (Res.status == not_at_rest) {
        static_assert(Res.success,
                      "Law<kRes, T>: kRes failed, DesignStatus::not_at_rest: its plant is a linearization at a point where the model does not rest, f(x_op, "
                      "u_op) is not 0 (LinearizationResult::drift), and a law about it would hold a point the plant leaves. Linearize at the point "
                      "design::trim finds, design::linearize(f, h, design::trim(f, h, ...).operating_point). Where terms of f that cancel at the point round "
                      "past the bound, give linearize the drift you take for rest, design::RestTolerance{.drift = {...}}.");
    } else if constexpr (Res.status == output_offset) {
        static_assert(Res.success,
                      "Law<kRes, T>: kRes failed, DesignStatus::output_offset: its plant is a linearization without an OperatingPoint, at the origin and about no "
                      "point, whose output there, h(0, 0), is not 0 (LinearizationResult::reads_zero): a law about no point reads y as it is and would take that "
                      "offset for a deviation. Name the origin as the point: design::linearize(f, h, design::OperatingPoint{}).");
    } else if constexpr (Res.status == non_finite_model) {
        static_assert(Res.success,
                      "Law<kRes, T>: kRes failed, DesignStatus::non_finite_model: an entry of the plant (A, B, C, D, G, or H), of a "
                      "disturbance model's B_d or C_d, or of a measured disturbance's B_d is NaN or infinite.");
    } else if constexpr (Res.status == margins_not_met) {
        static_assert(Res.success,
                      "Law<kRes, T>: kRes failed, DesignStatus::margins_not_met: the loop misses a margin its design::Require asks for, on the plant "
                      "it was designed on. kRes.margins holds the margins found: retune for more margin, or relax the Require.");
    } else if constexpr (Res.status == not_schedulable) {
        static_assert(Res.success,
                      "Law<kRes, T>: kRes failed, DesignStatus::not_schedulable: the designs of the schedule differ in more than their gains (their Ts, "
                      "their limits, the outputs y_ref holds or their integrators read, or the outputs, states, and integer inputs an MPC's options list); failed_point names the "
                      "first that differs from point 0.");
    } else if constexpr (Res.status == bad_filter) {
        static_assert(Res.success,
                      "Law<kRes, T>: kRes failed, DesignStatus::bad_filter: a filter is not stable, or its gain at DC is not 1 ahead of a law "
                      "(design::prefilter), where it would scale the setpoint, or not above 0 after one (design::series), where a constant command would not reach the "
                      "plant: scale the filter's numerator to a gain of 1 at DC. Or a design::MeasurementFilter on an FOPDT blocks DC or leads, which no dead time stands for.");
    } else {
        static_assert(Res.success, "Law<kRes, T>: kRes failed.");
    }
    return true;
}

/**
 * @brief The status of the successful `constexpr` design @p Res in the scalar @p T: ok, or why its
 *        `.as<T>()` refuses it, as an MPC's and an MHE's can (converted_design_runs)
 *
 * In the design's own scalar nothing is converted, and nothing is computed.
 */
template<const auto& Res, typename T>
[[nodiscard]] consteval design::DesignStatus converted_status() {
    if constexpr (damp::is_same_v<damp::remove_cvref_t<decltype(damp::as<T>(Res))>, damp::remove_cvref_t<decltype(Res)>>) {
        return Res.status;
    } else {
        return damp::as<T>(Res).status;
    }
}

/**
 * @brief Whether the design @p Res a Law runs in @p T is still one there: a `constexpr` design that
 *        succeeded in its own scalar and that `.as<T>()` refuses does not compile
 */
template<const auto& Res, typename T>
[[nodiscard]] consteval bool converted_design_runs() {
    if constexpr (Res.success) { // a failed one has its own message (constant_design_runs)
        static_assert(converted_status<Res, T>() == design::DesignStatus::ok,
                      "Law<kRes, T>: kRes succeeded in its own scalar, and kRes.as<T>() refuses it, DesignStatus::singular: in T an MPC's Hessian does not "
                      "factor, or an MHE's arrival weight does not. Deploy it in the design's scalar, Law<kRes, double>, or design "
                      "a better conditioned one: an MPC with a larger .Rdu or a shorter horizon, an MHE with noise of its own on each of two states that move alike.");
    }
    return true;
}

/**
 * @brief Whether the Law of the design @p Res runs in @p T, for a runtime that keeps the design's data
 *        in members (MPC, MHE): a `constexpr` design only when it succeeded, in its own scalar and in
 *        @p T (one that did not does not compile, and the error names its status), one initialized at
 *        start-up always (valid() reports it).
 */
template<const auto& Res, typename T>
[[nodiscard]] consteval bool member_law_runs() {
    if constexpr (constant_design<Res>) {
        return constant_design_runs<Res>() && converted_design_runs<Res, T>();
    } else {
        return true;
    }
}

/** @brief Whether the design @p Res has a sample time to run at, T_s > 0: its own, or its model's for a filter; true for one that holds none. */
template<const auto& Res>
[[nodiscard]] consteval bool sampled_design() {
    if constexpr (requires { Res.Ts; }) {
        return Res.Ts > 0;
    } else if constexpr (requires { Res.sys.Ts; }) { // a filter's, whose model holds it
        return Res.sys.Ts > 0;
    } else {
        return true;
    }
}

/**
 * @brief Whether a Law can be declared on the design @p Res: one initialized at start-up always (its
 *        runtime checks it at run time), a `constexpr` one when it succeeded and has a sample time to
 *        run at. constant_design_checked refuses the others, each with its status's message.
 */
template<const auto& Res>
concept law_admissible = !constant_design<Res> || (Res.success && sampled_design<Res>());

/**
 * @brief Whether the design @p Res a Law is declared with runs: a `constexpr` one that failed, or
 *        has a Ts that is not positive, does not compile, and the error names its status; one
 *        initialized at start-up is checked by its runtime, at run time.
 */
template<const auto& Res>
[[nodiscard]] consteval bool constant_design_checked() {
    if constexpr (law_admissible<Res>) {
        return true;
    } else {
        static_assert(!Res.success || sampled_design<Res>(),
                      "Law<kRes, T>: kRes is a continuous design, with no sample time to run at (DesignStatus::invalid_sample_time). Design "
                      "it at one, design::fn(plant, kTs, ...) on the continuous plant, or on a plant discretized first.");
        return constant_design_runs<Res>();
    }
}

/**
 * @brief The design @p D without the rows of the limits it leaves out, `of(res)`: specialized by the
 *        results whose Law holds no row for them (an MPC's and an MHE's). One that bounds what the
 *        rows hold is refused, so a limit never leaves with its rows.
 */
template<typename D>
struct WithoutUnboundedRows;

/**
 * @brief The design @p res as its runtime @p Base takes it: itself, in the runtime's scalar @p T
 *        where that is what it is built from (an MPC), or that without the rows of the limits it
 *        leaves out, where the runtime holds none (an MPC's or an MHE's Law)
 */
template<typename Base, typename T, typename D>
[[nodiscard]] constexpr decltype(auto) design_for(const D& res) {
    if constexpr (damp::is_constructible_v<Base, const D&>) {
        return (res);
    } else if constexpr (damp::is_constructible_v<Base, decltype(damp::as<T>(res))>) {
        return damp::as<T>(res);
    } else {
        const auto scaled = damp::as<T>(res);
        return WithoutUnboundedRows<damp::remove_cvref_t<decltype(scaled)>>::of(scaled);
    }
}

/**
 * @brief Law<kRes, T> of a `constexpr` design, its base: @p Base, the family's runtime reading its
 *        gains and limits from constants of the type, built from @p Res, with nothing assigned to it
 *
 * @p Base reads its gains from the family's store on constants (ConstantGainSet, or for the matrix
 * families the design's nonzeros, ConstMatrix): they take no RAM, sit in flash and fold into the
 * tick, and its set_gains is absent because there is nothing to set. So are its limits, read with
 * limits() and with no set_limits (an MPC's, whose QP data are members, excepted). Its memory is
 * members. The design's checks are Law<kRes, T>'s own, which derives from it, so a failed design
 * does not compile.
 */
template<const auto& Res, typename Base, typename T>
struct ConstantLaw : Base {
    /** @brief The design's law: its gains and limits the type's, its memory members. */
    constexpr ConstantLaw() : Base{design_for<Base, T>(Res)} {}

    /** @brief There is nothing to replace: the gains and the limits are in the type. */
    template<typename Other>
        requires(!damp::is_base_of_v<ConstantLaw, damp::remove_cvref_t<Other>>)
    constexpr ConstantLaw& operator=(const Other& other) {
        static_assert(
            sizeof(Other) == 0,
            "This Law<kRes, T> holds its gains and limits as constants of the type, so there is nothing to replace. Law<kRes, T>::Tunable holds them as members and "
            "retunes them with set_gains and set_limits (an MPC's filter through its estimator); a member a redesign assigns is Law<kRes, T>::Dense law{kRes.as<T>()};"
        );
        static_cast<void>(other);
        return *this;
    }
};

/**
 * @brief Law<kRes, T> of a design made at start-up: refused where it is constructed, with a message
 *        that names `::Dense`, the runtime such a design runs as
 *
 * A design initialized when the program starts has no structure and no constants to fold, so the
 * Law, constant by default, has nothing to be: `Law<kRes, T>::Dense law{kRes.as<T>()};` deploys it.
 * The type itself forms, so `::Dense` (and an observer's `::Recursive`) can be named from it.
 *
 * @tparam Res     The design, initialized at start-up
 * @tparam Runtime The family's runtime on dense members, the design's `::Dense`
 */
template<const auto& Res, typename Runtime>
struct StartUpLaw {
    using Dense = Runtime; ///< The runtime a design made at start-up runs as: `Law<kRes, T>::Dense law{kRes.as<T>()};`

    /** @brief Refused: a design made at start-up deploys as its runtime, `::Dense`. */
    template<typename Unused = void>
    constexpr StartUpLaw() {
        static_assert(
            sizeof(Unused*) == 0,
            "Law<kRes, T>: kRes is initialized at start-up, so it has no structure or constants to fold into a Law. Deploy it as its runtime: "
            "Law<kRes, T>::Dense law{kRes.as<T>()};, or make kRes constexpr."
        );
    }
};

/**
 * @brief Law<kRes, T>::Tunable of a `constexpr` design: @p Base, the family's runtime on the
 *        design's structure with its values as members, built from @p Res, with nothing assigned to it
 *
 * @p Base holds what its design has (the terms, the nonzeros, the limits it gives) as members:
 * set_gains and set_limits retune them within that structure, and refuse a gain or a limit that
 * needs what the design left out. The design's checks are those of Law<kRes, T>, which naming
 * `Law<kRes, T>::Tunable` instantiates first, so a failed design does not compile. @p Extras are
 * the family's names beside the runtime's (law_extras).
 */
template<const auto& Res, typename Base, typename T, typename Extras>
struct TunableLaw : Base, Extras {
    /** @brief The design's law: its structure the type's, its gains, limits and memory members. */
    constexpr TunableLaw() : Base{design_for<Base, T>(Res)} {}

    /** @brief Nothing replaces the design's structure: new gains are a set_gains, new limits a set_limits. */
    template<typename Other>
        requires(!damp::is_same_v<damp::remove_cvref_t<Other>, TunableLaw>)
    constexpr TunableLaw& operator=(const Other& other) {
        static_assert(
            sizeof(Other) == 0,
            "This is Law<kRes, T>::Tunable, on the design's structure: retune it with set_gains and set_limits (an MPC's filter through its estimator), "
            "which keep it. A member a redesign assigns, or one that needs a term, a nonzero or a limit the design does not have, is "
            "Law<kRes, T>::Dense law{kRes.as<T>()};"
        );
        static_cast<void>(other);
        return *this;
    }
};

} // namespace detail

namespace design {
namespace detail {

/** @brief A design result holds an optional feature as a runtime does: maybe<present, Feature, its family's slot>. */
using ::damp::detail::maybe;
using ::damp::detail::stacked;

} // namespace detail
} // namespace design
} // namespace damp
