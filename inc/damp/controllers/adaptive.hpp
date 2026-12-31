// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file adaptive.hpp
 * @brief Runs a law that designs itself again when its plant changes: design::adaptive → design::AdaptiveResult →
 *        Adaptive, whose set_plant(plant) calls your own design function on the new plant.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/law.hpp" // IWYU pragma: export

namespace damp {

namespace design {

/**
 * @brief Holds a law's design on its first plant, and the design function that `set_plant` calls again.
 *
 * It deploys as a `Law`, as the design on its own does.
 *
 * @tparam T      The design's scalar
 * @tparam Design The design on the first plant
 * @tparam F      The design function's type, a function object that holds nothing
 */
template<typename T, typename Design, typename F>
struct [[nodiscard]] AdaptiveResult {
    Design       law{};                                   ///< The design on the first plant, which the law starts on
    bool         success{false};                          ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< The first design's status

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Returns the design on @p plant, as `set_plant` makes it: its `status` says why a plant was refused, and
     *        `law.set_gains(kLoop.design_at(plant))` installs one made in a background task.
     */
    template<typename Plant>
    [[nodiscard]] static constexpr auto design_at(const Plant& plant) {
        return F{}(plant);
    }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        AdaptiveResult<U, damp::remove_cvref_t<decltype(damp::as<U>(law))>, F> out{.law = damp::as<U>(law)};
        out.success = success && out.law.success; // an MPC's Hessian may not factor in U
        out.status = success ? out.law.status : status;
        return out;
    }
};

namespace detail {

/** @brief Whether design::adaptive takes the design function @p F: a function object that holds nothing, as a lambda without a capture, so that the law's type says all of it. */
template<typename F>
inline constexpr bool design_function_holds_nothing = damp::is_empty_v<F>;

/** @brief Whether the law of the design @p Design takes another one while it runs, with set_gains(res). */
template<typename Design>
concept redesigned_law = requires(typename law_dense<design_type<Design>, double>::type& law, const Design& design) { law.set_gains(design); };

} // namespace detail

/**
 * @brief Designs a law that designs itself again when its plant changes, by a function from the plant to the design.
 *
 * Makes a controller that you can design again while it runs, for a plant that changes. You give the design as a
 * function of the plant, @p design_at. It is called once on the first plant, and again on each plant you give to
 * `set_plant(plant)`. The new design is installed as `set_gains(res)` installs one, so
 * the limits in force, the last command, the integrators, and a filter's estimate stay. A plant whose design
 * fails changes nothing, and the law runs on.
 *
 * It takes any design whose law has `set_gains(res)`: `design::mpc` (adaptive MPC), `design::state_feedback`,
 * `design::pid`, `design::adrc`, an estimator's (`design::kalman`, `design::observer`, `design::mhe`), or a composite of them. A
 * `Require` in your function holds on each plant: a design that misses it is refused.
 *
 * @code
 * constexpr double kTs = 1e-2; // [s]
 * static constexpr auto kLoop = design::adaptive(kPlant, [](const auto& plant) {
 *     return design::mpc<20, 5>(plant, kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.1}, design::ActuatorLimits{.lower = -3.0, .upper = 3.0}, design::TrackedOutputs{});
 * });
 *
 * static constinit Law<kLoop, float> law;
 * if (plant_moved) {
 *     if (!law.set_plant(estimated)) { … } // a StateSpace in float; refused: the last design runs on
 * }
 * const float u = law.step(r, x); // each period
 * @endcode
 *
 * The plant is whatever your function takes: a `StateSpace` identified at run time, a linearization, or a struct
 * of your own parameters, such as a mass and a friction, that the function makes the model from. The design runs
 * in the plant's scalar, so on a target give it one in `float`.
 *
 * The design runs inside `set_plant`, and it can take many ticks' time. `MPC::set_gains` lists what an MPC's
 * costs on a Cortex-M4F. Where it does not fit in a period, design in a background task,
 * `const auto next = kLoop.design_at(plant)`, and install it between ticks, `law.set_gains(next)`.
 *
 * For a plant that changes with a variable you measure, `design::schedule` makes the designs ahead.
 *
 * @par Errors
 * - Any status of the design on the first plant.
 *
 * @param plant     The first plant, which the law starts on, in the form that @p design_at takes.
 * @param design_at The design of a plant: a lambda without a capture, or another function object that holds nothing.
 * @return The design on the first plant and the function, an @ref AdaptiveResult.
 *
 * @note Compare with MATLAB®'s Adaptive MPC Controller block, and `mpcmoveAdaptive(mpcobj, x, plant, nominal, …)`.
 */
template<typename Plant, typename F>
[[nodiscard]] constexpr auto adaptive(const Plant& plant, const F& design_at) {
    constexpr bool kEmpty = detail::design_function_holds_nothing<F>;
    static_assert(
        kEmpty,
        "design::adaptive(plant, design_at) takes a design function that holds nothing, a lambda without a capture: what it needs is a constexpr it names. "
        "Wrap a function by its name, [](const auto& plant) { return my_design(plant); }."
    );
    using Design = detail::design_alone_t<damp::remove_cvref_t<decltype(design_at(plant))>>;
    constexpr bool kRedesigned = detail::redesigned_law<Design>;
    static_assert(
        kRedesigned,
        "design::adaptive(plant, design_at) takes a function that returns a design whose law takes another one while it runs, with set_gains(res): design::mpc, "
        "state_feedback, pid, adrc, kalman, observer, mhe, or another with a set_gains. An explicit MPC and a Smith predictor have none."
    );
    AdaptiveResult<detail::design_scalar_t<Design>, Design, F> out{};
    if constexpr (kEmpty && kRedesigned) {
        out.law = detail::design_alone(design_at(plant));
        out.success = out.law.success;
        out.status = out.law.status;
    }
    return out;
}

} // namespace design

/**
 * @brief Runs the law of `design::adaptive`, and designs it again on the plant given to `set_plant`.
 *
 * Every other member is the law's own: the tick, the limits, `track`, and the rest.
 *
 * | Member | What it is |
 * | --- | --- |
 * | `set_plant(plant)` | designs the law again on that plant, and installs the design; false, nothing changed, where it fails |
 * | `set_gains(res)` | installs a design made elsewhere, such as `kLoop.design_at(plant)` in a background task |
 *
 * `Law<kLoop, T>` holds its gains in RAM, dense, as any plant's design has to fit, and so do its `::Tunable` and
 * `::Dense`, which are the same.
 *
 * @see design::adaptive
 *
 * @tparam T    Scalar type, float or double
 * @tparam Live The law that runs: the design's `::Dense`
 * @tparam F    The design function's type
 */
template<typename T, typename Live, typename F>
class Adaptive : public Live {
public:
    /** @brief Constructs a law with no design: `valid()` is false until `set_plant` or `set_gains` gives it one. */
    constexpr Adaptive() = default;

    /** @brief Constructs the law from its design, in any scalar. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`. */
    template<typename U, typename Design>
    constexpr Adaptive(const design::AdaptiveResult<U, Design, F>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Live(detail::design_for<Live, T>(result.law)) {}

    /**
     * @brief Designs the law again on @p plant, with the function of `design::adaptive`, and installs the design from
     *        the next tick on.
     *
     * The limits in force and the law's memory stay, as on `set_gains(res)`.
     *
     * @param plant The plant, in any scalar, in a form the design function takes.
     * @return True when the new design is in force. False, with nothing changed, where the design fails on this plant
     *         or the law refuses it. `kLoop.design_at(plant).status` says why.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename Plant>
        requires requires(Live& law, const Plant& p) { law.set_gains(F{}(p)); }
    [[nodiscard]] constexpr bool set_plant(const Plant& plant) {
        return Live::set_gains(F{}(plant));
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T, typename Design, typename F>
Adaptive(const design::AdaptiveResult<T, Design, F>&) -> Adaptive<T, typename detail::law_dense<detail::design_type<Design>, T>::type, F>;

namespace detail {

/** @brief An adaptive design deploys as Adaptive on its law's ::Dense, on every spelling: another plant's design has any structure. */
template<typename U, typename Design, typename F>
struct law_family<design::AdaptiveResult<U, Design, F>> {
    static constexpr bool refused_by_scalar = true; ///< `.as<T>()` refuses what the law's own does, as an MPC's Hessian that does not factor in T

    template<const auto& Res, typename T>
    using dense = Adaptive<T, typename law_dense<design_type<Design>, T>::type, F>; ///< The law
    template<const auto& Res, typename T>
    using tunable = dense<Res, T>; ///< The same
    template<const auto& Res, typename T>
    using constant = dense<Res, T>; ///< The same
};

} // namespace detail

} // namespace damp
