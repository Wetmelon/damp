// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file sweep.hpp
 * @brief Runs one SIL over many cases: the corners of a tolerance table, hardware variants, or operating points.
 *
 * A sweep is a list of named cases and a function that runs one and returns its measures:
 * `sim::sweep` runs them all, and `Sweep::worst` names the case with the largest of a measure, so
 * a SIL fails on the worst corner by name.
 *
 * @code
 * // run(m): a SIL of the loop on the motor m; check(ok, claim): prints FAIL: and the claim when ok is false
 * struct Motor { double K; double tau; };
 * const Motor nominal{.K = 2.0, .tau = 0.5};
 * const auto  motors = sim::corners(nominal, {
 *     sim::Tolerance{.name = "K", .field = &Motor::K, .lower = -0.2, .upper = 0.2},
 *     sim::Tolerance{.name = "tau", .field = &Motor::tau, .lower = -0.3, .upper = 0.1},
 * });
 * const auto result = sim::sweep(motors, [](const Motor& m) { return analysis::step_info(run(m), 0, {0.0, 1.0}, 50.0); });
 * const auto worst = result.worst([](const auto& info) { return info.overshoot; });
 * // worst->name: "K +20 %, tau -30 %"
 * check(worst && worst->value.overshoot < 10.0, "the worst corner overshoots under 10 %");
 * @endcode
 *
 * The cases need not come from a table: operating points, references, or tilts are cases with a name
 * each. Variants whose designs differ are different types, one `Law<kRes, T>` each, so they are a
 * call per variant, and their results make the Sweep's cases (examples/control/pid).
 *
 * A run starts from a law of its own, constructed in it: one that keeps its memory, its run-time gains, or its
 * limits from the last case makes the cases depend on their order.
 */

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/simulation/noise.hpp"

namespace damp::sim {

/** @brief Holds a value with a name: a plant of a sweep, its measures, or a run on a figure. */
template<typename P>
struct Case {
    std::string name{};  ///< Its name
    P           value{}; ///< The value
};

/** @brief Varies a parameter of a plant about its nominal value, its ends relative to it. */
template<typename P, typename T = double>
struct Tolerance {
    std::string name{};    ///< The parameter's name, for the cases' names
    T P::* field{nullptr}; ///< The parameter, a member of the plant's struct: `&Motor::K`
    T      lower{0};       ///< The lowest it goes, relative to its nominal value: −0.2 for −20 % (default 0)
    T      upper{0};       ///< The highest it goes, relative to its nominal value: 0.2 for +20 % (default 0)
};

namespace detail {

/** @brief "K +20 %": @p t's parameter @p change away from nominal. */
template<typename P, typename T>
[[nodiscard]] std::string change_name(const Tolerance<P, T>& t, T change) {
    const double tenths = damp::nearbyint(1000.0 * static_cast<double>(damp::abs(change)));
    const auto   whole = static_cast<unsigned long long>(tenths);
    const auto   digit = whole % 10U;
    return t.name + ((change < T{0}) ? " -" : " +") + std::to_string(whole / 10U) + ((digit != 0U) ? "." + std::to_string(digit) : "") + " %";
}

/** @brief @p nominal with each parameter of @p tolerances changed by what @p change gives it, named after the changes. */
template<typename P, typename T, std::size_t N, typename Change>
[[nodiscard]] Case<P> varied(const P& nominal, const Tolerance<P, T> (&tolerances)[N], Change&& change) {
    Case<P> out{.value = nominal};
    for (std::size_t i = 0; i < N; ++i) {
        const Tolerance<P, T>& t = tolerances[i];
        const T                by = change(i);
        out.value.*(t.field) = nominal.*(t.field) * (T{1} + by);
        out.name += ((i == 0) ? "" : ", ") + change_name(t, by);
    }
    return out;
}

} // namespace detail

/**
 * @brief Returns the 2ⁿ corner plants of a table of n tolerances, every parameter at one end or the other.
 *
 * Each is named after its changes, "K +20 %, tau -30 %". The nominal plant is not among them. A
 * closed loop's worst case need not be at a corner; `samples` looks inside the box. More than 16
 * tolerances, past 65 536 corners, do not compile: sample those.
 *
 * @param nominal    The nominal plant, a struct of parameters
 * @param tolerances The parameters that vary, written in the call or a C array: `const Tolerance<Motor> table[]{…}`
 */
template<typename P, typename T, std::size_t N>
[[nodiscard]] std::vector<Case<P>> corners(const P& nominal, const Tolerance<P, T> (&tolerances)[N]) {
    static_assert(N <= 16, "corners runs 2^n plants, at most 16 tolerances: draw from a larger table with sim::samples.");
    std::vector<Case<P>> out;
    for (std::size_t corner = 0; corner < (std::size_t{1} << N); ++corner) {
        out.push_back(detail::varied(nominal, tolerances, [&](std::size_t i) {
            return (((corner >> i) & 1U) != 0U) ? tolerances[i].upper : tolerances[i].lower;
        }));
    }
    return out;
}

/**
 * @brief Returns seeded samples of a table of tolerances, each parameter uniform between its ends and independent of the others.
 *
 * @param nominal    The nominal plant, a struct of parameters
 * @param tolerances The parameters that vary, written in the call or a C array
 * @param count      How many plants to draw
 * @param seed       The draws' seed
 */
template<typename P, typename T, std::size_t N>
[[nodiscard]] std::vector<Case<P>> samples(const P& nominal, const Tolerance<P, T> (&tolerances)[N], std::size_t count, std::uint64_t seed) {
    std::vector<Case<P>> out;
    RandomSource         rng(seed);
    for (std::size_t k = 0; k < count; ++k) {
        out.push_back(detail::varied(nominal, tolerances, [&](std::size_t i) {
            return static_cast<T>(rng.uniform(static_cast<double>(tolerances[i].lower), static_cast<double>(tolerances[i].upper)));
        }));
    }
    return out;
}

/** @brief Holds the measures of each case of a sweep, named as the cases are. */
template<typename M>
struct [[nodiscard]] Sweep {
    std::vector<Case<M>> cases{}; ///< Each case's measures, in the order they ran

    /**
     * @brief Returns the case with the largest @p measure, one that is not finite counting as the largest.
     * @param measure M → number, or a pointer to a member of M
     * @return The case, its name, and all its measures; nullopt from an empty sweep, so a SIL that checks it fails where nothing ran
     */
    template<typename F>
    [[nodiscard]] damp::optional<Case<M>> worst(F&& measure) const {
        const Case<M>* found = nullptr;
        for (const Case<M>& c : cases) {
            if (!damp::isfinite(std::invoke(measure, c.value))) {
                return c;
            }
            if (found == nullptr || std::invoke(measure, c.value) > std::invoke(measure, found->value)) {
                found = &c;
            }
        }
        return (found != nullptr) ? damp::optional<Case<M>>{*found} : damp::nullopt;
    }
};

/**
 * @brief Runs @p run on every case and keeps what it returns, named.
 *
 * @param cases The cases: corners, samples, or a list of your own
 * @param run   P → its measures: a StepInfo, a struct of your own, or the whole SimulationResult, whose
 *              cases plot::plot_simulation draws as a family
 */
template<typename P, typename Run>
[[nodiscard]] auto sweep(const std::vector<Case<P>>& cases, Run&& run) {
    Sweep<damp::remove_cvref_t<std::invoke_result_t<Run&, const P&>>> out;
    out.cases.reserve(cases.size());
    for (const Case<P>& c : cases) {
        out.cases.push_back({.name = c.name, .value = run(c.value)});
    }
    return out;
}

} // namespace damp::sim
