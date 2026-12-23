// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file poles.hpp
 * @brief Poles, the closed-loop poles a placed design takes in its spec's or rule's slot
 *        (design::state_feedback's gain, design::pid's rule on a first-order plant), and JordanPoles,
 *        the same with the Jordan structure given
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/math/complex.hpp"

namespace damp::design {

namespace detail {

/** @brief The scalar of a pole as written: a floating-point number is its own. */
template<typename P>
struct pole_scalar {
    using type = P; ///< The number's type
};

/** @brief A damp::complex: its parts'. */
template<typename U>
struct pole_scalar<damp::complex<U>> {
    using type = U; ///< The parts' type
};

/** @brief A list of poles in the scalar @p T, as the placement takes them. */
template<typename T, size_t N, typename U>
[[nodiscard]] constexpr damp::array<damp::complex<T>, N> pole_list(const damp::complex<U> (&poles)[N]) {
    damp::array<damp::complex<T>, N> out{};
    for (size_t i = 0; i < N; ++i) {
        out[i] = damp::complex<T>(poles[i]);
    }
    return out;
}

} // namespace detail

/**
 * @struct Poles
 * @brief Places the closed-loop poles, in place of an LQ cost or a PID tuning rule.
 *
 * The poles are in the plant's own time domain, as `matlab::place` takes them. On a continuous
 * plant they are in the s-plane, in rad/s, and a design at `Ts` maps them to @f$ z = e^{s T_s} @f$.
 * On a discrete plant they are in the z-plane. `design::pid` is the exception: its form without `Ts`
 * takes s-plane poles on a discrete plant too, and maps them at the plant's period.
 *
 * Give complex poles as adjacent conjugate pairs:
 * `Poles{damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}}`. A real pole converts:
 * `Poles{-5.0, -5.0}`. The count is deduced from the list, and the scalar type from its first
 * entry. Spell the type out: bare braces in the spec's slot do not compile.
 *
 * The design places on the plant with its states and inputs rescaled by powers of two, which is
 * exact, and returns the gain in the plant's units. So a design in float places a plant whose
 * states or inputs differ in scale by 10⁶ or more, as one in double does.
 *
 * The scales come from the plant and the poles, so the states' units do not decide whether the poles
 * can be placed. In units that differ by powers of two the gain is the same one. In others (degrees for
 * radians) a gain with one input is still the same to rounding, and one with several inputs, which
 * the poles do not fix, comes out near it: the same poles, with their eigenvectors about as far apart.
 *
 * @tparam N Number of listed poles
 * @tparam T Scalar type (converted to the plant's scalar if needed)
 */
template<size_t N, typename T = double>
struct Poles {
    using option_kind = kind::GainSpec; ///< Design spec kind
    static constexpr size_t listed = N; ///< Number of listed poles
    static_assert(
        damp::is_floating_point_v<T>,
        "A pole is a floating-point number or a damp::complex of one: Poles{-5.0, -5.0}, Poles{damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}}."
    );

    damp::complex<T> poles[N]{}; ///< Target closed-loop poles (adjacent conjugate pairs): s-plane [rad/s] on sampled overloads, z-plane on discrete plants
};

/** @brief Poles{p, …}: deduces pole count and scalar type from the entries. */
template<typename P, typename... Rest>
Poles(P, Rest...) -> Poles<1 + sizeof...(Rest), typename detail::pole_scalar<P>::type>;

/**
 * @struct JordanBlock
 * @brief Specifies a closed-loop eigenvalue and the length of the Jordan chain placed at it.
 *
 * An eigenvalue repeated in separate blocks, `JordanBlock{-2.0}, JordanBlock{-2.0}`, gets one
 * eigenvector per block. It takes at most one block per input. One longer block,
 * `JordanBlock{-2.0, 2}`, is a Jordan chain, and its response contains a term
 * @f$ t e^{\lambda t} @f$. A complex block comes with its conjugate's, of the same size. The scalar
 * type is deduced from `eigenvalue`.
 *
 * @tparam T Scalar type of the eigenvalue (converted to the plant's scalar if needed)
 */
template<typename T = double>
struct JordanBlock {
    static_assert(
        damp::is_floating_point_v<T>,
        "A block's eigenvalue is a floating-point number or a damp::complex of one: JordanBlock{-5.0, 2}, JordanBlock{damp::complex{-1.0, 2.0}}."
    );

    damp::complex<T> eigenvalue{}; ///< Target pole: s-plane [rad/s] on sampled overloads, z-plane on discrete plants
    size_t           size{1};      ///< Length of the Jordan chain (number of poles in this block)
};

/** @brief JordanBlock{λ, size}: deduces scalar type from the eigenvalue. */
template<typename P>
JordanBlock(P, size_t = 1) -> JordanBlock<typename detail::pole_scalar<P>::type>;

/**
 * @brief Sets what a placement with several inputs optimizes with its free eigenvectors
 *        (JordanPoles).
 *
 * Every choice places the poles exactly. They differ in how far the poles move when the plant is
 * not the model, in the transient growth, and in the size of the gain.
 */
enum class JordanObjective : uint8_t {
    Separated,              ///< Turns the eigenvectors away from each other, sweep by sweep, as Poles does
    ConditionNumber,        ///< Searches from there for the lowest condition number of the eigenvectors: the poles move least when the plant differs from the model
    DepartureFromNormality, ///< Searches from there for the closed loop closest to normal: the least transient growth
};

/**
 * @struct JordanPoles
 * @brief Places the closed-loop poles in a Jordan structure you give, and optimizes the free
 *        eigenvectors of several inputs for a chosen objective.
 *
 * `Poles` picks the least defective structure itself. Use `JordanPoles` to give the structure (a
 * chain where separate eigenvectors would do, for a smaller gain), or to optimize another
 * objective: `JordanPoles{.blocks = {JordanBlock{-2.0, 2}, JordanBlock{-5.0}}}`. The blocks' sizes
 * add up to the number of poles the design places. The design checks the sum when it runs
 * (`invalid_parameter` otherwise). The poles are in the same time domain as those of `Poles`. With
 * one input the gain is unique, so the only structure is one block per distinct pole.
 *
 * With several inputs, a pole takes at most one block per input. The sizes a plant admits follow
 * from its controllability indices, the lengths of the chains of states its inputs drive
 * (Rosenbrock's theorem). The longest block at each pole, added over the poles, is at least the
 * largest index. The two longest at each, added the same way, are at least the sum of the two
 * largest indices, and so on. A plant with the indices 3 and 1 admits a block of 3 and one of 1 at
 * a pole, or one block of 4, but not two blocks of 2. A structure the plant does not admit is
 * refused with `not_placeable`, whatever the units of its states.
 *
 * `ConditionNumber` and `DepartureFromNormality` are searches. They start from the `Separated`
 * eigenvectors and minimize @f$w R + (1 - w)\|K\|_F^2@f$, where @f$R@f$ is the objective and
 * @f$w@f$ is `.objective_weight`. A weight below 1 trades the objective for a smaller gain, and 0
 * gives the smallest gain the search finds. `Separated` has no search to weight, so it takes a
 * weight of 1 only. Both terms are measured in the plant's own units.
 *
 * Each `JordanBlock` gives a pole, `.eigenvalue`, and the length of its chain, `.size` (1 by
 * default). `.objective` is a `JordanObjective`: `Separated` (the default), `ConditionNumber`, or
 * `DepartureFromNormality`.
 *
 * A search stops at a local minimum or after 200 steps. `DepartureFromNormality` with six states or
 * more often takes all 200, and then ends short of its minimum, typically by a few percent. The
 * poles are placed exactly either way, so the design succeeds. To compare two choices, read the
 * result: `K.norm()` is the size of the gain, and @f$\|A - BK\|_F^2 - \sum|e_i|^2@f$ is the
 * departure, squared. A search costs far more constant evaluation than `Separated`.
 *
 * @tparam NB Number of Jordan blocks listed
 * @tparam T  Scalar type (converted to the plant's scalar if needed)
 *
 * @see "State-Space and Multivariable Theory" (Rosenbrock, 1970)
 * @see "A unified method for optimal arbitrary pole placement" (Schmid, Ntogramatzidis, Nguyen & Pandey, 2014), Automatica 50(8)
 */
template<size_t NB, typename T = double>
struct JordanPoles {
    using option_kind = kind::GainSpec; ///< Design spec kind

    JordanBlock<T> blocks[NB]{}; ///< Jordan blocks whose sizes sum to the placed pole count

    /**
     * @brief Says what the free eigenvectors of several inputs are spent on: Separated (default, as
     *        Poles), or a search for the lowest ConditionNumber or DepartureFromNormality.
     */
    JordanObjective objective{JordanObjective::Separated};

    /**
     * @brief Weights the searched objective by w against (1 − w)·‖K‖², w in [0, 1]: at 1 (default)
     *        the gain's size is not penalized, at 0 only the gain's size counts.
     */
    T objective_weight{1};
};

/** @brief JordanPoles{.blocks = {…}, …}: the count and the scalar from the blocks. */
template<size_t NB, typename T, typename... Rest>
JordanPoles(const JordanBlock<T> (&)[NB], Rest...) -> JordanPoles<NB, T>;

namespace detail {

/** @brief Whether @p R is Poles: design::pid's rule, or design::state_feedback's spec. */
template<typename R>
inline constexpr bool is_poles = false;

/** @brief Poles is. */
template<size_t N, typename U>
inline constexpr bool is_poles<Poles<N, U>> = true;

} // namespace detail

} // namespace damp::design
