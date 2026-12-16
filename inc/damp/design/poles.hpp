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
 * @brief Places the closed loop's poles, in place of an LQ cost or a tuning rule.
 *
 * The list is in the plant's own time domain, as matlab::place takes it: rad/s (s-plane) on the
 * sampled form, mapped to z = e^{s·Ts}; z-plane on a discrete plant. Complex poles come as
 * adjacent conjugate pairs, `Poles{damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}}`, and a
 * real one converts, `Poles{-5.0, -5.0}`. The count and the scalar are deduced from the entries
 * (a deduction guide): the first entry's scalar, real or complex, is the list's. The type is
 * spelled: bare braces in the spec's slot do not compile.
 *
 * @tparam N The poles listed
 * @tparam T Their scalar (the plant's, or converted to it)
 */
template<size_t N, typename T = double>
struct Poles {
    using option_kind = kind::GainSpec; ///< Its kind of design option
    static constexpr size_t listed = N; ///< The poles it lists
    static_assert(damp::is_floating_point_v<T>, "A pole is a floating-point number or a damp::complex of one: Poles{-5.0, -5.0}, Poles{damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}}.");

    damp::complex<T> poles[N]{}; ///< The closed-loop poles, adjacent conjugate pairs: rad/s on the sampled form, z-plane on a discrete plant
};

/** @brief Poles{p, …}: the count from the list, the scalar from its first entry. */
template<typename P, typename... Rest>
Poles(P, Rest...) -> Poles<1 + sizeof...(Rest), typename detail::pole_scalar<P>::type>;

/**
 * @struct JordanBlock
 * @brief Gives a closed-loop pole and the length of the Jordan chain placed at it.
 *
 * A pole repeated as several blocks, `JordanBlock{-2.0}, JordanBlock{-2.0}`, gets an eigenvector
 * per block, at most one per input; one longer block, `JordanBlock{-2.0, 2}`, is a chain, whose
 * response holds a term t·e^{λ·t}. A complex block comes with its conjugate's, of the same size.
 * The scalar is deduced from the eigenvalue.
 *
 * @tparam T Scalar of the pole (the plant's, or converted to it)
 */
template<typename T = double>
struct JordanBlock {
    static_assert(damp::is_floating_point_v<T>, "A block's eigenvalue is a floating-point number or a damp::complex of one: JordanBlock{-5.0, 2}, JordanBlock{damp::complex{-1.0, 2.0}}.");

    damp::complex<T> eigenvalue{}; ///< The pole: rad/s on the sampled form, z-plane on a discrete plant
    size_t           size{1};      ///< The chain's length: how many poles the block holds
};

/** @brief JordanBlock{λ, size}: the scalar from the eigenvalue. */
template<typename P>
JordanBlock(P, size_t = 1) -> JordanBlock<typename detail::pole_scalar<P>::type>;

/**
 * @brief What a placement with several inputs spends its free eigenvectors on (JordanPoles)
 *
 * Every choice places the poles exactly. They differ in how far the poles move when the plant is
 * not the model, and in the size of the gain.
 */
enum class JordanObjective : uint8_t {
    Separated,              ///< Eigenvectors turned away from each other, sweep by sweep, as Poles places them
    ConditionNumber,        ///< A search from there for the lowest condition number of the eigenvectors, for poles that move least when the plant differs
    DepartureFromNormality, ///< A search from there for the closed loop closest to normal, for the least transient growth
};

/**
 * @struct JordanPoles
 * @brief Places the closed loop's poles with a chosen Jordan structure, and spends the freedom of several inputs on a chosen objective.
 *
 * Poles picks the least defective structure itself, so this one is for a structure of your own (a
 * chain where separate eigenvectors would do, for a smaller gain) or for another objective:
 * `JordanPoles{.blocks = {JordanBlock{-2.0, 2}, JordanBlock{-5.0}}}`. The blocks' sizes add up to
 * the number of poles the design places, checked where the design runs (`invalid_parameter`
 * otherwise), and they are in the time domain Poles is in. With one input the gain is unique, so
 * the only structure is one block per distinct pole.
 *
 * With several inputs a pole takes at most one block per input, and the plant's controllability
 * indices, the lengths of the chains of states its inputs drive, say which sizes it admits. The
 * longest block at each pole, added over the poles, is at least the largest index, the two longest
 * at each are at least the two largest indices, and so on (Rosenbrock's theorem). A plant with the
 * indices 3 and 1 takes a block of 3 and one of 1 at a pole, or one of 4, but not two of 2. A
 * structure the plant does not admit is refused (`not_placeable`), whatever the units of its states.
 *
 * The searched objectives minimize @f$w R + (1 - w)\|K\|_F^2@f$ from the separated eigenvectors,
 * with @f$R@f$ the objective and @f$w@f$ the `.objective_weight`: below 1 it trades the objective
 * for a smaller gain, and 0 is the smallest gain the search finds. The search stops in a local
 * minimum, or after 200 steps, which a departure from normality over six states or more often takes:
 * it is then short of its minimum, typically by a few percent. The poles are placed exactly either
 * way, so the design is a success. To compare two choices, read the result: `K.norm()` is the gain's
 * size, and @f$\|A - BK\|_F^2 - \sum|e_i|^2@f$ the departure, squared. A search costs far more constant
 * evaluation than the separated placement.
 *
 * @tparam NB The blocks listed
 * @tparam T  Their scalar (the plant's, or converted to it)
 *
 * @see "State-Space and Multivariable Theory" (Rosenbrock, 1970)
 * @see "A unified method for optimal arbitrary pole placement" (Schmid, Ntogramatzidis, Nguyen & Pandey, 2014), Automatica 50(8)
 */
template<size_t NB, typename T = double>
struct JordanPoles {
    using option_kind = kind::GainSpec; ///< Its kind of design option

    JordanBlock<T>  blocks[NB]{};                          ///< The blocks, their sizes adding up to the poles placed
    JordanObjective objective{JordanObjective::Separated}; ///< What the free eigenvectors are spent on: Separated (the default, as Poles places them), or a search for the lowest ConditionNumber or DepartureFromNormality
    T               objective_weight{1};                   ///< Weight of a searched objective against ‖K‖², which takes the rest, in [0, 1]; 1: the gain's size is free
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
