// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file law_block.hpp
 * @brief The discrete laws and filters as state-space blocks: what the results' to_state_space() share
 *
 * A law's block maps [r; y] to u, r the references the law takes and y what it reads (the plant's
 * outputs, or the state of the law's model on a measured state); a filter's maps [u; y] to its
 * estimate. Each is the runtime's tick with no limit active.
 */

#include "damp/backend.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::detail {

/** @brief A law on the error e = r − y as a block from [r; y]: the block @p on_error, its input's column taken for r and negated for y. */
template<SisoModel Sys>
[[nodiscard]] constexpr StateSpace<Sys::states, 2, 1, typename Sys::scalar> error_law(const Sys& on_error) {
    constexpr size_t                           NX = Sys::states;
    StateSpace<NX, 2, 1, typename Sys::scalar> out{.A = on_error.A, .C = on_error.C, .Ts = on_error.Ts};
    for (size_t i = 0; i < NX; ++i) {
        out.B(i, 0) = on_error.B(i, 0);
        out.B(i, 1) = -on_error.B(i, 0);
    }
    out.D(0, 0) = on_error.D(0, 0);
    out.D(0, 1) = -on_error.D(0, 0);
    return out;
}

/**
 * @brief A current estimator as a block from [u; y] to x̂(k|k)
 *
 * The tick is @f$ \bar x = A \hat x + B u_{k-1} @f$, then
 * @f$ \hat x = \bar x + M (y - C \bar x - D u_{k-1}) @f$, the reading less the feedthrough of the
 * input it was taken under. On the state @f$ q = \hat x - M y @f$ that is
 * @f[
 *   q^+ = \Phi (q + M y) + ((I - MC) B - MD)\, u, \qquad \Phi = (I - MC) A, \qquad \hat x = q + M y,
 * @f]
 * u the input applied after the update. It needs no state for the last input.
 */
template<size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr StateSpace<NX, NU + NY, NX, T> current_estimator(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NY, NX, T>& C,
    const Matrix<NY, NU, T>& D,
    const Matrix<NX, NY, T>& M,
    T                        Ts
) {
    StateSpace<NX, NU + NY, NX, T> out{.Ts = Ts};

    const Matrix<NX, NX, T> ImMC = Matrix<NX, NX, T>::identity() - (M * C);
    out.A = ImMC * A;
    mat::block<NX, NU>(out.B, 0, 0) = Matrix<NX, NU, T>((ImMC * B) - (M * D));
    mat::block<NX, NY>(out.B, 0, NU) = Matrix<NX, NY, T>(out.A * M);
    out.C = Matrix<NX, NX, T>::identity();
    mat::block<NX, NY>(out.D, 0, NU) = M;
    return out;
}

/**
 * @brief A filter's model @p sys on the plant's NU inputs: itself, or without the measured
 *        disturbance's columns of B and D after them
 */
template<size_t NU, StateSpaceModel Sys>
[[nodiscard]] constexpr StateSpace<Sys::states, NU, Sys::outputs, typename Sys::scalar> commanded_model(const Sys& sys) {
    return {
        .A = sys.A,
        .B = mat::block<Sys::states, NU>(sys.B, 0, 0),
        .C = sys.C,
        .D = mat::block<Sys::outputs, NU>(sys.D, 0, 0),
        .Ts = sys.Ts,
    };
}

/**
 * @brief The law u = G·x̂ + F·r + H·u_prev on the estimate of @p filter (current_estimator), as a
 *        block from [r; y] to u: the filter's state, then u_prev where the law reads it (NP = NU; 0: none)
 */
template<size_t NY, size_t NX, size_t NU, size_t NR, size_t NP, typename T>
[[nodiscard]] constexpr StateSpace<NX + NP, NR + NY, NU, T> estimator_law(
    const StateSpace<NX, NU + NY, NX, T>& filter,
    const Matrix<NU, NX, T>&              G,
    const Matrix<NU, NR, T>&              F,
    const Matrix<NU, NP, T>&              H
) {
    static_assert(NP == 0 || NP == NU, "The law's memory is the last command, whole.");
    StateSpace<NX + NP, NR + NY, NU, T> out{.Ts = filter.Ts};
    mat::block<NU, NX>(out.C, 0, 0) = G;
    mat::block<NU, NY>(out.D, 0, NR) = Matrix<NU, NY, T>(G * mat::block<NX, NY>(filter.D, 0, NU));
    if constexpr (NP > 0) {
        mat::block<NU, NP>(out.C, 0, NX) = H;
    }
    if constexpr (NR > 0) {
        mat::block<NU, NR>(out.D, 0, 0) = F;
    }
    const Matrix<NX, NU, T>      Bu = mat::block<NX, NU>(filter.B, 0, 0);
    Matrix<NX, NX + NP, T>       Ax = Bu * out.C;
    const Matrix<NX, NR + NY, T> fed = Bu * out.D;
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            Ax(i, j) += filter.A(i, j);
        }
    }
    mat::block<NX, NX + NP>(out.A, 0, 0) = Ax;
    mat::block<NX, NR + NY>(out.B, 0, 0) = fed;
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NY; ++j) {
            out.B(i, NR + j) += filter.B(i, NU + j);
        }
    }
    if constexpr (NP > 0) { // u_prev ← u
        mat::block<NP, NX + NP>(out.A, NX, 0) = out.C;
        mat::block<NP, NR + NY>(out.B, NX, 0) = out.D;
    }
    return out;
}

/** @brief A part of a sum of commands (design::augment, design::feedforward) as a block on the sum's inputs, the part's own command the plant's input. */
template<StateSpaceModel Sys>
struct SummedPart {
    Sys                                          law{};    ///< From the sum's inputs to the part's command
    Matrix<Sys::states, 1, typename Sys::scalar> others{}; ///< What its states take per unit of the command the other parts add: a filter in it predicts with the plant's input, the sum
};

/** @brief Two parts of a sum as one: their commands added, and what each one adds given to the other's states. */
template<StateSpaceModel A, StateSpaceModel B>
    requires(A::inputs == B::inputs && A::outputs == 1 && B::outputs == 1)
[[nodiscard]] constexpr auto summed(const SummedPart<A>& a, const SummedPart<B>& b) {
    constexpr size_t NA = A::states;
    constexpr size_t NB = B::states;
    constexpr size_t NI = A::inputs;
    using T = A::scalar;

    SummedPart<StateSpace<NA + NB, NI, 1, T>> out{};
    out.law.Ts = a.law.Ts;
    mat::block<NA, NA>(out.law.A, 0, 0) = a.law.A;
    mat::block<NA, NB>(out.law.A, 0, NA) = Matrix<NA, NB, T>(a.others * b.law.C);
    mat::block<NB, NA>(out.law.A, NA, 0) = Matrix<NB, NA, T>(b.others * a.law.C);
    mat::block<NB, NB>(out.law.A, NA, NA) = b.law.A;
    mat::block<NA, NI>(out.law.B, 0, 0) = Matrix<NA, NI, T>(a.law.B + (a.others * b.law.D));
    mat::block<NB, NI>(out.law.B, NA, 0) = Matrix<NB, NI, T>(b.law.B + (b.others * a.law.D));
    mat::block<1, NA>(out.law.C, 0, 0) = a.law.C;
    mat::block<1, NB>(out.law.C, 0, NA) = b.law.C;
    out.law.D = a.law.D + b.law.D;
    mat::block<NA, 1>(out.others, 0, 0) = a.others;
    mat::block<NB, 1>(out.others, NA, 0) = b.others;
    return out;
}

/**
 * @brief The law block @p law closed on the plant x⁺ = A x + B u, which it reads as z = S x: from its
 *        references r to x, the states [x; the law's]
 *
 * The reading has no feedthrough: z is taken before the tick's u is applied. A plant with one reads
 * D times the input before it, which a state holding that input gives. It is lft of the two at a
 * D₂₂ of 0, where the loop has nothing to solve: it cannot fail, so it returns no optional.
 */
template<size_t NR, size_t NX, size_t NU, size_t NZ, size_t NC, typename T>
[[nodiscard]] constexpr StateSpace<NX + NC, NR, NX, T> closed_on(
    const Matrix<NX, NX, T>&              A,
    const Matrix<NX, NU, T>&              B,
    const Matrix<NZ, NX, T>&              S,
    const StateSpace<NC, NR + NZ, NU, T>& law
) {
    const Matrix<NU, NZ, T> Dz = mat::block<NU, NZ>(law.D, 0, NR);
    const Matrix<NC, NZ, T> Bz = mat::block<NC, NZ>(law.B, 0, NR);

    StateSpace<NX + NC, NR, NX, T> out{.Ts = law.Ts};
    mat::block<NX, NX>(out.A, 0, 0) = Matrix<NX, NX, T>(A + (B * (Dz * S)));
    mat::block<NX, NR>(out.B, 0, 0) = Matrix<NX, NR, T>(B * mat::block<NU, NR>(law.D, 0, 0));
    if constexpr (NC > 0) {
        mat::block<NX, NC>(out.A, 0, NX) = Matrix<NX, NC, T>(B * law.C);
        mat::block<NC, NX>(out.A, NX, 0) = Matrix<NC, NX, T>(Bz * S);
        mat::block<NC, NC>(out.A, NX, NX) = law.A;
        mat::block<NC, NR>(out.B, NX, 0) = mat::block<NC, NR>(law.B, 0, 0);
    }
    mat::block<NX, NX>(out.C, 0, 0) = Matrix<NX, NX, T>::identity();
    return out;
}

} // namespace damp::detail

namespace damp::design::detail {

// The results' to_state_space() and the designs that close a loop call them.
using ::damp::detail::closed_on;
using ::damp::detail::commanded_model;
using ::damp::detail::current_estimator;
using ::damp::detail::error_law;
using ::damp::detail::estimator_law;
using ::damp::detail::summed;
using ::damp::detail::SummedPart;

} // namespace damp::design::detail
