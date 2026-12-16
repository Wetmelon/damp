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
template<size_t NX, typename T>
[[nodiscard]] constexpr StateSpace<NX, 2, 1, T> error_law(const StateSpace<NX, 1, 1, T>& on_error) {
    StateSpace<NX, 2, 1, T> out{.A = on_error.A, .C = on_error.C, .Ts = on_error.Ts};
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
    out.B.template block<NX, NU>(0, 0) = Matrix<NX, NU, T>((ImMC * B) - (M * D));
    out.B.template block<NX, NY>(0, NU) = Matrix<NX, NY, T>(out.A * M);
    out.C = Matrix<NX, NX, T>::identity();
    out.D.template block<NX, NY>(0, NU) = M;
    return out;
}

/**
 * @brief A filter's model @p sys on the plant's NU inputs: itself, or without the measured
 *        disturbance's columns of B and D after them
 */
template<size_t NU, size_t NX, size_t NUK, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr StateSpace<NX, NU, NY, T> commanded_model(const StateSpace<NX, NUK, NY, T, NW, NV>& sys) {
    return StateSpace<NX, NU, NY, T>{
        .A = sys.A,
        .B = sys.B.template block<NX, NU>(0, 0).to_matrix(),
        .C = sys.C,
        .D = sys.D.template block<NY, NU>(0, 0).to_matrix(),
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
    out.C.template block<NU, NX>(0, 0) = G;
    out.D.template block<NU, NY>(0, NR) = Matrix<NU, NY, T>(G * filter.D.template block<NX, NY>(0, NU).to_matrix());
    if constexpr (NP > 0) {
        out.C.template block<NU, NP>(0, NX) = H;
    }
    if constexpr (NR > 0) {
        out.D.template block<NU, NR>(0, 0) = F;
    }
    const Matrix<NX, NU, T>      Bu = filter.B.template block<NX, NU>(0, 0).to_matrix();
    Matrix<NX, NX + NP, T>       Ax = Bu * out.C;
    const Matrix<NX, NR + NY, T> fed = Bu * out.D;
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            Ax(i, j) += filter.A(i, j);
        }
    }
    out.A.template block<NX, NX + NP>(0, 0) = Ax;
    out.B.template block<NX, NR + NY>(0, 0) = fed;
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NY; ++j) {
            out.B(i, NR + j) += filter.B(i, NU + j);
        }
    }
    if constexpr (NP > 0) { // u_prev ← u
        out.A.template block<NP, NX + NP>(NX, 0) = out.C;
        out.B.template block<NP, NR + NY>(NX, 0) = out.D;
    }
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
    const Matrix<NU, NZ, T> Dz = law.D.template block<NU, NZ>(0, NR);
    const Matrix<NC, NZ, T> Bz = law.B.template block<NC, NZ>(0, NR);

    StateSpace<NX + NC, NR, NX, T> out{.Ts = law.Ts};
    out.A.template block<NX, NX>(0, 0) = Matrix<NX, NX, T>(A + (B * (Dz * S)));
    out.B.template block<NX, NR>(0, 0) = Matrix<NX, NR, T>(B * law.D.template block<NU, NR>(0, 0).to_matrix());
    if constexpr (NC > 0) {
        out.A.template block<NX, NC>(0, NX) = Matrix<NX, NC, T>(B * law.C);
        out.A.template block<NC, NX>(NX, 0) = Matrix<NC, NX, T>(Bz * S);
        out.A.template block<NC, NC>(NX, NX) = law.A;
        out.B.template block<NC, NR>(NX, 0) = law.B.template block<NC, NR>(0, 0).to_matrix();
    }
    out.C.template block<NX, NX>(0, 0) = Matrix<NX, NX, T>::identity();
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

} // namespace damp::design::detail
