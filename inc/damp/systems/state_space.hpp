// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file state_space.hpp
 * @brief Holds a linear time-invariant model as state-space matrices, continuous or discrete, and connects models in series, in parallel, and in feedback.
 *
 * A `StateSpace` is the plant every linear design takes. Write it in braces: the sizes and the
 * scalar come from the matrices, and `.Ts` left out (0) makes it continuous. A design takes a
 * continuous plant with the sample time beside it, `design::state_feedback(plant, kTs, …)`, and
 * samples it itself; a discrete plant (`.Ts > 0`) goes in without one.
 *
 * @par Example
 * @code
 * // A motor's speed, a 0.1 s lag, read through a sensor's 10 ms filter
 * constexpr StateSpace motor{.A = {{-10.0}}, .B = {{10.0}}, .C = {{1.0}}};
 * constexpr StateSpace sensor{.A = {{-100.0}}, .B = {{100.0}}, .C = {{1.0}}};
 * constexpr auto       open = sensor * motor;            // the motor, then the sensor: an optional
 * constexpr auto       closed = feedback(motor, sensor); // y = motor(r − sensor(y)): an optional
 * static_assert(open && closed);
 * @endcode
 *
 * The connections take their names from MATLAB®'s:
 * | Damp | MATLAB® | Signal path |
 * | --- | ------- | ----------- |
 * | `series(sys1, sys2)` or `sys2 * sys1` | `series(sys1, sys2)` or `sys2 * sys1` | u → sys1 → sys2 → y |
 * | `parallel(sys1, sys2)` or `sys1 + sys2` | `parallel(sys1, sys2)` or `sys1 + sys2` | one u to both, y = y₁ + y₂ |
 * | `subtract(sys1, sys2)` or `sys1 - sys2` | `sys1 - sys2` | one u to both, y = y₁ − y₂ |
 * | `feedback(sys1, sys2)` | `feedback(sys1, sys2)` | negative feedback, y = sys1(r − sys2(y)) |
 * | `lft(P, K)` | `lft(P, K)` | K closes P's last outputs to its last inputs (u = K·y), w → z open |
 * | `select(sys, iy, iu)` | `sys(iy + 1, iu + 1)` | the channel from one input to one output |
 * | `mix(sys, iu, g, terms)` | none | v = g·u + Σ kᵢ·yᵢ on one input |
 * | `ss_gain(k)` | `ss(k)` | a static gain y = k·u |
 *
 * Each returns an optional, empty where the sample times differ or the loop is ill-posed (where
 * MATLAB® stops with an error). The operators `*`, `+`, and `-` also take that optional, on either
 * side, so a chain is checked once: an empty operand gives an empty result, and `P * C * F` is
 * `series(series(F, C), P)`. There is no `/`: MATLAB®'s is right division (`a/b` is a·inv(b)), so
 * a loop is closed with `feedback` only.
 *
 * The noise inputs G and H, which a Kalman design reads, are carried through every connection
 * that succeeds.
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini)
 * @note Compare with MATLAB®'s ss, series, parallel, feedback, lft, and the *, +, and - operators.
 */


#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/matrix/solve.hpp"

namespace damp {

namespace detail {

/**
 * @brief Default noise matrices: identity when square, zero otherwise
 *
 * When @p NW==@p NX (resp. @p NV==@p NY), process (measurement) noise enters
 * every state (output) channel one-to-one — the usual Kalman-shaped default.
 * Non-square noise sizes start at zero and must be filled by the user.
 */
template<size_t R, size_t C, typename T>
constexpr Matrix<R, C, T> default_noise_matrix() {
    if constexpr (R == C && R > 0) {
        return Matrix<R, C, T>::identity();
    } else {
        return Matrix<R, C, T>{};
    }
}

/**
 * @brief True if both systems are continuous or share the same sample period
 *
 * Matches MATLAB®: series/parallel/feedback require compatible time domains.
 */
template<typename T>
[[nodiscard]] constexpr bool same_sample_time(T ts1, T ts2) {
    if (!damp::isfinite(ts1) || !damp::isfinite(ts2)) {
        return false; // first: under -ffast-math, x86 reads NaN == 0 as true
    }
    if (ts1 == T{0} && ts2 == T{0}) {
        return true;
    }
    if (ts1 > T{0} && ts2 > T{0}) {
        // Relative: an absolute floor would merge distinct sub-unit sample times.
        return damp::abs(ts1 - ts2) <= T{64} * eps<T>() * damp::max(ts1, ts2);
    }
    return false;
}

/**
 * @brief ‖ |A|·|B| ‖_F, entrywise magnitudes: the size of the terms that form A·B, so a product
 *        with structural zeros (channels that do not interact) has no roundoff scale there.
 */
template<size_t R, size_t K, size_t C, typename T>
[[nodiscard]] constexpr T abs_product_norm(const Matrix<R, K, T>& A, const Matrix<K, C, T>& B) {
    const auto mag = [](T v) { return damp::abs(v); };
    return (mat::transform(A, mag) * mat::transform(B, mag)).norm();
}

/**
 * @brief The inverse of a loop's return difference @p M = I ± Da·Db by an LU solve, or nullopt when M
 *        is singular or so close to it that ‖M⁻¹‖_F (‖I‖_F + ‖ |Da|·|Db| ‖_F) reaches 1/(64·N·ε)
 */
template<size_t N, size_t K, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<N, N, T>> loop_inverse(const Matrix<N, N, T>& M, const Matrix<N, K, T>& Da, const Matrix<K, N, T>& Db) {
    const Matrix<N, N, T> I = Matrix<N, N, T>::identity();
    const auto            inverse = mat::lu_solve(M, I);
    if (!inverse) {
        return damp::nullopt;
    }
    const T condition = inverse->norm() * (I.norm() + abs_product_norm(Da, Db)) * static_cast<T>(N) * T{64} * eps<T>();
    if (!damp::isfinite(condition) || !(condition < T{1})) {
        return damp::nullopt; // lost to cancellation relative to the terms that form the loop
    }
    return *inverse;
}

} // namespace detail

/**
 * @brief Holds a linear model ẋ = Ax + Bu, y = Cx + Du as its matrices, continuous (Ts = 0) or discrete.
 *
 * Write a plant in braces and leave the sizes out: `StateSpace{.A = …, .B = …, .C = …}` deduces
 * them, and the scalar, from the matrices, with `.D` and `.Ts` optional. `.Ts` left out is 0, a
 * continuous plant: give a design the sample time beside it, `design::fn(plant, kTs, …)`, and the
 * design samples it. A discrete plant sets `.Ts`, or comes from `discretize`, and goes to a design
 * without one.
 *
 * @code
 * // A mass on a spring and a damper: x = [position, speed], u = force [N], y = position
 * constexpr double     kTs = 0.01;               // [s]
 * constexpr double     m = 1.0, k = 4.0, c = 0.8; // [kg], [N/m], [N·s/m]
 * constexpr StateSpace plant{
 *     .A = {{0.0, 1.0}, {-k / m, -c / m}},
 *     .B = {{0.0}, {1.0 / m}},
 *     .C = {{1.0, 0.0}},
 * }; // StateSpace<2, 1, 1>, continuous
 * constexpr auto res =
 *     design::state_feedback(plant, kTs, design::LQRCost{.Q = Matrix{{100.0, 0.0}, {0.0, 1.0}}, .R = Matrix{{0.1}}});
 * @endcode
 *
 * Continuous (`Ts` = 0):
 * @f[
 *   \dot x = A x + B u + G w,\qquad
 *   y = C x + D u + H v
 * @f]
 *
 * Discrete (`Ts` > 0):
 * @f[
 *   x_{k+1} = A x_k + B u_k + G w_k,\qquad
 *   y_k = C x_k + D u_k + H v_k
 * @f]
 *
 * The noise inputs G (NX × NW) and H (NY × NV) say where a Kalman design's process and
 * measurement noise enter; left out, the noise is on every state and on every reading. They are
 * carried through the connections (`*`, `+`, `-`, and `feedback`) when the connection succeeds.
 *
 * @see `discretize`, `undiscretize`, `to_transfer_function`, `to_zpk`, `stability::is_stable`, and
 *      `stability::is_controllable`.
 *
 * @tparam NX Number of states (rows/cols of A)
 * @tparam NU Number of control inputs (cols of B and D)
 * @tparam NY Number of outputs (rows of C and D)
 * @tparam T  Scalar type (default double); requires floating-point
 * @tparam NW Number of process noise inputs (cols of G); default 0: none declared, which a Kalman
 *            design reads as noise on every state (G = I)
 * @tparam NV Number of measurement noise inputs (cols of H); default 0: none declared, which a
 *            Kalman design reads as noise on every reading (H = I)
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
    requires damp::is_floating_point_v<T>
struct StateSpace {
    using scalar = T; ///< Scalar type

    static constexpr size_t states = NX;             ///< Number of states
    static constexpr size_t inputs = NU;             ///< Number of control inputs
    static constexpr size_t outputs = NY;            ///< Number of outputs
    static constexpr size_t process_noises = NW;     ///< Number of process noise inputs (0: none declared)
    static constexpr size_t measurement_noises = NV; ///< Number of measurement noise inputs (0: none declared)

    Matrix<NX, NX, T> A{}; ///< State dynamics matrix
    Matrix<NX, NU, T> B{}; ///< Control input matrix
    Matrix<NY, NX, T> C{}; ///< Output matrix
    Matrix<NY, NU, T> D{}; ///< Direct feedthrough matrix

    Matrix<NX, NW, T> G = detail::default_noise_matrix<NX, NW, T>(); ///< Process noise input matrix
    Matrix<NY, NV, T> H = detail::default_noise_matrix<NY, NV, T>(); ///< Measurement noise input matrix

    T Ts = T{0}; ///< Sampling period (0 for continuous, > 0 for discrete)

    /** @brief Converts the matrices and Ts to the scalar U. */
    template<typename U>
    [[nodiscard]] constexpr StateSpace<NX, NU, NY, U, NW, NV> as() const {
        return detail::convert<T, U>(*this);
    }

    /**
     * @brief Returns whether the model is discrete: Ts finite and > 0.
     *
     * A NaN, ±Inf, or negative Ts is neither discrete nor continuous: no time domain, which every
     * design and analysis that reads one refuses.
     */
    [[nodiscard]] constexpr bool is_discrete() const { return damp::finite_positive(Ts); }
    /** @brief Returns whether the model is continuous: Ts exactly 0. */
    // Tested finite first: under -ffast-math x86 reads NaN == 0 as true.
    [[nodiscard]] constexpr bool is_continuous() const { return damp::isfinite(Ts) && Ts == T{0}; }
};

namespace detail {

/** @brief True for a StateSpace. */
template<typename S>
inline constexpr bool is_state_space_v = false;

/** @brief True for a StateSpace. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
inline constexpr bool is_state_space_v<StateSpace<NX, NU, NY, T, NW, NV>> = true;

} // namespace detail

/**
 * @brief Takes any `StateSpace`, whatever its sizes and scalar: what the functions on a linear model take.
 *
 * A function on a model takes `const Sys&` with `StateSpaceModel Sys`, and reads the sizes from the type: `Sys::states`,
 * `Sys::inputs`, `Sys::outputs`, `Sys::process_noises`, `Sys::measurement_noises`, and `Sys::scalar`. A design takes a
 * `design::PlantModel`, which is one of these or a linearization.
 */
template<typename Sys>
concept StateSpaceModel = detail::is_state_space_v<Sys>;

/** @brief Takes a `StateSpace` of one input and one output, of any order and scalar. */
template<typename Sys>
concept SISOModel = StateSpaceModel<Sys> && Sys::inputs == 1 && Sys::outputs == 1;

namespace detail {

/** @brief @p Sys in the scalar @p U, as its as<U>() returns it. */
template<StateSpaceModel Sys, typename U>
using model_as = StateSpace<Sys::states, Sys::inputs, Sys::outputs, U, Sys::process_noises, Sys::measurement_noises>;

/** @brief A StateSpace of @p Sys's scalar and noise inputs with NX states, NU inputs, and NY outputs. */
template<StateSpaceModel Sys, size_t NX, size_t NU = Sys::inputs, size_t NY = Sys::outputs>
using resized_model = StateSpace<NX, NU, NY, typename Sys::scalar, Sys::process_noises, Sys::measurement_noises>;

/** @brief The StateSpace that @p Sys1 and @p Sys2 connect into: the states and the noise inputs of both, with NU inputs and NY outputs. */
template<StateSpaceModel Sys1, StateSpaceModel Sys2, size_t NU, size_t NY>
using connected_model = StateSpace<
    Sys1::states + Sys2::states, NU, NY, typename Sys1::scalar, Sys1::process_noises + Sys2::process_noises, Sys1::measurement_noises + Sys2::measurement_noises>;

} // namespace detail

/**
 * @brief Sizes and scalar type from the braces: `StateSpace{.A = {{…}}, .B = {{…}}, .C = {{…}}}`,
 *        optionally `.D` and `.Ts`, with no template arguments.
 *
 * A braced list deduces the bounds of a C array, not the size of a Matrix, so each guide
 * takes A, B, C (and D) as `const S (&)[R][C]`. The guides match by position, so each list of
 * members in use has its own. A alone gives the scalar, as a Matrix literal does (integer
 * entries a double system), and B, C, D, G, H, and Ts are converted to it: `.B = {{0}, {200}}`
 * beside a double A, or `.Ts = 0.01f`, is a double system. As in a Matrix literal, the entries
 * of one braced matrix are of one type. Noise inputs G and H take their sizes from named
 * matrices, `.G = Matrix<NX, NX>::identity(), .H = Matrix<NY, NY>::identity()`; braced, they name
 * their sizes (`StateSpace<NX, NU, NY, T, NW, NV>{…}`), and a G braced into the deduced NW = 0 is
 * refused like any oversized Matrix initializer (a compile error when constant-evaluated).
 */
template<size_t NX, size_t NU, size_t NY, typename SA, typename SB, typename SC>
StateSpace(const SA (&)[NX][NX], const SB (&)[NX][NU], const SC (&)[NY][NX]) -> StateSpace<NX, NU, NY, detail::literal_scalar_t<SA>>;

/** @copydoc StateSpace(const SA (&)[NX][NX], const SB (&)[NX][NU], const SC (&)[NY][NX]) */
template<size_t NX, size_t NU, size_t NY, typename SA, typename SB, typename SC, typename SD>
StateSpace(const SA (&)[NX][NX], const SB (&)[NX][NU], const SC (&)[NY][NX], const SD (&)[NY][NU]) -> StateSpace<NX, NU, NY, detail::literal_scalar_t<SA>>;

/** @copydoc StateSpace(const SA (&)[NX][NX], const SB (&)[NX][NU], const SC (&)[NY][NX]) */
template<size_t NX, size_t NU, size_t NY, typename SA, typename SB, typename SC>
StateSpace(const SA (&)[NX][NX], const SB (&)[NX][NU], const SC (&)[NY][NX], detail::literal_scalar_t<SA>)
    -> StateSpace<NX, NU, NY, detail::literal_scalar_t<SA>>;

/** @copydoc StateSpace(const SA (&)[NX][NX], const SB (&)[NX][NU], const SC (&)[NY][NX]) */
template<size_t NX, size_t NU, size_t NY, typename SA, typename SB, typename SC, typename SD>
StateSpace(const SA (&)[NX][NX], const SB (&)[NX][NU], const SC (&)[NY][NX], const SD (&)[NY][NU], detail::literal_scalar_t<SA>)
    -> StateSpace<NX, NU, NY, detail::literal_scalar_t<SA>>;

/** @brief Sizes from the braces (A, B, C), the noise inputs from the named G and H. */
template<size_t NX, size_t NU, size_t NY, typename SA, typename SB, typename SC, size_t NW, size_t NV>
StateSpace(
    const SA (&)[NX][NX], const SB (&)[NX][NU], const SC (&)[NY][NX],
    Matrix<NX, NW, detail::literal_scalar_t<SA>>, Matrix<NY, NV, detail::literal_scalar_t<SA>>
) -> StateSpace<NX, NU, NY, detail::literal_scalar_t<SA>, NW, NV>;

/** @brief Sizes from the braces (A, B, C, D), the noise inputs from the named G and H. */
template<size_t NX, size_t NU, size_t NY, typename SA, typename SB, typename SC, typename SD, size_t NW, size_t NV>
StateSpace(
    const SA (&)[NX][NX], const SB (&)[NX][NU], const SC (&)[NY][NX], const SD (&)[NY][NU],
    Matrix<NX, NW, detail::literal_scalar_t<SA>>, Matrix<NY, NV, detail::literal_scalar_t<SA>>
) -> StateSpace<NX, NU, NY, detail::literal_scalar_t<SA>, NW, NV>;

/** @brief Sizes from the braces (A, B, C), the noise inputs from the named G and H, and Ts. */
template<size_t NX, size_t NU, size_t NY, typename SA, typename SB, typename SC, size_t NW, size_t NV>
StateSpace(
    const SA (&)[NX][NX], const SB (&)[NX][NU], const SC (&)[NY][NX],
    Matrix<NX, NW, detail::literal_scalar_t<SA>>, Matrix<NY, NV, detail::literal_scalar_t<SA>>, detail::literal_scalar_t<SA>
) -> StateSpace<NX, NU, NY, detail::literal_scalar_t<SA>, NW, NV>;

/** @brief Sizes from the braces (A, B, C, D), the noise inputs from the named G and H, and Ts. */
template<size_t NX, size_t NU, size_t NY, typename SA, typename SB, typename SC, typename SD, size_t NW, size_t NV>
StateSpace(
    const SA (&)[NX][NX], const SB (&)[NX][NU], const SC (&)[NY][NX], const SD (&)[NY][NU],
    Matrix<NX, NW, detail::literal_scalar_t<SA>>, Matrix<NY, NV, detail::literal_scalar_t<SA>>, detail::literal_scalar_t<SA>
) -> StateSpace<NX, NU, NY, detail::literal_scalar_t<SA>, NW, NV>;

// From matrices already sized: `StateSpace{.A = A, .B = B, .C = C}`. A user-declared guide
// switches off the implicit aggregate deduction, so these restate it for the member lists in use;
// Ts takes the matrices' scalar (`.Ts = 0.01f` beside double matrices is a double system).

/** @brief Sizes and scalar type from Matrix members (A, B, C). */
template<size_t NX, size_t NU, size_t NY, typename T>
StateSpace(Matrix<NX, NX, T>, Matrix<NX, NU, T>, Matrix<NY, NX, T>) -> StateSpace<NX, NU, NY, T>;

/** @brief Sizes and scalar type from Matrix members (A, B, C, D). */
template<size_t NX, size_t NU, size_t NY, typename T>
StateSpace(Matrix<NX, NX, T>, Matrix<NX, NU, T>, Matrix<NY, NX, T>, Matrix<NY, NU, T>) -> StateSpace<NX, NU, NY, T>;

/** @brief Sizes and scalar type from Matrix members (A, B, C) and Ts. */
template<size_t NX, size_t NU, size_t NY, typename T>
StateSpace(Matrix<NX, NX, T>, Matrix<NX, NU, T>, Matrix<NY, NX, T>, damp::type_identity_t<T>) -> StateSpace<NX, NU, NY, T>;

/** @brief Sizes and scalar type from Matrix members (A, B, C, D) and Ts. */
template<size_t NX, size_t NU, size_t NY, typename T>
StateSpace(Matrix<NX, NX, T>, Matrix<NX, NU, T>, Matrix<NY, NX, T>, Matrix<NY, NU, T>, damp::type_identity_t<T>) -> StateSpace<NX, NU, NY, T>;

/** @brief Sizes, noise inputs, and scalar type from Matrix members (A, B, C, G, H). */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
StateSpace(Matrix<NX, NX, T>, Matrix<NX, NU, T>, Matrix<NY, NX, T>, Matrix<NX, NW, T>, Matrix<NY, NV, T>) -> StateSpace<NX, NU, NY, T, NW, NV>;

/** @brief Sizes, noise inputs, and scalar type from Matrix members (A, B, C, G, H) and Ts. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
StateSpace(Matrix<NX, NX, T>, Matrix<NX, NU, T>, Matrix<NY, NX, T>, Matrix<NX, NW, T>, Matrix<NY, NV, T>, damp::type_identity_t<T>)
    -> StateSpace<NX, NU, NY, T, NW, NV>;

/** @brief Sizes, noise inputs, and scalar type from Matrix members (A, B, C, D, G, H). */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
StateSpace(Matrix<NX, NX, T>, Matrix<NX, NU, T>, Matrix<NY, NX, T>, Matrix<NY, NU, T>, Matrix<NX, NW, T>, Matrix<NY, NV, T>)
    -> StateSpace<NX, NU, NY, T, NW, NV>;

/** @brief Sizes, noise inputs, and scalar type from Matrix members (A, B, C, D, G, H) and Ts. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
StateSpace(Matrix<NX, NX, T>, Matrix<NX, NU, T>, Matrix<NY, NX, T>, Matrix<NY, NU, T>, Matrix<NX, NW, T>, Matrix<NY, NV, T>, damp::type_identity_t<T>)
    -> StateSpace<NX, NU, NY, T, NW, NV>;

/**
 * @brief Evaluates a model's frequency response, G(s) or G(z), at one complex point.
 *
 * Continuous: @f$ G(s) = C(sI-A)^{-1}B + D @f$.
 * Discrete: @f$ G(z) = C(zI-A)^{-1}B + D @f$.
 *
 * It solves by elimination, forming no inverse, and returns an empty optional where
 * @f$ sI-A @f$ (or @f$ zI-A @f$) is singular, such as exactly at a pole.
 *
 * @note Compare with MATLAB®'s evalfr and freqresp at a single complex point.
 */
template<StateSpaceModel Sys>
[[nodiscard]] constexpr damp::optional<Matrix<Sys::outputs, Sys::inputs, damp::complex<typename Sys::scalar>>>
eval_frf(const Sys& sys, damp::complex<typename Sys::scalar> s) {
    using Cplx = damp::complex<typename Sys::scalar>;
    auto X_opt = mat::detail::resolvent_solved(sys.A, damp::as<Cplx>(sys.B), s);
    if (!X_opt) {
        return damp::nullopt;
    }
    auto temp = damp::as<Cplx>(sys.C) * (*X_opt);
    return temp + damp::as<Cplx>(sys.D);
}

/**
 * @brief Connects two models in series, sys1 first: u → sys1 → sys2 → y.
 *
 * @f[
 *   A = \begin{bmatrix} A_1 & 0 \\ B_2 C_1 & A_2 \end{bmatrix},\;
 *   B = \begin{bmatrix} B_1 \\ B_2 D_1 \end{bmatrix},\;
 *   C = \begin{bmatrix} D_2 C_1 & C_2 \end{bmatrix},\;
 *   D = D_2 D_1
 * @f]
 *
 * Noise: @f$ G = \mathrm{blkdiag}(G_1, G_2) @f$, @f$ H = [D_2 H_1 \;\; H_2] @f$.
 * The path of sys1's measurement noise into sys2's states (@f$ B_2 H_1 v_1 @f$)
 * is not representable in the (G, H) split, where only @f$ w @f$ drives states,
 * and is dropped; model it as an extra process-noise input if it matters.
 *
 * @return The connected model, or an empty optional where the sample times differ
 * @note Compare with MATLAB®'s series(sys1, sys2), which is also `sys2 * sys1`.
 */
template<StateSpaceModel Sys1, StateSpaceModel Sys2>
    requires damp::is_same_v<typename Sys1::scalar, typename Sys2::scalar> && (Sys1::outputs == Sys2::inputs)
[[nodiscard]] constexpr auto series(const Sys1& sys1, const Sys2& sys2) -> damp::optional<detail::connected_model<Sys1, Sys2, Sys1::inputs, Sys2::outputs>> {
    if (!detail::same_sample_time(sys1.Ts, sys2.Ts)) {
        return damp::nullopt;
    }

    using T = Sys1::scalar;
    constexpr size_t n1 = Sys1::states;
    constexpr size_t n2 = Sys2::states;
    constexpr size_t m = Sys1::inputs;
    constexpr size_t p = Sys2::outputs;
    constexpr size_t nw1 = Sys1::process_noises;
    constexpr size_t nw2 = Sys2::process_noises;
    constexpr size_t nv1 = Sys1::measurement_noises;
    constexpr size_t nv2 = Sys2::measurement_noises;

    Matrix<n1 + n2, n1 + n2, T>   A{};
    Matrix<n1 + n2, m, T>         B{};
    Matrix<p, n1 + n2, T>         C{};
    Matrix<p, m, T>               D{};
    Matrix<n1 + n2, nw1 + nw2, T> G{};
    Matrix<p, nv1 + nv2, T>       H{};

    mat::block<n1, n1>(A, 0, 0) = sys1.A;
    mat::block<n2, n1>(A, n1, 0) = sys2.B * sys1.C;
    mat::block<n2, n2>(A, n1, n1) = sys2.A;

    mat::block<n1, m>(B, 0, 0) = sys1.B;
    mat::block<n2, m>(B, n1, 0) = sys2.B * sys1.D;

    mat::block<p, n1>(C, 0, 0) = sys2.D * sys1.C;
    mat::block<p, n2>(C, 0, n1) = sys2.C;

    D = sys2.D * sys1.D;

    mat::block<n1, nw1>(G, 0, 0) = sys1.G;
    mat::block<n2, nw2>(G, n1, nw1) = sys2.G;

    mat::block<p, nv1>(H, 0, 0) = sys2.D * sys1.H;
    mat::block<p, nv2>(H, 0, nv1) = sys2.H;

    return StateSpace<n1 + n2, m, p, T, nw1 + nw2, nv1 + nv2>{A, B, C, D, G, H, sys1.Ts};
}

/**
 * @brief Connects two models in parallel: one input to both, their outputs summed.
 *
 * @return The connected model, or an empty optional where the sample times differ
 * @note Compare with MATLAB®'s parallel(sys1, sys2), which is also `sys1 + sys2`.
 */
template<StateSpaceModel Sys1, StateSpaceModel Sys2>
    requires damp::is_same_v<typename Sys1::scalar, typename Sys2::scalar> && (Sys1::inputs == Sys2::inputs) && (Sys1::outputs == Sys2::outputs)
[[nodiscard]] constexpr auto parallel(const Sys1& sys1, const Sys2& sys2) -> damp::optional<detail::connected_model<Sys1, Sys2, Sys1::inputs, Sys1::outputs>> {
    if (!detail::same_sample_time(sys1.Ts, sys2.Ts)) {
        return damp::nullopt;
    }

    using T = Sys1::scalar;
    constexpr size_t n1 = Sys1::states;
    constexpr size_t n2 = Sys2::states;
    constexpr size_t m = Sys1::inputs;
    constexpr size_t p = Sys1::outputs;
    constexpr size_t nw1 = Sys1::process_noises;
    constexpr size_t nw2 = Sys2::process_noises;
    constexpr size_t nv1 = Sys1::measurement_noises;
    constexpr size_t nv2 = Sys2::measurement_noises;

    Matrix<n1 + n2, n1 + n2, T>   A{};
    Matrix<n1 + n2, m, T>         B{};
    Matrix<p, n1 + n2, T>         C{};
    Matrix<p, m, T>               D{};
    Matrix<n1 + n2, nw1 + nw2, T> G{};
    Matrix<p, nv1 + nv2, T>       H{};

    mat::block<n1, n1>(A, 0, 0) = sys1.A;
    mat::block<n2, n2>(A, n1, n1) = sys2.A;

    mat::block<n1, m>(B, 0, 0) = sys1.B;
    mat::block<n2, m>(B, n1, 0) = sys2.B;

    mat::block<p, n1>(C, 0, 0) = sys1.C;
    mat::block<p, n2>(C, 0, n1) = sys2.C;

    D = sys1.D + sys2.D;

    mat::block<n1, nw1>(G, 0, 0) = sys1.G;
    mat::block<n2, nw2>(G, n1, nw1) = sys2.G;

    mat::block<p, nv1>(H, 0, 0) = sys1.H;
    mat::block<p, nv2>(H, 0, nv1) = sys2.H;

    return StateSpace<n1 + n2, m, p, T, nw1 + nw2, nv1 + nv2>{A, B, C, D, G, H, sys1.Ts};
}

/**
 * @brief Closes a negative feedback loop around two models, y = sys1(u − sys2(y)).
 *
 * With @f$ V=(I+D_2 D_1)^{-1} @f$, @f$ W=(I+D_1 D_2)^{-1} @f$ (solved via LU, not explicit inverse).
 * Returns @c nullopt if sample times differ or the algebraic loop is ill-posed: either matrix
 * singular, or so close to it that @f$ \|V\|_F (\|I\|_F + \|\,|D_2|\,|D_1|\,\|_F) @f$ (likewise W,
 * entrywise magnitudes), its condition relative to the terms that form it, reaches
 * 1/(64·n·eps), as in lft. Channels that do not interact (D₂D₁ = 0 by structure) add nothing to
 * those terms, whatever their gains.
 *
 * Noise: @f$ G = \mathrm{blkdiag}(G_1, G_2) @f$ and
 * @f$ H = [W H_1 \;\; -W D_1 H_2] @f$ (the exact output map of @f$ v @f$). The
 * paths of measurement noise into states around the loop (@f$ v_1 @f$ through
 * @f$ B_2 @f$, @f$ v_2 @f$ through @f$ B_1 @f$) are not representable in the (G, H)
 * split, where only @f$ w @f$ drives states, and are dropped.
 *
 * @note Compare with MATLAB®'s feedback(sys1, sys2), negative feedback.
 */
template<StateSpaceModel Sys1, StateSpaceModel Sys2>
    requires damp::is_same_v<typename Sys1::scalar, typename Sys2::scalar> && (Sys1::outputs == Sys2::inputs) && (Sys1::inputs == Sys2::outputs)
[[nodiscard]] constexpr auto feedback(const Sys1& sys1, const Sys2& sys2) -> damp::optional<detail::connected_model<Sys1, Sys2, Sys1::inputs, Sys1::outputs>> {
    if (!detail::same_sample_time(sys1.Ts, sys2.Ts)) {
        return damp::nullopt;
    }

    using T = Sys1::scalar;
    constexpr size_t n1 = Sys1::states;
    constexpr size_t n2 = Sys2::states;
    constexpr size_t m = Sys1::inputs;
    constexpr size_t p = Sys1::outputs;
    constexpr size_t nw1 = Sys1::process_noises;
    constexpr size_t nw2 = Sys2::process_noises;
    constexpr size_t nv1 = Sys1::measurement_noises;
    constexpr size_t nv2 = Sys2::measurement_noises;

    Matrix<n1 + n2, n1 + n2, T>   A{};
    Matrix<n1 + n2, m, T>         B{};
    Matrix<p, n1 + n2, T>         C{};
    Matrix<p, m, T>               D{};
    Matrix<n1 + n2, nw1 + nw2, T> G{};
    Matrix<p, nv1 + nv2, T>       H{};

    const auto V_opt = detail::loop_inverse(Matrix<m, m, T>::identity() + sys2.D * sys1.D, sys2.D, sys1.D); // (I_m + D2 D1)⁻¹
    const auto W_opt = detail::loop_inverse(Matrix<p, p, T>::identity() + sys1.D * sys2.D, sys1.D, sys2.D); // (I_p + D1 D2)⁻¹
    if (!V_opt || !W_opt) {
        return damp::nullopt;
    }
    const Matrix<m, m, T> V = *V_opt;
    const Matrix<p, p, T> W = *W_opt;

    const Matrix B1_V = sys1.B * V;
    const Matrix W_C1 = W * sys1.C;
    const Matrix W_D1 = W * sys1.D;

    mat::block<n1, n1>(A, 0, 0) = sys1.A - B1_V * sys2.D * sys1.C;
    if constexpr (n2 > 0) {
        mat::block<n1, n2>(A, 0, n1) = -B1_V * sys2.C;
        mat::block<n2, n1>(A, n1, 0) = sys2.B * W_C1;
        mat::block<n2, n2>(A, n1, n1) = sys2.A - sys2.B * W_D1 * sys2.C;
    }

    mat::block<n1, m>(B, 0, 0) = B1_V;
    if constexpr (n2 > 0) {
        mat::block<n2, m>(B, n1, 0) = sys2.B * W_D1;
    }

    mat::block<p, n1>(C, 0, 0) = W_C1;
    if constexpr (n2 > 0) {
        mat::block<p, n2>(C, 0, n1) = -W_D1 * sys2.C;
    }

    D = W_D1;

    mat::block<n1, nw1>(G, 0, 0) = sys1.G;
    if constexpr (n2 > 0) {
        mat::block<n2, nw2>(G, n1, nw1) = sys2.G;
    }

    mat::block<p, nv1>(H, 0, 0) = W * sys1.H;
    if constexpr (nv2 > 0) {
        mat::block<p, nv2>(H, 0, nv1) = -W_D1 * sys2.H;
    }

    return StateSpace<n1 + n2, m, p, T, nw1 + nw2, nv1 + nv2>{A, B, C, D, G, H, sys1.Ts};
}

/**
 * @brief Closes K around the last outputs and inputs of P, the lower linear fractional transformation.
 *
 * Closes the measured / controlled channels of a MIMO plant while the disturbance → performance
 * channels stay open for analysis. @p P maps [w; u] → [z; y]: its last inputs are the controls u, as many as
 * K has outputs, its last outputs the measurements y, as many as K has inputs, the rest the exogenous inputs w and performance
 * outputs z. @p K maps y → u, and the result maps w → z:
 * @f[
 *   F_l(P, K) = P_{11} + P_{12} K (I - P_{22} K)^{-1} P_{21}.
 * @f]
 * The loop is u = K y with no sign change, as MATLAB®'s lft: pass the controller negated for
 * u = −K y. With @f$ W = (I - D_{22} D_K)^{-1} @f$ (solved via LU, not an explicit inverse) the
 * measurement is @f$ y = W (C_2 x + D_{22} C_K x_K + D_{21} w) @f$ and the state is
 * @f$ [x; x_K] @f$.
 *
 * Returns @c nullopt if sample times differ or the loop is ill-posed: @f$ I - D_{22} D_K @f$
 * singular, or so close to it that @f$ \|W\|_F (\|I\|_F + \|\,|D_{22}|\,|D_K|\,\|_F) @f$
 * (entrywise magnitudes), its condition relative to the terms that form it, reaches
 * 1/(64·n·eps), n the number of measurements.
 *
 * Noise: @f$ G = \mathrm{blkdiag}(G_P, G_K) @f$; H is the exact map of P's and K's measurement
 * noise to z. Their paths into the states around the loop are not representable in the (G, H)
 * split, where only w drives states, and are dropped (as in feedback).
 *
 * @note Compare with MATLAB®'s lft(P, K) (K's sizes set the partition).
 * @see "Robust and Optimal Control" (Zhou, Doyle & Glover, 1996), §10 (linear fractional transformations)
 * @see "Multivariable Feedback Control" (Skogestad & Postlethwaite, 2005), Appendix A.7
 *
 * @param P Generalized plant, inputs [w; u], outputs [z; y]
 * @param K Controller, the measurements y in, the controls u out
 * @return The closed loop w → z, on the states of both, or @c nullopt as above
 */
template<StateSpaceModel Plant, StateSpaceModel Controller>
    requires damp::is_same_v<typename Plant::scalar, typename Controller::scalar> && (Controller::inputs <= Plant::outputs) && (Controller::outputs <= Plant::inputs)
[[nodiscard]] constexpr auto lft(const Plant& P, const Controller& K)
    -> damp::optional<detail::connected_model<Plant, Controller, Plant::inputs - Controller::outputs, Plant::outputs - Controller::inputs>> {
    if (!detail::same_sample_time(P.Ts, K.Ts)) {
        return damp::nullopt;
    }

    using T = Plant::scalar;
    constexpr size_t nx = Plant::states;
    constexpr size_t nk = Controller::states;
    constexpr size_t nu = Controller::outputs; // controls
    constexpr size_t ny = Controller::inputs;  // measurements
    constexpr size_t nw = Plant::inputs - nu;  // exogenous inputs
    constexpr size_t nz = Plant::outputs - ny; // performance outputs
    constexpr size_t NWP = Plant::process_noises;
    constexpr size_t NVP = Plant::measurement_noises;
    constexpr size_t NWK = Controller::process_noises;
    constexpr size_t NVK = Controller::measurement_noises;

    const Matrix<nx, nu, T>  B2 = mat::block<nx, nu>(P.B, 0, nw);
    const Matrix<nz, nx, T>  C1 = mat::block<nz, nx>(P.C, 0, 0);
    const Matrix<ny, nx, T>  C2 = mat::block<ny, nx>(P.C, nz, 0);
    const Matrix<nz, nw, T>  D11 = mat::block<nz, nw>(P.D, 0, 0);
    const Matrix<nz, nu, T>  D12 = mat::block<nz, nu>(P.D, 0, nw);
    const Matrix<ny, nw, T>  D21 = mat::block<ny, nw>(P.D, nz, 0);
    const Matrix<ny, nu, T>  D22 = mat::block<ny, nu>(P.D, nz, nw);
    const Matrix<nz, NVP, T> H1 = mat::block<nz, NVP>(P.H, 0, 0);
    const Matrix<ny, NVP, T> H2 = mat::block<ny, NVP>(P.H, nz, 0);

    // W = (I − D22 DK)⁻¹, refused when singular relative to the terms that form it.
    const auto W_opt = detail::loop_inverse(Matrix<ny, ny, T>::identity() - D22 * K.D, D22, K.D);
    if (!W_opt) {
        return damp::nullopt;
    }
    const Matrix<ny, ny, T> W = *W_opt;

    // y = W·(C2 x + D22 CK xK + D21 w + H2 vP + D22 HK vK), u = CK xK + DK y + HK vK.
    const Matrix<ny, nx, T>  Y_x = W * C2;
    const Matrix<ny, nk, T>  Y_k = W * D22 * K.C;
    const Matrix<ny, nw, T>  Y_w = W * D21;
    const Matrix<nu, nx, T>  U_x = K.D * Y_x;
    const Matrix<nu, nk, T>  U_k = K.C + K.D * Y_k;
    const Matrix<nu, nw, T>  U_w = K.D * Y_w;
    const Matrix<nu, NVP, T> U_vP = K.D * W * H2;
    const Matrix<nu, NVK, T> U_vK = K.H + K.D * W * D22 * K.H;

    StateSpace<nx + nk, nw, nz, T, NWP + NWK, NVP + NVK> out{};
    out.G = Matrix<nx + nk, NWP + NWK, T>{}; // blkdiag, not the square default identity
    out.H = Matrix<nz, NVP + NVK, T>{};
    mat::block<nx, nx>(out.A, 0, 0) = P.A + B2 * U_x;
    mat::block<nx, nw>(out.B, 0, 0) = mat::block<nx, nw>(P.B, 0, 0) + B2 * U_w;
    mat::block<nz, nx>(out.C, 0, 0) = C1 + D12 * U_x;
    mat::block<nx, NWP>(out.G, 0, 0) = P.G;
    if constexpr (nk > 0) {
        mat::block<nx, nk>(out.A, 0, nx) = B2 * U_k;
        mat::block<nk, nx>(out.A, nx, 0) = K.B * Y_x;
        mat::block<nk, nk>(out.A, nx, nx) = K.A + K.B * Y_k;
        mat::block<nk, nw>(out.B, nx, 0) = K.B * Y_w;
        mat::block<nz, nk>(out.C, 0, nx) = D12 * U_k;
        mat::block<nk, NWK>(out.G, nx, NWP) = K.G;
    }
    out.D = D11 + D12 * U_w;
    mat::block<nz, NVP>(out.H, 0, 0) = H1 + D12 * U_vP;
    if constexpr (NVK > 0) {
        mat::block<nz, NVK>(out.H, 0, NVP) = D12 * U_vK;
    }
    out.Ts = P.Ts;
    return out;
}

/**
 * @brief Subtracts one model's output from another's, one input to both: y = y₁ − y₂.
 *
 * @return The connected model, or an empty optional where the sample times differ
 */
template<StateSpaceModel Sys1, StateSpaceModel Sys2>
    requires damp::is_same_v<typename Sys1::scalar, typename Sys2::scalar> && (Sys1::inputs == Sys2::inputs) && (Sys1::outputs == Sys2::outputs)
[[nodiscard]] constexpr auto subtract(const Sys1& sys1, const Sys2& sys2) -> damp::optional<detail::connected_model<Sys1, Sys2, Sys1::inputs, Sys1::outputs>> {
    Sys2 negated = sys2; // −y₂: C, D, and H change sign
    negated.C = -sys2.C;
    negated.D = -sys2.D;
    negated.H = -sys2.H;
    return parallel(sys1, negated);
}

// --- Operators (MATLAB®-compatible; return optional like the free functions) ---

namespace detail {

/** @brief An operand of the StateSpace operators: a system, or the optional one an earlier operator returned. */
template<typename S>
concept state_space_operand = is_state_space_v<S> || (is_state_space_v<typename S::value_type> && damp::is_same_v<S, damp::optional<typename S::value_type>>);

/** @brief Whether an operand holds a system: a StateSpace always, an optional when engaged. */
template<state_space_operand S>
[[nodiscard]] constexpr bool holds_system([[maybe_unused]] const S& operand) {
    if constexpr (is_state_space_v<S>) {
        return true;
    } else {
        return operand.has_value();
    }
}

/** @brief The system an operand holds: itself, or the optional's value (when @ref holds_system). */
template<state_space_operand S>
[[nodiscard]] constexpr const auto& held_system(const S& operand) {
    if constexpr (is_state_space_v<S>) {
        return operand;
    } else {
        return *operand;
    }
}

} // namespace detail

/**
 * @brief Connects two models in parallel, as `parallel(sys1, sys2)` does.
 *
 * Either operand may be the optional an earlier operator returned, so a chain is checked once:
 * an empty operand gives an empty result.
 */
template<detail::state_space_operand S1, detail::state_space_operand S2>
[[nodiscard]] constexpr auto operator+(const S1& sys1, const S2& sys2) {
    using Result = decltype(parallel(detail::held_system(sys1), detail::held_system(sys2)));
    if (!detail::holds_system(sys1) || !detail::holds_system(sys2)) {
        return Result{};
    }
    return parallel(detail::held_system(sys1), detail::held_system(sys2));
}

/**
 * @brief Subtracts one model's output from another's, as `subtract(sys1, sys2)` does.
 *
 * Either operand may be the optional an earlier operator returned, so a chain is checked once:
 * an empty operand gives an empty result.
 */
template<detail::state_space_operand S1, detail::state_space_operand S2>
[[nodiscard]] constexpr auto operator-(const S1& sys1, const S2& sys2) {
    using Result = decltype(subtract(detail::held_system(sys1), detail::held_system(sys2)));
    if (!detail::holds_system(sys1) || !detail::holds_system(sys2)) {
        return Result{};
    }
    return subtract(detail::held_system(sys1), detail::held_system(sys2));
}

/**
 * @brief Connects two models in series, the right one first, as `series(sys2, sys1)` does.
 *
 * Signal path: @f$ u \to \mathrm{sys2} \to \mathrm{sys1} \to y @f$
 * (the right factor acts first), so `a * b * c` is `series(series(c, b), a)`. `series` reads left
 * to right. Either operand may be the optional an earlier operator returned, so a chain is checked
 * once: an empty operand gives an empty result.
 */
template<detail::state_space_operand S1, detail::state_space_operand S2>
[[nodiscard]] constexpr auto operator*(const S1& sys1, const S2& sys2) {
    using Result = decltype(series(detail::held_system(sys2), detail::held_system(sys1)));
    if (!detail::holds_system(sys1) || !detail::holds_system(sys2)) {
        return Result{};
    }
    return series(detail::held_system(sys2), detail::held_system(sys1));
}

/**
 * @brief Weighs one output in a mix, k · y_iy.
 *
 * A term of `mix` (a plant output fed forward into an input) and of `mix_outputs`.
 */
template<typename T = double>
struct SSFeed {
    size_t iy{};    ///< Output index (0-based)
    T      k{T{1}}; ///< Weight on that output
};

/**
 * @brief Makes a static gain y = k·u, with no states.
 *
 * As the second argument of `feedback`, it closes a unity (or weighted) loop: `feedback(plant, ss_gain(1.0))`.
 */
template<typename T = double>
[[nodiscard]] constexpr StateSpace<0, 1, 1, T> ss_gain(T k) {
    StateSpace<0, 1, 1, T> sys{};
    sys.D(0, 0) = k;
    return sys;
}

/**
 * @brief Takes the channel of a model from one input to one output, y_iy / u_iu.
 *
 * @return The channel's model, or an empty optional where @p iy or @p iu is out of range
 * @note Compare with MATLAB®'s `sys(iy + 1, iu + 1)`, whose indices count from 1.
 */
template<StateSpaceModel Sys>
[[nodiscard]] constexpr damp::optional<detail::resized_model<Sys, Sys::states, 1, 1>> select(const Sys& sys, size_t iy, size_t iu) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NV = Sys::measurement_noises;
    if (iy >= Sys::outputs || iu >= Sys::inputs) {
        return damp::nullopt;
    }
    detail::resized_model<Sys, NX, 1, 1> out{};
    out.A = sys.A;
    out.G = sys.G;
    out.Ts = sys.Ts;
    for (size_t i = 0; i < NX; ++i) {
        out.B(i, 0) = sys.B(i, iu);
    }
    for (size_t j = 0; j < NX; ++j) {
        out.C(0, j) = sys.C(iy, j);
    }
    out.D(0, 0) = sys.D(iy, iu);
    if constexpr (NV > 0) {
        for (size_t v = 0; v < NV; ++v) {
            out.H(0, v) = sys.H(iy, v);
        }
    }
    return out;
}

namespace detail {

/** @brief Each output's gain k, the feeds that read it summed, or nullopt where a feed reads no output. */
template<size_t NY, typename T, size_t NF>
[[nodiscard]] constexpr damp::optional<damp::array<T, NY>> feed_gains(const damp::array<SSFeed<T>, NF>& feeds) {
    damp::array<T, NY> k{};
    for (size_t f = 0; f < NF; ++f) {
        if (feeds[f].iy >= NY) {
            return damp::nullopt;
        }
        k[feeds[f].iy] += feeds[f].k;
    }
    return k;
}

} // namespace detail

/**
 * @brief Folds plant outputs into one input, v = g·u + Σ kᵢ·yᵢ.
 *
 * Example: a summer on a controlled-source command
 * (@f$ v_{\mathrm{sw}} = u + V_{\mathrm{out}} @f$). Returns NU=1, same NY.
 * An ill-posed algebraic loop (@f$ 1 - k^\top D_{\cdot,\mathrm{iu}} @f$ lost to
 * cancellation, relative to the terms forming it), or one that is not finite, is @c nullopt.
 *
 * Noise: G is kept; H is the exact output map of v,
 * @f$ H + D_{\cdot,\mathrm{iu}} (1 - k^\top D_{\cdot,\mathrm{iu}})^{-1} k^\top H @f$. The path of
 * measurement noise into the states through B is not representable in the (G, H) split and is
 * dropped (as in feedback).
 */
template<StateSpaceModel Sys, size_t NF>
[[nodiscard]] constexpr damp::optional<detail::resized_model<Sys, Sys::states, 1>> mix(
    const Sys&                                           sys,
    size_t                                               iu,
    typename Sys::scalar                                 path_gain,
    const damp::array<SSFeed<typename Sys::scalar>, NF>& feeds
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NY = Sys::outputs;
    constexpr size_t NV = Sys::measurement_noises;
    using T = Sys::scalar;
    const auto gains = detail::feed_gains<NY>(feeds);
    if (iu >= Sys::inputs || !gains) {
        return damp::nullopt;
    }
    const damp::array<T, NY>& kvec = *gains;

    T den = T{1};
    T den_scale = T{1};
    for (size_t i = 0; i < NY; ++i) {
        den -= kvec[i] * sys.D(i, iu);
        den_scale += damp::abs(kvec[i] * sys.D(i, iu));
    }
    if (!damp::isfinite(den) || !(damp::abs(den) > static_cast<T>(NY + 1) * T{64} * eps<T>() * den_scale)) {
        return damp::nullopt;
    }
    const T inv = T{1} / den;

    damp::array<T, NX> Ck{};
    damp::array<T, NV> Hk{};
    for (size_t i = 0; i < NY; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            Ck[j] += kvec[i] * sys.C(i, j);
        }
        for (size_t v = 0; v < NV; ++v) {
            Hk[v] += kvec[i] * sys.H(i, v);
        }
    }

    detail::resized_model<Sys, NX, 1> out{};
    out.A = sys.A;
    out.G = sys.G;
    out.Ts = sys.Ts;
    for (size_t i = 0; i < NX; ++i) {
        const T bi = sys.B(i, iu);
        out.B(i, 0) = inv * path_gain * bi;
        for (size_t j = 0; j < NX; ++j) {
            out.A(i, j) += inv * bi * Ck[j];
        }
    }
    for (size_t i = 0; i < NY; ++i) {
        const T Di = sys.D(i, iu);
        for (size_t j = 0; j < NX; ++j) {
            out.C(i, j) = sys.C(i, j) + Di * inv * Ck[j];
        }
        for (size_t v = 0; v < NV; ++v) {
            out.H(i, v) = sys.H(i, v) + Di * inv * Hk[v];
        }
        out.D(i, 0) = Di * inv * path_gain;
    }
    return out;
}

/** @brief Scales one input by the path gain, `mix` with no output fed forward. */
template<StateSpaceModel Sys>
[[nodiscard]] constexpr auto mix(const Sys& sys, size_t iu, typename Sys::scalar path_gain = 1) {
    return mix(sys, iu, path_gain, damp::array<SSFeed<typename Sys::scalar>, 0>{});
}

/**
 * @brief Combines a model's outputs into one, y = Σ αⱼ·yⱼ.
 */
template<StateSpaceModel Sys, size_t NT>
    requires(NT > 0)
[[nodiscard]] constexpr damp::optional<detail::resized_model<Sys, Sys::states, Sys::inputs, 1>> mix_outputs(
    const Sys&                                           sys,
    const damp::array<SSFeed<typename Sys::scalar>, NT>& terms
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NV = Sys::measurement_noises;
    using T = Sys::scalar;
    for (size_t t = 0; t < NT; ++t) {
        if (terms[t].iy >= Sys::outputs) {
            return damp::nullopt;
        }
    }
    detail::resized_model<Sys, NX, NU, 1> out{};
    out.A = sys.A;
    out.B = sys.B;
    out.G = sys.G;
    out.H = Matrix<1, NV, T>{}; // not the 1×1 default identity: the sum starts from zero
    out.Ts = sys.Ts;
    for (size_t t = 0; t < NT; ++t) {
        const T      k = terms[t].k;
        const size_t iy = terms[t].iy;
        for (size_t j = 0; j < NX; ++j) {
            out.C(0, j) += k * sys.C(iy, j);
        }
        for (size_t j = 0; j < NU; ++j) {
            out.D(0, j) += k * sys.D(iy, j);
        }
        for (size_t v = 0; v < NV; ++v) {
            out.H(0, v) += k * sys.H(iy, v);
        }
    }
    return out;
}

/**
 * @brief Closes unity (or weighted) negative feedback around G_loop and reads the output of G_out.
 *
 * @p G_loop and @p G_out must share A, B, and Ts (same realization, different C/D) —
 * typically `series(C, P_i)` and `series(C, P_v)` from one mixed plant. G is that of
 * @p G_loop; H is the exact map of v to the read output,
 * @f$ H_{out} - D_{out} k H_{loop} / (1 + k D_{loop}) @f$.
 * Returns @c nullopt if A, B, or Ts differ, or the loop is ill-posed (as feedback).
 */
template<SISOModel Sys>
[[nodiscard]] constexpr damp::optional<Sys> feedback_read(const Sys& G_loop, const Sys& G_out, typename Sys::scalar k = 1) {
    using T = Sys::scalar;
    if (!(G_loop.A == G_out.A) || !(G_loop.B == G_out.B) || !detail::same_sample_time(G_loop.Ts, G_out.Ts)) {
        return damp::nullopt; // not one realization read through two outputs
    }
    const auto cl = feedback(G_loop, ss_gain(k)); // refuses an ill-posed 1 + k·D_loop
    if (!cl) {
        return damp::nullopt;
    }
    const T inv = T{1} / (T{1} + (k * G_loop.D(0, 0)));
    const T Dout = G_out.D(0, 0);
    auto    out = *cl;
    for (size_t j = 0; j < Sys::states; ++j) {
        out.C(0, j) = G_out.C(0, j) - Dout * inv * k * G_loop.C(0, j);
    }
    out.D(0, 0) = Dout * inv;
    out.H = G_out.H - (G_loop.H * (Dout * inv * k));
    return out;
}

namespace detail {

/** @brief Whether every entry of @p sys is finite: A, B, C, D, G, and H. */
template<StateSpaceModel Sys>
[[nodiscard]] constexpr bool finite_model(const Sys& sys) {
    const auto finite = [](typename Sys::scalar v) { return damp::isfinite(v); };
    return mat::all_of(sys.A, finite) && mat::all_of(sys.B, finite) && mat::all_of(sys.C, finite) && mat::all_of(sys.D, finite)
        && mat::all_of(sys.G, finite) && mat::all_of(sys.H, finite);
}

} // namespace detail

namespace design::detail {
using ::damp::detail::finite_model;
using ::damp::detail::is_state_space_v;
using ::damp::detail::model_as;
using ::damp::detail::resized_model;
using ::damp::detail::same_sample_time;
} // namespace design::detail

} // namespace damp
