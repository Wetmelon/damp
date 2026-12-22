// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file disturbance.hpp
 * @brief The disturbance a design models: InputDisturbance, OutputDisturbance, PlantDisturbance, or CustomDisturbance, and the channels they enter through; and a MeasuredDisturbance, one it is given
 *
 * A disturbance model is the disturbance option of design::observer (and design::kalman),
 * design::mhe, and design::state_feedback and design::mpc with a filter: ND
 * unmeasured inputs or offsets, constant between kicks, estimated as random-walk states
 * d_{k+1} = d_k + w_d that enter the filter's model through B_d and the readings through C_d. The
 * walk's covariance is the model's own .walk, which a Kalman filter reads.
 * A disturbance model's .outputs are the ones the target holds at y_ref, every measured output when it lists none
 * (beside a TrackedOutputs, the share of its outputs d̂ corrects, every one when it lists none),
 * and at most one per input: a longer list, or none on a plant with more outputs than inputs,
 * does not compile. On readings that arrive late (OutputDelay) d is a state of the plant held
 * over the period, so each reading holds d as it was when the reading was taken (held_channel);
 * an InputDisturbance's adds to u, which the model carries there. A MeasuredDisturbance is the other kind, an input the
 * law reads each tick: the option of design::state_feedback, design::mpc, design::observer (and
 * design::kalman) and design::mhe, alone or beside a disturbance
 * model, whose d̂ then estimates only
 * what it does not measure.
 */


#include "damp/backend.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

namespace design {

namespace detail {

/**
 * @brief An option of a kind left out: the fallback a design reads it with,
 *        option<kind::X>(Absent{}, opts…), and, as a disturbance model, none (the plain filter on x).
 */
struct Absent {
    using option_kind = kind::Disturbance;        ///< Its kind of design option, as the disturbance model left out
    static constexpr bool leaves_out_kind = true; ///< Passed on among options, it counts as none given
};

/** @brief The shape of a disturbance model's walk given as `W`: none for anything else. */
template<typename W>
struct walk_shape {};

/** @brief A floating-point scalar: one disturbance's walk. */
template<typename T>
    requires damp::is_floating_point_v<T>
struct walk_shape<T> {
    static constexpr size_t size = 1; ///< The disturbances it is the walk of
    using scalar = T;                 ///< Its scalar
};

/** @brief A square matrix: the walk of as many disturbances. */
template<size_t N, typename T>
struct walk_shape<Matrix<N, N, T>> {
    static constexpr size_t size = N; ///< The disturbances it is the walk of
    using scalar = T;                 ///< Its scalar
};

/** @brief What a disturbance model's .walk deduces from: a floating-point scalar or a square Matrix. */
template<typename W>
concept WalkLike = requires { walk_shape<W>::size; };

} // namespace detail

/**
 * @brief Models an unmeasured load or actuator bias on each input as a random walk added to u, for
 *        offset-free tracking.
 *
 * The standard offset-free model for a load or an actuator bias, with one disturbance state per
 * plant input: `B_d = B` and `C_d = D`. A filter estimates `d` on `[x; d]`, and the law's target is
 * the steady state under `d̂`, so a constant load leaves no steady-state offset at the held outputs.
 *
 * @code
 * // A DC motor: x = [angle, speed], u = voltage, y = angle, under a load it does not measure
 * constexpr double kTs = 0.001; // [s]
 * constexpr StateSpace motor{
 *     .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
 *     .B = Matrix{{0.0}, {200.0}},
 *     .C = Matrix{{1.0, 0.0}},
 * };
 * // The load, in volts, may drift about 1 V in 0.1 s: q = 1² / 0.1
 * static constexpr auto kLqg = design::state_feedback(motor, kTs, design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1},
 *                                                     design::KalmanNoise{.Q = diag(0.0, 10.0), .R = 1e-6},
 *                                                     design::InputDisturbance{.walk = 10.0});
 * static constinit Law<kLqg, float> law;
 * float motor_tick(float angle_ref, float angle) {
 *     return law.step(angle_ref, angle); // the angle held at angle_ref with no offset, the load learned in d̂
 * }
 * @endcode
 *
 * `design::state_feedback` and `design::mpc` take this option beside a filter (`KalmanNoise`,
 * `ObserverPoles`, or `ObserverGain`), which is what estimates `d`. Without one it does not compile.
 * It is one of the four models of an unmeasured disturbance, of which a design takes at most one:
 * `InputDisturbance` (a load on each input), `OutputDisturbance` (an offset on each reading),
 * `PlantDisturbance` (the plant's own `G` and `H`), and `CustomDisturbance` (a `B_d` and a `C_d` of
 * your own). `design::kalman`, `design::observer`, and `design::mhe` take it alone, to estimate `d`.
 *
 * Beside a `TrackedOutputs`, `outputs` lists which of its outputs `d̂` corrects: every one when it
 * is left out. Beside an `IntegralAction`, each option must list its own outputs, or the call does
 * not compile. An output that both list, or one that is not tracked, is refused with
 * `DesignStatus::bad_index_lists`. A tracked output that neither lists is held by feedforward
 * alone, where a load leaves an offset.
 *
 * List the outputs as `InputDisturbance{0, 2}` (or `InputDisturbance{{0, 2}}`).
 * `InputDisturbance{}` corrects every tracked output, which is every measured output without a
 * `TrackedOutputs`. Give the random walk in `walk`: `InputDisturbance{.walk = 10.0}`, or
 * `InputDisturbance{.outputs = {0}, .walk = diag(1.0, 4.0)}`. A scalar is the walk of a single
 * disturbance, and a matrix gives its size.
 *
 * The walk `q` is `ND × ND` and positive definite. On a continuous plant it is a density in
 * `(units of d)²/s`, and on a discrete plant it is a covariance per step. Here `d` is in the units
 * of `u`. The disturbance drifts by @f$\sigma = \sqrt{q \tau}@f$ in @f$\tau@f$ seconds
 * (@f$\sqrt{q k}@f$ in @f$k@f$ steps on a discrete plant). Choose @f$q = \sigma^2 / \tau@f$ from
 * how far the disturbance may move in a given time: a larger `q` lets `d̂` follow it faster.
 *
 * A Kalman filter's design reads the walk (a `KalmanNoise` option, `design::kalman`, or
 * `design::mhe`). There, a model without a walk does not compile, and a walk that is not positive
 * definite (a `d` that never moves, which no filter learns) is refused with
 * `DesignStatus::bad_weights`. A filter with placed poles or a given gain (`ObserverPoles`,
 * `ObserverGain`) does not read the walk and only checks its size.
 *
 * @tparam NZ  Number of outputs held offset-free in `outputs` (0 means all tracked outputs)
 * @tparam NDW Disturbance count for `walk` (one per plant input; 0 if omitted)
 * @tparam T   Scalar type of `walk`, which must be the plant's
 *
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 */
template<size_t NZ = 0, size_t NDW = 0, typename T = double>
struct InputDisturbance {
    using option_kind = kind::Disturbance; ///< Design option kind
    // An array, so bare braces give NZ.
    size_t outputs[NZ]{}; ///< Indices of the measured outputs held offset-free, each once (left out: every tracked output)

    /**
     * @brief Random walk q of d (ND × ND, positive definite): (units of u)²/s on a continuous plant, per
     *        step on a discrete one. A Kalman filter's design does not compile without it.
     */
    Matrix<NDW, NDW, T> walk{};
};

/** @brief Input disturbance holding all tracked outputs offset-free (no explicit output list). */
template<size_t NDW, typename T>
struct InputDisturbance<0, NDW, T> {
    using option_kind = kind::Disturbance; ///< Design option kind

    /**
     * @brief Random walk q of d (ND × ND, positive definite): (units of u)²/s on a continuous plant, per
     *        step on a discrete one. A Kalman filter's design does not compile without it.
     */
    Matrix<NDW, NDW, T> walk{};
};

/** @brief InputDisturbance{0, 2}: NZ from the indices, as TrackedOutputs{0, 2}. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
InputDisturbance(I, Rest...) -> InputDisturbance<1 + sizeof...(Rest)>;
/** @brief InputDisturbance{{0, 2}} and InputDisturbance{.outputs = {0, 2}}: NZ from the braces. */
template<size_t NZ>
InputDisturbance(size_t (&&)[NZ]) -> InputDisturbance<NZ>;
/** @brief InputDisturbance{.walk = q}: the walk's size and scalar from it. */
template<detail::WalkLike W>
InputDisturbance(W) -> InputDisturbance<0, detail::walk_shape<W>::size, typename detail::walk_shape<W>::scalar>;
/** @brief InputDisturbance{.outputs = {0}, .walk = q}: NZ from the braces, the walk's size and scalar from it. */
template<size_t NZ, detail::WalkLike W>
InputDisturbance(size_t (&&)[NZ], W) -> InputDisturbance<NZ, detail::walk_shape<W>::size, typename detail::walk_shape<W>::scalar>;

/**
 * @brief Models an unmeasured offset on each reading as a random walk added to y, for offset-free
 *        tracking of the readings.
 *
 * Adds one disturbance state per measured output: `B_d = 0` and `C_d = I`. The law then holds each
 * reading itself at `y_ref`, whatever constant offset the model misses. An offset of the sensor's
 * own is not told from the plant's, so it moves the plant: use it where the reading is what must
 * be held. On a plant that integrates (a position from a speed), an offset on that reading is not
 * told from the state, and the design is refused with `DesignStatus::not_detectable`: model the
 * load as an `InputDisturbance` there.
 *
 * @code
 * // A tank's temperature, under a heat loss that the model leaves out
 * constexpr double kTs = 0.1; // [s]
 * constexpr StateSpace tank{.A = Matrix{{-0.01}}, .B = Matrix{{0.05}}, .C = Matrix{{1.0}}};
 * static constexpr auto kLqg = design::state_feedback(tank, kTs, design::LQRCost{.Q = 1.0, .R = 0.1},
 *                                                     design::KalmanNoise{.Q = 0.01, .R = 0.04},
 *                                                     design::OutputDisturbance{.walk = 1e-4});
 * static constinit Law<kLqg, float> law;
 * float tank_tick(float temp_ref, float reading) {
 *     return law.step(temp_ref, reading); // the reading held at temp_ref with no offset
 * }
 * @endcode
 *
 * `design::state_feedback` and `design::mpc` take this option beside a filter (`KalmanNoise`,
 * `ObserverPoles`, or `ObserverGain`), which is what estimates `d`. Without one it does not compile.
 * It is one of the four models of an unmeasured disturbance, of which a design takes at most one:
 * `InputDisturbance` (a load on each input), `OutputDisturbance` (an offset on each reading),
 * `PlantDisturbance` (the plant's own `G` and `H`), and `CustomDisturbance` (a `B_d` and a `C_d` of
 * your own). `design::kalman`, `design::observer`, and `design::mhe` take it alone, to estimate `d`.
 *
 * `outputs` works as in `InputDisturbance`, alone and beside a `TrackedOutputs` or an
 * `IntegralAction`: list the outputs as `OutputDisturbance{0, 2}` (or
 * `OutputDisturbance{{0, 2}}`), or write `OutputDisturbance{}` to correct every tracked output,
 * which is every measured output without a `TrackedOutputs`. `walk` is the random walk of `d`, in
 * `(units of y)²/s` on a continuous plant and per step on a discrete one, with the rules of
 * `InputDisturbance::walk`.
 *
 * @note Compare with MATLAB®'s default MPC estimator, which uses this model: a step disturbance on
 *       each measured output.
 *
 * @tparam NZ  Number of outputs held offset-free in `outputs` (0 means all tracked outputs)
 * @tparam NDW Disturbance count for `walk` (one per plant output; 0 if omitted)
 * @tparam T   Scalar type of `walk`, which must be the plant's
 *
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 */
template<size_t NZ = 0, size_t NDW = 0, typename T = double>
struct OutputDisturbance {
    using option_kind = kind::Disturbance; ///< Design option kind
    // An array, so bare braces give NZ.
    size_t outputs[NZ]{}; ///< Indices of the measured outputs held offset-free, each once (left out: every tracked output)

    /**
     * @brief Random walk q of d (ND × ND, positive definite): (units of y)²/s on a continuous plant, per
     *        step on a discrete one. A Kalman filter's design does not compile without it.
     */
    Matrix<NDW, NDW, T> walk{};
};

/** @brief Output disturbance holding all tracked outputs offset-free (no explicit output list). */
template<size_t NDW, typename T>
struct OutputDisturbance<0, NDW, T> {
    using option_kind = kind::Disturbance; ///< Design option kind

    /**
     * @brief Random walk q of d (ND × ND, positive definite): (units of y)²/s on a continuous plant, per
     *        step on a discrete one. A Kalman filter's design does not compile without it.
     */
    Matrix<NDW, NDW, T> walk{};
};

/** @brief OutputDisturbance{0, 2}: NZ from the indices, as TrackedOutputs{0, 2}. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
OutputDisturbance(I, Rest...) -> OutputDisturbance<1 + sizeof...(Rest)>;
/** @brief OutputDisturbance{{0, 2}} and OutputDisturbance{.outputs = {0, 2}}: NZ from the braces. */
template<size_t NZ>
OutputDisturbance(size_t (&&)[NZ]) -> OutputDisturbance<NZ>;
/** @brief OutputDisturbance{.walk = q}: the walk's size and scalar from it. */
template<detail::WalkLike W>
OutputDisturbance(W) -> OutputDisturbance<0, detail::walk_shape<W>::size, typename detail::walk_shape<W>::scalar>;
/** @brief OutputDisturbance{.outputs = {0}, .walk = q}: NZ from the braces, the walk's size and scalar from it. */
template<size_t NZ, detail::WalkLike W>
OutputDisturbance(size_t (&&)[NZ], W) -> OutputDisturbance<NZ, detail::walk_shape<W>::size, typename detail::walk_shape<W>::scalar>;

/**
 * @brief Models an unmeasured disturbance entering through the plant's own disturbance matrices,
 *        B_d = G and C_d = H.
 *
 * Adds one random-walk disturbance state per column of `G`. The plant must name both `G` and `H`,
 * with the same number of columns (`NV == NW > 0`), or the call does not compile: the noise
 * convention `G = I` of a plant that names neither is not a disturbance channel.
 *
 * Use it when `G` and `H` already describe how an external force enters the dynamics and the
 * sensors, such as a force on a carriage that an accelerometer also reads. Process and measurement
 * noise still enter through `G` and `H`.
 *
 * `design::state_feedback` and `design::mpc` take this option beside a filter (`KalmanNoise`,
 * `ObserverPoles`, or `ObserverGain`), which is what estimates `d`. Without one it does not compile.
 * `outputs` and `walk` follow the rules of `InputDisturbance`: for example,
 * `PlantDisturbance{.walk = 0.5}` beside a `KalmanNoise`.
 * It is one of the four models of an unmeasured disturbance, of which a design takes at most one:
 * `InputDisturbance` (a load on each input), `OutputDisturbance` (an offset on each reading),
 * `PlantDisturbance` (the plant's own `G` and `H`), and `CustomDisturbance` (a `B_d` and a `C_d` of
 * your own). `design::kalman`, `design::observer`, and `design::mhe` take it alone, to estimate `d`.
 *
 * @tparam NZ  Number of outputs held offset-free in `outputs` (0 means all tracked outputs)
 * @tparam NDW Disturbance count for `walk` (one per column of G; 0 if omitted)
 * @tparam T   Scalar type of `walk`, which must be the plant's
 *
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 */
template<size_t NZ = 0, size_t NDW = 0, typename T = double>
struct PlantDisturbance {
    using option_kind = kind::Disturbance; ///< Design option kind
    // An array, so bare braces give NZ.
    size_t outputs[NZ]{}; ///< Indices of the measured outputs held offset-free, each once (left out: every tracked output)

    /**
     * @brief Random walk q of d (ND × ND, positive definite): (units of d)²/s on a continuous plant, per
     *        step on a discrete one. A Kalman filter's design does not compile without it.
     */
    Matrix<NDW, NDW, T> walk{};
};

/** @brief Plant disturbance holding all tracked outputs offset-free (no explicit output list). */
template<size_t NDW, typename T>
struct PlantDisturbance<0, NDW, T> {
    using option_kind = kind::Disturbance; ///< Design option kind

    /**
     * @brief Random walk q of d (ND × ND, positive definite): (units of d)²/s on a continuous plant, per
     *        step on a discrete one. A Kalman filter's design does not compile without it.
     */
    Matrix<NDW, NDW, T> walk{};
};

/** @brief PlantDisturbance{0, 2}: NZ from the indices, as TrackedOutputs{0, 2}. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
PlantDisturbance(I, Rest...) -> PlantDisturbance<1 + sizeof...(Rest)>;
/** @brief PlantDisturbance{{0, 2}} and PlantDisturbance{.outputs = {0, 2}}: NZ from the braces. */
template<size_t NZ>
PlantDisturbance(size_t (&&)[NZ]) -> PlantDisturbance<NZ>;
/** @brief PlantDisturbance{.walk = q}: the walk's size and scalar from it. */
template<detail::WalkLike W>
PlantDisturbance(W) -> PlantDisturbance<0, detail::walk_shape<W>::size, typename detail::walk_shape<W>::scalar>;
/** @brief PlantDisturbance{.outputs = {0}, .walk = q}: NZ from the braces, the walk's size and scalar from it. */
template<size_t NZ, detail::WalkLike W>
PlantDisturbance(size_t (&&)[NZ], W) -> PlantDisturbance<NZ, detail::walk_shape<W>::size, typename detail::walk_shape<W>::scalar>;

/**
 * @brief Models an unmeasured disturbance with custom coupling matrices B_d (into states) and
 *        optional C_d (into measurements).
 *
 * `Bd` (`NX × ND`) is in the plant's time domain: continuous on a continuous plant, where it is
 * discretized with the plant by ZOH, and per step on a discrete one. With an `OutputDelay`, the
 * filter's model is the delayed discretization of `[A, B_d; 0, 0]` read through `[C, C_d]`, so each
 * late reading holds the disturbance as it was when the reading was taken.
 *
 * `design::state_feedback` and `design::mpc` take this option beside a filter (`KalmanNoise`,
 * `ObserverPoles`, or `ObserverGain`), which is what estimates `d`. Without one it does not compile.
 * `outputs` works as in `InputDisturbance`, alone and beside a `TrackedOutputs` or an
 * `IntegralAction`.
 * It is one of the four models of an unmeasured disturbance, of which a design takes at most one:
 * `InputDisturbance` (a load on each input), `OutputDisturbance` (an offset on each reading),
 * `PlantDisturbance` (the plant's own `G` and `H`), and `CustomDisturbance` (a `B_d` and a `C_d` of
 * your own). `design::kalman`, `design::observer`, and `design::mhe` take it alone, to estimate `d`.
 *
 * The sizes come from the fields:
 * `CustomDisturbance{.Bd = Bd, .Cd = Cd, .outputs = {0}, .walk = q}`. With `Cd` left out, `d` does
 * not reach the measurements directly (@f$C_d = 0@f$). Sizes or a scalar type other than the
 * plant's do not compile. An entry of `Bd` or `Cd` that is not finite is refused with
 * `DesignStatus::non_finite_model`.
 *
 * `walk` is the random walk of `d`, as in `InputDisturbance`. A scalar walk works in every form.
 * When the only field after `Bd` is a matrix, its shape decides what it is: a square `ND × ND`
 * matrix with `ND ≥ 2` is the walk, and any other shape is `Cd`. A `1 × 1` matrix there is
 * therefore `Cd`, so give the walk of a single disturbance as a scalar. A square `Cd` with
 * `ND ≥ 2` and neither `walk` nor `outputs`, which only a design without a Kalman filter takes,
 * needs the template arguments named. It does not compile otherwise.
 *
 * @tparam NX  Plant state count
 * @tparam NY  Measured output count (0 when `Cd` is omitted, meaning C_d = 0)
 * @tparam ND  Disturbance state count
 * @tparam NZ  Number of outputs held offset-free in `outputs` (0 means all tracked outputs)
 * @tparam T   Scalar type, which must be the plant's
 * @tparam NDW Disturbance count for `walk` (matches ND; 0 if omitted)
 *
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 */
template<size_t NX, size_t NY = 0, size_t ND = 1, size_t NZ = 0, typename T = double, size_t NDW = 0>
struct CustomDisturbance {
    using option_kind = kind::Disturbance; ///< Design option kind
    static constexpr size_t ny = NY;       ///< Output count of C_d (0 if omitted)
    static constexpr size_t nd = ND;       ///< Disturbance state count
    Matrix<NX, ND, T>       Bd{};          ///< B_d (NX × ND): how d enters the plant's state update, in the plant's time domain
    Matrix<NY, ND, T>       Cd{};          ///< C_d (NY × ND): how d enters the readings directly (left out: zero)
    // An array, so bare braces give NZ.
    size_t outputs[NZ]{}; ///< Indices of the measured outputs held offset-free, each once (left out: every tracked output)

    /**
     * @brief Random walk q of d (ND × ND, positive definite): (units of d)²/s on a continuous plant, per
     *        step on a discrete one. A Kalman filter's design does not compile without it.
     */
    Matrix<NDW, NDW, T> walk{};
};

/** @brief Custom disturbance holding all tracked outputs offset-free (no explicit output list). */
template<size_t NX, size_t NY, size_t ND, typename T, size_t NDW>
struct CustomDisturbance<NX, NY, ND, 0, T, NDW> {
    using option_kind = kind::Disturbance; ///< Design option kind
    static constexpr size_t ny = NY;       ///< Output count of C_d (0 if omitted)
    static constexpr size_t nd = ND;       ///< Disturbance state count
    Matrix<NX, ND, T>       Bd{};          ///< B_d (NX × ND): how d enters the plant's state update, in the plant's time domain
    Matrix<NY, ND, T>       Cd{};          ///< C_d (NY × ND): how d enters the readings directly (left out: zero)

    /**
     * @brief Random walk q of d (ND × ND, positive definite): (units of d)²/s on a continuous plant, per
     *        step on a discrete one. A Kalman filter's design does not compile without it.
     */
    Matrix<NDW, NDW, T> walk{};
};

// Sizes from the fields, in order: B_d, then C_d, the outputs, and the walk, each or none. B_d gives
// NX, ND, and the scalar. A guide reads the fields in order, not by name, so a matrix right after B_d
// is the walk when it is ND × ND with ND ≥ 2 and C_d otherwise: a Kalman filter requires the walk, so
// B_d and a walk is the form written; one disturbance's walk is a scalar, which leaves 1 × 1 to C_d
// (a SISO plant's D); a square C_d of two or more rows alone (no filter reads a walk) names the type.

/** @brief CustomDisturbance{.Bd = Bd}: d reaches no reading. */
template<size_t NX, size_t ND, typename T>
CustomDisturbance(Matrix<NX, ND, T>) -> CustomDisturbance<NX, 0, ND, 0, T>;
/** @brief CustomDisturbance{.Bd = Bd, .Cd = Cd}: a C_d that is not ND × ND, or 1 × 1 (a square one of two or more rows alone names the type). */
template<size_t NX, size_t NY, size_t ND, typename T>
    requires(NY != ND || ND == 1)
CustomDisturbance(Matrix<NX, ND, T>, Matrix<NY, ND, T>) -> CustomDisturbance<NX, NY, ND, 0, T>;
/** @brief CustomDisturbance{.Bd = Bd, .walk = q}: a matrix walk, ND × ND, two or more disturbances (one's is a scalar). */
template<size_t NX, size_t ND, typename T>
    requires(ND > 1)
CustomDisturbance(Matrix<NX, ND, T>, Matrix<ND, ND, T>) -> CustomDisturbance<NX, 0, ND, 0, T, ND>;
/** @brief CustomDisturbance{.Bd = Bd, .outputs = {0}}: NZ from the braces. */
template<size_t NX, size_t ND, size_t NZ, typename T>
CustomDisturbance(Matrix<NX, ND, T>, size_t (&&)[NZ]) -> CustomDisturbance<NX, 0, ND, NZ, T>;
/** @brief CustomDisturbance{.Bd = Bd, .Cd = Cd, .outputs = {0}}: NZ from the braces. */
template<size_t NX, size_t NY, size_t ND, size_t NZ, typename T>
CustomDisturbance(Matrix<NX, ND, T>, Matrix<NY, ND, T>, size_t (&&)[NZ]) -> CustomDisturbance<NX, NY, ND, NZ, T>;
/** @brief CustomDisturbance{.Bd = Bd, .walk = q}: a scalar walk, one disturbance's. */
template<size_t NX, size_t ND, typename T, typename W>
    requires damp::is_floating_point_v<W>
CustomDisturbance(Matrix<NX, ND, T>, W) -> CustomDisturbance<NX, 0, ND, 0, T, 1>;
/** @brief CustomDisturbance{.Bd = Bd, .Cd = Cd, .walk = q}. */
template<size_t NX, size_t NY, size_t ND, typename T, detail::WalkLike W>
CustomDisturbance(Matrix<NX, ND, T>, Matrix<NY, ND, T>, W) -> CustomDisturbance<NX, NY, ND, 0, T, detail::walk_shape<W>::size>;
/** @brief CustomDisturbance{.Bd = Bd, .outputs = {0}, .walk = q}: NZ from the braces. */
template<size_t NX, size_t ND, size_t NZ, typename T, detail::WalkLike W>
CustomDisturbance(Matrix<NX, ND, T>, size_t (&&)[NZ], W) -> CustomDisturbance<NX, 0, ND, NZ, T, detail::walk_shape<W>::size>;
/** @brief CustomDisturbance{.Bd = Bd, .Cd = Cd, .outputs = {0}, .walk = q}: NZ from the braces. */
template<size_t NX, size_t NY, size_t ND, size_t NZ, typename T, detail::WalkLike W>
CustomDisturbance(Matrix<NX, ND, T>, Matrix<NY, ND, T>, size_t (&&)[NZ], W) -> CustomDisturbance<NX, NY, ND, NZ, T, detail::walk_shape<W>::size>;

/**
 * @brief Feeds forward an input you measure but don't command, such as a load torque, a feed rate,
 *        or the ambient temperature, read each tick.
 *
 * The law's target becomes the steady state under the measured disturbance `d` (`res.target`, whose
 * `target_d` maps `[d̂; d]`). An LQ law computes
 * @f$u = u_t(y_{\text{ref}}, d) - K(x - x_t(y_{\text{ref}}, d))@f$. An MPC poses its QP about that
 * target and holds `d` constant over the horizon. Where you know `d` ahead, a `DisturbancePreview` beside
 * this option lets each tick give its value at every period of the horizon.
 *
 * The runtime takes `d` each tick, after the reference and its feedforward: `control(y_ref, d)`,
 * `control(y_ref, x_ref, u_ref, d)`, `step(y_ref, d, m)`, or `step(y_ref, x_ref, u_ref, d, m)`. A
 * regulator takes no `y_ref`: `control(d)`, `step(d, m)`.
 *
 * A filter (`KalmanNoise`, `ObserverPoles`, `ObserverGain`, or the window of an MHE) takes `d` as a
 * known input after `u`, with input matrix `[B, B_d]` and its noise unchanged. Beside a disturbance
 * model, its `d̂` then estimates only the part of the load that is not measured.
 *
 * A regulator (no `TrackedOutputs`, `IntegralAction`, or disturbance model) holds every output at 0
 * under `d`. With as many outputs as inputs and no unique steady state, it is refused with
 * `DesignStatus::singular`. With more outputs than inputs, no steady state holds them all (a motor
 * law that reads both speed and current under a load torque), and the design does not compile.
 * List the outputs to hold, at most one per input, with `TrackedOutputs{{i, ...}}`, and pass
 * `y_ref = 0`.
 *
 * `Bd` is in the plant's time domain: continuous on a continuous plant, where it is discretized
 * with the plant by ZOH (`d` held over the period), and per step on a discrete one. With an
 * `InputDelay`, `d` enters the plant directly and not the delay states, because it is not a
 * command. With an `OutputDelay`, a late reading holds the plant's motion under `d` up to when it
 * was taken. Unlike a disturbance model, `d` is read and not estimated, and it does not reach the
 * readings directly.
 *
 * @code
 * // A DC motor: x = [angle, speed], u = voltage, under a load torque a sensor reads, in volts
 * constexpr double kTs = 0.001; // [s]
 * constexpr StateSpace motor{
 *     .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
 *     .B = Matrix{{0.0}, {200.0}},
 *     .C = Matrix{{1.0, 0.0}},
 * };
 * // The load enters as the voltage does, against it
 * static constexpr auto kLqr = design::state_feedback(motor, kTs, design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1},
 *                                                     design::TrackedOutputs{0},
 *                                                     design::MeasuredDisturbance{.Bd = Matrix{{0.0}, {-200.0}}});
 * static constinit Law<kLqr, float> law;
 * float motor_tick(float angle_ref, float load, const ColVec<2, float>& x) {
 *     return law.step(angle_ref, ColVec{load}, x); // the load read now, then the measured state
 * }
 * @endcode
 *
 * `MeasuredDisturbance{Bd}` and `MeasuredDisturbance{.Bd = Bd}` take `NX`, `NM`, and the scalar type
 * from the matrix. A scalar is one state's and one input's: `MeasuredDisturbance{.Bd = 0.5}`. `Bd`
 * has one row per plant state, in the plant's scalar type; another size or type does not compile.
 * An entry that is not finite is refused with `DesignStatus::non_finite_model`.
 *
 * @note Compare with MATLAB®'s measured-disturbance channels (`setmpcsignals`, `'MD'`).
 * @tparam NX Plant state count
 * @tparam NM Measured-disturbance input count
 * @tparam T  Scalar type, which must be the plant's
 */
template<size_t NX, size_t NM, typename T = double>
struct MeasuredDisturbance {
    using option_kind = kind::MeasuredDisturbance; ///< Design option kind
    static constexpr size_t inputs = NM;           ///< Number of measured disturbance inputs
    Matrix<NX, NM, T>       Bd{};                  ///< B_d (NX × NM): how d enters the plant's state update, in the plant's time domain
};

/** @brief Sizes from the matrix: `MeasuredDisturbance{Bd}`. */
template<size_t NX, size_t NM, typename T>
MeasuredDisturbance(Matrix<NX, NM, T>) -> MeasuredDisturbance<NX, NM, T>;
/** @brief MeasuredDisturbance{.Bd = b}: one state, one measured input, as Gain{.K = k}. */
template<typename T>
    requires damp::is_floating_point_v<T>
MeasuredDisturbance(T) -> MeasuredDisturbance<1, 1, T>;

namespace detail {

/** @brief The measured disturbance among a call's options, on a plant of NX states in T: none (NM = 0) without one. */
template<size_t NX, typename T, typename... Opts>
[[nodiscard]] constexpr auto measured_of(const Opts&... opts) {
    using M = option_t<kind::MeasuredDisturbance, MeasuredDisturbance<NX, 0, T>, Opts...>;
    static_assert(
        damp::is_same_v<M, MeasuredDisturbance<NX, M::inputs, T>>,
        "The measured disturbance enters the plant's states: MeasuredDisturbance{.Bd = Matrix<NX, NM>{...}}, a row per plant state, in the plant's scalar."
    );
    return option<kind::MeasuredDisturbance>(MeasuredDisturbance<NX, 0, T>{}, opts...);
}

/**
 * @brief Where a disturbance enters: @c Bd on the filter's model before the disturbance (NXE
 *        states), @c Cd on the readings, and @c Bd_c on the continuous plant (the Van Loan noise
 *        of a continuous design).
 */
template<size_t NX, size_t NXE, size_t NY, size_t ND, typename T>
struct DisturbanceChannels {
    Matrix<NXE, ND, T> Bd{};   ///< Into the discrete state update of the filter's model
    Matrix<NY, ND, T>  Cd{};   ///< Into the readings
    Matrix<NX, ND, T>  Bd_c{}; ///< Into the continuous plant (Van Loan of the random walk)
};

/** @brief Whether a disturbance's channels are finite: B_d on the model and on the continuous plant, and C_d. A filter design refuses one that is not with DesignStatus::non_finite_model, as the target's design does. */
template<size_t NX, size_t NXE, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr bool finite_channels(const DisturbanceChannels<NX, NXE, NY, ND, T>& ch) {
    const auto finite = [](T v) { return damp::isfinite(v); };
    return mat::all_of(ch.Bd, finite) && mat::all_of(ch.Cd, finite) && mat::all_of(ch.Bd_c, finite);
}

/**
 * @brief Where a disturbance d held over the period enters the model a design is on, d entering
 *        the plant's states through @p Bd and the readings through `Cd`: B_d ZOH'd with a
 *        continuous plant at @p Ts, per step on a discrete one (@p D plant), on the plant's
 *        states; none on an input's delay states; and on a late reading's delay states what the
 *        plant moved under d and what C_d read of it when the reading was taken.
 *
 * The model is the delayed discretization of the plant with d as a state of no dynamics,
 * [A, B_d; 0, 0] read through [C, C_d]; its d columns are those of
 * discretize(StateSpace{A, B_d, C, C_d}, Ts, OutputDelay) on the delay states: a reading taken s
 * into the period loads (C·∫₀ˢ e^{Aη} dη·B_d + C_d)·d, whatever the input's delay, so a model
 * with both delays reads exactly the same d, and @c Cd keeps C_d on an output read at once, none
 * on a late one. Without an OutputDelay @c Cd is @p Cd.
 * @return The channels, @c Bd on the model's NX + delay_states rows and @c Bd_c = @p Bd; nullopt
 *         on a non-finite entry
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND, typename Delay>
[[nodiscard]] constexpr damp::optional<DisturbanceChannels<NX, NX + delay_states<Delay, NU, NY>, NY, ND, T>> held_channel(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        Ts,
    const Matrix<NX, ND, T>&                 Bd,
    const Matrix<NY, ND, T>&                 Cd,
    const Delay&                             delay
) {
    constexpr size_t                                                     NOD = output_delay_states<Delay>;
    DisturbanceChannels<NX, NX + delay_states<Delay, NU, NY>, NY, ND, T> out{.Cd = Cd, .Bd_c = Bd};
    const auto                                                           finite = [](T v) { return damp::isfinite(v); };
    if constexpr (ND == 0) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        static_cast<void>(finite);
        return out; // none: no exponential to take
    } else if (!mat::all_of(Bd, finite) || !mat::all_of(Cd, finite)) {
        return damp::nullopt; // the exponential would carry it; refused before
    } else if constexpr (D == Domain::plant) {
        static_cast<void>(Ts);
        static_cast<void>(delay);
        mat::block<NX, ND>(out.Bd, 0, 0) = Bd;
    } else if constexpr (NOD == 0) {
        static_cast<void>(delay);
        const auto d = ::damp::discretize(StateSpace<NX, ND, 1, T>{.A = sys.A, .B = Bd}, Ts);
        if (!d) {
            return damp::nullopt;
        }
        mat::block<NX, ND>(out.Bd, 0, 0) = d->B;
    } else {
        const auto d = ::damp::discretize(StateSpace<NX, ND, NY, T>{.A = sys.A, .B = Bd, .C = sys.C, .D = Cd}, Ts, delay.output);
        if (!d) {
            return damp::nullopt;
        }
        constexpr size_t first = NX + (input_delay_states<Delay> * NU); // the late readings' delay states, after the input's
        mat::block<NX, ND>(out.Bd, 0, 0) = mat::block<NX, ND>(d->B, 0, 0);
        mat::block<NOD * NY, ND>(out.Bd, first, 0) = mat::block<NOD * NY, ND>(d->B, NX, 0);
        out.Cd = d->D;
    }
    return out;
}

/**
 * @brief Where a measured disturbance enters the model a design is on (held_channel, C_d = 0): its
 *        B_d on the plant's states, ZOH'd with a continuous plant at @p Ts (d held over the
 *        period), per step on a discrete one (@p D plant); none on an input's delay states; and
 *        on a late reading's delay states what the plant moved under it until the reading was
 *        taken, C·∫₀ˢ e^{Aη} dη·B_d·d.
 * @return The channel on the model's NX + delay_states rows; nullopt on a non-finite entry
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NM, typename Delay>
[[nodiscard]] constexpr damp::optional<Matrix<NX + delay_states<Delay, NU, NY>, NM, T>> measured_channel(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        Ts,
    const MeasuredDisturbance<NX, NM, T>&    measured,
    const Delay&                             delay
) {
    const auto channel = held_channel<D>(sys, Ts, measured.Bd, Matrix<NY, NM, T>{}, delay);
    if (!channel) {
        return damp::nullopt;
    }
    return channel->Bd;
}

/** @brief @p left then @p right, side by side: the channels of an estimated disturbance, then a measured one's. */
template<size_t R, size_t CL, size_t CR, typename T>
constexpr Matrix<R, CL + CR, T> side_by_side(const Matrix<R, CL, T>& left, const Matrix<R, CR, T>& right) {
    Matrix<R, CL + CR, T> out{};
    if constexpr (CL > 0) {
        mat::block<R, CL>(out, 0, 0) = left;
    }
    if constexpr (CR > 0) {
        mat::block<R, CR>(out, 0, CL) = right;
    }
    return out;
}

} // namespace detail

/** @brief A disturbance model with states: InputDisturbance, OutputDisturbance, PlantDisturbance, or CustomDisturbance (every one but Absent). */
template<typename S>
concept DisturbanceModel = OptionOf<S, kind::Disturbance> && !damp::is_same_v<damp::remove_cvref_t<S>, detail::Absent>;

namespace detail {

/** @brief Whether a disturbance model fits a plant of NX states and NY outputs in T: a CustomDisturbance of those sizes (C_d left out or NY rows) and scalar; every other one. */
template<typename Spec, size_t NX, size_t NY, typename T>
inline constexpr bool disturbance_fits = true;

/** @brief A CustomDisturbance fits a plant of its sizes and scalar (NYD 0: C_d left out). */
template<size_t NXD, size_t NYD, size_t ND, size_t NZ, typename U, size_t NDW, size_t NX, size_t NY, typename T>
inline constexpr bool disturbance_fits<CustomDisturbance<NXD, NYD, ND, NZ, U, NDW>, NX, NY, T> = (NXD == NX) && (NYD == NY || NYD == 0) && damp::is_same_v<U, T>;

} // namespace detail

/** @brief A disturbance model on a plant of NX states and NY outputs in T: a CustomDisturbance of those sizes and scalar, or one that takes the plant's own. */
template<typename S, size_t NX, size_t NY, typename T>
concept DisturbanceModelFor = DisturbanceModel<S> && detail::disturbance_fits<damp::remove_cvref_t<S>, NX, NY, T>;

namespace detail {

/** @brief Whether @p S is the disturbance model @p Tmpl of some list and walk: InputDisturbance<NZ, NDW, T>, OutputDisturbance<…>, PlantDisturbance<…>. */
template<typename S, template<size_t, size_t, typename> class Tmpl>
inline constexpr bool instance_of = false;

/** @brief @p Tmpl<NZ, NDW, T>. */
template<size_t NZ, size_t NDW, typename T, template<size_t, size_t, typename> class Tmpl>
inline constexpr bool instance_of<Tmpl<NZ, NDW, T>, Tmpl> = true;

/** @brief An option that lists outputs: a disturbance model or TrackedOutputs with an .outputs list (none: every output). */
template<typename S>
concept ListsOutputs = requires(const S& spec) { spec.outputs; };

/** @brief How many outputs @p Spec lists in its .outputs: 0 when it lists none (every output). */
template<typename Spec>
inline constexpr size_t outputs_listed = [] {
    if constexpr (ListsOutputs<Spec>) {
        return sizeof(Spec::outputs) / sizeof(size_t);
    } else {
        return size_t{0};
    }
}();

/**
 * @brief The disturbance states of @p Spec on a plant with NU inputs, NY outputs, and NW columns of
 *        G: one per input (InputDisturbance), per output (OutputDisturbance), per column of G
 *        (PlantDisturbance), or the model's own (CustomDisturbance); none for Absent and
 *        TrackedOutputs.
 */
template<typename Spec, size_t NU, size_t NY, size_t NW>
inline constexpr size_t disturbance_states = [] {
    if constexpr (instance_of<Spec, InputDisturbance>) {
        return NU;
    } else if constexpr (instance_of<Spec, OutputDisturbance>) {
        return NY;
    } else if constexpr (instance_of<Spec, PlantDisturbance>) {
        return NW;
    } else if constexpr (DisturbanceModel<Spec>) {
        return Spec::nd;
    } else {
        return size_t{0};
    }
}();

/** @brief The disturbances a disturbance model's .walk is sized for: 0 for one that gives none, and for Absent and TrackedOutputs. */
template<typename Spec>
inline constexpr size_t walk_states = [] {
    if constexpr (requires(const Spec& spec) { spec.walk; }) {
        return decltype(Spec::walk)::rows();
    } else {
        return size_t{0};
    }
}();

/** @brief Whether a disturbance model's walk fits its ND disturbances in T: none given, or ND × ND in T. */
template<typename Spec, size_t ND, typename T>
inline constexpr bool walk_fits = [] {
    if constexpr (walk_states<Spec> == 0) {
        return true;
    } else {
        return walk_states<Spec> == ND && damp::is_same_v<typename decltype(Spec::walk)::value_type, T>;
    }
}();

/** @brief Whether a design's filter reads a disturbance model's random walk: a Kalman filter's covariance does, a gain placed or given does not. */
enum class Walk : uint8_t {
    unread, ///< No Kalman filter reads it: a walk may be left out
    read,   ///< A Kalman filter on [x; d] reads it: the walk is required
};

/**
 * @brief The compile-time check of a disturbance model's walk, on a model that fits its plant: given
 *        where a Kalman filter reads it (@p W read), and ND × ND in T wherever it is given.
 * @return It is
 */
template<typename Spec, size_t ND, typename T, Walk W>
consteval bool check_walk() {
    constexpr bool given = W == Walk::unread || walk_states<Spec> > 0;
    constexpr bool sized = walk_fits<Spec, ND, T>;
    static_assert(
        given,
        "A Kalman filter on [x; d] reads d's random walk from the disturbance model: InputDisturbance{.walk = q}, and so on OutputDisturbance, PlantDisturbance "
        "and CustomDisturbance. q is ND x ND, a density in (units of d)^2/s on a continuous plant (d drifts sqrt(q*tau) in tau seconds), a covariance per step on a discrete one."
    );
    static_assert(
        sized,
        "A disturbance model's .walk is ND x ND in the plant's scalar, ND its disturbances: one per input (InputDisturbance), per output (OutputDisturbance), "
        "per column of G (PlantDisturbance), per column of B_d (CustomDisturbance). A scalar is one disturbance's: diag(q1, q2) for two."
    );
    return given && sized;
}

/**
 * @brief The compile-time check of the disturbance model among @p Opts, the same in every design:
 *        none, or one on the plant of NX states and NY outputs in T (DisturbanceModelFor), a
 *        PlantDisturbance on a plant that names its G and H (NW > 0 columns of each), and its walk
 *        (check_walk): given where a Kalman filter reads it (@p W read: a KalmanNoise among
 *        design::state_feedback's or design::mpc's options, design::kalman, design::mhe), and
 *        sized wherever it is given. A plant that names no G has its noise read on every state
 *        (G = I) by a filter's design and none at all by steady_state_target's, so the channel would
 *        be NX disturbances in one and none in the other.
 * @return It is
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, Walk W, typename... Opts>
consteval bool check_disturbance() {
    using Spec = option_t<kind::Disturbance, detail::Absent, Opts...>;
    constexpr bool fits = !DisturbanceModel<Spec> || DisturbanceModelFor<Spec, NX, NY, T>;
    constexpr bool named = !instance_of<Spec, PlantDisturbance> || (NW > 0 && NV == NW);
    static_assert(fits, "A CustomDisturbance is on the plant's states and outputs (or leaves C_d out), in the plant's scalar.");
    static_assert(
        named,
        "PlantDisturbance is the plant's own channel, B_d = G and C_d = H: a plant that names both, StateSpace<NX, NU, NY, T, NW, NV> with NV = NW > 0. "
        "On a plant that names neither, give the channel: CustomDisturbance{.Bd = ..., .Cd = ...}."
    );
    if constexpr (fits && named && DisturbanceModel<Spec>) {
        return check_walk<Spec, disturbance_states<Spec, NU, NY, NW>, T, W>(); // NW > 0 where a PlantDisturbance reads it
    } else {
        return fits && named;
    }
}

/**
 * @brief The listed measured outputs, checked (in range, each once), or every output when none
 *        is listed.
 */
template<size_t NY, size_t NS>
[[nodiscard]] constexpr damp::optional<damp::array<size_t, (NS == 0) ? NY : NS>> selected_outputs(const damp::array<size_t, NS>& listed) {
    constexpr size_t        NZ = (NS == 0) ? NY : NS;
    damp::array<size_t, NZ> rows{};
    for (size_t i = 0; i < NZ; ++i) {
        if constexpr (NS == 0) {
            rows[i] = i;
        } else {
            rows[i] = listed[i];
        }
        if (rows[i] >= NY) {
            return damp::nullopt;
        }
        for (size_t j = 0; j < i; ++j) {
            if (rows[j] == rows[i]) {
                return damp::nullopt;
            }
        }
    }
    return rows;
}

/** @brief Ci of the integrators on the listed outputs, one row each; nullopt for an index out of range or listed twice. */
template<size_t NI, size_t NY, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NI, NY, T>> output_selector(const damp::array<size_t, NI>& outputs) {
    const auto rows = selected_outputs<NY>(outputs);
    if (!rows) {
        return damp::nullopt;
    }
    Matrix<NI, NY, T> Ci{};
    for (size_t i = 0; i < NI; ++i) {
        Ci(i, (*rows)[i]) = T{1};
    }
    return Ci;
}

/**
 * @brief The channels a disturbance model enters through: into the discrete state update of the
 *        filter's @p model (the plant, then its delay states), into the readings, and into the
 *        continuous @p plant (Van Loan of the walk); none without a disturbance model
 *        (Absent, TrackedOutputs).
 *
 * | Disturbance model | B_d | C_d |
 * | --- | --- | --- |
 * | InputDisturbance | the model's B: d adds to u, through any delay states, so on a model with them none of its walk acts within the period (B_d,c = 0) | the model's D |
 * | OutputDisturbance | 0 | I: a bias on each reading |
 * | PlantDisturbance | the model's G, off the delay states | the plant's H |
 * | CustomDisturbance | its B_d on the plant's states, ZOH'd on a continuous plant | its C_d (zero left out) |
 */
template<typename Spec, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NXE, size_t NWE, size_t NVE>
[[nodiscard]] constexpr DisturbanceChannels<NX, NXE, NY, disturbance_states<Spec, NU, NY, NW>, T> disturbance_channels(
    const Spec&                                 spec,
    const StateSpace<NX, NU, NY, T, NW, NV>&    plant,
    const StateSpace<NXE, NU, NY, T, NWE, NVE>& model,
    T                                           Ts
) {
    constexpr size_t ND = disturbance_states<Spec, NU, NY, NW>;
    using Channels = DisturbanceChannels<NX, NXE, NY, ND, T>;
    if constexpr (instance_of<Spec, InputDisturbance>) {
        if constexpr (NXE == NX) {
            return Channels{.Bd = model.B, .Cd = model.D, .Bd_c = plant.B};
        } else {
            return Channels{.Bd = model.B, .Cd = model.D};
        }
    } else if constexpr (instance_of<Spec, OutputDisturbance>) {
        return Channels{.Cd = Matrix<NY, NY, T>::identity()};
    } else if constexpr (instance_of<Spec, PlantDisturbance>) {
        static_assert(NV == NW && NWE == NW, "PlantDisturbance takes C_d = H: H needs one column per column of G.");
        if constexpr (NV == NW && NWE == NW) {
            return Channels{.Bd = model.G, .Cd = plant.H, .Bd_c = plant.G};
        } else {
            return Channels{}; // the message says why: nothing further
        }
    } else if constexpr (DisturbanceModel<Spec>) {
        Channels out{.Bd_c = spec.Bd};
        if constexpr (Spec::ny > 0) {
            out.Cd = spec.Cd;
        }
        if (plant.Ts == T{0}) {
            // plant.A has already been sampled, so the exponential fails only on a non-finite B_d; it is
            // carried into Bd, which every design refuses with non_finite_model (finite_channels; the
            // target's measured and held channels).
            const auto d = discretize_zoh_impl(StateSpace<NX, ND, 1, T>{.A = plant.A, .B = spec.Bd}, Ts);
            mat::block<NX, ND>(out.Bd, 0, 0) = d ? d->B : spec.Bd;
        } else {
            mat::block<NX, ND>(out.Bd, 0, 0) = spec.Bd;
        }
        return out;
    } else {
        return Channels{};
    }
}

/**
 * @brief Whether a disturbance model's d reaches a late reading as it was when the reading was taken, a state of
 *        the plant held over the period (held_channel): with an OutputDelay in @p Delay, every one
 *        with states but InputDisturbance, whose d adds to u and so rides the model's own B and D.
 */
template<typename Spec, typename Delay>
inline constexpr bool held_on_late_readings = DisturbanceModel<Spec> && !instance_of<Spec, InputDisturbance> && (output_delay_states<Delay> > 0);

/**
 * @brief A disturbance's channels @p ch (disturbance_channels) on the filter's model with the
 *        delays `delay`: on readings that arrive late, the held_channel of its continuous B_d and
 *        its C_d, d reaching each reading as it was when the reading was taken. Without an
 *        OutputDelay, and for an InputDisturbance, @p ch itself.
 *
 * A non-finite B_d or C_d keeps @p ch, which carries it to the design's refusal; @p sys.A has
 * already been sampled, so the exponential fails on nothing else.
 */
template<typename Spec, size_t NX, size_t NXE, size_t NY, size_t ND, typename T, size_t NU, size_t NW, size_t NV, typename Delay>
[[nodiscard]] constexpr DisturbanceChannels<NX, NXE, NY, ND, T> on_late_readings(
    const Spec&                                    spec,
    const DisturbanceChannels<NX, NXE, NY, ND, T>& ch,
    const StateSpace<NX, NU, NY, T, NW, NV>&       sys,
    T                                              Ts,
    const Delay&                                   delay
) {
    static_cast<void>(spec);
    if constexpr (held_on_late_readings<Spec, Delay>) {
        static_assert(NXE == NX + delay_states<Delay, NU, NY>, "The channels are on the filter's model, with its delay states.");
        const auto held = held_channel<Domain::sampled>(sys, Ts, ch.Bd_c, ch.Cd, delay); // a late reading needs the continuous plant
        return held ? *held : ch;
    } else {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        return ch;
    }
}

/** @brief A disturbance model's channels on a filter's model, which its filter and its target both read (model_channels). */
template<size_t NX, size_t NXE, size_t NY, size_t ND, typename T>
struct ModelChannels {
    DisturbanceChannels<NX, NXE, NY, ND, T> given{}; ///< As the disturbance model gives them (disturbance_channels)
    DisturbanceChannels<NX, NXE, NY, ND, T> held{};  ///< As they reach the readings, a late one's as d was when it was taken (on_late_readings)
};

/** @brief The channels of the disturbance model @p Spec on the model of a plant with the delays @p Delay. */
template<typename Spec, typename Delay, size_t NX, size_t NU, size_t NY, typename T, size_t NW>
using channels_t = ModelChannels<NX, NX + delay_states<Delay, NU, NY>, NY, disturbance_states<Spec, NU, NY, NW>, T>;

/** @brief The channels of the disturbance model @p spec on @p m, the model of @p sys with @p delay (sampled_model); empty when that was refused. */
template<typename Spec, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Delay>
[[nodiscard]] constexpr channels_t<Spec, Delay, NX, NU, NY, T, NW> model_channels(
    const Spec&                                                              spec,
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>& m,
    T                                                                        Ts,
    const Delay&                                                             delay
) {
    if (m.status != DesignStatus::ok) {
        return {};
    }
    const auto given = disturbance_channels(spec, sys, m.law, Ts);
    return {.given = given, .held = on_late_readings(spec, given, sys, Ts, delay)};
}

/**
 * @brief Whether the disturbance augment is detectable from the readings: rank
 *        [A − I, B_d; C, C_d] = NX + ND (with (A, C) detectable, which the filter DARE checks).
 *
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 */
template<size_t NX, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr bool augment_detectable(const Matrix<NX, NX, T>& A, const Matrix<NY, NX, T>& C, const Matrix<NX, ND, T>& Bd, const Matrix<NY, ND, T>& Cd) {
    Matrix<NX + NY, NX + ND, T> test{};
    mat::block<NX, NX>(test, 0, 0) = A - Matrix<NX, NX, T>::identity();
    mat::block<NX, ND>(test, 0, NX) = Bd;
    mat::block<NY, NX>(test, NX, 0) = C;
    mat::block<NY, ND>(test, NX, NX) = Cd;
    return mat::rank(test) == NX + ND;
}

/** @brief The filter's model with the disturbance states last: [A B_d; 0 I], [B; 0], [C C_d], D. */
template<size_t NWK, size_t NXE, size_t NU, size_t NY, size_t ND, typename T, size_t NWE, size_t NVE>
[[nodiscard]] constexpr StateSpace<NXE + ND, NU, NY, T, NWK, NVE> disturbance_augment(
    const StateSpace<NXE, NU, NY, T, NWE, NVE>& model,
    const Matrix<NXE, ND, T>&                   Bd,
    const Matrix<NY, ND, T>&                    Cd,
    T                                           Ts
) {
    StateSpace<NXE + ND, NU, NY, T, NWK, NVE> aug{.D = model.D, .H = model.H, .Ts = Ts};
    mat::block<NXE, NXE>(aug.A, 0, 0) = model.A;
    mat::block<NXE, ND>(aug.A, 0, NXE) = Bd;
    mat::block<ND, ND>(aug.A, NXE, NXE) = Matrix<ND, ND, T>::identity();
    mat::block<NXE, NU>(aug.B, 0, 0) = model.B;
    mat::block<NY, NXE>(aug.C, 0, 0) = model.C;
    mat::block<NY, ND>(aug.C, 0, NXE) = Cd;
    return aug;
}

/** @brief A filter's model on [x; d] before its noise, and what it is built from (augmented_filter_model). */
template<size_t NX, size_t NXE, size_t NU, size_t NY, size_t ND, typename T, size_t NW, size_t NV, size_t NWK>
struct AugmentedFilterModel {
    StateSpace<NXE + ND, NU, NY, T, NWK, NV> law{};                    ///< The plant, its delay states, then d, with G on it
    StateSpace<NXE, NU, NY, T, NW, NV>       plant{};                  ///< The model before d: the plant and its delay states (sampled_model)
    DisturbanceChannels<NX, NXE, NY, ND, T>  given{};                  ///< d's channels as the disturbance model gives them
    DisturbanceChannels<NX, NXE, NY, ND, T>  channels{};               ///< As they reach the readings, a late one's as d was when it was taken
    DesignStatus                             status{DesignStatus::ok}; ///< ok, or why the plant, Ts, the delay, or a channel was refused
};

/**
 * @brief The filter's model a disturbance model @p spec adds to @p sys, before its noise: the plant
 *        in its own time domain (@p D plant) or sampled at @p Ts, with the delay states of
 *        @p delay, then d's states, d reaching a late reading as it was when the reading was taken
 *        (on_late_readings). G is the plant's with I on d in the plant's domain, and I on every
 *        state sampled, where the process noise is one period of the continuous noise.
 *
 * The one builder of the model on [x; d]: kalman_design adds the noise to it
 * (disturbance_filter_model), and the placed and given filters place or check a gain on it
 * (placed_filter_model), so the three estimate on one model.
 *
 * @p model is the model of @p sys with @p delay when the caller has sampled it already
 * (sampled_model(sys, Ts, D, delay), as a law's design has for its own), else null: it is sampled here.
 * @p channels are the disturbance's channels on that model when the caller has worked them out
 * already (model_channels, as a law's design has for its target), else null; they are read only
 * once the model is sampled.
 *
 * @return The model and what it is built from; status sampled_model()'s refusal of the plant, Ts, or
 *         the delay, else non_finite_model for a channel that is not finite (a CustomDisturbance's B_d
 *         or C_d), before anything reads it
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename Delay>
[[nodiscard]] constexpr auto augmented_filter_model(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const Spec&                                                              spec,
    const Delay&                                                             delay,
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr,
    const channels_t<Spec, Delay, NX, NU, NY, T, NW>*                        channels = nullptr
) {
    constexpr size_t                                          NXE = NX + delay_states<Delay, NU, NY>;
    constexpr size_t                                          ND = disturbance_states<Spec, NU, NY, NW>;
    constexpr size_t                                          NWK = (D == Domain::plant) ? (NW + ND) : (NXE + ND);
    AugmentedFilterModel<NX, NXE, NU, NY, ND, T, NW, NV, NWK> out{};
    const auto                                                m = (model != nullptr) ? *model : sampled_model(sys, Ts, D, delay);
    out.status = m.status;
    if (m.status != DesignStatus::ok) {
        return out;
    }
    out.plant = m.law;
    const auto ch = (channels != nullptr) ? *channels : model_channels(spec, sys, m, Ts, delay);
    out.given = ch.given;
    out.channels = ch.held;
    if (!finite_channels(out.given) || !finite_channels(out.channels)) {
        out.status = DesignStatus::non_finite_model;
        return out;
    }
    out.law = disturbance_augment<NWK>(m.law, out.channels.Bd, out.channels.Cd, (D == Domain::plant) ? sys.Ts : Ts);
    if constexpr (D == Domain::plant) {
        mat::block<NXE, NW>(out.law.G, 0, 0) = m.law.G; // the plant's noise inputs, then d's walk
        mat::block<ND, ND>(out.law.G, NXE, NW) = Matrix<ND, ND, T>::identity();
    } else {
        out.law.G = Matrix<NXE + ND, NXE + ND, T>::identity(); // on every state: the noise is one period of the continuous noise
    }
    return out;
}

} // namespace detail

} // namespace design

} // namespace damp
