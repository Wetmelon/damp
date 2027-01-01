// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file disturbance.hpp
 * @brief Models the disturbances on a design's plant: InputDisturbance, OutputDisturbance,
 *        PlantDisturbance, or CustomDisturbance for one it estimates, and MeasuredDisturbance for
 *        one it is given.
 *
 * A disturbance model is the disturbance option of design::observer (and design::kalman),
 * design::mhe, design::parameter_estimator, and design::state_feedback and design::mpc with a filter: ND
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
#include "damp/design/options.hpp"
#include "damp/matrix/matrix.hpp"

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
 * your own). `design::kalman`, `design::observer`, and `design::mhe` take it alone, to estimate `d`, and
 * `design::parameter_estimator` beside its parameters.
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
     * @brief Sets the random walk q of d (ND × ND, positive definite): (units of u)²/s on a
     *        continuous plant, per step on a discrete one. A Kalman filter's design does not
     *        compile without it.
     */
    Matrix<NDW, NDW, T> walk{};
};

/** @brief Input disturbance holding all tracked outputs offset-free (no explicit output list). */
template<size_t NDW, typename T>
struct InputDisturbance<0, NDW, T> {
    using option_kind = kind::Disturbance; ///< Design option kind

    /**
     * @brief Sets the random walk q of d (ND × ND, positive definite): (units of u)²/s on a
     *        continuous plant, per step on a discrete one. A Kalman filter's design does not
     *        compile without it.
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
 * your own). `design::kalman`, `design::observer`, and `design::mhe` take it alone, to estimate `d`, and
 * `design::parameter_estimator` beside its parameters.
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
     * @brief Sets the random walk q of d (ND × ND, positive definite): (units of y)²/s on a
     *        continuous plant, per step on a discrete one. A Kalman filter's design does not
     *        compile without it.
     */
    Matrix<NDW, NDW, T> walk{};
};

/** @brief Output disturbance holding all tracked outputs offset-free (no explicit output list). */
template<size_t NDW, typename T>
struct OutputDisturbance<0, NDW, T> {
    using option_kind = kind::Disturbance; ///< Design option kind

    /**
     * @brief Sets the random walk q of d (ND × ND, positive definite): (units of y)²/s on a
     *        continuous plant, per step on a discrete one. A Kalman filter's design does not
     *        compile without it.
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
 * your own). `design::kalman`, `design::observer`, and `design::mhe` take it alone, to estimate `d`, and
 * `design::parameter_estimator` beside its parameters.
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
     * @brief Sets the random walk q of d (ND × ND, positive definite): (units of d)²/s on a
     *        continuous plant, per step on a discrete one. A Kalman filter's design does not
     *        compile without it.
     */
    Matrix<NDW, NDW, T> walk{};
};

/** @brief Plant disturbance holding all tracked outputs offset-free (no explicit output list). */
template<size_t NDW, typename T>
struct PlantDisturbance<0, NDW, T> {
    using option_kind = kind::Disturbance; ///< Design option kind

    /**
     * @brief Sets the random walk q of d (ND × ND, positive definite): (units of d)²/s on a
     *        continuous plant, per step on a discrete one. A Kalman filter's design does not
     *        compile without it.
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
 * your own). `design::kalman`, `design::observer`, and `design::mhe` take it alone, to estimate `d`. `design::parameter_estimator`
 * takes the other three.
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
     * @brief Sets the random walk q of d (ND × ND, positive definite): (units of d)²/s on a
     *        continuous plant, per step on a discrete one. A Kalman filter's design does not
     *        compile without it.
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
     * @brief Sets the random walk q of d (ND × ND, positive definite): (units of d)²/s on a
     *        continuous plant, per step on a discrete one. A Kalman filter's design does not
     *        compile without it.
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

/**
 * @brief Models a disturbance with states: InputDisturbance, OutputDisturbance, PlantDisturbance,
 *        or CustomDisturbance (every one but Absent).
 */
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

/**
 * @brief Models a disturbance on a plant of NX states and NY outputs in T: a CustomDisturbance of
 *        those sizes and scalar, or one that takes the plant's own.
 */
template<typename S, size_t NX, size_t NY, typename T>
concept DisturbanceModelFor = DisturbanceModel<S> && detail::disturbance_fits<damp::remove_cvref_t<S>, NX, NY, T>;

} // namespace design

} // namespace damp
