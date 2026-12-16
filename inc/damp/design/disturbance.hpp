// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file disturbance.hpp
 * @brief The disturbance a design models: InputDisturbance, OutputDisturbance, PlantDisturbance or CustomDisturbance, and the channels they enter through; and a MeasuredDisturbance, one it is given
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
 * @brief Models an unmeasured load or actuator bias on each input, a random-walk state that adds to
 *        u (B_d = B, C_d = D).
 *
 * The usual offset-free model for a load or an actuator bias: one disturbance per input. A filter
 * estimates d on [x; d], and the target the law holds is the steady state under d̂, so a constant
 * load leaves no offset at the held outputs.
 *
 * A law, design::state_feedback or design::mpc, takes it beside a filter (a KalmanNoise,
 * ObserverPoles or an ObserverGain), which is what estimates d: without one it does not compile.
 *
 * Beside a TrackedOutputs, @ref outputs lists the ones of its outputs d̂ corrects, every one when it is
 * left out. Beside an IntegralAction each lists its own: one left out does not compile, and an output
 * in both, or one that is not tracked, is refused with DesignStatus::bad_output_lists. A tracked output
 * neither lists is in feedforward alone, where a load leaves an offset.
 *
 * NZ is the count listed, `InputDisturbance{0, 2}` (or `InputDisturbance{{0, 2}}`, @ref outputs in
 * its braces); `InputDisturbance{}` corrects every tracked output, every measured one without a TrackedOutputs. @ref walk is d's random walk, which
 * a Kalman filter reads: `InputDisturbance{.walk = 10.0}`,
 * `InputDisturbance{.outputs = {0}, .walk = diag(1.0, 4.0)}`; a scalar is one disturbance's, a
 * matrix gives its size.
 *
 * The walk q is ND × ND and positive definite: a density in (units of d)²/s on a continuous plant,
 * a covariance per step on a discrete one. d drifts σ = √(q·τ) in τ seconds (√(q·k) in k steps on
 * a discrete plant), so q = σ²/τ says how far the disturbance may move between readings and how
 * fast the filter lets d̂ follow it. Here d is in the units of u. A Kalman filter's design reads it
 * (a KalmanNoise among design::state_feedback's or design::mpc's options, design::kalman,
 * design::mhe): there a model without one does not compile, and one that is not positive definite
 * (a d that never moves, which no filter learns) is refused with DesignStatus::bad_weights. A
 * placed or given filter (ObserverPoles, ObserverGain) does not read it, and a walk
 * given there is only checked for its size.
 *
 * @tparam NZ  Outputs held offset-free, listed in @ref outputs (0: every tracked output)
 * @tparam NDW The disturbances @ref walk is sized for, one per input (0: no walk given)
 * @tparam T   The walk's scalar, the plant's
 *
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 */
template<size_t NZ = 0, size_t NDW = 0, typename T = double>
struct InputDisturbance {
    using option_kind = kind::Disturbance; ///< Its kind of design option
    // An array, so bare braces give NZ.
    size_t              outputs[NZ]{}; ///< Indices of the measured outputs held offset-free, each once: the tracked ones, or some of a TrackedOutputs' beside it (left out: every tracked output)
    Matrix<NDW, NDW, T> walk{};        ///< d's random walk q, ND × ND, positive definite: (units of u)²/s on a continuous plant, per step on a discrete one (left out: none, which a Kalman filter's design does not compile without)
};

/** @brief An input disturbance, every tracked output held offset-free: no list. */
template<size_t NDW, typename T>
struct InputDisturbance<0, NDW, T> {
    using option_kind = kind::Disturbance; ///< Its kind of design option
    Matrix<NDW, NDW, T> walk{};            ///< d's random walk q, ND × ND, positive definite: (units of u)²/s on a continuous plant, per step on a discrete one (left out: none, which a Kalman filter's design does not compile without)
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
 * @brief Models an unmeasured offset on each reading, a random-walk state that adds to y (B_d = 0,
 *        C_d = I).
 *
 * One disturbance per output.
 *
 * A law, design::state_feedback or design::mpc, takes it beside a filter (a KalmanNoise,
 * ObserverPoles or an ObserverGain), which is what estimates d: without one it does not compile.
 *
 * Beside a TrackedOutputs, @ref outputs lists the ones of its outputs d̂ corrects, every one when it is
 * left out. Beside an IntegralAction each lists its own: one left out does not compile, and an output
 * in both, or one that is not tracked, is refused with DesignStatus::bad_output_lists. A tracked output
 * neither lists is in feedforward alone, where a load leaves an offset.
 *
 * NZ is the count listed, `OutputDisturbance{0, 2}` (or `OutputDisturbance{{0, 2}}`, @ref outputs
 * in its braces); `OutputDisturbance{}` corrects every tracked output, every measured one without a TrackedOutputs. @ref walk is d's random walk,
 * in (units of y)²/s on a continuous plant, as InputDisturbance's walk.
 *
 * @note Compare with MATLAB®'s default MPC estimator, whose model this is: a step on each measured
 *       output.
 *
 * @tparam NZ  Outputs held offset-free, listed in @ref outputs (0: every tracked output)
 * @tparam NDW The disturbances @ref walk is sized for, one per output (0: no walk given)
 * @tparam T   The walk's scalar, the plant's
 *
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 */
template<size_t NZ = 0, size_t NDW = 0, typename T = double>
struct OutputDisturbance {
    using option_kind = kind::Disturbance; ///< Its kind of design option
    // An array, so bare braces give NZ.
    size_t              outputs[NZ]{}; ///< Indices of the measured outputs held offset-free, each once: the tracked ones, or some of a TrackedOutputs' beside it (left out: every tracked output)
    Matrix<NDW, NDW, T> walk{};        ///< d's random walk q, ND × ND, positive definite, as InputDisturbance's: (units of y)²/s on a continuous plant, per step on a discrete one (left out: none, which a Kalman filter's design does not compile without)
};

/** @brief An output disturbance, every tracked output held offset-free: no list. */
template<size_t NDW, typename T>
struct OutputDisturbance<0, NDW, T> {
    using option_kind = kind::Disturbance; ///< Its kind of design option
    Matrix<NDW, NDW, T> walk{};            ///< d's random walk q, ND × ND, positive definite, as InputDisturbance's: (units of y)²/s on a continuous plant, per step on a discrete one (left out: none, which a Kalman filter's design does not compile without)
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
 * @brief Models an unmeasured force through the plant's own disturbance channel, a random-walk
 *        state entering through B_d = G and C_d = H.
 *
 * One disturbance per column of G (H needs as many columns), on a plant that names both
 * (NV = NW > 0; else it does not compile, as the noise convention G = I is not a channel).
 *
 * For a plant whose G and H describe how an unmeasured force enters the dynamics and the
 * sensors (a force on the carriage that an accelerometer also reads). The process and
 * measurement noise still enter through G and H.
 *
 * A law, design::state_feedback or design::mpc, takes it beside a filter (a KalmanNoise,
 * ObserverPoles or an ObserverGain), which is what estimates d: without one it does not compile.
 *
 * Beside a TrackedOutputs, @ref outputs lists the ones of its outputs d̂ corrects, every one when it is
 * left out. Beside an IntegralAction each lists its own: one left out does not compile, and an output
 * in both, or one that is not tracked, is refused with DesignStatus::bad_output_lists. A tracked output
 * neither lists is in feedforward alone, where a load leaves an offset.
 *
 * NZ is the count listed, `PlantDisturbance{0, 2}` (or `PlantDisturbance{{0, 2}}`, @ref outputs in
 * its braces); `PlantDisturbance{}` corrects every tracked output, every measured one without a TrackedOutputs. @ref walk is d's random walk, as
 * InputDisturbance's.
 *
 * @tparam NZ  Outputs held offset-free, listed in @ref outputs (0: every tracked output)
 * @tparam NDW The disturbances @ref walk is sized for, one per column of G (0: no walk given)
 * @tparam T   The walk's scalar, the plant's
 *
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 */
template<size_t NZ = 0, size_t NDW = 0, typename T = double>
struct PlantDisturbance {
    using option_kind = kind::Disturbance; ///< Its kind of design option
    // An array, so bare braces give NZ.
    size_t              outputs[NZ]{}; ///< Indices of the measured outputs held offset-free, each once: the tracked ones, or some of a TrackedOutputs' beside it (left out: every tracked output)
    Matrix<NDW, NDW, T> walk{};        ///< d's random walk q, ND × ND, positive definite, as InputDisturbance's: (units of d)²/s on a continuous plant, per step on a discrete one (left out: none, which a Kalman filter's design does not compile without)
};

/** @brief The plant's own disturbance channel, every tracked output held offset-free: no list. */
template<size_t NDW, typename T>
struct PlantDisturbance<0, NDW, T> {
    using option_kind = kind::Disturbance; ///< Its kind of design option
    Matrix<NDW, NDW, T> walk{};            ///< d's random walk q, ND × ND, positive definite, as InputDisturbance's: (units of d)²/s on a continuous plant, per step on a discrete one (left out: none, which a Kalman filter's design does not compile without)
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
 * @brief Models an unmeasured input or offset the way you give it, a random-walk state entering the
 *        state through B_d and the readings through C_d.
 *
 * B_d is in the plant's time domain (continuous on a continuous plant, discretized with it by
 * ZOH; per step on a discrete one), one row per plant state. On readings that arrive late
 * (OutputDelay) each holds what the plant moved under d until it was taken, and C_d·d as it was
 * then: the filter's model is the delayed discretization of [A, B_d; 0, 0], read through
 * [C, C_d].
 *
 * A law, design::state_feedback or design::mpc, takes it beside a filter (a KalmanNoise,
 * ObserverPoles or an ObserverGain), which is what estimates d: without one it does not compile.
 *
 * Beside a TrackedOutputs, @ref outputs lists the ones of its outputs d̂ corrects, every one when it is
 * left out. Beside an IntegralAction each lists its own: one left out does not compile, and an output
 * in both, or one that is not tracked, is refused with DesignStatus::bad_output_lists. A tracked output
 * neither lists is in feedforward alone, where a load leaves an offset.
 *
 * @ref outputs is an array, so `CustomDisturbance{.Bd = Bd, .Cd = Cd, .outputs = {0}}` takes NZ from
 * its list, and NX, NY and ND from the matrices; left out, every tracked output is corrected, every measured one without a TrackedOutputs. With
 * @ref Cd left out, d does not reach the readings: `CustomDisturbance{.Bd = sys.B}` is
 * CustomDisturbance<NX, 0, ND>, and the design reads C_d as zero on the plant's outputs. Its sizes
 * and scalar are the plant's (C_d left out or NY rows): another does not compile. A B_d or C_d entry
 * that is not finite is refused with DesignStatus::bad_weights.
 *
 * @ref walk is d's random walk, as InputDisturbance's, in B_d's scalar:
 * `CustomDisturbance{.Bd = Bd, .Cd = Cd, .walk = 0.25}`. A scalar walk takes any of the forms. With
 * two or more disturbances, a square ND × ND matrix right after B_d is read as the walk and any
 * other shape as C_d, so `CustomDisturbance{.Bd = Bd, .walk = q}` deduces with a matrix q; with
 * one, a 1 × 1 matrix there is C_d (a SISO plant's D), and its walk is a scalar. A square C_d of
 * two or more rows with neither a walk nor outputs, which only a design without a Kalman filter
 * takes, needs the type named; it does not compile otherwise.
 *
 * @tparam NX  Plant states
 * @tparam NY  Measured outputs (0: d reaches no reading, C_d = 0)
 * @tparam ND  Disturbance states
 * @tparam NZ  Outputs held offset-free, listed in @ref outputs (0: every tracked output)
 * @tparam NDW The disturbances @ref walk is sized for, ND (0: no walk given)
 *
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 */
template<size_t NX, size_t NY = 0, size_t ND = 1, size_t NZ = 0, typename T = double, size_t NDW = 0>
struct CustomDisturbance {
    using option_kind = kind::Disturbance; ///< Its kind of design option
    static constexpr size_t ny = NY;       ///< Readings C_d is on (0: left out)
    static constexpr size_t nd = ND;       ///< Disturbance states
    Matrix<NX, ND, T>       Bd{};          ///< B_d, how d enters the plant's state update: NX × ND, in the plant's time domain
    Matrix<NY, ND, T>       Cd{};          ///< C_d, how d enters the readings directly: NY × ND (left out: zero, d reaches no reading)
    // An array, so bare braces give NZ.
    size_t              outputs[NZ]{}; ///< Indices of the measured outputs held offset-free, each once: the tracked ones, or some of a TrackedOutputs' beside it (left out: every tracked output)
    Matrix<NDW, NDW, T> walk{};        ///< d's random walk q, ND × ND, positive definite, as InputDisturbance's: (units of d)²/s on a continuous plant, per step on a discrete one (left out: none, which a Kalman filter's design does not compile without)
};

/** @brief An explicit disturbance model holding every tracked output offset-free: no list. */
template<size_t NX, size_t NY, size_t ND, typename T, size_t NDW>
struct CustomDisturbance<NX, NY, ND, 0, T, NDW> {
    using option_kind = kind::Disturbance; ///< Its kind of design option
    static constexpr size_t ny = NY;       ///< Readings C_d is on (0: left out)
    static constexpr size_t nd = ND;       ///< Disturbance states
    Matrix<NX, ND, T>       Bd{};          ///< B_d, how d enters the plant's state update: NX × ND, in the plant's time domain
    Matrix<NY, ND, T>       Cd{};          ///< C_d, how d enters the readings directly: NY × ND (left out: zero, d reaches no reading)
    Matrix<NDW, NDW, T>     walk{};        ///< d's random walk q, ND × ND, positive definite, as InputDisturbance's: (units of d)²/s on a continuous plant, per step on a discrete one (left out: none, which a Kalman filter's design does not compile without)
};

// Sizes from the fields, in order: B_d, then C_d, the outputs and the walk, each or none. B_d gives
// NX, ND and the scalar. A guide reads the fields in order, not by name, so a matrix right after B_d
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
 * @brief Feeds forward an input you measure but don't command, such as a load torque, a feed rate
 *        or the ambient temperature, read each tick.
 *
 * The law's target is the steady state under it, its design's res.target (target_d per unit
 * [d̂; d]): u = u_t(y_ref, d) − K·(x − x_t(y_ref, d)) on an LQ law and the QP posed
 * about that target on an MPC, which also holds d over its horizon; the runtime takes it each
 * tick, after the reference and its feedforward: control(y_ref, d), control(y_ref, x_ref, u_ref, d),
 * step(y_ref, d, m), step(y_ref, x_ref, u_ref, d, m). A filter (a KalmanNoise, ObserverPoles or an
 * ObserverGain; an MHE's window) takes it as a known input after u, its model's B being
 * [B, B_d], and its noise unchanged, so beside a disturbance model its d̂ estimates only the part
 * of a load that is not measured.
 *
 * A regulator (no y_ref: no disturbance model, TrackedOutputs or IntegralAction) holds every output at
 * 0 under d, where a steady state can. With as many outputs as inputs and no unique steady state
 * it is refused (DesignStatus::singular). With more outputs than inputs no steady state holds
 * them all (a motor law that reads both speed and current under a load torque), and the design
 * does not compile: list the ones it holds, at most one per input, `TrackedOutputs{{i, …}}`, and
 * pass y_ref = 0.
 *
 * B_d is in the plant's time domain: continuous on a continuous plant, discretized with it by ZOH
 * (d held over the period), per step on a discrete one. On a plant whose input arrives late
 * (InputDelay) d enters the plant, not the delay states: it is not a command. On readings that
 * arrive late (OutputDelay) it reaches them as the plant moved under it until each was taken.
 * Unlike a disturbance model it is read, not estimated, and does not reach the readings directly.
 *
 * `MeasuredDisturbance{Bd}` and `MeasuredDisturbance{.Bd = Bd}` take NX, NM and the scalar from
 * the matrix, and a scalar is one state's, one input's: `MeasuredDisturbance{.Bd = 0.5}`. B_d has a
 * row per plant state, in the plant's scalar: another does not compile. An entry that is not finite
 * is refused with DesignStatus::bad_weights.
 *
 * @note Compare with MATLAB®'s measured-disturbance channels (setmpcsignals 'MD').
 * @tparam NX Plant states; NM Measured-disturbance inputs
 */
template<size_t NX, size_t NM, typename T = double>
struct MeasuredDisturbance {
    using option_kind = kind::MeasuredDisturbance; ///< Its kind of design option
    static constexpr size_t inputs = NM;           ///< The measured inputs it carries
    Matrix<NX, NM, T>       Bd{};                  ///< B_d, how the measured disturbance d enters the plant's state update: NX × NM, in the plant's time domain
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

/** @brief Whether a disturbance's channels are finite: B_d on the model and on the continuous plant, and C_d. A filter design refuses one that is not with DesignStatus::bad_weights, as the target's design does. */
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
        out.Bd.template block<NX, ND>(0, 0) = Bd;
    } else if constexpr (NOD == 0) {
        static_cast<void>(delay);
        const auto d = ::damp::discretize(StateSpace<NX, ND, 1, T>{.A = sys.A, .B = Bd}, Ts);
        if (!d) {
            return damp::nullopt;
        }
        out.Bd.template block<NX, ND>(0, 0) = d->B;
    } else {
        const auto d = ::damp::discretize(StateSpace<NX, ND, NY, T>{.A = sys.A, .B = Bd, .C = sys.C, .D = Cd}, Ts, delay.output);
        if (!d) {
            return damp::nullopt;
        }
        constexpr size_t first = NX + (input_delay_states<Delay> * NU); // the late readings' delay states, after the input's
        out.Bd.template block<NX, ND>(0, 0) = d->B.template block<NX, ND>(0, 0);
        out.Bd.template block<NOD * NY, ND>(first, 0) = d->B.template block<NOD * NY, ND>(NX, 0);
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
[[nodiscard]] constexpr Matrix<R, CL + CR, T> side_by_side(const Matrix<R, CL, T>& left, const Matrix<R, CR, T>& right) {
    Matrix<R, CL + CR, T> out{};
    if constexpr (CL > 0) {
        out.template block<R, CL>(0, 0) = left;
    }
    if constexpr (CR > 0) {
        out.template block<R, CR>(0, CL) = right;
    }
    return out;
}

} // namespace detail

/** @brief A disturbance model with states: InputDisturbance, OutputDisturbance, PlantDisturbance or CustomDisturbance (every one but Absent). */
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
 * @brief The disturbance states of @p Spec on a plant with NU inputs, NY outputs and NW columns of
 *        G: one per input (InputDisturbance), per output (OutputDisturbance), per column of G
 *        (PlantDisturbance) or the model's own (CustomDisturbance); none for Absent and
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

/**
 * @brief The compile-time check of a disturbance model's walk, on a model that fits its plant: given
 *        where a Kalman filter reads it (@p ReadsWalk), and ND × ND in T wherever it is given.
 * @return It is
 */
template<typename Spec, size_t ND, typename T, bool ReadsWalk>
consteval bool check_walk() {
    constexpr bool given = !ReadsWalk || walk_states<Spec> > 0;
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
 *        (check_walk): given where a Kalman filter reads it (`ReadsWalk`: a KalmanNoise among
 *        design::state_feedback's or design::mpc's options, design::kalman, design::mhe), and
 *        sized wherever it is given. A plant that names no G has its noise read on every state
 *        (G = I) by a filter's design and none at all by steady_state_target's, so the channel would
 *        be NX disturbances in one and none in the other.
 * @return It is
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, bool ReadsWalk, typename... Opts>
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
        return check_walk<Spec, disturbance_states<Spec, NU, NY, NW>, T, ReadsWalk>(); // NW > 0 where a PlantDisturbance reads it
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
            // carried into Bd, which every design refuses with bad_weights (finite_channels; the
            // target's measured and held channels).
            const auto d = discretize_zoh_impl(StateSpace<NX, ND, 1, T>{.A = plant.A, .B = spec.Bd}, Ts);
            out.Bd.template block<NX, ND>(0, 0) = d ? d->B : spec.Bd;
        } else {
            out.Bd.template block<NX, ND>(0, 0) = spec.Bd;
        }
        return out;
    } else {
        return Channels{};
    }
}

/** @brief The channels disturbance_channels() gives the disturbance model @p Spec on the model of a plant with the delays @p Delay. */
template<typename Spec, typename Delay, size_t NX, size_t NU, size_t NY, typename T, size_t NW>
using channels_t = DisturbanceChannels<NX, NX + delay_states<Delay, NU, NY>, NY, disturbance_states<Spec, NU, NY, NW>, T>;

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
    test.template block<NX, NX>(0, 0) = A - Matrix<NX, NX, T>::identity();
    test.template block<NX, ND>(0, NX) = Bd;
    test.template block<NY, NX>(NX, 0) = C;
    test.template block<NY, ND>(NX, NX) = Cd;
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
    aug.A.template block<NXE, NXE>(0, 0) = model.A;
    aug.A.template block<NXE, ND>(0, NXE) = Bd;
    aug.A.template block<ND, ND>(NXE, NXE) = Matrix<ND, ND, T>::identity();
    aug.B.template block<NXE, NU>(0, 0) = model.B;
    aug.C.template block<NY, NXE>(0, 0) = model.C;
    aug.C.template block<NY, ND>(0, NXE) = Cd;
    return aug;
}

/** @brief A filter's model on [x; d] before its noise, and what it is built from (augmented_filter_model). */
template<size_t NX, size_t NXE, size_t NU, size_t NY, size_t ND, typename T, size_t NW, size_t NV, size_t NWK>
struct AugmentedFilterModel {
    StateSpace<NXE + ND, NU, NY, T, NWK, NV> law{};                    ///< The plant, its delay states, then d, with G on it
    StateSpace<NXE, NU, NY, T, NW, NV>       plant{};                  ///< The model before d: the plant and its delay states (sampled_model)
    DisturbanceChannels<NX, NXE, NY, ND, T>  given{};                  ///< d's channels as the disturbance model gives them
    DisturbanceChannels<NX, NXE, NY, ND, T>  channels{};               ///< As they reach the readings, a late one's as d was when it was taken
    DesignStatus                             status{DesignStatus::ok}; ///< ok, or why the plant, Ts, the delay or a channel was refused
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
 * already (disturbance_channels(spec, sys, model->law, Ts), as design::mpc has for its QP), else
 * null; they are read only once the model is sampled.
 *
 * @return The model and what it is built from; status sampled_model()'s refusal of the plant, Ts or
 *         the delay, else bad_weights for a channel that is not finite (a CustomDisturbance's B_d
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
    out.given = (channels != nullptr) ? *channels : disturbance_channels(spec, sys, m.law, Ts);
    out.channels = on_late_readings(spec, out.given, sys, Ts, delay);
    if (!finite_channels(out.given) || !finite_channels(out.channels)) {
        out.status = DesignStatus::bad_weights;
        return out;
    }
    out.law = disturbance_augment<NWK>(m.law, out.channels.Bd, out.channels.Cd, (D == Domain::plant) ? sys.Ts : Ts);
    if constexpr (D == Domain::plant) {
        out.law.G.template block<NXE, NW>(0, 0) = m.law.G; // the plant's noise inputs, then d's walk
        out.law.G.template block<ND, ND>(NXE, NW) = Matrix<ND, ND, T>::identity();
    } else {
        out.law.G = Matrix<NXE + ND, NXE + ND, T>::identity(); // on every state: the noise is one period of the continuous noise
    }
    return out;
}

} // namespace detail

} // namespace design

} // namespace damp
