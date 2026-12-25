// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file kalman_filter.hpp
 * @brief The recursive KalmanFilter, the filter designs' result (ObserverResult), and the noise it is
 *        designed with (KalmanNoise)
 *
 * The runtime half of kalman.hpp, which holds design::kalman: a runtime that holds a filter
 * includes this header, and so reaches no eigensolver, matrix function, or discretization.
 */

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export (disturbance_limits() returns a DisturbanceLimits)
#include "damp/design/detail/field.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/innovation_gate.hpp" // IWYU pragma: export
#include "damp/estimation/observer_shape.hpp"  // IWYU pragma: export
#include "damp/estimation/update_status.hpp"   // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/detail/point_plant.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/** @brief Which of the Kalman filter's and its design's optional members an Off stands in for (Off, maybe). */
enum class KalmanSlot : uint8_t {
    filter_process_noise, ///< ObserverResult::Q (a gain placed or given: no noise)
    filter_reading_noise, ///< ObserverResult::R (a gain placed or given: no noise)
    filter_covariance,    ///< ObserverResult::P (a gain placed or given: no covariance)
    filter_point,         ///< ObserverResult::operating_point (a design about no point)
    kalman_point,         ///< KalmanFilter's operating point (a design about no point)
    kalman_box,           ///< KalmanFilter's box on d̂ (no disturbance model, or a `constexpr` design that bounds none)
    filter_start,         ///< ObserverResult::x0 (a design without an InitialEstimate)
    filter_start_cov,     ///< ObserverResult::P0 (a design without an InitialCovariance, or a gain placed or given)
    filter_gate,          ///< ObserverResult's max_nis (a design without an InnovationGate)
};

/**
 * @brief What a filter design gives its runtime beyond its model, its gain, and its steady-state P: the last
 *        parameter of design::ObserverResult, so that a runtime on members holds x̂₀ or a gate only where the
 *        design gave one
 */
enum class FilterParts : uint8_t {
    none = 0,             ///< 0 (or the point) and the steady-state P
    estimate = 1U << 0,   ///< An InitialEstimate gave x̂₀: the result holds it as x0
    covariance = 1U << 1, ///< An InitialCovariance gave P₀: the result holds it as P0 (a Kalman design's)
    gate = 1U << 2,       ///< An InnovationGate puts every reading behind it: the result holds it as max_nis (a law's Kalman design)
};

/** @brief FilterParts is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<FilterParts> = true;

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::FilterParts;
using ::damp::detail::KalmanSlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp {

/**
 * @brief Computes the variance of one reading from its sensor's noise density, for the diagonal of
 *        KalmanNoise::R
 *
 * @p asd is the sensor's white-noise amplitude spectral density, one-sided, in units/√Hz as
 * datasheets give it. @p noise_bandwidth is the equivalent noise bandwidth (ENBW) B of the filter the
 * reading passes through before it is sampled, in Hz: the width of the ideal filter that passes the
 * same noise power. The reading's variance is
 * @f[
 *   \sigma^2 = \int_0^\infty \mathrm{ASD}^2\,|H(f)|^2\,df = \mathrm{ASD}^2 \cdot B .
 * @f]
 *
 * | The sensor's filter | B |
 * | --- | --- |
 * | first order, −3 dB at f_c | (π/2)·f_c |
 * | second-order Butterworth, −3 dB at f_c | ≈ 1.11·f_c |
 * | an average over T (integrate and dump) | 1/(2T), the case behind MATLAB®'s R/Ts |
 * | otherwise | the noise bandwidth the datasheet gives |
 *
 * The usual mistake is passing the −3 dB cutoff in place of B: it understates σ², by π/2 ≈ 1.57 for
 * a first-order filter. The bandwidth is an argument, so a density is never scaled by Ts on its own.
 *
 * Readings filtered below the Nyquist frequency are correlated from one sample to the next. A filter
 * that takes them as white over-trusts them: model the sensor's filter as states of the plant, or
 * raise σ².
 *
 * Several readings combine on R's diagonal:
 * @code
 * constexpr double kAccelB = 1.57 * 50.0; // a first-order filter at 50 Hz
 * constexpr double kGyroB = 1.11 * 40.0;  // a second-order Butterworth at 40 Hz
 * constexpr design::KalmanNoise noise{
 *     .Q = Qc,
 *     .R = diag(reading_variance(2.0e-3, kAccelB), reading_variance(1.0e-4, kGyroB)),
 * };
 * @endcode
 *
 * Nothing is guarded: a NaN, or a negative bandwidth, reaches R, which the design refuses
 * (DesignStatus::bad_weights).
 *
 * @param asd             The noise's one-sided amplitude spectral density [units/√Hz]
 * @param noise_bandwidth The equivalent noise bandwidth B of the sensor's filter [Hz]
 * @return The variance of one reading [units²]
 */
template<typename T>
    requires damp::is_floating_point_v<T>
[[nodiscard]] constexpr T reading_variance(T asd, damp::type_identity_t<T> noise_bandwidth) {
    return asd * asd * noise_bandwidth;
}

namespace design {

/** @brief The noise's required fields, under the designs' own detail. */
namespace detail {

/** @brief The field of a KalmanNoise a required_noise() initializer stands in for. */
enum class NoiseField : unsigned char {
    Q, ///< The process noise
    R, ///< The measurement noise
};

/** @brief A covariance field of the type @p M may be left out: it has no entries, as an ExtendedKalmanFilter's R (KalmanNoise<NX, 0, T>). */
template<typename M>
inline constexpr bool omissible_field = M::rows() == 0;

/**
 * @brief The initializer of a KalmanNoise field that the braces leave out: refused at compile time,
 *        unless the field has no entries
 *
 * No value can stand for "left out": Q = 0 is a model with no error and R = 0 a perfect reading,
 * both legal. So a field with entries is required, and this, its default member initializer, does
 * not compile where it is used: the error is at the braces that leave the field out. A field with
 * none, an ExtendedKalmanFilter's R (KalmanNoise<NX, 0, T>), is the empty matrix.
 */
template<typename M, NoiseField F>
[[nodiscard]] constexpr M required_noise() {
    static_assert(
        F != NoiseField::Q || omissible_field<M>,
        "KalmanNoise's .Q is required: the covariance of the process noise, a density on a continuous plant (the design integrates it over Ts: do not "
        "multiply it by Ts), a covariance per step on a discrete one. "
        "No value stands for one left out (Q = 0 is a model with no error): give both, {.Q = ..., .R = ...}."
    );
    static_assert(
        F != NoiseField::R || omissible_field<M>,
        "KalmanNoise's .R is required: the covariance of each sample's readings, each reading's variance on its diagonal, not a density and never divided "
        "by Ts (damp::reading_variance from a datasheet's noise density). No value stands for one left out (R = 0 is a perfect reading): give both, {.Q = ..., .R = ...}."
    );
    return M{};
}

/**
 * @brief The initializer of InitialCovariance's P₀ that the braces leave out: refused at compile
 *        time where it is used, as required_noise() refuses a KalmanNoise's Q or R
 *
 * No value can stand for "left out": P₀ = 0 is an estimate known exactly, which is legal.
 */
template<typename M>
[[nodiscard]] constexpr M required_initial_covariance() {
    static_assert(
        omissible_field<M>,
        "InitialCovariance's .P0 is required: the covariance of the initial estimate's error, positive semidefinite. No value stands for one left out "
        "(P0 = 0 is an estimate known exactly): give it, InitialCovariance{.P0 = ...}, or leave the option out to start from the design's steady-state P."
    );
    return M{};
}

} // namespace detail

/**
 * @brief Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each
 *        reading's noise covariance R, always a variance and never scaled by Ts.
 *
 * `Q` and `R` are the covariances of Kalman's model, not the signals. The plant is
 * ẋ = Ax + Bu + Gw, or @f$x[k+1] = A x[k] + B u[k] + G w[k]@f$ on a discrete plant, read as
 * y = Cx + Du + Hv. `Q` is the covariance of w, and `R` that of v.
 *
 * `design::kalman`, `design::observer`, and `design::mhe` take the noise as the argument after the
 * plant (and Ts): `design::kalman(plant, kTs, KalmanNoise{.Q = Qc, .R = 0.01})`.
 * `design::state_feedback` and `design::mpc` take it among their trailing options, where it selects a
 * law that runs on a Kalman filter. The noise deduces its sizes from its fields: a matrix gives its own
 * size, and a scalar is 1 × 1, so `KalmanNoise{.Q = diag(1e-6, 1e-2), .R = 0.01}` is a
 * `KalmanNoise<2, 1>`. The design converts its scalar to the plant's. A noise not sized to the plant
 * does not compile.
 *
 * @code
 * // A double integrator read by its position: x = [position, speed]
 * constexpr double     kTs = 0.01;
 * constexpr StateSpace plant{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
 * // Q: a density, none on the position and 0.5 (m/s²)²·s on the speed; R: 1 mm RMS, a variance [m²]
 * constexpr auto kKf = design::kalman(plant, kTs, design::KalmanNoise{.Q = diag(0.0, 0.5), .R = 1e-6});
 * // The same R from a datasheet: 30 µm/√Hz behind a filter whose noise bandwidth is 1 kHz
 * constexpr double kR = reading_variance(30e-6, 1000.0); // 9·10⁻⁷ m², about 1 mm RMS
 * @endcode
 *
 * On a continuous plant (the `kalman(sys, Ts, noise)` form) `Q` and `R` are not the same kind of
 * number: `Q` is a density and `R` is a variance. This is the continuous-discrete Kalman filter, also
 * called the sampled-data or hybrid filter, the model of a continuous process read at instants:
 * @f[
 *   \dot x = A x + B u + G w, \quad E[w(t)\,w(\tau)^\top] = Q\,\delta(t - \tau), \qquad
 *   y_k = C x(t_k) + D u_k + H v_k, \quad E[v_k v_k^\top] = R .
 * @f]
 * Each field is the kind its noise has:
 *
 * - `Q` is a density because the plant integrates w between readings. White noise has no value at an
 *   instant, only an integral: over t seconds the integral of w has covariance Q·t. So `Q` is in
 *   (units of w)²·s, the same as per Hz. The design integrates it over one period through the dynamics
 *   (Van Loan), so the same `Q` gives the same filter at any rate. Do not
 *   multiply it by Ts. From a one-sided amplitude density N in units/√Hz, Q = N²/2.
 * - `R` is a variance because a reading is one number taken at an instant, after its noise has passed
 *   the sensor's own filter. (White noise sampled at an instant would have an infinite variance.) It is
 *   in (units of y)², and a property of the sensor as configured, not of the tick: a reading that
 *   scatters by 10 mV RMS has R = 1e-4 V² at 1 kHz and at 10 kHz. `R` is therefore the same on either
 *   plant, and the design never scales it by Ts. Its diagonal holds each reading's variance, and its
 *   off-diagonal entries the cross-covariances between readings, usually 0. Log the sensor at rest and
 *   take the variance, or give its datasheet's density and its filter's noise bandwidth to
 *   `reading_variance`.
 *
 * `R` is the raw reading's variance: what the ADC gives, with any analog filter ahead of it already in
 * the number. Give the estimator that reading, not the output of a filter that the firmware runs. Such a
 * filter adds lag that the estimator's model does not have, and with its states in the model the best
 * estimate is the raw reading's: it undoes the filter. An analog filter's lag goes in the plant,
 * `series(plant, filter)`, with no noise on the filter's states and the same `R`.
 *
 * On a discrete plant both are covariances per sample: `Q` is the covariance added per step, and `R`
 * is as above. The meaning of `Q` follows the plant's time domain, as that of LQRCost does.
 *
 * Both fields are required, and braces that leave one out do not compile. No value could stand for it:
 * Q = 0 is a model with no error, and R = 0 a perfect reading. The exception is a field with no entries,
 * such as an ExtendedKalmanFilter's `R`.
 *
 * With a disturbance model (a filter on [x; d]), the random walk of d is the model's own `walk`
 * (`InputDisturbance{.walk = q}`), not the noise's. The same KalmanNoise passes to a design with a
 * disturbance model or without one.
 *
 * Both matrices are symmetric and positive semidefinite, else the design refuses them
 * (`DesignStatus::bad_weights`). A singular `R` is a reading, or a combination of readings, with no noise
 * of its own. It is accepted as long as the innovation covariance S = CPCᵀ + HRHᵀ, which the gain
 * inverts, is not singular, and refused when it is (`DesignStatus::singular`).
 *
 * @par Checking the noise
 * No design can tell a density from a variance, and the result does not show a mistake. A wrong kind is
 * a factor of Ts in Q/R, 1000 at 1 kHz. The filter's bandwidth moves with a root of Q/R, the fourth
 * root on a double integrator, so the filter comes out a few times faster or slower, which is still a
 * plausible filter. Check the noise against the sensor instead:
 *
 * - At rest, the variance of a log of the readings is the diagonal of `R`.
 * - Running, the innovations y − ŷ of a filter with the right noise are white, with the covariance
 *   S = CPCᵀ + HRHᵀ of its design. `innovation()` reads the last one on FixedGainObserver and
 *   KalmanFilter; the MHE has none. A variance well above S says `Q` or `R` was given too small, and
 *   one well below S too large.
 *
 * @par Why neither field takes the other's kind
 * Neither field can take the other's kind without a model the design does not have:
 *
 * - A density for `R` becomes a variance only through the sensor's noise bandwidth, which the design
 *   cannot see. MATLAB®'s kalmd takes a density and uses R/Ts, the variance of a reading averaged over
 *   exactly one period (an integrate-and-dump sampler). A sensor with a filter or an output rate of its
 *   own keeps its variance when Ts changes, and R/Ts would move it. An encoder's quantization, q²/12,
 *   has no density at all. If your reading is such an average, give
 *   `reading_variance(asd, 1 / (2 * kTs))`. `matlab::kalmd` keeps MATLAB®'s convention.
 * - A covariance per step for `Q` on a continuous plant would have to be redone at each rate, and has
 *   the wrong shape. The dynamics correlate the states within the period, so what w adds to the state
 *   is a full NX × NX covariance, not an NW × NW one on the inputs of G. A double integrator's position
 *   takes Ts³/3 of the velocity's noise, for example. Q·Ts is only the first-order term.
 *
 * To give both per sample, use the discrete form, on a model that is per step already. The continuous form
 * also integrates a delay and a disturbance's walk into the period's noise.
 *
 * @note Compare with MATLAB®'s kalmd(sys, Qn, Rn, Ts), which takes both as densities and passes Rn/Ts
 *       as the reading's variance. matlab::kalmd keeps that convention.
 * @see "Stochastic Processes and Filtering Theory" (Jazwinski, 1970), ch. 7 (the continuous-discrete
 *      filter)
 * @see "Optimal State Estimation" (Simon, 2006), §8.1 (continuous and discrete white noise)
 *
 * @tparam NW Process-noise inputs, the columns of G. A plant that declares none (`StateSpace<NX, NU, NY>`)
 *            has noise on every state: the design reads it with G = I, and Q is NX × NX. A model
 *            discretized with an InputDelay or an OutputDelay counts its delay states among its states,
 *            so they take noise too. To keep them exact, give the design the continuous plant and the
 *            delay as an option.
 * @tparam NV Measurement-noise inputs, the columns of H. A plant that declares none has noise on every
 *            reading: the design reads it with H = I, and R is NY × NY.
 * @tparam T  The scalar, which the design converts to the plant's
 */
template<size_t NW, size_t NV, typename T = double>
struct KalmanNoise {
    using option_kind = kind::KalmanNoise; ///< Design option kind
    // Left out, Q and R do not compile: detail::required_noise is their default member initializer.

    /**
     * @brief The covariance of the process noise w on the inputs of G, NW × NW, positive semidefinite
     *        (required). On a continuous plant it is a density in (units of w)²·s, which the design
     *        integrates over Ts: never multiply it by Ts (from a one-sided density N in units/√Hz, it
     *        is N²/2). On a discrete plant it is the covariance added per step.
     */
    Matrix<NW, NW, T> Q = detail::required_noise<Matrix<NW, NW, T>, detail::NoiseField::Q>();

    /**
     * @brief The covariance of the measurement noise v at each sample, NV × NV, positive semidefinite
     *        (required unless it has no entries). The diagonal holds each reading's variance σ² in
     *        (units of y)², not a density and never divided by Ts. The entries off it are the
     *        cross-covariances between readings, usually 0. It is the same on a continuous and a
     *        discrete plant.
     */
    Matrix<NV, NV, T> R = detail::required_noise<Matrix<NV, NV, T>, detail::NoiseField::R>();

    /** @brief The noise in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr KalmanNoise<NW, NV, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

// Sizes from the fields, in order: `KalmanNoise{.Q = diag(…), .R = 0.01}`. A matrix gives its size, a
// scalar (one floating type throughout) is 1 × 1. The scalar guides take a floating type only, so two
// matrices of one type deduce as matrices.

/** @brief Sizes from the fields: Q and R matrices. */
template<size_t NW, size_t NV, typename T>
KalmanNoise(Matrix<NW, NW, T>, Matrix<NV, NV, T>) -> KalmanNoise<NW, NV, T>;
/** @brief Sizes from the field: a Q matrix alone, the process noise of a filter whose readings each bring their own R (ExtendedKalmanFilter). */
template<size_t NW, typename T>
KalmanNoise(Matrix<NW, NW, T>) -> KalmanNoise<NW, 0, T>;
/** @brief Sizes from the fields: a Q matrix, one reading. */
template<size_t NW, typename T>
    requires damp::is_floating_point_v<T>
KalmanNoise(Matrix<NW, NW, T>, T) -> KalmanNoise<NW, 1, T>;
/** @brief Sizes from the fields: one process input, an R matrix. */
template<size_t NV, typename T>
    requires damp::is_floating_point_v<T>
KalmanNoise(T, Matrix<NV, NV, T>) -> KalmanNoise<1, NV, T>;
/** @brief Sizes from the fields: one process input, one reading. */
template<typename T>
    requires damp::is_floating_point_v<T>
KalmanNoise(T, T) -> KalmanNoise<1, 1, T>;

/**
 * @struct InitialCovariance
 * @brief Starts a recursive Kalman filter, or a moving-horizon estimator, from the error covariance given.
 *
 * `KalmanFilter` (`Law<kRes, T>::Recursive`) starts from P₀, and its `reset()` returns to it, with
 * the estimate an InitialEstimate gives. Write it as `InitialCovariance{.P0 = diag(1.0, 0.1)}`: the
 * size comes from the matrix, or is 1 for a number, with one row per state of the filter's model, its
 * delay and disturbance states included, and a P₀ of another size does not compile. A P₀ that is not positive
 * semidefinite and finite is refused with `DesignStatus::invalid_parameter`. Left out, P₀ is the
 * design's steady-state P.
 *
 * A filter built from its model takes it in its constructor: a `KalmanFilter`, an `ExtendedKalmanFilter`, and an
 * `UnscentedKalmanFilter`, and an `ErrorStateKalmanFilter` built from its noise, whose P₀ is that of the error state.
 * Left out there, P₀ is the identity. One that is not a covariance does not compile there when constant-evaluated,
 * and at run time the filter is not `valid()`.
 *
 * On `design::mhe` it goes with a RecursiveArrival, whose covariance starts from P₀ in place of P∞, and
 * `MHE::reset()` returns to it. Without a RecursiveArrival it does not compile. The size is the same, one row
 * per state of the design's model. A P₀ too large for the scalar to weigh beside the first reading is refused
 * too, with `DesignStatus::singular`. P₀'s factor takes the place of P∞'s in the design, so it costs no RAM.
 *
 * Only an estimator that propagates its covariance reads it. The fixed-gain observer (`FixedGainObserver`, an observer's
 * `Law<kRes, T>`, and the filter of an LQG or an MPC) runs the steady-state gain and holds no
 * covariance, so P₀ costs it nothing. The recursive filter on members holds P₀'s factor for
 * `reset()`, NX × NX entries; on a `constexpr` design's `Law<kRes, T>::Recursive` it is a constant
 * of the type.
 *
 * @note Compare with the P0 of MATLAB®'s Kalman Filter block, its initial estimate error covariance.
 *
 * @tparam N The states of the estimator's model
 * @tparam T The scalar, which the design converts to the plant's
 */
template<size_t N = 1, typename T = double>
struct InitialCovariance {
    static constexpr size_t states = N;          ///< The states of the estimator's model
    using option_kind = kind::InitialCovariance; ///< Design option kind
    // Left out, P0 does not compile: detail::required_initial_covariance is its default member initializer.
    Matrix<N, N, T> P0 = detail::required_initial_covariance<Matrix<N, N, T>>(); ///< The covariance of the initial estimate's error, N × N, positive semidefinite (required), in the states' units squared
};

/** @brief InitialCovariance{.P0 = diag(1.0, 0.1)}: the size and the scalar from the matrix. */
template<size_t N, typename T>
InitialCovariance(Matrix<N, N, T>) -> InitialCovariance<N, T>;
/** @brief InitialCovariance{.P0 = p}: one state, a scalar. */
template<detail::FieldNumber P>
InitialCovariance(P) -> InitialCovariance<1, detail::field_scalar_t<P>>;

} // namespace design

namespace detail {

/** @brief A process noise's .Q of the type @p Q is a nonlinear filter's: NX × NX, one row per state of its model, in the model's scalar. */
template<typename Q, size_t NX, typename T>
inline constexpr bool process_noise_fits = damp::convertible_to<const Q&, Matrix<NX, NX, T>>;

/** @brief A .Q that does not fit (process_noise_fits). */
template<size_t NX, typename T>
struct MisfitQ {
    /** @brief From any value that is not an NX × NX matrix of T. */
    template<typename Q>
        requires(!process_noise_fits<Q, NX, T>)
    constexpr MisfitQ(const Q& /*Q*/) {} // NOLINT(google-explicit-constructor): implicit, so `{.Q = ...}` reaches the refusal
};

/** @brief `{.Q = ...}` with a Q that does not fit: what a nonlinear filter's refusing constructors take in its KalmanNoise's place, so one that fits never reaches them. */
template<size_t NX, typename T>
struct MisfitNoise {
    MisfitQ<NX, T> Q; ///< The Q that does not fit
};

/** @brief Refuses, at compile time, a nonlinear filter's process noise that does not fit its model: @p Noise is a MisfitNoise. */
template<typename Noise, size_t NX, typename T>
consteval void refuse_misfit_noise() {
    static_assert(
        process_noise_fits<Noise, NX, T>,
        "The filter's process noise .Q is NX x NX, a row and a column per state of the model, in the model's scalar: {.Q = diag(q1, ..., qNX)}, "
        "with .as<float>() on a matrix of doubles for a model in float."
    );
}

/** @brief The options a KalmanFilter built from its model takes after its noise: where it starts. */
using kalman_filter_options = option_set<kind::InitialEstimate, kind::InitialCovariance>;

/** @brief Each of @p Opts, what a filter's constructor takes after its model and its noise, is an option, which names what it is: a start as a bare ColVec and Matrix is none. */
template<typename... Opts>
inline constexpr bool filter_options_named = (design_option<Opts> && ...);

/** @brief The InitialEstimate and the InitialCovariance among @p Opts have one entry and one row per state of a filter's model, @p NX: one left out fits. */
template<size_t NX, typename... Opts>
inline constexpr bool filter_start_fits = [] {
    using Estimate = option_t<kind::InitialEstimate, design::InitialEstimate<NX>, Opts...>;
    using Covariance = option_t<kind::InitialCovariance, design::InitialCovariance<NX>, Opts...>;
    return Estimate::parameters == NX && Covariance::states == NX;
}();

/**
 * @brief The compile-time check of the options @p Opts of a filter built from its model of @p NX states:
 *        options, of the kinds of its option_set @p Set, at most one of each, and a start of the model's size
 * @return They are: false refuses, with one message
 */
template<typename Set, size_t NX, typename... Opts>
consteval bool check_filter_options() {
    static_assert(
        filter_options_named<Opts...>,
        "What follows a filter's model and noise are options, in any order, and each names what it is: design::InitialEstimate{x0} for the estimate it starts from, "
        "design::InitialCovariance{.P0 = P0} for its covariance, and on an UnscentedKalmanFilter design::SigmaPoints{.alpha = ...}."
    );
    if constexpr (filter_options_named<Opts...>) {
        Set::template check<Opts...>();
        if constexpr (Set::template known<Opts...> && Set::template unique<Opts...>) {
            static_assert(
                filter_start_fits<NX, Opts...>,
                "A filter's start has the size of its model: an InitialEstimate one entry per state, as reset(x0) takes it, and an InitialCovariance's .P0 is "
                "NX x NX, a row and a column per state."
            );
            return filter_start_fits<NX, Opts...>;
        }
    }
    return false;
}

/** @brief The estimate a filter of @p NX states starts from: that of the InitialEstimate among @p opts, else 0. */
template<size_t NX, typename T, typename... Opts>
constexpr ColVec<NX, T> initial_estimate(const Opts&... opts) {
    ColVec<NX, T> x0{};
    if constexpr (option_count<kind::InitialEstimate, Opts...> > 0) {
        const auto given = the<kind::InitialEstimate>(opts...);
        for (size_t i = 0; i < NX; ++i) {
            x0[i] = static_cast<T>(given.values[i]);
        }
    } else {
        (static_cast<void>(opts), ...);
    }
    return x0;
}

/** @brief The covariance a filter of @p NX states built from its model starts from: that of the InitialCovariance among @p opts, else the identity. */
template<size_t NX, typename T, typename... Opts>
constexpr Matrix<NX, NX, T> initial_covariance(const Opts&... opts) {
    if constexpr (option_count<kind::InitialCovariance, Opts...> > 0) {
        return damp::as<T>(the<kind::InitialCovariance>(opts...).P0);
    } else {
        (static_cast<void>(opts), ...);
        return Matrix<NX, NX, T>::identity();
    }
}

/** @brief Whether the estimate @p x0 is one to start from: finite. Otherwise it does not compile when constant-evaluated, as an InitialEstimate a design refuses. */
template<size_t NX, typename T>
[[nodiscard]] constexpr bool start_finite(const ColVec<NX, T>& x0) {
    return design_runs(entries_finite(x0), design::DesignStatus::invalid_parameter);
}

/** @brief The noise inputs a Kalman design reads: @p N (one per state, or per reading) when the plant declares none (@p NW = 0). */
template<size_t N, size_t NW>
inline constexpr size_t noise_inputs = (NW == 0) ? N : NW;

/** @brief KalmanNoise sized to the plant @p Sys: NX × NX process and NY × NY measurement noise when it declares no noise inputs. */
template<StateSpaceModel Sys>
using plant_noise = design::KalmanNoise<noise_inputs<Sys::states, Sys::process_noises>, noise_inputs<Sys::outputs, Sys::measurement_noises>, typename Sys::scalar>;

/**
 * @brief The plant as a Kalman design reads it: with no process-noise inputs (NW = 0), noise on
 *        every state (G = I); with no measurement-noise inputs (NV = 0), on every reading (H = I).
 */
template<StateSpaceModel Sys>
[[nodiscard]] constexpr decltype(auto) noise_model(const Sys& sys) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NY = Sys::outputs;
    constexpr size_t NW = Sys::process_noises;
    constexpr size_t NV = Sys::measurement_noises;
    using T = Sys::scalar;
    if constexpr (NW > 0 && NV > 0) {
        return (sys); // the plant itself
    } else {
        StateSpace<NX, Sys::inputs, NY, T, noise_inputs<NX, NW>, noise_inputs<NY, NV>> out{.A = sys.A, .B = sys.B, .C = sys.C, .D = sys.D, .Ts = sys.Ts};
        if constexpr (NW > 0) {
            out.G = sys.G;
        }
        if constexpr (NV > 0) {
            out.H = sys.H;
        }
        return out;
    }
}

/** @brief The limits a filter's set_limits takes: the box its disturbance estimate is clamped into. */
using observer_limit_kinds = option_set<kind::DisturbanceLimits>;

/**
 * @brief A filter's limits as its design's result holds them: the box its disturbance estimate d̂ is clamped into.
 *
 * FixedGainObserver and KalmanFilter read it as the option DisturbanceLimits.
 *
 * @tparam ND The disturbance states (0: `disturbance` is empty)
 */
template<size_t ND, typename T = double>
struct ObserverLimits {
    Bounds<ND, T> disturbance{}; ///< Bounds on the disturbance estimate d̂, in d's units (from DisturbanceLimits; unbounded without one)

    /** @brief Whether the limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return disturbance.valid(); }

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr ObserverLimits<ND, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace detail

namespace design {

/** @brief The noise's sizes and model under the designs' own detail: a Kalman design reads the plant as KalmanFilter's constructors do. */
namespace detail {

using ::damp::detail::ObserverLimits;

using ::damp::detail::noise_inputs;
using ::damp::detail::noise_model;
using ::damp::detail::plant_noise;

} // namespace detail

/**
 * @struct ObserverResult
 * @brief Holds a filter design: its discrete model, the innovation gain M, the predictor gain L =
 *        A·M, the error poles, and for a Kalman gain the noise and the steady-state covariance P.
 *
 * `design::observer` and `design::kalman` return it, and it is the filter half of a
 * `design::state_feedback` or `design::mpc` design with a filter. Its type holds the kind of the gain
 * spec it was designed from, `Spec`: `kind::KalmanNoise` for the steady-state Kalman gain
 * (KalmanResult), `kind::ObserverPoles` for a gain placed at error poles, and `kind::ObserverGain` for a
 * gain given. Every kind holds the model, M, L, e, and the box a DisturbanceLimits gave d̂ (`limits`). The
 * Kalman kind also holds Q, R, and P.
 *
 * Any kind runs on FixedGainObserver, with the constant gain M (`FixedGainObserver obs{res}` or
 * `Law<kRes, T>`). Only the Kalman kind runs on KalmanFilter (`Law<kRes, T>::Recursive`), which starts
 * from P and propagates it with Q and R. A gain placed or given has no noise, so its Q, R, and P are
 * empty and take no storage. Use `.as<float>()` to convert for embedded deployment.
 *
 * The sizes are the filter model's, its ObserverShape `S`: `S.nx` counts the plant's states, its delay
 * states, and the disturbance states, and `S.nu` the inputs: u, then a MeasuredDisturbance's known inputs.
 *
 * A design about an operating point (a linearization as the plant, or an OperatingPoint option) holds it
 * as `operating_point`, on the filter's model before the disturbance: the plant's x, then the point's u
 * in each input delay state and its y in each late reading's. Its inputs are the point's u, then 0 for a
 * MeasuredDisturbance's. The shape names the plant the point is of (`S.nxp`, `S.nup`, and `S.nidp`: its
 * states, its inputs, and its input delay states per input). So the runtime's `operating_point()` returns
 * the plant's point, its `set_operating_point` takes one and places it on the model, and a point of
 * another size does not compile. The runtime takes absolute readings and inputs and reports an absolute
 * estimate (FixedGainObserver).
 *
 * @tparam S    The filter's sizes, and the plant of the operating point it runs about (ObserverShape)
 * @tparam Spec The kind of the gain spec: `kind::KalmanNoise`, `kind::ObserverPoles`, or `kind::ObserverGain`
 * @tparam Init What the runtime starts from beyond 0 and P: an InitialEstimate's x̂₀, an InitialCovariance's P₀ (detail::FilterParts)
 *
 * @see "Optimal State Estimation" (Simon, 2006), §5.3
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 */
template<ObserverShape S, typename T = double, typename Spec = kind::KalmanNoise, detail::FilterParts Init = detail::FilterParts::none>
struct [[nodiscard]] ObserverResult {
    static_assert(
        damp::is_same_v<Spec, kind::KalmanNoise> || damp::is_same_v<Spec, kind::ObserverPoles> || damp::is_same_v<Spec, kind::ObserverGain>,
        "A filter's gain spec is a KalmanNoise, ObserverPoles or an ObserverGain: Spec is its kind."
    );

    // the shape's sizes, by the names the body reads
    static constexpr size_t NX = S.nx; ///< The filter's states
    static constexpr size_t NU = S.nu; ///< Inputs
    static constexpr size_t NY = S.ny; ///< Readings
    static constexpr size_t NW = S.nw; ///< Process-noise inputs
    static constexpr size_t NV = S.nv; ///< Measurement-noise inputs
    static constexpr size_t ND = S.nd; ///< Disturbance states

    // what the design has
    static constexpr ObserverShape       shape = S;                ///< The filter's sizes, and the plant of its point
    static constexpr bool                kPoint = S.about_point(); ///< The design runs about an operating point
    static constexpr detail::FilterParts kStart = Init;            ///< What the runtime starts from beyond 0 and P, and its gate

    /** @brief Says whether the gain is the steady-state Kalman gain: where it is, the noise and P are stored. */
    static constexpr bool kKalman = damp::is_same_v<Spec, kind::KalmanNoise>;

    /** @brief Names the plant the point is of: its states, its inputs, and its input delay states per input (zeros without a point). */
    static constexpr detail::PointPlant kPlant = detail::point_plant(S);

    // the fields' types: each empty where the design has no such field
    /** @brief Q, or none. */
    using ProcessNoise = detail::maybe<kKalman, Matrix<NW, NW, T>, detail::KalmanSlot::filter_process_noise>;

    /** @brief R, or none. */
    using ReadingNoise = detail::maybe<kKalman, Matrix<NV, NV, T>, detail::KalmanSlot::filter_reading_noise>;

    /** @brief P, or none. */
    using Covariance = detail::maybe<kKalman, Matrix<NX, NX, T>, detail::KalmanSlot::filter_covariance>;

    /** @brief The operating point, or none. */
    using Point = detail::maybe<kPoint, OperatingPoint<NX - ND, NU, NY, T>, detail::KalmanSlot::filter_point>;

    /** @brief x̂₀ less the point, or none. */
    using Start = detail::maybe<has(Init, detail::FilterParts::estimate), ColVec<NX, T>, detail::KalmanSlot::filter_start>;

    /** @brief P₀, or none. */
    using StartCovariance = detail::maybe<kKalman && has(Init, detail::FilterParts::covariance), Matrix<NX, NX, T>, detail::KalmanSlot::filter_start_cov>;

    /** @brief The gate's threshold, or none. */
    using GateLevel = detail::maybe<kKalman && has(Init, detail::FilterParts::gate), T, detail::KalmanSlot::filter_gate>;

    /** @brief Names the design in another scalar: as<U>()'s type. */
    template<typename U>
    using as_t = ObserverResult<S, U, Spec, Init>;

    StateSpace<NX, NU, NY, T, NW, NV>  sys{}; ///< The filter's model: the plant's states, its delay states, then the ND disturbance states
    [[no_unique_address]] ProcessNoise Q{};   ///< Per-step process noise covariance on G inputs (Kalman designs; empty otherwise)
    [[no_unique_address]] ReadingNoise R{};   ///< Per-sample measurement noise covariance on H inputs (Kalman designs; empty otherwise)
    Matrix<NX, NY, T>                  L{};   ///< Predictor gain A·M (MATLAB®'s L): x̂(k+1|k) = A·x̂(k|k−1) + B·u + L·(y − C·x̂(k|k−1) − D·u)

    /**
     * @brief Holds the innovation gain, the current form's (MATLAB®'s Mx, dlqe's M): x̂(k|k) =
     *        x̂(k|k−1) + M·(y − C·x̂(k|k−1) − D·u). A Kalman gain is P·Cᵀ·(C·P·Cᵀ + H·R·Hᵀ)⁻¹.
     */
    Matrix<NX, NY, T> M{};

    [[no_unique_address]] Covariance  P{};                                 ///< Steady-state a priori error covariance P(k|k−1), the filter DARE's solution (MATLAB®'s P; Kalman designs; empty otherwise)
    damp::array<damp::complex<T>, NX> e{};                                 ///< Discrete z-plane error poles eig((I − M·C)·A) = eig(A − L·C) (zero on failure)
    bool                              success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus                      status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    /**
     * @brief Holds the operating point on the filter's model before the disturbance: x_op, then
     *        u_op in each input delay state, and y_op in each late reading's (empty without a
     *        point).
     */
    [[no_unique_address]] Point operating_point{};

    detail::ObserverLimits<ND, T> limits{}; ///< The box the runtime clamps d̂ into after each update (from DisturbanceLimits; unbounded without one)

    /**
     * @brief Holds the estimate the runtime starts from and reset() returns to, an
     *        InitialEstimate's, less the operating point's x on the model before d:
     *        [x̂₀ − x_op; d̂₀] (empty without one: the runtime starts from 0, the point's x about
     *        one).
     */
    [[no_unique_address]] Start x0{};

    [[no_unique_address]] StartCovariance P0{}; ///< The covariance the recursive KalmanFilter starts from and reset() returns to, an InitialCovariance's (empty without one: it starts from P)

    [[no_unique_address]] GateLevel max_nis{}; ///< The largest NIS a law's filter takes, its design's InnovationGate (empty without one)

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Whether the design succeeded and every error pole is strictly inside the unit circle. */
    [[nodiscard]] constexpr bool is_stable() const {
        if (!success) {
            return false; // a refused design's e is zero-filled
        }
        for (size_t i = 0; i < NX; ++i) {
            if (!(e[i].abs() < T{1})) {
                return false;
            }
        }
        return true;
    }

    /** @brief Returns the same design in the scalar `U`: `res.as<float>()` for the embedded runtime. */
    template<typename U>
    [[nodiscard]] constexpr as_t<U> as() const {
        return detail::convert<T, U>(*this);
    }

    /**
     * @brief The filter as a discrete state-space block from [u; y] to the estimate x̂(k|k), d̂ last
     *
     * The tick with the fixed gain M: predict with the last input, then the update on y, the reading
     * less D times that input. The state is x̂(k|k) − M·y, and u is the input applied after the update,
     * a MeasuredDisturbance's after the plant's. About an operating point it is the filter in
     * deviations from it.
     */
    [[nodiscard]] constexpr StateSpace<NX, NU + NY, NX, T> to_state_space() const {
        return detail::current_estimator(sys.A, sys.B, sys.C, sys.D, M, sys.Ts);
    }
};

/**
 * @brief Names the steady-state Kalman filter's design: ObserverResult of the Kalman kind,
 *        design::kalman's result (and design::observer's with a KalmanNoise).
 */
template<ObserverShape S, typename T = double, detail::FilterParts Init = detail::FilterParts::none>
using KalmanResult = ObserverResult<S, T, kind::KalmanNoise, Init>;


} // namespace design

namespace detail {

/**
 * @brief A filter's operating point as its store holds it: the columns on its model before the
 *        disturbance, each a member, or a constant of the type whose zeros are no code (a
 *        `constexpr` design's). FixedGainObserver's and KalmanFilter's. The plant the point is of
 *        is the store's (Store::plant), a constant of the type on every store.
 */
template<typename Store, size_t NXE, size_t NU, size_t NY, typename T>
struct HeldFilterPoint {
    [[no_unique_address]] Store::template PointX<NXE> x{}; ///< x_op on the model before d
    [[no_unique_address]] Store::PointU               u{}; ///< u_op, then 0 for a measured disturbance's
    [[no_unique_address]] Store::PointY               y{}; ///< y_op

    constexpr HeldFilterPoint() = default;

    /** @brief From a point on the model, into members. */
    constexpr explicit HeldFilterPoint(const design::OperatingPoint<NXE, NU, NY, T>& p)
        requires(!Store::constant)
        : x(p.x), u(p.u), y(p.y) {}

    /** @brief The point on the model, dense. */
    [[nodiscard]] constexpr design::OperatingPoint<NXE, NU, NY, T> on_model() const { return {dense_of(x), dense_of(u), dense_of(y)}; }
};

/**
 * @brief The compile-time check of a point @p Given a caller hands a filter about a point of the
 *        plant @p Plant, reading @p NY outputs: the plant's, .x one entry per state and .u one per
 *        input, either left out, and .y one per output, which the filter reads
 * @return It is: false refuses, with the message
 */
template<typename Given, PointPlant Plant, size_t NY>
consteval bool plant_point_fits() {
    constexpr bool kSized = (Given::states == 0 || Given::states == Plant.states) && (Given::inputs == 0 || Given::inputs == Plant.inputs);
    static_assert(
        kSized,
        "The point is the plant's, the design::OperatingPoint the design took: .x one entry per plant state and .u one per plant input "
        "(either left out: 0). The filter places it on its own model."
    );
    constexpr bool kRead = Given::outputs == NY;
    static_assert(kRead, "A filter reads the point's y, its readings' offset: give .y, one entry per output, as linearize's point holds it.");
    return kSized && kRead;
}

/**
 * @brief Where a KalmanFilter keeps its model and noise: in the object, any value at run time, and
 *        where its shape runs about an operating point, the point, members
 *
 * A store says only what the filter's shape and scalar do not: this one nothing. The filter reads
 * the store `of<S, T>` on its own shape and scalar, as it reads every store (a `constexpr`
 * design's ConstantKalman names itself there).
 */
struct HeldKalman {
    /**
     * @brief The store on the filter's shape and scalar
     *
     * @tparam S The filter's sizes, and the plant of the point it runs about, as the design's type names it (design::ObserverResult)
     */
    template<ObserverShape S, typename T>
    struct of {
        static constexpr size_t NX = S.nx; ///< The filter's states
        static constexpr size_t NU = S.nu; ///< Inputs
        static constexpr size_t NY = S.ny; ///< Readings
        static constexpr size_t NW = S.nw; ///< Process-noise inputs
        static constexpr size_t NV = S.nv; ///< Measurement-noise inputs

        static constexpr bool       constant = false;        ///< The matrices are members
        static constexpr bool       boxed = true;            ///< A box on d̂ is held, unbounded by default (set_limits)
        static constexpr bool       point = S.about_point(); ///< The filter runs about an operating point, held as members
        static constexpr PointPlant plant = point_plant(S);  ///< The plant the point is of (zeros without one)

        using Model = StateSpace<NX, NU, NY, T, NW, NV>;                    ///< A, B, C, D, G, H, and Ts
        using ProcessNoise = HeldValue<Matrix<NW, NW, T>>;                  ///< Q
        using ReadingNoise = HeldValue<Matrix<NV, NV, T>>;                  ///< R of the model's own reading
        using ReadingFactor = HeldValue<detail::ReadingNoiseFactor<NY, T>>; ///< H R Hᵀ factored, and whether it is a covariance

        /** @brief Γ, Γ Γᵀ = G Q Gᵀ (detail::process_noise_factor). */
        using ProcessFactor = HeldValue<Matrix<NX, detail::noise_factor_columns<NX, NW>, T>>;

        template<size_t NXE>
        using PointX = ColVec<NXE, T>; ///< The point's x, on the model before d
        using PointU = ColVec<NU, T>;  ///< The point's u
        using PointY = ColVec<NY, T>;  ///< The point's y

        template<size_t N, typename U>
        using DisturbanceBox = HeldValue<Bounds<N, U>>; ///< The box on d̂, a member set_limits moves

        /** @brief The filter's model, which its model() returns. */
        [[nodiscard]] static constexpr const Model& model_of(const Model& sys) { return sys; }

        /** @brief The start reset() returns to, members: x̂₀ as stored, P₀'s factor, and whether P₀ factored. */
        struct Start {
            ColVec<NX, T>     x0{};            ///< x̂₀, as stored
            Matrix<NX, NX, T> S0{};            ///< P₀'s factor (the identity where P₀ did not factor)
            bool              valid{true};     ///< P₀ factored
            bool              absolute{false}; ///< x̂₀ is an InitialEstimate's, which set_operating_point leaves where it is (else the point's, which moves with it)

            /** @brief The estimate a filter holds at construction: 0, until a constructor sets it. */
            static constexpr ColVec<NX, T> estimate() { return {}; }

            /** @brief The factor a filter holds at construction: zeros, until a constructor sets it. */
            static constexpr Matrix<NX, NX, T> factor() { return {}; }

            /** @brief Holds the start a constructor just set, for reset(). */
            constexpr void hold(const ColVec<NX, T>& x, const Matrix<NX, NX, T>& factor, bool factored) { *this = Start{x, factor, factored}; }
        };
    };
};

/** @brief The covariance a Kalman design's recursive filter starts from: its InitialCovariance's P₀, else its steady-state P. */
template<typename R>
[[nodiscard]] constexpr auto start_covariance_of(const R& result) {
    if constexpr (has(R::kStart, FilterParts::covariance)) {
        return result.P0;
    } else {
        return result.P;
    }
}

/** @brief The estimate a filter design's runtime starts from, as it stores it: its InitialEstimate's x̂₀ less the point, else 0. */
template<typename R>
[[nodiscard]] constexpr auto start_estimate_of(const R& result) {
    if constexpr (has(R::kStart, FilterParts::estimate)) {
        return result.x0;
    } else {
        return ColVec<decltype(result.L)::rows(), damp::remove_cvref_t<decltype(result.sys.Ts)>>{};
    }
}

/**
 * @brief A `constexpr` design::kalman's model and noise as constants of the type: the store of the
 *        KalmanFilter that Law<kRes, T>::Recursive names
 *
 * A, B, C, and D are the design's matrices on their patterns, their values constants of the type
 * (ConstMatrix), so the products A x̂, B u, C x̂, and D u are masked by the design's zeros
 * (detail::sparse_mul): no term for an exact zero (a delay state's), under any floating-point
 * flags, and no multiply for an exact one. The square-root update takes the same A and C, so the
 * products A S and C S skip the same terms. The factors of G Q Gᵀ and H R Hᵀ are constants, and
 * the covariance starts at the design's P₀ (its steady state without an InitialCovariance),
 * factored in the design's own scalar; the estimate at its x̂₀. reset() returns to both constants.
 *
 * @tparam Res A design::kalman result with static storage, `constexpr`
 * @tparam T   The runtime scalar
 */
template<const auto& Res, typename T>
struct ConstantKalman {
    /** @brief The store on the filter's shape and scalar: itself, since it names its design, whose shape and scalar the filter's are. */
    template<ObserverShape, typename>
    using of = ConstantKalman;

    static constexpr bool constant = true;            ///< The matrices are constants of the type
    static constexpr auto design = damp::as<T>(Res);  ///< The design, in the runtime's scalar
    static_assert(constant_design_checked<design>()); // a failed or continuous design does not compile

    static constexpr auto kA = design.sys.A; ///< A
    static constexpr auto kB = design.sys.B; ///< B
    static constexpr auto kC = design.sys.C; ///< C
    static constexpr auto kD = design.sys.D; ///< D

    /** @brief Γ, Γ Γᵀ = G Q Gᵀ: the process noise on the state. */
    static constexpr auto kGamma = damp::as<T>(process_noise_factor(Res.sys.G, Res.Q));

    /** @brief H R Hᵀ factored, the noise of the model's own reading. */
    static constexpr auto kReadingFactor = damp::as<T>(reading_noise_factor(quadratic_form(Res.sys.H, Res.R)));

    static constexpr auto model = design.sys;       ///< What model() reads
    static constexpr auto process_noise = design.Q; ///< What process_noise() reads
    static constexpr auto reading_noise = design.R; ///< What measurement_noise() reads

    /** @brief The factor at construction and reset(): of the design's P₀, its steady-state P without an InitialCovariance. */
    static constexpr auto initial_factor = damp::as<T>(covariance_factor_or_identity(start_covariance_of(Res)));

    static constexpr auto       initial_estimate = damp::as<T>(start_estimate_of(Res)); ///< The estimate at construction and reset(), as stored: x̂₀ less the point, 0 without an InitialEstimate
    static constexpr bool       boxed = bounds_anything(design.limits.disturbance);     ///< The design's DisturbanceLimits bounds d̂: a constant box, and a clamp
    static constexpr bool       point = damp::remove_cvref_t<decltype(design)>::kPoint; ///< The design runs about an operating point
    static constexpr PointPlant plant = damp::remove_cvref_t<decltype(design)>::kPlant; ///< The plant the point is of (zeros without one)

    /** @brief The operating point's columns: x on the model before d, u, and y (empty without a point). */
    static constexpr auto kPoint = [] {
        if constexpr (point) {
            return design.operating_point;
        } else {
            return design::OperatingPoint<0, 0, 0, T>{};
        }
    }();
    using PointType = damp::remove_cvref_t<decltype(kPoint)>;             ///< The point's type
    static constexpr Matrix<PointType::states, 1, T>  kPointX = kPoint.x; ///< x_op
    static constexpr Matrix<PointType::inputs, 1, T>  kPointU = kPoint.u; ///< u_op
    static constexpr Matrix<PointType::outputs, 1, T> kPointY = kPoint.y; ///< y_op
    template<size_t>
    using PointX = ConstMatrix<kPointX>; ///< The point's x on the model before d: constants of the type, its zeros no code
    using PointU = ConstMatrix<kPointU>; ///< The point's u
    using PointY = ConstMatrix<kPointY>; ///< The point's y

    /** @brief A, B, C, and D, by the names the filter reads them under. */
    struct Model {
        static constexpr ConstMatrix<kA> A{}; ///< A
        static constexpr ConstMatrix<kB> B{}; ///< B
        static constexpr ConstMatrix<kC> C{}; ///< C
        static constexpr ConstMatrix<kD> D{}; ///< D
    };
    using ProcessNoise = TypeConstant<process_noise>;       ///< Q, a constant of the type: no member
    using ReadingNoise = TypeConstant<reading_noise>;       ///< R, a constant of the type: no member
    using ProcessFactor = TypeConstant<kGamma>;             ///< Γ, a constant of the type: no member
    using ReadingFactor = TypeConstant<kReadingFactor>;     ///< The reading's factor, a constant of the type: no member
    static constexpr auto kBox = design.limits.disturbance; ///< The design's box on d̂ (unbounded without a DisturbanceLimits)
    template<size_t N, typename U>
    using DisturbanceBox = TypeConstant<kBox>; ///< The box on d̂, a constant of the type: no member

    /** @brief The filter's model, which its model() returns: the design's, whatever the filter holds. */
    [[nodiscard]] static constexpr const auto& model_of(const Model&) { return model; }

    /** @brief The start reset() returns to, constants of the type: the design's x̂₀ and P₀'s factor, which it checked. */
    struct Start {
        static constexpr const auto& x0 = initial_estimate; ///< x̂₀, as stored
        static constexpr const auto& S0 = initial_factor;   ///< P₀'s factor
        static constexpr bool        valid = true;          ///< P₀ factored

        /** @brief The estimate a filter holds at construction: the design's x̂₀. */
        [[nodiscard]] static constexpr const auto& estimate() { return initial_estimate; }

        /** @brief The factor a filter holds at construction: of the design's P₀. */
        [[nodiscard]] static constexpr const auto& factor() { return initial_factor; }

        /** @brief The start is the type's: nothing to hold. */
        template<typename X, typename F>
        constexpr void hold(const X&, const F&, bool) const {}
    };
};

} // namespace detail

/**
 * @brief Runs the recursive Kalman filter of a linear model, which propagates the estimate and its
 *        covariance each tick.
 *
 * Use it where the gain cannot be constant: a reading whose noise or geometry changes, several sensors at
 * different rates, or a start from an uncertain estimate. Where the readings arrive every period with a
 * constant noise, run the same design on FixedGainObserver. Its gain is constant, and at 10 states and 6
 * outputs it takes about 6 % of this filter's multiply-accumulates per tick, with no square root.
 *
 * Call `predict(u)` once per period with the input the plant receives over it, and an update for each
 * reading:
 *
 * @code
 * // A cart: x = [position, speed], u = force per unit mass, y = its position from a rangefinder
 * constexpr double     kTs = 0.01;
 * constexpr StateSpace kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
 * constexpr auto       kRes = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.0, 0.5), .R = 1e-4});
 * static constinit KalmanFilter kf{kRes.as<float>()}; // a failed design does not compile
 *
 * // Each tick: the rangefinder, a wheel's speed when one arrived, then the force for the next period
 * float tick(float range, bool wheel_read, float wheel_speed) {
 *     kf.update(ColVec{range}); // the model's own reading, with its C, D, and R
 *     if (wheel_read) {
 *         kf.update(ColVec{wheel_speed}, Matrix{{0.0F, 1.0F}}, Matrix{{0.01F}}); // another sensor: y = C·x + v, its R
 *     }
 *     const float u = (-4.0F * kf.state()[0]) - (3.0F * kf.state()[1]); // a law on the estimate
 *     kf.predict(ColVec{u});                                              // to the next sample
 *     return u;
 * }
 * @endcode
 *
 * `step(y, u)` is both in one call: predict with the input applied over the last period, then update.
 * Without a design, build the filter from a discrete model and its noise:
 * `KalmanFilter kf{sys, {.Q = Q, .R = R}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}`, a start
 * left out being 0 and the identity.
 *
 * | Member | What it is |
 * | --- | --- |
 * | predict(u) | carries the estimate and its covariance over one period, with the input applied over it |
 * | predict(u, Φ), predict(u, Φ, Q), predict(u, Φ, B, Q) | the same with this period's own transition, noise, and input matrix, for a linear model that changes at run time |
 * | update(y), update(y, gate) | corrects with the model's own reading, with its C, D, and R; with a gate, rejects one whose NIS passes it |
 * | update(y, C, R), update(y, C, D, R) | corrects with another reading, y = C·x + v or C·x + D·u + v; an InnovationGate may follow R |
 * | step(y, u), step(y, u, gate) | one tick: predicts with the input applied over the last period, updates with the model's own reading, behind a gate or not, and returns the estimate |
 * | state(), state_estimate(), disturbance_estimate() | the estimate of every state, of the model's states, and of the disturbance |
 * | covariance(), covariance_factor() | the error covariance P, and its triangular factor S, P = S·Sᵀ |
 * | innovation(), nis(), log_likelihood(), last_status() | the last reading's innovation, its NIS and log-likelihood, and whether it was taken, refused, or rejected |
 * | model(), sample_time() | the discrete model and its Ts |
 * | process_noise(), set_process_noise(Q), measurement_noise(), set_measurement_noise(R) | Q per step and the R of the model's own reading, and each replaced at run time |
 * | set_state(x), reset(x0), reset(x0, P0) | the estimate overwritten; a restart from an estimate, with the start's P₀ or a covariance of its own. Each returns false, with nothing changed, for a value that is not finite or not a covariance |
 * | reset() | a return to the design's start, x̂₀ and P₀ (its InitialEstimate and InitialCovariance, else 0 and P∞) |
 * | operating_point(), set_operating_point(op) | the plant's point the filter runs about, and the point moved with the estimate kept |
 * | disturbance_limits(), set_limits(opts...) | the box the disturbance estimate is clamped into after each update, the design's DisturbanceLimits, as that option; moves it at run time |
 * | valid() | whether the filter runs: its design succeeded, or its model and noise are usable |
 *
 * The Φ, B, C, and D given to a tick are each a dense Matrix, a PatternMatrix, whose zeros and ones are known
 * at compile time, or a ConstMatrix, whose every entry is. A zero of the last two costs nothing and a one no
 * multiply, for the same estimate to rounding.
 *
 * An update is refused, with the estimate and the covariance unchanged, for a reading that is not finite, an
 * R that is not positive semidefinite, or an innovation covariance C·P·Cᵀ + R that is singular.
 * `last_status()` says whether the last reading was taken. A `predict` with a Φ, a B, or a Q of its own is
 * refused where one is not usable, and `last_status()` says so until the next update.
 *
 * An R given to an update should be positive definite, but for a reading with no noise of its own, whose row is
 * 0. One that is singular because the readings' noises depend on each other, such as V·Vᵀ with fewer columns
 * than readings, is indefinite to rounding about once in a hundred, and that update is refused. Raise each
 * variance of such an R by 1e-4 of itself in `float`, or by 1e-12 in `double`: an update does not do it, as it
 * would cost every tick code. The design and `set_measurement_noise(R)` do, for the model's own R.
 *
 * `nis()` reads the normalized innovation squared of the last reading, νᵀ S⁻¹ ν with S = C·P·Cᵀ + R, and
 * `log_likelihood()` its Gaussian log-likelihood. Every update takes an InnovationGate after its R,
 * `kf.update(y, C, R, {.max_nis = 11.34F})`, and rejects a reading whose NIS passes it (`rejected`, nothing
 * changed). `set_process_noise(Q)` and `set_measurement_noise(R)` replace the noise at run time, except on `Law<kRes, T>::Recursive`. A design's
 * DisturbanceLimits clamps the disturbance estimate after each update taken, and leaves the covariance as it is.
 *
 * The initial covariance, Q, and R may be singular: a state known exactly, or a noise input with no variance.
 * A reading with no noise of its own is a perfect measurement, and the estimate then agrees with it to
 * rounding. It is refused only where the state it reads is already known exactly.
 *
 * `valid()` is false for a filter from a failed design, or from a model whose Ts is not finite and positive
 * or whose P₀, Q, or R is not positive semidefinite and finite. None of these compiles when
 * constant-evaluated. At run time `predict` then changes nothing, and every update is refused. A
 * `reset(x0, P0)` with a good P₀ makes the filter valid again, unless its model or its noise is what failed.
 *
 * @par Time-varying model
 * A model that is linear in the state, with an A known at run time, keeps this filter:
 * `predict(u, Phi)` takes the transition of each period, where an ExtendedKalmanFilter pays for an RK4 step, a
 * Jacobian, and a series. A noise given each period costs what that saves. A model that `design::kalman`
 * refuses, because one value of its A alone does not show every state, is built without a design:
 * @code
 * // A motor's load and inertia from its encoder: x = [θ, ω, a_d, γ], ω̇ = γ·i_q + a_d, a_d and γ random walks.
 * // A³ = 0, so Φ = I + A·Ts + A²·Ts²/2 exactly, with the measured i_q in two entries
 * inline constexpr auto kPhi = SparsityPattern<4, 4>::identity().values(0, 1, 1, 3).values(1, 2, 1, 2);
 *
 * // each period: the encoder now, and the current held over the period before it
 * void tick(float angle, float iq) {
 *     constexpr float            ts = 1e-3F;
 *     constexpr float            h = 0.5F * ts * ts;
 *     PatternMatrix<kPhi, float> Phi;
 *     mat::set_block<0, 1>(Phi, Matrix{{ts, h, h * iq}});
 *     mat::set_block<1, 2>(Phi, Matrix{{ts, ts * iq}});
 *     kf.predict({}, Phi); // the input sits in Phi: none beside it
 *     kf.update(ColVec{angle});
 * }
 * @endcode
 *
 * @par Disturbance model and delays
 * A design with a disturbance model runs as one filter on the plant's states and the disturbance's, d last.
 * `state_estimate()` reads the plant's states and `disturbance_estimate()` d. A design with an InputDelay or
 * an OutputDelay holds the delay states among its states, after the plant's. An input's delay states are
 * known exactly, so their covariance is zero.
 *
 * @par Operating point
 * On a design about an operating point (a linearization as the plant, or an OperatingPoint option) the
 * filter takes and reports absolute values: inputs, readings, estimates, `set_state(x)`, and
 * `reset(x0, P0)`. Inside it works in deviations from the point, which keep their precision in float far
 * from zero. `set_operating_point(op)` moves the point and keeps the estimate, and an InitialEstimate's start, absolute.
 * A `predict` with a Φ of its own is absent there.
 *
 * @par Constant model
 * On a `constexpr` design, `Law<kRes, float>::Recursive` is this filter with the model and the noise as
 * constants of the type. They take no RAM, and the products with A and C have no term for an exact zero. It
 * is default-constructed only, at an estimate of 0 with the design's steady-state covariance. An update with
 * another C runs dense.
 *
 * @par Algorithm
 * The filter computes
 * @f[
 *   \hat x \leftarrow A \hat x + B u, \qquad P \leftarrow A P A^\top + G Q G^\top
 * @f]
 * in `predict`, and in an update
 * @f[
 *   K = P C^\top (C P C^\top + R)^{-1}, \qquad
 *   \hat x \leftarrow \hat x + K (y - C \hat x - D u), \qquad
 *   P \leftarrow (I - K C) P .
 * @f]
 * It holds the lower-triangular factor S of the covariance, @f$P = S S^\top@f$, and never P itself. A
 * covariance stored as P loses its small eigenvalues once its condition number passes about 1/ε, which a
 * prior far wider than a reading's noise reaches in float. The factor holds the square of that range.
 * `predict` triangularizes @f$[A S,\ G Q^{1/2}]@f$ by Householder reflections. An update whitens the reading
 * with the factor of its R, then applies Carlson's triangular update one row at a time.
 *
 * @tparam S     The filter's sizes (ObserverShape): its states, the model's then the nd disturbance states, its inputs, its outputs, and its noise inputs, the columns of G and H.
 * @tparam T     Scalar type (default: float).
 * @tparam StoreKind Where the model and the noise are stored, less the shape and the scalar, which the filter gives it (`StoreKind::of<S, T>`): members by default. `Law<kRes, T>::Recursive` names the store that holds them as constants.
 *
 * @see "Optimal State Estimation" (Simon, 2006), §5.1
 * @see "Discrete square root filtering: a survey of current techniques" (Kaminski, Bryson &
 *      Schmidt, 1971), IEEE TAC 16(6)
 * @see "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal 11(9)
 */
template<ObserverShape S, typename T = float, typename StoreKind = detail::HeldKalman>
struct KalmanFilter {
    using Store = StoreKind::template of<S, T>; ///< Where the model and the noise are stored, on this shape and scalar

    static constexpr size_t NX = S.nx; ///< The filter's states: the model's, then the ND disturbance states
    static constexpr size_t NU = S.nu; ///< Inputs of the model
    static constexpr size_t NY = S.ny; ///< Outputs of the model
    static constexpr size_t NW = S.nw; ///< Process-noise inputs, the columns of G
    static constexpr size_t NV = S.nv; ///< Measurement-noise inputs, the columns of H
    static constexpr size_t ND = S.nd; ///< Disturbance states among the NX, last

    static_assert(ND <= NX, "The disturbance states are among the filter's.");
    static constexpr size_t NXE = NX - ND; ///< The model's states before the disturbance: the plant's, then its delay states

    /**
     * @brief Names what step() and state() return: the estimate the filter holds, by const
     *        reference, or about an operating point its absolute value, formed on the call.
     */
    using Estimate = damp::conditional_t<Store::point, ColVec<NX, T>, const ColVec<NX, T>&>;

    static constexpr size_t NXP = Store::plant.states; ///< The plant's states, of the plant the operating point is of (0 without a point)
    static constexpr size_t NUP = Store::plant.inputs; ///< The plant's inputs

private:
    template<ObserverShape, typename, typename>
    friend struct KalmanFilter;

    friend struct detail::Access; // a law reads the stored deviation, and set_limits the limits as the filter stores them

    /** @brief Γ lower triangular (NW ≥ NX), or the dense G Q½. */
    static constexpr detail::FactorShape kNoiseShape = detail::noise_factor_is_triangular<NX, NW> ? detail::FactorShape::lower : detail::FactorShape::dense;

    static constexpr bool kBoxed = (ND > 0) && Store::boxed;     ///< d̂ is clamped into a box after each update taken
    static constexpr bool kBoxHeld = kBoxed && !Store::constant; ///< The box is a member, which set_limits moves

    using Box = detail::maybe<kBoxed, typename Store::template DisturbanceBox<ND, T>, detail::KalmanSlot::kalman_box>; ///< The box on d̂, where one is held: a member, or a constant of the type

    using Start = Store::Start; ///< The start reset() returns to: members, or constants of the type

    using HeldPoint = detail::HeldFilterPoint<Store, NXE, NU, NY, T>;                       ///< The operating point as the store holds it: members, or constants of the type whose zeros are no code
    using Point = detail::maybe<Store::point, HeldPoint, detail::KalmanSlot::kalman_point>; ///< The operating point, where the design took one

    /** @brief Which reading an update takes: the model's own, whose innovation innovation() reads, or another with its C and R. */
    enum class Reading : uint8_t {
        other, ///< A reading with its own C and R: its innovation is not kept
        own,   ///< The model's own reading: its innovation is kept for innovation(), unless refused
    };

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store::Model         sys_{};                         ///< The filter's model
    ColVec<NX, T>                              x_{Start::estimate()};          ///< Estimate as stored: a deviation from the operating point about one
    ColVec<NU, T>                              u_prev_{initial_input()};       ///< The input the plant holds, for the feedthrough
    ColVec<NY, T>                              innov_{};                       ///< The innovation of the last update(y) taken or rejected, the model's own reading
    Matrix<NX, NX, T>                          S_{Start::factor()};            ///< Lower-triangular factor of the error covariance, P = S Sᵀ
    [[no_unique_address]] Store::ProcessNoise  Q_{};                           ///< Process noise covariance
    [[no_unique_address]] Store::ReadingNoise  R_{};                           ///< Measurement noise covariance of the model's own reading
    [[no_unique_address]] Store::ProcessFactor Gamma_{};                       ///< Γ, Γ Γᵀ = G Q Gᵀ, factored once
    [[no_unique_address]] Store::ReadingFactor Lr_{};                          ///< H R Hᵀ factored once; not valid when it is not a covariance, and update(y) then refuses
    detail::InnovationFit<T>                   fit_{};                         ///< The NIS and the spread of the last reading taken or rejected
    UpdateStatus                               last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    bool                                       model_valid_{Store::constant};  ///< Built from a successful design, or a discrete model whose noise factors; a constant store does not compile otherwise
    bool                                       covariance_valid_{true};        ///< P₀, at construction or a reset since, factored
    [[no_unique_address]] Point                point_{};                       ///< The operating point the deviations are about (a design that took one)
    [[no_unique_address]] Box                  box_{};                         ///< The box on d̂ (a dense filter with disturbance states; unbounded until a design or set_limits gives one)
    [[no_unique_address]] Start                start_{};                       ///< x̂₀ and P₀'s factor, which reset() returns to (members; constants of the type on a constant store)

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a filter with no design, which is not `valid()` until it is assigned one; `Law<kRes, T>::Recursive` is valid. */
    constexpr KalmanFilter() = default;

    /**
     * @brief Constructs the filter from its design, in any scalar, at the design's start: its x̂₀ and P₀.
     *
     * The estimate starts from the design's InitialEstimate, else 0, or the point on a design about one. The
     * covariance starts from its InitialCovariance, else the design's steady-state P. reset() returns to both,
     * which the filter holds as members: x̂₀ and P₀'s factor, NX + NX × NX entries. The design's Q and R are the noise.
     * A design with a disturbance model gives a filter of its ND disturbance states, or, on a filter whose shape
     * leaves nd out, states like any other. A failed design does not compile when constant-evaluated, and the error names
     * its status. At run time `valid()` is false and the filter changes nothing.
     *
     * @param result The design, from `design::kalman` or `design::observer` with a KalmanNoise.
     */
    template<ObserverShape SR, typename U, detail::FilterParts Init>
        requires(!Store::constant && SR.nx == NX && SR.nu == NU && SR.ny == NY && SR.nw == NW && SR.nv == NV && (ND == 0 || SR.nd == ND))
    constexpr KalmanFilter(const design::KalmanResult<SR, U, Init>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : sys_(model_of(result)),
          x_(damp::as<T>(detail::start_estimate_of(result))),
          Q_(damp::as<T>(result.Q)),
          R_(damp::as<T>(result.R)),
          Gamma_(damp::as<T>(detail::process_noise_factor(result.sys.G, result.Q))),
          Lr_(damp::as<T>(detail::reading_noise_factor(quadratic_form(result.sys.H, result.R)))),
          model_valid_(usable(result.success, result.status, result.sys, result.Q, result.R)) {
        static_assert(
            detail::same_point(SR, S),
            "This filter runs about a point exactly when its design took one, of the same plant: let it deduce, KalmanFilter kf{res}, or name Law<kRes, T>::Recursive."
        );
        if constexpr (Store::point) {
            point_ = HeldPoint(damp::as<T>(result.operating_point));
            u_prev_ = start_input(); // the input held before any predict: the point's
        }
        if constexpr (kBoxHeld && SR.nd == ND) {
            const auto box = damp::as<T>(result.limits.disturbance);
            if (box.valid()) {
                box_.set(box); // a design's box is one; a result filled by hand keeps the unbounded one
            }
        }
        start_covariance(result.success ? detail::start_covariance_of(result) : Matrix<NX, NX, U>::identity());
        hold_start();
        start_.absolute = has(Init, detail::FilterParts::estimate);
    }

    /**
     * @brief Constructs the filter from a discrete model and its noise, `KalmanFilter kf{sys, {.Q = Q, .R = R}}`.
     *
     * The model's own reading, which `update(y)` takes, has the covariance H·R·Hᵀ. A continuous model, a noise
     * or a covariance that is not positive semidefinite and finite, or a start that is not finite, does not compile when
     * constant-evaluated. At run time `valid()` is false and the filter changes nothing.
     *
     * @param model The discrete model (Ts > 0).
     * @param noise The noise: Q the covariance added per step on the inputs of G, R the covariance of each reading on the inputs of H.
     * @param opts  The start, which reset() returns to: an InitialEstimate (left out, 0) and an InitialCovariance (left out, the identity), in any order, at most one of each kind.
     */
    template<typename... Opts>
        requires(!Store::constant)
    constexpr KalmanFilter(const StateSpace<NX, NU, NY, T, NW, NV>& model, const design::KalmanNoise<NW, NV, T>& noise, const Opts&... opts)
        : sys_(model),
          Q_(noise.Q),
          R_(noise.R),
          Gamma_(detail::process_noise_factor(model.G, noise.Q)),
          Lr_(detail::reading_noise_factor(quadratic_form(model.H, noise.R))),
          model_valid_(usable(true, design::DesignStatus::ok, model, noise.Q, noise.R)) {
        if constexpr (detail::check_filter_options<detail::kalman_filter_options, NX, Opts...>()) {
            x_ = detail::initial_estimate<NX, T>(opts...);
            start_covariance(detail::initial_covariance<NX, T>(opts...));
            covariance_valid_ = detail::start_finite(x_) && covariance_valid_;
            hold_start();
        }
    }

    /**
     * @brief Constructs the filter from a discrete model that names no noise inputs.
     *
     * A model with no G has noise on every state (G = I, Q is NX × NX), and one with no H on every reading (H = I,
     * R is NY × NY), as `design::kalman` reads it. The arguments are otherwise those of the form above.
     *
     * @param model The discrete model (Ts > 0).
     * @param noise The noise: Q the covariance added per step, R the covariance of each reading.
     * @param opts  The start: an InitialEstimate and an InitialCovariance, in any order, at most one of each kind.
     */
    template<size_t NWP, size_t NVP, typename... Opts>
        requires(!Store::constant && (NWP != NW || NVP != NV) && detail::noise_inputs<NX, NWP> == NW && detail::noise_inputs<NY, NVP> == NV)
    constexpr KalmanFilter(const StateSpace<NX, NU, NY, T, NWP, NVP>& model, const design::KalmanNoise<NW, NV, T>& noise, const Opts&... opts)
        : KalmanFilter(detail::noise_model(model), noise, opts...) {}

    /** @brief Constructs the same filter in another scalar, with its estimate and covariance. */
    template<typename U>
        requires(!Store::constant)
    constexpr KalmanFilter(const KalmanFilter<S, U, detail::HeldKalman>& other) // NOLINT(google-explicit-constructor): a scalar conversion
        : sys_(damp::as<T>(other.sys_)),
          x_(damp::as<T>(other.x_)),
          u_prev_(damp::as<T>(other.u_prev_)),
          innov_(damp::as<T>(other.innov_)),
          S_(damp::as<T>(other.S_)),
          Q_(damp::as<T>(other.Q_.value())),
          R_(damp::as<T>(other.R_.value())),
          Gamma_(damp::as<T>(other.Gamma_.value())),
          Lr_(damp::as<T>(other.Lr_.value())),
          fit_{static_cast<T>(other.fit_.nis), static_cast<T>(other.fit_.inv_spread), static_cast<T>(other.fit_.entries)},
          model_valid_(other.model_valid_),
          covariance_valid_(other.covariance_valid_),
          start_{damp::as<T>(other.start_.x0), damp::as<T>(other.start_.S0), other.start_.valid, other.start_.absolute} {
        if constexpr (Store::point) {
            point_ = HeldPoint(damp::as<T>(other.point_.on_model()));
        }
        if constexpr (kBoxHeld) {
            box_.set(damp::as<T>(other.box_.value()));
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Propagates the estimate and the covariance over one period with the input `u`.
     *
     * `u` is the input the plant receives over the period. The updates' feedthrough D·u takes it until the next
     * predict. A filter that is not valid() changes nothing.
     *
     * The input is not tested: one that is not finite makes the estimate not finite, and every reading after it is
     * refused until a reset. Check it first, with damp::isfinite, where it can be.
     */
    constexpr void predict(const ColVec<NU, T>& u) {
        if (!valid()) {
            return;
        }
        u_prev_ = u;
        x_ = (sys_.A * x_) + (sys_.B * deviation(u));
        detail::sqrt_time_update<kNoiseShape>(S_, sys_.A, Gamma_.value());
    }

    /**
     * @brief Propagates the estimate and the covariance over one period with the input `u` and the transition Φ
     *        of this period, for a linear model whose A changes at run time.
     *
     * The model's B and its process noise per step stay in force, and only A is replaced, for this period alone:
     * `model()` and `predict(u)` keep the filter's own. Pass `{}` for `u` where the input sits in Φ and the model
     * has none to add.
     *
     * Φ is the discrete transition, which you form: @f$e^{A T_s}@f$ of a continuous A held over the period. Where A
     * is nilpotent the series ends, and Φ has a closed form in a few entries. Φ is on every state of the filter,
     * its delay and disturbance states included, as an update's C is.
     *
     * A filter that is not valid(), and a Φ that is not finite, are refused: nothing changes, `valid()` included,
     * and `last_status()` is `refused` until the next update. The input is not tested, as in `predict(u)`.
     *
     * The function is absent on a filter about an operating point. A new Φ there could act on the state, as an
     * update's C does, or on its deviation from the point, as the design's A does, and the two differ by (Φ − I)·x_op.
     *
     * @param u   The input the plant receives over the period, which the updates' D·u takes until the next predict.
     * @param Phi The transition over the period, NX × NX: a Matrix, or a PatternMatrix or a ConstMatrix, whose zeros and ones cost nothing.
     */
    template<typename PhiMatrix = Matrix<NX, NX, T>>
        requires(!Store::point && detail::tick_matrix_of<PhiMatrix, NX, NX, T>)
    constexpr void predict(const ColVec<NU, T>& u, const PhiMatrix& Phi) {
        const TickMatrix<PhiMatrix, NX>& transition = Phi;
        if (!valid() || !finite(transition)) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        propagate(u, transition, sys_.B, Gamma_.value());
    }

    /**
     * @brief Propagates over one period with the transition Φ and the process noise Q of this period.
     *
     * Q is what `set_process_noise` takes, the covariance added per step on the inputs of G, and holds for this
     * period alone. It is factored on each call, which costs more than the rest of the prediction: where the
     * noise is fixed, leave it out. From a density Qc on the rate of the state, the trapezoidal rule that
     * ExtendedKalmanFilter integrates by is `quadratic_form(Phi, Qh) + Qh` with Qh = Qc·Ts/2, on a model without a G.
     *
     * It is refused as the form without Q is, and for a Q that is not positive semidefinite and finite.
     *
     * @param u   The input the plant receives over the period.
     * @param Phi The transition over the period, NX × NX: a Matrix, a PatternMatrix, or a ConstMatrix.
     * @param Q   The covariance added over the period on the inputs of G, NW × NW, positive semidefinite.
     */
    template<typename PhiMatrix = Matrix<NX, NX, T>>
        requires(!Store::point && detail::tick_matrix_of<PhiMatrix, NX, NX, T>)
    constexpr void predict(const ColVec<NU, T>& u, const PhiMatrix& Phi, const Matrix<NW, NW, T>& Q) {
        predict_with<TickMatrix<PhiMatrix, NX>>(u, Phi, sys_.B, Q);
    }

    /**
     * @brief Propagates over one period with the whole model of this period: the transition Φ, the input matrix B,
     *        and the process noise Q.
     *
     * It is the form for a linear time-varying plant whose input gain changes too. To keep the model's noise, pass
     * `process_noise()`. It is refused as the form without B is, and for a B that is not finite.
     *
     * @param u   The input the plant receives over the period.
     * @param Phi The transition over the period, NX × NX: a Matrix, a PatternMatrix, or a ConstMatrix.
     * @param B   The discrete input matrix over the period, NX × NU: as Phi, any of the three.
     * @param Q   The covariance added over the period on the inputs of G, NW × NW, positive semidefinite.
     */
    template<typename PhiMatrix = Matrix<NX, NX, T>, typename BMatrix = Matrix<NX, NU, T>>
        requires(!Store::point && detail::tick_matrix_of<PhiMatrix, NX, NX, T> && detail::tick_matrix_of<BMatrix, NX, NU, T>)
    constexpr void predict(const ColVec<NU, T>& u, const PhiMatrix& Phi, const BMatrix& B, const Matrix<NW, NW, T>& Q) {
        const TickMatrix<BMatrix, NX, NU>& input = B;
        if (!finite(input)) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        predict_with<TickMatrix<PhiMatrix, NX>>(u, Phi, input, Q);
    }

    /**
     * @brief Corrects the estimate with the model's own reading, whose C, D, and noise are the model's.
     *
     * `innovation()` then gives the innovation of this reading. A refused reading changes nothing, and
     * `last_status()` says so.
     *
     * @param y The reading.
     */
    constexpr void update(const ColVec<NY, T>& y) { correct_own(y, detail::NoGate{}); }

    /**
     * @brief Corrects the estimate with the model's own reading unless its NIS passes the gate's threshold.
     *
     * A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS
     * that failed. The update forms the NIS before it applies any row of the reading.
     *
     * @param y    The reading.
     * @param gate The largest NIS taken, a χ² quantile for NY degrees of freedom: `{.max_nis = 9.21F}` rejects 1 % of good readings of 2 entries.
     */
    constexpr void update(const ColVec<NY, T>& y, const design::InnovationGate<T>& gate) { correct_own(y, gate); }

    /**
     * @brief Corrects the estimate with a reading of any size, y = C·x + v, such as a second sensor's.
     *
     * Use it too for a reading whose noise or geometry changes, or for a part of the model's outputs. A
     * refused reading changes nothing, and `last_status()` says so.
     *
     * @param y The reading, NY2 entries.
     * @param C Output matrix of the reading on the filter's states, NY2 × NX: a Matrix, or a PatternMatrix or a ConstMatrix, whose zeros and ones cost nothing.
     * @param R Covariance of the reading's noise, positive definite. A row with no variance is taken too, as a perfect measurement.
     */
    template<size_t NY2, typename CMatrix = Matrix<NY2, NX, T>>
        requires detail::tick_matrix_of<CMatrix, NY2, NX, T>
    constexpr void update(const ColVec<NY2, T>& y, const CMatrix& C, const damp::type_identity_t<Matrix<NY2, NY2, T>>& R) {
        correct_reading<TickMatrix<CMatrix, NY2>>(y, C, R, detail::NoGate{});
    }

    /**
     * @brief Corrects the estimate with a reading of any size that has a feedthrough, y = C·x + D·u + v.
     *
     * u is the input of the last `predict`. A refused reading changes nothing, and `last_status()` says so.
     *
     * @param y The reading, NY2 entries.
     * @param C Output matrix of the reading on the filter's states, NY2 × NX: a Matrix, a PatternMatrix, or a ConstMatrix.
     * @param D Feedthrough of the input, NY2 × NU: as C, any of the three.
     * @param R Covariance of the reading's noise, positive definite. A row with no variance is taken too, as a perfect measurement.
     */
    template<size_t NY2, typename CMatrix = Matrix<NY2, NX, T>, typename DMatrix = Matrix<NY2, NU, T>>
        requires(detail::tick_matrix_of<CMatrix, NY2, NX, T> && detail::tick_matrix_of<DMatrix, NY2, NU, T>)
    constexpr void update(
        const ColVec<NY2, T>&                             y,
        const CMatrix&                                    C,
        const DMatrix&                                    D,
        const damp::type_identity_t<Matrix<NY2, NY2, T>>& R
    ) {
        correct_reading<TickMatrix<CMatrix, NY2>, TickMatrix<DMatrix, NY2, NU>>(y, C, D, R, detail::NoGate{});
    }

    /**
     * @brief Corrects the estimate with a reading y = C·x + v unless its NIS passes the gate's threshold.
     *
     * A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS
     * that failed.
     *
     * @param y    The reading, NY2 entries.
     * @param C    Output matrix of the reading on the filter's states, NY2 × NX: a Matrix, a PatternMatrix, or a ConstMatrix.
     * @param R    Covariance of the reading's noise, positive definite, as an update takes it.
     * @param gate The largest NIS taken, a χ² quantile for NY2 degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings of 3 entries.
     */
    template<size_t NY2, typename CMatrix = Matrix<NY2, NX, T>>
        requires detail::tick_matrix_of<CMatrix, NY2, NX, T>
    constexpr void update(const ColVec<NY2, T>& y, const CMatrix& C, const damp::type_identity_t<Matrix<NY2, NY2, T>>& R, const design::InnovationGate<T>& gate) {
        correct_reading<TickMatrix<CMatrix, NY2>>(y, C, R, gate);
    }

    /** @brief Corrects the estimate with a reading y = C·x + D·u + v unless its NIS passes the gate's threshold. */
    template<size_t NY2, typename CMatrix = Matrix<NY2, NX, T>, typename DMatrix = Matrix<NY2, NU, T>>
        requires(detail::tick_matrix_of<CMatrix, NY2, NX, T> && detail::tick_matrix_of<DMatrix, NY2, NU, T>)
    constexpr void update(
        const ColVec<NY2, T>&                             y,
        const CMatrix&                                    C,
        const DMatrix&                                    D,
        const damp::type_identity_t<Matrix<NY2, NY2, T>>& R,
        const design::InnovationGate<T>&                  gate
    ) {
        correct_reading<TickMatrix<CMatrix, NY2>, TickMatrix<DMatrix, NY2, NU>>(y, C, D, R, gate);
    }

    /**
     * @brief Runs one tick, given the reading first and then the last input: predicts with the input, then corrects with the model's own reading.
     *
     * With one input and one output, the two swapped compile too, so mind the order.
     *
     * When the reading is refused the prediction stands, and `last_status()` says so. A filter that is not
     * valid() returns the estimate as it was.
     *
     * @param y The reading taken now.
     * @param u The input applied over the period before it.
     * @return The estimate, as `state()` gives it.
     */
    constexpr Estimate step(const ColVec<NY, T>& y, const ColVec<NU, T>& u) {
        predict(u);
        update(y);
        return state();
    }

    /**
     * @brief Runs one tick with the reading behind a gate: predicts with the last input, then corrects with the
     *        model's own reading unless its NIS passes the gate's threshold.
     *
     * When the gate rejects the reading the prediction stands, and `last_status()` is `rejected`.
     *
     * @param y    The reading taken now.
     * @param u    The input applied over the period before it.
     * @param gate The largest NIS taken, a χ² quantile for NY degrees of freedom, as `update(y, gate)` takes it.
     * @return The estimate, as `state()` gives it.
     */
    constexpr Estimate step(const ColVec<NY, T>& y, const ColVec<NU, T>& u, const design::InnovationGate<T>& gate) {
        predict(u);
        update(y, gate);
        return state();
    }

    // ---- state --------------------------------------------------------------------------

    /**
     * @brief Returns the estimate of the filter's states, the ND disturbance states last.
     *
     * It is absolute about an operating point, and is then formed on the call and returned by value. Otherwise it
     * is returned by reference.
     */
    [[nodiscard]] constexpr Estimate state() const { return absolute(x_); }

    /** @brief Returns the estimate of the model's states, without the ND disturbance states, absolute about an operating point. */
    constexpr ColVec<NXE, T> state_estimate() const {
        if constexpr (Store::point) {
            return detail::plus_column(detail::leading<NXE>(x_), point_.x);
        } else {
            return detail::leading<NXE>(x_);
        }
    }

    /**
     * @brief Returns the estimate of the disturbance, the last ND states: a number where the model has one, else a ColVec, with no entries when ND = 0.
     *
     * With an `InputDisturbance` it is in the units of u and adds to u.
     */
    [[nodiscard]] constexpr detail::reported_t<ND, T> disturbance_estimate() const {
        if constexpr (ND == 1) {
            return x_[NXE];
        } else {
            ColVec<ND, T> d{};
            for (size_t i = 0; i < ND; ++i) {
                d[i] = x_[NXE + i];
            }
            return d;
        }
    }

    /**
     * @brief Overwrites the estimate, as `state()` reports it, with the covariance and the last input kept.
     *
     * Use it between updates to clamp the estimate to a physical bound or to wrap an angle.
     *
     * @param x The estimate, as `state()` reports it.
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool set_state(const ColVec<NX, T>& x) {
        const ColVec<NX, T> held = stored(x);
        if (!detail::entries_finite(held)) {
            return false;
        }
        x_ = held;
        return true;
    }

    /**
     * @brief Returns the filter to its start: the estimate to x̂₀ and the covariance to P₀, with the noise kept.
     *
     * x̂₀ is the design's InitialEstimate, else 0, or the operating point; P₀ its InitialCovariance, else its
     * steady-state P. A filter built from a model returns to its own, else to 0 and the identity. The last input
     * (0, or the point's u), the innovation, the last status, and the last reading's NIS are forgotten.
     */
    constexpr void reset() {
        x_ = start_.x0;
        S_ = start_.S0;
        covariance_valid_ = start_.valid; // a constant store's is true, the design's P₀ checked
        forget();
    }

    /**
     * @brief Restarts the filter from an estimate, with the covariance `reset()` returns to.
     *
     * That P₀ is the design's InitialCovariance, else its steady-state P, or the one the filter was built with.
     * What is forgotten and what is kept are as in `reset(x0, P0)`.
     *
     * @param x0 The estimate, as `state()` reports it.
     * @return True when the filter restarted. False, with nothing changed, for an x0 with an entry that is not
     *         finite, and on a filter built with a P0 that is not a covariance: give it one, `reset(x0, P0)`.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NX, T>& x0) {
        if (!start_.valid || !set_state(x0)) {
            return false;
        }
        S_ = start_.S0;
        covariance_valid_ = true;
        forget();
        return true;
    }

    /**
     * @brief Restarts the filter from an estimate and its covariance, with the noise and the start kept.
     *
     * The last input, the innovation, and the last status are forgotten. A later reset() returns to the
     * design's start, not to these. A filter that was not `valid()` for the P0 it was built with is valid after it.
     *
     * @param x0 The estimate, as `state()` reports it.
     * @param P0 Its covariance, positive semidefinite; it may be singular.
     * @return True when the filter restarted. False, with nothing changed, for an x0 with an entry that is not
     *         finite, and for a P0 that is not symmetric, positive semidefinite, and finite.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0) {
        Matrix<NX, NX, T> factor{};
        if (!detail::factor_covariance(P0, factor) || !set_state(x0)) {
            return false;
        }
        S_ = factor;
        covariance_valid_ = true;
        forget();
        return true;
    }

    // ---- covariance and status ----------------------------------------------------------

    /**
     * @brief Returns whether the last update took its reading (`ok`), refused it (`refused`), or its gate rejected it (`rejected`), with the estimate and the covariance unchanged.
     *
     * A `predict` with a Φ of its own that is refused sets `refused` too, until the next update.
     */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last reading taken or rejected, S = C·P·Cᵀ + R: 0 before any. */
    [[nodiscard]] constexpr T nis() const { return fit_.nis; }

    /**
     * @brief Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + n·log 2π) for a reading of n entries: 0 before any.
     *
     * Summed over a log, it is what the prediction-error method maximizes to identify a parameter or to tune Q
     * and R. The update keeps √det S as a product of the rows' standard deviations, so a reading whose det S
     * is past the scalar's range (far below 10⁻³⁸ in float, as from many rows of microradian noise) gives
     * the NIS term alone.
     */
    [[nodiscard]] constexpr T log_likelihood() const { return fit_.log_likelihood(); }

    /**
     * @brief Returns the innovation y − C·x̂ − D·u of the last `update(y)` taken or rejected.
     *
     * It is 0 before the first. A reading its gate rejects leaves its own here, the one that failed. A refused
     * reading leaves it as it was, and so does a reading with a C of its own.
     */
    [[nodiscard]] constexpr const ColVec<NY, T>& innovation() const { return innov_; }

    /**
     * @brief Returns true when the filter runs: its design succeeded, or its model is discrete with a noise
     *        and an initial covariance that are positive semidefinite.
     */
    [[nodiscard]] constexpr bool valid() const { return model_valid_ && covariance_valid_; }

    /** @brief Returns the covariance P of the estimate's error, formed from its factor on each call. */
    constexpr Matrix<NX, NX, T> covariance() const { return detail::covariance_of_factor(S_); }

    /** @brief Returns the factor S of the covariance, P = S·Sᵀ, lower triangular, with a zero row for a state known exactly. */
    [[nodiscard]] constexpr const Matrix<NX, NX, T>& covariance_factor() const { return S_; }

    // ---- model and noise ----------------------------------------------------------------

    /** @brief Returns the filter's discrete model. */
    [[nodiscard]] constexpr const StateSpace<NX, NU, NY, T, NW, NV>& model() const {
        return Store::model_of(sys_);
    }

    /** @brief Returns the model's sample time [s], the period of a `predict(u)`. */
    [[nodiscard]] constexpr T sample_time() const { return model().Ts; }

    /** @brief Returns the covariance Q of the process noise per step, on the inputs of G. */
    [[nodiscard]] constexpr const Matrix<NW, NW, T>& process_noise() const {
        return Q_.value();
    }

    /** @brief Returns the covariance R of the model's own reading, on the inputs of H. */
    [[nodiscard]] constexpr const Matrix<NV, NV, T>& measurement_noise() const {
        return R_.value();
    }

    /**
     * @brief Replaces the process-noise covariance Q per step, on the inputs of G, for an adaptive Q or tuning on the device.
     *
     * Q is factored once, here. One that is not positive semidefinite and finite is refused: false, and nothing
     * changed. The estimate, the covariance, and `valid()` are kept. It does not compile on
     * `Law<kRes, T>::Recursive`, whose noise is a constant of the type.
     *
     * @param Q The covariance added per step on the inputs of G, NW × NW, positive semidefinite.
     * @return true when the covariance was taken.
     */
    [[nodiscard]] constexpr bool set_process_noise(const Matrix<NW, NW, T>& Q)
        requires(!Store::constant)
    {
        auto gamma = Gamma_.value();
        if (!detail::process_noise_factor(sys_.G, Q, gamma)) {
            return false;
        }
        Gamma_.set(gamma);
        Q_.set(Q);
        return true;
    }

    /**
     * @brief Replaces the covariance R of the model's own reading, on the inputs of H, for an adaptive R or tuning on the device.
     *
     * H·R·Hᵀ is factored once, here. An R that is not positive semidefinite and finite is refused: false, and nothing
     * changed. The estimate, the covariance, and `valid()` are kept. A reading with a C of its own brings its R to each
     * update. It does not compile on `Law<kRes, T>::Recursive`, whose noise is a constant of the type.
     *
     * @param R The covariance of each reading on the inputs of H, NV × NV, positive semidefinite.
     * @return true when the covariance was taken.
     */
    [[nodiscard]] constexpr bool set_measurement_noise(const Matrix<NV, NV, T>& R)
        requires(!Store::constant)
    {
        const auto factor = detail::reading_noise_factor(quadratic_form(sys_.H, R));
        if (!detail::factorable_covariance(R) || !factor.valid) {
            return false;
        }
        Lr_.set(factor);
        R_.set(R);
        return true;
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits the disturbance estimate is clamped into after each update: the design's DisturbanceLimits, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::DisturbanceLimits<ND, T> disturbance_limits() const
        requires(ND > 0)
    {
        return detail::limit_option<design::DisturbanceLimits<ND, T>>(limits());
    }

    /**
     * @brief Changes the limits the disturbance estimate is clamped into, from the next update taken on.
     *
     * It takes a `DisturbanceLimits`, one entry per disturbance state at each end given; an end left out is
     * unbounded. To move one end, change it on what `disturbance_limits()` returns, and pass it back.
     * A filter without a disturbance model has no such limits: this does not compile on one, nor on
     * `Law<kRes, T>::Recursive`, whose box is a constant of the type.
     *
     * @return True when they are in force. False, with nothing changed, for an end that is NaN or ±Inf, or a lower
     *         end above its upper one.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(!Store::constant && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::observer_limit_kinds>(*this, opts...);
    }

    // ---- operating point ----------------------------------------------------------------

    /**
     * @brief Returns the operating point the filter runs about: the plant's states, inputs, and outputs there.
     *
     * It is the point the design took, or the last `set_operating_point`. It has the plant's sizes, without
     * the delay states that the filter's model adds.
     */
    [[nodiscard]] constexpr design::OperatingPoint<NXP, NUP, NY, T> operating_point() const
        requires Store::point
    {
        return detail::plant_point<NXP, NUP>(point_.on_model());
    }

    /**
     * @brief Moves the operating point of the filter's model, with the estimate and its covariance kept.
     *
     * The readings and the inputs from then on are about the new point. It is the plant's point, as
     * `design::linearize` and `design::trim` hold it: the filter places it on its own model, u in each input
     * delay state and y in each late reading's. `.x` or `.u` left out is 0. The filter reads `.y`, so a point
     * without it does not compile, and neither does a `.x` or a `.u` of another size than the plant's.
     *
     * The function is absent on a design without a point, and on `Law<kRes, T>::Recursive`, whose point is a
     * constant of the type.
     *
     * @param op The new point, in any scalar.
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires(Store::point && !Store::constant)
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        if constexpr (!detail::plant_point_fits<design::OperatingPoint<GX, GU, GY, U>, Store::plant, NY>()) {
            return false; // refused at compile time above
        } else {
            const design::OperatingPoint<NXE, NU, NY, T> p = detail::filter_point<NXE, NU>(damp::as<T>(op), Store::plant);
            if (!detail::point_finite(p)) {
                return false;
            }
            for (size_t i = 0; i < NXE; ++i) {
                x_(i) += detail::formed(point_.x(i) - p.x(i)); // the absolute estimate stays: the move formed first, or fast-math takes x̂ to absolute units and back
            }
            if (start_.absolute) {
                for (size_t i = 0; i < NXE; ++i) {
                    start_.x0(i) += detail::formed(point_.x(i) - p.x(i)); // and so does an InitialEstimate's x̂₀, which reset() returns to
                }
            }
            point_ = HeldPoint(p);
            return true;
        }
    }

private:
    // ---- construction -------------------------------------------------------------------

    /** @brief start_input() of a constant store, the held input's initializer. */
    static constexpr ColVec<NU, T> initial_input() {
        if constexpr (Store::point && Store::constant) {
            return detail::plus_column(ColVec<NU, T>{}, typename Store::PointU{});
        } else {
            return ColVec<NU, T>{};
        }
    }

    /** @brief A design's model in the filter's scalar, or no constant expression when the design failed: the first member built, so the refusal carries the design's status. */
    template<typename Result>
    [[nodiscard]] static constexpr StateSpace<NX, NU, NY, T, NW, NV> model_of(const Result& result) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        return damp::as<T>(result.sys);
    }

    /** @brief Forgets the last input, the innovation, the last status, and the last reading's NIS, as every reset does. */
    constexpr void forget() {
        u_prev_ = start_input();
        innov_ = ColVec<NY, T>{};
        last_status_ = UpdateStatus::ok;
        fit_ = detail::InnovationFit<T>{};
    }

    /** @brief The start a constructor just set, x̂₀ and P₀'s factor, held for reset() on members (constants of the type on a constant store). */
    constexpr void hold_start() { start_.hold(x_, S_, covariance_valid_); }

    /**
     * @brief Whether a model and its noise run: a successful design (@p success, or a model) on a
     *        Ts finite and positive, with a finite G and H and a Q, an R, and an H R Hᵀ that factor.
     *        Otherwise it does not compile when constant-evaluated (the error names the status).
     */
    template<typename U>
    [[nodiscard]] static constexpr bool usable(
        bool                                     success,
        design::DesignStatus                     status,
        const StateSpace<NX, NU, NY, U, NW, NV>& model,
        const Matrix<NW, NW, U>&                 Q,
        const Matrix<NV, NV, U>&                 R
    ) {
        const auto finite = [](U v) { return damp::isfinite(v); };
        const bool discrete = damp::finite_positive(model.Ts);
        const bool finite_g = mat::all_of(model.G, finite) && mat::all_of(model.H, finite); // the model's noise inputs
        const bool factors = detail::factorable_covariance(Q) && detail::factorable_covariance(R) && detail::factorable_covariance(quadratic_form(model.H, R));
        const bool ok = success && discrete && finite_g && factors;
        if (!ok && damp::is_constant_evaluated()) {
            // constant-evaluated (constinit / constexpr): a failed design, a continuous model, a G or H that is not finite, or a noise that is not a covariance does not compile
            detail::refuse_failed_design(
                !success ? status
                         : (!discrete ? design::DesignStatus::invalid_sample_time : (finite_g ? design::DesignStatus::bad_weights : design::DesignStatus::non_finite_model))
            );
        }
        return ok;
    }

    /**
     * @brief S ← the factor of @p P, taken in P's scalar, and whether P factored: the identity
     *        when it does not, which does not compile when constant-evaluated
     */
    template<typename U>
    constexpr void start_covariance(const Matrix<NX, NX, U>& P) {
        Matrix<NX, NX, U> factor{};
        covariance_valid_ = detail::factor_covariance(P, factor);
        if (!covariance_valid_) {
            factor = detail::covariance_factor_or_identity(P); // the identity at run time; a refusal when constant-evaluated
        }
        S_ = damp::as<T>(factor);
    }

    // ---- the tick helpers ---------------------------------------------------------------

    /** @brief What the products read a caller's R × C matrix @p M as (detail::tick_matrix_t). */
    template<typename M, size_t R, size_t C = NX>
    using TickMatrix = detail::tick_matrix_t<M, R, C, T>;

    /** @brief Whether every entry of a matrix of this tick is finite: a Φ's or a B's, of a PatternMatrix the values it holds. */
    template<typename M>
    [[nodiscard]] static constexpr bool finite(const M& m) {
        if constexpr (!detail::is_pattern_matrix<M>) {
            return mat::all_of(m, [](T v) { return damp::isfinite(v); });
        } else if constexpr (M::constant) {
            return true; // constants of the type, checked there
        } else {
            for (const T v : m.values) {
                if (!damp::isfinite(v)) {
                    return false;
                }
            }
            return true;
        }
    }

    /**
     * @brief One period's step with its own Φ: x̂ ← Φ x̂ + B u, and S the factor of Φ P Φᵀ + Γ Γᵀ.
     *
     * predict(u) writes the same three lines on the model's own A: GCC gives it more code through this call,
     * and a filter that never takes a Φ pays nothing for it.
     */
    template<typename PhiMatrix, typename BMatrix>
    constexpr void propagate(const ColVec<NU, T>& u, const PhiMatrix& Phi, const BMatrix& B, const Matrix<NX, detail::noise_factor_columns<NX, NW>, T>& Gamma) {
        u_prev_ = u;
        x_ = (Phi * x_) + (B * u);
        detail::sqrt_time_update<kNoiseShape>(S_, Phi, Gamma);
    }

    /** @brief The predict with a period's own Φ, B (checked by the caller), and Q, factored here: refused, with nothing changed, unless all are usable. */
    template<typename PhiMatrix, typename BMatrix>
    constexpr void predict_with(const ColVec<NU, T>& u, const PhiMatrix& Phi, const BMatrix& B, const Matrix<NW, NW, T>& Q) {
        Matrix<NX, detail::noise_factor_columns<NX, NW>, T> Gamma{};
        if (!valid() || !finite(Phi) || !detail::process_noise_factor(model().G, Q, Gamma)) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        propagate(u, Phi, B, Gamma);
    }

    /** @brief The input held before any predict: the operating point's u about one, so its deviation is 0. */
    constexpr ColVec<NU, T> start_input() const {
        if constexpr (Store::point) {
            return detail::plus_column(ColVec<NU, T>{}, point_.u);
        } else {
            return ColVec<NU, T>{};
        }
    }

    /**
     * @brief An input in the model's units: less the operating point's u about one, formed before
     *        anything reads it (detail::formed), so fast-math cannot regroup u − u_op with the
     *        estimate's deviation
     */
    [[nodiscard]] constexpr decltype(auto) deviation(const ColVec<NU, T>& u) const {
        if constexpr (Store::point) {
            return detail::formed(detail::minus_column(u, point_.u));
        } else {
            return (u);
        }
    }

    /**
     * @brief The model's own reading in its units: less the operating point's y about one, formed
     *        first (detail::formed): `(y − y_op) − C·x̂` regrouped as `y − (y_op + C·x̂)` rounds C·x̂
     *        at y_op's resolution
     */
    [[nodiscard]] constexpr decltype(auto) reading(const ColVec<NY, T>& y) const {
        if constexpr (Store::point) {
            return detail::formed(detail::minus_column(y, point_.y));
        } else {
            return (y);
        }
    }

    /**
     * @brief A reading @p y of another C, y = C·x + v on the absolute state, in the model's
     *        units: less C·x_op about an operating point, formed first as reading()'s, and @p y
     *        itself without one
     *
     * C·x_op is formed in the filter's scalar, so the reading's value at the point carries the
     * rounding of that product: half an ulp of the reading or so, the same on every tick.
     */
    template<size_t NY2, typename CMatrix>
    constexpr ColVec<NY2, T> reading_of(const ColVec<NY2, T>& y, const CMatrix& C) const {
        if constexpr (Store::point) {
            return detail::formed(ColVec<NY2, T>(y - (C * absolute(ColVec<NX, T>{}))));
        } else {
            static_cast<void>(C);
            return y;
        }
    }

    /** @brief A reading @p y of another C and D, y = C·x + D·u + v in absolute units, in the model's units: less C·x_op + D·u_op about an operating point, as reading_of(y, C). */
    template<size_t NY2, typename CMatrix, typename DMatrix>
    constexpr ColVec<NY2, T> reading_of(const ColVec<NY2, T>& y, const CMatrix& C, const DMatrix& D) const {
        if constexpr (Store::point) {
            return detail::formed(ColVec<NY2, T>(y - ((C * absolute(ColVec<NX, T>{})) + (D * start_input()))));
        } else {
            static_cast<void>(C);
            static_cast<void>(D);
            return y;
        }
    }

    /** @brief The update with the model's own reading, behind @p gate (detail::NoGate or an InnovationGate). */
    template<typename Gate>
    constexpr void correct_own(const ColVec<NY, T>& y, const Gate& gate) {
        if (!valid()) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        const auto innovation = [this, y](const ColVec<NX, T>& xhat) { return ColVec<NY, T>(reading(y) - ((sys_.C * xhat) + (sys_.D * deviation(u_prev_)))); };
        last_status_ = on_estimate<Reading::own>(innovation, sys_.C, Lr_.value(), gate);
    }

    /** @brief The update with a reading y = C·x + v, C dense or on its pattern, behind @p gate. */
    template<typename CMatrix, size_t NY2, typename Gate>
    constexpr void correct_reading(const ColVec<NY2, T>& y, const CMatrix& C, const Matrix<NY2, NY2, T>& R, const Gate& gate) {
        correct([&C, dy = reading_of(y, C)](const ColVec<NX, T>& xhat) { return ColVec<NY2, T>(dy - (C * xhat)); }, C, R, gate);
    }

    /** @brief The update with a reading y = C·x + D·u + v, C and D dense or on their patterns, behind @p gate. */
    template<typename CMatrix, typename DMatrix, size_t NY2, typename Gate>
    constexpr void correct_reading(const ColVec<NY2, T>& y, const CMatrix& C, const DMatrix& D, const Matrix<NY2, NY2, T>& R, const Gate& gate) {
        correct([this, &C, &D, dy = reading_of(y, C, D)](const ColVec<NX, T>& xhat) { return ColVec<NY2, T>(dy - ((C * xhat) + (D * deviation(u_prev_)))); }, C, R, gate);
    }

    /** @brief The update with the innovation @p innovation(x̂), output matrix C (dense or on its pattern) and reading covariance R, factored here, behind @p gate. */
    template<typename Innovation, typename CMatrix, size_t NYS, typename Gate>
    constexpr void correct(Innovation innovation, const CMatrix& C, const Matrix<NYS, NYS, T>& R, const Gate& gate) {
        if (!valid()) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        last_status_ = on_estimate<Reading::other>(innovation, C, detail::tick_noise_factor(R), gate); // an R that is not a covariance: fail closed
    }

    /**
     * @brief Carlson's update (detail::sqrt_measurement_update) with the innovation
     *        @p innovation(x̂), C dense or on its pattern and the reading's noise factor, on one
     *        stored x̂ (detail::correct_estimate): every update of the filter runs through here
     *
     * @tparam Which The reading: the model's own keeps its innovation for innovation(), unless refused
     */
    template<Reading Which, typename Innovation, typename CMatrix, size_t NYS, typename Gate>
    constexpr UpdateStatus on_estimate(Innovation innovation, const CMatrix& C, const detail::ReadingNoiseFactor<NYS, T>& noise, const Gate& gate) {
        const UpdateStatus taken = detail::correct_estimate(x_, [this, innovation, &C, &noise, &gate](ColVec<NX, T>& xhat) {
            const ColVec<NYS, T> nu = innovation(xhat);
            const UpdateStatus   status = detail::sqrt_measurement_update(S_, xhat, nu, C, noise, fit_, gate);
            if constexpr (Which == Reading::own) {
                if (status != UpdateStatus::refused) {
                    innov_ = nu; // a rejected reading's too, as its NIS; a refused one leaves the last
                }
            }
            return status;
        });
        if (taken == UpdateStatus::ok) {
            hold_disturbance(); // a refused or rejected reading changes nothing
        }
        return taken;
    }

    // ---- state helpers ------------------------------------------------------------------

    /**
     * @brief Returns the estimate as the filter stores it, a deviation from the operating point about one.
     *
     * It is for a law that runs on the deviation. Read `state()` or `state_estimate()` instead, which are
     * absolute.
     */
    [[nodiscard]] constexpr const ColVec<NX, T>& at_command() const { return x_; }

    /** @brief The stored state @p xhat in absolute units: the point's x added on the model before d, itself (in place) without a point. */
    [[nodiscard]] constexpr decltype(auto) absolute(const ColVec<NX, T>& xhat) const {
        if constexpr (Store::point) {
            ColVec<NX, T> out = xhat;
            for (size_t i = 0; i < NXE; ++i) {
                out(i) += point_.x(i, 0);
            }
            return out;
        } else {
            return (xhat);
        }
    }

    /** @brief An absolute state @p x_abs as the filter stores it: less the point's x on the model before d, itself without a point. */
    constexpr ColVec<NX, T> stored(const ColVec<NX, T>& x_abs) const {
        ColVec<NX, T> out = x_abs;
        if constexpr (Store::point) {
            for (size_t i = 0; i < NXE; ++i) {
                out(i) -= point_.x(i, 0);
            }
        }
        return out;
    }

    // ---- limit helpers ------------------------------------------------------------------

    /** @brief Whether the filter holds a limit of the option kind @p Kind: the box on d̂, a member. */
    template<typename Kind>
    static constexpr bool holds_limit = kBoxHeld && damp::is_same_v<Kind, design::kind::DisturbanceLimits>;

    /** @brief The limits in force as the filter stores them (detail::Access): unbounded where it holds none. */
    [[nodiscard]] constexpr detail::ObserverLimits<ND, T> limits() const { return {held_box()}; }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const detail::ObserverLimits<ND, T>& lim)
        requires kBoxHeld
    {
        if (!lim.valid()) {
            return false;
        }
        box_.set(lim.disturbance);
        return true;
    }

    /** @brief The box on d̂ in force: the member, a `constexpr` design's constant, or unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<ND, T> held_box() const {
        if constexpr (kBoxed) {
            return box_.value();
        } else {
            return Bounds<ND, T>{};
        }
    }

    /** @brief Clamps the disturbance estimate into its box, where one is held. */
    constexpr void hold_disturbance() {
        if constexpr (kBoxed) {
            const ColVec<ND, T> d = held_box().saturate(disturbance_estimate());
            for (size_t i = 0; i < ND; ++i) {
                x_[NXE + i] = d[i];
            }
        }
    }
};

/** @brief Deduce the filter from its design, keeping the result's scalar and its operating point: KalmanFilter kf{res.as<float>()}. */
template<ObserverShape S, typename T, detail::FilterParts Init>
KalmanFilter(const design::KalmanResult<S, T, Init>&) -> KalmanFilter<S, T, detail::HeldKalman>;

/** @brief Deduce a copy as the filter it copies: the constructor from another scalar deduces the default one. */
template<ObserverShape S, typename T>
KalmanFilter(const KalmanFilter<S, T, detail::HeldKalman>&) -> KalmanFilter<S, T, detail::HeldKalman>;

/**
 * @brief Deduce the filter from its model, the noise in braces and the start among the options: KalmanFilter kf{sys, {.Q = Q, .R = R}, design::InitialEstimate{x0}}.
 *        The noise is sized as the designs size it: a plant that names no G (or H) has noise on every state (reading).
 */
template<StateSpaceModel Sys, typename... Opts>
KalmanFilter(const Sys&, const detail::plant_noise<Sys>&, const Opts&...) -> KalmanFilter<
    ObserverShape{
        .nx = Sys::states,
        .nu = Sys::inputs,
        .ny = Sys::outputs,
        .nw = detail::noise_inputs<Sys::states, Sys::process_noises>,
        .nv = detail::noise_inputs<Sys::outputs, Sys::measurement_noises>,
    },
    typename Sys::scalar>;

} // namespace damp
