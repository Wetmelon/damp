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
#include "damp/concepts.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/sqrt_covariance.hpp"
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
};

/**
 * @brief What a filter design starts its runtime from beyond 0 and its steady-state P: the last
 *        parameter of design::ObserverResult, so that a runtime on members holds x̂₀ only where the
 *        design gave one
 */
enum class FilterStart : uint8_t {
    none = 0,             ///< 0 (or the point) and the steady-state P
    estimate = 1U << 0,   ///< An InitialEstimate gave x̂₀: the result holds it as x0
    covariance = 1U << 1, ///< An InitialCovariance gave P₀: the result holds it as P0 (a Kalman design's)
};

/** @brief FilterStart is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<FilterStart> = true;

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::FilterStart;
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
        F != NoiseField::Q || M::rows() == 0,
        "KalmanNoise's .Q is required: the covariance of the process noise, a density on a continuous plant (the design integrates it over Ts: do not "
        "multiply it by Ts), a covariance per step on a discrete one. "
        "No value stands for one left out (Q = 0 is a model with no error): give both, {.Q = ..., .R = ...}."
    );
    static_assert(
        F != NoiseField::R || M::rows() == 0,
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
        M::rows() == 0,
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
 *   (Van Loan, `discretize_process_noise`), so the same `Q` gives the same filter at any rate. Do not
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
 * To give both per sample, use the discrete form. `discretize(plant, kTs)` for the model and
 * `discretize_process_noise` for `Q` are the two steps the continuous form takes. The continuous form
 * also integrates a delay and a disturbance's walk into the period's noise, which those two steps alone
 * do not.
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
    Matrix<NW, NW, T> Q = detail::required_noise<Matrix<NW, NW, T>, detail::NoiseField::Q>(); ///< The covariance of the process noise w on the inputs of G, NW × NW, positive semidefinite (required). On a continuous plant it is a density in (units of w)²·s, which the design integrates over Ts: never multiply it by Ts (from a one-sided density N in units/√Hz, it is N²/2). On a discrete plant it is the covariance added per step.
    Matrix<NV, NV, T> R = detail::required_noise<Matrix<NV, NV, T>, detail::NoiseField::R>(); ///< The covariance of the measurement noise v at each sample, NV × NV, positive semidefinite (required unless it has no entries). The diagonal holds each reading's variance σ² in (units of y)², not a density and never divided by Ts. The entries off it are the cross-covariances between readings, usually 0. It is the same on a continuous and a discrete plant.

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
 * @brief Starts the recursive Kalman filter from the error covariance given.
 *
 * `KalmanFilter` (`Law<kRes, T>::Recursive`) starts from P₀, and its `reset()` returns to it, with
 * the estimate an InitialEstimate gives. Write it as `InitialCovariance{.P0 = diag(1.0, 0.1)}`: the
 * size comes from the matrix, one row per state of the filter's model, its delay and disturbance
 * states included, and a P₀ of another size does not compile. A P₀ that is not positive
 * semidefinite and finite is refused with `DesignStatus::invalid_parameter`. Left out, P₀ is the
 * design's steady-state P.
 *
 * Only the recursive filter reads it. The fixed-gain observer (`FixedGainObserver`, an observer's
 * `Law<kRes, T>`, and the filter of an LQG or an MPC) runs the steady-state gain and holds no
 * covariance, so P₀ costs it nothing. The recursive filter on members holds P₀'s factor for
 * `reset()`, NX × NX entries; on a `constexpr` design's `Law<kRes, T>::Recursive` it is a constant
 * of the type.
 *
 * @note Compare with the P0 of MATLAB®'s Kalman Filter block, its initial estimate error covariance.
 *
 * @tparam N The filter's states
 * @tparam T The scalar, which the design converts to the plant's
 */
template<size_t N = 1, typename T = double>
struct InitialCovariance {
    static constexpr size_t states = N;          ///< The filter's states
    using option_kind = kind::InitialCovariance; ///< Design option kind
    // Left out, P0 does not compile: detail::required_initial_covariance is its default member initializer.
    Matrix<N, N, T> P0 = detail::required_initial_covariance<Matrix<N, N, T>>(); ///< The covariance of the initial estimate's error, N × N, positive semidefinite (required), in the states' units squared
};

/** @brief InitialCovariance{.P0 = diag(1.0, 0.1)}: the size and the scalar from the matrix. */
template<size_t N, typename T>
InitialCovariance(Matrix<N, N, T>) -> InitialCovariance<N, T>;

} // namespace design

namespace detail {

/** @brief The noise inputs a Kalman design reads: @p N (one per state, or per reading) when the plant declares none (@p NW = 0). */
template<size_t N, size_t NW>
inline constexpr size_t noise_inputs = (NW == 0) ? N : NW;

/** @brief KalmanNoise sized to the plant: NX × NX process and NY × NY measurement noise when it declares no noise inputs. */
template<size_t NX, size_t NY, typename T, size_t NW, size_t NV>
using plant_noise = design::KalmanNoise<noise_inputs<NX, NW>, noise_inputs<NY, NV>, T>;

/**
 * @brief The plant as a Kalman design reads it: with no process-noise inputs (NW = 0), noise on
 *        every state (G = I); with no measurement-noise inputs (NV = 0), on every reading (H = I).
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr decltype(auto) noise_model(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    if constexpr (NW > 0 && NV > 0) {
        return (sys); // the plant itself
    } else {
        StateSpace<NX, NU, NY, T, noise_inputs<NX, NW>, noise_inputs<NY, NV>> out{.A = sys.A, .B = sys.B, .C = sys.C, .D = sys.D, .Ts = sys.Ts};
        if constexpr (NW > 0) {
            out.G = sys.G;
        }
        if constexpr (NV > 0) {
            out.H = sys.H;
        }
        return out;
    }
}

} // namespace detail

namespace design {

/** @brief The noise's sizes and model under the designs' own detail: a Kalman design reads the plant as KalmanFilter's constructors do. */
namespace detail {

using ::damp::detail::noise_inputs;
using ::damp::detail::noise_model;
using ::damp::detail::plant_noise;

} // namespace detail

/**
 * @brief Holds a filter's limits: the box its disturbance estimate d̂ is clamped into.
 *
 * `ObserverResult::limits` holds the box a design's DisturbanceLimits gave, and the runtimes,
 * FixedGainObserver and KalmanFilter, read it with `limits()` and move it with `set_limits(lim)`:
 * `auto l = obs.limits(); l.disturbance.upper(0) = 2.0F; obs.set_limits(l);`.
 *
 * @tparam ND The disturbance states (0: `disturbance` is empty)
 */
template<size_t ND, typename T = double>
struct ObserverLimits {
    Bounds<ND, T> disturbance{}; ///< Bounds on the disturbance estimate d̂, in d's units (from DisturbanceLimits; unbounded without one)

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr ObserverLimits<ND, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct ObserverResult
 * @brief A filter design: its discrete model, the innovation gain M, the predictor gain L = A·M, the
 *        error poles, and for a Kalman gain the noise and the steady-state covariance P.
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
 * The sizes are the filter model's. NX counts the plant's states, its delay states, and the disturbance
 * states. NU counts the inputs: u, then a MeasuredDisturbance's known inputs.
 *
 * A design about an operating point (a linearization as the plant, or an OperatingPoint option) holds it
 * as `operating_point`, on the filter's model before the disturbance: the plant's x, then the point's u
 * in each input delay state and its y in each late reading's. Its inputs are the point's u, then 0 for a
 * MeasuredDisturbance's. The type names the plant the point is of (@p OP, a detail::PointPlant: its
 * states, its inputs, and its input delay states per input). So the runtime's `operating_point()` returns
 * the plant's point, its `set_operating_point` takes one and places it on the model, and a point of
 * another size does not compile. The runtime takes absolute readings and inputs and reports an absolute
 * estimate (FixedGainObserver).
 *
 * @tparam ND   Disturbance states, last in the filter's state (0: none)
 * @tparam Spec The kind of the gain spec: `kind::KalmanNoise`, `kind::ObserverPoles`, or `kind::ObserverGain`
 * @tparam OP   The operating point the design runs about: `false` for none, else the plant it is of, a detail::PointPlant
 * @tparam S    What the runtime starts from beyond 0 and P: an InitialEstimate's x̂₀, an InitialCovariance's P₀ (detail::FilterStart)
 *
 * @see "Optimal State Estimation" (Simon, 2006), §5.3
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0, size_t ND = 0, typename Spec = kind::KalmanNoise, auto OP = false, detail::FilterStart S = detail::FilterStart::none>
struct [[nodiscard]] ObserverResult {
    static_assert(
        damp::is_same_v<Spec, kind::KalmanNoise> || damp::is_same_v<Spec, kind::ObserverPoles> || damp::is_same_v<Spec, kind::ObserverGain>,
        "A filter's gain spec is a KalmanNoise, ObserverPoles or an ObserverGain: Spec is its kind."
    );
    static_assert(detail::point_parameter<OP>(), "A filter design's last parameter is the operating point it runs about: false for none, or the detail::PointPlant it is of, which design::observer and design::kalman deduce.");
    static constexpr bool               kKalman = damp::is_same_v<Spec, kind::KalmanNoise>;                                                             ///< The steady-state Kalman gain: the noise and P are stored
    static constexpr bool               kPoint = detail::about_point<OP>;                                                                               ///< The design runs about an operating point
    static constexpr auto               kAbout = OP;                                                                                                    ///< The point parameter itself, for a runtime's store: false, or the plant
    static constexpr detail::PointPlant kPlant = detail::plant_about<OP>();                                                                             ///< The plant the point is of: its states, its inputs, and its input delay states per input (zeros without a point)
    using ProcessNoise = detail::maybe<kKalman, Matrix<NW, NW, T>, detail::KalmanSlot::filter_process_noise>;                                           ///< Q, or none
    using ReadingNoise = detail::maybe<kKalman, Matrix<NV, NV, T>, detail::KalmanSlot::filter_reading_noise>;                                           ///< R, or none
    using Covariance = detail::maybe<kKalman, Matrix<NX, NX, T>, detail::KalmanSlot::filter_covariance>;                                                ///< P, or none
    using Point = detail::maybe<kPoint, OperatingPoint<NX - ND, NU, NY, T>, detail::KalmanSlot::filter_point>;                                          ///< The operating point, or none
    static constexpr detail::FilterStart kStart = S;                                                                                                    ///< What the runtime starts from beyond 0 and P
    using Start = detail::maybe<has(S, detail::FilterStart::estimate), ColVec<NX, T>, detail::KalmanSlot::filter_start>;                                ///< x̂₀ less the point, or none
    using StartCovariance = detail::maybe<kKalman && has(S, detail::FilterStart::covariance), Matrix<NX, NX, T>, detail::KalmanSlot::filter_start_cov>; ///< P₀, or none

    /** @brief The design in another scalar: as<U>()'s type. */
    template<typename U>
    using as_t = ObserverResult<NX, NU, NY, U, NW, NV, ND, Spec, OP, S>;

    StateSpace<NX, NU, NY, T, NW, NV>     sys{};                               ///< The filter's model: the plant's states, its delay states, then the ND disturbance states
    [[no_unique_address]] ProcessNoise    Q{};                                 ///< Per-step process noise covariance on G inputs (Kalman designs; empty otherwise)
    [[no_unique_address]] ReadingNoise    R{};                                 ///< Per-sample measurement noise covariance on H inputs (Kalman designs; empty otherwise)
    Matrix<NX, NY, T>                     L{};                                 ///< Predictor gain A·M (MATLAB®'s L): x̂(k+1|k) = A·x̂(k|k−1) + B·u + L·(y − C·x̂(k|k−1) − D·u)
    Matrix<NX, NY, T>                     M{};                                 ///< Innovation gain, the current form's (MATLAB®'s Mx, dlqe's M): x̂(k|k) = x̂(k|k−1) + M·(y − C·x̂(k|k−1) − D·u). A Kalman gain is P·Cᵀ·(C·P·Cᵀ + H·R·Hᵀ)⁻¹
    [[no_unique_address]] Covariance      P{};                                 ///< Steady-state a priori error covariance P(k|k−1), the filter DARE's solution (MATLAB®'s P; Kalman designs; empty otherwise)
    damp::array<damp::complex<T>, NX>     e{};                                 ///< Discrete z-plane error poles eig((I − M·C)·A) = eig(A − L·C) (zero on failure)
    bool                                  success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus                          status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed
    [[no_unique_address]] Point           operating_point{};                   ///< The operating point on the filter's model before the disturbance: x_op, then u_op in each input delay state, and y_op in each late reading's (empty without a point)
    ObserverLimits<ND, T>                 limits{};                            ///< The box the runtime clamps d̂ into after each update (from DisturbanceLimits; unbounded without one)
    [[no_unique_address]] Start           x0{};                                ///< The estimate the runtime starts from and reset() returns to, an InitialEstimate's, less the operating point's x on the model before d: [x̂₀ − x_op; d̂₀] (empty without one: the runtime starts from 0, the point's x about one)
    [[no_unique_address]] StartCovariance P0{};                                ///< The covariance the recursive KalmanFilter starts from and reset() returns to, an InitialCovariance's (empty without one: it starts from P)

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

    /** @brief The same design in the scalar `U`: `res.as<float>()` for the embedded runtime. */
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
 * @brief The steady-state Kalman filter's design: ObserverResult of the Kalman kind, design::kalman's
 *        result (and design::observer's with a KalmanNoise)
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0, size_t ND = 0, auto OP = false, detail::FilterStart S = detail::FilterStart::none>
using KalmanResult = ObserverResult<NX, NU, NY, T, NW, NV, ND, kind::KalmanNoise, OP, S>;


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
    static_assert(kSized, "The point is the plant's, the design::OperatingPoint the design took: .x one entry per plant state and .u one per plant input (either left out: 0). The filter places it on its own model.");
    constexpr bool kRead = Given::outputs == NY;
    static_assert(kRead, "A filter reads the point's y, its readings' offset: give .y, one entry per output, as linearize's point holds it.");
    return kSized && kRead;
}

/**
 * @brief Where a KalmanFilter keeps its model and noise: in the object, any value at run time, and
 *        with @p Point the operating point it runs about, members
 *
 * @tparam Point The point parameter: `false` for a filter about none, else the PointPlant the
 *               point is of, as the design's type names it (design::ObserverResult)
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, auto Point = false>
struct HeldKalman {
    static constexpr bool       constant = false;             ///< The matrices are members
    static constexpr bool       boxed = true;                 ///< A box on d̂ is held, unbounded by default (set_limits)
    static constexpr bool       point = about_point<Point>;   ///< The filter runs about an operating point, held as members
    static constexpr auto       about = Point;                ///< The point parameter itself
    static constexpr PointPlant plant = plant_about<Point>(); ///< The plant the point is of (zeros without one)
    template<size_t NXE>
    using PointX = ColVec<NXE, T>;                                             ///< The point's x, on the model before d
    using PointU = ColVec<NU, T>;                                              ///< The point's u
    using PointY = ColVec<NY, T>;                                              ///< The point's y
    using Model = StateSpace<NX, NU, NY, T, NW, NV>;                           ///< A, B, C, D, G, H, and Ts
    using ProcessNoise = Matrix<NW, NW, T>;                                    ///< Q
    using ReadingNoise = Matrix<NV, NV, T>;                                    ///< R of the model's own reading
    using ProcessFactor = Matrix<NX, detail::noise_factor_columns<NX, NW>, T>; ///< Γ, Γ Γᵀ = G Q Gᵀ (detail::process_noise_factor)
    using ReadingFactor = detail::ReadingNoiseFactor<NY, T>;                   ///< H R Hᵀ factored, and whether it is a covariance
};

/** @brief The covariance a Kalman design's recursive filter starts from: its InitialCovariance's P₀, else its steady-state P. */
template<typename R>
[[nodiscard]] constexpr auto start_covariance_of(const R& result) {
    if constexpr (has(R::kStart, FilterStart::covariance)) {
        return result.P0;
    } else {
        return result.P;
    }
}

/** @brief The estimate a filter design's runtime starts from, as it stores it: its InitialEstimate's x̂₀ less the point, else 0. */
template<typename R>
[[nodiscard]] constexpr auto start_estimate_of(const R& result) {
    if constexpr (has(R::kStart, FilterStart::estimate)) {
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
    static constexpr bool constant = true;                                                                                 ///< The matrices are constants of the type
    static constexpr auto design = Res.template as<T>();                                                                   ///< The design, in the runtime's scalar
    static_assert(constant_design_checked<design>());                                                                      // a failed or continuous design does not compile
    static constexpr auto       kA = design.sys.A;                                                                         ///< A
    static constexpr auto       kB = design.sys.B;                                                                         ///< B
    static constexpr auto       kC = design.sys.C;                                                                         ///< C
    static constexpr auto       kD = design.sys.D;                                                                         ///< D
    static constexpr auto       kGamma = process_noise_factor(Res.sys.G, Res.Q).template as<T>();                          ///< Γ, Γ Γᵀ = G Q Gᵀ: the process noise on the state
    static constexpr auto       kReadingFactor = reading_noise_factor(quadratic_form(Res.sys.H, Res.R)).template as<T>();  ///< H R Hᵀ factored, the noise of the model's own reading
    static constexpr auto       model = design.sys;                                                                        ///< What model() reads
    static constexpr auto       process_noise = design.Q;                                                                  ///< What process_noise_covariance() reads
    static constexpr auto       reading_noise = design.R;                                                                  ///< What measurement_noise_covariance() reads
    static constexpr auto       initial_factor = covariance_factor_or_identity(start_covariance_of(Res)).template as<T>(); ///< The factor at construction and reset(): of the design's P₀, its steady-state P without an InitialCovariance
    static constexpr auto       initial_estimate = start_estimate_of(Res).template as<T>();                                ///< The estimate at construction and reset(), as stored: x̂₀ less the point, 0 without an InitialEstimate
    static constexpr bool       boxed = bounds_anything(design.limits.disturbance);                                        ///< The design's DisturbanceLimits bounds d̂: a constant box, and a clamp
    static constexpr bool       point = damp::remove_cvref_t<decltype(design)>::kPoint;                                    ///< The design runs about an operating point
    static constexpr auto       about = damp::remove_cvref_t<decltype(design)>::kAbout;                                    ///< The design's point parameter: false, or the plant the point is of
    static constexpr PointPlant plant = damp::remove_cvref_t<decltype(design)>::kPlant;                                    ///< The plant the point is of (zeros without one)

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
    /** @brief Q is process_noise: no member. */
    struct ProcessNoise {};
    /** @brief R is reading_noise: no member. */
    struct ReadingNoise {};
    /** @brief Γ is kGamma: no member. */
    struct ProcessFactor {};
    /** @brief The reading's factor is kReadingFactor: no member. */
    struct ReadingFactor {};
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
 * `KalmanFilter kf{sys, {.Q = Q, .R = R}, x0, P0}`.
 *
 * | Member | What it is |
 * | --- | --- |
 * | predict(u) | carries the estimate and its covariance over one period, with the input applied over it |
 * | update(y), update(y, gate) | corrects with the model's own reading, with its C, D, and R; with a gate, rejects one whose NIS passes it |
 * | update(y, C, R), update(y, C, D, R) | corrects with another reading, y = C·x + v or C·x + D·u + v, C dense or a PatternMatrix; an InnovationGate may follow R |
 * | step(y, u) | one tick: predicts with the input applied over the last period, updates with the model's own reading, and returns the estimate |
 * | state(), state_estimate(), disturbance_estimate() | the estimate of every state, of the model's states, and of the disturbance |
 * | covariance(), covariance_factor() | the error covariance P, and its triangular factor S, P = S·Sᵀ |
 * | innovation(), nis(), log_likelihood(), last_status() | the last reading's innovation, its NIS and log-likelihood, and whether it was taken, refused, or rejected |
 * | model(), process_noise_covariance(), measurement_noise_covariance(), set_process_noise(Q) | the discrete model, Q, and R; Q replaced at run time |
 * | set_state(x), reset(), reset(x0, P0) | the estimate overwritten; a return to the design's start, x̂₀ and P₀ (its InitialEstimate and InitialCovariance, else 0 and P∞); a restart from an estimate and its covariance |
 * | operating_point(), set_operating_point(op) | the plant's point the filter runs about, and the point moved with the estimate kept |
 * | limits(), set_limits(lim) | the box the disturbance estimate is clamped into after each update (design::ObserverLimits), from the design's DisturbanceLimits, moved at run time |
 * | valid() | whether the filter runs: its design succeeded, or its model and noise are usable |
 *
 * An update is refused, with the estimate and the covariance unchanged, for a reading that is not finite, an
 * R that is not positive semidefinite, or an innovation covariance C·P·Cᵀ + R that is singular.
 * `last_status()` says whether the last reading was taken.
 *
 * `nis()` reads the normalized innovation squared of the last reading, νᵀ S⁻¹ ν with S = C·P·Cᵀ + R, and
 * `log_likelihood()` its Gaussian log-likelihood. Every update takes an InnovationGate after its R,
 * `kf.update(y, C, R, {.max_nis = 11.34F})`, and rejects a reading whose NIS passes it (`rejected`, nothing
 * changed). `set_process_noise(Q)` replaces Q at run time, except on `Law<kRes, T>::Recursive`. A design's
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
 * @tparam NX    States of the filter: the model's, then the ND disturbance states.
 * @tparam NU    Inputs of the model.
 * @tparam NY    Outputs of the model.
 * @tparam T     Scalar type (default: float).
 * @tparam NW    Process-noise inputs of the model, the columns of G (default: one per state).
 * @tparam NV    Measurement-noise inputs of the model, the columns of H (default: one per output).
 * @tparam ND    Disturbance states among the NX, last (default: 0).
 * @tparam Store Where the model and the noise are stored: members by default. `Law<kRes, T>::Recursive` names the type that holds them as constants.
 *
 * @see "Optimal State Estimation" (Simon, 2006), §5.1
 * @see "Discrete square root filtering: a survey of current techniques" (Kaminski, Bryson &
 *      Schmidt, 1971), IEEE TAC 16(6)
 * @see "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal 11(9)
 */
template<size_t NX, size_t NU, size_t NY, typename T = float, size_t NW = NX, size_t NV = NY, size_t ND = 0, typename Store = detail::HeldKalman<NX, NU, NY, T, NW, NV>>
struct KalmanFilter {
    static_assert(ND <= NX, "The disturbance states are among the filter's.");
    static constexpr size_t NXE = NX - ND; ///< The model's states before the disturbance

    /** @brief Constructs a filter with no design, which is not `valid()` until it is assigned one; `Law<kRes, T>::Recursive` is valid. */
    constexpr KalmanFilter() = default;

    /**
     * @brief Constructs the filter from its design, in any scalar, at the design's start: its x̂₀ and P₀.
     *
     * The estimate starts from the design's InitialEstimate, else 0, or the point on a design about one. The
     * covariance starts from its InitialCovariance, else the design's steady-state P. reset() returns to both,
     * which the filter holds as members: x̂₀ and P₀'s factor, NX + NX × NX entries. The design's Q and R are the noise.
     * A design with a disturbance model gives a filter of its ND disturbance states, or, on a filter declared with
     * ND = 0, states like any other. A failed design does not compile when constant-evaluated, and the error names
     * its status. At run time `valid()` is false and the filter changes nothing.
     *
     * @param result The design, from `design::kalman` or `design::observer` with a KalmanNoise.
     */
    template<typename U, size_t NDR, auto OP, detail::FilterStart S>
        requires(!Store::constant && (ND == 0 || NDR == ND))
    constexpr KalmanFilter(const design::KalmanResult<NX, NU, NY, U, NW, NV, NDR, OP, S>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : sys(model_of(result)),
          x(detail::start_estimate_of(result).template as<T>()),
          Q_(result.Q.template as<T>()),
          R_(result.R.template as<T>()),
          Gamma_(detail::process_noise_factor(result.sys.G, result.Q).template as<T>()),
          Lr_(detail::reading_noise_factor(quadratic_form(result.sys.H, result.R)).template as<T>()),
          model_valid_(usable(result.success, result.status, result.sys, result.Q, result.R)) {
        static_assert(detail::same_about<OP, Store::about>(), "This filter runs about a point exactly when its design took one, of the same plant: let it deduce, KalmanFilter kf{res}, or name Law<kRes, T>::Recursive.");
        if constexpr (Store::point) {
            point_ = HeldPoint(result.operating_point.template as<T>());
            u_prev_ = start_input(); // the input held before any predict: the point's
        }
        if constexpr (kBoxHeld && NDR == ND) {
            const auto box = result.limits.disturbance.template as<T>();
            if (box.valid()) {
                box_ = box; // a design's box is one; a result filled by hand keeps the unbounded one
            }
        }
        start_covariance(result.success ? detail::start_covariance_of(result) : Matrix<NX, NX, U>::identity());
        hold_start();
        start_.absolute = has(S, detail::FilterStart::estimate);
    }

    /**
     * @brief Constructs the filter from a discrete model and its noise, `KalmanFilter kf{sys, {.Q = Q, .R = R}}`.
     *
     * The model's own reading, which `update(y)` takes, has the covariance H·R·Hᵀ. A continuous model, or a noise
     * or a covariance that is not positive semidefinite and finite, does not compile when constant-evaluated. At
     * run time `valid()` is false and the filter changes nothing.
     *
     * @param model The discrete model (Ts > 0).
     * @param noise The noise: Q the covariance added per step on the inputs of G, R the covariance of each reading on the inputs of H.
     * @param x0    Initial estimate, which reset() returns to (default: 0).
     * @param P0    Initial covariance, positive semidefinite, which reset() returns to (default: the identity).
     */
    constexpr KalmanFilter(
        const StateSpace<NX, NU, NY, T, NW, NV>& model,
        const design::KalmanNoise<NW, NV, T>&    noise,
        const ColVec<NX, T>&                     x0 = ColVec<NX, T>{},
        const Matrix<NX, NX, T>&                 P0 = Matrix<NX, NX, T>::identity()
    )
        requires(!Store::constant)
        : sys(model),
          x(x0),
          Q_(noise.Q),
          R_(noise.R),
          Gamma_(detail::process_noise_factor(model.G, noise.Q)),
          Lr_(detail::reading_noise_factor(quadratic_form(model.H, noise.R))),
          model_valid_(usable(true, design::DesignStatus::ok, model, noise.Q, noise.R)) {
        start_covariance(P0);
        hold_start();
    }

    /**
     * @brief Constructs the filter from a discrete model that names no noise inputs.
     *
     * A model with no G has noise on every state (G = I, Q is NX × NX), and one with no H on every reading (H = I,
     * R is NY × NY), as `design::kalman` reads it. The arguments are otherwise those of the form above.
     *
     * @param model The discrete model (Ts > 0).
     * @param noise The noise: Q the covariance added per step, R the covariance of each reading.
     * @param x0    Initial estimate (default: 0).
     * @param P0    Initial covariance, positive semidefinite (default: the identity).
     */
    template<size_t NWP, size_t NVP>
        requires(!Store::constant && (NWP != NW || NVP != NV) && detail::noise_inputs<NX, NWP> == NW && detail::noise_inputs<NY, NVP> == NV)
    constexpr KalmanFilter(
        const StateSpace<NX, NU, NY, T, NWP, NVP>& model,
        const design::KalmanNoise<NW, NV, T>&      noise,
        const ColVec<NX, T>&                       x0 = ColVec<NX, T>{},
        const Matrix<NX, NX, T>&                   P0 = Matrix<NX, NX, T>::identity()
    )
        : KalmanFilter(detail::noise_model(model), noise, x0, P0) {}

    /** @brief Constructs the same filter in another scalar, with its estimate and covariance. */
    template<typename U>
        requires(!Store::constant)
    constexpr KalmanFilter(const KalmanFilter<NX, NU, NY, U, NW, NV, ND, detail::HeldKalman<NX, NU, NY, U, NW, NV, Store::about>>& other) // NOLINT(google-explicit-constructor): a scalar conversion
        : sys(other.sys.template as<T>()),
          x(other.x.template as<T>()),
          u_prev_(other.u_prev_.template as<T>()),
          innov_(other.innov_.template as<T>()),
          S_(other.S_.template as<T>()),
          Q_(other.Q_.template as<T>()),
          R_(other.R_.template as<T>()),
          Gamma_(other.Gamma_.template as<T>()),
          Lr_(other.Lr_.template as<T>()),
          fit_{static_cast<T>(other.fit_.nis), static_cast<T>(other.fit_.inv_spread), static_cast<T>(other.fit_.entries)},
          model_valid_(other.model_valid_),
          covariance_valid_(other.covariance_valid_),
          start_{other.start_.x0.template as<T>(), other.start_.S0.template as<T>(), other.start_.valid, other.start_.absolute} {
        if constexpr (Store::point) {
            point_ = HeldPoint(other.point_.on_model().template as<T>());
        }
        if constexpr (kBoxHeld) {
            box_ = other.box_.template as<T>();
        }
    }

    /**
     * @brief Propagates the estimate and the covariance over one period with the input `u`.
     *
     * `u` is the input the plant receives over the period. The updates' feedthrough D·u takes it until the next
     * predict. A filter that is not valid() changes nothing.
     *
     * The input is not tested: one that is not finite makes the estimate not finite, and every reading after it is
     * refused until a `reset(x0, P0)`. Check it first, with damp::isfinite, where it can be.
     */
    constexpr void predict(const ColVec<NU, T>& u) {
        if (!valid()) {
            return;
        }
        u_prev_ = u;
        x = (sys.A * x) + (sys.B * deviation(u));
        if constexpr (Store::constant) {
            detail::sqrt_time_update<kNoiseShape>(S_, sys.A, Store::kGamma);
        } else {
            detail::sqrt_time_update<kNoiseShape>(S_, sys.A, Gamma_);
        }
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
    constexpr void update(const ColVec<NY, T>& y, const InnovationGate<T>& gate) { correct_own(y, gate); }

    /**
     * @brief Corrects the estimate with a reading of any size, y = C·x + v, such as a second sensor's.
     *
     * Use it too for a reading whose noise or geometry changes, or for a part of the model's outputs. A
     * refused reading changes nothing, and `last_status()` says so.
     *
     * @param y The reading, NY2 entries.
     * @param C Output matrix of the reading on the filter's states (NY2 × NX).
     * @param R Covariance of the reading's noise, positive semidefinite. A row with no variance is a perfect measurement.
     */
    template<size_t NY2>
    constexpr void update(const ColVec<NY2, T>& y, const Matrix<NY2, NX, T>& C, const damp::type_identity_t<Matrix<NY2, NY2, T>>& R) {
        correct_reading(y, C, R, detail::NoGate{});
    }

    /**
     * @brief Corrects the estimate with a reading of any size that has a feedthrough, y = C·x + D·u + v.
     *
     * u is the input of the last `predict`. A refused reading changes nothing, and `last_status()` says so.
     *
     * @param y The reading, NY2 entries.
     * @param C Output matrix of the reading on the filter's states (NY2 × NX).
     * @param D Feedthrough of the input (NY2 × NU).
     * @param R Covariance of the reading's noise, positive semidefinite. A row with no variance is a perfect measurement.
     */
    template<size_t NY2>
    constexpr void update(
        const ColVec<NY2, T>&                             y,
        const Matrix<NY2, NX, T>&                         C,
        const Matrix<NY2, NU, T>&                         D,
        const damp::type_identity_t<Matrix<NY2, NY2, T>>& R
    ) {
        correct_reading(y, C, D, R, detail::NoGate{});
    }

    /**
     * @brief Corrects the estimate with a reading y = C·x + v whose C has zeros and ones known at compile time.
     *
     * It is the form with a dense C, with no term for a zero and no multiply for a one.
     *
     * @param y The reading, one entry per row of C.
     * @param C Output matrix of the reading on the filter's states, on its sparsity pattern.
     * @param R Covariance of the reading's noise, positive semidefinite. A row with no variance is a perfect measurement.
     */
    template<const auto& Pattern, size_t NY2>
    constexpr void update(const ColVec<NY2, T>& y, const PatternMatrix<Pattern, T>& C, const damp::type_identity_t<Matrix<NY2, NY2, T>>& R) {
        correct_reading(y, C, R, detail::NoGate{});
    }

    /** @brief Corrects the estimate with a reading y = C·x + D·u + v whose C has zeros and ones known at compile time. */
    template<const auto& Pattern, size_t NY2>
    constexpr void update(
        const ColVec<NY2, T>&                             y,
        const PatternMatrix<Pattern, T>&                  C,
        const Matrix<NY2, NU, T>&                         D,
        const damp::type_identity_t<Matrix<NY2, NY2, T>>& R
    ) {
        correct_reading(y, C, D, R, detail::NoGate{});
    }

    /**
     * @brief Corrects the estimate with a reading y = C·x + v unless its NIS passes the gate's threshold.
     *
     * A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS
     * that failed. C is dense or on a PatternMatrix, as in the update without a gate.
     *
     * @param y    The reading, NY2 entries.
     * @param C    Output matrix of the reading on the filter's states (NY2 × NX), dense or on its pattern.
     * @param R    Covariance of the reading's noise, positive semidefinite.
     * @param gate The largest NIS taken, a χ² quantile for NY2 degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings of 3 entries.
     */
    template<size_t NY2, typename CMatrix>
        requires(damp::is_same_v<CMatrix, Matrix<NY2, NX, T>> || detail::pattern_matrix_of<CMatrix, NY2, NX, T>)
    constexpr void update(const ColVec<NY2, T>& y, const CMatrix& C, const damp::type_identity_t<Matrix<NY2, NY2, T>>& R, const InnovationGate<T>& gate) {
        correct_reading(y, C, R, gate);
    }

    /** @brief Corrects the estimate with a reading y = C·x + D·u + v unless its NIS passes the gate's threshold, C dense or on its pattern. */
    template<size_t NY2, typename CMatrix>
        requires(damp::is_same_v<CMatrix, Matrix<NY2, NX, T>> || detail::pattern_matrix_of<CMatrix, NY2, NX, T>)
    constexpr void update(
        const ColVec<NY2, T>&                             y,
        const CMatrix&                                    C,
        const Matrix<NY2, NU, T>&                         D,
        const damp::type_identity_t<Matrix<NY2, NY2, T>>& R,
        const InnovationGate<T>&                          gate
    ) {
        correct_reading(y, C, D, R, gate);
    }

    using Estimate = damp::conditional_t<Store::point, ColVec<NX, T>, const ColVec<NX, T>&>; ///< What step() and state() return: the estimate the filter holds, by const reference, or about an operating point its absolute value, formed on the call

    /**
     * @brief Runs one tick: predicts with the last input, then corrects with the model's own reading.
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
     * @brief Returns the estimate of the filter's states, the ND disturbance states last.
     *
     * It is absolute about an operating point, and is then formed on the call and returned by value. Otherwise it
     * is returned by reference.
     */
    [[nodiscard]] constexpr Estimate state() const { return absolute(x); }

    /** @brief Returns the estimate of the model's states, without the ND disturbance states, absolute about an operating point. */
    constexpr ColVec<NXE, T> state_estimate() const {
        if constexpr (Store::point) {
            return detail::plus_column(detail::leading<NXE>(x), point_.x);
        } else {
            return detail::leading<NXE>(x);
        }
    }

    static constexpr size_t NXP = Store::plant.states; ///< The plant's states, of the plant the operating point is of (0 without a point)
    static constexpr size_t NUP = Store::plant.inputs; ///< The plant's inputs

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
            const design::OperatingPoint<NXE, NU, NY, T> p = detail::filter_point<NXE, NU>(op.template as<T>(), Store::plant);
            if (!detail::point_finite(p)) {
                return false;
            }
            for (size_t i = 0; i < NXE; ++i) {
                x(i) += point_.x(i) - p.x(i); // the absolute estimate stays
            }
            if (start_.absolute) {
                for (size_t i = 0; i < NXE; ++i) {
                    start_.x0(i) += point_.x(i) - p.x(i); // and so does an InitialEstimate's x̂₀, which reset() returns to
                }
            }
            point_ = HeldPoint(p);
            return true;
        }
    }

    /** @brief Returns the estimate of the disturbance, the last ND states, with no entries when ND = 0. */
    constexpr ColVec<ND, T> disturbance_estimate() const {
        ColVec<ND, T> d{};
        for (size_t i = 0; i < ND; ++i) {
            d[i] = x[NXE + i];
        }
        return d;
    }

    /** @brief Returns the box the disturbance estimate is clamped into after each update: the design's DisturbanceLimits, or the last set_limits. */
    [[nodiscard]] constexpr design::ObserverLimits<ND, T> limits() const { return {held_box()}; }

    /**
     * @brief Moves the box the disturbance estimate is clamped into after each update.
     *
     * The estimate is clamped at the next update taken. On `Law<kRes, T>::Recursive` the box is a constant of
     * the type, and this does not compile.
     *
     * @param lim The new limits: read `limits()`, change an end, and pass it back.
     * @return True when they are in force. False, with nothing changed, for an end that is NaN or ±Inf or a lower
     *         end above its upper one, or for a box on a filter without disturbance states.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::ObserverLimits<ND, T>& lim)
        requires(!Store::constant)
    {
        if (!lim.disturbance.valid() || (!kBoxHeld && detail::bounds_anything(lim.disturbance))) {
            return false;
        }
        if constexpr (kBoxHeld) {
            box_ = Bounds<ND, T>(lim.disturbance);
        }
        return true;
    }

    /** @brief Returns whether the last update took its reading (`ok`), refused it (`refused`), or its gate rejected it (`rejected`), with the estimate and the covariance unchanged. */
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
     * @brief Returns the innovation y − C·x̂ − D·u of the last `update(y)` that was taken.
     *
     * It is 0 before the first. A refused reading leaves it as it was, and so does a reading with a C of its own.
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

    /** @brief Returns the filter's discrete model. */
    [[nodiscard]] constexpr const StateSpace<NX, NU, NY, T, NW, NV>& model() const {
        if constexpr (Store::constant) {
            return Store::model;
        } else {
            return sys;
        }
    }

    /** @brief Returns the covariance Q of the process noise per step, on the inputs of G. */
    [[nodiscard]] constexpr const Matrix<NW, NW, T>& process_noise_covariance() const {
        if constexpr (Store::constant) {
            return Store::process_noise;
        } else {
            return Q_;
        }
    }

    /** @brief Returns the covariance R of the model's own reading, on the inputs of H. */
    [[nodiscard]] constexpr const Matrix<NV, NV, T>& measurement_noise_covariance() const {
        if constexpr (Store::constant) {
            return Store::reading_noise;
        } else {
            return R_;
        }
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
        if (!detail::process_noise_factor(sys.G, Q, Gamma_)) {
            return false;
        }
        Q_ = Q;
        return true;
    }

    /**
     * @brief Overwrites the estimate, as `state()` reports it, with the covariance and the last input kept.
     *
     * Use it between updates to clamp the estimate to a physical bound or to wrap an angle.
     */
    constexpr void set_state(const ColVec<NX, T>& x_new) { x = stored(x_new); }

    /**
     * @brief Returns the filter to its start: the estimate to x̂₀ and the covariance to P₀, with the noise kept.
     *
     * x̂₀ is the design's InitialEstimate, else 0, or the operating point; P₀ its InitialCovariance, else its
     * steady-state P. A filter built from a model returns to the x0 and P0 it was built with. The last input
     * (0, or the point's u), the innovation, the last status, and the last reading's NIS are forgotten.
     */
    constexpr void reset() {
        if constexpr (Store::constant) {
            x = Store::initial_estimate;
            S_ = Store::initial_factor;
            covariance_valid_ = true; // the design's P₀, which it checked: valid again after a reset(x0, P0) with a bad one
        } else {
            x = start_.x0;
            S_ = start_.S0;
            covariance_valid_ = start_.valid;
        }
        u_prev_ = start_input();
        innov_ = ColVec<NY, T>{};
        last_status_ = UpdateStatus::ok;
        fit_ = detail::InnovationFit<T>{};
    }

    /**
     * @brief Restarts the filter from an estimate and its covariance, with the noise and the start kept.
     *
     * The last input, the innovation, and the last status are forgotten. A later reset() returns to the
     * design's start, not to these. A covariance that is not positive
     * semidefinite and finite does not compile when constant-evaluated. At run time the covariance becomes
     * the identity, and `valid()` is false until a reset with a good one.
     *
     * @param x0 The estimate, as `state()` reports it.
     * @param P0 Its covariance, positive semidefinite; it may be singular.
     */
    constexpr void reset(const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0) {
        x = stored(x0);
        start_covariance(P0);
        u_prev_ = start_input();
        innov_ = ColVec<NY, T>{};
        last_status_ = UpdateStatus::ok;
        fit_ = detail::InnovationFit<T>{};
    }

private:
    template<size_t, size_t, size_t, typename, size_t, size_t, size_t, typename>
    friend struct KalmanFilter;

    friend struct detail::Access; // a law reads the stored deviation

    /**
     * @brief Returns the estimate as the filter stores it, a deviation from the operating point about one.
     *
     * It is for a law that runs on the deviation. Read `state()` or `state_estimate()` instead, which are
     * absolute.
     */
    [[nodiscard]] constexpr const ColVec<NX, T>& at_command() const { return x; }


    static constexpr detail::FactorShape kNoiseShape = detail::noise_factor_is_triangular<NX, NW> ? detail::FactorShape::lower : detail::FactorShape::dense; ///< Γ lower triangular (NW ≥ NX), or the dense G Q½
    static constexpr bool                kBoxed = (ND > 0) && Store::boxed;                                                                                  ///< d̂ is clamped into a box after each update taken
    static constexpr bool                kBoxHeld = kBoxed && !Store::constant;                                                                              ///< The box is a member, which set_limits moves

    using Box = detail::maybe<kBoxHeld, Bounds<ND, T>, detail::KalmanSlot::kalman_box>; ///< The box on d̂, where held as a member

    /** @brief The start reset() returns to, on members: x̂₀ as stored, P₀'s factor, and whether P₀ factored. */
    struct HeldStart {
        ColVec<NX, T>     x0{};            ///< x̂₀, as stored
        Matrix<NX, NX, T> S0{};            ///< P₀'s factor (the identity where P₀ did not factor)
        bool              valid{true};     ///< P₀ factored
        bool              absolute{false}; ///< x̂₀ is an InitialEstimate's, which set_operating_point leaves where it is (else the point's, which moves with it)
    };
    struct NoStart {};
    using Start = damp::conditional_t<Store::constant, NoStart, HeldStart>; ///< The start: members, or none on constants

    /** @brief The box on d̂ in force: the member, a `constexpr` design's constant, or unbounded where none is held. */
    [[nodiscard]] constexpr Bounds<ND, T> held_box() const {
        if constexpr (kBoxHeld) {
            return box_;
        } else if constexpr (kBoxed) {
            return Store::design.limits.disturbance;
        } else {
            return Bounds<ND, T>{};
        }
    }

    /** @brief Clamps the disturbance estimate into its box, where one is held. */
    constexpr void hold_disturbance() {
        if constexpr (kBoxed) {
            const ColVec<ND, T> d = held_box().saturate(disturbance_estimate());
            for (size_t i = 0; i < ND; ++i) {
                x[NXE + i] = d[i];
            }
        }
    }

    using HeldPoint = detail::HeldFilterPoint<Store, NXE, NU, NY, T>;                       ///< The operating point as the store holds it: members, or constants of the type whose zeros are no code
    using Point = detail::maybe<Store::point, HeldPoint, detail::KalmanSlot::kalman_point>; ///< The operating point, where the design took one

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
    template<size_t NY2, typename CMatrix>
    constexpr ColVec<NY2, T> reading_of(const ColVec<NY2, T>& y, const CMatrix& C, const Matrix<NY2, NU, T>& D) const {
        if constexpr (Store::point) {
            return detail::formed(ColVec<NY2, T>(y - ((C * absolute(ColVec<NX, T>{})) + (D * start_input()))));
        } else {
            static_cast<void>(C);
            static_cast<void>(D);
            return y;
        }
    }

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

    /** @brief The input held before any predict: the operating point's u about one, so its deviation is 0. */
    constexpr ColVec<NU, T> start_input() const {
        if constexpr (Store::point) {
            return detail::plus_column(ColVec<NU, T>{}, point_.u);
        } else {
            return ColVec<NU, T>{};
        }
    }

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
        return result.sys.template as<T>();
    }

    /** @brief The estimate at construction, as stored: the design's x̂₀ on constants, else 0 until a constructor sets it. */
    static constexpr ColVec<NX, T> initial_estimate() {
        if constexpr (Store::constant) {
            return Store::initial_estimate;
        } else {
            return {};
        }
    }

    /** @brief The start a constructor just set, x̂₀ and P₀'s factor, held for reset() on members (constants of the type on a constant store). */
    constexpr void hold_start() {
        if constexpr (!Store::constant) {
            start_ = HeldStart{x, S_, covariance_valid_};
        }
    }

    /** @brief The factor at construction: of the design's P₀ on constants, else zeros until a constructor sets it. */
    static constexpr Matrix<NX, NX, T> initial_factor() {
        if constexpr (Store::constant) {
            return Store::initial_factor;
        } else {
            return {};
        }
    }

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
        Matrix<NX, NX, U> S{};
        covariance_valid_ = detail::symmetric_finite(P) && detail::semidefinite_factor(P, S);
        if (!covariance_valid_) {
            S = detail::covariance_factor_or_identity(P); // the identity at run time; a refusal when constant-evaluated
        }
        S_ = S.template as<T>();
    }

    /** @brief The update with the model's own reading, behind @p gate (detail::NoGate or an InnovationGate). */
    template<typename Gate>
    constexpr void correct_own(const ColVec<NY, T>& y, const Gate& gate) {
        if (!valid()) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        const auto innovation = [this, y](const ColVec<NX, T>& xhat) { return ColVec<NY, T>(reading(y) - ((sys.C * xhat) + (sys.D * deviation(u_prev_)))); };
        if constexpr (Store::constant) {
            last_status_ = on_estimate<Reading::own>(innovation, sys.C, Store::kReadingFactor, gate);
        } else {
            last_status_ = on_estimate<Reading::own>(innovation, sys.C, Lr_, gate);
        }
    }

    /** @brief The update with a reading y = C·x + v, C dense or on its pattern, behind @p gate. */
    template<size_t NY2, typename CMatrix, typename Gate>
    constexpr void correct_reading(const ColVec<NY2, T>& y, const CMatrix& C, const Matrix<NY2, NY2, T>& R, const Gate& gate) {
        correct([&C, dy = reading_of(y, C)](const ColVec<NX, T>& xhat) { return ColVec<NY2, T>(dy - (C * xhat)); }, C, R, gate);
    }

    /** @brief The update with a reading y = C·x + D·u + v, C dense or on its pattern, behind @p gate. */
    template<size_t NY2, typename CMatrix, typename Gate>
    constexpr void correct_reading(const ColVec<NY2, T>& y, const CMatrix& C, const Matrix<NY2, NU, T>& D, const Matrix<NY2, NY2, T>& R, const Gate& gate) {
        correct([this, &C, &D, dy = reading_of(y, C, D)](const ColVec<NX, T>& xhat) { return ColVec<NY2, T>(dy - ((C * xhat) + (D * deviation(u_prev_)))); }, C, R, gate);
    }

    /** @brief The update with the innovation @p innovation(x̂), output matrix C (dense or on its pattern) and reading covariance R, factored here, behind @p gate. */
    template<typename Innovation, typename CMatrix, size_t NYS, typename Gate>
    constexpr void correct(Innovation innovation, const CMatrix& C, const Matrix<NYS, NYS, T>& R, const Gate& gate) {
        if (!valid()) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        last_status_ = on_estimate<Reading::other>(innovation, C, detail::reading_noise_factor(R), gate); // an R that is not a covariance: fail closed
    }

    /** @brief Which reading an update takes: the model's own, whose innovation innovation() reads, or another with its C and R. */
    enum class Reading : uint8_t {
        other, ///< A reading with its own C and R: its innovation is not kept
        own,   ///< The model's own reading: its innovation is kept for innovation() when taken
    };

    /**
     * @brief Carlson's update (detail::sqrt_measurement_update) with the innovation
     *        @p innovation(x̂), C dense or on its pattern and the reading's noise factor, on one
     *        stored x̂ (detail::correct_estimate): every update of the filter runs through here
     *
     * @tparam Which The reading: the model's own keeps its innovation for innovation() when taken
     */
    template<Reading Which, typename Innovation, typename CMatrix, size_t NYS, typename Gate>
    constexpr UpdateStatus on_estimate(Innovation innovation, const CMatrix& C, const detail::ReadingNoiseFactor<NYS, T>& noise, const Gate& gate) {
        const UpdateStatus taken = detail::correct_estimate(x, [this, innovation, &C, &noise, &gate](ColVec<NX, T>& xhat) {
            const ColVec<NYS, T> nu = innovation(xhat);
            const UpdateStatus   status = detail::sqrt_measurement_update(S_, xhat, nu, C, noise, fit_, gate);
            if constexpr (Which == Reading::own) {
                if (status == UpdateStatus::ok) {
                    innov_ = nu; // a refused or rejected reading leaves the last one
                }
            }
            return status;
        });
        if (taken == UpdateStatus::ok) {
            hold_disturbance(); // a refused or rejected reading changes nothing
        }
        return taken;
    }

    [[no_unique_address]] Store::Model         sys{};                          ///< The filter's model
    ColVec<NX, T>                              x{initial_estimate()};          ///< Estimate as stored: a deviation from the operating point about one
    ColVec<NU, T>                              u_prev_{initial_input()};       ///< The input the plant holds, for the feedthrough
    ColVec<NY, T>                              innov_{};                       ///< The innovation of the last update(y) taken, the model's own reading
    Matrix<NX, NX, T>                          S_{initial_factor()};           ///< Lower-triangular factor of the error covariance, P = S Sᵀ
    [[no_unique_address]] Store::ProcessNoise  Q_{};                           ///< Process noise covariance
    [[no_unique_address]] Store::ReadingNoise  R_{};                           ///< Measurement noise covariance of the model's own reading
    [[no_unique_address]] Store::ProcessFactor Gamma_{};                       ///< Γ, Γ Γᵀ = G Q Gᵀ, factored once
    [[no_unique_address]] Store::ReadingFactor Lr_{};                          ///< H R Hᵀ factored once; not valid when it is not a covariance, and update(y) then refuses
    detail::InnovationFit<T>                   fit_{};                         ///< The NIS and the spread of the last reading taken or rejected
    UpdateStatus                               last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    bool                                       model_valid_{Store::constant};  ///< Built from a successful design, or a discrete model whose noise factors; a constant store does not compile otherwise
    bool                                       covariance_valid_{true};        ///< P₀, at construction or the last reset(x0, P0), factored
    [[no_unique_address]] Point                point_{};                       ///< The operating point the deviations are about (a design that took one)
    [[no_unique_address]] Box                  box_{};                         ///< The box on d̂ (a dense filter with disturbance states; unbounded until a design or set_limits gives one)
    [[no_unique_address]] Start                start_{};                       ///< x̂₀ and P₀'s factor, which reset() returns to (members; constants of the type on a constant store)
};

/** @brief Deduce the filter from its design, keeping the result's scalar and its operating point: KalmanFilter kf{res.as<float>()}. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND, auto OP, detail::FilterStart S>
KalmanFilter(const design::KalmanResult<NX, NU, NY, T, NW, NV, ND, OP, S>&) -> KalmanFilter<NX, NU, NY, T, NW, NV, ND, detail::HeldKalman<NX, NU, NY, T, NW, NV, OP>>;

/**
 * @brief Deduce the filter from its model, the noise in braces: KalmanFilter kf{sys, {.Q = Q, .R = R}}.
 *        The noise is sized as the designs size it: a plant that names no G (or H) has noise on every state (reading).
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
KalmanFilter(const StateSpace<NX, NU, NY, T, NW, NV>&, const damp::type_identity_t<detail::plant_noise<NX, NY, T, NW, NV>>&)
    -> KalmanFilter<NX, NU, NY, T, detail::noise_inputs<NX, NW>, detail::noise_inputs<NY, NV>>;

/** @brief Deduce the filter from its model, with the initial estimate: KalmanFilter kf{sys, {.Q = Q, .R = R}, x0}. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
KalmanFilter(const StateSpace<NX, NU, NY, T, NW, NV>&, const damp::type_identity_t<detail::plant_noise<NX, NY, T, NW, NV>>&, const damp::type_identity_t<ColVec<NX, T>>&)
    -> KalmanFilter<NX, NU, NY, T, detail::noise_inputs<NX, NW>, detail::noise_inputs<NY, NV>>;

/** @brief Deduce the filter from its model, with the initial estimate and covariance: KalmanFilter kf{sys, {.Q = Q, .R = R}, x0, P0}. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
KalmanFilter(
    const StateSpace<NX, NU, NY, T, NW, NV>&,
    const damp::type_identity_t<detail::plant_noise<NX, NY, T, NW, NV>>&,
    const damp::type_identity_t<ColVec<NX, T>>&,
    const damp::type_identity_t<Matrix<NX, NX, T>>&
) -> KalmanFilter<NX, NU, NY, T, detail::noise_inputs<NX, NW>, detail::noise_inputs<NY, NV>>;

} // namespace damp
