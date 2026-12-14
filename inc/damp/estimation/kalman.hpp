// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file kalman.hpp
 * @brief Steady-state Kalman filter design (design::kalman), the filter designs' result
 *        (ObserverResult) and the recursive KalmanFilter
 *
 * design::kalman, design::observer's front end for a noise spec, solves the filter DARE for the
 * steady-state covariance P∞ and gains: the innovation gain M (MATLAB®'s Mx) and the predictor
 * gain L = A M (MATLAB®'s L). For a fixed (steady-state) gain, run the design on
 * FixedGainObserver (fixed_gain_observer.hpp), the fixed-gain observer the LQ and MPC laws hold:
 * `FixedGainObserver obs{design::kalman(sys, noise)}`. KalmanFilter propagates its covariance each
 * tick, for a reading whose R or C changes at run time, or one that arrives at no fixed rate.
 * A gain placed at error poles or given is design::observer's (observer.hpp), on the same model
 * and in the same result template, ObserverResult.
 *
 * @code
 * using namespace damp;
 * // discrete plant: Q a per-step covariance, R each reading's variance
 * static constexpr auto kRes = design::kalman(sys, design::KalmanNoise{.Q = Qd, .R = sigma2});
 * // continuous plant: Q a density (Van Loan'd), R the same per-reading variance
 * static constexpr auto kResC = design::kalman(sys_c, kTs, design::KalmanNoise{.Q = Qc, .R = sigma2});
 * // a filter on [x; d]: the disturbance model carries d's random walk, the noise is unchanged
 * static constexpr auto kResD = design::kalman(sys, design::KalmanNoise{.Q = Qd, .R = sigma2}, design::InputDisturbance{.walk = Qdd});
 * static constinit FixedGainObserver obs{kRes};     // the fixed gain M (fixed_gain_observer.hpp); a failed design does not compile
 * static constinit KalmanFilter filt{kRes};  // the recursive filter, P∞ its initial P
 * // each tick: auto xhat = obs.step(y, u);  // or obs.predict(u); obs.update(y, u); for a split tick
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/detail/masked_gains.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/stability.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/sqrt_covariance.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/pattern_matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/delay_split.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

/**
 * @brief The variance of one reading from its sensor's noise density: σ² = asd²·B, a diagonal entry
 *        of KalmanNoise::R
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

} // namespace detail

/**
 * @brief Gives the estimator's process-noise covariance Q (a density on a continuous plant) and
 *        each reading's noise variance R, never a density and never scaled by Ts.
 *
 * The letters are Kalman's and name the covariances the design reads, not the signals: the filter is
 * designed for ẋ = Ax + Bu + Gw, @f$x[k+1] = A x[k] + B u[k] + G w[k]@f$ on a discrete plant, read
 * as y = Cx + Du + Hv.
 *
 * On a continuous plant (the `kalman(sys, Ts, noise)` form) Q and R are not the same kind of number:
 * Q is a density and R is a variance. That is the continuous-discrete Kalman filter, also called the
 * sampled-data or hybrid filter, the model of a continuous process read at instants:
 * @f[
 *   \dot x = A x + B u + G w, \quad E[w(t)\,w(\tau)^\top] = Q\,\delta(t - \tau), \qquad
 *   y_k = C x(t_k) + D u_k + H v_k, \quad E[v_k v_k^\top] = R .
 * @f]
 * Each is the kind its noise has:
 * - `Q` is a density because the plant integrates w between readings. White noise has no value at an
 *   instant, only an integral: over t seconds the integral of w has covariance Q·t, so Q is in
 *   (units of w)²·s, the same as per Hz. The design integrates it over one period through the
 *   dynamics (Van Loan, @ref discretize_process_noise, which is that step on its own), so the same
 *   Q gives the same filter at any rate. Do not multiply it by Ts. From a one-sided amplitude
 *   density N in units/√Hz, as @ref reading_variance takes one, Q = N²/2.
 * - `R` is a variance because a reading is one number taken at an instant. White noise sampled at an
 *   instant would have an infinite variance: a reading's noise has passed the sensor's own filter
 *   by the time the firmware gets it, and its scatter is what a log of the
 *   sensor at rest shows, in (units of y)². It is a property of the sensor as configured, not of the
 *   tick: read at 1 kHz or at 10 kHz, a reading that scatters by 10 mV has R = 1e-4 V². So R is the
 *   same on either plant and the design never scales it by Ts. Its diagonal holds each reading's
 *   variance and its off-diagonal entries the cross-covariances between readings, usually 0. Log the
 *   sensor at rest and take the variance, or give its datasheet's density and its filter's noise
 *   bandwidth to @ref reading_variance.
 *
 * On a discrete plant both are covariances per sample: Q the covariance added per step, R as above.
 * The meaning of Q follows the plant's time domain, as LQRCost does.
 *
 * Neither field can take the other's kind without a model the design does not have:
 * - A density for R becomes a variance only through the sensor's noise bandwidth, which the design
 *   cannot see. MATLAB®'s kalmd takes a density and uses R/Ts, the variance of a reading averaged
 *   over exactly one period (an integrate-and-dump sampler). A sensor with a filter or an output
 *   rate of its own keeps its variance when Ts changes, and R/Ts would move it; an encoder's
 *   quantization, q²/12, has no density at all. Where the reading is such an average,
 *   `reading_variance(asd, 1 / (2 * kTs))` says so, and matlab::kalmd keeps MATLAB®'s convention.
 * - A covariance per step for Q on a continuous plant would have to be redone at each rate, and has
 *   the wrong shape: what w adds to the state over a period is a full NX × NX covariance, since the
 *   dynamics correlate the states within it (a double integrator's position takes Ts³/3 of the
 *   velocity's noise), not an NW × NW one on the inputs of G. Q·Ts is only its first-order term.
 *
 * To give both per sample, use the discrete form: `discretize(plant, kTs)` for the model and
 * @ref discretize_process_noise for Q are the two steps the continuous form takes. It also folds a
 * delay and a disturbance's walk into the period's noise, which the two steps alone do not.
 *
 * Q and R differ by a time in their units, so their sizes do not compare, and nothing in the numbers
 * tells a density from a variance: no design can check it. The result does not show it either. A
 * wrong kind is a factor of Ts, 1000 at 1 kHz, and the filter's bandwidth moves with a root of Q/R, the
 * fourth root on a double integrator: the filter comes out a few times faster or slower, which is
 * still a plausible filter. Check the noise against the sensor:
 * - At rest, the variance of a log of the readings is R's diagonal.
 * - Running, the innovations y − ŷ of a filter with the right noise are white, with the covariance
 *   S = CPCᵀ + HRHᵀ of its design (innovation() reads the last one on FixedGainObserver and
 *   KalmanFilter; the MHE has none). A variance well above S
 *   says Q or R was given too small, and one well below S too large.
 *
 * design::kalman, design::observer and design::mhe take the noise as the argument after the plant
 * (and Ts): `design::kalman(plant, kTs, KalmanNoise{.Q = Qc, .R = 0.01})`. design::state_feedback
 * and design::mpc take it among their trailing options, where it picks the law. The noise deduces
 * its sizes from its fields: a matrix gives its own, a scalar is 1 × 1
 * (`KalmanNoise{.Q = diag(1e-6, 1e-2), .R = 0.01}` is KalmanNoise<2, 1>), and the design converts
 * its scalar to the plant's. Both fields are
 * required: no value stands for one left out (Q = 0 is a model with no error, R = 0 a perfect
 * reading), so braces without one do not compile, except a field with no entries, an
 * ExtendedKalmanFilter's R. A design refuses a noise not sized to its plant at compile time.
 *
 * @code
 * constexpr double kTs = 0.01;
 * static constexpr auto kKf = design::kalman(continuous_sys, kTs, design::KalmanNoise{.Q = Qc, .R = sigma2});
 * static constexpr auto kKfD = design::kalman(discrete_sys, design::KalmanNoise{.Q = Qd, .R = sigma2});
 * @endcode
 *
 * With a disturbance model (a filter on [x; d]), d's random walk is the model's own @c walk
 * (`InputDisturbance{.walk = q}`), not the noise's: the same KalmanNoise passes to a design with a
 * disturbance model or without one.
 *
 * Both are symmetric and positive semidefinite (GQGᵀ and HRHᵀ the DARE's weights),
 * refused with DesignStatus::bad_weights otherwise. A singular @c R is a reading, or a combination of
 * readings, with no noise of its own: taken as long as the innovation covariance S = CPCᵀ + HRHᵀ the
 * gain inverts is not singular, refused with DesignStatus::singular when it is.
 *
 * @note Compare with MATLAB®'s kalmd(sys, Qn, Rn, Ts), which takes both as densities and passes Rn/Ts
 *       as the reading's variance. matlab::kalmd keeps that convention.
 * @see "Stochastic Processes and Filtering Theory" (Jazwinski, 1970), ch. 7 (the continuous-discrete
 *      filter)
 * @see "Optimal State Estimation" (Simon, 2006), §8.1 (continuous and discrete white noise)
 *
 * @tparam NW Process-noise inputs (columns of G); NV Measurement-noise inputs (columns of H). A plant
 *            that declares none (`StateSpace<NX, NU, NY>`, NW = NV = 0) has noise on every state and
 *            reading: the design reads it with G = I and H = I, so the noise is NX × NX and NY × NY.
 *            A model discretized with an InputDelay or an OutputDelay counts its delay states among
 *            its states, so they take noise too: the continuous plant and the delay as an option
 *            keep them exact.
 */
template<size_t NW, size_t NV, typename T = double>
struct KalmanNoise {
    using option_kind = kind::KalmanNoise; ///< Its kind of design option
    // Left out, Q and R do not compile: detail::required_noise is their default member initializer.
    Matrix<NW, NW, T> Q = detail::required_noise<Matrix<NW, NW, T>, detail::NoiseField::Q>(); ///< Q, the covariance of the process noise w on the NW inputs of G, NW × NW, positive semidefinite: on a continuous plant a density in (units of w)²·s that the design integrates over Ts, never multiplied by Ts (from a one-sided density N in units/√Hz, N²/2); on a discrete plant the covariance added per step (required)
    Matrix<NV, NV, T> R = detail::required_noise<Matrix<NV, NV, T>, detail::NoiseField::R>(); ///< R, the covariance of the measurement noise v at each sample, NV × NV, positive semidefinite: each reading's variance σ² in (units of y)² on the diagonal, not a density and never divided by Ts, the cross-covariances between readings off it, usually 0; the same on either plant (required unless it has no entries)

    /** @brief The noise in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr KalmanNoise<NW, NV, U> as() const {
        return KalmanNoise<NW, NV, U>{.Q = Q.template as<U>(), .R = R.template as<U>()};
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
 * @struct ObserverResult
 * @brief A filter design: its model, the innovation gain M and the predictor gain L = A M, the
 *        error poles, and for a Kalman gain the noise and the steady-state covariance
 *
 * The result of design::observer, of design::kalman (its alias for a KalmanNoise), and the filter
 * half of a design::state_feedback or design::mpc with a filter, under MATLAB®'s names. The kind of
 * the gain spec it was designed from is part of the type, `Spec`: kind::KalmanNoise for the
 * steady-state Kalman gain (KalmanResult), kind::ObserverPoles for a gain placed at error poles,
 * kind::ObserverGain for a gain given. Every kind holds the model, M, L and e;
 * the Kalman kind also holds Q, R and P.
 *
 * FixedGainObserver runs M in the current form (`FixedGainObserver obs{res}`, `Law<kRes, T>`), any
 * kind; KalmanFilter starts from P and propagates it with Q and R, so it runs the Kalman kind only
 * (`Law<kRes, T>::Recursive`). A gain placed or given has no noise: Q, R and P are empty slots
 * (`[[no_unique_address]]`), no storage and no zero covariances. Use .as<float>() to convert for
 * embedded deployment.
 *
 * The sizes are the filter model's: NX counts the plant's states, its delay states and the
 * disturbance states, and NU the inputs, u then a MeasuredDisturbance's known inputs.
 *
 * A design on a model linearized about a point (the linearization as the plant, or an
 * OperatingPoint option) carries it as operating_point, on the filter's model before the
 * disturbance: the plant's x, each input delay state at the point's u, each late reading's at its
 * y, and the inputs u then 0 for a MeasuredDisturbance's. The type names the plant the point is of
 * (@p OP, a detail::PointPlant: its states, its inputs and its input delay states per input), so
 * the runtime's operating_point() returns the plant's point, its set_operating_point takes one and
 * places it on the model, and a point of another size does not compile. Its runtime takes absolute
 * readings and inputs and reports an absolute estimate (FixedGainObserver).
 *
 * @tparam ND   Disturbance states, last in the filter's state (0: none)
 * @tparam Spec The kind of the gain spec: kind::KalmanNoise, kind::ObserverPoles or kind::ObserverGain
 * @tparam OP   The operating point the design runs about: `false` for none, else the plant it is of, a detail::PointPlant (operating_point)
 *
 * @see "Optimal State Estimation" (Simon, 2006), §5.3
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0, size_t ND = 0, typename Spec = kind::KalmanNoise, auto OP = false>
struct [[nodiscard]] ObserverResult {
    static_assert(
        damp::is_same_v<Spec, kind::KalmanNoise> || damp::is_same_v<Spec, kind::ObserverPoles> || damp::is_same_v<Spec, kind::ObserverGain>,
        "A filter's gain spec is a KalmanNoise, ObserverPoles or an ObserverGain: Spec is its kind."
    );
    static_assert(detail::point_parameter<OP>(), "A filter design's last parameter is the operating point it runs about: false for none, or the detail::PointPlant it is of, which design::observer and design::kalman deduce.");
    static constexpr bool               kKalman = damp::is_same_v<Spec, kind::KalmanNoise>;                 ///< The steady-state Kalman gain: the noise and P are stored
    static constexpr bool               kPoint = detail::about_point<OP>;                                   ///< The design runs about an operating point
    static constexpr auto               kAbout = OP;                                                        ///< The point parameter itself, for a runtime's store: false, or the plant
    static constexpr detail::PointPlant kPlant = detail::plant_about<OP>();                                 ///< The plant the point is of: its states, its inputs and its input delay states per input (zeros without a point)
    using ProcessNoise = detail::maybe<kKalman, Matrix<NW, NW, T>, detail::OffSlot::filter_process_noise>;  ///< Q, or none
    using ReadingNoise = detail::maybe<kKalman, Matrix<NV, NV, T>, detail::OffSlot::filter_reading_noise>;  ///< R, or none
    using Covariance = detail::maybe<kKalman, Matrix<NX, NX, T>, detail::OffSlot::filter_covariance>;       ///< P, or none
    using Point = detail::maybe<kPoint, OperatingPoint<NX - ND, NU, NY, T>, detail::OffSlot::filter_point>; ///< The operating point, or none

    /** @brief The design in another scalar: as<U>()'s type. */
    template<typename U>
    using as_t = ObserverResult<NX, NU, NY, U, NW, NV, ND, Spec, OP>;

    StateSpace<NX, NU, NY, T, NW, NV>  sys{};                               ///< The filter's model: the plant, its delay states, then the ND disturbance states
    [[no_unique_address]] ProcessNoise Q{};                                 ///< Process noise covariance per step, on the inputs of G (the Kalman kind; an empty slot otherwise)
    [[no_unique_address]] ReadingNoise R{};                                 ///< Measurement noise covariance per reading, on the inputs of H (the Kalman kind; an empty slot otherwise)
    Matrix<NX, NY, T>                  L{};                                 ///< Predictor gain A·M (MATLAB®'s L): x̂(k+1|k) = A·x̂(k|k−1) + B·u + L·(y − C·x̂(k|k−1) − D·u)
    Matrix<NX, NY, T>                  M{};                                 ///< Innovation gain, the current-form gain (MATLAB®'s Mx, dlqe's M): x̂(k|k) = x̂(k|k−1) + M·(y − C·x̂(k|k−1) − D·u); a Kalman gain's is P·Cᵀ·(C·P·Cᵀ + H·R·Hᵀ)⁻¹
    [[no_unique_address]] Covariance   P{};                                 ///< A priori error covariance P(k|k−1), the filter DARE's steady-state solution (MATLAB®'s P; the Kalman kind; an empty slot otherwise)
    damp::array<damp::complex<T>, NX>  e{};                                 ///< Error poles eig((I − M·C)·A), the current form's, the same as eig(A − L·C), z-plane (zero on a refused design)
    bool                               success{false};                      ///< status == DesignStatus::ok
    DesignStatus                       status{DesignStatus::not_converged}; ///< ok, or why the design failed
    [[no_unique_address]] Point        operating_point{};                   ///< The point the model was linearized about, on the filter's model before the disturbance (about a point): the plant's x first, then u_op in each input delay state and y_op in each late reading's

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
        as_t<U> out{
            .sys = sys.template as<U>(),
            .L = L.template as<U>(),
            .M = M.template as<U>(),
            .e = array_as<damp::complex<U>>(e),
            .success = success,
            .status = status,
        };
        if constexpr (kKalman) {
            out.Q = Q.template as<U>();
            out.R = R.template as<U>();
            out.P = P.template as<U>();
        }
        if constexpr (kPoint) {
            out.operating_point = operating_point.template as<U>();
        }
        return out;
    }
};

/**
 * @brief The steady-state Kalman filter's design: ObserverResult of the Kalman kind, design::kalman's
 *        result (and design::observer's with a KalmanNoise)
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0, size_t ND = 0, auto OP = false>
using KalmanResult = ObserverResult<NX, NU, NY, T, NW, NV, ND, kind::KalmanNoise, OP>;

namespace detail {

/** @brief The error poles of a filter on @p sys with the innovation gain `M`: eig((I − M C) A) = eig(Aᵀ − (C A)ᵀ Mᵀ); zero when the eigenvalues do not converge. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr damp::array<damp::complex<T>, NX> filter_error_poles(const StateSpace<NX, NU, NY, T, NW, NV>& sys, const Matrix<NX, NY, T>& M) {
    return stability::closed_loop_poles(Matrix<NX, NX, T>(sys.A.transpose()), Matrix<NX, NY, T>(Matrix<NY, NX, T>(sys.C * sys.A).transpose()), Matrix<NY, NX, T>(M.transpose()));
}

/** @brief True when every entry of the model (A, B, C, D, G, H) is finite. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr bool finite_model(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    const auto finite = [](T v) { return damp::isfinite(v); };
    return mat::all_of(sys.A, finite) && mat::all_of(sys.B, finite) && mat::all_of(sys.C, finite) && mat::all_of(sys.D, finite)
        && mat::all_of(sys.G, finite) && mat::all_of(sys.H, finite);
}

/** @brief True when every entry of the filter's model (A, B, C, D, G, H) and noise (Q, R) is finite. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr bool finite_filter_model(const StateSpace<NX, NU, NY, T, NW, NV>& sys, const Matrix<NW, NW, T>& Q, const Matrix<NV, NV, T>& R) {
    const auto finite = [](T v) { return damp::isfinite(v); };
    return finite_model(sys) && mat::all_of(Q, finite) && mat::all_of(R, finite);
}

/** @brief The filter DARE on a discrete model: the plain steady-state Kalman design (see kalman). */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr KalmanResult<NX, NU, NY, T, NW, NV> kalman_plain(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const KalmanNoise<NW, NV, T>&            noise
) {
    const auto&                         Q = noise.Q;
    const auto&                         R = noise.R;
    KalmanResult<NX, NU, NY, T, NW, NV> result{sys, Q, R};

    // Filter DARE is discrete-time only (same gate as design::mhe).
    // Continuous plants would produce a wrong gain with success=true if we proceeded.
    if (!damp::finite_positive(sys.Ts)) {
        return set_status(result, DesignStatus::invalid_sample_time);
    }
    // The DARE never reads B or D, so a non-finite one would ship in result.sys with success.
    if (!finite_filter_model(sys, Q, R)) {
        return set_status(result, DesignStatus::bad_weights);
    }

    // Compute effective noise covariances accounting for G and H. The result
    // dimensions (NX×NX and NY×NY) follow from the matrix ops, so let them deduce.
    const auto Q_eff = sys.G * Q * sys.G.t();
    const auto R_eff = sys.H * R * sys.H.t();

    // Solve filter DARE: P = A*P*A' + Q_eff - A*P*C'*(C*P*C' + R_eff)^{-1}*C*P*A'
    // No deadbeat shortcut on a small absolute R: a precise sensor is not a
    // perfect measurement, and M = C⁻¹ would ship with success == true.
    // The DARE handles R ≥ 0 (falls back to RDE iteration when R is singular).
    const auto sol = solve_dare(
        Matrix<NX, NX, T>(sys.A.transpose()), Matrix<NX, NY, T>(sys.C.transpose()), Matrix<NX, NX, T>(Q_eff), Matrix<NY, NY, T>(R_eff), Matrix<NX, NY, T>{}, DareMethod::Auto
    );
    if (sol.status != DesignStatus::ok) {
        return set_status(result, dual_status(sol.status));
    }
    // Scrub DARE round-off asymmetry before gain solve (S = CPCᵀ + R must stay SPD).
    result.P = static_cast<T>(0.5) * (sol.X + sol.X.transpose());

    // Innovation gain: M = PCᵀS⁻¹ → solve S Mᵀ = CP (Cholesky, LU if S semi-def)
    const Matrix<NY, NY, T> S = sys.C * result.P * sys.C.t() + R_eff;
    const auto              M_opt = mat::solve(S, Matrix<NY, NX, T>(sys.C * result.P));
    if (!M_opt) {
        return set_status(result, DesignStatus::singular); // singular innovation covariance S
    }
    result.M = M_opt.value().transpose();
    result.L = sys.A * result.M; // the predictor gain: x̂[k+1|k] = A x̂[k|k]
    result.e = filter_error_poles(sys, result.M);
    return set_status(result, DesignStatus::ok);
}

} // namespace detail

/**
 * @brief Discretize continuous process noise over one sample (Van Loan)
 *
 * For @f$ \dot x = A x + G w @f$ with white @f$ w @f$ of intensity (power spectral density)
 * @f$ Q_c @f$, the noise a sampled model accumulates over one period has covariance
 * @f[
 *   Q_d = \int_0^{T_s} e^{A\tau} G Q_c G^\top e^{A^\top \tau}\, d\tau ,
 * @f]
 * which enters the discrete model through @f$ G_d = I @f$. One matrix exponential gives it
 * exactly (Van Loan, 1978):
 * @f[
 *   \exp\!\left( \begin{bmatrix} -A & G Q_c G^\top \\ 0 & A^\top \end{bmatrix} T_s \right)
 *     = \begin{bmatrix} M_{11} & M_{12} \\ 0 & M_{22} \end{bmatrix}, \quad
 *   Q_d = M_{22}^\top M_{12}.
 * @f]
 * For a short period @f$ Q_d \approx G Q_c G^\top T_s @f$; the exact form keeps the
 * correlation the dynamics build between states within a sample (a double integrator's
 * position picks up @f$ T_s^3/3 @f$ of the velocity noise). The exponential is taken over a
 * fraction of the period short enough that the product does not cancel on a fast stable
 * mode, then doubled up to @f$ T_s @f$ (detail::van_loan_integral()).
 *
 * @note This is the process-noise step of MATLAB®'s kalmd(sys, Qn, Rn, Ts).
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978),
 *      IEEE TAC 23(3), https://doi.org/10.1109/TAC.1978.1101743
 * @see "Optimal State Estimation" (Simon, 2006), §8.1
 * @see discretize_lqr_cost — the same construction for an LQR cost integral
 *
 * @param A   Continuous state matrix (NX × NX)
 * @param G   Process-noise input matrix (NX × NW)
 * @param Qc  Process-noise intensity (NW × NW, positive semidefinite)
 * @param Ts  Sampling time [s], finite and positive
 * @return Discrete process-noise covariance Q_d (NX × NX, symmetric), or damp::nullopt on a
 *         non-finite entry or result
 */
template<size_t NX, size_t NW, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX, NX, T>> discretize_process_noise(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NW, T>& G,
    const Matrix<NW, NW, T>& Qc,
    T                        Ts
) {
    //! Q_d = ∫₀^Ts e^{Aτ} G Q_c Gᵀ e^{Aᵀτ} dτ: the Van Loan integral with F = Aᵀ
    const Matrix<NX, NX, T> W = G * Qc * G.t();
    return detail::van_loan_integral(Matrix<NX, NX, T>(A.t()), W, Ts);
}

namespace detail {

/**
 * @brief The process noise over one period on the model of a filter whose readings arrive late:
 *        on the continuous states c (the plant's, and d's with a disturbance) at the period's end,
 *        and on each late reading as its first delay state loads it (Van Loan)
 *
 * A late reading's first delay state loads R_i·c(s_i), s_i = Ts − τ_i into the period for a
 * fraction τ_i of a sample (0 for whole samples: c(k) itself, no new noise). With
 * n(t) = ∫₀ᵗ e^{A(t−η)} G w(η) dη and Q(t) its covariance, cov(n(Ts)) = Q(Ts),
 * cov(n(Ts), R_i n(s_i)) = e^{A(Ts−s_i)} Q(s_i) R_iᵀ and cov(R_i n(s_i), R_j n(s_j)) =
 * R_i e^{A(s_i−m)} Q(m) e^{Aᵀ(s_j−m)} R_jᵀ, m = min(s_i, s_j). The input's delay states and the
 * older readings take none. @p row maps each state of c to the model's, @p first the first
 * reading's delay state.
 * @return nullopt on a non-finite entry or result
 */
template<size_t NQ, size_t NC, size_t NG, size_t NY, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NQ, NQ, T>> late_reading_noise(
    const Matrix<NC, NC, T>&              A,
    const Matrix<NC, NG, T>&              G,
    const Matrix<NG, NG, T>&              Qc,
    const Matrix<NY, NC, T>&              R,
    const damp::array<DelaySplit<T>, NY>& outputs,
    T                                     Ts,
    const damp::array<size_t, NC>&        row,
    size_t                                first
) {
    const auto Q_T = discretize_process_noise(A, G, Qc, Ts);
    if (!Q_T) {
        return damp::nullopt;
    }
    Matrix<NQ, NQ, T> Q{};
    for (size_t a = 0; a < NC; ++a) {
        for (size_t b = 0; b < NC; ++b) {
            Q(row[a], row[b]) = (*Q_T)(a, b);
        }
    }
    damp::array<T, NY> s{};
    for (size_t i = 0; i < NY; ++i) {
        s[i] = (outputs[i].fraction > T{0}) ? Ts - outputs[i].fraction : T{0};
    }
    const auto held = [&](T t) { return discretize_process_noise(A, G, Qc, t); };
    for (size_t i = 0; i < NY; ++i) {
        if (!(s[i] > T{0})) {
            continue; // whole samples: the reading loads c(k), which holds no new noise
        }
        const auto Qs = held(s[i]);
        const auto E = mat::expm(Matrix<NC, NC, T>(A * (Ts - s[i])));
        if (!Qs || !E) {
            return damp::nullopt;
        }
        const Matrix<NC, NC, T> EQ = *E * *Qs;
        for (size_t a = 0; a < NC; ++a) {
            T v{0};
            for (size_t c = 0; c < NC; ++c) {
                v += EQ(a, c) * R(i, c);
            }
            Q(row[a], first + i) = v;
            Q(first + i, row[a]) = v;
        }
        for (size_t j = 0; j < NY; ++j) {
            if (!(s[j] > T{0})) {
                continue;
            }
            const T    m = damp::min(s[i], s[j]);
            const auto Qm = held(m);
            const auto Ei = mat::expm(Matrix<NC, NC, T>(A * (s[i] - m)));
            const auto Ej = mat::expm(Matrix<NC, NC, T>(A * (s[j] - m)));
            if (!Qm || !Ei || !Ej) {
                return damp::nullopt;
            }
            const Matrix<NC, NC, T> M = *Ei * *Qm * Ej->t();
            T                       v{0};
            for (size_t a = 0; a < NC; ++a) {
                for (size_t b = 0; b < NC; ++b) {
                    v += R(i, a) * M(a, b) * R(j, b);
                }
            }
            Q(first + i, first + j) = v;
        }
    }
    return Q;
}

/**
 * @brief The discrete model a filter design is on and its noise, as sampled_filter_model() builds
 *        them from a continuous plant: what kalman_plain() designs the filter on, and design::mhe
 *        its window.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
struct FilterModel {
    StateSpace<NX, NU, NY, T, NW, NV> sys{};                    ///< The discrete model: the plant, then its delay states
    KalmanNoise<NW, NV, T>            noise{.Q = {}, .R = {}};  ///< Its noise: per step on the inputs of G, per reading on those of H
    DesignStatus                      status{DesignStatus::ok}; ///< ok, or why the plant, Ts, the delay or the noise was refused
};

/**
 * @brief The model and the noise of the sampled-data Kalman design on a continuous plant (see
 *        kalman(sys, Ts, noise)): discretize(sys, Ts) or, with @p delay, discretize(sys, Ts,
 *        delay), its delay states after the plant's, and the noise over one period on it.
 *
 * - No delay: the plant's ZOH model and Q_d over the period (discretize_process_noise), G = I.
 * - An InputDelay: the process noise acts on the plant, not through the delay: Q_d is the plant's,
 *   the delay states take none, and G = [I; 0]. The delay states hold the inputs applied, which
 *   predict shifts in, so their covariance is zero and the readings do not move them.
 * - A late reading (PlantDelays with an OutputDelay), and its input too: the process noise acts
 *   over the period on the plant's state, and on each late reading up to when it was taken
 *   (late_reading_noise); the input's delay states and the older readings take none. The
 *   measurement noise is the reading's as it arrives.
 *
 * With a delay, @p model is the delayed model when the caller has sampled it already
 * (sampled_model(sys, Ts, Domain::sampled, delay), as a law's design has for its own), else null:
 * it is sampled here. Without one the model is the ZOH of A and B alone, G left out of the
 * exponential, which can round otherwise than a design's sampling of sys: @p model is not read.
 *
 * @return The model and its noise; status invalid_sample_time for a discrete plant or a Ts that
 *         is not finite and positive, sampled_model()'s or discretize's refusal of the plant or
 *         the delay, bad_weights for a noise entry that is not finite
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Delay = NoDelay>
[[nodiscard]] constexpr auto sampled_filter_model(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const KalmanNoise<NW, NV, T>&                                            noise,
    const Delay&                                                             delay = Delay{},
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr
) {
    constexpr size_t NXE = NX + delay_states<Delay, NU, NY>;
    if constexpr (damp::is_same_v<Delay, NoDelay>) {
        static_cast<void>(model);
        using Model = FilterModel<NX, NU, NY, T, NX, NV>;
        if (!damp::isfinite(sys.Ts) || sys.Ts != T{0} || !damp::finite_positive(Ts)) {
            return Model{.status = DesignStatus::invalid_sample_time}; // one discretization, at a valid Ts
        }
        const auto plant_d = ::damp::discretize(StateSpace{.A = sys.A, .B = sys.B, .C = sys.C, .D = sys.D}, Ts);
        if (!plant_d) {
            return Model{.status = plant_d.status}; // a non-finite A or B, or an overflow
        }
        const auto Qd = discretize_process_noise(sys.A, sys.G, noise.Q, Ts);
        if (!Qd) {
            return Model{.status = DesignStatus::bad_weights}; // a non-finite G or noise entry
        }
        return Model{
            .sys = {.A = plant_d->A, .B = plant_d->B, .C = sys.C, .D = sys.D, .G = Matrix<NX, NX, T>::identity(), .H = sys.H, .Ts = Ts},
            .noise = {.Q = *Qd, .R = noise.R},
        };
    } else if constexpr (OptionOf<Delay, kind::InputDelay>) {
        using Model = FilterModel<NXE, NU, NY, T, NX, NV>;
        const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, Domain::sampled, delay);
        if (m.status != DesignStatus::ok) {
            return Model{.status = m.status};
        }
        const auto Qd = discretize_process_noise(sys.A, sys.G, noise.Q, Ts);
        if (!Qd) {
            return Model{.status = DesignStatus::bad_weights}; // a non-finite noise entry
        }
        Model out{.sys = {.A = m.law.A, .B = m.law.B, .C = m.law.C, .D = m.law.D, .H = sys.H, .Ts = Ts}, .noise = {.Q = *Qd, .R = noise.R}};
        out.sys.G = Matrix<NXE, NX, T>{};
        out.sys.G.template block<NX, NX>(0, 0) = Matrix<NX, NX, T>::identity();
        return out;
    } else {
        using Model = FilterModel<NXE, NU, NY, T, NXE, NV>;
        const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, Domain::sampled, delay);
        const auto outputs = channel_delay_splits<NY>(delay.output.seconds, Ts, output_delay_states<Delay>);
        if (m.status != DesignStatus::ok || !outputs) {
            return Model{.status = (m.status != DesignStatus::ok) ? m.status : DesignStatus::invalid_parameter};
        }
        damp::array<size_t, NX> row{};
        for (size_t i = 0; i < NX; ++i) {
            row[i] = i;
        }
        const auto Q = late_reading_noise<NXE>(sys.A, sys.G, noise.Q, sys.C, *outputs, Ts, row, NX + (input_delay_states<Delay> * NU));
        if (!Q) {
            return Model{.status = DesignStatus::bad_weights}; // a non-finite noise entry
        }
        return Model{
            .sys = {.A = m.law.A, .B = m.law.B, .C = m.law.C, .D = m.law.D, .G = Matrix<NXE, NXE, T>::identity(), .H = sys.H, .Ts = Ts},
            .noise = {.Q = *Q, .R = noise.R},
        };
    }
}

/**
 * @brief The sampled-data Kalman design on a continuous plant (see kalman(sys, Ts, noise)): the
 *        filter DARE on sampled_filter_model()'s model and noise, discretize(sys, Ts) or, with
 *        @p delay, discretize(sys, Ts, delay), so the filter carries the delay states. @p model
 *        is the delayed model when the caller has sampled it already, else null.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Delay = NoDelay>
[[nodiscard]] constexpr auto kalman_sampled(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const KalmanNoise<NW, NV, T>&                                            noise,
    const Delay&                                                             delay = Delay{},
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr
) {
    const auto m = sampled_filter_model(sys, Ts, noise, delay, model);
    using Result = decltype(kalman_plain(m.sys, m.noise));
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    return kalman_plain(m.sys, m.noise);
}

/** @brief A plain design result as the result of a design with options: its ND. */
template<size_t ND, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr KalmanResult<NX, NU, NY, T, NW, NV, ND> with_disturbance_states(const KalmanResult<NX, NU, NY, T, NW, NV>& result) {
    return KalmanResult<NX, NU, NY, T, NW, NV, ND>{result.sys, result.Q, result.R, result.L, result.M, result.P, result.e, result.success, result.status};
}

/** @brief A filter design with the channel @p Bm of NM > 0 measured inputs after u (with_measured_inputs): B and D widened, the gain kept. */
template<size_t NXE, size_t NM, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND, typename Spec>
[[nodiscard]] constexpr ObserverResult<NX, NU + NM, NY, T, NW, NV, ND, Spec> widened(
    const ObserverResult<NX, NU, NY, T, NW, NV, ND, Spec>& result,
    const damp::optional<Matrix<NXE, NM, T>>&              Bm
) {
    ObserverResult<NX, NU + NM, NY, T, NW, NV, ND, Spec> out{.Q = result.Q, .R = result.R, .L = result.L, .M = result.M, .P = result.P, .e = result.e, .success = result.success, .status = result.status};
    out.sys = StateSpace<NX, NU + NM, NY, T, NW, NV>{.A = result.sys.A, .C = result.sys.C, .G = result.sys.G, .H = result.sys.H, .Ts = result.sys.Ts};
    out.sys.B.template block<NX, NU>(0, 0) = result.sys.B;
    out.sys.D.template block<NY, NU>(0, 0) = result.sys.D;
    if (Bm) {
        out.sys.B.template block<NXE, NM>(0, NU) = *Bm;
    } else if (out.success) {
        out = refused<decltype(out)>(DesignStatus::bad_weights); // a non-finite B_d
    }
    return out;
}

/**
 * @brief A filter design that takes a measured disturbance as NM known inputs after u: its model's
 *        B is [B, B_m] and D is [D, 0], B_m the disturbance's channel @p Bm on the model before
 *        the estimated disturbance (measured_channel; zero on d's rows, which do not move).
 *
 * The filter DARE reads neither B nor D, so M, L and P are the design's without it: d is not
 * noise. A channel that is not finite (nullopt) refuses the design with DesignStatus::bad_weights.
 * With none (NM = 0) the design is returned as it is.
 */
template<size_t NXE, size_t NM, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND, typename Spec>
[[nodiscard]] constexpr ObserverResult<NX, NU + NM, NY, T, NW, NV, ND, Spec> with_measured_inputs(
    const ObserverResult<NX, NU, NY, T, NW, NV, ND, Spec>& result,
    const damp::optional<Matrix<NXE, NM, T>>&              Bm
) {
    static_assert(NXE + ND == NX, "The measured channel is on the filter's model before its disturbance states.");
    if constexpr (NM == 0) {
        static_cast<void>(Bm);
        return result;
    } else {
        return widened(result, Bm);
    }
}

/**
 * @brief A filter design about the plant's operating point @p point, which filter_point places on
 *        its model before the disturbance (@p NID input delay states per input): the same design,
 *        carrying it, its type naming the plant the point is of
 */
template<size_t NID, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND, typename Spec, size_t NXP, size_t NUP>
[[nodiscard]] constexpr ObserverResult<NX, NU, NY, T, NW, NV, ND, Spec, about_plant<true, NXP, NUP, NID>> with_operating_point(
    const ObserverResult<NX, NU, NY, T, NW, NV, ND, Spec>& result,
    const OperatingPoint<NXP, NUP, NY, T>&                 point
) {
    ObserverResult<NX, NU, NY, T, NW, NV, ND, Spec, about_plant<true, NXP, NUP, NID>> out{
        .sys = result.sys,
        .L = result.L,
        .M = result.M,
        .e = result.e,
        .success = result.success,
        .status = result.status,
        .operating_point = filter_point<NX - ND, NU, NID>(point),
    };
    if constexpr (ObserverResult<NX, NU, NY, T, NW, NV, ND, Spec>::kKalman) {
        out.Q = result.Q;
        out.R = result.R;
        out.P = result.P;
    }
    return out;
}

/**
 * @brief The model and the noise of the Kalman design on [x; d]: the filter's model (the plant, its
 *        delay states when @p delay has any, then the ND disturbance states of @p spec), in the
 *        plant's own time domain (@p D plant) or sampled at @p Ts, and the process noise on it, d's
 *        random walk (the disturbance model's @c walk) with it: what kalman_design() designs the
 *        filter on, and design::mhe its window, as sampled_filter_model() is without a disturbance.
 *
 * On a discrete plant the process noise enters through G and d's walk through I on d (G on
 * [x; d] is [G 0; 0 I], the noise blkdiag(Q, Q_d)). On a continuous one it is one period of
 * ẋ = Ax + B_d d + Gw, ḋ = w_d (Van Loan, cross terms included), on a late reading what the plant
 * and d moved up to when it was taken (late_reading_noise), so G on the model is I. The model is
 * augmented_filter_model()'s, the one the placed and given filters estimate on; this adds its noise.
 * @p model is the model of @p sys with @p delay when the caller has sampled it already, else null,
 * and @p channels the disturbance's channels on it when the caller has worked them out, else null.
 *
 * @return The model and its noise; status sampled_model()'s refusal of the plant, Ts or the delay,
 *         bad_weights for an entry that is not finite (the disturbance's channels included), not_detectable when the augment is not
 *         (augment_detectable), bad_weights for a walk of d that is not positive definite (a d
 *         that never moves, whose mode the filter DARE cannot stabilize; an MHE's window, which
 *         regularizes its noise, would hold d̂ fixed), invalid_parameter for a late reading's delay
 *         it cannot split
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename Delay = NoDelay>
[[nodiscard]] constexpr auto disturbance_filter_model(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const KalmanNoise<NW, NV, T>&                                            noise,
    const Spec&                                                              spec,
    const Delay&                                                             delay = Delay{},
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr,
    const channels_t<Spec, Delay, NX, NU, NY, T, NW>*                        channels = nullptr
) {
    constexpr size_t ND = disturbance_states<Spec, NU, NY, NW>;
    static_assert(ND <= NY, "Estimating ND disturbances needs at least ND independent readings (ND <= NY).");
    const Matrix<ND, ND, T>& walk = spec.walk; // check_disturbance: ND x ND in T
    constexpr size_t         NXE = NX + delay_states<Delay, NU, NY>;
    constexpr size_t         NXK = NXE + ND;
    constexpr size_t         NWK = (D == Domain::plant) ? (NW + ND) : NXK;
    using Model = FilterModel<NXK, NU, NY, T, NWK, NV>;
    const auto am = augmented_filter_model<D>(sys, Ts, spec, delay, model, channels); // d on a late reading as it was when taken
    if (am.status != DesignStatus::ok) {
        return Model{.status = am.status}; // the plant, Ts or the delay; a CustomDisturbance's B_d or C_d not finite: before the detectability test reads it
    }
    if (!finite_filter_model(am.plant, noise.Q, noise.R)) {
        return Model{.status = DesignStatus::bad_weights}; // before the detectability test reads C
    }
    const auto& ch = am.channels;
    if (!augment_detectable(am.plant.A, am.plant.C, ch.Bd, ch.Cd)) {
        return Model{.status = DesignStatus::not_detectable};
    }
    if (!mat::all_of(walk, [](T v) { return damp::isfinite(v); }) || !mat::cholesky(walk)) {
        return Model{.status = DesignStatus::bad_weights}; // a d with no walk: its mode on the unit circle unexcited, which no filter learns
    }
    Matrix<NWK, NWK, T> Q{}; // on am.law's G: the plant's and I on d, or I on every state sampled
    if constexpr (D == Domain::plant) {
        //! The process noise through G, the disturbance's random walk on d
        Q.template block<NW, NW>(0, 0) = noise.Q;
        Q.template block<ND, ND>(NW, NW) = walk;
    } else {
        //! One period of ẋ = Ax + B_d d + Gw, ḋ = w_d (Van Loan): the walk of d moves x within
        //! the period.
        constexpr size_t            NA = NX + ND;
        Matrix<NA, NA, T>           Ac{};
        Matrix<NA, NW + ND, T>      Gc{};
        Matrix<NW + ND, NW + ND, T> Qc{};
        Ac.template block<NX, NX>(0, 0) = sys.A;
        Ac.template block<NX, ND>(0, NX) = ch.Bd_c;
        Gc.template block<NX, NW>(0, 0) = sys.G;
        Gc.template block<ND, ND>(NX, NW) = Matrix<ND, ND, T>::identity();
        Qc.template block<NW, NW>(0, 0) = noise.Q;
        Qc.template block<ND, ND>(NW, NW) = walk;
        const auto Qd = discretize_process_noise(Ac, Gc, Qc, Ts);
        if (!Qd) {
            return Model{.status = DesignStatus::bad_weights}; // a non-finite noise or channel entry
        }
        for (size_t i = 0; i < NA; ++i) {
            for (size_t j = 0; j < NA; ++j) {
                Q((i < NX) ? i : (i - NX + NXE), (j < NX) ? j : (j - NX + NXE)) = (*Qd)(i, j);
            }
        }
        if constexpr (output_delay_states<Delay> > 0) {
            //! A late reading also holds the noise up to when it was taken: [x; d] from it, the
            //! readings on x, and on d through C_d where d is held (an InputDisturbance's rides u).
            const auto outputs = channel_delay_splits<NY>(delay.output.seconds, Ts, output_delay_states<Delay>);
            if (!outputs) {
                return Model{.status = DesignStatus::invalid_parameter};
            }
            Matrix<NY, NA, T> R{};
            R.template block<NY, NX>(0, 0) = sys.C;
            if constexpr (held_on_late_readings<Spec, Delay>) {
                R.template block<NY, ND>(0, NX) = am.given.Cd;
            }
            damp::array<size_t, NA> row{};
            for (size_t i = 0; i < NA; ++i) {
                row[i] = (i < NX) ? i : (i - NX + NXE);
            }
            const auto Ql = late_reading_noise<NXK>(Ac, Gc, Qc, R, *outputs, Ts, row, NX + (input_delay_states<Delay> * NU));
            if (!Ql) {
                return Model{.status = DesignStatus::bad_weights};
            }
            Q = *Ql;
        }
    }
    return Model{.sys = am.law, .noise = {.Q = Q, .R = noise.R}};
}

/**
 * @brief The Kalman design, plain or on [x; d]: the filter's model (the plant, its input delay states
 *        when @p delay is an InputDelay, then the disturbance of @p spec, with its walk), in the
 *        plant's own time domain (@p D plant) or sampled at @p Ts. @p model is the model of @p sys
 *        with @p delay when the caller has sampled it already (sampled_model(sys, Ts, D, delay)),
 *        else null, and @p channels the disturbance's channels on it when the caller has worked
 *        them out (disturbance_channels), else null.
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename Delay = NoDelay>
[[nodiscard]] constexpr auto kalman_design(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const KalmanNoise<NW, NV, T>&                                            noise,
    const Spec&                                                              spec,
    const Delay&                                                             delay = Delay{},
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr,
    const channels_t<Spec, Delay, NX, NU, NY, T, NW>*                        channels = nullptr
) {
    constexpr size_t ND = disturbance_states<Spec, NU, NY, NW>;
    if constexpr (ND == 0) {
        static_cast<void>(spec);
        static_cast<void>(channels); // no disturbance model: no channels
        if constexpr (D == Domain::plant) {
            static_cast<void>(Ts);
            static_cast<void>(model);
            return kalman_plain(sys, noise);
        } else {
            return kalman_sampled(sys, Ts, noise, delay, model);
        }
    } else {
        const auto m = disturbance_filter_model<D>(sys, Ts, noise, spec, delay, model, channels);
        using Result = decltype(with_disturbance_states<ND>(kalman_plain(m.sys, m.noise)));
        if (m.status != DesignStatus::ok) {
            return refused<Result>(m.status);
        }
        return with_disturbance_states<ND>(kalman_plain(m.sys, m.noise));
    }
}

/**
 * @brief The options design::observer takes after its gain spec: a disturbance model, a
 *        MeasuredDisturbance, an InputDelay, an OutputDelay, an OperatingPoint. A gain spec among
 *        them is refused with check_filter_options' own message.
 */
using observer_options = option_set<kind::InputDelay, kind::OutputDelay, kind::Disturbance, kind::MeasuredDisturbance, kind::OperatingPoint>;

/**
 * @brief A filter design @p res on @p plant's StateSpace, about the point @p plant carries or an
 *        OperatingPoint among @p opts gives (point_of): the same design carrying it on its model
 *        (with_operating_point), refused with a failed linearization's status, and with
 *        invalid_parameter for a point that is not finite. design::observer's and design::kalman's,
 *        every form.
 */
template<typename... Opts, PlantModel P, typename R>
[[nodiscard]] constexpr auto filter_about(const P& plant, const R& res, const Opts&... opts) {
    static_cast<void>(check_point<P, Opts...>());
    const auto point = point_of(plant, opts...);
    const auto out = [&] {
        if constexpr (has_point<decltype(point)>) {
            return with_operating_point<input_delay_states<decltype(delays_of(opts...))>>(res, point);
        } else {
            return res;
        }
    }();
    if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
        return refused<damp::remove_cvref_t<decltype(out)>>(model); // a linearization that failed: refused as any failed design
    }
    if (out.success && !point_finite(point)) {
        return refused<damp::remove_cvref_t<decltype(out)>>(DesignStatus::invalid_parameter);
    }
    return out;
}

/** @brief The options design::kalman takes after its noise: design::observer's, as it is design::observer with a KalmanNoise. */
using kalman_options = observer_options;

/** @brief How many filter gain specs (a KalmanNoise, ObserverPoles, an ObserverGain) are among @p Opts. */
template<typename... Opts>
inline constexpr size_t filter_specs_in = option_count<kind::KalmanNoise, Opts...> + option_count<kind::ObserverPoles, Opts...> + option_count<kind::ObserverGain, Opts...>;

/**
 * @brief The compile-time check of a filter design's trailing options: none of a kind it does not
 *        take, none twice, and no gain spec among them, which is the argument after the plant.
 * @return They pass
 */
template<typename... Opts>
consteval bool check_filter_options() {
    constexpr bool kNoSpec = filter_specs_in<Opts...> == 0;
    static_assert(
        kNoSpec,
        "A filter's gain spec is the argument after the plant (and Ts), given once and not as an option: observer(plant, [Ts,] spec, opts...), "
        "the spec KalmanNoise{.Q = ..., .R = ...}, ObserverPoles{p, ...} or ObserverGain{.M = ...}; kalman(plant, [Ts,] KalmanNoise{...}, opts...)."
    );
    if constexpr (kNoSpec) {
        observer_options::check<Opts...>();
    }
    return kNoSpec && observer_options::known<Opts...> && observer_options::unique<Opts...>;
}

/** @brief A filter design @p kf on @p sys with the measured disturbance @p measured as known inputs after u (with_measured_inputs); itself without one (NM = 0). */
template<Domain D, size_t NXK, size_t NU, size_t NY, typename T, size_t NWK, size_t NVK, size_t ND, typename Spec, size_t NX, size_t NYP, size_t NW, size_t NV, size_t NM, typename Delay>
[[nodiscard]] constexpr auto measured_filter(
    const ObserverResult<NXK, NU, NY, T, NWK, NVK, ND, Spec>& kf,
    const StateSpace<NX, NU, NYP, T, NW, NV>&                 sys,
    T                                                         Ts,
    const MeasuredDisturbance<NX, NM, T>&                     measured,
    const Delay&                                              delay
) {
    return with_measured_inputs(kf, measured_channel<D>(sys, Ts, measured, delay));
}

/** @brief The disturbance states of the disturbance model among @p Opts (0 without one). */
template<size_t NX, size_t NU, size_t NY, size_t NW, typename... Opts>
inline constexpr size_t disturbance_states_in = disturbance_states<option_t<kind::Disturbance, detail::Absent, Opts...>, NU, NY, noise_inputs<NX, NW>>;

/** @brief The KalmanNoise @p Noise in the scalar @p T: its sizes, which the plant's are compared to. */
template<typename Noise, typename T>
using noise_in_t = decltype(damp::declval<const Noise&>().template as<T>());

/** @brief The KalmanNoise among @p Opts, checked against the size the plant needs, in the plant's scalar. */
template<size_t NX, size_t NY, typename T, size_t NW, size_t NV, typename... Opts>
[[nodiscard]] constexpr plant_noise<NX, NY, T, NW, NV> noise_of(const Opts&... opts) {
    using Noise = option_t<kind::KalmanNoise, plant_noise<NX, NY, T, NW, NV>, Opts...>;
    constexpr bool sized = damp::is_same_v<noise_in_t<Noise, T>, plant_noise<NX, NY, T, NW, NV>>;
    static_assert(
        sized,
        "The KalmanNoise is sized to the plant: .Q NX x NX (or the columns of G when the plant names them), .R NY x NY (or the columns of H). "
        "A disturbance model's random walk is its own: InputDisturbance{.walk = ...}."
    );
    if constexpr (sized) {
        return the<kind::KalmanNoise>(opts...).template as<T>();
    } else {
        (static_cast<void>(opts), ...);
        return plant_noise<NX, NY, T, NW, NV>{.Q = {}, .R = {}}; // the message says why: nothing further
    }
}

/**
 * @brief Whether the KalmanNoise @p Noise is sized to the plant, for design::kalman, design::observer
 *        and design::mhe alike: a compile error otherwise.
 */
template<size_t NX, size_t NY, typename T, size_t NW, size_t NV, typename Noise>
consteval bool check_noise_size() {
    constexpr bool sized = damp::is_same_v<noise_in_t<Noise, T>, plant_noise<NX, NY, T, NW, NV>>;
    static_assert(
        sized,
        "The KalmanNoise is sized to the plant: .Q NX x NX (or the columns of G when the plant names them), .R NY x NY (or the columns of H). "
        "A disturbance model's random walk is its own: InputDisturbance{.walk = ...}."
    );
    return sized;
}

/** @brief The kinds design::kalman's and design::mhe's noise takes: a KalmanNoise, by its type. */
using kalman_spec = spec_set<kind::KalmanNoise>;

/**
 * @brief Whether @p Noise, the argument after the plant (and Ts) of design::kalman or design::mhe,
 *        is a KalmanNoise sized to the plant: a compile error otherwise, kalman_spec's for another
 *        type or bare braces, check_noise_size's for another size.
 */
template<size_t NX, size_t NY, typename T, size_t NW, size_t NV, typename Noise>
consteval bool noise_spec_fits() {
    if constexpr (!kalman_spec::check<Noise>()) {
        return false;
    } else {
        return check_noise_size<NX, NY, T, NW, NV, Noise>();
    }
}

/**
 * @brief The filter design of a KalmanNoise, design::kalman's and design::observer's: the
 *        steady-state Kalman gain of @p noise with the trailing options, in the plant's own domain
 *        (@p D plant) or at @p Ts.
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename... Opts>
[[nodiscard]] constexpr auto kalman_with(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const plant_noise<NX, NY, T, NW, NV>& noise, const Opts&... opts) {
    constexpr bool kModelFits = check_filter_options<Opts...>() && check_delays<D, Opts...>() && check_disturbance<NX, NU, NY, T, NW, NV, true, Opts...>();
    const auto     delay = delays_of(opts...);
    const auto     measured = measured_of<NX, T>(opts...);
    using Disturbance = option_t<kind::Disturbance, detail::Absent, Opts...>;
    if constexpr (!kModelFits) {
        static_cast<void>(noise);
        static_cast<void>(delay);
        static_cast<void>(measured);
        return KalmanResult<NX, NU, NY, T>{}; // the message says why: nothing further
    } else if constexpr (DisturbanceModel<Disturbance>) {
        const auto kf = kalman_design<D>(noise_model(sys), Ts, noise, the<kind::Disturbance>(opts...), delay);
        return measured_filter<D>(kf, sys, Ts, measured, delay);
    } else {
        return measured_filter<D>(kalman_design<D>(noise_model(sys), Ts, noise, detail::Absent{}, delay), sys, Ts, measured, delay);
    }
}

/**
 * @brief design::kalman once the noise in its slot is read: a KalmanNoise sized to the plant, in
 *        its scalar, designed by kalman_with; ObserverPoles or an ObserverGain there names
 *        design::observer, and anything else, bare braces included, kalman_spec's message.
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Noise, typename... Opts>
[[nodiscard]] constexpr auto kalman_spec_of(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const Noise& noise, const Opts&... opts) {
    constexpr bool kObserverSpec = OptionOf<Noise, kind::ObserverPoles> || OptionOf<Noise, kind::ObserverGain>;
    static_assert(
        !kObserverSpec,
        "design::kalman is design::observer with a KalmanNoise, the steady-state Kalman gain of the noise. "
        "A gain placed at ObserverPoles or given as an ObserverGain is design::observer(plant, [Ts,] spec, opts...)."
    );
    if constexpr (kObserverSpec) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(noise);
        (static_cast<void>(opts), ...);
        return KalmanResult<NX, NU, NY, T>{}; // the message says why: nothing further
    } else if constexpr (!noise_spec_fits<NX, NY, T, NW, NV, Noise>()) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(noise);
        (static_cast<void>(opts), ...);
        return KalmanResult<NX, NU, NY, T>{}; // the message says why: nothing further
    } else {
        return kalman_with<D>(sys, Ts, noise.template as<T>(), opts...);
    }
}

} // namespace detail

/**
 * @brief Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE
 *        for the process noise Q and the measurement noise R.
 *
 * The steady-state Kalman filter: the innovation gain M that minimizes the steady-state error
 * covariance of a filter on the plant, for process noise of covariance Q and measurement noise of
 * covariance R. design::kalman is design::observer with a KalmanNoise, under its searchable name:
 * the same design and the same result, the Kalman kind of ObserverResult (KalmanResult). The
 * result runs on FixedGainObserver, M held with no per-tick covariance (`FixedGainObserver obs{res}`),
 * or on KalmanFilter, which starts from P∞ and propagates P each tick.
 *
 * This form takes a discrete plant (Ts > 0), with Q the covariance added per step. There is no
 * continuous-time (Kalman–Bucy) design. For a continuous plant with a noise density, pass the
 * sample time instead: kalman(sys, Ts, noise) discretizes both.
 *
 * The noise is the argument after the plant, a KalmanNoise spelled and sized to the plant: bare
 * braces name no kind and do not compile, nor does a noise of another size. ObserverPoles or an
 * ObserverGain in its place does not compile either, and the message names design::observer, which
 * places or takes the gain on the same model. A gain spec among the options (a KalmanNoise,
 * ObserverPoles or an ObserverGain) does not compile, with a message of its own.
 *
 * The plant is a StateSpace or a linearization, which carries its operating point. A design about
 * a point, the linearization's or an OperatingPoint option's, keeps it as the result's
 * operating_point, and its runtime takes absolute readings and inputs and reports an absolute
 * estimate. A linearization that failed is refused with its own status.
 *
 * @code
 * static constexpr auto kRes = design::kalman(sys, design::KalmanNoise{.Q = Qd, .R = sigma2});
 * static constinit FixedGainObserver obs{kRes}; // the fixed gain M; a failed design does not compile
 * static constinit KalmanFilter filt{kRes};     // the recursive filter, P∞ its initial P
 * // each tick: auto xhat = obs.step(y, u);
 * @endcode
 *
 * @param sys The discrete plant, a StateSpace or a linearization that carries its operating point, G and H carrying the noise.
 * @param noise The noise, a KalmanNoise sized to the plant: Q the process covariance per step, R the covariance of each sample's readings.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref ObserverResult of the Kalman kind (KalmanResult), on the plant and a disturbance model's d: the gains L and M, the error poles e, the covariance P and the status.
 *
 * @par Options
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: the filter
 *   is on [x; d], ND integrating disturbances after the plant's state; without one it is the plain
 *   filter on x. The process noise enters through G as without one, and the model's `walk` is the
 *   random walk of d, so G is blkdiag(G, I) on [x; d]. The augment must be detectable, so
 *   ND ≤ NY, else it does not compile.
 * - `MeasuredDisturbance`: the model's D is [D, 0], so M, L and P are the design's without it: d
 *   is not noise. Predict with [u; d].
 * - `OperatingPoint`: the result carries it as operating_point, on the filter's model before the
 *   disturbance: the plant's x, each input delay state at the point's u,
 *   each late reading's at its y. The runtime forms u − u_op and y − y_op itself, and its estimate
 *   is absolute (FixedGainObserver, KalmanFilter).
 *
 * @par Errors
 * - `invalid_sample_time`: a plant that is not discrete (Ts ≤ 0): there is no continuous-time
 *   design.
 * - `bad_weights`: an entry of A, B, C, D, G, H, Q or R that is not finite; a Q or an R that is not
 *   symmetric and positive semidefinite; process noise that leaves a mode on the unit circle
 *   unexcited (GQGᵀ does not reach it, a constant bias with no noise on it), which has no
 *   stabilizing filter. With a disturbance model, a B_d or C_d that is not finite or a walk that is
 *   not positive definite; with a MeasuredDisturbance, a B_d that is not finite.
 * - `not_detectable`: (A, C) is not detectable, so the dual DARE cannot be stabilized; or a
 *   disturbance augment the readings do not detect: the rank of [A − I, B_d; C, C_d], on the
 *   filter's model before d, is below NXE + ND (NXE = NX here; the plant and its delay states on
 *   the sampled form).
 * - `singular`: the innovation covariance S = C·P·Cᵀ + H·R·Hᵀ the gain inverts is singular. A
 *   singular R alone is taken: a reading, or a combination of readings, with no noise of its own.
 * - `not_converged`: the DARE does not converge.
 * - `invalid_parameter`: an operating point with an entry that is not finite.
 * - `not_at_rest`: a linearization as the plant whose point is not an equilibrium of its model
 *   (LinearizationResult::drift): the filter would predict no motion at x_op under u_op, where the
 *   model moves.
 * - `output_offset`: a linearization without an OperatingPoint whose output at the origin,
 *   h(0, 0), is not 0: the law, about no point, would take it for a deviation.
 *
 * @par Algorithm
 * The filter is designed for the discrete model
 * @f[
 *   x_{k+1} = A x_k + B u_k + G w_k, \qquad y_k = C x_k + D u_k + H v_k,
 * @f]
 * with @f$w \sim N(0, Q)@f$ and @f$v \sim N(0, R)@f$, Q = noise.Q and R = noise.R. The gain
 * minimizes the steady-state error covariance @f$P = E[(x - \hat x)(x - \hat x)^\top]@f$, the
 * solution of the filter DARE
 * @f[
 *   P = A P A^\top + G Q G^\top - A P C^\top (C P C^\top + H R H^\top)^{-1} C P A^\top ,
 * @f]
 * then the innovation gain @f$M = P C^\top (C P C^\top + H R H^\top)^{-1}@f$ (MATLAB®'s Mx, the
 * current-form gain) and the predictor gain L = A·M (MATLAB®'s L). The Riccati solve is the
 * control-form dare on the dual, P = dare(Aᵀ, Cᵀ, GQGᵀ, HRHᵀ): use dare with that dual only when P
 * alone is required, and this design when the estimator gains (or LQG's estimator half) are the
 * goal. With a disturbance model the same DARE runs on the model on [x; d],
 * @f[
 *   x_{k+1} = A x_k + B u_k + B_d d_k, \qquad d_{k+1} = d_k + w_{d,k}, \qquad
 *   y_k = C x_k + C_d d_k + D u_k ,
 * @f]
 * its process noise blkdiag(Q, walk) through @f$\begin{bmatrix} G & 0 \\ 0 & I \end{bmatrix}@f$.
 *
 * @note Compare with MATLAB®'s kalman(sys, Q, R), whose outputs are [kest, L, P, Mx], and
 *       dlqe(A, G, C, Q, R), whose outputs are [M, P]; the latter is matlab::dlqe in matlab.hpp.
 *
 * @see dare — control-form DARE solver; filter form via dual (Aᵀ, Cᵀ, …)
 * @see design::state_feedback with a KalmanNoise — pairs this M with LQR’s K
 * @see "Optimal State Estimation" (Simon, 2006), §5.3–5.4
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 */
template<PlantModel P, typename Noise = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Noise>)
[[nodiscard]] constexpr auto kalman(const P& sys, const Noise& noise = Noise{}, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::kalman_spec_of<detail::Domain::plant>(detail::plant_of(sys), detail::plant_scalar_t<P>{0}, noise, opts...), opts...);
}

/**
 * @brief Designs the steady-state Kalman filter for a continuous plant sampled at Ts, discretizing
 *        the process-noise density with the plant (ZOH, Van Loan) and taking each reading's noise
 *        as a variance.
 *
 * The continuous-discrete (sampled-data) Kalman design: the plant is discretized by ZOH at @p Ts and the process-noise
 * density by @ref discretize_process_noise (Van Loan), then the discrete filter is designed as
 * kalman(sys, noise) designs it. The result is the discrete model and its noise: its @c sys has
 * Ts = Ts and G = I (Q_d is a full NX × NX covariance, so the process noise has NX inputs), its
 * Q is Q_d and its R is noise.R. It deploys as any other KalmanResult.
 *
 * The two fields of noise are not the same kind of number on this form, and KalmanNoise gives the
 * reasons. noise.Q is a density, since the plant integrates the process noise between readings, as
 * the weights of state_feedback(sys, Ts, w) are a cost integral: the same number means the same at
 * any rate, and the caller never multiplies it by Ts. noise.R is the covariance of each sample's
 * readings, since a reading is taken at an instant with the variance its sensor gives it at any
 * rate, and is used as it is: log the sensor at rest and take the variance, or give the datasheet's
 * noise density to @ref reading_variance (σ² = ASD²·B, B the noise bandwidth of the configured
 * sensor filter). MATLAB®'s kalmd R/Ts assumes an integrate-and-dump sampler, a reading averaged
 * over one period; damp does not.
 *
 * The options are those of kalman(sys, noise, opts…) and mean the same, with the delays on this
 * form only. Errors past the discretization are the discrete form's.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constexpr auto kf = design::kalman(plant, kTs, design::KalmanNoise{.Q = Qc, .R = sigma2}, design::InputDelay<3>{0.022});
 * constexpr auto camera = design::kalman(plant, kTs, design::KalmanNoise{.Q = Qc, .R = sigma2}, design::OutputDelay<2>{0.015});
 * @endcode
 *
 * @param sys The continuous plant, a StateSpace or a linearization that carries its operating point, G and H carrying the noise.
 * @param Ts The filter's sample period, finite and positive [s]
 * @param noise The noise, a KalmanNoise sized to the plant: Q the process-noise density, never multiplied by Ts; R the variance of each reading, not a density.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, an @ref ObserverResult of the Kalman kind (KalmanResult), on the discretized plant, its delay states and d (G = I; with an InputDelay alone, [I; 0]): L, M, e, P and the status.
 *
 * @par Options
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: on the
 *   sampled form the process noise is one period of ẋ = Ax + Bu + B_d d + Gw, ḋ = w_d, with the
 *   density noise.Q on w and the model's `walk` on w_d (Van Loan, cross terms included: the walk
 *   of d moves x within the period), so G is I on [x; d].
 * - `InputDelay`: the filter is on the model discretize(sys, Ts, delay), the plant then the delay
 *   states v(k−1) … v(k−N) of the inputs still on their way. The process noise acts on the plant,
 *   not through the delay: Q_d is the plant's over the period (Van Loan) and the delay states take
 *   none, so G on the model is [I; 0]. The filter carries them exactly: predict shifts the applied
 *   input in, their covariance is zero and no reading moves them.
 * - `OutputDelay`: the filter is on discretize(sys, Ts, OutputDelay), or discretize(sys, Ts,
 *   InputDelay, OutputDelay) with both: the plant, the input's delay states, then M delay states
 *   per output holding the readings already taken. The noise is exact on that
 *   model. The process noise is the plant's: a reading taken s into the period holds the noise up
 *   to then, C·Q(s)·Cᵀ, and shares e^{A(Ts−s)}·Q(s)·Cᵀ with the state at the period's end (Van
 *   Loan, exact; a reading taken at a sample holds none), so G on the model is I. The measurement
 *   noise is on the reading as it arrives. An InputDisturbance adds to u, which the model carries
 *   into the late readings; another disturbance model's d is a state of the plant held over the
 *   period, so each reading holds d as it was when taken: what the plant moved under it until then
 *   and C_d·d, and in the noise its walk up to then. The model, d last, is the delayed
 *   discretization of [A, B_d; 0, 0], read through [C, C_d].
 *
 * @par Errors
 * - `invalid_sample_time`: sys is already discrete (no second discretization), or Ts is not finite
 *   and positive.
 * - `invalid_parameter`: a delay discretize refuses: negative, not finite or longer than N samples.
 * - `bad_weights`: an entry of A, B, G or the noise that is not finite, which the discretization
 *   reads.
 * - `not_converged`: the model overflows within one period.
 *
 * @note Compare with MATLAB®'s kalmd(sys, Qn, Rn, Ts), which passes Rn/Ts as the
 *       measurement variance; matlab::kalmd keeps that convention and forwards here.
 * @see "Stochastic Processes and Filtering Theory" (Jazwinski, 1970), ch. 7 (the continuous-discrete
 *      filter)
 * @see "Optimal State Estimation" (Simon, 2006), §8.1 (continuous and discrete white noise)
 */
template<PlantModel P, typename Noise = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto kalman(const P& sys, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Noise& noise = Noise{}, const Opts&... opts) {
    return detail::filter_about<Opts...>(sys, detail::kalman_spec_of<detail::Domain::sampled>(detail::plant_of(sys), Ts, noise, opts...), opts...);
}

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
    static constexpr bool       point = about_point<Point>;   ///< The filter runs about an operating point, held as members
    static constexpr auto       about = Point;                ///< The point parameter itself
    static constexpr PointPlant plant = plant_about<Point>(); ///< The plant the point is of (zeros without one)
    template<size_t NXE>
    using PointX = ColVec<NXE, T>;                                             ///< The point's x, on the model before d
    using PointU = ColVec<NU, T>;                                              ///< The point's u
    using PointY = ColVec<NY, T>;                                              ///< The point's y
    using Model = StateSpace<NX, NU, NY, T, NW, NV>;                           ///< A, B, C, D, G, H and Ts
    using ProcessNoise = Matrix<NW, NW, T>;                                    ///< Q
    using ReadingNoise = Matrix<NV, NV, T>;                                    ///< R of the model's own reading
    using ProcessFactor = Matrix<NX, detail::noise_factor_columns<NX, NW>, T>; ///< Γ, Γ Γᵀ = G Q Gᵀ (detail::process_noise_factor)
    using ReadingFactor = detail::ReadingNoiseFactor<NY, T>;                   ///< H R Hᵀ factored, and whether it is a covariance
};

/**
 * @brief A `constexpr` design::kalman's model and noise as constants of the type: the store of the
 *        KalmanFilter that Law<kRes, T>::Recursive names
 *
 * A, B, C and D are the design's matrices on their patterns, their values constants of the type
 * (detail::ConstantMasked), so the products A x̂, B u, C x̂ and D u are masked by the design's zeros
 * (detail::sparse_mul): no term for an exact zero (a delay state's), under any floating-point
 * flags, and no multiply for an exact one. The square-root update takes the same A and C, so the
 * products A S and C S skip the same terms. The factors of G Q Gᵀ and H R Hᵀ are constants, and
 * the covariance starts at the design's steady state, factored in the design's own scalar.
 *
 * @tparam Res A design::kalman result with static storage, `constexpr`
 * @tparam T   The runtime scalar
 */
template<const auto& Res, typename T>
struct ConstantKalman {
    static constexpr bool constant = true;                                                                                ///< The matrices are constants of the type
    static constexpr auto design = Res.template as<T>();                                                                  ///< The design, in the runtime's scalar
    static_assert(constant_design_runs<design.success, design.status, (design.sys.Ts > 0)>());                            // a failed or continuous design does not compile
    static constexpr auto       kA = design.sys.A;                                                                        ///< A
    static constexpr auto       kB = design.sys.B;                                                                        ///< B
    static constexpr auto       kC = design.sys.C;                                                                        ///< C
    static constexpr auto       kD = design.sys.D;                                                                        ///< D
    static constexpr auto       kGamma = process_noise_factor(Res.sys.G, Res.Q).template as<T>();                         ///< Γ, Γ Γᵀ = G Q Gᵀ: the process noise on the state
    static constexpr auto       kReadingFactor = reading_noise_factor(quadratic_form(Res.sys.H, Res.R)).template as<T>(); ///< H R Hᵀ factored, the noise of the model's own reading
    static constexpr auto       model = design.sys;                                                                       ///< What model() reads
    static constexpr auto       process_noise = design.Q;                                                                 ///< What process_noise_covariance() reads
    static constexpr auto       reading_noise = design.R;                                                                 ///< What measurement_noise_covariance() reads
    static constexpr auto       initial_factor = covariance_factor_or_identity(Res.P).template as<T>();                   ///< The factor at construction: of the design's steady-state P
    static constexpr bool       point = damp::remove_cvref_t<decltype(design)>::kPoint;                                   ///< The design runs about an operating point
    static constexpr auto       about = damp::remove_cvref_t<decltype(design)>::kAbout;                                   ///< The design's point parameter: false, or the plant the point is of
    static constexpr PointPlant plant = damp::remove_cvref_t<decltype(design)>::kPlant;                                   ///< The plant the point is of (zeros without one)

    /** @brief The operating point's columns: x on the model before d, u and y (empty without a point). */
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
    using PointX = ConstantMasked<kPointX>; ///< The point's x on the model before d: constants of the type, its zeros no code
    using PointU = ConstantMasked<kPointU>; ///< The point's u
    using PointY = ConstantMasked<kPointY>; ///< The point's y

    /** @brief A, B, C and D, by the names the filter reads them under. */
    struct Model {
        static constexpr ConstantMasked<kA> A{}; ///< A
        static constexpr ConstantMasked<kB> B{}; ///< B
        static constexpr ConstantMasked<kC> C{}; ///< C
        static constexpr ConstantMasked<kD> D{}; ///< D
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
 * @brief The recursive Kalman filter: the covariance propagates each tick as its triangular
 *        factor, and the gain is formed from it
 *
 * The linear member of the recursive family beside the ExtendedKalmanFilter, the
 * UnscentedKalmanFilter and the ErrorStateKalmanFilter, with the same shape: the filter holds
 * its model and configuration, predict(u) takes the input applied now, and each update takes
 * one reading. Built from design::kalman (P∞ seeds P) or from the model and its noise, the
 * KalmanNoise the designs take. predict(u) propagates P ← A P Aᵀ + G Q Gᵀ; update(y) corrects with the
 * model's own C, D and H R Hᵀ; update(y, C, R) and update(y, C, D, R) correct with a reading of
 * any size NY2 whose C, D or R differ from the model's: a second sensor, a channel whose
 * variance or geometry moves, a reading that covers part of the outputs. The feedthrough takes
 * the input of the last predict, the input the plant holds when the reading is taken.
 *
 * Square-root form. The filter carries the lower-triangular factor S of the covariance,
 * P = S Sᵀ, and never P itself (estimation/sqrt_covariance.hpp). predict triangularizes
 * [A S, G Q½] by Householder reflections; an update whitens the reading with the factor of
 * its R and applies Carlson's triangular update one whitened row at a time. A
 * covariance stored as P loses its small eigenvalues once cond(P) passes about 1/eps: from a
 * prior 10⁵ times a reading's variance, the float filter on P went indefinite within a few
 * ticks and refused nearly every later reading (10⁹ in double). The factor holds that range squared.
 * covariance() forms P = S Sᵀ on request; covariance_factor() is S.
 *
 * innovation() is the innovation y − C x̂ − D u of the last update(y) taken, the model's own
 * reading, which the type fixes at NY rows: NY scalars of RAM, as FixedGainObserver keeps. A reading
 * of another C, D or R (update(y, C, R), a second sensor of any size) leaves it as it was, so it
 * always reads the model's own output; a refused update leaves it too.
 *
 * R may be singular: a reading, or a row of one, with no noise of its own is a perfect
 * measurement, and is taken at the rounding of its own prior variance, so the estimate reads
 * C x̂ = y to within eps of the innovation and the factor keeps eps times the prior variance
 * there. An update is refused (last_status()), the estimate and the factor left bit for bit, when the
 * reading cannot be used: an R that is not positive semidefinite or not finite, a NaN or ±Inf
 * in C, an innovation variance past the scalar's range, or a perfect reading of what is already
 * known exactly (no noise and no prior variance: C P Cᵀ + R singular).
 *
 * P₀, Q and R are factored once, P₀ at construction and in reset(x0, P0), and may be singular:
 * zeros, a state known exactly, a noise input with no variance. valid() is false for a filter
 * that cannot run: from a failed design, or from a model whose Ts is not finite and positive or
 * whose P₀, Q or R is not positive semidefinite and finite. None of these compiles where the
 * filter is constant-evaluated. At run time an invalid filter changes nothing: predict leaves the
 * estimate and the factor where they are, every update is refused (last_status()),
 * and step returns the estimate as it was. reset(x0, P0) with a P₀ that factors makes it valid
 * again, unless its model or noise is what failed.
 *
 * @code
 * KalmanFilter kf{sys, {.Q = Q, .R = R}};         // x̂₀ = 0, P₀ = I
 * KalmanFilter kf0{sys, {.Q = Q, .R = R}, x0, P0}; // the initial estimate
 * kf.predict(u);
 * kf.update(y);               // the model's own C, D and R; last_status() says whether it was taken
 * kf.update(theta, C_enc, r); // a second sensor, y = C x
 * @endcode
 *
 * For a fixed (steady-state) gain, run the design on FixedGainObserver: `FixedGainObserver obs{design::kalman(sys, noise)}`
 * — about 6 % of the recursive filter's multiply-accumulates per tick at 10 states and 6 outputs,
 * no square root, no failure path. FixedGainObserver is also the estimator inside LQG, LQGI and
 * an MPC through a filter, with the disturbance anchor the offset-free laws use.
 *
 * A design on [x; d] (design::kalman with a disturbance) runs here as the absolute filter on the
 * whole augmented state, the ND disturbance states last: state_estimate() reads the model's x and
 * disturbance_estimate() d̂, as FixedGainObserver's do. An input delay is in the model discretize(plant, Ts, design::InputDelay<N>{θ})
 * returns, which design::kalman(plant, Ts, noise, design::InputDelay<N>{θ}) designs on from the continuous
 * plant: its delay states v(k−1) … v(k−N) are states like any other, with zero rows in the factor.
 *
 * On a `constexpr` design::kalman, `Law<kRes, float>::Recursive` is this filter with the design's
 * model and noise as constants of the type (@p Store): no RAM for them, and the products A S and
 * C S have no term for an exact zero, a delay state's. It is default-constructed only, at x̂ = 0
 * with the factor of the design's steady state P∞. A reading of another C, D or R
 * (update(y, C, R)) runs dense, as with members.
 *
 * On a design about an operating point (design::kalman on a linearization, or with an
 * OperatingPoint option) the model is the deviation's, and the filter works in absolute units as
 * FixedGainObserver does. Everything it takes and reports is absolute: predict(u) and update(y)
 * take the absolute input and reading, a reading of another C reads the absolute state, and
 * state(), step()'s return, state_estimate(), set_state(x), reset(x0, P0) and
 * set_operating_point(op), which takes the plant's point, are absolute. Inside, the filter stores
 * the deviation from the point, which at_command() reads in place: u − u_op, y − y_op and, for a
 * reading of another C, y − C·x_op are each formed once (detail::formed), before fast-math can
 * regroup them with C·x̂, and the point is added back only where an estimate is read out. So
 * state() and step() return by value about a point, and by const reference without one. The
 * input held for the feedthrough starts at u_op. A `constexpr` design's point is constants of the
 * type, its zeros no code, and a design without one has none.
 *
 * @tparam NX Filter states: the model's, then ND disturbance states
 * @tparam NW Process-noise inputs of the filter's model (columns of G)
 * @tparam NV Measurement-noise inputs (columns of H)
 * @tparam ND Disturbance states among the NX, last (0: none, or a design's d run as states like any other)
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

    constexpr KalmanFilter() = default;

    /**
     * @brief From design::kalman (any scalar): P∞ seeds P, and the design's Q and R are the noise.
     *
     * A design with a disturbance model runs as the absolute filter on [x; d], its ND states the
     * filter's (deduced), or as states like any other on a filter of ND = 0. A failed design does
     * not compile when constant-evaluated; at run time valid() is false and the filter changes
     * nothing. P∞, Q and R are factored in the design's scalar, then converted.
     */
    template<typename U, size_t NDR, auto OP>
        requires(!Store::constant && (ND == 0 || NDR == ND))
    constexpr KalmanFilter(const design::KalmanResult<NX, NU, NY, U, NW, NV, NDR, OP>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : sys(model_of(result)),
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
        start_covariance(result.success ? result.P : Matrix<NX, NX, U>::identity());
    }

    /**
     * @brief From a discrete model, its noise and the initial estimate: `KalmanFilter kf{sys,
     *        {.Q = Q, .R = R}}`
     *
     * @p noise is the KalmanNoise the designs take, sized to the model: @c Q is the
     * covariance added per step on the inputs of G, @c R the covariance of each reading
     * on the inputs of H, so the model's own reading (update(y)) has covariance H R Hᵀ. A model
     * that names no G or H is read as the designs read it, G = I or H = I (the next constructor). A
     * continuous model (Ts not finite and positive), or a P0, a Q or an R that is not positive
     * semidefinite and finite, does not compile when constant-evaluated; at run time valid() is
     * false and the filter changes nothing.
     *
     * @param model Discrete model (Ts > 0)
     * @param noise Process and measurement noise covariances (Q, NW × NW; R, NV × NV)
     * @param x0    Initial estimate x̂₀ (zero by default)
     * @param P0    Initial covariance P₀, positive semidefinite (the identity by default)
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
    }

    /**
     * @brief From a discrete model that names no G or no H (NW or NV of 0), read as the designs read
     *        it (detail::noise_model): noise on every state (G = I) or on every reading
     *        (H = I), so @p noise is NX × NX or NY × NY there, as design::kalman's is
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

    /** @brief The same filter in another scalar: the factors are converted, not refactored. */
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
          model_valid_(other.model_valid_),
          covariance_valid_(other.covariance_valid_) {
        if constexpr (Store::point) {
            point_ = HeldPoint(other.point_.on_model().template as<T>());
        }
    }

    /** @brief Time update with the input applied now (absolute units): x̂ ← A x̂ + B u, P ← A P Aᵀ + G Q Gᵀ on its factor. The updates' feedthrough takes u until the next predict. An invalid filter changes nothing. */
    constexpr void predict(const ColVec<NU, T>& u) {
        if (!valid()) {
            return;
        }
        u_prev_ = u;
        x = (sys.A * x) + (sys.B * deviation(u));
        if constexpr (Store::constant) {
            detail::sqrt_time_update<kTriangularNoise>(S_, sys.A, Store::kGamma);
        } else {
            detail::sqrt_time_update<kTriangularNoise>(S_, sys.A, Gamma_);
        }
    }

    /** @brief Measurement update with the model's own C, D and H R Hᵀ, its innovation kept for innovation(). Refused (last_status()) if the filter is not valid(), H R Hᵀ is not positive semidefinite, C P Cᵀ + H R Hᵀ is singular, or C P Cᵀ is past the scalar's range. */
    constexpr void update(const ColVec<NY, T>& y) {
        if (!valid()) {
            record(false);
            return;
        }
        const auto innovation = [this, y](const ColVec<NX, T>& xhat) { return ColVec<NY, T>(reading(y) - ((sys.C * xhat) + (sys.D * deviation(u_prev_)))); };
        if constexpr (Store::constant) {
            record(on_estimate<true>(innovation, sys.C, Store::kReadingFactor));
        } else {
            record(on_estimate<true>(innovation, sys.C, Lr_));
        }
    }

    /**
     * @brief Measurement update with a linear reading y = C x + v of any size, v ~ N(0, R)
     *
     * @param y Reading (NY2 rows)
     * @param C Output matrix of the reading on the filter's state
     * @param R Covariance of the reading's noise, positive semidefinite: a zero-variance row is a perfect measurement
     *
     * Refused (last_status()), the estimate and the covariance unchanged, if the filter is not
     * valid(), R is not positive semidefinite, C P Cᵀ + R is singular or the reading is not finite.
     */
    template<size_t NY2>
    constexpr void update(const ColVec<NY2, T>& y, const Matrix<NY2, NX, T>& C, const damp::type_identity_t<Matrix<NY2, NY2, T>>& R) {
        correct([&C, dy = reading_of(y, C)](const ColVec<NX, T>& xhat) { return ColVec<NY2, T>(dy - (C * xhat)); }, C, R);
    }

    /**
     * @brief Measurement update with a linear reading y = C x + D u + v of any size, u the input
     *        of the last predict
     *
     * @param y Reading (NY2 rows)
     * @param C Output matrix of the reading on the filter's state
     * @param D Feedthrough of the held input
     * @param R Covariance of the reading's noise, positive semidefinite: a zero-variance row is a perfect measurement
     *
     * Refused (last_status()), the estimate and the covariance unchanged, as update(y, C, R).
     */
    template<size_t NY2>
    constexpr void update(
        const ColVec<NY2, T>&                             y,
        const Matrix<NY2, NX, T>&                         C,
        const Matrix<NY2, NU, T>&                         D,
        const damp::type_identity_t<Matrix<NY2, NY2, T>>& R
    ) {
        correct([this, &C, &D, dy = reading_of(y, C, D)](const ColVec<NX, T>& xhat) { return ColVec<NY2, T>(dy - ((C * xhat) + (D * deviation(u_prev_)))); }, C, R);
    }

    /**
     * @brief Measurement update with a linear reading y = C x + v whose C has zeros and ones known
     *        at compile time: no term for a zero and no multiply for a one in C S
     *
     * @param y Reading (C's rows)
     * @param C Output matrix of the reading on the filter's state, on its pattern
     * @param R Covariance of the reading's noise, positive semidefinite: a zero-variance row is a perfect measurement
     *
     * Refused (last_status()), the estimate and the covariance unchanged, as update(y, C, R).
     */
    template<const auto& Pattern, size_t NY2>
    constexpr void update(const ColVec<NY2, T>& y, const PatternMatrix<Pattern, T>& C, const damp::type_identity_t<Matrix<NY2, NY2, T>>& R) {
        correct([&C, dy = reading_of(y, C)](const ColVec<NX, T>& xhat) { return ColVec<NY2, T>(dy - (C * xhat)); }, C, R);
    }

    /** @brief Measurement update with a linear reading y = C x + D u + v, C on its pattern: update(y, C, R) with the held input's feedthrough. */
    template<const auto& Pattern, size_t NY2>
    constexpr void update(
        const ColVec<NY2, T>&                             y,
        const PatternMatrix<Pattern, T>&                  C,
        const Matrix<NY2, NU, T>&                         D,
        const damp::type_identity_t<Matrix<NY2, NY2, T>>& R
    ) {
        correct([this, &C, &D, dy = reading_of(y, C, D)](const ColVec<NX, T>& xhat) { return ColVec<NY2, T>(dy - ((C * xhat) + (D * deviation(u_prev_)))); }, C, R);
    }

    using Estimate = damp::conditional_t<Store::point, ColVec<NX, T>, const ColVec<NX, T>&>; ///< What step() and state() return: the estimate the filter holds, by const reference, or about an operating point its absolute value, formed on the call

    /**
     * @brief Fused tick: predict with @p u, correct with @p y from the model's own C, D and R,
     *        return the estimate.
     *
     * One call is one complete filter tick (StateEstimator). A reading update(y) refuses skips
     * the correction and the prediction stands; last_status() says so. A filter that is not
     * valid() returns the estimate as it was.
     *
     * @param y Measurement taken now (absolute units)
     * @param u Input applied over the previous interval (absolute units)
     * @return The updated estimate, state(): absolute about an operating point
     */
    constexpr Estimate step(const ColVec<NY, T>& y, const ColVec<NU, T>& u) {
        predict(u);
        update(y);
        return state();
    }

    /** @brief The state estimate x̂, the ND disturbance states last: absolute about an operating point, where it is the stored deviation plus the point, formed on the call. */
    [[nodiscard]] constexpr Estimate state() const { return absolute(x); }

    /**
     * @brief The estimate as the filter stores it, read in place: a deviation from the operating
     *        point about one, x̂ itself otherwise
     *
     * The one name the stored deviation is read under, as FixedGainObserver::at_command(): for a
     * law that runs on the deviation. User code reads state() and state_estimate(), absolute.
     */
    [[nodiscard]] constexpr const ColVec<NX, T>& at_command() const { return x; }

    /** @brief The estimate of the model's x: the state before the ND disturbance states (all of it when ND = 0), absolute about an operating point. */
    [[nodiscard]] constexpr ColVec<NXE, T> state_estimate() const {
        if constexpr (Store::point) {
            return detail::plus_column(detail::leading<NXE>(x), point_.x);
        } else {
            return detail::leading<NXE>(x);
        }
    }

    static constexpr size_t NXP = Store::plant.states; ///< The plant's states, of the plant the operating point is of (0 without a point)
    static constexpr size_t NUP = Store::plant.inputs; ///< The plant's inputs

    /**
     * @brief The operating point the filter runs about, the plant's: x_op on the plant's states,
     *        u_op on its inputs, and y_op
     *
     * The point the design took and set_operating_point takes, whatever the filter's model adds to
     * the plant (input delay states, a late reading's): the filter holds it on its model, u_op in
     * each input delay state and y_op in each late reading's.
     */
    [[nodiscard]] constexpr design::OperatingPoint<NXP, NUP, NY, T> operating_point() const
        requires Store::point
    {
        return detail::plant_point<NXP, NUP>(point_.on_model());
    }

    /**
     * @brief Move the operating point to @p op, the plant's (any scalar): the readings and inputs
     *        the filter takes from then on are about it, and the estimate and its covariance stay
     *        where they are (the stored deviation moves by the point's change)
     *
     * @p op is the point the design took, the plant's x, u and y, as design::linearize and
     * design::trim hold it and operating_point() returns it: the filter places it on its own model
     * (u_op in each input delay state, y_op in each late reading's, detail::filter_point). .x or
     * .u left out is 0; the filter reads the point's y, its readings' offset, so one without .y
     * does not compile, and neither does a .x or a .u of another size than the plant's.
     *
     * Refused (false, nothing changed) for an entry that is not finite. Absent on a `constexpr`
     * design's Law<kRes, T>::Recursive, whose point is a constant of the type, and on a design
     * without a point.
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
            point_ = HeldPoint(p);
            return true;
        }
    }

    /** @brief The estimated disturbance d̂, the last ND states; no entries when ND = 0. */
    [[nodiscard]] constexpr ColVec<ND, T> disturbance_estimate() const {
        ColVec<ND, T> d{};
        for (size_t i = 0; i < ND; ++i) {
            d[i] = x[NXE + i];
        }
        return d;
    }

    /** @brief What the last measurement update did: taken, or refused (the estimate and the covariance unchanged, step() going on with the prediction). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief The innovation y − C x̂ − D u of the last update(y) taken, the model's own reading: as it was across a refused one and a reading of another C (update(y, C, R)), 0 before the first. */
    [[nodiscard]] constexpr const ColVec<NY, T>& innovation() const { return innov_; }

    /**
     * @brief True when the filter runs: built from a successful design, or from a discrete model
     *        whose noise factors, with a P₀ that factors (the last reset(x0, P0)'s, if any). An
     *        invalid filter changes nothing: predict holds the estimate, every update is refused.
     */
    [[nodiscard]] constexpr bool valid() const { return model_valid_ && covariance_valid_; }

    /** @brief The running error covariance P = S Sᵀ, formed from the factor on each call: exactly symmetric, rounded to eps·‖P‖. */
    [[nodiscard]] constexpr Matrix<NX, NX, T> covariance() const { return detail::covariance_of_factor(S_); }

    /** @brief The factor S the filter carries, P = S Sᵀ: lower triangular with a non-negative diagonal, and a zero row for a state known exactly. */
    [[nodiscard]] constexpr const Matrix<NX, NX, T>& covariance_factor() const { return S_; }

    /** @brief The filter's model. */
    [[nodiscard]] constexpr const StateSpace<NX, NU, NY, T, NW, NV>& model() const {
        if constexpr (Store::constant) {
            return Store::model;
        } else {
            return sys;
        }
    }

    /** @brief Process-noise covariance Q. */
    [[nodiscard]] constexpr const Matrix<NW, NW, T>& process_noise_covariance() const {
        if constexpr (Store::constant) {
            return Store::process_noise;
        } else {
            return Q_;
        }
    }

    /** @brief Measurement-noise covariance R of the model's own reading, on the inputs of H. */
    [[nodiscard]] constexpr const Matrix<NV, NV, T>& measurement_noise_covariance() const {
        if constexpr (Store::constant) {
            return Store::reading_noise;
        } else {
            return R_;
        }
    }

    /** @brief Overwrite the estimate with @p x_new, as state() reports it (absolute about an operating point), between updates (a clamp to a physical bound, an angle wrap); P and the held input are kept. */
    constexpr void set_state(const ColVec<NX, T>& x_new) { x = stored(x_new); }

    /** @brief Forget the applied input (the point's u about one, as before any predict) and the last status; the estimate and its covariance are left in place. */
    constexpr void reset() {
        u_prev_ = start_input();
        last_status_ = UpdateStatus::ok;
    }

    /**
     * @brief Replace the estimate, @p x0 (absolute about an operating point, as state_estimate()
     *        and disturbance_estimate() report it), and its covariance, and forget the applied
     *        input and the innovation. Q and R stay.
     *
     * @p P0 is factored here and may be singular. One that is not positive semidefinite or not
     * finite does not compile when constant-evaluated; at run time the covariance becomes the
     * identity and valid() is false until a reset with one that factors.
     */
    constexpr void reset(const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0) {
        x = stored(x0);
        start_covariance(P0);
        u_prev_ = start_input();
        innov_ = ColVec<NY, T>{};
        last_status_ = UpdateStatus::ok;
    }

private:
    template<size_t, size_t, size_t, typename, size_t, size_t, size_t, typename>
    friend struct KalmanFilter;

    static constexpr bool kTriangularNoise = detail::noise_factor_is_triangular<NX, NW>; ///< Whether Γ is lower triangular (NW ≥ NX) or the dense G Q½

    using HeldPoint = detail::HeldFilterPoint<Store, NXE, NU, NY, T>;                    ///< The operating point as the store holds it: members, or constants of the type whose zeros are no code
    using Point = detail::maybe<Store::point, HeldPoint, detail::OffSlot::kalman_point>; ///< The operating point, where the design took one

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
    [[nodiscard]] constexpr ColVec<NY2, T> reading_of(const ColVec<NY2, T>& y, const CMatrix& C) const {
        if constexpr (Store::point) {
            return detail::formed(ColVec<NY2, T>(y - (C * absolute(ColVec<NX, T>{}))));
        } else {
            static_cast<void>(C);
            return y;
        }
    }

    /** @brief A reading @p y of another C and D, y = C·x + D·u + v in absolute units, in the model's units: less C·x_op + D·u_op about an operating point, as reading_of(y, C). */
    template<size_t NY2, typename CMatrix>
    [[nodiscard]] constexpr ColVec<NY2, T> reading_of(const ColVec<NY2, T>& y, const CMatrix& C, const Matrix<NY2, NU, T>& D) const {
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
    [[nodiscard]] constexpr ColVec<NX, T> stored(const ColVec<NX, T>& x_abs) const {
        ColVec<NX, T> out = x_abs;
        if constexpr (Store::point) {
            for (size_t i = 0; i < NXE; ++i) {
                out(i) -= point_.x(i, 0);
            }
        }
        return out;
    }

    /** @brief The input held before any predict: the operating point's u about one, so its deviation is 0. */
    [[nodiscard]] constexpr ColVec<NU, T> start_input() const {
        if constexpr (Store::point) {
            return detail::plus_column(ColVec<NU, T>{}, point_.u);
        } else {
            return ColVec<NU, T>{};
        }
    }

    /** @brief start_input() of a constant store, the held input's initializer. */
    [[nodiscard]] static constexpr ColVec<NU, T> initial_input() {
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

    /** @brief The factor at construction: of the design's steady state on constants, else zeros until a constructor sets it. */
    [[nodiscard]] static constexpr Matrix<NX, NX, T> initial_factor() {
        if constexpr (Store::constant) {
            return Store::initial_factor;
        } else {
            return {};
        }
    }

    /**
     * @brief Whether a model and its noise run: a successful design (@p success, or a model) on a
     *        Ts finite and positive, with a finite G and a Q, an R and an H R Hᵀ that factor.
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
        const bool factors = mat::all_of(model.G, finite) && detail::factorable_covariance(Q) && detail::factorable_covariance(R)
                          && detail::factorable_covariance(quadratic_form(model.H, R));
        const bool ok = success && discrete && factors;
        if (!ok && damp::is_constant_evaluated()) {
            // constant-evaluated (constinit / constexpr): a failed design, a continuous model or a noise that is not a covariance does not compile
            detail::refuse_failed_design(!success ? status : (discrete ? design::DesignStatus::bad_weights : design::DesignStatus::invalid_sample_time));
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
        covariance_valid_ = detail::semidefinite_factor(P, S);
        if (!covariance_valid_) {
            S = detail::covariance_factor_or_identity(P); // the identity at run time; a refusal when constant-evaluated
        }
        S_ = S.template as<T>();
    }

    /** @brief The update with the innovation @p innovation(x̂), output matrix C (dense or on its pattern) and reading covariance R, factored here. */
    template<typename Innovation, typename CMatrix, size_t NYS>
    constexpr void correct(Innovation innovation, const CMatrix& C, const Matrix<NYS, NYS, T>& R) {
        if (!valid()) {
            record(false);
            return;
        }
        record(on_estimate<false>(innovation, C, detail::reading_noise_factor(R))); // an R that is not a covariance: fail closed
    }

    /**
     * @brief Carlson's update (detail::sqrt_measurement_update) with the innovation
     *        @p innovation(x̂), C dense or on its pattern and the reading's noise factor, on one
     *        stored x̂ (detail::correct_estimate): every update of the filter runs through here
     *
     * @tparam Keep The model's own reading: its innovation is kept for innovation() when taken
     */
    template<bool Keep, typename Innovation, typename CMatrix, size_t NYS>
    [[nodiscard]] constexpr bool on_estimate(Innovation innovation, const CMatrix& C, const detail::ReadingNoiseFactor<NYS, T>& noise) {
        return detail::correct_estimate(x, [this, innovation, &C, &noise](ColVec<NX, T>& xhat) {
            const ColVec<NYS, T> nu = innovation(xhat);
            const bool           taken = detail::sqrt_measurement_update(S_, xhat, nu, C, noise);
            if constexpr (Keep) {
                if (taken) {
                    innov_ = nu; // a refused reading leaves the last one
                }
            }
            return taken;
        });
    }

    /** @brief Keep an update's outcome for last_status(). */
    constexpr void record(bool taken) { last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused; }

    [[no_unique_address]] Store::Model         sys{};                          ///< The filter's model
    ColVec<NX, T>                              x{};                            ///< Estimate as stored: a deviation from the operating point about one
    ColVec<NU, T>                              u_prev_{initial_input()};       ///< The input the plant holds, for the feedthrough
    ColVec<NY, T>                              innov_{};                       ///< The innovation of the last update(y) taken, the model's own reading
    Matrix<NX, NX, T>                          S_{initial_factor()};           ///< Lower-triangular factor of the error covariance, P = S Sᵀ
    [[no_unique_address]] Store::ProcessNoise  Q_{};                           ///< Process noise covariance
    [[no_unique_address]] Store::ReadingNoise  R_{};                           ///< Measurement noise covariance of the model's own reading
    [[no_unique_address]] Store::ProcessFactor Gamma_{};                       ///< Γ, Γ Γᵀ = G Q Gᵀ, factored once
    [[no_unique_address]] Store::ReadingFactor Lr_{};                          ///< H R Hᵀ factored once; not valid when it is not a covariance, and update(y) then refuses
    UpdateStatus                               last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    bool                                       model_valid_{Store::constant};  ///< Built from a successful design, or a discrete model whose noise factors; a constant store does not compile otherwise
    bool                                       covariance_valid_{true};        ///< P₀, at construction or the last reset(x0, P0), factored
    [[no_unique_address]] Point                point_{};                       ///< The operating point the deviations are about (a design that took one)
};

/** @brief Deduce the filter from its design, keeping the result's scalar and its operating point: KalmanFilter kf{res.as<float>()}. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND, auto OP>
KalmanFilter(const design::KalmanResult<NX, NU, NY, T, NW, NV, ND, OP>&) -> KalmanFilter<NX, NU, NY, T, NW, NV, ND, detail::HeldKalman<NX, NU, NY, T, NW, NV, OP>>;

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
