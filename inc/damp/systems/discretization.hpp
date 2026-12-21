// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file discretization.hpp
 * @brief Discretizes a plant (c2d), resamples a discrete one (d2d), or converts one back to continuous time (d2c), with input and output delays as delay states and Tustin pre-warping.
 *
 * A design samples a continuous plant itself: give it the plant and `kTs`,
 * `design::state_feedback(plant, kTs, …)`, and it discretizes the plant, its cost, its noise, and its
 * delays together and exactly. Call `discretize` yourself for the sampled model: to check its
 * poles, to simulate it in a SIL, or to design on a discrete model with a weight on the delay
 * states.
 *
 * @par Example
 * @code
 * // A DC motor's speed: x = [current, speed], u = voltage, y = speed
 * constexpr double     kTs = 0.001; // [s]
 * constexpr StateSpace motor{.A = {{-200.0, -2.0}, {50.0, -1.0}}, .B = {{100.0}, {0.0}}, .C = {{0.0, 1.0}}};
 * constexpr auto       sampled = discretize(motor, kTs); // ZOH: exact for a voltage held over each period
 * static_assert(sampled.success);
 * constexpr auto tustin = discretize(motor, kTs, DiscretizationMethod::Tustin);
 * constexpr auto slower = resample(*sampled, 4.0 * kTs); // the same motor sampled at 4 ms
 * constexpr auto back = undiscretize(*sampled);           // the motor again, to rounding
 * @endcode
 *
 * Which call for which job:
 * - `discretize(sys, kTs)`: the continuous plant held over each period (ZOH), exact for a command
 *   from a DAC or a PWM; `DiscretizationMethod::Tustin` maps a continuous filter or compensator
 *   and keeps its stability, pre-warped to be exact at one frequency; `ForwardEuler` only for a
 *   comparison with a hand-written Euler step.
 * - `discretize(sys, kTs, design::InputDelay<N>{θ})` and `design::OutputDelay`: the plant with a
 *   dead time, as delay states, exact for a held command, with no Padé approximation.
 * - `resample(sys, Ts)`: a discrete model at another rate, such as an identified one.
 * - `undiscretize(sys)`: the continuous model a discrete one samples (d2c), to read its physical
 *   rates or to design at another rate.
 * - `upsample<L>(sys)`, `fractional_delay<N>(θ, Ts)`: a model at L times the rate, and an all-pass
 *   delay of a fraction of a sample.
 *
 * `discretize`, `resample`, and `undiscretize` return a `DiscretizationResult`, which reads like an optional (`*r`, `r->A`, `if (r)`) and
 * says in `status` why a model was refused.
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin et al., 2015), Chapter 8
 * @note Compare with MATLAB®'s c2d, d2d, d2c, upsample, and thiran.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/delay_split.hpp" // DelaySplit, split_delay
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

namespace damp {

/**
 * @brief Names the map from a continuous model to a discrete one: ZOH, Tustin, or forward Euler.
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin et al., 2015), Chapter 8
 */
enum class DiscretizationMethod {
    ForwardEuler, ///< Explicit Euler: Ad = I + ATs (first-order, simple, low overhead)
    ZOH,          ///< Zero-Order Hold: Ad = e^(ATs), exact for piecewise-constant inputs
    Tustin,       ///< Bilinear transform: s → (2/Ts)(z−1)/(z+1), preserves stability; pre-warp with discretize's last argument
};

/**
 * @brief Holds a discretized, resampled, or undiscretized model with its status, and reads like an optional.
 *
 * `*r`, `r->A`, `r.value()`, `r.has_value()`, and `if (r)` read it as they read a
 * @c damp::optional, so code that needs only the model is unchanged; @c status names the cause
 * when the model is refused. A refused result holds the zero model: `*r` returns it, and
 * @c value() does not compile when constant-evaluated and returns the zero model at run time,
 * as Damp's optional does: nothing faults.
 *
 * @tparam NX Number of states
 * @tparam NU Number of inputs
 * @tparam NY Number of outputs
 * @tparam T  Scalar type
 * @tparam NW Number of process-noise inputs
 * @tparam NV Number of measurement-noise inputs
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
struct [[nodiscard]] DiscretizationResult {
    using value_type = StateSpace<NX, NU, NY, T, NW, NV>; ///< The model type, as std::optional::value_type

    value_type sys{}; ///< The model (zero when refused)

    bool                 success{false};                              ///< status == DesignStatus::ok
    design::DesignStatus status{design::DesignStatus::not_converged}; ///< ok, or why the model was refused

    template<typename U>
    constexpr DiscretizationResult<NX, NU, NY, U, NW, NV> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief True when the model was produced (success). */
    [[nodiscard]] constexpr bool has_value() const { return success; }

    /** @brief Contextual test, as std::optional: `if (r)`, `!r`, `r && …`. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The model (the zero model when refused). */
    [[nodiscard]] constexpr const value_type& operator*() const { return sys; }

    /** @brief The model (the zero model when refused). */
    [[nodiscard]] constexpr value_type& operator*() { return sys; }

    /** @brief Member access to the model: `r->A`. */
    [[nodiscard]] constexpr const value_type* operator->() const { return &sys; }

    /** @brief Member access to the model: `r->A`. */
    [[nodiscard]] constexpr value_type* operator->() { return &sys; }

    /** @brief The model; a failed result does not compile when constant-evaluated, and is the zero model at run time. */
    [[nodiscard]] constexpr const value_type& value() const {
        if (!success) {
            detail::refuse_failed_design(status); // constant-evaluated: does not compile, naming the status
        }
        return sys;
    }

    /** @brief The model; a failed result does not compile when constant-evaluated, and is the zero model at run time. */
    [[nodiscard]] constexpr value_type& value() {
        if (!success) {
            detail::refuse_failed_design(status); // constant-evaluated: does not compile, naming the status
        }
        return sys;
    }
};

namespace detail {

/** @brief A successful DiscretizationResult holding @p sys. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr DiscretizationResult<NX, NU, NY, T, NW, NV> discretized(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    return DiscretizationResult<NX, NU, NY, T, NW, NV>{sys, true, design::DesignStatus::ok};
}

/**
 * @brief True when every entry of A, B, and G is finite and below the overflow bound.
 *
 * damp::exp saturates at the largest finite value instead of returning ∞, so an exponential
 * that overflowed holds that value; it counts as not finite here.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr bool finite_dynamics(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    const auto finite = [](T v) { return damp::isfinite(v) && damp::abs(v) < damp::numeric_limits<T>::max(); };
    return mat::all_of(sys.A, finite) && mat::all_of(sys.B, finite) && mat::all_of(sys.G, finite);
}

/**
 * @brief Whether a sampled @p sys holds no overflow: its dynamics finite and below the overflow
 *        bound (finite_dynamics, as a saturated exponential is), and C, D, and H finite.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr bool unsaturated_model(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    const auto finite = [](T v) { return damp::isfinite(v); };
    return finite_dynamics(sys) && mat::all_of(sys.C, finite) && mat::all_of(sys.D, finite) && mat::all_of(sys.H, finite);
}

/**
 * @brief Discretize using Forward Euler (explicit Euler)
 *
 *     A_d = I + ATs,  B_d = BTs,  C_d = C,  D_d = D
 *
 * First-order approximation of the matrix exponential. Simple and fast but
 * only accurate when ‖A‖·Ts ≪ 1. Does not preserve stability for stiff systems.
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin et al., 2015), §8.3
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
[[nodiscard]] constexpr StateSpace<NX, NU, NY, T, NW, NV> discretize_forward_euler_impl(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        sampling_time
) {
    // A_d = I + A·Ts, B_d = B·Ts; C/D unchanged. Scale G like B when NW > 0.
    return StateSpace{
        .A = Matrix<NX, NX, T>::identity() + (sys.A * sampling_time),
        .B = sys.B * sampling_time,
        .C = sys.C,
        .D = sys.D,
        .G = sys.G * sampling_time,
        .H = sys.H,
        .Ts = sampling_time,
    };
}

/** @brief Copy the NX × NC block of M starting at column c0 (rows 0 … NX−1). */
template<size_t NX, size_t NC, size_t N, typename T>
constexpr Matrix<NX, NC, T> leading_rows_block(const Matrix<N, N, T>& M, size_t c0) {
    Matrix<NX, NC, T> out{};
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NC; ++j) {
            out(i, j) = M(i, c0 + j);
        }
    }
    return out;
}

/**
 * @brief Discretize using Zero-Order Hold (ZOH)
 *
 *     A_d = e^(ATs)
 *     B_d = ∫₀^{Ts} e^{Aτ} B dτ
 *     G_d = ∫₀^{Ts} e^{Aτ} G dτ   (same map as B; process-noise input)
 *
 * Exact discretization assuming piecewise-constant input between samples. All
 * three come from one exponential of the augmented matrix (Van Loan, 1978):
 * @f[
 *   \exp\left(\begin{bmatrix} A & B & G \\ 0 & 0 & 0 \end{bmatrix} T_s\right)
 *   = \begin{bmatrix} A_d & B_d & G_d \\ 0 & I & 0 \\ 0 & 0 & I \end{bmatrix}.
 * @f]
 * Unlike @f$ A^{-1}(e^{AT_s} - I)B @f$ this has no cancellation when @f$ A @f$ is
 * singular or nearly so (integrators, very slow modes).
 *
 * @note Compare with MATLAB®'s c2d(sys, Ts, 'zoh').
 * @see "Computing integrals involving the matrix exponential" (Van Loan, 1978)
 * @see "Feedback Control of Dynamic Systems" (Franklin et al., 2015), §8.3
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
[[nodiscard]] constexpr damp::optional<StateSpace<NX, NU, NY, T, NW, NV>> discretize_zoh_impl(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        sampling_time
) {
    constexpr size_t N = NX + NU + NW;
    Matrix<N, N, T>  M{};
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            M(i, j) = sys.A(i, j) * sampling_time;
        }
        for (size_t j = 0; j < NU; ++j) {
            M(i, NX + j) = sys.B(i, j) * sampling_time;
        }
        for (size_t j = 0; j < NW; ++j) {
            M(i, NX + NU + j) = sys.G(i, j) * sampling_time;
        }
    }
    const auto E = mat::expm(M);
    if (!E) {
        return damp::nullopt;
    }

    return StateSpace{
        .A = leading_rows_block<NX, NX>(*E, 0),
        .B = leading_rows_block<NX, NU>(*E, NX),
        .C = sys.C,
        .D = sys.D,
        .G = leading_rows_block<NX, NW>(*E, NX + NU),
        .H = sys.H,
        .Ts = sampling_time,
    };
}

/**
 * @brief The period the bilinear map runs its formulas on: @p sampling_time, or 2·tan(ω₀Ts/2)/ω₀
 *        pre-warped at @p prewarp_frequency ω₀ > 0.
 * @return The period, or nullopt for ω₀ negative or not finite, or ω₀Ts ≥ π, where tan has no finite value
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<T> tustin_period(T sampling_time, T prewarp_frequency) {
    if (!damp::finite_non_negative(prewarp_frequency)) {
        return damp::nullopt;
    }
    if (prewarp_frequency == T{0}) {
        return sampling_time;
    }
    const T half_angle = prewarp_frequency * sampling_time / T{2};
    if (!(half_angle < damp::numbers::pi_v<T> / T{2})) {
        return damp::nullopt; // at or past Nyquist
    }
    return T{2} * damp::tan(half_angle) / prewarp_frequency;
}

/**
 * @brief Discretize a continuous-time state-space system using Tustin method
 *
 * Tustin (Bilinear Transform) implementation
 *    Maps: s → (2/Ts) · (z − 1) / (z + 1)
 *
 *    The bilinear map compresses the frequency axis: the discrete response at ω is
 *    the continuous one at (2/Ts)·tan(ωTs/2). With @p prewarp_frequency ω₀ > 0 the map
 *    is s → (ω₀ / tan(ω₀Ts/2)) · (z − 1)/(z + 1) instead, which makes the two responses
 *    agree exactly at ω₀ (a notch, a resonance, a crossover) at the cost of a little
 *    more warping elsewhere. That is the plain map with 2/Ts replaced, so it runs the
 *    same formulas with the effective period Ts' = 2·tan(ω₀Ts/2)/ω₀; the result still
 *    carries the true Ts. ω₀Ts must be below π (the Nyquist rate).
 *
 *    Let L = (I − A·Ts/2). All results are computed via LU solve
 *    against L rather than forming L⁻¹ explicitly:
 *      A_d:  solve L · A_d = (I + A·Ts/2)
 *      B_d:  solve L · X = B,  then B_d = Ts · X
 *      C_d:  solve Lᵀ · X = Cᵀ, then C_d = Xᵀ
 *      D_d = D + (Ts/2) · C_d · B
 *
 *    The bilinear image also has a w → y feedthrough (Ts/2)·C·L⁻¹·G; the (G, H) noise split
 *    has no slot for it, so it is dropped.
 *
 * @note Compare with MATLAB®'s c2d(sys, Ts, c2dOptions('Method', 'tustin', 'PrewarpFrequency', w0)).
 * @see "Feedback Control of Dynamic Systems" (Franklin et al., 2015), §8.6
 * @see "Discrete-Time Signal Processing" (Oppenheim & Schafer, 2010), §7.3 (bilinear transform, frequency warping)
 *
 * @param sys               Continuous-time state-space model
 * @param sampling_time     Desired sampling period for discrete system
 * @param prewarp_frequency [rad/s] frequency at which the discrete response must match; 0 for none
 * @return Discretized state-space system; refused with DesignStatus::singular if L is singular,
 *         DesignStatus::invalid_parameter if ω₀ is negative or not finite, or ω₀Ts ≥ π
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr DiscretizationResult<NX, NU, NY, T, NW, NV> discretize_tustin_impl(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        sampling_time,
    T                                        prewarp_frequency = T{0}
) {
    using Result = DiscretizationResult<NX, NU, NY, T, NW, NV>;
    const auto period = tustin_period(sampling_time, prewarp_frequency);
    if (!period) {
        return refused<Result>(design::DesignStatus::invalid_parameter);
    }
    const T      ts_eff = *period;
    const T      ts_half = ts_eff / T{2};
    const Matrix I = Matrix<NX, NX, T>::identity();
    const Matrix L = I - sys.A * ts_half;
    const auto   L_lu = mat::lu_decomposition(L); // once, for A_d, B_d, and G_d
    if (!L_lu) {
        return refused<Result>(design::DesignStatus::singular);
    }

    // A_d: solve L · A_d = (I + A·Ts/2)
    const auto A_d_opt = mat::detail::lu_solved(*L_lu, I + sys.A * ts_half);
    if (!A_d_opt) {
        return refused<Result>(design::DesignStatus::singular);
    }
    const Matrix A_d = A_d_opt.value();

    // B_d: solve L · X = B, then B_d = Ts · X
    const auto B_d_opt = mat::detail::lu_solved(*L_lu, sys.B);
    if (!B_d_opt) {
        return refused<Result>(design::DesignStatus::singular);
    }
    const Matrix B_d = B_d_opt.value() * ts_eff;

    // C_d = C · L⁻¹ → solve Lᵀ · X = Cᵀ, then C_d = Xᵀ
    const auto C_d_t_opt = mat::lu_solve(L.transpose(), sys.C.transpose());
    if (!C_d_t_opt) {
        return refused<Result>(design::DesignStatus::singular);
    }
    const Matrix C_d = C_d_t_opt.value().transpose();

    // D_d = D + (Ts/2) · C_d · B
    const Matrix D_d = sys.D + C_d * sys.B * ts_half;

    // G_d: same map as B
    const auto G_d_opt = mat::detail::lu_solved(*L_lu, sys.G);
    if (!G_d_opt) {
        return refused<Result>(design::DesignStatus::singular);
    }
    const Matrix G_d = G_d_opt.value() * ts_eff;
    const Matrix H_d = sys.H;

    return discretized(StateSpace{A_d, B_d, C_d, D_d, G_d, H_d, sampling_time});
}

} // namespace detail

/**
 * @brief Discretizes a continuous model at a sample time, by ZOH (the default), Tustin, or forward Euler.
 *
 * Converts @f$ \dot x = Ax + Bu @f$ to @f$ x[k+1] = A_d x[k] + B_d u[k] @f$.
 * A model already discrete at @p sampling_time is returned unchanged; `resample` changes the
 * rate of a discrete model.
 *
 * @code
 * constexpr double     kTs = 0.01; // [s]
 * constexpr StateSpace plant{.A = {{0.0, 1.0}, {-4.0, -0.4}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
 * constexpr auto       zoh = discretize(plant, kTs);
 * constexpr auto       warped = discretize(plant, kTs, DiscretizationMethod::Tustin, 2.0); // exact at 2 rad/s
 * @endcode
 *
 * Tustin warps the frequency axis: @p prewarp_frequency ω₀ > 0 makes the discrete response exact
 * at ω₀. The other methods ignore it.
 *
 * @par Errors
 * - `invalid_sample_time`: @p sampling_time is not finite and positive, or @p sys is discrete at
 *   another sample time, or its Ts is negative or not finite.
 * - `non_finite_model`: an entry of the model is not finite.
 * - `singular`: Tustin's bilinear factor @f$ I - A T_s/2 @f$ is singular. There is no silent
 *   fallback to ZOH.
 * - `invalid_parameter`: ω₀ is negative or not finite, or ω₀Ts ≥ π.
 * - `not_converged`: the discrete model overflows, an unstable mode growing past the range of T
 *   within one period.
 *
 * @note Compare with MATLAB®'s c2d(sys, Ts, method) and c2dOptions('PrewarpFrequency', w0).
 * @see "Feedback Control of Dynamic Systems" (Franklin et al., 2015), Chapter 8
 *
 * @param sys               Continuous-time state-space model (@c Ts = 0)
 * @param sampling_time     Desired sampling period [s], finite and positive
 * @param method            Discretization method (ForwardEuler, ZOH, or Tustin)
 * @param prewarp_frequency [rad/s] Tustin pre-warp frequency; 0 (default) for the plain bilinear map
 * @return The discrete model and its status, read like an optional (`*r`, `r->A`, `if (r)`)
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr DiscretizationResult<NX, NU, NY, T, NW, NV> discretize(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        sampling_time,
    DiscretizationMethod                     method = DiscretizationMethod::ZOH,
    T                                        prewarp_frequency = T{0}
) {
    using Result = DiscretizationResult<NX, NU, NY, T, NW, NV>;
    using design::DesignStatus;
    if (!damp::finite_positive(sampling_time)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    // Finiteness first: under -ffast-math a NaN can compare equal to 0, and the compiler may then fold the test.
    if (!damp::isfinite(sys.Ts) || sys.Ts != T{0}) {
        if (detail::same_sample_time(sys.Ts, sampling_time)) {
            return detail::discretized(sys); // already discrete at this rate
        }
        return detail::refused<Result>(DesignStatus::invalid_sample_time); // another rate: resample, not discretize
    }
    if (!detail::unsaturated_model(sys)) {
        return detail::refused<Result>(DesignStatus::non_finite_model);
    }

    const auto checked = [](const Result& r) {
        if (r && !detail::unsaturated_model(*r)) {
            return detail::refused<Result>(DesignStatus::not_converged); // overflowed within one period: Tustin forms C and D too
        }
        return r;
    };
    switch (method) {
        case DiscretizationMethod::ForwardEuler:
            return checked(detail::discretized(detail::discretize_forward_euler_impl(sys, sampling_time)));
        case DiscretizationMethod::ZOH: {
            const auto d = detail::discretize_zoh_impl(sys, sampling_time);
            if (!d) {
                return detail::refused<Result>(DesignStatus::not_converged); // the exponential overflowed
            }
            return checked(detail::discretized(*d));
        }
        case DiscretizationMethod::Tustin:
            return checked(detail::discretize_tustin_impl(sys, sampling_time, prewarp_frequency));
    }
    return detail::refused<Result>(DesignStatus::invalid_parameter); // not a DiscretizationMethod
}

// ---- Resampling a discrete model --------------------------------------------------------

/**
 * @brief Resamples a model discretized by ZOH at a new sample time (d2d).
 *
 * A model discretized by ZOH at @f$ T_s @f$ is the exponential of its continuous parent,
 * @f$ M = \exp\!\left(\left[\begin{smallmatrix} A_c & B_c \\ 0 & 0 \end{smallmatrix}\right] T_s\right)
 *   = \left[\begin{smallmatrix} A & B \\ 0 & I \end{smallmatrix}\right] @f$,
 * so the same plant held at @f$ T_s' @f$ is @f$ M^{T_s'/T_s} @f$. An integer ratio (slower
 * rate) is a plain matrix power and always exists. Any other ratio goes through the principal
 * logarithm (the d2c step), which needs A free of eigenvalues on the closed negative real
 * axis: a mode at z ≤ 0 has no continuous parent, and is refused. The noise input G is
 * resampled with B (held, as in discretize); C, D, and H do not depend on the rate.
 *
 * @note Compare with MATLAB®'s d2d(sys, Ts) (ZOH method); matlab::d2d is the alias.
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978)
 * @see "Functions of Matrices: Theory and Computation" (Higham, 2008), §11 (logarithm)
 *
 * @par Errors
 * - `invalid_sample_time`: @p sys is not discrete, or the new sample time is not finite and
 *   positive.
 * - `non_finite_model`: an entry of the model is not finite.
 * - `not_converged`: a ratio that is not a whole number has no real logarithm: the matrix
 *   logarithm fails or does not reach a finite real parent.
 *
 * @param sys            Discrete model (Ts > 0), discretized by ZOH
 * @param sampling_time  New sample time [s], finite and positive
 * @return The model at the new rate and its status, read like an optional (`*r`, `r->A`, `if (r)`)
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr DiscretizationResult<NX, NU, NY, T, NW, NV> resample(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    damp::type_identity_t<T>                 sampling_time
) {
    using Result = DiscretizationResult<NX, NU, NY, T, NW, NV>;
    if (!finite_positive(sys.Ts) || !finite_positive(sampling_time)) {
        return detail::refused<Result>(design::DesignStatus::invalid_sample_time);
    }
    if (!detail::unsaturated_model(sys)) {
        return detail::refused<Result>(design::DesignStatus::non_finite_model);
    }
    constexpr size_t N = NX + NU + NW;
    Matrix<N, N, T>  M = Matrix<N, N, T>::identity();
    mat::block<NX, NX>(M, 0, 0) = sys.A;
    mat::block<NX, NU>(M, 0, NX) = sys.B;
    mat::block<NX, NW>(M, 0, NX + NU) = sys.G;

    //! An integer ratio is a power of M; anything else needs log(M).
    const T    ratio = sampling_time / sys.Ts;
    const T    whole = damp::floor(ratio + static_cast<T>(0.5));
    const T    tol = T{16} * eps<T>() * damp::max(T{1}, ratio);
    const bool integer = whole >= T{1} && whole < static_cast<T>(1 << 20) && damp::abs(ratio - whole) <= tol;
    const auto E = integer ? mat::pow(M, static_cast<int>(whole)) : mat::pow(M, ratio);
    if (!E) {
        return detail::refused<Result>(design::DesignStatus::not_converged);
    }
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < N; ++j) {
            if (!damp::isfinite((*E)(i, j))) {
                return detail::refused<Result>(design::DesignStatus::not_converged); // the logarithm did not converge to a real parent
            }
        }
    }
    return detail::discretized(StateSpace{
        .A = detail::leading_rows_block<NX, NX>(*E, 0),
        .B = detail::leading_rows_block<NX, NU>(*E, NX),
        .C = sys.C,
        .D = sys.D,
        .G = detail::leading_rows_block<NX, NW>(*E, NX + NU),
        .H = sys.H,
        .Ts = sampling_time,
    });
}

// ---- Back to continuous time ------------------------------------------------------------

namespace detail {

/** @brief The continuous model whose forward Euler step at sys.Ts is @p sys: A = (A_d − I)/Ts, B = B_d/Ts, G = G_d/Ts. */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr StateSpace<NX, NU, NY, T, NW, NV> undiscretize_forward_euler_impl(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    const T rate = T{1} / sys.Ts;
    return StateSpace{
        .A = (sys.A - Matrix<NX, NX, T>::identity()) * rate,
        .B = sys.B * rate,
        .C = sys.C,
        .D = sys.D,
        .G = sys.G * rate,
        .H = sys.H,
        .Ts = T{0},
    };
}

/**
 * @brief The continuous model whose ZOH discretization at sys.Ts is @p sys: the principal logarithm of
 *        [A_d B_d G_d; 0 I 0; 0 0 I], divided by Ts, holds A, B, and G in its first rows.
 * @return The model, or nullopt when the logarithm fails (an eigenvalue of A_d on the closed negative
 *         real axis, which has no real logarithm, or a Schur form that does not converge)
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr damp::optional<StateSpace<NX, NU, NY, T, NW, NV>> undiscretize_zoh_impl(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    constexpr size_t N = NX + NU + NW;
    Matrix<N, N, T>  M = Matrix<N, N, T>::identity();
    mat::block<NX, NX>(M, 0, 0) = sys.A;
    mat::block<NX, NU>(M, 0, NX) = sys.B;
    mat::block<NX, NW>(M, 0, NX + NU) = sys.G;
    const auto L = mat::log(M);
    if (!L) {
        return damp::nullopt;
    }
    const T rate = T{1} / sys.Ts;
    return StateSpace{
        .A = leading_rows_block<NX, NX>(*L, 0) * rate,
        .B = leading_rows_block<NX, NU>(*L, NX) * rate,
        .C = sys.C,
        .D = sys.D,
        .G = leading_rows_block<NX, NW>(*L, NX + NU) * rate,
        .H = sys.H,
        .Ts = T{0},
    };
}

/**
 * @brief The continuous model whose Tustin discretization at sys.Ts (pre-warped at @p prewarp_frequency)
 *        is @p sys: the bilinear map inverted, with P = I + A_d and h half the map's period.
 *
 *     A = P⁻¹(A_d − I)/h,  B = P⁻¹B_d/h,  C = 2·C_d·P⁻¹,  D = D_d − C_d·P⁻¹B_d,  G = P⁻¹G_d/h
 *
 * Each P⁻¹ is a solve against one LU factorization of P (Pᵀ for C).
 *
 * @return The model; refused with singular when P is (A_d has an eigenvalue at z = −1, which the
 *         bilinear map sends to infinity), invalid_parameter for a pre-warp frequency it refuses
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr DiscretizationResult<NX, NU, NY, T, NW, NV> undiscretize_tustin_impl(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T prewarp_frequency) {
    using Result = DiscretizationResult<NX, NU, NY, T, NW, NV>;
    const auto period = tustin_period(sys.Ts, prewarp_frequency);
    if (!period) {
        return refused<Result>(design::DesignStatus::invalid_parameter);
    }
    const T      h = *period / T{2};
    const Matrix I = Matrix<NX, NX, T>::identity();
    const Matrix P = I + sys.A;
    const auto   P_lu = mat::lu_decomposition(P);
    if (!P_lu) {
        return refused<Result>(design::DesignStatus::singular);
    }
    const auto A_h = mat::detail::lu_solved(*P_lu, Matrix<NX, NX, T>(sys.A - I)); // P⁻¹(A_d − I) = h·A
    const auto B_h = mat::detail::lu_solved(*P_lu, sys.B);                        // P⁻¹B_d = h·B
    const auto G_h = mat::detail::lu_solved(*P_lu, sys.G);
    const auto C_t = mat::lu_solve(P.transpose(), sys.C.transpose()); // (C_d·P⁻¹)ᵀ
    if (!A_h || !B_h || !G_h || !C_t) {
        return refused<Result>(design::DesignStatus::singular);
    }
    const T rate = T{1} / h;
    return discretized(StateSpace{
        .A = *A_h * rate,
        .B = *B_h * rate,
        .C = Matrix<NY, NX, T>(C_t->transpose()) * T{2},
        .D = sys.D - (sys.C * *B_h),
        .G = *G_h * rate,
        .H = sys.H,
        .Ts = T{0},
    });
}

} // namespace detail

/**
 * @brief Converts a discrete model back to the continuous one it samples.
 *
 * The inverse of `discretize`: the continuous model (Ts = 0) whose discretization at `sys.Ts` by
 * @p method is @p sys. ZOH, the default, takes the principal matrix logarithm of the sampled model.
 * It exists when no eigenvalue of A is on the closed negative real axis: a mode at z ≤ 0 has no
 * continuous parent. Tustin inverts the bilinear map, pre-warped at the same frequency as the
 * discretization, which needs no eigenvalue of A at z = −1. ForwardEuler takes (A − I)/Ts. The
 * noise input G maps as B does; C, D, and H carry over, but for Tustin, which maps C and D back too.
 *
 * @code
 * constexpr StateSpace kPlant{.A = {{0.0, 1.0}, {-4.0, -0.4}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
 * constexpr auto       kSampled = discretize(kPlant, kTs);
 * const auto           back = undiscretize(*kSampled); // kPlant, to rounding
 * @endcode
 *
 * @par Errors
 * - `invalid_sample_time`: @p sys is not discrete, its Ts not finite and positive.
 * - `non_finite_model`: an entry of the model is not finite.
 * - `not_converged`: the ZOH logarithm fails (an eigenvalue of A at z ≤ 0, or a Schur form that
 *   does not converge), or the continuous model overflows.
 * - `singular`: I + A is singular, for Tustin.
 * - `invalid_parameter`: ω₀ is negative or not finite, or ω₀Ts ≥ π.
 *
 * @note Compare with MATLAB®'s d2c(sysd, method) and d2cOptions('PrewarpFrequency', w0);
 *       matlab::d2c is the alias.
 * @see "Functions of Matrices: Theory and Computation" (Higham, 2008), §11 (logarithm)
 * @see "Feedback Control of Dynamic Systems" (Franklin et al., 2015), Chapter 8
 *
 * @param sys               Discrete model, Ts finite and positive
 * @param method            The discretization to invert: ZOH (default), ForwardEuler, or Tustin
 * @param prewarp_frequency [rad/s] Tustin pre-warp frequency the model was discretized with; 0 (default) for none
 * @return The continuous model and its status, read like an optional (`*r`, `r->A`, `if (r)`)
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr DiscretizationResult<NX, NU, NY, T, NW, NV> undiscretize(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    DiscretizationMethod                     method = DiscretizationMethod::ZOH,
    damp::type_identity_t<T>                 prewarp_frequency = T{0}
) {
    using Result = DiscretizationResult<NX, NU, NY, T, NW, NV>;
    using design::DesignStatus;
    if (!damp::finite_positive(sys.Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time); // a continuous model, or no time domain
    }
    if (!detail::unsaturated_model(sys)) {
        return detail::refused<Result>(DesignStatus::non_finite_model);
    }
    const auto checked = [](const Result& r) {
        if (r && !detail::unsaturated_model(*r)) {
            return detail::refused<Result>(DesignStatus::not_converged); // overflowed: Tustin forms C and D too
        }
        return r;
    };
    switch (method) {
        case DiscretizationMethod::ForwardEuler:
            return checked(detail::discretized(detail::undiscretize_forward_euler_impl(sys)));
        case DiscretizationMethod::ZOH: {
            const auto c = detail::undiscretize_zoh_impl(sys);
            if (!c) {
                return detail::refused<Result>(DesignStatus::not_converged); // no real logarithm
            }
            return checked(detail::discretized(*c));
        }
        case DiscretizationMethod::Tustin:
            return checked(detail::undiscretize_tustin_impl(sys, prewarp_frequency));
    }
    return detail::refused<Result>(DesignStatus::invalid_parameter); // not a DiscretizationMethod
}

/**
 * @brief Upsamples a discrete model by a whole factor L, sys(z) → sys(zᴸ) at Ts / L.
 *
 * The result runs @p L times faster and holds the original response between its samples by
 * substituting @f$ z^L @f$ for @f$ z @f$: its impulse response is the original one with
 * L − 1 zeros between samples. The realization chains L copies of the state,
 * @f$ \xi_1^+ = A \xi_L + B u @f$, @f$ \xi_{i+1}^+ = \xi_i @f$, @f$ y = C \xi_L + D u @f$,
 * so the order is L·NX; G enters with B, on the first copy only. Exact, with no matrix function
 * and no failure mode. @p sys must be discrete: a continuous model (Ts = 0) gives a result that
 * models nothing.
 *
 * @note Compare with MATLAB®'s upsample(sys, L); matlab::upsample is the alias.
 *
 * @tparam L  Upsampling factor (≥ 1)
 * @param sys Discrete model (Ts > 0)
 * @return Model of order L·NX at sample time sys.Ts / L
 */
template<size_t L, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
    requires(L >= 1)
[[nodiscard]] constexpr StateSpace<NX * L, NU, NY, T, NW, NV> upsample(const StateSpace<NX, NU, NY, T, NW, NV>& sys) {
    StateSpace<NX * L, NU, NY, T, NW, NV> out{};
    out.G = Matrix<NX * L, NW, T>{}; // not the square default identity: no noise on the chained copies
    mat::block<NX, NX>(out.A, 0, NX * (L - 1)) = sys.A;
    for (size_t i = 1; i < L; ++i) {
        for (size_t k = 0; k < NX; ++k) {
            out.A((i * NX) + k, ((i - 1) * NX) + k) = T{1};
        }
    }
    mat::block<NX, NU>(out.B, 0, 0) = sys.B;
    mat::block<NX, NW>(out.G, 0, 0) = sys.G;
    mat::block<NY, NX>(out.C, 0, NX * (L - 1)) = sys.C;
    out.D = sys.D;
    out.H = sys.H;
    out.Ts = sys.Ts / static_cast<T>(L);
    return out;
}

// ---- Input delay ------------------------------------------------------------------------

/**
 * @brief Approximates a delay of a fraction of a sample by an all-pass filter of order N (Thiran), z⁻ᴰ for D = delay / Ts.
 *
 * The all-pass
 * @f[
 *   H(z) = \frac{a_N + a_{N-1} z^{-1} + \dots + z^{-N}}{1 + a_1 z^{-1} + \dots + a_N z^{-N}},\qquad
 *   a_k = (-1)^k \binom{N}{k} \prod_{n=0}^{N} \frac{D - N + n}{D - N + k + n}
 * @f]
 * has unit gain at every frequency and a group delay that is maximally flat at DC, where it
 * equals D exactly. It is stable for D > N − 1; the usual choice is N = ⌈D⌉, so the filter
 * spends its N samples on the delay itself. A whole D = N gives the pure delay z⁻ᴺ.
 *
 * The result is a transfer function in z, highest power first as TransferFunction stores it
 * (den = {1, a_1, …, a_N}, MATLAB® thiran's den); realize it with to_state_space and set Ts for a
 * model.
 *
 * @note Compare with MATLAB®'s thiran(tau, Ts), which picks N = ⌈tau/Ts⌉; matlab::thiran is
 *       the alias, with N a template argument.
 * @see "Recursive digital filters with maximally flat group delay" (Thiran, 1971),
 *      IEEE Trans. Circuit Theory 18(6), https://doi.org/10.1109/TCT.1971.1083363
 * @see "Splitting the Unit Delay" (Laakso, Välimäki, Karjalainen & Laine, 1996),
 *      IEEE Signal Processing Magazine 13(1) (all-pass fractional delay)
 *
 * @tparam N              Filter order (≥ 1)
 * @param delay           Delay to approximate [s], ≥ 0
 * @param sampling_time   Sample time [s], finite and positive
 * @return The all-pass H(z), or an empty optional where D = delay / Ts is not finite or D ≤ N − 1
 *         (an unstable filter)
 */
template<size_t N, typename T>
    requires(N >= 1)
[[nodiscard]] constexpr damp::optional<TransferFunction<N + 1, N + 1, T>> fractional_delay(T delay, damp::type_identity_t<T> sampling_time) {
    if (!finite_positive(sampling_time) || !damp::isfinite(delay)) {
        return damp::nullopt;
    }
    const T D = delay / sampling_time;
    const T order = static_cast<T>(N);
    if (!damp::isfinite(D) || !(D > order - T{1})) {
        return damp::nullopt; // D ≤ N − 1: a pole on or outside the unit circle
    }
    damp::array<T, N + 1> a{};
    a[0] = T{1};       // the product is 1 at k = 0 (0/0 term-wise when D is whole)
    T binomial = T{1}; // C(N, k), built up term by term
    for (size_t k = 1; k <= N; ++k) {
        binomial = binomial * static_cast<T>(N - k + 1) / static_cast<T>(k);
        T product = T{1};
        for (size_t n = 0; n <= N; ++n) {
            product *= (D - order + static_cast<T>(n)) / (D - order + static_cast<T>(k + n)); // denominator ≥ D − N + 1 > 0 for k ≥ 1
        }
        a[k] = ((k % 2 == 0) ? binomial : -binomial) * product;
    }
    TransferFunction<N + 1, N + 1, T> H{};
    for (size_t k = 0; k <= N; ++k) {
        H.num[k] = a[N - k]; // z^N · (a_N + … + z⁻ᴺ): coefficient of z^(N−k) is a_(N−k)
        H.den[k] = a[k];     // z^N · (1 + a_1 z⁻¹ + … + a_N z⁻ᴺ): coefficient of z^(N−k) is a_k
    }
    return H;
}

namespace design {

/**
 * @brief Models a delay of θ seconds between a command and the plant receiving it, such as a
 *        computation, PWM, or bus latency, in N delay states per input.
 *
 * The delay states hold the inputs already sent, `v(k−1) ... v(k−N)`.
 * `discretize(sys, Ts, design::InputDelay<N>{θ})` returns the model with them, and you design on it
 * like any other. `InputDelay{θ}` is `N = 1`. A loop ticked in a PWM interrupt, whose command takes
 * effect at the next period, waits one `Ts` for its computation: `InputDelay{kTs}`. The hold adds
 * half a period more, about 1.5 `Ts` in all, and a sampled model has the hold in it: leave it out of
 * θ. `design::pid`, `lead`, and `lag` fit a continuous loop, which has none, so give them the total,
 * `InputDelay<2>{1.5 * kTs}`. The library adds no delay of its own.
 *
 * @code
 * // A DC motor: x = [angle, speed], u = voltage, y = angle
 * constexpr double kTs = 0.001; // [s]
 * constexpr StateSpace motor{
 *     .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
 *     .B = Matrix{{0.0}, {200.0}},
 *     .C = Matrix{{1.0, 0.0}},
 * };
 * // An LQI whose voltage reaches the motor 1.5 ticks after the reading it answers
 * constexpr auto kLqi = design::state_feedback(motor, kTs, design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1},
 *                                               design::IntegralAction{.Q = 1000.0}, design::InputDelay<2>{1.5 * kTs});
 *
 * static constinit Law<kLqi, float> law;
 * float motor_tick(float angle_ref, const ColVec<2, float>& x) {
 *     return law.step(angle_ref, x); // the plant's state alone: the law holds the commands on their way
 * }
 * @endcode
 *
 * `seconds` is one delay for every input, or a `ColVec<NU>` with one per input. For example,
 * `InputDelay<3, ColVec<2>>{{0.012, 0.025}}` holds a 12 ms and a 25 ms actuator in three delay
 * states. A `ColVec` of another size does not compile. A delay that is negative, not finite, or
 * longer than `N * Ts` is refused with `DesignStatus::invalid_parameter`, by `discretize` and by
 * every design that takes it. `N` sizes the model and the delays are values, so the model's type is
 * the same for any delay up to `N * Ts`, including one measured at start-up.
 *
 * Every input gets `N` delay states, enough for the longest delay. A shorter one leaves its last
 * delay states unread. Each delay state is a state of every matrix the law runs on. The `Law` of a
 * `constexpr` design holds those matrices as constants, so a delay state costs only its nonzero
 * terms. A runtime that holds its matrices pays for every state: `(NX + N * NU)²` per tick for a
 * filter's products, and more for a recursive `KalmanFilter`. For many samples of dead time, sample
 * slower or, for a single loop, use a `SmithPredictor`. The guide lists every design that takes it
 * (docs/guide.md, "Delays").
 *
 * A design takes this as a trailing option in its form with `Ts`, because the delay is sampled with
 * the plant. With a discrete plant it does not compile: design on the model that `discretize`
 * returns. The cost and the noise stay the plant's, as without the delay. An `InputDisturbance`
 * adds to `u`, so it reaches the plant through the delay states. For a load on the plant itself,
 * which acts at once, use `CustomDisturbance{.Bd = sys.B, .Cd = sys.D}` or a `PlantDisturbance`.
 *
 * `design::pid` takes it as the loop's delay, and its law holds no delay states: the delay is in
 * the design's fit and its certificate only. `SIMC` and `AMIGO` add it to the `FOPDT`'s `L`. A
 * sampled simulation (`sim::simulate_sampled` and its siblings) takes it as the time from a tick's
 * reading to its command reaching the plant.
 *
 * @note Compare with MATLAB®'s `InputDelay` and `ioDelay` properties of a model, which `absorbDelay`
 *       turns into delay states as `discretize` does here.
 *
 * @tparam N Delay states per input, the longest delay the model can hold in samples (≥ 1)
 * @tparam S Type of the delay: a scalar, the same on every input, or `ColVec<NU, T>`, one per input
 */
template<size_t N = 1, typename S = double>
struct InputDelay {
    static_assert(N >= 1, "InputDelay holds at least one delay state: a plant without delay is discretize(sys, Ts).");
    using option_kind = kind::InputDelay; ///< Design option kind
    S seconds{};                          ///< Delay θ between a command and the plant receiving it [s], 0 ≤ θ ≤ N·Ts, for every input or per input (default 0)
};

/** @brief One delay state, the delay's type from the seconds: `InputDelay{theta}`. */
template<typename S>
InputDelay(S) -> InputDelay<1, S>;

/**
 * @brief Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS
 *        fix's latency, in N delay states per output.
 *
 * The reading that arrives at sample k is y(t_k − θ), with 0 ≤ θ ≤ N·Ts. A sensor that reports late (a camera pipeline, a GPS fix, a reading over a bus, a sensor's own
 * filter) is a plant whose output is delayed. Each delay state holds a reading already taken, and
 * the model's `y` is the one that arrives now. A filter designed on that model estimates the
 * current state from the late readings. `discretize(sys, Ts, design::OutputDelay<N>{θ})` returns
 * the model, and you design on it like any other. `OutputDelay{θ}` is `N = 1`.
 *
 * `seconds` is one delay for every output, or a `ColVec<NY>` with one per output. For example,
 * `OutputDelay<2, ColVec<2>>{{0.0, 0.015}}` reads an encoder at once and a camera 15 ms late. Every
 * output gets `N` delay states, enough for the longest delay. As with `InputDelay`, `N` sizes the
 * model and the delays are values. A `ColVec` of another size does not compile, and a delay that is
 * negative, not finite, or longer than `N * Ts` is refused with `DesignStatus::invalid_parameter`.
 *
 * A design takes this as a trailing option in its form with `Ts`, as in
 * `design::kalman(plant, Ts, noise, design::OutputDelay<2>{0.015})`, which designs the filter on
 * this model with its noise exact. The filter carries the readings already taken in its delay
 * states. `update(y)` takes each reading as it arrives, and the estimate is the current state.
 * `design::state_feedback` and `design::mpc` take it beside a filter (`KalmanNoise`,
 * `ObserverPoles`, or `ObserverGain`). Without one it does not compile. The guide lists every design
 * that takes it (docs/guide.md, "Delays").
 *
 * @code
 * // A DC motor: x = [angle, speed], u = voltage, y = angle, read by a camera 1.5 ms late
 * constexpr double kTs = 0.001; // [s]
 * constexpr StateSpace motor{
 *     .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
 *     .B = Matrix{{0.0}, {200.0}},
 *     .C = Matrix{{1.0, 0.0}},
 * };
 * static constexpr auto kKf = design::kalman(motor, kTs, design::KalmanNoise{.Q = diag(0.0, 10.0), .R = 1e-6},
 *                                         design::OutputDelay<2>{1.5 * kTs});
 * static constinit Law<kKf, float> kf;
 * ColVec<2, float> motor_tick(float volts, float angle) {
 *     kf.predict(ColVec{volts});
 *     kf.update(ColVec{angle}); // the reading taken 1.5 ms ago
 *     const auto x = kf.state(); // [angle, speed] now, then the readings on their way
 *     return ColVec{x[0], x[1]};
 * }
 * @endcode
 *
 * @note Compare with MATLAB®'s `OutputDelay` property of a model.
 *
 * @tparam N Delay states per output, the longest delay the model can hold in samples (≥ 1)
 * @tparam S Type of the delay: a scalar, the same on every output, or `ColVec<NY, T>`, one per output
 */
template<size_t N = 1, typename S = double>
struct OutputDelay {
    static_assert(N >= 1, "OutputDelay holds at least one delay state: a plant without delay is discretize(sys, Ts).");
    using option_kind = kind::OutputDelay; ///< Design option kind
    S seconds{};                           ///< Age θ of the reading that arrives at a sample [s], 0 ≤ θ ≤ N·Ts, for every output or per output (default 0)
};

/** @brief One delay state, the delay's type from the seconds: `OutputDelay{theta}`. */
template<typename S>
OutputDelay(S) -> OutputDelay<1, S>;

} // namespace design

namespace detail {

/** @brief Whether @p S gives a delay to each of NC channels: a scalar for all of them, or a ColVec<NC>. */
template<typename S, size_t NC>
inline constexpr bool channel_delays = damp::is_arithmetic_v<S>;

template<size_t M, typename U, size_t NC>
inline constexpr bool channel_delays<ColVec<M, U>, NC> = (M == NC) && damp::is_arithmetic_v<U>;

/** @brief Channel @p j's delay [s]: the scalar every channel shares, or entry j. */
template<typename T, typename S>
[[nodiscard]] constexpr T channel_seconds(const S& seconds, size_t j) {
    if constexpr (damp::is_arithmetic_v<S>) {
        static_cast<void>(j);
        return static_cast<T>(seconds);
    } else {
        return static_cast<T>(seconds[j]);
    }
}

/** @brief Each channel's delay split by split_delay, or nullopt if any is refused. */
template<size_t NC, typename T, typename S>
[[nodiscard]] constexpr damp::optional<damp::array<DelaySplit<T>, NC>> channel_delay_splits(const S& seconds, T sampling_time, size_t capacity) {
    damp::array<DelaySplit<T>, NC> out{};
    for (size_t j = 0; j < NC; ++j) {
        const auto split = split_delay(channel_seconds<T>(seconds, j), sampling_time, capacity);
        if (!split) {
            return damp::nullopt;
        }
        out[j] = *split;
    }
    return out;
}

/**
 * @brief The plant's state a time s into period k, 0 ≤ s ≤ Ts, under ZOH:
 *        x(t_k + s) = Φ x(k) + Σ_j (fresh_j v_j(k − d_j) + stale_j v_j(k − d_j − 1)) + noise w(k)
 *
 * Input j holds v_j(k − d_j − 1) until its switch at τ_j, then v_j(k − d_j); with τ_j = 0 it
 * holds v_j(k − d_j) all period. The noise is held over the period, as discretize's G.
 */
template<size_t NX, size_t NU, size_t NW, typename T>
struct PeriodResponse {
    T                 at{T{0}}; ///< [s] s, the time into the period
    Matrix<NX, NX, T> Phi{};    ///< e^{As}
    Matrix<NX, NU, T> fresh{};  ///< on v_j(k − d_j), the value held from the switch
    Matrix<NX, NU, T> stale{};  ///< on v_j(k − d_j − 1), the value held until the switch
    Matrix<NX, NW, T> noise{};  ///< ∫₀^s e^{Aη}dη G
};

/** @brief The response at s = 0: the state itself. */
template<size_t NX, size_t NU, size_t NW, typename T>
[[nodiscard]] constexpr PeriodResponse<NX, NU, NW, T> response_at_sample() {
    PeriodResponse<NX, NU, NW, T> out{};
    out.Phi = Matrix<NX, NX, T>::identity();
    return out;
}

/**
 * @brief The response @p s into a period of a continuous plant, from @p at_s, its ZOH model over s
 * @return nullopt if an exponential over part of the period overflowed
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr damp::optional<PeriodResponse<NX, NU, NW, T>> period_response(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,  // continuous
    const StateSpace<NX, NU, NY, T, NW, NV>& at_s, // discretize_zoh_impl(sys, s)
    T                                        s,
    const damp::array<DelaySplit<T>, NU>&    inputs
) {
    PeriodResponse<NX, NU, NW, T>     out{.at = s, .Phi = at_s.A, .noise = at_s.G};
    StateSpace<NX, NU, NY, T, NW, NV> head{}; // over [0, τ]: ∫₀^τ e^{Aη}dη B
    StateSpace<NX, NU, NY, T, NW, NV> tail{}; // over [τ, s]: e^{A(s−τ)} and ∫₀^{s−τ} e^{Aη}dη B
    T                                 split{-1};
    for (size_t j = 0; j < NU; ++j) {
        const T tau = inputs[j].fraction;
        if (!(tau > T{0}) || !(s > tau)) { // held all of [0, s] at one value: v(k − d) with no switch, v(k − d − 1) before it
            auto& to = (tau > T{0}) ? out.stale : out.fresh;
            for (size_t r = 0; r < NX; ++r) {
                to(r, j) = at_s.B(r, j);
            }
            continue;
        }
        if (tau != split) { // inputs that share a switch share its two exponentials
            const auto h = discretize_zoh_impl(sys, tau);
            const auto t = discretize_zoh_impl(sys, s - tau);
            if (!h || !t) {
                return damp::nullopt;
            }
            head = *h;
            tail = *t;
            split = tau;
        }
        for (size_t r = 0; r < NX; ++r) {
            T before{0};
            for (size_t l = 0; l < NX; ++l) {
                before += tail.A(r, l) * head.B(l, j);
            }
            out.fresh(r, j) = tail.B(r, j);
            out.stale(r, j) = before;
        }
    }
    return out;
}

/**
 * @brief The model with_delay_states builds: the plant state, then NID input delay states, then NOD
 *        output delay states, and where each input reads its delay
 */
template<size_t NID, size_t NOD, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
struct DelayedModel {
    static constexpr size_t NS = NX + (NID * NU) + (NOD * NY); ///< The plant's states and the delay states

    StateSpace<NS, NU, NY, T, NW, NV> model{};  ///< The model as built so far
    damp::array<DelaySplit<T>, NU>    inputs{}; ///< Each input's delay

    /** @brief The state of input delay state @p m (1 to NID) of input @p j. */
    [[nodiscard]] static constexpr size_t input_delay_state(size_t m, size_t j) { return NX + ((m - 1) * NU) + j; }

    /** @brief The state of output delay state @p m (1 to NOD) of output @p i. */
    [[nodiscard]] static constexpr size_t output_delay_state(size_t m, size_t i) { return NX + (NID * NU) + ((m - 1) * NY) + i; }

    /** @brief Adds c·v_j(k − age) to row @p row: v(k) itself, or its delay state. */
    constexpr void add_input(size_t row, size_t j, size_t age, T c) {
        if (age == 0) {
            model.B(row, j) += c;
        } else {
            model.A(row, input_delay_state(age, j)) += c;
        }
    }

    /** @brief The age of the value input @p j holds @p s into the period. */
    [[nodiscard]] constexpr size_t held_age(size_t j, T s) const {
        return (inputs[j].fraction > T{0} && s < inputs[j].fraction) ? inputs[j].whole + 1 : inputs[j].whole;
    }

    /** @brief The plant's rows: it moves by @p step, each input read in the delay state its delay d_j + τ_j points at. */
    constexpr void plant_rows(const PeriodResponse<NX, NU, NW, T>& step) {
        mat::block<NX, NX>(model.A, 0, 0) = step.Phi;
        mat::block<NX, NW>(model.G, 0, 0) = step.noise;
        for (size_t r = 0; r < NX; ++r) {
            for (size_t j = 0; j < NU; ++j) {
                add_input(r, j, inputs[j].whole, step.fresh(r, j));
                if (inputs[j].fraction > T{0}) {
                    add_input(r, j, inputs[j].whole + 1, step.stale(r, j));
                }
            }
        }
    }

    /** @brief The input delay chain: state 1 loads v(k), each state after it the one before. */
    constexpr void input_delay_chain() {
        for (size_t j = 0; j < NU; ++j) {
            model.B(input_delay_state(1, j), j) = T{1};
            for (size_t m = 2; m <= NID; ++m) {
                model.A(input_delay_state(m, j), input_delay_state(m - 1, j)) = T{1};
            }
        }
    }

    /**
     * @brief The output delay chain: state 1 loads reading i, C times @p readings[i] plus D on the
     *        input held then, with the reading's noise; each state after it loads the one before.
     */
    constexpr void output_delay_chain(const StateSpace<NX, NU, NY, T, NW, NV>& plant, const damp::array<PeriodResponse<NX, NU, NW, T>, NY>& readings) {
        for (size_t i = 0; i < NY; ++i) {
            const auto&  at = readings[i];
            const size_t row = output_delay_state(1, i);
            for (size_t c = 0; c < NX; ++c) {
                T v{0};
                for (size_t l = 0; l < NX; ++l) {
                    v += plant.C(i, l) * at.Phi(l, c);
                }
                model.A(row, c) = v;
            }
            for (size_t j = 0; j < NU; ++j) {
                T fresh{0};
                T stale{0};
                for (size_t l = 0; l < NX; ++l) {
                    fresh += plant.C(i, l) * at.fresh(l, j);
                    stale += plant.C(i, l) * at.stale(l, j);
                }
                add_input(row, j, inputs[j].whole, fresh);
                if (inputs[j].fraction > T{0}) {
                    add_input(row, j, inputs[j].whole + 1, stale);
                }
                add_input(row, j, held_age(j, at.at), plant.D(i, j));
            }
            for (size_t w = 0; w < NW; ++w) {
                T v{0};
                for (size_t l = 0; l < NX; ++l) {
                    v += plant.C(i, l) * at.noise(l, w);
                }
                model.G(row, w) = v;
            }
            for (size_t m = 2; m <= NOD; ++m) {
                model.A(output_delay_state(m, i), output_delay_state(m - 1, i)) = T{1};
            }
        }
    }

    /** @brief The outputs' C and D: output i reads its last output delay state, or the plant itself with no delay. */
    constexpr void read_outputs(const StateSpace<NX, NU, NY, T, NW, NV>& plant, const damp::array<DelaySplit<T>, NY>& outputs) {
        for (size_t i = 0; i < NY; ++i) {
            const size_t lag = outputs[i].whole + ((outputs[i].fraction > T{0}) ? 1 : 0);
            if (lag > 0) {
                model.C(i, output_delay_state(lag, i)) = T{1};
                continue;
            }
            for (size_t c = 0; c < NX; ++c) {
                model.C(i, c) = plant.C(i, c);
            }
            for (size_t j = 0; j < NU; ++j) {
                const size_t age = held_age(j, T{0});
                if (age == 0) {
                    model.D(i, j) = plant.D(i, j);
                } else {
                    model.C(i, input_delay_state(age, j)) = plant.D(i, j);
                }
            }
        }
    }
};

/**
 * @brief The plant state, then NID input delay states, then NOD output delay states
 *
 * State [x; v(k−1); …; v(k−NID); z(k−1) … ]: input delay state m holds every input sent m periods ago
 * and loads from the one before it, the first from v(k). The plant moves by @p step, each input
 * read in the delay state its delay d_j + τ_j points at. Output delay state 1 loads the reading a time
 * s_i into the period, s_i = Ts − τ_i for a fraction of a sample and 0 for whole ones, C times
 * @p readings[i] plus D on the input held then; each delay state after it loads from the one before.
 * Output i reads delay state d_i + 1 (a fraction) or d_i (whole), or the plant itself with no delay.
 * The input delay states are commands already sent: no process noise. An output delay state carries the
 * noise of the reading it holds, C·∫₀^{s}e^{Aη}dη G, so a whole-sample one carries none.
 */
template<size_t NID, size_t NOD, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr StateSpace<NX + (NID * NU) + (NOD * NY), NU, NY, T, NW, NV> with_delay_states(
    const StateSpace<NX, NU, NY, T, NW, NV>&              plant, // the discrete plant: its C, D, H, and Ts
    const PeriodResponse<NX, NU, NW, T>&                  step,  // over the whole period
    const damp::array<PeriodResponse<NX, NU, NW, T>, NY>& readings,
    const damp::array<DelaySplit<T>, NU>&                 inputs,
    const damp::array<DelaySplit<T>, NY>&                 outputs
) {
    using Delayed = DelayedModel<NID, NOD, NX, NU, NY, T, NW, NV>;
    Delayed out{.inputs = inputs};
    out.model.G = Matrix<Delayed::NS, NW, T>{}; // not the square default identity: the delay states get only what is set below
    out.model.H = plant.H;
    out.model.Ts = plant.Ts;
    out.plant_rows(step);
    if constexpr (NID > 0) {
        out.input_delay_chain();
    }
    if constexpr (NOD > 0) {
        out.output_delay_chain(plant, readings);
    }
    out.read_outputs(plant, outputs);
    return out.model;
}

/** @brief Whether any input or output is delayed by a fraction of a sample. */
template<size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr bool any_fraction(const damp::array<DelaySplit<T>, NU>& inputs, const damp::array<DelaySplit<T>, NY>& outputs) {
    bool fraction = false;
    for (size_t j = 0; j < NU; ++j) {
        fraction = fraction || inputs[j].fraction > T{0};
    }
    for (size_t i = 0; i < NY; ++i) {
        fraction = fraction || outputs[i].fraction > T{0};
    }
    return fraction;
}

/**
 * @brief Replaces the reading of each output delayed by a fraction of a sample with the response a
 *        time s_i = Ts − τ_i into the period
 * @return false if an exponential overflowed
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr bool fraction_readings(
    const StateSpace<NX, NU, NY, T, NW, NV>&        sys, // continuous
    T                                               sampling_time,
    const damp::array<DelaySplit<T>, NU>&           inputs,
    const damp::array<DelaySplit<T>, NY>&           outputs,
    damp::array<PeriodResponse<NX, NU, NW, T>, NY>& readings
) {
    StateSpace<NX, NU, NY, T, NW, NV> at_s{};
    T                                 s_done{-1};
    for (size_t i = 0; i < NY; ++i) {
        if (!(outputs[i].fraction > T{0})) {
            continue; // read at the sample instant
        }
        const T s = sampling_time - outputs[i].fraction;
        if (s != s_done) { // outputs with the same delay share the exponential
            const auto m = discretize_zoh_impl(sys, s);
            if (!m) {
                return false;
            }
            at_s = *m;
            s_done = s;
        }
        const auto r = period_response(sys, at_s, s, inputs);
        if (!r) {
            return false;
        }
        readings[i] = *r;
    }
    return true;
}

/**
 * @brief The plant discretized with NID input delay states and NOD output delay states, from each
 *        channel's delay split
 *
 * Whole samples take any method and a model already discrete at Ts. A fraction of a sample on any
 * channel needs the continuous plant and ZOH, and costs two exponentials per distinct switch time
 * besides the plant's own.
 */
template<size_t NID, size_t NOD, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr DiscretizationResult<NX + (NID * NU) + (NOD * NY), NU, NY, T, NW, NV> discretize_delayed(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        sampling_time,
    const damp::array<DelaySplit<T>, NU>&    inputs,
    const damp::array<DelaySplit<T>, NY>&    outputs,
    DiscretizationMethod                     method
) {
    using Result = DiscretizationResult<NX + (NID * NU) + (NOD * NY), NU, NY, T, NW, NV>;
    using design::DesignStatus;
    using Response = PeriodResponse<NX, NU, NW, T>;
    damp::array<Response, NY> readings{};
    for (size_t i = 0; i < NY; ++i) {
        readings[i] = response_at_sample<NX, NU, NW, T>();
    }
    if (!any_fraction(inputs, outputs)) { // whole samples: the plain discretize step, the readings at the sample instants
        const auto base = discretize(sys, sampling_time, method);
        if (!base) {
            return refused<Result>(base.status);
        }
        const Response step{.at = sampling_time, .Phi = base->A, .fresh = base->B, .noise = base->G};
        return discretized(with_delay_states<NID, NOD>(*base, step, readings, inputs, outputs));
    }
    if (!damp::isfinite(sys.Ts) || sys.Ts != T{0}) {
        return refused<Result>(DesignStatus::invalid_sample_time); // a fraction of a sample needs the continuous plant
    }
    if (method != DiscretizationMethod::ZOH) {
        return refused<Result>(DesignStatus::invalid_parameter); // a fraction of a sample needs ZOH
    }
    const auto full = discretize(sys, sampling_time, DiscretizationMethod::ZOH); // checks A, B, G, and the result
    if (!full) {
        return refused<Result>(full.status);
    }
    const auto step = period_response(sys, *full, sampling_time, inputs);
    if (!step) {
        return refused<Result>(DesignStatus::not_converged); // the exponential overflowed
    }
    if (!fraction_readings(sys, sampling_time, inputs, outputs, readings)) {
        return refused<Result>(DesignStatus::not_converged);
    }
    return discretized(with_delay_states<NID, NOD>(*full, *step, readings, inputs, outputs));
}

/** @brief discretize_delayed from the delays as InputDelay and OutputDelay hold them: invalid_parameter if one is refused. */
template<size_t NID, size_t NOD, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename SI, typename SO>
constexpr DiscretizationResult<NX + (NID * NU) + (NOD * NY), NU, NY, T, NW, NV> discretize_with_delays(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        sampling_time,
    const SI&                                input_seconds,
    const SO&                                output_seconds,
    DiscretizationMethod                     method
) {
    static_assert(channel_delays<SI, NU>, "InputDelay's seconds: a scalar for every input, or a ColVec<NU> with one per input");
    static_assert(channel_delays<SO, NY>, "OutputDelay's seconds: a scalar for every output, or a ColVec<NY> with one per output");
    using Result = DiscretizationResult<NX + (NID * NU) + (NOD * NY), NU, NY, T, NW, NV>;
    if (!damp::finite_positive(sampling_time)) {
        return refused<Result>(design::DesignStatus::invalid_sample_time);
    }
    const auto inputs = channel_delay_splits<NU>(input_seconds, sampling_time, NID);
    const auto outputs = channel_delay_splits<NY>(output_seconds, sampling_time, NOD);
    if (!inputs || !outputs) {
        return refused<Result>(design::DesignStatus::invalid_parameter);
    }
    return discretize_delayed<NID, NOD>(sys, sampling_time, *inputs, *outputs, method);
}

} // namespace detail

/** @brief The delayed designs read each channel's delay and sample a model as discretize does. */
namespace design::detail {

using ::damp::detail::channel_delay_splits;
using ::damp::detail::channel_delays;
using ::damp::detail::channel_seconds;
using ::damp::detail::discretize_zoh_impl;

} // namespace design::detail

/** @brief The sampled simulations split an InputDelay as the designs do. */
namespace sim::detail {

using ::damp::detail::channel_delay_splits;
using ::damp::detail::channel_delays;
using ::damp::detail::DelaySplit;

} // namespace sim::detail

/**
 * @brief Discretizes a plant with an input delay of up to N samples, as NX + N·NU states whatever the delay.
 *
 * The model carries the delay θ = d·Ts + τ (0 ≤ τ < Ts) in N delay states: within each period the
 * plant holds v(k−d−1) until τ, then v(k−d), so
 * @f[
 *   x_{k+1} = \Phi x_k + \Gamma_0 v_{k-d} + \Gamma_1 v_{k-d-1},\qquad
 *   \Gamma_0 = \int_0^{T_s-\tau} e^{A\eta}\,d\eta\,B,\quad
 *   \Gamma_1 = e^{A(T_s-\tau)} \int_0^{\tau} e^{A\eta}\,d\eta\,B,
 * @f]
 * exact for a held input (no Padé approximation): @f$ \Gamma_1 = 0 @f$ and
 * @f$ \Gamma_0 = \Gamma @f$ for a whole number of samples. With one delay per input
 * (`InputDelay<N, ColVec<NU>>`), each input's column of Γ₀ and Γ₁ uses its own d and τ. A fraction
 * of a sample needs ZOH and a continuous plant; whole samples work with any @p method and on a
 * model that is already discrete (same Ts). A delay shorter than N samples leaves the last
 * delay states unread.
 *
 * G is not delayed: a physical disturbance in G of the continuous plant (a load force,
 * friction) gets its exact ZOH entry on the plant states, the B_d that design::PlantDisturbance
 * takes from it.
 *
 * @code
 * constexpr double kTs = 2.0;
 * constexpr double kTsFast = 0.01;
 * constexpr auto model = discretize(plant, kTs, design::InputDelay{1.4});     // NX + NU states
 * constexpr auto longer = discretize(plant, kTs, design::InputDelay<3>{5.4}); // NX + 3·NU states
 * // a delay per input
 * constexpr auto each = discretize(plant2, kTsFast, design::InputDelay<3, ColVec<2>>{{0.012, 0.025}});
 * @endcode
 * The model has the same type for any delay up to N samples; design on it like any plant:
 * `design::mpc<NP, NC>(model, design::MPCCost{…})`, with NP long enough for a command to land
 * (`design::mpc` refuses one too short). A state weight covers the delay states, none on them:
 * `design::LQRCost{.Q = blkdiag(Q, Matrix<N * NU, N * NU>{}), .R = R}`. A law that measures its state reads
 * [x; u(k−1); …; u(k−N)], the inputs it applied; a filter estimates the delay states like any other
 * state. The sampled LQ designs (`design::state_feedback`) and `design::kalman` take
 * the continuous plant and the delay instead, `design::state_feedback(plant, Ts, cost, noise, design::InputDelay<N>{θ})`:
 * the plant's cost and noise, discretized exactly on this model, and a law that holds the delay
 * states itself or a filter that carries them.
 * A filter placed on this model as a plant, `design::observer(model, design::ObserverPoles{p, …})`, needs every delay state
 * read, and A pins NU of the delay-state poles at 0, one per input. It places a pole at most NY
 * times, so with more delay states than that put the other delay-state poles near 0 but apart (1e-3,
 * 2e-3, …), or give the continuous plant and the delay, `design::observer(plant, Ts, design::ObserverPoles{p, …}, design::InputDelay<N>{θ})`,
 * which places the delay states at 0 itself, or use `design::kalman`.
 *
 * @note Compare with MATLAB®'s c2d on a model with InputDelay, then absorbDelay.
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell, Workman, 1998), §4.3.3
 *
 * @par Errors
 * - `invalid_sample_time`: Ts is not finite and positive, a discrete model's Ts differs, or a
 *   fraction of a sample is asked of a discrete model.
 * - `invalid_parameter`: a delay is negative, not finite, or longer than N samples, or a fraction
 *   of a sample is asked of a method other than ZOH.
 * - Otherwise the status of the plain `discretize` step, run at Ts for a fraction of a sample too.
 *
 * @return The model and its status, read like an optional (`*r`, `r->A`, `if (r)`)
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0, size_t N = 1, typename S = T>
constexpr DiscretizationResult<NX + (N * NU), NU, NY, T, NW, NV> discretize(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        sampling_time,
    design::InputDelay<N, S>                 delay, // any scalar: design::InputDelay<N>{θ} is double, on a float plant too
    DiscretizationMethod                     method = DiscretizationMethod::ZOH
) {
    return detail::discretize_with_delays<N, 0>(sys, sampling_time, delay.seconds, T{0}, method);
}

/**
 * @brief Discretizes a plant with a measurement delay of up to N samples, as NX + N·NY states whatever the delay.
 *
 * The reading that arrives at sample k is the one taken θ = d·Ts + τ earlier (0 ≤ τ < Ts),
 * @f$ y_k = C\,x(t_k - \theta) + D\,u(t_k - \theta) @f$. The first delay state loads the reading
 * taken @f$ s = T_s - \tau @f$ into each period (@f$ s = 0 @f$ for a whole number of samples),
 * @f[
 *   z_{1,k+1} = C e^{A s} x_k + \Big(C \int_0^{s} e^{A\eta}\,d\eta\,B + D\Big) u_k
 *             + C \int_0^{s} e^{A\eta}\,d\eta\,G\, w_k ,
 * @f]
 * each delay state after it loads the one before, @f$ z_{m,k+1} = z_{m-1,k} @f$, and the model reads
 * @f$ y_k = z_{d+1,k} @f$ (a fraction) or @f$ z_{d,k} @f$ (whole samples) plus H v. That is exact
 * for a held input and for the noise held over each period, the convention of discretize's G;
 * a whole-sample delay state holds @f$ C x + D u @f$ at a sample instant and takes no noise of its
 * own. With one delay per output (`OutputDelay<N, ColVec<NY>>`), each output has its own s and
 * delay state; an output with no delay reads the plant directly. A fraction of a sample needs ZOH and
 * a continuous plant; whole samples work with any @p method and on a model already discrete.
 *
 * A filter on this model (`design::kalman`, `KalmanFilter`, an LQG design's) estimates the current
 * state from the late readings; the delay states are observable through y. A state weight covers the
 * delay states, none on them: `{.Q = blkdiag(Q, Matrix<N * NY, N * NY>{}), .R = R}`. MPC predicts
 * the delayed output, and `design::mpc` and `suggest_mpc_horizon` count its dead time like an input
 * delay's. A filter placed on this model as a plant, `design::observer(model, design::ObserverPoles{p, …})`, needs every
 * delay state read, and A pins NY of the delay-state poles at 0, one per output (nothing in A reads
 * the oldest delay state); place the others freely.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constexpr auto late = discretize(plant, kTs, design::OutputDelay{0.004});                 // NX + NY states
 * constexpr auto camera = discretize(plant, kTs, design::OutputDelay<3, ColVec<2>>{{0.0, 0.025}});
 * @endcode
 *
 * @note Compare with MATLAB®'s c2d on a model with OutputDelay, then absorbDelay.
 * @see "Computer-Controlled Systems: Theory and Design" (Åström & Wittenmark, 1997), ch. 2 (sampling a system with a time delay)
 *
 * @par Errors
 * As `discretize` with an `InputDelay`, for the output delays.
 *
 * @return The model and its status, read like an optional (`*r`, `r->A`, `if (r)`)
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0, size_t N = 1, typename S = T>
constexpr DiscretizationResult<NX + (N * NY), NU, NY, T, NW, NV> discretize(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        sampling_time,
    design::OutputDelay<N, S>                delay,
    DiscretizationMethod                     method = DiscretizationMethod::ZOH
) {
    return detail::discretize_with_delays<0, N>(sys, sampling_time, T{0}, delay.seconds, method);
}

/**
 * @brief Discretizes a plant with an input delay of up to NID samples and a measurement delay of up to NOD,
 *        as NX + NID·NU + NOD·NY states: [x; input delay states; output delay states].
 *
 * The two `discretize` overloads at once: the plant moves as with `InputDelay`, and each reading
 * loaded into the output delay states sees the inputs the plant held when it was taken. Its
 * errors are those of the two overloads.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constexpr auto model = discretize(plant, kTs, design::InputDelay{0.004}, design::OutputDelay<2>{0.015});
 * @endcode
 *
 * @note Compare with MATLAB®'s c2d on a model with InputDelay and OutputDelay, then absorbDelay.
 * @return The model and its status, read like an optional (`*r`, `r->A`, `if (r)`)
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0, size_t NID = 1, typename SI = T, size_t NOD = 1, typename SO = T>
constexpr DiscretizationResult<NX + (NID * NU) + (NOD * NY), NU, NY, T, NW, NV> discretize(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        sampling_time,
    design::InputDelay<NID, SI>              input_delay,
    design::OutputDelay<NOD, SO>             output_delay,
    DiscretizationMethod                     method = DiscretizationMethod::ZOH
) {
    return detail::discretize_with_delays<NID, NOD>(sys, sampling_time, input_delay.seconds, output_delay.seconds, method);
}

} // namespace damp
