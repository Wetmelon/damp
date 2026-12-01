// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file dob.hpp
 * @brief Disturbance observers: the innovation-driven DOB and the classical Pₙ⁻¹·Q DOB, each a
 *        design in design:: and its runtime
 *
 * @code
 * constexpr auto kDob = design::dob({.gain = 0.2, .leak = 0.01});
 * static constinit DOB<float> dob{kDob.as<float>()}; // a failed design does not compile
 * // each tick: (void)dob.update(y_model, y); u = dob.compensate(u_nominal);
 * @endcode
 */

#include "damp/backend.hpp" // damp::array
#include "damp/design/status.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/transfer_function.hpp"

namespace damp {

namespace design {

/**
 * @brief Gains of a first-order disturbance observer.
 *
 * The runtime update is:
 *
 *     innovation = y_measured - y_predicted
 *     d_hat[k+1] = (1 - leak) * d_hat[k] + gain * innovation
 */
template<typename T = double>
struct DOBConfig {

    using scalar_type = scalar_type_t<T>;

    scalar_type gain{static_cast<scalar_type>(0.1)};       ///< Innovation gain per sample, in [0, 1]
    scalar_type leak{scalar_type{0}};                      ///< Forgetting per sample, in [0, 1): 0 integrates
    scalar_type innovation_deadband{scalar_type{0}};       ///< An innovation smaller than this is taken as 0 (≥ 0; 0 for none)
    scalar_type max_disturbance_magnitude{scalar_type{0}}; ///< |d̂| bound with clamp_enabled (≥ 0; 0 for none)
    bool        clamp_enabled{false};                      ///< Clamp |d̂| to max_disturbance_magnitude

    /** @brief True when every field is finite and in its domain, as design::dob requires. */
    [[nodiscard]] constexpr bool valid() const {
        if (!damp::finite_non_negative(gain)) {
            return false;
        }
        if (gain > scalar_type{1}) {
            return false;
        }
        if (!damp::finite_non_negative(leak)) {
            return false;
        }
        if (leak >= scalar_type{1}) {
            return false;
        }
        if (!damp::finite_non_negative(innovation_deadband)) {
            return false;
        }
        if (!damp::finite_non_negative(max_disturbance_magnitude)) {
            return false;
        }
        return true;
    }
};

/**
 * @brief A first-order disturbance observer's design: its gains, their steady state, and whether
 *        and why it failed
 */
template<typename T = double>
struct [[nodiscard]] DOBResult {

    using scalar_type = scalar_type_t<T>;

    DOBConfig<T> config{}; ///< The gains the runtime runs

    /**
     * @brief Constant-innovation steady-state gain d_hat_ss/innovation = gain/leak.
     * Sentinel 0 means "no finite steady state": leak == 0 is a pure integrator
     * whose estimate grows without bound under constant innovation.
     */
    T            steady_state_gain{};
    bool         success{false};                          ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        using out_t = damp::remove_const_t<U>;
        return DOBResult<out_t>{
            DOBConfig<out_t>{
                static_cast<scalar_type_t<out_t>>(config.gain),
                static_cast<scalar_type_t<out_t>>(config.leak),
                static_cast<scalar_type_t<out_t>>(config.innovation_deadband),
                static_cast<scalar_type_t<out_t>>(config.max_disturbance_magnitude),
                config.clamp_enabled,
            },
            static_cast<out_t>(steady_state_gain),
            success,
            status,
        };
    }
};

namespace detail {

using ::damp::detail::schur_stable;

/** @brief Whether every coefficient of @p p is finite (both parts of a complex one). */
template<size_t N, typename T>
[[nodiscard]] constexpr bool finite_coefficients(const damp::array<T, N>& p) {
    for (size_t i = 0; i < N; ++i) {
        if constexpr (damp::is_floating_point_v<T>) {
            if (!damp::isfinite(p[i])) {
                return false;
            }
        } else if (!damp::isfinite(p[i].real()) || !damp::isfinite(p[i].imag())) {
            return false;
        }
    }
    return true;
}

/**
 * @brief True if p[0] is zero to rounding relative to the polynomial's largest
 * coefficient (scale-invariant: a plant gain in other units is not "zero").
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool leading_coefficient_negligible(const damp::array<T, N>& p) {
    scalar_type_t<T> scale{0};
    for (size_t i = 0; i < N; ++i) {
        scale = damp::max(scale, damp::abs(p[i]));
    }
    return !(damp::abs(p[0]) > static_cast<scalar_type_t<T>>(N) * eps<T>() * scale);
}

/** @brief Polynomial (z^-1) convolution = digital-filter series multiplication. */
template<size_t Na, size_t Nb, typename T>
[[nodiscard]] constexpr damp::array<T, Na + Nb - 1> poly_conv(const damp::array<T, Na>& a, const damp::array<T, Nb>& b) {
    damp::array<T, Na + Nb - 1> r{};
    for (size_t i = 0; i < Na; ++i) {
        for (size_t j = 0; j < Nb; ++j) {
            r[i + j] += a[i] * b[j];
        }
    }
    return r;
}

/**
 * @brief The z⁻¹ filter (c₀ + c₁z⁻¹ + …)/(d₀ + d₁z⁻¹ + …) as a TransferFunction in z
 *
 * Multiplying both by z^(N−1), N the longer length, keeps each array's order: highest power of z
 * first, as TransferFunction stores it. The shorter one is zero-padded at the end (its missing
 * z⁻ᵏ terms are the lowest powers of z).
 */
template<size_t NN, size_t ND, typename T>
[[nodiscard]] constexpr TransferFunction<(NN > ND ? NN : ND), (NN > ND ? NN : ND), T>
zinv_to_tf(const damp::array<T, NN>& num, const damp::array<T, ND>& den) {
    TransferFunction<(NN > ND ? NN : ND), (NN > ND ? NN : ND), T> tf{};
    for (size_t i = 0; i < NN; ++i) {
        tf.num[i] = num[i];
    }
    for (size_t i = 0; i < ND; ++i) {
        tf.den[i] = den[i];
    }
    return tf;
}

} // namespace detail

/**
 * @brief Check a first-order disturbance observer's gains and package them for its runtime
 *
 * Refused with invalid_parameter for a gain outside [0, 1], a leak outside [0, 1), or a deadband
 * or a bound that is negative or not finite (DOBConfig::valid()).
 *
 * @param config The observer's gains
 * @return The design, for DOB
 */
template<typename T = double>
[[nodiscard]] constexpr DOBResult<T> dob(const DOBConfig<T>& config) {
    DOBResult<T> result{.config = config};
    if (!config.valid()) {
        return detail::set_status(result, DesignStatus::invalid_parameter);
    }
    // Constant-innovation steady-state gain: d_hat_ss = gain / leak * innovation; 0 for an integrator.
    if (config.leak > default_tol<T>()) {
        result.steady_state_gain = static_cast<T>(config.gain / config.leak);
    }
    return detail::set_status(result, DesignStatus::ok);
}

/**
 * @brief Design result for the classical Pn^-1·Q disturbance observer.
 *
 * Holds the two realized digital filters: Fy = Q·Pn^-1 (applied to the
 * measurement y) and Fu = Q (applied to the applied input u). The disturbance
 * estimate is d_hat = Fy(y) − Fu(u).
 *
 * @tparam NBn,NAn Nominal plant Pn = Bn/An sizes (z^-1)
 * @tparam NQn,NQd Q-filter = Qn/Qd sizes (z^-1)
 */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = double>
struct [[nodiscard]] ClassicalDobResult {

    static constexpr size_t NFyNum = NQn + NAn - 1; ///< Qn · An
    static constexpr size_t NFyDen = NQd + NBn - 1; ///< Qd · Bn

    damp::array<T, NFyNum> fy_num{};                                ///< Fy = Q·Pₙ⁻¹ numerator, Qn·An (z⁻¹)
    damp::array<T, NFyDen> fy_den{};                                ///< Fy denominator, Qd·Bn (z⁻¹)
    damp::array<T, NQn>    fu_num{};                                ///< Fu = Q numerator, Qn (z⁻¹)
    damp::array<T, NQd>    fu_den{};                                ///< Fu denominator, Qd (z⁻¹)
    bool                   success{false};                          ///< status == DesignStatus::ok
    DesignStatus           status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ClassicalDobResult<NBn, NAn, NQn, NQd, damp::remove_const_t<U>> as() const {
        ClassicalDobResult<NBn, NAn, NQn, NQd, damp::remove_const_t<U>> out{};
        using O = damp::remove_const_t<U>;
        for (size_t i = 0; i < NFyNum; ++i) {
            out.fy_num[i] = static_cast<O>(fy_num[i]);
        }
        for (size_t i = 0; i < NFyDen; ++i) {
            out.fy_den[i] = static_cast<O>(fy_den[i]);
        }
        for (size_t i = 0; i < NQn; ++i) {
            out.fu_num[i] = static_cast<O>(fu_num[i]);
        }
        for (size_t i = 0; i < NQd; ++i) {
            out.fu_den[i] = static_cast<O>(fu_den[i]);
        }
        out.success = success;
        out.status = status;
        return out;
    }

    /**
     * @brief Q-filter Fu = Q as a discrete TF in z (the IIR's coefficients, the shorter array zero-padded)
     */
    [[nodiscard]] constexpr auto q_tf() const { return detail::zinv_to_tf(fu_num, fu_den); }

    /**
     * @brief Measurement filter Fy = Q·Pₙ⁻¹ as a discrete TF in z (as @ref q_tf)
     */
    [[nodiscard]] constexpr auto fy_tf() const { return detail::zinv_to_tf(fy_num, fy_den); }
};

/**
 * @brief Synthesize a classical disturbance observer from a nominal plant and Q-filter.
 *
 * The classical Pn^-1 * Q disturbance observer (Ohnishi DOB) is a bolt-on for an existing
 * controller: it estimates the input-referred lumped disturbance from a nominal plant model and
 * a low-pass Q-filter, and subtracts it from the command. It complements the innovation-driven
 * observer (design::dob, a scalar gain) with a plant model, and the extended-state observer
 * (`design::eso` / `ESO`; ADRC is that observer plus PD).
 *
 *     plant:        y = P·(u + d)          (d = input-referred disturbance)
 *     estimate:     d_hat = Q·(Pn^-1·y − u) ≈ Q·d   (exact at DC when P = Pn)
 *     compensate:   u = u_command − d_hat
 *
 * All polynomials are discrete z^-1 digital filters (c0 + c1·z^-1 + …), the natural form for an
 * embedded loop. Forms Fy = Q·Pn^-1 = (Qn·An)/(Qd·Bn) and Fu = Q = Qn/Qd. Pn is the sampled
 * plant with its one-sample ZOH delay removed: y[k+1] = a·y[k] + b·u[k] is Bn = {b},
 * An = {1, −a}; the runtime supplies that delay by feeding the previous command to Q.
 *
 * Refused unless both filters are causal and stable: with bad_weights for a coefficient that is
 * not finite, with singular for a leading coefficient of Bn, An or Qd that is zero to rounding
 * (no causal realization), and with not_stabilizable for a Bn or a Qd that is not Schur-stable
 * (every zero of Bn becomes a pole of Fy). A ZOH plant of relative degree two has a sampling zero
 * near z = −1: on it for a pure double integrator (refused), just inside for 1/(s(s+1)) (−0.997 at
 * Ts = 0.01, passes). Relative degree three or more puts one outside (refused). A zero z₀ just
 * inside the circle passes, and Fy then amplifies noise near Nyquist by about 1/(1−|z₀|). Such a
 * plant needs a stable approximate inverse in Bn, e.g. the single coefficient {Σbᵢ} (same DC gain).
 *
 * @param Bn,An Nominal plant Pn = Bn/An as z^-1 polynomials (delay removed)
 * @param Qn,Qd Low-pass Q-filter = Qn/Qd as z^-1 polynomials (DC gain ~1)
 *
 * @see "Disturbance Observer-Based Control" (S. Li et al., CRC Press, 2016)
 * @see "Robust Motion Control by Disturbance Observer" (Ohnishi et al., 1996)
 */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = double>
[[nodiscard]] constexpr ClassicalDobResult<NBn, NAn, NQn, NQd, T> classical_dob(
    const damp::array<T, NBn>& Bn,
    const damp::array<T, NAn>& An,
    const damp::array<T, NQn>& Qn,
    const damp::array<T, NQd>& Qd
) {
    using Result = ClassicalDobResult<NBn, NAn, NQn, NQd, T>;
    if (!detail::finite_coefficients(Bn) || !detail::finite_coefficients(An) || !detail::finite_coefficients(Qn) || !detail::finite_coefficients(Qd)) {
        return detail::refused<Result>(DesignStatus::bad_weights);
    }
    if (detail::leading_coefficient_negligible(Bn) || detail::leading_coefficient_negligible(An) || detail::leading_coefficient_negligible(Qd)) {
        return detail::refused<Result>(DesignStatus::singular); // not causally realizable
    }
    if (!detail::schur_stable(Bn) || !detail::schur_stable(Qd)) {
        return detail::refused<Result>(DesignStatus::not_stabilizable); // Fy or Fu unstable
    }
    Result result{
        .fy_num = detail::poly_conv(Qn, An), // Q·Pn^-1 numerator
        .fy_den = detail::poly_conv(Qd, Bn), // Q·Pn^-1 denominator
        .fu_num = Qn,
        .fu_den = Qd,
    };
    return detail::set_status(result, DesignStatus::ok);
}

} // namespace design

namespace detail {

/** @brief @p value scaled down to @p max_magnitude when it is larger; unchanged for a bound of 0 or less. */
template<typename T>
[[nodiscard]] constexpr T limit_magnitude(const T& value, scalar_type_t<T> max_magnitude) {
    if (max_magnitude <= scalar_type_t<T>{0}) {
        return value;
    }

    const auto magnitude = damp::abs(value);
    if (magnitude <= max_magnitude) {
        return value;
    }
    const auto scale = max_magnitude / magnitude;
    return value * scale;
}

/** @brief Direct-Form-II IIR for a digital filter H(z^-1) = num / den (den[0] ≠ 0). */
template<size_t Nnum, size_t Nden, typename T>
struct IirDF2 {
    static constexpr size_t Nstate = ((Nnum > Nden) ? Nnum : Nden) - 1; ///< Delay states

    damp::array<T, Nnum>   num{}; ///< Numerator (z⁻¹)
    damp::array<T, Nden>   den{}; ///< Denominator (z⁻¹)
    damp::array<T, Nstate> w{};   ///< w[0] = most recent state

    /** @brief One sample through the filter. */
    constexpr T step(T x) {
        T w0 = x;
        for (size_t i = 1; i < Nden; ++i) {
            w0 -= den[i] * w[i - 1];
        }
        w0 /= den[0];
        T y = num[0] * w0;
        for (size_t i = 1; i < Nnum; ++i) {
            y += num[i] * w[i - 1];
        }
        for (size_t i = Nstate; i-- > 1;) {
            w[i] = w[i - 1];
        }
        if constexpr (Nstate > 0) {
            w[0] = w0;
        }
        return y;
    }

    /** @brief Zero the delay states. */
    constexpr void reset() { w = damp::array<T, Nstate>{}; }
};

} // namespace detail

/** @brief What a DOB holds between ticks: the estimate, the last innovation, and whether it has run. */
template<typename T = float>
struct DOBState {

    T    disturbance_hat{};  ///< d̂
    T    innovation{};       ///< The last innovation, after the deadband
    bool initialized{false}; ///< An update has run since construction or reset
};

/**
 * @brief Lightweight SISO disturbance observer runtime, from design::dob
 *
 * A failed design does not compile when constant-evaluated, the error naming its status; at run
 * time valid() is false, every update returns false and compensate() passes the command through.
 * An update whose innovation is not finite (a NaN or ±Inf reading or prediction) is refused and
 * the estimate stays: last_status() says which happened.
 */
template<typename T = float>
class DOB {
public:
    using scalar_type = scalar_type_t<T>;

    /** @brief An observer with no design to run: not valid() until it is assigned one. */
    constexpr DOB() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr DOB(const design::DOBResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : DOB(result.template as<T>()) {}

    /** @brief From its design. */
    constexpr DOB(const design::DOBResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : config_(design.config), valid_(detail::design_runs(design.success, design.status)) {}

    /**
     * @brief Update disturbance estimate from predicted and measured outputs.
     * @return false when the design failed or the innovation is not finite: the estimate is unchanged
     */
    [[nodiscard]] constexpr bool update(T y_predicted, T y_measured) {
        T innovation = y_measured - y_predicted;
        if (!valid_ || !damp::isfinite(damp::abs(innovation))) {
            return record(false); // a NaN or ±Inf would stay in d̂
        }

        const scalar_type innovation_mag_deadband = config_.innovation_deadband;

        if (innovation_mag_deadband > scalar_type{0} && damp::abs(innovation) < innovation_mag_deadband) {
            innovation = T{};
        }

        const scalar_type alpha = scalar_type{1} - config_.leak;
        state_.disturbance_hat = (static_cast<T>(alpha) * state_.disturbance_hat) + (static_cast<T>(config_.gain) * innovation);

        if (config_.clamp_enabled && config_.max_disturbance_magnitude > scalar_type{0}) {
            state_.disturbance_hat = detail::limit_magnitude(state_.disturbance_hat, config_.max_disturbance_magnitude);
        }

        state_.innovation = innovation;
        state_.initialized = true;
        return record(true);
    }

    /**
     * @brief Disturbance-compensated command (u = u_nominal - d_hat).
     */
    [[nodiscard]] constexpr T compensate(const T& u_nominal) const {
        return u_nominal - state_.disturbance_hat;
    }

    /** @brief Clear the estimate and the last innovation. */
    constexpr void reset() {
        state_ = DOBState<T>{};
        last_status_ = UpdateStatus::ok;
    }

    /** @brief The gains it runs. */
    [[nodiscard]] constexpr const auto& config() const { return config_; }
    /** @brief The estimate, the last innovation, and whether it has run. */
    [[nodiscard]] constexpr const auto& state() const { return state_; }
    /** @brief False when it was built from a failed design (or default-constructed). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /** @brief What the last update did: taken, or refused (update returned false). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

private:
    /** @brief Keep an update's outcome for last_status(), and pass it on. */
    constexpr bool record(bool taken) {
        last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused;
        return taken;
    }

    design::DOBConfig<T> config_{};
    DOBState<T>          state_{};
    bool                 valid_{false};
    UpdateStatus         last_status_{UpdateStatus::ok}; ///< What the last update did
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
DOB(const design::DOBResult<T>&) -> DOB<T>;

/**
 * @ingroup estimators
 * @brief Classical Pn^-1·Q disturbance observer runtime (bolt-on compensator), from design::classical_dob
 *
 * Drop it around an existing controller: feed it the measurement and your
 * controller's command each tick, and it returns the disturbance-compensated
 * command to apply. The Q·u path uses the command returned on the previous
 * tick, which is the one-sample plant delay classical_dob removes from Pn.
 *
 * A failed design does not compile when constant-evaluated, the error naming its status; at run
 * time valid() is false and step() passes the command through.
 *
 * last_status() says what the last step did with its measurement: taken, or refused. A
 * measurement that is not finite (a NaN or ±Inf), or any on an observer that is not valid(), is
 * refused: both filters and d̂ stay as they were, and the step returns the command less the d̂ it
 * holds. A command that is not finite is returned as it is but never held for the Q·u path, so a
 * NaN cannot reach the filters' state.
 *
 * @tparam NBn,NAn,NQn,NQd Plant/Q sizes (must match the design result)
 * @tparam T Scalar type (float or double)
 */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = float>
class ClassicalDOB {
public:
    using result_type = design::ClassicalDobResult<NBn, NAn, NQn, NQd, T>; ///< The design it runs

    /** @brief An observer with no design to run: not valid() until it is assigned one. */
    constexpr ClassicalDOB() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr ClassicalDOB(const design::ClassicalDobResult<NBn, NAn, NQn, NQd, U>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : ClassicalDOB(design.template as<T>()) {}

    /** @brief From its design. */
    constexpr ClassicalDOB(const result_type& design) // NOLINT(google-explicit-constructor): assign-from-design
        : fy_{.num = design.fy_num, .den = design.fy_den},
          fu_{.num = design.fu_num, .den = design.fu_den},
          valid_(detail::design_runs(design.success, design.status)) {}

    /**
     * @brief One tick: estimate d̂ from measurement @p y and return the command to apply,
     * u = u_command − d̂.
     *
     * The Q·u path takes the command returned on the previous tick, so apply the returned
     * value. d̂ is read back with @ref disturbance. A measurement that is not finite is refused
     * (last_status()): the filters and d̂ stay, and the command is u_command less the d̂ held.
     *
     * @param y         Measurement this tick
     * @param u_command Controller command this tick
     * @return u_command − d̂ (u_command unchanged when the design failed)
     */
    [[nodiscard]] constexpr T step(T y, T u_command) {
        if (!valid_) {
            last_status_ = UpdateStatus::refused;
            return u_command;
        }
        if (damp::isfinite(y)) {
            d_hat_ = fy_.step(y) - fu_.step(u_prev_);
            last_status_ = UpdateStatus::ok;
        } else {
            last_status_ = UpdateStatus::refused; // the filters skip the sample: a NaN would stay in their state
        }
        const T u = u_command - d_hat_;
        hold(u);
        return u;
    }

    /**
     * @brief Record the input the plant received, @p u_sat, when a stage after the observer
     *        clamped the command step() returned
     *
     * The Q·u path takes @p u_sat on the next tick, so the estimate d̂ does not absorb what the
     * clamp cut off. Same signature as the laws' back_calculate: a feedforward added before the
     * clamp is already part of @p u_sat, so @p u_ff does not enter.
     */
    constexpr void back_calculate(T u_sat, [[maybe_unused]] T u_ff = T{0}) {
        if (valid_) {
            hold(u_sat);
        }
    }

    /** @brief The disturbance estimate d̂ of the last step. */
    [[nodiscard]] constexpr T disturbance() const { return d_hat_; }
    /** @brief False when it was built from a failed design (or default-constructed). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /** @brief What the last step did with its measurement: taken, or refused (an observer that is not valid(), a measurement that is not finite). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Clear both filters, the estimate, the held command and the last status. */
    constexpr void reset() {
        fy_.reset();
        fu_.reset();
        d_hat_ = T{0};
        u_prev_ = T{0};
        last_status_ = UpdateStatus::ok;
    }

private:
    /** @brief Hold @p u for the Q·u path when it is finite; a NaN or ±Inf command keeps the last one. */
    constexpr void hold(T u) {
        if (damp::isfinite(u)) {
            u_prev_ = u;
        }
    }

    detail::IirDF2<result_type::NFyNum, result_type::NFyDen, T> fy_{};
    detail::IirDF2<NQn, NQd, T>                                 fu_{};
    T                                                           d_hat_{T{0}};
    T                                                           u_prev_{T{0}};
    UpdateStatus                                                last_status_{UpdateStatus::ok}; ///< What the last step did with its measurement
    bool                                                        valid_{false};
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T>
ClassicalDOB(const design::ClassicalDobResult<NBn, NAn, NQn, NQd, T>&) -> ClassicalDOB<NBn, NAn, NQn, NQd, T>;

} // namespace damp
