// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file dob.hpp
 * @brief Disturbance observers: Ohnishi's Pₙ⁻¹·Q disturbance observer (design::dob, DOB) and the
 *        innovation DOB on your own model's prediction (design::innovation_dob, InnovationDOB)
 *
 * Both take the design shape: `design::dob<NQ>(plant, Ts, design::DOBSpec{.bandwidth}, opts...)` on
 * the continuous nominal plant (or `(sys, design::DOBSpec{.bandwidth}, opts...)` on a discrete one),
 * and `design::innovation_dob({.bandwidth, .leak_time}, Ts, opts...)` in normal units, each with a
 * DisturbanceLimits that the runtime reads and moves with disturbance_limits() and set_limits(opts...).
 *
 * @code
 * using namespace damp;
 * constexpr double kTs = 1e-3;
 * constexpr StateSpace kPlant{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}}; // 10/(s + 10)
 * constexpr auto kDob = design::dob<2>(kPlant, kTs, design::DOBSpec{.bandwidth = 200.0});
 * static constinit DOB dob{kDob.as<float>()}; // a failed design does not compile
 *
 * float tick(float y, float u_command) {
 *     return dob.step(y, u_command); // the command less the disturbance estimate
 * }
 * @endcode
 */

#include "damp/backend.hpp"                // damp::array
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate_box.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export
#include "damp/law.hpp"                      // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zpk.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

/** @brief The limits of a disturbance observer as it holds them: the box it clamps d̂ into, unbounded by default. */
template<typename T = double>
struct DOBLimits {
    Bounds<1, T> disturbance{}; ///< Clamp box applied to d̂ after each update (from DisturbanceLimits; unbounded by default)

    /** @brief Whether the limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return disturbance.valid(); }

    /** @brief The limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr DOBLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::DOBLimits;

} // namespace detail

/**
 * @struct InnovationDOBSpec
 * @brief Tunes an innovation DOB in physical units, by its bandwidth and its leak time.
 *
 * `design::innovation_dob` takes it, as in `design::innovation_dob({.bandwidth = 50.0, .leak_time = 2.0}, kTs)`,
 * and `InnovationDOB::gains()` and `InnovationDOB::set_gains(g)` read and write it.
 *
 * Each update is d̂ ← (1 − leak)·d̂ + innovation_weight·ν, with the innovation ν = y − ŷ that the caller
 * forms. When the caller's prediction ŷ carries d̂, ν is d − d̂, and d̂ follows d as a first-order lag at
 * the bandwidth. The weight is then @f$1 - e^{-\omega_b T_s}@f$ and the pole @f$e^{-\omega_b T_s}@f$,
 * exact for a d held over the period. The leak is given as a time constant τ, with
 * @f$\text{leak} = 1 - e^{-T_s/\tau}@f$. With no innovation d̂ decays as @f$e^{-t/\tau}@f$.
 *
 * @tparam T Scalar type (deduced from bandwidth when the type is named)
 */
template<typename T = double>
struct InnovationDOBSpec {
    T                        bandwidth{};     ///< Bandwidth ωb at which d̂ follows d [rad/s], finite and > 0
    damp::type_identity_t<T> leak_time{T{0}}; ///< Time constant τ with which d̂ decays between innovations [s], ≥ 0; 0 (the default) or max() is no leak, an integrator

    /** @brief The same tuning in another scalar: a leak time left unbounded stays unbounded. */
    template<typename U>
    [[nodiscard]] constexpr InnovationDOBSpec<U> as() const {
        static_assert(detail::member_count<InnovationDOBSpec> == 2, "InnovationDOBSpec: a member added here needs a line in as<U>()");
        const auto leak_u = damp::as<U>(Bounds<1, T>{.lower = ColVec<1, T>{T{0}}, .upper = ColVec<1, T>{leak_time}}).upper(0); // Bounds::as reads max()/4 and above as unbounded
        return InnovationDOBSpec<U>{static_cast<U>(bandwidth), leak_u};
    }
};

/**
 * @struct InnovationDeadband
 * @brief Makes a disturbance observer ignore an innovation smaller than the threshold.
 *
 * Sensor noise and quantization then do not walk the estimate. Left out, there is no deadband. A
 * threshold that is negative or not finite is refused (`DesignStatus::invalid_parameter`).
 */
template<typename T = double>
struct InnovationDeadband {
    using option_kind = kind::InnovationDeadband; ///< Design option kind
    T threshold{T{0}};                            ///< An innovation ν with |ν| below this is taken as 0 [units of y], ≥ 0 (default 0: no deadband)
};

/**
 * @brief Innovation DOB design: its tuning, the per-sample innovation weight and leak
 *        it runs at Ts, its deadband and limits, and the status.
 */
template<typename T = double>
struct [[nodiscard]] InnovationDOBResult {
    InnovationDOBSpec<T> gains{};                                 ///< Bandwidth ωb and leak time constant τ
    T                    innovation_weight{};                     ///< The share of the innovation an update takes, 1 − exp(−ωb·Ts)
    T                    leak{};                                  ///< The share of d̂ an update forgets, 1 − exp(−Ts/τ) (0: an integrator)
    T                    Ts{};                                    ///< Update sample period [s]
    T                    deadband{};                              ///< Innovation deadband threshold (0 if disabled)
    detail::DOBLimits<T> limits{};                                ///< Clamp box applied to d̂ (from DisturbanceLimits; unbounded if omitted)
    T                    steady_state_gain{};                     ///< innovation_weight / leak: the d̂ a constant innovation of 1, not fed back, settles at (0 for an integrator, which has none)
    bool                 success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus         status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr InnovationDOBResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/** @brief The leak time left unbounded: max()/4 and above, as Bounds reads an end, or 0. */
template<typename T>
[[nodiscard]] constexpr bool no_leak(T leak_time) {
    return leak_time == T{0} || leak_time >= damp::numeric_limits<T>::max() / T{4};
}

/**
 * @brief The per-sample innovation weight and leak of @p spec at @p Ts, each 1 − e^{−x} without the
 *        cancellation at small x (one_minus_exp_neg_over_x); nullopt for a bandwidth that is not
 *        finite and positive or a leak time that is negative or not finite
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<damp::pair<T, T>> innovation_dob_rates(const design::InnovationDOBSpec<T>& spec, T Ts) {
    if (!damp::finite_positive(spec.bandwidth) || !damp::finite_non_negative(spec.leak_time) || !damp::finite_positive(Ts)) {
        return damp::nullopt;
    }
    const T x = spec.bandwidth * Ts;
    const T gain = x * one_minus_exp_neg_over_x(x);
    T       leak{0};
    if (!no_leak(spec.leak_time)) {
        const T y = Ts / spec.leak_time;
        leak = y * one_minus_exp_neg_over_x(y);
    }
    if (!damp::isfinite(gain) || !damp::isfinite(leak)) {
        return damp::nullopt;
    }
    return damp::pair<T, T>{gain, leak};
}

/** @brief An InnovationDOB's gains and limits: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<typename T, EstimateParts Parts = EstimateParts::box, Checked C = Checked::at_run_time>
struct InnovationDOBGainSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    design::InnovationDOBSpec<T>                      gains{};    ///< The bandwidth and leak time
    T                                                 weight{};   ///< Per-sample innovation weight
    T                                                 leak{};     ///< Per-sample leak
    T                                                 Ts{};       ///< [s] The design's period, for set_gains
    T                                                 deadband{}; ///< |ν| below this is 0
    [[no_unique_address]] estimate_box_t<1, T, Parts> limits{};   ///< The box d̂ is clamped into: none where a `constexpr` design has no DisturbanceLimits
};

} // namespace detail

namespace design {

/** @brief The InnovationDOB's per-sample rates under the designs' own detail: design::innovation_dob forms them as the observer's set_gains does. */
namespace detail {

using ::damp::detail::innovation_dob_rates;

/** @brief The options design::innovation_dob takes: the box it clamps d̂ into and its innovation deadband. */
using innovation_dob_options = option_set<kind::DisturbanceLimits, kind::InnovationDeadband>;

/** @brief The options design::dob takes: the box it clamps d̂ into. */
using dob_options = option_set<kind::DisturbanceLimits>;

/** @brief The box of the DisturbanceLimits among @p opts on one disturbance, in T (none: unbounded). */
template<typename T, typename... Opts>
[[nodiscard]] constexpr Bounds<1, T> disturbance_box_of(const Opts&... opts) {
    using Given = option_t<kind::DisturbanceLimits, DisturbanceLimits<1, T>, Opts...>;
    if constexpr (Given::disturbances != 1) {
        static_assert(Given::disturbances == 1, "A disturbance observer estimates one disturbance: DisturbanceLimits{.lower = lo, .upper = hi}, one entry at each end.");
        return Bounds<1, T>{};
    } else {
        const auto o = option<kind::DisturbanceLimits>(DisturbanceLimits<1, T>{}, opts...);
        return limit_box<1, T>(o.lower, o.upper);
    }
}

} // namespace detail

/**
 * @brief Designs an innovation DOB updated every Ts, tuned in physical units by a bandwidth and a leak time.
 *
 * Designs an innovation disturbance observer, which estimates a disturbance from the error of a prediction
 * you form with your own model, linear or not. Each update moves the estimate d̂ by a share of the
 * innovation ν = y − ŷ. When your prediction ŷ carries d̂, d̂ follows d as a first-order lag at the
 * bandwidth. This observer takes no plant model, where `design::dob` inverts a nominal plant. The result
 * runs on InnovationDOB, `InnovationDOB dob{res.as<float>()}` or `Law<kRes, float>`: each tick
 * `dob.update(y_model, y)`, then `u = dob.compensate(u_nominal)`.
 *
 * `compensate` subtracts d̂ from the command as it is, so d̂, the prediction, and the reading are all in
 * the command's units. Form them from one period of your model, scaled to those units. For a motor's
 * speed, @f$J \dot\omega = u + d@f$, one period reads
 * @f$(J/T_s)\,\omega_k = (J/T_s)\,\omega_{k-1} + u_{k-1} + d@f$. The reading is then
 * @f$(J/T_s)\,\omega_k@f$ and the prediction @f$(J/T_s)\,\omega_{k-1} + u_{k-1} + \hat d@f$, both in
 * N·m, and the innovation is @f$d - \hat d@f$.
 *
 * Each update is d̂ ← (1 − leak)·d̂ + innovation_weight·ν. The weight comes from the bandwidth ωb, and the
 * lag is exact for a d held over the period. The leak comes from the time constant τ, `leak_time`. With
 * τ = 0 (the default) or unbounded there is no leak, and the observer is an integrator.
 *
 * @code
 * // A motor's speed: J ω̇ = u + d, with u the torque command and d the torque the model leaves out [N·m]
 * constexpr double kTs = 1e-3;
 * constexpr double kJ = 2e-4; // [kg·m²]
 * constexpr auto   kDob = design::innovation_dob(
 *     {.bandwidth = 50.0, .leak_time = 2.0},
 *     kTs,
 *     design::DisturbanceLimits{.lower = {-0.5}, .upper = {0.5}});
 *
 * static constinit InnovationDOB dob{kDob.as<float>()}; // a failed design does not compile
 *
 * // The prediction and the reading in the command's units, N·m: the speed times J/Ts
 * constexpr float kScale = static_cast<float>(kJ / kTs);
 * float           speed_last = 0.0F; // the last reading [rad/s]
 * float           u_last = 0.0F;     // the torque applied over the last period [N·m]
 *
 * // Each tick, with the speed read and the speed loop's command
 * float tick(float speed, float u_nominal) {
 *     dob.update(kScale * speed_last + u_last + dob.disturbance_estimate(), kScale * speed); // ν = d − d̂
 *     const float u = dob.compensate(u_nominal); // u_nominal − d̂: the load cancelled
 *     speed_last = speed;
 *     u_last = u;
 *     return u;
 * }
 * @endcode
 *
 * @param spec The tuning: the bandwidth and the leak time.
 * @param Ts The period between updates [s], finite and positive.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref InnovationDOBResult, with the per-sample innovation weight and leak it runs at Ts.
 *
 * @par Errors
 * - `invalid_sample_time`: Ts is not finite and positive.
 * - `invalid_parameter`: the bandwidth is not finite and positive; the leak time is negative or not
 *   finite; the weight or the leak is not finite at Ts; the DisturbanceLimits is not a box (an end is NaN
 *   or ±Inf, or the lower end is above the upper one); or the deadband is negative or not finite.
 *
 * @par Algorithm
 * The innovation weight w and the leak are
 * @f[
 *   w = 1 - e^{-\omega_b T_s}, \qquad \text{leak} = 1 - e^{-T_s/\tau},
 * @f]
 * each formed as @f$1 - e^{-x}@f$ without the cancellation at small x. With both, the pole is
 * @f$e^{-T_s/\tau} - w@f$.
 *
 * @see "Disturbance Observer-Based Control" (S. Li et al., CRC Press, 2016)
 */
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr InnovationDOBResult<T> innovation_dob(const InnovationDOBSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::innovation_dob_options::check<Opts...>();
    using Result = InnovationDOBResult<T>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    const auto         rates = detail::innovation_dob_rates(spec, Ts);
    const Bounds<1, T> box = detail::disturbance_box_of<T>(opts...);
    const T            deadband = static_cast<T>(detail::option<kind::InnovationDeadband>(InnovationDeadband<T>{}, opts...).threshold);
    if (!rates || !box.valid() || !damp::finite_non_negative(deadband)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{
        .gains = spec,
        .innovation_weight = rates->first,
        .leak = rates->second,
        .Ts = Ts,
        .deadband = deadband,
        .limits = {box},
        .steady_state_gain = (rates->second > T{0}) ? (rates->first / rates->second) : T{0},
    };
    return detail::set_status(out, DesignStatus::ok);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto innovation_dob(const InnovationDOBSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return innovation_dob(spec, T{0}, opts...);
}

/**
 * @struct DOBSpec
 * @brief Sets the Q filter of a disturbance observer, as in `DOBSpec{.bandwidth = 200.0}`.
 *
 * Q is NQ first-order low-pass sections in series, each with its pole at @f$p = e^{-\omega_q T_s}@f$ and
 * unity DC gain: @f$Q(z) = \left(\frac{1 - p}{1 - p z^{-1}}\right)^{NQ}@f$. NQ is the template argument
 * of `design::dob<NQ>`. The scalar is deduced from `bandwidth`, and the design converts it to
 * the plant's.
 */
template<typename T = double>
struct DOBSpec {
    using option_kind = kind::DOBSpec; ///< Design option kind (`design::dob` spec)
    T bandwidth{};                     ///< Corner frequency ωq of each Q-filter section [rad/s], finite and > 0

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr DOBSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief DOBSpec{.bandwidth = w}: the scalar is w's, double for an integer (a guide, so clang deduces it inside a template too). */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
DOBSpec(T) -> DOBSpec<detail::literal_scalar_t<T>>;

} // namespace design

namespace detail {

/**
 * @brief The step 1 − p of each of Q's sections at @p Ts, p = e^{−ω_q·Ts}, without the cancellation at
 *        a slow Q (one_minus_exp_neg_over_x); nullopt for an ω_q or a Ts that is not finite and
 *        positive, or a product that is not: design::dob's and DOB::set_gains's one check
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<T> dob_step(const design::DOBSpec<T>& spec, T Ts) {
    const T x = spec.bandwidth * Ts;
    if (!damp::finite_positive(spec.bandwidth) || !damp::finite_positive(Ts) || !damp::finite_positive(x)) {
        return damp::nullopt;
    }
    return x * one_minus_exp_neg_over_x(x);
}

} // namespace detail

namespace design {

namespace detail {

using ::damp::detail::dob_step;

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
 * @brief Design result for the disturbance observer, Ohnishi's Pₙ⁻¹·Q.
 *
 * For analysis it holds the two digital filters as polynomials in @f$z^{-1}@f$: @f$F_y = Q P_n^{-1}@f$ on
 * the measurement y, and @f$F_u = Q@f$ on the applied input u. The disturbance estimate is
 * @f$\hat d = F_y(y) - F_u(u)@f$.
 *
 * The runtime forms the same d̂ as @f$Q(P_n^{-1} y - u)@f$: @f$P_n^{-1}@f$ from the plant's polynomials,
 * then Q as its NQ first-order sections, each @f$s \leftarrow s + (1 - p)(x - s)@f$ with the step 1 − p
 * held as it was designed (`q_step`). There are two reasons. @f$F_y(y) - F_u(u)@f$ is the difference of two
 * large outputs, and in float the expanded @f$(1 - p z^{-1})^{NQ}@f$ cannot hold its repeated pole near 1.
 *
 * @tparam NBn,NAn Coefficients of the nominal plant Pₙ = Bn/An (in z⁻¹)
 * @tparam NQn,NQd Coefficients of the Q filter Qn/Qd (in z⁻¹)
 */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = double>
struct [[nodiscard]] DOBResult {

    static constexpr size_t NFyNum = NQn + NAn - 1; ///< Coefficients of Qn·An
    static constexpr size_t NFyDen = NQd + NBn - 1; ///< Coefficients of Qd·Bn

    DOBSpec<T>             gains{};                                 ///< Q-filter corner frequency ωq
    damp::array<T, NFyNum> fy_num{};                                ///< Measurement filter Fy = Q·Pₙ⁻¹ numerator Qn·An (in z⁻¹)
    damp::array<T, NFyDen> fy_den{};                                ///< Measurement filter Fy denominator Qd·Bn (in z⁻¹)
    damp::array<T, NQn>    fu_num{};                                ///< Input filter Fu = Q numerator Qn (in z⁻¹)
    damp::array<T, NQd>    fu_den{};                                ///< Input filter Fu denominator Qd (in z⁻¹)
    damp::array<T, NBn>    pn_num{};                                ///< Nominal plant numerator Bn (in z⁻¹, one-sample delay stripped); denominator of Pₙ⁻¹
    damp::array<T, NAn>    pn_den{};                                ///< Nominal plant denominator An (in z⁻¹); numerator of Pₙ⁻¹
    T                      q_step{};                                ///< The smoothing step 1 − p of each of Q's first-order sections, one fewer than Qd's coefficients: s ← s + (1 − p)·(x − s)
    T                      Ts{};                                    ///< The period the filters run at [s]: the discrete plant's own, or the one a continuous plant was sampled at
    detail::DOBLimits<T>   limits{};                                ///< Clamp box applied to d̂ (from DisturbanceLimits; unbounded if omitted)
    bool                   success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus           status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr DOBResult<NBn, NAn, NQn, NQd, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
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

namespace detail {

/**
 * @brief The DOB of a nominal plant and a Q filter given as z⁻¹ polynomials: Fy = Q·Pₙ⁻¹
 *        = (Qn·An)/(Qd·Bn) and Fu = Q = Qn/Qd, refused unless both are causal and stable
 *
 * Pₙ = Bn/An is the sampled plant with its one-sample ZOH delay removed, y[k+1] = a·y[k] + b·u[k]
 * being Bn = {b}, An = {1, −a}; the runtime supplies that delay by feeding the previous command
 * to Q. Q is NQd − 1 identical first-order sections, Qd = (1 − p·z⁻¹)^(NQd−1) and Qn = {(1 − p)^(NQd−1)},
 * whose step @p q_step = 1 − p the runtime runs them on. Refused with non_finite_model for a coefficient
 * that is not finite, with singular for a leading coefficient of Bn, An, or Qd that is zero to
 * rounding (no causal realization), and with not_stabilizable for a Bn or a Qd that is not
 * Schur-stable (every zero of Bn becomes a pole of Fy).
 */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = double>
constexpr DOBResult<NBn, NAn, NQn, NQd, T> dob_from(
    const damp::array<T, NBn>& Bn,
    const damp::array<T, NAn>& An,
    const damp::array<T, NQn>& Qn,
    const damp::array<T, NQd>& Qd,
    T                          q_step
) {
    static_assert(NQn == 1 && NQd >= 2, "Q is first-order sections, each (1 − p)/(1 − p·z⁻¹): one numerator coefficient and a denominator of degree NQ ≥ 1.");
    using Result = DOBResult<NBn, NAn, NQn, NQd, T>;
    if (!finite_coefficients(Bn) || !finite_coefficients(An) || !finite_coefficients(Qn) || !finite_coefficients(Qd) || !damp::isfinite(q_step)) {
        return refused<Result>(DesignStatus::non_finite_model);
    }
    if (leading_coefficient_negligible(Bn) || leading_coefficient_negligible(An) || leading_coefficient_negligible(Qd)) {
        return refused<Result>(DesignStatus::singular); // not causally realizable
    }
    if (!schur_stable(Bn) || !schur_stable(Qd)) {
        return refused<Result>(DesignStatus::not_stabilizable); // Fy or Fu unstable
    }
    Result result{
        .fy_num = convolve_poly(Qn, An), // Q·Pn^-1 numerator
        .fy_den = convolve_poly(Qd, Bn), // Q·Pn^-1 denominator
        .fu_num = Qn,
        .fu_den = Qd,
        .pn_num = Bn,
        .pn_den = An,
        .q_step = q_step,
    };
    return set_status(result, DesignStatus::ok);
}

/** @brief dob_from of a Q whose step is read from its first section's pole: 1 − p, p = −Qd[1]/NQ. */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = double>
constexpr DOBResult<NBn, NAn, NQn, NQd, T>
dob_from(const damp::array<T, NBn>& Bn, const damp::array<T, NAn>& An, const damp::array<T, NQn>& Qn, const damp::array<T, NQd>& Qd) {
    return dob_from(Bn, An, Qn, Qd, T{1} + (Qd[1] / static_cast<T>(NQd - 1)));
}

/** @brief The coefficients of (1 − p·z⁻¹)^N, z⁻⁰ first: Q's denominator, N sections at the pole p. */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::array<T, N + 1> binomial_sections(T p) {
    damp::array<T, N + 1> c{};
    c[0] = T{1};
    for (size_t n = 0; n < N; ++n) {
        for (size_t k = n + 1; k > 0; --k) {
            c[k] -= p * c[k - 1];
        }
    }
    return c;
}

/**
 * @brief design::dob once its call compiles: the options checked, the model
 *        sampled_model builds (@p sys in its own domain, or sampled at @p Ts by ZOH), its z⁻¹
 *        polynomials with the one-sample delay removed, the Q filter of NQ sections, then the kernel
 */
template<size_t NQ, Domain D, size_t NX, typename T, size_t NW, size_t NV, typename... Opts>
constexpr DOBResult<NX, NX + 1, 1, NQ + 1, T>
dob_with(const StateSpace<NX, 1, 1, T, NW, NV>& sys, T Ts, const DOBSpec<T>& spec, const Opts&... opts) {
    dob_options::check<Opts...>();
    using Result = DOBResult<NX, NX + 1, 1, NQ + 1, T>;
    const auto m = sampled_model(sys, Ts, D);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    const Bounds<1, T> box = disturbance_box_of<T>(opts...);
    const auto         step = dob_step(spec, m.law.Ts);
    if (!step || !box.valid() || m.law.D(0, 0) != T{0}) {
        return refused<Result>(DesignStatus::invalid_parameter); // a plant with feedthrough has no one-sample delay to remove
    }
    //! Pₙ(z) = num/den, z^NX first, num[0] = 0: in z⁻¹ with one delay removed, Bn = num[1…], An = den.
    const auto             tf = ::damp::ss2tf(m.law);
    damp::array<T, NX>     Bn{};
    damp::array<T, NX + 1> An{};
    for (size_t i = 0; i < NX; ++i) {
        Bn[i] = tf.num[i + 1];
    }
    for (size_t i = 0; i <= NX; ++i) {
        An[i] = tf.den[i];
    }
    T gain{1};
    for (size_t n = 0; n < NQ; ++n) {
        gain *= *step;
    }
    Result out = dob_from(Bn, An, damp::array<T, 1>{gain}, binomial_sections<NQ>(damp::exp(-spec.bandwidth * m.law.Ts)), *step);
    out.gains = out.success ? spec : DOBSpec<T>{};
    out.Ts = m.law.Ts;
    out.limits = {box};
    return out;
}


/** @brief The kinds design::dob's spec takes: a DOBSpec, by its type. */
using dob_spec = spec_set<kind::DOBSpec>;

/**
 * @brief design::dob once the spec in its slot is read: a DOBSpec, in the
 *        plant's scalar. Anything else there, bare braces included, does not compile.
 */
template<size_t NQ, Domain D, size_t NX, typename T, size_t NW, size_t NV, typename Spec, typename... Opts>
constexpr DOBResult<NX, NX + 1, 1, NQ + 1, T> dob_spec_of(const StateSpace<NX, 1, 1, T, NW, NV>& sys, T Ts, const Spec& spec, const Opts&... opts) {
    if constexpr (!dob_spec::check<Spec>()) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(spec);
        (static_cast<void>(opts), ...);
        return DOBResult<NX, NX + 1, 1, NQ + 1, T>{}; // the message says why: nothing further
    } else {
        return dob_with<NQ, D>(sys, Ts, DOBSpec<T>{static_cast<T>(spec.bandwidth)}, opts...);
    }
}
} // namespace detail

/**
 * @brief Designs the disturbance observer of a continuous nominal plant sampled at Ts, with a Q filter of NQ
 *        first-order sections.
 *
 * Designs a disturbance observer (DOB, Ohnishi's Pₙ⁻¹·Q), which adds to an existing controller an estimate
 * of the disturbance at the plant's input. It forms that estimate from a nominal plant model and a low-pass
 * Q filter, and subtracts it from the command. `design::innovation_dob` is the observer that takes your own
 * model's prediction and no plant, and `design::eso` the extended-state observer (ADRC is that observer
 * plus state feedback). The result runs on DOB, `DOB dob{res.as<float>()}` or `Law<kRes, float>`: each tick
 * `u = dob.step(y, u_command)`.
 *
 * With d the disturbance at the plant's input,
 * @f[
 *   y = P\,(u + d), \qquad \hat d = Q\,(P_n^{-1} y - u) \approx Q\,d, \qquad
 *   u = u_{\text{command}} - \hat d ,
 * @f]
 * and the estimate is exact at DC when @f$P = P_n@f$.
 *
 * The plant is discretized by ZOH at Ts. Pₙ is the sampled plant with its one-sample delay removed, and
 * the runtime supplies that delay by feeding Q the previous command. Q is NQ first-order sections with
 * unity DC gain, @f$\bigl((1 - p)/(1 - p z^{-1})\bigr)^{NQ}@f$ with @f$p = e^{-\omega_q T_s}@f$.
 *
 * The filter on y, Q·Pₙ⁻¹, has a pole at every zero of the sampled plant, so those zeros must lie inside
 * the unit circle. Sampling adds zeros of its own:
 *
 * - A plant of relative degree two has one near z = −1. For a pure double integrator it is on the unit
 *   circle, and the design is refused. For 1/(s(s+1)) it is just inside, z₀ = −0.997 at Ts = 0.01, and
 *   the design passes. The filter on y then amplifies noise near the Nyquist frequency by about
 *   1/(1 − |z₀|), which more sections of Q attenuate.
 * - A plant of relative degree three or more has one outside, and the design is refused. Give such a plant
 *   a nominal model of lower order with the same DC gain.
 *
 * @code
 * constexpr double     kTs = 1e-3;
 * constexpr StateSpace kPlant{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}}; // 10/(s + 10)
 * constexpr auto kDob = design::dob<2>(
 *     kPlant,
 *     kTs,
 *     design::DOBSpec{.bandwidth = 200.0},
 *     design::DisturbanceLimits{.lower = {-3.0}, .upper = {3.0}});
 *
 * static constinit DOB dob{kDob.as<float>()};
 * // each tick: u = dob.step(y, u_command);
 * @endcode
 *
 * @tparam NQ The number of first-order sections of Q (≥ 1).
 * @param plant The continuous SISO nominal plant, strictly proper (D = 0).
 * @param Ts The period the observer runs at [s], finite and positive.
 * @param spec The Q filter's corner, a DOBSpec.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref DOBResult, with the filters Fy and Fu, the plant's polynomials, Q's step, and the limits.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is not continuous, or Ts is not finite and positive.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `invalid_parameter`: `bandwidth` is not finite and positive; the plant has feedthrough (D ≠ 0); or
 *   the DisturbanceLimits is not a box (an end is NaN or ±Inf, or the lower end is above the upper one).
 * - `singular`: the sampled plant has no causal inverse, as a leading coefficient is zero to rounding.
 * - `not_stabilizable`: a zero of the sampled plant is on or outside the unit circle, and would be a pole
 *   of the filter on y.
 *
 * @par Algorithm
 * The runtime runs Pₙ⁻¹ in direct form II on the plant's polynomials, subtracts the previous command, then
 * runs Q as its NQ first-order sections, each s ← s + (1 − p)·(x − s) with the design's step 1 − p. The
 * result is that of the design's two filters, Fy(y) − Fu(u), to rounding. Q expanded to one direct form,
 * @f$(1 - p z^{-1})^{NQ}@f$, would leave its DC gain to rounding in float for a slow Q of two sections or
 * more, with @f$\omega_q T_s@f$ below about 10⁻².
 *
 * @see "Disturbance Observer-Based Control" (S. Li et al., CRC Press, 2016)
 * @see "Robust Motion Control by Disturbance Observer" (Ohnishi et al., 1996)
 */
template<size_t NQ = 1, size_t NX, typename T, size_t NW, size_t NV, typename Spec = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto dob(const StateSpace<NX, 1, 1, T, NW, NV>& plant, damp::type_identity_t<T> Ts, const Spec& spec = Spec{}, const Opts&... opts) {
    static_assert(NQ >= 1, "design::dob<NQ>: Q has at least one section.");
    return detail::dob_spec_of<NQ, detail::Domain::sampled>(plant, Ts, spec, opts...);
}

/**
 * @brief Designs the disturbance observer of a discrete nominal plant at its own Ts, with the poles of Q at
 *        exp(−ωq·Ts).
 *
 * It takes the plant's own model, at its own period, in place of the ZOH model at Ts. The rest is the
 * sampled form's, its other errors included.
 *
 * @tparam NQ The number of first-order sections of Q (≥ 1).
 * @param sys The discrete SISO nominal plant, strictly proper (D = 0).
 * @param spec The Q filter's corner, a DOBSpec.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref DOBResult at the plant's period.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is not discrete.
 */
template<size_t NQ = 1, size_t NX, typename T, size_t NW, size_t NV, typename Spec = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Spec>)
[[nodiscard]] constexpr auto dob(const StateSpace<NX, 1, 1, T, NW, NV>& sys, const Spec& spec = Spec{}, const Opts&... opts) {
    static_assert(NQ >= 1, "design::dob<NQ>: Q has at least one section.");
    return detail::dob_spec_of<NQ, detail::Domain::plant>(sys, T{0}, spec, opts...);
}

} // namespace design

namespace detail {

/**
 * @brief An IIR filter's coefficients in z⁻¹, over the denominator's leading one
 *
 * @tparam Nnum Numerator coefficients
 * @tparam Nden Denominator coefficients
 */
template<size_t Nnum, size_t Nden, typename T>
struct MonicIir {
    damp::array<T, Nnum> num{}; ///< Numerator (z⁻¹), over the denominator's leading coefficient
    damp::array<T, Nden> den{}; ///< Denominator (z⁻¹), over its leading coefficient: den[0] = 1

    /**
     * @brief The filter @p n / @p d with both divided through by d[0]; nullopt for a d[0] it cannot
     *        divide by (zero, not finite, or subnormal: invertible()) or a coefficient that overflows
     */
    [[nodiscard]] static constexpr damp::optional<MonicIir> of(const damp::array<T, Nnum>& n, const damp::array<T, Nden>& d) {
        if (!invertible(d[0])) {
            return damp::nullopt;
        }
        MonicIir f{};
        bool     finite = true;
        for (size_t i = 0; i < Nnum; ++i) {
            f.num[i] = n[i] / d[0];
            finite = finite && damp::isfinite(f.num[i]);
        }
        f.den[0] = T{1};
        for (size_t i = 1; i < Nden; ++i) {
            f.den[i] = d[i] / d[0];
            finite = finite && damp::isfinite(f.den[i]);
        }
        if (!finite) {
            return damp::nullopt;
        }
        return f;
    }
};

/**
 * @brief A Direct-Form-II filter's delay states, ticked on coefficients held elsewhere (MonicIir)
 */
template<size_t Nnum, size_t Nden, typename T>
struct IirDF2 {
    static constexpr size_t Nstate = ((Nnum > Nden) ? Nnum : Nden) - 1; ///< Delay states

    damp::array<T, Nstate> w{}; ///< w[0] = most recent state

    /** @brief One sample through the filter @p f (den[0] = 1: no division). */
    constexpr T step(const MonicIir<Nnum, Nden, T>& f, T x) {
        T w0 = x;
        for (size_t i = 1; i < Nden; ++i) {
            w0 -= f.den[i] * w[i - 1];
        }
        T y = f.num[0] * w0;
        for (size_t i = 1; i < Nnum; ++i) {
            y += f.num[i] * w[i - 1];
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

/** @brief A DOB's filters and limits: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<size_t NBn, size_t NAn, typename T, EstimateParts Parts = EstimateParts::box, Checked C = Checked::at_run_time>
struct DOBGainSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    design::DOBSpec<T>                                gains{};      ///< Q's corner ω_q
    MonicIir<NAn, NBn, T>                             inverse{};    ///< Pₙ⁻¹ = Aₙ/Bₙ on the measurement
    T                                                 q_step{T{0}}; ///< 1 − p, the step of each of Q's sections
    T                                                 Ts{};         ///< [s] The design's period, for set_gains
    [[no_unique_address]] estimate_box_t<1, T, Parts> limits{};     ///< The box d̂ is clamped into: none where a `constexpr` design has no DisturbanceLimits
};

} // namespace detail

/**
 * @brief Runs an innovation DOB, which estimates a disturbance from the error of your model's prediction
 *        and subtracts it from the command.
 *
 * Each tick, predict the output with your own model, call `update` with the prediction and the reading, and
 * pass the command through `compensate`:
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kDob = design::innovation_dob(
 *     {.bandwidth = 50.0, .leak_time = 2.0},
 *     kTs,
 *     design::DisturbanceLimits{.lower = {-5.0}, .upper = {5.0}});
 *
 * static constinit InnovationDOB dob{kDob.as<float>()}; // a failed design does not compile
 * // each tick, with y_model your model's prediction (d̂ in it) and y the reading, in the command's units:
 * dob.update(y_model, y);
 * u = dob.compensate(u_nominal);
 * @endcode
 *
 * The estimate, `disturbance_estimate()`, settles at the disturbance only when your prediction includes it.
 * It is in the units of the innovation, and `compensate` subtracts it as it is: give the prediction and the
 * reading in the command's units. For a motor's speed, @f$J \dot\omega = u + d@f$, the reading is
 * @f$(J/T_s)\,\omega_k@f$ and the prediction @f$(J/T_s)\,\omega_{k-1} + u_{k-1} + \hat d@f$, both in N·m;
 * `design::innovation_dob` shows that tick whole.
 *
 * | Member | What it is |
 * | --- | --- |
 * | update(y_predicted, y_measured) | one sample: moves the estimate by a share of the innovation |
 * | compensate(u_nominal) | the command less the estimate |
 * | disturbance_estimate(), innovation() | the estimate d̂, and the last update's innovation after the deadband |
 * | gains(), set_gains(g) | the bandwidth and the leak time in force (design::InnovationDOBSpec), changed at run time |
 * | disturbance_limits(), set_limits(opts...) | the limits on the estimate, as the option `DisturbanceLimits`; changes them at run time |
 * | innovation_weight(), leak(), deadband() | the share of the innovation an update takes, the share of the estimate it forgets, and the innovation below which it takes 0 |
 * | sample_time(), valid(), last_status(), reset() | the design's period; whether the design succeeded; whether the last update was taken; back to an estimate of 0 |
 *
 * An update whose innovation is not finite is refused: the estimate stays as it was, and `last_status()`
 * says so.
 *
 * A failed design does not compile when constant-evaluated, and the error names its status. At run time
 * `valid()` is false, every update is refused, and `compensate` returns the command as it is.
 *
 * @par Algorithm
 * With the innovation @f$\nu = y - \hat y@f$, taken as 0 inside the deadband, each update computes
 * @f[
 *   \hat d \leftarrow (1 - \text{leak})\,\hat d + w\,\nu, \qquad
 *   w = 1 - e^{-\omega_b T_s}, \qquad \text{leak} = 1 - e^{-T_s/\tau},
 * @f]
 * then clamps @f$\hat d@f$ into its box. w is `innovation_weight()`.
 *
 * @tparam T     Scalar type (default: float).
 * @tparam Gains Where the gains and the limits are stored: `void` (the default) for members that `set_gains`
 *               and `set_limits` change. `Law<kRes, T>` names the type that holds them as constants.
 */
template<typename T = float, typename Gains = void>
class InnovationDOB {
    using Store = detail::gain_store_t<Gains, detail::InnovationDOBGainSet<T>>; ///< The gains' and limits' storage
    static constexpr bool kHeld = !Store::constant;                             ///< They are members: set_gains and set_limits change them

public:
    using scalar_type = T; ///< The scalar

private:
    // ---- members ------------------------------------------------------------------------

    /**
     * @brief The gains, their per-sample rates, the design's period, the deadband, and the box on d̂:
     *        members, or no storage on a `constexpr` design's Law<kRes, T>.
     */
    [[no_unique_address]] Store k_{};

    T d_hat_{0};      ///< d̂
    T innovation_{0}; ///< The last innovation, after the deadband

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

    UpdateStatus last_status_{UpdateStatus::ok}; ///< What the last update did

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs an observer with no design, which is not `valid()` until it is assigned one. */
    constexpr InnovationDOB() = default;

    /** @brief Constructs the observer from a design in another scalar. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr InnovationDOB(const design::InnovationDOBResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : InnovationDOB(damp::as<T>(result)) {}

    /** @brief Constructs the observer from its design, at an estimate of 0. */
    constexpr InnovationDOB(const design::InnovationDOBResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(design.success, design.status, detail::innovation_dob_rates(design.gains, design.Ts).has_value())) {
        if constexpr (kHeld) {
            k_.set.gains = design.gains;
            k_.set.weight = design.innovation_weight;
            k_.set.leak = design.leak;
            k_.set.Ts = design.Ts;
            k_.set.deadband = design.deadband;
            static_cast<void>(detail::take_estimate_box(k_.set.limits, design.limits.disturbance)); // a design's box is one
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Moves the estimate by a share of the innovation, then clamps it into its box.
     *
     * It is refused, with the estimate unchanged, when the design failed or the innovation is not finite.
     * `last_status()` says so.
     *
     * @param y_predicted Your model's prediction of the output, with the estimate in it.
     * @param y_measured  The reading.
     */
    constexpr void update(T y_predicted, T y_measured) {
        T innovation = y_measured - y_predicted;
        if (!valid_ || !damp::isfinite(innovation)) {
            record(false); // a NaN or ±Inf would stay in d̂
            return;
        }
        if (damp::abs(innovation) < k_->deadband) {
            innovation = T{0};
        }
        d_hat_ = detail::clamp_estimate(k_->limits, ColVec<1, T>{((T{1} - k_->leak) * d_hat_) + (k_->weight * innovation)})(0);
        innovation_ = innovation;
        record(true);
    }

    /** @brief Returns the command less the estimate of the disturbance. */
    [[nodiscard]] constexpr T compensate(const T& u_nominal) const { return u_nominal - d_hat_; }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits on the estimate in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::DisturbanceLimits<1, T> disturbance_limits() const { return detail::limit_option<design::DisturbanceLimits<1, T>>(limits()); }

    /**
     * @brief Changes the limits on the estimate, and clamps the estimate into them at once.
     *
     * It takes `DisturbanceLimits`, as the design does. An end left out is unbounded. Refused (false, nothing changed)
     * for an end that is NaN or ±Inf, or a lower end above its upper one. A limit that the design of a
     * `Law<kRes, T>::Tunable` left out does not compile, and `::Dense` takes it.
     *
     * @param opts The new limits
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(kHeld && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::option_set<design::kind::DisturbanceLimits>>(*this, opts...);
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Sets the estimate and the innovation to 0, and forgets the last status. */
    constexpr void reset() {
        d_hat_ = T{0};
        innovation_ = T{0};
        last_status_ = UpdateStatus::ok;
    }

    /** @brief Returns the estimate of the disturbance, d̂, which adds to the command, in the innovation's units. */
    [[nodiscard]] constexpr T disturbance_estimate() const { return d_hat_; }
    /** @brief Returns the last update's innovation y − ŷ, 0 inside the deadband (0 before any update). */
    [[nodiscard]] constexpr T innovation() const { return innovation_; }
    /** @brief Returns true when the observer was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /** @brief Returns whether the last update was taken (`ok`) or refused, with the estimate unchanged (`refused`). */
    constexpr UpdateStatus last_status() const { return last_status_; }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns the bandwidth and the leak time in force. */
    [[nodiscard]] constexpr design::InnovationDOBSpec<T> gains() const { return k_->gains; }

    /**
     * @brief Changes the bandwidth and the leak time, with the estimate kept.
     *
     * The share of the innovation and the leak per update are computed again at the design's Ts.
     *
     * @param g The new tuning, a InnovationDOBSpec.
     * @return True when it is in force. False, with nothing changed, on an observer that is not valid() or for a
     *         tuning that `design::innovation_dob` would refuse.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::InnovationDOBSpec<T>& g)
        requires kHeld
    {
        const auto rates = detail::innovation_dob_rates(g, k_->Ts);
        if (!valid_ || !rates) {
            return false;
        }
        k_.set.gains = g;
        k_.set.weight = rates->first;
        k_.set.leak = rates->second;
        return true;
    }

    /**
     * @brief Installs another design, in any scalar, with the estimate and its box kept.
     *
     * It takes the bandwidth, the leak time, and the deadband. On an observer that is not valid() it starts the
     * observer, as the constructor does.
     *
     * @param result The design, at the same Ts.
     * @return True when it is in force. False, with nothing changed, for a failed design, one for another
     *         `sample_time()`, or one that this scalar cannot hold.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::InnovationDOBResult<U>& result) {
        const auto design = damp::as<T>(result);
        if (!detail::install_redesign(*this, design)) {
            return false;
        }
        k_.set.deadband = design.deadband;
        return true;
    }

    /** @brief Returns the share of the innovation that an update takes, which the bandwidth sets. */
    [[nodiscard]] constexpr T innovation_weight() const { return k_->weight; }
    /** @brief Returns the share of the estimate that an update forgets, which the leak time sets (0: no leak). */
    [[nodiscard]] constexpr T leak() const { return k_->leak; }
    /** @brief Returns the deadband: an innovation smaller than it is taken as 0. */
    [[nodiscard]] constexpr T deadband() const { return k_->deadband; }
    /** @brief Returns the period between updates that the design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

private:
    // ---- the limits it holds ------------------------------------------------------------

    friend struct detail::Access; // set_limits, on the limits as stored

    /** @brief Whether the box is held: the runtime holds it; a `constexpr` design's Law and its ::Tunable only where the design gives it (set_limits). */
    template<typename Kind>
    static constexpr bool holds_limit = detail::box_size<decltype(Store::Set::limits)> > 0;

    /** @brief Returns the limits as the observer stores them (detail::Access). */
    [[nodiscard]] constexpr detail::DOBLimits<T> limits() const { return {.disturbance = detail::estimate_box<1, T>(k_->limits)}; }

    /** @brief Puts @p lim in force, and the estimate into it, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const detail::DOBLimits<T>& lim)
        requires kHeld
    {
        if (!detail::take_estimate_box(k_.set.limits, lim.disturbance)) {
            return false;
        }
        d_hat_ = detail::clamp_estimate(k_->limits, ColVec<1, T>{d_hat_})(0);
        return true;
    }

    // ---- the tick helpers ---------------------------------------------------------------

    /** @brief Keep an update's outcome for last_status(). */
    constexpr void record(bool taken) { last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused; }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
InnovationDOB(const design::InnovationDOBResult<T>&) -> InnovationDOB<T>;

/**
 * @ingroup estimators
 * @brief Runs a disturbance observer, which estimates the disturbance at the plant's input and
 *        subtracts it from your controller's command.
 *
 * Put it between an existing controller and the plant. Each tick, `step` takes the reading and the
 * controller's command, and returns the command to apply:
 *
 * @code
 * constexpr double     kTs = 1e-3;
 * constexpr StateSpace kPlant{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}}; // 10/(s + 10)
 * constexpr auto kDob = design::dob<2>(kPlant, kTs, design::DOBSpec{.bandwidth = 200.0});
 * static constinit DOB dob{kDob.as<float>()}; // a failed design does not compile
 *
 * // Each tick, with the reading y and your controller's command
 * float tick(float y, float u_command) {
 *     return dob.step(y, u_command); // u_command − d̂
 * }
 * @endcode
 *
 * The observer takes the command it returned as the plant's input on the next tick. If a later stage clamps
 * that command, report the input applied with `back_calculate(u_sat)`, so that the estimate does not absorb
 * what the clamp cut off. The estimate, `disturbance_estimate()`, is clamped into the design's DisturbanceLimits, which
 * `set_limits` changes.
 *
 * A reading that is not finite is refused: the filters and the estimate stay as they were, the step returns
 * the command less that estimate, and `last_status()` says so. A command that is not finite is returned as it
 * is, and is not kept for the next tick.
 *
 * A failed design does not compile when constant-evaluated, and the error names its status. At run time
 * `valid()` is false and `step` returns the command as it is.
 *
 * @par Algorithm
 * Each step computes
 * @f[
 *   \hat d = Q\,\bigl(P_n^{-1} y - u_{k-1}\bigr), \qquad u = u_{\text{command}} - \hat d ,
 * @f]
 * with @f$P_n@f$ the sampled nominal plant without its one-sample delay, which the previous input
 * @f$u_{k-1}@f$ supplies. @f$P_n^{-1}@f$ runs in direct form II on the plant's polynomials. Q runs as its
 * first-order sections, each @f$s \leftarrow s + (1 - p)(x - s)@f$, which keeps its accuracy in float for a
 * slow Q of two or more sections.
 *
 * @tparam NBn   Coefficients of the nominal plant's numerator.
 * @tparam NAn   Coefficients of the nominal plant's denominator.
 * @tparam NQn   Coefficients of Q's numerator, 1.
 * @tparam NQd   Coefficients of Q's denominator: one more than its sections.
 * @tparam T     Scalar type (default: float).
 * @tparam Gains Where the filters and the limits are stored: `void` (the default) for members that
 *               `set_gains` and `set_limits` change. `Law<kRes, T>` names the type that holds them as
 *               constants.
 */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T = float, typename Gains = void>
class DOB {
    using Store = detail::gain_store_t<Gains, detail::DOBGainSet<NBn, NAn, T>>; ///< The coefficients' and limits' storage
    static constexpr bool kHeld = !Store::constant;                             ///< They are members: set_gains and set_limits change them

    static constexpr size_t NQ = NQd - 1; ///< Q's first-order sections

public:
    using result_type = design::DOBResult<NBn, NAn, NQn, NQd, T>; ///< The design it runs

private:
    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store k_{};                           ///< Pₙ⁻¹'s coefficients, Q's step, and the box on d̂: members, or no storage on a `constexpr` design's Law<kRes, T>
    detail::IirDF2<NAn, NBn, T> inverse_{};                     ///< Pₙ⁻¹'s delay states
    damp::array<T, NQ>          q_{};                           ///< Each of Q's sections' state, the last one d̂ before its clamp
    T                           d_hat_{T{0}};                   ///< d̂
    T                           u_prev_{T{0}};                  ///< The command the plant received last tick
    UpdateStatus                last_status_{UpdateStatus::ok}; ///< What the last step did with its measurement

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs an observer with no design, which is not `valid()` until it is assigned one. */
    constexpr DOB() = default;

    /** @brief Constructs the observer from a design in another scalar. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr DOB(const design::DOBResult<NBn, NAn, NQn, NQd, U>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : DOB(damp::as<T>(design)) {}

    /**
     * @brief Constructs the observer from its design, at an estimate of 0.
     *
     * A failed design, or one whose plant inverse cannot be held in this scalar (a leading coefficient that
     * underflows, or a coefficient that overflows), does not compile when constant-evaluated. At run time
     * `valid()` is false.
     */
    constexpr DOB(const result_type& design) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(design.success, design.status)) {
        if constexpr (kHeld) {
            static_cast<void>(detail::take_estimate_box(k_.set.limits, design.limits.disturbance)); // a design's box is one
            if (!take(design) && valid_) {
                if (damp::is_constant_evaluated()) {
                    detail::refuse_failed_design(design::DesignStatus::singular); // constant-evaluated: Pₙ⁻¹ has no monic form in T
                }
                valid_ = false;
            }
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick, given the reading first and then the command: estimates the disturbance, and returns the command to apply.
     *
     * The two swapped compile too, so mind the order.
     *
     * Apply the value it returns, as the next tick takes it for the plant's input. If a later stage changes it,
     * call `back_calculate`.
     *
     * @param y         The reading.
     * @param u_command Your controller's command.
     * @return The command less the estimate of the disturbance, or the command as it is when the design failed.
     */
    [[nodiscard]] constexpr T step(T y, T u_command) {
        if (!valid_) {
            last_status_ = UpdateStatus::refused;
            return u_command;
        }
        if (damp::isfinite(y)) {
            T x = inverse_.step(k_->inverse, y) - u_prev_; // Pn⁻¹·y − u: what Q filters into d̂
            for (size_t i = 0; i < NQ; ++i) {
                q_[i] += k_->q_step * (x - q_[i]);
                x = q_[i];
            }
            d_hat_ = detail::clamp_estimate(k_->limits, ColVec<1, T>{x})(0);
            last_status_ = UpdateStatus::ok;
        } else {
            last_status_ = UpdateStatus::refused; // the filters skip the sample: a NaN would stay in their state
        }
        const T u = u_command - d_hat_;
        hold(u);
        return u;
    }

    /**
     * @brief Records the input the plant received, when a stage after the observer clamped the command.
     *
     * The next tick takes it for the plant's input, so the estimate does not absorb what the clamp cut off.
     *
     * @param u_sat The input applied, with any feedforward added before the clamp in it.
     * @param u_ff  Not used: it is here so that the signature is that of the laws.
     */
    constexpr void back_calculate(T u_sat, [[maybe_unused]] T u_ff = T{0}) {
        if (valid_) {
            hold(u_sat);
        }
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits on the estimate in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::DisturbanceLimits<1, T> disturbance_limits() const { return detail::limit_option<design::DisturbanceLimits<1, T>>(limits()); }

    /**
     * @brief Changes the limits on the estimate, and clamps the estimate into them at once.
     *
     * It takes `DisturbanceLimits`, as the design does. An end left out is unbounded. The filters'
     * states are not clamped: the limits bound the compensation, not what the filters have seen.
     * Refused (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper
     * one. A limit that the design of a `Law<kRes, T>::Tunable` left out does not compile, and `::Dense`
     * takes it.
     *
     * @param opts The new limits
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(kHeld && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::option_set<design::kind::DisturbanceLimits>>(*this, opts...);
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the estimate of the disturbance, which adds to the command and is in its units, clamped into its box. */
    [[nodiscard]] constexpr T disturbance_estimate() const { return d_hat_; }

    /** @brief Returns true when the observer was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /** @brief Returns whether the last step took its reading (`ok`) or refused it (`refused`). */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Clears the filters, the estimate, the last input, and the last status. */
    constexpr void reset() {
        inverse_.reset();
        q_ = damp::array<T, NQ>{};
        d_hat_ = T{0};
        u_prev_ = T{0};
        last_status_ = UpdateStatus::ok;
    }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns the corner of the Q filter in force. */
    [[nodiscard]] constexpr design::DOBSpec<T> gains() const { return k_->gains; }

    /** @brief Returns the period the design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /**
     * @brief Changes the corner of the Q filter, with the nominal plant, the filters' states, and the box on the
     *        estimate kept.
     *
     * @param spec The new corner, a DOBSpec.
     * @return True when it is in force. False, with nothing changed, on an observer that is not valid() or for a
     *         corner that `design::dob` would refuse.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::DOBSpec<T>& spec)
        requires kHeld
    {
        const auto step = detail::dob_step(spec, k_->Ts);
        if (!valid_ || !step) {
            return false;
        }
        k_.set.gains = spec;
        k_.set.q_step = *step;
        return true;
    }

    /**
     * @brief Installs another design of the same sizes, in any scalar: another Q filter or nominal plant.
     *
     * The box on the estimate and the filters' states stay, so a large change of the plant moves the estimate
     * for as long as Q takes to settle. On an observer that is not valid() it starts the observer, as the
     * constructor does.
     *
     * @param result The design, at the same Ts.
     * @return True when it is in force. False, with nothing changed, for a failed design, one for another
     *         `sample_time()`, or one whose plant inverse cannot be held in this scalar.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::DOBResult<NBn, NAn, NQn, NQd, U>& result) {
        const auto             design = damp::as<T>(result);
        const detail::Redesign redesign = detail::redesign_on(*this, design);
        return (redesign == detail::Redesign::retunes) ? take(design) : redesign == detail::Redesign::started;
    }

private:
    // ---- construction -------------------------------------------------------------------

    /** @brief Store the filters of @p design: false, nothing changed, where its Pₙ⁻¹ has no monic form in T. */
    [[nodiscard]] constexpr bool take(const result_type& design) {
        const auto inverse = detail::MonicIir<NAn, NBn, T>::of(design.pn_den, design.pn_num);
        if (!inverse) {
            return false;
        }
        k_.set.gains = design.gains;
        k_.set.inverse = *inverse;
        k_.set.q_step = design.q_step;
        k_.set.Ts = design.Ts;
        return true;
    }

    // ---- the tick helpers ---------------------------------------------------------------

    /** @brief Hold @p u for the Q·u path when it is finite; a NaN or ±Inf command keeps the last one. */
    constexpr void hold(T u) {
        if (damp::isfinite(u)) {
            u_prev_ = u;
        }
    }

    // ---- the limits it holds ------------------------------------------------------------

    friend struct detail::Access; // set_limits, on the limits as stored, and the point a composite moves its reading and input about

    /** @brief Whether the box is held: the runtime holds it; a `constexpr` design's Law and its ::Tunable only where the design gives it (set_limits). */
    template<typename Kind>
    static constexpr bool holds_limit = detail::box_size<decltype(Store::Set::limits)> > 0;

    /** @brief Returns the limits as the observer stores them (detail::Access). */
    [[nodiscard]] constexpr detail::DOBLimits<T> limits() const { return {.disturbance = detail::estimate_box<1, T>(k_->limits)}; }

    /** @brief Puts @p lim in force, and the estimate into it, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const detail::DOBLimits<T>& lim)
        requires kHeld
    {
        if (!detail::take_estimate_box(k_.set.limits, lim.disturbance)) {
            return false;
        }
        d_hat_ = detail::clamp_estimate(k_->limits, ColVec<1, T>{d_hat_})(0);
        return true;
    }

    // ---- the library's internals --------------------------------------------------------

    /**
     * @brief Take the reading and the input, from the next tick on, as though they had always been @p dy and
     *        @p du higher: Pₙ⁻¹'s states and the last input move, and the estimate stays where it is
     *
     * A composite moves the point the reading and the input are taken about so. Pₙ⁻¹ is linear, so a reading
     * higher by dy since ever leaves each of its direct form's states higher by dy/Bₙ(1), Bₙ its denominator.
     * Q's states and the estimate stay: a move that is at rest on the nominal plant, dy = Pₙ(1)·du, leaves
     * every later estimate as it would have been, and another one moves it through Q, with no step. A Bₙ(1)
     * that has no reciprocal, which a design that succeeded does not give, leaves Pₙ⁻¹'s states as they are.
     */
    constexpr void shift_inputs(T dy, T du) {
        T at_dc = T{0}; // Bₙ(1)
        for (size_t i = 0; i < NBn; ++i) {
            at_dc += k_->inverse.den[i];
        }
        if (detail::invertible(at_dc)) {
            const T shift = dy / at_dc;
            for (T& w : inverse_.w) {
                w += shift;
            }
        }
        u_prev_ += du;
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename T>
DOB(const design::DOBResult<NBn, NAn, NQn, NQd, T>&) -> DOB<NBn, NAn, NQn, NQd, T>;

namespace detail {

/** @brief design::innovation_dob's deploys as InnovationDOB. A box on d̂ the design leaves out (a DisturbanceLimits) is no clamp; ::Tunable's set_gains retunes the bandwidth and the leak time, d̂ kept. */
template<typename U>
struct law_family<design::InnovationDOBResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = InnovationDOB<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = InnovationDOBGainSet<T, part_if(bounds_anything(Res.limits.disturbance), EstimateParts::box), Checked::where_declared>;
        constexpr auto d = damp::as<T>(Res);
        Set            set{.gains = d.gains, .weight = d.innovation_weight, .leak = d.leak, .Ts = d.Ts, .deadband = d.deadband};
        const bool     ok = innovation_dob_rates(d.gains, d.Ts).has_value() && take_estimate_box(set.limits, d.limits.disturbance);
        return ok ? damp::optional<Set>{set} : damp::nullopt;
    }
};

/** @brief design::dob's deploys as DOB, as design::innovation_dob's as InnovationDOB; ::Tunable's set_gains(spec) retunes Q's corner and set_gains(res) installs a redesign of the same sizes. */
template<size_t NBn, size_t NAn, size_t NQn, size_t NQd, typename U>
struct law_family<design::DOBResult<NBn, NAn, NQn, NQd, U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = DOB<NBn, NAn, NQn, NQd, T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = DOBGainSet<NBn, NAn, T, part_if(bounds_anything(Res.limits.disturbance), EstimateParts::box), Checked::where_declared>;
        constexpr auto d = damp::as<T>(Res);
        const auto     inverse = MonicIir<NAn, NBn, T>::of(d.pn_den, d.pn_num);
        Set            set{.gains = d.gains, .q_step = d.q_step, .Ts = d.Ts};
        const bool     ok = inverse.has_value() && take_estimate_box(set.limits, d.limits.disturbance);
        if (ok) {
            set.inverse = *inverse;
        }
        return ok ? damp::optional<Set>{set} : damp::nullopt;
    }
};

} // namespace detail

} // namespace damp
