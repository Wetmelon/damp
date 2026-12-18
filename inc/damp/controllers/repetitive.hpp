// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file repetitive.hpp
 * @brief Plug-in repetitive controller — internal-model rejection of a periodic
 *        reference/disturbance and *all* its harmonics with one delay loop.
 *
 * Repetitive control embeds the internal model of a periodic signal: a positive-
 * feedback delay line of one fundamental period N = round(2π/(ω₀·Ts)). That single
 * model puts (near-)infinite loop gain at the fundamental *and every harmonic*
 * simultaneously — the reason one repetitive block out-rejects a stack of
 * individual resonators. Targets: grid-tied inverters (track/clean a sinusoidal
 * reference, reject periodic load), precision motion with periodic trajectories,
 * rotating-machinery ripple.
 *
 * It is a *plug-in*: it sits alongside any base controller and adds a correction.
 *
 *     e   = r - y;                 // tracking error
 *     u   = base.step(r, y) + rc.step(e);
 *
 * Standard discrete realization (robustness filter Q(z), integer phase lead m):
 *
 *     w[k]    = Q(z)·w[k-N] + e[k]          (internal-model memory, length-N buffer)
 *     u_rc[k] = k_rc · Q(z)·w[k - N + m]    (the learned, phase-advanced correction)
 *
 * Robustness filter Q. A scalar Q ∈ (0,1] uniformly rolls the model gain off
 * the high harmonics (where plant phase is uncertain), trading some steady-state
 * rejection for stability. The better choice is a zero-phase low-pass FIR
 * Q(z) = Σ_{i=−M}^{M} q_i z^{−i} with symmetric taps (q_i = q_{−i}): it keeps
 * near-unity gain on the low harmonics (full rejection) yet rolls off to ~0 near
 * Nyquist (robust stability), *without* adding phase. It is realizable inside the
 * loop because Q multiplies the N-delayed signal — the "future" taps z^{+i} read
 * already-buffered samples w[k−N+m+i] (available for m + M < N). The default family
 * is the unity-DC-gain binomial: M=1 → [1,2,1]/4, M=2 → [1,4,6,4,1]/16, …
 *
 * Q filters the output tap as well as the memory, so it multiplies the whole learning
 * loop and the stability condition is ‖Q(1 − k_rc zᵐ G_o)‖∞ < 1, with G_o the base
 * loop's map from u_rc to y: where Q rolls off, the plant-uncertainty term drops out.
 *
 * The integer phase-lead m pre-applies the correction a few samples early to
 * offset plant transport lag. The design takes it as a time, the spec's lead in seconds, and
 * rounds it to whole samples, m = round(lead/Ts), reported as RepetitiveConfig::lead_samples.
 *
 * @see S. Hara, Y. Yamamoto, T. Omata, M. Nakano, "Repetitive Control System: A
 *      New Type Servo System for Periodic Exogenous Signals," IEEE TAC 33(7),
 *      1988, https://doi.org/10.1109/9.1274
 */


#include "damp/backend.hpp" // damp::array
#include "damp/controllers/detail/repetitive_gains.hpp"
#include "damp/design/detail/repetitive_rules.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/filters/detail/ring.hpp"
#include "damp/law.hpp"                        // IWYU pragma: export
#include "damp/math/math.hpp"                  // damp::finite_positive
#include "damp/matrix/matrix_traits.hpp"       // scalar_type_t
#include "damp/systems/detail/delay_split.hpp" // nearest_samples

namespace damp {

namespace design {

/**
 * @brief Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter
 *        DC gain, and phase lead; Ts is passed beside it.
 *
 * Example: `design::repetitive({.w0 = 2.0 * pi * 50.0, .gain = 1.0, .q = 0.98, .lead = 1e-3}, kTs)`
 * at 1 kHz has a 50 Hz period of `N = 20` samples, and applies the correction one sample early.
 */
template<typename T = double>
struct RepetitiveSpec {
    T w0{};       ///< Fundamental frequency ω₀ of the periodic reference or disturbance [rad/s], > 0; a period is N = round(2π/(ω₀·Ts)) samples
    T gain{T{1}}; ///< Learning gain k_rc, in (0, 2], default 1; how much of that range is stable depends on the plant
    T q{T{1}};    ///< Robustness filter's DC gain, in (0, 1], default 1: the scalar Q, or the scale of a binomial filter's taps
    T lead{};     ///< Phase lead that offsets the plant's lag [s], ≥ 0, default 0; rounded to m = round(lead/Ts) samples, and m plus the filter's half-width must be below N. A time within roundoff of a whole number of samples counts as that number
};

/**
 * @brief Holds a repetitive controller's configuration: its period, its learning gain, its
 *        robustness filter, and its phase lead.
 *
 * The filter is Q(z), with the center tap `q_filter` and `q_half` taps on each side of it, the same
 * on both: `q_side[i - 1]` is the i-th. With `q_half = 0` it is a scalar Q.
 *
 * @tparam T        Scalar type
 * @tparam MaxQHalf Largest half-width of the filter (0: a scalar Q)
 */
template<typename T = double, size_t MaxQHalf = 0>
struct RepetitiveConfig {

    using scalar = scalar_type_t<T>;

    size_t                        period{0};           ///< N = round(2π/(ω₀·Ts)), samples per fundamental period
    scalar                        gain{scalar{1}};     ///< k_rc, repetitive (learning) gain in (0, 2]; how much of that range is stable is the plant's
    scalar                        q_filter{scalar{1}}; ///< Q center tap q_0 (== scalar Q when q_half = 0)
    size_t                        lead_samples{0};     ///< m, the phase lead in whole samples (the spec's lead rounded at Ts; m + q_half < N)
    size_t                        q_half{0};           ///< FIR Q half-width M (0 = scalar); symmetric side taps below
    damp::array<scalar, MaxQHalf> q_side{};            ///< q_1 … q_M (each side; q_side[i-1] = q_i)

    /** @brief DC gain of the Q-filter, q_0 + 2·Σ q_i (1.0 for a unity-DC robustness filter). */
    [[nodiscard]] constexpr scalar q_dc_gain() const {
        scalar dc = q_filter;
        for (size_t i = 0; i < q_half; ++i) {
            dc += scalar{2} * q_side[i];
        }
        return dc;
    }

    /** @brief Whether the tuning runs: N ≥ 2, 0 < k_rc ≤ 2, q₀ > 0, the output tap's window in the past, and a filter that does not amplify (DC gain ≤ 1, to the rounding of its taps' sum). */
    [[nodiscard]] constexpr bool valid() const {
        if (period < 2) {
            return false;
        }
        if (!damp::finite_positive(gain) || gain > scalar{2}) {
            return false;
        }
        if (!damp::finite_positive(q_filter)) {
            return false;
        }
        if (q_half > MaxQHalf || lead_samples + q_half >= period) {
            return false; // the output tap's window w[k−N+m−M … k−N+m+M] must be in the past (m + M < N)
        }
        const scalar dc = q_dc_gain();
        // Allow the rounding of summing 2M+1 taps (each ≤ 1) to unity, no more.
        const scalar dc_slack = scalar{4} * static_cast<scalar>((2 * q_half) + 1) * eps<scalar>();
        if (!damp::finite_positive(dc) || dc > scalar{1} + dc_slack) {
            return false; // a robustness filter must not amplify (DC gain ≤ 1)
        }
        return true;
    }

    /** @brief Convert the configuration to a different scalar precision. */
    template<typename U>
    [[nodiscard]] constexpr RepetitiveConfig<damp::remove_const_t<U>, MaxQHalf> as() const {
        return detail::convert<scalar, scalar_type_t<damp::remove_const_t<U>>>(*this);
    }
};

/**
 * @brief Holds a repetitive controller's design: its configuration and its status.
 *
 * @tparam MaxQHalf  Maximum robustness-filter half-width
 * @tparam MaxPeriod Buffer capacity in samples for a design made at start-up, whose Law's ::Dense
 *                   runs on it: at least the period plus the filter's half-width. 0: none named, as
 *                   a `constexpr` design's Law sizes its buffer from its own period
 */
template<typename T = double, size_t MaxQHalf = 0, size_t MaxPeriod = 0>
struct [[nodiscard]] RepetitiveResult {
    static constexpr size_t q_half_max = MaxQHalf;  ///< Maximum robustness-filter half-width
    static constexpr size_t period_max = MaxPeriod; ///< Buffer capacity of a design made at start-up, in samples (0: none named)

    RepetitiveConfig<T, MaxQHalf> config{};                            ///< Period N, learning gain, robustness filter taps, and whole-sample phase lead
    bool                          success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus                  status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr RepetitiveResult<damp::remove_const_t<U>, MaxQHalf, MaxPeriod> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @brief The result for @p config at `Ts`: invalid_sample_time for a Ts that is not finite and
 *        positive, invalid_parameter for a lead that is not a time (@p lead_ok false), a tuning
 *        that does not run, or, with a MaxPeriod, a period and filter that do not fit that buffer;
 *        else ok.
 */
template<size_t MaxPeriod, typename T, size_t MaxQHalf>
[[nodiscard]] constexpr RepetitiveResult<T, MaxQHalf, MaxPeriod> repetitive_result(const RepetitiveConfig<T, MaxQHalf>& config, T Ts, bool lead_ok) {
    using Result = RepetitiveResult<T, MaxQHalf, MaxPeriod>;
    if (!damp::finite_positive(Ts)) {
        return refused<Result>(DesignStatus::invalid_sample_time);
    }
    if (!lead_ok || !config.valid() || (MaxPeriod > 0 && config.period + config.q_half > MaxPeriod)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{.config = config};
    set_status(out, DesignStatus::ok);
    return out;
}

/** @brief The options design::repetitive and design::repetitive_binomial take: none, as a plug-in add-on is clamped with the law it adds to. */
using repetitive_options = option_set<>;

} // namespace detail

/**
 * @brief Designs a plug-in repetitive controller with a scalar robustness filter Q = q, deployed at Ts.
 *
 * Designs a plug-in repetitive controller, which rejects a periodic reference or disturbance and all
 * its harmonics with one delay loop. The loop is the internal model of the periodic signal: a
 * positive-feedback delay line of one fundamental period,
 * @f$N = \operatorname{round}(2\pi / (\omega_0 T_s))@f$ samples. That one model puts infinite or
 * nearly infinite loop gain at the fundamental and at every harmonic at once, so it rejects more than
 * a stack of individual resonators does. It sits beside any base controller and adds a correction:
 * `u = base.step(r, y) + rc.step(r - y)`. It takes no options, because the correction is clamped
 * together with the command of the law it adds to, and that law holds the limits. Deploy as
 * `Law<kRes, T>` or construct a `RepetitiveController` from the result.
 *
 * This overload computes the period `N`, checks the spec, and uses the scalar robustness filter
 * `Q = q`. It refuses an invalid spec with a status and asserts nothing, so it can be used inside
 * `constexpr` design code. The scalar type follows `Ts`, so a braced spec needs no template argument.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kRep = design::repetitive({.w0 = 2.0 * pi * 50.0}, kTs); // 50 Hz at 10 kHz: N = 200
 * static constinit Law<kRep, float> rc;                                   // delay buffer of N samples
 * float u = base.step(r, y) + rc.step(r - y);                             // plug-in correction
 * @endcode
 *
 * A design made at start-up, for example from a grid frequency measured at init, names its buffer's
 * capacity as `MaxPeriod`: the largest `N` it may have. Its Law's `::Dense` runs on that buffer, a
 * `RepetitiveController<256, float>` in the example below. A period longer than `MaxPeriod` is refused
 * with `DesignStatus::invalid_parameter`.
 *
 * @code
 * static const auto kRep = design::repetitive<256>({.w0 = w_measured}, kTs);
 * Law<kRep, float>::Dense rc{kRep.as<float>()};
 * @endcode
 *
 * @tparam MaxPeriod Buffer capacity in samples for a design made at start-up, whose Law's ::Dense
 *                   runs on it: at least N. 0 (default) is for a `constexpr` design, whose Law sizes
 *                   its buffer from N.
 * @param spec Fundamental frequency ω₀, learning gain k_rc, filter DC gain q, and phase lead (with m = round(lead/Ts) < N).
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts None: an option does not compile, as the law it adds to holds the limits.
 * @return Design result (@ref RepetitiveResult) holding the period N, learning gain, robustness
 *         filter, and phase lead in whole samples (`RepetitiveConfig::lead_samples`).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a spec field is out of domain (a lead that is negative, not finite, or `N`
 *   samples or more included), the period is below 2 samples, or, with a `MaxPeriod`, the period is
 *   longer than it.
 *
 * @par Algorithm
 * This is the standard discrete realization, with the robustness filter Q(z) and the phase lead m in
 * whole samples:
 * @f[
 *   w_k = Q(z)\,w_{k-N} + e_k,\qquad u_{rc,k} = k_{rc}\,Q(z)\,w_{k-N+m} .
 * @f]
 * The memory @f$w@f$ is a buffer of @f$N@f$ samples. The lead is a time, rounded to
 * @f$m = \operatorname{round}(\text{lead}/T_s)@f$ samples, and it applies the correction @f$m@f$
 * samples early to offset the plant's lag. A scalar @f$Q \in (0, 1]@f$ lowers the model's gain
 * uniformly over the harmonics, which trades some steady-state rejection for stability where the
 * plant's phase is uncertain. @f$Q@f$ filters the output tap as well as the memory, so it multiplies
 * the whole learning loop, and the stability condition is
 * @f$\|Q(1 - k_{rc} z^m G_o)\|_\infty < 1@f$, where @f$G_o@f$ is the base loop's map from the
 * correction to @f$y@f$.
 *
 * @note Compare with MATLAB®, which has no single builtin: the internal model is a delay loop,
 *       `N = round(2 * pi / (w0 * Ts))`, `w(k) = q * w(k-N) + e(k)` and
 *       `u_rc(k) = k_rc * q * w(k-N+m)`.
 * @see S. Hara, Y. Yamamoto, T. Omata, M. Nakano, "Repetitive Control System: A
 *      New Type Servo System for Periodic Exogenous Signals," IEEE TAC 33(7),
 *      1988, https://doi.org/10.1109/9.1274
 */
template<size_t MaxPeriod = 0, typename T = double, typename... Opts>
[[nodiscard]] constexpr RepetitiveResult<T, 0, MaxPeriod> repetitive(const RepetitiveSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::repetitive_options::check<Opts...>();
    (static_cast<void>(opts), ...);
    const size_t                 period = detail::repetitive_period(spec.w0, Ts);
    const auto                   lead = detail::nearest_samples(spec.lead, Ts, period);
    const RepetitiveConfig<T, 0> config{
        .period = period,
        .gain = static_cast<scalar_type_t<T>>(spec.gain),
        .q_filter = static_cast<scalar_type_t<T>>(spec.q),
        .lead_samples = lead ? *lead : size_t{0},
        .q_half = 0,
    };
    return detail::repetitive_result<MaxPeriod>(config, Ts, lead.has_value());
}

/**
 * @brief Designs a plug-in repetitive controller with a binomial zero-phase FIR robustness filter,
 *        deployed at Ts.
 *
 * Designs a repetitive controller whose robustness filter is a zero-phase binomial filter of
 * half-width `M`. Its taps are @f$q_i = q\,\binom{2M}{M+i} / 4^M@f$, with the spec's `q` as the DC
 * gain. `M = 1` gives `q * [1, 2, 1] / 4`, and `M = 2`
 * gives `q * [1, 4, 6, 4, 1] / 16`. The filter rolls the model's gain off at the high harmonics for
 * robust stability and keeps nearly full rejection of the low ones, so it is the standard choice over
 * a scalar `Q`. The rest is as on `design::repetitive`.
 *
 * @tparam M         Half-width of the FIR robustness filter (the binomial order), the result's MaxQHalf.
 * @tparam MaxPeriod Buffer capacity in samples for a design made at start-up, at least N + M; 0 for a `constexpr` design.
 * @param spec Fundamental frequency ω₀, learning gain k_rc, binomial filter scale q, and phase lead (requiring m + M < N).
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts None: an option does not compile, as on design::repetitive.
 * @return Design result (@ref RepetitiveResult) holding the period N, learning gain, binomial filter
 *         taps, and phase lead in whole samples.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: as on `design::repetitive`, and also where `m + M ≥ N`, as the filter's
 *   window on the memory must lie in the past, or, with a `MaxPeriod`, where `N + M` is above it.
 *
 * @par Algorithm
 * The robustness filter is a zero-phase FIR with symmetric taps,
 * @f[
 *   Q(z) = \sum_{i=-M}^{M} q_i z^{-i},\qquad q_i = q_{-i} .
 * @f]
 * It keeps near-unity gain on the low harmonics, so rejection there is nearly full, and rolls off to
 * about 0 near Nyquist for robust stability. It adds no phase. It can run inside the loop because
 * @f$Q@f$ multiplies the signal delayed by @f$N@f$ samples: its future taps read samples that are
 * already in the buffer, as long as @f$m + M < N@f$.
 */
template<size_t M, size_t MaxPeriod = 0, typename T = double, typename... Opts>
[[nodiscard]] constexpr RepetitiveResult<T, M, MaxPeriod> repetitive_binomial(const RepetitiveSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::repetitive_options::check<Opts...>();
    (static_cast<void>(opts), ...);
    using scalar = scalar_type_t<T>;
    const auto             q = static_cast<scalar>(spec.q);
    const size_t           period = detail::repetitive_period(spec.w0, Ts);
    const auto             lead = detail::nearest_samples(spec.lead, Ts, period);
    RepetitiveConfig<T, M> config{
        .period = period,
        .gain = static_cast<scalar>(spec.gain),
        .q_filter = q * static_cast<scalar>(detail::binomial_tap(M, 0)),
        .lead_samples = lead ? *lead : size_t{0},
        .q_half = M,
    };
    for (size_t i = 1; i <= M; ++i) {
        config.q_side[i - 1] = q * static_cast<scalar>(detail::binomial_tap(M, i));
    }
    return detail::repetitive_result<MaxPeriod>(config, Ts, lead.has_value());
}

} // namespace design

/**
 * @ingroup controllers
 * @brief Runs a repetitive controller beside a base controller, and learns the correction that
 *        cancels a periodic error.
 *
 * It keeps one period of the error in a buffer. `step(e)` returns the correction to add to the base
 * controller's command.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * static constexpr auto kRep = design::repetitive({.w0 = 2.0 * pi * 50.0}, kTs); // 50 Hz at 10 kHz
 * static constinit Law<kRep, float> rep;
 * // each tick:
 * const float base_u = base.step(r, y);
 * const float u = clamp(base_u + rep.step(r - y), lo, hi);
 * rep.back_calculate(u, base_u); // what the plant received, and the base's command
 * @endcode
 *
 * @par The buffer
 * `MaxPeriod` is the size of the buffer. It has to hold the design's period N and the half-width of
 * its robustness filter. `Law<kRes, T>` of a `constexpr` design sizes it. The `::Dense` of a design
 * made at start-up has the `MaxPeriod` its design call names. A constructor does not deduce it:
 * name it, or take the `Law`'s. Beside the buffer, each sample costs one byte, which records how a
 * clamp cut its command.
 *
 * @par Clamping
 * It has no limits of its own, since it is clamped with the command it adds to. Report that clamp
 * with `back_calculate(u_sat, u_ff)`, where `u_ff` is the base controller's command. The buffer
 * then does not learn from a sample the actuator could not follow.
 *
 * @par Handing over
 * While another source drives the plant (an operator, another law), call `track(u, e)` in place of
 * `step(e)`. The buffer keeps what it learned and its place in the period.
 *
 * @par A design that failed
 * A failed design, or one that does not fit in `MaxPeriod`, does not compile when it is
 * constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.
 *
 * @tparam MaxPeriod Size of the buffer [samples]: at least N plus the filter's half-width
 * @tparam T         Scalar type (default: float)
 * @tparam MaxQHalf  Largest half-width of the zero-phase FIR robustness filter (0: a scalar Q)
 * @tparam Gains     Where the configuration lives: in the object (void, the default), or as
 *                   `Law<kRes, T>` and its `::Tunable` name it
 */
template<size_t MaxPeriod, typename T = float, size_t MaxQHalf = 0, typename Gains = void>
class RepetitiveController {
    using Store = detail::gain_store_t<Gains, detail::RepetitiveGainSet<design::RepetitiveConfig<T, MaxQHalf>>>; ///< The tuning's storage
    using GainSet = Store::Set;                                                                                  ///< The set it holds: its type says which terms
    static constexpr bool kHeld = !Store::constant;                                                              ///< The tuning is a member

    /** @brief The tuning's storage for `config`: the member, or nothing on a constexpr design's Law<kRes, T>. */
    [[nodiscard]] static constexpr Store stored(const design::RepetitiveConfig<T, MaxQHalf>& config) {
        if constexpr (kHeld) {
            Store k{};
            k.set.config = config;
            return k;
        } else {
            static_cast<void>(config);
            return Store{};
        }
    }

public:
    using scalar = scalar_type_t<T>;
    static_assert(MaxPeriod >= 2, "RepetitiveController needs MaxPeriod >= 2");

    /** @brief Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned. */
    constexpr RepetitiveController() = default;

    /** @brief Runs a design in another scalar, converted to `T`. */
    template<typename U, size_t P>
        requires(!damp::is_same_v<U, T>)
    constexpr RepetitiveController(const design::RepetitiveResult<U, MaxQHalf, P>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : RepetitiveController(result.template as<T>()) {}

    /**
     * @brief Runs a design of `design::repetitive` or `design::repetitive_binomial` whose period
     *        and filter fit the buffer.
     *
     * Any `MaxPeriod` the design named is accepted. A failed design, or one that does not fit, does
     * not compile when it is constant-evaluated. At run time it leaves `valid()` false, and
     * `step()` returns 0.
     */
    template<size_t P>
    constexpr RepetitiveController(const design::RepetitiveResult<T, MaxQHalf, P>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : k_(stored(result.config)), valid_(result.success && result.config.period + result.config.q_half <= MaxPeriod) {
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.success ? design::DesignStatus::invalid_parameter : result.status); // constant-evaluated (constinit / constexpr): a failed design, or one MaxPeriod cannot hold, does not compile
        }
    }

    /** @brief Copies a controller, with what it has learned, from another scalar or from a `Law<kRes, T>`. */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit RepetitiveController(const RepetitiveController<MaxPeriod, U, MaxQHalf, G>& other)
        : k_(stored(other.config().template as<T>())),
          clamp_(other.clamp_),
          write_idx_(other.write_idx_),
          e_last_(static_cast<T>(other.e_last_)),
          u_cmd_(static_cast<T>(other.u_cmd_)),
          valid_(other.valid_) {
        for (size_t i = 0; i < MaxPeriod; ++i) {
            mem_[i] = static_cast<T>(other.mem_[i]);
        }
    }

    /**
     * @brief Runs one tick on the tracking error and returns the correction to add to the base
     *        controller's command.
     *
     * @param e The error, r − y
     * @return The correction; 0 on a controller that is not `valid()`
     */
    [[nodiscard]] constexpr T step(T e) {
        if (!valid_) {
            return T{0};
        }
        const size_t n = k_->config.period;

        // Phase-advanced output through the same zero-phase FIR: u_rc = k_rc·Q·w[k-N+lead].
        const T u_rc = static_cast<T>(k_->config.gain) * filtered(n - k_->config.lead_samples);

        //! w[k] = Q·w[k-N] + e[k], unless the command that read w[k-N] (m ticks ago, the lead) was
        //! cut off by a clamp and this error would push the next period's further past it. With no
        //! lead that command is this tick's, and back_calculate takes the error back: the slot here
        //! still holds the flag of the tick a ring ago.
        e_last_ = (k_->config.lead_samples > 0 && winds_up(e, clamp_[detail::ring_back(write_idx_, k_->config.lead_samples, kLast)])) ? T{0} : e;
        mem_[write_idx_] = filtered(n) + e_last_;
        clamp_[write_idx_] = 0;
        write_idx_ = detail::ring_next(write_idx_, kLast);
        u_cmd_ = u_rc;

        return u_rc;
    }

    /**
     * @brief Records the input the plant received, so that the buffer does not learn from a clamp.
     *
     * The error of a tick answers the command sent `m` ticks before it, where `m` is the phase
     * lead, set to the plant's delay. Where a clamp cut that command off, and the error would
     * push the next period's command further past the limit, the sample is stored without the
     * error. An error that pulls the command back from the limit is learned as usual. Without this
     * call, and with `Q = 1`, the buffer grows for as long as the clamp lasts.
     *
     * @param u_sat The input the plant received
     * @param u_ff  What was added to this correction before the clamp: the base controller's
     *              command
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        if (!valid_) {
            return;
        }
        const T      asked = u_cmd_ + u_ff;
        const T      diff = u_sat - asked;
        const T      tol = T{4} * eps<T>() * (damp::abs(u_sat) + damp::abs(asked));
        const size_t last = detail::ring_back(write_idx_, 1, kLast); // this tick's slot
        clamp_[last] = (damp::abs(diff) > tol) ? ((diff < T{0}) ? static_cast<signed char>(-1) : static_cast<signed char>(1)) : static_cast<signed char>(0);
        if (k_->config.lead_samples == 0 && winds_up(e_last_, clamp_[last])) {
            mem_[last] -= e_last_; // no lead: this tick's own command is the one the error answers
            e_last_ = T{0};
        }
    }

    /**
     * @brief Takes the place of `step(e)` while another source drives the plant, and keeps what was
     *        learned in phase.
     *
     * The buffer moves on by one sample and does not learn @p e, since the correction is not acting
     * on the plant. The first `step` after it returns the correction for its point of the period.
     * @p u is recorded as the last command, so a `back_calculate` of it finds no clamp.
     *
     * @param u The correction applied, 0 for none
     * @param e The error, which is not learned
     */
    constexpr void track(T u, T e) {
        static_cast<void>(e); // not learned: the add-on is not driving the plant
        if (!valid_) {
            return;
        }
        mem_[write_idx_] = filtered(k_->config.period);
        clamp_[write_idx_] = 0;
        write_idx_ = detail::ring_next(write_idx_, kLast);
        e_last_ = T{0};
        u_cmd_ = u;
    }

    /** @brief Returns the correction of the last `step()`, or the one the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return u_cmd_; }

    /** @brief Clears what was learned, and keeps the configuration. */
    constexpr void reset() {
        mem_ = {};
        clamp_ = {};
        write_idx_ = 0;
        e_last_ = T{0};
        u_cmd_ = T{0};
    }

    /** @brief Returns the configuration in force: the period, the learning gain, the filter's taps, and the phase lead. */
    [[nodiscard]] constexpr const auto& config() const { return k_->config; }
    /**
     * @brief Returns whether the controller runs a design.
     *
     * False when default-constructed, and when built from a failed design or one that does not fit
     * the buffer: `step()` then returns 0.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

private:
    template<size_t, typename, size_t, typename>
    friend class RepetitiveController; // cross-precision converting ctor

    /**
     * @brief Q·w[k−d] = q₀·w[k−d] + Σᵢ qᵢ·(w[k−d−i] + w[k−d+i]), the zero-phase FIR on the memory d samples back
     *
     * Needs d > q_half (the newest tap is in the past) and d + q_half ≤ MaxPeriod (the oldest is
     * still buffered), which valid() and the constructor's capacity check guarantee for d = N − m and d = N.
     * The centre slot is found once, and the older and newer taps step out from it one slot at a
     * time, each with a compare and a wrap: no division and no modulo per access.
     */
    [[nodiscard]] constexpr T filtered(size_t d) const {
        const size_t centre = detail::ring_back(write_idx_, d, kLast); // w[k-d]
        T            qw = static_cast<T>(k_->config.q_filter) * mem_[centre];
        size_t       older = centre;
        size_t       newer = centre;
        for (size_t i = 1; i <= k_->config.q_half; ++i) {
            older = detail::ring_back(older, 1, kLast); // w[k-d-i]
            newer = detail::ring_next(newer, kLast);    // w[k-d+i]
            qw += static_cast<T>(k_->config.q_side[i - 1]) * (mem_[older] + mem_[newer]);
        }
        return qw;
    }

    static constexpr size_t kLast = MaxPeriod - 1; ///< The ring's last slot

    /** @brief Whether learning the error @p e would push a command cut off towards @p cut (−1 from above, +1 from below, 0 not cut) further past the limit. The learning gain is positive. */
    [[nodiscard]] static constexpr bool winds_up(T e, signed char cut) { return (cut < 0 && e > T{0}) || (cut > 0 && e < T{0}); }

    [[no_unique_address]] Store                              k_{};     ///< The tuning: a member, or no storage on a constexpr design's Law<kRes, T>
    damp::array<T, MaxPeriod>                                mem_{};   ///< The internal model w, a ring of MaxPeriod samples
    damp::array<signed char, MaxPeriod>                      clamp_{}; ///< Per tick, which way a clamp cut the command off (back_calculate): −1, 0, +1
    size_t                                                   write_idx_{0};
    T                                                        e_last_{};     ///< The error the last step() stored
    T                                                        u_cmd_{};      ///< The correction the last step() returned
    [[no_unique_address]] detail::Validity<GainSet::checked> valid_{false}; ///< A design it runs; always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

namespace detail {

/**
 * @brief The buffer a repetitive design's Law runs on: a `constexpr` design's period plus its
 *        filter's half-width (2 at least, for a failed one, which its Law refuses), else the
 *        MaxPeriod its design call names.
 */
template<const auto& Res>
[[nodiscard]] consteval size_t repetitive_capacity() {
    constexpr size_t kNamed = design_t<Res>::period_max;
    if constexpr (constant_design<Res>) {
        return damp::max(size_t{2}, Res.config.period + Res.config.q_half);
    } else {
        static_assert(
            kNamed >= 2,
            "Law<kRes, T> of a repetitive design made at start-up runs on the buffer its design call names: "
            "design::repetitive<MaxPeriod>(spec, Ts) (repetitive_binomial<M, MaxPeriod>), MaxPeriod the largest period plus filter half-width it may have."
        );
        return damp::max(size_t{2}, kNamed);
    }
}

/**
 * @brief A repetitive design deploys as RepetitiveController. The structure is the design's, the
 *        buffer its period needs, no larger: its period plus its filter's half-width. On the Law the
 *        ring's index arithmetic is on a constant period. No spelling has a set_gains (a new period
 *        is a new buffer); ::Dense takes a redesign of a period that fits. A design made at start-up
 *        runs on the MaxPeriod its call names, and one that names none does not compile.
 */
template<typename U, size_t M, size_t P>
struct law_family<design::RepetitiveResult<U, M, P>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = RepetitiveController<repetitive_capacity<Res>(), T, M, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return damp::optional{RepetitiveGainSet<design::RepetitiveConfig<T, M>, true>{Res.config.template as<T>()}};
    }
};

} // namespace detail

} // namespace damp
