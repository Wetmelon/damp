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
 * already-buffered samples w[k−N+m+i] (available for m + M < N). design::BinomialFilter
 * gives the unity-DC-gain binomial: M=1 → [1,2,1]/4, M=2 → [1,4,6,4,1]/16, …
 *
 * Q filters the output tap as well as the memory, so it multiplies the whole learning
 * loop and the stability condition is ‖Q(1 − k_rc zᵐ G_o)‖∞ < 1, with G_o the base
 * loop's map from u_rc to y: where Q rolls off, the plant-uncertainty term drops out.
 *
 * The integer phase-lead m pre-applies the correction a few samples early to
 * offset plant transport lag. The design takes it as a time, the spec's lead in seconds, and
 * rounds it to whole samples, m = round(lead/Ts), reported as RepetitiveGains::lead_samples.
 *
 * @see "Repetitive control system: a new type servo system for periodic exogenous signals"
 *      (Hara, Yamamoto, Omata & Nakano, 1988), IEEE Trans. Automatic Control 33(7),
 *      doi:10.1109/9.1274
 */


#include "damp/backend.hpp" // damp::array
#include "damp/controllers/detail/repetitive_gains.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/design/detail/repetitive_rules.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export (last_status())
#include "damp/filters/detail/ring.hpp"
#include "damp/law.hpp"                        // IWYU pragma: export
#include "damp/math/math.hpp"                  // damp::finite_positive
#include "damp/matrix/matrix_traits.hpp"       // scalar_type_t
#include "damp/systems/detail/delay_split.hpp" // nearest_samples

namespace damp {

namespace design {

/**
 * @brief Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter
 *        DC gain, and phase lead.
 *
 * Example: `design::repetitive({.w0 = 2.0 * numbers::pi_v<double> * 50.0, .gain = 1.0, .q = 0.98, .lead = 1e-3}, kTs)`
 * at 1 kHz has a 50 Hz period of `N = 20` samples, and applies the correction one sample early.
 */
template<typename T = double>
struct RepetitiveSpec {
    T w0{};       ///< Fundamental frequency ω₀ of the periodic reference or disturbance [rad/s], > 0; a period is N = round(2π/(ω₀·Ts)) samples
    T gain{T{1}}; ///< Learning gain k_rc, in (0, 2], default 1; how much of that range is stable depends on the plant
    T q{T{1}};    ///< Robustness filter's DC gain, in (0, 1], default 1: the scalar Q, or the scale of a BinomialFilter's taps

    /**
     * @brief Phase lead that offsets the plant's lag [s], ≥ 0, default 0; rounded to
     *        m = round(lead/Ts) samples, and m plus the filter's half-width must be below N
     *
     * A time within roundoff of a whole number of samples counts as that number.
     */
    T lead{};
};

/**
 * @brief Filters a repetitive controller's internal model with a zero-phase binomial FIR, which
 *        rolls its gain off at the high harmonics.
 *
 * The filter is @f$Q(z) = \sum_{i=-M}^{M} q_i z^{-i}@f$ with @f$q_i = q\binom{2M}{M+i}/4^M@f$, the
 * spec's `q` its DC gain: `.half_width = 1` gives `q * [1, 2, 1] / 4`, and 2 gives
 * `q * [1, 4, 6, 4, 1] / 16`. It keeps nearly full rejection of the low harmonics and rolls the
 * model's gain off toward 0 near Nyquist, where the plant's phase is least known, and adds no
 * phase: the standard choice over the scalar `Q = q` a design without it has. Its window on the
 * memory must lie in the past, so the lead in samples plus the half-width must be below the period.
 *
 * `MaxHalfWidth` sizes the taps the result holds, 4 by default (9 taps); a `constexpr` design's
 * `Law<kRes, T>` holds the half-width it has, no more. A half-width above it is refused with
 * `DesignStatus::invalid_parameter`.
 *
 * @tparam MaxHalfWidth The largest half-width the result holds (default 4)
 */
template<size_t MaxHalfWidth = 4>
struct BinomialFilter {
    using option_kind = kind::RobustnessFilter;            ///< Design option kind
    static constexpr size_t max_half_width = MaxHalfWidth; ///< The largest half-width the result holds
    size_t                  half_width{1};                 ///< Half-width M of the filter, the taps on each side of the centre, 0 to MaxHalfWidth (default 1, [1, 2, 1]/4); 0 is the scalar Q
};

/**
 * @brief Holds a repetitive controller's period, learning gain, robustness filter, and phase lead,
 *        which `RepetitiveController` retunes at run time.
 *
 * The filter is Q(z), with the center tap `q_filter` and `q_half` taps on each side of it, the same
 * on both: `q_side[i - 1]` is the i-th. With `q_half = 0` it is a scalar Q. `design::repetitive`
 * fills it from its spec and a `BinomialFilter` among its options, and `RepetitiveController::gains()`
 * and `set_gains()` read and change it, `set_frequency()` its period.
 *
 * @tparam T        Scalar type
 * @tparam MaxQHalf Largest half-width of the filter (0: a scalar Q)
 */
template<typename T = double, size_t MaxQHalf = 0>
struct RepetitiveGains {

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
        for (size_t i = 0; i < damp::min(q_half, MaxQHalf); ++i) {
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

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr RepetitiveGains<damp::remove_const_t<U>, MaxQHalf> as() const {
        return detail::convert<scalar, scalar_type_t<damp::remove_const_t<U>>>(*this);
    }
};

/**
 * @brief Holds a repetitive controller's design: its gains, its sample period, and its status.
 *
 * @tparam MaxQHalf  Largest robustness-filter half-width it holds (a BinomialFilter's MaxHalfWidth, 0 without one)
 * @tparam MaxPeriod Buffer capacity in samples it names: at least the period plus the filter's
 *                   half-width, for a design made at start-up, whose Law's ::Dense runs on it, or a
 *                   `constexpr` design whose Law follows a period that grows. 0: none named, as a
 *                   `constexpr` design's Law sizes its buffer from its own period
 */
template<typename T = double, size_t MaxQHalf = 0, size_t MaxPeriod = 0>
struct [[nodiscard]] RepetitiveResult {
    static constexpr size_t q_half_max = MaxQHalf;  ///< Maximum robustness-filter half-width
    static constexpr size_t period_max = MaxPeriod; ///< Buffer capacity it names, in samples (0: none named)

    RepetitiveGains<T, MaxQHalf> gains{};                             ///< Period N, learning gain, robustness filter taps, and whole-sample phase lead
    scalar_type_t<T>             Ts{};                                ///< Fixed-rate tick sample period [s]
    bool                         success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus                 status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr RepetitiveResult<damp::remove_const_t<U>, MaxQHalf, MaxPeriod> as() const {
        return {.gains = damp::as<U>(gains), .Ts = static_cast<scalar_type_t<damp::remove_const_t<U>>>(Ts), .success = success, .status = status};
    }
};

namespace detail {

/**
 * @brief The result for @p gains at `Ts`: invalid_sample_time for a Ts that is not finite and
 *        positive, invalid_parameter for a lead that is not a time (@p lead_ok false), a tuning
 *        that does not run, or, with a MaxPeriod, a period and filter that do not fit that buffer;
 *        else ok.
 */
template<size_t MaxPeriod, typename T, size_t MaxQHalf>
constexpr RepetitiveResult<T, MaxQHalf, MaxPeriod> repetitive_result(const RepetitiveGains<T, MaxQHalf>& gains, T Ts, bool lead_ok) {
    using Result = RepetitiveResult<T, MaxQHalf, MaxPeriod>;
    if (!damp::finite_positive(Ts)) {
        return refused<Result>(DesignStatus::invalid_sample_time);
    }
    if (!lead_ok || !gains.valid() || (MaxPeriod > 0 && gains.period + gains.q_half > MaxPeriod)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{.gains = gains, .Ts = Ts};
    set_status(out, DesignStatus::ok);
    return out;
}

/** @brief The options design::repetitive takes: its robustness filter. A plug-in add-on is clamped with the law it adds to, and takes no limits. */
using repetitive_options = option_set<kind::RobustnessFilter>;

/** @brief The robustness filter's taps a repetitive design with the options @p Opts holds: a BinomialFilter's MaxHalfWidth, 0 for the scalar Q. */
template<typename... Opts>
inline constexpr size_t repetitive_taps = [] {
    if constexpr (option_count<kind::RobustnessFilter, Opts...> > 0) {
        return option_t<kind::RobustnessFilter, void, Opts...>::max_half_width;
    } else {
        return size_t{0};
    }
}();

} // namespace detail

/**
 * @brief Designs a plug-in repetitive controller, which rejects a periodic disturbance and all its
 *        harmonics, deployed at Ts.
 *
 * Designs a plug-in repetitive controller, which rejects a periodic reference or disturbance and all
 * its harmonics with one delay loop. The loop is the internal model of the periodic signal: a
 * positive-feedback delay line of one fundamental period,
 * @f$N = \operatorname{round}(2\pi / (\omega_0 T_s))@f$ samples. That one model puts infinite or
 * nearly infinite loop gain at the fundamental and at every harmonic at once, so it rejects more than
 * a stack of individual resonators does. Use it where the disturbance has many harmonics, such as
 * a rectifier's load on an inverter or a cogging torque; for a few harmonics, a `design::pr` with
 * `Harmonics` targets each one. It sits beside any base controller and adds a correction:
 * `u = base.step(r, y) + rc.step(r - y)`. It takes no limits, because the correction is clamped
 * together with the command of the law it adds to, and that law holds them. Deploy as
 * `Law<kRes, T>` or construct a `RepetitiveController` from the result.
 *
 * The robustness filter is the scalar `Q = q`, or with a `BinomialFilter` among the options a
 * zero-phase binomial FIR of the spec's `q` DC gain, the standard choice. The design refuses an
 * invalid spec with a status and asserts nothing, so it can be used inside `constexpr` design code.
 * The scalar type follows `Ts`, so a braced spec needs no template argument.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr double kGrid = 2.0 * damp::numbers::pi_v<double> * 50.0; // 50 Hz [rad/s]
 * // at 10 kHz: N = 200
 * constexpr auto kRep = design::repetitive({.w0 = kGrid}, kTs, design::BinomialFilter{.half_width = 2});
 * static constinit Law<kRep, float> rc; // delay buffer of N + 2 samples
 * float u = base.step(r, y) + rc.step(r - y); // base: the loop's own law, such as a PR; rc adds its correction
 * @endcode
 *
 * A design made at start-up, for example from a grid frequency measured at init, names its buffer's
 * capacity as `MaxPeriod`: the largest `N` plus the filter's half-width it may have. Its Law's
 * `::Dense` runs on that buffer, a `RepetitiveController<256, float>` in the example below. A period
 * longer than `MaxPeriod` is refused with `DesignStatus::invalid_parameter`. A `constexpr` design that
 * names one gives its Law's `::Tunable` that buffer, so `set_frequency()` follows a frequency that
 * drops.
 *
 * @code
 * static const auto kRep = design::repetitive<256>({.w0 = w_measured}, kTs);
 * Law<kRep, float>::Dense rc{kRep.as<float>()};
 * @endcode
 *
 * @tparam MaxPeriod Buffer capacity in samples: at least N plus the filter's half-width. 0 (default)
 *                   is for a `constexpr` design, whose Law sizes its buffer from N.
 * @param spec Fundamental frequency ω₀, learning gain k_rc, filter DC gain q, and phase lead (with m = round(lead/Ts) < N).
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref RepetitiveResult) holding the period N, learning gain, robustness
 *         filter, and phase lead in whole samples (`RepetitiveGains::lead_samples`), and Ts.
 *
 * @par Options
 * - `BinomialFilter`: the robustness filter, a zero-phase binomial FIR of half-width M, its taps
 *   scaled by the spec's `q`. The lead in samples plus M must be below N, and `N + M` within a
 *   `MaxPeriod` named.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a spec field is out of domain (a lead that is negative, not finite, or `N`
 *   samples or more with the filter's half-width included), the period is below 2 samples, a
 *   `BinomialFilter`'s half-width is above its `MaxHalfWidth`, or, with a `MaxPeriod`, the period
 *   plus the half-width is longer than it.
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
 * plant's phase is uncertain. A zero-phase FIR, @f$Q(z) = \sum_{i=-M}^{M} q_i z^{-i}@f$ with
 * @f$q_i = q_{-i}@f$, keeps near-unity gain on the low harmonics and rolls off near Nyquist. It can
 * run inside the loop because it multiplies the signal delayed by @f$N@f$ samples: its future taps
 * read samples already in the buffer, as long as @f$m + M < N@f$. @f$Q@f$ filters the output tap
 * as well as the memory, so it multiplies the whole learning loop, and the stability condition is
 * @f$\|Q(1 - k_{rc} z^m G_o)\|_\infty < 1@f$, where @f$G_o@f$ is the base loop's map from the
 * correction to @f$y@f$.
 *
 * @note Compare with MATLAB®, which has no single builtin: the internal model is a delay loop,
 *       `N = round(2 * pi / (w0 * Ts))`, `w(k) = q * w(k-N) + e(k)` and
 *       `u_rc(k) = k_rc * q * w(k-N+m)`.
 * @see "Repetitive control system: a new type servo system for periodic exogenous signals"
 *      (Hara, Yamamoto, Omata & Nakano, 1988), IEEE Trans. Automatic Control 33(7),
 *      doi:10.1109/9.1274
 */
template<size_t MaxPeriod = 0, typename T = double, typename... Opts>
    requires(!detail::design_option<T>)
constexpr RepetitiveResult<T, detail::repetitive_taps<Opts...>, MaxPeriod> repetitive(const RepetitiveSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::repetitive_options::check<Opts...>();
    constexpr size_t kTaps = detail::repetitive_taps<Opts...>;
    using scalar = scalar_type_t<T>;
    const auto   q = static_cast<scalar>(spec.q);
    const size_t period = detail::repetitive_period(spec.w0, Ts);
    const auto   lead = detail::nearest_samples(spec.lead, Ts, period);
    size_t       half = 0;
    if constexpr (kTaps > 0) {
        half = detail::the<kind::RobustnessFilter>(opts...).half_width;
        if (half > kTaps) {
            return detail::refused<RepetitiveResult<T, kTaps, MaxPeriod>>(DesignStatus::invalid_parameter);
        }
    }
    RepetitiveGains<T, kTaps> gains{
        .period = period,
        .gain = static_cast<scalar>(spec.gain),
        .q_filter = q * static_cast<scalar>(detail::binomial_tap(half, 0)),
        .lead_samples = lead ? *lead : size_t{0},
        .q_half = half,
    };
    for (size_t i = 1; i <= half; ++i) {
        gains.q_side[i - 1] = q * static_cast<scalar>(detail::binomial_tap(half, i));
    }
    return detail::repetitive_result<MaxPeriod>(gains, Ts, lead.has_value());
}

/** @brief Refuses a call without `Ts`. */
template<size_t MaxPeriod = 0, typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto repetitive(const RepetitiveSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return repetitive<MaxPeriod>(spec, T{0}, opts...);
}

} // namespace design

namespace detail {

/**
 * @brief @p g with room for @p M2 side taps: its taps up to @p M2 copied, its half-width as it is,
 *        which RepetitiveGains::valid() refuses past M2
 */
template<size_t M2, typename T, size_t M>
[[nodiscard]] constexpr design::RepetitiveGains<T, M2> repetitive_gains_in(const design::RepetitiveGains<T, M>& g) {
    if constexpr (M2 == M) {
        return g;
    } else {
        design::RepetitiveGains<T, M2> out{.period = g.period, .gain = g.gain, .q_filter = g.q_filter, .lead_samples = g.lead_samples, .q_half = g.q_half};
        for (size_t i = 0; i < damp::min(M, M2); ++i) {
            out.q_side[i] = g.q_side[i];
        }
        return out;
    }
}

} // namespace detail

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
 * constexpr double kGrid = 2.0 * damp::numbers::pi_v<double> * 50.0; // 50 Hz [rad/s]
 * static constexpr auto kRep = design::repetitive({.w0 = kGrid}, kTs); // at 10 kHz: N = 200
 * static constinit Law<kRep, float> rep;
 * // each tick, beside base, the loop's own law (a PI, a PR):
 * const float base_u = base.step(r, y);
 * const float u = clamp(base_u + rep.step(r - y), lo, hi);
 * rep.back_calculate(u, base_u); // what the plant received, and the base's command
 * @endcode
 *
 * @par The buffer
 * `MaxPeriod` is the size of the buffer. It has to hold the design's period N and the half-width of
 * its robustness filter. `Law<kRes, T>` of a `constexpr` design sizes it, from its period or from
 * the `MaxPeriod` its design call names where that is larger. The `::Dense` of a design made at
 * start-up has the `MaxPeriod` its design call names. A constructor does not deduce it: name it, or
 * take the `Law`'s. Beside the buffer, each sample costs one byte, which records how a clamp cut its
 * command.
 *
 * @par Changing gains and frequency
 * Read them, change them, and set them. They take effect at the next tick, and the buffer keeps
 * what it learned. `set_frequency(w0)` moves the period to a fundamental that drifts, a PLL's
 * estimate of the grid's, in whole samples; a longer period needs a buffer that holds it:
 * @code
 * static constexpr auto kRep = design::repetitive<220>({.w0 = kGrid}, kTs, design::BinomialFilter{});
 * static constinit Law<kRep, float>::Tunable rep; // room for 45 Hz and up at 10 kHz
 * if (!rep.set_frequency(w_grid)) { } // a PLL's 2π·f̂: refused past the buffer, nothing changed
 * @endcode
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
 * | Member | What it is |
 * | --- | --- |
 * | step(e) | one tick on the error e = r − y: the correction |
 * | track(u, e) | in place of `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, `u_ff` the base controller's command |
 * | gains(), set_gains(g) | the period, the learning gain, the filter's taps, and the lead (`design::RepetitiveGains`); changes them at run time |
 * | set_gains(res) | installs another design that fits the buffer, at the same sample period, and keeps what was learned |
 * | set_frequency(w0) | moves the period to the fundamental w0 |
 * | last_command(), sample_time() | the last correction; the sample period |
 * | last_status() | whether the last tick was taken, or refused for a NaN or ±Inf argument |
 * | valid(), reset() | whether it runs a design; clears what was learned |
 *
 * @tparam MaxPeriod Size of the buffer [samples]: at least N plus the filter's half-width
 * @tparam T         Scalar type (default: float)
 * @tparam MaxQHalf  Largest half-width of the zero-phase FIR robustness filter (0: a scalar Q)
 * @tparam Gains     Where the gains live: in the object (void, the default), or as
 *                   `Law<kRes, T>` and its `::Tunable` name it
 */
template<size_t MaxPeriod, typename T = float, size_t MaxQHalf = 0, typename Gains = void>
class RepetitiveController {
public:
    using scalar = scalar_type_t<T>;

    static_assert(MaxPeriod >= 2, "RepetitiveController needs MaxPeriod >= 2");

private:
    /** @brief The tuning's storage. */
    using Store = detail::gain_store_t<Gains, detail::RepetitiveGainSet<design::RepetitiveGains<T, MaxQHalf>>>;

    using GainSet = Store::Set;                     ///< The set it holds: its type says which terms
    static constexpr bool kHeld = !Store::constant; ///< The tuning is a member

    template<size_t, typename, size_t, typename>
    friend class RepetitiveController; // cross-precision converting ctor

    static constexpr size_t kLast = MaxPeriod - 1; ///< The ring's last slot

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store         k_{};          ///< The tuning: a member, or no storage on a constexpr design's Law<kRes, T>
    damp::array<T, MaxPeriod>           mem_{};        ///< The internal model w, a ring of MaxPeriod samples
    damp::array<signed char, MaxPeriod> clamp_{};      ///< Per tick, which way a clamp cut the command off (back_calculate): −1, 0, +1
    size_t                              write_idx_{0}; ///< The ring's slot the next step() writes
    T                                   e_last_{};     ///< The error the last step() stored
    T                                   u_cmd_{};      ///< The correction the last step() returned

    detail::TickStatus status_{}; ///< What the last tick did

    /** @brief A design it runs; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<GainSet::checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned. */
    constexpr RepetitiveController() = default;

    /** @brief Runs a design in another scalar, converted to `T`. */
    template<typename U, size_t M, size_t P>
        requires(!damp::is_same_v<U, T>)
    constexpr RepetitiveController(const design::RepetitiveResult<U, M, P>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : RepetitiveController(damp::as<T>(result)) {}

    /**
     * @brief Runs a design of `design::repetitive` whose period and filter fit the buffer and whose
     *        filter's half-width fits `MaxQHalf`.
     *
     * Any `MaxPeriod` the design named is accepted, and any largest half-width its
     * `BinomialFilter` named. A failed design, or one that does not fit, does not compile when it is
     * constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.
     */
    template<size_t M, size_t P>
    constexpr RepetitiveController(const design::RepetitiveResult<T, M, P>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : k_(stored(detail::repetitive_gains_in<MaxQHalf>(result.gains), result.Ts)),
          valid_(result.success && result.gains.q_half <= MaxQHalf && fits(detail::repetitive_gains_in<MaxQHalf>(result.gains))) {
        if (!valid_ && damp::is_constant_evaluated()) {
            // constant-evaluated (constinit / constexpr): a failed design, or one MaxPeriod cannot hold, does not compile
            detail::refuse_failed_design(result.success ? design::DesignStatus::invalid_parameter : result.status);
        }
    }

    /** @brief Copies a controller, with what it has learned, from another scalar or from a `Law<kRes, T>`. */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit RepetitiveController(const RepetitiveController<MaxPeriod, U, MaxQHalf, G>& other)
        : k_(stored(damp::as<T>(other.gains()), static_cast<scalar>(other.sample_time()))),
          clamp_(other.clamp_),
          write_idx_(other.write_idx_),
          e_last_(static_cast<T>(other.e_last_)),
          u_cmd_(static_cast<T>(other.u_cmd_)),
          status_(other.status_),
          valid_(other.valid_) {
        for (size_t i = 0; i < MaxPeriod; ++i) {
            mem_[i] = static_cast<T>(other.mem_[i]);
        }
    }

    // ---- the tick -----------------------------------------------------------------------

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
        if (!status_.takes(e)) {
            return u_cmd_;
        }
        const size_t n = k_->gains.period;

        // Phase-advanced output through the same zero-phase FIR: u_rc = k_rc·Q·w[k-N+lead].
        const T u_rc = static_cast<T>(k_->gains.gain) * filtered(n - k_->gains.lead_samples);

        //! w[k] = Q·w[k-N] + e[k], unless the command that read w[k-N] (m ticks ago, the lead) was
        //! cut off by a clamp and this error would push the next period's further past it. With no
        //! lead that command is this tick's, and back_calculate takes the error back: the slot here
        //! still holds the flag of the tick a ring ago.
        e_last_ = (k_->gains.lead_samples > 0 && winds_up(e, clamp_[detail::ring_back(write_idx_, k_->gains.lead_samples, kLast)])) ? T{0} : e;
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
        if (!valid_ || !status_.reports(u_sat, u_ff)) {
            return;
        }
        const T      asked = u_cmd_ + u_ff;
        const T      diff = u_sat - asked;
        const T      tol = T{4} * eps<T>() * (damp::abs(u_sat) + damp::abs(asked));
        const size_t last = detail::ring_back(write_idx_, 1, kLast); // this tick's slot
        clamp_[last] = (damp::abs(diff) > tol) ? ((diff < T{0}) ? static_cast<signed char>(-1) : static_cast<signed char>(1)) : static_cast<signed char>(0);
        if (k_->gains.lead_samples == 0 && winds_up(e_last_, clamp_[last])) {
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
        if (!valid_ || !status_.takes(u, e)) { // e is not learned: the add-on is not driving the plant
            return;
        }
        mem_[write_idx_] = filtered(k_->gains.period);
        clamp_[write_idx_] = 0;
        write_idx_ = detail::ring_next(write_idx_, kLast);
        e_last_ = T{0};
        u_cmd_ = u;
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the correction of the last `step()`, or the one the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return u_cmd_; }

    /** @brief Clears what was learned, and keeps the gains. */
    constexpr void reset() {
        mem_ = {};
        clamp_ = {};
        write_idx_ = 0;
        e_last_ = T{0};
        u_cmd_ = T{0};
        status_.reset();
    }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns the gains in force: the period, the learning gain, the filter's taps, and the phase lead. */
    [[nodiscard]] constexpr const auto& gains() const { return k_->gains; }

    /**
     * @brief Changes the gains, from the next tick on, and keeps what was learned.
     *
     * The buffer holds the last `MaxPeriod` samples, so a new period reads the memory one period
     * back as it is. Refused (false, nothing changed) for gains that do not run (`RepetitiveGains::valid()`),
     * a period and filter longer than the buffer, or a law that runs no design. A `Law<kRes, T>`,
     * whose gains are constants of the type, has no `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::RepetitiveGains<T, MaxQHalf>& g)
        requires kHeld
    {
        if (!valid_ || !fits(g)) {
            return false;
        }
        k_.set.gains = g;
        return true;
    }

    /**
     * @brief Installs another design of `design::repetitive`, in any scalar, from the next tick on,
     *        and keeps what was learned.
     *
     * Its period and filter have to fit this buffer, whatever `MaxPeriod` and largest half-width the
     * design named. The buffer holds the last `MaxPeriod` samples, so a new period reads the memory
     * one period back as it is. A controller that is not `valid()`, such as one default-constructed,
     * starts on the design.
     *
     * @return false, nothing changed, for a failed design, one at another sample period, or one
     *         that does not fit the buffer
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename U, size_t M, size_t P>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::RepetitiveResult<U, M, P>& result) {
        // In place, not through detail::install_redesign: that one starts a law on a copy, which here is a whole buffer of stack.
        const auto design = damp::as<T>(result);
        const auto gains = detail::repetitive_gains_in<MaxQHalf>(design.gains);
        if (!design.success || !fits(gains) || (valid_ && design.Ts != sample_time())) {
            return false;
        }
        k_.set.gains = gains;
        k_.set.Ts = design.Ts;
        valid_ = true;
        return true;
    }

    /**
     * @brief Moves the period to the fundamental @p w0, for a grid frequency that drifts.
     *
     * The period is N = round(2π/(ω₀·Ts)), and the gain, the filter, and the lead in samples stay.
     * The internal model moves in whole samples: a drift of less than half a sample changes
     * nothing. It is `set_gains` with the period alone changed, and refused as it is, also for a
     * @p w0 that is not finite and positive. A longer period needs a buffer to hold it: name one,
     * `design::repetitive<MaxPeriod>(spec, kTs)`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     *
     * @param w0 The new fundamental [rad/s], a PLL's estimate of the grid's
     * @return Whether the period moved to it
     */
    [[nodiscard]] constexpr bool set_frequency(scalar w0)
        requires kHeld
    {
        auto g = gains();
        g.period = detail::repetitive_period(w0, k_.set.Ts);
        return set_gains(g);
    }

    /** @brief Returns the sample period the design was made at [s]. */
    [[nodiscard]] constexpr scalar sample_time() const { return k_->Ts; }
    /**
     * @brief Returns whether the controller runs a design.
     *
     * False when default-constructed, and when built from a failed design or one that does not fit
     * the buffer: `step()` then returns 0.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Returns what the last tick did: `ok`, or `refused` where an argument was NaN or ±Inf.
     *
     * A refused tick changes nothing in the controller, its place in the period included, and
     * `step` returns the last correction. It stays `refused` until the next `step` or `track` that
     * is taken, or `reset()`, and a `back_calculate` in between records nothing. A controller that
     * is not `valid()` reads `refused`.
     */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return valid_ ? status_.last() : UpdateStatus::refused; }

private:
    // ---- installing a design ------------------------------------------------------------

    /** @brief The tuning's storage for @p gains at @p Ts: the member, or nothing on a constexpr design's Law<kRes, T>. */
    [[nodiscard]] static constexpr Store stored(const design::RepetitiveGains<T, MaxQHalf>& gains, scalar Ts) {
        if constexpr (kHeld) {
            Store k{};
            k.set.gains = gains;
            k.set.Ts = Ts;
            return k;
        } else {
            static_cast<void>(gains);
            static_cast<void>(Ts);
            return Store{};
        }
    }

    /** @brief Whether @p g runs on this buffer: a tuning that runs, its period and filter within MaxPeriod. */
    [[nodiscard]] static constexpr bool fits(const design::RepetitiveGains<T, MaxQHalf>& g) { return g.valid() && g.period + g.q_half <= MaxPeriod; }

    // ---- the tick -----------------------------------------------------------------------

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
        T            qw = static_cast<T>(k_->gains.q_filter) * mem_[centre];
        size_t       older = centre;
        size_t       newer = centre;
        for (size_t i = 1; i <= k_->gains.q_half; ++i) {
            older = detail::ring_back(older, 1, kLast); // w[k-d-i]
            newer = detail::ring_next(newer, kLast);    // w[k-d+i]
            qw += static_cast<T>(k_->gains.q_side[i - 1]) * (mem_[older] + mem_[newer]);
        }
        return qw;
    }

    /** @brief Whether learning the error @p e would push a command cut off towards @p cut (−1 from above, +1 from below, 0 not cut) further past the limit. The learning gain is positive. */
    [[nodiscard]] static constexpr bool winds_up(T e, signed char cut) { return (cut < 0 && e > T{0}) || (cut > 0 && e < T{0}); }
};

namespace detail {

/**
 * @brief The buffer a repetitive design's Law runs on: a `constexpr` design's period plus its
 *        filter's half-width (2 at least, for a failed one, which its Law refuses), or the
 *        MaxPeriod its design call names where that is larger; a design made at start-up's
 *        MaxPeriod.
 */
template<const auto& Res>
[[nodiscard]] consteval size_t repetitive_capacity() {
    constexpr size_t kNamed = design_t<Res>::period_max;
    if constexpr (constant_design<Res>) {
        return damp::max(damp::max(size_t{2}, Res.gains.period + Res.gains.q_half), kNamed);
    } else {
        static_assert(
            kNamed >= 2,
            "Law<kRes, T> of a repetitive design made at start-up runs on the buffer its design call names: "
            "design::repetitive<MaxPeriod>(spec, Ts, opts...), MaxPeriod the largest period plus filter half-width it may have."
        );
        return damp::max(size_t{2}, kNamed);
    }
}

/** @brief The side taps a repetitive design's Law holds: a `constexpr` design's half-width, a design made at start-up's largest. */
template<const auto& Res>
[[nodiscard]] consteval size_t repetitive_side_taps() {
    if constexpr (constant_design<Res>) {
        return damp::min(Res.gains.q_half, design_t<Res>::q_half_max); // a failed design's is refused where its Law is declared
    } else {
        return design_t<Res>::q_half_max;
    }
}

/**
 * @brief A repetitive design deploys as RepetitiveController. The structure is the design's, the
 *        buffer its period needs and the taps its filter has, no more, or the larger buffer its
 *        call names, which a period that grows needs. On the Law the ring's index arithmetic is on
 *        a constant period. ::Tunable and ::Dense retune it within that buffer, with set_gains and
 *        set_frequency. A design made at start-up runs on the MaxPeriod its call names, and one
 *        that names none does not compile.
 */
template<typename U, size_t M, size_t P>
struct law_family<design::RepetitiveResult<U, M, P>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = RepetitiveController<repetitive_capacity<Res>(), T, repetitive_side_taps<Res>(), Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        constexpr auto d = damp::as<T>(Res);
        constexpr auto kTaps = repetitive_side_taps<Res>();
        using Set = RepetitiveGainSet<design::RepetitiveGains<T, kTaps>, Checked::where_declared>;
        return damp::optional{Set{repetitive_gains_in<kTaps>(d.gains), d.Ts}};
    }
};

} // namespace detail

} // namespace damp
