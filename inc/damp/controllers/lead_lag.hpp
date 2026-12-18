// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once


/**
 * @file lead_lag.hpp
 * @brief Lead-lag compensators: design::lead, lag, lead_lag, and lead_lag_direct → design::LeadLagResult
 *        → LeadLagController, one first-order section or a lead and a lag in series
 *
 * @code
 * using namespace damp;
 * constexpr double kTs = 1e-3;
 * constexpr auto kLead = design::lead({.phase_max = 0.5, .wc = 100.0}, kTs); // φ_max [rad], ωc [rad/s], Ts [s]
 * constexpr auto tf = kLead.to_continuous_transfer_function();                                             // C(s) = K (s + z)/(s + p)
 * static constinit LeadLagController<float> c{kLead};
 * constexpr auto kBoth = design::lead_lag({.phase_max = 0.5, .wc = 100.0, .dc_gain_boost = 10.0}, kTs,
 *                                         design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
 * static constinit LeadLagController<float, 2> both{kBoth};                     // the lead, then the lag
 * @endcode
 *
 * @defgroup lead_lag Lead-Lag Compensator
 * @brief Lead/lag compensator design and discrete runtime for classical loop shaping
 *
 * A lead-lag section has the transfer function:
 *
 *   C(s) = K * (s + z) / (s + p)
 *
 * - Lead (z < p): Adds phase at a target frequency. Used to increase
 *   phase margin and improve transient response. Analogous to adding
 *   derivative action in a bounded frequency range.
 *
 * - Lag (z > p): Adds low-frequency gain without disturbing crossover.
 *   Used to reduce steady-state error. Analogous to adding integral
 *   action in a bounded frequency range.
 *
 * Design functions compute zero/pole locations and gain from intuitive
 * specifications (desired phase boost, crossover frequency, etc.); lead_lag puts a lead and a lag
 * in series, C(s) = Π K_i(s + z_i)/(s + p_i), which the same runtime runs section by section.
 * Each design's scalar follows Ts, so a braced spec needs no template argument.
 *
 * Common applications:
 * - Voltage/current loop compensation in DC-DC converters
 * - Phase margin improvement in feedback loops
 * - Gain shaping for disturbance rejection
 * - Cascade compensator design (lead + lag sections)
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/handover_fade.hpp"
#include "damp/controllers/detail/lead_lag_stage.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export (limits() returns its limits types)
#include "damp/design/actuator_limits.hpp"          // IWYU pragma: export
#include "damp/design/detail/lead_lag_rules.hpp"
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/handover.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

/**
 * @struct LeadLagGains
 * @brief Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p).
 *
 * Passed to `design::lead_lag_direct`, stored per section in `LeadLagResult`, and retuned at run
 * time through `LeadLagController::gains()` and `set_gains()`.
 */
template<typename T = double>
struct LeadLagGains {
    T K{}; ///< High-frequency gain K, finite (DC gain is K·z/p)
    T z{}; ///< Zero frequency z [rad/s], positive (places the zero at s = −z)
    T p{}; ///< Pole frequency p [rad/s], positive (places the pole at s = −p)

    /** @brief The same section in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr LeadLagGains<U> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief Continuous-time transfer function C(s) = K(s + z)/(s + p): num = {K, K·z}, den = {1, p}. */
    [[nodiscard]] constexpr TransferFunction<2, 2, T> to_continuous_transfer_function() const {
        return TransferFunction<2, 2, T>{
            .num = {K, K * z},
            .den = {T{1}, p},
        };
    }

    /** @brief Continuous-time state-space, controllable canonical form: A = −p, B = 1, C = K(z − p), D = K. */
    [[nodiscard]] constexpr StateSpace<1, 1, 1, T> to_continuous_state_space() const {
        return StateSpace{
            .A = Matrix<1, 1, T>{{-p}},
            .B = Matrix<1, 1, T>{{T{1}}},
            .C = Matrix<1, 1, T>{{K * (z - p)}},
            .D = Matrix<1, 1, T>{{K}},
        };
    }
};

/** @brief Specifies a lead compensator by its peak phase boost and target crossover frequency. */
template<typename T = double>
struct LeadSpec {
    T phase_max{}; ///< Maximum phase boost φmax [rad], in (0, π/2)
    T wc{};        ///< Target crossover frequency ωc where peak phase boost occurs [rad/s], > 0
};

/** @brief Specifies a lag compensator by its DC gain boost and how far below the crossover it sits. */
template<typename T = double>
struct LagSpec {
    T dc_gain_boost{};      ///< DC gain boost factor, > 1 (e.g., 10 for +20 dB)
    T wc{};                 ///< Target crossover frequency ωc to stay below [rad/s], > 0
    T margin_factor{T{10}}; ///< Ratio ωc/z, how far the lag zero sits below the crossover, > 0 (default 10); a larger one lags less at ωc
};

/** @brief Specifies a lead and a lag in series at one crossover frequency. */
template<typename T = double>
struct LeadLagSpec {
    T phase_max{};          ///< Lead section's maximum phase boost φmax [rad], in (0, π/2)
    T wc{};                 ///< Target crossover frequency ωc [rad/s], > 0
    T dc_gain_boost{};      ///< Lag section's DC gain boost factor, > 1
    T margin_factor{T{10}}; ///< Ratio ωc/z, how far the lag zero sits below the crossover, > 0 (default 10)
};

/**
 * @struct LeadLagLimits
 * @brief Holds the limits of a lead-lag law: on its output and on the output's move.
 *
 * Unbounded by default. The design sets the ones a law starts with from its options (ActuatorLimits,
 * ActuatorRateLimits), and the law reads and changes them at run time with LeadLagController::limits
 * and LeadLagController::set_limits.
 */
template<typename T = double>
struct LeadLagLimits {
    Bounds<1, T> actuator{};      ///< The output u [lower, upper]
    Bounds<1, T> actuator_rate{}; ///< The output's rate [lower, upper], in its units per second

    /** @brief Whether every limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return actuator.valid() && actuator_rate.valid(); }

    /** @brief The same limits in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr LeadLagLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct LeadLagResult
 * @brief Holds a lead-lag design deployed at a sample period: its sections in series, the limits
 *        the law starts with, and Ts.
 *
 * C(s) = Π K_i(s + z_i)/(s + p_i), section 0 first. LeadLagController runs each section by Tustin
 * at T_s, the map of a product being the product of the maps.
 *
 * A design with a design::Handover (`HO`) holds its fade time; without one the result holds
 * nothing for it.
 *
 * @tparam T  Scalar
 * @tparam NS Sections in series (1: a lead or a lag; 2: design::lead_lag's lead, then its lag)
 * @tparam HO The design took a design::Handover
 */
template<typename T = double, size_t NS = 1, bool HO = false>
struct [[nodiscard]] LeadLagResult {
    static_assert(NS >= 1, "A lead-lag law has at least one section.");
    static constexpr size_t sections = NS;  ///< The first-order sections in series
    static constexpr bool   kHandover = HO; ///< The design took a Handover
    using FadeTime = detail::maybe<HO, T, detail::LeadLagSlot::lead_lag_design_fade>;

    damp::array<LeadLagGains<T>, NS> gains{};                             ///< Parameters (K, z, p) for each section in series, starting from the input
    LeadLagLimits<T>                 limits{};                            ///< Initial limits on the output and output rate
    T                                Ts{};                                ///< Fixed-rate tick sample period [s]
    bool                             success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus                     status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed
    [[no_unique_address]] FadeTime   fade_time{};                         ///< [s] Handover::fade_time, on a design that took a Handover

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr LeadLagResult<U, NS, HO> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief Continuous-time transfer function Π K_i(s + z_i)/(s + p_i), highest power of s first. */
    [[nodiscard]] constexpr TransferFunction<NS + 1, NS + 1, T> to_continuous_transfer_function() const {
        TransferFunction<NS + 1, NS + 1, T> tf{};
        tf.num[0] = T{1};
        tf.den[0] = T{1};
        for (size_t i = 0; i < NS; ++i) { // multiply by K_i s + K_i z_i and by s + p_i, i + 1 coefficients so far
            for (size_t j = i + 1; j > 0; --j) {
                tf.num[j] = (gains[i].K * tf.num[j]) + (gains[i].K * gains[i].z * tf.num[j - 1]);
                tf.den[j] = tf.den[j] + (gains[i].p * tf.den[j - 1]);
            }
            tf.num[0] = gains[i].K * tf.num[0];
        }
        return tf;
    }

    /** @brief The continuous law C(s) as a state-space model from e = r − y to u: the series, section 0 first, one state per section. A failed design is the zero system. */
    [[nodiscard]] constexpr StateSpace<NS, 1, 1, T> to_continuous_state_space() const {
        return success ? chain<NS - 1>() : StateSpace<NS, 1, 1, T>{};
    }

    /**
     * @brief The law as a discrete state-space block from [r; y] to u, what design::close_loop and the
     *        margins close on the plant
     *
     * The runtime's tick, the continuous series mapped by Tustin at T_s, on r − y. The limits are not
     * part of it. A failed design is the zero system.
     */
    [[nodiscard]] constexpr StateSpace<NS, 2, 1, T> to_state_space() const {
        if (!success) {
            return {.Ts = Ts};
        }
        return detail::error_law(*discretize(to_continuous_state_space(), Ts, DiscretizationMethod::Tustin));
    }

private:
    /** @brief Sections 0 … I in series. */
    template<size_t I>
    [[nodiscard]] constexpr StateSpace<I + 1, 1, 1, T> chain() const {
        if constexpr (I == 0) {
            return gains[0].to_continuous_state_space();
        } else {
            return *::damp::series(chain<I - 1>(), gains[I].to_continuous_state_space());
        }
    }
};

namespace detail {

/** @brief The options a lead-lag design takes. */
using lead_lag_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits, kind::Handover>;

/** @brief Whether a lead-lag design's options @p Opts take a Handover: its result and its law hold the fade. */
template<typename... Opts>
inline constexpr bool lead_lag_handover = option_count<kind::Handover, Opts...> > 0;

/** @brief The result of a lead-lag design of @p NS sections with the options @p Opts. */
template<typename T, size_t NS, typename... Opts>
using lead_lag_result_t = LeadLagResult<T, NS, lead_lag_handover<Opts...>>;

/**
 * @brief A lead-lag design once its sections are placed: the options checked, then @p sections
 *        deployed at @p Ts, refused when a section or a limit is out of its domain, or with a
 *        Handover where the last section's pole is not at z = 0
 */
template<typename T, size_t NS, typename... Opts>
[[nodiscard]] constexpr lead_lag_result_t<T, NS, Opts...> lead_lag_deployed(const damp::array<ZeroPoleGain<T>, NS>& sections, T Ts, const Opts&... opts) {
    check_siso_options<lead_lag_options, Opts...>();
    using Result = lead_lag_result_t<T, NS, Opts...>;
    if (!damp::finite_positive(Ts)) {
        return refused<Result>(DesignStatus::invalid_sample_time);
    }
    Result out{.Ts = Ts};
    out.limits.actuator = siso_actuator_limits_of<T>(opts...);           // unbounded without one
    out.limits.actuator_rate = siso_actuator_rate_limits_of<T>(opts...); // unbounded without one
    for (size_t i = 0; i < NS; ++i) {
        out.gains[i] = LeadLagGains<T>{.K = sections[i].K, .z = sections[i].z, .p = sections[i].p};
        const bool in_domain = sections[i].ok && lead_lag_section_ok(sections[i].K, sections[i].z, sections[i].p);
        if (!in_domain || !lead_lag_coefficients(sections[i].K, sections[i].z, sections[i].p, Ts).finite()) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
    }
    if (!out.limits.actuator.valid() || !out.limits.actuator_rate.valid()) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    if constexpr (lead_lag_handover<Opts...>) {
        // A last section with memory of its output is preloaded by track(), exactly: a fade would have nothing to take
        const LeadLagGains<T>& last = out.gains[NS - 1];
        out.fade_time = static_cast<T>(the<kind::Handover>(opts...).fade_time); // finite_positive in T too
        if (!damp::finite_positive(out.fade_time) || !lead_lag_pole_at_origin(lead_lag_coefficients(last.K, last.z, last.p, Ts))) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
    }
    set_status(out, DesignStatus::ok);
    return out;
}

} // namespace detail

/**
 * @brief Designs a lead compensator that adds phase boost at crossover, deployed at Ts.
 *
 * Designs a first-order lead compensator @f$C(s) = K(s + z)/(s + p)@f$ with @f$z < p@f$. It adds
 * phase at the crossover frequency, which raises the phase margin and improves the transient
 * response. The largest phase advance, @f$\varphi_{\max}@f$, is at @f$\omega_c@f$, where the
 * compensator's gain is 1. Deploy as `Law<kRes, T>` or construct a `LeadLagController` from the
 * result. It accepts the same trailing options as `design::lead_lag`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kLead = design::lead({.phase_max = 0.6, .wc = 20.0}, kTs);
 * static constinit LeadLagController<float> lead{kLead};
 * @endcode
 *
 * @param spec Desired phase boost φmax and target crossover frequency ωc.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Single-section design result (@ref LeadLagResult).
 *
 * @par Options
 * - `Handover`: only where the last section's pole is at `z = 0`, `p = 2/Ts`, which holds no memory
 *   of its output for `track()` to preload. After a `track(u, e)` the first output is then `u`
 *   clamped into the actuator limits, and the mismatch with the law's own decays by
 *   `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design
 *   refuses the option there.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a spec field or limit is out of domain, a discrete coefficient
 *   overflows at `Ts`, or a `Handover` is given where the last section's pole is not at `z = 0` or
 *   with a `fade_time` that is not finite and positive.
 *
 * @par Algorithm
 * The zero and the pole sit symmetrically about ωc in log frequency:
 * @f[
 *   \alpha = \frac{1 - \sin\varphi_{\max}}{1 + \sin\varphi_{\max}},\qquad z = \omega_c\sqrt{\alpha},\qquad
 *   p = \frac{\omega_c}{\sqrt{\alpha}},\qquad K = \frac{1}{\sqrt{\alpha}} .
 * @f]
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini), lead compensation
 * @see lag() for the lag dual; lead_lag() for a lead and a lag in series
 */
template<typename T = double, typename... Opts>
[[nodiscard]] constexpr detail::lead_lag_result_t<T, 1, Opts...> lead(const LeadSpec<T>& spec, T Ts, const Opts&... opts) {
    return detail::lead_lag_deployed<T, 1>({detail::lead_section(spec.phase_max, spec.wc)}, Ts, opts...);
}

/**
 * @brief Designs a lag compensator that raises the DC gain below a crossover, deployed at Ts.
 *
 * Designs a first-order lag compensator @f$C(s) = K(s + z)/(s + p)@f$ with @f$z > p@f$. It adds gain
 * at low frequency, which reduces the steady-state error, without disturbing the crossover. Deploy
 * as `Law<kRes, T>` or construct a `LeadLagController` from the result. It accepts the same
 * trailing options as `design::lead_lag`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kLag = design::lag({.dc_gain_boost = 10.0, .wc = 20.0}, kTs);
 * static constinit LeadLagController<float> lag{kLag};
 * @endcode
 *
 * @param spec Desired DC gain boost, crossover frequency ωc, and margin factor.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Single-section design result (@ref LeadLagResult).
 *
 * @par Options
 * - `Handover`: only where the last section's pole is at `z = 0`, `p = 2/Ts`, which holds no memory
 *   of its output for `track()` to preload. After a `track(u, e)` the first output is then `u`
 *   clamped into the actuator limits, and the mismatch with the law's own decays by
 *   `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design
 *   refuses the option there.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a spec field or limit is out of domain, a discrete coefficient
 *   overflows at `Ts`, or a `Handover` is given where the last section's pole is not at `z = 0` or
 *   with a `fade_time` that is not finite and positive.
 *
 * @par Algorithm
 * For the margin factor m and the DC gain boost β:
 * @f[
 *   z = \frac{\omega_c}{m},\qquad p = \frac{z}{\beta},\qquad K = 1 .
 * @f]
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini), lag compensation
 * @see lead() for phase boost at crossover
 */
template<typename T = double, typename... Opts>
[[nodiscard]] constexpr detail::lead_lag_result_t<T, 1, Opts...> lag(const LagSpec<T>& spec, T Ts, const Opts&... opts) {
    return detail::lead_lag_deployed<T, 1>({detail::lag_section(spec.dc_gain_boost, spec.wc, spec.margin_factor)}, Ts, opts...);
}

/**
 * @brief Designs a lead and a lag in series at one crossover frequency, deployed at Ts.
 *
 * Designs a lead-lag compensator for classical loop shaping: first-order sections in series,
 * @f$C(s) = \prod K_i(s + z_i)/(s + p_i)@f$. A lead section (@f$z < p@f$) adds phase at the
 * crossover, which raises the phase margin and improves the transient response. A lag section
 * (@f$z > p@f$) adds gain at low frequency, which reduces the steady-state error, without
 * disturbing the crossover. Use `design::lead` or `design::lag` for a single section, or
 * `design::lead_lag_direct` for a section whose gain, zero, and pole you have. Deploy as
 * `Law<kRes, T>` or construct a `LeadLagController` from the result. The scalar type follows `Ts`,
 * so a braced spec needs no template argument.
 *
 * This function puts a lead and a lag in series at one crossover:
 * @f[
 *   C(s) = K_{\text{lead}}\,\frac{s + z_{\text{lead}}}{s + p_{\text{lead}}} \cdot \frac{s + z_{\text{lag}}}{s + p_{\text{lag}}} .
 * @f]
 * Section 0 is the lead and section 1 the lag. The lag is last because the runtime runs the last
 * section's recursion on the clamped output, and the lag's slow pole is the one that would wind up
 * behind a clamp.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kLoop = design::lead_lag({.phase_max = 0.6, .wc = 20.0, .dc_gain_boost = 10.0}, kTs);
 * static constinit LeadLagController<float, 2> loop{kLoop};
 * @endcode
 *
 * @param spec Lead phase boost φmax, crossover frequency ωc, lag DC gain boost, and margin factor.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Two-section design result (@ref LeadLagResult), the lead and then the lag, with the initial
 *         limits and Ts.
 *
 * @par Options
 * - `ActuatorLimits`: clamps the output `step()` returns. The last section's recursion runs on that
 *   clamped output, so a lag's slow pole holds at the clamp instead of charging toward its DC gain.
 *   The sections before the last run on their own outputs.
 * - `ActuatorRateLimits`: limits the output's rate. The last section's recursion runs on that
 *   clamped output too.
 * - `Handover`: only where the last section's pole is at `z = 0`, `p = 2/Ts`, which holds no memory
 *   of its output for `track()` to preload. After a `track(u, e)` the first output is then `u`
 *   clamped into the actuator limits, and the mismatch with the law's own decays by
 *   `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design
 *   refuses the option there.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a spec field or limit is out of domain, a discrete coefficient
 *   overflows at `Ts`, or a `Handover` is given where the last section's pole is not at `z = 0` or
 *   with a `fade_time` that is not finite and positive.
 *
 * @par Algorithm
 * The lead's largest phase advance is at ωc, where its gain is 1. The lag's zero is the margin
 * factor m below ωc, and its DC gain is the boost β:
 * @f[
 *   \alpha = \frac{1 - \sin\varphi_{\max}}{1 + \sin\varphi_{\max}},\qquad
 *   z_{\text{lead}} = \omega_c\sqrt{\alpha},\qquad p_{\text{lead}} = \frac{\omega_c}{\sqrt{\alpha}},\qquad
 *   K_{\text{lead}} = \frac{1}{\sqrt{\alpha}},
 * @f]
 * @f[
 *   z_{\text{lag}} = \frac{\omega_c}{m},\qquad p_{\text{lag}} = \frac{z_{\text{lag}}}{\beta},\qquad
 *   K_{\text{lag}} = 1 .
 * @f]
 * `LeadLagController` runs each section by Tustin at `Ts`, as `LeadLagResult::to_state_space()` does.
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini), lead compensation
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini), lag compensation
 */
template<typename T = double, typename... Opts>
[[nodiscard]] constexpr detail::lead_lag_result_t<T, 2, Opts...> lead_lag(const LeadLagSpec<T>& spec, T Ts, const Opts&... opts) {
    return detail::lead_lag_deployed<T, 2>(
        {detail::lead_section(spec.phase_max, spec.wc), detail::lag_section(spec.dc_gain_boost, spec.wc, spec.margin_factor)}, Ts, opts...
    );
}

/**
 * @brief Builds a first-order lead or lag section from the gain, zero, and pole you have, deployed
 *        at Ts.
 *
 * Builds one first-order section @f$C(s) = K(s + z)/(s + p)@f$ as given: a lead when @f$z < p@f$, a
 * lag when @f$z > p@f$. Deploy as `Law<kRes, T>` or construct a `LeadLagController` from the result.
 * It accepts the same trailing options as `design::lead_lag`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kSection = design::lead_lag_direct({.K = 2.0, .z = 100.0, .p = 500.0}, kTs);
 * static constinit LeadLagController<float> section{kSection};
 * @endcode
 *
 * @param gains Section gain K, zero z, and pole p, for C(s) = K(s + z)/(s + p).
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Single-section design result (@ref LeadLagResult).
 *
 * @par Options
 * - `Handover`: only where the last section's pole is at `z = 0`, `p = 2/Ts`, which holds no memory
 *   of its output for `track()` to preload. After a `track(u, e)` the first output is then `u`
 *   clamped into the actuator limits, and the mismatch with the law's own decays by
 *   `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design
 *   refuses the option there.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: a section parameter or limit is out of domain, a discrete coefficient
 *   overflows at `Ts`, or a `Handover` is given where `p` is not `2/Ts` or with a `fade_time` that
 *   is not finite and positive.
 */
template<typename T = double, typename... Opts>
[[nodiscard]] constexpr detail::lead_lag_result_t<T, 1, Opts...> lead_lag_direct(const LeadLagGains<T>& gains, T Ts, const Opts&... opts) {
    return detail::lead_lag_deployed<T, 1>({detail::ZeroPoleGain<T>{.K = gains.K, .z = gains.z, .p = gains.p, .ok = true}}, Ts, opts...);
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Runs a lead-lag compensator, first-order sections in series, on the tracking error.
 *
 * Each section is @f$K(s + z)/(s + p)@f$, discretized by Tustin at the design's sample period.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * static constinit LeadLagController ll{design::lead({.phase_max = 0.8, .wc = 100.0}, kTs).as<float>()};
 * // each tick:
 * float u = ll.step(r - y);
 * @endcode
 *
 * @par Limits and anti-windup
 * The output's move is clamped into `limits().actuator_rate` times Ts, then the output into
 * `limits().actuator`. The last section's recursion runs on the clamped output, so the slow pole of
 * a lag does not charge toward its DC gain behind the clamp. The sections before the last run on
 * their own outputs. Where a stage after the compensator clamps, `back_calculate(u_sat)` puts the
 * recursion on the output that went out.
 *
 * The move is from the law's share of the output applied last tick: its last output, `u_sat − u_ff`
 * after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()`
 * it is from 0.
 *
 * @par Handover
 * A `track` preloads the last section, so the next output is the input tracked. A last section
 * with its pole at `z = 0` (`p = 2/Ts`) holds no memory to preload: with a
 * `design::Handover{.fade_time}` among the design's options, the first `step` after a `track` is
 * the input tracked, clamped into the actuator limits, and the mismatch with the law's own output
 * decays by `exp(−Ts/fade_time)` each tick, a feedforward the last section's recursion does not
 * take as its own. Without one the law holds nothing for it and adds no work to the tick.
 *
 * @par Changing gains and limits
 * Read them, change them, and set them. They take effect at the next tick, and a retune keeps each
 * section's memory:
 * @code
 * auto g = ll.gains();
 * g[0].z = 12.0f;
 * if (!ll.set_gains(g)) { } // refused: nothing changed
 * @endcode
 *
 * @par A design that failed
 * A failed design does not compile when it is constant-evaluated. The same goes for a sample period
 * that is not positive, a section out of its domain, or a limit that is not a box. At run time it
 * leaves `valid()` false, and `step()` returns 0 and holds its state.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(e), step(r, y) | one tick on the error e = r − y |
 * | track(u, e), track(u, r, y) | in place of each `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the output that went out, where a stage after the compensator clamped it |
 * | gains(), set_gains(g) | each section's K, z, and p (`design::LeadLagGains`); changes them at run time |
 * | limits(), set_limits(lim) | the limits on the output and its move (`design::LeadLagLimits`); changes them at run time |
 * | last_command(), sample_time() | the last output; the sample period |
 * | valid(), reset() | whether the compensator runs; clears the sections, the last output, and a handover's mismatch |
 *
 * @see "Computer-Controlled Systems" (Åström & Wittenmark, 1997): the controller's recursion driven
 *      by the saturated output
 *
 * @tparam T     Scalar type (default: float)
 * @tparam NS    Sections in series (1: a lead or a lag; 2: design::lead_lag's)
 * @tparam Gains Where the sections live: in the object (void, the default), or as `Law<kRes, T>`
 *               and its `::Tunable` name it
 * @tparam HO    The output after a `track` fades from the input tracked (design::Handover)
 */
template<typename T = float, size_t NS = 1, typename Gains = void, bool HO = false>
class LeadLagController {
    static_assert(NS >= 1, "A lead-lag law has at least one section.");
    using Store = detail::gain_store_t<Gains, detail::LeadLagGainSet<T, NS, detail::SisoShape{}, HO>>;                                                    ///< The sections' storage
    using GainSet = Store::Set;                                                                                                                           ///< The set it holds: its type says which terms
    static constexpr bool kHeld = !Store::constant;                                                                                                       ///< The sections are members: set_gains changes them
    using Fixed = detail::fixed_limits_t<Store>;                                                                                                          ///< void, the limits members; or the constants of the type they are (a `constexpr` design's Law)
    static constexpr bool kLimitsHeld = damp::is_same_v<Fixed, void>;                                                                                     ///< The limits are members: set_limits changes them
    using Command = detail::SisoCommand<T, GainSet::siso, Fixed>;                                                                                         ///< The output's limits held, and its record
    static constexpr bool kHO = GainSet::handover;                                                                                                        ///< The output after a track fades from the input tracked
    using Fade = detail::maybe<kHO, detail::HandoverFade<T, T, false, detail::LeadLagSlot::lead_lag_fade_decay>, detail::LeadLagSlot::lead_lag_handover>; ///< The handover's mismatch, where the design took a Handover

    template<typename, size_t, typename, bool>
    friend class LeadLagController;

public:
    /** @brief Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned. */
    constexpr LeadLagController() = default;

    /** @brief Runs a design in another scalar, converted to `T`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr LeadLagController(const design::LeadLagResult<U, NS, HO>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : LeadLagController(result.template as<T>()) {}

    /**
     * @brief Runs a design of `design::lead`, `design::lag`, `design::lead_lag`, or
     *        `design::lead_lag_direct`.
     *
     * A design can be assigned too:
     * `LeadLagController<float> c = design::lead(spec, kTs).as<float>();`. One the law refuses does
     * not compile when it is constant-evaluated, and at run time leaves `valid()` false.
     */
    constexpr LeadLagController(const design::LeadLagResult<T, NS, HO>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : cmd_(result.limits.actuator, result.limits.actuator_rate, result.Ts) {
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (!damp::finite_positive(result.Ts) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_sample_time);
        }
        valid_ = result.success && damp::finite_positive(result.Ts) && Command::admits(result.limits.actuator, result.limits.actuator_rate) && take(result.gains, result.Ts);
        if constexpr (kHO && kHeld) {
            k_.set.fade = detail::fade_decay(result.Ts, result.fade_time);
        }
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a section out of its domain, or a limit that is not a box
        }
    }

    /** @brief Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`. */
    template<typename U, typename G>
        requires kHeld
    constexpr explicit LeadLagController(const LeadLagController<U, NS, G, HO>& o) : cmd_(o.cmd_, static_cast<T>(o.sample_time())) {
        damp::array<design::LeadLagGains<T>, NS> g{};
        for (size_t i = 0; i < NS; ++i) {
            stages_[i] = detail::LeadLagStage<T>(o.stages_[i]);
            g[i] = o.gains()[i].template as<T>();
        }
        valid_ = o.valid_ && Command::admits(o.limits().actuator.template as<T>(), o.limits().actuator_rate.template as<T>()) && take(g, static_cast<T>(o.sample_time()));
        if constexpr (kHO) {
            k_.set.fade = static_cast<T>(o.k_->fade);
            fade_.offset = static_cast<T>(o.fade_.offset);
            fade_.pending = o.fade_.pending;
        }
    }

    /**
     * @brief Returns whether the law has a design it runs.
     *
     * False when default-constructed, and when built from a design it refuses: `step()` then
     * returns 0. `set_gains` alone does not make it valid, since the sample period comes from a
     * design.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Runs one tick on the input @p e and returns the output.
     *
     * @param e The compensator's input, usually the error r − y
     * @return The output, inside the limits; 0 on a compensator that is not `valid()`
     */
    [[nodiscard]] constexpr T step(T e) {
        if (!valid_) {
            return T{0};
        }
        const T v = into_last(e);
        auto&   last = stages_[NS - 1];
        const T own = last.raw(v, k_->sections[NS - 1].k);
        if constexpr (kHO) {
            const T faded = fade_.carried(own, k_->fade);
            const T u = cmd_.emit(own + faded);
            last.e_prev = v;
            last.u_prev = u - faded; // the recursion's share of the output: the fade is a feedforward
            return u;
        } else {
            const T u = cmd_.emit(own);
            last.e_prev = v;
            last.u_prev = u;
            return u;
        }
    }

    /** @brief Runs one tick on the reference @p r and the measurement @p y, as `step(r - y)`, the form a `Cascade` takes. */
    [[nodiscard]] constexpr T step(T r, T y) { return step(r - y); }

    /**
     * @brief Takes the place of `step(e)` while another source drives the plant, so that the next
     *        output starts from @p u.
     *
     * The sections before the last run on @p e. The last one's memory is preloaded so that a `step`
     * at the same @p e returns @p u clamped into `limits().actuator`. @p u is recorded as the
     * output applied, so the first move is from it. A last section with its pole at `z = 0`
     * (`p = 2/Ts`) has no memory of its output to preload: the next `step` returns the law's own
     * output, or with a `design::Handover` @p u clamped into the actuator limits, the mismatch
     * fading by `exp(−Ts/fade_time)` a tick.
     *
     * @param u The output applied
     * @param e The compensator's input
     */
    constexpr void track(T u, T e) {
        if (!valid_) {
            return;
        }
        T v = e;     // the last section's input on this tick
        T ahead = e; // and on the next one, at the same e
        for (size_t i = 0; i + 1 < NS; ++i) {
            v = stages_[i](v, k_->sections[i].k);
            ahead = stages_[i].raw(ahead, k_->sections[i].k);
        }
        stages_[NS - 1].preload(v, ahead, cmd_.saturate(u), k_->sections[NS - 1].k);
        cmd_.hand_over(u);
        if constexpr (kHO) {
            fade_.hand_over(cmd_.saturate(u));
        }
    }

    /** @brief Takes the place of `step(r, y)` while another source drives the plant, as `track(u, r - y)`. */
    constexpr void track(T u, T r, T y) { track(u, r - y); }

    /**
     * @brief Records the output that went out, so that the last section does not wind up against a
     *        clamp after the compensator.
     *
     * Where `u_sat − u_ff`, the compensator's share of what was applied, is not its last output
     * (beyond rounding), the last section's recursion continues from it, and so does the next move.
     * Without a clamp nothing changes.
     *
     * @param u_sat The output that went out
     * @param u_ff  What was added to the output before the clamp
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        if (!valid_) {
            return;
        }
        const T applied = u_sat - u_ff;
        const T last = cmd_.last();
        if (damp::abs(applied - last) > (T{4} * eps<T>() * (damp::abs(applied) + damp::abs(last)))) {
            stages_[NS - 1].u_prev = applied;
        }
        cmd_.applied(u_sat, u_ff);
    }

    /** @brief Returns the output of the last `step()`, or the one the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return cmd_.last(); }

    /** @brief Clears every section's memory, the last output, and a handover's mismatch, and keeps the gains and the limits. The next move is from 0. */
    constexpr void reset() {
        for (size_t i = 0; i < NS; ++i) {
            stages_[i].reset();
        }
        cmd_.reset();
        if constexpr (kHO) {
            fade_.clear();
        }
    }

    /** @brief Returns each section's K, z, and p in force: the design's, or the last ones `set_gains` took. */
    [[nodiscard]] constexpr damp::array<design::LeadLagGains<T>, NS> gains() const {
        damp::array<design::LeadLagGains<T>, NS> g{};
        for (size_t i = 0; i < NS; ++i) {
            g[i] = design::LeadLagGains<T>{.K = k_->sections[i].K, .z = k_->sections[i].z, .p = k_->sections[i].p};
        }
        return g;
    }

    /**
     * @brief Changes the sections, from the next tick on, and keeps each section's memory.
     *
     * Refused (false, nothing changed) for a K that is not finite, a z or a p that is not finite
     * and positive, or a coefficient that overflows at the sample period. A `Law<kRes, T>`, whose
     * sections are constants of the type, has no `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const damp::array<design::LeadLagGains<T>, NS>& g)
        requires kHeld
    {
        return take(g, k_->Ts);
    }

    /** @brief Returns the limits in force: the design's, or the last ones `set_limits` took. */
    [[nodiscard]] constexpr design::LeadLagLimits<T> limits() const { return design::LeadLagLimits<T>{.actuator = cmd_.actuator(), .actuator_rate = cmd_.actuator_rate()}; }

    /**
     * @brief Changes the limits, from the next tick on.
     *
     * Refused (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its
     * upper one. A `Law<kRes, T>::Tunable` also refuses to bound what its design left unbounded,
     * which `::Dense` takes. A `Law<kRes, T>`, whose limits are constants of the type, has no
     * `set_limits`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::LeadLagLimits<T>& lim)
        requires kLimitsHeld
    {
        return cmd_.set(lim.actuator, lim.actuator_rate, k_->Ts);
    }

private:
    friend struct detail::Access; // the hooks Cascade and the composites read

    /** @brief Whether the law holds a limit on its command: the runtime does; a `constexpr` design's Law only where its design gives an ActuatorLimits. */
    static constexpr bool holds_actuator_limit = Command::holds_actuator;

    /** @brief Whether the law holds a limit on its command's move: the runtime does; a `constexpr` design's Law only where its design gives an ActuatorRateLimits. */
    static constexpr bool holds_move_limit = Command::holds_actuator_rate;

    /** @brief Returns the limits on one tick's move, `limits().actuator_rate` times Ts: unbounded where the law holds none. */
    [[nodiscard]] constexpr Bounds<1, T> actuator_move() const { return cmd_.actuator_move(); }

public:
    /** @brief Returns the sample period Ts [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

private:
    /** @brief The sections before the last, one tick on `e`: the last section's input. */
    [[nodiscard]] constexpr T into_last(T e) {
        T v = e;
        for (size_t i = 0; i + 1 < NS; ++i) {
            v = stages_[i](v, k_->sections[i].k);
        }
        return v;
    }

    /**
     * @brief Store @p g at the period @p Ts when every section is in its domain, keeping each
     *        section's memory; nothing changed otherwise. On a `constexpr` design's Law<kRes, T>, whose
     *        sections are the type's, whether they are.
     */
    [[nodiscard]] constexpr bool take(const damp::array<design::LeadLagGains<T>, NS>& g, T Ts) {
        if constexpr (kHeld) {
            auto set = detail::lead_lag_gain_set<GainSet::siso, kHO>(g, Ts);
            if (!set) {
                return false;
            }
            if constexpr (kHO) {
                set->fade = k_.set.fade; // the fade is the design's, not the sections'
            }
            k_.set = *set;
            return true;
        } else {
            static_cast<void>(g);
            static_cast<void>(Ts);
            return Store::ok; // checked once, when the type was formed
        }
    }

    damp::array<detail::LeadLagStage<T>, NS>                      stages_{};     ///< Each section's memory, in series
    [[no_unique_address]] Store                                   k_{};          ///< Each section's K, z, p, T_s, and the coefficients at it: members, or no storage on a constexpr design's Law<kRes, T>
    Command                                                       cmd_{};        ///< The output's limits and its move's (those held), the output step() returned or track() recorded, and the next move's base
    [[no_unique_address]] Fade                                    fade_{};       ///< The handover's mismatch: no storage without a Handover
    [[no_unique_address]] detail::Validity<GainSet::siso.checked> valid_{false}; ///< False when built from a design it refuses (step() returns 0); always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/** @brief Deduce the runtime from its design, keeping the result's scalar, sections, and handover. */
template<typename T, size_t NS, bool HO>
LeadLagController(const design::LeadLagResult<T, NS, HO>&) -> LeadLagController<T, NS, void, HO>;

namespace detail {

/**
 * @brief A lead-lag design deploys as LeadLagController, its structure its section count.
 *        ::Tunable's set_gains keeps each section's memory.
 */
template<typename U, size_t NS, bool HO>
struct law_family<design::LeadLagResult<U, NS, HO>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = LeadLagController<T, NS, Gains, HO>; ///< The runtime on a gain store
    /** @brief The design's set, with a Handover's factor per tick. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        constexpr auto d = Res.template as<T>();
        auto           set = lead_lag_gain_set<siso_shape_of(Res.limits), HO>(d.gains, d.Ts);
        if constexpr (HO) {
            if (set) {
                set->fade = fade_decay(d.Ts, d.fade_time);
            }
        }
        return set;
    }
};

} // namespace detail

} // namespace damp
