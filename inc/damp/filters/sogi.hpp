// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file sogi.hpp
 * @brief Quadrature generators on a second-order generalized integrator (SOGI, MSTOGI), and the
 *        frequency-locked loop on one (design::sogi_fll → SOGIFLL).
 */

#include "damp/backend.hpp"
#include "damp/design/detail/field.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/model_result.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export
#include "damp/law.hpp"                      // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/** @brief Which of the quadrature generator's optional members an Off stands in for (Off, maybe). */
enum class SogiSlot : uint8_t {
    sogi_washout, ///< QuadratureGenerator's washout state (a generator that keeps the DC offset)
};

/** @brief Whether a quadrature generator holds the washout that takes a DC offset out of its quadrature: a SOGI does not, an MSTOGI does. */
enum class Washout : uint8_t {
    none, ///< It keeps the DC offset (SOGI)
    held, ///< It holds the washout and rejects the DC offset (MSTOGI)
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::SogiSlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp {

namespace design {

namespace detail {

/** @brief A resonator needs f0 > 0 and alpha > 0, both finite. */
template<typename T>
[[nodiscard]] constexpr bool valid_resonator(T f0, T alpha) {
    return (f0 > T{0}) && (alpha > T{0}) && damp::isfinite(f0) && damp::isfinite(alpha);
}

/** @brief The exact ZOH model at Ts of a continuous design result, or the reason it is refused. */
template<size_t NX, typename T>
constexpr StateSpaceResult<NX, 1, 2, T> sampled(const StateSpaceResult<NX, 1, 2, T>& continuous, T Ts) {
    if (!(Ts > T{0}) || !damp::isfinite(Ts)) {
        return refused<StateSpaceResult<NX, 1, 2, T>>(DesignStatus::invalid_sample_time);
    }
    if (!continuous.success) {
        return continuous;
    }
    const auto sys_d = discretize(continuous.sys, Ts, DiscretizationMethod::ZOH);
    if (!sys_d) {
        return refused<StateSpaceResult<NX, 1, 2, T>>(DesignStatus::singular);
    }
    return designed(*sys_d);
}

} // namespace detail

/**
 * @struct SOGISpec
 * @brief Sets a generalized integrator's center frequency and damping gain.
 *
 * Pass it to `design::sogi` and `design::mstogi`, and to every tick of `SOGI` and `MSTOGI`. A lower
 * gain filters harder and settles later.
 */
template<typename T = double>
struct SOGISpec {
    T                        frequency{};                     ///< Center frequency f₀ [Hz], finite and > 0
    damp::type_identity_t<T> gain{damp::numbers::sqrt2_v<T>}; ///< Damping gain α, finite and > 0, typically 1 to 2 (default √2)
};

/** @brief SOGISpec{…}: the scalar is its first field's, double for an integer. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
SOGISpec(T) -> SOGISpec<detail::literal_scalar_t<T>>;
/** @brief The same, with the field after it. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
SOGISpec(T, damp::type_identity_t<detail::literal_scalar_t<T>>) -> SOGISpec<detail::literal_scalar_t<T>>;

/**
 * @brief Designs the generator as a continuous-time state-space model.
 *
 * Designs a second-order generalized integrator (SOGI) as a state-space model, which band-passes a
 * signal about one frequency and gives the same signal 90° behind. Its input is the signal `v`, and its
 * two outputs are the band-passed signal `v′` and its quadrature `qv′`. Both have unity gain at the
 * center frequency. Grid synchronization reads a single-phase signal's phase from the pair. The model
 * is for simulation and analysis. On a target, run a `SOGI`, which takes its frequency on every tick,
 * or design a `design::sogi_fll`, which tracks it.
 *
 * @param spec Center frequency f₀ [Hz] and damping gain α.
 * @return Design result (@ref StateSpaceResult) holding the model, with the outputs [v′, qv′], and the status.
 *
 * @par Errors
 * - `invalid_parameter`: `frequency` or `gain` is not finite and positive.
 *
 * @par Algorithm
 * With @f$\omega_0 = 2\pi f_0@f$, the transfer functions from @f$v@f$ are
 * @f[
 *   \frac{v'}{v} = \frac{\alpha\omega_0 s}{s^2 + \alpha\omega_0 s + \omega_0^2}, \qquad
 *   \frac{qv'}{v} = \frac{\alpha\omega_0^2}{s^2 + \alpha\omega_0 s + \omega_0^2}.
 * @f]
 * The error @f$v - v'@f$ is a notch at @f$\omega_0@f$,
 * @f$(s^2 + \omega_0^2) / (s^2 + \alpha\omega_0 s + \omega_0^2)@f$. The quadrature passes a DC offset of
 * the input with the gain @f$\alpha@f$. `design::mstogi` removes it.
 */
template<typename T = double>
constexpr StateSpaceResult<2, 1, 2, T> sogi(const SOGISpec<T>& spec) {
    const T f0 = spec.frequency;
    const T alpha = spec.gain;
    if (!detail::valid_resonator(f0, alpha)) {
        return detail::refused<StateSpaceResult<2, 1, 2, T>>(DesignStatus::invalid_parameter);
    }
    const T w0 = T{2} * damp::numbers::pi_v<T> * f0;
    return detail::designed(StateSpace{
        .A = Matrix<2, 2, T>{
            {-alpha * w0, -w0},
            {w0, T{0}},
        },

        .B = Matrix<2, 1, T>{
            {alpha * w0},
            {T{0}},
        },

        .C = Matrix<2, 2, T>{
            {T{1}, T{0}},
            {T{0}, T{1}},
        },

        .D = Matrix<2, 1, T>::zeros(),
    });
}

/**
 * @brief Designs the generator as a discrete-time state-space model at the sample period Ts.
 *
 * The model is the exact ZOH discretization of the continuous one. `SOGI` does not run it: it forms its
 * own resonator from the frequency each tick gives it.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kSogi = design::sogi({.frequency = 50.0}, kTs); // the gain left out: √2
 * // each sample of a simulation: y = kSogi.sys.C * x; x = (kSogi.sys.A * x) + (kSogi.sys.B * v);
 * @endcode
 *
 * @param spec Center frequency f₀ [Hz] and damping gain α.
 * @param Ts Sample period [s], finite and positive.
 * @return Design result (@ref StateSpaceResult) holding the model, with the outputs [v′, qv′], and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `singular`: the discretization failed.
 */
template<typename T = double>
constexpr StateSpaceResult<2, 1, 2, T> sogi(const SOGISpec<T>& spec, T Ts) {
    return detail::sampled(sogi(spec), Ts);
}

/**
 * @brief Designs the generator as a continuous-time state-space model.
 *
 * Designs a mixed second- and third-order generalized integrator (MSTOGI) as a state-space model, which
 * band-passes a signal about one frequency and gives the same signal 90° behind, free of the input's DC
 * offset. The quadrature of a `design::sogi` passes an offset with the gain @f$\alpha@f$, which corrupts a phase
 * read from the pair. This one tracks the offset with a third integrator and subtracts it. Its input is
 * the signal `v`, and its two outputs are the band-passed signal `v′` and the quadrature. Both have unity
 * gain at the center frequency. The model is for simulation and analysis. On a target, run an `MSTOGI`,
 * which takes its frequency on every tick.
 *
 * @param spec Center frequency f₀ [Hz] and damping gain α.
 * @return Design result (@ref StateSpaceResult) holding the model, with the outputs [v′, quadrature], and the status.
 *
 * @par Errors
 * - `invalid_parameter`: `frequency` or `gain` is not finite and positive.
 *
 * @par Algorithm
 * The states are the in-phase signal @f$v'@f$, the quadrature @f$v''@f$, and the offset's tracker
 * @f$o@f$. With @f$\omega_0 = 2\pi f_0@f$,
 * @f[
 *   \dot v' = \alpha\omega_0 (v - v') - \omega_0 v'', \qquad
 *   \dot v'' = \omega_0 v', \qquad
 *   \dot o = \alpha\omega_0 (v - v') - \omega_0 o.
 * @f]
 * The outputs are @f$v'@f$ and @f$qv' = v'' - o@f$:
 * @f[
 *   \frac{v'}{v} = \frac{\alpha\omega_0 s}{s^2 + \alpha\omega_0 s + \omega_0^2}, \qquad
 *   \frac{qv'}{v} = \frac{\alpha\omega_0 s\,(\omega_0 - s)}{(s + \omega_0)(s^2 + \alpha\omega_0 s + \omega_0^2)}.
 * @f]
 * The zero at @f$s = 0@f$ rejects the offset. At @f$\omega_0@f$ the two outputs are 1 and 1 at −90°.
 *
 * @see "Discrete-time implementation of second order generalized integrators for grid converters"
 *      (Rodríguez et al., 2008), IECON, https://doi.org/10.1109/IECON.2008.4757983
 */
template<typename T = double>
constexpr StateSpaceResult<3, 1, 2, T> mstogi(const SOGISpec<T>& spec) {
    const T f0 = spec.frequency;
    const T alpha = spec.gain;
    if (!detail::valid_resonator(f0, alpha)) {
        return detail::refused<StateSpaceResult<3, 1, 2, T>>(DesignStatus::invalid_parameter);
    }
    const T w0 = T{2} * damp::numbers::pi_v<T> * f0;
    const T alpha_omega = alpha * w0;

    return detail::designed(StateSpace{
        .A = Matrix<3, 3, T>{
            {-alpha_omega, -w0, T{0}},
            {w0, T{0}, T{0}},
            {-alpha_omega, T{0}, -w0},
        },

        .B = Matrix<3, 1, T>{
            {alpha_omega},
            {T{0}},
            {alpha_omega},
        },

        .C = Matrix<2, 3, T>{
            {T{1}, T{0}, T{0}},  // v_o   = v′      (band-pass)
            {T{0}, T{1}, T{-1}}, // q·v_o = v″ − v‴ (DC-rejecting quadrature)
        },

        .D = Matrix<2, 1, T>::zeros(),
    });
}

/**
 * @brief Designs the generator as a discrete-time state-space model at the sample period Ts.
 *
 * The model is the exact ZOH discretization of the continuous one, so its center frequency is not
 * warped. `MSTOGI` does not run it: it uses a lighter realization, the undamped resonator with a
 * forward-Euler step for the offset's tracker.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kMstogi = design::mstogi({.frequency = 50.0}, kTs); // the gain left out: √2
 * // each sample of a simulation: y = kMstogi.sys.C * x; x = (kMstogi.sys.A * x) + (kMstogi.sys.B * v);
 * @endcode
 *
 * @param spec Center frequency f₀ [Hz] and damping gain α.
 * @param Ts Sample period [s], finite and positive.
 * @return Design result (@ref StateSpaceResult) holding the model, with the outputs [v′, quadrature], and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `singular`: the discretization failed.
 */
template<typename T = double>
constexpr StateSpaceResult<3, 1, 2, T> mstogi(const SOGISpec<T>& spec, T Ts) {
    return detail::sampled(mstogi(spec), Ts);
}

} // namespace design

/**
 * @brief Holds a signal's band-passed copy and the same signal 90° behind, as `SOGI` and `MSTOGI` return them.
 *
 * `const auto [v, qv] = sogi.step(in, {.frequency = f}, Ts);` reads both.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct [[nodiscard]] QuadraturePair {
    T in_phase{};   ///< v′, the signal band-passed about the center frequency
    T quadrature{}; ///< qv′, the same 90° behind
};

namespace detail {

/** @brief One tick's turn of a resonator: the angle it moves by, with its sine and cosine. */
template<typename T>
struct ResonatorTurn {
    T angle{};      ///< [rad] 2π·f·Ts
    T sine{};       ///< Its sine
    T cosine{T{1}}; ///< Its cosine

    /** @brief The turn at @p f [Hz] over @p Ts [s]. */
    [[nodiscard]] static constexpr ResonatorTurn of(T f, T Ts) {
        const T angle = T{2} * damp::numbers::pi_v<T> * f * Ts;
        const auto [s, c] = damp::sincos(angle);
        return {.angle = angle, .sine = s, .cosine = c};
    }

    /** @brief The resonator's state @p x = [quadrature, band-pass] turned by one tick, with @p u, held over it, as its input. */
    constexpr void advance(ColVec<2, T>& x, T u) const {
        const T quadrature = x(0);
        const T bandpass = x(1);
        x(0) = (cosine * quadrature) + (sine * bandpass) + ((T{1} - cosine) * u);
        x(1) = (-sine * quadrature) + (cosine * bandpass) + (sine * u);
    }
};

/**
 * @brief A quadrature generator's state and its tick on a turn formed outside, so that two
 *        generators at one frequency share its sine and cosine (DSOGIPLL)
 *
 * @tparam W Whether it holds the washout that takes a DC offset out of the quadrature (MSTOGI)
 */
template<typename T, Washout W>
struct QuadratureGenerator {
    /**
     * @brief One tick on the sample @p in at the damping gain @p gain: {v′ (band-pass), qv′ (quadrature)}
     *
     * @param in        Input sample
     * @param gain      Damping gain α
     * @param turn      This tick's turn
     * @param reject_dc Whether the quadrature is returned less its DC offset, where the washout is held
     */
    constexpr QuadraturePair<T> step(T in, T gain, const ResonatorTurn<T>& turn, [[maybe_unused]] bool reject_dc = true) {
        // The error and the step read one stored x (detail::correct_estimate).
        return correct_estimate(x_, [this, in, gain, turn, reject_dc](ColVec<2, T>& x) {
            const T                 u = (in - x(1)) * gain;
            const QuadraturePair<T> y{.in_phase = x(1), .quadrature = x(0)};
            turn.advance(x, u);
            if constexpr (W == Washout::held) {
                offset_ += (u - offset_) * turn.angle;
                return reject_dc ? QuadraturePair<T>{.in_phase = y.in_phase, .quadrature = y.quadrature - offset_} : y;
            } else {
                static_cast<void>(this);
                static_cast<void>(reject_dc);
                return y;
            }
        });
    }

    /** @brief The pair at the state held: what a refused sample returns. */
    constexpr QuadraturePair<T> held() const {
        if constexpr (W == Washout::held) {
            return {.in_phase = x_(1), .quadrature = x_(0) - offset_};
        } else {
            return {.in_phase = x_(1), .quadrature = x_(0)};
        }
    }

private:
    ColVec<2, T> x_{}; ///< [quadrature, band-pass]

    /** @brief The quadrature's DC offset, as the washout tracks it. */
    [[no_unique_address]] maybe<W == Washout::held, T, SogiSlot::sogi_washout> offset_{};
};

/** @brief What SOGI and MSTOGI share: a quadrature generator whose frequency, gain, and period are given each tick. */
template<typename T, Washout W>
class LiveQuadratureGenerator {
public:
    /**
     * @brief Advances the generator one sample and returns the pair {v′, qv′}, the band-passed signal and its quadrature 90° behind.
     *
     * A sample, a frequency, a gain, or a period that is not finite, or a negative period, is refused
     * (`last_status()`): the state holds, and the pair returned is the one it holds.
     *
     * @param in Input sample.
     * @param at Center frequency f₀ [Hz] and damping gain α of this tick: `{.frequency = f, .gain = a}`, α √2 when left out.
     * @param Ts Time since the last sample [s].
     */
    constexpr QuadraturePair<T> step(T in, const design::SOGISpec<T>& at, T Ts) {
        const bool taken = damp::isfinite(in) && damp::isfinite(at.frequency) && damp::isfinite(at.gain) && period_usable(Ts);
        last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused;
        return taken ? generator_.step(in, at.gain, ResonatorTurn<T>::of(at.frequency, Ts)) : generator_.held();
    }

    /** @brief Returns what the last step did with its sample: taken, or refused and the state held. */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Clears the generator's state and the last status. */
    constexpr void reset() {
        generator_ = {};
        last_status_ = UpdateStatus::ok;
    }

private:
    QuadratureGenerator<T, W> generator_{};                   ///< The resonator, and its washout
    UpdateStatus              last_status_{UpdateStatus::ok}; ///< What the last step did with its sample
};

} // namespace detail

/**
 * @brief Filters a sine, and gives the same sine a quarter period behind, at a frequency you set on each tick.
 *
 * It is a second-order generalized integrator (SOGI): it band-passes its input about the center
 * frequency and gives the same signal 90° behind. Call `step(in, {.frequency, .gain}, Ts)` once per
 * sample. It returns the two as a `QuadraturePair`, `.in_phase` (v′) and `.quadrature` (qv′).
 *
 * Nothing designs it: the frequency, the damping gain, and the period are arguments of its tick, because
 * the PLL or FLL around it moves them. `design::sogi` is its model, for simulation and analysis, not a
 * design it runs, and `design::sogi_fll` designs a tracker built on it. A DC offset of the input passes
 * into the quadrature: use `MSTOGI` where there is one.
 *
 * @code
 * SOGI<float> sogi;
 * // each tick, at the frequency f [Hz] of the loop around it, Ts the period [s]:
 * const auto [v, qv] = sogi.step(in, {.frequency = f}, Ts); // the gain left out: √2
 * @endcode
 *
 * The generator is stable only while α < cot(π·f₀·Ts), or f₀·Ts < 0.196 at α = √2. The tick does not
 * check it.
 *
 * @tparam T Scalar type, float or double.
 *
 * @par Algorithm
 * The tick steps the undamped resonator at @f$\omega_0 = 2\pi f_0@f$ exactly, its input held over the
 * period. With @f$\theta = \omega_0 T_s@f$ and @f$u = \alpha\,(v - v')@f$,
 * @f[
 *   qv' \leftarrow \cos\theta\; qv' + \sin\theta\; v' + (1 - \cos\theta)\,u, \qquad
 *   v' \leftarrow -\sin\theta\; qv' + \cos\theta\; v' + \sin\theta\; u.
 * @f]
 * The pair returned is the one held before the step.
 * The damping enters through @f$u@f$, so this is not the realization of `design::sogi(spec, Ts)`, which
 * discretizes the damped system. The closed loop's characteristic polynomial is
 * @f$z^2 + (\alpha\sin\theta - 2\cos\theta)\,z + (1 - \alpha\sin\theta)@f$, which gives the bound on
 * @f$\alpha@f$.
 *
 * @see "Understanding Digital Signal Processing" (Lyons, 2011), §13.36
 */
template<typename T = float>
class SOGI : public detail::LiveQuadratureGenerator<T, detail::Washout::none> {};

/**
 * @brief Generates a signal's in-phase and quadrature pair about one frequency, the quadrature free of the input's DC offset.
 *
 * It is a `SOGI` with a tracker that takes a DC offset of the input out of the quadrature, a mixed
 * second- and third-order generalized integrator (MSTOGI). Its tick is the same:
 * `step(in, {.frequency, .gain}, Ts)` returns a `QuadraturePair`. Nothing designs it either:
 * `design::mstogi` is its model, for simulation and analysis.
 *
 * @code
 * MSTOGI<float> mstogi;
 * // each tick, at the frequency f [Hz] of the loop around it, Ts the period [s]:
 * const auto [v, qv] = mstogi.step(in, {.frequency = f}, Ts); // the gain left out: √2
 * @endcode
 *
 * The generator is stable only while α < cot(π·f₀·Ts), as `SOGI` is, and its tracker while π·f₀·Ts < 1.
 * The tick does not check them.
 *
 * @tparam T Scalar type, float or double.
 *
 * @par Algorithm
 * The resonator is the exact one of `SOGI`. The offset's estimate @f$o@f$ takes a forward-Euler step,
 * which needs no exponential on the tick and holds while @f$\omega_0 T_s \ll 1@f$:
 * @f[
 *   o \leftarrow (1 - \omega_0 T_s)\,o + \omega_0 T_s\,\alpha\,(v - v').
 * @f]
 * The quadrature returned is the resonator's less @f$o@f$.
 *
 * @see design::mstogi, the model and its transfer functions
 * @see "Discrete-time implementation of second order generalized integrators for grid converters"
 *      (Rodríguez et al., 2008), IECON, https://doi.org/10.1109/IECON.2008.4757983
 */
template<typename T = float>
class MSTOGI : public detail::LiveQuadratureGenerator<T, detail::Washout::held> {};

namespace design {

/**
 * @struct SOGIFLLSpec
 * @brief Sets a SOGI-FLL's starting frequency, its resonator's damping gain, and how fast it locks.
 *
 * Pass it to `design::sogi_fll`. `SOGIFLL::gains()` and `set_gains()` read and retune it at run time.
 *
 * The frequency follows a step in the input's frequency as a first-order lag of time constant α/Γ, so it
 * settles to 1 % in about 4.6·α/Γ: 3.3 s at the defaults, α = √2 and Γ = 2. For a lock in 0.1 s at
 * α = √2, Γ is about 65. A larger Γ locks faster and lets more of the input's noise and harmonics into
 * the frequency.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * // locks in about 0.1 s
 * constexpr auto   kFll = design::sogi_fll({.frequency = 50.0, .gain = 1.0, .fll_gain = 50.0}, kTs);
 * @endcode
 */
template<typename T = double>
struct SOGIFLLSpec {
    T                        frequency{};                     ///< Frequency the loop starts at [Hz], > 0
    damp::type_identity_t<T> gain{damp::numbers::sqrt2_v<T>}; ///< Resonator damping gain α, > 0, typically 1 to 2 (default √2): a lower one filters harder and settles later
    damp::type_identity_t<T> fll_gain{T{2}};                  ///< Normalized frequency-loop gain Γ [1/s], ≥ 0 (default 2): the frequency settles in about 4.6·α/Γ

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SOGIFLLSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct FrequencyLimits
 * @brief Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz.
 *
 * The tracked frequency is clamped into the limits each tick. They bound the frequency itself, not
 * its offset from nominal: `FrequencyLimits{.lower = 45.0, .upper = 65.0}` suits a 50 Hz grid. If
 * you leave out `.lower`, it is 0.5 Hz. If you leave out `.upper`, it is the highest frequency the
 * loop's front end can run at, and a higher `.upper` is held to that too. The runtime's
 * `frequency_limits()` and `set_limits()` read and move the limits.
 *
 * Without this option, `design::pll` keeps the frequency within half the nominal one either side of it,
 * 25 to 75 Hz about 50 Hz, and `design::sogi_fll` within the defaults above.
 *
 * A three-phase signal can stand still and turn either way, a motor's for one. With a `.lower` of 0 or below, a
 * `ThreePhase` PLL follows it there, and the nominal frequency may be 0 too. The other PLLs and the SOGI-FLL refuse such a
 * limit: their quadrature generators need a frequency to run at.
 */
template<typename T = double>
struct FrequencyLimits {
    using option_kind = kind::FrequencyLimits; ///< Design option kind

    detail::NamedEnds<damp::type_identity_t<T>> named{}; ///< Refuses an end without its name; nothing to set. Its T is not deduced from one

    T lower{static_cast<T>(0.5)};            ///< Lower frequency bound [Hz], > 0 but on a `ThreePhase` PLL (default 0.5 Hz)
    T upper{damp::numeric_limits<T>::max()}; ///< Upper frequency bound [Hz] (default, and at most, the highest frequency the loop's front end can run at)

    /** @brief Returns whether the limits are a band: its ends finite, and the lower below the upper. */
    [[nodiscard]] constexpr bool valid() const { return damp::isfinite(lower) && damp::isfinite(upper) && lower < upper; }

    /** @brief Returns the same limits in another scalar: an end left out stays one. */
    template<typename U>
    [[nodiscard]] constexpr FrequencyLimits<U> as() const {
        const auto b = damp::as<U>(Bounds<1, T>{.lower = ColVec<1, T>{lower}, .upper = ColVec<1, T>{upper}});
        return {.lower = b.lower(0), .upper = b.upper(0)};
    }
};

/** @brief Holds the design of a SOGI-FLL: its spec, its period, its frequency limits, and whether and why it failed. SOGIFLL runs it. */
template<typename T = double>
struct [[nodiscard]] SOGIFLLResult {
    SOGIFLLSpec<T>     gains{};  ///< Starting frequency and both loops' gains
    T                  Ts{};     ///< Sample period [s]
    FrequencyLimits<T> limits{}; ///< Band the frequency is clamped into [Hz], as given

    bool         success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr SOGIFLLResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/**
 * @brief The band [Hz] a tracker that starts at @p frequency is clamped into: @p limits, its upper end
 *        held to @p highest, the highest frequency its front end runs at; nullopt for an end that is not
 *        finite, a lower one that is not positive, a band with nothing in it, or a start above it
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<Bounds<1, T>> tracked_band(const design::FrequencyLimits<T>& limits, T frequency, T highest) {
    if (!limits.valid() || !damp::finite_positive(limits.lower) || !damp::finite_positive(frequency) || !damp::finite_positive(highest)) {
        return damp::nullopt;
    }
    const T upper = damp::min(limits.upper, highest);
    if (!(limits.lower < upper) || !(frequency <= upper)) {
        return damp::nullopt;
    }
    return Bounds<1, T>{.lower = ColVec<1, T>{limits.lower}, .upper = ColVec<1, T>{upper}};
}

/**
 * @brief The highest frequency [Hz] a quadrature generator of damping gain @p gain is run at over
 *        @p Ts: 90 % of its stability bound, since the damping is fed back from the sample before and
 *        the resonator is stable for ω·Ts < 2·atan(1/k), and a washout (@p W held), stepped by
 *        forward Euler, for ω·Ts < 2
 */
template<Washout W, typename T>
[[nodiscard]] constexpr T highest_resonator_frequency(T gain, T Ts) {
    const T half_turn = damp::atan(T{1} / gain); // ω·Ts/2 at the bound
    return static_cast<T>(0.9) * (W == Washout::held ? damp::min(half_turn, T{1}) : half_turn) / (damp::numbers::pi_v<T> * Ts);
}

/** @brief A SOGIFLL's gains, its band, and its period: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<typename T, Checked C = Checked::at_run_time>
struct SOGIFLLSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    design::SOGIFLLSpec<T>     gains{};  ///< The starting frequency and both loops' gains
    design::FrequencyLimits<T> limits{}; ///< The band as given [Hz]
    T                          Ts{};     ///< [s] The sample time
    Bounds<1, T>               band{};   ///< [Hz] The band in force, its upper end at most what the resonator runs at
};

/**
 * @brief The gain set of @p spec in the band @p limits at the period @p Ts, or nullopt for a value that
 *        is not finite, a Ts, a frequency, or a gain that is not positive, Γ < 0, or a band tracked_band
 *        refuses
 */
template<Checked C = Checked::at_run_time, typename T>
[[nodiscard]] constexpr damp::optional<SOGIFLLSet<T, C>> sogi_fll_set(const design::SOGIFLLSpec<T>& spec, const design::FrequencyLimits<T>& limits, T Ts) {
    if (!damp::finite_positive(Ts) || !damp::finite_positive(spec.gain) || !damp::finite_non_negative(spec.fll_gain)) {
        return damp::nullopt;
    }
    const auto band = tracked_band(limits, spec.frequency, highest_resonator_frequency<Washout::none>(spec.gain, Ts));
    if (!band) {
        return damp::nullopt;
    }
    return SOGIFLLSet<T, C>{.gains = spec, .limits = limits, .Ts = Ts, .band = *band};
}

} // namespace detail

namespace design {

/** @brief The SOGI-FLL's checks under the designs' own detail: design::sogi_fll refuses a spec as the tracker's set_gains does. */
namespace detail {

using ::damp::detail::sogi_fll_set;

/** @brief The options design::sogi_fll takes: the band it tracks in. */
using sogi_fll_options = option_set<kind::FrequencyLimits>;

} // namespace detail

/**
 * @brief Designs a frequency-locked loop on a quadrature generator, which tracks and filters its
 *        input's dominant tone from a starting guess.
 *
 * Designs a second-order generalized integrator (SOGI) with a frequency loop that tunes the
 * integrator's center frequency to the input's dominant tone. It gives the tone's frequency and the
 * tone filtered, as an in-phase and quadrature pair. It needs only a starting guess, where a PLL
 * needs a nominal frequency. Deploy the result as `Law<kRes, T>` or `SOGIFLL fll{res.as<float>()}`.
 *
 * The frequency settles in about 4.6·α/Γ, with α the spec's `gain` and Γ its `fll_gain`: 3.3 s at the
 * defaults. Raise Γ for a faster lock.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kFll = design::sogi_fll({.frequency = 50.0}, kTs, design::FrequencyLimits{.lower = 45.0, .upper = 65.0});
 * static constinit Law<kFll, float> fll;
 * // each tick: fll.step(v); f = fll.frequency();
 * @endcode
 *
 * @param spec Starting frequency [Hz], the resonator's damping gain α, and the frequency loop's gain Γ [1/s].
 * @param Ts Sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref SOGIFLLResult) holding the spec, Ts, frequency limits, and status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `frequency` or `gain` is not finite and positive, `fll_gain` is negative or
 *   not finite, or `FrequencyLimits` is not a band (an end is not finite, `.lower` is not positive,
 *   or `.lower` is not below `.upper`). Also refused are a band that lies wholly above the highest
 *   frequency the resonator is run at, and a starting `frequency` above the upper limit in force.
 *
 * @par Algorithm
 * The frequency follows
 * @f[
 *   \dot\omega = -\Gamma\,\omega\,\frac{\varepsilon\, qv'}{v'^2 + qv'^2},
 * @f]
 * where @f$\varepsilon = v - v'@f$ is the resonator's error and @f$qv'@f$ its quadrature output. The
 * mean of their product vanishes at lock. The division by the tone's squared amplitude makes the
 * lock dynamics independent of the input's level: near lock the frequency is a first-order lag of
 * time constant @f$\alpha/\Gamma@f$, with @f$\alpha@f$ the resonator's damping gain. The resonator is the
 * exact discrete one at the current @f$\omega@f$, stable for @f$\omega T_s < 2\arctan(1/\alpha)@f$. The
 * upper limit is held to 90 % of that bound.
 *
 * @see "Multiresonant Frequency-Locked Loops" (P. Rodriguez et al., 2011), IEEE TIE 58(1),
 *      https://doi.org/10.1109/TIE.2010.2042420
 */
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr SOGIFLLResult<T> sogi_fll(const SOGIFLLSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::sogi_fll_options::check<Opts...>();
    if (!damp::finite_positive(Ts)) {
        (static_cast<void>(opts), ...);
        return detail::refused<SOGIFLLResult<T>>(DesignStatus::invalid_sample_time);
    }
    const FrequencyLimits<T> limits = damp::as<T>(detail::option<kind::FrequencyLimits>(FrequencyLimits<T>{}, opts...));
    if (!detail::sogi_fll_set(spec, limits, Ts)) {
        return detail::refused<SOGIFLLResult<T>>(DesignStatus::invalid_parameter);
    }
    SOGIFLLResult<T> out{.gains = spec, .Ts = Ts, .limits = limits};
    return detail::set_status(out, DesignStatus::ok);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto sogi_fll(const SOGIFLLSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return sogi_fll(spec, T{0}, opts...);
}

} // namespace design

/**
 * @ingroup filters
 * @brief Runs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone.
 *
 * Call `step(v)` once per sample. It returns the tone's frequency `f̂` [Hz], and `in_phase()`,
 * `quadrature()`, `amplitude()`, and `phase()` give the tone itself. A sample that is not finite is
 * refused (`last_status()`), and the resonator and `f̂` hold. The loop needs a starting frequency, not
 * the tone's own.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kFll = design::sogi_fll({.frequency = 50.0}, kTs, design::FrequencyLimits{.lower = 45.0, .upper = 65.0});
 * static constinit Law<kFll, float> fll;
 * // each tick: f = fll.step(v); a = fll.amplitude();
 * @endcode
 *
 * Use it to lock to the line frequency of a single-phase grid as it drifts, or to follow a structure's
 * vibration mode as temperature or payload moves it, and retune a notch from it. For a frequency you
 * know, a `Goertzel` measures the amplitude and the phase at it.
 *
 * `gains()` and `set_gains(spec)` read and retune the loop. `frequency_limits()` and `set_limits(opts...)` read and
 * move the band `f̂` is clamped into. Call them between ticks, from the context that runs them
 * (docs/guide.md, "Who owns a law").
 *
 * @tparam T     Scalar type, float or double.
 * @tparam Gains Where the gains and the band live: void, the default, for members, or the constants of
 *               a `constexpr` design's Law<kRes, T>.
 *
 * @par Algorithm
 * Each tick steps the exact discrete resonator of `SOGI` at the current frequency, then the frequency by
 * forward Euler, @f$\dot\omega = -\Gamma\,\omega\,\varepsilon\,qv' / (v'^2 + qv'^2)@f$ with
 * @f$\varepsilon = v - v'@f$. `design::sogi_fll` gives the method.
 *
 * @see "Multiresonant Frequency-Locked Loops" (P. Rodriguez et al., 2011), IEEE TIE 58(1),
 *      https://doi.org/10.1109/TIE.2010.2042420
 */
template<typename T = float, typename Gains = void>
class SOGIFLL {
    using Store = detail::gain_store_t<Gains, detail::SOGIFLLSet<T>>; ///< The gains' and the band's storage
    static constexpr bool kHeld = !Store::constant;                   ///< They are members: set_gains and set_limits change them

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store k_{};                           ///< The gains, the band, and the period: members, or no storage on a `constexpr` design's Law<kRes, T>
    T                           frequency_{T{0}};               ///< [Hz] f̂
    ColVec<2, T>                x_{};                           ///< [quadrature qv′; in-phase v′]
    UpdateStatus                last_status_{UpdateStatus::ok}; ///< What the last step did with its sample

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a tracker with no design to run: it is not valid() until it is assigned one. */
    constexpr SOGIFLL() = default;

    /** @brief Constructs the tracker from a design in another scalar, converted with `as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr SOGIFLL(const design::SOGIFLLResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : SOGIFLL(damp::as<T>(result)) {}

    /** @brief Constructs the tracker from its design, at its starting frequency clamped into the band. A failed design does not compile when constant-evaluated. */
    constexpr SOGIFLL(const design::SOGIFLLResult<T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(result.success, result.status)) {
        if constexpr (kHeld) {
            const auto set = detail::sogi_fll_set<Store::Set::checked>(result.gains, result.limits, result.Ts);
            valid_ = detail::design_runs(result.success, result.status, set.has_value()); // not one whose band is empty in this scalar
            if (set) {
                k_.set = *set;
            }
        }
        static_cast<void>(reset(result.gains.frequency)); // a failed result may have none
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Advances the resonator and the frequency one sample, and returns the locked frequency f̂ [Hz].
     *
     * A sample that is not finite, or any on a tracker that is not valid(), is refused (last_status()) and
     * nothing changes.
     *
     * @param in Input sample.
     */
    constexpr T step(T in) {
        if (!valid_ || !damp::isfinite(in)) {
            last_status_ = UpdateStatus::refused; // the resonator and f̂ hold: no NaN enters
            return frequency_;
        }
        last_status_ = UpdateStatus::ok;
        const auto turn = detail::ResonatorTurn<T>::of(frequency_, k_->Ts);

        // The errors, the resonator step, and the FLL read one stored x (detail::correct_estimate).
        detail::correct_estimate(x_, [this, in, turn](ColVec<2, T>& x) {
            const T quadrature = x(0); // qv′
            const T bandpass = x(1);   // in-phase v′
            const T err = in - bandpass;
            turn.advance(x, err * k_->gains.gain); // the exact discrete resonator, as SOGI's

            // Amplitude-normalized FLL: ω̇ = −Γ·ω·(ε·qv′)/(v′²+qv′²). The ratio is
            // scale-free; skip only the exact-zero state (no signal yet, 0/0).
            const T amp_sq = (bandpass * bandpass) + (quadrature * quadrature);
            if (amp_sq > T{0}) {
                const T eps_f = err * quadrature;
                frequency_ -= k_->Ts * k_->gains.fll_gain * frequency_ * eps_f / amp_sq; // ω̇ over 2π
                frequency_ = into_band(frequency_);
            }
        });
        return frequency_;
    }

    /** @brief Clears the resonator and the last status, and restarts at the design's frequency. */
    constexpr void reset() { static_cast<void>(reset(k_->gains.frequency)); } // a design's is finite

    /**
     * @brief Clears the resonator and the last status, and restarts at @p frequency [Hz], clamped into the band.
     *
     * @return True when it restarted. False, with nothing changed, for a frequency that is not finite.
     */
    [[nodiscard]] constexpr bool reset(T frequency) {
        if (!damp::isfinite(frequency)) {
            return false;
        }
        x_ = ColVec<2, T>{};
        last_status_ = UpdateStatus::ok;
        frequency_ = valid_ ? into_band(frequency) : frequency;
        return true;
    }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns the starting frequency and both loops' gains in force. */
    [[nodiscard]] constexpr design::SOGIFLLSpec<T> gains() const { return k_->gains; }

    /** @brief Returns the period the design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

    /**
     * @brief Retunes both loops, the resonator and f̂ kept.
     *
     * The band's upper end moves with the stability bound of the new gain α, and f̂ is clamped into the
     * band. A new starting frequency is the one the next reset() starts from.
     * @return True when it is set. False, with nothing changed, on a tracker that is not valid() or for a
     *         spec design::sogi_fll would refuse.
     */
    [[nodiscard]] constexpr bool set_gains(const design::SOGIFLLSpec<T>& spec)
        requires kHeld
    {
        return take(spec, k_->limits);
    }

    /**
     * @brief Installs another design, in any scalar: the starting frequency and both loops' gains.
     *
     * The resonator, the tracked frequency, and the band stay. It starts a runtime that is not valid(), as
     * one built from the design.
     * @return True when it is installed. False, with nothing changed, for a failed design, one for another
     *         sample_time(), one that does not fit the band in force, or one this scalar cannot hold.
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::SOGIFLLResult<U>& result) {
        return detail::install_redesign(*this, damp::as<T>(result));
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the band f̂ is clamped into [Hz], as given: its upper end is also held to the stability bound. */
    [[nodiscard]] constexpr design::FrequencyLimits<T> frequency_limits() const { return k_->limits; }

    /**
     * @brief Moves the band f̂ is clamped into, at once.
     *
     * It takes `FrequencyLimits`, as the design does.
     *
     * @param opts The new band
     * @return True when it is moved. False, with nothing changed, on a tracker that is not valid(), for a
     *         band that is not one, or for one that leaves the starting frequency above it.
     */
    template<typename... Opts>
        requires(kHeld && sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::option_set<design::kind::FrequencyLimits>>(*this, opts...);
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the locked frequency f̂ [Hz]. */
    [[nodiscard]] constexpr T frequency() const { return frequency_; }

    /** @brief Returns the in-phase output v′: the input band-passed about the locked frequency. */
    [[nodiscard]] constexpr T in_phase() const { return x_(1); }

    /** @brief Returns the quadrature output qv′, 90° behind the in-phase one. */
    [[nodiscard]] constexpr T quadrature() const { return x_(0); }

    /** @brief Returns the tone's amplitude estimate, √(v′² + qv′²), in the input's units. */
    [[nodiscard]] constexpr T amplitude() const { return detail::plain_hypot(x_(0), x_(1)); }

    /** @brief Returns the tone's phase estimate [rad], from −π to π: 0 at the peak of the in-phase output. */
    [[nodiscard]] constexpr T phase() const { return damp::atan2(x_(0), x_(1)); }
    /** @brief Returns false when it was built from a failed design, or default-constructed: every sample is then refused. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns what the last step did with its sample: taken, or refused and everything held. */
    constexpr UpdateStatus last_status() const { return last_status_; }

private:
    // ---- installing a design ------------------------------------------------------------

    // ---- the limits it holds ------------------------------------------------------------

    friend struct detail::Access; // set_limits, on the limits as stored

    /** @brief Returns the band as the loop stores it (detail::Access). */
    [[nodiscard]] constexpr design::FrequencyLimits<T> limits() const { return k_->limits; }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const design::FrequencyLimits<T>& lim)
        requires kHeld
    {
        return take(k_->gains, lim);
    }

    /** @brief @p f [Hz] clamped into the band in force. */
    [[nodiscard]] constexpr T into_band(T f) const { return damp::clamp(f, k_->band.lower(0), k_->band.upper(0)); }

    /** @brief Install @p spec in the band @p lim, f̂ clamped into it: false, nothing changed, where the design would refuse them. */
    [[nodiscard]] constexpr bool take(const design::SOGIFLLSpec<T>& spec, const design::FrequencyLimits<T>& lim) {
        const auto set = detail::sogi_fll_set<Store::Set::checked>(spec, lim, k_->Ts);
        if (!valid_ || !set) {
            return false;
        }
        k_.set = *set;
        frequency_ = into_band(frequency_);
        return true;
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
SOGIFLL(const design::SOGIFLLResult<T>&) -> SOGIFLL<T>;

namespace detail {

/** @brief design::sogi_fll's deploys as SOGIFLL; ::Tunable's set_gains retunes both loops and set_limits moves the band. */
template<typename U>
struct law_family<design::SOGIFLLResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = SOGIFLL<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() { return sogi_fll_set<Checked::where_declared>(damp::as<T>(Res.gains), damp::as<T>(Res.limits), static_cast<T>(Res.Ts)); }
};

} // namespace detail

} // namespace damp
