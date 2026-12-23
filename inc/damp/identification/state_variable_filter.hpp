// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/identification/state_variable_filter.hpp
 * @brief Filters a signal and gives its first and second derivatives without differentiating: design::state_variable_filter and its runtime
 *
 * Physical parameters usually sit in an equation with derivatives in it, e.g. a belt
 * @f$ F = k\,\delta + c\,\dot\delta @f$ or a mass @f$ F = m\,\ddot x + b\,\dot x @f$. It is
 * linear in the parameters, so recursive least squares (RLS) can fit it online,
 * but the derivatives of quantized encoder signals are mostly noise.
 *
 * The state-variable filter passes every signal of the regression through the same
 * stable filter
 * @f[
 *   F(s) = \frac{\omega^3}{(s + \omega)^3},
 * @f]
 * whose three internal states are the filtered signal and its first and second
 * derivatives. No numerical differentiation happens anywhere, and because the second
 * derivative is a state (relative degree 3), none of the outputs feeds the raw sample
 * through. Filtering both sides of @f$ y = \phi^\top \theta @f$ with the same linear
 * filter leaves θ unchanged, so the regression runs on the filtered quantities as is:
 *
 * @code
 * // F = k δ + c δ̇: filter δ and F, regress F_f on [δ_f, δ̇_f].
 * constexpr auto svf = design::state_variable_filter({.cutoff = 20.0}, kTs);
 * StateVariableFilter<2, float> f{svf};
 * f.step({delta_um, force});                       // δ in µm: see the note on scaling
 * rls.update(ColVec{f[0].x, f[0].dx}, f[1].x);
 * @endcode
 *
 * Choose the cutoff above the dynamics being identified and below where the sensor noise lives.
 *
 * A plant's command is held over the period, and a measured signal is not. A regression with both
 * passes them apart, `f.step({y}, {u})`, and the filter samples each as it is: the command by
 * zero-order hold, the reading by first-order hold (a line between its samples).
 *
 * @note Scale the regression, and size p₀ to it. RLS starts from a prior θ₀ with covariance
 *       p₀·I. Too small and the data never outweigh it (they need Σφ² ≫ 1/p₀: a 10⁻⁵ m belt
 *       stretch in metres is pulled to a quarter of its true stiffness at p₀ = 10⁶). Too large
 *       and φᵀPφ dwarfs λ, so the covariance update cancels away in float (a 10⁵ µm/s²
 *       acceleration with p₀ = 10⁶ loses the damping term). Pick units that put the regressors
 *       near 1–10⁵, and p₀ a few orders above the expected θ².
 *
 * `constexpr`, allocation-free, embeddable.
 *
 * @see "Parameter estimation for continuous-time models — a survey" (Young, 1981),
 *      Automatica 17(1), §3 (the state-variable filter method)
 * @see "System Identification: Theory for the User" (Ljung, 1999), §11.2 (RLS)
 * @see rls.hpp (RLS, design::rls), parameter_estimation.hpp (ParameterDriftMonitor, AdaptationGate)
 */


#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

namespace design {

/**
 * @struct StateVariableFilterSpec
 * @brief Sets a state-variable filter by its cutoff, the frequency of its triple pole.
 *
 * Pass it to `design::state_variable_filter`, as in
 * `design::state_variable_filter({.cutoff = 20.0}, kTs)`.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct StateVariableFilterSpec {
    T cutoff{}; ///< Frequency of the triple pole [Hz], finite and > 0. The signal is 9 dB down there, and 3 dB down at about half of it

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr StateVariableFilterSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief StateVariableFilterSpec{.cutoff = f}: the scalar is f's, double for an integer. */
template<typename T = double>
    requires damp::is_arithmetic_v<T>
StateVariableFilterSpec(T) -> StateVariableFilterSpec<detail::literal_scalar_t<T>>;

/**
 * @brief Holds the design of a state-variable filter: the filter's discrete model at Ts, which
 *        every signal shares, and whether and why the design failed.
 * @tparam T Scalar type.
 */
template<typename T = double>
struct [[nodiscard]] StateVariableFilterResult {
    StateVariableFilterSpec<T> gains{};                                 ///< Its cutoff, the frequency of its triple pole
    Matrix<3, 3, T>            Ad{};                                    ///< State matrix over one sample, for the states: the filtered signal, its first, and its second derivative
    ColVec<3, T>               Bd{};                                    ///< Input vector over one sample, for a signal held over it at the value it starts from
    ColVec<3, T>               B_ramp{};                                ///< What a signal that moves in a line over the sample adds, per unit it moves
    T                          Ts{};                                    ///< Sample period [s]
    bool                       success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus               status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr StateVariableFilterResult<U> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief The filter as a discrete state-space block from a measured signal to [x_f; ẋ_f; ẍ_f], the runtime's `step(measured)`. */
    [[nodiscard]] constexpr StateSpace<3, 1, 3, T> to_state_space() const {
        // The tick, x⁺ = Ad·x + Bd·u + B_ramp·(u⁺ − u), on the state z = x − B_ramp·u, which needs no past sample.
        return StateSpace<3, 1, 3, T>{.A = Ad, .B = Matrix<3, 1, T>((Ad * B_ramp) + Bd - B_ramp), .C = Matrix<3, 3, T>::identity(), .D = Matrix<3, 1, T>(B_ramp), .Ts = Ts};
    }
};

/**
 * @brief Designs a third-order state-variable filter with its triple pole at a given frequency, deployed
 *        at Ts.
 *
 * Designs a state-variable filter, which gives a signal's filtered value and its first and second
 * derivatives without differentiating it. The derivatives are states of the filter, so quantization and
 * noise on the signal are not differenced. Use it ahead of a regression whose equation holds derivatives,
 * such as a belt, @f$F = k\,\delta + c\,\dot\delta@f$, or a mass, @f$F = m\,\ddot x + b\,\dot x@f$, with
 * `design::rls` fitting the parameters online. The result runs on StateVariableFilter, which filters any
 * number of signals with one design: `StateVariableFilter<NS, float> f{res}`.
 *
 * Pass every signal of the equation through the same filter, both sides of it. A linear filter on both
 * sides of @f$y = \phi^\top\theta@f$ leaves θ unchanged, so the regression runs on the filtered signals as
 * they are. Put the cutoff above the dynamics you identify and below the frequencies where the sensor's
 * noise is, and below about a tenth of the sample rate where the regression uses the second derivative.
 *
 * When one of the signals is the command a digital loop sends to the plant, pass it apart from the
 * measured ones, `f.step({y}, {u})`: it is held over the period, where they move between their samples.
 * For the gain and time constant of a first-order plant, `design::first_order_plant_estimator` needs no
 * filter, because its regression is on the plant's exact sampled model.
 *
 * @code
 * // F = k·δ + c·δ̇: filter δ and F, then fit the filtered force on [δ, δ̇]
 * constexpr double kTs = 1e-3;
 * constexpr auto kSvf = design::state_variable_filter({.cutoff = 20.0}, kTs);
 * static constinit StateVariableFilter<2, float> f{kSvf}; // a failed design does not compile
 * // each tick:
 * f.step({delta_um, force});
 * rls.update(ColVec{f[0].x, f[0].dx}, f[1].x);
 * @endcode
 *
 * @param spec The frequency of the filter's triple pole [Hz].
 * @param Ts   The sample period [s], finite and positive.
 * @return The design, a @ref StateVariableFilterResult, with the filter's discrete model.
 *
 * @par Errors
 * - `invalid_sample_time`: Ts is not finite and positive. This is checked first.
 * - `invalid_parameter`: `cutoff` is not finite and positive.
 * - `non_finite_model`: the cube of the pole's frequency times `Ts`, in radians, is past the scalar's range.
 * - `not_converged`: the discrete model overflows the scalar.
 *
 * @par Algorithm
 * Each signal passes through
 * @f[
 *   F(s) = \frac{\omega^3}{(s + \omega)^3}, \qquad \omega = 2\pi f_{\text{cutoff}},
 * @f]
 * in companion form, whose three states are the filtered signal and its first and second derivatives:
 * @f[
 *   \dddot x_f = \omega^3 (u - x_f) - 3\omega^2\,\dot x_f - 3\omega\,\ddot x_f .
 * @f]
 * The relative degree is 3, so no output of @f$F(s)@f$ feeds the raw signal through. The design samples this
 * model at Ts exactly for two inputs: one held over the period (zero-order hold, `Ad` and `Bd`), for a command,
 * and one that moves in a line from each sample to the next (first-order, or triangle, hold, which adds
 * `B_ramp`), for a measured signal:
 * @f[
 *   x_k = A_d\,x_{k-1} + B_d\,u_{k-1} + B_{ramp}\,(u_k - u_{k-1}).
 * @f]
 * It is sampled with time counted in periods, so a design computed in float is right to a few ulps in every
 * coefficient, the smallest, about @f$(\omega T_s)^3/6@f$, included.
 *
 * Both give the states at the instant of the sample, so the two kinds of signal are in step. A measured signal
 * taken as held would lag the command by half a period, which biases the regression.
 *
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §6.3.2 (the triangle hold)
 * @see "Parameter estimation for continuous-time models — a survey" (Young, 1981), Automatica 17(1), §3
 *      (the state-variable filter method)
 */
template<typename T = double>
constexpr StateVariableFilterResult<T> state_variable_filter(const StateVariableFilterSpec<T>& spec, T Ts) {
    using Result = StateVariableFilterResult<T>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    const T omega = T{2} * damp::numbers::pi_v<T> * spec.cutoff;
    if (!damp::finite_positive(omega)) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    // x⃛_f = ω³(u − x_f) − 3ω² ẋ_f − 3ω ẍ_f in companion form, with time counted in periods: the states are
    // x_f, Ts·ẋ_f, and Ts²·ẍ_f. In the derivatives' own units the entries are so far apart in size that float
    // loses the smallest, about (ω·Ts)³/6, in the exponential. u is the fourth state: held it gives Bd, and
    // driven so that it rises by 1 over the period, B_ramp.
    const T                angle = omega * Ts;
    const T                cube = angle * angle * angle;
    StateSpace<4, 1, 1, T> cont{};
    cont.A(0, 1) = T{1};
    cont.A(1, 2) = T{1};
    cont.A(2, 0) = -cube;
    cont.A(2, 1) = -T{3} * angle * angle;
    cont.A(2, 2) = -T{3} * angle;
    cont.A(2, 3) = cube;
    cont.B(3, 0) = T{1};
    cont.C(0, 0) = T{1};
    const auto disc = discretize(cont, T{1}, DiscretizationMethod::ZOH);
    if (!disc) {
        return detail::refused<Result>(disc.status == DesignStatus::ok ? DesignStatus::not_converged : disc.status);
    }
    const ColVec<3, T> units{T{1}, Ts, Ts * Ts}; // what the scaled states multiply the filter's by
    Result             r{.gains = spec, .Ts = Ts};
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
            r.Ad(i, j) = disc->A(i, j) * (units[j] / units[i]);
        }
        r.Bd[i] = disc->A(i, 3) / units[i];
        r.B_ramp[i] = disc->B(i, 0) / units[i];
    }
    const auto finite = [](T v) { return damp::isfinite(v); };
    if (!mat::all_of(r.Ad, finite) || !mat::all_of(r.Bd, finite) || !mat::all_of(r.B_ramp, finite)) {
        return detail::refused<Result>(DesignStatus::not_converged);
    }
    return detail::set_status(r, DesignStatus::ok);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double>
constexpr auto state_variable_filter(const StateVariableFilterSpec<T>& spec) {
    detail::refuse_without_ts<T>();
    return state_variable_filter(spec, T{0});
}

} // namespace design

/** @brief Holds one signal after a state-variable filter: its filtered value and first two derivatives. */
template<typename T = float>
struct FilteredSignal {
    T x{};   ///< Filtered signal
    T dx{};  ///< First derivative of the filtered signal [units/s]
    T ddx{}; ///< Second derivative of the filtered signal [units/s²]
};

/**
 * @brief Runs a state-variable filter on several signals at once, for their filtered values and first two
 *        derivatives.
 *
 * Call `step` once per sample with every signal of the regression. Index the filter to read one:
 * `f[0].x` is the first signal filtered, `f[0].dx` and `f[0].ddx` its derivatives.
 *
 * @code
 * // F = k·δ + c·δ̇: filter δ and F, then fit the filtered force on [δ, δ̇]
 * constexpr double kTs = 1e-3;
 * constexpr auto kSvf = design::state_variable_filter({.cutoff = 20.0}, kTs);
 * static constinit StateVariableFilter<2, float> f{kSvf};
 * // each tick:
 * f.step({delta_um, force}); // δ in µm, see Scaling
 * rls.update(ColVec{f[0].x, f[0].dx}, f[1].x);
 * @endcode
 *
 * Say which signals are held commands by where you pass them, the measured signals first and the commands
 * after, as `FirstOrderPlantEstimator::update(y, u)` has it. The signals are numbered in that order:
 *
 * @code
 * // ẏ = −a·y + b·u: a plant's output, and the command the loop sends it
 * f.step({y}, {u});                                      // u: the command sent this tick, held until the next
 * rls.update(ColVec{-f[0].x, f[1].x}, f[0].dx);          // θ = [a, b]
 * @endcode
 *
 * A command passed among the measured signals leads them by half a period, and the parameters come out
 * low. With no command in the regression, as in the belt's, every signal is a measured one.
 *
 * A sample with a signal that is not finite is refused whole, and `last_status()` says so. Every channel
 * then holds where it was, so the signals of a regression stay in step and no NaN enters the state.
 *
 * A failed design does not compile when constant-evaluated, and the error names its status. At run time
 * `valid()` is false and every step is refused.
 *
 * @par Scaling
 * Recursive least squares starts from a prior with covariance p₀·I, so scale the regression and choose p₀
 * for it. With p₀ too small the data never outweigh the prior: they need Σφ² well above 1/p₀, and a belt
 * stretch of 10⁻⁵ m, given in metres, is pulled to a quarter of its true stiffness at p₀ = 10⁶. With p₀
 * too large, φᵀPφ is far above the forgetting factor, and the covariance update cancels in float: an
 * acceleration of 10⁵ µm/s² with p₀ = 10⁶ loses the damping term. Pick units that put the regressors
 * between about 1 and 10⁵, and p₀ a few orders of magnitude above the expected θ².
 *
 * @tparam NS Number of signals: every signal of the regression, on both sides.
 * @tparam T  Scalar type (default: float).
 *
 * @see "System Identification: Theory for the User" (Ljung, 1999), §11.2 (recursive least squares)
 */
template<size_t NS, typename T = float>
class StateVariableFilter {
public:
    /** @brief Constructs a filter with no design, which is not `valid()` until it is assigned one. */
    constexpr StateVariableFilter() = default;

    /** @brief Constructs the filter from its design, in any scalar, with every signal at rest at 0. */
    template<typename U>
    constexpr StateVariableFilter(const design::StateVariableFilterResult<U>& result) { // NOLINT(google-explicit-constructor): assign-from-design
        static_cast<void>(detail::design_runs(result.success, result.status, set_gains(result)));
    }

    /** @brief Returns the design in force, which is a failed one on a filter that is not valid(). */
    constexpr design::StateVariableFilterResult<T> gains() const { return k_; }

    /** @brief Returns the period the design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_.Ts; }

    /**
     * @brief Installs another design, in any scalar, with every signal's state kept.
     *
     * On a filter that is not valid() it starts the filter, as the constructor does. It also takes a
     * design for another Ts.
     *
     * @param result The design.
     * @return True when it is in force. False, with nothing changed, for a failed design, a coefficient that is
     *         not finite, or a Ts that is not finite and positive.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
    [[nodiscard]] constexpr bool set_gains(const design::StateVariableFilterResult<U>& result) {
        const auto design = damp::as<T>(result);
        const auto finite = [](T v) { return damp::isfinite(v); };
        if (!design.success || !damp::finite_positive(design.Ts) || !mat::all_of(design.Ad, finite) || !mat::all_of(design.Bd, finite)
            || !mat::all_of(design.B_ramp, finite)) {
            return false;
        }
        k_ = design;
        return true;
    }

    /**
     * @brief Advances every signal's filter by one sample, each a measured signal.
     *
     * Between two samples a measured signal is taken to move in a line. A sample with an entry that is not
     * finite, or any sample on a filter that is not valid(), is refused: every signal holds where it was.
     *
     * @param u The raw signals, one entry each.
     * @return Every signal after the filter at this sample's instant, as `signals()` gives them.
     */
    constexpr const damp::array<FilteredSignal<T>, NS>& step(const ColVec<NS, T>& u) { return advance<NS>(u); }

    /**
     * @brief Advances every signal's filter by one sample, the last ones commands that are held over the period.
     *
     * Call it as `f.step({y}, {u})`: `f[0]` is then y and `f[1]` is u. A sample with an entry that is not
     * finite is refused whole, as `step(u)` refuses it.
     *
     * @param measured The measured signals, one entry each.
     * @param held     The commands sent this tick, each in effect from now until the next tick.
     * @return Every signal after the filter at this sample's instant, the measured ones first.
     */
    template<size_t NH>
        requires(NH > 0 && NH < NS)
    constexpr const damp::array<FilteredSignal<T>, NS>& step(const ColVec<NS - NH, T>& measured, const ColVec<NH, T>& held) {
        ColVec<NS, T> u{};
        for (size_t i = 0; i < NS - NH; ++i) {
            u[i] = measured[i];
        }
        for (size_t i = 0; i < NH; ++i) {
            u[NS - NH + i] = held[i];
        }
        return advance<NS - NH>(u);
    }

    /** @brief Advances every signal's filter by one sample, the held commands given in braces: `f.step({y}, {u})`. */
    template<size_t NH>
        requires(NH > 0 && NH < NS)
    constexpr const damp::array<FilteredSignal<T>, NS>& step(const ColVec<NS - NH, T>& measured, const T (&held)[NH]) {
        return step(measured, ColVec<NH, T>(held));
    }

    /** @brief Returns signal `i` after the filter. The index is not checked. */
    [[nodiscard]] constexpr const FilteredSignal<T>& operator[](size_t i) const { return s_[i]; }

    /** @brief Returns every signal after the filter, as `step` does. */
    [[nodiscard]] constexpr const damp::array<FilteredSignal<T>, NS>& signals() const { return s_; }

    /** @brief Returns true when the filter was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return k_.success; }

    /** @brief Returns whether the last step took its sample (`ok`) or refused it (`refused`). */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Restarts every signal at rest at 0, and forgets the last status. */
    constexpr void reset() { static_cast<void>(reset(ColVec<NS, T>{})); } // zeros are finite

    /**
     * @brief Restarts every signal at rest at `u0`, with its derivatives 0, and forgets the last status.
     *
     * Pass the first sample, to avoid a start-up transient in the regression.
     *
     * @param u0 The signals' values, the measured ones first (0 by default).
     * @return True when the filter restarted. False, with nothing changed, for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NS, T>& u0) {
        if (!detail::all_finite(u0)) {
            return false;
        }
        for (size_t i = 0; i < NS; ++i) {
            s_[i] = FilteredSignal<T>{.x = u0[i]};
        }
        prev_ = u0;
        last_status_ = UpdateStatus::ok;
        return true;
    }

private:
    /** @brief The step: the first NM signals move in a line from the last sample to this one, the rest hold the last one. */
    template<size_t NM>
    constexpr const damp::array<FilteredSignal<T>, NS>& advance(const ColVec<NS, T>& u) {
        if (!k_.success || !mat::all_of(u, [](T v) { return damp::isfinite(v); })) {
            last_status_ = UpdateStatus::refused; // every channel holds: they stay in step, and no NaN enters
            return s_;
        }
        last_status_ = UpdateStatus::ok;
        for (size_t i = 0; i < NS; ++i) {
            const T s0 = s_[i].x;
            const T s1 = s_[i].dx;
            const T s2 = s_[i].ddx;
            s_[i].x = (k_.Ad(0, 0) * s0) + (k_.Ad(0, 1) * s1) + (k_.Ad(0, 2) * s2) + (k_.Bd[0] * prev_[i]);
            s_[i].dx = (k_.Ad(1, 0) * s0) + (k_.Ad(1, 1) * s1) + (k_.Ad(1, 2) * s2) + (k_.Bd[1] * prev_[i]);
            s_[i].ddx = (k_.Ad(2, 0) * s0) + (k_.Ad(2, 1) * s1) + (k_.Ad(2, 2) * s2) + (k_.Bd[2] * prev_[i]);
        }
        for (size_t i = 0; i < NM; ++i) {
            const T rise = u[i] - prev_[i];
            s_[i].x += k_.B_ramp[0] * rise;
            s_[i].dx += k_.B_ramp[1] * rise;
            s_[i].ddx += k_.B_ramp[2] * rise;
        }
        prev_ = u;
        return s_;
    }

    design::StateVariableFilterResult<T> k_{};                           ///< The design in force: a failed one, which every step refuses, until it takes one
    UpdateStatus                         last_status_{UpdateStatus::ok}; ///< What the last step did with its sample
    damp::array<FilteredSignal<T>, NS>   s_{};                           ///< Every signal after the filter
    ColVec<NS, T>                        prev_{};                        ///< The last sample taken: where a line starts, and what a command holds
};

} // namespace damp
