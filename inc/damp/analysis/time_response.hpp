// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file time_response.hpp
 * @brief Step / impulse / lsim, and the measures of a response: step_info and response_info (host-only)
 *
 * Host tooling: result storage uses @c std::vector. Not part of the embeddable
 * @c control.hpp surface — pull via @c workbench.hpp or this header directly.
 *
 * Ts consistency. Continuous plants are ZOH-discretized onto the uniform
 * grid spacing @c dt = time[1]-time[0]. Discrete plants (@c sys.Ts > 0) are
 * iterated with their own sample time; the time vector must match that period
 * (to √eps relative) or the response is empty. A non-uniform grid also yields an
 * empty response. Do not mix a discrete model with an unrelated host grid.
 */

#include <cstddef>
#include <vector>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"


namespace damp {
namespace analysis {

// ============================================================================
// Time-Domain Responses
// ============================================================================

/**
 * @brief Multi-channel time-domain response sampled on a time grid
 *
 * For a system with NU inputs and NY outputs, `y[k](i, j)` is output i at time
 * step k in response to a canonical input (unit step / unit impulse) applied to
 * input channel j alone. This mirrors MATLAB®'s (Nt × Ny × Nu) response array.
 *
 * @tparam NY Number of outputs
 * @tparam NU Number of inputs
 */
template<size_t NY, size_t NU, typename T = double>
struct TimeResponse {
    std::vector<T>                 t; ///< Time points (s)
    std::vector<Matrix<NY, NU, T>> y; ///< y[k](i,j): output i from a canonical input on channel j
};

/**
 * @brief Result of a single-trajectory simulation: time, output, and state history
 *
 * Used by `lsim` (forced response to a given input) and `initial` (free
 * response). `y[k]` is the NY-vector output and `x[k]` the full state at step k.
 *
 * @tparam NX Number of states
 * @tparam NY Number of outputs
 */
template<size_t NX, size_t NY, typename T = double>
struct [[nodiscard]] LsimResult {
    std::vector<T>             t; ///< Time points (s)
    std::vector<ColVec<NY, T>> y; ///< Output vector at each time point
    std::vector<ColVec<NX, T>> x; ///< State vector at each time point
};

namespace detail {

/**
 * @brief ZOH-discretize a continuous system onto a uniform time grid.
 *
 * Pass-through if already discrete and the grid spacing matches @c sys.Ts.
 * Returns @c nullopt when the grid is empty, @c dt ≤ 0, the grid is not
 * uniform, discrete @c Ts disagrees with the grid, or discretization fails.
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] damp::optional<StateSpace<NX, NU, NY, T, NW, NV>> discretize_on_grid(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const std::vector<T>&                    time
) {
    if (time.empty() || (!sys.is_discrete() && !sys.is_continuous())) {
        return damp::nullopt; // no grid, or no time domain
    }
    T dt = T{1};
    if (time.size() > 1) {
        dt = time[1] - time[0];
    } else if (sys.is_discrete()) {
        dt = sys.Ts;
    }
    if (!damp::finite_positive(dt)) {
        return damp::nullopt;
    }
    // Uniform grid: every spacing matches dt to O(√eps) relative, plus the
    // round-off of forming t[k] itself (O(eps·|t[k]|)).
    const T rel = damp::sqrt(eps<T>());
    for (size_t k = 2; k < time.size(); ++k) {
        const T tol = (rel * dt) + (T{4} * eps<T>() * damp::abs(time[k]));
        if (!damp::isfinite(time[k]) || !(damp::abs((time[k] - time[k - 1]) - dt) <= tol)) {
            return damp::nullopt; // non-uniform grid
        }
    }
    if (sys.is_discrete()) {
        if (!(damp::abs(dt - sys.Ts) <= rel * sys.Ts)) {
            return damp::nullopt; // host grid ≠ plant Ts
        }
        return sys;
    }
    const auto sampled = damp::discretize(sys, dt, DiscretizationMethod::ZOH);
    if (!sampled) {
        return damp::nullopt;
    }
    return *sampled;
}

//! Iterate a discrete system from x0 with constant input u, collecting y[k]=Cx+Du for n steps.
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] std::vector<ColVec<NY, T>> const_input_response(
    const StateSpace<NX, NU, NY, T, NW, NV>& dsys,
    const ColVec<NX, T>&                     x0,
    const ColVec<NU, T>&                     u,
    size_t                                   n
) {
    std::vector<ColVec<NY, T>> y;
    y.reserve(n);
    ColVec<NX, T> x = x0;
    for (size_t k = 0; k < n; ++k) {
        y.push_back(ColVec<NY, T>(dsys.C * x + dsys.D * u));
        x = ColVec<NX, T>(dsys.A * x + dsys.B * u);
    }
    return y;
}

//! Scatter a single-channel response (column j) into a multi-channel TimeResponse.
template<size_t NY, size_t NU, typename T>
void set_column(TimeResponse<NY, NU, T>& r, size_t j, const std::vector<ColVec<NY, T>>& yj) {
    for (size_t k = 0; k < yj.size(); ++k) {
        for (size_t i = 0; i < NY; ++i) {
            r.y[k](i, j) = yj[k][i];
        }
    }
}

} // namespace detail

/**
 * @brief Step response of a (MIMO) state-space system
 *
 * Applies a unit step to each input channel in turn (others held at zero) from
 * zero initial state and records every output, so `y[k](i, j)` is output i at
 * step k due to a step on input j. Continuous systems are ZOH-discretized on the
 * (uniform) time grid; discrete systems are iterated directly. MATLAB®
 * equivalent: `step(sys, t)`.
 *
 * @param sys  State-space system (continuous or discrete)
 * @param time Uniformly spaced time vector (e.g. analysis::linspace(0, tf, n))
 * @return TimeResponse with per-channel output history; empty if grid/Ts invalid
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] TimeResponse<NY, NU, T> step(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const std::vector<T>&                    time
) {
    TimeResponse<NY, NU, T> r;
    const auto              dsys_opt = detail::discretize_on_grid(sys, time);
    if (!dsys_opt) {
        return r;
    }
    const auto& dsys = *dsys_opt;
    r.t = time;
    r.y.assign(time.size(), Matrix<NY, NU, T>{});
    for (size_t j = 0; j < NU; ++j) {
        ColVec<NU, T> uj{};
        uj[j] = T{1};
        detail::set_column(r, j, detail::const_input_response(dsys, ColVec<NX, T>{}, uj, time.size()));
    }
    return r;
}

/**
 * @brief Impulse response of a (MIMO) state-space system
 *
 * Continuous systems: for each input channel j, the free response from initial
 * state x₀ = B(:,j), giving y(t) = C·e^{At}·B(:,j) (the strictly-proper part;
 * the D·δ(t) feedthrough term is not plotted). Discrete systems: the response to
 * the unit pulse u[0] = 1, i.e. y[0] = D(:,j), y[k] = C·A^{k−1}·B(:,j). MATLAB®
 * equivalent: `impulse(sys, t)` (which scales the discrete pulse by 1/Ts).
 *
 * @param sys  State-space system
 * @param time Uniformly spaced time vector
 * @return TimeResponse with per-channel output history; empty if grid/Ts invalid
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] TimeResponse<NY, NU, T> impulse(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const std::vector<T>&                    time
) {
    TimeResponse<NY, NU, T> r;
    const auto              dsys_opt = detail::discretize_on_grid(sys, time);
    if (!dsys_opt) {
        return r;
    }
    const auto& dsys = *dsys_opt;
    r.t = time;
    r.y.assign(time.size(), Matrix<NY, NU, T>{});
    for (size_t j = 0; j < NU; ++j) {
        std::vector<ColVec<NY, T>> yj;
        if (sys.is_discrete()) {
            // Kronecker pulse u[0] = e_j: y[0] = D(:,j), then free response from x[1] = B(:,j).
            ColVec<NU, T> uj{};
            uj[j] = T{1};
            yj.push_back(ColVec<NY, T>(dsys.D * uj));
            if (time.size() > 1) {
                const auto tail = detail::const_input_response(dsys, ColVec<NX, T>(dsys.B * uj), ColVec<NU, T>{}, time.size() - 1);
                yj.insert(yj.end(), tail.begin(), tail.end());
            }
        } else {
            // Dirac δ: x(0⁺) = B(:,j), then free response (D·δ not representable).
            ColVec<NX, T> x0j{};
            for (size_t i = 0; i < NX; ++i) {
                x0j[i] = sys.B(i, j);
            }
            yj = detail::const_input_response(dsys, x0j, ColVec<NU, T>{}, time.size());
        }
        detail::set_column(r, j, yj);
    }
    return r;
}

/**
 * @brief Initial-condition (free) response of a (MIMO) state-space system
 *
 * Computes y(t) = C·e^{At}·x₀ for the unforced system (u=0). MATLAB®
 * equivalent: `initial(sys, x0, t)`.
 *
 * @param sys  State-space system
 * @param x0   Initial state
 * @param time Uniformly spaced time vector
 * @return LsimResult with time, output, and state history; empty if grid/Ts invalid
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
LsimResult<NX, NY, T> initial(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const ColVec<NX, T>&                     x0,
    const std::vector<T>&                    time
) {
    LsimResult<NX, NY, T> r;
    const auto            dsys_opt = detail::discretize_on_grid(sys, time);
    if (!dsys_opt) {
        return r;
    }
    const auto& dsys = *dsys_opt;
    r.t = time;
    r.y.reserve(time.size());
    r.x.reserve(time.size());
    ColVec<NX, T> x = x0;
    for (size_t k = 0; k < time.size(); ++k) {
        r.x.push_back(x);
        r.y.push_back(ColVec<NY, T>(dsys.C * x));
        x = ColVec<NX, T>(dsys.A * x);
    }
    return r;
}

/**
 * @brief Forced time response of a (MIMO) state-space system to an input signal
 *
 * Simulates ẋ = Ax + Bu, y = Cx + Du driven by the supplied input samples,
 * from initial state x₀. Continuous systems are ZOH-discretized on the (uniform)
 * time grid — exact at the sample points for piecewise-constant input — and
 * discrete systems are iterated directly. MATLAB® equivalent: `lsim(sys, u, t, x0)`.
 *
 * @param sys  State-space system (continuous or discrete)
 * @param u    Input samples, one ColVec\<NU\> per time point (length == time.size())
 * @param time Uniformly spaced time vector
 * @param x0   Initial state (defaults to zero)
 * @return LsimResult with time, output, and state history; empty on length/Ts mismatch
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] LsimResult<NX, NY, T> lsim(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const std::vector<ColVec<NU, T>>&        u,
    const std::vector<T>&                    time,
    const ColVec<NX, T>&                     x0 = {}
) {
    LsimResult<NX, NY, T> r;
    // Guard length mismatch: never read past the shorter of u and time.
    if (u.size() != time.size() || time.empty()) {
        return r; // empty result (caller can check r.t.empty())
    }

    const auto dsys_opt = detail::discretize_on_grid(sys, time);
    if (!dsys_opt) {
        return r;
    }
    const auto& dsys = *dsys_opt;

    r.t = time;
    r.y.reserve(time.size());
    r.x.reserve(time.size());

    ColVec<NX, T> x = x0;
    for (size_t k = 0; k < time.size(); ++k) {
        r.x.push_back(x);
        r.y.push_back(ColVec<NY, T>(dsys.C * x + dsys.D * u[k]));
        x = ColVec<NX, T>(dsys.A * x + dsys.B * u[k]);
    }
    return r;
}

/**
 * @brief Single-input convenience overload of lsim taking a scalar input signal
 *
 * MATLAB® allows `lsim(sys, u, t)` with a plain vector u for single-input systems.
 */
template<size_t NX, size_t NY, typename T, size_t NW, size_t NV>
[[nodiscard]] LsimResult<NX, NY, T> lsim(
    const StateSpace<NX, 1, NY, T, NW, NV>& sys,
    const std::vector<T>&                   u,
    const std::vector<T>&                   time,
    const ColVec<NX, T>&                    x0 = {}
) {
    std::vector<ColVec<1, T>> uv;
    uv.reserve(u.size());
    for (const T& ui : u) {
        uv.push_back(ColVec<1, T>{ui});
    }
    return lsim(sys, uv, time, x0);
}

/**
 * @brief Step response of a SISO transfer function (MATLAB® `step(tf, t)`)
 *
 * Empty if companion realization fails or the time grid is invalid.
 */
template<size_t Nnum, size_t Nden, typename T>
[[nodiscard]] TimeResponse<1, 1, T> step(
    const TransferFunction<Nnum, Nden, T>& tf,
    const std::vector<T>&                  time
) {
    const auto ss = tf.to_state_space();
    if (!ss) {
        return {};
    }
    return step(*ss, time);
}

/**
 * @brief Impulse response of a SISO transfer function (MATLAB® `impulse(tf, t)`)
 *
 * Empty if companion realization fails or the time grid is invalid.
 */
template<size_t Nnum, size_t Nden, typename T>
[[nodiscard]] TimeResponse<1, 1, T> impulse(
    const TransferFunction<Nnum, Nden, T>& tf,
    const std::vector<T>&                  time
) {
    const auto ss = tf.to_state_space();
    if (!ss) {
        return {};
    }
    return impulse(*ss, time);
}

// ============================================================================
// Response Characteristics
// ============================================================================

namespace detail {

/** @brief The first sample of @p y that is not finite, or their count. The measures report a response with one as the worst there is, since a comparison skips a NaN. */
template<typename T>
[[nodiscard]] std::size_t first_not_finite(const std::vector<T>& y) {
    std::size_t k = 0;
    while (k < y.size() && damp::isfinite(y[k])) {
        ++k;
    }
    return k;
}

/**
 * @brief The settling time of @p y about @p y_final: the time after the last sample outside the band of half-width @p width,
 *        or the first sample's where none is
 */
template<typename T>
[[nodiscard]] T settling_time(const std::vector<T>& y, const std::vector<T>& t, T y_final, T width) {
    T settled = t.front();
    for (size_t k = 0; k < y.size(); ++k) {
        if (damp::abs(y[k] - y_final) > width) {
            settled = (k + 1 < t.size()) ? t[k + 1] : t[k];
        }
    }
    return settled;
}

/** @brief The extremes of @p y once it first enters the band of half-width @p width about @p y_final, {min, max}: y_final where it never does. */
template<typename T>
[[nodiscard]] damp::pair<T, T> settling_extremes(const std::vector<T>& y, T y_final, T width) {
    T    lowest = y_final;
    T    highest = y_final;
    bool entered = false;
    for (size_t k = 0; k < y.size(); ++k) {
        if (!entered && damp::abs(y[k] - y_final) <= width) {
            entered = true;
            lowest = y[k];
            highest = y[k];
        }
        if (entered) {
            lowest = damp::min(lowest, y[k]);
            highest = damp::max(highest, y[k]);
        }
    }
    return {lowest, highest};
}

} // namespace detail

/** @brief The band a response settles into, about its final value, in the measures that take one: `{.fraction = 0.05}`. */
template<typename T = double>
struct SettlingBand {
    T fraction{static_cast<T>(0.02)}; ///< Its half-width, a fraction of the change (step_info) or of the peak error (response_info) (default 0.02: ±2 %)
};

/**
 * @brief Step-response characteristics of a single output signal
 *
 * Sample-resolution metrics (no sub-sample interpolation) measured against the
 * initial value y(0) and the supplied steady-state value.
 */
template<typename T = double>
struct StepInfo {
    bool risen{false};    ///< true if the response reached 90% of the change (rise_time valid)
    T    rise_time{};     ///< Time to go from 10% to 90% of the total change (0 unless risen)
    T    settling_time{}; ///< Last time the response stays within the settling band of y_final
    T    settling_min{};  ///< Minimum value once the response first enters the settling band
    T    settling_max{};  ///< Maximum value once the response first enters the settling band
    T    overshoot{};     ///< Percent overshoot beyond y_final (0 if none)
    T    undershoot{};    ///< Percent undershoot below the initial value (0 if none)
    T    peak{};          ///< Peak absolute value of the response
    T    peak_time{};     ///< Time of the peak absolute value
};

namespace detail {

/** @brief The StepInfo of a response that diverged at @p at, in a window ending at @p end: no measure of it passes a limit. */
template<typename T>
[[nodiscard]] constexpr StepInfo<T> diverged_step(T end, T at) {
    constexpr T worst = damp::numeric_limits<T>::max();
    return {.settling_time = end, .settling_min = -worst, .settling_max = worst, .overshoot = worst, .undershoot = worst, .peak = worst, .peak_time = at};
}

/** @brief The time a step response takes from 10 % to 90 % of its @p change from @p y0, or nullopt where it never reaches 90 %. */
template<typename T>
[[nodiscard]] damp::optional<T> rise_time(const std::vector<T>& y, const std::vector<T>& t, T y0, T change) {
    const bool rising = change >= T(0);
    const T    lo = y0 + T(0.1) * change;
    const T    hi = y0 + T(0.9) * change;
    T          t_lo = t.front();
    bool       got_lo = false;
    for (size_t k = 0; k < y.size(); ++k) {
        if (!got_lo && (rising ? (y[k] >= lo) : (y[k] <= lo))) {
            t_lo = t[k];
            got_lo = true;
        }
        if (rising ? (y[k] >= hi) : (y[k] <= hi)) {
            return t[k] - t_lo;
        }
    }
    return damp::nullopt;
}

/** @brief step_info with the change measured from @p y0: y(0) for analysis::step_info, yinit for matlab::stepinfo. */
template<typename T>
[[nodiscard]] StepInfo<T> step_info_from(const std::vector<T>& y, const std::vector<T>& t, T y0, T y_final, const SettlingBand<T>& band) {
    StepInfo<T> info;
    if (y.empty() || (t.size() != y.size())) {
        return info;
    }
    if (const std::size_t bad = detail::first_not_finite(y); bad < y.size()) {
        return detail::diverged_step(t.back(), t[bad]);
    }
    const T    change = y_final - y0;
    const T    abs_change = damp::abs(change);
    const bool rising = change >= T(0);

    const damp::optional<T> rise = detail::rise_time(y, t, y0, change);
    info.risen = rise.has_value();
    info.rise_time = rise ? *rise : T(0);

    const T    width = band.fraction * abs_change;
    const auto extremes = detail::settling_extremes(y, y_final, width);
    info.settling_time = detail::settling_time(y, t, y_final, width);
    info.settling_min = extremes.first;
    info.settling_max = extremes.second;

    // Peak (absolute), overshoot, undershoot.
    info.peak = damp::abs(y.front());
    info.peak_time = t.front();
    T ymax = y.front();
    T ymin = y.front();
    for (size_t k = 0; k < y.size(); ++k) {
        if (damp::abs(y[k]) > info.peak) {
            info.peak = damp::abs(y[k]);
            info.peak_time = t[k];
        }
        ymax = damp::max(ymax, y[k]);
        ymin = damp::min(ymin, y[k]);
    }
    if (abs_change > T(0)) {
        const T over = rising ? (ymax - y_final) : (y_final - ymin);
        const T under = rising ? (y0 - ymin) : (ymax - y0);
        info.overshoot = damp::max(T(0), over / abs_change * T(100));
        info.undershoot = damp::max(T(0), under / abs_change * T(100));
    }
    return info;
}

} // namespace detail

/**
 * @brief Compute step-response characteristics from an output/time signal
 *
 * A response with a sample that is not finite has diverged: not risen, its overshoot, undershoot and
 * peak the scalar's largest value, its settling time the last sample's.
 *
 * @param y       Output samples
 * @param t       Matching time samples (same length as y; else empty result)
 * @param y_final Steady-state value the response settles to
 * @param band    Settling band, its fraction of |y_final − y(0)| (default ±2 %)
 *
 * @note Compare with MATLAB®'s stepinfo(y, t, yfinal, y(1)): matlab::stepinfo has MATLAB®'s own definitions.
 */
template<typename T = double>
[[nodiscard]] StepInfo<T> step_info(
    const std::vector<T>&                         y,
    const std::vector<T>&                         t,
    damp::type_identity_t<T>                      y_final,
    const damp::type_identity_t<SettlingBand<T>>& band = {}
) {
    return detail::step_info_from(y, t, y.empty() ? T{0} : y.front(), y_final, band);
}

/**
 * @brief Step-response characteristics of a SISO system
 *
 * Runs `step(sys, time)` and summarizes the single output. The steady-state
 * value is taken as the last sample. For MIMO systems, extract the desired
 * `y[k](i, j)` channel and call the signal overload.
 *
 * @note Compare with MATLAB®'s stepinfo(sys): matlab::stepinfo.
 */
template<size_t NX, size_t NW, size_t NV, typename T>
[[nodiscard]] StepInfo<T> step_info(
    const StateSpace<NX, 1, 1, T, NW, NV>& sys,
    const std::vector<T>&                  time
) {
    const auto     resp = step(sys, time);
    std::vector<T> y;
    y.reserve(resp.y.size());
    for (const auto& yk : resp.y) {
        y.push_back(yk(0, 0));
    }
    return step_info(y, resp.t, y.empty() ? T(0) : y.back());
}

/**
 * @brief Transient characteristics of an arbitrary response signal
 *
 * Like StepInfo but makes no step assumption: reports settling relative to a
 * given final value plus the signal's extremes.
 */
template<typename T = double>
struct ResponseInfo {
    T settling_time{}; ///< Last time the response leaves the settling band of y_final
    T settling_min{};  ///< Minimum after first entering the band
    T settling_max{};  ///< Maximum after first entering the band
    T min{};           ///< Global minimum of the signal
    T max{};           ///< Global maximum of the signal
    T min_time{};      ///< Time of the global minimum
    T max_time{};      ///< Time of the global maximum
};

namespace detail {

/** @brief The ResponseInfo of a signal that diverged at @p at, in a window ending at @p end. */
template<typename T>
[[nodiscard]] constexpr ResponseInfo<T> diverged_response(T end, T at) {
    constexpr T worst = damp::numeric_limits<T>::max();
    return {.settling_time = end, .settling_min = -worst, .settling_max = worst, .min = -worst, .max = worst, .min_time = at, .max_time = at};
}

} // namespace detail

/**
 * @brief Compute transient characteristics from an output/time signal
 *
 * A signal with a sample that is not finite has diverged: its extremes are the scalar's, its settling
 * time the last sample's.
 *
 * @param y       Output samples
 * @param t       Matching time samples (same length as y; else empty result)
 * @param y_final The value it settles to
 * @param band    Settling band, its fraction of the peak error max|y − y_final| (default 2 %)
 *
 * @note Compare with MATLAB®'s lsiminfo(y, t, yfinal): matlab::lsiminfo.
 */
template<typename T = double>
[[nodiscard]] ResponseInfo<T> response_info(
    const std::vector<T>&                         y,
    const std::vector<T>&                         t,
    damp::type_identity_t<T>                      y_final,
    const damp::type_identity_t<SettlingBand<T>>& band = {}
) {
    ResponseInfo<T> info;
    if (y.empty() || (t.size() != y.size())) {
        return info;
    }
    if (const std::size_t bad = detail::first_not_finite(y); bad < y.size()) {
        return detail::diverged_response(t.back(), t[bad]);
    }
    // Band relative to the peak error max|y − y_final| (MATLAB® lsiminfo), so a
    // regulation response decaying to y_final = 0 still has a finite band.
    T peak_err = T{0};
    for (const T yk : y) {
        peak_err = damp::max(peak_err, damp::abs(yk - y_final));
    }
    const T width = band.fraction * peak_err;

    info.min = y.front();
    info.max = y.front();
    info.min_time = t.front();
    info.max_time = t.front();
    for (size_t k = 0; k < y.size(); ++k) {
        if (y[k] < info.min) {
            info.min = y[k];
            info.min_time = t[k];
        }
        if (y[k] > info.max) {
            info.max = y[k];
            info.max_time = t[k];
        }
    }
    const auto extremes = detail::settling_extremes(y, y_final, width);
    info.settling_time = detail::settling_time(y, t, y_final, width);
    info.settling_min = extremes.first;
    info.settling_max = extremes.second;
    return info;
}

} // namespace analysis
} // namespace damp
