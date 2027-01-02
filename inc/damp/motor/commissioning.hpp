// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file commissioning.hpp
 * @brief Measures a synchronous motor on the drive that will run it: its resistance and inductances at standstill, its encoder's direction,
 *        pole pairs, and offset, and its magnets' flux from a spin.
 *
 * Run them in this order, as each needs what the ones before it found:
 *
 * | Test | What the motor does | What it finds |
 * | --- | --- | --- |
 * | `WindingTest` | It is held still by a current | R, L_d, and L_q |
 * | `EncoderTest` | It turns slowly, forward, back, and forward | The encoder's direction, the pole pairs, and the offset |
 * | `FluxTest` | It spins at two speeds each way, under a speed loop | The magnets' flux λ |
 *
 * Together they fill a `PMSMModel`, which `design::foc` and the rest of the pack take. The inertia and the friction behind it come from
 * a `FirstOrderPlantEstimator` on the speed loop, and the cogging from a `CoggingCalibration`.
 *
 * Each is a `step` on the tick of the current loop, which takes the readings and returns what to apply, until `done()`. Everything that
 * stops a test early, such as a phase that is not connected, comes back as a `TestStatus`, and the test commands nothing from then on.
 *
 * @code
 * constexpr float kTs = 1e-4f;
 * static constinit motor::WindingTest<float> winding{{.current = 4.0f, .ripple = 1.0f, .voltage = 6.0f}, kTs};
 *
 * // each tick, until winding.done(): i_ab = clarke_transform(i_abc)
 * AlphaBeta<float> winding_tick(const AlphaBeta<float>& i_ab, float v_dc) { return winding.step(i_ab, kInverter.vmax(v_dc)); }
 * @endcode
 *
 * @see "System Identification: Theory for the User" (Ljung, 1999), §7.3, for the least squares behind the fits
 * @see "Note on a method for calculating corrected sums of squares and products" (Welford, 1962), for their running sums
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp" // IWYU pragma: export
#include "damp/math/turns.hpp"      // IWYU pragma: export
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/motor/detail/weakening.hpp"
#include "damp/motor/foc.hpp"
#include "damp/motor/pmsm.hpp" // IWYU pragma: export

namespace damp::motor {

/** @brief Says where a test of a motor stands, or why it stopped. */
enum class [[nodiscard]] TestStatus : uint8_t {
    running,      ///< Not finished
    ok,           ///< Finished, and the result holds what it found
    refused,      ///< A setting of the test is outside its range
    no_response,  ///< The motor did not answer: a phase is open, the encoder does not count, the speed was not reached, or a reading is not finite
    overcurrent,  ///< A current left its range
    inconsistent, ///< The readings contradict the model, such as a number of pole pairs that is no integer
    poor_fit,     ///< The model explains too little of what was read
};

namespace detail {

/** @brief The running means and products of (x₁, x₂, y), of a fit y ≈ θ₁x₁ + θ₂x₂ + c. They are taken about the means, so that float does not lose them. */
template<typename T>
struct FitSums {
    uint32_t n{}; ///< Samples
    T        mean_1{}, mean_2{}, mean_y{};
    T        s_11{}, s_12{}, s_22{}, s_1y{}, s_2y{}, s_yy{}; ///< Σ of the products of the distances from the means

    /** @brief Adds a sample; none past 2²⁴, where a float counts no further. */
    constexpr void add(T x_1, T x_2, T y) {
        if (n >= (1U << 24U)) {
            return;
        }
        ++n;
        const T share = T{1} / static_cast<T>(n);
        const T d_1 = x_1 - mean_1;
        const T d_2 = x_2 - mean_2;
        const T d_y = y - mean_y;
        mean_1 += d_1 * share;
        mean_2 += d_2 * share;
        mean_y += d_y * share;
        s_11 += d_1 * (x_1 - mean_1);
        s_12 += d_1 * (x_2 - mean_2);
        s_22 += d_2 * (x_2 - mean_2);
        s_1y += d_1 * (y - mean_y);
        s_2y += d_2 * (y - mean_y);
        s_yy += d_y * (y - mean_y);
    }

    /** @brief The share of y's variance that a fit explains, which leaves @p unexplained of Σ(y − ȳ)². */
    [[nodiscard]] constexpr T explained(T unexplained) const { return (s_yy > T{0}) ? T{1} - (unexplained / s_yy) : T{0}; }
};

} // namespace detail

// ---------------------------------------------------------------------------
// R, L_d, and L_q at standstill
// ---------------------------------------------------------------------------

/**
 * @struct WindingTestSpec
 * @brief Sets the current and the voltage that a WindingTest puts on the windings, and how long it records.
 */
template<typename T = float>
struct WindingTestSpec {
    T current{};                     ///< Current that holds the rotor [A], > 0: half of the rated current or so
    T ripple{};                      ///< Band that the current moves in, from edge to edge [A], > 0 and below `.current`: a quarter of it is a good start
    T voltage{};                     ///< Voltage on each axis [V]: above R·(`.current` + `.ripple`), and low enough that a tick moves the current by less than half the band
    T settle{static_cast<T>(0.5)};   ///< Time for the rotor to turn onto the axis and stop [s]
    T duration{static_cast<T>(0.5)}; ///< Time recorded [s]
    T min_fit{static_cast<T>(0.9)};  ///< Least share of the current's moves that the model has to explain, 0 to 1

    /** @brief Returns whether every setting is in its range. */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_positive(current) && damp::finite_positive(ripple) && ripple < current && damp::finite_positive(voltage) && damp::finite_positive(settle)
            && damp::finite_positive(duration) && damp::finite_non_negative(min_fit) && min_fit <= T{1};
    }
};

/** @brief Gives the resistance and the inductances that a WindingTest found. */
template<typename T = float>
struct [[nodiscard]] WindingTestResult {
    T          R{};                         ///< Resistance of one phase [Ω]
    T          Ld{};                        ///< d-axis inductance [H]
    T          Lq{};                        ///< q-axis inductance [H]
    T          fit{};                       ///< Share of the current's moves that the model explains, the lower of the two axes'
    TestStatus status{TestStatus::running}; ///< ok, or why there is nothing
    bool       success{false};              ///< status == TestStatus::ok

    /** @brief Returns whether the test finished. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }
};

/**
 * @brief Measures a motor's resistance and its two inductances at standstill, with the shaft free.
 *
 * A current along phase a turns the magnets onto that axis and holds them there. Each axis's current is then kept inside a narrow band by a
 * voltage that switches between plus and minus, which needs no knowledge of the winding. That is quick against the shaft, so the
 * rotor does not move, and the mean torque is 0.
 *
 * @code
 * static constinit motor::WindingTest<float> test{{.current = 4.0f, .ripple = 1.0f, .voltage = 6.0f}, 1e-4f};
 * // each tick, until test.done(): v_ab = test.step(clarke_transform(i_abc), kInverter.vmax(v_dc));
 * // then
 * const auto winding = test.result();
 * if (winding) { } // winding.R, .Ld, .Lq
 * @endcode
 *
 * The reading at a tick answers the voltage that the tick before returned, held in between. So apply it at once: a PWM that loads its duty a
 * period late makes the two disagree, and the fit poor.
 *
 * The inductances are those around the current it holds: an iron that saturates has others at another current. Keep the
 * ripple well below 0.6 of the current, so that no phase current changes sign, and the inverter's dead time stays a constant that the fit
 * takes out.
 *
 * @par Algorithm
 * At standstill each axis is a resistance and an inductance, so over a tick
 * @f[
 *   i_{k+1} - i_k = -\alpha\, i_k + \beta\, v_k + c, \qquad \alpha = 1 - e^{-R T_s/L}, \quad \beta = \alpha/R ,
 * @f]
 * with c for what is constant: a sensor's offset, and the dead time. On d the band swings from the current to half of it and back,
 * which shows the resistance, and least squares gives α and β, so R and L_d. On q the current is 0 on average and shows no resistance, so
 * only β is fitted there, with the R of d.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
class WindingTest {
public:
    /** @brief Constructs a test with its settings, for a tick every @p Ts [s]. One that is out of range leaves it `refused`. */
    constexpr WindingTest(const WindingTestSpec<T>& spec, T Ts) : spec_(spec), Ts_(Ts) {
        status_ = (spec.valid() && damp::finite_positive(Ts)) ? TestStatus::running : TestStatus::refused;
    }

    /**
     * @brief Takes the current of this tick and returns the voltage until the next one, 0 once it is done.
     *
     * @param i     Current read [A], αβ: what the last step's voltage did
     * @param v_max Longest voltage that the inverter makes [V]
     */
    [[nodiscard]] constexpr AlphaBeta<T> step(const AlphaBeta<T>& i, T v_max) {
        if (done()) {
            return {};
        }
        if (!damp::isfinite(i.alpha) || !damp::isfinite(i.beta)) {
            return stop(TestStatus::no_response);
        }
        const T reach = static_cast<T>(1.5) * spec_.ripple;
        const T from_start = static_cast<T>(tick_) * Ts_;
        if (i.alpha - center_ > reach || (recording_ && damp::abs(i.beta) > reach)) {
            return stop(TestStatus::overcurrent);
        }
        if (recording_) {
            d_.add(last_.alpha, v_.alpha, i.alpha - last_.alpha);
            q_.add(last_.beta, v_.beta, i.beta - last_.beta);
        }
        if (from_start >= spec_.settle + spec_.duration) {
            return finish();
        }
        recording_ = from_start >= spec_.settle;
        center_ = held(from_start);
        // √2 less on each axis, so that the two together fit
        const T v = damp::min(spec_.voltage, damp::max(v_max, T{0}) * damp::numbers::inv_sqrt2_v<T>);
        relay(i.alpha, center_, d_up_, d_switches_);
        if (recording_) {
            relay(i.beta, T{0}, q_up_, q_switches_);
        }
        v_ = {.alpha = d_up_ ? v : -v, .beta = recording_ ? (q_up_ ? v : -v) : T{0}};
        last_ = i;
        ++tick_;
        return v_;
    }

    /** @brief Returns true once the test finished or stopped. */
    [[nodiscard]] constexpr bool done() const { return status_ != TestStatus::running; }
    /** @brief Returns what it found. */
    constexpr WindingTestResult<T> result() const { return result_.success ? result_ : WindingTestResult<T>{.status = status_}; }
    /** @brief Starts the test again. */
    constexpr void reset() { *this = WindingTest{spec_, Ts_}; }

private:
    static constexpr uint32_t kFewest = 20; ///< Switchings of an axis, below which its voltage did not move the current

    /** @brief The middle of the d axis's band: up to the current and held, then down to half of it and back. */
    [[nodiscard]] constexpr T held(T t) const {
        if (t < spec_.settle) {
            return spec_.current * damp::min(T{2} * t / spec_.settle, T{1});
        }
        const T share = damp::min((t - spec_.settle) / spec_.duration, T{1});
        return spec_.current * (T{1} - (static_cast<T>(0.5) * (T{1} - damp::abs((T{2} * share) - T{1}))));
    }

    constexpr void relay(T i, T center, bool& up, uint32_t& switches) const {
        const T    half = spec_.ripple / T{2};
        const bool next = (i < center - half) || (up && !(i > center + half));
        switches += (next != up) ? 1U : 0U;
        up = next;
    }

    constexpr AlphaBeta<T> stop(TestStatus why) {
        status_ = why;
        return {};
    }

    constexpr AlphaBeta<T> finish() {
        if (d_switches_ < kFewest || q_switches_ < kFewest) {
            return stop(TestStatus::no_response);
        }
        const auto slopes = mat::solve(Matrix{{d_.s_11, d_.s_12}, {d_.s_12, d_.s_22}}, Matrix{{d_.s_1y}, {d_.s_2y}});
        if (!slopes) {
            return stop(TestStatus::no_response);
        }
        const T alpha = -(*slopes)(0, 0);
        const T beta = (*slopes)(1, 0);
        if (!(alpha > T{0}) || !(alpha < T{1}) || !(beta > T{0})) {
            return stop(TestStatus::inconsistent);
        }
        const T R = alpha / beta;
        const T s_xx = q_.s_22 - (T{2} * R * q_.s_12) + (R * R * q_.s_11); // of v − R·i
        const T s_xy = q_.s_2y - (R * q_.s_1y);
        const T beta_q = s_xy / s_xx;
        if (!(s_xx > T{0}) || !(beta_q > T{0}) || !(R * beta_q < T{1})) {
            return stop(TestStatus::inconsistent);
        }
        result_ = {
            .R = R,
            .Ld = -R * Ts_ / damp::log(T{1} - alpha),
            .Lq = -R * Ts_ / damp::log(T{1} - (R * beta_q)),
            .fit = damp::min(d_.explained(d_.s_yy + (alpha * d_.s_1y) - (beta * d_.s_2y)), q_.explained(q_.s_yy - (beta_q * s_xy))),
        };
        if (!damp::finite_positive(result_.Ld) || !damp::finite_positive(result_.Lq)) {
            return stop(TestStatus::inconsistent);
        }
        if (!(result_.fit >= spec_.min_fit)) {
            return stop(TestStatus::poor_fit);
        }
        result_.success = true;
        result_.status = TestStatus::ok;
        return stop(TestStatus::ok);
    }

    WindingTestSpec<T>   spec_{};
    T                    Ts_{};
    TestStatus           status_{TestStatus::refused};
    WindingTestResult<T> result_{};

    detail::FitSums<T> d_{};          ///< x₁ the current, x₂ the voltage, and y the current's move over a tick, on d
    detail::FitSums<T> q_{};          ///< The same on q
    AlphaBeta<T>       last_{};       ///< [A] The last tick's current
    AlphaBeta<T>       v_{};          ///< [V] The voltage since
    T                  center_{};     ///< [A] The middle of d's band
    uint32_t           tick_{};       ///< Ticks since the start
    uint32_t           d_switches_{}; ///< Of each axis's voltage
    uint32_t           q_switches_{};
    bool               d_up_{true};
    bool               q_up_{true};
    bool               recording_{false};
};

// ---------------------------------------------------------------------------
// The encoder's direction, the pole pairs, and the offset
// ---------------------------------------------------------------------------

/**
 * @struct EncoderTestSpec
 * @brief Sets the current that an EncoderTest turns the rotor with, and how slowly.
 */
template<typename T = float>
struct EncoderTestSpec {
    T        current{};                   ///< Current of the turning field [A], > 0: enough that friction and cogging hold the rotor back by little
    T        frequency{T{1}};             ///< Electrical turns in a second [Hz], > 0: slow enough for the rotor to follow
    T        turns{T{4}};                 ///< Electrical turns measured each way, ≥ 1. One more goes ahead of them, for the rotor to fall in
    T        settle{static_cast<T>(0.5)}; ///< Time for the rotor to turn to the start [s]
    T        bandwidth{T{1000}};          ///< Bandwidth of the test's own current loop [rad/s]
    uint32_t max_pole_pairs{64};          ///< Most pole pairs that it takes for real

    /** @brief Returns whether every setting is in its range. */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_positive(current) && damp::finite_positive(frequency) && damp::isfinite(turns) && turns >= T{1} && damp::finite_positive(settle)
            && damp::finite_positive(bandwidth) && max_pole_pairs > 0;
    }
};

/**
 * @brief Gives the encoder's direction, the pole pairs, and the offset that an EncoderTest found, and the rotor's angle from a reading.
 */
template<typename T = float>
struct [[nodiscard]] EncoderTestResult {
    bool         reversed{false};             ///< The reading falls while the field turns from phase a towards phase b
    uint32_t     pole_pairs{1};               ///< Electrical turns in a turn of the shaft
    TurnPhase<T> offset{};                    ///< The rotor's electrical angle where the encoder reads 0
    TestStatus   status{TestStatus::running}; ///< ok, or why there is nothing
    bool         success{false};              ///< status == TestStatus::ok

    /** @brief Returns whether the test finished. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the rotor's electrical angle at an encoder's @p reading of one turn, for the Park transforms. */
    [[nodiscard]] constexpr TurnPhase<T> electrical(TurnPhase<T> reading) const {
        const uint32_t turned = reading.electrical(pole_pairs).count;
        return TurnPhase<T>::from_count(offset.count + (reversed ? 0U - turned : turned));
    }
};

/**
 * @brief Finds which way a motor's encoder counts, the pole pairs, and the encoder's offset, by turning the rotor slowly with a current.
 *
 * The rotor follows a field that turns forward, back, and forward again. How far the encoder moves in some electrical turns gives the
 * direction and the pole pairs. The offset is the mean over the way back and the second way forward: friction holds the rotor back by the same angle each way, which
 * cancels.
 *
 * @code
 * // winding: a WindingTest's result
 * static motor::EncoderTest<float> test{{.R = winding.R, .Ld = winding.Ld, .Lq = winding.Lq}, {.current = 4.0f}, 1e-4f};
 * // each tick, until test.done(): v_ab = test.step(clarke_transform(i_abc), encoder, kInverter.vmax(v_dc));
 * // then, on each tick of the drive
 * const auto theta = test.result().electrical(encoder); // the angle for the Park transforms
 * @endcode
 *
 * Run it without a load. The rotor has to follow the field: where it slips a pole, the ways disagree, and the test says `inconsistent`.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
class EncoderTest {
public:
    /** @brief Constructs a test of @p motor, whose R, L_d, and L_q are read, for a tick every @p Ts [s]. A setting out of range leaves it `refused`. */
    constexpr EncoderTest(const PMSMModel<T>& motor, const EncoderTestSpec<T>& spec, T Ts)
        : motor_{.R = motor.R, .Ld = motor.Ld, .Lq = motor.Lq}, spec_(spec), Ts_(Ts), foc_(design::foc(motor_, Ts, {.bandwidth = spec.bandwidth})) {
        status_ = (spec.valid() && foc_.valid()) ? TestStatus::running : TestStatus::refused;
    }

    /**
     * @brief Takes the current and the encoder's reading of this tick, and returns the voltage until the next one, 0 once it is done.
     *
     * @param i       Current read [A], αβ
     * @param reading The encoder's reading of one turn, as it comes
     * @param v_max   Longest voltage that the inverter makes [V]
     */
    [[nodiscard]] constexpr AlphaBeta<T> step(const AlphaBeta<T>& i, TurnPhase<T> reading, T v_max) {
        if (done()) {
            return {};
        }
        if (!damp::isfinite(i.alpha) || !damp::isfinite(i.beta)) {
            return stop(TestStatus::no_response);
        }
        if (damp::max(damp::abs(i.alpha), damp::abs(i.beta)) > T{2} * spec_.current) {
            return stop(TestStatus::overcurrent);
        }
        travel_ += started_ ? (reading - last_) : T{0};
        last_ = reading;
        started_ = true;

        T current = spec_.current;
        T frequency{};
        if (way_ == 0) {
            waited_ += Ts_;
            current *= damp::min(T{2} * waited_ / spec_.settle, T{1});
            way_ = (waited_ >= spec_.settle) ? 1 : 0;
        } else {
            follow(reading);
            if (done()) {
                return {};
            }
            frequency = forward() ? spec_.frequency : -spec_.frequency;
            swept_ += spec_.frequency * Ts_;
        }
        const auto at = sincos_turns(field());
        return inverse_park_transform(foc_.step({.d = current, .q = T{0}}, park_transform(i, at), frequency, v_max), at);
    }

    /** @brief Returns true once the test finished or stopped. */
    [[nodiscard]] constexpr bool done() const { return status_ != TestStatus::running; }
    /** @brief Returns what it found. */
    constexpr EncoderTestResult<T> result() const { return result_.success ? result_ : EncoderTestResult<T>{.status = status_}; }
    /** @brief Starts the test again. */
    constexpr void reset() { *this = EncoderTest{motor_, spec_, Ts_}; }

private:
    /** @brief Whether the field turns forward: on the first and the third way. */
    [[nodiscard]] constexpr bool forward() const { return way_ != 2; }

    /** @brief The field's angle. Each way starts where the last one ended, and they are all as long. */
    [[nodiscard]] constexpr TurnPhase<T> field() const { return TurnPhase<T>{forward() ? swept_ : (T{1} + spec_.turns) - swept_}; }

    /** @brief The rotor's progress on this way: where it has fallen in, the offset's samples, and the end. */
    constexpr void follow(TurnPhase<T> reading) {
        const bool fallen_in = swept_ >= T{1};
        if (fallen_in && !measuring_) {
            measuring_ = true;
            mark_ = travel_;
        }
        if (fallen_in && way_ > 1) {
            EncoderTestResult<T> found = result_;
            found.offset = {};
            const TurnPhase<T> sample = TurnPhase<T>{} + TurnStep{field() - found.electrical(reading)};
            first_ = (samples_ == 0) ? sample : first_;
            ++samples_;
            offset_ += ((sample - first_) - offset_) / static_cast<T>(samples_);
        }
        if (swept_ >= T{1} + spec_.turns) {
            end_way(travel_ - mark_);
        }
    }

    /** @brief Reads a way's travel, @p travel turns of the encoder, and goes on to the next one. */
    constexpr void end_way(T travel) {
        const T distance = damp::abs(travel);
        if (!(distance * static_cast<T>(spec_.max_pole_pairs) >= spec_.turns * static_cast<T>(0.75))) {
            stop((way_ == 1) ? TestStatus::no_response : TestStatus::inconsistent);
            return;
        }
        const T    ratio = spec_.turns / distance;
        const bool backward = (travel < T{0}) == forward();
        if (way_ == 1) {
            result_.pole_pairs = static_cast<uint32_t>(damp::nearbyint(ratio));
            result_.reversed = backward;
        }
        const bool agrees = backward == result_.reversed && damp::abs(ratio - static_cast<T>(result_.pole_pairs)) <= T{0.25};
        if (!agrees || result_.pole_pairs < 1 || result_.pole_pairs > spec_.max_pole_pairs) {
            stop(TestStatus::inconsistent);
            return;
        }
        if (way_ < 3) {
            ++way_;
            swept_ = T{0};
            measuring_ = false;
            return;
        }
        result_.offset = first_ + TurnStep{offset_};
        result_.success = true;
        result_.status = TestStatus::ok;
        stop(TestStatus::ok);
    }

    constexpr AlphaBeta<T> stop(TestStatus why) {
        status_ = why;
        return {};
    }

    PMSMModel<T>         motor_{}; ///< Of one pole pair, so that the regulator's speed is the field's
    EncoderTestSpec<T>   spec_{};
    T                    Ts_{};
    FOController<T>      foc_{};
    TestStatus           status_{TestStatus::refused};
    EncoderTestResult<T> result_{};

    uint8_t      way_{0};    ///< 0 while the rotor settles, then 1, 2, and 3
    T            waited_{};  ///< [s] Settling
    T            swept_{};   ///< [electrical turns] The field, on this way
    T            travel_{};  ///< [turns] The encoder, since the start
    T            mark_{};    ///< [turns] travel_ where the rotor had fallen in
    T            offset_{};  ///< [electrical turns] The mean of the offset's samples, from the first one
    uint32_t     samples_{}; ///< Of the offset
    TurnPhase<T> first_{};   ///< The first one
    TurnPhase<T> last_{};    ///< The last reading
    bool         measuring_{false};
    bool         started_{false};
};

// ---------------------------------------------------------------------------
// The magnets' flux
// ---------------------------------------------------------------------------

/**
 * @struct FluxTestSpec
 * @brief Sets the speeds that a FluxTest asks for, and how long it records at each.
 */
template<typename T = float>
struct FluxTestSpec {
    T speed{};                       ///< The higher of its two speeds [turns/s], > 0 and below the base speed: the back-EMF has to be well above the inverter's own errors
    T settle{static_cast<T>(0.3)};   ///< Time for the speed to settle after each change [s]
    T duration{static_cast<T>(0.5)}; ///< Time recorded at each speed [s]
    T min_fit{static_cast<T>(0.9)};  ///< Least share of the voltage's change that the model has to explain, 0 to 1

    /** @brief Returns whether every setting is in its range. */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_positive(speed) && damp::finite_positive(settle) && damp::finite_positive(duration) && damp::finite_non_negative(min_fit) && min_fit <= T{1};
    }
};

/** @brief Gives the flux that a FluxTest found. */
template<typename T = float>
struct [[nodiscard]] FluxTestResult {
    T          lambda{};                    ///< Peak flux linkage of one phase from the magnets [Wb]
    T          fit{};                       ///< Share of the voltage's change with the speed that the model explains
    TestStatus status{TestStatus::running}; ///< ok, or why there is nothing
    bool       success{false};              ///< status == TestStatus::ok

    /** @brief Returns whether the test finished. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }
};

/**
 * @brief Finds the flux of a motor's magnets from the voltage that it takes at two speeds, each way.
 *
 * Give the speed that `step` returns to the drive's speed loop. At a steady speed the voltage on q is the resistance's and the back-EMF. The test takes the
 * change of it between the two speeds, so whatever is constant while the motor turns one way, such as what the dead time takes, drops out.
 *
 * @code
 * // found: a PMSMModel with the R, L_d, and pole pairs of the tests before. foc: the drive's Law<kLoops, float>
 * static motor::FluxTest<float> test{found, {.speed = 10.0f}, 1e-4f};
 * // each tick, until test.done(): speed_ref = test.step(foc.last_command(), i_dq, speed);
 * // then: found.lambda = test.result().lambda;
 * @endcode
 *
 * The voltage is the current loop's command. Run the motor without a load and below its base speed, where that command is not cut. The speed and the current loops
 * have to run without λ: take it from the datasheet, or leave it 0, and the integral of the q axis makes up for it.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
class FluxTest {
public:
    /** @brief Constructs a test of @p motor, whose R, L_d, and pole pairs are read, for a tick every @p Ts [s]. A setting out of range leaves it `refused`. */
    constexpr FluxTest(const PMSMModel<T>& motor, const FluxTestSpec<T>& spec, T Ts) : motor_(motor), spec_(spec), Ts_(Ts) {
        const bool usable = spec.valid() && damp::finite_positive(Ts) && damp::finite_non_negative(motor.R) && damp::finite_non_negative(motor.Ld) && motor.pole_pairs > 0;
        status_ = usable ? TestStatus::running : TestStatus::refused;
    }

    /**
     * @brief Takes this tick's voltage, current, and speed, and returns the speed to ask for [turns/s], 0 once it is done.
     *
     * @param v     Voltage applied [V], dq: the current loop's last command
     * @param i     Current read [A], dq
     * @param speed Speed of the shaft [turns/s]
     */
    [[nodiscard]] constexpr T step(const DirectQuadrature<T>& v, const DirectQuadrature<T>& i, T speed) {
        if (done()) {
            return T{0};
        }
        if (!damp::isfinite(v.q) || !damp::isfinite(i.d) || !damp::isfinite(i.q) || !damp::isfinite(speed)) {
            status_ = TestStatus::no_response;
            return T{0};
        }
        const T since = static_cast<T>(tick_) * Ts_;
        if (since > spec_.settle) {
            const T omega = motor_.omega_e(speed);
            ways_[leg_ / 2].add(omega, T{0}, v.q - (motor_.R * i.q) - (omega * motor_.Ld * i.d));
            ++taken_;
            reached_ += (speed - reached_) / static_cast<T>(taken_);
        }
        ++tick_;
        if (since >= spec_.settle + spec_.duration) {
            end_leg();
        }
        return done() ? T{0} : asked();
    }

    /** @brief Returns true once the test finished or stopped. */
    [[nodiscard]] constexpr bool done() const { return status_ != TestStatus::running; }
    /** @brief Returns what it found. */
    constexpr FluxTestResult<T> result() const { return result_.success ? result_ : FluxTestResult<T>{.status = status_}; }
    /** @brief Starts the test again. */
    constexpr void reset() { *this = FluxTest{motor_, spec_, Ts_}; }

private:
    /** @brief The speed of this leg: half of it, all of it, and both again the other way. */
    [[nodiscard]] constexpr T asked() const { return ((leg_ < 2) ? T{1} : T{-1}) * ((leg_ % 2 == 0) ? spec_.speed / T{2} : spec_.speed); }

    constexpr void end_leg() {
        if (!(damp::abs(reached_ - asked()) <= damp::abs(asked()) / T{4})) {
            status_ = TestStatus::no_response;
            return;
        }
        ++leg_;
        tick_ = 0;
        taken_ = 0;
        reached_ = T{0};
        if (leg_ < 4) {
            return;
        }
        // One slope for both ways, each with its own constant
        const T            s_xx = ways_[0].s_11 + ways_[1].s_11;
        const T            s_xy = ways_[0].s_1y + ways_[1].s_1y;
        detail::FitSums<T> both{};
        both.s_yy = ways_[0].s_yy + ways_[1].s_yy;
        result_.lambda = s_xy / s_xx;
        result_.fit = both.explained(both.s_yy - (result_.lambda * s_xy));
        status_ = !damp::finite_positive(result_.lambda) ? TestStatus::inconsistent : ((result_.fit >= spec_.min_fit) ? TestStatus::ok : TestStatus::poor_fit);
        result_.success = status_ == TestStatus::ok;
        result_.status = status_;
    }

    PMSMModel<T>      motor_{};
    FluxTestSpec<T>   spec_{};
    T                 Ts_{};
    TestStatus        status_{TestStatus::refused};
    FluxTestResult<T> result_{};

    damp::array<detail::FitSums<T>, 2> ways_{};    ///< Each way: x₁ the electrical speed, and y the voltage on q less R·i_q and ω·L_d·i_d
    size_t                             leg_{0};    ///< 0 to 3
    uint32_t                           tick_{};    ///< Of this leg
    uint32_t                           taken_{};   ///< Samples of this leg
    T                                  reached_{}; ///< [turns/s] Their mean speed
};

} // namespace damp::motor
