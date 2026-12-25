// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file late_readings.hpp
 * @brief Late readings on an extended or an unscented Kalman filter
 *
 * LateReadings owns the filter, a second one that trails it by up to N predicts, and the inputs and the readings
 * between the two. A reading that arrives late goes in at its epoch, and the filter runs again from the trailing
 * one to now.
 */

#include "damp/backend.hpp"
#include "damp/estimation/detail/estimate.hpp" // period_usable
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/innovation_gate.hpp" // IWYU pragma: export
#include "damp/estimation/update_status.hpp"   // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/model_concepts.hpp"

namespace damp {

/**
 * @brief Sets how many steps back a late reading may reach, on `LateReadings` or `DelayedInsNavigator`.
 *
 * Take the longest latency of a sensor over a step, rounded up. On `LateReadings` a step is a `predict`: 10 for a fix
 * up to 100 ms old on a filter that predicts every 10 ms. On `DelayedInsNavigator` it is the length given beside it,
 * which gathers many IMU samples: 10 for a fix up to 200 ms old in steps of 20 ms.
 *
 * @tparam N Steps held, at least 1.
 */
template<size_t N>
    requires(N > 0)
struct Lookback {};

namespace detail {

/** @brief A filter LateReadings can run again: built on a model, its readings each with an h(x, u) (ExtendedKalmanFilter, UnscentedKalmanFilter). */
template<typename Filter>
concept replayable_filter = requires(Filter& f, const Filter& held, const ColVec<Filter::NU, damp::remove_cvref_t<decltype(held.sample_time())>>& u) {
    { Filter::discrete } -> damp::convertible_to<bool>;
    f.predict(u);
    held.model();
};

/** @brief Whether every sensor's h of @p Hs takes its state and its input in the filter's scalar @p T. */
template<typename T, typename... Hs>
inline constexpr bool readings_in = (damp::is_same_v<typename model_shape<Hs>::scalar, T> && ...);

/** @brief No step length held: a discrete model has none. */
struct NoStepLength {};

} // namespace detail

/**
 * @brief Runs an ExtendedKalmanFilter or an UnscentedKalmanFilter whose readings may arrive late, each applied at
 *        the time it was taken.
 *
 * A GNSS fix, a camera's pose, or a reading over a slow bus describes the state of some periods ago. Give the
 * filter to a LateReadings with how far back a reading may reach and the function h of each sensor, then tick it
 * in the filter's place: `predict(u)` every period, `update(h, y, R)` for a reading taken now, and
 * `update(h, y, R, age)` for one taken `age` seconds ago. The estimate is then what the filter would
 * have given had every reading come on time, on a linear and a nonlinear model alike.
 *
 * @code
 * // a cart from its acceleration command: x = [position, speed]
 * constexpr auto cart = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x[1], u[0]}; };
 * constexpr auto wheel = [](const ColVec<2, float>& x, const ColVec<1, float>&) { return ColVec{x[1]}; };  // every tick
 * constexpr auto camera = [](const ColVec<2, float>& x, const ColVec<1, float>&) { return ColVec{x[0]}; }; // up to 100 ms late
 *
 * constexpr float  kTs = 0.01F;
 * constexpr Matrix kQc{{0.0F, 0.0F}, {0.0F, 0.1F}}; // a density on the acceleration [(m/s²)²·s]
 * static constinit LateReadings filter{ExtendedKalmanFilter{cart, kTs, {.Q = kQc}}, Lookback<10>{}, wheel, camera};
 *
 * void tick(float accel, float speed) {
 *     filter.predict(ColVec{accel}); // the acceleration over the last period
 *     filter.update(wheel, ColVec{speed}, 1e-3F);
 * }
 *
 * void on_camera(float position, float age) { // from the frame's time stamp: now less its epoch [s]
 *     filter.update(camera, ColVec{position}, 1e-4F, age);
 * }
 * @endcode
 *
 * @par Epoch
 * A reading's age is the time since it was taken, up to the last predict [s]: 0 is a reading taken now, as
 * `update` without an age takes it. `reach()` is the oldest age now: 0 at the start and after a reset, then N
 * periods once N predicts have run. A reading goes to the predict nearest to its age, over the steps' own `dt`
 * where they differ, which errs by up to half a period of the state's motion. An age that is negative, or past
 * `reach()` by more than half a period, is `refused`, with nothing changed.
 *
 * @par Sensors
 * The type names the function h of every sensor, on time or late, as a late reading has the readings after it
 * applied again. Each period holds one reading per function named. Name a function twice for a sensor that reads
 * twice a period. A reading with no place left in its period is `refused`. An h with members, such as the
 * position of the beacon a range is measured to, is held with its reading, and its type needs a default
 * constructor.
 *
 * @par Gates and refusals
 * A gate, a reading that is not finite, and an R that is not a covariance do what they do on the filter's
 * `update`, judged at the reading's epoch: `last_status()` says so, and the estimate is unchanged. A reading that
 * a gate rejected is still held, and is judged again when an earlier reading arrives after it.
 *
 * | Member | What it is |
 * | ------ | ---------- |
 * | `state()`, `covariance()`, `covariance_factor()` | The estimate now and its covariance |
 * | `last_status()`, `nis()` | What the last `update` made of its reading |
 * | `reach()` | The oldest age a reading may have now |
 * | `filter()` | The filter at the present, for its model and its other accessors |
 *
 * @par Changing the filter
 * `filter()` is read only. There is no `set_state`: the next late reading would run the filter again without it.
 * Wrap an angle in the reading's `residual(y, y_hat)`, not in the estimate.
 *
 * @par Cost
 * The filter is held twice, with N inputs and N readings of each sensor, so RAM grows with the readings and not
 * with N covariances. Every `predict` past the first N, and the readings of one period, run twice: once at the
 * present and once at the oldest epoch. A late reading runs every predict held and their readings, at most
 * N of each, however late it is, and holds one more filter on the stack. Give one `update` the readings that
 * share an epoch, such as a fix's position and velocity, in one h. In float, a filter of 4 states with N = 10, a
 * reading of 1 entry every period, and a late one of 2 takes 1.3 kB, where the filter alone takes 0.3 kB, and a late
 * reading takes about 11 times as long as a period's predict and reading.
 *
 * @par Algorithm
 * The second filter stands N predicts back, with every reading up to there applied. A late reading is put among
 * those held, and the trailing filter's copy runs forward over them to now. Nothing is approximated: each step is
 * the filter's own, linearized at the estimate it would have had. Methods that keep no readings correct the
 * present estimate through its correlation with the past one (Larsen's, and the retrodiction of Bar-Shalom),
 * which is exact on a linear model at best.
 *
 * @see "Incorporation of time delayed measurements in a discrete-time Kalman filter" (Larsen et al., 1998)
 * @see "One-step solution for the multistep out-of-sequence-measurement problem in tracking" (Bar-Shalom et al., 2004)
 *
 * @tparam Filter The filter, an ExtendedKalmanFilter or an UnscentedKalmanFilter.
 * @tparam N      Predicts held, the oldest epoch a late reading may have.
 * @tparam Hs     The sensors' functions h(x, u), in the order a period's readings are applied again.
 */
template<typename Filter, size_t N, typename... Hs>
    requires detail::replayable_filter<Filter> && (detail::shaped_model<Hs> && ...) && (N > 0)
class LateReadings {
public:
    static constexpr size_t NX = Filter::NX; ///< States
    static constexpr size_t NU = Filter::NU; ///< Inputs

    using T = damp::remove_cvref_t<decltype(damp::declval<const Filter&>().sample_time())>; ///< Scalar type

    static_assert(
        detail::readings_in<T, Hs...>,
        "LateReadings gives every sensor's h(x, u) the filter's state: write each h in the filter's scalar, a ColVec<NX, float> and a ColVec<NU, float> for a filter in float."
    );

    /** @brief Says whether @p H is one of the sensors named: only their readings can be held and applied again. */
    template<typename H>
    static constexpr bool holds = (damp::is_same_v<H, Hs> || ...);

private:
    /** @brief Whether a place holds a reading, and whether behind a gate. */
    enum class Held : uint8_t {
        none,    ///< No reading
        ungated, ///< A reading
        gated,   ///< A reading behind an InnovationGate
    };

    /** @brief A reading of one sensor as its update took it, or none. */
    template<typename H>
    struct Reading {
        static constexpr size_t NY = detail::model_shape<H>::outputs;

        ColVec<NY, T>             y{};              ///< The reading
        Matrix<NY, NY, T>         R{};              ///< Its covariance
        design::InnovationGate<T> gate{};           ///< Its gate, where held is gated
        [[no_unique_address]] H   h{};              ///< What predicts it
        Held                      held{Held::none}; ///< Whether there is one
    };

    /** @brief One period: a predict, then the readings taken before the next. */
    struct Period {
        using StepLength = damp::conditional_t<Filter::discrete, detail::NoStepLength, T>;

        ColVec<NU, T>                    u{};        ///< The predict's input
        [[no_unique_address]] StepLength dt{};       ///< Its step [s], 0 for the filter's own sample time
        damp::tuple<Reading<Hs>...>      readings{}; ///< A place per sensor
    };

    using Sensors = damp::make_index_sequence<sizeof...(Hs)>;

    // ---- members ------------------------------------------------------------------------

    Filter                 now_;                      ///< The filter at the present
    Filter                 oldest_;                   ///< The filter at the oldest epoch held, count_ predicts back
    damp::array<Period, N> periods_{};                ///< What lies between the two, a ring
    size_t                 first_{0};                 ///< Where the ring's oldest period is
    size_t                 count_{0};                 ///< Periods held
    UpdateStatus           status_{UpdateStatus::ok}; ///< What the last reading's update did
    T                      nis_{0};                   ///< The NIS of the last reading taken or rejected

public:
    // ---- constructors -------------------------------------------------------------------

    /**
     * @brief Takes a filter at its start, how far back a late reading may reach, and the sensors' functions.
     *
     * @param filter   The filter, which is copied.
     * @param lookback `Lookback<N>{}`: the most predicts back.
     * @param sensors  The h(x, u) of every sensor whose readings `update` will be given. Only their types are kept.
     */
    constexpr explicit LateReadings(const Filter& filter, Lookback<N> /*lookback*/, const Hs&... /*sensors*/) : now_(filter), oldest_(filter) {}

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Propagates the estimate over one sample time with the input `u`, as the filter's `predict(u)` does.
     *
     * @param u The input the plant holds over the period.
     */
    constexpr void predict(const ColVec<NU, T>& u) {
        now_.predict(u);
        hold(Period{.u = u});
    }

    /**
     * @brief Propagates the estimate over a step of `dt` with the input `u`, as the filter's `predict(u, dt)` does.
     *
     * A dt that is not finite and positive changes nothing, and is no predict to count.
     *
     * @param u  The input the plant holds over the step.
     * @param dt The step [s], > 0.
     */
    constexpr void predict(const ColVec<NU, T>& u, T dt)
        requires(!Filter::discrete)
    {
        if (!damp::finite_positive(dt)) {
            return;
        }
        now_.predict(u, dt);
        hold(Period{.u = u, .dt = dt});
    }

    /**
     * @brief Corrects the estimate with a reading taken now, as the filter's `update(h, y, R)` does.
     *
     * @param h The sensor's function h(x, u), one of those named at construction.
     * @param y The reading, NY entries.
     * @param R Covariance of the reading's noise, positive semidefinite.
     */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    constexpr void update(const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R) {
        take(reading_of(h, y, R, nullptr), 0);
    }

    /**
     * @brief Corrects the estimate with a reading taken now unless its NIS passes the gate's threshold.
     *
     * @param h    The sensor's function h(x, u), one of those named at construction.
     * @param y    The reading, NY entries.
     * @param R    Covariance of the reading's noise, positive semidefinite.
     * @param gate The largest NIS taken, a χ² quantile for NY degrees of freedom.
     */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    constexpr void update(const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R, const design::InnovationGate<T>& gate) {
        take(reading_of(h, y, R, &gate), 0);
    }

    /**
     * @brief Corrects the estimate with a reading taken `age` seconds ago.
     *
     * The filter runs again from the oldest epoch held, with this reading at its own. A refused reading changes
     * nothing, and `last_status()` says so.
     *
     * @param h   The sensor's function h(x, u), one of those named at construction. Its u is the input of the predict before the reading.
     * @param y   The reading, NY entries.
     * @param R   Covariance of the reading's noise, positive semidefinite.
     * @param age Time since the reading was taken, up to the last predict [s], from 0 to `reach()`.
     */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    constexpr void update(const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R, T age) {
        take(reading_of(h, y, R, nullptr), predicts_in(age));
    }

    /**
     * @brief Corrects the estimate with a reading taken `age` seconds ago unless its NIS there passes the gate's threshold.
     *
     * @param h    The sensor's function h(x, u), one of those named at construction.
     * @param y    The reading, NY entries.
     * @param R    Covariance of the reading's noise, positive semidefinite.
     * @param age  Time since the reading was taken, up to the last predict [s], from 0 to `reach()`.
     * @param gate The largest NIS taken, a χ² quantile for NY degrees of freedom.
     */
    template<typename H, size_t NY>
        requires Measurement<H, NX, NU, NY, T>
    constexpr void update(const H& h, const ColVec<NY, T>& y, const damp::type_identity_t<Matrix<NY, NY, T>>& R, T age, const design::InnovationGate<T>& gate) {
        take(reading_of(h, y, R, &gate), predicts_in(age));
    }

    // ---- state and status ---------------------------------------------------------------

    /** @brief Returns the estimate of the state now. */
    [[nodiscard]] constexpr const ColVec<NX, T>& state() const { return now_.state(); }
    /** @brief Returns the covariance P of the estimate's error now, formed from its factor on each call. */
    constexpr Matrix<NX, NX, T> covariance() const { return now_.covariance(); }
    /** @brief Returns the factor S of the covariance now, P = S·Sᵀ, lower triangular. */
    [[nodiscard]] constexpr const Matrix<NX, NX, T>& covariance_factor() const { return now_.covariance_factor(); }
    /** @brief Returns whether the last reading was taken (`ok`), was refused (`refused`: unusable, too old, or with no place left in its period), or failed its gate (`rejected`). */
    constexpr UpdateStatus last_status() const { return status_; }
    /** @brief Returns the normalized innovation squared of the last reading taken or rejected, at its own epoch: 0 before any. */
    [[nodiscard]] constexpr T nis() const { return nis_; }
    /** @brief Returns true when the filter runs, as its own `valid()` says. */
    [[nodiscard]] constexpr bool valid() const { return now_.valid(); }
    /** @brief Returns the oldest age a reading may have now [s]: N periods, or fewer until N predicts have run since the start. */
    [[nodiscard]] constexpr T reach() const {
        T sum{0};
        for (size_t i = 0; i < count_; ++i) {
            sum += step(period(i));
        }
        return sum;
    }
    /** @brief Returns the filter at the present. After a late reading, its `last_status()` and `nis()` are those of the last reading applied again. */
    [[nodiscard]] constexpr const Filter& filter() const { return now_; }

    // ---- restart and noise --------------------------------------------------------------

    /** @brief Restarts the filter as its own `reset()` does, and forgets the inputs and the readings held. */
    constexpr void reset() {
        now_.reset();
        restart();
    }

    /**
     * @brief Restarts the filter from an estimate, with the covariance it was constructed with.
     *
     * @param x0 The estimate.
     * @return False, with nothing changed, where the filter's `reset(x0)` refuses it.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NX, T>& x0) {
        if (!now_.reset(x0)) {
            return false;
        }
        restart();
        return true;
    }

    /**
     * @brief Restarts the filter from an estimate and its covariance.
     *
     * @param x0 The estimate.
     * @param P0 Its covariance, positive semidefinite.
     * @return False, with nothing changed, where the filter's `reset(x0, P0)` refuses them.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0) {
        if (!now_.reset(x0, P0)) {
            return false;
        }
        restart();
        return true;
    }

    /**
     * @brief Replaces the process noise, for every predict still held too when a late reading runs them again.
     *
     * @param Q The noise as the filter's constructor takes it.
     * @return False, with nothing changed, for a Q that is not positive semidefinite and finite.
     */
    [[nodiscard]] constexpr bool set_process_noise(const Matrix<NX, NX, T>& Q) { return now_.set_process_noise(Q) && oldest_.set_process_noise(Q); }

private:
    // ---- the ring -----------------------------------------------------------------------

    /** @brief The period @p i places after the oldest, i < N. */
    [[nodiscard]] constexpr Period& period(size_t i) { return periods_[place_of(i)]; }
    /** @brief The same, to read. */
    [[nodiscard]] constexpr const Period& period(size_t i) const { return periods_[place_of(i)]; }

    /** @brief Where in the ring the period @p i places after the oldest is, i < N. */
    [[nodiscard]] constexpr size_t place_of(size_t i) const {
        const size_t at = first_ + i;
        return (at < N) ? at : at - N;
    }

    /** @brief The length of the period @p p [s]. */
    [[nodiscard]] constexpr T step(const Period& p) const {
        if constexpr (!Filter::discrete) {
            if (p.dt > T{0}) {
                return p.dt;
            }
        }
        return now_.sample_time();
    }

    /** @brief The predicts since the epoch nearest to @p age, or count_ + 1, which none held is, for an age out of reach. */
    [[nodiscard]] constexpr size_t predicts_in(T age) const {
        if (!detail::period_usable(age)) {
            return count_ + 1;
        }
        T left = age;
        T length = now_.sample_time();
        for (size_t n = 0; n < count_; ++n) {
            length = step(period(count_ - 1 - n));
            if (left < T{0.5} * length) {
                return n;
            }
            left -= length;
        }
        return (left < T{0.5} * length) ? count_ : count_ + 1;
    }

    /** @brief Hold a predict the present has just made; with N held, the oldest filter first runs over the oldest. */
    constexpr void hold(const Period& made) {
        if (!now_.valid()) {
            return; // it carried nothing, and no reading is taken until a reset
        }
        if (count_ == N) {
            run(oldest_, period(0), Sensors{});
            first_ = (first_ + 1 < N) ? first_ + 1 : 0;
            --count_;
        }
        period(count_) = made;
        ++count_;
    }

    /** @brief The oldest filter where the present is, and nothing held between them. */
    constexpr void restart() {
        oldest_ = now_;
        first_ = 0;
        count_ = 0;
        status_ = UpdateStatus::ok;
        nis_ = T{0};
    }

    /** @brief The place for a reading of @p H in a period, empty; null when its readings fill them. */
    template<typename H, size_t... I>
    [[nodiscard]] static constexpr Reading<H>* free_place(Period& p, damp::index_sequence<I...> /*sensors*/) {
        Reading<H>* place = nullptr;
        (offer(place, damp::get<I>(p.readings)), ...);
        return place;
    }

    /** @brief Make @p candidate the @p place when it is the first empty one of the sensor's. */
    template<typename H, typename Other>
    static constexpr void offer(Reading<H>*& place, Reading<Other>& candidate) {
        if constexpr (damp::is_same_v<H, Other>) {
            if (place == nullptr && candidate.held == Held::none) {
                place = &candidate;
            }
        }
    }

    // ---- running a filter ---------------------------------------------------------------

    /** @brief @p f over a period: its predict, then its readings. */
    template<size_t... I>
    static constexpr void run(Filter& f, const Period& p, damp::index_sequence<I...> /*sensors*/) {
        if constexpr (Filter::discrete) {
            f.predict(p.u);
        } else {
            if (p.dt > T{0}) {
                f.predict(p.u, p.dt);
            } else {
                f.predict(p.u);
            }
        }
        (apply(f, damp::get<I>(p.readings)), ...);
    }

    /** @brief The reading, if there is one, on @p f. */
    template<typename H>
    static constexpr void apply(Filter& f, const Reading<H>& r) {
        if (r.held == Held::gated) {
            f.update(r.h, r.y, r.R, r.gate);
        } else if (r.held == Held::ungated) {
            f.update(r.h, r.y, r.R);
        }
    }

    /** @brief The new reading on @p f, at its epoch, with what became of it kept. */
    template<typename H>
    constexpr void judge(Filter& f, const Reading<H>& r) {
        apply(f, r);
        status_ = f.last_status();
        if (status_ != UpdateStatus::refused) {
            nis_ = f.nis();
        }
    }

    // ---- a reading ----------------------------------------------------------------------

    /** @brief A reading as it is held, behind @p gate where it has one. */
    template<typename H, size_t NY>
    [[nodiscard]] static constexpr auto reading_of(const H& h, const ColVec<NY, T>& y, const Matrix<NY, NY, T>& R, const design::InnovationGate<T>* gate) {
        static_assert(holds<H>, "LateReadings applies its readings again after a late one: name each sensor's h at construction, LateReadings filter{ekf, Lookback<N>{}, h1, h2}.");
        return Reading<H>{.y = y, .R = R, .gate = (gate != nullptr) ? *gate : design::InnovationGate<T>{}, .h = h, .held = (gate != nullptr) ? Held::gated : Held::ungated};
    }

    /** @brief Take a reading at its epoch, @p predicts_ago (predicts_in): held, and applied to the present, by running again from the oldest filter when it is late. */
    template<typename H>
    constexpr void take(const Reading<H>& reading, size_t predicts_ago) {
        const bool  at_oldest = (predicts_ago == count_); // no period before it: the oldest filter itself takes it
        Reading<H>* place = (predicts_ago < count_) ? free_place<H>(period(count_ - 1 - predicts_ago), Sensors{}) : nullptr;
        if (!valid() || (place == nullptr && !at_oldest)) {
            status_ = UpdateStatus::refused;
            return;
        }

        if (predicts_ago == 0) {
            judge(now_, reading);
            if (at_oldest) {
                oldest_ = now_;
            } else if (status_ != UpdateStatus::refused) {
                *place = reading;
            }
            return;
        }

        Filter again = oldest_;
        for (size_t i = 0; i < count_; ++i) {
            if (i + predicts_ago == count_) { // before period i's predict
                judge(again, reading);
                if (status_ != UpdateStatus::ok) {
                    break;
                }
            }
            run(again, period(i), Sensors{});
        }
        if (status_ == UpdateStatus::ok && !again.valid()) {
            status_ = UpdateStatus::refused; // the model left the finite numbers on the way: the estimate stands
        }
        if (status_ == UpdateStatus::refused) {
            return;
        }
        if (place != nullptr) {
            *place = reading; // a rejected one too: an earlier reading may yet let it pass
        }
        if (status_ == UpdateStatus::ok) {
            if (at_oldest) {
                apply(oldest_, reading);
            }
            now_ = again;
        }
    }
};

} // namespace damp
