// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file simulate.hpp
 * @brief Simulates a law closed around its plant (host-only).
 *
 * @defgroup simulate Closed-Loop Simulation
 * @brief Host closed-loop simulation of plants with continuous or sampled controllers
 *
 * Host-only. Result storage uses @c std::vector; this header is not part of
 * the embeddable @c control.hpp surface. Pull via @c workbench.hpp on the
 * workstation — never into target firmware.
 *
 * Provides functions to simulate closed-loop systems using the ODE solvers
 * from solver.hpp and integrators from integrator.hpp.
 *
 * Ts consistency.
 * - Continuous LTI plants: @c simulate_lti / @c simulate_lti_siso expect
 *   @c sys.Ts == 0; the plant is integrated in continuous time while the
 *   controller ZOH period is the separate @p Ts argument of @c simulate_sampled.
 * - Discrete plants: @c simulate_discrete advances with @c sys.Ts (time labels
 *   only — the map is one step per call). Pass a discrete model whose @c Ts
 *   matches the control period you intend to validate.
 * - Multi-rate: @c Ts is the controller sample period; @p fine_solver's step
 *   is the plant substep and must be ≤ @c Ts.
 *
 * The sampled simulations (@c simulate_sampled, @c simulate_lti_siso, @c simulate_multirate,
 * @c simulate_two_rate, @c simulate_two_rate_lti) take one shape of trailing options after the
 * time span, in any order:
 * - design::InputDelay — the time between a tick's reading and its command reaching the plant
 * - design::TickJitter — ticks that fire late
 * - design::LogStride — how many integration steps a recorded sample stands for
 * - design::OperatingPoint — its `.u`, the input the plant holds until the first command arrives
 *
 * A law in another precision than the plant (a deployed float law on a double plant) is ticked in
 * its own: a tick that takes a `ColVec<NY, float>` is handed the reading in float, and the
 * command it returns, of either precision, a number or a ColVec, goes to the plant in the plant's.
 *
 * Usage:
 * @code
 *   // Nonlinear plant: a Dynamics dx/dt = f(x, u) (the model linearize and the EKF / UKF
 *   // take), or a time-varying f(t, x, u)
 *   auto plant = [](const ColVec<2>& x, const ColVec<1>& u) { return ...; };
 *   auto output = [](auto x) { return ...; };
 *   auto controller = [&](auto y) { return -K * y; };
 *
 *   // NX comes from x0, NY from what output returns and NU from what controller returns
 *   auto result = simulate(plant, output, controller, solver, x0, {0.0, 10.0});
 *
 *   // The law the firmware flashes, in float, its command 1.5 periods on its way to the plant
 *   static constinit Law<kRes, float> law;
 *   auto tick = [&](double t, const ColVec<2, float>& y) { return law.step(r, y); };
 *   auto run = simulate_sampled(plant, output, tick, fine_solver, kTs, x0, {0.0, 10.0}, design::InputDelay<2>{1.5 * kTs});
 *
 *   // SISO PID (or any step(r, y) SisoController) with a constant reference:
 *   auto pid = PIController<double>{design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, Ts)};
 *   auto sil = simulate_lti_siso(plant_ss, pid, 1.0, fine_solver, Ts, x0, {0.0, 5.0});
 * @endcode
 */

#include <concepts>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <vector>

#include "damp/backend.hpp"
#include "damp/systems/model_concepts.hpp"
#include "damp/design/options.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/simulation/noise.hpp"
#include "damp/simulation/recorder.hpp"
#include "damp/simulation/sampled_options.hpp"
#include "damp/simulation/solver.hpp"      // detail::step_count / grid_time
#include "damp/systems/discretization.hpp" // design::InputDelay
#include "damp/systems/state_space.hpp"

namespace damp::sim {

namespace detail {

/**
 * @brief A continuous plant as f(t, x, u): a Dynamics f(x, u) (model_concepts.hpp) gains an ignored
 *        time argument, a time-varying f(t, x, u) passes through.
 *
 * So the one model object that design::linearize and the EKF / UKF take is also the SIL plant.
 */
template<size_t NX, size_t NU, typename T, typename Plant>
[[nodiscard]] constexpr auto timed_plant(Plant& plant) {
    static_assert(
        !DiscreteDynamics<std::remove_cvref_t<Plant>, NX, NU, T>,
        "The sim's plant is continuous, ẋ = f(x, u): this one is a discrete step xₖ₊₁ = f(xₖ, uₖ), as its sample_time() says."
    );
    return [&plant]([[maybe_unused]] T t, const ColVec<NX, T>& x, const ColVec<NU, T>& u) -> ColVec<NX, T> {
        if constexpr (Dynamics<std::remove_cvref_t<Plant>, NX, NU, T>) {
            return plant(x, u);
        } else {
            return plant(t, x, u);
        }
    };
}

/** @brief The entries of what @p F returns when called with `Args`: the rows of its column, 1 for a scalar. The simulate functions read NY off the output map and NU off the controller this way. */
template<typename F, typename... Args>
consteval size_t result_rows() {
    using Y = std::remove_cvref_t<std::invoke_result_t<F&, const Args&...>>;
    if constexpr (MatrixLike<Y>) {
        return Y::rows();
    } else {
        return 1;
    }
}

/** @brief The other precision a law may be deployed in: float for a double simulation, double for a float one. */
template<typename T>
using other_scalar_t = damp::conditional_t<damp::is_same_v<T, float>, double, float>;

/** @brief @p a, an argument of a tick, with a vector's entries in @p U; a time, a tick count, or a Recorder as it is. */
template<typename U, typename A>
[[nodiscard]] constexpr decltype(auto) in_scalar(A& a) {
    if constexpr (MatrixLike<damp::remove_cvref_t<A>>) {
        return a.template as<U>();
    } else {
        return (a);
    }
}

/** @brief The law @p F takes @p Args, its vectors in the simulation's scalar or in the other one. */
template<typename T, typename F, typename... Args>
inline constexpr bool takes_args = std::invocable<F&, Args&...> || std::invocable<F&, decltype(in_scalar<other_scalar_t<T>>(damp::declval<Args&>()))...>;

/** @brief What the law @p f returns on @p args: its vectors as they are if it takes them so, else in the other precision, the law's. */
template<typename T, typename F, typename... Args>
constexpr auto call_law(F& f, Args&... args) {
    if constexpr (std::invocable<F&, Args&...>) {
        return f(args...);
    } else {
        return f(in_scalar<other_scalar_t<T>>(args)...);
    }
}

/** @brief call_law on a tick, with @p record as its last argument when it takes one. */
template<typename T, typename F, typename... Args>
constexpr auto call_tick(F& f, Recorder& record, Args&... args) {
    if constexpr (takes_args<T, F, Args...>) {
        return call_law<T>(f, args...);
    } else {
        return call_law<T>(f, args..., record);
    }
}

/** @brief The entries of a law's return type @p U: the rows of its column, 1 for a scalar. */
template<typename U>
consteval size_t rows_of() {
    if constexpr (MatrixLike<damp::remove_cvref_t<U>>) {
        return damp::remove_cvref_t<U>::rows();
    } else {
        return 1;
    }
}

/** @brief The entries of what a law returns on @p Args (call_law). */
template<typename T, typename F, typename... Args>
inline constexpr size_t law_rows = rows_of<decltype(call_law<T>(damp::declval<F&>(), damp::declval<const Args&>()...))>();

/** @brief The entries of what a tick returns on @p Args (call_tick). */
template<typename T, typename F, typename... Args>
inline constexpr size_t tick_rows = rows_of<decltype(call_tick<T>(damp::declval<F&>(), damp::declval<Recorder&>(), damp::declval<const Args&>()...))>();

/** @brief A law's command, a number or a column of either precision, in the simulation's scalar. */
template<size_t NU, typename T, typename U>
constexpr ColVec<NU, T> to_command(const U& u) {
    if constexpr (MatrixLike<U>) {
        return ColVec<NU, T>(u);
    } else {
        static_assert(NU == 1, "The law returns a number: one input.");
        return ColVec<1, T>{static_cast<T>(u)};
    }
}

/** @brief y = output(x, u) for an output map that reads the held input, else output(x). */
template<size_t NX, size_t NU, typename T, typename Output>
[[nodiscard]] constexpr auto measure(Output& output, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    if constexpr (std::invocable<Output&, const ColVec<NX, T>&, const ColVec<NU, T>&>) {
        return output(x, u);
    } else {
        return output(x);
    }
}

/** @brief measure without a sim::noisy map's noise: the output a run records. */
template<size_t NX, size_t NU, typename T, typename Output>
[[nodiscard]] constexpr auto measure_clean(Output& output, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    if constexpr (is_noisy<damp::remove_cvref_t<Output>>) {
        return measure<NX, NU, T>(output.map, x, u);
    } else {
        return measure<NX, NU, T>(output, x, u);
    }
}

/** @brief A sampled run's timing: its options, checked. */
template<size_t NU, typename T>
struct SampledTiming {
    damp::array<DelaySplit<T>, NU> delay{};      ///< From a tick's reading to its command reaching the plant, per input
    T                              jitter{0};    ///< [s] The latest a tick fires after its instant
    std::uint64_t                  seed{0};      ///< The jitter's seed
    std::size_t                    stride{1};    ///< Integration steps per recorded sample
    ColVec<NU, T>                  before{};     ///< The input the plant holds until a command arrives: an OperatingPoint's u, else 0
    bool                           valid{false}; ///< The period, the span, and the options are ones a run can have
};

/** @brief The delay states an InputDelay holds: the longest delay it takes, in periods. */
template<size_t N, typename S>
[[nodiscard]] constexpr size_t delay_capacity(const design::InputDelay<N, S>& /*delay*/) {
    return N;
}

/** @brief The timing @p opts give a run at the period @p Ts over @p t_span. */
template<size_t NU, typename T, typename... Opts>
[[nodiscard]] SampledTiming<NU, T> sampled_timing(T Ts, const damp::pair<T, T>& t_span, const Opts&... opts) {
    constexpr bool numbers = (damp::is_arithmetic_v<Opts> || ...);
    static_assert(!numbers, "A number after the time span is not an option of a sampled simulation: the log stride is design::LogStride{n}, a delay design::InputDelay{seconds}.");
    if constexpr (!numbers) { // one error per misuse
        design::detail::simulate_sampled_options::check<Opts...>();
    }
    SampledTiming<NU, T> out{};
    if (!damp::finite_positive(Ts) || !damp::isfinite(t_span.first) || !damp::isfinite(t_span.second) || !(t_span.second > t_span.first)) {
        return out;
    }
    const auto stride = design::detail::option<design::kind::LogStride>(design::LogStride{}, opts...);
    const auto jitter = design::detail::option<design::kind::TickJitter>(design::TickJitter{}, opts...);
    const auto delay = design::detail::option<design::kind::InputDelay>(design::InputDelay{T{0}}, opts...);
    static_assert(channel_delays<decltype(delay.seconds), NU>, "InputDelay gives one delay for every input, or a ColVec with one per input.");
    const auto point = design::detail::option<design::kind::OperatingPoint>(design::OperatingPoint<0, NU, 0, T>{}, opts...);
    static_assert(decltype(point)::inputs == NU, "A sampled simulation's OperatingPoint gives the input the plant holds before the first command, one entry per input: OperatingPoint{.x = {}, .u = {...}}.");

    out.stride = (stride.steps == 0) ? 1 : stride.steps;
    out.jitter = static_cast<T>(jitter.peak);
    out.seed = jitter.seed;
    if (!damp::finite_non_negative(out.jitter) || !(out.jitter < Ts)) {
        return out;
    }
    for (size_t i = 0; i < NU; ++i) {
        out.before[i] = static_cast<T>(point.u[i]);
        if (!damp::isfinite(out.before[i])) {
            return out;
        }
    }
    const auto splits = channel_delay_splits<NU, T>(delay.seconds, Ts, delay_capacity(delay));
    if (!splits) {
        return out;
    }
    out.delay = *splits;
    out.valid = true;
    return out;
}

/**
 * @brief An instant of a run: a period and the time into it
 *
 * Two instants compare the same however late in the run they are, where two times in seconds have
 * the rounding of the whole run: in float, 4 µs at 60 s.
 */
template<typename T>
struct Instant {
    std::size_t period{0}; ///< The period's index, the tick's that starts it
    T           offset{0}; ///< [s] From the period's start, 0 ≤ offset < Ts

    [[nodiscard]] friend constexpr bool operator<(const Instant& a, const Instant& b) {
        return a.period < b.period || (a.period == b.period && a.offset < b.offset);
    }
};

/**
 * @brief The input the plant holds: each channel of each command sent, a delay after the tick that
 *        gave it, and @p before until the first arrives
 */
template<size_t NU, typename T>
class HeldInput {
public:
    HeldInput(const damp::array<DelaySplit<T>, NU>& delay, T Ts, const ColVec<NU, T>& before) : delay_(delay), Ts_(Ts), u_(before) {}

    /** @brief The tick at @p at gives the command @p u. */
    void send(const Instant<T>& at, const ColVec<NU, T>& u) {
        sent_at_.push_back(at);
        sent_.push_back(u);
    }

    /** @brief When the next command of any channel arrives, if before @p until, else @p until. */
    [[nodiscard]] Instant<T> next_arrival(const Instant<T>& until) const {
        Instant<T> next = until;
        for (size_t i = 0; i < NU; ++i) {
            if (received_[i] < sent_.size() && arrival(i) < next) {
                next = arrival(i);
            }
        }
        return next;
    }

    /** @brief Takes every command that has arrived by @p now. */
    void receive(const Instant<T>& now) {
        for (size_t i = 0; i < NU; ++i) {
            while (received_[i] < sent_.size() && !(now < arrival(i))) {
                u_[i] = sent_[received_[i]][i];
                ++received_[i];
            }
        }
    }

    /** @brief The input held now. */
    [[nodiscard]] const ColVec<NU, T>& value() const { return u_; }

private:
    /** @brief When channel @p i receives its next command. */
    [[nodiscard]] Instant<T> arrival(size_t i) const {
        const Instant<T>& at = sent_at_[received_[i]];
        const T           offset = at.offset + delay_[i].fraction;
        return (offset < Ts_) ? Instant<T>{at.period + delay_[i].whole, offset} : Instant<T>{at.period + delay_[i].whole + 1, offset - Ts_};
    }

    damp::array<DelaySplit<T>, NU> delay_{};
    T                              Ts_{};
    std::vector<Instant<T>>        sent_at_{};
    std::vector<ColVec<NU, T>>     sent_{};
    damp::array<size_t, NU>        received_{}; // the commands each channel has received
    ColVec<NU, T>                  u_{};
};

} // namespace detail

/**
 * @brief Adapt a SISO `step(r, y)` controller for callables that want
 *        `u = f(y)` or `u = f(t, y)` (the older simulate* contracts).
 *
 * Holds a constant reference @p r. Models the usual digital-control SIL setup:
 * the same fixed-rate object that runs on target (`step(r, y)`) is exercised
 * on the host. Sample time is already baked into discrete controllers; @p Ts is
 * retained only as the plant ZOH period for the multi-rate simulator. A controller
 * in another precision than @p T (a deployed float law on a double plant) is stepped
 * in its own, the one its step returns: r and y are cast to it, and its command to T.
 *
 * @tparam C Controller type with `step(T, T) -> T` (e.g. PIDController)
 * @tparam T Scalar type
 */
template<typename C, typename T = double>
struct SisoReferenceAdapter {
    C* c{};
    T  r{T{0}};
    T  Ts{T{0}}; ///< Controller sample period (ZOH interval); not passed to step()

    ColVec<1, T> operator()(const ColVec<1, T>& y) const {
        using U = damp::remove_cvref_t<decltype(c->step(r, y[0]))>; // the law's scalar
        static_assert(damp::is_arithmetic_v<U>, "A SISO law's step(r, y) returns a number.");
        return ColVec<1, T>{static_cast<T>(c->step(static_cast<U>(r), static_cast<U>(y[0])))};
    }

    ColVec<1, T> operator()(T /*t*/, const ColVec<1, T>& y) const {
        return (*this)(y);
    }
};

/**
 * @brief Build a @ref SisoReferenceAdapter for a SISO `step(r, y)` controller
 */
template<typename C, typename T>
[[nodiscard]] constexpr SisoReferenceAdapter<std::remove_reference_t<C>, T>
siso_ref(C& c, T r, T Ts) {
    return SisoReferenceAdapter<std::remove_reference_t<C>, T>{&c, r, Ts};
}

/**
 * @brief Result of a closed-loop simulation
 *
 * @tparam NX Number of plant states
 * @tparam NU Number of control inputs
 * @tparam NY Number of plant outputs
 * @tparam T  Scalar type
 */
template<size_t NX, size_t NU, size_t NY, typename T = double>
struct [[nodiscard]] SimulationResult {
    std::vector<T>             t;             ///< Time points
    std::vector<ColVec<NX, T>> x;             ///< State history
    std::vector<ColVec<NY, T>> y;             ///< Output history
    std::vector<ColVec<NU, T>> u;             ///< Control input history: the input the plant received, after any InputDelay
    bool                       success{true}; ///< false when the run stopped before tf: a failed solve (nfev cap, min step, an implicit stage that did not converge) or invalid input (a period ≤ 0, an empty span, an option out of its range)

    // At each tick of a sampled simulation, whatever its log stride; empty in the others
    std::vector<T>             t_tick{};  ///< [s] When each tick read the plant
    std::vector<ColVec<NY, T>> reading{}; ///< What it read: y there, a sim::noisy map's noise included
    std::vector<ColVec<NU, T>> command{}; ///< What it returned, which reaches the plant an InputDelay later
    std::vector<Signal>        signals{}; ///< What it recorded (Recorder)
};

namespace detail {

/**
 * @brief The loop of every sampled simulation: ticks at t0 + k·Ts, each late by its jitter, their
 *        commands held from their arrival, and the plant integrated between one event and the next
 *
 * @p tick is (k, t, y) -> ColVec<NU, T>, run once per period. @p output is g(x) or g(x, u), u the
 * input held then: at a tick, the one held over the period that ends there, a command that arrives at
 * that instant included, as discretize's model with an InputDelay reads it. @p log runs
 * after each recorded sample, for what a run records beside its SimulationResult.
 *
 * @return The ticks run
 */
template<size_t NX, size_t NU, size_t NY, typename T, typename Plant, typename Output, typename Tick, typename Solver, typename Log, typename... Opts>
std::size_t run_sampled(
    SimulationResult<NX, NU, NY, T>& sim,
    Plant&                           plant,
    Output&                          output,
    Tick&&                           tick,
    const Solver&                    solver,
    T                                Ts,
    const ColVec<NX, T>&             x0,
    const damp::pair<T, T>&          t_span,
    Log&&                            log,
    const Opts&... opts
) {
    const auto timing = sampled_timing<NU, T>(Ts, t_span, opts...);
    if (!timing.valid) {
        sim.success = false;
        return 0;
    }
    const T           t0 = t_span.first;
    const T           tf = t_span.second;
    const std::size_t n_ticks = step_count(t0, tf, Ts); // tick k at t0 + k·Ts: no running-sum drift, no sliver tick at tf
    const auto        time_of = [&](const Instant<T>& at) { return damp::min(grid_time(t0, tf, Ts, at.period, n_ticks) + at.offset, tf); };
    const auto        rhs = timed_plant<NX, NU, T>(plant);
    HeldInput<NU, T>  held(timing.delay, Ts, timing.before);
    RandomSource      late(timing.seed);
    ColVec<NX, T>     x = x0;
    T                 now = t0;

    const auto record = [&](T t, const ColVec<NX, T>& at) {
        sim.t.push_back(t);
        sim.x.push_back(at);
        sim.y.push_back(measure_clean<NX, NU, T>(output, at, held.value()));
        sim.u.push_back(held.value());
        log();
    };
    // The plant from now to `until`, a segment per input held: false when a solve stopped short
    const auto advance = [&](const Instant<T>& until) {
        std::size_t steps = 0; // of this period, across the arrivals
        for (bool there = false; !there;) {
            const Instant<T> next = held.next_arrival(until);
            there = !(next < until);
            const T end = time_of(next);
            if (end > now) { // else an arrival within the time's rounding of the last event
                const auto f = [&](T t, const ColVec<NX, T>& at) { return rhs(t, at, held.value()); };
                const auto seg = solver.solve(f, x, {now, end});
                const bool last = !seg.success || !(end < time_of(until));
                for (std::size_t j = 1; j < seg.size(); ++j) { // seg[0] is the sample already recorded
                    ++steps;
                    if ((steps % timing.stride == 0) || (last && j + 1 == seg.size())) {
                        record(seg.t[j], seg.x[j]);
                    }
                }
                if (!seg.success) {
                    return false;
                }
                x = seg.x.back();
                now = end;
            }
            held.receive(next);
        }
        return true;
    };

    std::size_t k = 0;
    for (; k < n_ticks; ++k) {
        const Instant<T> at{k, (timing.jitter > T{0}) ? static_cast<T>(late.uniform(0.0, static_cast<double>(timing.jitter))) : T{0}};
        const T          t = time_of(at);
        if (!(t < tf)) {
            break; // late past the end, in a last period cut short
        }
        if (t > now && sim.t.empty()) {
            record(now, x); // the first tick is late: the plant starts without it
        }
        if (!advance(at)) {
            sim.success = false;
            return k;
        }
        const ColVec<NY, T> y = measure<NX, NU, T>(output, x, held.value());
        const ColVec<NU, T> u = tick(k, t, y);
        sim.t_tick.push_back(t);
        sim.reading.push_back(y);
        sim.command.push_back(u);
        held.send(at, u);
        held.receive(at); // without a delay, it is at the plant now
        if (sim.t.empty()) {
            record(t, x); // the initial sample, measured with the first command applied
        }
    }
    if (sim.t.empty()) {
        record(now, x); // no tick fired
    }
    sim.success = advance({n_ticks, T{0}});
    return k;
}

} // namespace detail

/**
 * @brief Simulate a nonlinear plant with a controller in closed loop
 *
 * The plant dynamics are dx/dt = plant(x, u) (a Dynamics, model_concepts.hpp) or
 * plant(t, x, u), the output is y = output(x), and the controller computes
 * u = controller(y). At each solver step, the controller output is computed
 * from the current output, then held constant for the duration of the
 * integration step (zero-order hold).
 *
 * @tparam Plant      Callable: (ColVec<NX,T> x, ColVec<NU,T> u) or (T t, ColVec<NX,T> x, ColVec<NU,T> u) -> ColVec<NX,T>
 * @tparam Output     Callable: (ColVec<NX,T> x) -> ColVec<NY,T>
 * @tparam Controller Callable: (ColVec<NY,T> y) -> ColVec<NU,T>
 * @tparam Solver     FixedStepSolver or AdaptiveStepSolver
 *
 * @param plant      Plant dynamics: dx/dt = plant(x, u) or plant(t, x, u)
 * @param output     Output function: y = output(x)
 * @param controller Controller: u = controller(y)
 * @param solver     ODE solver instance
 * @param x0         Initial state
 * @param t_span     Simulation time span {t0, tf}
 * @tparam NY Outputs: the rows of output(x0)
 * @tparam NU Inputs: the rows of controller(y)
 * @return SimulationResult with time, state, output, and input history
 */
template<
    size_t NX, typename T, typename Plant, typename Output, typename Controller, typename Solver, size_t NY = detail::result_rows<Output, ColVec<NX, T>>(),
    size_t NU = detail::law_rows<T, Controller, ColVec<NY, T>>>
SimulationResult<NX, NU, NY, T> simulate(
    Plant&&                 plant,
    Output&&                output,
    Controller&&            controller,
    const Solver&           solver,
    const ColVec<NX, T>&    x0,
    const damp::pair<T, T>& t_span
) {
    // Capture controller output so the plant closure can use it
    ColVec<NU, T> u_current{};

    // Wrap plant + controller into f(t, x) for the solver
    const auto rhs = detail::timed_plant<NX, NU, T>(plant);
    auto       f = [&](T t, const ColVec<NX, T>& x) -> ColVec<NX, T> {
        return rhs(t, x, u_current);
    };

    // Solve, but intercept each step to record outputs and update controller
    SimulationResult<NX, NU, NY, T> sim;

    // Compute initial output and control
    const ColVec<NY, T> y0 = output(x0);
    u_current = detail::to_command<NU, T>(detail::call_law<T>(controller, y0));

    // Record initial conditions
    sim.t.push_back(t_span.first);
    sim.x.push_back(x0);
    sim.y.push_back(y0);
    sim.u.push_back(u_current);

    // Create a copy of the solver so we can add a step callback
    auto sim_solver = solver;
    sim_solver.set_on_step([&](T t, const ColVec<NX, T>& x) {
        const ColVec<NY, T> y = output(x);
        u_current = detail::to_command<NU, T>(detail::call_law<T>(controller, y));

        sim.t.push_back(t);
        sim.x.push_back(x);
        sim.y.push_back(y);
        sim.u.push_back(u_current);
    });

    sim.success = sim_solver.solve(f, x0, t_span).success;
    return sim;
}

/**
 * @brief Simulate a continuous plant under a discrete (sampled) controller — multi-rate.
 *
 * The closed loop runs at two rates: the controller is evaluated once per control
 * period @p Ts and its output held (zero-order hold) while @p fine_solver
 * integrates the continuous plant across that period, recording every sub-step. So the
 * trajectory keeps full resolution between control updates (smooth, accurate continuous
 * response) even though the controller only ticks at @p Ts. This is the digital-control
 * pattern — a current loop or servo updating at @p Ts while the physical plant evolves
 * continuously — and it decouples the integration rate from the control rate, unlike
 * @ref simulate where the controller fires on every solver step.
 *
 * Without options a command takes effect the instant its tick reads y. A real one takes the tick's
 * run time, or the wait for the PWM's next period: `design::InputDelay{theta}` holds it back θ
 * seconds, any fraction of a period or several periods, up to N·Ts as in a design. The plant's
 * input is 0 until the first command arrives, or the `.u` of a `design::OperatingPoint{.x = {}, .u = {u_op}}`
 * given with the options: a SIL that starts at the point its law's design took passes that point,
 * and the plant stays at rest through the delay. The result keeps both signals: `command`, what the
 * law returned at each tick, and `u`, the input the plant received. The delay is the true plant's, so
 * it may differ from the one the law's design models, or be given to the simulation alone.
 * `design::TickJitter{.peak = 2e-6}` fires each tick late, and `design::LogStride{10}` records
 * every tenth sub-step.
 *
 * A law in float on a double plant needs no casts: the tick takes the reading as a
 * `ColVec<NY, float>` and returns the law's command as it is. A tick with a Recorder as its last
 * parameter records its internal signals by name.
 *
 * @tparam Plant      (ColVec\<NX\> x, ColVec\<NU\> u) or (T t, ColVec\<NX\> x, ColVec\<NU\> u) -> ColVec\<NX\>   (dx/dt)
 * @tparam Output     (ColVec\<NX\> x) -> ColVec\<NY\>, through sim::noisy for readings with noise
 * @tparam Controller (T t, ColVec\<NY\> y) or (T t, ColVec\<NY\> y, Recorder& record) -> ColVec\<NU\> or, for one input, a number   (held across each period)
 * @tparam Solver     a FixedStepSolver whose step is the (fine) integration step
 *
 * @param plant        Continuous plant dx/dt = f(x, u) (a Dynamics) or f(t, x, u)
 * @param output       Measurement map y = g(x)
 * @param controller   Sampled law u = c(t, y), held for each control period
 * @param fine_solver  Fixed-step continuous solver (sub-step within Ts)
 * @param Ts           Control period [s]
 * @param x0           Initial plant state
 * @param t_span       Integration interval {t0, tf}
 * @param opts         design::InputDelay, design::TickJitter, design::LogStride, and design::OperatingPoint, in any order, at most one of each kind
 * @tparam NY Outputs: the rows of output(x0)
 * @tparam NU Inputs: the rows of controller(t, y)
 */
template<
    size_t NX, typename T, typename Plant, typename Output, typename Controller, typename Solver, size_t NY = detail::result_rows<Output, ColVec<NX, T>>(),
    size_t NU = detail::tick_rows<T, Controller, T, ColVec<NY, T>>, typename... Opts>
SimulationResult<NX, NU, NY, T> simulate_sampled(
    Plant&&                 plant,
    Output&&                output,
    Controller&&            controller,
    const Solver&           fine_solver,
    T                       Ts,
    const ColVec<NX, T>&    x0,
    const damp::pair<T, T>& t_span,
    const Opts&... opts
) {
    SimulationResult<NX, NU, NY, T> sim;
    Recorder                        recorder;
    const auto                      tick = [&](std::size_t /*k*/, const T& t, const ColVec<NY, T>& y) {
        recorder.at(static_cast<double>(t));
        return detail::to_command<NU, T>(detail::call_tick<T>(controller, recorder, t, y));
    };
    detail::run_sampled(sim, plant, output, tick, fine_solver, Ts, x0, t_span, [] {}, opts...);
    sim.signals = recorder.take();
    return sim;
}

/**
 * @brief Simulate a nonlinear plant with state-feedback controller
 *
 * Convenience overload where the controller receives the full state x
 * rather than the output y. Output is computed for recording only.
 *
 * @param plant      dx/dt = plant(x, u) (a Dynamics) or plant(t, x, u)
 * @param output     y = output(x) — for recording only
 * @param controller u = controller(x) — state feedback
 * @param solver     ODE solver instance
 * @param x0         Initial state
 * @param t_span     {t0, tf}
 * @tparam NY Outputs: the rows of output(x0)
 * @tparam NU Inputs: the rows of controller(x0)
 */
template<
    size_t NX, typename T, typename Plant, typename Output, typename Controller, typename Solver, size_t NY = detail::result_rows<Output, ColVec<NX, T>>(),
    size_t NU = detail::law_rows<T, Controller, ColVec<NX, T>>>
SimulationResult<NX, NU, NY, T> simulate_state_feedback(
    Plant&&                 plant,
    Output&&                output,
    Controller&&            controller,
    const Solver&           solver,
    const ColVec<NX, T>&    x0,
    const damp::pair<T, T>& t_span
) {
    ColVec<NU, T> u_current{};

    const auto rhs = detail::timed_plant<NX, NU, T>(plant);
    auto       f = [&](T t, const ColVec<NX, T>& x) -> ColVec<NX, T> {
        return rhs(t, x, u_current);
    };

    SimulationResult<NX, NU, NY, T> sim;

    ColVec<NY, T> y0 = output(x0);
    u_current = detail::to_command<NU, T>(detail::call_law<T>(controller, x0));

    sim.t.push_back(t_span.first);
    sim.x.push_back(x0);
    sim.y.push_back(y0);
    sim.u.push_back(u_current);

    auto sim_solver = solver;
    sim_solver.set_on_step([&](T t, const ColVec<NX, T>& x) {
        ColVec<NY, T> y = output(x);
        u_current = detail::to_command<NU, T>(detail::call_law<T>(controller, x));

        sim.t.push_back(t);
        sim.x.push_back(x);
        sim.y.push_back(y);
        sim.u.push_back(u_current);
    });

    sim.success = sim_solver.solve(f, x0, t_span).success;

    return sim;
}

/**
 * @brief Simulate a continuous LTI system with a controller
 *
 * Uses StateSpace matrices (A, B, C, D) as the plant.
 * Plant output is y = Cx + Du with the ZOH control that was applied over the
 * step just completed; the controller then updates u for the next interval
 * (one fixed-point update closes direct feedthrough when D ≠ 0).
 *
 * @param sys        Continuous-time state-space system (Ts == 0)
 * @param controller u = controller(y)
 * @param solver     ODE solver
 * @param x0         Initial state
 * @param t_span     {t0, tf}
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Controller, typename Solver>
SimulationResult<NX, NU, NY, T> simulate_lti(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    Controller&&                             controller,
    const Solver&                            solver,
    const ColVec<NX, T>&                     x0,
    const damp::pair<T, T>&                  t_span
) {
    // Specialized path so y can include D·u (the generic simulate() output map
    // is y = f(x) only).
    ColVec<NU, T> u_current{};

    auto f = [&](T /*t*/, const ColVec<NX, T>& x) -> ColVec<NX, T> {
        return sys.A * x + sys.B * u_current;
    };

    SimulationResult<NX, NU, NY, T> sim;

    ColVec<NY, T> y0 = sys.C * x0 + sys.D * u_current;
    u_current = detail::to_command<NU, T>(detail::call_law<T>(controller, y0));
    y0 = sys.C * x0 + sys.D * u_current;

    sim.t.push_back(t_span.first);
    sim.x.push_back(x0);
    sim.y.push_back(y0);
    sim.u.push_back(u_current);

    auto sim_solver = solver;
    sim_solver.set_on_step([&](T t, const ColVec<NX, T>& x) {
        ColVec<NY, T> y = sys.C * x + sys.D * u_current;
        u_current = detail::to_command<NU, T>(detail::call_law<T>(controller, y));
        y = sys.C * x + sys.D * u_current;

        sim.t.push_back(t);
        sim.x.push_back(x);
        sim.y.push_back(y);
        sim.u.push_back(u_current);
    });

    sim.success = sim_solver.solve(f, x0, t_span).success;
    return sim;
}

/**
 * @brief SIL: continuous SISO LTI plant under a sampled SISO controller with constant reference
 *
 * Multi-rate digital-control pattern: controller ticks every @p Ts via
 * `step(r, y)` (ZOH on u); @p fine_solver integrates the plant between
 * ticks. Same controller object as on target — Design Is Deploy / gate-and-validate.
 *
 * The sampled measurement is y = Cx + D·u with the input held from the previous
 * period (zero before the first tick); recorded samples inside a period use
 * that period's u.
 *
 * A law in another precision than the plant, a `Law<kRes, float>` on a double plant, is stepped in
 * its own (@ref SisoReferenceAdapter).
 *
 * @param sys          Continuous plant (SISO: NU = NY = 1)
 * @param controller   Object with `step(T r, T y) -> T` (e.g. PIDController after discretize)
 * @param r            Constant reference
 * @param fine_solver  Fixed-step solver for plant substeps
 * @param Ts           Controller sample period [s] (ZOH interval)
 * @param x0           Initial state
 * @param t_span       {t0, tf}
 * @param opts         simulate_sampled's options: design::InputDelay, design::TickJitter, design::LogStride, and design::OperatingPoint
 */
template<size_t NX, size_t NW, size_t NV, typename T, typename Controller, typename Solver, typename... Opts>
SimulationResult<NX, 1, 1, T> simulate_lti_siso(
    const StateSpace<NX, 1, 1, T, NW, NV>& sys,
    Controller&                            controller,
    T                                      r,
    const Solver&                          fine_solver,
    T                                      Ts,
    const ColVec<NX, T>&                   x0,
    const damp::pair<T, T>&                t_span,
    const Opts&... opts
)
    requires requires(Controller& c, T a, T b) {
        { c.step(a, b) } -> std::convertible_to<T>;
    }
{
    auto plant = [&](T /*t*/, const ColVec<NX, T>& x, const ColVec<1, T>& u) -> ColVec<NX, T> {
        return sys.A * x + sys.B * u;
    };
    auto output = [&](const ColVec<NX, T>& x, const ColVec<1, T>& u) -> ColVec<1, T> {
        return ColVec<1, T>{sys.C * x + sys.D * u};
    };
    const auto adapted = siso_ref(controller, r, Ts);
    const auto tick = [&](std::size_t /*k*/, T t, const ColVec<1, T>& y) { return adapted(t, y); };

    SimulationResult<NX, 1, 1, T> sim;
    detail::run_sampled(sim, plant, output, tick, fine_solver, Ts, x0, t_span, [] {}, opts...);
    return sim;
}

/**
 * @brief Simulate a discrete-time nonlinear plant with a controller
 *
 * Steps a user-supplied discrete map x[k+1] = f(k, x[k], u[k]) directly — no ODE
 * solver, no continuous-time integration. This is the path for plants that are
 * natively discrete and nonlinear (a switching-model converter, a sampled-data
 * map, a difference equation identified from data), where the continuous
 * `simulate()` overloads don't apply.
 *
 * Timing matches `simulate_discrete()`: at each step the output is computed from
 * the current state, the controller produces u from that output, then the plant
 * map advances the state (zero-order hold on u across the step).
 *
 * @tparam NX Number of plant states (from x0)
 * @tparam NY Number of plant outputs: the rows of output(x0)
 * @tparam NU Number of control inputs: the rows of controller(y)
 * @tparam Plant      Callable: (size_t k, ColVec<NX,T> x, ColVec<NU,T> u) -> ColVec<NX,T>  (returns x[k+1])
 * @tparam Output     Callable: (ColVec<NX,T> x) -> ColVec<NY,T>
 * @tparam Controller Callable: (ColVec<NY,T> y) -> ColVec<NU,T>
 *
 * @param plant      Discrete dynamics: x[k+1] = plant(k, x, u)
 * @param output     Output map: y = output(x)
 * @param controller Controller: u = controller(y)
 * @param x0         Initial state
 * @param Ts         Sample time [s] — used only to populate the time vector
 * @param n_steps    Number of steps to simulate
 * @return SimulationResult with time, state, output, and input history (n_steps + 1 samples)
 */
template<
    size_t NX, typename T, typename Plant, typename Output, typename Controller, size_t NY = detail::result_rows<Output, ColVec<NX, T>>(),
    size_t NU = detail::law_rows<T, Controller, ColVec<NY, T>>>
SimulationResult<NX, NU, NY, T> simulate_discrete_nonlinear(
    Plant&&              plant,
    Output&&             output,
    Controller&&         controller,
    const ColVec<NX, T>& x0,
    T                    Ts,
    size_t               n_steps
) {
    SimulationResult<NX, NU, NY, T> sim;
    if (!damp::finite_positive(Ts)) {
        sim.success = false; // no sample time
        return sim;
    }
    sim.t.reserve(n_steps + 1);
    sim.x.reserve(n_steps + 1);
    sim.y.reserve(n_steps + 1);
    sim.u.reserve(n_steps + 1);

    ColVec<NX, T> x = x0;

    for (size_t k = 0; k <= n_steps; ++k) {
        const ColVec<NY, T> y = output(x);
        const ColVec<NU, T> u = detail::to_command<NU, T>(detail::call_law<T>(controller, y));

        sim.t.push_back(static_cast<T>(k) * Ts);
        sim.x.push_back(x);
        sim.y.push_back(y);
        sim.u.push_back(u);

        if (k < n_steps) {
            x = plant(k, x, u); // x[k+1] = f(k, x[k], u[k])
        }
    }

    return sim;
}

/**
 * @brief Simulate a discrete-time system with a controller
 *
 * Steps the discrete system x_{k+1} = Ax_k + Bu_k with u_k = controller(y_k)
 * and plant output y_k = Cx_k + Du_k. When D ≠ 0 the controller is evaluated
 * once with the held previous u (zero at k = 0), then y is recomputed with the
 * new u so recorded outputs include direct feedthrough.
 *
 * @param sys        Discrete-time state-space system (Ts > 0)
 * @param controller u = controller(y)
 * @param x0         Initial state
 * @param n_steps    Number of time steps to simulate
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Controller>
SimulationResult<NX, NU, NY, T> simulate_discrete(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    Controller&&                             controller,
    const ColVec<NX, T>&                     x0,
    size_t                                   n_steps
) {
    SimulationResult<NX, NU, NY, T> sim;
    if (!sys.is_discrete() && !sys.is_continuous()) {
        sim.success = false; // no time domain: no time labels
        return sim;
    }
    sim.t.reserve(n_steps + 1);
    sim.x.reserve(n_steps + 1);
    sim.y.reserve(n_steps + 1);
    sim.u.reserve(n_steps + 1);

    ColVec<NX, T> x = x0;
    ColVec<NU, T> u{};

    for (size_t k = 0; k <= n_steps; ++k) {
        ColVec<NY, T> y = sys.C * x + sys.D * u;
        u = detail::to_command<NU, T>(detail::call_law<T>(controller, y));
        y = sys.C * x + sys.D * u;

        sim.t.push_back(static_cast<T>(k) * sys.Ts);
        sim.x.push_back(x);
        sim.y.push_back(y);
        sim.u.push_back(u);

        if (k < n_steps) {
            x = sys.A * x + sys.B * u;
        }
    }

    return sim;
}

} // namespace damp::sim
