// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_estimator_contract.cpp
 * @brief The estimators' contract, checked on every combination of a family's options: the
 *        counterpart of test_contract.cpp's SISO laws, run on the estimates
 *
 * Each estimator family has variants that multiply: three stores (`Law<kRes, T>`, `::Tunable`, and
 * `::Dense`), about an operating point or not, with a disturbance model or not, an InputDelay, an
 * InitialEstimate, and a DisturbanceLimits. A review finds its bugs where two of them meet, so each
 * family here runs a table of designs, one line per case, that meets every pair of the option axes
 * (or each level of each, where a family's designs cost more to compile), and every case runs on
 * every store of its design, in float and in double.
 *
 * What each case checks, where the family has it:
 * 1. A fresh runtime's estimate is the InitialEstimate, absolute, else the point, else 0.
 * 2. After ticks with readings, `reset()` gives what a fresh runtime gives, and a law's `reset()`
 *    does so for its filter.
 * 3. `reset(x0)` and then `reset()` return to the design's start, not to x0.
 * 4. `set_operating_point(op)` keeps the estimate and the limits absolute, and the start where it
 *    was an InitialEstimate; without one the start is the new point.
 * 5. `set_gains(res)` refused changes nothing observable; accepted, it installs the redesign's start
 *    and point, on `::Dense` and `::Tunable` alike.
 * 6. A scalar conversion (a design's `.as<float>()`, a runtime in another scalar, a `Law` copied
 *    onto `::Dense`) carries the estimate and the start.
 * 7. A NaN reading, from its bits at run time, is refused: the estimate stays and `valid()` too.
 * 8. The stores of one design give the same estimates to a few ulps on the same inputs, every input
 *    handed over through a volatile as a sensor's is.
 * 9. Pay for use: a store with an option left out is no larger than with it.
 * 10. A setter of the state, the covariance, or the start (`set_state`, `reset(x0)`, `reset(x0, P0)`)
 *    returns false for a NaN, an Inf, or a P₀ that is not a covariance, and the runtime then runs on as a
 *    twin left alone does, its last_status() included. An MHE that is not valid() refuses them all. Its
 *    P₀ is tested in tests/test_mhe_arrival.cpp.
 *
 * 11. Every store ticks under constant evaluation (AGENTS.md, Tenets), and 8 holds there.
 *
 * A table of design::kalman or design::observer (design::schedule) runs as its first point's filter
 * until a set_schedule, and takes the contract as one: it has no set_gains(res) of a point (its
 * gains are the table's), and its Law's live filter is on members, so its point moves.
 *
 * Where a family has no such function, its case asserts that (Redesigns, MovesPoint, CopiesOnto),
 * so a property is skipped only where the family lacks it, never by a typo: the KalmanFilter takes
 * no set_gains(res); the LQ laws and an MPC have no copy in another scalar or
 * onto ::Dense, and an MHE none in another scalar, so their conversion is the design's `.as<T>()`.
 *
 * The KalmanFilter runs once more as a time-varying filter, each predict given the period's own Φ on
 * every state of the filter: the same properties, and a Φ with a NaN refused as a reading is. Its
 * table has no point, about which that predict is absent.
 *
 * No store's flags are spelled here: every type is deduced from its design (`Law<kRes, T>`,
 * `::Tunable`, `::Dense`, `KalmanFilter kf{res}`).
 *
 * The ExtendedKalmanFilter and the UnscentedKalmanFilter are built from a model, x0, and P0, with
 * no design: one store, no option, no point, and no redesign. Their table meets a continuous model
 * (stepped by RK4) and a discrete one (DiscreteModel), a reading with a residual(y, y_hat) and one
 * without, and an InnovationGate and none, every combination. Each case checks 1, 2, 3, and 7, bit
 * for bit against a fresh copy, asserts that the filter has no copy in another scalar (6), and
 * checks that a P0 that is not a covariance leaves it not valid(), after reset() too, until a
 * reset(x0, P0) with one that is.
 *
 * The SerialArmPoseFilter is built from its design and the joints' start, on one store with its
 * parts deduced. Its table meets a LinkAttitude, a LinkLevels, and IMUMounts, each or none, on an arm of
 * revolute joints and on one with a prismatic joint. Each case checks 1, 2, 3, and 6 on the joints,
 * P, the rates, and the attitude filter's state, 7 on a gyro, a dt, a joint's reading, and a
 * position, that a refused setter changes nothing, that an InnovationGate that passes a reading
 * changes nothing either and one that rejects it leaves the estimate, and that joints that are not finite leave it not
 * valid(), after reset() too, until a reset with ones that are. 9 is checked with the other families'. Three do not apply: it takes no
 * operating point (4), since its joints' rates come from the gyros and not from a model's
 * linearization, no set_gains(res) (5), since it computes its gains on the tick, and it has one
 * store (8).
 * The error-state filters, the ESO, the StateVariableFilter, and the EncoderTracker have no table: 10
 * alone is checked on them here. The PlantParameterEstimator's contract is in
 * tests/test_parameter_estimator.cpp. It takes no operating point (4), as its model is the plant itself, and no
 * set_gains(res) (5), as the filter it runs on takes none. The motor pack's FluxObserver's is in tests/test_flux_observer.cpp.
 */

#include <cstddef>
#include <iterator>
#include <tuple>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/scheduled.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/encoder/tracker.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/innovation_gate.hpp"
#include "damp/estimation/ins_eskf.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/kalman_filter.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/estimation/sensor_fusion.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/identification/state_variable_filter.hpp"
#include "damp/kinematics/serial_arm.hpp"
#include "damp/kinematics/serial_arm_pose.hpp"
#include "damp/law.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/model_concepts.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

// ---------------------------------------------------------------------------------------------
// The plant, the options, and the axes
// ---------------------------------------------------------------------------------------------

constexpr double kTs = 0.01;

// A cart, x = [position, speed], read in position: test_operating_point_design.cpp's.
constexpr StateSpace          kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::KalmanNoise kNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 1e-4};
constexpr design::LQRCost     kWeights{.Q = Matrix{{4.0, 0.0}, {0.0, 0.5}}, .R = 0.2};
constexpr design::MPCCost     kCost{.Qy = 10.0, .Rdu = 0.5, .Ru = 0.05};

constexpr design::InputDisturbance  kLoad{.walk = 1e-2};
constexpr design::InputDelay<1>     kDelay{0.005}; // half a period: one delay state, after the plant's
constexpr design::DisturbanceLimits kBox{.lower = {-0.5}, .upper = {0.5}};
constexpr design::IntegralAction    kIntegral{.Q = 20.0}; // named: inside a template clang deduces nothing from .Q (llvm/llvm-project#114870)

/** @brief The options of one design: each axis on or off. A box needs a disturbance model. */
struct Axes {
    bool point = false; ///< About a point far from 0 (x_op = 4096), where float resolves 4.9e-4
    bool load = false;  ///< An InputDisturbance, d̂ after the model's states
    bool delay = false; ///< An InputDelay, one delay state per input
    bool start = false; ///< An InitialEstimate
    bool box = false;   ///< A DisturbanceLimits
};

// The tables, one line per case. kPairwise meets every pair of the five axes at each of its four
// levels (a box only with a disturbance model). kCovering, for a family whose designs cost more to
// compile, has each axis on in one row and off in another.
// Each row is {point, load, delay, start, box}.
constexpr Axes kPairwise[] = {
    {false, false, false, false, false},
    {true, true, false, false, true},
    {true, false, true, false, false},
    {true, false, false, true, false},
    {false, true, true, false, true},
    {false, true, false, true, true},
    {false, false, true, true, false},
    {true, true, true, true, false},
};
constexpr Axes kCovering[] = {
    {false, false, false, false, false},
    {true, true, false, false, true},
    {false, false, true, true, false},
    {true, true, true, true, false},
};
// A predict with its own Φ is absent about a point: every pair of the other axes.
constexpr Axes kPointless[] = {
    {false, false, false, false, false},
    {false, true, true, false, true},
    {false, true, false, true, true},
    {false, false, true, true, false},
    {false, true, true, true, false},
};
// An LQGI has no disturbance model on a plant with one output: its integrator and d̂ would remove
// the same offset (design::detail::target_design refuses it). Each other axis on in one row and off
// in another.
constexpr Axes kUnloaded[] = {
    {false, false, false, false, false},
    {true, false, true, false, false},
    {true, false, false, true, false},
    {false, false, true, true, false},
};

/** @brief Whether every option of @p a is among @p b's. */
constexpr bool within(const Axes& a, const Axes& b) {
    return (!a.point || b.point) && (!a.load || b.load) && (!a.delay || b.delay) && (!a.start || b.start) && (!a.box || b.box);
}

template<Axes A>
inline constexpr size_t kStates = 2 + (A.delay ? 1 : 0); ///< The model's states, an input's delay state after the plant's
template<Axes A>
inline constexpr size_t kLoads = A.load ? 1 : 0; ///< The disturbance states

/** @brief The point, far from 0; @p s moves it, for a redesign or a point set at run time. */
constexpr design::OperatingPoint<2, 1, 1, double> far_point(double s) {
    return {.x = {4096.0 + (8.0 * s), 0.0}, .u = {2.0 + (0.5 * s)}, .y = {4096.0 + (8.0 * s)}};
}

/** @brief The InitialEstimate, absolute, with @p ND entries of d̂₀ after the model's states (an MHE's); @p s moves it. */
template<Axes A, size_t ND>
constexpr auto initial_estimate(double s) {
    design::InitialEstimate<kStates<A> + ND, double> ie{};
    ie.values[0] = (A.point ? 4096.0 : 0.0) + 0.25 + s;
    ie.values[1] = -0.5;
    if constexpr (A.delay) {
        ie.values[2] = (A.point ? 2.0 : 0.0) + 0.125 + s; // an input, about the point's u
    }
    if constexpr (ND > 0) {
        ie.values[kStates<A>] = 0.0625;
    }
    return ie;
}

/**
 * @brief Calls @p f with the options of @p A, in a fixed order; @p s moves the point and the start
 *        of a redesign of the same shape. @p NDStart is 1 where the InitialEstimate carries d̂₀.
 */
template<Axes A, size_t NDStart, typename F>
constexpr auto with_axes(double s, F f) {
    const auto boxed = [&](auto... os) {
        if constexpr (A.box) {
            return f(os..., kBox);
        } else {
            return f(os...);
        }
    };
    const auto started = [&](auto... os) {
        if constexpr (A.start) {
            return boxed(os..., initial_estimate<A, (A.load ? NDStart : 0)>(s));
        } else {
            return boxed(os...);
        }
    };
    const auto delayed = [&](auto... os) {
        if constexpr (A.delay) {
            return started(os..., kDelay);
        } else {
            return started(os...);
        }
    };
    const auto loaded = [&](auto... os) {
        if constexpr (A.load) {
            return delayed(os..., kLoad);
        } else {
            return delayed(os...);
        }
    };
    if constexpr (A.point) {
        return loaded(far_point(s));
    } else {
        return loaded();
    }
}

/** @brief Error poles in the s-plane, one per state of the plant and of the disturbance model: a delay state takes its own at 0. */
template<size_t N>
constexpr design::ObserverPoles<N, double> error_poles() {
    design::ObserverPoles<N, double> p{};
    for (size_t i = 0; i < N; ++i) {
        p.poles[i] = damp::complex<double>(-20.0 - (5.0 * static_cast<double>(i)), 0.0);
    }
    return p;
}

// ---------------------------------------------------------------------------------------------
// The designs, each a function of the shift s: s = 0 the case's `constexpr` design, s = 1 a
// redesign of the same shape made at run time
// ---------------------------------------------------------------------------------------------

enum class Spec { kalman,
                  poles,
                  gain };

template<Axes A>
constexpr auto kalman_design(double s) {
    return with_axes<A, 0>(s, [](auto... os) { return design::kalman(kCart, kTs, kNoise, os...); });
}
template<Axes A>
inline constexpr auto kKalman = kalman_design<A>(0.0);

template<Axes A, Spec S>
constexpr auto observer_design(double s) {
    if constexpr (S == Spec::kalman) {
        return kalman_design<A>(s);
    } else if constexpr (S == Spec::poles) {
        return with_axes<A, 0>(s, [](auto... os) { return design::observer(kCart, kTs, error_poles<2 + kLoads<A>>(), os...); });
    } else {
        return with_axes<A, 0>(s, [](auto... os) { return design::observer(kCart, kTs, design::ObserverGain{.M = kKalman<A>.M}, os...); });
    }
}
template<Axes A, Spec S>
inline constexpr auto kObserver = observer_design<A, S>(0.0);

/** @brief The cart whose input gain grows with the scheduling variable @p p: a table's plant at p. */
constexpr auto cart_at(double p) {
    StateSpace c = kCart;
    c.B(1, 0) = 1.0 + p;
    return c;
}

/** @brief A table over p in {0, 1} of the case's design on the cart at p: the same options, point, and start at both points. */
template<Axes A, Spec S>
constexpr auto table_design() {
    return design::schedule({0.0, 1.0}, [](double p) {
        if constexpr (S == Spec::kalman) {
            return with_axes<A, 0>(0.0, [p](auto... os) { return design::kalman(cart_at(p), kTs, kNoise, os...); });
        } else {
            return with_axes<A, 0>(0.0, [p](auto... os) { return design::observer(cart_at(p), kTs, error_poles<2 + kLoads<A>>(), os...); });
        }
    });
}
template<Axes A, Spec S>
inline constexpr auto kTable = table_design<A, S>();

template<Axes A>
constexpr auto mhe_design(double s) {
    return with_axes<A, 1>(s, [](auto... os) { return design::mhe<3>(kCart, kTs, kNoise, os...); });
}
template<Axes A>
inline constexpr auto kMhe = mhe_design<A>(0.0);

/** @brief The same estimator from a covariance: a RecursiveArrival, and its InitialCovariance. */
template<Axes A>
constexpr auto recursive_mhe_design(double s) {
    return with_axes<A, 1>(s, [](auto... os) {
        const design::InitialCovariance start{.P0 = 0.25 * Matrix<kStates<A> + kLoads<A>, kStates<A> + kLoads<A>>::identity()};
        return design::mhe<3>(kCart, kTs, kNoise, design::RecursiveArrival{}, start, os...);
    });
}
template<Axes A>
inline constexpr auto kRecursiveMhe = recursive_mhe_design<A>(0.0);

/** @brief The same estimator behind a gate that the case's readings pass. */
template<Axes A>
constexpr auto gated_mhe_design(double s) {
    return with_axes<A, 1>(s, [](auto... os) {
        const design::InitialCovariance start{.P0 = 0.25 * Matrix<kStates<A> + kLoads<A>, kStates<A> + kLoads<A>>::identity()};
        return design::mhe<3>(kCart, kTs, kNoise, design::RecursiveArrival{}, design::InnovationGate{.max_nis = 1e9}, start, os...);
    });
}
template<Axes A>
inline constexpr auto kGatedMhe = gated_mhe_design<A>(0.0);

enum class LawKind { lqg,
                     lqgi,
                     mpc };

template<Axes A, LawKind L>
constexpr auto law_design(double s) {
    if constexpr (L == LawKind::lqg) {
        return with_axes<A, 0>(s, [](auto... os) { return design::state_feedback(kCart, kTs, kWeights, kNoise, os...); });
    } else if constexpr (L == LawKind::lqgi) {
        return with_axes<A, 0>(s, [](auto... os) { return design::state_feedback(kCart, kTs, kWeights, kNoise, kIntegral, os...); });
    } else {
        return with_axes<A, 0>(s, [](auto... os) { return design::mpc<8, 2>(kCart, kTs, kCost, kNoise, os...); });
    }
}
template<Axes A, LawKind L>
inline constexpr auto kLaw = law_design<A, L>(0.0);

// ---------------------------------------------------------------------------------------------
// The cases: a family's design and its stores, named from the design alone
// ---------------------------------------------------------------------------------------------

/** @brief @p v as a sensor or an actuator hands it over: read back from memory the compiler cannot see through (at run time; a constant evaluation takes @p v). */
template<typename T>
constexpr T handed_over(T v) {
    if (damp::is_constant_evaluated()) {
        return v;
    }
    volatile T held = v;
    return held;
}

/** @brief A store that installs a redesign @p R with set_gains(res). */
template<typename E, typename R>
concept Redesigns = requires(E& e, const R& r) { e.set_gains(r); };

/** @brief A store whose point moves at run time, set_operating_point(op). */
template<typename E>
concept MovesPoint = requires(E& e) { e.set_operating_point(far_point(1.0)); };

/** @brief A store copied onto @p To, another store or scalar. */
template<typename To, typename E>
concept CopiesOnto = damp::is_constructible_v<To, const E&> && !damp::is_same_v<To, E>;

/**
 * @brief What every case of a family shares: its axes, and the d̂₀ entries of its InitialEstimate.
 */
template<Axes A, size_t StartLoads>
struct CaseBase {
    static constexpr Axes   axes = A;
    static constexpr size_t start_loads = StartLoads; ///< d̂₀ entries in the InitialEstimate (an MHE's)
};

/** @brief A FixedGainObserver of design::kalman or design::observer: Law, ::Tunable, and ::Dense. */
template<Spec S>
struct Observer {
    template<Axes A>
    struct Case : CaseBase<A, 0> {
        template<typename T>
        using Deployed = Law<kObserver<A, S>, T>;
        static constexpr size_t sizes[] = {sizeof(Deployed<float>), sizeof(typename Deployed<float>::Tunable), sizeof(typename Deployed<float>::Dense)};
        static auto             make(double s) { return observer_design<A, S>(s); }
        using Redesign = decltype(make(0.0));
        static_assert(Redesigns<typename Deployed<float>::Tunable, Redesign> && Redesigns<typename Deployed<float>::Dense, Redesign> && !Redesigns<Deployed<float>, Redesign>);
        static_assert(MovesPoint<typename Deployed<float>::Tunable> == A.point && MovesPoint<typename Deployed<float>::Dense> == A.point && !MovesPoint<Deployed<float>>);
        static_assert(CopiesOnto<typename Deployed<float>::Dense, Deployed<float>> && CopiesOnto<typename Deployed<float>::Dense, typename Deployed<double>::Dense>);
        template<typename T>
        static constexpr void with_stores(auto&& run) {
            Deployed<T>                   law;
            typename Deployed<T>::Tunable tunable;
            typename Deployed<T>::Dense   dense{damp::as<T>(kObserver<A, S>)};
            run(law, tunable, dense);
        }
    };
};

/**
 * @brief A table of design::kalman or design::observer, Scheduled: Law, ::Tunable, and ::Dense, at
 *        the table's first point. Its gains come from the table, so it takes no redesign of a point,
 *        and its Law's live filter is on members, whose point moves.
 */
template<Spec S>
struct Table {
    template<Axes A>
    struct Case : CaseBase<A, 0> {
        template<typename T>
        using Deployed = Law<kTable<A, S>, T>;
        static constexpr size_t sizes[] = {sizeof(Deployed<float>), sizeof(typename Deployed<float>::Tunable), sizeof(typename Deployed<float>::Dense)};
        static auto             make(double s) { return observer_design<A, S>(s); }
        using Redesign = decltype(make(0.0));
        static_assert(!Redesigns<typename Deployed<float>::Tunable, Redesign> && !Redesigns<typename Deployed<float>::Dense, Redesign> && !Redesigns<Deployed<float>, Redesign>);
        static_assert(MovesPoint<typename Deployed<float>::Tunable> == A.point && MovesPoint<typename Deployed<float>::Dense> == A.point && MovesPoint<Deployed<float>> == A.point);
        template<typename T>
        static constexpr void with_stores(auto&& run) {
            Deployed<T>                   law;
            typename Deployed<T>::Tunable tunable;
            typename Deployed<T>::Dense   dense{damp::as<T>(kTable<A, S>)};
            run(law, tunable, dense);
        }
    };
};

/** @brief The recursive KalmanFilter of design::kalman: Law<kRes, T>::Recursive, and KalmanFilter kf{res}. */
struct Recursive {
    template<Axes A>
    struct Case : CaseBase<A, 0> {
        template<typename T>
        using Deployed = Law<kKalman<A>, T>;
        template<typename T>
        using Members = decltype(KalmanFilter{damp::as<T>(kKalman<A>)});
        static constexpr size_t sizes[] = {sizeof(typename Deployed<float>::Recursive), sizeof(Members<float>)};
        static auto             make(double s) { return kalman_design<A>(s); }
        static_assert(MovesPoint<Members<float>> == A.point && !MovesPoint<typename Deployed<float>::Recursive>);
        static_assert(CopiesOnto<Members<float>, Members<double>>);
        template<typename T>
        static constexpr void with_stores(auto&& run) {
            typename Deployed<T>::Recursive on_constants;
            KalmanFilter                    on_members{damp::as<T>(kKalman<A>)};
            run(on_constants, on_members);
        }
    };
};

/** @brief A filter that takes a period's own transition @p Phi. */
template<typename E, typename Phi>
concept TakesTransition = requires(E& e, const Phi& phi) { e.predict({}, phi); };

/** @brief The recursive KalmanFilter ticked with a period's own Φ: the cart with a drag that changes every tick. */
struct TimeVarying {
    template<Axes A>
    struct Case : Recursive::Case<A> {
        using Base = Recursive::Case<A>;
        static_assert(!A.point);
        /** @brief Φ of period @p k on every state of the filter: the design's, its speed's row scaled. */
        template<typename T>
        static constexpr auto transition(int k) {
            auto    Phi = damp::as<T>(kKalman<A>.sys.A);
            const T decay = handed_over(static_cast<T>(1.0 - (0.02 * static_cast<double>(k % 3))));
            for (size_t j = 0; j < Phi.cols(); ++j) {
                Phi(1, j) *= decay;
            }
            return Phi;
        }
        using Phi = decltype(transition<float>(0));
        static_assert(TakesTransition<typename Base::template Members<float>, Phi> && TakesTransition<typename Base::template Deployed<float>::Recursive, Phi>);
    };
};
static_assert(!TakesTransition<Recursive::Case<Axes{.point = true}>::Members<float>, Matrix<2, 2, float>>);
static_assert(!TakesTransition<Recursive::Case<Axes{.point = true}>::Deployed<float>::Recursive, Matrix<2, 2, float>>);

/** @brief The MHE of design::mhe: its Law, its ::Tunable, and ::Dense. */
struct Horizon {
    template<Axes A>
    struct Case : CaseBase<A, kLoads<A>> {
        template<typename T>
        using Deployed = Law<kMhe<A>, T>;
        static constexpr size_t sizes[] = {sizeof(Deployed<float>), sizeof(typename Deployed<float>::Tunable), sizeof(typename Deployed<float>::Dense)};
        static auto             make(double s) { return mhe_design<A>(s); }
        using Redesign = decltype(make(0.0));
        static_assert(Redesigns<typename Deployed<float>::Tunable, Redesign> && Redesigns<typename Deployed<float>::Dense, Redesign> && !Redesigns<Deployed<float>, Redesign>);
        static_assert(MovesPoint<Deployed<float>> == A.point && MovesPoint<typename Deployed<float>::Dense> == A.point);
        template<typename T>
        static constexpr void with_stores(auto&& run) {
            Deployed<T>                   law;
            typename Deployed<T>::Tunable tunable;
            typename Deployed<T>::Dense   dense{damp::as<T>(kMhe<A>)};
            run(law, tunable, dense);
        }
    };
};

/** @brief The MHE of design::mhe with a RecursiveArrival and an InitialCovariance: its Law, its ::Tunable, and ::Dense. */
struct RecursiveHorizon {
    template<Axes A>
    struct Case : CaseBase<A, kLoads<A>> {
        template<typename T>
        using Deployed = Law<kRecursiveMhe<A>, T>;
        static constexpr size_t sizes[] = {sizeof(Deployed<float>), sizeof(typename Deployed<float>::Tunable), sizeof(typename Deployed<float>::Dense)};
        static auto             make(double s) { return recursive_mhe_design<A>(s); }
        using Redesign = decltype(make(0.0));
        static_assert(Redesigns<typename Deployed<float>::Tunable, Redesign> && Redesigns<typename Deployed<float>::Dense, Redesign> && !Redesigns<Deployed<float>, Redesign>);
        static_assert(MovesPoint<Deployed<float>> == A.point && MovesPoint<typename Deployed<float>::Dense> == A.point);
        template<typename T>
        static constexpr void with_stores(auto&& run) {
            Deployed<T>                   law;
            typename Deployed<T>::Tunable tunable;
            typename Deployed<T>::Dense   dense{damp::as<T>(kRecursiveMhe<A>)};
            run(law, tunable, dense);
        }
    };
};

/** @brief The MHE of design::mhe behind an InnovationGate: its Law, its ::Tunable, and ::Dense. */
struct GatedHorizon {
    template<Axes A>
    struct Case : CaseBase<A, kLoads<A>> {
        template<typename T>
        using Deployed = Law<kGatedMhe<A>, T>;
        static constexpr size_t sizes[] = {sizeof(Deployed<float>), sizeof(typename Deployed<float>::Tunable), sizeof(typename Deployed<float>::Dense)};
        static auto             make(double s) { return gated_mhe_design<A>(s); }
        using Redesign = decltype(make(0.0));
        static_assert(Redesigns<typename Deployed<float>::Tunable, Redesign> && Redesigns<typename Deployed<float>::Dense, Redesign> && !Redesigns<Deployed<float>, Redesign>);
        static_assert(MovesPoint<Deployed<float>> == A.point && MovesPoint<typename Deployed<float>::Dense> == A.point);
        template<typename T>
        static constexpr void with_stores(auto&& run) {
            Deployed<T>                   law;
            typename Deployed<T>::Tunable tunable;
            typename Deployed<T>::Dense   dense{damp::as<T>(kGatedMhe<A>)};
            run(law, tunable, dense);
        }
    };
};

/** @brief The filter of an LQG, an LQGI, or an MPC, reached through the law: Law, ::Tunable, and ::Dense. */
template<LawKind L>
struct Loop {
    template<Axes A>
    struct Case : CaseBase<A, 0> {
        template<typename T>
        using Deployed = Law<kLaw<A, L>, T>;
        static constexpr size_t sizes[] = {sizeof(Deployed<float>), sizeof(typename Deployed<float>::Tunable), sizeof(typename Deployed<float>::Dense)};
        static auto             make(double s) { return law_design<A, L>(s); }
        using Redesign = decltype(make(0.0));
        static_assert(Redesigns<typename Deployed<float>::Tunable, Redesign> && Redesigns<typename Deployed<float>::Dense, Redesign> && !Redesigns<Deployed<float>, Redesign>);
        static_assert(MovesPoint<typename Deployed<float>::Tunable> == A.point && MovesPoint<typename Deployed<float>::Dense> == A.point && !MovesPoint<Deployed<float>>);
        template<typename T>
        static constexpr void with_stores(auto&& run) {
            Deployed<T>                   law;
            typename Deployed<T>::Tunable tunable;
            typename Deployed<T>::Dense   dense{damp::as<T>(kLaw<A, L>)};
            run(law, tunable, dense);
        }
    };
};

/** @brief The cases of family @p F, one per row of @p Rows. */
template<typename F, const auto& Rows, size_t... I>
auto cases_of_rows(damp::index_sequence<I...>) -> std::tuple<typename F::template Case<Rows[I]>...>;
template<typename F, const auto& Rows>
using cases_of = decltype(cases_of_rows<F, Rows>(damp::make_index_sequence<sizeof(Rows) / sizeof(Rows[0])>{}));


// ---------------------------------------------------------------------------------------------
// What a runtime reports, the same on every family
// ---------------------------------------------------------------------------------------------

template<typename E>
concept IsLaw = requires(E& e) { e.estimator; };

/** @brief The start the case's design gives, absolute: x̂₀, else the point on the model, else 0. */
template<typename C, typename T>
ColVec<kStates<C::axes>, T> start_of(double s, double point_shift) {
    constexpr Axes        A = C::axes;
    ColVec<kStates<A>, T> x{};
    if constexpr (A.start) {
        const auto ie = initial_estimate<A, C::start_loads>(s);
        for (size_t i = 0; i < kStates<A>; ++i) {
            x(i) = static_cast<T>(ie.values[i]);
        }
    } else if constexpr (A.point) {
        const auto p = far_point(point_shift);
        x(0) = static_cast<T>(p.x(0));
        x(1) = static_cast<T>(p.x(1));
        if constexpr (A.delay) {
            x(2) = static_cast<T>(p.u(0)); // a delay state holds an input: the point's u
        }
    }
    return x;
}

/** @brief d̂'s start: an MHE's InitialEstimate gives it, every other family starts it from 0. */
template<typename C, typename T>
ColVec<kLoads<C::axes>, T> disturbance_start() {
    ColVec<kLoads<C::axes>, T> d{};
    if constexpr (C::axes.start && C::start_loads > 0) {
        d(0) = static_cast<T>(0.0625);
    }
    return d;
}

/** @brief The estimate of the model's states, absolute: a law's is its filter's, the delay states after the plant's. */
template<typename T, typename E>
constexpr auto estimate_of(const E& e) {
    if constexpr (IsLaw<E>) {
        return e.estimator.state_estimate();
    } else {
        return e.state_estimate();
    }
}

/** @brief The estimate of the disturbance as a vector, with no entries without a disturbance model. */
template<typename T, typename E>
constexpr auto disturbance_of(const E& e) {
    if constexpr (IsLaw<E>) {
        return ColVec{e.estimator.disturbance_estimate()};
    } else {
        return ColVec{e.disturbance_estimate()};
    }
}

template<typename E>
auto box_of(const E& e) {
    return detail::Access::limits(e).disturbance;
}

template<typename B>
bool same_box(const B& a, const B& b) {
    return a.lower == b.lower && a.upper == b.upper;
}

/** @brief The point a case's runtime ticks about, as plain numbers: 0 without one. */
template<typename C>
constexpr design::OperatingPoint<2, 1, 1, double> ticked_point() {
    if constexpr (C::axes.point) {
        return far_point(0.0);
    } else {
        return {.x = {0.0, 0.0}, .u = {0.0}, .y = {0.0}};
    }
}

/**
 * @brief One tick @p k: the input the plant took and the reading at the period's end, each handed
 *        over, absolute about the point.
 *
 * A law reads, commands, and then predicts with the input applied (back_calculate), so that its
 * stores predict on the same input whatever their commands' rounding.
 */
template<typename C, typename T, typename E>
constexpr void tick(E& e, int k) {
    constexpr auto p = ticked_point<C>();
    const T        u = handed_over(static_cast<T>(p.u(0) + (0.1 * static_cast<double>(k % 5)) - 0.2));
    const T        y = handed_over(static_cast<T>(p.y(0) + (0.05 * static_cast<double>(k % 7)) - 0.1 + (0.002 * static_cast<double>(k))));
    if constexpr (IsLaw<E>) {
        const T r = handed_over(static_cast<T>(p.y(0) + 0.1));
        e.update(ColVec{y});
        if constexpr (requires { e.control(); }) {
            static_cast<void>(e.control());
        } else if constexpr (requires { e.control(r); }) {
            static_cast<void>(e.control(r));
        } else {
            static_cast<void>(e.control(ColVec{r}));
        }
        e.back_calculate(ColVec{u});
        e.predict();
    } else {
        if constexpr (requires { C::template transition<T>(k); }) {
            e.predict(ColVec{u}, C::template transition<T>(k));
        } else {
            e.predict(ColVec{u});
        }
        e.update(ColVec{y});
    }
}

template<typename C, typename T, typename E>
void ticks(E& e, int n = 30) {
    for (int k = 0; k < n; ++k) {
        tick<C, T>(e, k);
    }
}

/** @brief Restarts @p e from an estimate off its start, as each family's reset(x0) takes one. */
template<typename T, typename E>
void restart_elsewhere(E& e) {
    auto             x0 = estimate_of<T>(e);
    const auto       d0 = disturbance_of<T>(e);
    constexpr size_t NXE = decltype(x0)::rows();
    constexpr size_t ND = decltype(d0)::rows();
    for (size_t i = 0; i < NXE; ++i) {
        x0(i) += T{3};
    }
    ColVec<NXE + ND, T> full{};
    for (size_t i = 0; i < NXE; ++i) {
        full(i) = x0(i);
    }
    for (size_t i = 0; i < ND; ++i) {
        full(NXE + i) = d0(i) + T{1};
    }
    if constexpr (IsLaw<E>) {
        CHECK(e.estimator.reset(x0));
    } else if constexpr (requires { e.covariance_factor(); }) {
        CHECK(e.reset(full, Matrix<NXE + ND, NXE + ND, T>::identity())); // a KalmanFilter's, with its covariance
    } else if constexpr (requires { e.reset(x0, d0); }) {
        CHECK(e.reset(x0, ColVec<ND, T>(d0 + ColVec<ND, T>::constant(T{1})))); // an observer's, d̂ after
    } else {
        static_cast<void>(e.reset(full)); // an MHE's, d̂ among its states
    }
}

/** @brief Whether @p e is where @p fresh is: its estimate, d̂, covariance, and valid(). */
template<typename T, typename E>
bool at_start_of(const E& e, const E& fresh) {
    bool same = within_ulps(estimate_of<T>(e), estimate_of<T>(fresh), T{2}, T{1}) && within_ulps(disturbance_of<T>(e), disturbance_of<T>(fresh), T{2}, T{1}) && e.valid() == fresh.valid();
    if constexpr (requires { e.covariance_factor(); }) {
        same = same && within_ulps(e.covariance_factor(), fresh.covariance_factor(), T{2}, T{1});
    }
    return same;
}

// ---------------------------------------------------------------------------------------------
// The properties, each on one store
// ---------------------------------------------------------------------------------------------

/** @brief 1, 2, 3, and 7: the start, reset() after ticks, reset(x0) then reset(), and a NaN reading. */
template<typename C, typename T, typename E>
void check_start_and_reset(E& e) {
    const E fresh = e;
    // 1. Fresh: x̂₀, absolute, else the point, else 0.
    CHECK(within_ulps(estimate_of<T>(e), start_of<C, T>(0.0, 0.0), T{4}, T{1}));
    CHECK(within_ulps(disturbance_of<T>(e), disturbance_start<C, T>(), T{4}, T{1}));
    CHECK(e.valid());
    // 2. reset() after ticks: where a fresh runtime is.
    ticks<C, T>(e);
    CHECK_FALSE(within_ulps(estimate_of<T>(e), estimate_of<T>(fresh), T{2}, T{1}));
    e.reset();
    CHECK(at_start_of<T>(e, fresh));
    // 3. reset(x0) restarts elsewhere; reset() returns to the design's start, not to x0.
    restart_elsewhere<T>(e);
    CHECK_FALSE(within_ulps(estimate_of<T>(e), estimate_of<T>(fresh), T{2}, T{1}));
    e.reset();
    CHECK(at_start_of<T>(e, fresh));
    // 7. A NaN reading is refused, the estimate kept, valid() kept.
    ticks<C, T>(e, 5);
    if constexpr (IsLaw<E>) {
        e.predict();
    } else {
        e.predict(ColVec{handed_over(static_cast<T>(ticked_point<C>().u(0)))});
    }
    const auto x = estimate_of<T>(e);
    const auto d = disturbance_of<T>(e);
    e.update(ColVec{runtime_nan<T>()});
    if constexpr (IsLaw<E>) {
        CHECK(e.estimator.last_status() == UpdateStatus::refused);
    } else {
        CHECK(e.last_status() == UpdateStatus::refused);
    }
    CHECK(damp::test::within_ulps(estimate_of<T>(e), x)); // read out again: the point added by a second inlined copy
    CHECK(damp::test::within_ulps(disturbance_of<T>(e), d));
    CHECK(e.valid());
    // And a Φ with a NaN, where the family is ticked with one.
    if constexpr (requires { C::template transition<T>(0); }) {
        e.update(ColVec{T{0}});
        CHECK(e.last_status() == UpdateStatus::ok);
        const E before = e;
        auto    Phi = C::template transition<T>(0);
        Phi(0, 1) = runtime_nan<T>();
        e.predict(ColVec{T{1}}, Phi);
        CHECK(e.last_status() == UpdateStatus::refused);
        CHECK(e.state() == before.state());
        CHECK(e.covariance_factor() == before.covariance_factor());
        CHECK(e.valid());
    }
}

/** @brief Matrices that are not covariances: a NaN and an Inf on the diagonal, a NaN above it, a negative variance, and one that is not symmetric. */
template<size_t N, typename T>
damp::array<Matrix<N, N, T>, 5> not_covariances() {
    damp::array<Matrix<N, N, T>, 5> bad{};
    for (auto& P : bad) {
        P = Matrix<N, N, T>::identity();
    }
    bad[0](N - 1, N - 1) = runtime_nan<T>();
    bad[1](0, 0) = runtime_inf<T>();
    bad[2](0, 1) = runtime_nan<T>();
    bad[3](N - 1, N - 1) = T{-1};
    bad[4](0, 1) = T{5};
    return bad;
}

/** @brief Runs @p check on @p v with each entry in turn a NaN, then an Inf. */
template<size_t N, typename T, typename F>
void with_a_bad_entry(const ColVec<N, T>& v, F check) {
    for (size_t i = 0; i < N; ++i) {
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>()}) {
            ColVec<N, T> spoiled = v;
            spoiled(i) = bad;
            check(spoiled);
        }
    }
}

/**
 * @brief 10 on one runtime: @p refuse tries its setters on @p e, which is then where a twin left alone
 *        is, @p same, before and after both take one @p tick
 */
template<typename E, typename Refuse, typename Tick, typename Same>
void check_refusals(E& e, Refuse refuse, Tick tick, Same same) {
    E          twin = e;
    const auto check_same = [&] {
        CHECK(e.valid() == twin.valid());
        CHECK(e.last_status() == twin.last_status());
        CHECK(same(e, twin));
    };
    refuse(e);
    check_same();
    for (E* each : {&e, &twin}) {
        tick(*each);
    }
    CHECK(e.last_status() == UpdateStatus::ok);
    check_same();
}

/** @brief 10 on a store: a law's is its filter's. */
template<typename C, typename T, typename E>
void check_refused_setters(E& e) {
    ticks<C, T>(e, 5);
    const auto on_filter = [](auto& f) {
        const auto   x = f.state();
        const auto   xe = f.state_estimate();
        const ColVec d{f.disturbance_estimate()}; // a vector for any number of disturbances
        const T      u = static_cast<T>(ticked_point<C>().u(0));
        const T      y = static_cast<T>(ticked_point<C>().y(0));
        f.update(ColVec{runtime_nan<T>()}); // last_status() refused, which a refused setter leaves
        const auto refuse = [&](auto& r) {
            constexpr size_t NX = decltype(x)::rows();
            with_a_bad_entry(ColVec<NX, T>(x), [&](const ColVec<NX, T>& bad) { CHECK_FALSE(r.set_state(bad)); });
            if constexpr (requires { r.covariance_factor(); }) {
                const auto P = Matrix<NX, NX, T>::identity();
                with_a_bad_entry(ColVec<NX, T>(x), [&](const ColVec<NX, T>& bad) {
                    CHECK_FALSE(r.reset(bad));
                    CHECK_FALSE(r.reset(bad, P));
                });
                for (const auto& bad : not_covariances<NX, T>()) {
                    CHECK_FALSE(r.reset(x, bad));
                }
            } else if constexpr (!requires { r.reset(xe, d); }) { // an MHE
                with_a_bad_entry(ColVec<NX, T>(x), [&](const ColVec<NX, T>& bad) { CHECK_FALSE(r.reset(bad)); });
            } else {
                with_a_bad_entry(xe, [&](const auto& bad) { CHECK_FALSE(r.reset(bad, d)); });
                with_a_bad_entry(d, [&](const auto& bad) { CHECK_FALSE(r.reset(xe, bad)); });
                for (size_t i = 0; i < NX; ++i) {
                    CHECK_FALSE(r.set_state(i, runtime_nan<T>()));
                    CHECK_FALSE(r.set_state(i, runtime_inf<T>()));
                }
                CHECK_FALSE(r.set_state(NX, T{0})); // past the state
            }
        };
        const auto tick = [&]<typename F>(F& r) {
            size_t count = 1;
            if constexpr (requires { F::shape.nh; }) {
                count += F::shape.nh; // until the refused reading leaves an MHE's window
            }
            for (size_t k = 0; k < count; ++k) {
                r.predict(ColVec{handed_over(u)});
                r.update(ColVec{handed_over(y)});
            }
        };
        const auto same = [](const auto& a, const auto& b) {
            bool ok = within_ulps(a.state(), b.state(), T{4}, T{1});
            if constexpr (requires { a.innovation(); }) {
                ok = ok && within_ulps(a.innovation(), b.innovation(), T{4}, T{1});
            }
            if constexpr (requires { a.covariance_factor(); }) {
                ok = ok && within_ulps(a.covariance_factor(), b.covariance_factor(), T{4}, T{1});
            }
            return ok;
        };
        check_refusals(f, refuse, tick, same);
    };
    if constexpr (IsLaw<E>) {
        on_filter(e.estimator);
    } else {
        on_filter(e);
        auto moved = e.state();
        moved(0) += T{3};
        const auto status = e.last_status();
        CHECK(e.set_state(moved)); // a good one is in force, and is no restart
        CHECK(within_ulps(e.state(), moved, T{4}, T{1}));
        CHECK(e.last_status() == status);
    }
    if constexpr (!IsLaw<E> && requires { e.last_qp_status(); }) {
        damp::MHE<E::shape, T> none{}; // an MHE with no design
        CHECK_FALSE(none.valid());
        CHECK_FALSE(none.set_state(e.state()));
        CHECK_FALSE(none.reset(e.state()));
        CHECK(none.state() == damp::MHE<E::shape, T>{}.state());
    }
    // A KalmanFilter's reset(x0) takes the start's P₀.
    if constexpr (requires { e.covariance_factor(); }) {
        E fresh = e;
        fresh.reset();
        auto x0 = fresh.state();
        x0(1) += T{3};
        CHECK(e.reset(x0));
        CHECK(within_ulps(e.state(), x0, T{4}, T{1}));
        CHECK(e.covariance_factor() == fresh.covariance_factor());
        CHECK(e.innovation()[0] == T{0});
        CHECK(e.last_status() == UpdateStatus::ok);
    }
}

/** @brief 4: set_operating_point keeps the estimate and the limits absolute; the start stays x̂₀, else is the new point. */
template<typename C, typename T, typename E>
void check_point_moves(E& e) {
    if constexpr (MovesPoint<E>) {
        ticks<C, T>(e);
        const auto                              x = estimate_of<T>(e);
        const auto                              d = disturbance_of<T>(e);
        const auto                              box = box_of(e);
        design::OperatingPoint<2, 1, 1, double> broken = far_point(1.0);
        broken.x(0) = runtime_nan<double>();
        CHECK_FALSE(e.set_operating_point(broken)); // refused, nothing changed
        CHECK(estimate_of<T>(e) == x);
        CHECK(e.set_operating_point(far_point(1.0)));
        CHECK(within_ulps(estimate_of<T>(e), x, T{4}, T{1}));
        CHECK(within_ulps(disturbance_of<T>(e), d, T{4}, T{1}));
        CHECK(same_box(box_of(e), box));
        CHECK(within_ulps(e.operating_point().x, damp::as<T>(far_point(1.0).x), T{2}, T{1}));
        CHECK(within_ulps(e.operating_point().u, damp::as<T>(far_point(1.0).u), T{2}, T{1}));
        e.reset();
        CHECK(within_ulps(estimate_of<T>(e), start_of<C, T>(0.0, 1.0), T{4}, T{1}));
        CHECK(within_ulps(disturbance_of<T>(e), disturbance_start<C, T>(), T{4}, T{1}));
    }
}

/** @brief Spoils one entry of a design: its filter's gain, or its point. */
template<typename R>
auto& gain_entry(R& res) {
    if constexpr (requires { res.estimator; }) {
        return res.estimator.M(0, 0);
    } else if constexpr (requires { res.Ap_y; }) {
        return res.Ap_y(0, 0); // an MHE's
    } else {
        return res.M(0, 0);
    }
}
template<typename R>
auto& point_entry(R& res) {
    if constexpr (requires { res.estimator; }) {
        return res.estimator.operating_point.x(0);
    } else {
        return res.operating_point.x(0);
    }
}

/** @brief 5: set_gains(res) refused changes nothing; accepted, it installs the redesign's start and point. */
template<typename C, typename T, typename E>
void check_redesign(E& e) {
    using R = decltype(C::make(0.0));
    if constexpr (Redesigns<E, R>) {
        ticks<C, T>(e);
        const auto x = estimate_of<T>(e);
        const auto d = disturbance_of<T>(e);
        const auto box = box_of(e);
        const auto unchanged = [&](const char* what) {
            INFO(what);
            CHECK(estimate_of<T>(e) == x);
            CHECK(disturbance_of<T>(e) == d);
            CHECK(same_box(box_of(e), box));
            if constexpr (C::axes.point) {
                CHECK(within_ulps(e.operating_point().x, damp::as<T>(far_point(0.0).x), T{2}, T{1}));
            }
            E probe = e;
            probe.reset();
            CHECK(within_ulps(estimate_of<T>(probe), start_of<C, T>(0.0, 0.0), T{4}, T{1}));
        };
        R failed = C::make(handed_over(1.0));
        failed.success = false;
        CHECK_FALSE(e.set_gains(failed));
        unchanged("a failed design");
        R bad_gain = C::make(handed_over(1.0));
        gain_entry(bad_gain) = runtime_nan<double>();
        CHECK_FALSE(e.set_gains(bad_gain));
        unchanged("a gain that is not finite");
        if constexpr (C::axes.point) {
            R bad_point = C::make(handed_over(1.0));
            point_entry(bad_point) = runtime_nan<double>();
            CHECK_FALSE(e.set_gains(bad_point));
            unchanged("a point that is not finite");
        }
        // Accepted: the estimate stays absolute; the redesign's point and start are in force.
        CHECK(e.set_gains(C::make(handed_over(1.0))));
        CHECK(within_ulps(estimate_of<T>(e), x, T{4}, T{1}));
        if constexpr (C::axes.point) {
            CHECK(within_ulps(e.operating_point().x, damp::as<T>(far_point(1.0).x), T{2}, T{1}));
        }
        e.reset();
        CHECK(within_ulps(estimate_of<T>(e), start_of<C, T>(1.0, 1.0), T{4}, T{1}));
    }
}

/** @brief 6: a copy onto another store or scalar carries the estimate and the start. */
template<typename C, typename To, typename T, typename E>
void check_conversion(E& e) {
    if constexpr (CopiesOnto<To, E>) {
        using U = damp::remove_cvref_t<decltype(estimate_of<T>(damp::declval<To&>())(0))>;
        ticks<C, T>(e);
        To copy{e};
        CHECK(within_ulps(estimate_of<U>(copy), damp::as<U>(estimate_of<T>(e)), U{4}, U{1}));
        CHECK(within_ulps(disturbance_of<U>(copy), damp::as<U>(disturbance_of<T>(e)), U{4}, U{1}));
        CHECK(copy.valid());
        copy.reset();
        CHECK(within_ulps(estimate_of<U>(copy), start_of<C, U>(0.0, 0.0), U{4}, U{1}));
    }
}

/** @brief The largest entry of @p v, at least @p floor. */
template<size_t N, typename T>
constexpr T largest(const ColVec<N, T>& v, T floor) {
    for (size_t i = 0; i < N; ++i) {
        floor = damp::max(floor, damp::abs(v(i)));
    }
    return floor;
}

/**
 * @brief 8: the stores of one design give the same estimates over a run, to a few ulps of the
 *        largest estimate the run has reached: the terms an update sums are of that size, and a
 *        filter with a large gain carries their rounding into an estimate that is their small sum.
 */
template<typename C, typename T, typename First, typename... Rest>
void check_agree(First& first, Rest&... rest) {
    T scale{1};
    for (int k = 0; k < 40; ++k) {
        tick<C, T>(first, k);
        (tick<C, T>(rest, k), ...);
        scale = largest(estimate_of<T>(first), largest(disturbance_of<T>(first), scale));
        INFO("tick ", k);
        CHECK((within_ulps(estimate_of<T>(rest), estimate_of<T>(first), T{8}, scale) && ...));
        CHECK((within_ulps(disturbance_of<T>(rest), disturbance_of<T>(first), T{8}, scale) && ...));
    }
}

/** @brief 11: every store of the case @p C ticks under constant evaluation, and 8 holds there over the first ticks. */
template<typename C, typename T>
constexpr bool ticks_at_compile_time() {
    bool agree = true;
    C::template with_stores<T>([&](auto& first, auto&... rest) {
        for (int k = 0; k < 3; ++k) {
            tick<C, T>(first, k);
            (tick<C, T>(rest, k), ...);
            const T scale = largest(estimate_of<T>(first), largest(disturbance_of<T>(first), T{1}));
            agree = agree && (within_ulps(estimate_of<T>(rest), estimate_of<T>(first), T{8}, scale) && ...) && (within_ulps(disturbance_of<T>(rest), disturbance_of<T>(first), T{8}, scale) && ...);
        }
    });
    return agree;
}

/** @brief Every property on every store of the case @p C, in @p T. */
template<typename C, typename T>
void check_case() {
    static_assert(ticks_at_compile_time<C, T>());
    C::template with_stores<T>([](auto&... store) { (check_start_and_reset<C, T>(store), ...); });
    C::template with_stores<T>([](auto&... store) { (check_refused_setters<C, T>(store), ...); });
    C::template with_stores<T>([](auto&... store) { (check_point_moves<C, T>(store), ...); });
    C::template with_stores<T>([](auto&... store) { (check_redesign<C, T>(store), ...); });
    C::template with_stores<T>([](auto&... store) { check_agree<C, T>(store...); });
    // 6: each store onto each other one, and the double runtime onto float's.
    C::template with_stores<T>([](auto&... from) {
        const auto onto = [&](auto& source) {
            C::template with_stores<T>([&](auto&... to) { (check_conversion<C, damp::remove_cvref_t<decltype(to)>, T>(source), ...); });
            if constexpr (damp::is_same_v<T, double>) {
                C::template with_stores<float>([&](auto&... to) { (check_conversion<C, damp::remove_cvref_t<decltype(to)>, T>(source), ...); });
            }
        };
        (onto(from), ...);
    });
}

/** @brief 9: where @p Small's options are among @p Large's, each store of @p Small is no larger than @p Large's. */
template<typename Small, typename Large>
constexpr bool pays_for_use() {
    if constexpr (within(Small::axes, Large::axes)) {
        static_assert(std::size(Small::sizes) == std::size(Large::sizes));
        for (size_t i = 0; i < std::size(Small::sizes); ++i) {
            if (Small::sizes[i] > Large::sizes[i]) {
                return false;
            }
        }
    }
    return true;
}

/** @brief A type, as a value. */
template<typename T>
struct Tag {};

/** @brief 9 on every pair of the cases of @p Cases. */
template<typename... Cs>
void check_pays_for_use(std::tuple<Cs...>* /*cases*/) {
    const auto against = []<typename Small>(Tag<Small>) { return (pays_for_use<Small, Cs>() && ...); };
    CHECK((against(Tag<Cs>{}) && ...));
}

/** @brief Every property on every store of the case @p C, in float and double. */
template<typename C>
void check_contract() {
    check_case<C, float>();
    check_case<C, double>();
}

// ---------------------------------------------------------------------------------------------
// The nonlinear filters: built from a model, x0, and P0, with no design, store, or option
// ---------------------------------------------------------------------------------------------

// A damped pendulum, θ from the bottom, x = [θ, θ̇]: θ̈ = −(g/l)·sin θ − c·θ̇ + u.
template<typename T>
struct Swing {
    ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        return ColVec{x[1], (static_cast<T>(-9.81) * damp::sin(x[0])) - (T{0.5} * x[1]) + u[0]};
    }
};

// Its Euler step over kTs: a model discrete to begin with, as DiscreteModel{f, kTs} takes one.
template<typename T>
struct SwingStep {
    ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        const ColVec<2, T> rate = Swing<T>{}(x, u);
        return ColVec{x[0] + (static_cast<T>(kTs) * rate[0]), x[1] + (static_cast<T>(kTs) * rate[1])};
    }
};

// The angle, read as it is, and read with a residual(y, y_hat) the short way round.
template<typename T>
struct Angle {
    ColVec<1, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return ColVec{x[0]}; }
};
template<typename T>
struct WrappedAngle : Angle<T> {
    ColVec<1, T> residual(const ColVec<1, T>& y, const ColVec<1, T>& y_hat) const { return ColVec{damp::wrap_pi(y[0] - y_hat[0])}; }
};
static_assert(ResidualMeasurement<WrappedAngle<float>, 1, float> && !ResidualMeasurement<Angle<float>, 1, float>);

constexpr Matrix kSwingDensity{{1e-4, 0.0}, {0.0, 1e-2}};   ///< Q on ẋ of the continuous model
constexpr Matrix kSwingStepNoise{{1e-6, 0.0}, {0.0, 1e-4}}; ///< Q per step of the discrete one

/** @brief A nonlinear filter's variants: its model and its readings. */
struct ModelAxes {
    bool discrete = false; ///< A discrete model, DiscreteModel{f, kTs}, else a continuous one stepped by RK4
    bool residual = false; ///< A reading with residual(y, y_hat)
    bool gate = false;     ///< Each update behind an InnovationGate
};

// Every combination of the three: a nonlinear filter's case costs little to compile.
// Each row is {discrete, residual, gate}.
constexpr ModelAxes kModelAxes[] = {
    {false, false, false},
    {false, false, true},
    {false, true, false},
    {false, true, true},
    {true, false, false},
    {true, false, true},
    {true, true, false},
    {true, true, true},
};

enum class Nonlinear { extended,
                       unscented };

/** @brief An ExtendedKalmanFilter or an UnscentedKalmanFilter of a model: one store, built with x0 and P0. */
template<Nonlinear N>
struct FromModel {
    template<ModelAxes A>
    struct Case {
        template<typename T>
        using Model = damp::conditional_t<A.discrete, DiscreteModel<SwingStep<T>>, Swing<T>>;
        template<typename T>
        using Filter = damp::conditional_t<N == Nonlinear::extended, ExtendedKalmanFilter<Model<T>, T>, UnscentedKalmanFilter<Model<T>, T>>;
        template<typename T>
        using Reading = damp::conditional_t<A.residual, WrappedAngle<T>, Angle<T>>;
        static_assert(Filter<float>::discrete == A.discrete);
        static_assert(!MovesPoint<Filter<float>>);                                                               // 4: no point
        static_assert(!CopiesOnto<Filter<double>, Filter<float>> && !CopiesOnto<Filter<float>, Filter<double>>); // 6: no copy in another scalar

        template<typename T>
        static Filter<T> make(const ColVec<2, T>& x0, const Matrix<2, 2, T>& P0) {
            if constexpr (A.discrete) {
                return Filter<T>{DiscreteModel{SwingStep<T>{}, static_cast<T>(kTs)}, {.Q = damp::as<T>(kSwingStepNoise)}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
            } else {
                return Filter<T>{Swing<T>{}, static_cast<T>(kTs), {.Q = damp::as<T>(kSwingDensity)}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
            }
        }

        /** @brief The update with the reading @p y of the angle, behind the gate where the case has one. */
        template<typename T, typename E>
        static void update(E& e, T y) {
            const T r = static_cast<T>(1e-3);
            if constexpr (A.gate) {
                e.update(Reading<T>{}, ColVec{y}, r, design::InnovationGate<T>{.max_nis = T{25}});
            } else {
                e.update(Reading<T>{}, ColVec{y}, r);
            }
        }
    };
};

/** @brief One tick @p k of a nonlinear filter: predict with the input, then the reading at the period's end, each handed over. */
template<typename C, typename T, typename E>
void tick_model(E& e, int k) {
    const T u = handed_over(static_cast<T>((0.1 * static_cast<double>(k % 5)) - 0.2));
    const T y = handed_over(static_cast<T>(0.3 + (0.05 * static_cast<double>(k % 7)) - (0.002 * static_cast<double>(k))));
    e.predict(ColVec{u});
    C::update(e, y);
}

template<typename C, typename T, typename E>
void ticks_model(E& e, int n = 30) {
    for (int k = 0; k < n; ++k) {
        tick_model<C, T>(e, k);
    }
}

/** @brief Whether @p e is where @p fresh is, bit for bit: its estimate, its covariance's factor, valid(), and no reading kept. */
template<typename E>
bool at_construction_of(const E& e, const E& fresh) {
    return e.state() == fresh.state() && e.covariance_factor() == fresh.covariance_factor() && e.valid() == fresh.valid() && e.last_status() == UpdateStatus::ok && e.nis() == fresh.nis();
}

/** @brief 1, 2, 3, and 7 on a nonlinear filter, and a P0 that is not a covariance, in @p T. */
template<typename C, typename T>
void check_model_case() {
    const ColVec x0{T{0.25}, T{-0.5}};
    const Matrix P0{{static_cast<T>(0.04), static_cast<T>(0.01)}, {static_cast<T>(0.01), T{0.25}}};
    auto         e = C::template make<T>(x0, P0);
    const auto   fresh = e;
    // 1. Fresh: x0, and P0 through its factor.
    CHECK(e.state() == x0);
    CHECK(within_ulps(e.covariance(), P0, T{4}, T{1}));
    CHECK(e.valid());
    // 2. reset() after ticks: the x0 and P0 of construction.
    ticks_model<C, T>(e);
    CHECK(e.last_status() == UpdateStatus::ok); // the gate passed the readings
    CHECK_FALSE(e.state() == fresh.state());
    CHECK_FALSE(e.covariance_factor() == fresh.covariance_factor());
    e.reset();
    CHECK(at_construction_of(e, fresh));
    // 3. reset(x0, P0) restarts elsewhere; reset() returns to the construction's start, not to x0.
    CHECK(e.reset(ColVec{T{1}, T{1}}, Matrix<2, 2, T>::identity()));
    CHECK_FALSE(e.state() == fresh.state());
    ticks_model<C, T>(e, 5);
    e.reset();
    CHECK(at_construction_of(e, fresh));
    // 7. A NaN reading is refused: the estimate, the covariance, and valid() kept.
    ticks_model<C, T>(e, 5);
    e.predict(ColVec{handed_over(T{0})});
    const auto x = e.state();
    const auto S = e.covariance_factor();
    C::update(e, runtime_nan<T>());
    CHECK(e.last_status() == UpdateStatus::refused);
    CHECK(e.state() == x);
    CHECK(e.covariance_factor() == S);
    CHECK(e.valid());
    // 10. Every setter refuses, and the filter runs on as a twin left alone does.
    const auto refuse = [&](auto& r) {
        with_a_bad_entry(x0, [&](const ColVec<2, T>& bad) {
            CHECK_FALSE(r.set_state(bad));
            CHECK_FALSE(r.reset(bad));
            CHECK_FALSE(r.reset(bad, P0));
        });
        for (const auto& bad : not_covariances<2, T>()) {
            CHECK_FALSE(r.reset(x0, bad));
        }
    };
    check_refusals(e, refuse, [](auto& r) { tick_model<C, T>(r, 0); }, [](const auto& a, const auto& b) { return within_ulps(a.state(), b.state(), T{4}, T{1}) && within_ulps(a.covariance_factor(), b.covariance_factor(), T{4}, T{1}); });
    // reset(x0) takes the construction's P0.
    CHECK(e.reset(ColVec{T{1}, T{1}}));
    CHECK(e.state() == ColVec{T{1}, T{1}});
    CHECK(e.covariance_factor() == fresh.covariance_factor());
    // A P0 that is not a covariance, a NaN above the diagonal: not valid(), nor after reset() or reset(x0), whose P0 it is; a reset(x0, P0) with one is.
    Matrix<2, 2, T> broken = P0;
    broken(0, 1) = runtime_nan<T>();
    auto unsure = C::template make<T>(x0, broken);
    CHECK_FALSE(unsure.valid());
    unsure.reset();
    CHECK_FALSE(unsure.valid());
    CHECK_FALSE(unsure.reset(x0));
    CHECK_FALSE(unsure.valid());
    CHECK(unsure.reset(x0, P0));
    CHECK(unsure.valid());
    ticks_model<C, T>(unsure, 5);
    CHECK(unsure.last_status() == UpdateStatus::ok);
    CHECK_FALSE(unsure.reset(x0)); // no P0 of its start to take: nothing changed
    CHECK(unsure.valid());
}

/** @brief A nonlinear filter's case in float and double. */
template<typename C>
void check_model_contract() {
    check_model_case<C, float>();
    check_model_case<C, double>();
}

// ---------------------------------------------------------------------------------------------
// The arm's pose filter: built from its design and the joints' start, on one store
// ---------------------------------------------------------------------------------------------

/** @brief The options of an arm-pose design: each axis on or off. */
struct ArmAxes {
    bool attitude = false; ///< A LinkAttitude on the frame after the first joint
    bool mounts = false;   ///< IMUMounts, each IMU turned from its link's frame
    bool levels = false;   ///< A LinkLevels, with the IMUs' positions
};

// Every combination of the three, each run on both arms: the second joint's type is no part of the filter's.
constexpr ArmAxes kArmAxes[] = {
    {false, false},
    {true, false},
    {false, true},
    {true, true},
    {false, false, true},
    {true, false, true},
    {false, true, true},
    {true, true, true},
};

/** @brief Whether every option of @p a is among @p b's. */
constexpr bool within(const ArmAxes& a, const ArmAxes& b) {
    return (!a.attitude || b.attitude) && (!a.mounts || b.mounts) && (!a.levels || b.levels);
}

/** @brief A swing and a boom, or with @p telescope a swing and a stroke along its axis. */
constexpr kinematics::DHChain<2, double> arm_chain(bool telescope) {
    kinematics::DHChain<2, double> chain{};
    chain.joints[0] = {.a = 0.5, .alpha = 1.25, .d = 1.0, .lower = -3.0, .upper = 3.0};
    chain.joints[1] = {.a = 2.0, .alpha = 0.0, .d = 0.0, .lower = -1.5, .upper = 1.5};
    if (telescope) {
        chain.joints[1].type = kinematics::JointType::prismatic;
    }
    return chain;
}

/** @brief The arm-pose filter of a design with the options of its case. */
struct ArmPose {
    template<ArmAxes A>
    struct Case {
        static constexpr ArmAxes axes = A;

        static constexpr auto design(bool telescope) {
            const auto                 chain = arm_chain(telescope);
            const design::ArmPoseNoise noise{.angle_walk = 0.05, .length_walk = 0.02, .initial_angle_std = 0.2, .initial_length_std = 0.1, .angle_std = 0.01, .length_std = 0.005, .position_std = 0.03};
            const design::LinkAttitude link{.frame = 1, .noise = design::AttitudeNoise{.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3}};
            const design::IMUMounts    mounts{Quaternion<double>{}, *Quaternion<double>::from_axis_angle({0.0, 0.0, 1.0}, 0.5), *Quaternion<double>::from_axis_angle({1.0, 0.0, 0.0}, -0.25)};
            const design::LinkLevels   levels{.angle_std = 0.1, .position = damp::array<Vec3<double>, 3>{Vec3<double>{}, Vec3<double>{-0.1, 0.05, 0.0}, Vec3<double>{-1.0, 0.0, 0.1}}};
            const auto                 with_mounts = [&](const auto&... opts) {
                if constexpr (A.mounts) {
                    return design::serial_arm_pose(chain, noise, opts..., mounts);
                } else {
                    return design::serial_arm_pose(chain, noise, opts...);
                }
            };
            const auto with_levels = [&](const auto&... opts) {
                if constexpr (A.levels) {
                    return with_mounts(opts..., levels);
                } else {
                    return with_mounts(opts...);
                }
            };
            if constexpr (A.attitude) {
                return with_levels(link);
            } else {
                return with_levels();
            }
        }

        template<typename T>
        using Filter = decltype(kinematics::SerialArmPoseFilter{damp::as<T>(design(false))});
        static constexpr size_t sizes[] = {sizeof(Filter<float>), sizeof(Filter<double>)};
        static_assert(!MovesPoint<Filter<float>> && !Redesigns<Filter<float>, decltype(design(false))>);       // 4, 5
        static_assert(CopiesOnto<Filter<double>, Filter<float>> && CopiesOnto<Filter<float>, Filter<double>>); // 6

        /** @brief reset(q0, P0), and with an attitude its covariance too: whether it restarted. */
        template<typename T>
        static bool restart(Filter<T>& e, const damp::array<T, 2>& q0, const Matrix<2, 2, T>& P0, const Matrix<6, 6, T>& P0_att = Matrix<6, 6, T>::identity()) {
            if constexpr (A.attitude) {
                return e.reset(q0, P0, P0_att);
            } else {
                static_cast<void>(P0_att);
                return e.reset(q0, P0);
            }
        }
    };
};

/** @brief The IMUs' samples of tick @p k, each handed over. */
template<typename T>
constexpr damp::array<IMUSample<T>, 3> arm_imus(int k) {
    damp::array<IMUSample<T>, 3> imus{};
    for (size_t i = 0; i < 3; ++i) {
        for (size_t a = 0; a < 3; ++a) {
            imus[i].gyro[a] = handed_over(static_cast<T>((0.02 * static_cast<double>(k % 5)) - (0.03 * static_cast<double>(i + a))));
        }
        imus[i].accel = Vec3<T>{handed_over(static_cast<T>(0.3)), handed_over(static_cast<T>(-0.2)), handed_over(static_cast<T>(9.8))};
    }
    return imus;
}

/** @brief One tick @p k of an arm filter, the IMUs, a reading of each joint, and the tool's position: whether each was taken. */
template<typename T, typename E>
constexpr bool tick_arm(E& e, int k) {
    e.predict(arm_imus<T>(k), handed_over(static_cast<T>(kTs)));
    bool taken = e.last_status() == UpdateStatus::ok;
    e.update_joint(static_cast<size_t>(k % 2), handed_over(static_cast<T>(0.3)));
    taken = taken && e.last_status() == UpdateStatus::ok;
    e.update_position(2, Vec3<T>{handed_over(T{1}), handed_over(T{0.5}), handed_over(T{1.5})});
    return taken && e.last_status() == UpdateStatus::ok;
}

/** @brief @p n ticks of an arm filter. */
template<typename T, typename E>
void ticks_arm(E& e, int n = 30) {
    for (int k = 0; k < n; ++k) {
        CHECK(tick_arm<T>(e, k));
    }
}

/** @brief Whether @p a and @p b hold the same estimate to @p ulps, 0 for bit for bit (its orientation to 4): the joints, their rates, P, and the attitude filter's state. */
template<typename C, typename E, typename T = damp::remove_cvref_t<decltype(damp::declval<const E&>().state()[0])>>
bool same_arm(const E& a, const E& b, damp::type_identity_t<T> ulps) {
    bool same = a.valid() == b.valid() && within_ulps(a.covariance(), b.covariance(), ulps, T{1});
    for (size_t j = 0; j < 2; ++j) {
        same = same && within_ulps(a.state()[j], b.state()[j], ulps, T{1}) && within_ulps(a.joint_rates()[j], b.joint_rates()[j], ulps, T{1});
    }
    if constexpr (C::axes.attitude) {
        same = same && within_ulps(a.attitude().covariance(), b.attitude().covariance(), ulps, T{1}) && within_ulps(a.attitude().gyro_bias(), b.attitude().gyro_bias(), ulps, T{1});
        for (size_t i = 0; i < 4; ++i) {
            // a reset normalizes the quaternion a filter is built with, on a CPU's own estimate of 1/√ under fast-math
            same = same && within_ulps(a.attitude().orientation()(i, 0), b.attitude().orientation()(i, 0), damp::max(ulps, T{4}), T{1});
        }
    }
    return same;
}

/** @brief 1, 2, 3, 6, and 7 on an arm's filter, and a start that is not finite, in @p T; @p U is the other scalar. */
template<typename C, typename T, typename U>
void check_arm_case(bool telescope) {
    using Filter = typename C::template Filter<T>;
    // 11. Its ticks under constant evaluation.
    static_assert([] {
        Filter arm{C::design(false), damp::array<T, 2>{T{0.25}, T{-0.5}}};
        return tick_arm<T>(arm, 0) && tick_arm<T>(arm, 1);
    }());
    const auto              res = C::design(telescope);
    const damp::array<T, 2> q0{T{0.25}, T{-0.5}};
    Filter                  e{res, q0};
    const Filter            fresh = e;
    // 1. Fresh: the joints it was built with, and the design's P0.
    CHECK(e.valid());
    CHECK(e.last_status() == UpdateStatus::ok);
    CHECK(e.state() == q0);
    CHECK(e.covariance() == diag(damp::as<T>(res.P0)));
    if constexpr (C::axes.attitude) {
        CHECK(e.attitude().covariance() == damp::as<T>(res.attitude.filter.P0));
    }
    // 2. reset() after ticks: what a fresh filter gives.
    ticks_arm<T>(e);
    CHECK_FALSE(same_arm<C>(e, fresh, T{4}));
    e.reset();
    CHECK(same_arm<C>(e, fresh, T{0}));
    CHECK(e.last_status() == UpdateStatus::ok);
    // 3. A reset elsewhere, then reset(): the design's start, not the last one's.
    const Matrix<2, 2, T> P1 = Matrix<2, 2, T>::identity();
    CHECK(C::template restart<T>(e, {T{0.5}, T{0.75}}, P1));
    CHECK(e.state() == damp::array<T, 2>{T{0.5}, T{0.75}});
    CHECK(e.covariance() == P1);
    ticks_arm<T>(e, 5);
    e.reset();
    CHECK(same_arm<C>(e, fresh, T{0}));
    // 6. A copy in the other scalar carries the estimate and the start.
    ticks_arm<T>(e, 5);
    typename C::template Filter<U>       copy{e};
    const typename C::template Filter<U> built{res, damp::array<U, 2>{U{0.25}, U{-0.5}}};
    using Lower = damp::conditional_t<(sizeof(U) < sizeof(T)), U, T>;
    CHECK(copy.valid());
    CHECK(same_arm<C>(damp::as<Lower>(copy), damp::as<Lower>(e), Lower{4}));
    copy.reset();
    CHECK(same_arm<C>(damp::as<Lower>(copy), damp::as<Lower>(built), Lower{4}));
    // The gate. One that passes every reading gives the filter without one bit for bit; one that passes none, and a
    // threshold that is none, change nothing. nis() is 0 at a start, and a copy in the other scalar carries it.
    CHECK(fresh.nis() == T{0});
    CHECK(e.nis() > T{0});
    CHECK(within_ulps(static_cast<Lower>(typename C::template Filter<U>{e}.nis()), static_cast<Lower>(e.nis()), Lower{4}));
    const Vec3<T>                   tool{T{1}, T{0.5}, T{1.5}};
    const design::InnovationGate<T> open{.max_nis = T{1e6}};
    Filter                          gated = e;
    Filter                          ungated = e;
    gated.update_joint(1, static_cast<T>(0.3), open);
    gated.update_position(2, tool, open);
    ungated.update_joint(1, static_cast<T>(0.3));
    ungated.update_position(2, tool);
    CHECK(gated.last_status() == UpdateStatus::ok);
    CHECK(gated.nis() == ungated.nis());
    CHECK(gated.log_likelihood() == ungated.log_likelihood());
    CHECK(same_arm<C>(gated, ungated, T{0}));
    gated.reset();
    CHECK(gated.nis() == T{0});
    gated = e;
    for (const auto& [max_nis, status] : {std::pair{static_cast<T>(1e-9), UpdateStatus::rejected}, std::pair{T{0}, UpdateStatus::refused}, std::pair{runtime_nan<T>(), UpdateStatus::refused}}) {
        gated.update_joint(1, static_cast<T>(0.9), {.max_nis = max_nis});
        CHECK(gated.last_status() == status);
        gated.update_position(2, tool, {.max_nis = max_nis});
        CHECK(gated.last_status() == status);
        CHECK(same_arm<C>(gated, e, T{0}));
    }
    // 7. A NaN gyro, dt, joint reading, or position is refused: the estimate, P, and valid() kept.
    const Filter before = e;
    const T      nan = runtime_nan<T>();
    const auto   refused = [&](auto feed) {
        feed();
        CHECK(e.last_status() == UpdateStatus::refused);
        CHECK(same_arm<C>(e, before, T{0}));
        e = before;
    };
    for (size_t i = 0; i < 3; ++i) {
        auto imus = arm_imus<T>(0);
        imus[i].gyro[i] = nan;
        refused([&] { e.predict(imus, static_cast<T>(kTs)); });
    }
    refused([&] { e.predict(arm_imus<T>(0), nan); });
    refused([&] { e.update_joint(0, nan); });
    refused([&] { e.update_joint(1, nan); });
    refused([&] { e.update_position(2, Vec3<T>{T{1}, T{0.5}, nan}); });
    // A setter given joints that are not finite, or a covariance that is not one, returns false and changes nothing, last_status() too.
    e.update_joint(0, nan);
    const auto kept = [&](bool taken) {
        CHECK_FALSE(taken);
        CHECK(e.last_status() == UpdateStatus::refused);
        CHECK(same_arm<C>(e, before, T{0}));
    };
    for (const T bad : {nan, runtime_inf<T>()}) {
        for (size_t j = 0; j < 2; ++j) {
            damp::array<T, 2> q = q0;
            q[j] = bad;
            kept(e.set_state(q));
            kept(e.reset(q));
            kept(C::template restart<T>(e, q, P1));
        }
        for (const auto& [i, j, entry] : {std::tuple{0, 0, bad}, std::tuple{0, 1, bad}, std::tuple{1, 1, T{-1}}, std::tuple{0, 1, T{5}}}) {
            Matrix<2, 2, T> P = P1;
            P(static_cast<size_t>(i), static_cast<size_t>(j)) = entry;
            kept(C::template restart<T>(e, q0, P));
            if constexpr (C::axes.attitude) {
                Matrix<6, 6, T> P_att = Matrix<6, 6, T>::identity();
                P_att(static_cast<size_t>(i), static_cast<size_t>(j)) = entry;
                kept(C::template restart<T>(e, q0, P1, P_att));
            }
        }
    }
    // Good ones are in force: set_state keeps P, and reset(q0) takes the start's covariances.
    const damp::array<T, 2> q1{T{0.5}, T{0.75}};
    CHECK(e.set_state(q1));
    CHECK(e.state() == q1);
    CHECK(e.covariance() == before.covariance());
    CHECK(e.reset(q1));
    CHECK(e.last_status() == UpdateStatus::ok);
    CHECK(same_arm<C>(e, Filter{res, q1}, T{0}));
    // Joints that are not finite: not valid(), nor after reset(); a reset with ones that are is.
    for (const damp::array<T, 2>& bad : {damp::array<T, 2>{nan, T{0}}, damp::array<T, 2>{T{0}, nan}}) {
        Filter unsure{res, bad};
        CHECK_FALSE(unsure.valid());
        unsure.reset();
        CHECK_FALSE(unsure.valid());
        CHECK(C::template restart<T>(unsure, q0, P1));
        CHECK(unsure.valid());
        unsure.reset();
        CHECK_FALSE(unsure.valid());
        CHECK(unsure.reset(q0));
        CHECK(unsure.valid());
        ticks_arm<T>(unsure, 5);
    }
}

/** @brief An arm filter's case in float and double, on the arm of revolute joints and on the one with a stroke. */
template<typename C>
void check_arm_contract() {
    for (const bool telescope : {false, true}) {
        CAPTURE(telescope);
        check_arm_case<C, float, double>(telescope);
        check_arm_case<C, double, float>(telescope);
    }
}

using KalmanObservers = cases_of<Observer<Spec::kalman>, kPairwise>;
using PlacedObservers = cases_of<Observer<Spec::poles>, kCovering>;
using GivenObservers = cases_of<Observer<Spec::gain>, kCovering>;
using KalmanFilters = cases_of<Recursive, kPairwise>;
using TimeVaryingFilters = cases_of<TimeVarying, kPointless>;
using KalmanTables = cases_of<Table<Spec::kalman>, kCovering>;
using PlacedTables = cases_of<Table<Spec::poles>, kCovering>;
using Horizons = cases_of<Horizon, kPairwise>;
using RecursiveHorizons = cases_of<RecursiveHorizon, kCovering>;
using GatedHorizons = cases_of<GatedHorizon, kCovering>;
using LqgFilters = cases_of<Loop<LawKind::lqg>, kCovering>;
using LqgiFilters = cases_of<Loop<LawKind::lqgi>, kUnloaded>;
using MpcFilters = cases_of<Loop<LawKind::mpc>, kCovering>;
using ExtendedFilters = cases_of<FromModel<Nonlinear::extended>, kModelAxes>;
using UnscentedFilters = cases_of<FromModel<Nonlinear::unscented>, kModelAxes>;
using ArmPoseFilters = cases_of<ArmPose, kArmAxes>;

} // namespace

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: FixedGainObserver of design::kalman, every pair of options", C, kalman_observer) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(kalman_observer, KalmanObservers);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: FixedGainObserver of design::observer with ObserverPoles", C, placed_observer) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(placed_observer, PlacedObservers);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: FixedGainObserver of design::observer with an ObserverGain", C, given_observer) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(given_observer, GivenObservers);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: a scheduled table of design::kalman", C, kalman_table) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(kalman_table, KalmanTables);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: a scheduled table of design::observer with ObserverPoles", C, placed_table) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(placed_table, PlacedTables);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: Law<kRes, T>::Recursive and KalmanFilter kf{res}, every pair of options", C, kalman_filter) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(kalman_filter, KalmanFilters);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: the KalmanFilter with a transition of its own each period", C, time_varying_filter) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(time_varying_filter, TimeVaryingFilters);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: the MHE, every pair of options", C, horizon) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(horizon, Horizons);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: the MHE from a covariance, with a RecursiveArrival", C, recursive_horizon) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(recursive_horizon, RecursiveHorizons);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: the MHE behind an InnovationGate", C, gated_horizon) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(gated_horizon, GatedHorizons);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: an LQG's filter, through the law", C, lqg_filter) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(lqg_filter, LqgFilters);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: an LQGI's filter, through the law", C, lqgi_filter) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(lqgi_filter, LqgiFilters);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: an MPC's filter, through the law", C, mpc_filter) { check_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(mpc_filter, MpcFilters);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: ExtendedKalmanFilter, on each model and reading", C, extended_filter) { check_model_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(extended_filter, ExtendedFilters);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: UnscentedKalmanFilter, on each model and reading", C, unscented_filter) { check_model_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(unscented_filter, UnscentedFilters);

TEST_CASE_TEMPLATE_DEFINE("The estimator contract: SerialArmPoseFilter, every combination of options, with and without a stroke", C, arm_pose_filter) { check_arm_contract<C>(); }
TEST_CASE_TEMPLATE_APPLY(arm_pose_filter, ArmPoseFilters);
TEST_CASE_TEMPLATE("The estimator contract: a refused setter changes nothing on the error-state filters, the ESO, the StateVariableFilter, and the EncoderTracker", T, float, double) {
    const T    nan = runtime_nan<T>();
    const T    inf = runtime_inf<T>();
    const auto close = [](const auto& a, const auto& b) { return within_ulps(a, b, T{4}, T{1}); };

    SUBCASE("ErrorStateKalmanFilter") {
        ErrorStateKalmanFilter<2, T> eskf{{.Q = Matrix<2, 2, T>::identity()}, design::InitialCovariance{.P0 = Matrix<2, 2, T>::identity()}};
        const auto                   tick = [](auto& f) {
            f.predict(Matrix<2, 2, T>{}, static_cast<T>(0.01));
            f.update_innovation(ColVec{handed_over(static_cast<T>(0.5))}, Matrix{{T{1}, T{0}}}, Matrix{{T{1}}});
        };
        tick(eskf);
        const auto refuse = [](auto& f) {
            with_a_bad_entry(ColVec<2, T>{}, [&](const ColVec<2, T>& bad) {
                CHECK_FALSE(f.set_error_state(bad));
                CHECK_FALSE(f.reset(bad, Matrix<2, 2, T>::identity()));
            });
            for (const auto& bad : not_covariances<2, T>()) {
                CHECK_FALSE(f.reset(ColVec<2, T>{}, bad));
            }
        };
        check_refusals(eskf, refuse, tick, [&](const auto& a, const auto& b) { return close(a.error_state(), b.error_state()) && close(a.covariance(), b.covariance()); });
    }

    SUBCASE("INSNavigator") {
        INSNavigator nav{design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2}).as<T>(), NavFrame::ENU};
        const auto   tick = [](auto& n) {
            n.predict(IMUSample<T>{.gyro = {handed_over(static_cast<T>(0.1)), T{0}, T{0}}, .accel = {T{0}, T{0}, static_cast<T>(9.8)}}, static_cast<T>(0.01));
            n.update_position(Vec3<T>{handed_over(T{1}), T{0}, T{0}});
        };
        tick(nav);
        const auto refuse = [&](auto& n) {
            const auto                  P0 = n.filter().covariance();
            damp::array<INSState<T>, 7> bad{};
            bad[0].q = Quaternion<T>{nan, T{0}, T{0}, T{0}};
            bad[1].q = Quaternion<T>{T{0}, T{0}, T{0}, T{0}}; // no orientation
            bad[2].q = Quaternion<T>{T{1}, T{0}, inf, T{0}};
            bad[3].v[1] = nan;
            bad[4].p[2] = inf;
            bad[5].b_g[0] = nan;
            bad[6].b_a[2] = nan;
            for (const INSState<T>& x : bad) {
                CHECK_FALSE(n.set_state(x));
                CHECK_FALSE(n.reset(x, P0));
            }
            for (const auto& P : not_covariances<kInsErrorDim, T>()) {
                CHECK_FALSE(n.reset(INSState<T>{}, P));
            }
        };
        check_refusals(nav, refuse, tick, [&](const auto& a, const auto& b) { return close(a.state().p, b.state().p) && close(a.state().v, b.state().v) && close(a.filter().covariance(), b.filter().covariance()); });
        INSState<T> x0{};
        x0.p[0] = T{3};
        CHECK(nav.set_state(x0));
        CHECK(nav.state().p[0] == T{3});
        CHECK(nav.reset(x0, Matrix<kInsErrorDim, kInsErrorDim, T>::identity()));
        CHECK(nav.filter().covariance() == Matrix<kInsErrorDim, kInsErrorDim, T>::identity());
    }

    SUBCASE("ESKFOrientationFilter") {
        ESKFOrientationFilter filter{design::eskf_imu({.gyro_density = 0.003, .gyro_bias_walk = 0.0001, .accel_std = 0.3}).as<T>()};
        const auto            tick = [](auto& f) { f.step(Vec3<T>{handed_over(static_cast<T>(0.2)), T{0}, static_cast<T>(-9.8)}, Vec3<T>{static_cast<T>(0.1), T{0}, T{0}}, static_cast<T>(0.01)); };
        tick(filter);
        const auto refuse = [](auto& f) {
            for (const auto& bad : not_covariances<6, T>()) {
                CHECK_FALSE(f.set_covariance(bad));
                CHECK_FALSE(f.reset(Quaternion<T>::identity(), Vec3<T>{}, bad));
            }
        };
        check_refusals(filter, refuse, tick, [&](const auto& a, const auto& b) { return close(ColVec{a.orientation().w(), a.orientation().x()}, ColVec{b.orientation().w(), b.orientation().x()}) && close(a.covariance(), b.covariance()); });
    }

    SUBCASE("ESO, on every store") {
        static constexpr auto kEso = design::eso<2>({.bandwidth = 40.0, .b0 = 20.0}, 1e-3);
        const auto            check = [&](auto eso) {
            const auto tick = [](auto& o) { o.step(ColVec{handed_over(T{1})}, ColVec{handed_over(static_cast<T>(0.1))}); };
            tick(eso);
            check_refusals(
                eso, [](auto& o) { with_a_bad_entry(ColVec<3, T>{}, [&](const ColVec<3, T>& bad) { CHECK_FALSE(o.reset(bad)); }); }, tick, [&](const auto& a, const auto& b) { return close(a.state(), b.state()); }
            );
            CHECK(eso.reset(ColVec{T{1}, T{0}, T{0}}));
            CHECK(eso.output() == T{1});
        };
        check(Law<kEso, T>{});
        check(typename Law<kEso, T>::Tunable{});
        check(typename Law<kEso, T>::Dense{kEso.as<T>()});
    }

    SUBCASE("StateVariableFilter") {
        StateVariableFilter<2, T> svf{design::state_variable_filter({.cutoff = 50.0}, 1e-3).as<T>()};
        const auto                tick = [](auto& f) { f.step(ColVec{handed_over(T{1}), handed_over(T{2})}); };
        tick(svf);
        check_refusals(
            svf, [](auto& f) { with_a_bad_entry(ColVec<2, T>{}, [&](const ColVec<2, T>& bad) { CHECK_FALSE(f.reset(bad)); }); }, tick,
            [&](const auto& a, const auto& b) { return close(ColVec{a[0].x, a[1].dx}, ColVec{b[0].x, b[1].dx}); }
        );
        CHECK(svf.reset(ColVec{T{3}, T{4}}));
        CHECK(svf[1].x == T{4});
        svf.reset();
        CHECK(svf[1].x == T{0});
    }

    SUBCASE("EncoderTracker, on every store") {
        static constexpr auto kTracker = design::encoder_tracker({.bandwidth = 1000.0}, 1e-4);
        const auto            check = [&](auto tracker) {
            const auto tick = [](auto& t) {
                t.predict(static_cast<T>(1e-4));
                t.update(SplitReal<T>{handed_over(T{7})}, static_cast<T>(1e-4));
            };
            tick(tracker);
            const auto refuse = [&](auto& t) {
                with_a_bad_entry(ColVec<2, T>{}, [&](const ColVec<2, T>& bad) { CHECK_FALSE(t.reset(bad)); });
                CHECK_FALSE(t.reset(SplitReal<T>{nan}, T{0}));
                CHECK_FALSE(t.reset(SplitReal<T>{T{1}}, inf));
            };
            check_refusals(tracker, refuse, tick, [&](const auto& a, const auto& b) { return close(ColVec{a.position().value(), a.velocity()}, ColVec{b.position().value(), b.velocity()}); });
        };
        check(Law<kTracker, T>{});
        check(typename Law<kTracker, T>::Tunable{});
        check(typename Law<kTracker, T>::Dense{kTracker.template as<T>()});
    }
}

TEST_CASE("The estimator contract: a store with an option left out is no larger than with it") {
    check_pays_for_use(static_cast<KalmanObservers*>(nullptr));
    check_pays_for_use(static_cast<PlacedObservers*>(nullptr));
    check_pays_for_use(static_cast<GivenObservers*>(nullptr));
    check_pays_for_use(static_cast<KalmanFilters*>(nullptr));
    check_pays_for_use(static_cast<KalmanTables*>(nullptr));
    check_pays_for_use(static_cast<PlacedTables*>(nullptr));
    check_pays_for_use(static_cast<Horizons*>(nullptr));
    check_pays_for_use(static_cast<RecursiveHorizons*>(nullptr));
    check_pays_for_use(static_cast<GatedHorizons*>(nullptr));
    check_pays_for_use(static_cast<LqgFilters*>(nullptr));
    check_pays_for_use(static_cast<LqgiFilters*>(nullptr));
    check_pays_for_use(static_cast<MpcFilters*>(nullptr));
    check_pays_for_use(static_cast<ArmPoseFilters*>(nullptr));
}
