// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/scheduled.hpp"

/**
 * @file schedule_tables.hpp
 * @brief What a scheduled Law stores and how it moves between designs: what each family schedules, the
 *        tables of gains and of regimes, and the envelope whose structure holds every point's design
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/controllers/mpc_types.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/scheduled_types.hpp"
#include "damp/controllers/state_feedback_runtime.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman_filter.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::detail {

// ---- what a family schedules -----------------------------------------------------------

/**
 * @brief What a family's design schedules, specialized by each family that has a scheduled law
 *        (none here: the primary has no members)
 *
 * | Member | What it is |
 * | --- | --- |
 * | `gains_t<T>` | what is interpolated, in the runtime's scalar |
 * | `gains_of<T>(design)` | a design's gains in T |
 * | `same_rest(a, b)` | whether two designs agree in everything but their gains |
 * | `envelope(designs)` | a design whose structure holds every point's: the live law's on `Law<kTable, T>` |
 * | `blend(a, b, t)` | a + t·(b − a), entry by entry: a gain equal at both ends stays it exactly |
 * | `install(live, g)` | the gains g installed on the live law, its command kept where its memory would move it |
 *
 * A family whose designs cannot be blended (an MPC's) has its law run one at a time, a regime, and gives in
 * place of `gains_t`, `gains_of`, and `blend`:
 *
 * | Member | What it is |
 * | --- | --- |
 * | `selects` | true |
 * | `regime_of<Live>(design)` | what the live law of type Live takes of a design on a switch |
 */
template<typename Design>
struct schedule_family {};

/** @brief A design whose table is switched, one design in force at a time, not interpolated. */
template<typename Design>
concept selected_design = requires { requires schedule_family<Design>::selects; };

/** @brief A design some family schedules. */
template<typename Design>
concept schedulable_design = selected_design<Design> || requires { typename schedule_family<Design>::template gains_t<double>; };

/** @brief Whether two lists of indices are the same, in the same order. */
template<size_t N>
[[nodiscard]] constexpr bool same_list(const damp::array<size_t, N>& a, const damp::array<size_t, N>& b) {
    bool same = true;
    for (size_t i = 0; i < N; ++i) {
        same = same && a[i] == b[i];
    }
    return same;
}

/** @brief Whether two boxes are the same, end by end. */
template<size_t N, typename T>
[[nodiscard]] constexpr bool same_box(const Bounds<N, T>& a, const Bounds<N, T>& b) {
    return a.lower == b.lower && a.upper == b.upper;
}

/** @brief a + t·(b − a), entry by entry: where a and b are equal, a exactly. */
template<typename V, typename T>
[[nodiscard]] constexpr V lerp_entries(const V& a, const V& b, T t) {
    return V(a + (V(b - a) * t));
}

/** @brief The union of the matrices' structures: Σ|mᵢ|, nonzero wherever any is. */
template<size_t NP, typename D, typename Get>
[[nodiscard]] constexpr auto union_of(const damp::array<D, NP>& designs, Get get) {
    auto out = get(designs[0]);
    for (size_t i = 0; i < out.rows(); ++i) {
        for (size_t j = 0; j < out.cols(); ++j) {
            auto sum = damp::abs(out(i, j));
            for (size_t p = 1; p < NP; ++p) {
                sum += damp::abs(get(designs[p])(i, j));
            }
            out(i, j) = sum;
        }
    }
    return out;
}

/**
 * @brief The envelope of one scalar gain over the points: its value where every point has the same,
 *        else one that holds the term (a weight @p general other than 0 and 1, or the largest
 *        magnitude)
 */
template<size_t NP, typename D, typename Get, typename U>
[[nodiscard]] constexpr U gain_envelope(const damp::array<D, NP>& designs, Get get, U general) {
    const U first = get(designs[0]);
    bool    same = true;
    U       largest{0};
    for (size_t p = 0; p < NP; ++p) {
        same = same && (get(designs[p]) == first);
        largest = damp::max(largest, damp::abs(get(designs[p])));
    }
    if (same) {
        return first;
    }
    return damp::isfinite(general) ? general : largest;
}

/** @brief A table's operating point where its designs are about none: nothing to interpolate. */
struct NoSchedulePoint {};

/** @brief The point a table of @p Design interpolates: @p Point where the design is about one, else none (NoSchedulePoint). */
template<typename Design, typename Point>
using schedule_point_t = damp::conditional_t<Design::kPoint, Point, NoSchedulePoint>;

/** @brief Each field of the points @p a and @p b a share @p t of the way, a + t·(b − a). */
template<size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr design::OperatingPoint<NX, NU, NY, T> lerp_point(const design::OperatingPoint<NX, NU, NY, T>& a, const design::OperatingPoint<NX, NU, NY, T>& b, T t) {
    return {lerp_entries(a.x, b.x, t), lerp_entries(a.u, b.u, t), lerp_entries(a.y, b.y, t)};
}

// ---- PID ------------------------------------------------------------------------------

/** @brief What a PID's table interpolates: its gains, and its point u_op and y_op where its designs are about one. */
template<typename Gains, typename Point>
struct PidScheduleGains {
    Gains                       gains{}; ///< Kp, Kᵢ, K_d, T_f, b, c, and the tracking time
    [[no_unique_address]] Point point{}; ///< u_op and y_op (empty about no point)
};

/**
 * @brief A PID's table: its gains are interpolated, Kp, Kᵢ, K_d, T_f, b, c, and the tracking time,
 *        and its operating point where its designs are about one. The integral state is the I term
 *        in u's units, so set_gains leaves the command where it is at rest, and a move of u_op is
 *        taken back from the I term: u_op + I stays.
 */
template<typename U, Holds Parts>
struct schedule_family<design::PIDResult<U, Parts>> {
    using Design = design::PIDResult<U, Parts>; ///< The point's design

    template<typename T>
    using gains_t = PidScheduleGains<design::PIDGains<T>, schedule_point_t<Design, design::OperatingPoint<0, 1, 1, T>>>; ///< What is interpolated

    /** @brief The design's gains and point in T. */
    template<typename T>
    [[nodiscard]] static constexpr gains_t<T> gains_of(const Design& d) {
        gains_t<T> g{};
        g.gains = damp::as<T>(d.gains);
        if constexpr (Design::kPoint) {
            g.point = damp::as<T>(d.operating_point);
        }
        return g;
    }

    /** @brief Whether @p a and @p b agree in their sample period, their limits, and their handover. */
    [[nodiscard]] static constexpr bool same_rest(const Design& a, const Design& b) {
        bool same = a.Ts == b.Ts && same_box(a.limits.actuator, b.limits.actuator) && same_box(a.limits.actuator_rate, b.limits.actuator_rate)
                 && same_box(a.limits.integral, b.limits.integral);
        if constexpr (Design::kHandover) {
            same = same && a.fade_time == b.fade_time;
        }
        return same;
    }

    /** @brief Point 0's design with gains that hold every term some point has: the structure of the live law. */
    template<size_t NP>
    [[nodiscard]] static constexpr Design envelope(const damp::array<Design, NP>& designs) {
        constexpr U kAny = damp::numeric_limits<U>::quiet_NaN(); // a gain: the largest magnitude where the points differ
        constexpr U kWeight{0.5};                                // a setpoint weight: neither 0 nor 1 where the points differ
        Design      e = designs[0];
        e.gains.Kp = gain_envelope(designs, [](const Design& d) { return d.gains.Kp; }, kAny);
        e.gains.Ki = gain_envelope(designs, [](const Design& d) { return d.gains.Ki; }, kAny);
        e.gains.Kd = gain_envelope(designs, [](const Design& d) { return d.gains.Kd; }, kAny);
        e.gains.Tf = gain_envelope(designs, [](const Design& d) { return d.gains.Tf; }, kAny);
        e.gains.tracking_time = gain_envelope(designs, [](const Design& d) { return d.gains.tracking_time; }, kAny);
        e.gains.b = gain_envelope(designs, [](const Design& d) { return d.gains.b; }, kWeight);
        e.gains.c = gain_envelope(designs, [](const Design& d) { return d.gains.c; }, kWeight);
        return e;
    }

    /** @brief The gains and the point a share @p t of the way from @p a to @p b, each a + t·(b − a). */
    template<typename T>
    [[nodiscard]] static constexpr gains_t<T> blend(const gains_t<T>& a, const gains_t<T>& b, T t) {
        gains_t<T> g{};
        g.gains.Kp = lerp_entries(a.gains.Kp, b.gains.Kp, t);
        g.gains.Ki = lerp_entries(a.gains.Ki, b.gains.Ki, t);
        g.gains.Kd = lerp_entries(a.gains.Kd, b.gains.Kd, t);
        g.gains.Tf = lerp_entries(a.gains.Tf, b.gains.Tf, t);
        g.gains.b = lerp_entries(a.gains.b, b.gains.b, t);
        g.gains.c = lerp_entries(a.gains.c, b.gains.c, t);
        g.gains.tracking_time = lerp_entries(a.gains.tracking_time, b.gains.tracking_time, t);
        if constexpr (Design::kPoint) {
            g.point = lerp_point(a.point, b.point, t);
        }
        return g;
    }

    /**
     * @brief Install @p g on @p live, all or none: its set_gains, which keeps the I term, then about a
     *        point its set_operating_point, with the move of u_op taken back from the I term (clamped
     *        into its box), so u_op + I, the command at rest, stays where it was
     */
    template<typename Live, typename T>
    [[nodiscard]] static constexpr bool install(Live& live, const gains_t<T>& g) {
        if constexpr (Design::kPoint) {
            if (!point_finite(g.point)) {
                return false;
            }
        }
        if (!live.set_gains(g.gains)) {
            return false;
        }
        if constexpr (Design::kPoint) {
            const T moved = formed(T(g.point.u(0) - live.operating_point().u(0))); // Δu_op, formed once
            static_cast<void>(live.set_operating_point(g.point));                  // finite: checked above
            if constexpr (requires { live.set_i_term(T{}); }) {
                live.set_i_term(live.i_term() - moved);
            }
        }
        return true;
    }
};

// ---- the filters ------------------------------------------------------------------------

/** @brief The sum of the matrices: positive definite where each is, so its factor holds the structure of each one's. */
template<size_t NP, typename D, typename Get>
[[nodiscard]] constexpr auto sum_of(const damp::array<D, NP>& designs, Get get) {
    auto out = get(designs[0]);
    for (size_t p = 1; p < NP; ++p) {
        out = decltype(out)(out + get(designs[p]));
    }
    return out;
}

/** @brief What a filter's table interpolates: its model, its innovation gain, and where its runtime reports the NIS, the whitener of its innovation. */
template<typename Model, typename Gain, typename Whitener>
struct FilterScheduleGains {
    Model                          model{}; ///< A, B, C, D, and Ts
    Gain                           M{};     ///< The innovation gain
    [[no_unique_address]] Whitener W{};     ///< W, lower triangular, ‖W ν‖² the NIS (0 × 0: the runtime reports none)
};

/**
 * @brief A filter's table (design::observer, design::kalman, and an LQ law's filter): the model A, B,
 *        C, D, the innovation gain M, and the whitener of a runtime that reports the NIS are
 *        interpolated. The estimate does not move on a change of schedule: only the next prediction
 *        and correction do.
 *
 * @tparam Filter The point's filter design, an ObserverResult
 * @tparam NW     The whitener's size: the readings where the runtime reports the NIS (a Kalman
 *                design's own observer), 0 where it does not (a gain placed or given, a law's filter)
 */
template<typename Filter, size_t NW>
struct filter_schedule {
    static constexpr size_t NX = Filter::NX; ///< The filter's states
    static constexpr size_t NU = Filter::NU; ///< Inputs
    static constexpr size_t NY = Filter::NY; ///< Readings

    template<typename T>
    using gains_t = FilterScheduleGains<StateSpace<NX, NU, NY, T>, Matrix<NX, NY, T>, Matrix<NW, NW, T>>; ///< What is interpolated

    /** @brief The filter's model, gain, and whitener in T. */
    template<typename T>
    [[nodiscard]] static constexpr gains_t<T> gains_of(const Filter& d) {
        gains_t<T> g{};
        g.model = {.A = damp::as<T>(d.sys.A), .B = damp::as<T>(d.sys.B), .C = damp::as<T>(d.sys.C), .D = damp::as<T>(d.sys.D), .Ts = static_cast<T>(d.sys.Ts)};
        g.M = damp::as<T>(d.M);
        if constexpr (NW > 0) {
            const auto W = innovation_whitener(d.sys.C, d.P, d.sys.H, d.R); // in the design's scalar, as the runtime forms it from a design
            if (W) {
                g.W = damp::as<T>(*W);
            }
        }
        return g;
    }

    /**
     * @brief Whether @p a and @p b agree in their sample period, their box on d̂, and about no point
     *        their start (about one, a law's set_operating_point keeps the start absolute)
     */
    [[nodiscard]] static constexpr bool same_rest(const Filter& a, const Filter& b) {
        bool same = a.sys.Ts == b.sys.Ts && same_box(a.limits.disturbance, b.limits.disturbance);
        if constexpr (has(Filter::kStart, FilterStart::estimate) && !Filter::kPoint) {
            same = same && a.x0 == b.x0;
        }
        return same;
    }

    /**
     * @brief Point 0's filter with A, B, C, D, and M nonzero wherever some point's are, and for a
     *        Kalman design P and R the points' sums, whose whitener has a place for each point's
     */
    template<size_t NP>
    [[nodiscard]] static constexpr Filter envelope(const damp::array<Filter, NP>& filters) {
        Filter e = filters[0];
        e.sys.A = union_of(filters, [](const Filter& f) { return f.sys.A; });
        e.sys.B = union_of(filters, [](const Filter& f) { return f.sys.B; });
        e.sys.C = union_of(filters, [](const Filter& f) { return f.sys.C; });
        e.sys.D = union_of(filters, [](const Filter& f) { return f.sys.D; });
        e.M = union_of(filters, [](const Filter& f) { return f.M; });
        if constexpr (Filter::kKalman) {
            e.sys.H = union_of(filters, [](const Filter& f) { return f.sys.H; });
            e.P = sum_of(filters, [](const Filter& f) { return f.P; });
            e.R = sum_of(filters, [](const Filter& f) { return f.R; });
        }
        return e;
    }

    /** @brief The model, gain, and whitener a share @p t of the way from @p a to @p b, each entry a + t·(b − a). */
    template<typename T>
    [[nodiscard]] static constexpr gains_t<T> blend(const gains_t<T>& a, const gains_t<T>& b, T t) {
        gains_t<T> g{};
        g.model = {
            .A = lerp_entries(a.model.A, b.model.A, t),
            .B = lerp_entries(a.model.B, b.model.B, t),
            .C = lerp_entries(a.model.C, b.model.C, t),
            .D = lerp_entries(a.model.D, b.model.D, t),
            .Ts = a.model.Ts
        };
        g.M = lerp_entries(a.M, b.M, t);
        if constexpr (NW > 0) {
            g.W = lerp_entries(a.W, b.W, t); // lower triangular with a positive diagonal at both ends, so between them
        }
        return g;
    }

    /** @brief Whether @p filter has a place for @p g. */
    template<typename F, typename T>
    [[nodiscard]] static constexpr bool admits(const F& filter, const gains_t<T>& g) {
        return Access::schedule_admits(filter, g.model, g.M, g.W);
    }

    /** @brief Install @p g on @p filter, all or none, its estimate kept. */
    template<typename F, typename T>
    [[nodiscard]] static constexpr bool install(F& filter, const gains_t<T>& g) {
        return Access::take_schedule(filter, g.model, g.M, g.W);
    }
};

/** @brief What a filter design's own table interpolates: the filter's model, gain, and whitener, and its plant's point where its designs are about one. */
template<typename Filter, typename Point>
struct FilterTableGains {
    Filter                      filter{}; ///< The model, the innovation gain, and the whitener (filter_schedule)
    [[no_unique_address]] Point point{};  ///< The plant's operating point (empty about none)
};

/**
 * @brief A filter design's own table: the observer of a Kalman design blends the whitener its NIS
 *        reads. About a point, the plant's point is taken from the point on each design's model and
 *        blended, and the runtime moves to it with set_operating_point, its estimate kept absolute.
 */
template<ObserverShape S, typename U, typename Spec, FilterStart Init>
struct schedule_family<design::ObserverResult<S, U, Spec, Init>> {
    using Design = design::ObserverResult<S, U, Spec, Init>;            ///< The point's design
    using Filter = filter_schedule<Design, Design::kKalman ? S.ny : 0>; ///< The model, the gain, and the whitener

    template<typename T>
    using gains_t = FilterTableGains<typename Filter::template gains_t<T>, schedule_point_t<Design, design::OperatingPoint<S.nxp, S.nup, S.ny, T>>>; ///< What is interpolated

    /** @brief The design's model, gain, whitener, and plant's point in T. */
    template<typename T>
    [[nodiscard]] static constexpr gains_t<T> gains_of(const Design& d) {
        gains_t<T> g{};
        g.filter = Filter::template gains_of<T>(d);
        if constexpr (Design::kPoint) {
            g.point = damp::as<T>(plant_point<S.nxp, S.nup>(d.operating_point));
        }
        return g;
    }

    /**
     * @brief Whether the point on @p d 's model is one a plant's point places there (filter_point):
     *        u_op in each input delay state, y_op in each late reading's, so the plant's point holds
     *        all of it
     */
    [[nodiscard]] static constexpr bool point_on_plant(const Design& d) {
        const auto placed = filter_point<S.nxe(), S.nu>(plant_point<S.nxp, S.nup>(d.operating_point), Design::kPlant);
        return placed.x == d.operating_point.x && placed.u == d.operating_point.u && placed.y == d.operating_point.y;
    }

    /**
     * @brief Whether @p a and @p b agree in their sample period and their box on d̂ (filter_schedule),
     *        and about a point whether each point on the model is a plant's (point_on_plant). The
     *        start is point 0's, which set_operating_point keeps absolute, as on an LQG's filter.
     */
    [[nodiscard]] static constexpr bool same_rest(const Design& a, const Design& b) {
        bool same = Filter::same_rest(a, b);
        if constexpr (Design::kPoint) {
            same = same && point_on_plant(a) && point_on_plant(b);
        }
        return same;
    }

    /** @brief Point 0's filter with the structure of every point's (filter_schedule::envelope). */
    template<size_t NP>
    [[nodiscard]] static constexpr Design envelope(const damp::array<Design, NP>& filters) {
        return Filter::envelope(filters);
    }

    /** @brief The model, gain, whitener, and point a share @p t of the way from @p a to @p b, each entry a + t·(b − a). */
    template<typename T>
    [[nodiscard]] static constexpr gains_t<T> blend(const gains_t<T>& a, const gains_t<T>& b, T t) {
        gains_t<T> g{};
        g.filter = Filter::blend(a.filter, b.filter, t);
        if constexpr (Design::kPoint) {
            g.point = lerp_point(a.point, b.point, t);
        }
        return g;
    }

    /**
     * @brief Install @p g on @p filter, all or none: the model, gain, and whitener, then about a point
     *        its set_operating_point, which places the plant's point on the model and keeps the
     *        estimate absolute
     */
    template<typename F, typename G>
    [[nodiscard]] static constexpr bool install(F& filter, const G& g) {
        if constexpr (Design::kPoint) {
            if (!point_finite(g.point) || !Filter::admits(filter, g.filter)) {
                return false;
            }
        }
        if (!Filter::install(filter, g.filter)) {
            return false;
        }
        if constexpr (Design::kPoint) {
            static_cast<void>(filter.set_operating_point(g.point)); // finite: checked above
        }
        return true;
    }
};

// ---- the LQ laws ---------------------------------------------------------------------------

/** @brief The target's maps an LQ table interpolates, in T: none (0 × 0) where the design has no target. */
template<typename Target, typename T>
struct lq_target_maps {
    using YRef = Matrix<0, 0, T>; ///< [x_t; u_t] per unit y_ref
    using D = Matrix<0, 0, T>;    ///< [x_t; u_t] per unit d
};

/** @brief A design's target. */
template<size_t NX, size_t NU, size_t ND, size_t NZ, typename U, TargetParts Parts, typename T>
struct lq_target_maps<SteadyStateTargetResult<NX, NU, ND, NZ, U, Parts>, T> {
    using YRef = Matrix<NX + NU, NZ, T>; ///< [x_t; u_t] per unit y_ref
    using D = Matrix<NX + NU, ND, T>;    ///< [x_t; u_t] per unit d
};

/** @brief An LQ law on the measured state's filter: none, nothing to interpolate. */
struct NoFilterSchedule {
    template<typename T>
    struct gains_t {}; ///< Nothing
};

/** @brief The filter's table of an LQ design whose law runs the filter @p Observer: its model and gain (filter_schedule), none on the measured state. */
template<typename Observer>
struct lq_filter_schedule {
    using type = NoFilterSchedule; ///< None
};

/** @brief An LQG's or an LQGI's filter: its model and gain, no whitener (a law's filter reports no NIS). */
template<ObserverShape S, typename U, typename Spec, FilterStart Init>
struct lq_filter_schedule<design::ObserverResult<S, U, Spec, Init>> {
    using type = filter_schedule<design::ObserverResult<S, U, Spec, Init>, 0>; ///< The model and the gain
};

/**
 * @brief What an LQ table interpolates: the gain, the target's maps where the design has a target,
 *        its filter's model and gain where it has one, and its operating point where it is about one
 */
template<typename KM, typename YRef, typename D, typename Filter, typename Point>
struct LqScheduleGains {
    KM                           K{};            ///< The gain on [x; ξ]
    YRef                         target_y_ref{}; ///< The target per unit y_ref (0 × 0: no target)
    D                            target_d{};     ///< The target per unit d (0 × 0: no target)
    [[no_unique_address]] Filter filter{};       ///< The filter's model and gain (empty on the measured state)
    [[no_unique_address]] Point  point{};        ///< The plant's operating point (empty about none)
};

/**
 * @brief An LQ law's table (LQR, LQI, LQG, LQGI): K, the target's maps, and a filter's model and
 *        gain are interpolated; the integrators keep their share of the command, K_ξ·ξ, across each
 *        blend, and the filter's estimate stays where it is
 */
template<LqShape S, typename U, typename Observer>
struct schedule_family<design::StateFeedbackResult<S, U, Observer>> {
    using Design = design::StateFeedbackResult<S, U, Observer>; ///< The point's design


    static constexpr size_t NI = S.ni;                    ///< Integrators
    static constexpr size_t NXL = S.nxl();                ///< The law's model: the columns of K before the integrators'
    static constexpr size_t NU = S.nu;                    ///< Inputs
    static constexpr size_t NK = S.nk();                  ///< K's columns
    static constexpr bool   kTarget = Design::kTarget;    ///< The law has a steady-state target
    static constexpr bool   kFilter = Design::kEstimated; ///< The law runs a filter (LQG, LQGI)

    using FilterSchedule = lq_filter_schedule<Observer>::type; ///< The filter's table, or none

    template<typename T>
    using gains_t = LqScheduleGains<
        Matrix<NU, NK, T>, typename lq_target_maps<typename Design::Target, T>::YRef, typename lq_target_maps<typename Design::Target, T>::D,
        typename FilterSchedule::template gains_t<T>, schedule_point_t<Design, design::OperatingPoint<S.nx, NU, S.nyp, T>>>; ///< What is interpolated

    /** @brief The design's gain and target maps in T. */
    template<typename T>
    [[nodiscard]] static constexpr gains_t<T> gains_of(const Design& d) {
        gains_t<T> g{};
        g.K = damp::as<T>(d.K);
        if constexpr (kTarget) {
            g.target_y_ref = damp::as<T>(d.target.target_y_ref);
            g.target_d = damp::as<T>(d.target.target_d);
        }
        if constexpr (kFilter) {
            g.filter = FilterSchedule::template gains_of<T>(d.estimator);
        }
        if constexpr (Design::kPoint) {
            g.point = damp::as<T>(d.operating_point);
        }
        return g;
    }

    /**
     * @brief Whether @p a and @p b agree in their sample period, their limits (a StateLimits'
     *        state and terms too), the outputs y_ref holds and the integrated ones, their tracking time, their
     *        pairing, their handover, and their filter's (filter_schedule::same_rest)
     */
    [[nodiscard]] static constexpr bool same_rest(const Design& a, const Design& b) {
        bool same = a.Ts == b.Ts && same_box(a.limits.actuator, b.limits.actuator) && same_box(a.limits.actuator_rate, b.limits.actuator_rate)
                 && same_box(a.limits.integral, b.limits.integral) && same_box(a.limits.disturbance, b.limits.disturbance)
                 && a.limits.demand.same(b.limits.demand);
        if constexpr (Design::kIntegral) {
            same = same && a.integral.Ci == b.integral.Ci && a.integral.Ci_x == b.integral.Ci_x && a.integral.Ci_u == b.integral.Ci_u
                && a.integral.step == b.integral.step && a.tracking_time == b.tracking_time
                && holds_any(a.integral.paired) == holds_any(b.integral.paired);
        }
        if constexpr (Design::kSelected) {
            same = same && same_list(a.integrated_entries, b.integrated_entries);
        }
        if constexpr (kTarget) {
            same = same && same_list(a.target.outputs, b.target.outputs);
        }
        if constexpr (Design::kHandover) {
            same = same && a.fade_time == b.fade_time;
        }
        if constexpr (kFilter) {
            same = same && FilterSchedule::same_rest(a.estimator, b.estimator);
        }
        return same;
    }

    /** @brief Point 0's design with K, the target's maps, the integrators' maps, and a filter's model and gain nonzero wherever some point's are: the structure of the live law. */
    template<size_t NP>
    [[nodiscard]] static constexpr Design envelope(const damp::array<Design, NP>& designs) {
        Design e = designs[0];
        e.K = union_of(designs, [](const Design& d) { return d.K; });
        if constexpr (kTarget) {
            e.target.target_y_ref = union_of(designs, [](const Design& d) { return d.target.target_y_ref; });
            e.target.target_d = union_of(designs, [](const Design& d) { return d.target.target_d; });
        }
        if constexpr (Design::kIntegral) {
            e.integral.unseen = union_of(designs, [](const Design& d) { return d.integral.unseen; });
            e.integral.paired = union_of(designs, [](const Design& d) { return d.integral.paired; });
        }
        if constexpr (kFilter) {
            damp::array<Observer, NP> filters{};
            for (size_t p = 0; p < NP; ++p) {
                filters[p] = designs[p].estimator;
            }
            e.estimator = FilterSchedule::envelope(filters);
        }
        return e;
    }

    /** @brief The gain and the target's maps a share @p t of the way from @p a to @p b, each entry a + t·(b − a). */
    template<typename T>
    [[nodiscard]] static constexpr gains_t<T> blend(const gains_t<T>& a, const gains_t<T>& b, T t) {
        gains_t<T> g{};
        g.K = lerp_entries(a.K, b.K, t);
        if constexpr (kTarget) {
            g.target_y_ref = lerp_entries(a.target_y_ref, b.target_y_ref, t);
            g.target_d = lerp_entries(a.target_d, b.target_d, t);
        }
        if constexpr (kFilter) {
            g.filter = FilterSchedule::blend(a.filter, b.filter, t);
        }
        if constexpr (Design::kPoint) {
            g.point = lerp_point(a.point, b.point, t);
        }
        return g;
    }

    /**
     * @brief Install @p g on @p live, all or none: K through its set_gains(K), which re-forms the
     *        integrators' maps, the target's maps, and the filter's model and gain, its estimate
     *        kept; then ξ moved through the new (∂u/∂ξ)⁺ so that K_ξ·ξ is what it was, exactly with
     *        at least as many integrators as inputs, and held in the range of its IntegralLimits
     *
     * With ∂u/∂ξ = −K_ξ and unwind = (∂u/∂ξ)⁺ of the new gain, ξ' = ξ + unwind·(K_ξ' − K_ξ)·ξ gives
     * −K_ξ'·ξ' = −K_ξ·ξ wherever −K_ξ' has full row rank.
     *
     * @see "Conditioning technique, a general anti-windup and bumpless transfer method" (Hanus,
     *      Kinnaert, and Henrotte, 1987)
     */
    template<typename Live, typename T>
    [[nodiscard]] static constexpr bool install(Live& live, const gains_t<T>& g) {
        if constexpr (kTarget) {
            using YRefStore = damp::remove_cvref_t<decltype(live.target.target_y_ref)>;
            using DStore = damp::remove_cvref_t<decltype(live.target.target_d)>;
            if (!store_admits<YRefStore>(g.target_y_ref) || !store_admits<DStore>(g.target_d)) {
                return false;
            }
        }
        if constexpr (kFilter) {
            if (!FilterSchedule::admits(live.estimator, g.filter)) {
                return false;
            }
        }
        if constexpr (Design::kPoint) {
            if (!point_finite(g.point)) {
                return false;
            }
        }
        const Matrix<NU, NK, T> before = live.gains();
        if (!live.set_gains(g.K)) {
            return false;
        }
        if constexpr (kFilter) {
            static_cast<void>(FilterSchedule::install(live.estimator, g.filter)); // admitted above: it takes
        }
        if constexpr (kTarget) {
            using YRefStore = damp::remove_cvref_t<decltype(live.target.target_y_ref)>;
            using DStore = damp::remove_cvref_t<decltype(live.target.target_d)>;
            live.target.target_y_ref = YRefStore(g.target_y_ref);
            live.target.target_d = DStore(g.target_d);
        }
        if constexpr (NI > 0) {
            const ColVec<NI, T> xi = live.integral.xi;
            const ColVec<NU, T> moved((mat::block<NU, NI>(g.K, 0, NXL) - mat::block<NU, NI>(before, 0, NXL)) * xi); // (K_ξ' − K_ξ)·ξ
            live.integral.xi = ColVec<NI, T>(xi + (live.integral.unwind * moved));
            live.integral.hold_share(live.K, Access::limits(live).integral);
        }
        if constexpr (Design::kPoint) {
            static_cast<void>(live.set_operating_point(g.point)); // finite: checked above. The target's offset is formed again from the new maps about the new point
        }
        return true;
    }
};

// ---- the MPC ------------------------------------------------------------------------------

/** @brief No disturbance model: a switch leaves the filter's estimate where it is. */
struct NoRefit {};

/** @brief What a switch puts in force on the live MPC: the QP with its solver prepared, the target's maps, and the point (MPCCore::Regime), its filter's model and gain where it has one, and what moves the estimate onto that model. */
template<typename Qp, typename Filter, typename Refit>
struct MpcRegime {
    Qp                           qp{};     ///< The QP's side: MPCCore::Regime
    [[no_unique_address]] Filter filter{}; ///< The filter's model and gain (empty on the measured state)
    [[no_unique_address]] Refit  refit{};  ///< The model's motion_inverse (empty without a disturbance model)
};

/**
 * @brief The [x̂; d̂] per unit of motion and reading, [x̂⁺ − x̂; ŷ], on a filter's model @p m whose last
 *        @p ND states are the disturbances: the pseudoinverse of [A − I, B_d; C, C_d], which
 *        FixedGainObserver::refit multiplies on a switch
 *
 * The matrix has full column rank where the design succeeded, so its QR gives it. 0, which leaves the
 * estimate where it is, where the scalar T loses that rank.
 */
template<size_t ND, StateSpaceModel Sys>
constexpr Matrix<Sys::states, Sys::states - ND + Sys::outputs, typename Sys::scalar> motion_inverse(const Sys& m) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    constexpr size_t        NXE = NX - ND;
    Matrix<NXE + NY, NX, T> motion{};
    mat::block<NXE, NX>(motion, 0, 0) = Matrix<NXE, NX, T>(mat::block<NXE, NX>(m.A, 0, 0));
    for (size_t i = 0; i < NXE; ++i) {
        motion(i, i) -= T{1};
    }
    mat::block<NY, NX>(motion, NXE, 0) = m.C;
    const auto qr = mat::qr_decompose(motion);
    const auto inverse = mat::solve(qr.R.upper_triangle(), Matrix<NX, NXE + NY, T>(qr.Q.transpose()));
    return inverse ? *inverse : Matrix<NX, NXE + NY, T>{};
}

/**
 * @brief An MPC's table: one design's QP at a time is in force, since a blend of two QPs is no
 *        design's. A switch replaces the QP, the target's maps, the point, and the filter's model
 *        and gain, each formed with the table; the input applied and the limits in force are
 *        absolute and stay, and so does the estimate, but where the filter holds a d̂: then [x̂; d̂]
 *        moves so that the next model predicts the motion the last one did (FixedGainObserver::refit).
 *
 * An LQ law's table does not move it: its filter's model is blended, and moves as the plant does with
 * the variable, where this one jumps halfway between two grid points, at which the plant does not.
 */
template<typename Qp, typename Observer, typename Target>
struct schedule_family<design::MPCResult<Qp, Observer, Target>> {
    using Design = design::MPCResult<Qp, Observer, Target>; ///< The point's design
    using T = Qp::scalar;                                   ///< Its scalar
    static constexpr bool selects = true;                   ///< One design at a time is in force

    static constexpr size_t kDisturbances = Design::shape.nd; ///< The disturbances its filter estimates (0: none, or no filter)

    using FilterSchedule = lq_filter_schedule<Observer>::type; ///< The filter's model and gain, or none

    /**
     * @brief Whether @p a and @p b agree in their sample period, their limits and the outputs and
     *        states those bound, their coupled limits, their integer inputs, the outputs y_ref holds, and
     *        their filter's (filter_schedule::same_rest)
     */
    [[nodiscard]] static constexpr bool same_rest(const Design& a, const Design& b) {
        bool same = a.mpc.Ts == b.mpc.Ts && same_box(a.limits.actuator, b.limits.actuator) && same_box(a.limits.actuator_rate, b.limits.actuator_rate)
                 && same_box(a.limits.output, b.limits.output) && same_box(a.limits.state, b.limits.state) && same_box(a.limits.disturbance, b.limits.disturbance)
                 && same_list(a.mpc.constraints.y_outputs, b.mpc.constraints.y_outputs) && same_list(a.mpc.constraints.x_states, b.mpc.constraints.x_states)
                 && same_list(a.target.outputs, b.target.outputs);
        if constexpr (Design::shape.ncl > 0) { // what each coupled limit reads, which set_limits' ends are on
            same = same && same_box(a.limits.coupled, b.limits.coupled) && a.mpc.coupling.Eu == b.mpc.coupling.Eu && a.mpc.coupling.Edu == b.mpc.coupling.Edu
                && a.mpc.coupling.Ey == b.mpc.coupling.Ey;
        }
        if constexpr (Design::shape.nui > 0) {
            same = same && same_list(a.mpc.integer_inputs, b.mpc.integer_inputs);
        }
        if constexpr (Design::kEstimated) {
            same = same && FilterSchedule::same_rest(a.estimator, b.estimator);
        }
        return same;
    }

    /** @brief Point 0's design with its filter's model and gain nonzero wherever some point's are: the structure of the live law, whose QP is dense. */
    template<size_t NP>
    [[nodiscard]] static constexpr Design envelope(const damp::array<Design, NP>& designs) {
        Design e = designs[0];
        if constexpr (Design::kEstimated) {
            damp::array<Observer, NP> filters{};
            for (size_t p = 0; p < NP; ++p) {
                filters[p] = designs[p].estimator;
            }
            e.estimator = FilterSchedule::envelope(filters);
        }
        return e;
    }

    /** @brief What the law @p Live, of this scalar, takes of @p d on a switch: that of one built from it. */
    template<typename Live>
    [[nodiscard]] static constexpr auto regime_of(const Design& d) {
        const auto qp = Access::regime(Live(design_for<Live, T>(d)));
        using QpRegime = damp::remove_cvref_t<decltype(qp)>;
        if constexpr (kDisturbances > 0) {
            const auto filter = FilterSchedule::template gains_of<T>(d.estimator);
            const auto refit = motion_inverse<kDisturbances>(filter.model);
            return MpcRegime<QpRegime, damp::remove_cvref_t<decltype(filter)>, damp::remove_cvref_t<decltype(refit)>>{qp, filter, refit};
        } else if constexpr (Design::kEstimated) {
            return MpcRegime<QpRegime, typename FilterSchedule::template gains_t<T>, NoRefit>{qp, FilterSchedule::template gains_of<T>(d.estimator), {}};
        } else {
            return MpcRegime<QpRegime, NoFilterSchedule, NoRefit>{qp, {}, {}};
        }
    }

    /** @brief Put @p next in force on @p live, all or none: the estimate moved onto the next model where it holds a d̂, the filter's model and gain, then the QP, the target's maps, and the point. */
    template<typename Live, typename Regime>
    [[nodiscard]] static constexpr bool install(Live& live, const Regime& next) {
        if constexpr (Design::kEstimated) {
            if (!FilterSchedule::admits(live.estimator, next.filter)) {
                return false; // it admits every point's: the envelope's structure, or dense
            }
            if constexpr (kDisturbances > 0) {
                Access::refit_filter(live, next.qp, next.filter.model, next.refit); // before the model and the point it is read on go
            }
            static_cast<void>(FilterSchedule::install(live.estimator, next.filter)); // admitted above: it takes
        }
        Access::take_regime(live, next.qp);
        return true;
    }
};

// ---- the table ------------------------------------------------------------------------

/**
 * @brief A table's points and gains in the runtime's scalar @p T, and the inverse span of each
 *        segment, so a blend has no division
 *
 * @tparam Design The point's design type, whose schedule_family says what the gains are
 * @tparam NP     Grid points
 * @tparam T      The runtime's scalar
 */
template<typename Design, size_t NP, typename T>
struct GainTable {
    static constexpr bool selects = false;                      ///< The law blends two points' gains
    using point_design = Design;                                ///< The point's design type
    using Scalar = T;                                           ///< The runtime's scalar
    using Gains = schedule_family<Design>::template gains_t<T>; ///< What is interpolated
    static constexpr size_t kPoints = NP;                       ///< Grid points

    ColVec<NP, T>          points{};   ///< The scheduling variable at each grid point
    ColVec<NP - 1, T>      inv_span{}; ///< 1/(pᵢ₊₁ − pᵢ), per segment
    damp::array<Gains, NP> gains{};    ///< The gains at each grid point
};

/**
 * @brief A table's points and regimes in the runtime's scalar @p T, for a law that runs one design at a
 *        time (selected_design), and the boundaries it switches at
 *
 * @tparam Design The point's design type
 * @tparam Regime What the live law takes of a design (schedule_family::regime_of)
 * @tparam NP     Grid points
 * @tparam T      The runtime's scalar
 */
template<typename Design, typename Regime, size_t NP, typename T>
struct RegimeTable {
    static constexpr bool selects = true; ///< The law runs one point's design
    using point_design = Design;          ///< The point's design type
    using Scalar = T;                     ///< The runtime's scalar
    static constexpr size_t kPoints = NP; ///< Grid points

    ColVec<NP, T>           points{};      ///< The scheduling variable at each grid point
    ColVec<NP - 1, T>       boundary{};    ///< Halfway between each point and the next
    T                       hysteresis{0}; ///< How far past a boundary the law switches
    damp::array<Regime, NP> regimes{};     ///< What the law takes of each point's design

    /**
     * @brief The point whose design runs at @p at, from point @p now: @p now while @p at is inside its
     *        boundaries or past one by no more than the hysteresis, else the nearest
     */
    [[nodiscard]] constexpr size_t select(T at, size_t now) const {
        bool   stays = true;
        size_t nearest = 0;
        for (size_t k = 0; k + 1 < NP; ++k) { // the boundaries rise, so the ones next to now decide
            stays = stays && ((k < now) ? at >= boundary(k) - hysteresis : at <= boundary(k) + hysteresis);
            nearest += static_cast<size_t>(at > boundary(k));
        }
        return stays ? now : nearest;
    }
};

/** @brief The design type @p D in the scalar @p T: what a table in T names, whatever the scalar it was designed in. */
template<typename D, typename T>
using design_in = damp::remove_cvref_t<decltype(damp::as<T>(damp::declval<const D&>()))>;

/** @brief The table @p result as a GainTable in @p T. */
template<typename T, typename D, size_t NP, typename U>
[[nodiscard]] constexpr GainTable<design_in<D, T>, NP, T> gain_table_of(const design::ScheduleResult<D, NP, U>& result) {
    GainTable<design_in<D, T>, NP, T> t{};
    for (size_t i = 0; i < NP; ++i) {
        t.points(i) = static_cast<T>(result.points(i));
        t.gains[i] = schedule_family<design_in<D, T>>::template gains_of<T>(damp::as<T>(result.designs[i]));
    }
    for (size_t i = 0; i + 1 < NP; ++i) {
        const T span = t.points(i + 1) - t.points(i);
        t.inv_span(i) = damp::finite_positive(span) ? T{1} / span : T{0}; // 0 where T loses the gap: a table that does is refused (table_status_in)
    }
    return t;
}

/** @brief The table @p result in @p T for the live law @p Live: its regimes where the law runs one design at a time, else its gains (gain_table_of). */
template<typename Live, typename T, typename D, size_t NP, typename U>
[[nodiscard]] constexpr auto schedule_table_of(const design::ScheduleResult<D, NP, U>& result) {
    using Design = design_in<D, T>;
    if constexpr (selected_design<Design>) {
        using Family = schedule_family<Design>;
        using Regime = decltype(Family::template regime_of<Live>(damp::as<T>(result.designs[0])));
        RegimeTable<Design, Regime, NP, T> t{};
        for (size_t i = 0; i < NP; ++i) {
            t.points(i) = static_cast<T>(result.points(i));
            t.regimes[i] = Family::template regime_of<Live>(damp::as<T>(result.designs[i]));
        }
        for (size_t i = 0; i + 1 < NP; ++i) {
            t.boundary(i) = t.points(i) + (T{0.5} * (t.points(i + 1) - t.points(i)));
        }
        t.hysteresis = static_cast<T>(result.hysteresis);
        return t;
    } else {
        return gain_table_of<T>(result);
    }
}

/** @brief The table's type (schedule_table_of). */
template<typename Live, typename D, size_t NP, typename T>
using schedule_table_t = decltype(schedule_table_of<Live, T>(damp::declval<const design::ScheduleResult<design_in<D, T>, NP, T>&>()));

/**
 * @brief Whether the table @p result runs in @p T: its own status, `invalid_parameter` where two of its
 *        points collide in T (or one is not finite there), whose segment would have no span, or the
 *        status of a design that T refuses, an MPC's whose Hessian does not factor there
 */
template<typename T, typename D, size_t NP, typename U>
constexpr design::DesignStatus table_status_in(const design::ScheduleResult<D, NP, U>& result) {
    if (!result.success) {
        return result.status;
    }
    if (grid_failure<T>(result.points, result.hysteresis) < NP) {
        return design::DesignStatus::invalid_parameter;
    }
    if constexpr (selected_design<D>) {
        for (size_t i = 0; i < NP; ++i) {
            const auto design = damp::as<T>(result.designs[i]);
            if (!design.success) {
                return design.status;
            }
        }
    }
    return design::DesignStatus::ok;
}

/**
 * @brief The `constexpr` table @p Table's gains, or regimes of the law @p Live, in @p T, a constant of
 *        the type: `Law<kTable, T>`'s. A table that does not run in T (table_status_in) does not
 *        compile, the error naming its status.
 */
template<const auto& Table, typename T, typename Live>
inline constexpr auto schedule_table_in = [] {
    const design::DesignStatus status = table_status_in<T>(Table);
    if (status != design::DesignStatus::ok) {
        refuse_failed_design(status); // two points T does not tell apart: Law<kTable, T> does not compile
    }
    return schedule_table_of<Live, T>(Table);
}();

/** @brief A design whose structure holds every point's of the `constexpr` table @p Table: the live law of `Law<kTable, T>` runs on it. */
template<const auto& Table>
inline constexpr auto schedule_envelope = schedule_family<typename damp::remove_cvref_t<decltype(Table)>::point_design>::envelope(Table.designs);

} // namespace damp::detail
