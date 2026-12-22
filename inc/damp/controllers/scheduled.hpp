// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file scheduled.hpp
 * @brief Runs a table of designs over one scheduling variable, its gains interpolated between grid
 *        points: design::schedule, ScheduleResult, and Scheduled, which Law<kTable, T> deploys.
 *
 * docs/design/gain_scheduling.md gives the reasons: the interpolation, the bumpless handover, what
 * a scheduled Law stores, and how MATLAB®, wpimath, and Julia schedule gains.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/state_feedback_runtime.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman_filter.hpp"
#include "damp/estimation/sqrt_covariance.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace design {

/**
 * @brief Holds a table of designs over one scheduling variable, from design::schedule: the grid
 *        points, a design at each, and whether every one succeeded.
 *
 * Deploy it as `Law<kTable, T>`, whose `set_schedule(p)` interpolates the designs' gains about p.
 * Every design has the type `design_fn` returns, so the same sizes and the same options' kinds.
 *
 * @tparam Design The type of each point's design, such as `PIDResult<double>`
 * @tparam NP     The number of grid points, at least 2
 * @tparam T      The scalar of the points
 */
template<typename Design, size_t NP, typename T = double>
struct [[nodiscard]] ScheduleResult {
    static_assert(NP >= 2, "design::schedule: a table needs two points or more; a table of one point is its design.");

    using point_design = Design;          ///< The type of each point's design
    using scalar = T;                     ///< The scalar of the points
    static constexpr size_t kPoints = NP; ///< The number of grid points

    ColVec<NP, T>           points{};                            ///< The scheduling variable at each grid point, strictly increasing
    damp::array<Design, NP> designs{};                           ///< The design at each grid point
    bool                    success{false};                      ///< status == DesignStatus::ok
    DesignStatus            status{DesignStatus::not_converged}; ///< ok, a failed point's own status, invalid_parameter for the points, or not_schedulable
    size_t                  failed_point{NP};                    ///< The index of the point that failed or differs from point 0 (NP: none)

    /**
     * @brief The table with its points and every design in another scalar: failed with
     *        `invalid_parameter` at the first point that is not finite in U or not above the one
     *        before it there, two points U does not tell apart
     */
    template<typename U>
    [[nodiscard]] constexpr ScheduleResult<damp::remove_cvref_t<decltype(damp::as<U>(damp::declval<const Design&>()))>, NP, U> as() const {
        ScheduleResult<damp::remove_cvref_t<decltype(damp::as<U>(damp::declval<const Design&>()))>, NP, U> out{};
        out.points = damp::as<U>(points);
        for (size_t i = 0; i < NP; ++i) {
            out.designs[i] = damp::as<U>(designs[i]);
        }
        out.success = success;
        out.status = status;
        out.failed_point = failed_point;
        if (success) {
            for (size_t i = 0; i < NP; ++i) {
                if (!damp::isfinite(out.points(i)) || (i > 0 && !(out.points(i) > out.points(i - 1)))) { // both finite: the comparison is of numbers
                    out.success = false;
                    out.status = DesignStatus::invalid_parameter; // two points that U does not tell apart, or one past its range
                    out.failed_point = i;
                    break;
                }
            }
        }
        return out;
    }
};

} // namespace design

namespace detail {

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
 */
template<typename Design>
struct schedule_family {};

/** @brief A design some family schedules. */
template<typename Design>
concept schedulable_design = requires { typename schedule_family<Design>::template gains_t<double>; };

/** @brief Whether two boxes are the same, end by end. */
template<size_t N, typename T>
[[nodiscard]] constexpr bool same_box(const Bounds<N, T>& a, const Bounds<N, T>& b) {
    return a.lower == b.lower && a.upper == b.upper;
}

/**
 * @brief Whether two demand limits are the same: the state, each cap's box, its own terms, and the
 *        cap around it. What a limit takes of K is formed again from the gain in force, so a table
 *        whose limits are the same blends only K.
 */
template<size_t N, typename T, size_t C>
[[nodiscard]] constexpr bool same_demand(const DemandTerms<N, T, C>& a, const DemandTerms<N, T, C>& b) {
    bool same = a.state == b.state && same_box(a.lim, b.lim);
    for (size_t c = 0; c < C; ++c) {
        same = same && a.parent(c) == b.parent(c);
        for (size_t j = 0; j < N; ++j) {
            same = same && a.own(c, j) == b.own(c, j);
        }
    }
    return same;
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
            g.filter = FilterSchedule::template gains_of<T>(d.observer);
        }
        if constexpr (Design::kPoint) {
            g.point = damp::as<T>(d.operating_point);
        }
        return g;
    }

    /**
     * @brief Whether @p a and @p b agree in their sample period, their limits (a demand limit's
     *        caps too), their integrated outputs, their tracking time, their pairing, their handover,
     *        and their filter's (filter_schedule::same_rest)
     */
    [[nodiscard]] static constexpr bool same_rest(const Design& a, const Design& b) {
        bool same = a.Ts == b.Ts && same_box(a.limits.actuator, b.limits.actuator) && same_box(a.limits.actuator_rate, b.limits.actuator_rate)
                 && same_box(a.limits.integral, b.limits.integral) && same_box(a.limits.disturbance, b.limits.disturbance)
                 && same_demand(a.limits.demand, b.limits.demand);
        if constexpr (Design::kIntegral) {
            same = same && a.integral.Ci == b.integral.Ci && a.integral.Ci_x == b.integral.Ci_x && a.integral.Ci_u == b.integral.Ci_u
                && a.integral.step == b.integral.step && a.tracking_time == b.tracking_time
                && holds_any(a.integral.paired) == holds_any(b.integral.paired);
        }
        if constexpr (Design::kSelected) {
            for (size_t i = 0; i < NI; ++i) {
                same = same && a.integrated_entries[i] == b.integrated_entries[i];
            }
        }
        if constexpr (Design::kHandover) {
            same = same && a.fade_time == b.fade_time;
        }
        if constexpr (kFilter) {
            same = same && FilterSchedule::same_rest(a.observer, b.observer);
        }
        if constexpr (Design::kPointReference) {
            same = same && a.reference_map == b.reference_map;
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
                filters[p] = designs[p].observer;
            }
            e.observer = FilterSchedule::envelope(filters);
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
     *        at least as many integrators as inputs, and clamped into the integrators' box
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
            live.integral.xi = live.limits().integral.saturate(ColVec<NI, T>(xi + (live.integral.unwind * moved)));
        }
        if constexpr (Design::kPoint) {
            static_cast<void>(live.set_operating_point(g.point)); // finite: checked above. The target's offset is formed again from the new maps about the new point
        }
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
    using point_design = Design;                                ///< The point's design type
    using Scalar = T;                                           ///< The runtime's scalar
    using Gains = schedule_family<Design>::template gains_t<T>; ///< What is interpolated
    static constexpr size_t kPoints = NP;                       ///< Grid points

    ColVec<NP, T>          points{};   ///< The scheduling variable at each grid point
    ColVec<NP - 1, T>      inv_span{}; ///< 1/(pᵢ₊₁ − pᵢ), per segment
    damp::array<Gains, NP> gains{};    ///< The gains at each grid point
};

/** @brief The design type @p D in the scalar @p T: what a table in T names, whatever the scalar it was designed in. */
template<typename D, typename T>
using design_in = damp::remove_cvref_t<decltype(damp::as<T>(damp::declval<const D&>()))>;

/** @brief The table @p res as a GainTable in @p T. */
template<typename T, typename D, size_t NP, typename U>
[[nodiscard]] constexpr GainTable<design_in<D, T>, NP, T> gain_table_of(const design::ScheduleResult<D, NP, U>& res) {
    GainTable<design_in<D, T>, NP, T> t{};
    for (size_t i = 0; i < NP; ++i) {
        t.points(i) = static_cast<T>(res.points(i));
        t.gains[i] = schedule_family<design_in<D, T>>::template gains_of<T>(damp::as<T>(res.designs[i]));
    }
    for (size_t i = 0; i + 1 < NP; ++i) {
        const T span = t.points(i + 1) - t.points(i);
        t.inv_span(i) = damp::finite_positive(span) ? T{1} / span : T{0}; // 0 where T loses the gap: a table that does is refused (table_status_in)
    }
    return t;
}

/**
 * @brief Whether the table @p res runs in @p T: its own status, or `invalid_parameter` where two of
 *        its points collide in T (or one is not finite there), whose segment would have no span
 */
template<typename T, typename D, size_t NP, typename U>
[[nodiscard]] constexpr design::DesignStatus table_status_in(const design::ScheduleResult<D, NP, U>& res) {
    if (!res.success) {
        return res.status;
    }
    for (size_t i = 0; i < NP; ++i) {
        const T at = static_cast<T>(res.points(i));
        if (!damp::isfinite(at) || (i > 0 && !(at > static_cast<T>(res.points(i - 1))))) { // both finite: the comparison is of numbers
            return design::DesignStatus::invalid_parameter;
        }
    }
    return design::DesignStatus::ok;
}

/**
 * @brief The `constexpr` table @p Table's gains in @p T, a constant of the type: `Law<kTable, T>`'s.
 *        A table that does not run in T (table_status_in) does not compile, the error naming its
 *        status.
 */
template<const auto& Table, typename T>
inline constexpr auto schedule_table_in = [] {
    const design::DesignStatus status = table_status_in<T>(Table);
    if (status != design::DesignStatus::ok) {
        refuse_failed_design(status); // two points T does not tell apart: Law<kTable, T> does not compile
    }
    return gain_table_of<T>(Table);
}();

/** @brief A design whose structure holds every point's of the `constexpr` table @p Table: the live law of `Law<kTable, T>` runs on it. */
template<const auto& Table>
inline constexpr auto schedule_envelope = schedule_family<typename damp::remove_cvref_t<decltype(Table)>::point_design>::envelope(Table.designs);

} // namespace detail

namespace design {
namespace detail {
using ::damp::detail::schedulable_design;
using ::damp::detail::schedule_family;
} // namespace detail

/**
 * @brief Designs a table of designs over one scheduling variable, one at each grid point, for a law
 *        that interpolates their gains.
 *
 * Builds a table of designs over one scheduling variable, one per grid point, which a law
 * interpolates between as the variable moves, such as a motor's loop whose plant moves with speed.
 * It calls @p design_fn at each point and checks every design, so a table
 * that deploys is one whose every point succeeded.
 *
 * Deploy it as `Law<kTable, T>`, and give the law the scheduling variable
 * with `set_schedule(p)` before its tick: the gains are interpolated linearly between the two grid
 * points about p, and clamped to the grid outside it. A gain equal at two neighbouring points stays
 * that value between them, so a zero of the structure stays one.
 *
 * @code
 * constexpr double kTs = 1e-4; // [s]
 * // A PI per speed, each designed on the current loop's plant at that speed
 * static constexpr auto kTable = design::schedule({0.0, 500.0, 1000.0}, [](double w) {
 *     return design::pid(current_loop_at(w), kTs, design::LoopShape{.crossover = 2000.0});
 * });
 * static constinit Law<kTable, float> law; // the table in flash, the gains in force in RAM
 *
 * law.set_schedule(speed); // each tick, then
 * const float u = law.step(r, y);
 * @endcode
 *
 * Every design has the type @p design_fn returns, so the same sizes and the same options' kinds. What
 * a law holds beside its gains must be the same at every point: the sample period, the limits, and
 * the outputs the integrators read. The operating point may move from point to point, as a
 * linearization's does: the law blends the plant's point and moves to it with `set_operating_point`,
 * a PID taking the move of u_op back from its I term and a filter keeping its estimate absolute. The designs scheduled are `design::pid`,
 * `design::state_feedback` (an LQR, an LQI, an LQG, or an LQGI), `design::observer`, and
 * `design::kalman`. A filter's table blends its model A, B, C, D and its gain, and its estimate
 * stays where it is on a change of schedule.
 *
 * @param points    The scheduling variable at each grid point, finite and strictly increasing, as a
 *                  braced list: `{0.0, 500.0, 1000.0}`
 * @param design_fn The design at a point: a callable that takes the point and returns a design
 * @return The table, a @ref ScheduleResult with the points and every design
 *
 * @par Errors
 * - `invalid_parameter`: a point is not finite, or not above the one before it.
 * - `not_schedulable`: a design differs from point 0's in more than its gains: its sample period,
 *   its limits (a demand limit's caps too), its handover, the outputs its integrators read, a
 *   filter's start about no point, or a filter's point on its model that no plant's point places
 *   there (its delay states not at the point's u and its late readings' not at its y).
 * - Any other status: the design at `failed_point` failed with it.
 *
 * @note Compare with MATLAB®'s Varying PID Controller block fed by lookup tables, and its LPV System
 *       block, which interpolate on a sampling grid, and with wpimath's LTV controllers, whose LQR
 *       gains are a table over velocity interpolated linearly and clamped.
 */
template<typename U, size_t NP, typename F>
[[nodiscard]] constexpr auto schedule(const U (&points)[NP], F&& design_fn) {
    using Design = damp::remove_cvref_t<decltype(design_fn(points[0]))>;
    static_assert(detail::schedulable_design<Design>,
                  "design::schedule: this design has no scheduled law. The designs scheduled are design::pid, design::state_feedback, "
                  "design::observer, and design::kalman.");
    ScheduleResult<Design, NP, U> res{};
    for (size_t i = 0; i < NP; ++i) {
        res.points(i) = points[i];
        res.designs[i] = design_fn(points[i]);
    }
    const auto fail = [&res](size_t i, DesignStatus status) {
        res.success = false;
        res.status = status;
        res.failed_point = i;
        return res;
    };
    for (size_t i = 0; i < NP; ++i) {
        if (!damp::isfinite(points[i]) || (i > 0 && !(points[i] > points[i - 1]))) { // both finite: the comparison is of numbers
            return fail(i, DesignStatus::invalid_parameter);
        }
    }
    for (size_t i = 0; i < NP; ++i) {
        if (!res.designs[i].success) {
            return fail(i, res.designs[i].status);
        }
    }
    for (size_t i = 1; i < NP; ++i) {
        if (!detail::schedule_family<Design>::same_rest(res.designs[0], res.designs[i])) {
            return fail(i, DesignStatus::not_schedulable);
        }
    }
    res.success = true;
    res.status = DesignStatus::ok;
    res.failed_point = NP;
    return res;
}

} // namespace design

/**
 * @brief Runs a table of designs over one scheduling variable, its gains interpolated between grid
 *        points as the variable moves.
 *
 * Deploy a table of `design::schedule` as `Law<kTable, T>`, and before each tick give it the
 * scheduling variable with `set_schedule(p)`: the gains are a share of the way between the two grid
 * points about p, linearly, and clamped to the grid outside it. Every tick form, the limits, `track`,
 * `back_calculate`, and the operating point are the unscheduled law's, which this derives from.
 *
 * @code
 * static constinit Law<kTable, float> law;
 * if (!law.set_schedule(speed)) { } // refused (a NaN speed): the law keeps its gains
 * const float u = law.step(r, y);
 * @endcode
 *
 * The command stays continuous as the gains move. A PID's integral state is its I term, Kᵢ·∫e in
 * u's units, which a change of gains leaves as it is. An LQ law's integrators hold ξ = ∫e, so after
 * each blend ξ moves through the new gain's (∂u/∂ξ)⁺ to keep K_ξ·ξ, their share of the command, as
 * it was. The state feedback and the target's feedforward move with the table, as the plant does.
 * A filter's model and gain move with it too, and its estimate stays where it is: only the next
 * prediction and correction change. A Kalman design's observer blends the whitener its `nis()` reads.
 *
 * | Member | What it is |
 * | --- | --- |
 * | `set_schedule(p)` | interpolates the gains at the scheduling variable p, clamped to the grid; false, nothing changed, for a p that is not finite or a law that is not `valid()` |
 * | `schedule()` | the scheduling variable in force, clamped to the grid: point 0's until the first `set_schedule` |
 * | `set_gains(table)` | installs another table of the same type, at the scheduling variable in force (`::Tunable` and `::Dense`) |
 * | the unscheduled law's | the tick, `track`, `back_calculate`, `limits()`, `set_limits(lim)`, and the rest, except its `set_gains`: the gains are the table's |
 *
 * `Law<kTable, T>` holds the table as constants of the type, in flash, and runs a `::Tunable` of the
 * union of the points' structures, the gains in force in RAM. `::Tunable` and `::Dense` hold the
 * table as members, beside the law on dense members.
 *
 * @note Compare with MATLAB®'s Varying PID Controller block, whose I gain sits before its integrator
 *       for the same reason.
 *
 * @tparam Live  The law that runs: the family's runtime the table's gains go to
 * @tparam Table The table's slot: a member (detail::HeldValue) or a constant of the type
 *               (detail::TypeConstant) of a detail::GainTable
 */
template<typename Live, typename Table>
class Scheduled : public Live {
    using Held = damp::remove_cvref_t<decltype(damp::declval<const Table&>().value())>; ///< The table: a detail::GainTable
    using T = Held::Scalar;                                                             ///< The runtime's scalar
    using Design = Held::point_design;                                                  ///< The point's design type
    using Family = detail::schedule_family<Design>;                                     ///< What the family schedules
    static constexpr size_t NP = Held::kPoints;                                         ///< Grid points

    [[no_unique_address]] Table table_{}; ///< The points and the gains: members, or no storage on a `constexpr` table's Law
    T                           p_{};     ///< The scheduling variable in force, clamped to the grid

public:
    /** @brief Constructs a law with no table: `valid()` is false until a table is assigned. */
    constexpr Scheduled() = default;

    /**
     * @brief Runs a table of `design::schedule`, in any scalar, at its first point.
     *
     * A failed table, or one with two points the runtime's scalar does not tell apart, does not
     * compile when it is constant-evaluated, the error naming its status (`invalid_parameter` for the
     * points), and at run time leaves `valid()` false.
     */
    template<typename D, typename U>
        requires damp::is_same_v<detail::design_in<D, T>, Design>
    constexpr Scheduled(const design::ScheduleResult<D, NP, U>& res) // NOLINT(google-explicit-constructor): assign-from-design
        : Live(start(res)), table_(table_of(res)), p_(static_cast<T>(res.points(0))) {
        const design::DesignStatus status = detail::table_status_in<T>(res);
        if (status != design::DesignStatus::ok && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(status); // constant-evaluated (constinit / constexpr): a failed table does not compile
        }
    }

    // ---- the schedule -------------------------------------------------------------------

    /**
     * @brief Interpolates the gains at the scheduling variable @p p, from the next tick on.
     *
     * The gains are a share of the way between the two grid points about @p p, each entry linearly,
     * and a @p p outside the grid takes the nearest end's. The command stays continuous: a PID's I
     * term stays, and an LQ law's integrators keep their share of the command.
     *
     * @return false, nothing changed, for a @p p that is not finite, on a law that is not `valid()`,
     *         and where the live law refuses the gains (an LQ gain whose integrators' maps cannot be
     *         formed)
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_schedule(T p) {
        if (!damp::isfinite(p) || !Live::valid()) {
            return false;
        }
        const Held& tab = table_.value();
        const T     at = damp::clamp(p, tab.points(0), tab.points(NP - 1));
        size_t      seg = 0;
        for (size_t k = 1; k + 1 < NP; ++k) {
            seg += static_cast<size_t>(at >= tab.points(k));
        }
        const T t = damp::clamp((at - tab.points(seg)) * tab.inv_span(seg), T{0}, T{1});
        if (!Family::install(static_cast<Live&>(*this), Family::blend(tab.gains[seg], tab.gains[seg + 1], t))) {
            return false;
        }
        p_ = at;
        return true;
    }

    /** @brief Returns the scheduling variable in force, clamped to the grid: the first point's until the first `set_schedule`. */
    [[nodiscard]] constexpr T schedule() const { return p_; }

    /**
     * @brief Installs another table of the same type, in any scalar, at the scheduling variable in
     *        force: its gains, with the limits and the law's memory kept. A law that is not `valid()`
     *        starts as one built from the table.
     *
     * Absent on `Law<kTable, T>`, whose table is constants of the type.
     *
     * @return false, nothing changed, for a failed table, one with two points the runtime's scalar
     *         does not tell apart, or gains the live law refuses
     */
    template<typename D, typename U>
        requires(!Table::constant && damp::is_same_v<detail::design_in<D, T>, Design>)
    [[nodiscard]] constexpr bool set_gains(const design::ScheduleResult<D, NP, U>& res) {
        if (detail::table_status_in<T>(res) != design::DesignStatus::ok) {
            return false;
        }
        if (!Live::valid()) {
            *this = Scheduled(res);
            return Live::valid();
        }
        const Held before = table_.value();
        const T    p = p_;
        table_.set(detail::gain_table_of<T>(res));
        if (!set_schedule(p)) {
            table_.set(before);
            return false;
        }
        return true;
    }

private:
    /** @brief The live law at the table's first point: built from its design, or not valid() for a table that does not run in T. */
    template<typename D, typename U>
    [[nodiscard]] static constexpr Live start(const design::ScheduleResult<D, NP, U>& res) {
        if (detail::table_status_in<T>(res) != design::DesignStatus::ok) {
            return Live{};
        }
        return Live(damp::as<T>(res.designs[0]));
    }

    /** @brief The table's slot from @p res: the points and gains in T as members, or nothing where they are constants of the type. */
    template<typename D, typename U>
    [[nodiscard]] static constexpr Table table_of(const design::ScheduleResult<D, NP, U>& res) {
        if constexpr (Table::constant) {
            static_cast<void>(res);
            return Table{};
        } else {
            return Table(detail::gain_table_of<T>(res));
        }
    }
};

namespace detail {

/** @brief The table's runtime on dense members: the point's design's ::Dense, the table as members. */
template<typename D, size_t NP, typename T>
using scheduled_dense_t = Scheduled<typename law_dense<design_type<D>, T>::type, HeldValue<GainTable<design_in<D, T>, NP, T>>>;

/**
 * @brief A table of designs deploys as Scheduled. Law<kTable, T> holds the table as constants of the
 *        type and runs a ::Tunable on the union of the points' structures; ::Tunable and ::Dense hold
 *        the table as members, beside the point design's ::Dense.
 */
template<typename D, size_t NP, typename U>
struct law_family<design::ScheduleResult<D, NP, U>> {
    template<const auto& Res, typename T>
    using dense = scheduled_dense_t<D, NP, T>; ///< On dense members
    template<const auto& Res, typename T>
    using tunable = scheduled_dense_t<D, NP, T>; ///< The table as members: set_gains(table) replaces it
    template<const auto& Res, typename T>
    using constant = Scheduled<typename law_runtime<schedule_envelope<Res>, T, Storage::members>::type, TypeConstant<schedule_table_in<Res, T>>>; ///< The table as constants of the type
};

} // namespace detail

/** @brief Runs a table on dense members: `Scheduled law{kTable.as<float>()};`. */
template<typename D, size_t NP, typename U>
Scheduled(const design::ScheduleResult<D, NP, U>&)
    -> Scheduled<typename detail::law_dense<detail::design_type<D>, U>::type, detail::HeldValue<detail::GainTable<detail::design_in<D, U>, NP, U>>>;

} // namespace damp
