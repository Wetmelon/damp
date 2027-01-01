// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file joint_path.hpp
 * @brief Defines a straight tool path, `LinearPath`, and `JointPath`, the joints along a path as the path planners store them.
 *
 * design::cartesian_move and design::topp solve your inverse kinematics at points of the path while they plan, and
 * store the joints there. The move they give then calls none, and its tick costs the same at every point.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/detail/convert.hpp"
#include "damp/kinematics/solution.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/trajectory/move_limits.hpp"      // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp" // IWYU pragma: export

namespace damp::trajectory {

/**
 * @brief Gives the points of a straight line in space or in the plane, for a path planner.
 *
 * Its points are what your inverse kinematics takes: a Vec3, or a Vec2 for a planar machine such as a five-bar.
 * The size and the scalar are deduced from the two ends:
 *
 * @code
 * constexpr trajectory::LinearPath kInSpace{{0.5, -0.2, 0.25}, {0.3, 0.35, 0.3}};
 * constexpr trajectory::LinearPath kInPlane{{-0.15, 0.30}, {0.15, 0.35}};
 * @endcode
 *
 * A path is any callable from the arc length to a point, so an arc or a spline of your own goes in its place.
 *
 * @tparam T Scalar type
 * @tparam N Coordinates of a point: 3, or 2 in the plane
 */
template<typename T = double, size_t N = 3>
struct LinearPath {
    /** @brief Constructs a path of length 0 at the origin. */
    constexpr LinearPath() = default;
    /** @brief Constructs the segment between two points. */
    constexpr LinearPath(const ColVec<N, T>& start, const ColVec<N, T>& end) : start_(start), end_(end) {
        const ColVec<N, T> d = end - start;
        length_ = d.norm();
        if (length_ > T{0}) {
            dir_ = d / length_;
        }
    }

    // The end is a member, as start + direction·length misses it by rounding (#618).
    /** @brief Returns the point at arc length s, which from the length on is the end, bit for bit. */
    constexpr ColVec<N, T> operator()(T s) const { return (s >= length_) ? end_ : ColVec<N, T>(start_ + (dir_ * s)); }
    /** @brief Returns the length of the segment. */
    [[nodiscard]] constexpr T length() const { return length_; }

private:
    ColVec<N, T> start_{};      // Starting point
    ColVec<N, T> end_{};        // End point
    ColVec<N, T> dir_{};        // Unit direction
    T            length_{T{0}}; // Length of the normalized vector
};

/** @brief `LinearPath path{{x0, y0}, {x1, y1}}` deduces the plane or space, and the scalar, from the ends' entries, integers as double. */
template<typename T, size_t N>
LinearPath(const T (&)[N], const T (&)[N]) -> LinearPath<damp::conditional_t<damp::is_integral_v<T>, double, T>, N>;

} // namespace damp::trajectory

namespace damp::design {

/**
 * @brief Holds each joint's position along a path, a cubic spline in the path coordinate.
 *
 * On a cell the joint's curvature q'' is linear between its two ends, so its slope q' is a parabola
 * and its position a cubic. Position, slope, and curvature are continuous across the cells. The
 * positions at the grid points are the inverse kinematics'; between them they are off by about
 * @f$ \tfrac{5}{384} h^4 |q''''| @f$, with h the cell, which position_error measures.
 *
 * Holds 2·NJoints·NGrid scalars, and NJoints + 3 more.
 *
 * @tparam NJoints Number of joints or actuators
 * @tparam NGrid   Points on the path, both ends included (≥ 2)
 * @tparam T       Scalar type
 *
 * @see "A Practical Guide to Splines" (de Boor, 1978), ch. IV, the cubic spline in its second derivatives
 */
template<size_t NJoints, size_t NGrid, typename T = double>
struct JointPath {
    static_assert(NJoints >= 1, "a path planner moves at least one joint");
    static_assert(NGrid >= 2, "a path has at least two grid points, its ends");

    damp::array<damp::array<T, NJoints>, NGrid> position{};       ///< Joint positions at each grid point, [rad] or [LU]
    damp::array<damp::array<T, NJoints>, NGrid> curvature{};      ///< d²q/ds² at each grid point
    damp::array<T, NJoints>                     position_error{}; ///< The most each joint is off the inverse kinematics, measured midway between the grid points: large where the joint jumps
    T                                           length{T{0}};     ///< Path length [LU]
    T                                           cell{T{0}};       ///< Distance between grid points [LU]
    T                                           cell_rate{T{0}};  ///< 1/cell
    bool                                        reachable{false}; ///< Whether the inverse kinematics solved every point sampled, with finite joints

    /**
     * @brief Returns each joint's state from the path coordinate, the speed, and the acceleration along the path (jerk 0).
     *
     * A path coordinate outside [0, length] is taken as the nearer end, and one that is not finite as the start.
     */
    [[nodiscard]] constexpr damp::array<TrajectoryState<T>, NJoints> eval(const TrajectoryState<T>& along) const {
        const T      s = damp::isfinite(along.position) ? damp::max(along.position, T{0}) : T{0};
        const size_t k = static_cast<size_t>(damp::min(s * cell_rate, static_cast<T>(NGrid - 2))); // the last cell holds the end
        const T      u = (s >= length) ? T{1} : ((s * cell_rate) - static_cast<T>(k));             // 0 to 1 across the cell
        const T      w = T{1} - u;
        const T      sixth = cell / T{6};
        const auto&  q0 = position[k];
        const auto&  q1 = position[k + 1];
        const auto&  m0 = curvature[k];
        const auto&  m1 = curvature[k + 1];

        damp::array<TrajectoryState<T>, NJoints> out{};
        for (size_t j = 0; j < NJoints; ++j) {
            const T slope = ((q1[j] - q0[j]) * cell_rate) + (sixth * ((((T{3} * u * u) - T{1}) * m1[j]) - (((T{3} * w * w) - T{1}) * m0[j])));
            const T curve = (w * m0[j]) + (u * m1[j]);
            out[j].position = (w * q0[j]) + (u * q1[j]) - (sixth * cell * u * w * (((T{1} + w) * m0[j]) + ((T{1} + u) * m1[j])));
            out[j].velocity = slope * along.velocity;
            out[j].acceleration = (curve * along.velocity * along.velocity) + (slope * along.acceleration);
        }
        return out;
    }

    /** @brief Converts the joints' path to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr JointPath<NJoints, NGrid, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The cell of @p p that holds the path coordinate @p s ≥ 0, from 0 to NGrid − 2: the last cell holds the end. */
template<size_t NJoints, size_t NGrid, typename T>
[[nodiscard]] constexpr size_t path_cell(const JointPath<NJoints, NGrid, T>& p, T s) {
    return static_cast<size_t>(damp::min(s * p.cell_rate, static_cast<T>(NGrid - 2)));
}

/** @brief Every joint at rest at the start of @p p, what a failed move holds. */
template<size_t NJoints, size_t NGrid, typename T>
[[nodiscard]] constexpr damp::array<TrajectoryState<T>, NJoints> held_at_start(const JointPath<NJoints, NGrid, T>& p) {
    damp::array<TrajectoryState<T>, NJoints> out{};
    for (size_t j = 0; j < NJoints; ++j) {
        out[j].position = p.position[0][j];
    }
    return out;
}

/** @brief A joint's slope q' across one cell as a parabola in Bernstein form: it stays between the least and the greatest of the three. */
template<typename T>
struct CellSlope {
    T start{};  ///< q' at the cell's start
    T middle{}; ///< The middle coefficient, where the two ends' tangents meet
    T end{};    ///< q' at the cell's end

    [[nodiscard]] constexpr T least() const { return damp::min(start, damp::min(middle, end)); }
    [[nodiscard]] constexpr T greatest() const { return damp::max(start, damp::max(middle, end)); }
    [[nodiscard]] constexpr T magnitude() const { return damp::max(-least(), greatest()); }
};

/** @brief The slope of the joint @p j across the cell @p k of @p p, as JointPath::eval gives it. */
template<size_t NJoints, size_t NGrid, typename T>
[[nodiscard]] constexpr CellSlope<T> cell_slope(const JointPath<NJoints, NGrid, T>& p, size_t k, size_t j) {
    const T mean = (p.position[k + 1][j] - p.position[k][j]) * p.cell_rate;
    const T m0 = p.curvature[k][j];
    const T m1 = p.curvature[k + 1][j];
    const T sixth = p.cell / T{6};
    return {
        .start = mean - (sixth * ((T{2} * m0) + m1)),
        .middle = mean + (sixth * (m0 - m1)),
        .end = mean + (sixth * (m0 + (T{2} * m1))),
    };
}

/**
 * @brief The curvatures of the cubic spline through @p p's positions.
 *
 * At each inner grid point the slopes of the two cells meet: @f$ M_{i-1} + 4M_i + M_{i+1} = 6\,\delta^2 q_i / h^2 @f$,
 * one tridiagonal system shared by every joint. At each end the first two cells are one cubic
 * (not-a-knot), so there @f$ M_1 = \delta^2 q_1 / h^2 @f$ and the spline needs no end slope.
 */
template<size_t NJoints, size_t NGrid, typename T>
constexpr void solve_curvature(JointPath<NJoints, NGrid, T>& p) {
    if constexpr (NGrid > 2) {
        const auto second_difference = [&p](size_t i, size_t j) {
            return ((p.position[i + 1][j] - p.position[i][j]) - (p.position[i][j] - p.position[i - 1][j])) * p.cell_rate * p.cell_rate;
        };
        auto&                 M = p.curvature;
        damp::array<T, NGrid> upper{}; // the eliminated system's superdiagonal, 0 at the first row
        for (size_t j = 0; j < NJoints; ++j) {
            M[1][j] = second_difference(1, j);
            M[NGrid - 2][j] = second_difference(NGrid - 2, j);
        }
        for (size_t i = 2; i + 2 < NGrid; ++i) {
            upper[i] = T{1} / (T{4} - upper[i - 1]);
            for (size_t j = 0; j < NJoints; ++j) {
                M[i][j] = ((T{6} * second_difference(i, j)) - M[i - 1][j]) * upper[i];
            }
        }
        for (size_t i = NGrid - 2; i-- > 2;) {
            for (size_t j = 0; j < NJoints; ++j) {
                M[i][j] -= upper[i] * M[i + 1][j];
            }
        }
        for (size_t j = 0; j < NJoints; ++j) {
            M[0][j] = (NGrid > 3) ? ((T{2} * M[1][j]) - M[2][j]) : M[1][j];
            M[NGrid - 1][j] = (NGrid > 3) ? ((T{2} * M[NGrid - 2][j]) - M[NGrid - 3][j]) : M[1][j];
        }
    }
}

/**
 * @brief The joints along @p path: @p ik solved at NGrid points and midway between them
 *
 * The start is solved whatever @p length is, so a move refused for its length or its limits still
 * holds it. Where a point is not reached, or a joint there is not finite, reachable is false.
 */
template<size_t NJoints, size_t NGrid, typename PathFn, typename IkFn, typename T>
[[nodiscard]] constexpr JointPath<NJoints, NGrid, T> joint_path(const PathFn& path, const IkFn& ik, T length) {
    using Joints = kinematics::JointSolution<NJoints, T>;
    static_assert(
        damp::convertible_to<decltype(ik(path(length))), Joints>,
        "the inverse kinematics of a path planner returns a kinematics::JointSolution<NJoints, T>, one value for each joint of the JointLimits and "
        "whether they answer it: every inverse() in damp/kinematics/ does, and your own returns {.values = {...}, .status = kinematics::SolutionStatus::ok}"
    );
    const auto solve = [&path, &ik](T s, damp::array<T, NJoints>& q) {
        const Joints sol = ik(path(s));
        bool         reached = static_cast<bool>(sol);
        for (size_t j = 0; j < NJoints; ++j) {
            reached = reached && damp::isfinite(sol.values[j]);
        }
        if (reached) {
            q = sol.values;
        }
        return reached;
    };

    JointPath<NJoints, NGrid, T> p{};
    const T                      cells = static_cast<T>(NGrid - 1);
    if (!solve(T{0}, p.position[0]) || !damp::finite_positive(length) || !damp::finite_positive(cells / length)) {
        return p;
    }
    p.length = length;
    p.cell = length / cells;
    p.cell_rate = cells / length;
    p.reachable = true;
    for (size_t i = 1; i < NGrid && p.reachable; ++i) {
        p.reachable = solve((i == NGrid - 1) ? length : (static_cast<T>(i) * p.cell), p.position[i]);
    }
    if (!p.reachable) {
        return p;
    }
    solve_curvature(p);

    // Back from the end, where the last solve was: an inverse that starts from its last answer then stays on its branch
    for (size_t i = NGrid - 1; i-- > 0;) {
        const T                 middle = (static_cast<T>(i) + static_cast<T>(0.5)) * p.cell;
        damp::array<T, NJoints> q{};
        const bool              reached = solve(middle, q);
        const auto              there = p.eval(TrajectoryState<T>{.position = middle});
        p.reachable = p.reachable && reached;
        for (size_t j = 0; j < NJoints; ++j) {
            p.reachable = p.reachable && damp::isfinite(p.curvature[i][j]) && damp::isfinite(p.curvature[i + 1][j]);
            p.position_error[j] = damp::max(p.position_error[j], damp::abs(there[j].position - q[j]));
        }
    }
    return p;
}

/**
 * @brief Whether the joints go on along the whole path, with none that jumps between two grid points.
 *
 * An angle that wraps at ±π, or an inverse that changes branch, steps from one grid point to the next. The spline goes
 * through the middle of the step, so midway between the points it is off by 0.25 to 0.5 of it, and the move would
 * swing the joint across. On a smooth path that error is 0.15 of the largest cell's travel at four grid points to a period of the joint,
 * and 0.03 at six, so the two are told apart at 0.2. A path too fast for its grid is refused with the jumps.
 *
 * Both are taken as the time that the joint needs for them at its velocity limit, so the units do not matter, and a joint that hardly
 * moves is not refused for the error of its inverse kinematics.
 *
 * @param p      The joints along the path, every point reached
 * @param limits The joints' limits, valid
 */
template<size_t NJoints, size_t NGrid, typename T>
[[nodiscard]] constexpr bool joints_go_on(const JointPath<NJoints, NGrid, T>& p, const JointLimits<NJoints, T>& limits) {
    T travel{}; // the largest cell's
    T off{};    // the spline's error, above its own rounding
    for (size_t j = 0; j < NJoints; ++j) {
        T size = damp::abs(p.position[0][j]);
        for (size_t i = 0; i + 1 < NGrid; ++i) {
            size = damp::max(size, damp::abs(p.position[i + 1][j]));
            travel = damp::max(travel, damp::abs(p.position[i + 1][j] - p.position[i][j]) / limits.velocity[j]);
        }
        off = damp::max(off, (p.position_error[j] - (T{16} * eps<T>() * size)) / limits.velocity[j]);
    }
    return off <= static_cast<T>(0.2) * travel;
}

/** @brief A call limits the joints: a JointLimits is among @p Opts. */
template<typename... Opts>
inline constexpr bool joints_limited = option_count<kind::JointLimits, Opts...> > 0;

/** @brief Refuses a call of design::cartesian_move or design::topp whose options @p Opts hold no JointLimits. */
template<typename... Opts>
consteval void refuse_unlimited_joints() {
    static_assert(
        joints_limited<Opts...>, "design::cartesian_move and design::topp keep each joint within its limits: give JointLimits{.velocity = {...}, .acceleration = {...}}, an entry per joint."
    );
}

/** @brief The JointLimits among @p opts, in the move's scalar: each entry of any number type converts. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr auto joint_limits(const Opts&... opts) {
    const auto        given = the<kind::JointLimits>(opts...);
    constexpr size_t  N = decltype(given)::joints;
    JointLimits<N, T> limits{};
    for (size_t j = 0; j < N; ++j) {
        limits.velocity[j] = static_cast<T>(given.velocity[j]);
        limits.acceleration[j] = static_cast<T>(given.acceleration[j]);
    }
    return limits;
}

} // namespace detail

} // namespace damp::design
