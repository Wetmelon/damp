// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file joint_path.hpp
 * @brief Defines the tool paths `LinearPath`, a straight line, and `ToolPath`, a curve with the tool perpendicular to it, and `JointPath`, the joints along a path as the path planners store them.
 *
 * design::cartesian_move and design::topp solve your inverse kinematics at points of the path while they plan, and
 * store the joints there. The move they give then calls none, and its tick costs the same at every point.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/detail/convert.hpp"
#include "damp/kinematics/pose.hpp"     // IWYU pragma: export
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

namespace detail {

/** @brief The scalar of the points that a curve gives. */
template<typename Curve>
using curve_scalar_t = typename damp::remove_cvref_t<decltype(damp::declval<const Curve&>()(0.0))>::value_type;

} // namespace detail

/**
 * @brief Gives the points of a curve in space with a tool perpendicular to it, for a path planner: a weld, a bead of glue, or a cut.
 *
 * Describe the curve, and roughly where the tool comes from:
 *
 * @code
 * // Round a flange on a plate, with the torch leaning out of the corner by 45°
 * const auto seam = [](double u) { const auto [s, c] = damp::sincos(u * 6.2832); return Vec3<double>{0.65 + (0.1 * c), 0.1 * s, 0.35}; };
 * const auto side = [](const Vec3<double>& p) { return Vec3<double>{p[0] - 0.65, p[1], 0.1}; };
 *
 * const trajectory::ToolPath weld{seam, side};
 * const auto move = design::cartesian_move<128>(weld, arm.follow(q_now), weld.length(), kSpeed, kAccel, kJerk, kJoints);
 * @endcode
 *
 * The curve is a function of a number from 0 at its start to 1 at its end, however it likes to run between them: the path
 * measures its length, so the tool goes along it at the speed that the planner is given. It has to be smooth. At a corner
 * the tool would have to turn on the spot, and the planner refuses the path: plan one for each side of it.
 *
 * The side is the direction from the curve to the tool, a Vec3 for all of it, such as straight up, or a function of the point.
 * It need not be perpendicular to the curve: the path takes out its share along the curve, and what is left says how the tool
 * leans. A side along the curve says nothing, and the planner refuses a path that has one.
 *
 * Each point is a kinematics::ToolAim, which leaves the tool's turn about itself to the arm.
 *
 * @par Algorithm
 * The length is the sum of 256 chords, short by @f$ (\Delta\varphi)^2/24 @f$ of it for an arc of @f$ \Delta\varphi @f$ rad to a chord: 3·10⁻⁵ for a circle.
 * Between their ends the curve's number is a monotone cubic in the length. The curve's direction is a central difference, one-sided at its ends.
 *
 * @see "Monotone Piecewise Cubic Interpolation" (Fritsch & Carlson, 1980), for the bound on the cubic's slopes
 *
 * @tparam Curve A function from [0, 1] to a Vec3
 * @tparam Side  A Vec3, or a function from a point of the curve to one
 * @tparam T     Scalar type, the curve's
 */
template<typename Curve, typename Side, damp::floating_point T = detail::curve_scalar_t<Curve>>
class ToolPath {
public:
    /** @brief Constructs the path from the curve, and the side of it that the tool is on. */
    constexpr ToolPath(const Curve& curve, const Side& side) : curve_(curve), side_(side) {
        Vec3<T> last = curve_(T{0});
        for (size_t i = 0; i < kCells; ++i) {
            const Vec3<T> next = curve_(static_cast<T>(i + 1) * kCell);
            ends_[i + 1] = ends_[i] + (next - last).norm();
            last = next;
        }
    }

    /** @brief Returns the length of the curve. */
    [[nodiscard]] constexpr T length() const { return ends_[kCells]; }

    /** @brief Returns the tool's end and its direction at the distance @p s along the curve, held at the curve's ends. Where the side is along the curve, the direction is 0. */
    [[nodiscard]] constexpr kinematics::ToolAim<T> operator()(T s) const {
        const T       u = number_at(s);
        const Vec3<T> point = curve_(u);
        const Vec3<T> along = heading(u);
        const Vec3<T> from = side_at(point);
        const T       square = along.dot(along);
        const Vec3<T> out = damp::finite_positive(square) ? Vec3<T>(from - (along * (from.dot(along) / square))) : Vec3<T>{};
        const T       reach = out.norm();
        const bool    leans = damp::isfinite(reach) && reach > static_cast<T>(1e-3) * from.norm(); // less is the rounding of a side along the curve
        return {.point = point, .direction = leans ? Vec3<T>(out / -reach) : Vec3<T>{}};
    }

private:
    static constexpr size_t kCells = 256;
    static constexpr T      kCell = T{1} / static_cast<T>(kCells);
    static constexpr T      kStep = damp::cbrt(eps<T>()); // a central difference's best, for a curve of size 1

    [[nodiscard]] constexpr Vec3<T> side_at(const Vec3<T>& point) const {
        if constexpr (requires { Vec3<T>(side_(point)); }) {
            return side_(point);
        } else {
            return side_;
        }
    }

    /** @brief The curve's derivative at @p u, that of the parabola through three of its points, which stay in [0, 1]. */
    [[nodiscard]] constexpr Vec3<T> slope(T u) const {
        const T       middle = damp::clamp(u, kStep, T{1} - kStep);
        const Vec3<T> before = curve_(middle - kStep);
        const Vec3<T> here = curve_(middle);
        const Vec3<T> after = curve_(middle + kStep);
        const T       off = (u - middle) / kStep;
        return (((after - before) * static_cast<T>(0.5)) + (((after - here) - (here - before)) * off)) / kStep;
    }

    /** @brief The way the curve goes at @p u, of any length. Where its number starts or stops, as u² does at 0, its slope says nothing, and the chord about the point does. */
    [[nodiscard]] constexpr Vec3<T> heading(T u) const {
        const Vec3<T> at = slope(u);
        return (at.norm() > static_cast<T>(0.05) * length()) ? at : Vec3<T>(curve_(damp::min(u + kCell, T{1})) - curve_(damp::max(u - kCell, T{0})));
    }

    /** @brief The curve's number at the distance @p s along it. */
    [[nodiscard]] constexpr T number_at(T s) const {
        if (!(s > T{0})) {
            return T{0};
        }
        if (s >= length()) {
            return T{1};
        }
        size_t k = 0;
        for (size_t step = kCells / 2; step > 0; step /= 2) {
            k += (ends_[k + step] <= s) ? step : 0;
        }
        const T cell = ends_[k + 1] - ends_[k];
        const T start = static_cast<T>(k) * kCell;
        if (!damp::finite_positive(cell)) {
            return start;
        }
        // du over the cell, per unit of x, at each end, no more than 3 cells: the cubic then never turns back
        const auto rate = [&](T u) { return cell / damp::max(slope(u).norm(), cell / (T{3} * kCell)); };
        const T    x = (s - ends_[k]) / cell;
        const T    w = T{1} - x;
        return start + (kCell * x * x * (T{3} - (T{2} * x))) + (x * w * ((w * rate(start)) - (x * rate(start + kCell))));
    }

    Curve                      curve_;
    Side                       side_;
    damp::array<T, kCells + 1> ends_{}; // the length up to each chord's end
};

/** @brief `ToolPath path{curve, side}` holds both by value, a plain function as a pointer to it. */
template<typename Curve, typename Side>
ToolPath(Curve, Side) -> ToolPath<Curve, Side>;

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
