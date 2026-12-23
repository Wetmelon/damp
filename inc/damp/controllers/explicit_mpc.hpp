// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file explicit_mpc.hpp
 * @brief Solves design::mpc's QP offline over a range of its parameter (design::explicit_mpc), and
 *        replaces the QP solver on MPC's tick with the piecewise-affine law it gives
 *        (PiecewiseAffineLaw).
 */

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp" // IWYU pragma: export
#include "damp/controllers/mpc_types.hpp"
#include "damp/design/detail/mp_qp.hpp"
#include "damp/design/options.hpp"
#include "damp/design/qp_types.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

/**
 * @brief Holds what PiecewiseAffineLaw::evaluate returns: the law's value, the region it came from,
 *        and whether a region holds the parameter.
 */
template<size_t NL, typename T>
struct [[nodiscard]] PiecewiseAffineResult {
    ColVec<NL, T> value{};                   ///< F·θ + g of the region
    size_t        region{0};                 ///< The region's index
    QPStatus      status{QPStatus::Refused}; ///< Success inside a region, OutsideRange or BetweenRegions for the nearest one, NonFinite for a θ that is not finite
};

/**
 * @brief Runs a piecewise-affine law: finds the region its parameter θ lies in and applies that
 *        region's affine map, F·θ + g.
 *
 * The regions are polyhedra P·θ ≤ q, each facet a side of a hyperplane whose row is of unit length in
 * the units of the range, and each region holds its own map. Two regions that meet share a hyperplane,
 * each on its own side, so the table holds each hyperplane once and a region's facets as indices.
 * `design::explicit_mpc` computes them for an MPC, whose law runs this table in place of its QP
 * solver: `MPC law{res}` on an `ExplicitMPCResult`.
 *
 * @code
 * const auto answer = table.evaluate(theta); // answer.value, answer.status
 * @endcode
 *
 * @par Algorithm
 * Each hyperplane's value at θ is formed once, `plane_count` dot products of NTH + 1 terms. Then every
 * region is checked, each of its own facets a lookup of its hyperplane's value, on its side: the
 * largest violation of its facets is its distance outside it, and the region of the least is taken.
 * The time is the same for every θ: the dot products, the table's facets in all, Σ `facet_count`,
 * lookups, then one map of NL × (NTH + 1). Outside every region (past the range, or in a gap rounding
 * leaves between two regions, wider than `tolerance`) it is the nearest region by that distance, and
 * the status says which. The values take 2·NP_max scalars of stack, so `::Dense`, sized on its room,
 * takes more than `Law<kRes, T>`, sized on the design's own hyperplanes.
 *
 * `Law<kRes, T>` of a `constexpr` design holds its table as a constant of the type, in flash, sized
 * on the design's own region, facet, and hyperplane counts; `::Tunable` holds that table as a member,
 * and `::Dense` this one, with its room.
 *
 * @tparam NTH    The parameter's entries
 * @tparam NL     The map's outputs
 * @tparam NR_max The regions it has room for
 * @tparam NF_max The facets per region it has room for
 * @tparam T      Scalar type
 * @tparam NP_max The hyperplanes it has room for: by default one for each facet, which every table fits
 * @see "Evaluation of piecewise affine control via binary search tree" (Tøndel, Johansen &
 *      Bemporad, 2003), Automatica 39(5): a search tree, faster inside a region and slower at worst,
 *      since a θ outside every region still takes the scan
 */
template<size_t NTH, size_t NL, size_t NR_max, size_t NF_max, typename T = double, size_t NP_max = NR_max * NF_max>
struct PiecewiseAffineLaw {
    static_assert(NR_max > 0 && NF_max > 0 && NP_max > 0, "A piecewise-affine law has room for at least one region of one facet.");

    static constexpr size_t parameters = NTH;     ///< Entries of θ
    static constexpr size_t outputs = NL;         ///< Entries of the map's value
    static constexpr size_t region_room = NR_max; ///< The regions it has room for
    static constexpr size_t facet_room = NF_max;  ///< The facets per region it has room for
    static constexpr size_t plane_room = NP_max;  ///< The hyperplanes it has room for

    using Facet = detail::qp_row_t<2 * NP_max>; ///< A side of a hyperplane: 2·k where row k of planes is ≤ 0 inside, 2·k + 1 where it is ≥ 0
    using Count = detail::qp_row_t<NF_max>;     ///< Holds a region's count of facets

    template<typename U>
    using as_t = PiecewiseAffineLaw<NTH, NL, NR_max, NF_max, U, NP_max>; ///< The same law in the scalar U

    Matrix<NP_max, NTH + 1, T>                      planes{};       ///< The regions' distinct hyperplanes [p, −q]: p·θ − q = 0 on each
    damp::array<Matrix<NL, NTH + 1, T>, NR_max>     maps{};         ///< Each region's map [F, g]: F·θ + g
    Bounds<NTH, T>                                  range{};        ///< The range of θ the regions cover
    T                                               tolerance{};    ///< The facet violation still read as inside, for rounding
    size_t                                          regions{0};     ///< Regions used
    size_t                                          plane_count{0}; ///< Hyperplanes used, the first rows of planes
    damp::array<damp::array<Facet, NF_max>, NR_max> facets{};       ///< Each region's facets, each a side of a hyperplane
    damp::array<Count, NR_max>                      facet_count{};  ///< Each region's facets used, the first of its facets

    /**
     * @brief Returns the law @p other in this one's room: its regions, their facets, and its
     *        hyperplanes, as a `constexpr` design's Law keeps them, sized on the design's own
     *        counts. One that does not fit holds no region, and evaluate refuses every θ.
     */
    template<size_t NR2, size_t NF2, size_t NP2>
    [[nodiscard]] static constexpr PiecewiseAffineLaw fitted(const PiecewiseAffineLaw<NTH, NL, NR2, NF2, T, NP2>& other) {
        PiecewiseAffineLaw out{};
        out.range = other.range;
        out.tolerance = other.tolerance;
        bool fits = other.regions <= NR_max && other.plane_count <= NP_max;
        for (size_t r = 0; r < other.regions && r < NR2; ++r) {
            fits = fits && other.facet_count[r] <= NF_max;
        }
        if (!fits) {
            return out;
        }
        for (size_t r = 0; r < other.regions && r < NR2; ++r) {
            out.facet_count[r] = static_cast<Count>(other.facet_count[r]);
            for (size_t f = 0; f < other.facet_count[r] && f < NF2; ++f) {
                out.facets[r][f] = static_cast<Facet>(other.facets[r][f]);
            }
            out.maps[r] = other.maps[r];
        }
        for (size_t p = 0; p < other.plane_count && p < NP2; ++p) {
            for (size_t i = 0; i <= NTH; ++i) {
                out.planes(p, i) = other.planes(p, i);
            }
        }
        out.regions = other.regions;
        out.plane_count = other.plane_count;
        return out;
    }

    /** @brief Evaluates the law at @p theta: the map of the region it lies in, or of the nearest one. */
    constexpr PiecewiseAffineResult<NL, T> evaluate(const ColVec<NTH, T>& theta) const {
        PiecewiseAffineResult<NL, T> out{};
        if (regions == 0 || !mat::all_of(theta, [](T v) { return damp::isfinite(v); })) {
            out.status = (regions == 0) ? QPStatus::Refused : QPStatus::NonFinite;
            return out;
        }
        ColVec<2 * NP_max, T> value{detail::unfilled}; // each hyperplane's on its two sides, the first 2·plane_count written and read
        for (size_t p = 0; p < plane_count && p < NP_max; ++p) {
            T v = planes(p, NTH);
            for (size_t i = 0; i < NTH; ++i) {
                v += planes(p, i) * theta(i);
            }
            value(2 * p) = v;
            value((2 * p) + 1) = -v;
        }
        size_t best = 0;
        T      least = damp::numeric_limits<T>::max();
        for (size_t r = 0; r < regions && r < NR_max; ++r) {
            T            worst = -damp::numeric_limits<T>::max();
            const size_t used = damp::min(static_cast<size_t>(facet_count[r]), NF_max);
            for (size_t f = 0; f < used; ++f) {
                worst = damp::max(worst, value(facets[r][f]));
            }
            best = (worst < least) ? r : best;
            least = damp::min(worst, least);
        }
        for (size_t l = 0; l < NL; ++l) {
            T v = maps[best](l, NTH);
            for (size_t i = 0; i < NTH; ++i) {
                v += maps[best](l, i) * theta(i);
            }
            out.value(l) = v;
        }
        out.region = best;
        bool in_range = true;
        for (size_t i = 0; i < NTH; ++i) {
            in_range = in_range && range.lower(i) <= theta(i) && theta(i) <= range.upper(i);
        }
        out.status = (least <= tolerance) ? QPStatus::Success : (in_range ? QPStatus::BetweenRegions : QPStatus::OutsideRange);
        return out;
    }

    /** @brief The same law in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr as_t<U> as() const {
        static_assert(detail::member_count<PiecewiseAffineLaw> == 8, "PiecewiseAffineLaw: a member added here needs a line in as<U>()");
        as_t<U> out{};
        for (size_t r = 0; r < NR_max; ++r) {
            out.maps[r] = damp::as<U>(maps[r]);
        }
        out.planes = damp::as<U>(planes);
        out.plane_count = plane_count;
        out.facets = facets;
        out.facet_count = facet_count;
        out.regions = regions;
        out.range = damp::as<U>(range);
        out.tolerance = damp::max(static_cast<U>(tolerance), static_cast<U>(tolerance / eps<T>()) * eps<U>());
        return out;
    }
};

namespace design {

/**
 * @struct ExplicitRange
 * @brief Bounds the parameter an explicit MPC is solved over: the state, the held input, the
 *        disturbance, and the reference.
 *
 * `design::explicit_mpc` solves the MPC's QP for every parameter θ = [x; u_prev; d; y_ref] in this
 * box, and its law covers no other: past it, the law takes the nearest region and says so
 * (`QPStatus::OutsideRange`). Each field is a `Bounds` in its signal's units, absolute about an
 * operating point. A box wider than the law will meet costs regions, and each entry left out of θ
 * removes a dimension.
 *
 * - `.state` bounds x, the law's model state: the plant's states, then the delay states of an
 *   `InputDelay` on the measured state.
 * - `.input` bounds u_prev, the input held from the last tick: usually the `ActuatorLimits`.
 * - `.disturbance` bounds the disturbance channels [d̂; d]: the estimated ones of a disturbance
 *   model, then a `MeasuredDisturbance`'s. Left out where the design has none.
 * - `.reference` bounds y_ref, one entry per output the target holds. Left out on a regulator.
 *
 * Every end is finite, and each lower end is below its upper one (`DesignStatus::invalid_parameter`
 * otherwise).
 *
 * @note Compare with MATLAB®'s `generateExplicitRange`, whose `State`, `ManipulatedVariable`,
 *       `MeasuredDisturbance`, and `Reference` ranges these are.
 */
template<size_t NX, size_t NU, size_t NDM = 0, size_t NR = 0, typename T = double>
struct ExplicitRange {
    using option_kind = kind::ExplicitRange;    ///< Design spec kind
    static constexpr size_t states = NX;        ///< Entries of x
    static constexpr size_t inputs = NU;        ///< Entries of u_prev
    static constexpr size_t disturbances = NDM; ///< Entries of [d̂; d]
    static constexpr size_t references = NR;    ///< Entries of y_ref

    Bounds<NX, T>  state{};       ///< Range of the law's model state x
    Bounds<NU, T>  input{};       ///< Range of the held input u_prev, usually the actuator limits
    Bounds<NDM, T> disturbance{}; ///< Range of the disturbance channels [d̂; d] (none: left out)
    Bounds<NR, T>  reference{};   ///< Range of y_ref on the outputs the target holds (a regulator: left out)
};

/**
 * @struct ExplicitMPCResult
 * @brief Holds an explicit MPC: the online design it solves and the piecewise-affine law that
 *        replaces its QP, with the status.
 *
 * `MPC law{res}` runs it, and so does `Law<kRes, T>`. The law is the online MPC's (the filter, the
 * target, `track`, `back_calculate`, and the clamp), with the table in place of the QP solver.
 */
template<typename Mpc, typename Regions>
struct [[nodiscard]] ExplicitMPCResult {
    using T = Mpc::T; ///< Scalar type

    template<typename U>
    using as_t = ExplicitMPCResult<decltype(damp::declval<const Mpc&>().template as<U>()), typename Regions::template as_t<U>>; ///< The result in the scalar U

    Mpc          mpc{};                               ///< The online design it solves (design::mpc's result)
    Regions      regions{};                           ///< The regions of θ and each one's first move (PiecewiseAffineLaw)
    bool         success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< DesignStatus::ok, or why the regions were not found

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr as_t<U> as() const {
        static_assert(detail::member_count<ExplicitMPCResult> == 4, "ExplicitMPCResult: a member added here needs a line in as<U>()");
        auto               m = mpc.template as<U>();
        const DesignStatus st = (status == DesignStatus::ok) ? m.status : status;
        return as_t<U>{m, regions.template as<U>(), st == DesignStatus::ok, st};
    }
};

namespace detail {

/** @brief The kinds design::explicit_mpc's spec takes: an ExplicitRange, by its type. */
using explicit_mpc_spec = spec_set<kind::ExplicitRange>;

/** @brief The sizes of the parameter θ = [x; u_prev; d; y_ref] of an MPC result of type @p R. */
template<typename R>
struct ExplicitSizes {
    static constexpr MpcShape S = R::shape;
    static constexpr size_t   NXL = S.nxl();               ///< x: the law's model states
    static constexpr size_t   NU = S.nu;                   ///< u_prev
    static constexpr size_t   NDM = S.ndm();               ///< [d̂; d]
    static constexpr size_t   NREF = S.nz;                 ///< y_ref
    static constexpr size_t   NTH = NXL + NU + NDM + NREF; ///< θ
    static constexpr size_t   NS = (S.nyc + S.nxc + S.ncl > 0) ? 1 : 0;
    static constexpr size_t   NL = NU + NS; ///< The first move, then the slack
};

/** @brief Whether the range @p Range is an ExplicitRange sized on the MPC design of type @p R: what design::explicit_mpc's refusal reads. */
template<typename Range, typename R>
inline constexpr bool explicit_range_sized = [] {
    if constexpr (explicit_mpc_spec::takes<Range>) {
        using Z = ExplicitSizes<R>;
        return Range::states == Z::NXL && Range::inputs == Z::NU && Range::disturbances == Z::NDM && Range::references == Z::NREF;
    } else {
        return false;
    }
}();

/** @brief Whether the MPC design @p R has no integer inputs, which the regions of an explicit MPC do not hold. */
template<typename R>
inline constexpr bool explicit_without_integer_inputs = R::shape.nui == 0;

/**
 * @brief The QP of an MPC design @p res as design::detail::explore_regions takes it: its gradient and
 *        bounds affine in θ = [x; u_prev; d; y_ref], scaled to s ∈ [−1, 1] over the box @p lo … @p hi
 *        (θ = mid + half·s), as the runtime forms them on a held reference with Ru toward the
 *        target's input (MPCCore's gradient and bounds).
 */
template<typename R>
[[nodiscard]] constexpr auto explicit_qp(const R& res, const ColVec<ExplicitSizes<R>::NTH, typename R::T>& mid, const ColVec<ExplicitSizes<R>::NTH, typename R::T>& half) {
    using T = R::T;
    using Z = ExplicitSizes<R>;
    using Art = damp::remove_cvref_t<decltype(res.mpc)>;
    using Rows = MpcRows<Z::S>;
    constexpr size_t NXL = Z::NXL;
    constexpr size_t NU = Z::NU;
    constexpr size_t NDM = Z::NDM;
    constexpr size_t NREF = Z::NREF;
    constexpr size_t NTH = Z::NTH;
    constexpr size_t NZ1 = Art::NZ1;
    constexpr size_t NI1 = Art::NI1;
    constexpr size_t NI = Art::NI;
    constexpr size_t NXA = Art::NXA;
    constexpr size_t NMOVES = Art::NMOVES;
    constexpr size_t NY = Z::S.ny;
    constexpr size_t NXE = damp::remove_cvref_t<decltype(res.target.target_d)>::rows() - NU;
    const Art&       a = res.mpc;

    // x̃0 = [x; u/s_u; d] and its deviation from the target [x − x_t; (u − u_t)/s_u; 0], as maps of θ
    Matrix<NXA, NTH, T>      Xa{};
    Matrix<NXA, NTH, T>      Xd{};
    Matrix<NXL + NU, NTH, T> target{}; // [x_t; u_t] per unit θ: the target's maps on [d; y_ref]
    for (size_t k = 0; k < NDM + NREF; ++k) {
        for (size_t i = 0; i < NXL; ++i) {
            target(i, NXL + NU + k) = (k < NDM) ? res.target.target_d(i, k) : res.target.target_y_ref(i, k - NDM);
        }
        for (size_t j = 0; j < NU; ++j) {
            target(NXL + j, NXL + NU + k) = (k < NDM) ? res.target.target_d(NXE + j, k) : res.target.target_y_ref(NXE + j, k - NDM);
        }
    }
    for (size_t i = 0; i < NXL; ++i) {
        Xa(i, i) = T{1};
        Xd(i, i) = T{1};
        for (size_t c = 0; c < NTH; ++c) {
            Xd(i, c) -= target(i, c);
        }
    }
    for (size_t j = 0; j < NU; ++j) {
        const T inv = T{1} / a.scale_u(j);
        Xa(NXL + j, NXL + j) = inv;
        Xd(NXL + j, NXL + j) = inv;
        for (size_t c = 0; c < NTH; ++c) {
            Xd(NXL + j, c) -= target(NXL + j, c) * inv;
        }
    }
    for (size_t k = 0; k < NDM; ++k) {
        Xa(NXL + NU + k, NXL + NU + k) = T{1};
    }

    // the gradient F_x·x̃0_dev on the moves, nothing on the slack
    Matrix<NZ1, NTH, T>          Ft{};
    const Matrix<NMOVES, NTH, T> fm = a.F_x * Xd;
    for (size_t i = 0; i < NMOVES; ++i) {
        for (size_t c = 0; c < NTH; ++c) {
            Ft(i, c) = fm(i, c);
        }
    }

    // each row's shift: −u'_prev on the u rows, B_map·x̃0 on the bounded y and x and the coupled limits, B_map·x̃0_dev on the terminal set
    Matrix<NI1, NTH, T> shift{};
    for (size_t m = 0; m < Z::S.nc; ++m) {
        for (size_t j = 0; j < Z::S.nuc; ++j) {
            for (size_t c = 0; c < NTH; ++c) {
                shift(Rows::u + (m * NU) + j, c) = -Xa(NXL + j, c);
            }
        }
    }
    for (size_t row = Rows::y; row < NI; ++row) {
        const Matrix<NXA, NTH, T>& about = (row < Rows::terminal) ? Xa : Xd;
        for (size_t c = 0; c < NTH; ++c) {
            T sh{0};
            for (size_t k = 0; k < NXA; ++k) {
                sh += a.B_map(row - Rows::y, k) * about(k, c);
            }
            shift(row, c) = sh;
        }
    }
    Matrix<NI1, NTH, T> upper_only{}; // the terminal rows' target term G_target·[y_t; u_t], on their upper side
    if constexpr (Z::S.nt_max > 0) {
        Matrix<NY + NU, NTH, T> q{};
        for (size_t c = 0; c < NTH; ++c) {
            for (size_t i = 0; i < NY; ++i) {
                T y{0};
                for (size_t k = 0; k < NXL; ++k) {
                    y += a.C(i, k) * target(k, c);
                }
                if (c >= NXL + NU && c < NXL + NU + NDM) {
                    y += a.Cd(i, c - NXL - NU);
                }
                q(i, c) = y;
            }
            for (size_t j = 0; j < NU; ++j) {
                q(NY + j, c) = target(NXL + j, c);
            }
        }
        const auto tq = a.G_terminal_target * q;
        for (size_t row = 0; row < a.n_terminal; ++row) {
            for (size_t c = 0; c < NTH; ++c) {
                upper_only(Rows::terminal + row, c) = tq(row, c);
            }
        }
    }

    // one-sided rows [upper; lower] in s
    ParametricQP<NZ1, 2 * NI1, NTH, T> qp{};
    qp.H = a.H;
    qp.G = a.A_con.one_sided();
    constexpr T sentinel = unbounded_bound<T>() / T{4};
    for (size_t i = 0; i < NI1; ++i) {
        const T hi = a.b_bound.upper(i);
        const T lo = a.b_bound.lower(i);
        qp.live[i] = hi < sentinel;
        qp.live[NI1 + i] = lo > -sentinel;
        qp.w(i) = qp.live[i] ? hi : unbounded_bound<T>();
        qp.w(NI1 + i) = qp.live[NI1 + i] ? -lo : unbounded_bound<T>();
        for (size_t c = 0; c < NTH; ++c) {
            const T up = shift(i, c) - upper_only(i, c);
            const T dn = -shift(i, c);
            qp.S(i, c) = up * half(c);
            qp.S(NI1 + i, c) = dn * half(c);
            if (qp.live[i]) {
                qp.w(i) += up * mid(c);
            }
            if (qp.live[NI1 + i]) {
                qp.w(NI1 + i) += dn * mid(c);
            }
        }
    }
    for (size_t i = 0; i < NZ1; ++i) {
        T c0{0};
        for (size_t c = 0; c < NTH; ++c) {
            qp.Fs(i, c) = Ft(i, c) * half(c);
            c0 += Ft(i, c) * mid(c);
        }
        qp.c(i) = c0;
    }
    return qp;
}

/** @brief The range @p range as θ's box in the QP's frame: less the operating point about one (x_op on the law's model, u_op, and y_ref at the point). */
template<typename R, typename Range>
[[nodiscard]] constexpr Bounds<ExplicitSizes<R>::NTH, typename R::T> explicit_box(const R& res, const Range& range) {
    using T = R::T;
    using Z = ExplicitSizes<R>;
    ColVec<Z::NTH, T> lo{};
    ColVec<Z::NTH, T> hi{};
    ColVec<Z::NTH, T> point{};
    if constexpr (R::kPoint) {
        const auto x_op = filter_point<Z::NXL, Z::NU, Z::S.nid>(res.operating_point).x;
        for (size_t i = 0; i < Z::NXL; ++i) {
            point(i) = x_op(i);
        }
        for (size_t j = 0; j < Z::NU; ++j) {
            point(Z::NXL + j) = res.operating_point.u(j);
        }
        if constexpr (Z::NREF > 0) {
            const auto r_op = point_reference<Z::S.nid>(res.reference_map, res.operating_point, Matrix<0, Z::NXL, T>{}, Matrix<0, Z::NU, T>{});
            for (size_t k = 0; k < Z::NREF; ++k) {
                point(Z::NXL + Z::NU + Z::NDM + k) = r_op(k);
            }
        }
    }
    const auto put = [&]<size_t N, typename U>(const Bounds<N, U>& b, size_t at) {
        for (size_t i = 0; i < N; ++i) {
            lo(at + i) = static_cast<T>(b.lower(i)) - point(at + i);
            hi(at + i) = static_cast<T>(b.upper(i)) - point(at + i);
        }
    };
    put(range.state, 0);
    put(range.input, Z::NXL);
    put(range.disturbance, Z::NXL + Z::NU);
    put(range.reference, Z::NXL + Z::NU + Z::NDM);
    return Bounds<Z::NTH, T>{.lower = lo, .upper = hi};
}

/**
 * @brief The law of the partition @p part, whose parameter s ∈ [−1, 1] is θ = @p mid + @p half·s over
 *        the box @p box: its regions in θ, each distinct hyperplane of their facets held once.
 *
 * Two regions that meet hold their common hyperplane as two rows, one the other's negative but for
 * the rounding of two active sets' solves. A facet takes a hyperplane already held, on either side,
 * when their values differ by no more than `same` anywhere in the range: the 1-norm of the
 * difference of their unit rows [p, −q], since each |sᵢ| ≤ 1. It is measured from the row first held,
 * so a chain of close hyperplanes does not collapse into one. `same` is √ε/256, or the rounding of a
 * dot product where that is larger, as it is in float. Both are well under √ε, the least radius of a
 * region the exploration keeps, so no region is lost between two hyperplanes merged. Two farther
 * apart stay two, which costs the tick a dot product and no more.
 */
template<typename Law, size_t NTH, size_t NL, size_t NR_max, size_t NF_max, typename T>
[[nodiscard]] constexpr Law region_table(const SPartition<NTH, NL, NR_max, NF_max, T>& part, const Bounds<NTH, T>& box, const ColVec<NTH, T>& mid, const ColVec<NTH, T>& half) {
    using Facet = Law::Facet;
    const T rounding = T{64} * static_cast<T>(NTH + 1) * eps<T>();
    const T same = damp::max(rounding, damp::sqrt(eps<T>()) / T{256});

    // the 1-norm of row f of a less row g of b times sign
    const auto apart = [same](const auto& a, size_t f, const auto& b, size_t g, T sign) -> T {
        T sum = damp::abs(a.q(f) - (sign * b.q(g)));
        for (size_t i = 0; i < NTH && sum <= same; ++i) {
            sum += damp::abs(a.P(f, i) - (sign * b.P(g, i)));
        }
        return sum;
    };

    Law law{};
    T   spread{0};
    for (size_t i = 0; i < NTH; ++i) {
        spread = damp::max(spread, damp::abs(mid(i)) / half(i));
    }
    law.regions = part.count;
    law.range = box;
    law.tolerance = rounding * (T{1} + spread);
    damp::array<size_t, NR_max * NF_max> held_region{}; // the facet each hyperplane was taken from
    damp::array<size_t, NR_max * NF_max> held_facet{};
    damp::array<T, NR_max * NF_max>      held_offset{}; // and the size of its offset
    for (size_t r = 0; r < part.count; ++r) {
        const auto& reg = part.regions[r];
        law.facet_count[r] = static_cast<typename Law::Count>(reg.facets);
        for (size_t f = 0; f < reg.facets && f < NF_max; ++f) {
            const T offset = damp::abs(reg.q(f));
            size_t  side = 2 * law.plane_count; // a hyperplane of its own, unless one held is the same
            for (size_t p = 0; p < law.plane_count && side == 2 * law.plane_count; ++p) {
                if (damp::abs(offset - held_offset[p]) > same) {
                    continue; // apart on both sides
                }
                const auto& held = part.regions[held_region[p]];
                if (apart(reg, f, held, held_facet[p], T{1}) <= same) {
                    side = 2 * p;
                } else if (apart(reg, f, held, held_facet[p], T{-1}) <= same) {
                    side = (2 * p) + 1;
                }
            }
            law.facets[r][f] = static_cast<Facet>(side);
            if (side < 2 * law.plane_count) {
                continue;
            }
            // a facet p·s ≤ q is (p/half)·θ − (q + p·mid/half) ≤ 0
            const size_t p = law.plane_count++;
            held_region[p] = r;
            held_facet[p] = f;
            held_offset[p] = offset;
            T off = -reg.q(f);
            for (size_t i = 0; i < NTH; ++i) {
                law.planes(p, i) = reg.P(f, i) / half(i);
                off -= reg.P(f, i) * mid(i) / half(i);
            }
            law.planes(p, NTH) = off;
        }
        // a map F·s + g is (F/half)·θ + (g − F·mid/half)
        for (size_t l = 0; l < NL; ++l) {
            T off = reg.g(l);
            for (size_t i = 0; i < NTH; ++i) {
                law.maps[r](l, i) = reg.Fs(l, i) / half(i);
                off -= reg.Fs(l, i) * mid(i) / half(i);
            }
            law.maps[r](l, NTH) = off;
        }
    }
    return law;
}

} // namespace detail

/**
 * @brief Solves an MPC's QP offline over a range of its parameter, so that its law looks up a
 *        piecewise-affine map in place of solving the QP on each tick.
 *
 * Solves an MPC's QP offline over a range of its parameter, so that its law looks up a
 * piecewise-affine map in place of solving the QP on each tick. The parameter is
 * θ = [x; u_prev; d; y_ref]: the state, the input held from the last tick, the disturbance channels,
 * and the reference. On each polyhedral region of θ the optimal set of active limits is fixed, and
 * the first move is affine in θ there. The law then finds θ's region and applies its map: no
 * iterations, and a worst-case time set by the region, facet, and hyperplane counts. This suits a fast loop with a
 * small problem, and a certification that wants no iterative solver on the target.
 *
 * @code
 * constexpr double kTs = 0.01; // [s]
 * const auto res = design::mpc<10, 2>(plant, kTs, MPCCost{.Qy = 1.0, .Rdu = 0.1}, ActuatorLimits{.lower = -1.0, .upper = 1.0});
 * const auto ex = design::explicit_mpc<32, 12>(res, ExplicitRange{
 *     .state = {.lower = ColVec{-2.0, -2.0}, .upper = ColVec{2.0, 2.0}},
 *     .input = {.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
 *     .reference = {.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
 * });
 * MPC law{ex};
 * const float u = law.step(r, y); // a lookup, the same command as the online MPC's
 * @endcode
 *
 * The law runs on the design's limits: `set_limits` refuses a change of the u, Δu, output, state,
 * and coupled limits. It takes a reference held over the horizon and Ru toward the target's input: a `Preview`,
 * a `MeasuredPreview`, and a planned trajectory do not compile on it, and `set_input_target` refuses. A region is a fixed
 * set of active limits, so the regions grow in number with θ's size, the control horizon, and the
 * limits: practical for θ of about 6 to 8 entries, a control horizon of 1 to 3, and a few limits. A
 * `HoldSteps` on the design spreads those few moves over a long horizon.
 *
 * @param res   The MPC design (design::mpc's result) it solves, on a held reference.
 * @param range The range of θ to cover (ExplicitRange), sized on the design.
 * @tparam NR_max The regions the law has room for.
 * @tparam NF_max The facets per region the law has room for.
 * @return The design and its law (@ref ExplicitMPCResult).
 *
 * @par Errors
 * - `invalid_parameter`: an end of the range is not finite, or a lower end is not below its upper one.
 * - `not_converged`: the regions overflow `NR_max`, a region's facets overflow `NF_max`, the QP at
 *   the range's centre is infeasible, or a crossing of a facet found no region it could prove (a gap).
 *   Raise both rooms first: soft `OutputLimits` on 2 states, 1 input, and a reference take up to about
 *   60 regions at a control horizon of 1, 105 at 2, and 230 at 3, of up to 26 facets each.
 * - `singular`: the QP's Hessian does not factor.
 * - A failed `res` is returned with its own status.
 *
 * @par Algorithm
 * Region exploration on the QP in the runtime's own form, its gradient and bounds affine in θ. From
 * the range's centre, the QP's active set there gives the first region, its facets the multipliers'
 * signs and the inactive limits. Each facet inside the range is crossed at the centre of its largest
 * ball, and the QP a step past it gives the neighbour's active set; a degenerate crossing is retried
 * at ten and a hundred times the step. Each region keeps the facets that hold a ball, found by small
 * LPs (a dense simplex, each facet's started from its region's, and each answer proved on its data),
 * and the first move and the slack as maps of θ. Every facet inside the range is crossed into a region
 * or out of the QP's feasible set, the certificate that the regions cover the range. Where the limits
 * active on a facet are dependent, several regions may lie past it: the part of the facet past the one
 * found is crossed in turn, until regions lie past all of it, but for pieces thinner than 2.4e-7 of the
 * range's half-width, in double. The facets' hyperplanes are then held once each, those of two regions
 * that meet merged where they agree to far below the thinnest region kept. Run it in double and convert
 * the result (`res.as<float>()`): the facets are scaled to the range, and the regions' tolerance to the
 * scalar.
 *
 * @see "An algorithm for multi-parametric quadratic programming and explicit MPC solutions"
 *      (Tøndel, Johansen & Bemporad, 2003), Automatica 39(3)
 * @see "The explicit linear quadratic regulator for constrained systems" (Bemporad, Morari, Dua &
 *      Pistikopoulos, 2002), Automatica 38(1)
 * @note Compare with MATLAB®'s `generateExplicitMPC(mpcobj, range)`.
 */
template<size_t NR_max, size_t NF_max, typename Art, typename Observer, typename Target, typename Range>
[[nodiscard]] constexpr auto explicit_mpc(const MPCResult<Art, Observer, Target>& res, const Range& range) {
    using R = MPCResult<Art, Observer, Target>;
    using Z = detail::ExplicitSizes<R>;
    using T = R::T;
    using Regions = PiecewiseAffineLaw<Z::NTH, Z::NL, NR_max, NF_max, T>;
    using Out = ExplicitMPCResult<R, Regions>;
    static_assert(detail::explicit_mpc_spec::check<Range>());
    static_assert(
        detail::explicit_without_integer_inputs<R>,
        "An explicit MPC's regions hold the QP's continuous minimizer: a design with IntegerInputs runs online, MPC law{res}."
    );
    constexpr bool kSized = detail::explicit_range_sized<Range, R>;
    Out            out{.mpc = res};
    if constexpr (detail::explicit_mpc_spec::takes<Range>) {
        static_assert(
            kSized,
            "ExplicitRange is sized on the design: .state one entry per state of the law's model (with an InputDelay on the measured state, its delay "
            "states after the plant's), .input one per input, .disturbance one per channel [d̂; d] (left out without one), .reference one per output the "
            "target holds (left out on a regulator)."
        );
    }
    if constexpr (kSized && detail::explicit_without_integer_inputs<R>) {
        if (!res.success) {
            out.status = res.status;
            return out;
        }
        const auto        box = detail::explicit_box(res, range);
        ColVec<Z::NTH, T> mid{};
        ColVec<Z::NTH, T> half{};
        for (size_t i = 0; i < Z::NTH; ++i) {
            if (!damp::isfinite(box.lower(i)) || !damp::isfinite(box.upper(i)) || !(box.upper(i) > box.lower(i))) {
                out.status = DesignStatus::invalid_parameter;
                return out;
            }
            mid(i) = (box.lower(i) + box.upper(i)) / T{2};
            half(i) = (box.upper(i) - box.lower(i)) / T{2};
        }
        damp::array<size_t, Z::NL> kept{};
        for (size_t j = 0; j < Z::NU; ++j) {
            kept[j] = j; // the first move
        }
        if constexpr (Z::NS > 0) {
            kept[Z::NU] = Art::NMOVES; // the slack
        }
        const auto part = detail::explore_regions<NR_max, NF_max, Z::NL>(detail::explicit_qp(res, mid, half), kept);
        out.status = part.status;
        out.success = part.status == DesignStatus::ok;
        if (!out.success) {
            return out;
        }
        out.regions = detail::region_table<Regions>(part, box, mid, half);
    } else {
        static_cast<void>(range); // the message says why
    }
    return out;
}

} // namespace design

/** @brief MPC law{ex}: the explicit design's MPC, the piecewise-affine law in its solver's place. */
template<MpcShape S, typename T, typename Observer, typename Target, typename Regions>
MPC(const design::ExplicitMPCResult<design::MPCResult<design::MPCArtifacts<S, T>, Observer, Target>, Regions>&)
    -> MPC<S, T, detail::runtime_estimator_t<Observer, T>, Regions>;

namespace detail {

/** @brief The online design the explicit design @p Res solves, with static storage: what its filter's store reads. */
template<const auto& Res>
inline constexpr auto explicit_online = Res.mpc;

/** @brief The regions the explicit design @p Res found, at least 1: its Law's room. */
template<const auto& Res>
inline constexpr size_t explicit_regions_used = damp::max(Res.regions.regions, size_t{1});

/** @brief The most facets a region of the explicit design @p Res has, at least 1: its Law's room per region. */
template<const auto& Res>
inline constexpr size_t explicit_facets_used = [] {
    size_t most = 1;
    for (size_t r = 0; r < Res.regions.regions && r < Res.regions.region_room; ++r) {
        most = damp::max(most, static_cast<size_t>(Res.regions.facet_count[r]));
    }
    return most;
}();

/** @brief The distinct hyperplanes of the facets of the explicit design @p Res, at least 1: its Law's room. */
template<const auto& Res>
inline constexpr size_t explicit_planes_used = damp::max(Res.regions.plane_count, size_t{1});

/** @brief The piecewise-affine law of the explicit design @p Res in @p T, sized on its own region, facet, and hyperplane counts. */
template<const auto& Res, typename T>
using explicit_fitted_t = PiecewiseAffineLaw<
    damp::remove_cvref_t<decltype(Res.regions)>::parameters, damp::remove_cvref_t<decltype(Res.regions)>::outputs, explicit_regions_used<Res>, explicit_facets_used<Res>, T,
    explicit_planes_used<Res>>;

/** @brief The table of the explicit design @p Res in @p T, sized on its own counts: its Law's constant of the type. */
template<const auto& Res, typename T>
inline constexpr auto explicit_table = explicit_fitted_t<Res, T>::fitted(damp::as<T>(Res.regions));

/**
 * @brief design::explicit_mpc deploys as MPC with its piecewise-affine law as the solver. The Law of
 *        a `constexpr` design holds the table as a constant of the type, in flash, sized on the
 *        design's own region, facet, and hyperplane counts, and its filter on the design's nonzeros, as the
 *        online MPC's Law does; ::Tunable holds both as members, the table in the same room, and
 *        ::Dense the design's table with its room. The QP's data are members on every spelling.
 */
template<typename Mpc, typename Regions>
struct law_family<design::ExplicitMPCResult<Mpc, Regions>> {
    using Art = damp::remove_cvref_t<decltype(damp::declval<const Mpc&>().mpc)>;
    using Observer = damp::remove_cvref_t<decltype(damp::declval<const Mpc&>().observer)>;

    template<const auto& Res, typename T>
    using dense = MPC<Art::shape, T, runtime_estimator_t<Observer, T>, typename Regions::template as_t<T>>; ///< The design's table, with its room

    /** @brief The table in the design's own counts and the filter on the design's nonzeros, as members. */
    template<const auto& Res, typename T>
    using tunable = MPC<Art::shape, T, typename filter_on_design<explicit_online<Res>, T, Observer, Storage::members>::type, explicit_fitted_t<Res, T>>;

    /** @brief The same, the table and the filter's nonzeros constants of the type. */
    template<const auto& Res, typename T>
    using constant = MPC<Art::shape, T, typename filter_on_design<explicit_online<Res>, T, Observer, Storage::constants>::type, TypeConstant<explicit_table<Res, T>>>;
};

} // namespace detail

} // namespace damp
