// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/explicit_mpc.hpp"

/**
 * @file explicit_mpc_design.hpp
 * @brief The design behind design::explicit_mpc: the parameter's sizes and the checks of its range, the
 *        MPC's QP as a function of the parameter, its box, and the table of the regions found
 */

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/mpc_types.hpp"
#include "damp/design/detail/mp_qp.hpp"
#include "damp/design/options.hpp"
#include "damp/design/qp_types.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace design {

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
} // namespace design
} // namespace damp
