// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/model_inverse.hpp"

/**
 * @file model_inverse_design.hpp
 * @brief The design behind design::state_feedforward and design::output_inverse: the plant a model
 *        inverse's operating point is of, the least-squares inverse of B, then the stable inverse: its
 *        decoupling, the ordered Schur form of its inverse dynamics, and its maps of the preview
 */

#include "damp/backend.hpp"
#include "damp/design/detail/disturbance_design.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/block.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/point_plant.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

namespace detail {

/** @brief Which of the model inverses' optional members an Off stands in for (Off, maybe). */
enum class InverseSlot : uint8_t {
    inverse_offset,  ///< A model inverse's offset about an operating point (an inverse about no point): StateFeedforward's u*, OutputInverse's x*
    inverse_tracked, ///< OutputInverseResult::tracked_outputs (an inverse about no point)
};

/**
 * @brief The plant behind a model inverse about an operating point: what places the plant's point
 *        on the inverse's model (set_operating_point), the last parameter of
 *        design::StateFeedforwardResult and design::OutputInverseResult about a point (`false`
 *        about none)
 */
struct InversePlant {
    size_t states{0};       ///< The plant's states
    size_t inputs{0};       ///< The plant's inputs
    size_t input_delays{0}; ///< Input delay states per input
    size_t outputs{0};      ///< The plant's outputs

    /** @brief Whether two points are of the same plant. */
    [[nodiscard]] friend constexpr bool operator==(const InversePlant&, const InversePlant&) = default;
};

/** @brief Whether @p About, the point parameter of a model inverse's design or store, names a plant: an InversePlant about a point, `false` about none. */
template<auto About>
inline constexpr bool inverse_about_point = damp::is_same_v<damp::remove_cvref_t<decltype(About)>, InversePlant>;

/** @brief Whether the point parameters @p A and @p B agree: both about no point, or about a point of the same plant. */
template<auto A, auto B>
[[nodiscard]] consteval bool same_inverse_about() {
    if constexpr (inverse_about_point<A> && inverse_about_point<B>) {
        return A == B;
    } else {
        return !inverse_about_point<A> && !inverse_about_point<B>;
    }
}

} // namespace detail

namespace design {

// the results, which model_inverse.hpp defines
template<size_t NX, size_t NU, typename T, auto OP>
struct [[nodiscard]] StateFeedforwardResult;
template<size_t NX, size_t NU, size_t NP, typename T, auto OP>
struct [[nodiscard]] OutputInverseResult;

namespace detail {

using ::damp::detail::inverse_about_point;
using ::damp::detail::InversePlant;
using ::damp::detail::InverseSlot;

// ---- State reference → input ------------------------------------------------------------

/** @brief The options design::state_feedforward takes: an InputDelay, on its sampled form, and an OperatingPoint. */
using state_feedforward_options = option_set<kind::InputDelay, kind::OperatingPoint>;

/**
 * @brief The options design::output_inverse takes: the controlled outputs, a TrackedOutputs (left
 *        out: every output), an InputDelay on its sampled form, and an OperatingPoint.
 */
using output_inverse_options = option_set<kind::TrackedOutputs, kind::InputDelay, kind::OperatingPoint>;

/**
 * @brief True when the columns of @p M can be inverted with digits to spare: κ = σ_max/σ_min at most
 *        1/√ε (2900 in float, 6.7·10⁷ in double), each column scaled to unit length first
 *
 * An inverse amplifies the relative rounding of what it multiplies by κ, so at 1/√ε half the
 * digits of u* are noise; past it, two inputs act so nearly alike that u* is mostly their
 * difference. The scaling takes the inputs' units out: a torque in mN·m beside a force in kN is
 * not ill-conditioned for that.
 *
 * The singular values do not depend on the order of the inputs, and the diagonal of an unpivoted
 * QR does. For `B = [b₀, b₀ + 10⁻⁴·b₂, b₂]` with `σ₃/σ₁ = 10⁻¹⁷`, every `|R(j, j)|` clears its
 * threshold and `B⁺` has entries of `2·10¹⁶`. With the same columns ordered as
 * `[b₀, b₂, b₀ + 10⁻⁴·b₂]`, the last one shows the rank loss.
 */
template<size_t R, size_t C, typename T>
[[nodiscard]] constexpr bool well_conditioned_columns(const Matrix<R, C, T>& M) {
    Matrix<R, C, T> unit{};
    for (size_t c = 0; c < C; ++c) {
        const T norm = mat::detail::scaled_norm2<T>(R, [&](size_t i) { return damp::abs(M(i, c)); });
        for (size_t i = 0; i < R && norm > T{0}; ++i) {
            unit(i, c) = M(i, c) / norm;
        }
    }
    return mat::rank(unit, damp::sqrt(eps<T>())) == C;
}

/**
 * @brief state_feedforward on the discrete model @p model (the plant's states, then any delay
 *        states): B⁺ = R⁻¹Qᵀ from the QR of B, and B⁺(A − I)
 * @return refused with DesignStatus::singular when B loses rank or nearly does (well_conditioned_columns)
 */
template<StateSpaceModel Sys>
constexpr StateFeedforwardResult<Sys::states, Sys::inputs, typename Sys::scalar, false> feedforward_on(const Sys& model) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    using T = Sys::scalar;
    using Result = StateFeedforwardResult<NX, NU, T, false>;
    if (!well_conditioned_columns(model.B)) {
        return refused<Result>(DesignStatus::singular); // an input does nothing, or almost nothing, the others cannot
    }
    const auto qr = mat::qr_decompose(model.B);
    const auto B_pinv = mat::solve(qr.R.upper_triangle(), Matrix<NU, NX, T>(qr.Q.transpose()));
    if (!B_pinv) {
        return refused<Result>(DesignStatus::singular);
    }
    Result out{};
    out.B_pinv = B_pinv.value();
    out.drift = out.B_pinv * (model.A - Matrix<NX, NX, T>::identity());
    return set_status(out, DesignStatus::ok);
}

/**
 * @brief design::state_feedforward once its call compiles: the options checked, the model
 *        sampled_model builds (@p sys in its own domain, or sampled at @p Ts with @p delay), then
 *        the feedforward on it
 */
template<Domain D, StateSpaceModel Sys, typename Delay, typename... Opts>
[[nodiscard]] constexpr auto feedforward_with(const Sys& sys, typename Sys::scalar Ts, const Delay& delay, const Opts&... opts) {
    constexpr size_t NU = Sys::inputs;
    using T = Sys::scalar;
    state_feedforward_options::check<Opts...>();
    constexpr size_t NXM = Sys::states + delay_states<Delay, NU, Sys::outputs>; // the model's states
    static_assert(NU <= NXM, "state_feedforward: more inputs than states cannot have a full-column-rank B.");
    constexpr bool kFits = check_delays<D, Opts...>();
    using Result = StateFeedforwardResult<NXM, NU, T, false>;
    (static_cast<void>(opts), ...);
    if constexpr (!kFits) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        return Result{}; // the message says why: nothing further
    } else {
        const auto m = sampled_model(sys, Ts, D, delay);
        if (m.status != DesignStatus::ok) {
            return refused<Result>(m.status);
        }
        return feedforward_on(m.law);
    }
}

/**
 * @brief The feedforward @p result about the point @p plant carries or an OperatingPoint among @p opts
 *        gives (point_of): the point on its model (each delay state at u_op, filter_point), which
 *        its runtime works about, so x* and u* are absolute; refused with a linearization's status
 *        (model_status), and with invalid_parameter for a point that is not finite. Itself without
 *        a point.
 */
template<typename... Opts, PlantModel P, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr auto feedforward_about(const P& plant, const StateFeedforwardResult<NX, NU, T, false>& result, const Opts&... opts) {
    static_cast<void>(check_point<P, Opts...>());
    const auto point = point_of(plant, opts...);
    if constexpr (has_point<decltype(point)>) {
        using Given = damp::remove_cvref_t<decltype(point)>;
        using Out = StateFeedforwardResult<
            NX, NU, T, InversePlant{.states = Given::states, .inputs = NU, .input_delays = input_delay_states<decltype(delays_of(opts...))>, .outputs = Given::outputs}>;
        Out out{result.B_pinv, result.drift, result.success, result.status};
        out.operating_point.x = filter_point<NX, NU, input_delay_states<decltype(delays_of(opts...))>>(point).x;
        out.operating_point.u = point.u;
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            return refused<Out>(model);
        }
        return (out.success && !point_finite(point)) ? refused<Out>(DesignStatus::invalid_parameter) : out;
    } else if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
        return refused<StateFeedforwardResult<NX, NU, T, false>>(model);
    } else {
        return result;
    }
}

// ---- Output reference → state and input -------------------------------------------------

/** @brief |M| entry by entry: the size of each term a product of absolute values bounds. */
template<size_t R, size_t C, typename T>
constexpr Matrix<R, C, T> entrywise_abs(const Matrix<R, C, T>& M) {
    Matrix<R, C, T> out{};
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            out(i, j) = damp::abs(M(i, j));
        }
    }
    return out;
}

/** @brief A·M summed over the inner indices [@p j0, @p j1) only, for an M whose other rows are zero. */
template<size_t R, size_t K, size_t C, typename T>
constexpr Matrix<R, C, T> partial_product(const Matrix<R, K, T>& A, const Matrix<K, C, T>& M, size_t j0, size_t j1) {
    Matrix<R, C, T> out{};
    for (size_t i = 0; i < R; ++i) {
        for (size_t c = 0; c < C; ++c) {
            T sum = T{0};
            for (size_t j = j0; j < j1; ++j) {
                sum += A(i, j) * M(j, c);
            }
            out(i, c) = sum;
        }
    }
    return out;
}

/** @brief The relative degree of each controlled output and the decoupling matrix: output i at sample k + rᵢ is C*ᵢ·xₖ + D*ᵢ·uₖ. */
template<size_t NX, size_t NU, typename T>
struct Decoupling {
    damp::array<size_t, NU> r{};                            ///< rᵢ per controlled output
    Matrix<NU, NU, T>       D{};                            ///< D*: row i is Cᵢ·A^(rᵢ−1)·B (Dᵢ when rᵢ = 0)
    Matrix<NU, NX, T>       C{};                            ///< C*: row i is Cᵢ·A^rᵢ
    DesignStatus            status{DesignStatus::singular}; ///< ok, or singular
};

/**
 * @brief Whether the decoupling matrix @p D keeps its rank, or nearly does (well_conditioned_columns),
 *        once each row is scaled to a unit peak, so that no output's units decide it
 */
template<size_t NU, typename T>
[[nodiscard]] constexpr bool unit_rows_full_rank(const Matrix<NU, NU, T>& D) {
    Matrix<NU, NU, T> unit_rows = D;
    for (size_t i = 0; i < NU; ++i) {
        T peak = T{0};
        for (size_t c = 0; c < NU; ++c) {
            peak = damp::max(peak, damp::abs(D(i, c)));
        }
        for (size_t c = 0; c < NU; ++c) {
            unit_rows(i, c) = D(i, c) / peak;
        }
    }
    return well_conditioned_columns(unit_rows); // singular values: an unpivoted QR's verdict depends on the column order
}

/**
 * @brief The first nonzero Markov parameter of each controlled output, and the decoupling matrix
 *
 * A Markov row m = Cᵢ·A^(j−1)·B counts as zero when every entry is within 16(j + 1)·n·ε of the
 * same product taken in absolute values, |Cᵢ|·|A|^(j−1)·|B|. That bound does not change when
 * the states are rescaled, so the relative degree does not depend on their units. An output no
 * input reaches within n samples is refused, and so is a decoupling matrix that loses rank, or
 * nearly does (well_conditioned_columns), once its rows are scaled to unit size.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr Decoupling<NX, NU, T> decoupling(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NU, NX, T>& Cz,
    const Matrix<NU, NU, T>& Dz
) {
    Decoupling<NX, NU, T>   out{};
    const Matrix<NX, NX, T> A_abs = entrywise_abs(A);
    const Matrix<NX, NU, T> B_abs = entrywise_abs(B);
    for (size_t i = 0; i < NU; ++i) {
        bool direct = false;
        for (size_t c = 0; c < NU; ++c) {
            direct = direct || (Dz(i, c) != T{0});
        }
        if (direct) {
            out.r[i] = 0;
            mat::block<1, NU>(out.D, i, 0) = mat::block<1, NU>(Dz, i, 0);
            mat::block<1, NX>(out.C, i, 0) = mat::block<1, NX>(Cz, i, 0);
            continue;
        }
        Matrix<1, NX, T> row = mat::block<1, NX>(Cz, i, 0);
        Matrix<1, NX, T> row_abs = entrywise_abs(row);
        bool             found = false;
        for (size_t j = 1; j <= NX && !found; ++j) {
            const Matrix<1, NU, T> m = row * B;
            const Matrix<1, NU, T> bound = row_abs * B_abs;
            const T                tol = T{16} * static_cast<T>((j + 1) * NX) * eps<T>();
            for (size_t c = 0; c < NU; ++c) {
                found = found || (damp::abs(m(0, c)) > tol * bound(0, c));
            }
            if (found) {
                out.r[i] = j;
                mat::block<1, NU>(out.D, i, 0) = m;
                mat::block<1, NX>(out.C, i, 0) = row * A;
            } else {
                row = row * A;
                row_abs = row_abs * A_abs;
            }
        }
        if (!found) {
            return out; // no input reaches this output: singular
        }
    }
    if (unit_rows_full_rank(out.D)) {
        out.status = DesignStatus::ok;
    }
    return out;
}

/** @brief A real Schur form of the balanced matrix, eigenvalues inside the unit circle first: A = V·T·V⁻¹, V = D·Z. */
template<size_t NX, typename T>
struct DiskSchur {
    Matrix<NX, NX, T>    T_form{};                            ///< Quasi-triangular T: |λ| < 1 in the leading `stable` rows
    Matrix<NX, NX, T>    Z{};                                 ///< Orthogonal Schur vectors of the balanced matrix
    damp::array<int, NX> e{};                                 ///< Balancing exponents: D = diag(2^e)
    size_t               stable{0};                           ///< Eigenvalues with |λ| < 1, counting a pair as two
    damp::array<T, NX>   wr{};                                ///< Real parts of the eigenvalues, in no order
    damp::array<T, NX>   wi{};                                ///< Their imaginary parts
    DesignStatus         status{DesignStatus::not_converged}; ///< ok, singular (an eigenvalue on the unit circle), or not_converged

    /** @brief V = D·Z: Schur coordinates to the model's, column j the model-coordinate image of ζⱼ. */
    constexpr Matrix<NX, NX, T> basis() const { return mat::detail::scaled_rows(Z, e); }

    /** @brief −e: D⁻¹ = diag(2^−e). */
    constexpr damp::array<int, NX> down() const {
        damp::array<int, NX> out{};
        for (size_t i = 0; i < NX; ++i) {
            out[i] = -e[i];
        }
        return out;
    }

    /** @brief V⁻¹·M = Zᵀ·D⁻¹·M: from the model's coordinates to Schur coordinates. */
    template<size_t NC>
    constexpr Matrix<NX, NC, T> to_schur(const Matrix<NX, NC, T>& M) const {
        return Z.transpose() * mat::detail::scaled_rows(M, down());
    }

    /** @brief P = V·diag(0, I)·V⁻¹, the projection on the trailing Schur vectors: exactly 0 where every eigenvalue is stable. */
    constexpr Matrix<NX, NX, T> unstable_projection() const { return partial_product(basis(), to_schur(Matrix<NX, NX, T>::identity()), stable, NX); }
};

/** @brief An orthonormal basis of the state space that opens with the states no output shows (hidden_first). */
template<size_t NX, typename T>
struct HiddenFirst {
    Matrix<NX, NX, T> Q{};       ///< The basis, in balanced units
    size_t            hidden{0}; ///< Its leading columns on which Cᵢ·A^s = 0 for every s < rᵢ
};

/**
 * @brief The states with Cᵢ·A^s·x = 0 for every s < rᵢ, then the rest of the space
 *
 * They are invariant under the inverse dynamics A_z, which holds the zeros on them and only
 * eigenvalues at 0 on the rest. The rows Cᵢ·(A − I)^s, @p step = A − I, span what the rows Cᵢ·A^s
 * do, and at a fast sample time are not nearly parallel. @p e holds the exponents of the states' units.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr HiddenFirst<NX, T> hidden_first(
    const Matrix<NX, NX, T>&       step,
    const Matrix<NU, NX, T>&       Cz,
    const damp::array<size_t, NU>& r,
    const damp::array<int, NX>&    e
) {
    HiddenFirst<NX, T> out{.hidden = NX};
    Matrix<NX, NX, T>  shown{}; // the rows, as columns
    for (size_t i = 0; i < NU; ++i) {
        Matrix<1, NX, T> row = mat::block<1, NX>(Cz, i, 0);
        for (size_t s = 0; s < r[i]; ++s) {
            for (size_t j = 0; j < NX; ++j) {
                shown(j, NX - out.hidden) = mat::detail::scale_by_pow2(row(0, j), e[j]);
            }
            --out.hidden;
            row = row * step;
        }
    }
    const auto qr = mat::full_qr(shown); // Q's leading columns span the rows, the others what they do not show
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            out.Q(i, j) = qr.Q(i, NX - 1 - j);
        }
    }
    return out;
}

/**
 * @brief The real Schur form of the inverse dynamics @p Az = A − B·K, K = D*⁻¹·C* = @p K_dec, with
 *        the eigenvalues inside the unit circle leading
 *
 * A Schur form is right to the roundoff of the norm it is taken at. At a fast sample time the zeros
 * lie at a distance of h·A's size from 1, and A_z holds eigenvalues at 0 beside them, one per sample
 * of relative degree, so roundoff at A_z's own size hides what tells the zeros apart. The form is
 * therefore taken of A_z − I, with A − I formed first, which is exact near I, and in a basis where
 * the zeros' block stands apart from the eigenvalues at 0 (hidden_first), which the reduction
 * does not mix.
 *
 * The states are balanced first (mat::detail::balance_exponents: powers of two, exact), so the
 * split does not depend on their units. The balance reads |A| + |A_z|, as A_z alone leaves a state
 * that the feedback cuts off without a scale. An eigenvalue within √ε of the unit circle has
 * neither a causal nor an anticausal bounded solution and is refused as DesignStatus::singular.
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §7.6 (ordered Schur form)
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr DiskSchur<NX, T> disk_ordered_schur(
    const Matrix<NX, NX, T>&       A,
    const Matrix<NX, NU, T>&       B,
    const Matrix<NU, NX, T>&       Cz,
    const damp::array<size_t, NU>& r,
    const Matrix<NU, NX, T>&       K_dec,
    const Matrix<NX, NX, T>&       Az
) {
    DiskSchur<NX, T> out{};
    out.e = mat::detail::balance_exponents(Matrix<NX, NX, T>(entrywise_abs(A) + entrywise_abs(Az)), mat::detail::BalanceFor::balanced_units);
    const Matrix<NX, NX, T>  step = A - Matrix<NX, NX, T>::identity();
    const HiddenFirst<NX, T> basis = hidden_first(step, Cz, r, out.e);
    const Matrix<NU, NX, T>  K_basis = K_dec * mat::detail::scaled_rows(basis.Q, out.e);
    out.T_form = basis.Q.transpose() * ((mat::detail::balanced(step, out.e) * basis.Q) - (mat::detail::scaled_rows(B, out.down()) * K_basis));
    for (size_t i = basis.hidden; i < NX; ++i) {
        for (size_t j = 0; j < basis.hidden; ++j) {
            out.T_form(i, j) = T{0};
        }
    }
    Matrix<NX, NX, T> Z{};
    if (!mat::all_of(out.T_form, [](T v) { return damp::isfinite(v); }) || !mat::detail::schur_reduce(out.T_form, Z, out.wr, out.wi)) {
        return out; // not_converged
    }
    out.Z = basis.Q * Z;
    const T band = damp::sqrt(eps<T>());
    size_t  inside = 0;
    for (size_t i = 0; i < NX; ++i) {
        out.T_form(i, i) += T{1};
        out.wr[i] += T{1};
        const T modulus = damp::hypot(out.wr[i], out.wi[i]);
        if (damp::abs(modulus - T{1}) <= band) {
            out.status = DesignStatus::singular; // a zero on the unit circle: no bounded inverse
            return out;
        }
        if (modulus < T{1}) {
            ++inside;
        }
    }
    out.stable = mat::detail::reorder_schur(out.T_form, out.Z, [](const damp::complex<T>& lambda) { return lambda.abs() < T{1}; });
    if (out.stable == inside) {
        out.status = DesignStatus::ok;
    }
    return out;
}

/**
 * @brief Solve (T₂₂ − σI)·X₂ = X₂ in place on the rows from @p first on of a real Schur form, by
 *        back substitution over its 1×1 and 2×2 diagonal blocks
 *
 * The rows above @p first are not read or written. A 2×2 block is solved by Cramer's rule; the
 * form is standardized, so its determinant |λ − σ|² is that of a complex pair. False when a
 * diagonal block is singular.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool trailing_solve(const Matrix<NX, NX, T>& Tf, size_t first, T shift, Matrix<NX, NU, T>& X) {
    size_t end = NX; // rows [end, NX) are solved
    while (end > first) {
        const bool   pair = (end - first >= 2) && mat::detail::schur_subdiagonal(Tf, end - 2);
        const size_t top = pair ? end - 2 : end - 1;
        for (size_t c = 0; c < NU; ++c) {
            for (size_t i = top; i < end; ++i) {
                for (size_t j = end; j < NX; ++j) {
                    X(i, c) -= Tf(i, j) * X(j, c);
                }
            }
        }
        if (pair) {
            const T a = Tf(top, top) - shift;
            const T b = Tf(top, top + 1);
            const T c2 = Tf(top + 1, top);
            const T d = Tf(top + 1, top + 1) - shift;
            const T det = (a * d) - (b * c2);
            if (!(damp::abs(det) > T{0})) {
                return false;
            }
            for (size_t c = 0; c < NU; ++c) {
                const T r0 = X(top, c);
                const T r1 = X(top + 1, c);
                X(top, c) = ((d * r0) - (b * r1)) / det;
                X(top + 1, c) = ((a * r1) - (c2 * r0)) / det;
            }
        } else {
            const T a = Tf(top, top) - shift;
            if (!(damp::abs(a) > T{0})) {
                return false;
            }
            for (size_t c = 0; c < NU; ++c) {
                X(top, c) = X(top, c) / a;
            }
        }
        end = top;
    }
    return true;
}

/**
 * @brief The anticausal part of the inverse in Schur coordinates: ζ₂ per unit y*ₖ₊ₗ, one NX × NU
 *        block per preview sample (rows below `stable` only)
 *
 * The unstable block T₂₂ runs backwards: ζ₂,ₖ = −Σⱼ T₂₂^−(j+1)·B₂·ŷₖ₊ⱼ with ŷᵢ,ₖ₊ⱼ = y*ᵢ,ₖ₊ⱼ₊rᵢ.
 * The terms the preview holds are exact; past it the reference is held at its last sample,
 * whose geometric tail is −T₂₂^−j₀·(T₂₂ − I)⁻¹·B₂ with j₀ = NP − 1 − rᵢ. Each power is a back
 * substitution on T₂₂ alone (trailing_solve), so no inverse is formed and the stable rows cost
 * nothing. nullopt if a diagonal block is singular.
 */
template<size_t NP, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<damp::array<Matrix<NX, NU, T>, NP>> anticausal_preview(
    const DiskSchur<NX, T>&        sch,
    const Matrix<NX, NU, T>&       B_schur,
    const damp::array<size_t, NU>& r
) {
    Matrix<NX, NU, T> power{}; // T₂₂^−(j+1)·B₂
    for (size_t row = sch.stable; row < NX; ++row) {
        for (size_t c = 0; c < NU; ++c) {
            power(row, c) = B_schur(row, c);
        }
    }
    Matrix<NX, NU, T> tail = power; // T₂₂^−j·(T₂₂ − I)⁻¹·B₂
    if (!trailing_solve(sch.T_form, sch.stable, T{0}, power) || !trailing_solve(sch.T_form, sch.stable, T{1}, tail)) {
        return damp::nullopt;
    }
    damp::array<Matrix<NX, NU, T>, NP> coeff{};
    for (size_t j = 0; j < NP; ++j) {
        for (size_t i = 0; i < NU; ++i) {
            const size_t j0 = NP - 1 - r[i];
            for (size_t row = sch.stable; row < NX; ++row) {
                if (j < j0) {
                    coeff[j + r[i]](row, i) -= power(row, i);
                } else if (j == j0) {
                    coeff[NP - 1](row, i) -= tail(row, i);
                }
            }
        }
        if (!trailing_solve(sch.T_form, sch.stable, T{0}, power) || !trailing_solve(sch.T_form, sch.stable, T{0}, tail)) {
            return damp::nullopt;
        }
    }
    return coeff;
}

/**
 * @brief The steady state's system M = [A − I, B; C_z, D_z] with the states in units of
 *        D = diag(2^@p e), so no state in small units hides behind a large one
 */
template<size_t NX, size_t NU, typename T>
constexpr Matrix<NX + NU, NX + NU, T> rest_system(
    const Matrix<NX, NX, T>&    A,
    const Matrix<NX, NU, T>&    B,
    const Matrix<NU, NX, T>&    Cz,
    const Matrix<NU, NU, T>&    Dz,
    const damp::array<int, NX>& e
) {
    Matrix<NX + NU, NX + NU, T> M{};
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            M(i, j) = mat::detail::scale_by_pow2((i == j) ? A(i, j) - T{1} : A(i, j), e[j] - e[i]);
        }
        for (size_t c = 0; c < NU; ++c) {
            M(i, NX + c) = mat::detail::scale_by_pow2(B(i, c), -e[i]);
            M(NX + c, i) = mat::detail::scale_by_pow2(Cz(c, i), e[i]);
        }
    }
    mat::block<NU, NU>(M, NX, NX) = Dz;
    return M;
}

/**
 * @brief The steady state z = [D⁻¹·X_h; U_h] per unit reference, from @p M·z = [0; I] (rest_system),
 *        or nullopt where M is singular
 *
 * Solved on the model and not on the inverse dynamics, as (I − A_z)·X_h = B·D*⁻¹: that one is as
 * ill conditioned as the decoupling matrix D*, which the steady state does not depend on. The
 * outputs' rows are of the size of 1 and the states' of h·A's, so the pivoting may choose badly,
 * and two refinements on the same factors bring each row to its own roundoff.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX + NU, NU, T>> rest_solution(const Matrix<NX + NU, NX + NU, T>& M) {
    const auto lu = mat::lu_decomposition(M);
    if (!lu) {
        return damp::nullopt;
    }
    damp::optional<Matrix<NX + NU, NU, T>> z{Matrix<NX + NU, NU, T>{}};
    for (size_t pass = 0; pass < 3; ++pass) { // the solve, and two refinements
        Matrix<NX + NU, NU, T> miss = -(M * *z);
        for (size_t i = 0; i < NU; ++i) {
            miss(NX + i, i) += T{1};
        }
        const auto step = mat::detail::lu_solved(*lu, miss);
        if (!step) {
            return damp::nullopt;
        }
        *z += *step;
    }
    return z;
}

/**
 * @brief The steady-state certificate: @p z = [D⁻¹·X_h; U_h] solves M·z = [0; I], @p M the
 *        rest_system, with a normwise backward error below √ε
 *
 * Per unit output, the residual r of column c is checked against ‖M‖·‖z_c‖ + 1 (∞-norms, z_c the
 * column). An entrywise test of the state rows would compare roundoff with
 * roundoff on a plant with an integrator, whose steady state leaves whole terms exactly zero. The
 * output rows C_z·X_h + D_z·U_h = I are also checked entry by entry, against √ε·(sᵢ + 1) with sᵢ
 * the largest entry of its row in |M||z|: a large ‖A‖ in the normwise bound would
 * otherwise pass an output that misses its reference at rest by percents.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool holds_steady_state(const Matrix<NX + NU, NX + NU, T>& M, const Matrix<NX + NU, NU, T>& z) {
    Matrix<NX + NU, NU, T> residual = M * z;
    for (size_t i = 0; i < NU; ++i) {
        residual(NX + i, i) -= T{1};
    }
    T M_norm = T{0};
    for (size_t i = 0; i < NX + NU; ++i) {
        T row = T{0};
        for (size_t j = 0; j < NX + NU; ++j) {
            row += damp::abs(M(i, j));
        }
        M_norm = damp::max(M_norm, row);
    }
    const T tol = damp::sqrt(eps<T>());
    for (size_t c = 0; c < NU; ++c) {
        T z_norm = T{0};
        T r_norm = T{0};
        for (size_t i = 0; i < NX + NU; ++i) {
            z_norm = damp::max(z_norm, damp::abs(z(i, c)));
            r_norm = damp::max(r_norm, damp::abs(residual(i, c)));
        }
        if (!(r_norm <= tol * ((M_norm * z_norm) + T{1}))) {
            return false;
        }
    }
    const Matrix<NX + NU, NU, T> terms = entrywise_abs(M) * entrywise_abs(z);
    for (size_t i = 0; i < NU; ++i) {
        T row_scale = T{0};
        for (size_t c = 0; c < NU; ++c) {
            row_scale = damp::max(row_scale, terms(NX + i, c));
        }
        for (size_t c = 0; c < NU; ++c) {
            if (!(damp::abs(residual(NX + i, c)) <= tol * (row_scale + T{1}))) {
                return false;
            }
        }
    }
    return true;
}

/**
 * @brief OutputInverseResult::output_miss: what the outputs miss a unit step by that the preview
 *        does not show until it enters at its end
 *
 * Until then x* holds the old steady state, and then it moves by @p entry, the last columns of
 * X_p, a jump the model does not make. The error the jump leaves runs on A_z, and
 * Cᵢ·A_z^rᵢ = 0, so output i misses by Cᵢ·A^s·entry at the rᵢ samples s = 0 … rᵢ − 1 after the
 * step enters and by nothing at any other: the miss of C·x* itself, not a bound on it. The sum
 * along the row is for every reference stepping at once, by at most 1 each.
 *
 * That miss depends on the units of the states, and is nearly 0 where the jump runs along the
 * zeros' own direction, which no output shows: the plant then misses, since it cannot follow x*.
 * So the result is at least what a plant of one output misses by under any input that starts when
 * the step enters. Its output error e must cancel the share of the zero z past the preview,
 * Σⱼ z^−(j+1)·eⱼ = −z^−m/(z − 1) with m = @p ahead, and |eⱼ| ≤ E keeps the left side within
 * E/(|z| − 1), so E ≥ |z|^−m·(|z| − 1)/|z − 1|, which is |z|^−m for a real zero above 1.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr T preview_miss(
    const Matrix<NX, NX, T>&       A,
    const Matrix<NU, NX, T>&       Cz,
    const damp::array<size_t, NU>& r,
    const DiskSchur<NX, T>&        sch,
    const Matrix<NX, NU, T>&       entry,
    size_t                         ahead
) {
    T miss = T{0};
    for (size_t i = 0; i < NX; ++i) {
        const T modulus = damp::hypot(sch.wr[i], sch.wi[i]);
        if (modulus > T{1}) {
            miss = damp::max(miss, damp::pow(T{1} / modulus, ahead) * (modulus - T{1}) / damp::hypot(sch.wr[i] - T{1}, sch.wi[i]));
        }
    }
    for (size_t i = 0; i < NU; ++i) {
        Matrix<1, NX, T> row = mat::block<1, NX>(Cz, i, 0); // Cᵢ·A^s
        for (size_t s = 0; s < r[i]; ++s) {
            const Matrix<1, NU, T> per_input = entrywise_abs(Matrix<1, NU, T>(row * entry));
            T                      sum = T{0};
            for (size_t c = 0; c < NU; ++c) {
                sum += per_input(0, c);
            }
            miss = damp::max(miss, sum);
            row = row * A;
        }
    }
    return miss;
}

/** @brief True when every entry of the maps the runtime of @p result multiplies by is finite. */
template<size_t NX, size_t NU, size_t NP, typename T>
[[nodiscard]] constexpr bool maps_finite(const OutputInverseResult<NX, NU, NP, T, false>& result) {
    const auto finite = [](T v) { return damp::isfinite(v); };
    return mat::all_of(result.x_hold, finite) && mat::all_of(result.u_hold, finite) && mat::all_of(result.x_preview, finite) && mat::all_of(result.u_preview, finite)
        && mat::all_of(result.zero_dynamics, finite) && mat::all_of(result.zero_preview, finite) && mat::all_of(result.u_zero, finite);
}

/** @brief The inverse's maps on one preview step l, per unit y*ₖ₊ₗ (assemble_inverse). */
template<size_t NX, size_t NU, typename T>
struct PreviewStep {
    Matrix<NX, NU, T> Gs{};                           ///< The causal part's state s, in the model's coordinates
    Matrix<NX, NU, T> Gx{};                           ///< The state x*
    Matrix<NU, NU, T> Gu{};                           ///< The input u*
    DesignStatus      status{DesignStatus::singular}; ///< ok, or singular: D* gives no input for the outputs whose relative degree is l
};

/**
 * @brief The inverse's maps on preview step @p l, per unit y*ₖ₊ₗ, from ζ₂'s @p anti, with only
 *        unstable rows: x* = V·ζ₂, and s's input, A_z·x* + B_z·ŷ less its unstable part (@p P)
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr PreviewStep<NX, NU, T> preview_step(
    size_t                       l,
    const Decoupling<NX, NU, T>& dec,
    const Matrix<NU, NX, T>&     K_dec,
    const Matrix<NX, NX, T>&     Az,
    const Matrix<NX, NU, T>&     Bz,
    const DiskSchur<NX, T>&      sch,
    const Matrix<NX, NX, T>&     V,
    const Matrix<NX, NX, T>&     P,
    const Matrix<NX, NU, T>&     anti
) {
    PreviewStep<NX, NU, T> out{};
    Matrix<NU, NU, T>      lead{}; // ŷ per unit y*ₖ₊ₗ: the outputs whose relative degree is l
    bool                   leads = false;
    for (size_t i = 0; i < NU; ++i) {
        if (dec.r[i] == l) {
            lead(i, i) = T{1};
            leads = true;
        }
    }
    out.Gs = Bz * lead;
    if (sch.stable < NX) {
        out.Gx = partial_product(V, anti, sch.stable, NX);
        out.Gs += Az * out.Gx;
        out.Gs = out.Gs - (P * out.Gs);
        out.Gu = -(K_dec * out.Gx);
    }
    if (leads) {
        const auto lead_u = mat::lu_solve(dec.D, lead);
        if (!lead_u) {
            return out;
        }
        out.Gu += lead_u.value();
    }
    out.status = DesignStatus::ok;
    return out;
}

/**
 * @brief S = V·blkdiag(T₁₁, 0)·V⁻¹, the inverse dynamics on the stable part alone
 *
 * Where every zero is stable S is A_z itself, to its last digit: the product would carry its own
 * roundoff, relative to the 1 that the zeros of a fast sampled model lie close to. With zeros
 * outside the unit circle, S is I − P, @p P the unstable_projection, plus V·blkdiag(T₁₁ − I, 0)·V⁻¹,
 * whose terms are of h·A's size. A_z less its unstable part would cancel a large zero's digits.
 */
template<size_t NX, typename T>
constexpr Matrix<NX, NX, T> stable_dynamics(const Matrix<NX, NX, T>& Az, const DiskSchur<NX, T>& sch, const Matrix<NX, NX, T>& P) {
    if (sch.stable == NX) {
        return Az;
    }
    const auto        identity = Matrix<NX, NX, T>::identity();
    Matrix<NX, NX, T> step{}; // blkdiag(T₁₁ − I, 0)
    for (size_t i = 0; i < sch.stable; ++i) {
        for (size_t j = 0; j < sch.stable; ++j) {
            step(i, j) = sch.T_form(i, j) - identity(i, j);
        }
    }
    return (identity - P) + (sch.basis() * (step * sch.to_schur(identity)));
}

/**
 * @brief The runtime maps of the inverse from its parts, in the model's coordinates and on the
 *        preview's steps, certified on the steady state
 *
 * The causal part's state s, the stable part of x*, runs s ← S·s + Σₗ Sₗ·y*ₖ₊ₗ (stable_dynamics,
 * preview_step). Taking s about its value at rest, Σ·y*ₖ with Σ = X_h less the unstable part's
 * share, leaves a state driven by the steps y*ₖ₊ₗ − y*ₖ alone.
 */
template<size_t NP, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr OutputInverseResult<NX, NU, NP, T, false> assemble_inverse(
    const StateSpace<NX, NU, NY, T, NW, NV>&  sys,
    const Matrix<NU, NX, T>&                  Cz,
    const Matrix<NU, NU, T>&                  Dz,
    const Decoupling<NX, NU, T>&              dec,
    const Matrix<NU, NX, T>&                  K_dec,
    const Matrix<NX, NX, T>&                  Az,
    const Matrix<NX, NU, T>&                  Bz,
    const DiskSchur<NX, T>&                   sch,
    const damp::array<Matrix<NX, NU, T>, NP>& anti
) {
    using Result = OutputInverseResult<NX, NU, NP, T, false>;
    Result     out{};
    const auto M = rest_system(sys.A, sys.B, Cz, Dz, sch.e);
    const auto rest = rest_solution<NX, NU>(M);
    if (!rest) {
        return refused<Result>(DesignStatus::singular);
    }
    out.x_hold = mat::detail::scaled_rows(Matrix<NX, NU, T>(mat::block<NX, NU>(*rest, 0, 0)), sch.e);
    out.u_hold = mat::block<NU, NU>(*rest, NX, 0);
    const Matrix<NX, NX, T> V = sch.basis();
    const Matrix<NX, NX, T> P = sch.unstable_projection();
    out.zero_dynamics = stable_dynamics(Az, sch, P);
    Matrix<NX, NU, T> s_rest = out.x_hold; // Σ
    for (size_t l = 0; l < NP; ++l) {
        const PreviewStep<NX, NU, T> step = preview_step(l, dec, K_dec, Az, Bz, sch, V, P, anti[l]);
        if (step.status != DesignStatus::ok) {
            return refused<Result>(DesignStatus::singular);
        }
        s_rest -= step.Gx;
        if (l > 0) {
            mat::block<NX, NU>(out.x_preview, 0, NU * (l - 1)) = step.Gx;
            mat::block<NU, NU>(out.u_preview, 0, NU * (l - 1)) = step.Gu;
            mat::block<NX, NU>(out.zero_preview, 0, NU * (l - 1)) = step.Gs;
        }
    }
    out.u_zero = -K_dec;
    const Matrix<NX, NU, T> first = mat::block<NX, NU>(out.zero_preview, 0, 0);
    mat::block<NX, NU>(out.zero_preview, 0, 0) = first - s_rest; // s about rest: −Σ·(y*ₖ₊₁ − y*ₖ)
    size_t r_max = 0;
    for (size_t i = 0; i < NU; ++i) {
        out.relative_degree[i] = dec.r[i];
        r_max = damp::max(r_max, dec.r[i]);
    }
    out.unstable_zeros = NX - sch.stable;
    if (out.unstable_zeros > 0) {
        out.output_miss = preview_miss(sys.A, Cz, dec.r, sch, Matrix<NX, NU, T>(mat::block<NX, NU>(out.x_preview, 0, NU * (NP - 2))), NP - 1 - r_max);
    }
    if (!maps_finite(out)) {
        return refused<Result>(DesignStatus::not_converged); // a map past the largest number
    }
    if (!holds_steady_state<NX, NU>(M, *rest)) {
        return refused<Result>(DesignStatus::not_converged);
    }
    return set_status(out, DesignStatus::ok);
}

/**
 * @brief output_inverse on the discrete model @p model (the plant's states, then any delay states)
 *        for the controlled outputs @p rows (checked: in range, each once)
 */
template<size_t NP, StateSpaceModel Sys>
constexpr OutputInverseResult<Sys::states, Sys::inputs, NP, typename Sys::scalar, false> inverse_on(const Sys& model, const damp::array<size_t, Sys::inputs>& rows) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    using T = Sys::scalar;
    using Result = OutputInverseResult<NX, NU, NP, T, false>;
    Matrix<NU, NX, T> Cz{};
    Matrix<NU, NU, T> Dz{};
    for (size_t i = 0; i < NU; ++i) {
        mat::block<1, NX>(Cz, i, 0) = mat::block<1, NX>(model.C, rows[i], 0);
        mat::block<1, NU>(Dz, i, 0) = mat::block<1, NU>(model.D, rows[i], 0);
    }

    //! The decoupling structure, then the inverse dynamics A_z and its input B·D*⁻¹.
    const auto dec = decoupling(model.A, model.B, Cz, Dz);
    if (dec.status != DesignStatus::ok) {
        return refused<Result>(dec.status);
    }
    size_t r_max = 0;
    for (size_t i = 0; i < NU; ++i) {
        r_max = damp::max(r_max, dec.r[i]);
    }
    if (r_max + 1 > NP) {
        return refused<Result>(DesignStatus::invalid_parameter); // the preview does not reach the inputs' effect
    }
    const auto K_dec = mat::lu_solve(dec.D, dec.C);                          // D*⁻¹·C*
    const auto Bz_t = mat::lu_solve(dec.D.transpose(), model.B.transpose()); // (B·D*⁻¹)ᵀ
    if (!K_dec || !Bz_t) {
        return refused<Result>(DesignStatus::singular);
    }
    //! A − B·D*⁻¹C* cancels whole entries to roundoff; balancing would scale that noise up to the
    //! size of the real entries and spread the exponents over decades, so it is zeroed first, by
    //! the entrywise bound of the product (as decoupling() bounds C*·B).
    Matrix<NX, NX, T>       Az = model.A - (model.B * K_dec.value());
    const Matrix<NX, NX, T> Az_bound = entrywise_abs(model.A) + (entrywise_abs(model.B) * entrywise_abs(K_dec.value()));
    const T                 cancel_tol = T{16} * static_cast<T>(NX) * eps<T>();
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            if (damp::abs(Az(i, j)) <= cancel_tol * Az_bound(i, j)) {
                Az(i, j) = T{0};
            }
        }
    }
    const auto sch = disk_ordered_schur(model.A, model.B, Cz, dec.r, K_dec.value(), Az);
    if (sch.status != DesignStatus::ok) {
        return refused<Result>(sch.status);
    }
    const Matrix<NX, NU, T> Bz = Bz_t->transpose();
    const auto              anti = anticausal_preview<NP>(sch, sch.to_schur(Bz), dec.r);
    if (!anti) {
        return refused<Result>(DesignStatus::singular);
    }
    return assemble_inverse<NP>(model, Cz, Dz, dec, K_dec.value(), Az, Bz, sch, anti.value());
}

/**
 * @brief design::output_inverse once its call compiles: the options checked, the model
 *        sampled_model builds (@p sys in its own domain, or sampled at @p Ts with @p delay), the
 *        controlled outputs a TrackedOutputs lists (every output without one), then the inverse
 */
template<size_t NP, Domain D, StateSpaceModel Sys, typename Delay, typename... Opts>
[[nodiscard]] constexpr auto inverse_with(const Sys& sys, typename Sys::scalar Ts, const Delay& delay, const Opts&... opts) {
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    output_inverse_options::check<Opts...>();
    constexpr size_t NZ = outputs_listed<option_t<kind::TrackedOutputs, TrackedOutputs<0>, Opts...>>; // 0: every output
    constexpr bool   kSquare = ((NZ == 0) ? NY : NZ) == NU;
    static_assert(
        kSquare,
        "output_inverse inverts as many controlled outputs as the model has inputs: TrackedOutputs{{i, ...}}, one per input, or none on a model with as many outputs as inputs."
    );
    constexpr bool kFits = check_delays<D, Opts...>() && kSquare;
    using Result = OutputInverseResult<Sys::states + delay_states<Delay, NU, NY>, NU, NP, T, false>;
    if constexpr (!kFits) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        (static_cast<void>(opts), ...);
        return Result{}; // the message says why: nothing further
    } else {
        const auto m = sampled_model(sys, Ts, D, delay);
        if (m.status != DesignStatus::ok) {
            return refused<Result>(m.status);
        }
        const auto rows = selected_outputs<NY>(listed_outputs(option<kind::TrackedOutputs>(TrackedOutputs<0>{}, opts...)));
        if (!rows) {
            return refused<Result>(DesignStatus::bad_index_lists);
        }
        return inverse_on<NP>(m.law, *rows);
    }
}

/**
 * @brief The inverse @p result about the point @p plant carries or an OperatingPoint among @p opts gives
 *        (point_of): the point on its model (filter_point) with y_op on the controlled outputs,
 *        which its runtime works about, so y*, x*, and u* are absolute; refused with a
 *        linearization's status (model_status), and with invalid_parameter for a point that is
 *        not finite. Itself without a point.
 */
template<typename... Opts, PlantModel P, size_t NX, size_t NU, size_t NP, typename T>
[[nodiscard]] constexpr auto inverse_about(const P& plant, const OutputInverseResult<NX, NU, NP, T, false>& result, const Opts&... opts) {
    static_cast<void>(check_point<P, Opts...>());
    const auto point = point_of(plant, opts...);
    if constexpr (has_point<decltype(point)>) {
        using Given = damp::remove_cvref_t<decltype(point)>;
        using Out = OutputInverseResult<
            NX, NU, NP, T, InversePlant{.states = Given::states, .inputs = NU, .input_delays = input_delay_states<decltype(delays_of(opts...))>, .outputs = Given::outputs}>;
        Out out{
            result.x_hold, result.u_hold, result.x_preview, result.u_preview, result.zero_dynamics, result.zero_preview,
            result.u_zero, result.relative_degree, result.unstable_zeros, result.output_miss, result.success, result.status
        };
        const auto held = held_selector<plant_outputs<P>, T>(option<kind::TrackedOutputs>(TrackedOutputs<0>{}, opts...)); // the controlled outputs, as a map of y
        if constexpr (damp::remove_cvref_t<decltype(held)>::rows() == NU) {
            out.operating_point.x = filter_point<NX, NU, input_delay_states<decltype(delays_of(opts...))>>(point).x;
            out.operating_point.u = point.u;
            out.operating_point.y = ColVec<NU, T>(held * point.y);
            if (const auto rows = selected_outputs<plant_outputs<P>>(listed_outputs(option<kind::TrackedOutputs>(TrackedOutputs<0>{}, opts...)))) {
                for (size_t i = 0; i < NU; ++i) {
                    out.tracked_outputs[i] = (*rows)[i]; // the plant's output held in row i
                }
            }
        }
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            return refused<Out>(model);
        }
        return (out.success && !point_finite(point)) ? refused<Out>(DesignStatus::invalid_parameter) : out;
    } else if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
        return refused<OutputInverseResult<NX, NU, NP, T, false>>(model);
    } else {
        return result;
    }
}

} // namespace detail
} // namespace design
} // namespace damp
