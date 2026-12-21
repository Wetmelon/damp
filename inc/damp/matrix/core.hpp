// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/matrix/matrix.hpp"

/**
 * @file core.hpp
 * @brief Fixed-size stack-allocated matrix type
 */

#include "damp/backend.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp {

/* Concrete (owning) types */
template<size_t Rows, size_t Cols, typename T>
struct Matrix;

template<size_t N, typename T>
struct ColVec;

template<size_t N, typename T>
struct RowVec;

/* Non-owning Views */
template<size_t N, typename T>
struct Diagonal;

template<size_t N, typename T>
struct UpperTriangle;

template<size_t N, typename T>
struct LowerTriangle;

template<size_t Rows, size_t Cols, size_t ParentCols, typename T>
struct Block;

template<size_t Rows, size_t Cols, typename T>
struct RowView;

template<size_t Rows, size_t Cols, typename T>
struct ColView;

template<size_t Rows, size_t Cols, typename T>
struct TransposeView;

namespace detail {

/**
 * @brief Inclusive address ranges. Relational `<` is defined inside one array, which
 * is the only case where two views can share an element. Different objects
 * never alias; a spurious overlap there only costs a snapshot.
 */
template<typename T>
[[nodiscard]] constexpr bool address_ranges_overlap(const T* a_first, const T* a_last, const T* b_first, const T* b_last) {
    const T* const a_lo = (a_last < a_first) ? a_last : a_first;
    const T* const a_hi = (a_last < a_first) ? a_first : a_last;
    const T* const b_lo = (b_last < b_first) ? b_last : b_first;
    const T* const b_hi = (b_last < b_first) ? b_first : b_last;
    return !(a_hi < b_lo) && !(b_hi < a_lo);
}

/**
 * @brief Element overlap of two row-major rectangles. Bounding spans reject the
 * disjoint case; the address walk rejects a strided gap that the span still covers.
 */
template<typename T>
[[nodiscard]] constexpr bool rects_share_element(
    const T* a, size_t a_rows, size_t a_cols, size_t a_stride,
    const T* b, size_t b_rows, size_t b_cols, size_t b_stride
) {
    if (a_rows == 0 || a_cols == 0 || b_rows == 0 || b_cols == 0) {
        return false;
    }
    if (damp::is_constant_evaluated()) {
        return true; // `<` across objects is not a constant expression; snapshot instead
    }
    const T* const a_last = a + ((a_rows - 1) * a_stride) + (a_cols - 1);
    const T* const b_last = b + ((b_rows - 1) * b_stride) + (b_cols - 1);
    if (!address_ranges_overlap(a, a_last, b, b_last)) {
        return false;
    }
    for (size_t i = 0; i < a_rows; ++i) {
        for (size_t j = 0; j < a_cols; ++j) {
            const T* const p = a + (i * a_stride) + j;
            for (size_t u = 0; u < b_rows; ++u) {
                const T* const row = b + (u * b_stride);
                for (size_t v = 0; v < b_cols; ++v) {
                    if (p == (row + v)) {
                        return true;
                    }
                }
            }
        }
    }
    return false;
}

/**
 * @brief True when @p src's backing elements intersect [dest_first, dest_last].
 * Types without storage_first/storage_last are treated as aliasing so the
 * caller snapshots. A strided view's span includes the gaps between its rows,
 * so a non-overlapping column of the same parent can still look like an alias.
 */
template<typename T, typename Src>
[[nodiscard]] constexpr bool storage_overlaps(const T* dest_first, const T* dest_last, const Src& src) {
    if constexpr (requires { src.storage_first(); src.storage_last(); }) {
        using SrcElem = damp::remove_cv_t<damp::remove_pointer_t<decltype(src.storage_first())>>;
        if constexpr (!damp::is_same_v<damp::remove_cv_t<T>, SrcElem>) {
            return false;
        } else if (damp::is_constant_evaluated()) {
            return true; // `<` across objects is not a constant expression; snapshot instead
        } else {
            const T* const src_first = static_cast<const T*>(src.storage_first());
            const T* const src_last = static_cast<const T*>(src.storage_last());
            return address_ranges_overlap(dest_first, dest_last, src_first, src_last);
        }
    } else {
        return true;
    }
}

/**
 * @brief Whether @p M owns its entries, row-major, as a Matrix of scalar @p T or a type built on one
 *        (ColVec, RowVec, Quaternion), rather than viewing another's.
 */
template<typename M, typename T = typename M::value_type>
inline constexpr bool owning_matrix = damp::is_base_of_v<Matrix<M::rows(), M::cols(), T>, M>;

/**
 * @brief True when writing [dest_first, dest_last] element-wise from @p src may read
 * an element already overwritten. An owning (Matrix-derived) source can only
 * share storage by being the destination itself, element (r,c) onto (r,c), so
 * it never needs a snapshot.
 */
template<typename T, typename Src>
[[nodiscard]] constexpr bool may_alias(const T* dest_first, const T* dest_last, const Src& src) {
    if constexpr (owning_matrix<Src>) {
        return false;
    } else {
        return storage_overlaps(dest_first, dest_last, src);
    }
}

/**
 * @brief Euclidean norm of n magnitudes mag(0) … mag(n−1), none of whose squares can overflow or underflow.
 *
 * A plain sum of squares overflows past √max (1.8e19 in float) and flushes below √min
 * (1.1e-19 in float, under flush-to-zero). Each magnitude is divided by d, the largest
 * magnitude clamped to [min, 1/min], so the scaled squares sum to less than 16·n and the
 * largest of them is not negligible. Two passes: the largest magnitude, then the scaled sum.
 *
 * The clamp keeps 1/d normal: under -freciprocal-math x/d becomes x·(1/d), and 1/amax is
 * subnormal past 1/min (flushed to zero under flush-to-zero) and overflows for subnormal
 * amax. The divisor is a run-time value because a constant scale s lets -fassociative-math
 * rewrite (x·s)² as x²·s², and g++ folds an s² below the subnormal range to 0. The result
 * is accurate to rounding for normal input; subnormal input keeps the precision it carries.
 *
 * A magnitude that is not finite (damp::isfinite, on its bits) is returned as the norm, so a
 * NaN or ±Inf entry gives a NaN or +Inf norm, as a plain sum of squares would and as LAPACK's
 * xNRM2 has since 3.10. damp::max drops a NaN against the running maximum, so without the
 * test an all-NaN vector, or a NaN among zeros, read as norm 0 and passed every ‖r‖ ≤ tol
 * certificate. The first pass gathers the test over every magnitude and branches once after it;
 * only a vector that fails it is walked again, for its first magnitude that is not finite.
 *
 * @see "A portable Fortran program to find the Euclidean norm of a vector" (Blue, 1978), ACM TOMS 4(1)
 * @see "Algorithm 978: Safe Scaling in the Level 1 BLAS" (Anderson, 2017), ACM TOMS 44(1)
 *
 * @param n    Number of magnitudes
 * @param mag  Callable size_t → R returning |x_k| (≥ 0, or NaN / +Inf for a non-finite x_k)
 * @return √(Σ mag(k)²), or the first magnitude that is not finite
 */
template<typename R, typename Mag>
[[nodiscard]] constexpr R scaled_norm2(size_t n, Mag mag) {
    R    amax = R{0};
    bool finite = true;
    for (size_t k = 0; k < n; ++k) {
        const R a = mag(k);
        finite = damp::isfinite(a) && finite; // the test on every entry, and no branch on it
        amax = damp::max(amax, a);
    }
    if (!finite) {
        for (size_t k = 0; k < n; ++k) {
            const R a = mag(k);
            if (!damp::isfinite(a)) {
                return a;
            }
        }
    }
    if (!(amax > R{0})) {
        return R{0};
    }
    constexpr R lo = damp::numeric_limits<R>::min();
    const R     d = damp::clamp(amax, lo, R{1} / lo);
    R           ssq = R{0};
    for (size_t k = 0; k < n; ++k) {
        const R a = mag(k) / d;
        ssq += a * a;
    }
    return d * damp::sqrt(ssq);
}

/**
 * @brief Whether √@p ssq of a plain sum of squares is the norm to rounding: @p ssq finite and at
 *        least min/ε, by one test on its bits
 *
 * A square that overflowed makes the sum infinite, and a NaN entry makes it NaN; the sum of
 * non-negative terms never passes the largest of them on the way, so a finite sum had no square
 * overflow. Below min/ε (9.9e-32 in float) a square that flushed to zero or went subnormal could
 * be a part of the sum larger than its rounding. Inside the range, each square below min is less
 * than ε of the sum, so the squares that lost precision change it by no more than the n·ε its
 * additions round to. The test is an unsigned range check on the bit pattern: non-negative floats
 * order as their bits do, and NaN's bits lie past +Inf's. The bits pass through opaque_bits, so
 * -ffinite-math-only cannot fold the test to "in range".
 */
template<typename R>
[[nodiscard]] constexpr bool plain_sum_of_squares(R ssq) {
    constexpr R least = damp::numeric_limits<R>::min() / damp::numeric_limits<R>::epsilon();
    if constexpr (damp::is_same_v<R, float>) {
        constexpr uint32_t lo = damp::bit_cast<uint32_t>(least);
        constexpr uint32_t inf = 0x7f800000u;
        return (opaque_bits(damp::bit_cast<uint32_t>(ssq) & 0x7fffffffu) - lo) < (inf - lo);
    } else if constexpr (damp::is_same_v<R, double>) {
        constexpr uint64_t lo = damp::bit_cast<uint64_t>(least);
        constexpr uint64_t inf = 0x7ff0000000000000ull;
        return (opaque_bits(damp::bit_cast<uint64_t>(ssq) & 0x7fffffffffffffffull) - lo) < (inf - lo);
    } else {
        return damp::isfinite(ssq) && (ssq >= least);
    }
}

/**
 * @brief Euclidean norm of n magnitudes mag(0) … mag(n−1): √(Σ mag(k)²) in one pass when that sum
 *        is in range (plain_sum_of_squares), scaled_norm2 otherwise
 *
 * The sum is one chain of multiply-adds and one test on its bits, then a square root: no branch per
 * entry and no division. Anything else, an entry that is NaN or ±Inf, a square that overflows, or a
 * sum so small that its squares lost precision, takes scaled_norm2's two passes, so a NaN or ±Inf
 * entry gives the norm it always did and normal input differs from scaled_norm2 by rounding only.
 *
 * @param n    Number of magnitudes
 * @param mag  Callable size_t → R returning |x_k| (≥ 0, or NaN / +Inf for a non-finite x_k)
 * @return √(Σ mag(k)²), or the first magnitude that is not finite
 */
template<typename R, typename Mag>
[[nodiscard]] constexpr R norm2(size_t n, Mag mag) {
    // Without -ffast-math g++ refuses a constant expression that overflows: there an entry whose
    // square could take the sum past the largest value goes to scaled_norm2 before it is squared.
    constexpr R large = damp::sqrt(damp::numeric_limits<R>::max()) * damp::numeric_limits<R>::epsilon();
    R           ssq{0};
    for (size_t k = 0; k < n; ++k) {
        const R a = mag(k);
        if (damp::is_constant_evaluated() && !(a < large)) {
            return scaled_norm2<R>(n, mag);
        }
        ssq += a * a;
    }
    if (plain_sum_of_squares(ssq)) {
        return damp::sqrt(ssq);
    }
    return scaled_norm2<R>(n, mag);
}

/** @brief |x[k]|, the magnitudes of a real array, for norm2 and scaled_norm2. */
template<typename R>
struct EntryMagnitudes {
    const R* x{}; ///< The first entry

    [[nodiscard]] constexpr R operator()(size_t k) const { return damp::abs(x[k]); }
};

/** @brief |re z₀|, |im z₀|, |re z₁|, …: the magnitudes of a complex array's parts, for norm2 and scaled_norm2. */
template<typename C>
struct PartMagnitudes {
    const C* z{}; ///< The first entry

    /** @brief Over the parts: |z| = hypot(re, im) reads (NaN, 0) as 0. */
    [[nodiscard]] constexpr auto operator()(size_t k) const {
        const C& v = z[k / 2];
        return damp::abs((k % 2 == 0) ? v.real() : v.imag());
    }
};

/** @brief e with |x| = 2^e·f, f ∈ [1, 2); 0 for x = 0 or non-finite x. */
template<typename T>
[[nodiscard]] constexpr int binary_exponent(T x) {
    T v = damp::abs(x);
    if (!(v > T{0}) || !damp::isfinite(v)) {
        return 0;
    }
    constexpr int cap = damp::numeric_limits<T>::max_exponent - damp::numeric_limits<T>::min_exponent + damp::numeric_limits<T>::digits;
    int           e = 0;
    while (v >= T{2} && e < cap) {
        v *= static_cast<T>(0.5);
        ++e;
    }
    while (v < T{1} && e > -cap) {
        v *= T{2};
        --e;
    }
    return e;
}

/**
 * @brief Tag for a Matrix whose every entry is written before it is read: no zero-fill at run time
 *
 * Not API. The fill of a large matrix is a memset call the compiler cannot remove when a loop with
 * run-time indices does the writing, since it cannot prove the loop covers every entry. Constant
 * evaluation still starts from zeros, so nothing there reads an indeterminate value.
 */
struct Unfilled {
    explicit constexpr Unfilled() = default;
};

/** @brief The Unfilled tag. */
inline constexpr Unfilled unfilled{};

/**
 * @brief Whether a supported ABI may return @p N entries of @p T in registers: up to four
 *        floating-point members (the ARM ABIs' homogeneous aggregates, four doubles included), or 16
 *        bytes of any kind (x86-64, AArch64)
 */
template<typename T, size_t N>
inline constexpr bool returned_in_registers = (N <= 4) || (sizeof(damp::array<T, N>) <= 16);

/**
 * @brief Largest shape an entry-wise operation writes at constant indices: the trip count GCC
 *        unrolls completely on its own (its max-completely-peel-times, 16)
 *
 * GCC keeps a local matrix in registers (scalar replacement) only when every access has a constant
 * index, and that pass runs before its loop unroller, which at -O2 and -Os then leaves a loop that
 * would grow the code rolled: a ColVec<9> summed in a loop stays on the stack, every value stored
 * and reloaded. Written at constant indices, a shape this small gives the code GCC -O3 and clang
 * make of the loop anyway, at every level, and less code at -Os than the loop. Past it the
 * operations are plain loops, which each compiler unrolls or not as its options say (#306).
 */
inline constexpr size_t kConstantIndexEntries = 16;

/** @brief out(r, c) = op(a(r, c), b(r, c)) for the entries @p K of a Cols-wide shape, at constant indices. @p op captures nothing. */
template<size_t Cols, typename Out, typename A, typename B, typename Op, size_t... K>
constexpr void zip_entries_at(Out& out, const A& a, const B& b, Op op, damp::index_sequence<K...> /*entries*/) {
    if constexpr (sizeof...(K) == 0) {
        static_cast<void>(op); // an empty shape
    }
    ((out(K / Cols, K % Cols) = op(a(K / Cols, K % Cols), b(K / Cols, K % Cols))), ...);
}

template<typename T>
struct Broadcast;

/** @brief Whether @p B is a Broadcast: one scalar on every entry. */
template<typename B>
inline constexpr bool is_broadcast = false;

/** @brief Broadcast: it is. */
template<typename T>
inline constexpr bool is_broadcast<Broadcast<T>> = true;

/** @brief Whether an entry-wise operation reads @p M through its storage: a Broadcast's scalar, or an owning matrix (Matrix and the types built on it), its entries row-major. */
template<typename M>
[[nodiscard]] consteval bool zips_storage() {
    if constexpr (is_broadcast<M>) {
        return true;
    } else {
        return owning_matrix<M>;
    }
}

/**
 * @brief out(r, c) = op(a(r, c), b(r, c)) through storage, entry k of each: an owning @p out and
 *        @p a, and an owning @p b or a Broadcast's scalar. @p op captures nothing.
 *
 * g++'s constant evaluator inlines nothing and counts every call: the three operator() calls an
 * entry costs through the matrices' interface cost more than the operation. At run time both are
 * the same loads.
 */
template<size_t Entries, typename Out, typename A, typename B, typename Op>
constexpr void zip_storage(Out& out, const A& a, const B& b, Op op) {
    auto* const       o = out.data();
    const auto* const ap = a.data();
    if constexpr (is_broadcast<B>) {
        for (size_t k = 0; k < Entries; ++k) {
            o[k] = op(ap[k], b.value);
        }
    } else {
        const auto* const bp = b.data();
        for (size_t k = 0; k < Entries; ++k) {
            o[k] = op(ap[k], bp[k]);
        }
    }
}

/**
 * @brief out(r, c) = op(a(r, c), b(r, c)) for every entry of a Rows × Cols shape: at constant
 *        indices up to kConstantIndexEntries, in a plain loop past it
 *
 * A function whose parameters are the data, and an @p op that captures nothing: out of line, it
 * reads its operands as arguments, never a closure's captures through a pointer. Owning operands
 * are read through their storage (zip_storage): past kConstantIndexEntries always, and under
 * constant evaluation at any size, where the constant indices are the run time's alone.
 */
template<size_t Rows, size_t Cols, typename Out, typename A, typename B, typename Op>
constexpr void zip_entries(Out& out, const A& a, const B& b, Op op) {
    constexpr bool kStorage = zips_storage<Out>() && zips_storage<A>() && zips_storage<B>();
    if constexpr (Rows * Cols <= kConstantIndexEntries) {
        if constexpr (kStorage) {
            if (damp::is_constant_evaluated()) {
                zip_storage<Rows * Cols>(out, a, b, op);
                return;
            }
        }
        zip_entries_at<Cols>(out, a, b, op, damp::make_index_sequence<Rows * Cols>{});
    } else if constexpr (kStorage) {
        zip_storage<Rows * Cols>(out, a, b, op);
    } else {
        for (size_t r = 0; r < Rows; ++r) {
            for (size_t c = 0; c < Cols; ++c) {
                out(r, c) = op(a(r, c), b(r, c));
            }
        }
    }
}

} // namespace detail

/**
 * @brief The scaled norms, the binary exponent, and the Unfilled tag under the matrix functions' own
 *        detail: mat's decompositions scale by them, and build their results, as Matrix does.
 */
namespace mat::detail {

using ::damp::detail::binary_exponent;
using ::damp::detail::norm2;
using ::damp::detail::scaled_norm2;
using ::damp::detail::unfilled;

/**
 * @brief Multiply @p x by 2^@p exp.
 *
 * Balancing and scaling factors are exact powers of two (LAPACK xGEBAL). Repeated
 * doubling keeps the factor exact inside the exponent range of @c T.
 */
template<typename T>
[[nodiscard]] constexpr T scale_by_pow2(T x, int exp) {
    if (exp > 0) {
        for (int k = 0; k < exp; ++k) {
            x *= T{2};
        }
    } else if (exp < 0) {
        for (int k = 0; k < -exp; ++k) {
            x *= static_cast<T>(0.5);
        }
    }
    return x;
}

/** @brief @copybrief scale_by_pow2 */
template<typename T>
[[nodiscard]] constexpr damp::complex<T> scale_by_pow2(const damp::complex<T>& x, int exp) {
    return {scale_by_pow2(x.real(), exp), scale_by_pow2(x.imag(), exp)};
}

} // namespace mat::detail

/**
 * @ingroup linear_algebra
 * @brief Fixed-size, stack-allocated matrix for linear algebra operations
 *
 * Provides efficient matrix arithmetic, multiplication, transposition, trace, and inversion.
 * Supports constexpr evaluation for compile-time matrix computations.
 *
 * @tparam Rows Number of rows
 * @tparam Cols Number of columns
 * @tparam T Element type — only @c float, @c double, or @c damp::complex of those
 *         (see @ref is_matrix_element_v). Nested @c Matrix / block types are
 *         not elements: use a flat matrix + @c .block<>() or multi-axis
 *         @c Lut1D/@c Lut2D/@c Lut3D for multi-parameter tables.
 */
template<size_t Rows, size_t Cols, typename T = double>
struct Matrix {
protected:
    damp::array<T, Rows * Cols> data_{};

    template<size_t, size_t, typename>
    friend struct Matrix;

    /*
     * Constructors build the elements in a local and hand it to the data_
     * mem-initializer. GCC rejects a constructor body that stores into data_
     * when the Matrix is a member of a const aggregate under constant
     * evaluation ("modifying a const object").
     */

    /** @brief Elements of any (r, c)-indexable source, cast to T. */
    template<typename Src>
    [[nodiscard]] static constexpr damp::array<T, Rows * Cols> elements_of(const Src& src) {
        damp::array<T, Rows * Cols> out = seed_elements();
        for (size_t r = 0; r < Rows; ++r) {
            for (size_t c = 0; c < Cols; ++c) {
                out[(r * Cols) + c] = static_cast<T>(src(r, c));
            }
        }
        return out;
    }

    /** @brief A value as an element: the implicit conversion, so -Wconversion still sees a lossy one. */
    [[nodiscard]] static constexpr T element(T value) { return value; }

    /** @brief Elements of a literal's rows: Rows rows of Cols entries each, the shape in their types. */
    template<size_t... Ns>
    [[nodiscard]] static constexpr damp::array<T, Rows * Cols> rows_elements(const T (&... rows)[Ns]) {
        damp::array<T, Rows * Cols> out{};
        size_t                      r = 0;
        const auto                  put = [&](const T(&row)[Cols]) {
            for (size_t c = 0; c < Cols; ++c) {
                out[(r * Cols) + c] = row[c];
            }
            ++r;
        };
        (put(rows), ...);
        return out;
    }

    /** @brief Elements of a sized C array (vectors). */
    template<size_t M>
        requires(M == Rows * Cols)
    [[nodiscard]] static constexpr damp::array<T, Rows * Cols> flat_elements_of(const T (&arr)[M]) {
        damp::array<T, Rows * Cols> out{};
        for (size_t i = 0; i < M; ++i) {
            out[i] = arr[i];
        }
        return out;
    }

    /**
     * @brief Elements with no values yet: every entry must be written before it is read. Not constexpr,
     * so constant evaluation cannot reach it and GCC does not fold away the constructor that calls it
     * (on ARM a constructor returns `this`, and an empty one warns "value computed is not used").
     * Built in the caller's storage.
     */
    [[nodiscard]] static damp::array<T, Rows * Cols> unset_elements() {
        damp::array<T, Rows * Cols> out; // NOLINT(cppcoreguidelines-pro-type-member-init): see detail::Unfilled
        return out;                      // one variable at function scope: GCC before 14 elides no other
    }

    /**
     * @brief What a matrix about to be overwritten starts from: zeros under constant evaluation, else nothing
     *
     * An array small enough to come back in registers would be read by the return itself, so it gets
     * zeros, here and not in unset_elements(): a constant fill every compiler removes once the entries
     * are written, with no call to a constructor it may leave out of line (GCC -Os did, with a memset
     * of 16 bytes in it).
     */
    [[nodiscard]] static constexpr damp::array<T, Rows * Cols> seed_elements() {
        if constexpr (detail::returned_in_registers<T, Rows * Cols>) {
            return {};
        } else {
            if (damp::is_constant_evaluated()) {
                return {};
            }
            return unset_elements();
        }
    }

public:
    using value_type = T;

    static_assert(
        is_matrix_element_v<T>,
        "Matrix element type must be float, double, or damp::complex<float|double> "
        "(not nested Matrix or other types — use flat Matrix + block views, "
        "or Lut1D/Lut2D/Lut3D for multi-parameter lookup tables)"
    );

protected:
    // ---- members ------------------------------------------------------------------------

    damp::array<T, Rows * Cols> data_{};

    template<size_t, size_t, typename>
    friend struct Matrix;

public:
    // ---- construction -------------------------------------------------------------------

    /** @brief Makes a matrix of zeros. */
    constexpr Matrix() = default;

    /** @brief No zero-fill at run time. Not API: see detail::Unfilled. */
    constexpr explicit Matrix(const detail::Unfilled& /*tag*/) : data_(seed_elements()) {}

    // Defaulted, so a Matrix is trivially copyable: a small one (a Vec3, a quaternion's parts)
    // returned from a function the compiler leaves out of line comes back in registers, and the
    // compiler copies as the user's settings say, with no unrolling forced on it.
    /** @brief Copies every entry. */
    constexpr Matrix(const Matrix&) = default;
    constexpr Matrix& operator=(const Matrix&) = default;

    /** @brief Copies every entry, as the copy does. */
    constexpr Matrix(Matrix&&) = default;
    constexpr Matrix& operator=(Matrix&&) = default;

    /** @brief Ends the matrix, which owns nothing but its entries. */
    constexpr ~Matrix() = default;

    /**
     * @brief Assigns a matrix whose scalar converts exactly, such as a real one into a complex one.
     *
     * A change of precision is written `.as<U>()`.
     */
    template<typename U>
        requires ConvertsExactly<U, T>
    constexpr Matrix& operator=(const Matrix<Rows, Cols, U>& other) {
        for (size_t r = 0; r < Rows; ++r) {
            for (size_t c = 0; c < Cols; ++c) {
                data_[(r * Cols) + c] = static_cast<T>(other.data_[(r * Cols) + c]);
            }
        }
        return *this;
    }

    /**
     * @brief Explicit conversion from another element type; with `.as<U>()`, the only spelling of a
     * change in precision
     */
    template<typename U>
    explicit constexpr Matrix(const Matrix<Rows, Cols, U>& other) : data_(elements_of(other)) {}

    /**
     * @brief A matrix from its rows, `Matrix<2, 2>{{a, b}, {c, d}}`: Rows rows of Cols entries each,
     * the shape checked at compile time, so a short or a long literal does not compile (nothing is
     * filled in; to set a few entries, start from Matrix<R, C>{}, zeros). `A = {{…}}` assigns
     * through it.
     */
    template<size_t... Ns>
        requires(sizeof...(Ns) == Rows && ((Ns == Cols) && ...))
    constexpr Matrix(const T (&... rows)[Ns]) : data_(rows_elements(rows...)) {}

    /**
     * @brief Constructor from damp::array, filled in row-major order
     */
    constexpr explicit Matrix(const damp::array<T, Rows * Cols>& arr) : data_(arr) {}

    /**
     * @brief A 1×1 matrix from its one element. Implicit, since a 1×1 matrix is its scalar: a SISO
     * weight or noise reads `.R = 1.0`. A template, so braces never reach it: `Matrix<1, 1>{{x}}`
     * is the literal of its one row, as any matrix's.
     */
    template<typename U>
        requires(Rows == 1 && Cols == 1 && damp::convertible_to<const U&, T>)
    constexpr Matrix(const U& value) // NOLINT(google-explicit-constructor): a 1×1 matrix is its scalar
        : data_{element(value)} {}

    /**
     * @brief Returns a view over a sub-block of the matrix
     *
     * @param start_row Starting row index of the block
     * @param start_col Starting column index of the block
     * @tparam Brows Number of rows in the block
     * @tparam Bcols Number of columns in the block
     *
     * @return a Block view of the specified submatrix
     */
    template<size_t Brows, size_t Bcols>
    [[nodiscard]] constexpr Block<Brows, Bcols, Cols, T> block(size_t start_row, size_t start_col) & {
        static_assert(Brows <= Rows && Bcols <= Cols, "block larger than its parent");
        if constexpr (Brows == 0 || Bcols == 0) {
            return Block<Brows, Bcols, Cols, T>{nullptr, 0};
        } else {
            return Block<Brows, Bcols, Cols, T>{data_.data(), (start_row * Cols) + start_col};
        }
    }

    template<size_t Brows, size_t Bcols>
    [[nodiscard]] constexpr Block<Brows, Bcols, Cols, const T> block(size_t start_row, size_t start_col) const& {
        static_assert(Brows <= Rows && Bcols <= Cols, "block larger than its parent");
        if constexpr (Brows == 0 || Bcols == 0) {
            return Block<Brows, Bcols, Cols, const T>{nullptr, 0};
        } else {
            return Block<Brows, Bcols, Cols, const T>{data_.data(), (start_row * Cols) + start_col};
        }
    }

    /** @brief Owning copy. An rvalue's view would dangle at the end of the full expression. */
    template<size_t Brows, size_t Bcols>
    [[nodiscard]] constexpr Matrix<Brows, Bcols, T> block(size_t start_row, size_t start_col) && {
        return static_cast<const Matrix&>(*this).template block<Brows, Bcols>(start_row, start_col);
    }

    template<size_t Brows, size_t Bcols>
    [[nodiscard]] constexpr Matrix<Brows, Bcols, T> block(size_t start_row, size_t start_col) const&& {
        const auto view = static_cast<const Matrix&>(*this).template block<Brows, Bcols>(start_row, start_col);
        return Matrix<Brows, Bcols, T>{view};
    }

    /**
     * @brief Returns a view of the diagonal elements
     *
     * @return Diagonal view of the matrix
     */
    [[nodiscard]] constexpr Diagonal<Rows, T> diagonal() &
        requires(Rows == Cols)
    {
        return Diagonal<Rows, T>{*this};
    }

    [[nodiscard]] constexpr Diagonal<Rows, const T> diagonal() const&
        requires(Rows == Cols)
    {
        return Diagonal<Rows, const T>{*this};
    }

    /** @brief Owning diagonal matrix (off-diagonal zero). An rvalue's view would dangle at the end of the full expression. */
    [[nodiscard]] constexpr Matrix diagonal() const&&
        requires(Rows == Cols)
    {
        return Matrix{Diagonal<Rows, const T>{*this}};
    }

    /**
     * @brief Returns a view of the upper triangular elements
     *
     * @return UpperTriangle view of the matrix
     */
    [[nodiscard]] constexpr UpperTriangle<Rows, T> upper_triangle() const&
        requires(Rows == Cols)
    {
        return UpperTriangle<Rows, T>{*this};
    }

    /**
     * @brief Owning copy with the strict lower triangle zeroed. An rvalue's view would dangle at the
     * end of the full expression; mat::solve treats the copy as a general matrix.
     */
    [[nodiscard]] constexpr Matrix upper_triangle() const&&
        requires(Rows == Cols)
    {
        return Matrix{UpperTriangle<Rows, T>{*this}};
    }

    /**
     * @brief Returns a view of the lower triangular elements
     *
     * @return LowerTriangle view of the matrix
     */
    [[nodiscard]] constexpr LowerTriangle<Rows, T> lower_triangle() const&
        requires(Rows == Cols)
    {
        return LowerTriangle<Rows, T>{*this};
    }

    /**
     * @brief Owning copy with the strict upper triangle zeroed. An rvalue's view would dangle at the
     * end of the full expression; mat::solve treats the copy as a general matrix.
     */
    [[nodiscard]] constexpr Matrix lower_triangle() const&&
        requires(Rows == Cols)
    {
        return Matrix{LowerTriangle<Rows, T>{*this}};
    }

    /**
     * @brief Returns a view of the specified row
     *
     * @param row_index The index of the row to view
     * @return RowView of the specified row
     */
    [[nodiscard]] constexpr RowView<Rows, Cols, T> row(size_t row_index) & {
        return RowView<Rows, Cols, T>{*this, row_index};
    }

    [[nodiscard]] constexpr RowView<Rows, Cols, const T> row(size_t row_index) const& {
        return RowView<Rows, Cols, const T>{*this, row_index};
    }

    [[nodiscard]] constexpr Matrix<1, Cols, T> row(size_t row_index) && {
        return row_vector(row_index);
    }

    [[nodiscard]] constexpr Matrix<1, Cols, T> row(size_t row_index) const&& {
        return row_vector(row_index);
    }

    /**
     * @brief Returns a view of the specified column
     *
     * @param col_index The index of the column to view
     * @return ColView of the specified column
     */
    [[nodiscard]] constexpr ColView<Rows, Cols, T> col(size_t col_index) & {
        return ColView<Rows, Cols, T>{*this, col_index};
    }

    [[nodiscard]] constexpr ColView<Rows, Cols, const T> col(size_t col_index) const& {
        return ColView<Rows, Cols, const T>{*this, col_index};
    }

    [[nodiscard]] constexpr Matrix<Rows, 1, T> col(size_t col_index) && {
        return col_vector(col_index);
    }

    [[nodiscard]] constexpr Matrix<Rows, 1, T> col(size_t col_index) const&& {
        return col_vector(col_index);
    }

    /**
     * @brief Constructor from a compatible Block (copies data); explicit when the elements change
     * precision
     */
    template<size_t ParentCols, typename U>
    explicit(!ConvertsExactly<U, T>) constexpr Matrix(const Block<Rows, Cols, ParentCols, U>& block) : data_(elements_of(block)) {}

    /**
     * @brief Constructor from any MatrixLike type with matching dimensions (copies data); explicit
     * when the elements change precision
     */
    template<MatrixLike M>
        requires(M::rows() == Rows && M::cols() == Cols && !damp::is_same_v<damp::remove_cvref_t<M>, Matrix<Rows, Cols, T>>)
    explicit(!ConvertsExactly<typename M::value_type, T>) constexpr Matrix(const M& other) : data_(elements_of(other)) {}

    /**
     * @brief Assignment from any MatrixLike type with matching dimensions whose elements convert exactly
     */
    template<MatrixLike M>
        requires(M::rows() == Rows && M::cols() == Cols && ConvertsExactly<typename M::value_type, T>)
    constexpr Matrix& operator=(const M& other) {
        if constexpr (Rows == 0 || Cols == 0) {
            return *this;
        }
        // Owning the elements is one copy. A second copy is only for A = A.t()
        // and any other source that reads this storage while we write it.
        if (aliases(other)) {
            Matrix tmp{};
            for (size_t r = 0; r < Rows; ++r) {
                for (size_t c = 0; c < Cols; ++c) {
                    tmp.data_[(r * Cols) + c] = static_cast<T>(other(r, c));
                }
            }
            data_ = tmp.data_;
        } else {
            for (size_t r = 0; r < Rows; ++r) {
                for (size_t c = 0; c < Cols; ++c) {
                    data_[(r * Cols) + c] = static_cast<T>(other(r, c));
                }
            }
        }
        return *this;
    }

    /** @brief Converts to the scalar U: the one way to change precision. */
    template<typename U>
    constexpr Matrix<Rows, Cols, U> as() const {
        return Matrix<Rows, Cols, U>(*this);
    }

    // ---- named matrices -----------------------------------------------------------------

    /** @brief Returns a matrix of zeros, as `Matrix<R, C>{}` is. */
    static constexpr Matrix zeros() { return Matrix{}; }

    /** @brief Returns a matrix with every entry `value`. */
    static constexpr Matrix constant(const T& value) {
        Matrix result;
        result.data_.fill(value);
        return result;
    }

    /** @brief Returns the identity matrix: ones on the diagonal, zeros elsewhere. */
    static constexpr Matrix identity()
        requires(Rows == Cols)
    {
        Matrix result{};
        for (size_t r = 0; r < Rows; ++r) {
            result.data_[(r * Cols) + r] = T{1};
        }
        return result;
    }

    /**
     * @brief Returns a diagonal matrix with the entries of `diag` on its diagonal; the free `diag(a, b, …)` is the usual spelling.
     *
     * The free `diag` deduces the size from its arguments: `diag(1.0, 10.0)` is 2×2.
     *
     * @param diag The diagonal entries, from the top left
     * @return The square matrix with `diag` on its diagonal and zeros elsewhere
     */
    static constexpr Matrix diagonal(const damp::array<T, Rows>& diag)
        requires(Rows == Cols)
    {
        Matrix result{};
        for (size_t r = 0; r < Rows; ++r) {
            result.data_[(r * Cols) + r] = diag[r];
        }
        return result;
    }

    // ---- entries ------------------------------------------------------------------------

    /** @brief Returns the number of rows. */
    [[nodiscard]] static constexpr size_t rows() { return Rows; }

    /** @brief Returns the number of columns. */
    [[nodiscard]] static constexpr size_t cols() { return Cols; }

    /**
     * @brief Returns entry (row, col).
     * @param row Row, from 0
     * @param col Column, from 0
     * @return The entry's value
     */
    constexpr T operator()(size_t row, size_t col) const { return data_[(row * Cols) + col]; }

    /**
     * @brief Returns entry (row, col), to read or write: `A(0, 1) = 2.0;`.
     * @param row Row, from 0
     * @param col Column, from 0
     * @return A reference to the entry
     */
    constexpr T& operator()(size_t row, size_t col) { return data_[(row * Cols) + col]; }

    /** @brief Returns a pointer to the entries, row by row. */
    [[nodiscard]] constexpr const T* data() const { return data_.data(); }

    /** @brief Returns a pointer to the entries, row by row, to write. */
    [[nodiscard]] constexpr T* data() { return data_.data(); }

    /** @brief Returns a pointer to the first entry, so a range-for visits every entry, row by row. */
    [[nodiscard]] constexpr const T* begin() const { return data(); }

    /** @brief Returns a pointer past the last entry. */
    [[nodiscard]] constexpr const T* end() const { return data() + (Rows * Cols); }

    /** @brief Returns a pointer to the first entry, so a range-for visits every entry, row by row. */
    [[nodiscard]] constexpr T* begin() { return data(); }

    /** @brief Returns a pointer past the last entry. */
    [[nodiscard]] constexpr T* end() { return data() + (Rows * Cols); }

    /** @brief Sets every entry to `value`. */
    constexpr void fill(const T& value) {
        data_.fill(value);
    }

    /** @brief Returns a pointer to the first entry of the storage, where the span an alias check reads starts. */
    [[nodiscard]] constexpr const T* storage_first() const { return data_.data(); }

    /** @brief Returns a pointer to the last entry of the storage (inclusive), or the first for an empty matrix. */
    [[nodiscard]] constexpr const T* storage_last() const {
        if constexpr (Rows == 0 || Cols == 0) {
            return data_.data();
        }
        return data_.data() + ((Rows * Cols) - 1);
    }

    /** @brief Returns whether @p other is not this matrix but reads its storage, as a view of it does. */
    template<typename M>
    [[nodiscard]] constexpr bool aliases(const M& other) const {
        if constexpr (Rows == 0 || Cols == 0) {
            return false;
        } else {
            return detail::may_alias(storage_first(), storage_last(), other);
        }
    }

    /**
     * @brief Get pointer to data in row-major order
     */
    [[nodiscard]] constexpr T* data() { return data_.data(); }

    /**
     * @brief Iterator begin for range-based access
     */
    [[nodiscard]] constexpr const T* begin() const { return data(); }

    /**
     * @brief Iterator end for range-based access
     */
    [[nodiscard]] constexpr const T* end() const { return data() + (Rows * Cols); }

    /**
     * @brief Iterator begin for range-based access
     */
    [[nodiscard]] constexpr T* begin() { return data(); }

    /**
     * @brief Iterator end for range-based access
     */
    [[nodiscard]] constexpr T* end() { return data() + (Rows * Cols); }

    /**
     * @brief Element access operator
     * @param row Row index
     * @param col Column index
     * @return Value of element at (row, col)
     */
    constexpr T operator()(size_t row, size_t col) const { return data_[(row * Cols) + col]; }

    /**
     * @brief Element access operator
     * @param row Row index
     * @param col Column index
     * @return Reference to element at (row, col)
     */
    constexpr T& operator()(size_t row, size_t col) { return data_[(row * Cols) + col]; }

    /**
     * @brief Equality comparison operator
     */
    [[nodiscard]] constexpr bool operator==(const Matrix& other) const {
        for (size_t r = 0; r < Rows; ++r) {
            for (size_t c = 0; c < Cols; ++c) {
                if (data_[(r * Cols) + c] != other.data_[(r * Cols) + c]) {
                    return false;
                }
            }
        }
        return true;
    }

    /** @brief Returns whether some entry differs from the other matrix's. */
    [[nodiscard]] constexpr bool operator!=(const Matrix& other) const { return !(*this == other); }

    // ---- arithmetic in place ------------------------------------------------------------

    /** @brief Adds a matrix or a view of the same shape, in place. */
    template<MatrixLike M>
        requires(M::rows() == Rows && M::cols() == Cols && ConvertsExactly<typename M::value_type, T>)
    constexpr Matrix& operator+=(const M& other) {
        if (aliases(other)) {
            return *this += Matrix(other); // A += A.t(): read before writing
        }
        detail::zip_entries<Rows, Cols>(*this, *this, other, [](T x, auto y) { return x + static_cast<T>(y); });
        return *this;
    }

    /**
     * @brief In-place subtraction with any MatrixLike type whose elements convert exactly
     */
    template<MatrixLike M>
        requires(M::rows() == Rows && M::cols() == Cols && ConvertsExactly<typename M::value_type, T>)
    constexpr Matrix& operator-=(const M& other) {
        if (aliases(other)) {
            return *this -= Matrix(other);
        }
        detail::zip_entries<Rows, Cols>(*this, *this, other, [](T x, auto y) { return x - static_cast<T>(y); });
        return *this;
    }

    /**
     * @brief In-place addition with scalar
     */
    constexpr Matrix& operator+=(T scalar) {
        for (size_t i = 0; i < Rows * Cols; ++i) {
            data_[i] += scalar;
        }
        return *this;
    }

    /**
     * @brief In-place subtraction with scalar
     */
    constexpr Matrix& operator-=(T scalar) {
        for (size_t i = 0; i < Rows * Cols; ++i) {
            data_[i] -= scalar;
        }
        return *this;
    }

    /**
     * @brief In-place multiplication with scalar
     */
    constexpr Matrix& operator*=(T scalar) {
        for (size_t i = 0; i < Rows * Cols; ++i) {
            data_[i] *= scalar;
        }
        return *this;
    }

    /**
     * @brief In-place division with scalar
     */
    constexpr Matrix& operator/=(T scalar) {
        for (size_t i = 0; i < Rows * Cols; ++i) {
            data_[i] /= scalar;
        }
        return *this;
    }

    /**
     * @brief Matrix transpose (concrete copy)
     * @return Transposed matrix (Cols × Rows)
     * @see t() for a zero-copy TransposeView
     */
    [[nodiscard]] constexpr Matrix<Cols, Rows, T> transpose() const {
        Matrix<Cols, Rows, T> result{detail::unfilled};
        for (size_t r = 0; r < Rows; ++r) {
            for (size_t c = 0; c < Cols; ++c) {
                result.data_[(c * Rows) + r] = data_[(r * Cols) + c];
            }
        }
        return result;
    }

    /**
     * @brief Returns the transpose as a view, which reads and writes this matrix in place with no copy.
     *
     * `A.t() * B` multiplies by the transpose without forming it. On a temporary it returns a copy,
     * as `transpose()` does, since a view would dangle.
     *
     * @return A `TransposeView`: its entry (i, j) is this matrix's (j, i)
     */
    [[nodiscard]] constexpr TransposeView<Rows, Cols, T> t() & {
        return TransposeView<Rows, Cols, T>{*this};
    }

    [[nodiscard]] constexpr TransposeView<Rows, Cols, const T> t() const& {
        return TransposeView<Rows, Cols, const T>{*this};
    }

    constexpr Matrix<Cols, Rows, T> t() && { return transpose(); }

    constexpr Matrix<Cols, Rows, T> t() const&& { return transpose(); }

    /**
     * @brief Returns the conjugate transpose Aᴴ, a copy.
     *
     * Its entry (i, j) is @f$\overline{A_{ji}}@f$. For a real matrix it is the transpose.
     *
     * @return The Cols × Rows conjugate transpose
     */
    constexpr Matrix<Cols, Rows, T> conjugate_transpose() const {
        Matrix<Cols, Rows, T> result{detail::unfilled};
        for (size_t r = 0; r < Rows; ++r) {
            for (size_t c = 0; c < Cols; ++c) {
                result.data_[(c * Rows) + r] = damp::conj(data_[(r * Cols) + c]);
            }
        }
        return result;
    }

    /**
     * @brief Returns the same entries in a NewRows × NewCols matrix, read and written row by row, as NumPy's C order does.
     * @note Differs from MATLAB®'s reshape, which is column-major.
     * @tparam NewRows New number of rows
     * @tparam NewCols New number of columns, with NewRows · NewCols = Rows · Cols
     * @return The reshaped matrix
     */
    template<size_t NewRows, size_t NewCols>
    constexpr Matrix<NewRows, NewCols, T> reshape() const
        requires(NewRows * NewCols == Rows * Cols)
    {
        Matrix<NewRows, NewCols, T> result{detail::unfilled};
        for (size_t i = 0; i < Rows * Cols; ++i) {
            size_t r_new = i / NewCols;
            size_t c_new = i % NewCols;
            size_t r_old = i / Cols;
            size_t c_old = i % Cols;
            result(r_new, c_new) = (*this)(r_old, c_old);
        }
        return result;
    }

    // ---- reductions ---------------------------------------------------------------------

    /**
     * @brief Returns the trace of a square matrix, the sum of its diagonal entries.
     *
     * @return The trace
     */
    [[nodiscard]] constexpr T trace() const
        requires(Rows == Cols)
    {
        T accum = T{0};
        for (size_t i = 0; i < Rows; ++i) {
            accum += data_[(i * Cols) + i];
        }
        return accum;
    }

    /**
     * @brief Returns the Frobenius norm, the square root of the sum of every entry's squared magnitude.
     *
     * @f[ \|A\|_F = \sqrt{\textstyle\sum_{i,j} |a_{ij}|^2} @f]
     *
     * For a vector it is the Euclidean length. It is real for a complex matrix too. No square
     * overflows or underflows, under `-ffast-math` as well: the result overflows only when the norm
     * itself is past the largest finite value. An entry that is NaN or ±Inf, in either part of a
     * complex one, gives a norm that is not finite, so a check on a residual's norm cannot pass on a
     * NaN.
     *
     * @par Algorithm
     * The plain sum of squares, in one pass, when it is finite and neither overflows nor underflows;
     * otherwise each entry is divided by the largest magnitude before it is squared, and the root
     * multiplied back.
     *
     * @return The Frobenius norm, a real scalar
     * @see "A portable Fortran program to find the Euclidean norm of a vector" (Blue, 1978), ACM TOMS 4(1)
     * @see mat::two_norm(), mat::one_norm(), and mat::infinity_norm() for the induced norms of a square matrix
     */
    [[nodiscard]] constexpr scalar_type_t<T> norm() const {
        if constexpr (is_complex_v<T>) {
            return detail::norm2<scalar_type_t<T>>(2 * Rows * Cols, detail::PartMagnitudes<T>{data_.data()});
        } else {
            return detail::norm2<T>(Rows * Cols, detail::EntryMagnitudes<T>{data_.data()});
        }
    }

    /**
     * @brief Returns the Frobenius inner product with `other`, the sum of the products of their entries.
     *
     * @f[ \langle A, B\rangle = \textstyle\sum_{i,j} \overline{a_{ij}}\, b_{ij} = \operatorname{tr}(A^H B) @f]
     *
     * The conjugate is nothing on a real matrix, where it is the sum of @f$a_{ij} b_{ij}@f$.
     *
     * @param other The matrix of the same shape
     * @return The inner product
     */
    [[nodiscard]] constexpr T dot(const Matrix& other) const {
        T result = T{0};
        for (size_t r = 0; r < Rows; ++r) {
            for (size_t c = 0; c < Cols; ++c) {
                result += damp::conj(data_[(r * Cols) + c]) * other.data_[(r * Cols) + c];
            }
        }
        return result;
    }

    /**
     * @brief Returns the sum of every entry.
     * @return The sum
     */
    [[nodiscard]] constexpr T sum() const {
        T result = T{0};
        for (size_t r = 0; r < Rows; ++r) {
            for (size_t c = 0; c < Cols; ++c) {
                result += data_[(r * Cols) + c];
            }
        }
        return result;
    }

    /**
     * @brief Returns the mean of every entry.
     * @return The sum over Rows · Cols
     */
    [[nodiscard]] constexpr T mean() const {
        return sum() / static_cast<T>(Rows * Cols);
    }

    // ---- views --------------------------------------------------------------------------

    /**
     * @brief Returns a view of the Brows × Bcols block at (start_row, start_col), which reads and writes this matrix in place.
     *
     * On a temporary, such as `(A * B).block<2, 2>(0, 0)`, it returns a copy instead, since a view
     * of the temporary would dangle.
     *
     * @param start_row Row of the block's top-left entry, from 0
     * @param start_col Column of the block's top-left entry, from 0
     * @tparam Brows Number of rows in the block
     * @tparam Bcols Number of columns in the block
     *
     * @return A `Block` that reads and writes the entries in place
     */
    template<size_t Brows, size_t Bcols>
    [[nodiscard]] constexpr Block<Brows, Bcols, Cols, T> block(size_t start_row, size_t start_col) & {
        static_assert(Brows <= Rows && Bcols <= Cols, "block larger than its parent");
        if constexpr (Brows == 0 || Bcols == 0) {
            return Block<Brows, Bcols, Cols, T>{nullptr, 0};
        } else {
            return Block<Brows, Bcols, Cols, T>{data_.data(), (start_row * Cols) + start_col};
        }
    }

    template<size_t Brows, size_t Bcols>
    [[nodiscard]] constexpr Block<Brows, Bcols, Cols, const T> block(size_t start_row, size_t start_col) const& {
        static_assert(Brows <= Rows && Bcols <= Cols, "block larger than its parent");
        if constexpr (Brows == 0 || Bcols == 0) {
            return Block<Brows, Bcols, Cols, const T>{nullptr, 0};
        } else {
            return Block<Brows, Bcols, Cols, const T>{data_.data(), (start_row * Cols) + start_col};
        }
    }

    /** @brief Returns a copy of the block, since a view of a temporary would dangle at the end of the full expression. */
    template<size_t Brows, size_t Bcols>
    constexpr Matrix<Brows, Bcols, T> block(size_t start_row, size_t start_col) && {
        return static_cast<const Matrix&>(*this).template block<Brows, Bcols>(start_row, start_col);
    }

    template<size_t Brows, size_t Bcols>
    constexpr Matrix<Brows, Bcols, T> block(size_t start_row, size_t start_col) const&& {
        const auto view = static_cast<const Matrix&>(*this).template block<Brows, Bcols>(start_row, start_col);
        return Matrix<Brows, Bcols, T>{view};
    }

    /**
     * @brief Returns a view of the diagonal of a square matrix, which reads and writes it in place.
     *
     * @return A `Diagonal`: `d(i)` is entry (i, i)
     */
    [[nodiscard]] constexpr Diagonal<Rows, T> diagonal() &
        requires(Rows == Cols)
    {
        return Diagonal<Rows, T>{*this};
    }

    [[nodiscard]] constexpr Diagonal<Rows, const T> diagonal() const&
        requires(Rows == Cols)
    {
        return Diagonal<Rows, const T>{*this};
    }

    /** @brief Returns a copy with the entries off the diagonal zero, since a view of a temporary would dangle. */
    constexpr Matrix diagonal() const&&
        requires(Rows == Cols)
    {
        return Matrix{Diagonal<Rows, const T>{*this}};
    }

    /**
     * @brief Returns a read-only view of the upper triangle, the entries below the diagonal read as 0.
     *
     * `mat::solve(U, b)` on it solves the triangular system by back substitution.
     *
     * @return An `UpperTriangle`
     */
    [[nodiscard]] constexpr UpperTriangle<Rows, T> upper_triangle() const&
        requires(Rows == Cols)
    {
        return UpperTriangle<Rows, T>{*this};
    }

    /**
     * @brief Returns a copy with the entries below the diagonal zero, since a view of a temporary would dangle.
     *
     * `mat::solve` treats the copy as a general matrix.
     */
    constexpr Matrix upper_triangle() const&&
        requires(Rows == Cols)
    {
        return Matrix{UpperTriangle<Rows, T>{*this}};
    }

    /**
     * @brief Returns a read-only view of the lower triangle, the entries above the diagonal read as 0.
     *
     * `mat::solve(L, b)` on it solves the triangular system by forward substitution.
     *
     * @return A `LowerTriangle`
     */
    [[nodiscard]] constexpr LowerTriangle<Rows, T> lower_triangle() const&
        requires(Rows == Cols)
    {
        return LowerTriangle<Rows, T>{*this};
    }

    /**
     * @brief Returns a copy with the entries above the diagonal zero, since a view of a temporary would dangle.
     *
     * `mat::solve` treats the copy as a general matrix.
     */
    constexpr Matrix lower_triangle() const&&
        requires(Rows == Cols)
    {
        return Matrix{LowerTriangle<Rows, T>{*this}};
    }

    /**
     * @brief Returns a view of row `row_index`, which reads and writes it in place.
     *
     * On a temporary it returns a copy, a 1 × Cols matrix, since a view would dangle.
     *
     * @param row_index The row, from 0
     * @return A `RowView`: `r(j)` is entry (row_index, j)
     */
    [[nodiscard]] constexpr RowView<Rows, Cols, T> row(size_t row_index) & {
        return RowView<Rows, Cols, T>{*this, row_index};
    }

    [[nodiscard]] constexpr RowView<Rows, Cols, const T> row(size_t row_index) const& {
        return RowView<Rows, Cols, const T>{*this, row_index};
    }

    constexpr Matrix<1, Cols, T> row(size_t row_index) && {
        return row_vector(row_index);
    }

    constexpr Matrix<1, Cols, T> row(size_t row_index) const&& {
        return row_vector(row_index);
    }

    /**
     * @brief Returns a view of column `col_index`, which reads and writes it in place.
     *
     * On a temporary it returns a copy, a Rows × 1 matrix, since a view would dangle.
     *
     * @param col_index The column, from 0
     * @return A `ColView`: `c(i)` is entry (i, col_index)
     */
    [[nodiscard]] constexpr ColView<Rows, Cols, T> col(size_t col_index) & {
        return ColView<Rows, Cols, T>{*this, col_index};
    }

    [[nodiscard]] constexpr ColView<Rows, Cols, const T> col(size_t col_index) const& {
        return ColView<Rows, Cols, const T>{*this, col_index};
    }

    constexpr Matrix<Rows, 1, T> col(size_t col_index) && {
        return col_vector(col_index);
    }

    constexpr Matrix<Rows, 1, T> col(size_t col_index) const&& {
        return col_vector(col_index);
    }

    /**
     * @brief Returns a view of the first NewRows rows, which reads and writes them in place.
     *
     * On a column vector, the first NewRows entries: `x.head<2>()`; a `RowVec`'s `head` counts entries too. On a temporary it returns a copy.
     *
     * @tparam NewRows Number of rows, at most Rows
     * @return A `Block` of the first NewRows rows
     */
    template<size_t NewRows>
    [[nodiscard]] constexpr Block<NewRows, Cols, Cols, T> head() & {
        static_assert(NewRows <= Rows, "head<NewRows> called with NewRows > Rows");
        return Block<NewRows, Cols, Cols, T>(data_.data(), 0);
    }

    template<size_t NewRows>
    [[nodiscard]] constexpr Matrix<NewRows, Cols, T> head() && {
        return static_cast<const Matrix&&>(*this).template head<NewRows>();
    }

    /**
     * @brief Extract the first NewRows rows as a thin const view (Block)
     * @tparam NewRows Number of rows to extract (must be <= Rows)
     * @return Const Block view with the first NewRows rows
     */
    template<size_t NewRows>
    [[nodiscard]] constexpr Block<NewRows, Cols, Cols, const T> head() const& {
        static_assert(NewRows <= Rows, "head<NewRows> called with NewRows > Rows");
        return Block<NewRows, Cols, Cols, const T>(data_.data(), 0);
    }

    template<size_t NewRows>
    [[nodiscard]] constexpr Matrix<NewRows, Cols, T> head() const&& {
        static_assert(NewRows <= Rows, "head<NewRows> called with NewRows > Rows");
        return Matrix<NewRows, Cols, T>{Block<NewRows, Cols, Cols, const T>(data_.data(), 0)};
    }

    /**
     * @brief Extract the last NewRows rows as a thin view (Block)
     * @tparam NewRows Number of rows to extract (must be <= Rows)
     * @return Block view with the last NewRows rows
     */
    template<size_t NewRows>
    [[nodiscard]] constexpr Block<NewRows, Cols, Cols, T> tail() & {
        static_assert(NewRows <= Rows, "tail<NewRows> called with NewRows > Rows");
        return Block<NewRows, Cols, Cols, T>(data_.data() + ((Rows - NewRows) * Cols));
    }

    template<size_t NewRows>
    [[nodiscard]] constexpr Matrix<NewRows, Cols, T> tail() && {
        return static_cast<const Matrix&&>(*this).template tail<NewRows>();
    }

    /**
     * @brief Extract the last NewRows rows as a thin const view (Block)
     * @tparam NewRows Number of rows to extract (must be <= Rows)
     * @return Const Block view with the last NewRows rows
     */
    template<size_t NewRows>
    [[nodiscard]] constexpr Block<NewRows, Cols, Cols, const T> tail() const& {
        static_assert(NewRows <= Rows, "tail<NewRows> called with NewRows > Rows");
        return Block<NewRows, Cols, Cols, const T>(data_.data() + ((Rows - NewRows) * Cols));
    }

    template<size_t NewRows>
    constexpr Matrix<NewRows, Cols, T> tail() const&& {
        static_assert(NewRows <= Rows, "tail<NewRows> called with NewRows > Rows");
        return Matrix<NewRows, Cols, T>{Block<NewRows, Cols, Cols, const T>(data_.data() + ((Rows - NewRows) * Cols))};
    }

    // ---- copies of a row or a column ----------------------------------------------------

    /**
     * @brief Returns row `row_index` as a 1 × Cols matrix, a copy.
     * @param row_index The row, from 0
     * @return The row
     * @see row() for a view of the row, which writes it in place
     */
    constexpr Matrix<1, Cols, T> row_vector(size_t row_index) const {
        Matrix<1, Cols, T> result{detail::unfilled};
        for (size_t c = 0; c < Cols; ++c) {
            result.data_[c] = data_[(row_index * Cols) + c];
        }
        return result;
    }

    /**
     * @brief Returns column `col_index` as a Rows × 1 matrix, a copy.
     * @param col_index The column, from 0
     * @return The column
     * @see col() for a view of the column, which writes it in place
     */
    constexpr Matrix<Rows, 1, T> col_vector(size_t col_index) const {
        Matrix<Rows, 1, T> result{detail::unfilled};
        for (size_t r = 0; r < Rows; ++r) {
            result.data_[r] = data_[(r * Cols) + col_index];
        }
        return result;
    }

protected:
    // ---- element arrays for the constructors --------------------------------------------

    /*
     * Constructors build the elements in a local and hand it to the data_
     * mem-initializer. GCC rejects a constructor body that stores into data_
     * when the Matrix is a member of a const aggregate under constant
     * evaluation ("modifying a const object").
     */

    /** @brief Elements of any (r, c)-indexable source, cast to T. */
    template<typename Src>
    [[nodiscard]] static constexpr damp::array<T, Rows * Cols> elements_of(const Src& src) {
        damp::array<T, Rows * Cols> out = seed_elements();
        for (size_t r = 0; r < Rows; ++r) {
            for (size_t c = 0; c < Cols; ++c) {
                out[(r * Cols) + c] = static_cast<T>(src(r, c));
            }
        }
        return out;
    }

    /** @brief A value as an element: the implicit conversion, so -Wconversion still sees a lossy one. */
    [[nodiscard]] static constexpr T element(T value) { return value; }

    /** @brief Elements of a literal's rows: Rows rows of Cols entries each, the shape in their types. */
    template<size_t... Ns>
    [[nodiscard]] static constexpr damp::array<T, Rows * Cols> rows_elements(const T (&... rows)[Ns]) {
        damp::array<T, Rows * Cols> out{};
        size_t                      r = 0;
        const auto                  put = [&](const T(&row)[Cols]) {
            for (size_t c = 0; c < Cols; ++c) {
                out[(r * Cols) + c] = row[c];
            }
            ++r;
        };
        (put(rows), ...);
        return out;
    }

    /** @brief Elements of a sized C array (vectors). */
    template<size_t M>
        requires(M == Rows * Cols)
    [[nodiscard]] static constexpr damp::array<T, Rows * Cols> flat_elements_of(const T (&arr)[M]) {
        damp::array<T, Rows * Cols> out{};
        for (size_t i = 0; i < M; ++i) {
            out[i] = arr[i];
        }
        return out;
    }

    /**
     * @brief Elements with no values yet: every entry must be written before it is read. Not constexpr,
     * so constant evaluation cannot reach it and GCC does not fold away the constructor that calls it
     * (on ARM a constructor returns `this`, and an empty one warns "value computed is not used").
     * Built in the caller's storage.
     */
    [[nodiscard]] static damp::array<T, Rows * Cols> unset_elements() {
        damp::array<T, Rows * Cols> out; // NOLINT(cppcoreguidelines-pro-type-member-init): see detail::Unfilled
        return out;                      // one variable at function scope: GCC before 14 elides no other
    }

    /**
     * @brief What a matrix about to be overwritten starts from: zeros under constant evaluation, else nothing
     *
     * An array small enough to come back in registers would be read by the return itself, so it gets
     * zeros, here and not in unset_elements(): a constant fill every compiler removes once the entries
     * are written, with no call to a constructor it may leave out of line (GCC -Os did, with a memset
     * of 16 bytes in it).
     */
    [[nodiscard]] static constexpr damp::array<T, Rows * Cols> seed_elements() {
        if constexpr (detail::returned_in_registers<T, Rows * Cols>) {
            return {};
        } else {
            if (damp::is_constant_evaluated()) {
                return {};
            }
            return unset_elements();
        }
    }
};

namespace detail {

/** @brief The scalar a literal deduces from its entries: their own, and double for an integer (`Matrix{{0, 1}}` is double). */
template<typename V>
using literal_scalar_t = damp::conditional_t<damp::is_integral_v<V>, double, V>;

} // namespace detail

/**
 * @brief Deduces `Matrix<R, C, T>` from a literal's rows, `Matrix{{a, b}, {c, d}}`: R rows of C entries of one type T.
 *
 * Integer entries give a double matrix, as `ColVec{1, 2}` does. Rows of different lengths, or
 * entries of mixed types, deduce nothing: name the size, `Matrix<R, C>{{…}}`.
 */
template<typename T, size_t C, size_t... Cs>
    requires((Cs == C) && ...)
Matrix(const T (&)[C], const T (&... rows)[Cs]) -> Matrix<1 + sizeof...(Cs), C, detail::literal_scalar_t<T>>;

/** @brief Deduces `Matrix<R, C, T>` from a view, `Matrix top = P.block<2, 3>(0, 0);`: a copy of its entries. */
template<MatrixLike M>
Matrix(const M&) -> Matrix<M::rows(), M::cols(), typename M::value_type>;

namespace detail {

/** @brief Constructs a vector's Matrix base from what follows it (ColVec, RowVec): their constructors' way past VectorEntries. */
struct Passthrough {};

/** @brief T, once per index: the parameter list of N entries. */
template<size_t, typename T>
using entry_t = T;

/**
 * @brief The Matrix of a vector (@p M, N × 1 or 1 × N) with its constructor from every entry,
 *        `ColVec<3>{a, b, c}`: N parameters of T, so a literal gives all N entries, checked at
 *        compile time, and list-initialization's narrowing rules hold for each (a double constant
 *        into a float vector, as an initializer list's did).
 */
template<typename M, typename T, typename Is>
struct VectorEntries;

template<typename M, typename T, size_t... Is>
struct VectorEntries<M, T, damp::index_sequence<Is...>> : M {
    constexpr VectorEntries() = default;

    /** @brief The vector from each entry; one entry reads as its scalar, implicitly, as Matrix<1, 1>'s. */
    constexpr VectorEntries(entry_t<Is, T>... entries) // NOLINT(google-explicit-constructor)
        requires(sizeof...(Is) > 0)
        : M(damp::array<T, sizeof...(Is)>{entries...}) {}

protected:
    /** @brief The Matrix from @p args, for the vector's own constructors. */
    template<typename... A>
    constexpr explicit VectorEntries(Passthrough /*tag*/, A&&... args) : M(damp::forward<A>(args)...) {}
};

} // namespace detail

// Common small-matrix aliases
template<typename T>
using Mat2 = Matrix<2, 2, T>;

template<typename T>
using Mat3 = Matrix<3, 3, T>;

template<typename T>
using Mat4 = Matrix<4, 4, T>;

template<typename T>
using Mat3x4 = Matrix<3, 4, T>;

template<typename T>
using Mat4x3 = Matrix<4, 3, T>;

// =============================================================================
// Free operators for MatrixLike types (Matrix, Block, RowView, ColView, etc.)
// =============================================================================

namespace detail {
/**
 * @brief Whether an element-wise free operator returns its operand's own type (ColVec, RowVec, …)
 * rather than Matrix. Only owning types qualify: a view built over the operator's local result
 * would dangle. Matrix itself does not: its result is already the type, and returns with no copy.
 */
template<typename A>
inline constexpr bool keeps_operand_type = !damp::is_same_v<A, Matrix<A::rows(), A::cols(), typename A::value_type>>
                                        && owning_matrix<A>
                                        && damp::is_constructible_v<A, Matrix<A::rows(), A::cols(), typename A::value_type>>;

/** @brief Every entry of the shape reads one scalar: the second operand of an element-wise operation with a scalar. */
template<typename T>
struct Broadcast {
    T value{}; ///< The scalar

    [[nodiscard]] constexpr T operator()(size_t /*row*/, size_t /*col*/) const { return value; }
};

/**
 * @brief out(r, c) = op(a(r, c), b(r, c)) into a new @p Result (zip_entries), built in its own
 *        storage: one variable of the return type and one return, so nothing is copied out
 */
template<typename Result, typename A, typename B, typename Op>
[[nodiscard]] constexpr Result zipped(const A& a, const B& b, Op op) {
    Result result{unfilled};
    zip_entries<Result::rows(), Result::cols()>(result, a, b, op);
    return result;
}

/** @brief The type of an entrywise operation's result: a Matrix always, or the operand's own type where it keeps one (ColVec, RowVec, Quaternion). */
enum class ResultType : uint8_t {
    matrix,  ///< A Matrix of the operand's shape
    operand, ///< The operand's own type where it keeps it, else a Matrix (a sum of two operands of one type, a negation, a scalar's operation)
};

/** @brief The result of an operation on two operands: their own type where both are of one type and it keeps it, else a Matrix. */
template<typename A, typename B>
inline constexpr ResultType pair_result = damp::is_same_v<A, B> ? ResultType::operand : ResultType::matrix;

/**
 * @brief op over the entries of @p a and @p b, elements `T`: of @p a's own type when it keeps it
 *        and @p R is `operand` (a sum of two operands of one type, a negation, a scalar's
 *        operation), else a Matrix
 *
 * A ColVec or a RowVec is built in its own storage (zipped), so nothing is copied out of a Matrix
 * into it. A type that keeps its own but has no unfilled constructor (Quaternion) is converted
 * from the Matrix.
 */
template<typename T, ResultType R, typename A, typename B, typename Op>
[[nodiscard]] constexpr auto entrywise(const A& a, const B& b, Op op) {
    using M = Matrix<A::rows(), A::cols(), T>;
    if constexpr (R == ResultType::operand && keeps_operand_type<A> && damp::is_constructible_v<A, const Unfilled&>) {
        return zipped<A>(a, b, op);
    } else if constexpr (R == ResultType::operand && keeps_operand_type<A>) {
        return A(zipped<M>(a, b, op));
    } else {
        return zipped<M>(a, b, op);
    }
}
} // namespace detail

/**
 * @brief Sum of two MatrixLike types of the same shape and precision
 *
 * The shapes must be equal, as for `+=`: a column plus a row, or a matrix plus one of its rows,
 * is a missing transpose and does not compile. An offset on every entry is `A + scalar`.
 */
template<MatrixLike A, MatrixLike B>
    requires(A::rows() == B::rows() && A::cols() == B::cols() && SamePrecision<typename A::value_type, typename B::value_type>)
[[nodiscard]] constexpr auto operator+(const A& a, const B& b) {
    using T = detail::common_element_t<typename A::value_type, typename B::value_type>;
    return detail::entrywise<T, detail::pair_result<A, B>>(a, b, [](auto x, auto y) { return static_cast<T>(x) + static_cast<T>(y); });
}

/**
 * @brief Subtracts two matrices or views of the same shape and precision, entry by entry.
 *
 * The shapes must be equal, as for `+`. An offset on every entry is `A - scalar`.
 */
template<MatrixLike A, MatrixLike B>
    requires(A::rows() == B::rows() && A::cols() == B::cols() && SamePrecision<typename A::value_type, typename B::value_type>)
[[nodiscard]] constexpr auto operator-(const A& a, const B& b) {
    using T = detail::common_element_t<typename A::value_type, typename B::value_type>;
    return detail::entrywise<T, detail::pair_result<A, B>>(a, b, [](auto x, auto y) { return static_cast<T>(x) - static_cast<T>(y); });
}

/**
 * @brief Multiplies two matrices or views of the same shape and precision entry by entry, the Hadamard product.
 *
 * Entry (i, j) of the result is @f$a_{ij} b_{ij}@f$. The shapes must be equal, as for `+`, and two
 * vectors of one type give that type: `hadamard(w, x)` weighs each state of x by its entry of w.
 * `A * B` is the matrix product.
 *
 * @code
 * const ColVec w{1.0, 0.5, 0.0};
 * const ColVec x{2.0, 4.0, 8.0};
 * const ColVec y = hadamard(w, x); // {2, 2, 0}
 * @endcode
 *
 * @note Compare with MATLAB®'s A .* B (times).
 */
template<MatrixLike A, MatrixLike B>
    requires(A::rows() == B::rows() && A::cols() == B::cols() && SamePrecision<typename A::value_type, typename B::value_type>)
[[nodiscard]] constexpr auto hadamard(const A& a, const B& b) {
    using T = detail::common_element_t<typename A::value_type, typename B::value_type>;
    return detail::entrywise<T, detail::pair_result<A, B>>(a, b, [](auto x, auto y) { return static_cast<T>(x) * static_cast<T>(y); });
}

/**
 * @brief Multiplies two matrices or views of the same precision whose inner sizes agree.
 *
 * An m × k times a k × n gives an m × n `Matrix`. A view multiplies in place, with no copy:
 * `A.t() * B` is @f$A^\top B@f$. A matrix times a `ColVec` gives a `ColVec`.
 */
template<MatrixLike A, MatrixLike B>
    requires(A::cols() == B::rows() && SamePrecision<typename A::value_type, typename B::value_type>)
[[nodiscard]] constexpr auto operator*(const A& a, const B& b) {
    using T = detail::common_element_t<typename A::value_type, typename B::value_type>;
    using Result = Matrix<A::rows(), B::cols(), T>;
    //! Each entry is summed from its first term, added to +0 as a zero-filled sum would be, so a sum
    //! of -0 terms is +0 as it always was, and the terms in k's order, so every evaluation order
    //! below rounds alike. One result at function scope: GCC before 14 elides no other.
    Result result{detail::unfilled};
    if constexpr (A::cols() == 0) {
        result = Result{}; // an empty sum on every entry
    } else if constexpr (detail::owning_matrix<A, T> && detail::owning_matrix<B, T> && A::rows() * A::cols() * B::cols() > 0) {
        // Owning operands: walk the storage directly. At run time each entry is a dot product
        // summed in a register and stored once; summed into the result's row, as below, every
        // multiply-add loads and stores its entry wherever the compiler does not unroll the row.
        // Constant evaluation runs a row at a time from the zeros it starts with, and skips the
        // zero entries that block-structured design matrices are full of.
        const T* const ap = a.data();
        const T* const bp = b.data();
        T* const       rp = result.data();
        if (!damp::is_constant_evaluated()) {
            for (size_t i = 0; i < A::rows(); ++i) {
                const T* const arow = ap + (i * A::cols());
                for (size_t j = 0; j < B::cols(); ++j) {
                    T acc = T{} + (arow[0] * bp[j]);
                    for (size_t k = 1; k < A::cols(); ++k) {
                        acc += arow[k] * bp[(k * B::cols()) + j];
                    }
                    rp[(i * B::cols()) + j] = acc;
                }
            }
        } else {
            for (size_t i = 0; i < A::rows(); ++i) {
                T* const rrow = rp + (i * B::cols());
                for (size_t k = 0; k < A::cols(); ++k) {
                    const T aik = ap[(i * A::cols()) + k];
                    if (aik == T{0}) {
                        continue;
                    }
                    const T* const brow = bp + (k * B::cols());
                    for (size_t j = 0; j < B::cols(); ++j) {
                        rrow[j] += aik * brow[j];
                    }
                }
            }
        }
    } else {
        for (size_t i = 0; i < A::rows(); ++i) {
            for (size_t j = 0; j < B::cols(); ++j) {
                T acc = T{} + (static_cast<T>(a(i, 0)) * static_cast<T>(b(0, j)));
                for (size_t k = 1; k < A::cols(); ++k) {
                    acc += static_cast<T>(a(i, k)) * static_cast<T>(b(k, j));
                }
                result(i, j) = acc;
            }
        }
    }
    return result;
}

/**
 * @brief Symmetric congruence (quadratic) form  S = M X Mᵀ
 *
 * Computes the congruence transform of a symmetric matrix X by M. Because X is
 * symmetric the result is symmetric, so only the lower triangle is evaluated and
 * mirrored: the output is symmetric to the last bit (no rounding-induced
 * asymmetry) and the outer product costs ~half a general triple product. This is
 * the standard building block for covariance propagation — A P Aᵀ, C P Cᵀ, the
 * Joseph-form update — where keeping the covariance exactly symmetric is what
 * preserves its positive-definiteness across iterations.
 *
 * Precondition: X is symmetric. If it is not, the result is built from the lower
 * triangle of M X Mᵀ and is therefore not the true product. (For complex T this
 * computes M X Mᵀ with the plain transpose, not the Hermitian adjoint.)
 *
 * @tparam Mat MatrixLike, p×n
 * @tparam Sym MatrixLike, n×n (symmetric)
 * @return p×p symmetric Matrix  M X Mᵀ
 */
template<MatrixLike Mat, MatrixLike Sym>
    requires(Mat::cols() == Sym::rows() && Sym::rows() == Sym::cols() && SamePrecision<typename Mat::value_type, typename Sym::value_type>)
[[nodiscard]] constexpr auto quadratic_form(const Mat& m, const Sym& x) {
    using T = detail::common_element_t<typename Mat::value_type, typename Sym::value_type>;
    constexpr size_t P = Mat::rows();
    constexpr size_t N = Mat::cols();
    const auto       mx = m * x; // p×n
    Matrix<P, P, T>  result{detail::unfilled};
    for (size_t i = 0; i < P; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            T acc{};
            for (size_t k = 0; k < N; ++k) {
                acc += static_cast<T>(mx(i, k)) * static_cast<T>(m(j, k));
            }
            result(i, j) = acc;
            result(j, i) = acc; // mirror → exact symmetry
        }
    }
    return result;
}

namespace mat::detail {

/**
 * @brief A·B where the product is known to be symmetric: its lower triangle, mirrored
 *
 * About half of A·B's multiplies, and symmetric to the last bit. For a congruence M X Mᵀ,
 * quadratic_form takes M and X. This one is for a product whose factors are already at hand, such
 * as the doubling's Aₖᵀ·(Hₖ Wₖ⁻¹Aₖ). A product that is not symmetric gives its lower triangle's mirror
 * image. The entries are summed as operator*'s are, in the same two orders: a dot product each at
 * run time, and a row at a time past the zeros of A under constant evaluation.
 */
template<size_t N, size_t K, typename T>
constexpr Matrix<N, N, T> symmetric_product(const Matrix<N, K, T>& a, const Matrix<K, N, T>& b) {
    Matrix<N, N, T> result{};
    const T* const  ap = a.data();
    const T* const  bp = b.data();
    T* const        rp = result.data();
    for (size_t i = 0; i < N; ++i) {
        const T* const arow = ap + (i * K);
        T* const       rrow = rp + (i * N);
        if (!damp::is_constant_evaluated()) {
            for (size_t j = 0; j <= i; ++j) {
                T acc{};
                for (size_t k = 0; k < K; ++k) {
                    acc += arow[k] * bp[(k * N) + j];
                }
                rrow[j] = acc;
            }
        } else {
            for (size_t k = 0; k < K; ++k) {
                const T aik = arow[k];
                if (aik == T{0}) {
                    continue;
                }
                const T* const brow = bp + (k * N);
                for (size_t j = 0; j <= i; ++j) {
                    rrow[j] += aik * brow[j];
                }
            }
        }
        for (size_t j = 0; j < i; ++j) {
            rp[(j * N) + i] = rrow[j];
        }
    }
    return result;
}

} // namespace mat::detail

/**
 * @brief Unary negation for any MatrixLike type
 */
template<MatrixLike A>
[[nodiscard]] constexpr auto operator-(const A& a) {
    using T = A::value_type;
    return detail::entrywise<T, true>(a, a, [](auto x, auto /*same*/) { return -static_cast<T>(x); });
}

// MatrixLike + Scalar
template<MatrixLike A, typename Scalar>
    requires(damp::is_arithmetic_v<Scalar> || is_matrix_element_v<Scalar>)
[[nodiscard]] constexpr auto operator+(const A& a, Scalar scalar) {
    using T = A::value_type;
    return detail::entrywise<T, true>(a, detail::Broadcast<T>{static_cast<T>(scalar)}, [](auto x, T s) { return static_cast<T>(x) + s; });
}

// MatrixLike - Scalar
template<MatrixLike A, typename Scalar>
    requires(damp::is_arithmetic_v<Scalar> || is_matrix_element_v<Scalar>)
[[nodiscard]] constexpr auto operator-(const A& a, Scalar scalar) {
    using T = A::value_type;
    return detail::entrywise<T, true>(a, detail::Broadcast<T>{static_cast<T>(scalar)}, [](auto x, T s) { return static_cast<T>(x) - s; });
}

// Scalar - MatrixLike
template<typename Scalar, MatrixLike A>
    requires(damp::is_arithmetic_v<Scalar> || is_matrix_element_v<Scalar>)
[[nodiscard]] constexpr auto operator-(Scalar scalar, const A& a) {
    using T = A::value_type;
    return detail::entrywise<T, true>(a, detail::Broadcast<T>{static_cast<T>(scalar)}, [](auto x, T s) { return s - static_cast<T>(x); });
}

// MatrixLike * Scalar
template<MatrixLike A, typename Scalar>
    requires(damp::is_arithmetic_v<Scalar> || is_matrix_element_v<Scalar>)
[[nodiscard]] constexpr auto operator*(const A& a, Scalar scalar) {
    using T = A::value_type;
    return detail::entrywise<T, true>(a, detail::Broadcast<T>{static_cast<T>(scalar)}, [](auto x, T s) { return static_cast<T>(x) * s; });
}

// Scalar * MatrixLike
template<typename Scalar, MatrixLike A>
    requires(damp::is_arithmetic_v<Scalar> || is_matrix_element_v<Scalar>)
[[nodiscard]] constexpr auto operator*(Scalar scalar, const A& a) {
    return a * scalar;
}

// MatrixLike / Scalar
template<MatrixLike A, typename Scalar>
    requires(damp::is_arithmetic_v<Scalar> || is_matrix_element_v<Scalar>)
/** @brief Divides every entry by a scalar. */
[[nodiscard]] constexpr auto operator/(const A& a, Scalar scalar) {
    using T = A::value_type;
    return detail::entrywise<T, detail::ResultType::operand>(a, detail::Broadcast<T>{static_cast<T>(scalar)}, [](auto x, T s) { return static_cast<T>(x) / s; });
}

namespace detail {

/**
 * @brief @p v / ‖v‖ for a vector type @p V (ColVec, RowVec): @p v itself when its norm is zero
 *
 * A real vector whose sum of squares is in range (plain_sum_of_squares) is scaled by one
 * reciprocal of one square root, with no other division: 1/√s is normal there, since s lies in
 * [min/ε, max]. Anything else takes the scaled norm. Under -freciprocal-math x / n is x · (1/n),
 * and 1/n is subnormal (flushed) near max: past 0.25/min the vector is scaled by ε (an exact
 * power of two) first and divided by its own norm, whose reciprocal is normal. Dividing x·ε by
 * n·ε instead lets the compiler cancel ε.
 */
template<typename V>
[[nodiscard]] constexpr V normalized_vector(const V& v) {
    using T = V::value_type;
    using real_t = scalar_type_t<T>;
    constexpr size_t N = V::rows() * V::cols();
    if constexpr (damp::is_floating_point_v<T>) {
        real_t ssq{0};
        for (size_t k = 0; k < N; ++k) {
            ssq += v.data()[k] * v.data()[k];
        }
        if (plain_sum_of_squares(ssq)) {
            return v * (real_t{1} / damp::sqrt(ssq));
        }
    }
    const real_t n = v.norm();
    if (n == real_t{0}) {
        return v;
    }
    if (n > real_t{0.25} / damp::numeric_limits<real_t>::min()) {
        const V y = v * damp::numeric_limits<real_t>::epsilon();
        return y / static_cast<T>(y.norm());
    }
    return v / static_cast<T>(n);
}

} // namespace detail

namespace mat {

/**
 * @brief Apply @p f to every entry, B(i, j) = f(A(i, j)): the matrix counterpart of std::transform
 *
 * The result's element type is what @p f returns, so the magnitudes of a complex matrix
 * come back real; it must be a Matrix element type (float, double, or damp::complex).
 * @code
 * const auto absA = mat::transform(A, [](double v) { return damp::abs(v); }); // |A|, entrywise
 * @endcode
 *
 * @param A Matrix
 * @param f Callable on one entry
 * @return f applied to each entry of A
 */
template<size_t R, size_t C, typename T, typename F>
[[nodiscard]] constexpr auto transform(const Matrix<R, C, T>& A, F f) {
    using U = damp::remove_cvref_t<decltype(f(A(0, 0)))>;
    Matrix<R, C, U> out{};
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            out(i, j) = f(A(i, j));
        }
    }
    return out;
}

/**
 * @brief Whether @p p holds for every entry of `A`: the matrix counterpart of std::all_of
 *
 * Row by row, stopping at the first entry that fails.
 * @code
 * const bool finite = mat::all_of(x, [](double v) { return damp::isfinite(v); });
 * @endcode
 *
 * @param A Matrix
 * @param p Predicate on one entry
 * @return true when p(A(i, j)) holds for every i, j
 */
template<size_t R, size_t C, typename T, typename P>
[[nodiscard]] constexpr bool all_of(const Matrix<R, C, T>& A, P p) {
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            if (!p(A(i, j))) {
                return false;
            }
        }
    }
    return true;
}

/**
 * @brief Whether @p p holds for some entry of `A`: the matrix counterpart of std::any_of
 *
 * Row by row, stopping at the first entry that passes.
 * @code
 * const bool saturated = mat::any_of(u, [&](double v) { return damp::abs(v) >= u_max; });
 * @endcode
 *
 * @param A Matrix
 * @param p Predicate on one entry
 * @return true when p(A(i, j)) holds for at least one i, j
 */
template<size_t R, size_t C, typename T, typename P>
[[nodiscard]] constexpr bool any_of(const Matrix<R, C, T>& A, P p) {
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            if (p(A(i, j))) {
                return true;
            }
        }
    }
    return false;
}

/*
 * Free forms of the member templates that take explicit template arguments. In a template, where
 * the object's type is dependent, `mat::block<R, C>(m, r, c)` reads as the member call does,
 * without the `.template` C++ asks for there. Each forwards to the member with the object's value
 * category, so an lvalue gives the member's view and an rvalue its copy. Their scalar
 * conversion, `damp::as<U>(x)`, is in backend.hpp, since the types that hold no matrix have a
 * member `as` too. Call them qualified, as the other functions of `mat::` are.
 */

/** @brief Returns the R × C block at (r, c), as `m.block<R, C>(r, c)` does, for a template, where the member call needs `.template`. */
template<size_t R, size_t C, typename M>
[[nodiscard]] constexpr decltype(auto) block(M&& m, size_t r, size_t c)
    requires requires { damp::forward<M>(m).template block<R, C>(r, c); }
{
    return damp::forward<M>(m).template block<R, C>(r, c);
}

/** @brief Returns the N entries from i, as `v.segment<N>(i)` does, for a template, where the member call needs `.template`. */
template<size_t N, typename V>
[[nodiscard]] constexpr decltype(auto) segment(V&& v, size_t i)
    requires requires { damp::forward<V>(v).template segment<N>(i); }
{
    return damp::forward<V>(v).template segment<N>(i);
}

/** @brief Returns the first N rows (a row vector's first N entries), as `m.head<N>()` does, for a template. */
template<size_t N, typename M>
[[nodiscard]] constexpr decltype(auto) head(M&& m)
    requires requires { damp::forward<M>(m).template head<N>(); }
{
    return damp::forward<M>(m).template head<N>();
}

/** @brief Returns the last N rows (a row vector's last N entries), as `m.tail<N>()` does, for a template. */
template<size_t N, typename M>
[[nodiscard]] constexpr decltype(auto) tail(M&& m)
    requires requires { damp::forward<M>(m).template tail<N>(); }
{
    return damp::forward<M>(m).template tail<N>();
}

/** @brief Returns the matrix reshaped to R × C, as `m.reshape<R, C>()` does, for a template. */
template<size_t R, size_t C, typename M>
[[nodiscard]] constexpr decltype(auto) reshape(const M& m)
    requires requires { m.template reshape<R, C>(); }
{
    return m.template reshape<R, C>();
}

/** @brief Returns entry (R, C) of a pattern or a constant matrix, as `m.at<R, C>()` does, for a template. */
template<size_t R, size_t C, typename M>
[[nodiscard]] constexpr decltype(auto) at(M&& m)
    requires requires { damp::forward<M>(m).template at<R, C>(); }
{
    return damp::forward<M>(m).template at<R, C>();
}

/** @brief Writes `b` into a pattern matrix at (R, C), as `m.set_block<R, C>(b)` does, for a template. */
template<size_t R, size_t C, typename M, typename B>
constexpr void set_block(M& m, const B& b)
    requires requires { m.template set_block<R, C>(b); }
{
    m.template set_block<R, C>(b);
}

} // namespace mat

/** @brief The scalar a literal deduces, under the designs' own detail: LQRCost's deduction guides read it. */
namespace design::detail {

using ::damp::detail::literal_scalar_t;

} // namespace design::detail

} // namespace damp
