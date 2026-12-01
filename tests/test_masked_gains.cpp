// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The masked product every gain of a constexpr design's Law goes through (#160): a compile-time
// mask of the entries a store holds, sparse_mul folded over its set bits, and the two stores on it,
// the values members (Law<kRes, T>) or constants of the type (Law<kRes, T>::Constant).

#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/detail/masked_gains.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

// A gain with an all-zero row, a column no row reads, and an exact 1.
inline constexpr Matrix kSparse{{1.0, 0.0, 0.5, 0.0}, {0.0, 0.0, 0.0, 0.0}, {-1.0, 2.0, 0.0, 3.0}};
// A two-axis gain with decoupled axes, in float: K = [[k00, k01, 0, 0], [0, 0, k12, k13]].
inline constexpr Matrix kTwoAxis{{2.0F, 0.75F, 0.0F, 0.0F}, {0.0F, 0.0F, 1.5F, 0.25F}};
inline constexpr Matrix kZero{{0.0, 0.0}, {0.0, 0.0}};

using Held = detail::MaskedOf<kSparse>;
using Folded = detail::ConstantMasked<kSparse>;

} // namespace

TEST_SUITE("Masked gains") {
    TEST_CASE("the mask is the design's exact zeros, and the index map numbers its set bits by row") {
        constexpr auto& mask = detail::nonzero_mask<kSparse>;
        static_assert(detail::mask_count<mask> == 5);
        static_assert(mask(0, 0) && !mask(0, 1) && mask(0, 2) && !mask(1, 0) && mask(2, 3));
        constexpr auto& layout = detail::mask_layout<mask>;
        static_assert(layout.row_begin[0] == 0 && layout.row_begin[1] == 2 && layout.row_begin[2] == 2 && layout.row_begin[3] == 5);
        static_assert(layout.col[0] == 0 && layout.col[1] == 2 && layout.col[2] == 0 && layout.col[3] == 1 && layout.col[4] == 3);
        static_assert(layout.slot[(2 * 4) + 3] == 4 && layout.slot[(1 * 4) + 1] == 5); // a slot not held: the count
        static_assert(detail::mask_count<detail::full_mask<3, 4>> == 12);
        static_assert(detail::mask_count<detail::nonzero_mask<kZero>> == 0);
        static_assert(detail::mask_row_leading<mask, 2, 2> == 2); // row 2's held entries in the first two columns
    }

    TEST_CASE("a store holds the nonzeros, as members or as nothing at all") {
        static_assert(sizeof(Held) == 5 * sizeof(double));
        static_assert(std::is_empty_v<Folded>);
        static_assert(std::is_empty_v<detail::MaskedOf<kZero>>); // an all-zero matrix: nothing to hold
        static_assert(sizeof(detail::MaskedOf<kTwoAxis>) == 4 * sizeof(float));
        static_assert(!Held::constant && Folded::constant);
    }

    TEST_CASE("the masked product is the dense one, for members, constants and the full mask") {
        const ColVec    x{1.0, -2.0, 3.0, 0.5};
        const ColVec<3> dense = kSparse * x;
        const Held      held{kSparse};
        const ColVec<3> a = held * x;
        const ColVec<3> b = Folded{} * x;
        const ColVec<3> c = detail::sparse_mul<detail::full_mask<3, 4>>(detail::MaskValues<detail::full_mask<3, 4>, double>{.values = {1.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 2.0, 0.0, 3.0}}, x);
        for (size_t i = 0; i < 3; ++i) {
            CHECK(a[i] == doctest::Approx(dense[i]));
            CHECK(b[i] == doctest::Approx(dense[i]));
            CHECK(c[i] == doctest::Approx(dense[i]));
        }
        CHECK(a[1] == 0.0); // the row that holds none
        CHECK(held.to_matrix() == kSparse);
        CHECK(held(2, 3) == 3.0);
        CHECK(held(2, 2) == 0.0);
        CHECK(Folded{}(0, 2) == 0.5);

        // Constant-evaluated too, the leading block included.
        constexpr ColVec<2, float> folded = detail::ConstantMasked<kTwoAxis>{} * ColVec{1.0F, 2.0F, 3.0F, 4.0F};
        static_assert(folded[0] == 3.5F && folded[1] == 5.5F);
        constexpr ColVec<1, float> leading = detail::leading_times<1, 2>(detail::ConstantMasked<kTwoAxis>{}, ColVec{1.0F, 2.0F});
        static_assert(leading[0] == 3.5F);
        constexpr ColVec<1, float> leading_held = detail::leading_times<1, 2>(detail::MaskedOf<kTwoAxis>{kTwoAxis}, ColVec{1.0F, 2.0F});
        static_assert(leading_held[0] == 3.5F);
    }

    TEST_CASE("a store takes a matrix that fits its mask, and refuses a nonzero off it or a NaN") {
        CHECK(Held::fits(kSparse));
        Matrix<3, 4> retuned = kSparse * 2.0;
        CHECK(Held::fits(retuned));
        retuned(1, 1) = 0.25; // where the design has an exact 0
        CHECK(!Held::fits(retuned));
        Matrix<3, 4> nan = kSparse;
        nan(0, 0) = damp::test::runtime_nan<double>();
        CHECK(!Held::fits(nan));
        Matrix<3, 4> inf_off = kSparse;
        inf_off(1, 1) = damp::test::runtime_inf<double>();
        CHECK(!Held::fits(inf_off));
        CHECK(detail::store_admits<Matrix<3, 4>>(retuned));
        CHECK(!detail::store_admits<Matrix<3, 4>>(nan));
    }

#if !defined(__FINITE_MATH_ONLY__) || __FINITE_MATH_ONLY__ == 0
    // Only meaningful where ∞ is honored (the clang runner builds with -fno-finite-math-only): a
    // term that is not in the code cannot turn an ∞ into a NaN, whatever the flags.
    TEST_CASE("a zero term is no code: an ∞ in a column a row does not hold leaves that row finite") {
        const double inf = damp::test::runtime_inf<double>();
        const ColVec x{1.0, inf, 3.0, 0.5}; // column 1: only row 2 holds it
        const Held   held{kSparse};
        const auto   a = held * x;
        const auto   b = Folded{} * x;
        CHECK(damp::isfinite(a[0]));
        CHECK(damp::isfinite(b[0]));
        CHECK(a[1] == 0.0); // 0·∞ would be NaN
        CHECK(b[1] == 0.0);
        CHECK(damp::test::is_inf(a[2]));
        const ColVec<3> dense = kSparse * x;
        CHECK(damp::test::is_nan(dense[0])); // the dense product carries the 0·∞ term
    }
#endif
}
