// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The masked product every gain of a constexpr design's Law goes through (#160), on one
// PatternMatrix (#269): the design's matrix on its sparsity pattern, sparse_mul folded over its
// nonzero entries, and the two stores on it, the values members (Law<kRes, T>::Tunable, on
// nonzero_pattern) or constants of the type (Law<kRes, T>, on pattern_of).

#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/detail/masked_gains.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/pattern_matrix.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

// A gain with an all-zero row, a column no row reads, and an exact 1.
inline constexpr Matrix kSparse{{1.0, 0.0, 0.5, 0.0}, {0.0, 0.0, 0.0, 0.0}, {-1.0, 2.0, 0.0, 3.0}};
// A two-axis gain with decoupled axes, in float: K = [[k00, k01, 0, 0], [0, 0, k12, k13]].
inline constexpr Matrix kTwoAxis{{2.0F, 0.75F, 0.0F, 0.0F}, {0.0F, 0.0F, 1.5F, 0.25F}};
inline constexpr Matrix kZero{{0.0, 0.0}, {0.0, 0.0}};
// Every entry a value: the dense product as a masked one.
inline constexpr auto kFull = SparsityPattern<3, 4>{}.values(0, 0, 3, 4);

using Held = detail::MaskedOf<kSparse>;
using Folded = detail::ConstantMasked<kSparse>;

} // namespace

TEST_SUITE("Masked gains") {
    TEST_CASE("the ::Tunable's pattern is the design's exact zeros, and its layout numbers the values by row") {
        constexpr auto& pattern = detail::nonzero_pattern<kSparse>;
        static_assert(pattern.value_count() == 5);
        static_assert(pattern(0, 0) == PatternEntry::value && pattern(0, 1) == PatternEntry::zero && pattern(0, 2) == PatternEntry::value);
        static_assert(pattern(1, 0) == PatternEntry::zero && pattern(2, 3) == PatternEntry::value);
        constexpr auto& slots = detail::pattern_slots<pattern>;
        static_assert(slots[0] == 0 && slots[2] == 1 && slots[(2 * 4) + 0] == 2 && slots[(2 * 4) + 1] == 3 && slots[(2 * 4) + 3] == 4);
        static_assert(detail::nonzero_columns<pattern, 0>.n == 2 && detail::nonzero_columns<pattern, 0>.col[1] == 2);
        static_assert(detail::nonzero_columns<pattern, 1>.n == 0); // the row that holds none
        static_assert(detail::nonzero_columns<pattern, 2>.n == 3 && detail::nonzero_columns<pattern, 2>.col[2] == 3);
        static_assert(kFull.value_count() == 12);
        static_assert(detail::nonzero_pattern<kZero>.value_count() == 0);
        static_assert(detail::pattern_row_leading<pattern, 2, 2> == 2); // row 2's nonzero entries in the first two columns
    }

    TEST_CASE("the Law's pattern knows the design's ones as well, and holds only the rest as constants") {
        constexpr auto& pattern = detail::pattern_of<kSparse>;
        static_assert(pattern(0, 0) == PatternEntry::one && pattern(0, 2) == PatternEntry::value && pattern(0, 1) == PatternEntry::zero);
        static_assert(pattern.value_count() == 4);
        static_assert(detail::constant_values<kSparse>[0] == 0.5 && detail::constant_values<kSparse>[1] == -1.0 && detail::constant_values<kSparse>[3] == 3.0);
        static_assert(Folded::NV == 4 && Held::NV == 5); // the ::Tunable keeps the 1 as a value: a retune may move it
        static_assert(detail::store_holds<Folded, 0, 0>() && !detail::store_holds<Folded, 1, 0>());
        static_assert(detail::store_entry<0, 0>(Folded{}) == 1.0 && detail::store_entry<0, 2>(Folded{}) == 0.5 && detail::store_entry<1, 1>(Folded{}) == 0.0);
        static_assert(detail::store_holds_any<Folded>() && !detail::store_holds_any<detail::ConstantMasked<kZero>>());
        static constexpr Matrix kIdentity{{1.0, 0.0}, {0.0, 1.0}};
        static_assert(detail::ConstantMasked<kIdentity>::NV == 0 && detail::store_holds_any<detail::ConstantMasked<kIdentity>>()); // ones only: no value, still terms
    }

    TEST_CASE("a store holds the nonzeros, as members or as nothing at all") {
        static_assert(sizeof(Held) == 5 * sizeof(double));
        static_assert(std::is_empty_v<Folded>);
        static_assert(std::is_empty_v<detail::MaskedOf<kZero>>); // an all-zero matrix: nothing to hold
        static_assert(sizeof(detail::MaskedOf<kTwoAxis>) == 4 * sizeof(float));
        static_assert(!Held::constant && Folded::constant);
        static_assert(std::is_same_v<Held, PatternMatrix<detail::nonzero_pattern<kSparse>, double>>); // the public class, its default members
    }

    TEST_CASE("the masked product is the dense one, for members, constants and a full pattern") {
        const ColVec                       x{1.0, -2.0, 3.0, 0.5};
        const ColVec<3>                    dense = kSparse * x;
        const Held                         held{kSparse};
        const ColVec<3>                    a = held * x;
        const ColVec<3>                    b = Folded{} * x;
        const PatternMatrix<kFull, double> full{kSparse};
        const ColVec<3>                    c = detail::sparse_mul(full, x);
        for (size_t i = 0; i < 3; ++i) {
            CHECK(a[i] == doctest::Approx(dense[i]));
            CHECK(b[i] == doctest::Approx(dense[i]));
            CHECK(c[i] == doctest::Approx(dense[i]));
        }
        CHECK(a[1] == 0.0); // the row that holds none
        CHECK(held.to_matrix() == kSparse);
        CHECK(Folded{}.to_matrix() == kSparse);
        CHECK(held(2, 3) == 3.0);
        CHECK(held(2, 2) == 0.0);
        CHECK(Folded{}(0, 2) == 0.5);
        CHECK(Folded{}(0, 0) == 1.0); // a one the pattern knows

        // Constant-evaluated too, the leading block included.
        constexpr ColVec<2, float> folded = detail::ConstantMasked<kTwoAxis>{} * ColVec{1.0F, 2.0F, 3.0F, 4.0F};
        static_assert(folded[0] == 3.5F && folded[1] == 5.5F);
        constexpr ColVec<1, float> leading = detail::leading_times<1, 2>(detail::ConstantMasked<kTwoAxis>{}, ColVec{1.0F, 2.0F});
        static_assert(leading[0] == 3.5F);
        constexpr ColVec<1, float> leading_held = detail::leading_times<1, 2>(detail::MaskedOf<kTwoAxis>{kTwoAxis}, ColVec{1.0F, 2.0F});
        static_assert(leading_held[0] == 3.5F);
        constexpr ColVec<3> folded_one = Folded{} * ColVec{1.0, -2.0, 3.0, 0.5}; // the one is its column's entry
        static_assert(folded_one[0] == 1.0 + 1.5 && folded_one[1] == 0.0 && folded_one[2] == -1.0 - 4.0 + 1.5);
    }

    TEST_CASE("a store takes a matrix that fits its pattern, and refuses a nonzero off it, a one moved or a NaN") {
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
        CHECK(Folded::fits(kSparse));
        CHECK(!Folded::fits(kSparse * 2.0)); // the pattern's one, moved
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
