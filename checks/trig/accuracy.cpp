// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The error of Damp's runtime trig (math/trig.hpp) and of the host's libm on the same points,
// against libquadmath (#253). tools/trig_report.py builds this once per compiler and flag set and
// tabulates the lines: <function> <domain> <library> <max abs> <rms abs> <max ulp> <hash of the bits>.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>

#include "damp/math/math.hpp"
#include "damp/math/trig.hpp"

extern "C" { // libquadmath, declared here so clang needs no GCC header directory for it
__float128 sinq(__float128);
__float128 cosq(__float128);
__float128 asinq(__float128);
__float128 acosq(__float128);
__float128 atanq(__float128);
__float128 atan2q(__float128, __float128);
__float128 nearbyintq(__float128);
}

namespace {

constexpr int kPoints = 200000; ///< Either side of 0

const __float128 kTwoPi = 2 * atan2q(0, -1);

/// Sum of squares, maxima and an FNV-1a hash of one function's results.
template<typename T>
struct Errors {
    double   max_abs{0.0};
    double   max_ulp{0.0};
    double   sum{0.0};
    uint64_t hash{0xcbf29ce484222325ULL};

    void add(T got, __float128 want) {
        if (want < 1e-30 && want > -1e-30) {
            want = 0; // a zero of sin or cos at a quarter turn, which quad's own π misses
        }
        const auto   err = static_cast<double>(got - want);
        const double size = std::max(std::fabs(static_cast<double>(want)), static_cast<double>(std::numeric_limits<T>::min()));
        const double ulp = std::ldexp(1.0, std::ilogb(size) - std::numeric_limits<T>::digits + 1);
        max_abs = std::max(max_abs, std::fabs(err));
        max_ulp = std::max(max_ulp, std::fabs(err) / ulp);
        sum += err * err;
        if constexpr (sizeof(T) == 4) {
            hash = (hash ^ std::bit_cast<uint32_t>(got)) * 0x100000001b3ULL;
        } else {
            hash = (hash ^ std::bit_cast<uint64_t>(got)) * 0x100000001b3ULL;
        }
    }

    void print(const char* name, const char* domain, const char* library, int n) const {
        std::printf("%s%s %s %s %.3g %.3g %.3g %016llx\n", name, sizeof(T) == 4 ? "f" : "", domain, library, max_abs, std::sqrt(sum / n), max_ulp, static_cast<unsigned long long>(hash));
    }
};

/// Each of Damp's and libm's @p fn over 2·kPoints + 1 points of [−end, end], against @p exact. A point is
/// one product with a step read through a volatile, so every build measures the same ones.
template<typename T, typename Damp, typename Libm, typename Exact>
void measure(const char* name, const char* domain, T end, Damp damp_fn, Libm libm_fn, Exact exact) {
    Errors<T>  ours;
    Errors<T>  libm;
    volatile T step = static_cast<T>(static_cast<double>(end) * 0x1.4f8b588e368f1p-18); // end / 200000
    for (int i = -kPoints; i <= kPoints; ++i) {
        volatile T       point = static_cast<T>(i) * step;
        const T          x = point;
        const __float128 want = exact(static_cast<__float128>(x));
        ours.add(damp_fn(x), want);
        libm.add(libm_fn(x), want);
    }
    ours.print(name, domain, "damp", (2 * kPoints) + 1);
    libm.print(name, domain, "libm", (2 * kPoints) + 1);
}

template<typename T>
void measure_all() {
    namespace d = damp::detail;
    struct Domain {
        const char* name;
        T           end;
    };
    constexpr bool   kFloat = sizeof(T) == 4;
    const std::array domains{Domain{"|x|<=0.5", static_cast<T>(0.5)}, Domain{"|x|<=2pi", static_cast<T>(6.2831853071795864769)}, Domain{"|x|<=1e3", T{1000}}, Domain{kFloat ? "|x|<=2.5e4" : "|x|<=6e6", kFloat ? T{25000} : T{6000000}}, Domain{"|x|<=1e7", T{10000000}}};
    for (const auto& [name, end] : domains) {
        measure<T>("sin", name, end, [](T x) { return d::fast_sin(x); }, [](T x) { return std::sin(x); }, sinq);
        measure<T>("cos", name, end, [](T x) { return d::fast_cos(x); }, [](T x) { return std::cos(x); }, cosq);
        measure<T>("sincos.sin", name, end, [](T x) { return d::fast_sincos(x).first; }, [](T x) { return std::sin(x); }, sinq);
        measure<T>("sincos.cos", name, end, [](T x) { return d::fast_sincos(x).second; }, [](T x) { return std::cos(x); }, cosq);
    }
    // libm's column in turns is what a caller writes without sincos_turns: sin of t·2π.
    const T two_pi = static_cast<T>(6.2831853071795864769);
    for (const auto& [name, end] : {Domain{"|t|<=1", T{1}}, Domain{"|t|<=1e3", T{1000}}}) {
        measure<T>(
            "sincos_turns.sin", name, end, [](T t) { return d::sincos_turns(t).sin; }, [two_pi](T t) { return std::sin(t * two_pi); },
            [](__float128 t) { return sinq(kTwoPi * (t - nearbyintq(t))); }
        );
        measure<T>(
            "sincos_turns.cos", name, end, [](T t) { return d::sincos_turns(t).cos; }, [two_pi](T t) { return std::cos(t * two_pi); },
            [](__float128 t) { return cosq(kTwoPi * (t - nearbyintq(t))); }
        );
    }
    measure<T>("asin", "|x|<=1", T{1}, [](T x) { return d::fast_asin(x); }, [](T x) { return std::asin(x); }, asinq);
    measure<T>("acos", "|x|<=1", T{1}, [](T x) { return d::fast_acos(x); }, [](T x) { return std::acos(x); }, acosq);
    measure<T>("atan", "|x|<=1", T{1}, [](T x) { return d::fast_atan(x); }, [](T x) { return std::atan(x); }, atanq);
    measure<T>("atan", "|x|<=100", T{100}, [](T x) { return d::fast_atan(x); }, [](T x) { return std::atan(x); }, atanq);
    // x = |y| − 1, one rounding in every build: all four quadrants, across both axes and |x| = |y|.
    measure<T>(
        "atan2", "|y|<=3", T{3}, [](T y) { return d::fast_atan2(y, damp::detail::abs(y) - T{1}); }, [](T y) { return std::atan2(y, std::abs(y) - T{1}); },
        [](__float128 y) { return atan2q(y, static_cast<T>((y < 0 ? -y : y) - 1)); }
    );
}

} // namespace

int main() {
    measure_all<float>();
    measure_all<double>();
}
