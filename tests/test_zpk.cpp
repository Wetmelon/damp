// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0

#include <cmath>
#include <limits>

#include "damp/backend.hpp"
#include "damp/design/minreal.hpp"
#include "damp/design/status.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zpk.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

/// Match complex roots unordered within tol (pairwise greedy).
template<size_t N>
bool roots_match(
    const damp::array<damp::complex<double>, N>& a,
    const damp::array<damp::complex<double>, N>& b,
    double                                       tol = 1e-8
) {
    damp::array<bool, N> used{};
    for (size_t i = 0; i < N; ++i) {
        bool found = false;
        for (size_t j = 0; j < N; ++j) {
            if (used[j]) {
                continue;
            }
            if (damp::abs(a[i] - b[j]) <= tol) {
                used[j] = true;
                found = true;
                break;
            }
        }
        if (!found) {
            return false;
        }
    }
    return true;
}

/// A ZPK deduces from braces of one zero of type Z and one pole of type P.
template<typename Z, typename P>
concept zpk_deduces_from = requires(Z z, P p) { ZPK{.zeros = {z}, .poles = {p}}; };

/// A ZPK deduces from braces of poles that mix a complex pair of type C and a real root of type R.
template<typename C, typename R>
concept zpk_deduces_mixed = requires(C c, R r) { ZPK{.poles = {c, c, r}}; };

} // namespace

TEST_SUITE("ZPK first-class LTI") {

    TEST_CASE("poly_roots degree 1 and 2") {
        constexpr auto r1 = poly_roots(damp::array<double, 2>{1.0, 2.0}); // x + 2 = 0
        CHECK(r1.success);
        CHECK(r1.roots[0].real() == doctest::Approx(-2.0));
        CHECK(r1.roots[0].imag() == doctest::Approx(0.0));

        // (x-1)(x-3) = x² - 4x + 3 → {1, -4, 3}
        constexpr auto r2 = poly_roots(damp::array<double, 3>{1.0, -4.0, 3.0});
        CHECK(r2.success);
        damp::array<damp::complex<double>, 2> expect{
            damp::complex<double>{1.0, 0.0},
            damp::complex<double>{3.0, 0.0}
        };
        CHECK(roots_match(r2.roots, expect));
    }

    TEST_CASE("TF → ZPK → TF first-order") {
        // G = 1/(s+1)  num=[1], den=[1,1]
        constexpr TransferFunction<1, 2> tf{.num = {1.0}, .den = {1.0, 1.0}};
        constexpr auto                   art = to_zpk(tf);
        static_assert(art.success);
        CHECK(art.success);
        CHECK(art.zpk.gain == doctest::Approx(1.0));
        CHECK(art.zpk.poles[0].real() == doctest::Approx(-1.0));

        constexpr auto tf2 = art.zpk.to_transfer_function();
        CHECK(tf2.num[0] == doctest::Approx(1.0));
        CHECK(tf2.den[0] == doctest::Approx(1.0));
        CHECK(tf2.den[1] == doctest::Approx(1.0));
    }

    TEST_CASE("TF → ZPK → TF second-order underdamped") {
        // ωn=2, ζ=0.5 → den = s² + 2s + 4, num = 4
        constexpr TransferFunction<1, 3> tf{.num = {4.0}, .den = {1.0, 2.0, 4.0}};
        constexpr auto                   art = to_zpk(tf);
        static_assert(art.success);
        CHECK(art.zpk.gain == doctest::Approx(4.0));

        const double                          sigma = -0.5 * 2.0;
        const double                          wd = 2.0 * std::sqrt(1.0 - 0.5 * 0.5);
        damp::array<damp::complex<double>, 2> expect{
            damp::complex<double>{sigma, wd},
            damp::complex<double>{sigma, -wd}
        };
        CHECK(roots_match(art.zpk.poles, expect, 1e-9));

        auto tf2 = art.zpk.to_transfer_function();
        CHECK(tf2.num[0] == doctest::Approx(4.0));
        CHECK(tf2.den[0] == doctest::Approx(1.0));
        CHECK(tf2.den[1] == doctest::Approx(2.0));
        CHECK(tf2.den[2] == doctest::Approx(4.0));
    }

    TEST_CASE("TF → ZPK → TF lead-lag") {
        // C(s) = (s+2)/(s+10)  num=[1,2], den=[1,10]
        constexpr TransferFunction<2, 2> tf{.num = {1.0, 2.0}, .den = {1.0, 10.0}};
        constexpr auto                   art = to_zpk(tf);
        static_assert(art.success);
        CHECK(art.zpk.gain == doctest::Approx(1.0));
        CHECK(art.zpk.zeros[0].real() == doctest::Approx(-2.0));
        CHECK(art.zpk.poles[0].real() == doctest::Approx(-10.0));

        auto tf2 = art.zpk.to_transfer_function();
        CHECK(tf2.num[0] == doctest::Approx(1.0));
        CHECK(tf2.num[1] == doctest::Approx(2.0));
        CHECK(tf2.den[0] == doctest::Approx(1.0));
        CHECK(tf2.den[1] == doctest::Approx(10.0));

        // DC gain H(0) = 2/10 = 0.2
        auto dc = art.zpk.dcgain();
        REQUIRE(dc.has_value());
        CHECK(*dc == doctest::Approx(0.2));
    }

    TEST_CASE("ZPK deduces its sizes and scalar from its braces") {
        constexpr ZPK lead{.zeros = {-2.0}, .poles = {-10.0, -20.0}, .gain = 5};
        static_assert(damp::is_same_v<decltype(lead), const ZPK<1, 2, double>>);
        static_assert(lead.gain == 5.0 && lead.zeros[0].real() == -2.0 && lead.poles[1].real() == -20.0);

        constexpr ZPK pair{.poles = {damp::complex{-1.0F, 2.0F}, damp::complex{-1.0F, -2.0F}}};
        static_assert(damp::is_same_v<decltype(pair), const ZPK<0, 2, float>>);
        static_assert(pair.gain == 1.0F && pair.poles[1].imag() == -2.0F);

        constexpr ZPK no_zeros{.poles = {-1.0}, .gain = 2.0};
        static_assert(damp::is_same_v<decltype(no_zeros), const ZPK<0, 1, double>>);

        constexpr ZPK one_each{.zeros = {-2.0}, .poles = {-10.0}}; // the second braces are the poles, not a gain
        static_assert(damp::is_same_v<decltype(one_each), const ZPK<1, 1, double>> && one_each.poles[0].real() == -10.0 && one_each.gain == 1.0);

        constexpr ZPK mixed{.zeros = {-1}, .poles = {damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}}};
        static_assert(damp::is_same_v<decltype(mixed), const ZPK<1, 2, double>>); // an integer root reads as double

        constexpr ZPK copied{.zeros = lead.zeros, .poles = lead.poles, .gain = 3.0};
        static_assert(damp::is_same_v<decltype(copied), const ZPK<1, 2, double>>);
        CHECK(*copied.dcgain() == doctest::Approx(3.0 * 2.0 / 200.0));

        constexpr ZPK copied_poles{.poles = lead.poles}; // an array of poles alone, with and without a gain
        static_assert(damp::is_same_v<decltype(copied_poles), const ZPK<0, 2, double>> && copied_poles.poles[1].real() == -20.0);
        constexpr ZPK copied_gain{.poles = pair.poles, .gain = 2.0F};
        static_assert(damp::is_same_v<decltype(copied_gain), const ZPK<0, 2, float>> && copied_gain.gain == 2.0F);
    }

    TEST_CASE("ZPK deduces from a list that mixes real and complex roots, in float and double, and refuses a float beside a double") {
        constexpr ZPK lag3{.poles = {damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}, -3.0}};
        static_assert(damp::is_same_v<decltype(lag3), const ZPK<0, 3, double>>);
        static_assert(lag3.poles[1].imag() == -2.0 && lag3.poles[2] == damp::complex{-3.0, 0.0});

        constexpr ZPK with_zero{.zeros = {-2.0}, .poles = {-3.0, damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}}, .gain = 4.0};
        static_assert(damp::is_same_v<decltype(with_zero), const ZPK<1, 3, double>> && with_zero.gain == 4.0);
        CHECK(*with_zero.dcgain() == doctest::Approx(4.0 * 2.0 / (3.0 * 5.0)));

        constexpr ZPK notch_f{.zeros = {damp::complex{0.0F, 1.0F}, damp::complex{0.0F, -1.0F}, -1.0F}, .poles = {-1.0F, -2.0F, -3.0F}, .gain = 2.0F};
        static_assert(damp::is_same_v<decltype(notch_f), const ZPK<3, 3, float>> && notch_f.zeros[2].real() == -1.0F);

        static_assert(zpk_deduces_mixed<damp::complex<double>, double>);
        static_assert(zpk_deduces_mixed<damp::complex<float>, float>);
        static_assert(!zpk_deduces_mixed<damp::complex<double>, float>); // a float root among double ones
        static_assert(!zpk_deduces_mixed<damp::complex<float>, double>);

        static_assert(zpk_deduces_from<float, float> && zpk_deduces_from<double, double>);
        static_assert(zpk_deduces_from<int, double>);    // an integer root reads as double
        static_assert(!zpk_deduces_from<float, double>); // a float zero beside a double pole, as a Matrix literal's entries
        static_assert(!zpk_deduces_from<double, float>);
        static_assert(!zpk_deduces_from<int, float>);
        static_assert(!zpk_deduces_from<damp::complex<float>, double>);
    }

    TEST_CASE_TEMPLATE("design::minreal cancels a ZPK's matching pole-zero pairs", T, double, float) {
        //! (s+1)(s+2) / ((s+1)(s+3)): s + 1 cancels
        constexpr ZPK<2, 2, T> sys{.zeros = {T{-1}, T{-2}}, .poles = {T{-1}, T{-3}}};
        constexpr auto         mr = design::minreal(sys);
        static_assert(mr.success && mr.status == design::DesignStatus::ok && mr.n_cancelled == 1);

        //! The remaining zero −2 and pole −3 first, the cancelled pair −1 after them
        CHECK(mr.zpk.zeros[0].real() == T{-2});
        CHECK(mr.zpk.poles[0].real() == T{-3});
        CHECK(mr.zpk.zeros[1].real() == T{-1});
        CHECK(mr.zpk.poles[1].real() == T{-1});
        const auto dc = mr.zpk.dcgain(); // the common factor still expands to the same TF
        REQUIRE(dc.has_value());
        CHECK(static_cast<double>(*dc) == doctest::Approx(2.0 / 3.0).epsilon(1e-6));

        constexpr auto reduced = mr.template extract<1, 1>();
        static_assert(reduced.has_value() && reduced->zeros[0].real() == T{-2} && reduced->poles[0].real() == T{-3});
        static_assert(!mr.template extract<0, 0>().has_value()); // one pair, not two
    }

    TEST_CASE("design::minreal refuses a ZPK that is not finite") {
        const double nan = damp::test::runtime_nan<double>();
        const auto   bad_zero = design::minreal(ZPK{.zeros = {nan}, .poles = {-1.0}});
        CHECK(bad_zero.status == design::DesignStatus::non_finite_model);
        CHECK_FALSE(bad_zero.success);
        CHECK_FALSE(bad_zero.extract<0, 0>().has_value());
        CHECK(design::minreal(ZPK{.poles = {-1.0}, .gain = nan}).status == design::DesignStatus::non_finite_model);
        CHECK(design::minreal(ZPK{.poles = {damp::complex{-1.0, damp::test::runtime_inf<double>()}}}).status == design::DesignStatus::non_finite_model);
    }

    TEST_CASE("SS biproper → ZPK") {
        // G = (s+2)/(s+1) → A=-1, B=1, C=1, D=1 (from TF biproper realization)
        constexpr TransferFunction<2, 2> tf{.num = {1.0, 2.0}, .den = {1.0, 1.0}};
        constexpr auto                   ss = tf.to_state_space().value();
        constexpr auto                   art = to_zpk(ss);
        static_assert(art.success);
        CHECK(art.n_zeros == 1);
        CHECK(art.gain == doctest::Approx(1.0));
        CHECK(art.poles[0].real() == doctest::Approx(-1.0));
        CHECK(art.zeros[0].real() == doctest::Approx(-2.0));

        auto zpk_opt = art.as_zpk<1>();
        REQUIRE(zpk_opt.has_value());
        auto dc = zpk_opt->dcgain();
        REQUIRE(dc.has_value());
        CHECK(*dc == doctest::Approx(2.0));
    }

    TEST_CASE("SS strictly proper → ZPK (first order)") {
        constexpr TransferFunction<1, 2> tf{.num = {1.0}, .den = {1.0, 1.0}};
        constexpr auto                   ss = tf.to_state_space().value();
        auto                             art = to_zpk(ss);
        CHECK(art.success);
        CHECK(art.n_zeros == 0);
        CHECK(art.poles[0].real() == doctest::Approx(-1.0));
        CHECK(art.gain == doctest::Approx(1.0));
    }

    TEST_CASE("SS → TF Leverrier matches known plant") {
        // Double integrator-like: A = [0 1; 0 -1], B = [0;1], C = [1 0], D = 0
        // G(s) = 1 / (s(s+1)) = 1/(s²+s)
        constexpr StateSpace sys{
            .A = Matrix{{0.0, 1.0}, {0.0, -1.0}},
            .B = Matrix{{0.0}, {1.0}},
            .C = Matrix{{1.0, 0.0}},
            .D = Matrix{{0.0}},
        };
        auto tf = to_transfer_function(sys);
        CHECK(tf.den[0] == doctest::Approx(1.0));
        CHECK(tf.den[1] == doctest::Approx(1.0));
        CHECK(tf.den[2] == doctest::Approx(0.0).epsilon(1e-10));
        CHECK(tf.num[0] == doctest::Approx(0.0).epsilon(1e-10));
        // num should be 1 (constant) → {0, 0, 1}
        CHECK(tf.num[2] == doctest::Approx(1.0));
        CHECK(tf.num[1] == doctest::Approx(0.0).epsilon(1e-10));

        auto art = to_zpk(sys);
        CHECK(art.success);
        CHECK(art.n_zeros == 0);
        CHECK(art.gain == doctest::Approx(1.0));
        damp::array<damp::complex<double>, 2> expect{
            damp::complex<double>{0.0, 0.0},
            damp::complex<double>{-1.0, 0.0}
        };
        CHECK(roots_match(art.poles, expect, 1e-8));
    }

    TEST_CASE("dcgain_discrete at z=1") {
        // H(z) = 0.5 (z+1)/(z-0.5) → H(1) = 0.5 * 2 / 0.5 = 2
        ZPK  hz{.zeros = {-1.0}, .poles = {0.5}, .gain = 0.5};
        auto dc = hz.dcgain_discrete();
        REQUIRE(dc.has_value());
        CHECK(*dc == doctest::Approx(2.0));
    }

    TEST_CASE("constexpr smoke ZPK round-trip") {
        constexpr TransferFunction<2, 2> tf{.num = {1.0, 3.0}, .den = {1.0, 5.0}};
        constexpr auto                   art = to_zpk(tf);
        static_assert(art.success);
        constexpr auto tf2 = art.zpk.to_transfer_function();
        static_assert(tf2.num[0] == 1.0);
        constexpr auto dc = art.zpk.dcgain();
        static_assert(dc.has_value());
        CHECK(*dc == doctest::Approx(3.0 / 5.0));
    }

    TEST_CASE("zero leading num fails TF→ZPK") {
        TransferFunction<2, 2, double> bad{.num = {0.0, 1.0}, .den = {1.0, 1.0}};
        auto                           art = to_zpk(bad);
        CHECK_FALSE(art.success);
    }

    TEST_CASE("SS→ZPK keeps a finite zero of a small-gain plant") {
        // G = 1e-14 (s + 2)/((s + 1)(s + 3))
        const StateSpace sys{
            .A = {{0.0, 1.0}, {-3.0, -4.0}},
            .B = {{0.0}, {1.0}},
            .C = {{2e-14, 1e-14}},
        };
        const auto z = to_zpk(sys);
        REQUIRE(z.success);
        REQUIRE(z.n_zeros == 1);
        CHECK(z.zeros[0].real() == doctest::Approx(-2.0));
        CHECK(z.gain == doctest::Approx(1e-14));
    }

    TEST_CASE("ZPK dcgain is defined for a slow but nonzero pole") {
        // H = 1/(s + 1e-13): DC gain 1e13
        const ZPK  sys{.poles = {-1e-13}, .gain = 1.0};
        const auto dc = sys.dcgain();
        REQUIRE(dc.has_value());
        CHECK(*dc == doctest::Approx(1e13));
    }

    TEST_CASE("design::minreal on a ZPK is relative to the root magnitude") {
        // A right-half-plane zero must not cancel a left-half-plane pole just
        // because both are near the origin.
        const ZPK<1, 1> near_origin{
            .zeros = {damp::complex<double>{1e-13, 0.0}},
            .poles = {damp::complex<double>{-1e-13, 0.0}},
        };
        CHECK(design::minreal(near_origin).n_cancelled == 0);
        // Identical to 12 digits at 1 MHz-scale: a numerical common factor.
        const ZPK<1, 1> fast{
            .zeros = {damp::complex<double>{-1e6 * (1.0 + 1e-12), 0.0}},
            .poles = {damp::complex<double>{-1e6, 0.0}},
        };
        CHECK(design::minreal(fast).n_cancelled == 1);
        // The roundoff floor scales with the fastest root, but stays far below a 20% gap between
        // two slow roots in float.
        const ZPK<1, 2, float> slow_pair{
            .zeros = {damp::complex<float>{-1.0F, 0.0F}},
            .poles = {damp::complex<float>{-1.2F, 0.0F}, damp::complex<float>{-1e4F, 0.0F}},
        };
        CHECK(design::minreal(slow_pair).n_cancelled == 0);
    }

    TEST_CASE("design::minreal cancels a computed common factor at the origin") {
        //! 1/(s + 1) with an unobservable integrator, in coordinates rotated by 30°: the zero of
        //! the common factor s comes out at roundoff level, not at 0.
        const double       c = damp::cos(damp::numbers::pi_v<double> / 6.0);
        const double       s = damp::sin(damp::numbers::pi_v<double> / 6.0);
        const Matrix<2, 2> R{{c, -s}, {s, c}};
        const Matrix       J{{0.0, 0.0}, {0.0, -1.0}};
        const StateSpace   sys{.A = R * J * R.transpose(), .B = R * Matrix{{1.0}, {1.0}}, .C = Matrix{{0.0, 1.0}} * R.transpose()};
        const auto         factors = to_zpk(sys).as_zpk<1>();
        REQUIRE(factors.has_value());
        const auto cancelled = design::minreal(*factors);
        CHECK(cancelled.n_cancelled == 1);
        CHECK(damp::abs(cancelled.zpk.poles[0] - damp::complex<double>{-1.0, 0.0}) <= 1e-12);
    }

    TEST_CASE("design::minreal cancels a double common factor with a tolerance above its spread") {
        //! (s+1)²/((s+1)²(s+2)): the double pole comes out split by about √ε.
        const auto art = to_zpk(TransferFunction<3, 4>{.num = {1.0, 2.0, 1.0}, .den = {1.0, 4.0, 5.0, 2.0}});
        REQUIRE(art.success);
        CHECK(design::minreal(art.zpk, damp::cbrt(std::numeric_limits<double>::epsilon())).n_cancelled == 2);
    }

    TEST_CASE("to_zpk refuses a constant denominator of zero") {
        CHECK_FALSE(to_zpk(TransferFunction<1, 1>{.num = {1.0}, .den = {0.0}}).success);
        CHECK(to_zpk(TransferFunction<1, 1>{.num = {0.0}, .den = {1.0}}).success); // G = 0 is a model
    }

    TEST_CASE("SS → TF keeps its digits when the poles spread over five decades, in double and float") {
        //! A = diag(−0.1, −1, …, −1e4), B = C = 1: den = ∏(s + pᵢ), num = Σᵢ ∏_{j≠i}(s + pⱼ), sums of
        //! positive terms that the oracle forms without cancellation.
        constexpr damp::array<double, 6> p{0.1, 1.0, 10.0, 100.0, 1e3, 1e4};
        damp::array<double, 7>           den{1.0};
        damp::array<double, 7>           num{};
        for (size_t i = 0; i < 6; ++i) {
            for (size_t k = i + 1; k > 0; --k) {
                den[k] += p[i] * den[k - 1];
            }
            damp::array<double, 6> q{1.0};
            size_t                 degree = 0;
            for (size_t j = 0; j < 6; ++j) {
                if (j != i) {
                    for (size_t k = degree + 1; k > 0; --k) {
                        q[k] += p[j] * q[k - 1];
                    }
                    ++degree;
                }
            }
            for (size_t k = 0; k < 6; ++k) {
                num[k + 1] += q[k];
            }
        }
        const auto check = [&]<typename T>(T den_tol, T num_tol) {
            StateSpace<6, 1, 1, T> sys{};
            for (size_t i = 0; i < 6; ++i) {
                sys.A(i, i) = static_cast<T>(-p[i]);
                sys.B(i, 0) = T{1};
                sys.C(0, i) = T{1};
            }
            const auto tf = to_transfer_function(sys);
            CHECK(tf.num[0] == T{0});
            for (size_t k = 0; k < 7; ++k) {
                CHECK(static_cast<double>(tf.den[k]) == doctest::Approx(den[k]).epsilon(static_cast<double>(den_tol)));
                if (k > 0) {
                    CHECK(static_cast<double>(tf.num[k]) == doctest::Approx(num[k]).epsilon(static_cast<double>(num_tol)));
                }
            }
        };
        check(1e-13, 1e-11);
        check(1e-6F, 4e-3F); // about 1e-3, and 1.2e-3 on one build (#841): some 1e4 eps, as in double, for poles 1e5 apart
    }

    TEST_CASE("SS → TF keeps a Tustin PI + lead's integral gain in float") {
        //! C(s) = (s + 300)(s + 3000)/(s(s + 2e4)) at 20 kHz. Its Tustin realization has B ~ 1e-9 and
        //! C ~ 1e6, where the float transmission zeros move by percents; num(1) = Σ num carries the
        //! integral gain, about +1.5e-3, and a numerator from those zeros flips its sign.
        const TransferFunction<3, 3, float> pi_lead{.num = {1.0F, 3.3e3F, 9.0e5F}, .den = {1.0F, 2.0e4F, 0.0F}};
        const auto                          realization = pi_lead.to_state_space();
        REQUIRE(realization.has_value());
        const auto sys = discretize(*realization, 5e-5F, DiscretizationMethod::Tustin);
        REQUIRE(sys);
        const auto tf = to_transfer_function(*sys);
        const auto ref = to_transfer_function(sys->as<double>()); // the same float model, in double
        double     num_at_1 = 0.0;
        double     ref_at_1 = 0.0;
        for (size_t k = 0; k < 3; ++k) {
            CHECK(static_cast<double>(tf.num[k]) == doctest::Approx(ref.num[k]).epsilon(1e-5));
            CHECK(static_cast<double>(tf.den[k]) == doctest::Approx(ref.den[k]).epsilon(1e-5));
            num_at_1 += static_cast<double>(tf.num[k]);
            ref_at_1 += ref.num[k];
        }
        CHECK(ref_at_1 == doctest::Approx(1.5e-3).epsilon(1e-2));
        CHECK(num_at_1 / ref_at_1 == doctest::Approx(1.0).epsilon(1e-3));
    }
}
