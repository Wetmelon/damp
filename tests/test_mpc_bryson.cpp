// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// BrysonWeights on design::mpc: the design of the MPCCost it stands for, bit for bit, and its refusals.

#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/named_constant.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;

namespace {

template<typename T>
constexpr T kTs = static_cast<T>(0.01);

/** Two coupled lags driven by two inputs, both read, continuous (Ts = 0) or, with a period, as a discrete plant. */
template<typename T>
constexpr StateSpace<2, 2, 2, T> plant(T Ts = T{0}) {
    const Matrix<2, 2, T> A{{T{-2}, T{1}}, {T{0}, T{-3}}};
    const Matrix<2, 2, T> B{{T{4}, T{0}}, {T{0}, T{5}}};
    const Matrix<2, 2, T> C{{T{1}, T{0}}, {T{0}, T{1}}};
    if (Ts > T{0}) {
        return {.A = Matrix<2, 2, T>::identity() + (A * Ts), .B = B * Ts, .C = C, .Ts = Ts};
    }
    return {.A = A, .B = B, .C = C};
}

/** Bryson's rule as a user writes it by hand. */
template<typename T>
constexpr T weight(T x) {
    return T{1} / (x * x);
}

template<typename T>
constexpr T kInf = damp::numeric_limits<T>::infinity();

template<typename T>
constexpr design::BrysonWeights kBryson{
    .y_max = {static_cast<T>(0.02), static_cast<T>(0.3)},
    .u_max = {T{6}, static_cast<T>(1.5)},
    .du_max = {T{50}, static_cast<T>(0.7)},
};
template<typename T>
constexpr design::MPCCost kCost{
    .Qy = diag(weight(static_cast<T>(0.02)), weight(static_cast<T>(0.3))),
    .Rdu = diag(weight(T{50}), weight(static_cast<T>(0.7))),
    .Ru = diag(weight(T{6}), weight(static_cast<T>(1.5))),
};

/** A digest of every number of a design. */
template<typename R>
constexpr uint64_t digest(const R& res) {
    damp::detail::ConstantDigest out{};
    damp::detail::feed_constants(out, res);
    return out.state;
}

/** Two designs of one type, good, and with the same bits in every value: the QP, the filter, the target, and the limits. */
template<typename R>
constexpr bool same(const R& a, const R& b) {
    return a.success && b.success && a.mpc.H == b.mpc.H && a.mpc.P == b.mpc.P && digest(a) == digest(b);
}

/** Every form of design::mpc, on the tolerances and on the MPCCost. */
template<typename T>
constexpr bool every_form_is_the_mpc_cost() {
    constexpr auto kLimits = design::ActuatorLimits<2, T>{.lower = {T{-10}, T{-2}}, .upper = {T{10}, T{2}}};
    constexpr auto kSoft = design::OutputLimits<1, T>{.outputs = {1}, .lower = {T{-1}}, .upper = {T{1}}}; // reads the SlackWeight
    constexpr auto kNoise = design::KalmanNoise<2, 2, T>{.Q = Matrix<2, 2, T>::identity(), .R = Matrix<2, 2, T>::identity()};
    static_assert(same(design::mpc<4, 2>(plant<T>(kTs<T>), kBryson<T>), design::mpc<4, 2>(plant<T>(kTs<T>), kCost<T>)));
    static_assert(same(design::mpc<4, 2>(plant<T>(), kTs<T>, kBryson<T>, kLimits, kSoft, design::SlackWeight{T{3000}}), design::mpc<4, 2>(plant<T>(), kTs<T>, kCost<T>, kLimits, kSoft, design::SlackWeight{T{3000}})));
    static_assert(same(
        design::mpc<4, 2>(plant<T>(kTs<T>), kBryson<T>, kNoise, design::TrackedOutputs{}), design::mpc<4, 2>(plant<T>(kTs<T>), kCost<T>, kNoise, design::TrackedOutputs{})
    ));
    static_assert(same(design::mpc<4, 2>(plant<T>(), kTs<T>, kBryson<T>, kNoise), design::mpc<4, 2>(plant<T>(), kTs<T>, kCost<T>, kNoise)));
    static_assert(same(design::mpc<4, 2>(plant<T>(), kTs<T>, kBryson<T>, design::TerminalCost{}), design::mpc<4, 2>(plant<T>(), kTs<T>, kCost<T>, design::TerminalCost{})));
    return true;
}
static_assert(every_form_is_the_mpc_cost<double>());
static_assert(every_form_is_the_mpc_cost<float>());

/** The tolerances written as literals inside a template, which clang deduces through the braces' counts. */
template<typename T>
constexpr bool deduces_in_a_template() {
    constexpr design::BrysonWeights spec{.y_max = {T{1}, T{2}}, .du_max = {T{3}}};
    return std::is_same_v<decltype(spec), const design::BrysonWeights<0, 0, T, 2, 1>>;
}
static_assert(deduces_in_a_template<double>() && deduces_in_a_template<float>());

/** One type for both designs, whose braces give the count of each list, in a template too: 0 for a list left out. */
template<typename T>
constexpr bool counts_each_list() {
    constexpr design::BrysonWeights all{.y_max = {T{1}, T{2}}, .u_max = {T{3}}, .du_max = {T{4}}};
    constexpr design::BrysonWeights outputs{.y_max = {T{1}}};
    constexpr design::BrysonWeights states{.x_max = {T{1}, T{2}, T{3}}, .u_max = {T{4}, T{5}}};
    static_assert(std::is_same_v<decltype(all), const design::BrysonWeights<0, 1, T, 2, 1>> && std::is_same_v<decltype(outputs), const design::BrysonWeights<0, 0, T, 1>>);
    static_assert(std::is_same_v<decltype(states), const design::BrysonWeights<3, 2, T>>);
    constexpr design::BrysonWeights literals{.y_max = {0.02, 0.3}, .du_max = {50.0}}; // no T in it: clang drops an MPCCost's weight here (#751)
    static_assert(std::is_same_v<decltype(literals), const design::BrysonWeights<0, 0, double, 2, 1>> && literals.y_max[1] == 0.3 && literals.du_max[0] == 50.0);
    return all.y_max[1] == T{2} && all.u_max[0] == T{3} && all.du_max[0] == T{4} && outputs.y_max[0] == T{1} && states.x_max[2] == T{3} && states.u_max[1] == T{5};
}
static_assert(counts_each_list<double>() && counts_each_list<float>());

constexpr auto kRes = design::mpc<4, 2>(plant<double>(), kTs<double>, design::BrysonWeights{.y_max = {0.02, 0.3}, .du_max = {50.0, 0.7}}, design::TrackedOutputs{});

} // namespace

TEST_SUITE("BrysonWeights on design::mpc") {
    TEST_CASE("sizes and scalar deduce from the braces") {
        constexpr auto spec = design::BrysonWeights{.y_max = {0.02f, 0.3f}, .u_max = {6.0f}};
        static_assert(std::is_same_v<decltype(spec), const design::BrysonWeights<0, 1, float, 2>>);
        static_assert(design::detail::mpc_spec::takes<design::BrysonWeights<0, 1, double, 1>>);
        CHECK(spec.y_max[1] == 0.3f);
    }

    TEST_CASE("constexpr design, deployed as a Law") {
        static_assert(kRes.success);
        static constinit Law<kRes, float> law;
        CHECK(law.step(ColVec{0.01f, 0.0f}, ColVec{0.0f, 0.0f})(0) > 0.0f);
    }

    TEST_CASE_TEMPLATE("tolerances known at run time are the MPCCost of 1/x², bit for bit", T, float, double) {
        volatile T from_flash = static_cast<T>(0.02);
        const T    y0 = from_flash;
        const auto bryson = design::BrysonWeights{.y_max = {y0, T{1}}, .u_max = {T{6}, T{3}}, .du_max = {T{50}, T{7}}};
        const auto cost = design::MPCCost{.Qy = diag(weight(y0), T{1}), .Rdu = diag(weight(T{50}), weight(T{7})), .Ru = diag(weight(T{6}), weight(T{3}))};
        CHECK(same(design::mpc<4, 2>(plant<T>(), kTs<T>, bryson), design::mpc<4, 2>(plant<T>(), kTs<T>, cost)));
    }

    TEST_CASE_TEMPLATE("+Inf is no weight, and so is a list left out", T, float, double) {
        const T    inf = runtime_inf<T>();
        const auto design_of = [](const auto& cost) { return design::mpc<4, 2>(plant<T>(), kTs<T>, cost); };
        const auto moves = design_of(design::MPCCost{.Qy = diag(T{4}, T{0.25}), // both outputs: with Ru = 0 the cost must see every steady input
                                                     .Rdu = diag(T{0.25}, T{4}),
                                                     .Ru = Matrix<2, 2, T>{}});
        CHECK(same(design_of(design::BrysonWeights{.y_max = {T{0.5}, T{2}}, .u_max = {inf, inf}, .du_max = {T{2}, T{0.5}}}), moves));
        CHECK(same(design_of(design::BrysonWeights{.y_max = {T{0.5}, T{2}}, .du_max = {T{2}, T{0.5}}}), moves));
        const auto inputs = design_of(design::MPCCost{.Qy = diag(T{4}, T{0}), .Rdu = Matrix<2, 2, T>{}, .Ru = diag(T{0.25}, T{4})});
        CHECK(same(design_of(design::BrysonWeights{.y_max = {T{0.5}, inf}, .u_max = {T{2}, T{0.5}}}), inputs)); // not MPCCost's identity Rdu
        // an input with neither tolerance: the DARE terminal cost refuses it, as the MPCCost's
        CHECK(design_of(design::BrysonWeights{.y_max = {T{0.5}, T{2}}, .du_max = {T{2}, inf}}).status == design::DesignStatus::bad_weights);
        CHECK(design_of(design::MPCCost{.Qy = diag(T{4}, T{0.25}), .Rdu = diag(T{0.25}, T{0})}).status == design::DesignStatus::bad_weights);
    }

    TEST_CASE("tolerances in another scalar are converted as an MPCCost's weights are") {
        const auto spec = design::BrysonWeights{.y_max = {0.02f, 0.3f}, .u_max = {6.0f, 1.5f}, .du_max = {50.0f, 0.7f}};
        const auto cost = design::MPCCost{.Qy = diag(weight(0.02f), weight(0.3f)), .Rdu = diag(weight(50.0f), weight(0.7f)), .Ru = diag(weight(6.0f), weight(1.5f))};
        CHECK(same(design::mpc<4, 2>(plant<double>(), kTs<double>, spec), design::mpc<4, 2>(plant<double>(), kTs<double>, cost)));
    }

    TEST_CASE_TEMPLATE("a tolerance NaN, −Inf, zero, or negative is refused", T, float, double) {
        const T    ok = T{1};
        const auto status_of = [](const auto& cost, const auto&... opts) { return design::mpc<4, 2>(plant<T>(), kTs<T>, cost, opts...).status; };
        REQUIRE(status_of(design::BrysonWeights{.y_max = {ok, ok}, .u_max = {ok, ok}, .du_max = {ok, ok}}) == design::DesignStatus::ok);
        // the last: 1/x² is not finite
        for (const T x : {runtime_nan<T>(), -runtime_inf<T>(), T{0}, static_cast<T>(-0.1), damp::numeric_limits<T>::min()}) {
            CAPTURE(x);
            CHECK(status_of(design::BrysonWeights{.y_max = {ok, x}, .u_max = {ok, ok}, .du_max = {ok, ok}}) == design::DesignStatus::bad_weights);
            CHECK(status_of(design::BrysonWeights{.y_max = {ok, ok}, .u_max = {ok, x}, .du_max = {ok, ok}}) == design::DesignStatus::bad_weights);
            CHECK(status_of(design::BrysonWeights{.y_max = {ok, ok}, .u_max = {ok, ok}, .du_max = {ok, x}}) == design::DesignStatus::bad_weights);
            CHECK(status_of(design::BrysonWeights{.y_max = {ok, ok}, .u_max = {x, ok}, .du_max = {x, ok}}) == design::DesignStatus::bad_weights); // the first entry is not read as left out
        }
        CHECK(design::mpc<4, 2>(plant<T>(kTs<T>), design::BrysonWeights{.y_max = {ok, runtime_nan<T>()}, .du_max = {ok, ok}}).status == design::DesignStatus::bad_weights);
        CHECK(status_of(design::BrysonWeights{.y_max = {ok, ok}, .du_max = {ok, ok}}, design::SlackWeight{T{0}}) == design::DesignStatus::bad_weights);
    }
}
