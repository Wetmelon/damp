// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// How a field with one entry per input, state, or output is written, on every option type that has
// one (design/detail/field.hpp): a bare number, one entry in braces, several, and a field skipped,
// each by its type and its values (#588).

#include <cstddef>
#include <type_traits>

#include "damp/control.hpp"
#include "doctest.h"

// A float end beside a double one converts to it: what the warning is for, and here what is tested.
#pragma GCC diagnostic ignored "-Wdouble-promotion"

using namespace damp;
using design::detail::limit_box;

namespace {

template<typename Want, typename Got>
constexpr bool is_type(const Got&) {
    return std::is_same_v<Want, Got>;
}

/** The box of a limit option of N entries is [lo, hi] on each, in double. */
template<size_t N, typename Limits>
constexpr bool bounds(const Limits& given, const ColVec<N>& lo, const ColVec<N>& hi) {
    const Bounds<N> box = limit_box<N, double>(given.lower, given.upper);
    return box.lower == lo && box.upper == hi;
}

constexpr double kMax = damp::numeric_limits<double>::max(); // an end left out

/** A value the compiler does not see, as one read at start-up. */
template<typename T>
T handed_over(T value) {
    volatile T held = value;
    return held;
}

constexpr double kFloor = -24.0; // an end named outside a template (llvm/llvm-project#114870)

// Every spelling of a limit's two ends. A macro, as a template template parameter deduces no arguments.
#define LIMIT_SPELLINGS(Limits)                                                                                                                      \
    /* a bare number */                                                                                                                              \
    static_assert(is_type<Limits<1>>(Limits{.upper = 24.0}) && bounds<1>(Limits{.upper = 24.0}, -kMax, 24.0));                                       \
    static_assert(is_type<Limits<1>>(Limits{.lower = -24.0}) && bounds<1>(Limits{.lower = -24.0}, -24.0, kMax));                                     \
    static_assert(is_type<Limits<1>>(Limits{.lower = -24.0, .upper = 24.0}));                                                                        \
    static_assert(bounds<1>(Limits{.lower = -24.0, .upper = 24.0}, -24.0, 24.0));                                                                    \
    static_assert(is_type<Limits<1, float>>(Limits{.lower = -2.0f, .upper = 2.0f}));                                                                 \
    static_assert(bounds<1>(Limits{.lower = -2.0f, .upper = 2.0f}, -2.0, 2.0));                                                                      \
    static_assert(is_type<Limits<1>>(Limits{.lower = 0, .upper = 1.5}) && bounds<1>(Limits{.lower = 0, .upper = 1.5}, 0.0, 1.5));                    \
    static_assert(is_type<Limits<1>>(Limits{.lower = 0.5f, .upper = 1e300}) && bounds<1>(Limits{.lower = 0.5f, .upper = 1e300}, 0.5, 1e300));        \
    static_assert(bounds<1>(Limits<1>{.upper = 24.0}, -kMax, 24.0));                                                                                 \
    /* one entry in braces, and beside a number */                                                                                                   \
    static_assert(is_type<Limits<1>>(Limits{.upper = {24.0}}) && bounds<1>(Limits{.upper = {24.0}}, -kMax, 24.0));                                   \
    static_assert(is_type<Limits<1>>(Limits{.lower = {-24.0}}) && bounds<1>(Limits{.lower = {-24.0}}, -24.0, kMax));                                 \
    static_assert(is_type<Limits<1>>(Limits{.lower = {-1.0}, .upper = {2.0}}) && bounds<1>(Limits{.lower = {-1.0}, .upper = {2.0}}, -1.0, 2.0));     \
    static_assert(is_type<Limits<1>>(Limits{.lower = -1.0, .upper = {2.0}}) && bounds<1>(Limits{.lower = -1.0, .upper = {2.0}}, -1.0, 2.0));         \
    static_assert(is_type<Limits<1>>(Limits{.lower = {-1.0}, .upper = 2.0}) && bounds<1>(Limits{.lower = {-1.0}, .upper = 2.0}, -1.0, 2.0));         \
    static_assert(is_type<Limits<1>>(Limits{.lower = {0}, .upper = {1.5}}) && bounds<1>(Limits{.lower = {0}, .upper = {1.5}}, 0.0, 1.5));            \
    static_assert(is_type<Limits<1, int>>(Limits{.lower = {0}, .upper = {40}}) && bounds<1>(Limits{.lower = {0}, .upper = {40}}, 0.0, 40.0));        \
    /* several */                                                                                                                                    \
    static_assert(is_type<Limits<2>>(Limits{.lower = {-1.0, -2.0}, .upper = {1.0, 2.0}}));                                                           \
    static_assert(bounds<2>(Limits{.lower = {-1.0, -2.0}, .upper = {1.0, 2.0}}, {-1.0, -2.0}, {1.0, 2.0}));                                          \
    static_assert(is_type<Limits<2, float>>(Limits{.upper = {1.0f, 2.0f}}) && bounds<2>(Limits{.upper = {1.0f, 2.0f}}, {-kMax, -kMax}, {1.0, 2.0})); \
    static_assert(is_type<Limits<3>>(Limits{.lower = {0.0, -1.0, -2.0}}));                                                                           \
    static_assert(bounds<3>(Limits{.lower = {0.0, -1.0, -2.0}}, {0.0, -1.0, -2.0}, {kMax, kMax, kMax}));                                             \
    /* by name alone */                                                                                                                              \
    static_assert(std::is_same_v<decltype(Limits<1>{}.named), design::detail::NamedEnds<double>>);                                                   \
    static_assert(sizeof(Limits<2, float>) == 4 * sizeof(float));                                                                                    \
    /* none, and a copy */                                                                                                                           \
    static_assert(is_type<Limits<1>>(Limits{}) && bounds<1>(Limits{}, -kMax, kMax));                                                                 \
    static_assert(is_type<Limits<1>>(Limits{Limits{.upper = 24.0}}) && bounds<1>(Limits{Limits{.upper = 24.0}}, -kMax, 24.0));                       \
    /* at run time */                                                                                                                                \
    {                                                                                                                                                \
        const float  f = handed_over(2.5f);                                                                                                          \
        const double d = handed_over(3.5);                                                                                                           \
        const int    n = handed_over(7);                                                                                                             \
        const auto   numbers = Limits{.lower = -f, .upper = f};                                                                                      \
        const auto   listed = Limits{.lower = {-f}, .upper = {f}};                                                                                   \
        CHECK(is_type<Limits<1, float>>(numbers));                                                                                                   \
        CHECK(is_type<Limits<1, float>>(listed));                                                                                                    \
        CHECK(bounds<1>(numbers, -2.5, 2.5));                                                                                                        \
        CHECK(bounds<1>(listed, -2.5, 2.5));                                                                                                         \
        CHECK(bounds<1>(Limits{.lower = f, .upper = d}, 2.5, 3.5));                                                                                  \
        CHECK(bounds<1>(Limits{.lower = 0, .upper = n}, 0.0, 7.0));                                                                                  \
        CHECK(bounds<1>(Limits{.lower = {0}, .upper = {n}}, 0.0, 7.0));                                                                              \
        CHECK(bounds<1>(Limits{.upper = d}, -kMax, 3.5));                                                                                            \
        CHECK(bounds<2>(Limits{.upper = {d, d}}, {-kMax, -kMax}, {3.5, 3.5}));                                                                       \
    }

// The same of a limit on a list of indices, whose count comes from the list.
#define LISTED_SPELLINGS(Limits, indices)                                                                                                                           \
    static_assert(is_type<Limits<1>>(Limits{.indices = {2}, .upper = 0.5}) && Limits{.indices = {2}, .upper = 0.5}.indices[0] == 2);                                \
    static_assert(Limits{.indices = {2}, .upper = 0.5}.upper(0) == 0.5 && Limits{.indices = {2}, .upper = 0.5}.lower(0) == -kMax);                                  \
    static_assert(Limits{.indices = {2}, .lower = -0.5}.lower(0) == -0.5 && Limits{.indices = {2}, .lower = -0.5}.upper(0) == kMax);                                \
    static_assert(Limits{.indices = {2}, .lower = -0.5, .upper = {0.5}}.lower(0) == -0.5 && Limits{.indices = {2}, .lower = -0.5, .upper = {0.5}}.upper(0) == 0.5); \
    static_assert(Limits{.indices = {2}, .upper = {0.5}}.upper(0) == 0.5 && Limits{.indices = {2}, .upper = {0.5}}.lower(0) == -kMax);                              \
    static_assert(is_type<Limits<2>>(Limits{.indices = {1, 2}, .lower = {-0.4, -0.3}, .upper = {0.4, 0.3}}));                                                       \
    static_assert(Limits{.indices = {1, 2}, .lower = {-0.4, -0.3}, .upper = {0.4, 0.3}}.upper(1) == 0.3);                                                           \
    static_assert(is_type<Limits<4>>(Limits{.indices = {0, 1, 2, 3}, .upper = {0.1, 0.2, 0.3, 0.4}}));                                                              \
    static_assert(is_type<Limits<1, float>>(Limits{.indices = {2}, .lower = -0.5f, .upper = 0.5f}));                                                                \
    static_assert(is_type<Limits<2, float>>(Limits{.indices = {1, 2}, .upper = ColVec{0.4f, 0.3f}}));                                                               \
    static_assert(is_type<Limits<1>>(Limits{.indices = {2}, .upper = 1, .softness = {.upper = 0.0}}));                                                              \
    static_assert(Limits{.indices = {2}, .upper = 1, .softness = {.upper = 0.0}}.softness.upper(0) == 0.0);                                                         \
    static_assert(Limits{.indices = {2}, .upper = 1, .softness = {.upper = 0.0}}.softness.lower(0) == 1.0);                                                         \
    static_assert(is_type<Limits<1, float>>(Limits{.indices = {2}, .softness = design::Softness<1, float>{.lower = 2.0f}}));                                        \
    static_assert(Limits{.indices = {2}, .softness = design::Softness<1, float>{.lower = 2.0f}}.softness.lower(0) == 2.0f);                                         \
    static_assert(is_type<Limits<1>>(Limits{.indices = {2}}) && Limits{.indices = {2}}.upper(0) == kMax);                                                           \
    {                                                                                                                                                               \
        const float f = handed_over(2.5f);                                                                                                                          \
        const auto  given = Limits{.indices = {2}, .lower = -f, .upper = f};                                                                                        \
        CHECK(is_type<Limits<1, float>>(given));                                                                                                                    \
        CHECK(given.lower(0) == -2.5f);                                                                                                                             \
        CHECK(given.upper(0) == 2.5f);                                                                                                                              \
    }

// A field skipped with no `{}` in its place compiles nowhere: a guide would read it by position.
template<typename T>
constexpr bool skips_u = requires(T v) { design::OperatingPoint{.x = v, .y = v}; };
template<typename T>
constexpr bool skips_x = requires(T v) { design::OperatingPoint{.u = v, .y = v}; };
template<typename T>
constexpr bool skips_to_y = requires(T v) { design::OperatingPoint{.y = v}; };
template<typename T>
constexpr bool skips_drift = requires(T v) { design::RestTolerance{.output = v}; };
template<typename T>
constexpr bool with_all = requires(T v) { design::OperatingPoint{.x = v, .u = v, .y = v}; };

/** A list of two is no field of one entry, nor a number one of two. */
template<typename T>
constexpr bool number_beside_two = requires(T v) { design::ActuatorLimits{.lower = {v, v}, .upper = v}; } || requires(T v) { design::ActuatorLimits{.lower = v, .upper = {v, v}}; };
template<typename T>
constexpr bool number_on_two_listed = requires(T v) { design::StateLimits{.states = {0, 1}, .upper = v}; };

// Inside a function template, where clang deduces nothing from some constants by field name.
template<size_t N>
constexpr bool deduced_in_template() {
    return is_type<design::ActuatorLimits<1>>(design::ActuatorLimits{.lower = kFloor, .upper = 24.0}) //
        && bounds<1>(design::ActuatorLimits{.upper = 24.0}, -kMax, 24.0)                              //
        && is_type<design::OutputLimits<1>>(design::OutputLimits{.outputs = {0}, .lower = kFloor})    //
        && design::StateLimits{.states = {2}, .lower = kFloor}.lower(0) == kFloor                     //
        && is_type<design::OperatingPoint<2, 1, 1>>(design::OperatingPoint{.x = {1.0, 0.0}, .u = kFloor, .y = 1.0})
        && is_type<design::RestTolerance<1, 1>>(design::RestTolerance{.drift = 1e-6, .output = 1e-3}) && N == 0;
}

constexpr double kTs = 0.01;

constexpr StateSpace kMotor{.A = Matrix{{0.0, 1.0}, {0.0, -20.0}}, .B = Matrix{{0.0}, {200.0}}, .C = Matrix{{1.0, 0.0}}};

} // namespace

TEST_SUITE("Option fields") {
    TEST_CASE("a limit's end is a number or a list, on every limit option") {
        using namespace design;
        LIMIT_SPELLINGS(ActuatorLimits)
        LIMIT_SPELLINGS(ActuatorRateLimits)
        LIMIT_SPELLINGS(IntegralLimits)
        LIMIT_SPELLINGS(DisturbanceLimits)
        LIMIT_SPELLINGS(ParameterLimits)
        LIMIT_SPELLINGS(OptimumLimits)
        LISTED_SPELLINGS(OutputLimits, outputs)
        LISTED_SPELLINGS(StateLimits, states)
        static_assert(sizeof(design::detail::NamedEnds<float>) == 0); // an empty class's 1 makes g++ for Arm print a note at every box passed
        static_assert(std::is_same_v<decltype(FrequencyLimits<>{}.named), design::detail::NamedEnds<double>> && sizeof(FrequencyLimits<float>) == 2 * sizeof(float));
        static_assert(is_type<FrequencyLimits<float>>(FrequencyLimits{.upper = 65.0f}) && FrequencyLimits{.lower = 45.0, .upper = 65.0}.upper == 65.0);
        static_assert(!number_beside_two<double> && !number_on_two_listed<double>);
        static_assert(deduced_in_template<0>());
    }

    TEST_CASE("an operating point's fields, each a number, a list, a ColVec, or skipped with {}") {
        using design::OperatingPoint;
        // sizes equal: one state, one input, one output, so that nothing but position tells them apart
        constexpr OperatingPoint one{.x = 1.0, .u = 2.0, .y = 3.0};
        static_assert(is_type<OperatingPoint<1, 1, 1>>(one) && one.x(0) == 1.0 && one.u(0) == 2.0 && one.y(0) == 3.0);
        constexpr OperatingPoint no_u{.x = 1.0, .u = {}, .y = 3.0};
        static_assert(is_type<OperatingPoint<1, 0, 1>>(no_u) && no_u.x(0) == 1.0 && no_u.y(0) == 3.0);
        constexpr OperatingPoint no_x{.x = {}, .u = 2.0, .y = 3.0};
        static_assert(is_type<OperatingPoint<0, 1, 1>>(no_x) && no_x.u(0) == 2.0 && no_x.y(0) == 3.0);
        constexpr OperatingPoint only_y{.x = {}, .u = {}, .y = 3.0};
        static_assert(is_type<OperatingPoint<0, 0, 1>>(only_y) && only_y.y(0) == 3.0);
        constexpr OperatingPoint only_u{.x = {}, .u = 2.0};
        static_assert(is_type<OperatingPoint<0, 1, 0>>(only_u) && only_u.u(0) == 2.0);
        constexpr OperatingPoint only_x{.x = 1.0};
        static_assert(is_type<OperatingPoint<1, 0, 0>>(only_x) && only_x.x(0) == 1.0);
        // sizes that differ, a list beside numbers in each place
        constexpr OperatingPoint list_x{.x = {1.0, 4.0}, .u = 2.0, .y = 3.0};
        static_assert(is_type<OperatingPoint<2, 1, 1>>(list_x) && list_x.x(1) == 4.0 && list_x.u(0) == 2.0 && list_x.y(0) == 3.0);
        constexpr OperatingPoint list_u{.x = 1.0, .u = {2.0, 5.0}, .y = 3.0};
        static_assert(is_type<OperatingPoint<1, 2, 1>>(list_u) && list_u.x(0) == 1.0 && list_u.u(1) == 5.0 && list_u.y(0) == 3.0);
        constexpr OperatingPoint list_y{.x = 1.0, .u = 2.0, .y = {3.0, 6.0}};
        static_assert(is_type<OperatingPoint<1, 1, 2>>(list_y) && list_y.x(0) == 1.0 && list_y.u(0) == 2.0 && list_y.y(1) == 6.0);
        constexpr OperatingPoint number_u{.x = {1.0, 4.0}, .u = 2.0, .y = {3.0, 6.0, 7.0}};
        static_assert(is_type<OperatingPoint<2, 1, 3>>(number_u) && number_u.x(1) == 4.0 && number_u.u(0) == 2.0 && number_u.y(2) == 7.0);
        constexpr OperatingPoint list_no_u{.x = {1.0, 4.0}, .u = {}, .y = 3.0};
        static_assert(is_type<OperatingPoint<2, 0, 1>>(list_no_u) && list_no_u.x(1) == 4.0 && list_no_u.y(0) == 3.0);
        constexpr OperatingPoint list_no_x{.x = {}, .u = {2.0, 5.0}, .y = 3.0};
        static_assert(is_type<OperatingPoint<0, 2, 1>>(list_no_x) && list_no_x.u(1) == 5.0 && list_no_x.y(0) == 3.0);
        constexpr OperatingPoint lists{.x = {1.0, 4.0}, .u = {2.0}, .y = {3.0}};
        static_assert(is_type<OperatingPoint<2, 1, 1>>(lists) && lists.x(1) == 4.0 && lists.u(0) == 2.0 && lists.y(0) == 3.0);
        constexpr OperatingPoint column{.x = ColVec{1.0, 4.0}, .u = 2.0, .y = {3.0}};
        static_assert(is_type<OperatingPoint<2, 1, 1>>(column) && column.x(1) == 4.0 && column.u(0) == 2.0 && column.y(0) == 3.0);
        // the first field given gives the scalar, double for an integer
        static_assert(is_type<OperatingPoint<1, 1, 0, float>>(OperatingPoint{.x = 1.0f, .u = 2.0}));
        static_assert(is_type<OperatingPoint<0, 1, 1, float>>(OperatingPoint{.x = {}, .u = 1.0f, .y = {2.0}}));
        static_assert(is_type<OperatingPoint<1, 1, 0>>(OperatingPoint{.x = 1, .u = 2.0f}));
        // skipped with nothing in its place
        static_assert(with_all<double> && !skips_u<double> && !skips_x<double> && !skips_to_y<double>);
        static_assert(with_all<ColVec<2>> && !skips_u<ColVec<2>> && !skips_x<ColVec<2>> && !skips_to_y<ColVec<2>>);

        const float x = handed_over(1.5f);
        const float u = handed_over(2.5f);
        const auto  at = OperatingPoint{.x = x, .u = {}, .y = u};
        CHECK(is_type<OperatingPoint<1, 0, 1, float>>(at));
        CHECK(at.x(0) == 1.5f);
        CHECK(at.y(0) == 2.5f);
    }

    TEST_CASE("a rest tolerance, an initial estimate, a state derivative, and an initial covariance take a number") {
        using design::RestTolerance;
        constexpr RestTolerance both{.drift = 1e-6, .output = 1e-3};
        static_assert(is_type<RestTolerance<1, 1>>(both) && both.drift(0) == 1e-6 && both.output(0) == 1e-3);
        constexpr RestTolerance drift{.drift = 1e-6};
        static_assert(is_type<RestTolerance<1, 0>>(drift) && drift.drift(0) == 1e-6);
        constexpr RestTolerance output{.drift = {}, .output = 1e-3};
        static_assert(is_type<RestTolerance<0, 1>>(output) && output.output(0) == 1e-3);
        constexpr RestTolerance mixed{.drift = {1e-6, 1e-5}, .output = 1e-3f};
        static_assert(is_type<RestTolerance<2, 1>>(mixed) && mixed.drift(1) == 1e-5 && mixed.output(0) == double{1e-3f});
        static_assert(!skips_drift<double> && !skips_drift<ColVec<2>>);

        constexpr auto one = [](const auto& given, double value) { return given.values[0] == value; };
        static_assert(is_type<design::InitialEstimate<1>>(design::InitialEstimate{.values = 1.25}) && one(design::InitialEstimate{.values = 1.25}, 1.25));
        static_assert(one(design::InitialEstimate{1.25}, 1.25) && one(design::InitialEstimate{{1.25}}, 1.25) && one(design::InitialEstimate{.values = {1.25}}, 1.25));
        static_assert(one(design::InitialEstimate{}, 0.0));
        static_assert(is_type<design::InitialEstimate<2>>(design::InitialEstimate{1.25, -0.5}) && design::InitialEstimate{.values = {1.25, -0.5}}.values[1] == -0.5);
        constexpr ColVec                  x0{1.25f, -0.5f};
        constexpr design::InitialEstimate from{x0}; // a column in hand: its size, its scalar
        static_assert(from.parameters == 2 && from.values[1] == -0.5f && is_type<design::InitialEstimate<2, float, ColVec<2, float>>>(from));
        static_assert(design::InitialEstimate{.values = x0}.values[0] == 1.25f && design::InitialEstimate{Matrix{{1.0}, {2.0}, {3.0}}}.parameters == 3);
        static_assert(is_type<design::StateDerivative<1, float>>(design::StateDerivative{.values = 1.25f}) && one(design::StateDerivative{.values = 1.25f}, 1.25));
        static_assert(one(design::StateDerivative{1.25}, 1.25) && design::StateDerivative{{0.0, 1.5}}.values[1] == 1.5);

        static_assert(is_type<design::InitialCovariance<1>>(design::InitialCovariance{.P0 = 2.0}) && design::InitialCovariance{.P0 = 2.0}.P0(0, 0) == 2.0);
        static_assert(is_type<design::InitialCovariance<1>>(design::InitialCovariance{.P0 = 2}));
        static_assert(is_type<design::InitialCovariance<2, float>>(design::InitialCovariance{.P0 = diag(2.0f, 3.0f)}));
    }

    TEST_CASE("a design reads a number as the list of one it stands for") {
        const auto same_box = [](const auto& a, const auto& b) { return a.lower == b.lower && a.upper == b.upper && a.valid(); };

        const design::FOPDT model{.K = 2.0, .L = 0.05, .tau = 0.8};
        const auto          pid = design::pid(model, kTs, design::SIMC{}, design::ActuatorLimits{.lower = -24, .upper = 24.0}, design::ActuatorRateLimits{.upper = 5.0});
        const auto          pid_list = design::pid(model, kTs, design::SIMC{}, design::ActuatorLimits{.lower = {-24.0}, .upper = {24.0}}, design::ActuatorRateLimits{.upper = {5.0}});
        REQUIRE(pid.success);
        CHECK(same_box(pid.limits.actuator, pid_list.limits.actuator));
        CHECK(same_box(pid.limits.actuator_rate, pid_list.limits.actuator_rate));
        CHECK(pid.limits.actuator_rate.lower(0) == -kMax);
        CHECK(pid.limits.actuator_rate.upper(0) == 5.0);

        const design::LQRCost     cost{.Q = diag(10.0, 1.0), .R = 0.1};
        const design::KalmanNoise noise{.Q = diag(1.0, 1.0), .R = 1e-4};
        const auto                lqg = design::state_feedback(
            kMotor, kTs, cost, noise, design::InputDisturbance{.walk = 1.0}, design::DisturbanceLimits{.lower = -2.0, .upper = 2.0},
            design::OperatingPoint{.x = {1.0, 0.0}, .u = 2.0, .y = 1.0}
        );
        REQUIRE(lqg.success);
        CHECK(lqg.limits.disturbance.lower(0) == -2.0);
        CHECK(lqg.limits.disturbance.upper(0) == 2.0);
        CHECK(lqg.operating_point.x(0) == 1.0);
        CHECK(lqg.operating_point.u(0) == 2.0);
        CHECK(lqg.operating_point.y(0) == 1.0);

        const auto mpc = design::mpc<8, 2>(
            kMotor, kTs, design::MPCCost{.Qy = {}, .Rdu = 0.1}, design::ActuatorLimits{.upper = 24.0}, design::OutputLimits{.outputs = {0}, .upper = 1.02},
            design::StateLimits{.states = {1}, .lower = -30.0}
        );
        REQUIRE(mpc.success);
        const auto& limits = mpc.mpc.constraints.limits;
        CHECK(limits.actuator.upper(0) == 24.0);
        CHECK(limits.actuator.lower(0) == -kMax);
        CHECK(limits.output.upper(0) == 1.02);
        CHECK(limits.output.lower(0) == -kMax);
        CHECK(limits.state.lower(0) == -30.0);
        CHECK(limits.state.upper(0) == kMax);

        const auto rls = design::rls<1>({.memory = 1.0}, kTs, design::ParameterLimits{.lower = 0.5}, design::InitialEstimate{.values = 0.75});
        REQUIRE(rls.success);
        CHECK(rls.limits.parameters.lower(0) == 0.5);
        CHECK(rls.limits.parameters.upper(0) == kMax);
        CHECK(rls.theta0(0) == 0.75);

        const auto esc = design::esc({.dither_amplitude = 0.1, .dither_omega = 50.0, .gain = 20.0}, 1e-3, design::OptimumLimits{.lower = 0.2, .upper = 0.8});
        REQUIRE(esc.success);
        CHECK(esc.limits.optimum.lower(0) == 0.2);
        CHECK(esc.limits.optimum.upper(0) == 0.8);
    }
}
