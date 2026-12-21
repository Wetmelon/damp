// expect-error: A MeasurementFilter is a linear filter of one reading
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A MeasurementFilter on a quadrature generator, whose model has two outputs
// (design/measurement_filter.hpp, filters_reading).
#include "plants.hpp"

#ifdef FIXED
constexpr design::MeasurementFilter kFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)};
#else
constexpr design::MeasurementFilter kFilter{design::sogi({.frequency = 5.0}, kTs).sys};
#endif
