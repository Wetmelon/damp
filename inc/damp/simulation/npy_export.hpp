// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file npy_export.hpp
 * @brief Writes dense simulation traces as NumPy .npy files (host-only).
 *
 * Dense hybrid / multi-rate runs (resonant tanks, high-rate IMU dumps) should
 * not go to Plotly HTML. Write planar or (N,C) float64 arrays here, or a run whole
 * with trace_export.hpp's `write_npy`; load with `numpy.load` in Python. Optional later: Python Plotly rendering of those files.
 *
 * Format: NumPy 1.0 `.npy` little-endian C-order, dtype float64 only (v0).
 *
 * @note Not part of `control.hpp`. No HDF5/MF4 dependency.
 */

#include <bit>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <ios>
#include <string>
#include <string_view>
#include <vector>

namespace damp::sim {

/**
 * @brief Write a C-order float64 array as a .npy file
 *
 * @param path   Output path (e.g. "buck_trace.npy")
 * @param shape  Dimension sizes (e.g. {N, C} for N samples × C channels)
 * @param data   Row-major (C-order) length = product(shape)
 * @return true on success (false on a shape/size mismatch, I/O error, or a big-endian host)
 */
[[nodiscard]] inline bool write_npy_f64(
    std::string_view                path,
    const std::vector<std::size_t>& shape,
    const std::vector<double>&      data
) {
    // '<f8' is little-endian; the payload is written in host byte order.
    if constexpr (std::endian::native != std::endian::little) {
        return false;
    }
    if (shape.empty()) {
        return false;
    }
    std::size_t n = 1;
    for (std::size_t d : shape) {
        n *= d;
    }
    if (data.size() != n) {
        return false;
    }

    // Header dict, e.g. "{'descr': '<f8', 'fortran_order': False, 'shape': (N, C), }"
    std::string dict = "{'descr': '<f8', 'fortran_order': False, 'shape': (";
    for (std::size_t i = 0; i < shape.size(); ++i) {
        dict += std::to_string(shape[i]);
        if (i + 1 < shape.size()) {
            dict += ", ";
        } else if (shape.size() == 1) {
            dict += ","; // (N,) singleton tuple
        }
    }
    dict += "), }";

    // Pad with spaces so magic+version+hdr_len+dict+'\n' is a multiple of 64 bytes
    // (the .npy format spec's alignment for the data block).
    constexpr std::size_t preamble = 10; // magic(6)+ver(2)+hdrlen(2)
    constexpr std::size_t align = 64;
    const std::size_t     pad = (align - ((preamble + dict.size() + 1) % align)) % align;
    dict.append(pad, ' ');
    dict.push_back('\n');

    const auto hdr_len = static_cast<std::uint16_t>(dict.size());

    std::ofstream out{std::string(path), std::ios::binary};
    if (!out) {
        return false;
    }
    const char magic[] = {'\x93', 'N', 'U', 'M', 'P', 'Y', 0x01, 0x00};
    out.write(magic, 8);
    out.put(static_cast<char>(hdr_len & 0xff));
    out.put(static_cast<char>((hdr_len >> 8) & 0xff));
    out.write(dict.data(), static_cast<std::streamsize>(dict.size()));
    out.write(reinterpret_cast<const char*>(data.data()), static_cast<std::streamsize>(data.size() * sizeof(double)));
    return static_cast<bool>(out);
}

} // namespace damp::sim
