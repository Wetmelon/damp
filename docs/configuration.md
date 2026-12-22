# Configuration

Damp reads its configuration from one header you write, `damp_profile.hpp`, placed anywhere on the include path. It holds macros only. Without one, Damp uses the host defaults: the C++ standard library's containers and `<cmath>`.

Every file in a program must use the same settings, so set them in the profile, not with `-D` on the command line. Damp warns when it sees a backend macro and no profile.

## The profile

```cpp
// damp_profile.hpp: macros only, no includes
#define DAMP_BACKEND_ETL                // ETL containers instead of the standard library's
#define DAMP_MATH_BACKEND_FREESTANDING  // run-time math without <cmath>
```

| Macro | What it selects |
| --- | --- |
| none | `std::array`, `std::optional`, and the rest; run-time math from `<cmath>` |
| `DAMP_BACKEND_ETL` | the containers from ETL (`etl::array`, …), for a target without the standard library's |
| `DAMP_MATH_BACKEND_DAMP` | Damp's own fast `float` and `double` trig and square root at run time |
| `DAMP_MATH_BACKEND_FREESTANDING` | the same series Damp evaluates at compile time, at run time too, with no `<cmath>` |
| `DAMP_MATH_BACKEND_HEADER "file.hpp"` | a math backend of your own, or Damp's for TI's C29: `"damp/math/c29_backend.hpp"` |

Set at most one math backend. If several are set, `HEADER` wins, then `FREESTANDING`, then `DAMP`.

A target with no C++ standard headers at all sets `DAMP_BACKEND_ETL` and `DAMP_MATH_BACKEND_FREESTANDING` (or `HEADER`), and puts `ETL_NO_STL` in ETL's own `etl_profile.h`. [Getting started](getting_started.md#etl-instead-of-the-standard-library) has the steps.

## Math backends

The backend only decides how scalar math runs at run time. A `constexpr` design never reaches it: it uses Damp's compile-time series on every backend, so a design gives the same gains on the host and on the target.

| Backend | Where it fits | Accuracy |
| --- | --- | --- |
| `std::` (default) | a host, or a target whose libm you trust | your C library's |
| `DAMP_MATH_BACKEND_DAMP` | a Cortex-M with an FPU, where libm's `sinf` is slow | `float` sin within 8.9e-7, cos 3.0e-7, asin, acos, atan, and atan2 within 5e-7; `double` within a few ulp |
| `DAMP_MATH_BACKEND_FREESTANDING` | no libm, or a build that must not link one | a few ulp (`float` within 4, `double` about 1); sin and cos reduce exactly up to about 1e5 rad in `float` |
| `"damp/math/c29_backend.hpp"` | TI's C29 | runs `float` trig, `sqrt`, `log`, `exp`, and the rest on the TMU instructions; `double` and other compilers fall back to the `DAMP` backend, so one profile serves the firmware and its host SIL |

The headers say more: [`trig.hpp`](../inc/damp/math/trig.hpp) has the measured errors, and [`c29_backend.hpp`](../inc/damp/math/c29_backend.hpp) the instructions each function runs on and why a C29 build wants `-ffast-math`.

### The fast trig beside other libraries

Damp's `float` kernels (the `DAMP` backend) and `sincos_turns` were compared once, on 2026-12-21, with three published libraries, on the same inputs and against the same quad-precision reference ([#488](https://github.com/Wetmelon/damp/issues/488)):

- [CMSIS-DSP](https://github.com/ARM-software/CMSIS-DSP) 1.18.0, by Arm: a 512-entry sine table and an `atan2` polynomial.
- [SLEEF](https://sleef.org) 3.9.0, by Naoki Shibata and contributors: its scalar C functions, in the versions specified to 3.5 ulp and to 1.0 ulp (`sincospi`, the one to compare with `sincos_turns`, to 0.5 ulp).
- [CORE-MATH](https://core-math.gitlabpages.inria.fr/) at commit `9147dc0`, by Inria and contributors: correctly rounded, in `double` arithmetic.

Damp's kernels are small and fast, and they are the less accurate choice beside SLEEF and CORE-MATH: SLEEF's 3.5 ulp sine is seven times closer than Damp's, for about ten times the flash and half as many cycles again. On a Cortex-M4F, SLEEF's 3.5 ulp `asin` is better outright: closer, in the same flash and fewer cycles.

Absolute error, the largest and then the mean, over |x| ≤ 2π (one turn for `sincos_turns`, |x| ≤ 100 for `atan`, and every direction for `atan2`):

| `float` | Damp | CMSIS-DSP | SLEEF, 3.5 ulp | SLEEF, 1.0 ulp | CORE-MATH |
| --- | --- | --- | --- | --- | --- |
| `sin` | 8.5e-7, 3.7e-7 | 1.9e-5, 8.0e-6 | 1.1e-7, 1.6e-8 | 5.1e-8, 1.2e-8 | 3.0e-8, 1.2e-8 |
| `cos` | 2.6e-7, 5.8e-8 | 1.9e-5, 8.0e-6 | 1.2e-7, 1.6e-8 | 5.6e-8, 1.2e-8 | 3.0e-8, 1.2e-8 |
| `sincos` | 8.5e-7, 3.7e-7 | 3.5e-7, 6.0e-8 | 9.0e-8, 1.4e-8 | 5.4e-8, 1.2e-8 | 3.0e-8, 1.2e-8 |
| `sincos_turns` | 7.2e-8, 1.4e-8 | — | 9.5e-8, 1.4e-8 | 3.0e-8, 1.2e-8 | — |
| `atan2` | 4.2e-7, 6.2e-8 | 4.4e-7, 7.3e-8 | 3.2e-7, 5.4e-8 | 1.5e-7, 3.4e-8 | 1.2e-7, 3.4e-8 |
| `atan` | 2.5e-7, 4.6e-8 | — | 1.7e-7, 4.5e-8 | 6.3e-8, 3.0e-8 | 6.0e-8, 3.0e-8 |
| `asin` | 3.1e-7, 4.5e-8 | — | 1.6e-7, 2.6e-8 | 6.2e-8, 1.3e-8 | 6.0e-8, 1.2e-8 |
| `acos` | 4.8e-7, 9.2e-8 | — | 3.1e-7, 5.3e-8 | 1.4e-7, 3.5e-8 | 1.2e-7, 3.5e-8 |

The same errors in ulp:

| `float` | Damp | CMSIS-DSP | SLEEF, 3.5 ulp | SLEEF, 1.0 ulp | CORE-MATH |
| --- | --- | --- | --- | --- | --- |
| `sin` | 58, 13 | 1.7e7, 218 | 1.9, 0.34 | 0.86, 0.25 | 0.50, 0.25 |
| `cos` | 4.1e7, 240 | 1.8e7, 304 | 2.0, 0.36 | 0.94, 0.25 | 0.50, 0.25 |
| `sincos` | 4.1e7, 240 | 3.8e6, 7.1 | 1.6, 0.32 | 0.90, 0.25 | 0.50, 0.25 |
| `sincos_turns` | 2.3, 0.33 | — | 1.6, 0.32 | 0.50, 0.25 | — |
| `atan2` | 4.4, 0.58 | 5.3, 0.73 | 2.8, 0.41 | 1.0, 0.25 | 0.50, 0.25 |
| `atan` | 4.2, 0.40 | — | 2.8, 0.39 | 0.97, 0.25 | 0.50, 0.25 |
| `asin` | 5.6, 1.0 | — | 2.5, 0.45 | 0.77, 0.25 | 0.50, 0.25 |
| `acos` | 5.5, 0.78 | — | 1.3, 0.38 | 0.68, 0.25 | 0.50, 0.25 |

Damp's sin and cos, and CMSIS-DSP's, bound the absolute error. Where the result is itself tiny, next to a multiple of π for sin and halfway between two for cos, the same error is a great many ulp. At a small angle Damp's sin is 3.3e-6 of its value too small. Out to |x| ≤ 2.5e4 rad, Damp's sin stays within 8.6e-7 and its cos within 2.9e-7, SLEEF's and CORE-MATH's keep their bounds, and CMSIS-DSP's reach 1.8e-3: wrap the angle before you call them.

Linked size in bytes, code and tables, on a Cortex-M4F / a Cortex-M7, each function linked alone:

| `float` | Damp | CMSIS-DSP | SLEEF, 3.5 ulp | SLEEF, 1.0 ulp | CORE-MATH | newlib |
| --- | --- | --- | --- | --- | --- | --- |
| `sin` | 316 / 320 | 2208 / 2204 | 3088 / 3128 | 3392 / 3416 | 4688 / 2836 | 4180 / 2108 |
| `cos` | 332 / 336 | 2220 / 2216 | 3100 / 3132 | 3444 / 3456 | 4668 / 2808 | 4176 / 2052 |
| `sincos` | 424 / 420 | 2336 / 2336 | 3256 / 3264 | 3128 / 3136 | 5272 / 3252 | 4364 / 2232 |
| `sincos_turns` | 564 / 572 | — | 344 / 340 | 892 / 896 | — | — |
| `atan2` | 244 / 208 | 488 / 488 | 704 / 580 | 1256 / 1252 | 5252 / 1972 | 832 / 832 |
| `atan` | 180 / 184 | — | 216 / 228 | 888 / 888 | 2848 / 472 | 472 / 472 |
| `asin` | 248 / 236 | — | 248 / 248 | 488 / 460 | 4872 / 1380 | 969 / 969 |
| `acos` | 156 / 144 | — | 260 / 268 | 532 / 528 | 4948 / 1396 | 1053 / 1053 |

Estimated cycles on the same two cores, on the slowest of 41 inputs across the domain (|x| ≤ 10 for `atan`):

| `float` | Damp | CMSIS-DSP | SLEEF, 3.5 ulp | SLEEF, 1.0 ulp | CORE-MATH | newlib |
| --- | --- | --- | --- | --- | --- | --- |
| `sin` | 38 / 63 | 38 / 58 | 60 / 91 | 124 / 162 | 1732 / 170 | 129 / 110 |
| `cos` | 41 / 63 | 40 / 61 | 61 / 102 | 130 / 169 | 1727 / 164 | 132 / 107 |
| `sincos` | 52 / 70 | 81 / 104 | 84 / 116 | 125 / 192 | 2031 / 183 | 275 / 178 |
| `sincos_turns` | 57 / 79 | — | 83 / 97 | 212 / 269 | — | — |
| `atan2` | 71 / 75 | 119 / 145 | 100 / 132 | 251 / 306 | 3322 / 301 | 158 / 195 |
| `atan` | 59 / 66 | — | 62 / 72 | 220 / 266 | 3127 / 240 | 92 / 119 |
| `asin` | 57 / 68 | — | 49 / 72 | 125 / 161 | 2805 / 208 | 139 / 180 |
| `acos` | 50 / 58 | — | 54 / 69 | 133 / 177 | 2814 / 202 | 110 / 159 |

- Need a more accurate sine and cosine? `damp::sincos_turns` is twelve times closer than `damp::sincos` for a few cycles more, on every backend but the C29's.
- CMSIS-DSP's sin, cos, and `arm_sin_cos_f32` (which takes degrees) share one 2 kB table, and SLEEF's sin, cos, and sincos one 1.7 kB table that reduces an angle of any size, so a second function costs less than its row says.
- CORE-MATH computes in `double`, which a Cortex-M4F does in software.
- The libraries' functions are called, and Damp's are inlined where the compiler chooses to. Each count includes the call.

How it was measured:

- Accuracy: g++ 14.2 on x86-64, with and without fused multiply-adds, and the worse of the two. The largest error is over every float from 1e-6 up to the domain's end, of either sign, and one in 61 below that; for `atan2`, over 5.4e8 directions. The mean is over 400001 evenly spaced points, and for `atan2` over random directions.
- Flags: Damp and CMSIS-DSP with `-O3 -ffast-math`, SLEEF and CORE-MATH with `-ffp-contract=off` and no fast-math, as their documentation advises. On the ARM cores all are at `-O2`, with arm-none-eabi-g++ 14.2.1 and its newlib 4.4.0, but CORE-MATH's sin, cos, and sincos, which need a 128-bit integer, with clang 23.1.4.
- Cycles: llvm-mca 23.1.4's estimate for the instructions each call runs, with no flash wait states and no branch penalty. Nothing was timed on a board, and a Cortex-R5F and a C29 are not estimated: [#380](https://github.com/Wetmelon/damp/issues/380) is to measure on hardware.

### Writing your own

A backend is a header that defines `damp::MathBackend<T>` for each scalar you tick in. Derive from `StdMathFallback<T>` and replace only what your platform does better; the rest stays `<cmath>`'s:

```cpp
// my_cmsis_math.hpp, named by DAMP_MATH_BACKEND_HEADER
#pragma once
#include "arm_math.h"
#include "damp/math/std_fallback.hpp"

namespace damp {
template<>
struct MathBackend<float> : StdMathFallback<float> {
    static float sin(float x) { return arm_sin_f32(x); }
    static float cos(float x) { return arm_cos_f32(x); }
};
}
```

A backend for a target without libm derives from nothing hosted: route to the series as [`series_backend.hpp`](../inc/damp/math/series_backend.hpp) does.

## Compiler flags

`-ffast-math` is supported, and the ticks are written for it: every guard tests finiteness by the bit pattern, and every cancellation the result depends on is fenced. `-O3 -ffast-math -fno-associative-math` keeps what fast-math gives a tick. [Getting started](getting_started.md#flags) lists the compilers and flags, and [Known issues](known_issues.md) the toolchain bugs Damp works around.
