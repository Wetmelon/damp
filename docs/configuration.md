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
