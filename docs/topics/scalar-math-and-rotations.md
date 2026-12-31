`damp::sin`, `damp::sqrt`, and the rest run at compile time in a design and at run time in a tick, with the same domain guards. A `constexpr` design uses Damp's own series, so it has the same gains on the host and on the target. A tick uses the math backend that you name in one header, `damp_profile.hpp`:

| Backend | Where it fits |
| --- | --- |
| `<cmath>`, the default | A PC, or a target whose C library you trust |
| Damp's fast kernels | A Cortex-M with an FPU, where the library's `sinf` is slow |
| Freestanding | A build with no `<cmath>` |
| TI's C29 | A C29, on its TMU instructions |
| A header of your own | A vendor's library, such as CMSIS-DSP |

[Configuration](configuration.html#math-backends) has the macro of each, its accuracy, and how the fast kernels compare with CMSIS-DSP, SLEEF, and CORE-MATH. The containers have a backend too: `damp::array` and the others are the standard library's, or [ETL](https://www.etlcpp.com)'s.

The scalar functions and the rotations take angles in radians. An angle a tick integrates from a speed is held in turns on an integer count instead, `TurnPhase` within one turn or `MultiTurn` across many, which does not lose resolution as it grows; `sincos_turns` reads it, and `to_radians()` converts it for a call that takes radians. The Park transforms take either, or a `SinCos` already taken, so a tick takes one sine and cosine for both its rotations.

A `DCM` or a `Quaternion` (Hamilton product) is an active rotation, from the body frame to its parent, and `Euler` holds angles in an intrinsic order, `EulerZYX` for yaw, pitch, and roll. `clarke_transform` takes three phases to αβ and `park_transform` αβ to dq, each with its inverse, amplitude-invariant by default.
