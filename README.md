# Damp

Design MIMO controllers and estimators in the same C++ that runs them. Compile-time, header-only, C++20.

v0.7.1 (alpha) · **[User docs][docs]** · [CHANGELOG](CHANGELOG.md) · [Migrating from 0.6](docs/migrating_0.7.md) · BSL-1.0 ([LICENSE](LICENSE))

Design functions such as `design::state_feedback` run at compile time or at startup. The MCU keeps a small runtime object and calls its `step()` on every tick, and the host SIL runs that same object. Hardware variants are `constexpr` parameters in the same headers.

**Using Damp:** take `damp-library` from the [latest release](https://github.com/Wetmelon/damp/releases/latest) (a .zip or a .tar.gz) or the [PlatformIO package](https://registry.platformio.org/libraries/wetmelon/damp), add `inc/` to your include path, include `damp/control.hpp`, and start with the [user docs][docs] (a first law, a table of tasks, the guide, the examples, and a page for every design, option, and runtime). They also live in this repository: [Getting started](docs/getting_started.md), [Find a tool](docs/find_a_tool.md), the [guide](docs/guide.md), and the [examples](examples/README.md). AI assistants can read [llms.txt](https://wetmelon.github.io/damp/llms.txt). To read the docs offline, take `damp-docs.zip` or `damp-docs.tar.gz` from a release, or build them with `make site`. Ask questions in the [discussions](https://github.com/Wetmelon/damp/discussions), and report bugs in the [issues](https://github.com/Wetmelon/damp/issues). The rest of this page is for C++ and control developers working on Damp itself.

## Plant → law → tick

```cpp
#include "damp/control.hpp"
using namespace damp;

constexpr double g = 9.81, L = 1.0, m = 1.0, b_damp = 0.1, kTs = 0.01;

constexpr auto sys = StateSpace{
    .A = Matrix{{0.0, 1.0}, {g / L, -b_damp / (m * L * L)}},
    .B = Matrix{{0.0}, {1.0 / (m * L * L)}},
    .C = Matrix{{1.0, 0.0}},
};
static constexpr auto result = design::state_feedback(sys, kTs, design::LQRCost{.Q = diag(10.0, 10.0), .R = 1.0});

static constinit Law<result, float> pendulum; // the design's LQR, in float, in the file that ticks it

// ISR: measurement x at this sample, command u
ColVec x{0.1f, 0.0f};
float  u = pendulum.step(x); // one input: the command is a number
```

The compiler solves the discrete Riccati equation, and `Law<result, float>` holds the gain's nonzeros as constants of its type. The tick is then only the multiply-adds that those terms need, in flash, with no constructor to run. A failed design does not compile. That is the design-is-deploy path.

## What Damp holds to

1. **What you design is what you flash.** A MIMO controller or estimator goes from its model to the firmware with no gains copied by hand and no tick written twice, and the host SIL runs the same object.
2. **Every design is `constexpr`.** The same call also runs at startup.
3. **You pay for what you use.** An option left out costs no code and no RAM.
4. **A `damp::` call is right on the host and on the target.** The math and the containers go through backends that a profile picks.
5. **One set of options.** A limit, a delay, or a disturbance is the same type, under the same name, on every design that takes it.

PID and the other single-loop laws follow the same rules. They make the library complete, and the MIMO laws are what it is for.

## How it's built

**Design at compile time.** Every `design::` call is `constexpr`: the Riccati solvers (structure-preserving doubling, Schur), pole placement, ZOH and Van Loan discretization, the QP's matrices, the steady-state target. A result is a structural type, so it can be a template argument. The numerics favour single precision at run time and use relative tolerances, scaled `eps<T>()`, never absolute literals. A solver carries an iteration cap and reports non-convergence through `DesignStatus`.

**Three ways to deploy one result:**

| Spelling | The gains live | Use |
| --- | --- | --- |
| `Law<kRes, T>` | Constants of the type, nonzeros only (`detail::sparse_mul`) | The default, when the plant is known at build time |
| `Law<kRes, T>::Tunable` | Members, the design's sparsity kept | Retune at run time within the design's structure |
| `Law<kRes, T>::Dense` | Members, dense | Any redesign of the same shape, or a design made at start-up |

An option a design leaves out costs its `Law` no code and no RAM, and `checks/pay_for_use.cpp` fails `make` where it does.

**One shape for every design call:** `design::fn(plant, [Ts,] spec, opts...)`. The spec names its type (`LQRCost`, `Poles`, `KalmanNoise`, …), and the options trail in any order, one per kind. A misuse is one `static_assert` with a sentence saying what to write instead. Options that exclude each other are `one_of` groups in the design's `option_set`, and [docs/design_calls.md](docs/design_calls.md) holds the matrices `make` checks against the headers.

**The runtime:** no heap, exceptions, RTTI, or virtuals; every loop bounded by a template size; no run-time faults: a refusal is a compile error under constant evaluation, and otherwise a `DesignStatus` or `valid()`. Ticks are hardened for `-ffast-math`, fused multiply-adds, and GCC 15's folding: `damp::isfinite` is bit-pattern based, no decision waits on a cancellation, and a filter corrects one stored estimate (`detail::correct_estimate`).

**Backends:** the standard library by default; ETL and a freestanding math backend through `damp_profile.hpp`. `make nostd-check` builds the core with no C++ standard headers at all.

## The tree

```text
inc/damp/
  control.hpp       # the embeddable core, exports every public header
  workbench.hpp     # host: analysis, simulation, matlab::
  math/  matrix/  systems/  design/  controllers/  estimation/
  identification/  filters/  encoder/  toolbox/  simulation/  analysis/
  motion_pack.hpp       # opt-in: trajectory/ and kinematics/
  power_pack.hpp        # opt-in: power/ and thermal/
  motor_pack.hpp        # opt-in: motor/
  trajectory/  kinematics/  power/  thermal/  motor/   # opt-in, not in control.hpp
tests/         # doctest: the contract, oracle (SciPy golden data), NaN guards, float and double
checks/        # contract checks built by make: pay-for-use, nostd, two-file law, target checksum, codegen budget, refusals
examples/      # design-is-deploy demos: deploy header, sketch, host SIL, derivation
tools/         # gen_site (the docs), option_table, gen_reference, detail_namespace_check, …
docs/site/     # the user docs' template; make site writes docs/site/build/
targets/       # the board builds, make targets
cmake/         # the CMake package config
clang-tests/   # make clang-tests' build
release-checks/ # builds too slow for make, which make release-check runs
libs/          # the submodules the tests and examples use
```

Each layer's internals live in that namespace's `detail`, and a lower layer's `detail` is never called from beside or below: `tools/detail_namespace_check.py` spells out the layers and `make` enforces them.

## Building and checking

[tup](https://gittup.org/tup/) under a Makefile. You need GNU make, `sh`, `g++` 13.3+, `clang-format`, and Python 3. The first `make` copies `tup.config.default` to `tup.config`: set `CONFIG_COMPILER_PATH` or `CONFIG_CXX` there for another compiler. Clone with `--recurse-submodules` for the host libraries the tests and examples use (fmt, json, plotlypp, etl; their licenses are in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).

```bash
make                # format, the test runners, every example built and run, every check below
make t T="test_svd test_qp" # build and run the named suites of tests/ only, the loop while editing
make doctor         # each tool the checks use: found or not, its version, what it covers
make ci             # make without the formatting and the examples
make clang-tests    # the test runners built with clang 19+ too
make site           # the user docs (needs MrDocs and markdown-it-py)
make codegen-budget # rewrite checks/codegen/budget.txt after a tick moves on purpose
make release-check  # before a release: all of make and clang-tests, and the checks too slow for them
make targets        # the board builds
```

`make targets` needs PlatformIO®: [targets/README.md](targets/README.md).

What `make` checks, beyond the tests:

- **The contract** (`tests/test_contract.cpp`): every SISO runtime's limits, memory against its clamp and a `back_calculate`, `set_limits` refusing a non-box, `gains()`/`set_gains()`.
- **The codegen budget** (`checks/codegen/`): a reference tick per family, compiled with GCC at -O2, -O3, and -Os and two clangs, for Cortex-M33, M4F, and M7. A tick that grows more than 2%, or gains a VDIV, a VSQRT, or a library call, fails. `make codegen-release-check` adds the slower builds (`release-checks/codegen/`): the ticks about an operating point on every compiler and core, a soft-float Cortex-M3, and TI's compilers for a Cortex-R5F and a C29.
- **The refusals** (`checks/refusals/`): a case per kind of compile-time refusal must fail to compile with the message its first line names, and compile once the misuse is corrected (`-DFIXED`), with g++ and, under `make clang-tests`, clang. `tests/test_refusals.cpp` checks each refusal's condition.
- **The estimate fence** (`checks/fence/`): the generated code of every filter update holds the fence that keeps its innovation and its correction on one estimate under fast-math, with GCC and Clang for a Cortex-M7 and x86-64-v3, and with TI's compilers under `make codegen-release-check`.
- **Pay for use**, **no standard headers**, **a design shared by two files under `-flto`**, **the option matrices** against the headers, **the `detail` layering**, and the examples' SILs within their bands.

A check whose tool is missing (clang++ 19+, `arm-none-eabi-g++`, a CPU with AVX2 and FMA) skips itself and passes, and `make` names it on its last lines: a pass covers only what ran. `make STRICT=1` fails on a skip instead, and `make doctor` says which tools are missing and which `tup.config` key names each.

What `make release-check` adds, each also a target of its own and each skip a failure: `clang-tests`, the codegen budget's slower builds (`codegen-release-check`), the filters' suites linked with `-flto` (`lto-check`), the fast trig's accuracy and size per compiler (`tools/trig_report.py`), and the test runners with g++ and clang at every level from -O1 to -Oz, with and without `-ffast-math` (`flag-matrix`).

## Contributing

[AGENTS.md](AGENTS.md) holds the rules a change keeps: the design-call shape, the runtime contract, naming, Doxygen and the reference-page conventions, the safety profile, and the numerics. [docs/architecture.md](docs/architecture.md) gives the reasons behind them. [REFERENCE.md](REFERENCE.md) lists every public name, and [docs/known_issues.md](docs/known_issues.md) the compiler bugs that change results.

## Trademarks

MATLAB® and Simulink® are registered trademarks of The MathWorks, Inc. Arm® and Cortex® are registered trademarks of Arm Limited (or its subsidiaries) in the US and/or elsewhere. Arduino® is a trademark of Arduino S.r.l. PlatformIO is a trademark of PlatformIO Labs. Other names may be trademarks of their owners. Damp is not affiliated with or endorsed by any of them, and names their products only to say what it works with or compares to.

The C++ names `matlab::` and `matlab.hpp` are Damp's own identifiers, not MathWorks products.

[docs]: https://wetmelon.github.io/damp/
