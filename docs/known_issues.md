# Known issues

Compiler bugs, and compiler behavior, that change the results of code built with Damp or stop it from building. Each entry gives the compilers and flags, what goes wrong, what Damp does about it, and what your own code needs. Last checked 2026-12-27. For the scope limits of the library itself, see [known_limitations.md](known_limitations.md).

| Issue | Compilers | Damp | Your code |
| --- | --- | --- | --- |
| `pow(0, y)` folded to 0 | GCC 15.1 to 16.2 and trunk, `-ffast-math` | Not affected | Affected |
| A quotient squared as two squares | GCC 17 trunk, `-ffast-math` | Worked around | Affected |
| AVX stack-alignment fault | MinGW GCC 14 to 16, AVX enabled | Exposed; this repo's build avoids it | Affected with `-march=native` |
| Vectorizer wrong code | GCC 15.1 and 15.2, `-O3 -ffast-math` | Worked around | Possible |
| Fused multiply-add and fast-math folds | Any FMA target | Written for it | Exact comparisons break |
| Internal error on a computed alias argument | GCC 13.2 and 13.3 | Worked around | Possible with a shape in an alias |
| Internal error on a `constexpr` aggregate in a template | GCC 17 trunk | Worked around in its literals | Affected on a computed member |
| Two files' constants of one name | GCC 14 | Worked around since 0.7.1 | Affected in a template on `const auto&` |

## `pow(0, y)` folded to 0

When the base is a constant zero after inlining, GCC 15.1 and later replace `pow(0.0, y)` and `powf(0.0f, y)` with the constant 0, without calling `pow`, whatever `y` is. By C Annex F (F.10.4.4), `pow(x, ±0)` is 1 for every `x`, so `pow(0, 0)` gives 0 where it should give 1.

- **Compilers:** GCC 15.1, 15.2, 15.3, 16.1, 16.2, and trunk `17.0.0 20261108` (GCC 14 is unaffected). Observed on `x86-64`, `x86_64-w64-mingw32`, and `arm-none-eabi` 15.2 and 16.1 targeting Cortex-M4 with hard float.
- **Trigger:** `-funsafe-math-optimizations`, `-ffinite-math-only`, and `-fno-math-errno` enabled together (all three are turned on by `-ffast-math`).
- **Where it shows:** A power basis evaluated at an end point. Examples are `tᵏ` at `t = 0`, `(1 − t)ᵏ` at `t = 1` (Bernstein, Bézier), a polynomial's derivative at a knot, and Taylor terms at the expansion point. Every `k = 0` term reads 0.
- **Damp:** Not affected. `damp::pow(x, y)` returns 1 for `y = 0` and handles a zero base itself, before it calls the math backend. `damp::pow(x, n)` with an integer `n` is a product.
- **Your code:** Call `damp::pow`, or form integer powers as products. Otherwise, add any one of `-fno-finite-math-only`, `-fsigned-zeros`, `-fmath-errno`, or `-ftrapping-math`.
- **Upstream:** Not reported yet.

```cpp
#include <cmath>
#include <cstdio>

int main(int argc, char**) {
    const double y = argc - 1; // 0, unknown to the compiler
    std::printf("pow(0, %g) = %g\n", y, std::pow(0.0, y)); // 1; GCC 15+ with -ffast-math: 0
}
```

## A quotient squared as two squares

GCC 17 rewrites `(a / b) * (a / b)` as `(a * a) / (b * b)`. Code that divides by the largest value to keep a square in range, as a scaled norm does, then squares first, and overflows: `hi * sqrt(1 + (lo / hi)²)` at 3e200 and 4e200 gives NaN where it should give 5e200. In float it starts near 1e19. Small values underflow the same way.

- **Compilers:** GCC 17 trunk (`17.0.0 20261212`). GCC 15.3 and 16.2 are unaffected.
- **Trigger:** `-funsafe-math-optimizations`, `-ffinite-math-only`, and `-fno-math-errno` enabled together (`-ffast-math` turns on all three), from `-O1`. `-ffast-math` permits the rewrite, so it is not a compiler bug.
- **Damp:** Worked around in `hypot`, the norms, and the QZ, Schur, and Jacobi solvers ([#690](https://github.com/Wetmelon/damp/issues/690)).
- **Your code:** Call `damp::hypot`, or a vector's `norm()`.

```cpp
#include <cmath>
#include <cstdio>

double length(double lo, double hi) {
    const double r = lo / hi;
    return hi * std::sqrt(1.0 + (r * r));
}

int main() {
    volatile double lo = 3e200, hi = 4e200;
    std::printf("%g\n", length(lo, hi)); // 5e+200; GCC 17 with -ffast-math: nan
}
```

## AVX stack-alignment fault

Windows x64 aligns the stack to 16 bytes. With AVX enabled, MinGW GCC copies some 32- and 64-byte aggregates passed by value into stack slots with aligned vector moves (`vmovdqa`, `vmovdqa64`). Examples are a struct holding a `double[8]` or a `char[32]`. The program faults (`0xC0000005`) on about half the runs, depending on where the stack lands. This is [GCC PR 54412](https://gcc.gnu.org/bugzilla/show_bug.cgi?id=54412).

- **Compilers:** Confirmed on `x86_64-w64-mingw32` GCC 14.2, 15.2, and 16.2. Trunk is fixed by [8aaa5f6e62](https://github.com/gcc-mirror/gcc/commit/8aaa5f6e62), so GCC 17.1 is the first release with the fix unless it is backported. Only the Windows x64 target is affected: elsewhere GCC realigns the stack.
- **Trigger:** A 64-byte aggregate with AVX-512, for example `-march=native` on Zen 4 or an AVX-512 Intel host, or a 32-byte one with `-mavx` on GCC 15 and 16. GCC 14 copies the 32-byte case as two 16-byte halves.
- **Damp:** Its headers pass `Matrix` and option structs by value, so they are exposed like any code. This repo's own build tunes for the host (`-mtune=native`) and never targets it (`-march=native`): see `Tuprules.lua`.
- **Your code:** With MinGW GCC 16 or older, leave out `-march=native`. If you need AVX, add `-Wa,-muse-unaligned-vector-move`: the assembler then rewrites every aligned vector move as an unaligned one. `-mprefer-vector-width=128` also clears the 64-byte case.

```cpp
struct A { double d[8]; }; // 64 bytes, alignment 8

__attribute__((noinline)) double f(A a) { return a.d[0]; }

int main() {
    volatile double s = f(A{1, 2, 3, 4, 5, 6, 7, 8}); // g++ -O3 -march=native on an AVX-512 host
    (void)s;
}
```

## Vectorizer wrong code

GCC 15.1 and 15.2 drop a whole product term from a hand-written complex multiply-accumulate, `h += M · prev`, when each `h` feeds the next iteration. It happens at `-O3 -ffast-math` with the baseline x86-64 instruction set (SSE2). The error is O(1), not rounding.

- **Compilers:** GCC 15.1 and 15.2 on `x86-64` and `x86_64-w64-mingw32`. Fixed in 15.3; 14.x and 16.x are unaffected. Other architectures were not tested.
- **Correct with GCC 15.2:** `-O2`, `-fno-tree-loop-vectorize`, or `-march=x86-64-v3`.
- **Damp:** Pole placement (`design/detail/pole_placement_design.hpp`) hit this while building eigenvector chains. They are `Matrix` products now, which compile correctly.
- **Your code:** Use GCC 15.3 or later, or add `-fno-tree-loop-vectorize` on 15.1 and 15.2.

## Fused multiply-add and fast-math folds

On hardware with a fused multiply-add, GCC rounds `a·b + c` once instead of twice. That includes Cortex-M4F, M7, and M33 with an FPU, and `x86-64-v3`, the default target of Ubuntu 26.04's GCC 15. In C++, GCC fuses by default (`-ffp-contract=fast`), whatever `-std` is, and not only under `-ffast-math`. GCC 15 also folds more under `-ffast-math`. For example, `1 − exp(−x) > 0` becomes `x > 0`, so a guard against the difference rounding to 0 goes away.

- Two inlined copies of one formula can round differently, so they need not compare equal. Which copies fuse can change with `-mtune`.
- A difference that cancels exactly in real arithmetic, such as `x·y − x·y`, can keep the rounding error of one product.
- **Damp:** No decision waits for a cancellation to round to exactly 0, and the tests compare to a few ulps of the operands.
- **Your code:** Compare to a tolerance scaled to the operands. Use `-ffp-contract=off` where you need bit-for-bit results across builds.

## Internal error on a computed alias argument

GCC 13 crashes (`internal compiler error: in lvalue_kind, at cp/tree.cc:223`) on an alias template whose argument computes something from a class-type template parameter, such as a conditional or a function call on it, when the alias is used with a value-dependent argument. A plain member read or arithmetic on a member does not crash.

- **Compilers:** GCC 13.2 and 13.3. GCC 14.2 and clang 19 are unaffected. GCC 12 crashes on this and on the workaround, but Damp needs 13.3 anyway.
- **Damp:** Worked around. The shape of an LQ law's filter is a variable template (`lq_filter_shape<S>`), which the aliases read, so no alias argument computes on a shape.
- **Your code:** With GCC 13, compute the value in a variable template and pass that to the alias.
- **Upstream:** Not reported yet.

```cpp
struct In { unsigned a{}, b{}; };
struct Out { unsigned x{}; };
template<Out O> struct Box {};
template<In S> using Alias = Box<Out{S.b ? S.a : 0u}>; // GCC 13: internal compiler error
// Works on GCC 13: template<In S> constexpr Out out_v = Out{S.b ? S.a : 0u};
//                  template<In S> using Alias = Box<out_v<S>>;
template<typename R> struct Traits { static constexpr In shape{1, 2}; };
template<typename R> Alias<Traits<R>::shape> f(R);
int main() {}
```

## Internal error on a `constexpr` aggregate in a template

GCC 17 stops with `internal compiler error: unexpected expression … of kind implicit_conv_expr` (`cxx_eval_constant_expression`, cp/constexpr.cc) on an aggregate declared `constexpr` with braces in a template, where the constructor or function that makes a member asks whether it is constant-evaluated. libstdc++'s `std::array::operator[]` asks it in its bounds assertion, so a function that indexes one is enough.

- **Compilers:** GCC 17 trunk (`17.0.0 20261130` and `20261212`). GCC 15.3, GCC 16.2, clang 23, and clang 24 are unaffected.
- **Trigger:** `constexpr S s{.A = make(…)};` inside a template. The same line outside a template, or without `constexpr`, compiles.
- **Damp:** Worked around for a matrix written out, `Matrix{{…}}`, for `identity()`, and for `diag(…)` ([#693](https://github.com/Wetmelon/damp/issues/693)). A member computed from other matrices, `.A = 2.0 * A` or `.A = A.t()`, still stops GCC 17.
- **Your code:** Name the type on the right too, `constexpr StateSpace plant = StateSpace{.A = 2.0 * A, …};`, which compiles in every case.
- **Upstream:** Not reported yet.

```cpp
struct M {
    double v[2];
    constexpr M(const double (&a)[2]) : v{a[0], a[1]} { if (__builtin_is_constant_evaluated()) { v[0] = a[0]; } }
};
struct S { M A; };
template<typename T> constexpr bool f(T) {
    constexpr S s{.A = M({0.0, 1.0})}; // GCC 17: internal compiler error
    // Works on GCC 17: constexpr S s = S{.A = M({0.0, 1.0})};
    return s.A.v[1] == 1.0;
}
static_assert(f(1));
int main() {}
```

## Two files' constants of one name

A template on `const auto&` that takes a `static constexpr` object is a specialization of its own in each file, since each file has its own object. GCC 14 gives the template's functions and constants external linkage anyway, under a name that holds the object's name and not its value. Where two files each have a `static constexpr` object of one name, the linker then keeps one file's copy for both, and nothing warns. With Damp 0.7.0 and earlier, two files that each name their design `kRes` can both run the first one's gains.

- **Compilers:** GCC 14.2, the one 14.x tested, on `x86_64-w64-mingw32`, Debian, and `arm-none-eabi`. GCC 11.5, 12.5, 13.2, 13.3, 15.2, 15.3, 16.2, and trunk (`17.0.0 20261212`) are unaffected, and so is clang.
- **Trigger:** A function or a constant of the template that is not inlined: almost all of them at `-O0`, the larger ones at `-Os`, and a few at `-O2`. An anonymous namespace does not help.
- **Damp:** Worked around since 0.7.1 ([#774](https://github.com/Wetmelon/damp/issues/774)). `Law<kRes, T>`, `PatternMatrix<kF, T>`, and `ConstMatrix<kA>` name your object with a digest of its type and its numbers, so two designs have two names, and two copies of one design share their code. With 0.7.0, give each design its own name (`kPitchRes`, `kYawRes`), or put each in a namespace with a name of its own.
- **Your code:** A template of your own on `const auto&` is affected. Give each file's object its own name, or take the object by value, `template<Design Res>`, whose name then holds its numbers: this needs a type with public members alone.
- **Upstream:** GCC 15 is correct. Not reported for GCC 14 yet.

```cpp
// gain.hpp
struct Design { double Kp; };
template<const auto& Res> struct Gain { double step(double e) const { return Res.Kp * e; } };

// a.cpp
static constexpr Design kRes{10.0};
double tick_a(double e) { return Gain<kRes>{}.step(e); }

// b.cpp
static constexpr Design kRes{1000.0};
double tick_b(double e) { return Gain<kRes>{}.step(e); } // GCC 14 at -O0, linked after a.cpp: 10·e
```
