# API stability

What a Damp version number promises, from 1.0 on. Until then, any release may rename or change the API with no deprecation cycle, and [known limitations](known_limitations.md) says so.

Versions follow [Semantic Versioning](https://semver.org/):

| Release | May hold |
| --- | --- |
| Major, 2.0 | Anything. A migration page gives the old spelling and the new one |
| Minor, 1.1 | In a covered part, new designs, options, fields, and functions, deprecations, and a design's numbers computed better. In a part not covered yet, breaking changes too |
| Patch, 1.0.1 | Fixes |

## What is covered

| Part | Headers | From 1.0 |
| --- | --- | --- |
| Core | What `damp/control.hpp` includes | Covered |
| Motion pack | `damp/motion_pack.hpp`, `trajectory/`, `kinematics/` | Covered |
| Host tools | `damp/workbench.hpp`, `matlab.hpp`, `analysis/`, `simulation/` | Covered |
| Power electronics | `damp/power_pack.hpp`, `power/`, `thermal/` | Not covered yet |
| Motor control (FOC) | `damp/motor_pack.hpp`, `motor/` | Not covered yet |

Motor and power control come after 1.0. A part that is not covered yet may rename or change its API in a minor release, with no deprecation cycle. The CHANGELOG marks each such entry `Breaking:` and names the part. A patch release holds only fixes there too. A part becomes covered in a minor release, and this table says so.

In a covered part, these change only in a major release:

- **Names:** every name in [REFERENCE.md](../REFERENCE.md), the public members of its types, and the public header that each comes from.
- **Calls:** code that uses those names as the docs do still compiles.
- **Meaning:** a parameter's or a field's units, sign, and default, and what a function returns for a valid argument.
- **The runtime contract:** the order of a tick, what `reset()` and `track()` do, and that a refused `set_…` returns `false` and changes nothing.
- **The safety profile:** no heap, exceptions, RTTI, or virtuals in the core, and every loop bounded.

## What is not covered

- **`detail`:** any `detail::` namespace, and any header in a `detail/` folder.
- **A runtime's template arguments, written out.** Name the type through its design, with `Law<kRes, T>`, `Law<kRes, T>::Tunable`, or `damp::runtime_t<decltype(…), T>`, or let the compiler deduce it.
- **The number and the order of a struct's fields.** A minor release may add a field, with a default that keeps the old behavior. Set fields by name, `{.Q = …, .R = …}`.
- **The last digits of a design.** A minor release may compute a gain more accurately, or by another method, and the CHANGELOG says which designs. [`law_crc`](guide.md#the-checksum) then changes, as it does when a result gains a field. To keep a law you have reviewed as it is, pin the exact version, and compare the checksum in the firmware with the one in the report.
- **Cycles, flash, and RAM.** The codegen budget holds them during development, but no release promises them.
- **The text of a compile error, and the set of `DesignStatus` values.** A minor release may add a status, so give a `switch` on one a `default`.
- **What a header happens to include.** Include the header of each name you use, or `damp/control.hpp`.
- **Binary compatibility.** Damp is header-only: build every file of a program against one version.
- **Anything its documentation marks as experimental.** A new design may be released that way first, and the CHANGELOG says when it no longer is.

## Fixes that change behavior

A wrong result is a bug, and its fix goes in a minor or a patch release even where code relied on the result. The same holds for a design that accepted a problem it could not solve and now refuses it. Such an entry starts with `Behavior:` in the CHANGELOG, and says what to check.

## Deprecation

1. A minor release adds the new name and marks the old one `[[deprecated("use …")]]`. Both work, and the CHANGELOG lists the pair.
2. The old name stays until the next major release, and for at least one minor release before it.

The compiler's warning is not a breaking change. A build with `-Werror` can keep it a warning with `-Wno-error=deprecated-declarations`.

A field has one name: a second one would be a second field, which the design would have to reconcile with the first. So renaming a field, or changing its units, waits for a major release. When units change, the name changes with them, so that an old call does not compile with a new meaning.

## Compilers

The supported compilers are in [Getting started](getting_started.md#compilers). A minor release may drop one, and the CHANGELOG says so. A patch release does not. A newer C++ standard than C++20 needs a major release.

## Which releases get fixes

Fixes go into the next release. Older minor versions are not patched.
