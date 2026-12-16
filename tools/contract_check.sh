#!/bin/sh
# Host contract checks for the embeddable umbrella (damp/control.hpp).
#
# Usage (any CWD):
#   sh tools/contract_check.sh freestanding <g++> <stamp>
#   sh tools/contract_check.sh embedded     <g++> <stamp>
#   sh tools/contract_check.sh workbench    <g++> <stamp>
#   sh tools/contract_check.sh nostd        <g++> <stamp>
#   sh tools/contract_check.sh runtime-includes <g++> <stamp>
#
# <g++> is one argument and may carry flags: "clang++ --target=x86_64-w64-mingw32".
#
# freestanding: control.hpp must compile under ETL + freestanding math, with a constexpr
#               design and its tick instantiated.
# embedded:     no Damp header reachable from the default (stdlib) control.hpp includes a heap
#               container header.
# nostd:        checks/nostd/nostd_check.cpp must build and run with no C++ standard
#               headers at all (-nostdinc++, ETL_NO_STL): a constexpr design and its tick. An
#               unguarded hosted #include anywhere in the core fails it.
# runtime-includes: each runtime header below, preprocessed alone, reaches none of the design-time
#               headers below (the eigensolvers, the SVD, the matrix functions, discretization, the
#               one-shot QP solves).
set -e

mode=$1
GXX=$2
OUT=$3

if [ -z "$mode" ] || [ -z "$GXX" ] || [ -z "$OUT" ]; then
    echo "usage: contract_check.sh <freestanding|embedded|workbench|nostd|runtime-includes> <g++> <stamp>" >&2
    exit 2
fi

# Resolve repo root from this script's location (works from checks/ or repo root).
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname "$0")" && pwd)
ROOT=$(CDPATH= cd -- "$SCRIPT_DIR/.." && pwd)
cd "$ROOT"

# Stamp path may be relative to caller's CWD — normalize after cd if needed.
case "$OUT" in
    /* | [A-Za-z]:*) ;;
    *)
        # Relative stamp: re-root from original caller's intent via ROOT/checks/...
        # Tup runs with CWD=checks/, so OUT is build/freestanding.ok → checks/build/...
        if [ -d checks ] && echo "$OUT" | grep -q '^build/'; then
            OUT="checks/$OUT"
        fi
        ;;
esac

mkdir -p "$(dirname "$OUT")"
probe="$(dirname "$OUT")/probe_$mode.cpp" # per mode: tup runs these checks in parallel

case "$mode" in
freestanding)
    printf '%s\n' \
        '#define DAMP_BACKEND_ETL' \
        '#define DAMP_MATH_BACKEND_FREESTANDING' \
        '#include "damp/control.hpp"' \
        'using namespace damp;' \
        'constexpr auto sys = StateSpace{.A = Matrix<2, 2>{{0.0, 1.0}, {9.81, -0.1}}, .B = Matrix<2, 1>{{0.0}, {1.0}}, .C = Matrix<1, 2>{{1.0, 0.0}}};' \
        'constexpr auto res = design::state_feedback(sys, 0.01, design::LQRCost{.Q = Matrix<2, 2>::identity() * 10.0, .R = 1.0});' \
        'static_assert(res.success);' \
        'int main() { LQR law{res.as<float>()}; law.update(ColVec<2, float>{0.1F, 0.0F}); return damp::isfinite(law.control()) ? 0 : 1; }' >"$probe"

    if ! $GXX -std=c++20 -Iinc -Ilibs/etl/include -fsyntax-only "$probe" 2>"${probe}.log"; then
        cat "${probe}.log" >&2
        echo "freestanding-check FAILED: the umbrella, a design or its tick do not compile under ETL + freestanding math" >&2
        rm -f "$probe" "${probe}.log"
        exit 1
    fi

    rm -f "$probe" "${probe}.log"
    echo "freestanding-check OK: a design and its tick compile on ETL + series math"
    echo ok >"$OUT"
    ;;

embedded)
    printf '%s\n' '#include "damp/control.hpp"' 'int main(){}' >"$probe"

    if ! deps=$($GXX -std=c++20 -Iinc -M "$probe" 2>"${probe}.log"); then
        cat "${probe}.log" >&2
        rm -f "$probe" "${probe}.log"
        echo "embedded-check FAILED: damp/control.hpp does not compile" >&2
        exit 1
    fi

    # Damp's own headers only: what a standard header reaches varies by library (GCC 11's
    # <algorithm> reaches stl_vector.h), and libc++ has no stl_vector.h to look for.
    heap='^[[:space:]]*#[[:space:]]*include[[:space:]]*<(vector|string|deque|list|map|set|unordered_map|unordered_set|memory|functional)>'
    if printf '%s\n' "$deps" | tr '\\ ' '/\n' | grep -E 'damp/.*\.hpp$' | xargs grep -lE "$heap" >&2; then
        rm -f "$probe" "${probe}.log"
        echo "embedded-check FAILED: damp/control.hpp reaches the heap container headers in the files above" >&2
        exit 1
    fi

    rm -f "$probe" "${probe}.log"
    echo "embedded-check OK: damp/control.hpp is allocation-free"
    echo ok >"$OUT"
    ;;

workbench)
    printf '%s\n' '#include "damp/workbench.hpp"' 'int main(){}' >"$probe"

    if ! $GXX -std=c++20 -Iinc -fsyntax-only "$probe" 2>"${probe}.log"; then
        cat "${probe}.log" >&2
        rm -f "$probe" "${probe}.log"
        echo "workbench-check FAILED: damp/workbench.hpp does not compile on its own" >&2
        exit 1
    fi

    rm -f "$probe" "${probe}.log"
    echo "workbench-check OK: damp/workbench.hpp is a self-contained host umbrella"
    echo ok >"$OUT"
    ;;

nostd)
    exe="${probe%.cpp}.exe"
    if ! $GXX -std=c++20 -nostdinc++ -fno-exceptions -fno-rtti -Ichecks/nostd -Iinc -Ilibs/etl/include \
        checks/nostd/nostd_check.cpp -o "$exe" 2>"${probe}.log"; then
        cat "${probe}.log" >&2
        rm -f "$exe" "${probe}.log"
        echo "nostd-check FAILED: the core, a design or its tick need a C++ standard header" >&2
        exit 1
    fi

    if ! "$exe"; then
        rm -f "$exe" "${probe}.log"
        echo "nostd-check FAILED: the tick gave a wrong answer with no C++ standard headers" >&2
        exit 1
    fi

    rm -f "$exe" "${probe}.log"
    echo "nostd-check OK: a constexpr design and its tick run with no C++ standard headers"
    echo ok >"$OUT"
    ;;

runtime-includes)
    # The runtime headers, and the design-time headers none of them may reach (#443, #444).
    # The LQ and MPC cores may reach svd.hpp: an LQ law's set_gains(K) runs integrator_maps, which
    # takes an SVD at run time, and it is in the types header both cores include.
    runtime='damp/controllers/law.hpp damp/controllers/detail/steady_state_target.hpp damp/estimation/fixed_gain_observer.hpp damp/estimation/ekf.hpp damp/estimation/ukf.hpp damp/filters/biquad.hpp damp/filters/first_order_section.hpp damp/filters/lowpass.hpp damp/filters/fir.hpp damp/controllers/detail/state_feedback_core.hpp damp/controllers/qp_solvers.hpp damp/controllers/detail/mpc_core.hpp'
    design_only='damp/matrix/eigen.hpp damp/matrix/functions.hpp damp/matrix/generalized_eigen.hpp damp/systems/discretization.hpp damp/design/qp.hpp'

    failed=0
    for h in $runtime; do
        printf '#include "%s"\n' "$h" >"$probe"
        # -H lists each header as it is opened, one dot per level: the first path to each one.
        if ! $GXX -std=c++20 -Iinc -E -H "$probe" -o "${probe}.i" 2>"${probe}.log"; then
            cat "${probe}.log" >&2
            echo "runtime-includes-check FAILED: $h does not preprocess alone" >&2
            failed=1
            continue
        fi
        case "$h" in
        */state_feedback_core.hpp | */mpc_core.hpp) forbidden=$design_only ;;
        *) forbidden="$design_only damp/matrix/svd.hpp" ;;
        esac
        for d in $forbidden; do
            path=$(tr '\\' '/' <"${probe}.log" | awk -v want="inc/$d" '
                /^\.+ / {
                    n = index($0, " ") - 1
                    stack[n] = substr($0, n + 2)
                    p = stack[n]
                    if (length(p) >= length(want) && substr(p, length(p) - length(want) + 1) == want) {
                        s = stack[1]
                        for (i = 2; i <= n; i++) s = s " -> " stack[i]
                        print s
                        exit
                    }
                }')
            if [ -n "$path" ]; then
                echo "runtime-includes-check FAILED: $h reaches $d, a design-time header, through" >&2
                echo "    $path" >&2
                failed=1
            fi
        done
    done

    rm -f "$probe" "${probe}.i" "${probe}.log"
    if [ "$failed" -ne 0 ]; then
        exit 1
    fi
    echo "runtime-includes-check OK: $runtime: no eigensolver, matrix function or discretization, and no SVD but in the LQ and MPC cores"
    echo ok >"$OUT"
    ;;

*)
    echo "unknown mode: $mode" >&2
    exit 2
    ;;
esac
