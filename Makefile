# Damp build driver. tup does the building; make sequences it with the steps tup
# can't own (formatting and other in-place source rewrites, docs, board builds).
#
#   make                 format, build everything, check docs, run all tests  ← final check
#   make tests           build and run the test suites only
#   make t T="test_svd test_qp"  build and run the named suites only, the loop while editing;
#                        ARGS='-tc="Matrix*"' goes to doctest
#   make doctor          each tool the checks use: found or not, its version, what it covers
#   make clang-tests     build and run the test suites with clang too (not part of make)
#   make release-check   before a release: make, clang-tests and every check below, with no skips
#   make examples        build and run the examples
#   make ci              make without the formatting and the examples, and the sketches' host run
#   make refs            regenerate REFERENCE*.md: on main after merges, not in a PR
#   make codegen-release-check  the codegen budget's slower builds (release-check runs it)
#   make lto-check       the filters' suites linked with -flto, g++ and clang (release-check runs it)
#   make flag-matrix     the suites at -O1 to -Oz, with and without fast-math (release-check runs it)
#   make option-table    rewrite docs/design_calls.md's option matrices from the headers
#   make codegen-budget  rewrite checks/codegen/budget.txt from the reference ticks' build
#   make tidy | fix_includes    clang-based hygiene (see "Code hygiene")
#
# STRICT=1 (make STRICT=1, make ci STRICT=1) fails on a check that would be skipped for a missing tool.
#
# On Windows run make from PowerShell or cmd, not Git Bash (see AGENTS.md).

.PHONY: all format format-all compiledb build tests t doctor clang-tests release-check lto-check flag-matrix examples examples-force sils reports \
        refs docs site site-test site-check doc-examples site-publish release-library release-status doxygen-style-check option-table option-table-check detail-namespace-check template-bool-check nodiscard-check constexpr-check reference-check embedded-check freestanding-check workbench-check nostd-check runtime-includes-check ci \
        codegen-check codegen-release-check codegen-budget run-ticks clangdb tidy fix_includes target-smoke targets

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

# tup.config is gitignored. Without it every Tupfile no-ops (submodule guard,
# docs/submodule_tup.md), so bootstrap it from the tracked default.
ifeq ($(wildcard tup.config),)
ifeq ($(wildcard tup.config.default),)
$(error tup.config missing and tup.config.default not found — cannot enable self-build)
endif
$(info [make] tup.config missing; copying tup.config.default)
$(shell cp tup.config.default tup.config)
endif

# Compiler, from the same tup.config keys Tuprules.lua reads:
#   CONFIG_CXX               full override (clang++, path/to/clang++)
#   CONFIG_COMPILER_PATH     toolchain bin directory
-include tup.config
ifneq ($(CONFIG_CXX),)
GXX := $(CONFIG_CXX)
else ifneq ($(CONFIG_COMPILER_PATH),)
GXX := $(CONFIG_COMPILER_PATH)/g++
else
GXX := g++
endif

# Python for the tools/ scripts. Override: make refs PYTHON=python3
ifeq ($(OS),Windows_NT)
PYTHON ?= py -3
# clang targets MSVC by default here, which Damp does not support (as in Tuprules.lua).
ifneq ($(findstring clang,$(GXX)),)
GXX += --target=x86_64-w64-mingw32 -femulated-tls
endif
else
PYTHON ?= python3
endif

TUP := tup --quiet --no-environ-check

# The doctest runners: main suite, damp math backend, C29 math backend, ETL backend. Then the filtered LQ
# suites built for x86-64-v3 (tests/Tupfile.lua: an x86-64 host only), where the CPU has AVX2 and FMA.
define run_tests
	@./tests/build/test_runner.exe
	@./tests/damp_backend/build/test_damp_backend.exe
	@./tests/c29_backend/build/test_c29_backend.exe
	@./tests/etl_backend/build/test_etl_backend.exe
	$(call run_v3,tests/build/test_v3.exe)
endef

# Run the x86-64-v3 runners $(1) where the CPU has AVX2 and FMA.
define run_v3
	@macros="$$(echo | $(GXX) -march=native -dM -E -x c++ - 2>/dev/null)"; \
	case "$$macros" in \
		*__AVX2__*__FMA__* | *__FMA__*__AVX2__*) $(call run_each,$(1)) ;; \
		*) echo "make: $(1) did not run (the CPU has no AVX2 and FMA)"; $(STRICT_FAILS) ;; \
	esac
endef

# Shell: run each runner $(1), all of them before failing. An empty one is a clang build skipped
# without clang++ 19+ (tools/clang_cxx.sh), and a missing one is not built on a clang build or an
# ARM host.
run_each = failed=0; for t in $(1); do \
		if [ ! -s $$t ]; then echo "make: $$t did not run (not built here, or no clang++ 19+ on PATH)"; $(STRICT_FAILS); continue; fi; \
		echo "=== $$t"; ./$$t || failed=1; \
	done; [ $$failed = 0 ]

# Shell: after a skip is named, fail under STRICT=1 (the tools/ scripts read the same variable).
STRICT_FAILS = if [ -n "$$STRICT" ]; then echo "make: STRICT: a skipped check fails"; exit 1; fi

# A check whose tool is missing writes a "skipped" stamp and passes (no clang++ 19+, no
# arm-none-eabi-g++, no g++ 13.3). Name each one last, where it is seen, so a pass says what it covered.
SKIPPABLE = "the clang constexpr budget:examples/build/clang_budget/*.ok tests/build/clang_budget/*.ok" \
            "the g++ floor:tests/build/gcc_floor/*.ok" \
            "the ARM asm dumps:checks/build/*.asm" \
            "the pay-for-use check:checks/build/pay_for_use.ok" \
            "the target's law checksum:checks/build/target_crc.ok" \
            "the codegen budget on GCC:checks/codegen/build/gcc-*/*.asm" \
            "the codegen budget on clang 19:checks/codegen/build/clang19-*/*.asm" \
            "the codegen budget on the newest clang:checks/codegen/build/clang-*/*.asm" \
            "the two-file law on clang:checks/build/two_file_law_clang.ok"
# What only codegen-release-check builds: make would read a stamp it does not refresh.
RELEASE_SKIPPABLE = "the C29 trig check:release-checks/codegen/build/c29_trig.ok"
define report_skips
	@skips=; for c in $(1); do \
		why=$$(cat $${c#*:} 2>/dev/null | grep -m1 '^skipped'); \
		if [ -n "$$why" ]; then echo "make: $${c%%:*} did not run ($$why)"; skips=yes; fi; \
	done; if [ -n "$$skips" ]; then $(STRICT_FAILS); fi
endef

# ---------------------------------------------------------------------------
# Everyday
# ---------------------------------------------------------------------------

# Full build = tests, examples (built and run) and the embedded/freestanding
# contract checks, all in the tup DAG. Not the clang build of the tests (clang-tests/) or
# release-checks/, which only their own targets build.
all: format build doxygen-style-check option-table-check detail-namespace-check template-bool-check nodiscard-check constexpr-check site-test
	$(run_checks)

# Run what tup built in tests/ and checks/.
define run_checks
	$(run_tests)
	@$(PYTHON) tools/fence_check.py
	@$(PYTHON) tools/codegen_budget.py
	$(call report_skips,$(SKIPPABLE))
endef

build: format compiledb
	@$(TUP) tests examples checks

tests: format compiledb
	@$(TUP) tests
	$(run_tests)

# The loop while editing: the suites tests/<name>.cpp of T alone, through tup, so the next make does
# not compile them again. One suite takes seconds where make tests takes a minute or more.
T ?=
ARGS ?=
T_OBJS = $(T:%=tests/build/objs/%.o) $(addprefix tests/build/objs/,test_runner.o fmt/format.o fmt/os.o)
t:
	@$(TUP) $(T_OBJS)
	@mkdir -p build
	@$(GXX) -static $(T_OBJS) $(if $(filter Windows_NT,$(OS)),-lws2_32) -o build/t.exe
	@./build/t.exe $(ARGS)

doctor:
	@$(PYTHON) tools/doctor.py

# Everything, before a release, each skip a failure: doctor first, since it names a missing tool in
# a second. About an hour, most of it the flag matrix.
release-check:
	@$(PYTHON) tools/release_status.py
	@$(MAKE) --no-print-directory STRICT=1 doctor
	@$(MAKE) --no-print-directory STRICT=1 all
	@$(MAKE) --no-print-directory STRICT=1 target-smoke clang-tests codegen-release-check lto-check
	@$(PYTHON) tools/trig_report.py
	@$(MAKE) --no-print-directory site-check
	@$(MAKE) --no-print-directory STRICT=1 flag-matrix

# The runners built with clang as well as the build's g++ (clang-tests/Tupfile.lua): clang
# deduces and folds differently enough to fail where g++ passes, as in a function template's
# IntegralAction{.Q = 1e6}. Skipped, and passing, without clang++ 19+ on PATH (tools/clang_cxx.sh
# leaves the runners empty) or when the build is clang already (make tests runs them).
CLANG_RUNNERS = clang-tests/build/test_runner.exe clang-tests/build/test_damp_backend.exe clang-tests/build/test_c29_backend.exe \
                clang-tests/build/test_etl_backend.exe
clang-tests:
	@$(TUP) clang-tests
	@$(call run_each,$(CLANG_RUNNERS))
	$(call report_skips,"the refusal cases on clang:clang-tests/build/refusals/*.ok")
	@$(MAKE) --no-print-directory doc-examples

# The filters' suites with -flto (release-checks/lto/Tupfile.lua).
lto-check:
	@$(TUP) release-checks/lto
	$(call run_v3,release-checks/lto/build/test_lto.exe release-checks/lto/build/test_lto_clang.exe)

# The runners at every optimization level (release-checks/flags/Tupfile.lua).
flag-matrix:
	@$(TUP) release-checks/flags
	@$(call run_each,release-checks/flags/build/*/*.exe)

# Format modified and untracked sources (fast everyday path); use `make format-all` for the whole tree.
format:
	@if git rev-parse --is-inside-work-tree >/dev/null 2>&1; then \
		files=$$({ git diff --name-only --diff-filter=ACMR HEAD -- inc tests examples $(wildcard sil); \
			git ls-files --others --exclude-standard -- inc tests examples $(wildcard sil); } \
			| grep -E '\.(cpp|hpp)$$' | grep -v '/build/' | sort -u || true); \
		if [ -n "$$files" ]; then clang-format -i $$files; fi; \
	else \
		$(MAKE) --no-print-directory format-all; \
	fi

format-all:
	@clang-format -i $$(find inc $(wildcard sil) -name '*.hpp') \
		$$(find tests examples -name '*.cpp' -o -name '*.hpp')

compiledb:
	@$(TUP) compiledb

# ---------------------------------------------------------------------------
# Examples
# ---------------------------------------------------------------------------

# Each example run writes its plots under examples/plots/<domain>/ as real tup
# outputs: up to date → skipped; delete a plot or its stamp → it re-runs.
examples: format compiledb
	@$(TUP) examples

# Re-run every example: drop the run stamps and plots, then rebuild.
examples-force:
	@rm -f examples/build/run/*.ok
	@rm -rf examples/plots/control examples/plots/estimation examples/plots/motor
	@$(TUP) examples

# Rewrite the committed design reports after a reviewed change of a design: its diff is the review.
reports:
	@$(TUP) examples/build/cart_pole_report.exe examples/build/scheduled_speed_report.exe
	@cd examples && ./build/cart_pole_report.exe --write && ./build/scheduled_speed_report.exe --write

# Just the headline SIL plots.
sils:
	@$(TUP) examples/plots/control/cart_pole_lqg.html \
		examples/plots/control/pendulum_upright.html \
		examples/plots/estimation/eskf_3d.html

# ---------------------------------------------------------------------------
# Docs and checks
# ---------------------------------------------------------------------------

refs:
	@$(PYTHON) tools/gen_reference.py

docs: refs
	@mkdir -p docs/html
	@doxygen Doxyfile

# The reference site (docs/site/build/): MrDocs reads the headers, tools/gen_site.py writes the pages.
site:
	@$(PYTHON) tools/gen_site.py

# The generator's own tests, on a small library in MrDocs' form (tools/test_gen_site.py): Python alone, about a second.
site-test:
	@$(PYTHON) tools/test_gen_site.py -q

# The site, and a failure on any warning: before a release packs it.
site-check: site-test
	@$(PYTHON) tools/gen_site.py --check

# The user docs to GitHub Pages (wetmelon.github.io/damp): the gh-pages branch, by hand, from main after a merge.
site-publish: site
	@sh tools/site_publish.sh

# The library alone, from the tag README.md names: the headers, the license, and what CMake and PlatformIO
# read, as build/release/damp-library.zip and .tar.gz. autocrlf off, or git on Windows packs CRLF headers.
LIBRARY_FILES = inc LICENSE README.md CMakeLists.txt cmake library.json
release-library:
	@mkdir -p build/release
	@v=$$(sed -n 's/^v\([0-9.]*\) (.*/\1/p' README.md) && for e in zip tar.gz; do \
	    git -c core.autocrlf=false archive --prefix=damp-$$v/ -o build/release/damp-library.$$e v$$v $(LIBRARY_FILES) || exit 1; \
	done && echo "release-library: v$$v in build/release/"

# Every place a release has to reach, and the version each shows (docs/releasing.md): fails when one is behind.
release-status:
	@$(PYTHON) tools/release_status.py --online

# Doxygen house style under inc/damp (member tags, no **bold**, MATLAB notes, @file).
doxygen-style-check:
	@$(PYTHON) tools/doxygen_style_check.py

# docs/design_calls.md's option matrices against each design's option list (<design>_options in
# its header): the check fails on a difference, and option-table rewrites them.
option-table-check:
	@$(PYTHON) tools/option_table.py

# The @code examples in the headers' comments, compiled for syntax with clang (#865), about a minute: part of clang-tests.
doc-examples:
	@$(PYTHON) tools/doc_examples.py

option-table:
	@$(PYTHON) tools/option_table.py --write

# The reference ticks' codegen (checks/codegen/, which tup builds with checks/) against
# checks/codegen/budget.txt: make fails when a tick grows past its row or gains a division, a square
# root or a library call (tools/codegen_budget.py). codegen-budget rewrites the table from the build,
# to commit with the change that moved a tick. A compiler of another version than the table's is
# reported skipped until it does.
codegen-check:
	@$(TUP) checks/codegen
	@$(PYTHON) tools/codegen_budget.py

# With release-checks/codegen/'s builds too: the ticks about an operating point on every compiler and
# core, a soft-float Cortex-M3, TI's compilers for a Cortex-R5F and a C29 (the estimate fence in their
# code too), and the C29 math backend's trig instructions.
codegen-release-check:
	@$(TUP) checks/codegen release-checks/codegen
	@$(PYTHON) tools/fence_check.py release-checks/codegen/build/fence_*.s
	@$(PYTHON) tools/codegen_budget.py --release
	$(call report_skips,$(SKIPPABLE) $(RELEASE_SKIPPABLE))

codegen-budget:
	@$(TUP) checks/codegen release-checks/codegen
	@$(PYTHON) tools/codegen_budget.py --write

# What each reference tick executes on a Cortex-M4F, in an emulator (pip install unicorn capstone): loops and a QP's iterations as often
# as they run, where the budget counts them once. By hand: nothing compares it.
run-ticks:
	@$(PYTHON) tools/run_ticks.py

# Every internal in the detail of the side that calls it (AGENTS.md, `detail` namespaces): no
# ::damp::detail:: in the designs (or mat, sim, ...) but the using-declarations that name a shared
# helper there, and no design::detail:: in the runtimes.
detail-namespace-check:
	@$(PYTHON) tools/detail_namespace_check.py

# No bool template parameter (AGENTS.md, Code style): a parts enum or a two-valued enum class instead.
template-bool-check:
	@$(PYTHON) tools/template_bool_check.py --strict

# No [[nodiscard]] on a function whose return type has it (AGENTS.md, Annotations).
nodiscard-check:
	@$(PYTHON) tools/nodiscard_check.py

# A test constant-evaluates every public design:: and mat:: function (AGENTS.md, Tenets).
constexpr-check:
	@$(PYTHON) tools/constexpr_check.py

# Regenerate REFERENCE*.md and fail if the committed copies are stale. For main: a PR
# leaves REFERENCE*.md alone, so a stacked PR doesn't conflict on them.
reference-check: refs
	@git diff --exit-code -- REFERENCE.md REFERENCE_INDEX.md

# The contract stamps are in the tup DAG (checks/Tupfile.lua); these build only them.
embedded-check:
	@$(TUP) checks/build/embedded.ok

freestanding-check:
	@$(TUP) checks/build/freestanding.ok

workbench-check:
	@$(TUP) checks/build/workbench.ok

nostd-check:
	@$(TUP) checks/build/nostd.ok

# The runtime headers, each preprocessed alone, reach no eigensolver, matrix function or discretization
# (tools/contract_check.sh runtime-includes, which lists the headers).
runtime-includes-check:
	@$(TUP) checks/build/runtime_includes.ok

# No formatting, no examples, no boards; everything else make checks. Needs `tup init` on a fresh clone.
ci: doxygen-style-check option-table-check detail-namespace-check template-bool-check nodiscard-check constexpr-check site-test
	@$(TUP) tests checks
	$(run_checks)
	@$(MAKE) --no-print-directory target-smoke

# ---------------------------------------------------------------------------
# Code hygiene (clang tools)
# ---------------------------------------------------------------------------
# These rewrite sources in place, which tup's input/output tracking forbids, so
# they live here like clang-format.
#
# clang on Windows targets MSVC by default. Point it at the build compiler's
# target and toolchain root (--sysroot) so it analyzes against the same
# libstdc++ regardless of PATH order. The constexpr budget matches .clangd:
# consteval designs in the tests exceed clang's default.
CLANG_TARGET   = $(shell $(GXX) -dumpmachine)
CLANG_SYSROOT  = $(shell $(GXX) -print-libgcc-file-name | sed 's,/lib/gcc/.*,,')
CLANG_ARGS     = --extra-arg=--target=$(CLANG_TARGET) \
                 --extra-arg=--sysroot=$(CLANG_SYSROOT) \
                 --extra-arg=-fbracket-depth=16384 \
                 --extra-arg=-fconstexpr-steps=100000000 \
                 --extra-arg=-Wno-unknown-warning-option

# The compile database without GCC's constexpr budget, an error to clang tools (.clangd removes
# it for the IDE). -Wno-unknown-warning-option covers GCC's warnings, but not this.
# Through sh: make runs a command with no shell syntax directly, and from PowerShell sed is
# only an applet of busybox's sh.
clangdb: compiledb
	@sh -c "sed -i 's/ -fconstexpr-ops-limit=[0-9]*//' compile_commands.json"

# clang-tidy --fix over every .cpp in compile_commands.json and the inc/ headers they use.
# (run-clang-tidy spells its option -extra-arg. It is a Python script whose
# `#!/usr/bin/env python3` shebang fails on Windows, so run it through $(PYTHON).)
# TIDY_CHECKS runs those checks in place of .clang-tidy's:
#   make tidy "TIDY_CHECKS=-*,readability-redundant-typename"
TIDY_CHECKS ?=
tidy: clangdb
	@$(PYTHON) "$$(command -v run-clang-tidy)" -p . -fix -header-filter='inc[/\\].*' $(if $(TIDY_CHECKS),-checks='$(TIDY_CHECKS)') \
		$(subst --extra-arg,-extra-arg,$(CLANG_ARGS)) '\.cpp$$'

# Include hygiene with clang-include-cleaner; IWYU keep/export pragmas apply.
# Scope: every inc/ header (analyzed on its own), tests/*.cpp and every example
# source and header. Excluded: the alternative math backends, which a profile swaps in for
# the default and so clash with it when parsed alone.
#
# The file lists use make's own recursive wildcard, not $(shell find …): from
# PowerShell, make's shell resolves `find` to Windows' find.exe (a text search),
# which silently returns nothing.
rwildcard = $(foreach d,$(wildcard $(1:=/*)),$(call rwildcard,$d,$2) $(filter $(subst *,%,$2),$d))
INCLUDE_CLEANER       = clang-include-cleaner -p . $(CLANG_ARGS)
INCLUDE_CLEANER_FILES = $(filter-out inc/damp/math/damp_backend.hpp inc/damp/math/series_backend.hpp inc/damp/math/c29_backend.hpp, \
                            $(call rwildcard,inc,*.hpp)) \
                        $(wildcard tests/*.cpp) \
                        $(filter-out %/build/%,$(call rwildcard,examples,*.cpp *.hpp))

# Apply its changes (git diff shows them), then re-sort with clang-format. One
# clang-include-cleaner per file, JOBS at a time: each edits only its own file, through
# a temporary file and a rename, so a parse running alongside sees a header either before
# or after its edit. The sub-make gets the clang target and sysroot already worked out,
# or it would run g++ twice per file to find them.
JOBS ?= $(or $(NUMBER_OF_PROCESSORS),$(shell nproc))
fix_includes: clangdb
	@$(MAKE) --no-print-directory -j$(JOBS) -k -O CLANG_TARGET=$(CLANG_TARGET) \
		CLANG_SYSROOT=$(CLANG_SYSROOT) $(INCLUDE_CLEANER_FILES:%=fix_includes/%)
	@$(MAKE) --no-print-directory format

fix_includes/%:
	@$(INCLUDE_CLEANER) --edit $*

# ---------------------------------------------------------------------------
# Targets (embedded)
# ---------------------------------------------------------------------------

# Host compile + run of product sketches against targets/damp_profile.hpp (ETL +
# Damp math); Arduino APIs are stubbed when ARDUINO is undefined. -Itargets comes
# first so config.hpp picks that profile. No PlatformIO needed.
SMOKE_SKETCHES = pid cart_pole
target-smoke:
	@mkdir -p targets/build
	@for s in $(SMOKE_SKETCHES); do \
		$(GXX) -std=c++20 -O3 -Wall -Wextra -static -Iinc -Itargets -Ilibs/etl/include \
			-Iexamples/control/$$s -o targets/build/$${s}_sketch_host.exe \
			examples/control/$$s/$${s}_sketch.cpp \
		&& ./targets/build/$${s}_sketch_host.exe || exit 1; \
	done
	@echo "target-smoke: host compile + run of $(SMOKE_SKETCHES) sketches (ETL profile) OK"

# PlatformIO board builds (needs `pio` on PATH). Default: every env in
# targets/platformio.ini. Subset: make targets ENVS="teensy41 nucleo_g474re"
ENVS ?=
targets:
	@cd targets && pio run -s $(foreach e,$(ENVS),-e $(e))
