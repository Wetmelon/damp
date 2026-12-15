# Damp build driver. tup does the building; make sequences it with the steps tup
# can't own (formatting and other in-place source rewrites, docs, board builds).
#
#   make                 format, build everything, check docs, run all tests  ← final check
#   make tests           build and run the test suites only
#   make clang-tests     build and run the test suites with clang too (not part of make)
#   make examples        build and run the examples
#   make ci              the lean gate: style, tests, contracts, smoke
#   make refs            regenerate REFERENCE*.md: on main after merges, not in a PR
#   make option-table    rewrite docs/design_calls.md's option matrices from the headers
#   make codegen-budget  rewrite checks/codegen/budget.txt from the reference ticks' build
#   make tidy | fix_includes    clang-based hygiene (see "Code hygiene")
#
# On Windows run make from PowerShell or cmd, not Git Bash (see AGENTS.md).

.PHONY: all format format-all compiledb build tests clang-tests examples examples-force sils \
        refs docs site site-publish doxygen-style-check option-table option-table-check detail-namespace-check reference-check embedded-check freestanding-check workbench-check nostd-check runtime-includes-check ci \
        codegen-check codegen-budget clangdb tidy fix_includes target-smoke targets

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

# The three doctest runners: main suite, damp math backend, ETL backend. Then the filtered LQ
# suites built for x86-64-v3 (tests/Tupfile.lua: an x86-64 host only), where the CPU has AVX2 and FMA.
define run_tests
	@./tests/build/test_runner.exe
	@./tests/damp_backend/build/test_damp_backend.exe
	@./tests/etl_backend/build/test_etl_backend.exe
	@if [ -f tests/build/test_v3.exe ]; then \
		macros="$$(echo | $(GXX) -march=native -dM -E -x c++ - 2>/dev/null)"; \
		case "$$macros" in \
			*__AVX2__*__FMA__* | *__FMA__*__AVX2__*) ./tests/build/test_v3.exe ;; \
			*) echo "make: test_v3 did not run (the CPU has no AVX2 and FMA)" ;; \
		esac; \
	fi
endef

# A check whose tool is missing writes a "skipped" stamp and passes (no clang++ 19+, no
# arm-none-eabi-g++, no g++ 13.3). Name each one last, where it is seen, so a pass says what it covered.
SKIPPABLE = "the clang constexpr budget:examples/build/clang_budget/*.ok tests/build/clang_budget/*.ok" \
            "the g++ floor:tests/build/gcc_floor/*.ok" \
            "the ARM asm dumps:checks/build/*.asm" \
            "the pay-for-use check:checks/build/pay_for_use.ok" \
            "the codegen budget on GCC:checks/codegen/build/gcc-*/*.asm" \
            "the codegen budget on clang 19:checks/codegen/build/clang19-*/*.asm" \
            "the codegen budget on the newest clang:checks/codegen/build/clang-*/*.asm" \
            "the two-file law on clang:checks/build/two_file_law_clang.ok"
define report_skips
	@for c in $(SKIPPABLE); do \
		why=$$(cat $${c#*:} 2>/dev/null | grep -m1 '^skipped'); \
		if [ -n "$$why" ]; then echo "make: $${c%%:*} did not run ($$why)"; fi; \
	done
endef

# ---------------------------------------------------------------------------
# Everyday
# ---------------------------------------------------------------------------

# Full build = tests, examples (built and run) and the embedded/freestanding
# contract checks, all in the tup DAG. Not the clang build of the tests (clang-tests/),
# which only make clang-tests builds.
all: format build doxygen-style-check option-table-check detail-namespace-check
	$(run_tests)
	@$(PYTHON) tools/codegen_budget.py
	$(report_skips)

build: format compiledb
	@$(TUP) tests examples checks

tests: format compiledb
	@$(TUP) tests
	$(run_tests)

# The three runners built with clang as well as the build's g++ (clang-tests/Tupfile.lua): clang
# deduces and folds differently enough to fail where g++ passes, as in a function template's
# IntegralAction{.Q = 1e6}. Skipped, and passing, without clang++ 19+ on PATH (tools/clang_cxx.sh
# leaves the runners empty) or when the build is clang already (make tests runs them).
CLANG_RUNNERS = clang-tests/build/test_runner.exe clang-tests/build/test_damp_backend.exe \
                clang-tests/build/test_etl_backend.exe
clang-tests:
	@$(TUP) clang-tests
	@failed=0; for t in $(CLANG_RUNNERS); do \
		if [ ! -s $$t ]; then echo "clang-tests: skipped (no clang++ 19+ on PATH, or the build is clang)"; exit 0; fi; \
		./$$t || failed=1; \
	done; exit $$failed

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

# The user docs to GitHub Pages (wetmelon.github.io/damp): the gh-pages branch, by hand, from main after a merge.
site-publish: site
	@sh tools/site_publish.sh

# Doxygen house style under inc/damp (member tags, no **bold**, MATLAB notes, @file).
doxygen-style-check:
	@$(PYTHON) tools/doxygen_style_check.py

# docs/design_calls.md's option matrices against each design's option list (<design>_options in
# its header): the check fails on a difference, and option-table rewrites them.
option-table-check:
	@$(PYTHON) tools/option_table.py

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

codegen-budget:
	@$(TUP) checks/codegen
	@$(PYTHON) tools/codegen_budget.py --write

# Every internal in the detail of the side that calls it (AGENTS.md, `detail` namespaces): no
# ::damp::detail:: in the designs (or mat, sim, ...) but the using-declarations that name a shared
# helper there, and no design::detail:: in the runtimes.
detail-namespace-check:
	@$(PYTHON) tools/detail_namespace_check.py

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

# law.hpp, preprocessed alone, reaches no eigensolver, SVD, matrix function or discretization
# (tools/contract_check.sh runtime-includes, which lists the headers).
runtime-includes-check:
	@$(TUP) checks/build/runtime_includes.ok

# Lean gate: no formatting, no examples, no boards. Needs `tup init` on a fresh clone.
ci: doxygen-style-check option-table-check detail-namespace-check
	@$(TUP) tests checks/build/embedded.ok checks/build/freestanding.ok checks/build/workbench.ok checks/build/nostd.ok \
		checks/build/runtime_includes.ok
	$(run_tests)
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
INCLUDE_CLEANER_FILES = $(filter-out inc/damp/math/damp_backend.hpp inc/damp/math/series_backend.hpp, \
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
