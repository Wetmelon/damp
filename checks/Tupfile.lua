-- Host contract stamps + Cortex-M7 asm dumps (incremental).
-- Parent projects: leave CONFIG_DAMP_SELF_BUILD unset so these no-op.
-- Standalone Damp: tup.config sets CONFIG_DAMP_SELF_BUILD=y (see docs/submodule_tup.md).
if tup.getconfig("DAMP_SELF_BUILD") ~= "y" then
    return
end

-- ---------------------------------------------------------------------------
-- Contract stamps (embedded umbrella / freestanding ETL)
-- ---------------------------------------------------------------------------

-- One-level globs (tup does not expand **). List only directories that exist in
-- *this* tree — tup.glob hard-errors on a missing dir (pcall cannot catch it),
-- and this public tree is deliberately sparse (motor/ is the FOC slice).
-- When adding a pack directory, append it here.
local damp_dirs = {
    '../inc/damp',
    '../inc/damp/analysis',
    '../inc/damp/controllers',
    '../inc/damp/design',
    '../inc/damp/encoder',
    '../inc/damp/estimation',
    '../inc/damp/identification',
    '../inc/damp/filters',
    '../inc/damp/kinematics',
    '../inc/damp/math',
    '../inc/damp/matrix',
    '../inc/damp/motor',
    '../inc/damp/power',
    '../inc/damp/simulation',
    '../inc/damp/systems',
    '../inc/damp/thermal',
    '../inc/damp/toolbox',
    '../inc/damp/trajectory',
}

local headers = { '../tools/contract_check.sh' }
for _, d in ipairs(damp_dirs) do
    for _, f in ipairs(tup.glob(d .. '/*.hpp')) do
        headers[#headers + 1] = f
    end
end

-- freestanding: ETL + freestanding math compile + no hosted-std leaks in damp/
-- Headers are *inputs*, so every check re-runs when one changes. Do not list them in an
-- ignore pattern: that drops the dependency. Probe temps live under build/.
tup.rule(
    headers,
    'sh ../tools/contract_check.sh freestanding "' .. CXX .. '" %o',
    {
        'build/freestanding.ok',
        '^build/probe.*',
    }
)

-- embedded: no Damp header reachable from control.hpp includes a heap container header
tup.rule(
    headers,
    'sh ../tools/contract_check.sh embedded "' .. CXX .. '" %o',
    {
        'build/embedded.ok',
        '^build/probe.*',
    }
)

-- workbench: host umbrella compiles as the only include
tup.rule(
    headers,
    'sh ../tools/contract_check.sh workbench "' .. CXX .. '" %o',
    {
        'build/workbench.ok',
        '^build/probe.*',
    }
)

-- nostd: a constexpr design and its tick build and run with no C++ standard headers
tup.rule(
    headers,
    'sh ../tools/contract_check.sh nostd "' .. CXX .. '" %o',
    {
        'build/nostd.ok',
        '^build/probe.*',
    }
)

-- runtime-includes: a runtime header reaches no eigensolver, SVD, matrix function or discretization
tup.rule(
    headers,
    'sh ../tools/contract_check.sh runtime-includes "' .. CXX .. '" %o',
    {
        'build/runtime_includes.ok',
        '^build/probe.*',
    }
)

-- ---------------------------------------------------------------------------
-- Refusals (#108): each case in refusals/ is one misuse a design refuses at compile time. It must
-- fail to compile with the text its first line names, and compile with -DFIXED, the misuse
-- corrected (tools/refusal_check.sh). Syntax only, a case per rule: a few seconds in parallel.
-- make clang-tests runs them with clang too (clang-tests/Tupfile.lua).
-- ---------------------------------------------------------------------------

tup.foreach_rule(
    { 'refusals/*.cpp', extra_inputs = { '../tools/refusal_check.sh' } },
    'sh ../tools/refusal_check.sh "' .. CXX .. '" %o %f ' .. CXXFLAGS .. ' -I../inc',
    'build/refusals/%B.ok'
)

-- ---------------------------------------------------------------------------
-- Default budget (#577): designs that fit g++'s default -fconstexpr-ops-limit, compiled without the
-- one CXXFLAGS gives. Clang counts its steps otherwise, and these are past its default.
-- ---------------------------------------------------------------------------

if not string.find(CXX, 'clang', 1, true) then
    tup.foreach_rule('default_budget/*.cpp', CXX .. ' -std=c++20 -I../inc ' .. WARNINGS .. ' -c %f -o %o', 'build/default_budget/%B.o')
end

-- ---------------------------------------------------------------------------
-- Asm dumps (arm-none-eabi, Cortex-M7) — cycle inspection via cycle_guesser.py
-- Skipped (and passing) without arm-none-eabi-g++ on PATH: tools/arm_asm_dump.sh.
-- ---------------------------------------------------------------------------
-- Every checks/*.cpp compiles here, the doc snippets among them (guide_canonical.cpp,
-- readme_front_door.cpp): a snippet that stops compiling fails make.

local asm_includes = '-I. -I../inc -isystem../libs -isystem../libs/etl/include'
    .. ' -isystem../libs/fmt/include -isystem../libs/plotlypp/include -isystem../libs/json/single_include'

local asm_cxxflags =
    '-std=c++20 -O3 -ffast-math -mcpu=cortex-m7 -mfloat-abi=hard -mfpu=fpv5-d16'
    .. ' -fno-exceptions -fno-rtti -fno-threadsafe-statics'

tup.foreach_rule(
    '*.cpp',
    'sh ../tools/arm_asm_dump.sh %f %o ' .. asm_cxxflags .. ' ' .. WARNINGS .. ' ' .. asm_includes
        .. ' -ffunction-sections -fdata-sections',
    { 'build/%B.asm', '^build/.*\\.o$' }
)

-- Pay only for what you use (#221): every option a design leaves out costs its tick no code. The
-- check compares each tick with its bare twin in one build, so it holds on any compiler version.
-- Skipped (and passing) without arm-none-eabi-g++ on PATH, as the asm dumps are.
tup.rule(
    { 'pay_for_use.cpp', '../tools/pay_for_use_check.sh' },
    'sh ../tools/pay_for_use_check.sh pay_for_use.cpp %o ' .. asm_cxxflags .. ' ' .. WARNINGS .. ' ' .. asm_includes
        .. ' -ffunction-sections -fdata-sections',
    { 'build/pay_for_use.ok', '^build/pay_for_use-sizes\\..*' }
)

-- The firmware's checksum is the reviewed report's (#565): the target's compiler makes the cart-pole's
-- design with the law_crc its committed report prints. Skipped (and passing) without
-- arm-none-eabi-g++ on PATH, as the asm dumps are.
tup.rule(
    { 'target_crc/cart_pole.cpp', '../examples/control/cart_pole/cart_pole_report.txt', '../tools/target_crc_check.sh' },
    'sh ../tools/target_crc_check.sh target_crc/cart_pole.cpp ../examples/control/cart_pole/cart_pole_report.txt %o '
        .. asm_cxxflags .. ' ' .. WARNINGS .. ' ' .. asm_includes,
    { 'build/target_crc.ok' }
)

-- The estimate fence in each runtime's generated code (#174, #333), which tools/fence_check.py reads
-- for make: g++'s last RTL dump (an empty asm leaves no trace in its assembly) and clang's assembly
-- with line numbers. For x86-64-v3, where g++ once carried an estimate twice, on an x86-64 host, and
-- for a Cortex-M7, with the codegen budget's newest clang there (codegen/rules.lua). TI's compilers
-- are in release-checks/codegen/. A missing compiler's dump is empty or says "skipped", and make
-- names it.
tup.include('codegen/rules.lua')
local fence_flags = '-std=c++20 -O3 -ffast-math -march=x86-64-v3 -I../inc'
local host_x86 = tup.getconfig('TUP_ARCH') == 'x86_64'

tup.rule(
    'fence/fence.cpp',
    'sh ../tools/fence_dump.sh arm-none-eabi-g++ %o %f ' .. asm_cxxflags .. ' ' .. asm_includes,
    { 'build/fence_m7.rtl', '^build/fence_m7\\.s$' }
)
fence_rule(CODEGEN_CLANG, CODEGEN_M7, '..')
if host_x86 then
    tup.rule(
        'fence/fence.cpp',
        'sh ../tools/clang_cxx.sh ' .. CXX .. ' %o ' .. fence_flags .. ' ' .. CXXFLAGS_CLANG .. ' -gline-tables-only -S %f -o %o',
        'build/fence_clang.s'
    )
end
if host_x86 and not string.find(CXX, 'clang', 1, true) then
    tup.rule(
        'fence/fence.cpp',
        'sh ../tools/fence_dump.sh ' .. CXX .. ' %o %f ' .. fence_flags,
        { 'build/fence_gcc.rtl', '^build/fence_gcc\\.s$' }
    )
end

-- ---------------------------------------------------------------------------
-- Two files, one law (#244): two_file_law/ shares an `inline constexpr` design through a header,
-- defines its Law in law.cpp and ticks it in isr.cpp, as firmware with an ISR does. Linked with
-- -flto by the build's compiler and by clang, then run: make fails when either link fails or the
-- ISR's commands are not the law's (two_file_law/law.hpp says why the design is inline). The clang
-- build is skipped (and passes) without clang++ 19+ on PATH (tools/clang_cxx.sh), and needs no
-- second run on a clang build.
-- ---------------------------------------------------------------------------

local two_file_law = { 'two_file_law/law.cpp', 'two_file_law/isr.cpp' }
local two_file_law_flags = '-ffast-math -flto -static -I../inc'

local function run_two_file_law(exe, skip_empty)
    local stamp = exe:gsub('%.exe$', '.ok')
    tup.rule({ exe, '../tools/run_example.sh' }, 'sh ../tools/run_example.sh ' .. exe .. ' ' .. stamp .. (skip_empty and ' skip-empty' or ''), stamp)
end

tup.rule(
    two_file_law,
    CXX .. ' ' .. CXXFLAGS .. two_file_law_flags .. ' ' .. WARNINGS .. ' ' .. LDFLAGS .. ' %f -o %o',
    'build/two_file_law.exe'
)
run_two_file_law('build/two_file_law.exe')

if not string.find(CXX, 'clang', 1, true) then
    tup.rule(
        two_file_law,
        'sh ../tools/clang_cxx.sh ' .. CXX .. ' %o ' .. CLANG_CXXFLAGS .. two_file_law_flags .. ' ' .. CLANG_WARNINGS
            .. ' ' .. LDFLAGS .. ' %f -o %o',
        'build/two_file_law_clang.exe'
    )
    run_two_file_law('build/two_file_law_clang.exe', true)
end

-- ---------------------------------------------------------------------------
-- Two files that each name their design kRes (#774): law_twins/twins.cpp holds a design per family
-- that deploys as a Law, and is built twice, with other numbers, then linked and run, at -O0 and at
-- -Os. make fails when a law ticks with the other file's design, which g++ 14 gave it until a design's
-- name in its Law held its numbers (detail::named). At -O0 the file has more sections than a plain
-- COFF object holds, 32768.
-- ---------------------------------------------------------------------------

local big_obj = string.find(tup.getconfig('TUP_PLATFORM'), 'win', 1, true) and '-Wa,-mbig-obj ' or ''
for _, opt in ipairs({ 'O0', 'Os' }) do
    local twins = 'build/law_twins_' .. opt
    for file = 0, 1 do
        tup.rule(
            'law_twins/twins.cpp',
            CXX .. ' -std=c++20 -' .. opt .. ' -ffunction-sections -fdata-sections ' .. big_obj .. (string.find(CXX, 'clang', 1, true) and CXXFLAGS_CLANG or CXXFLAGS_GCC)
                .. '-DTWIN=' .. file .. ' -I../inc ' .. WARNINGS .. ' -c %f -o %o',
            twins .. '_' .. file .. '.o'
        )
    end
    tup.rule({ twins .. '_0.o', twins .. '_1.o' }, CXX .. ' -static %f ' .. LDFLAGS .. ' -o %o', twins .. '.exe')
    tup.rule({ twins .. '.exe', '../tools/run_example.sh' }, 'sh ../tools/run_example.sh ' .. twins .. '.exe %o', twins .. '.ok')
end
