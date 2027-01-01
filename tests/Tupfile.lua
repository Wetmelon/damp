-- Parent tup projects: leave CONFIG_DAMP_SELF_BUILD unset so these no-op.
-- Standalone Damp: tup.config sets CONFIG_DAMP_SELF_BUILD=y (see docs/submodule_tup.md).
-- Official Lua API: getconfig("FOO") reads CONFIG_FOO from tup.config.
if tup.getconfig("DAMP_SELF_BUILD") ~= "y" then
    return
end

INCLUDES = '-I.'
INCLUDES += '-I../inc'
INCLUDES += '-I..'   -- sil/ host plant ODEs (not embeddable)
-- Third-party: -isystem so their headers are not held to our -W* set.
INCLUDES += '-isystem../libs'
INCLUDES += '-isystem../libs/fmt/include'
INCLUDES += '-isystem../libs/plotlypp/include'
INCLUDES += '-isystem../libs/json/single_include'

-- The test runner builds with -ffast-math by default. Constexpr static_asserts
-- across the library act as a tripwire for the property that compile-time
-- evaluation stays IEEE-strict even when the optimizer is set to fast-math. If
-- a future toolchain leaks fast-math into constant evaluation, the suite will
-- fail on the next build. Drop the flag here to spot-check strict-IEEE runtime
-- behavior, or lower -O for precision investigations.
--
-- CXXFLAGS_TEST builds the main suite at -O1 -ffast-math (#166); test_v3 below stays at -O3.
TEST_CXXFLAGS = CXXFLAGS_TEST..' -ffast-math'
V3_CXXFLAGS = CXXFLAGS..' -ffast-math'
TEST_LDFLAGS = LDFLAGS

-- clang's constexpr budget: CLANG_TEST_CXXFLAGS in Tuprules.lua, for every file but the
-- DEFAULT_BUDGET_TESTS, which build at clang's default as a product sketch does.
local clang = string.find(CXX, 'clang', 1, true)
local DEFAULT_BUDGET_CXXFLAGS = TEST_CXXFLAGS
if clang then
    TEST_CXXFLAGS = TEST_CXXFLAGS..' '..CLANG_TEST_CXXFLAGS
end
local at_default = {}
for _, f in ipairs(DEFAULT_BUDGET_TESTS) do
    at_default[f] = true
end
-- Built without -ffast-math, which would take out the rounding they look for: a memory kept as a
-- difference from a far point (#626). test_v3 below has their -O3 -ffast-math build.
local IEEE_TESTS = {'test_siso_point.cpp'}
local is_ieee = {}
for _, f in ipairs(IEEE_TESTS) do
    is_ieee[f] = true
end
local raised_sources = {}
for _, f in ipairs(tup.glob('*.cpp')) do
    local name = f:match('([^/\\]+)$')
    if not at_default[name] and not is_ieee[name] then
        raised_sources[#raised_sources + 1] = f
    end
end

-- Compile all .cpp files in the tests directory
objs = tup.foreach_rule(raised_sources, '^j^'..CXX..' -c %f '..TEST_CXXFLAGS..' '..INCLUDES..' '..WARNINGS..' -o %o', 'build/objs/%B.o')
objs += tup.foreach_rule(DEFAULT_BUDGET_TESTS, '^j^'..CXX..' -c %f '..DEFAULT_BUDGET_CXXFLAGS..' '..INCLUDES..' '..WARNINGS..' -o %o', 'build/objs/%B.o')
objs += tup.foreach_rule(IEEE_TESTS, '^j^'..CXX..' -c %f '..TEST_CXXFLAGS..' -fno-fast-math '..INCLUDES..' '..WARNINGS..' -o %o', 'build/objs/%B.o')

-- A g++ build checks the DEFAULT_BUDGET_TESTS with clang at its default budget, as it checks the
-- product sketches (examples/Tupfile.lua). Skipped (and passing) without clang++ 19+ on PATH.
if not clang then
    tup.foreach_rule(DEFAULT_BUDGET_TESTS, 'sh ../tools/clang_budget_check.sh '..CXX..' %o %f '..INCLUDES, 'build/clang_budget/%B.ok')
end

-- The g++ floor (AGENTS.md: 13.3) compiles, syntax only, the tests of what older g++ rejects: a
-- law deduced through LQR, LQI, LQG and LQGI (g++ 11 and 12 do not deduce it) and float designs
-- that bit-cast a float under constant evaluation (g++ 11 and 13.2), and planned moves converted there (13.3). With g++'s flags whatever
-- CXX is. Skipped (and passing) without g++ 13.3 at CONFIG_GCC_FLOOR: tools/gcc_floor_check.sh.
local GCC_FLOOR_TESTS = {'test_constant_law.cpp', 'test_move_law.cpp', 'test_snap_limit.cpp', 'test_lqr.cpp', 'test_lqi.cpp', 'test_lqg.cpp', 'test_lqgi.cpp', 'test_relay_autotune.cpp', 'test_eskf.cpp', 'test_estimator_contract.cpp'}
local gcc_floor = tup.getconfig('GCC_FLOOR')
if gcc_floor == '' then
    gcc_floor = 'g++-13'
end
tup.foreach_rule(GCC_FLOOR_TESTS, 'sh ../tools/gcc_floor_check.sh "'..gcc_floor..'" %o %f '..CXXFLAGS_COMMON..CXXFLAGS_GCC..'-ffast-math '..INCLUDES..' '..WARNINGS_COMMON..' '..WARNINGS_GCC, 'build/gcc_floor/%B.ok')

-- Compile all fmt source files (third-party: do not apply the Damp warning set)
fmt_sources = {'../libs/fmt/src/format.cc', '../libs/fmt/src/os.cc'}
objs += tup.foreach_rule(fmt_sources, '^j^'..CXX..' -c %f '..TEST_CXXFLAGS..' '..INCLUDES..' -Wno-error -o %o', 'build/objs/fmt/%B.o')

-- Link with g++
tup.rule(objs, CXX..' '..TEST_CXXFLAGS..' '..TEST_LDFLAGS..' -static %f -o %o', 'build/test_runner.exe')

-- The suites of the filters and the filtered LQ laws again, built for x86-64-v3 at the same -O3
-- -ffast-math: with AVX2 g++ vectorizes a law's loop, and it fuses multiply-adds as a Cortex-M4F/M7
-- does. There it once carried a filter's estimate twice (FixedGainObserver::update). Every runtime
-- that corrects an estimate with its innovation now runs on detail::correct_estimate
-- (estimation/detail/estimate.hpp), and each one's suite is here. On an x86-64 host only; make
-- runs the runner where the CPU has AVX2 and FMA. Not marked for compile_commands.json, which holds
-- each file's command once.
if HOST_X86 then
    local v3_sources = {
        'test_delayed_law.cpp', 'test_fixed_gain_observer.cpp', 'test_lqgi.cpp', 'test_lqg_offset_free.cpp', 'test_operating_point_design.cpp', 'test_operating_point_qp.cpp',
        'test_operating_point_mhe.cpp', 'test_operating_point_inverse.cpp', 'test_siso_point.cpp',
        'test_kalman.cpp', 'test_sqrt_kalman.cpp', 'test_kalman_estimator.cpp', 'test_ekf.cpp', 'test_ukf.cpp', 'test_discrete_model.cpp', 'test_kalman_gate.cpp', 'test_kalman_time_varying.cpp',
        'test_eso.cpp', 'test_adrc.cpp', 'test_mhe.cpp', 'test_mhe_arrival.cpp', 'test_mhe_gate.cpp', 'test_eskf.cpp', 'test_sensor_fusion.cpp', 'test_ins_eskf.cpp',
        'test_pll.cpp', 'test_sogi.cpp', 'test_encoder.cpp', 'test_differentiator.cpp', 'test_turns.cpp', 'test_rls.cpp', 'test_parameter_estimation.cpp',
        'test_explicit_mpc.cpp', -- no filter: a design whose LPs rounding once turned at -O3 alone (#603)
    }
    local v3_objs = tup.foreach_rule(v3_sources, CXX..' -c %f '..V3_CXXFLAGS..' '..V3_FLAGS..' '..INCLUDES..' '..WARNINGS..' -o %o', 'build/v3/%B.o')
    v3_objs += 'build/objs/test_runner.o'
    tup.rule(v3_objs, CXX..' '..V3_CXXFLAGS..' '..TEST_LDFLAGS..' -static %f -o %o', 'build/test_v3.exe')
end

-- Run test executable
-- tup.frule{inputs = 'build/test_runner.exe', command = './%f', outputs = {}}
