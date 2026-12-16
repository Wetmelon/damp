-- The filters' suites linked with -flto (#244), with the build's compiler and with clang, at -O3
-- -ffast-math for x86-64-v3: two copies of an estimate persist across ticks (#174, #183) only where
-- the optimizer sees a tick and its loop together, as a superloop built with -flto lets it. `make
-- lto-check` (part of make release-check) builds and runs them; make does not, since g++'s link takes
-- over a minute. checks/Tupfile.lua links the two-file law of the same issue under make.
if tup.getconfig("DAMP_SELF_BUILD") ~= "y" then
    return
end

tup.include('../../tests/runners.lua')

if not HOST_X86 then
    return
end

local sources = { '../../tests/test_runner.cpp', '../../tests/test_delayed_law.cpp', '../../tests/test_kalman.cpp', '../../tests/test_fixed_gain_observer.cpp' }
local includes = suite_includes('../..')

local function lto_runner(cxx, flags, raised, exe)
    test_runner(cxx, flags..' -ffast-math -flto', { { sources, raised..' '..includes..' -w' }, { fmt_sources('../..'), includes } }, 'build', exe)
end

lto_runner(CXX, CXXFLAGS..V3_FLAGS, '', 'test_lto')
if not string.find(CXX, 'clang', 1, true) then
    lto_runner('sh ../../tools/clang_cxx.sh '..CXX..' %o', CLANG_CXXFLAGS..CLANG_V3_FLAGS, CLANG_TEST_CXXFLAGS, 'test_lto_clang')
end
