-- Parent tup projects: leave CONFIG_DAMP_SELF_BUILD unset so these no-op.
-- Standalone Damp: tup.config sets CONFIG_DAMP_SELF_BUILD=y (see docs/submodule_tup.md).
-- Official Lua API: getconfig("FOO") reads CONFIG_FOO from tup.config.
if tup.getconfig("DAMP_SELF_BUILD") ~= "y" then
    return
end

-- The test runners again, built with clang whatever CXX is, with the flags a
-- CONFIG_CXX=clang++ build gives them (Tuprules.lua): clang deduces, folds and evaluates at
-- compile time differently enough to fail where g++ passes. Not in the default build: make builds
-- tests, examples and checks, and `make clang-tests` builds this directory and runs the runners.
-- Without clang++ 19+ on PATH every output is empty and make reports the suites skipped
-- (tools/clang_cxx.sh). Not marked for compile_commands.json, which holds the g++ commands.
-- A clang build has already built and run them.
if string.find(CXX, 'clang', 1, true) then
    return
end

tup.include('../tests/runners.lua')
test_runners('..', 'sh ../tools/clang_cxx.sh '..CXX..' %o', CLANG_CXXFLAGS_TEST..' -ffast-math', CLANG_TEST_CXXFLAGS, CLANG_WARNINGS, 'build')

-- The refusal cases (checks/Tupfile.lua) with clang: each misuse refused with its message, and its
-- -DFIXED twin compiled. Skipped (and passing) without clang++ 19+ on PATH, as the runners are.
tup.foreach_rule(
    { '../checks/refusals/*.cpp', extra_inputs = { '../tools/refusal_check.sh', '../tools/clang_cxx.sh' } },
    'sh ../tools/refusal_check.sh --clang '..CXX..' %o %f '..CLANG_CXXFLAGS..CLANG_TEST_CXXFLAGS..' -I../inc',
    'build/refusals/%B.ok'
)
