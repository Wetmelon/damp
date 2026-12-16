-- Parent tup projects: leave CONFIG_DAMP_SELF_BUILD unset so these no-op.
-- Standalone Damp: tup.config sets CONFIG_DAMP_SELF_BUILD=y (see docs/submodule_tup.md).
if tup.getconfig("DAMP_SELF_BUILD") ~= "y" then
    return
end

-- Standalone executable for math/c29_backend.hpp with stand-ins for TI's intrinsics. Apart from
-- the main test runner for the reason tests/damp_backend/Tupfile.lua gives.
INCLUDES = '-I. -I.. -I../../inc'

TEST_CXXFLAGS = CXXFLAGS_TEST..' -ffast-math'

obj = tup.foreach_rule('*.cpp', '^j^'..CXX..' '..TEST_CXXFLAGS..' '..INCLUDES..' '..WARNINGS..' -c %f -o %o', 'build/objs/%B.o')
tup.rule(obj, CXX..' '..TEST_CXXFLAGS..' '..LDFLAGS..' -static %f -o %o', 'build/test_c29_backend.exe')
