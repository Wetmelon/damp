-- The flag matrix (#426): the test runners with g++ at -O1, -O2, -O3 and -Os and with clang at
-- those and -Oz, each with and without -ffast-math. `make flag-matrix` (part of make release-check)
-- builds and runs them; make does not. -O1 -ffast-math is make's own build, and make clang-tests',
-- so it is not repeated. An optimization level decides what folds at compile time, and a fault can
-- show at one level alone (#166). No warnings: make reads them. One set by hand, from here:
--   tup release-checks/flags/build/gcc-Os-fast
-- Without clang++ 19+ the clang runners are empty, and skipped (tools/clang_cxx.sh). Not on a clang
-- build, which has no g++ to name.
if tup.getconfig("DAMP_SELF_BUILD") ~= "y" or string.find(CXX, 'clang', 1, true) then
    return
end

tup.include('../../tests/runners.lua')

-- At -Os g++ gives the estimators' contract suite more sections than a Windows object holds (32,768)
-- without -mbig-obj.
local big_obj = string.find(tup.getconfig('TUP_PLATFORM'), 'win', 1, true) and ' -Wa,-mbig-obj' or ''

local CLANG = 'sh ../../tools/clang_cxx.sh '..CXX..' %o'
for _, c in ipairs({
    { name = 'gcc', cxx = CXX, flags = CXXFLAGS_TEST, raised = '', levels = { 'O1', 'O2', 'O3', 'Os' } },
    { name = 'clang', cxx = CLANG, flags = CLANG_CXXFLAGS_TEST, raised = CLANG_TEST_CXXFLAGS, levels = { 'O1', 'O2', 'O3', 'Os', 'Oz' } },
}) do
    for _, level in ipairs(c.levels) do
        local flags = c.flags..(c.name == 'gcc' and level == 'Os' and big_obj or '')
        test_runners('../..', c.cxx, flags..' -'..level, c.raised, '-w', 'build/'..c.name..'-'..level)
        if level ~= 'O1' then
            test_runners('../..', c.cxx, flags..' -'..level..' -ffast-math', c.raised, '-w', 'build/'..c.name..'-'..level..'-fast')
        end
    end
end
