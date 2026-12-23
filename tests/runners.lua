-- The test runners built with another compiler or other flags than make's own (tests/Tupfile.lua),
-- for clang-tests/ (make clang-tests), release-checks/flags/ (make flag-matrix) and
-- release-checks/lto/ (make lto-check). @p root is the repository from the including Tupfile.

-- The stack Linux gives a program, on Windows too: clang's linker reserves 1 MB there and g++'s 2 MB, and a
-- test that designs an explicit MPC of 176 regions at run time holds more than 1 MB by value.
local STACK = string.find(tup.getconfig('TUP_PLATFORM'), 'win', 1, true) == 1 and ' -Wl,--stack,8388608' or ''

-- Build <build>/<exe>.exe from @p groups, each { sources, flags of its own }.
function test_runner(cxx, flags, groups, build, exe)
    local objs = {}
    for _, group in ipairs(groups) do
        objs += tup.foreach_rule(group[1], cxx..' -c %f '..flags..' '..group[2]..' -o %o', build..'/'..exe..'/%B.o')
    end
    tup.rule(objs, cxx..' '..flags..' '..LDFLAGS..STACK..' -static %f -o %o', build..'/'..exe..'.exe')
end

function suite_includes(root)
    return '-I'..root..'/tests -I'..root..'/inc -I'..root..' -isystem'..root..'/libs -isystem'..root..'/libs/fmt/include '..
        '-isystem'..root..'/libs/plotlypp/include -isystem'..root..'/libs/json/single_include'
end

function fmt_sources(root)
    return { root..'/libs/fmt/src/format.cc', root..'/libs/fmt/src/os.cc' }
end

-- The main suite and the backend runners (tests/damp_backend, tests/c29_backend, tests/etl_backend,
-- each with its own profile first). @p raised is the main suite's constexpr budget, which the
-- DEFAULT_BUDGET_TESTS (Tuprules.lua) do without.
function test_runners(root, cxx, flags, raised, warnings, build)
    local at_default = {}
    for _, f in ipairs(DEFAULT_BUDGET_TESTS) do
        at_default[f] = true
    end
    local raised_sources, default_sources = {}, {}
    for _, f in ipairs(tup.glob(root..'/tests/*.cpp')) do
        local list = at_default[f:match('([^/\\]+)$')] and default_sources or raised_sources
        list[#list + 1] = f
    end
    local includes = suite_includes(root)..' '
    test_runner(cxx, flags, {
        { raised_sources, raised..' '..includes..warnings },
        { default_sources, includes..warnings },
        { fmt_sources(root), includes },
    }, build, 'test_runner')

    local inc = ' -I'..root..'/tests -I'..root..'/inc '
    for _, backend in ipairs({ 'damp_backend', 'c29_backend' }) do
        test_runner(cxx, flags, { { root..'/tests/'..backend..'/*.cpp', '-I'..root..'/tests/'..backend..inc..warnings } }, build, 'test_'..backend)
    end
    test_runner(cxx, flags, { { root..'/tests/etl_backend/*.cpp',
        '-I'..root..'/tests/etl_backend'..inc..'-isystem'..root..'/libs/etl/include '..warnings } }, build, 'test_etl_backend')
end
