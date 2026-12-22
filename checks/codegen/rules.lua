-- The codegen budget's compilers, cores and the one rule that compiles a reference tick (#307),
-- shared by checks/codegen/Tupfile.lua (every make) and release-checks/codegen/Tupfile.lua (make
-- codegen-release-check), which include it. The estimate fence's dumps on the same compilers too
-- (#493), which checks/Tupfile.lua and release-checks/codegen/Tupfile.lua build.

-- The ticks are built as firmware is: fast-math, no exceptions or RTTI, a section per function.
local common = '-std=c++20 -ffast-math -fno-exceptions -fno-rtti -fno-threadsafe-statics -ffunction-sections -fdata-sections'

CODEGEN_M7 = { name = 'm7', flags = '-mcpu=cortex-m7 -mthumb -mfloat-abi=hard -mfpu=fpv5-d16' }
CODEGEN_CORES = {
    { name = 'm33', flags = '-mcpu=cortex-m33 -mthumb -mfloat-abi=hard -mfpu=fpv5-sp-d16' },
    { name = 'm4f', flags = '-mcpu=cortex-m4 -mthumb -mfloat-abi=hard -mfpu=fpv4-sp-d16' },
    CODEGEN_M7,
}

local function config_or(key, default)
    local value = tup.getconfig(key)
    if value == '' then
        return default
    end
    return value
end

-- The constexpr budgets: the MPC's design (51 rows on a 9-state model) takes 2^28 of GCC's
-- operations, four times the tests', and fits clang's under the tests' -fconstexpr-steps.
local gcc_flags = WARNINGS_COMMON .. ' ' .. WARNINGS_GCC .. ' -fconstexpr-ops-limit=268435456'
local clang_flags = CLANG_WARNINGS .. ' ' .. CXXFLAGS_CLANG .. CLANG_TEST_CXXFLAGS

CODEGEN_GCC = { role = 'gcc', driver = '', flags = gcc_flags }
CODEGEN_CLANG19 = { role = 'clang19', driver = '--cxx "' .. config_or('CODEGEN_CLANG19', 'clang++-19') .. '" ', flags = clang_flags }
CODEGEN_CLANG = { role = 'clang', driver = '--cxx "' .. config_or('CODEGEN_CLANG', 'clang++') .. '" ', flags = clang_flags }
CODEGEN_TI_ARM = { role = 'tiarm', driver = '--ti "' .. config_or('TI_ARM_CLANG', 'tiarmclang') .. '" ', flags = clang_flags }
CODEGEN_TI_C29 = { role = 'c29', driver = '--ti "' .. config_or('TI_C29_CLANG', 'c29clang') .. '" ', flags = clang_flags }

-- The compilers and levels every tick is built with on each of CODEGEN_CORES.
CODEGEN_MATRIX = {
    { compiler = CODEGEN_GCC, level = 'O2' },
    { compiler = CODEGEN_GCC, level = 'O3' },
    { compiler = CODEGEN_GCC, level = 'Os' },
    { compiler = CODEGEN_CLANG19, level = 'O2' },
    { compiler = CODEGEN_CLANG, level = 'O2' },
}

-- A reference tick about an operating point (#402). Each takes as long to compile as the law it
-- repeats, so every make builds it once, for the M7 at GCC -O2, and make codegen-release-check the rest.
function codegen_is_point(source)
    return source:match('_point%.cpp$') ~= nil
end

-- Whether every make builds @p source with @p build of CODEGEN_MATRIX for @p core.
function codegen_every_make(source, build, core)
    return not codegen_is_point(source) or (build.compiler == CODEGEN_GCC and build.level == 'O2' and core.name == 'm7')
end

-- The include flags; @p root is the repository from the including Tupfile's directory.
local function includes(root)
    return ' -I' .. root .. '/checks -I' .. root .. '/inc -isystem' .. root .. '/libs -isystem' .. root .. '/libs/etl/include'
end

-- Compile and disassemble @p source to build/<role>-<level>-<core>/<tick>.asm; @p root is the
-- repository from the including Tupfile's directory.
function codegen_rule(source, compiler, level, core, root)
    local build = 'build/' .. compiler.role .. '-' .. level .. '-' .. core.name
    tup.foreach_rule(
        source,
        'sh ' .. root .. '/tools/arm_asm_dump.sh ' .. compiler.driver .. '--mangled %f %o -' .. level .. ' ' .. core.flags
            .. ' ' .. common .. ' ' .. compiler.flags .. includes(root),
        { build .. '/%B.asm', '^' .. build .. '/.*\\.(o|rsp)$' }
    )
end

-- The assembly of checks/fence/fence.cpp by @p compiler, a clang, to build/fence_<role>_<core>.s, for
-- tools/fence_check.py.
function fence_rule(compiler, core, root)
    local out = 'build/fence_' .. compiler.role .. '_' .. core.name
    tup.rule(
        root .. '/checks/fence/fence.cpp',
        'sh ' .. root .. '/tools/arm_asm_dump.sh ' .. compiler.driver .. '--asm %f %o -O3 ' .. core.flags
            .. ' ' .. common .. ' ' .. compiler.flags .. includes(root),
        { out .. '.s', '^' .. out .. '\\.rsp$' }
    )
end
