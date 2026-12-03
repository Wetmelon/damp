-- The codegen budget (#307): each reference tick here (*.cpp, one per translation unit, as a
-- firmware build has one law per file) compiled for a Cortex-M at the levels users ship, and
-- disassembled to build/<compiler>-<level>-<core>/<tick>.asm. tools/codegen_budget.py reads those
-- against budget.txt: make fails when a tick grows past its budget or gains a division, a square
-- root or a library call, and make codegen-budget rewrites the table.
--
-- The matrix: arm-none-eabi-g++ at -O2, -O3 and -Os, and clang at -O2, both the oldest clang Damp
-- supports (19) and the newest on hand, each for a Cortex-M33 (FPv5, single precision), a
-- Cortex-M4F (FPv4, single precision) and a Cortex-M7 (FPv5, double precision). Each compiler is
-- skipped (and passes) when it is missing, as the asm dumps are: tools/arm_asm_dump.sh.
--
-- tup.config names the clang compilers (both optional):
--   CONFIG_CODEGEN_CLANG19=C:/Tools/LLVM-19.1.0/bin/clang++   default clang++-19 on PATH
--   CONFIG_CODEGEN_CLANG=clang++                              default clang++ on PATH
if tup.getconfig("DAMP_SELF_BUILD") ~= "y" then
    return
end

local includes = '-I.. -I../../inc -isystem../../libs -isystem../../libs/etl/include'

-- The ticks are built as firmware is: fast-math, no exceptions or RTTI, a section per function.
local common = '-std=c++20 -ffast-math -fno-exceptions -fno-rtti -fno-threadsafe-statics -ffunction-sections -fdata-sections'

local cores = {
    { name = 'm33', flags = '-mcpu=cortex-m33 -mthumb -mfloat-abi=hard -mfpu=fpv5-sp-d16' },
    { name = 'm4f', flags = '-mcpu=cortex-m4 -mthumb -mfloat-abi=hard -mfpu=fpv4-sp-d16' },
    { name = 'm7', flags = '-mcpu=cortex-m7 -mthumb -mfloat-abi=hard -mfpu=fpv5-d16' },
}

local function config_or(key, default)
    local value = tup.getconfig(key)
    if value == '' then
        return default
    end
    return value
end

-- The constexpr budgets: the OFMPC's design (51 rows on a 9-state model) takes 2^28 of GCC's
-- operations, four times the tests', and fits clang's under the tests' -fconstexpr-steps.
local gcc_flags = WARNINGS_COMMON .. ' ' .. WARNINGS_GCC .. ' -fconstexpr-ops-limit=268435456'
local clang_flags = CLANG_WARNINGS .. ' ' .. CXXFLAGS_CLANG .. CLANG_TEST_CXXFLAGS

local compilers = {
    { role = 'gcc', driver = '', levels = { 'O2', 'O3', 'Os' }, flags = gcc_flags },
    { role = 'clang19', driver = '--cxx "' .. config_or('CODEGEN_CLANG19', 'clang++-19') .. '" ', levels = { 'O2' }, flags = clang_flags },
    { role = 'clang', driver = '--cxx "' .. config_or('CODEGEN_CLANG', 'clang++') .. '" ', levels = { 'O2' }, flags = clang_flags },
}

for _, compiler in ipairs(compilers) do
    for _, level in ipairs(compiler.levels) do
        for _, core in ipairs(cores) do
            local build = 'build/' .. compiler.role .. '-' .. level .. '-' .. core.name
            tup.foreach_rule(
                '*.cpp',
                'sh ../../tools/arm_asm_dump.sh ' .. compiler.driver .. '--mangled %f %o -' .. level .. ' ' .. core.flags
                    .. ' ' .. common .. ' ' .. compiler.flags .. ' ' .. includes,
                { build .. '/%B.asm', '^' .. build .. '/.*\\.(o|rsp)$' }
            )
        end
    end
end
