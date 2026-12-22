-- The codegen budget's slower builds (#402, #342), on the rules of checks/codegen/rules.lua: make
-- builds tests, examples and checks, not this directory, and `make codegen-release-check` (part of
-- a release's checks) builds it and compares it with checks/codegen/budget.txt. A row only this
-- directory builds is release_only() in tools/codegen_budget.py.
--
--   the ticks about an operating point  every compiler, level and core but the one make builds
--   lqg and mpc, with and without one   GCC -O2 for a soft-float Cortex-M3, where detail::formed's
--                                       fence goes through memory
--   every tick                          TI's compilers at -O2, for a Cortex-R5F and a C29
--
-- The estimate fence in each runtime's code from TI's compilers (#493), at -O3 for the same two cores,
-- which tools/fence_check.py reads.
--
-- And the C29 math backend (#489): a tick on it uses the CPU's trig instructions and calls nothing.
--
-- tup.config names TI's compilers (a missing one is skipped, and passes):
--   CONFIG_TI_ARM_CLANG=C:/Tools/.../bin/tiarmclang.exe   default tiarmclang on PATH
--   CONFIG_TI_C29_CLANG=C:/Tools/.../bin/c29clang.exe     default c29clang on PATH
if tup.getconfig("DAMP_SELF_BUILD") ~= "y" then
    return
end

tup.include('../../checks/codegen/rules.lua')

local TICKS = '../../checks/codegen/'
local M3_SOFT = { name = 'm3soft', flags = '-mcpu=cortex-m3 -mthumb -mfloat-abi=soft' }
local R5F = { name = 'r5f', flags = '-mcpu=cortex-r5 -mthumb -mfloat-abi=hard -mfpu=vfpv3-d16' }
local C29 = { name = 'c29', flags = '-mcpu=c29.c0 -mfpu=f32' }

for _, source in ipairs(tup.glob(TICKS .. '*.cpp')) do
    if codegen_is_point(source) then
        for _, build in ipairs(CODEGEN_MATRIX) do
            for _, core in ipairs(CODEGEN_CORES) do
                if not codegen_every_make(source, build, core) then
                    codegen_rule(source, build.compiler, build.level, core, '../..')
                end
            end
        end
    end
    codegen_rule(source, CODEGEN_TI_ARM, 'O2', R5F, '../..')
    codegen_rule(source, CODEGEN_TI_C29, 'O2', C29, '../..')
end

for _, tick in ipairs({ 'lqg', 'lqg_point', 'mpc', 'mpc_point' }) do
    codegen_rule(TICKS .. tick .. '.cpp', CODEGEN_GCC, 'O2', M3_SOFT, '../..')
end

fence_rule(CODEGEN_TI_ARM, R5F, '../..')
fence_rule(CODEGEN_TI_C29, C29, '../..')

local c29clang = tup.getconfig('TI_C29_CLANG')
if c29clang == '' then
    c29clang = 'c29clang'
end
tup.rule(
    { '../../checks/c29/foc_tick.cpp', '../../tools/c29_trig_check.sh' },
    'sh ../../tools/c29_trig_check.sh "' .. c29clang .. '" release-checks/codegen/%o',
    'build/c29_trig.ok'
)
