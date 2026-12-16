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
-- The compilers, the cores and the rule are in rules.lua, which release-checks/codegen/ shares: make
-- codegen-release-check adds the point ticks' other builds, a soft-float one and TI's compilers.
--
-- tup.config names the compilers (all optional):
--   CONFIG_CODEGEN_CLANG19=C:/Tools/LLVM-19.1.0/bin/clang++   default clang++-19 on PATH
--   CONFIG_CODEGEN_CLANG=clang++                              default clang++ on PATH
if tup.getconfig("DAMP_SELF_BUILD") ~= "y" then
    return
end

tup.include('rules.lua')

for _, source in ipairs(tup.glob('*.cpp')) do
    for _, build in ipairs(CODEGEN_MATRIX) do
        for _, core in ipairs(CODEGEN_CORES) do
            if codegen_every_make(source, build, core) then
                codegen_rule(source, build.compiler, build.level, core, '../..')
            end
        end
    end
end
