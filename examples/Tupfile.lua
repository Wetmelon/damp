-- Parent tup projects: leave CONFIG_DAMP_SELF_BUILD unset so these no-op.
-- Standalone Damp: tup.config sets CONFIG_DAMP_SELF_BUILD=y (see docs/submodule_tup.md).
-- Official Lua API: getconfig("FOO") reads CONFIG_FOO from tup.config.
if tup.getconfig("DAMP_SELF_BUILD") ~= "y" then
    return
end

INCLUDES = '-I.'
INCLUDES += '-I../inc'
INCLUDES += '-I..'   -- repo root (examples may include shared helpers)
INCLUDES += '-isystem../libs'
INCLUDES += '-isystem../libs/fmt/include'
INCLUDES += '-isystem../libs/plotlypp/include'
INCLUDES += '-isystem../libs/json/single_include'

-- Compile all fmt source files into the <fmt> bin so the per-example link can
-- reference them with %<fmt> (bin paths carry the variant prefix correctly;
-- a bare $(var) group does not).
fmt_sources = {'../libs/fmt/src/format.cc', '../libs/fmt/src/os.cc'}
-- Third-party fmt: compile without the Damp warning set
tup.foreach_rule(fmt_sources, '^j^'..CXX..' -c %f '..CXXFLAGS..' '..INCLUDES..' -o %o', {'build/fmt/%B.o', '<fmt>'})

-- Compile every example .cpp: root demos + nested product folders.
-- Basenames must stay unique across the tree (cart_pole_sketch.cpp, …).
-- tup.glob hard-errors on a missing directory (cannot pcall-skip), so this list
-- is only product folders present in *this* tree. Append when adding a demo.
sources = tup.glob('*.cpp')
local product_dirs = {
    'control/cart_pole',
    'control/pendulum',
    'control/reaction_wheel',
    'control/pid',
    'control/lqi',
    'control/lpf',
    'control/signal_chain',
    'control/proportional_valve',
    'control/adaptive_cart',
    'control/workflow_end_to_end',
    'control/adrc',
    'control/heater_mpc',
    'control/heater_lqg',
    'control/relay_autotune',
    'control/grid_sync',
    'control/servo_cascade',
    'control/swing_up',
    'control/trajectory_feedforward',
    'control/scheduled_speed',
    'control/scheduled_mpc',
    'control/current_loop',
    'estimation/eskf',
    'estimation/ins_navigator',
    'estimation/encoder_velocity',
    'estimation/fo_plant_inertia',
    'estimation/joint_inertia',
    'estimation/resonance_notch',
    'motion/arm_on_rail',
    'motion/coordinated_joints',
    'motion/corexy',
    'motion/excavator',
    'motion/flight_simulator',
    'motion/gantry_crane',
    'motion/input_shaper',
    'motion/profile_gallery',
    'motion/six_axis_arm',
    'motion/vehicle_teleop',
    'motor/foc',
    'motor/servo_drive',
    'power/boost',
    'power/grid_inverter',
    'power/totem_pole_pfc',
}
for _, dir in ipairs(product_dirs) do
    for _, f in ipairs(tup.glob(dir .. '/*.cpp')) do
        sources[#sources + 1] = f
    end
end
ex_objs = tup.foreach_rule(sources, '^j^'..CXX..' -c %f '..CXXFLAGS..' '..INCLUDES..' '..WARNINGS..' -o %o', 'build/obj/%B.o')
ex_objs.extra_inputs = {'<fmt>'}

-- Link with g++ (objects before LDFLAGS so -lws2_32 etc. resolve on MinGW). -static, as for the
-- tests: these run in the build, and a shared libstdc++ comes from whatever is first on PATH.
tup.foreach_rule(ex_objs, CXX..' '..CXXFLAGS..' %f %<fmt> '..LDFLAGS..' -static -o %o', 'build/%B.exe')

-- Every product sketch must also compile with clang at its default constexpr budget: the
-- designs are constant-evaluated, and clang's step limit is not GCC's ops limit. Skipped
-- (and passing) without clang++ 19+ on PATH. Runner: tools/clang_budget_check.sh. A clang build
-- has already compiled them at that budget above.
if not string.find(CXX, 'clang', 1, true) then
    local sketches = {}
    for _, f in ipairs(sources) do
        if string.match(f, '_sketch%.cpp$') then
            sketches[#sketches + 1] = f
        end
    end
    tup.foreach_rule(sketches, 'sh ../tools/clang_budget_check.sh '..CXX..' %o %f '..INCLUDES, 'build/clang_budget/%B.ok')
end

-- ---------------------------------------------------------------------------
-- Run each example. Plot HTML under plots/<domain>/ is a *real* tup output of
-- the run rule — up-to-date → no re-run; delete a plot (or the stamp) → that
-- example re-runs. When an example gains/renames/drops a plot, update
-- plot_outputs below.
--
-- plots/js/plotly.min.js is a shared plotlypp side product (written once, reused):
-- exclude with ^ so it is not an undeclared output of every plotter.
--
-- CWD = examples/. Runner: tools/run_example.sh (portable sh; no Python).
-- ---------------------------------------------------------------------------

-- basename (no .exe / path) → files the default main() always writes under plots/
-- Public product set only (match product_dirs above).
local plot_outputs = {
    encoder_velocity_sil = {
        'plots/estimation/encoder_velocity_absolute.html',
        'plots/estimation/encoder_velocity_absolute_reversal.html',
        'plots/estimation/encoder_velocity_hall.html',
        'plots/estimation/encoder_velocity_hall_reversal.html',
    },
    eskf_sil = {'plots/estimation/eskf_3d.html'},
    ins_navigator_sil = {'plots/estimation/ins_navigator_3d.html'},
    joint_inertia_sil = {'plots/estimation/joint_inertia.html'},
    cart_pole_sil = {
        'plots/control/cart_pole_lqg.html',
    },
    swing_up_sil = {
        'plots/control/swing_up.html',
        'plots/control/swing_up_3d.html',
    },
    adrc_sil = {
        'plots/control/adrc_vs_pid.html',
    },
    heater_lqg_sil = {
        'plots/control/heater_lqg.html',
        'plots/control/heater_lqg.csv',
    },
    heater_mpc_sil = {
        'plots/control/heater_mpc.html',
        'plots/control/heater_mpc_preview.html',
    },
    pendulum_sil = {
        'plots/control/pendulum_upright.html',
        'plots/control/pendulum_held.html',
    },
    workflow_end_to_end_sil = {
        'plots/control/workflow_end_to_end_step.html',
        'plots/control/workflow_end_to_end_loop.html',
    },
    grid_sync_sil = {'plots/control/grid_sync.html'},
    arm_on_rail_sil = {'plots/motion/arm_on_rail_3d.html'},
    coordinated_joints_sil = {'plots/motion/coordinated_joints.html'},
    corexy_sil = {'plots/motion/corexy_3d.html'},
    excavator_sil = {'plots/motion/excavator_3d.html'},
    flight_simulator_sil = {'plots/motion/flight_simulator_3d.html'},
    gantry_crane_sil = {
        'plots/motion/gantry_crane.html',
        'plots/motion/gantry_crane_3d.html',
    },
    input_shaper_sil = {'plots/motion/input_shaper.html'},
    profile_gallery = {'plots/motion/profile_gallery.html'},
    six_axis_arm_sil = {'plots/motion/six_axis_arm_3d.html'},
    foc_sil = {
        'plots/motor/foc_current_loop.html',
        'plots/motor/foc_id_iq.html',
    },
    servo_drive_sil = {'plots/motor/servo_drive.html'},
    boost_sil = {
        'plots/power/boost.html',
        'plots/power/boost_ripple.html',
    },
    grid_inverter_sil = {
        'plots/power/grid_inverter.html',
        'plots/power/grid_inverter_dead_time.html',
    },
    totem_pole_pfc_sil = {
        'plots/power/totem_pole_pfc.html',
        'plots/power/totem_pole_pfc_line.html',
    },
}

local function cpp_basename(path)
    local name = path:match('([^/\\]+)$') or path
    return (name:gsub('%.cpp$', ''))
end

for _, src in ipairs(sources) do
    local base = cpp_basename(src)
    local exe = 'build/' .. base .. '.exe'
    local stamp = 'build/run/' .. base .. '.ok'
    local outs = {
        stamp,
        '^plots/js/.*',       -- shared plotly.min.js at plots/js/
        '^plots/.*/js/.*',    -- legacy per-domain copies (write_html now centralizes)
    }
    local plots = plot_outputs[base]
    if plots then
        for _, p in ipairs(plots) do
            outs[#outs + 1] = p
        end
    end
    -- %f is not available outside foreach; name inputs/outputs explicitly.
    -- run script is an input so edits re-trigger.
    tup.rule(
        {exe, '../tools/run_example.sh'},
        'sh ../tools/run_example.sh ' .. exe .. ' ' .. stamp,
        outs
    )
end
