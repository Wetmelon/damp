#!/usr/bin/env python3
"""Damp's reference site: a page per design function, option, spec, and runtime, written from the headers.

MrDocs (Clang) reads inc/damp into XML, tools/option_table.py gives each design's option list,
and this script writes static HTML into docs/site/build/, ready for GitHub Pages:

    docs/site/build/index.html             the front page: README.md's own words, how to get the library, the topics, and where to get help
    docs/site/build/designs.html           Topics: a card per topic
    docs/site/build/topic.<slug>.html      one per topic: its designs, runtimes, blocks, options, and specs, a line each
    docs/site/build/search.js              what the sidebar's search reads: every page, every doc's headings, and every public name
    docs/site/build/reference.html         every public name by domain, REFERENCE.md (tools/gen_reference.py)
    docs/site/build/reference-index.html   every public name from A to Z, REFERENCE_INDEX.md
    docs/site/build/guide.html, …          the Markdown docs in DOCS, so the site reads offline (markdown-it-py)
    docs/site/build/damp-docs.html         every page on one page, to read or print; damp-docs.zip and damp-docs.tar.gz, the whole site
    docs/site/build/sitemap.xml            every page but the single-page edition, for search engines
    docs/site/build/<page>.md              each page as Markdown, without the site around it, for AI assistants
    docs/site/build/llms.txt               docs/site/llms.md: how to write Damp code, and a line on each page (llmstxt.org)
    docs/site/build/llms-full.txt          the docs, and what a call needs of every design, option, and spec, in one file
    docs/site/build/options.html           every option type, by category
    docs/site/build/gallery.html           the examples' 3D animations, from docs/site/gallery.md and examples/plots/, where `make` writes them
    docs/site/build/at-a-glance.html       every design call, its specs, and its runtime, from docs/site/at_a_glance.md
    docs/site/build/specs.html             every spec type, by category
    docs/site/build/design.<name>.html     one per public design:: function
    docs/site/build/option.<Type>.html     one per option type those designs take
    docs/site/build/spec.<Type>.html       one per spec type: a cost, poles, a gain, a rule, or a *Spec, the argument a design reads its gain from
    docs/site/build/runtime.<Type>.html    one per runtime: a law, an estimator, a filter, a test signal, with its object functions
    docs/site/build/block.<slug>.html      one per entry of BLOCKS: the types and functions of the toolbox's and encoders' headers

The text is the headers' Doxygen, as MrDocs parses it: a paragraph, a list, @f$ and @f[ math, a code
block, @note, @see, @param, @tparam, @return, @ref, and @par Title for a heading. MrDocs parses no
Markdown heading or table; code_tables() carries the tables past it. A runtime's table headed
"Member" leads its Object functions.

CATEGORIES places every design function, option, spec, and runtime in the nav, and BLOCKS every header of
the toolbox and the encoders; one they do not place stops the run. Printed as warnings: a template
argument the caller spells (one in no parameter's type, not a pack) without a @tparam, a design with a
status and no @par Errors, and a runtime's public function with no @brief and no row in its Member table.

MrDocs: --mrdocs PATH, else $MRDOCS, else the newest C:/Tools/MrDocs-*/bin/mrdocs.exe, else mrdocs on PATH.

Usage (from repo root):
  python3 tools/gen_site.py             # or: make site
  py -3 tools/gen_site.py --mrdocs C:/Tools/MrDocs-0.8.0/bin/mrdocs.exe
"""
from __future__ import annotations

import argparse
import concurrent.futures
import functools
import glob
import html
import http.client
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import textwrap
import urllib.parse
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path
from typing import NamedTuple

ROOT = Path(__file__).resolve().parents[1]
INC = ROOT / "inc"
SITE = ROOT / "docs" / "site"
BUILD = Path(os.environ["DAMP_SITE_BUILD"]) if os.environ.get("DAMP_SITE_BUILD") else SITE / "build"  # DAMP_SITE_BUILD: a build elsewhere, for a check
sys.path.insert(0, str(ROOT / "tools"))
import option_table  # noqa: E402

# Every design option_table.py knows: each lists its options in one place, so each gets a page.
# The sampled simulations' list is no design's: its options' pages list the simulations under Analysis and simulation.
DESIGNS = sorted(set(option_table.lists()) - {"simulate_sampled"} - set(option_table.RUNTIMES))

# The design calls that check their options against another design's list, by the design whose
# list they share: each gets a page too, its options that design's. A public design:: function
# with a trailing option pack in neither stops the run (check_design_calls).
FAMILIES = {
    "lead": "lead_lag",
    "lag": "lead_lag",
    "esc_mppt": "esc",
}
LISTS_PARTS = {"per_channel"}  # design functions whose pack is what they list, not options: shown as an argument
NO_OPTIONS = option_table.Listed("")  # the list of a design function that takes no options

# The records a design takes as its plant or its data, not as a spec: they get no spec page.
DATA_TYPES = {"StateSpace", "TransferFunction", "ZPK", "PMSMModel", "InductionMotorModel", "Matrix", "ColVec"}
# The types every user writes, each with a page of its own at the top of its topic, above its designs: placed under
# CATEGORIES["runtime"] for the page, and shown as types, not runtimes.
CORE_TYPES = ["Matrix", "ColVec", "RowVec", "StateSpace", "TransferFunction", "ZPK"]

# A public type with member functions in one of these folders is a runtime, and needs its place in CATEGORIES["runtime"].
RUNTIME_DIRS = {"controllers", "estimation", "identification", "filters", "design"}

# The pages of small blocks, several types and functions each: title -> the headers it shows. Every header of BLOCK_DIRS is
# on one, unless all it holds are runtimes. A runtime's page shows the free functions of its own header.
BLOCK_DIRS = {"toolbox", "encoder", "trajectory", "kinematics", "power", "thermal", "motor"}
BLOCKS: dict[str, list[str]] = {
    "Signal conditioning": ["toolbox/conditioning.hpp"],
    "Scaling": ["toolbox/scaling.hpp"],
    "Lookup tables": ["toolbox/lookup.hpp"],
    "Edges, latches, and timers": ["toolbox/logic.hpp", "toolbox/timing.hpp"],
    "IEC 61131-3 blocks": ["toolbox/iec61131.hpp"],
    "Analog inputs and operator controls": ["toolbox/io.hpp"],
    "Actuators": ["toolbox/actuator.hpp"],
    "Thermistors": ["toolbox/thermistor.hpp"],
    "Bounds": ["toolbox/bounds.hpp"],
    "Holds": ["holds.hpp"],
    "Design reports and checksums": ["analysis/design_report.hpp", "law_crc.hpp"],
    "LQ shape": ["controllers/lq_shape.hpp"],
    "Observer shape": ["estimation/observer_shape.hpp"],
    "MPC shape": ["controllers/mpc_shape.hpp", "controllers/nmpc_shape.hpp"],
    "MHE shape": ["estimation/mhe_shape.hpp"],
    "QP results and bounds": ["design/qp_types.hpp"],
    "Safety filters": ["controllers/action_governor.hpp"],
    "Encoder decoding": ["encoder/quadrature.hpp", "encoder/sincos.hpp", "encoder/unwrap.hpp", "encoder/gate.hpp", "encoder/axis_position.hpp"],
    "Trajectory types": ["trajectory/trajectory_types.hpp", "trajectory/joint_path.hpp", "trajectory/jerk_limited_axis.hpp"],
    "Cams and rise laws": ["trajectory/cam.hpp"],
    "Poses and solutions": ["kinematics/pose.hpp", "kinematics/solution.hpp"],
    "Arm posture": ["kinematics/posture.hpp"],
    "Arm geometry": ["kinematics/serial_arm.hpp", "kinematics/scara.hpp", "kinematics/five_bar.hpp", "kinematics/stewart.hpp"],
    "Delta geometry": ["kinematics/delta.hpp"],
    "Arm readings and simulated IMUs": ["kinematics/serial_arm_pose.hpp"],
    "Buck converter": ["power/buck.hpp"],
    "Boost converter": ["power/boost.hpp"],
    "Inverting buck-boost converter": ["power/buck_boost.hpp"],
    "Four-switch buck-boost converter": ["power/four_switch_buck_boost.hpp"],
    "Cuk converter": ["power/cuk.hpp"],
    "SEPIC converter": ["power/sepic.hpp"],
    "Zeta converter": ["power/zeta.hpp"],
    "Readings, duties, and concepts": ["power/concepts.hpp"],
    "Half bridge": ["power/half_bridge.hpp"],
    "Three-level legs": ["power/three_level.hpp"],
    "Totem-pole corrector": ["power/totem_pole.hpp"],
    "Inverter modulation": ["power/modulation.hpp", "power/dead_time.hpp"],
    "Timer compares": ["power/pwm_compare.hpp"],
    "Synchronous motors": ["motor/pmsm.hpp"],
    "Induction motors": ["motor/induction_motor.hpp"],
    "DC motors": ["motor/dc_motor.hpp"],
    "Steppers": ["motor/stepper.hpp"],
    "Mechanical loads": ["motor/mechanical_load.hpp"],
    "Motor commissioning": ["motor/commissioning.hpp"],
    "Drive and battery limits": ["motor/current_limits.hpp"],
    "Field-oriented control": ["motor/foc.hpp"],
    "Six-step commutation": ["motor/commutation.hpp"],
    "Cogging torque": ["motor/cogging.hpp"],
    "Junction temperature and derating": ["thermal/junction.hpp", "power/fet_loss.hpp", "thermal/derating.hpp"],
    "Thermal networks": ["thermal/network.hpp"],
    "Strapdown mechanization": ["estimation/ins_mechanization.hpp"],
    "Navigation frames, alignment, and geodetic coordinates": ["estimation/navigation.hpp"],
    "Conversions and connections": ["systems/state_space.hpp", "systems/transfer_function.hpp", "systems/zpk.hpp"],
    "Discretization": ["systems/discretization.hpp"],
    "Realizations and zeros": ["systems/realization.hpp", "systems/zeros.hpp"],
    "Dynamics, measurements, and friction": ["systems/model_concepts.hpp", "systems/dynamics.hpp", "systems/friction.hpp"],
    "Concepts: laws and estimators": ["concepts.hpp"],
    "Riccati and Lyapunov equations": ["design/riccati.hpp", "design/riccati_types.hpp", "design/lyapunov.hpp"],
    "Stability tests": ["design/stability.hpp"],
    "Frequency response and margins": ["analysis/frequency.hpp", "analysis/disk_margin.hpp", "analysis/sensitivity.hpp", "analysis/norms.hpp", "analysis/poles.hpp"],
    "Time response and metrics": ["analysis/time_response.hpp", "analysis/run_metrics.hpp", "analysis/linspace.hpp"],
    "Simulation": ["simulation/simulate.hpp", "simulation/hybrid.hpp", "simulation/pwm_period.hpp", "simulation/multirate.hpp", "simulation/sampled_options.hpp"],
    "Integrators and cached ZOH": ["simulation/integrator.hpp", "simulation/solver.hpp", "simulation/cached_zoh.hpp"],
    "Noise and quantization": ["simulation/noise.hpp", "simulation/quantize.hpp"],
    "Recording, export, and sweeps": ["simulation/recorder.hpp", "simulation/npy_export.hpp", "simulation/trace_export.hpp", "simulation/sweep.hpp", "simulation/smoother.hpp"],
    "Views and blocks": ["matrix/block.hpp", "matrix/views.hpp"],
    "Assembling matrices": ["matrix/concat.hpp"],  # the arithmetic of core.hpp, colvec.hpp, and rowvec.hpp is on their types' pages
    "Factorizations and linear solves": ["matrix/solve.hpp", "matrix/decomposition.hpp"],
    "Eigenvalues and singular values": ["matrix/eigen.hpp", "matrix/generalized_eigen.hpp", "matrix/svd.hpp"],
    "Matrix functions": ["matrix/functions.hpp"],
    "Sparse and constant matrices": ["matrix/pattern_matrix.hpp", "matrix/const_matrix.hpp"],
    "Scalar math": ["math/math.hpp", "math/trig.hpp", "math/complex.hpp"],
    "Angles in turns": ["math/turns.hpp", "math/split_real.hpp"],
    "Rotations and frames": ["math/geometry.hpp", "math/transforms.hpp"],
}

# The call builder's rows, in order: each kind of option in one, a group of kinds that exclude each other in its
# first kind's. A kind of several types is a choice among them, one of; one not listed goes in More.
BUILDER_ROWS: dict[str, list[str]] = {
    "Tracking": ["IntegralAction", "TrackedOutputs"],
    "Disturbance model": ["Disturbance"],
    "Estimator": ["KalmanNoise", "ObserverPoles", "ObserverGain", "InitialEstimate", "InitialCovariance", "ParameterWalk", "InnovationDeadband", "ArrivalCost"],
    "Limits, for the least time": ["VelocityLimit", "AccelerationLimit", "DecelerationLimit", "JerkLimit"],
    "Joints": ["JointLimits"],
    "Ends of the path": ["PathSpeeds"],
    "Points on the way": ["Waypoints", "CornerRadius"],
    "Or times of your own": ["Times"],
    "Extra smoothing": ["SnapLimit"],
    "Limits": ["ActuatorLimits", "ActuatorRateLimits", "IntegralLimits", "OutputLimits", "StateLimits", "CoupledLimits", "DisturbanceLimits", "ParameterLimits", "OptimumLimits", "FrequencyLimits"],
    "Actuator": ["ActuatorCurve", "DeadZone"],
    "Terminal cost": ["Terminal"],
    "Closed loop": ["DrivenReferences", "InnerOutputs", "OuterOutputs", "InnerTicks", "Separation"],
    "Plant": ["InputDelay", "OutputDelay", "MeasurementFilter", "MeasuredDisturbance", "DisturbancePreview", "OperatingPoint", "FixedInputs", "FixedStates", "JacobianStep", "StateDerivative", "RestTolerance"],
    "Input": ["PLLInput"],
    "Estimate": ["ComplementaryEstimate"],
    "Frame": ["ReferenceFrame"],
    "More": [],
}
# The fields of a design's result a user reads, where most of the others are only its runtime's (MHE's QP data): the
# design's page lists these, then the rest under one collapsed row.
READ_BY_USERS: dict[str, list[str]] = {
    "MHEResult": ["success", "status", "limits", "operating_point"],
}
# Block pages whose functions are what a reader came for: the functions first, those named here leading, then the
# result types they return.
FUNCTIONS_FIRST: dict[str, list[str]] = {
    "Factorizations and linear solves": ["solve", "cholesky_solve", "lu_solve", "inverse"],
    "Eigenvalues and singular values": [],
    "Matrix functions": ["expm", "sqrt", "log", "pow", "sin", "cos", "sincos", "sinh", "cosh", "det", "rank"],
    "Riccati and Lyapunov equations": ["dare", "care", "lyap", "dlyap"],
    "Frequency response and margins": ["bode", "loop_response", "loop_metrics", "disk_margin", "nyquist", "nichols", "sigma"],
    "Simulation": ["simulate", "simulate_sampled", "simulate_lti", "simulate_state_feedback", "simulate_discrete"],
    "Integrators and cached ZOH": ["fixed_solve", "adaptive_solve", "simulate_cached_zoh"],
}
NAVIGATION_BLOCKS = ["Navigation frames, alignment, and geodetic coordinates", "Strapdown mechanization"]
MODEL_BLOCKS = {"LTI models": ["Conversions and connections", "Discretization", "Realizations and zeros"], "Nonlinear models": ["Dynamics, measurements, and friction"], "Model checks and reduction": ["Stability tests"]}  # the blocks of each Models topic
CONTROL_BLOCKS = {"Laws and limits": ["Bounds", "Holds", "Concepts: laws and estimators"], "State feedback": ["LQ shape"], "Model predictive control": ["MPC shape", "QP results and bounds"], "Stability margins": ["Design reports and checksums"], "Nonlinear control": ["Safety filters"], "Overactuated systems": ["Arm posture"]}  # the types and functions a control topic's runtimes tick with
ESTIMATION_BLOCKS = {"Kalman filters and observers": ["Observer shape", "MHE shape"]}  # the types an estimation topic's runtimes are spelled with
MOTION_BLOCKS = {"Trajectories": ["Trajectory types", "Cams and rise laws"], "Robot kinematics": ["Poses and solutions", "Arm geometry", "Delta geometry", "Arm readings and simulated IMUs"]}  # the motion pack's
POWER_BLOCKS = {"DC-DC converters": ["Buck converter", "Boost converter", "Inverting buck-boost converter", "Four-switch buck-boost converter", "Cuk converter", "SEPIC converter", "Zeta converter", "Readings, duties, and concepts"], "Modulation and PWM": ["Inverter modulation", "Timer compares"], "Bridges and three-level legs": ["Half bridge", "Three-level legs", "Totem-pole corrector"], "Losses and temperature": ["Junction temperature and derating", "Thermal networks"]}  # the power pack's
MOTOR_BLOCKS = {"Motor models": ["Synchronous motors", "Induction motors", "DC motors", "Steppers", "Mechanical loads", "Motor commissioning"], "Motor currents": ["Drive and battery limits", "Field-oriented control", "Six-step commutation", "Cogging torque"]}  # the motor pack's
HOST_BLOCKS = ["Frequency response and margins", "Time response and metrics", "Simulation", "Noise and quantization", "Recording, export, and sweeps", "Integrators and cached ZOH"]
MATH_BLOCKS = ["Riccati and Lyapunov equations", "Sparse and constant matrices", "Assembling matrices", "Views and blocks", "Factorizations and linear solves", "Eigenvalues and singular values", "Matrix functions", "Scalar math", "Angles in turns", "Rotations and frames"]

# The MATLAB® names page (matlab.html), grouped as python-control's MATLAB compatibility page is: each matlab:: name in
# one group. A name matlab.hpp takes from another namespace with a using-declaration (bode, step) shows that function.
MATLAB_GROUPS: dict[str, list[str]] = {
    "Creating models": ["tf", "ss", "zpk", "pid", "pidstd", "pidstd2", "make1DOF", "make2DOF"],
    "Model conversion": ["ss2tf", "tf2zpk", "zpk2tf", "ss2zpk", "tf2sos", "zp2sos", "ss2ss", "canon", "ssbal", "prescale", "c2d", "d2c", "d2d", "upsample", "pade", "thiran"],
    "Model simplification": ["minreal", "balreal", "balred", "modred", "hankelsv"],
    "System gain and dynamics": ["pole", "tzero", "eig", "dcgain", "norm", "hinfnorm", "bandwidth", "isstable", "damp", "pzmap"],
    "Time-domain analysis": ["step", "impulse", "initial", "lsim", "stepinfo", "lsiminfo"],
    "Frequency-domain analysis": ["bode", "nyquist", "nichols", "sigma", "margin", "allmargin", "diskmargin", "rlocus", "linspace", "logspace"],
    "Compensator design": ["lqr", "dlqr", "lqrd", "lqry", "lqi", "lqg", "lqgreg", "lqgtrack", "reg", "place", "acker", "pidtune", "fir1"],
    "Estimator design": ["kalmd", "dlqe", "estim"],
    "State-space analysis": ["ctrb", "obsv", "ctrbf", "obsvf", "gram"],
    "Matrix equations and linear algebra": ["lyap", "dlyap", "lyapchol", "dlyapchol", "expm", "logm", "sqrtm", "svd", "pinv", "null", "blkdiag", "diag", "kron", "times", "eye", "ones"],
    "Linearization and optimization": ["linmod", "quadprog"],
}
MATLAB_PAGE = "matlab.html"

BUILDER_ROW = {k: r for r, ks in BUILDER_ROWS.items() for k in ks}  # a design page's Options list has the same groups; style.css colors each (.g-limits)

# Headers MrDocs never reads: simulation/ needs plotlypp, and the alternative math backends
# redefine MathBackend when compiled alone.
SKIP_DIRS: set[str] = set()
SKIP_FILES = {"plot_plotly.hpp", "series_backend.hpp", "damp_backend.hpp", "fast_backend.hpp", "c29_backend.hpp", "workbench.hpp"}

GITHUB = "https://github.com/Wetmelon/damp"
SITE_URL = "https://wetmelon.github.io/damp/"  # where make site-publish puts it
GOOGLE_TAG = "2qO4K1dL3XXwGFw5GuV4lfOg26wLafETc6cKAR1zS8k"  # shows Google Search Console that the site is Paul's: it checks the front page now and then, so it stays
PLATFORMIO = "https://registry.platformio.org/libraries/wetmelon/damp"


LATEST = f"{GITHUB}/releases/latest"  # the release page: its notes, the library, and the docs
LIBRARY = f"{LATEST}/download/damp-library"  # .zip or .tar.gz: make release-library


# --- The site's map ----------------------------------------------------------------------------

# The topic each design sits under, in the sidebar, on the front page, and on designs.html, and the category of
# each option and spec type on options.html and specs.html. The sidebar places the types itself (nav_tree). A
# design or an option type missing here, or a name here with no page, stops the run.
CATEGORIES: dict[str, list[tuple[str, list[str]]]] = {
    "design": [
        ("Matrices", []),
        ("Scalar math and rotations", []),
        ("LTI models", ["pade_delay_1st", "pade_delay_2nd"]),
        ("Nonlinear models", ["trim", "linearize"]),
        ("Model checks and reduction", ["minreal", "balanced_reduction", "eliminate_states", "balanced_realization", "hankel_singular_values"]),
        ("Laws and limits", []),
        ("Single-loop control", ["pid", "pr", "lead", "lag", "lead_lag", "adrc", "smith_predictor", "repetitive", "damping_ratio_from_overshoot_percent", "phase_margin_from_damping_ratio"]),
        ("State feedback", ["state_feedback", "state_feedforward", "output_inverse"]),
        ("Model predictive control", ["mpc", "nmpc", "explicit_mpc", "suggest_mpc_horizon", "maximal_invariant_set", "solve_qp", "solve_qp_admm", "solve_qp_interior_point", "solve_miqp"]),
        ("Cascade control", ["cascade", "close_loop", "prefilter", "series", "augment", "feedforward", "actuator_map", "per_channel"]),
        ("Adaptive control", ["schedule", "adaptive", "parameter_estimator", "first_order_plant_estimator", "parameter_drift_monitor"]),
        ("Stability margins", ["loop_margins"]),
        ("Nonlinear control", ["smc", "stsmc", "esc", "esc_mppt"]),
        ("Overactuated systems", ["control_allocation"]),
        ("Kalman filters and observers", ["kalman", "observer", "mhe", "eso", "dob", "innovation_dob", "encoder_tracker", "exact_differentiator"]),
        ("Attitude and navigation", ["complementary", "mahony", "madgwick", "eskf_imu", "eskf_marg", "ins_eskf"]),
        ("First order", ["lowpass_1st", "highpass_1st", "to_coeffs"]),
        ("Biquads and cascades", ["lowpass_2nd", "highpass_2nd", "notch", "bandpass", "lowpass", "highpass", "peaking", "lowshelf", "highshelf", "allpass", "second_order_sections"]),
        ("FIR and averages", ["fir"]),
        ("PLLs and tones", ["pll", "sogi_fll", "sogi", "mstogi"]),
        ("System identification", ["relay_test", "fit_fopdt", "fit_ring_down", "frequency_response_estimator", "fit_friction", "rls", "state_variable_filter", "extract_frf_features", "extract_modes", "extract_valleys", "margins_from_frf"]),
        ("Trajectories", ["trajectory", "cartesian_move", "topp", "input_shaper", "cam_profile", "periodic_spline", "poly_rise", "sample_rise_law"]),
        ("Robot kinematics", ["serial_arm", "arm_spherical_wrist", "scara_arm", "five_bar", "rotary_delta", "linear_delta", "stewart", "stewart_symmetric", "serial_arm_pose"]),
        ("Modulation and PWM", []),
        ("Bridges and three-level legs", []),
        ("Losses and temperature", []),
        ("DC-DC converters", []),
        ("Motor models", []),
        ("Motor estimators", ["flux_observer"]),
        ("Motor currents", ["foc"]),
        ("Test signals", ["step", "step_train", "ramp", "impulse", "chirp", "prbs", "multi_sine", "schroeder_multi_sine", "with_schroeder_phases", "stepped_sine"]),
        ("Analysis and simulation", []),
        ("Embedded toolbox", ["steinhart_hart", "thermistor_beta"]),
    ],
    "runtime": [
        ("Matrices", ["Matrix", "ColVec", "RowVec"]),
        ("LTI models", ["StateSpace", "TransferFunction", "ZPK"]),
        ("Nonlinear models", ["LuGre"]),
        ("Laws and limits", ["Law"]),
        ("Single-loop control", ["PIDController", "PRController", "LeadLagController", "SmithPredictor", "RepetitiveController", "SwitchedController"]),
        ("State feedback", ["StateFeedback", "StateFeedforward", "OutputInverse"]),
        ("Model predictive control", ["MPC", "NMPC", "PiecewiseAffineLaw", "WarmStartActiveSetSolver", "ActiveSetSolver", "ADMMSolver", "InteriorPointSolver"]),
        ("Cascade control", ["Cascade", "Prefilter", "Series", "Sum", "Feedforward", "ActuatorMap", "PerChannel"]),
        ("Adaptive control", ["Scheduled", "Adaptive", "PlantParameterEstimator", "FirstOrderPlantEstimator", "ParameterDriftMonitor", "AdaptationGate"]),
        ("Nonlinear control", ["SMCController", "STSMCController", "ExtremumSeekingController", "ActionGovernor"]),
        ("Overactuated systems", ["ControlAllocation"]),
        ("Kalman filters and observers", ["FixedGainObserver", "KalmanFilter", "ExtendedKalmanFilter", "UnscentedKalmanFilter", "LateReadings", "ErrorStateKalmanFilter", "MHE", "ESO", "DOB", "InnovationDOB", "EncoderTracker", "ExactDifferentiator"]),
        ("Attitude and navigation", ["ComplementaryFilter", "MahonyFilter", "MadgwickFilter", "ESKFOrientationFilter", "INSNavigator", "DelayedINSNavigator"]),
        ("First order", ["FirstOrderSection"]),
        ("Biquads and cascades", ["Biquad", "BiquadCascade", "LowPass"]),
        ("FIR and averages", ["FIRFilter", "MovingAverage", "MedianFilter", "Delay", "NLMSFilter"]),
        ("PLLs and tones", ["PLL", "ThreePhasePLL", "DSOGIPLL", "SinglePhasePLL", "SOGIFLL", "SOGI", "MSTOGI", "Goertzel", "HarmonicAnalyzer"]),
        ("System identification", ["RelayAutotuner", "FrequencyResponseEstimator", "RLS", "StateVariableFilter"]),
        ("Trajectories", ["Trajectory", "JerkLimitedAxis", "InputShaper", "CamFollower", "ElectronicGear"]),
        ("Robot kinematics", ["SerialArm", "FiveBar", "RotaryDelta", "LinearDelta", "CartesianMap", "CoreXY", "PolarMap", "StewartPlatform", "SerialArmPoseFilter"]),
        ("Motor estimators", ["FluxObserver"]),
        ("Motor currents", ["FOController"]),
        ("Test signals", ["Step", "StepTrain", "Ramp", "Impulse", "Chirp", "PRBS", "MultiSine", "SteppedSine"]),
    ],
    "block": [
        ("Matrices", ["Assembling matrices", "Views and blocks", "Factorizations and linear solves", "Eigenvalues and singular values", "Matrix functions", "Riccati and Lyapunov equations", "Sparse and constant matrices"]),
        ("Scalar math and rotations", ["Scalar math", "Angles in turns", "Rotations and frames"]),
        *MODEL_BLOCKS.items(),
        *CONTROL_BLOCKS.items(),
        *ESTIMATION_BLOCKS.items(),
        ("Attitude and navigation", ["Navigation frames, alignment, and geodetic coordinates", "Strapdown mechanization"]),
        *MOTION_BLOCKS.items(),
        *POWER_BLOCKS.items(),
        *MOTOR_BLOCKS.items(),
        ("Analysis and simulation", HOST_BLOCKS),
        ("Embedded toolbox", [b for b in BLOCKS if b not in NAVIGATION_BLOCKS + MATH_BLOCKS + sum(MODEL_BLOCKS.values(), []) + HOST_BLOCKS + sum(CONTROL_BLOCKS.values(), []) + sum(ESTIMATION_BLOCKS.values(), []) + sum(MOTION_BLOCKS.values(), []) + sum(POWER_BLOCKS.values(), []) + sum(MOTOR_BLOCKS.values(), [])]),
    ],
    # An option's or a spec's category has the name of the topic whose designs take it, or a name of its own where several topics' do.
    "option": [
        ("Limits", ["ActuatorLimits", "ActuatorRateLimits", "IntegralLimits", "OutputLimits", "StateLimits", "CoupledLimits", "DisturbanceLimits", "OptimumLimits", "ParameterLimits", "FrequencyLimits"]),
        ("Actuators", ["ActuatorCurve", "DeadZone"]),
        ("Reference and handover", ["IntegralAction", "TrackedOutputs", "SetpointWeights", "Handover"]),
        ("Disturbances", ["InputDisturbance", "OutputDisturbance", "PlantDisturbance", "CustomDisturbance", "MeasuredDisturbance", "DisturbancePreview"]),
        ("Delays and filters in the loop", ["InputDelay", "OutputDelay", "MeasurementFilter"]),
        ("Margins", ["Require", "Separation"]),
        ("Closed inner loops", ["DrivenReferences", "InnerOutputs", "OuterOutputs", "InnerTicks"]),
        ("Operating point and trim", ["OperatingPoint", "JacobianStep", "RestTolerance", "FixedStates", "FixedInputs", "StateDerivative"]),
        ("Single-loop control", ["DerivativeFilter", "AntiWindup", "Harmonics", "BinomialFilter"]),
        ("Model predictive control", ["DARECost", "InvariantSet", "TerminalCost", "SlackWeight", "HoldSteps", "IntegerInputs", "QPIterations"]),
        ("Adaptive control", ["SwitchHysteresis", "ParameterWalk"]),
        ("Overactuated systems", ["AllocationCost"]),
        ("Kalman filters and observers", ["KalmanNoise", "ObserverPoles", "ObserverJordanPoles", "ObserverGain", "InitialEstimate", "InitialCovariance", "SigmaPoints", "InnovationGate", "InnovationDeadband", "RecursiveArrival", "InterpolatePosition"]),
        ("Attitude and navigation", ["OrientationEstimate", "ScalarEstimate", "ReferenceFrame"]),
        ("PLLs and tones", ["ThreePhase", "SinglePhase", "PositiveSequence"]),
        ("System identification", ["LimitCycle", "Timeout"]),
        ("Trajectories", ["VelocityLimit", "AccelerationLimit", "DecelerationLimit", "JerkLimit", "JointLimits", "Times", "Waypoints", "CornerRadius", "PathSpeeds", "SnapLimit"]),
        ("Robot kinematics", ["LinkAttitude", "LinkLevels", "IMUMounts"]),
        ("Analysis and simulation", ["LogStride", "TickJitter"]),
    ],
    "spec": [
        ("Single-loop control", ["SIMC", "AMIGO", "LoopShape", "PolePlacement", "Parallel", "Standard", "FOPDT", "Ultimate", "PRSpec", "LeadLagSpec", "LeadSpec", "LagSpec", "LeadLagGains", "ADRCSpec", "RepetitiveSpec"]),
        ("State feedback", ["LQRCost", "BrysonWeights", "Poles", "JordanPoles", "Gain"]),
        ("Model predictive control", ["MPCCost", "ExplicitRange", "ADMMSpec"]),
        ("Cascade control", ["Through"]),
        ("Adaptive control", ["FirstOrderPlantEstimatorSpec", "ParameterDriftMonitorSpec"]),
        ("Nonlinear control", ["SMCGains", "STSMCSpec", "STSMCGains", "ESCSpec"]),
        ("Kalman filters and observers", ["ESOSpec", "DOBSpec", "InnovationDOBSpec", "EncoderTrackerSpec", "ExactDifferentiatorSpec"]),
        ("Attitude and navigation", ["ComplementarySpec", "MadgwickSpec", "MadgwickGains", "MahonyGains", "AttitudeNoise", "INSNoise"]),
        ("Filters", ["CutoffSpec", "SecondOrderSpec", "ResonanceSpec", "EqualizerSpec", "FIRSpec", "FIRBandSpec", "DelaySpec"]),
        ("PLLs and tones", ["PLLSpec", "SOGIFLLSpec", "SOGISpec"]),
        ("System identification", ["RLSGains", "RelayTestSpec", "ModeExtractorSpec", "StateVariableFilterSpec"]),
        ("Test signals", ["StepSpec", "StepTrainSpec", "RampSpec", "ImpulseSpec", "ChirpSpec", "PRBSSpec", "MultiSineSpec", "SteppedSineSpec"]),
        ("Trajectories", ["StartBoundary", "EndBoundary", "FlexibleMode", "ZV", "ZVD", "ZVDD", "EI"]),
        ("Robot kinematics", ["DHChain", "SphericalWristGeometry", "SCARAGeometry", "FiveBarGeometry", "RotaryDeltaGeometry", "LinearDeltaGeometry", "StewartGeometry", "SymmetricStewartGeometry", "ArmPoseNoise"]),
        ("Motor estimators", ["FluxObserverSpec"]),
        ("Motor currents", ["FOCSpec"]),
        ("Embedded toolbox", ["ThermistorPoint"]),
    ],
}
# The design functions the sidebar folds under More functions, at the end of their topic: helpers, conversions, and variants of a
# main design. What a topic is for stays at its top level.
MORE = {
    "suggest_mpc_horizon", "maximal_invariant_set",
    "esc_mppt", "damping_ratio_from_overshoot_percent", "phase_margin_from_damping_ratio",
    "peaking", "lowshelf", "highshelf", "allpass", "second_order_sections", "to_coeffs",
    "sogi", "mstogi",
    "extract_frf_features", "extract_modes", "extract_valleys", "margins_from_frf",
    "schroeder_multi_sine", "with_schroeder_phases",
    "balanced_realization", "hankel_singular_values", "pade_delay_1st", "pade_delay_2nd",
    "steinhart_hart", "thermistor_beta",
    "periodic_spline", "poly_rise", "sample_rise_law",
}
# Pages a topic lists apart, under a heading of their own after its main designs: what the topic runs on, which a reader can also
# call alone. Each is a design, a runtime, or a block that CATEGORIES places in the topic.
SUBLISTS = {
    "QP solvers": ["solve_qp", "solve_qp_admm", "solve_qp_interior_point", "solve_miqp", "WarmStartActiveSetSolver", "ActiveSetSolver", "ADMMSolver", "InteriorPointSolver", "QP results and bounds"],
    "C++ types": ["Holds", "LQ shape", "MPC shape", "MHE shape", "Observer shape", "Concepts: laws and estimators"],  # for a type written out by hand, which few users do
}
APART = {n for ns in SUBLISTS.values() for n in ns}
# A topic whose blocks are what it is for, not a detail of its designs: its sidebar walks its pages in this order, types,
# blocks, designs, and runtimes together, as its overview does. Every page at the topic's top level is in the list, and a
# runtime listed leaves the Runtimes fold. A topic not here lists its core types, its designs, then its blocks.
TOPIC_ORDER = {
    "LTI models": ["StateSpace", "TransferFunction", "ZPK", "Conversions and connections", "Discretization", "Realizations and zeros"],
    "Nonlinear models": ["Dynamics, measurements, and friction", "LuGre", "trim", "linearize"],
    "Model checks and reduction": ["Stability tests", "minreal", "balanced_reduction", "eliminate_states"],
    "Laws and limits": ["Law", "Bounds"],
    "Embedded toolbox": ["Analog inputs and operator controls", "Scaling", "Lookup tables", "Thermistors", "Signal conditioning", "Edges, latches, and timers",
                         "Actuators", "IEC 61131-3 blocks", "Encoder decoding"],
}
# What llms-full.txt holds: the docs, and the pages of the core's main designs, options, and specs. The packs outside control.hpp and the
# test signals stay out, whatever room there is, and llms.txt links their pages.
LEFT_OUT = {"Trajectories", "Robot kinematics", "DC-DC converters", "Modulation and PWM", "Bridges and three-level legs", "Losses and temperature", "Motor models", "Motor estimators", "Motor currents", "Test signals"}
# What a design's name stands for, beside it in the sidebar where the name alone says nothing.
PLAIN_NAMES = {
    "mpc": "model-predictive", "nmpc": "nonlinear model", "pr": "proportional-resonant", "smc": "sliding mode", "stsmc": "super-twisting", "adrc": "disturbance rejection",
    "esc": "extremum seeking", "mhe": "moving horizon", "eso": "extended state", "dob": "disturbance observer", "innovation_dob": "on your prediction",
    "eskf_imu": "no magnetometer", "eskf_marg": "with magnetometer", "ins_eskf": "navigation", "pll": "phase-locked loop", "sogi_fll": "frequency lock",
    "rls": "least squares", "prbs": "binary sequence", "fir": "linear phase", "minreal": "minimal model", "solve_miqp": "integers",
}
# What a topic holds, beside its name in the sidebar where the name alone does not show it.
TOPIC_HINTS = {
    "Scalar math and rotations": "backends",
    "Single-loop control": "PID, lead-lag",
    "State feedback": "LQR, LQI, LQG",
    "Cascade control": "feedforward",
    "Adaptive control": "gain scheduling",
    "Stability margins": "design reports",
    "Nonlinear control": "sliding mode",
    "Overactuated systems": "redundancy",
}
# The spec slots whose type is a template argument no `<design>_spec` list names: the types each takes, by design and argument.
SLOT_TYPES = {
    ("nmpc", "cost"): ["LQRCost", "BrysonWeights"],
    ("pid", "rule"): ["SIMC", "AMIGO", "LoopShape", "PolePlacement", "Poles"],
    ("smith_predictor", "primary"): ["SIMC", "Parallel", "Standard"],
    ("input_shaper", "shaper"): ["ZV", "ZVD", "ZVDD", "EI"],
    ("per_channel", "parts"): ["Through"],
}
# The runtimes that take a design's result as a template argument, which names no result for built_from to read, by design.
PLAYERS = {"trajectory": "Trajectory", "cartesian_move": "Trajectory", "topp": "Trajectory"}
# The sidebar's and the topic index's groups, in the order a new user meets them: each topic of CATEGORIES["design"] in
# one. A group of one topic shows as that topic; a pack's group goes near the end.
TOPIC_GROUPS: list[tuple[str, list[str]]] = [
    ("Linear algebra", ["Matrices", "Scalar math and rotations"]),
    ("Plant models", ["LTI models", "Nonlinear models", "Model checks and reduction"]),
    ("Control", ["Laws and limits", "Single-loop control", "State feedback", "Model predictive control", "Cascade control", "Adaptive control", "Stability margins", "Nonlinear control", "Overactuated systems"]),
    ("Estimation", ["Kalman filters and observers", "Attitude and navigation"]),
    ("Filters", ["First order", "Biquads and cascades", "FIR and averages", "PLLs and tones"]),
    ("Identification", ["System identification", "Test signals"]),
    ("Motion", ["Trajectories", "Robot kinematics"]),
    ("Power electronics", ["DC-DC converters", "Modulation and PWM", "Bridges and three-level legs", "Losses and temperature"]),
    ("Motor control", ["Motor models", "Motor estimators", "Motor currents"]),
    ("Analysis and simulation", ["Analysis and simulation"]),
    ("Embedded toolbox", ["Embedded toolbox"]),
]
GROUP_OF = {t: g for g, ts in TOPIC_GROUPS for t in ts}
# Pages the published site had that the sidebar's groups replaced (#511): each a page that sends a reader on to its successor.
REDIRECTS = {
    "topic.estimation.html": "group.estimation.html",
    "topic.filters.html": "group.filters.html",
    "topic.identification.html": "group.identification.html",
    "topic.models.html": "group.plant-models.html",
    "group.models.html": "group.plant-models.html",  # whose models
    "topic.pid-and-single-loop-control.html": "topic.single-loop-control.html",
    "topic.plls-and-signal-analysis.html": "topic.plls-and-tones.html",
    "topic.qp-solvers-and-safety-filters.html": "topic.model-predictive-control.html",
    "topic.state-feedback-and-mpc.html": "group.control.html",
    "topic.toolbox.html": "topic.embedded-toolbox.html",
    "topic.matrices-and-matrix-operations.html": "topic.matrices.html",  # one name for each topic
    "topic.classical-siso.html": "topic.single-loop-control.html",
    "topic.state-feedback-mimo.html": "topic.state-feedback.html",
    "topic.mpc.html": "topic.model-predictive-control.html",
    "topic.nonlinear.html": "topic.nonlinear-control.html",
    "topic.identification-and-adaptation.html": "topic.system-identification.html",
    "spec.LogStride.html": "option.LogStride.html",  # the sampled simulations' options were filed as specs
    "spec.TickJitter.html": "option.TickJitter.html",
    "runtime.RobustExactDifferentiator.html": "runtime.ExactDifferentiator.html",  # renamed for its design (#552)
    "option.MeasuredOutputs.html": "option.OuterOutputs.html",  # named for its loop (#555)
    "design.lowpass_sections.html": "design.lowpass.html",  # the same sections, one spelling (#557)
    "design.highpass_sections.html": "design.highpass.html",
    "design.classical_dob.html": "design.dob.html",  # dob is Ohnishi's, the classical one (#549)
    "runtime.ClassicalDOB.html": "runtime.DOB.html",
    "spec.ClassicalDOBSpec.html": "spec.DOBSpec.html",
    "design.lead_lag_direct.html": "design.lead_lag.html",
    "design.minreal_zpk.html": "design.minreal.html",
    "design.repetitive_binomial.html": "design.repetitive.html",
    "design.cbf_relative_degree_1.html": "block.safety-filters.html",  # in damp:: since #548
    "design.project_affine.html": "block.safety-filters.html",
    "design.unbounded_bound.html": "block.qp-results-and-bounds.html",
    "spec.StepConfig.html": "spec.StepSpec.html",  # the settings are *Spec (#553)
    "spec.StepTrainConfig.html": "spec.StepTrainSpec.html",
    "spec.RampConfig.html": "spec.RampSpec.html",
    "spec.ImpulseConfig.html": "spec.ImpulseSpec.html",
    "spec.ChirpConfig.html": "spec.ChirpSpec.html",
    "spec.PRBSConfig.html": "spec.PRBSSpec.html",
    "spec.MultiSineConfig.html": "spec.MultiSineSpec.html",
    "spec.SteppedSineConfig.html": "spec.SteppedSineSpec.html",
    "spec.FirstOrderPlantEstimatorConfig.html": "spec.FirstOrderPlantEstimatorSpec.html",
    "spec.ModeExtractorConfig.html": "spec.ModeExtractorSpec.html",
    "option.DemandLimit.html": "option.StateLimits.html",  # one type for a limit on a state (#701)
    "option.DemandLimits.html": "option.StateLimits.html",
    "runtime.ADRCController.html": "design.adrc.html",  # it runs as an LQ law (#91)
    "spec.ADRCGains.html": "spec.ADRCSpec.html",  # what a design is given is a *Spec (#663)
    "spec.ESOGains.html": "spec.ESOSpec.html",
    "spec.AdmmSettings.html": "spec.ADMMSpec.html",
    "design.discretize_lqr_cost.html": "design.state_feedback.html",  # each design integrates its own cost and noise (#759)
    "design.discretize_process_noise.html": "design.kalman.html",
    "migrating-0.4.html": "changelog.html",  # the newest three are kept
    "migrating-0.5.html": "changelog.html",
    "option.OperatingPointLimits.html": "option.OptimumLimits.html",  # one name has one meaning (#586)
}


def redirect_page(target: str) -> str:
    """A page that sends its reader on to @p target, and tells search engines that is where it went."""
    return (f'<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8"><title>Moved</title><link rel="canonical" href="{SITE_URL}{target}">'
            f'<meta http-equiv="refresh" content="0; url={target}"><meta name="robots" content="noindex"></head>'
            f'<body><p>This page moved to <a href="{target}">{target}</a>.</p></body></html>\n')


# GitHub Pages shows it for an address it does not have. One that differs from a page's in case alone (FirFilter, FIRFilter now)
# goes to that page, which no redirect page can do: on Windows the two are one file. search.js has every page's address.
NOT_FOUND = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>Page not found</title><meta name="robots" content="noindex"><script src="{urllib.parse.urlparse(SITE_URL).path}search.js"></script></head>
<body><p>This page is not here. The <a href="{SITE_URL}">front page</a> has the search and every topic.</p>
<script>
const asked = location.pathname.split("/").pop().toLowerCase(), page = (window.dampSearch || []).find(e => e[0].split("#")[0].toLowerCase() === asked);
if (page) location.replace("{SITE_URL}" + page[0].split("#")[0] + location.hash);
</script></body></html>
"""


# A group of several topics has a page of its own: this line is its lede and its heading's note on designs.html.
GROUP_NOTES = {
    "Linear algebra": "Matrices, linear solves, and scalar math, which run in a design and on the target.",
    "Plant models": "Write your plant down, as matrices, as a transfer function, or as its own equations, and check the model before you design on it.",
    "Control": "Controllers for one loop or many: PID, state feedback, and MPC, cascades and adaptive control around them, and the stability margins of each.",
    "Estimation": "Estimate what you cannot measure: a plant's states, the load on it, or its attitude and position.",
    "Filters": "Filters for a signal, from a first-order low-pass to a FIR, and loops that lock onto a sine.",
    "Identification": "Find a plant's model from a test on it, and the test signals to use.",
    "Power electronics": "The models of DC-DC converters, the PWM of inverters and bridges, two-level and three-level, and the temperature of their switches. It is a pack of its own, `damp/power_pack.hpp`, which `control.hpp` leaves out.",
    "Motor control": "Models of electric motors to design a drive on, estimators of their angle and load, and what turns a torque into their currents at any speed. It is a pack of its own, `damp/motor_pack.hpp`, which `control.hpp` leaves out.",
    "Motion": "Plan a move or follow a target, and turn a tool's position into joint angles. It is a pack of its own, `damp/motion_pack.hpp`, which `control.hpp` leaves out.",
}
# What each topic holds, one line: its card on the front page and the lede of its page.
CATEGORY_NOTES = {
    "Matrices": "Fixed-size matrices and vectors, and what you do with them: solve linear systems, find eigenvalues and singular values, take matrix functions, and solve the Riccati and Lyapunov equations.",
    "Scalar math and rotations": "Sine, square root, and the other math functions, with a choice of versions for your target, and angles, 3D rotations, and the Clarke and Park transforms.",
    "LTI models": "Linear models as state space, a transfer function, or zeros and poles. Convert between them, connect them, and sample them for a digital controller.",
    "Nonlinear models": "Write a plant as its own equations, find where it rests, and linearize it there. Friction models are here too.",
    "Model checks and reduction": "Check that a model is stable, controllable, and observable, and take out the states it does not need.",
    "Laws and limits": "How a design becomes the object your firmware ticks, with its gains fixed in flash, tuned in RAM, or designed on the target, and how its limits work.",
    "Single-loop control": "Controllers with one input and one reading: PID, PR for a sine, lead-lag, ADRC, the Smith predictor for a long dead time, and repetitive control.",
    "State feedback": "LQR, LQI, LQG, and pole placement, for a plant with several states, inputs, or readings. Integral action, a Kalman filter, delays, and limits are options.",
    "Model predictive control": "MPC plans the command ahead, inside limits on inputs, outputs, and states. It solves a small optimization problem, a QP, on each tick, or looks up an answer worked out ahead of time.",
    "Cascade control": "Run one loop inside another, such as a current loop inside a speed loop, as one controller. Add a feedforward, a setpoint filter, a notch, or a disturbance observer to a controller.",
    "Adaptive control": "Controllers for a plant that changes: schedule the gains on a speed or a pressure you measure, or estimate the plant while it runs and design the controller again.",
    "Stability margins": "The gain, phase, and delay margins of a controller on its plant, a design that fails when it misses them, and a report of the gains for a review.",
    "Nonlinear control": "Sliding mode for a plant you model poorly, extremum seeking to find the best operating point, and safety filters that keep a command inside its constraints.",
    "Overactuated systems": "Machines with more actuators than motions to control: share a force among motors inside their limits, and place the spare joints of an arm on a rail or beside a rotating bed.",
    "Kalman filters and observers": "Estimate a plant's states and the load on it from noisy readings: Kalman filters for linear and nonlinear plants, observers, moving-horizon estimation, disturbance observers, and speed from an encoder.",
    "Attitude and navigation": "Orientation from an IMU, with or without a magnetometer, and position and velocity from an IMU and GNSS.",
    "First order": "First-order low-pass and high-pass filters: an RC filter, an exponential average, or a DC block.",
    "Biquads and cascades": "Second-order filters, such as a notch, a band-pass, or an equalizer section, and steeper filters built from them.",
    "FIR and averages": "FIR filters with linear phase or with weights that adapt, moving averages, medians, and delays.",
    "PLLs and tones": "Lock onto a sine, such as a grid's voltage, to get its phase and frequency, and measure a tone's amplitude and harmonics.",
    "System identification": "Fit a model to a step test, a relay test, or a frequency response, fit friction, and fit parameters by recursive least squares while the loop runs.",
    "Trajectories": "Plan a move with trapezoidal or S-curve profiles or with splines, follow a moving target, gear or cam one axis to another, and shape a command so that a load does not swing.",
    "Robot kinematics": "Forward and inverse kinematics of robot arms, SCARAs, deltas, gantries, and Stewart platforms, and an arm's joint angles from an IMU on each link.",
    "Modulation and PWM": "Turn the voltage a current loop asks for into the duties of an inverter or an H-bridge, with the dead time compensated, and into a timer's compare levels.",
    "DC-DC converters": "Models of seven converters, from a buck to a SEPIC, to design a voltage or a current loop on, and the maps from an inductor voltage to the duty.",
    "Bridges and three-level legs": "Turn the voltage a law asks for into the duties of a half bridge, a totem-pole power-factor corrector, or NPC, T-type, and ANPC legs, whose bus it keeps balanced.",
    "Motor models": "Models of synchronous, induction, DC, and stepper motors, and of what they turn, to design a current, a speed, or a position loop on.",
    "Motor estimators": "Find a motor's angle and speed without a sensor, and its position, speed, and load torque from an encoder.",
    "Motor currents": "Turn a torque into the currents that make it with the least loss, at any speed and inside the limits of the inverter and the battery. Regulate them with field-oriented control, or commutate on Hall sensors.",
    "Losses and temperature": "Estimate the junction temperature of a converter's switches from their loss and a case reading, and derate the current on it.",
    "Test signals": "Steps, ramps, impulses, chirps, binary sequences, and sines to test a plant with.",
    "Analysis and simulation": "On your PC: simulate a controller on its plant, with noise and with loops at several rates, and compute its Bode plot, its margins, and its step response.",
    "Embedded toolbox": "The code around a controller: sensor scaling, lookup tables, thermistors, encoders, timers, and operator inputs.",
}
# The same for each category of options and of specs, its lede on options.html and specs.html: many share a topic's name.
TYPE_NOTES: dict[str, dict[str, str]] = {
    "option": {
        "Limits": "Limits on the command, on how fast it moves, and on the integral, on a plant's outputs and states, and on what an estimator or a PLL may estimate.",
        "Actuators": "The gain curve and the dead zone of an actuator, which the controller then compensates.",
        "Reference and handover": "How a controller follows its reference: integral action, the outputs that follow it, and a PID's setpoint weights, and how it takes over without a bump.",
        "Disturbances": "A disturbance you do not measure, which the controller estimates and cancels, and one you do measure, which it feeds forward.",
        "Delays and filters in the loop": "The delay from a reading to the command at the plant, a reading that arrives late, and a filter on the reading, all taken into account by the design.",
        "Margins": "The least margins a loop must have, and how much faster an inner loop must be than its outer one. A design that misses them fails.",
        "Closed inner loops": "How two loops of a cascade connect: which references the outer loop drives, which outputs each loop reads, and how often each runs.",
        "Operating point and trim": "Operating point for linearization or trim, finite-difference step size, equilibrium tolerance, and trim constraints.",
        "Model predictive control": "How an MPC's horizon ends, one of the DARE cost, a terminal set, or an output weight, the periods each planned move is held, the inputs that take integer values, and the QP's iteration cap.",
        "Overactuated systems": "Which axis gives way first when a machine's actuators run out, and how much of the work each of them takes.",
        "Adaptive control": "The margin past which a table of MPCs switches, and how fast an estimated parameter may drift.",
        "PLLs and tones": "What a PLL locks to, one of a balanced three-phase input, a single phase, or an unbalanced input's positive sequence.",
        "Attitude and navigation": "What a complementary filter estimates, an orientation or one scalar, and the navigation frame, NED or ENU, of the complementary, Madgwick, and Mahony filters.",
        "System identification": "Limit-cycle detection settings and timeout for relay-feedback experiments.",
        "Trajectories": "The limits a move keeps in the least time, along a path the joints' too, or the times it passes its points at, the speeds at the ends of a path, and an extra limit on the snap.",
        "Robot kinematics": "An attitude filter on one link of an arm, and how the IMUs sit on their links.",
        "Analysis and simulation": "How often a sampled simulation logs, and how late its ticks run.",
        "Single-loop control": "A PID's derivative filter, anti-windup tracking and limits, the harmonic resonators of PR control, and the robustness filter of a repetitive controller.",
        "Kalman filters and observers": "A filter's gain, one of a noise, error poles, or a gain you give, an estimator's start and a Kalman filter's starting covariance, a DOB's deadband, an MHE's arrival weight, and an encoder tracker's position between counts.",
    },
    "spec": {
        "Attitude and navigation": "Gains of the complementary, Madgwick, and Mahony filters, and sensor noise for the error-state Kalman filters.",
        "Filters": "Cutoffs, centers, quality factors, and gains in Hz and dB, and the delay a Padé model approximates.",
        "PLLs and tones": "Settings for PLLs, the SOGI, and its FLL.",
        "Adaptive control": "Settings of the first-order plant estimator and of drift monitoring.",
        "System identification": "Settings for RLS, the state-variable filter, relay-feedback tests, and the search for resonances.",
        "Test signals": "Amplitudes, frequencies, and durations of the test signals.",
        "Trajectories": "A move's two ends, and an input shaper's mode and sequence.",
        "Robot kinematics": "The links and limits of each arm and machine, and the noise of the filter that estimates an arm's joints.",
        "Motor estimators": "How fast a flux observer corrects its flux and follows its angle.",
        "Motor currents": "How fast a motor's current loops are.",
        "Embedded toolbox": "A measured point of a thermistor, three of which fit its curve.",
        "Single-loop control": "PID tuning rules, gains you already have in parallel or standard (ISA) form, the plant models the rules tune on, and the specs of PR, lead-lag, ADRC, and repetitive controllers.",
        "State feedback": "How you say what you want of a state-feedback controller: a cost, the largest error you accept in each signal, closed-loop poles, or a gain you already have.",
        "Model predictive control": "An MPC's cost, the range an explicit MPC covers, and the penalty, tolerances, and iteration cap of the ADMM solver.",
        "Cascade control": "A channel without a filter, a curve, or a dead zone, on a controller with several channels.",
        "Nonlinear control": "Gains and tuning specs of sliding-mode and extremum-seeking controllers.",
        "Kalman filters and observers": "Tuning specs for extended-state and disturbance observers, encoder tracking, and the exact differentiator. A Kalman filter's or an observer's spec, a KalmanNoise, ObserverPoles, or an ObserverGain, is an option too.",
    },
}
SECTION_TITLES = {"design": "Designs", "option": "Options", "spec": "Specs", "runtime": "Runtimes", "block": "Blocks"}
SECTION_HOME = {"design": "designs.html", "option": "options.html", "spec": "specs.html", "runtime": "designs.html", "block": "designs.html"}


def slug(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-")


def check_category_notes() -> None:
    """Exits where CATEGORY_NOTES gives one key twice, which Python keeps the last of."""
    block = re.search(r"^CATEGORY_NOTES = \{\n(.*?)^\}", Path(__file__).read_text(encoding="utf-8"), re.S | re.M)
    keys = re.findall(r'^    "([^"]+)":', block.group(1), re.M) if block else []
    if twice := sorted({k for k in keys if keys.count(k) > 1}):
        sys.exit(f"gen_site: CATEGORY_NOTES gives {', '.join(twice)} twice")


def check_placed(have: dict[str, list[str]]) -> dict[str, str]:
    """Each page's category, by page file; exits naming a design, a type, or a block CATEGORIES does not place, or places twice or without a page."""
    where: dict[str, str] = {}
    problems = []
    for kind, names in have.items():
        listed = [n for _, ns in CATEGORIES[kind] for n in ns]
        missing = [n for n in names if n not in listed]
        stale = [n for n in listed if n not in names]
        twice = sorted({n for n in listed if listed.count(n) > 1})
        if missing:
            problems.append(f"no category for the {kind}{'s' if len(missing) > 1 else ''} {', '.join(missing)}")
        if stale:
            problems.append(f"no {kind} page for {', '.join(stale)}")
        if twice:
            problems.append(f"{', '.join(twice)} placed twice")
        if kind == "design" and (gone := sorted(APART - set(names) - {n for k in ("runtime", "block") for _, ns in CATEGORIES[k] for n in ns})):
            problems.append(f"SUBLISTS names {', '.join(gone)}, which CATEGORIES does not place")
        if kind == "design" and (gone := sorted((MORE | set(PLAIN_NAMES)) - set(names))):
            problems.append(f"MORE or PLAIN_NAMES names {', '.join(gone)}, which is no design function")
        if kind == "design" and (gone := sorted(set(TOPIC_HINTS) - {cat for cat, _ in CATEGORIES["design"]})):
            problems.append(f"TOPIC_HINTS names {', '.join(gone)}, which is no topic")
        for cat, ns in CATEGORIES[kind]:
            for n in ns:
                where[page_file(kind, n)] = cat
    unnoted = [cat for kind, cats in CATEGORIES.items() for cat, _ in cats if cat not in TYPE_NOTES.get(kind, CATEGORY_NOTES)]
    if unnoted:
        problems.append(f"no CATEGORY_NOTES or TYPE_NOTES line for {', '.join(unnoted)}")
    if problems:
        sys.exit("gen_site: CATEGORIES in tools/gen_site.py: " + "; ".join(problems))
    return where


def page_file(kind: str, name: str) -> str:
    return f"{kind}.{slug(name) if kind == 'block' else name}.html"


def topic_file(cat: str) -> str:
    return f"topic.{slug(cat)}.html"


def group_file(group: str) -> str:
    """A group's page; a group of one topic has none, its topic's page standing for it."""
    titles = dict(TOPIC_GROUPS)[group]
    return topic_file(titles[0]) if len(titles) == 1 else f"group.{slug(group)}.html"


def check_design_calls(c: Corpus) -> None:
    """Exits naming a design call whose options the page would not list: a public design:: function with a trailing
    option pack, neither in option_table's lists nor in FAMILIES, or a FAMILIES entry that names none."""
    calls = {n for n in c.design_calls if any(is_pack(p) for f in c.functions(n) for p in f.findall("params/param"))}
    problems = [f"design::{n} takes options but lists none: add its <design>_options list, or its family to FAMILIES" for n in sorted(calls - set(DESIGNS) - set(FAMILIES) - LISTS_PARTS)]
    problems += [f"FAMILIES names design::{m}, which is no design call MrDocs sees" for m in FAMILIES if m not in calls]
    problems += [f"FAMILIES gives design::{m} the list of {d}, which is no design of option_table" for m, d in FAMILIES.items() if d not in DESIGNS]
    if problems:
        sys.exit("gen_site: " + "; ".join(problems))


def check_blocks(c: Corpus) -> None:
    """Exits naming a header of BLOCK_DIRS that declares something public no page shows, or a BLOCKS entry with no header."""
    shown = {h for hs in BLOCKS.values() for h in hs}
    placed = {n for kind in ("runtime", "design", "option", "spec") for _, ns in CATEGORIES[kind] for n in ns}
    have = {p.relative_to(INC / "damp").as_posix() for d in BLOCK_DIRS for p in (INC / "damp" / d).glob("*.hpp")}
    problems = [f"BLOCKS names {h}, which is no header" for h in sorted(shown) if not (INC / "damp" / h).is_file()]
    problems += [f"no page shows {h}: add it to BLOCKS" for h in sorted(have - shown)
                 if any((n := e.findtext("name") or "") not in placed and not n.endswith("Result") for e in c.symbols_of(h, ("record", "function")))]  # a design's page shows its result
    if problems:
        sys.exit("gen_site: " + "; ".join(problems))


# --- MrDocs -------------------------------------------------------------------------------------

def find_mrdocs(given: str | None) -> Path:
    for c in [given, os.environ.get("MRDOCS")]:
        if c:
            return Path(c)
    found = sorted(glob.glob("C:/Tools/MrDocs-*/bin/mrdocs.exe"))
    if found:
        return Path(found[-1])
    on_path = shutil.which("mrdocs")
    if on_path:
        return Path(on_path)
    sys.exit("gen_site: MrDocs not found (--mrdocs PATH, or MRDOCS=...)")


def page_headers() -> list[Path]:
    """The public headers, each of which MrDocs compiles as its own translation unit. It extracts nothing of a detail namespace."""
    return sorted(
        p for p in (INC / "damp").rglob("*.hpp")
        if p.name not in SKIP_FILES and not (SKIP_DIRS | {"detail"}) & set(p.relative_to(INC / "damp").parts)
    )


# MrDocs (0.8.0 to 2026.11.10) drops the space after a "]" that opens no link, in prose and in code
# spans alike ("[s] back" becomes "[s]back"), and links "[u] (left)" to "left": cppalliance/mrdocs#1394
# and #1395. Its copy of the headers carries this character there instead, which Corpus reads as a space.
SPACE = ""
LBRACKET = ""  # a "[" that no "]" closes on its line (a half-open interval), which MrDocs would close with a "]" at the line's end
FILE_DOCS = "damp_file_docs"  # the namespace of the stand-ins that carry each header's @file comment through MrDocs, which drops a file's comment


def mask_comment(line: str) -> str:
    """A comment's line with each "] " masked, and each "[" that no "]" after it closes on the line, but a block of math's @f[ and LaTeX's \\[."""
    line = line.replace("] ", "]" + SPACE)
    return "".join(LBRACKET if ch == "[" and "]" not in line[i:] and line[max(i - 2, 0):i] != "@f" and line[i - 1:i] != "\\" else ch for i, ch in enumerate(line))


def file_doc_name(header: str) -> str:
    """The stand-in struct of @p header's @file comment: f_matrix_svd for matrix/svd.hpp."""
    return "f_" + re.sub(r"\W", "_", header.removesuffix(".hpp"))


def with_file_doc(text: str, header: str) -> str:
    """@p text with its @file comment repeated on a stand-in struct after it, so that MrDocs parses its lists, math, code, and @see."""
    m = re.search(r"/\*\*[ \t]*\n[ \t]*\*[ \t]*@file[^\n]*\n(.*?\*/)", text, re.S)
    if not m:
        return text
    return text[:m.end()] + f"\nnamespace {FILE_DOCS} {{\n/**\n{m.group(1)}\nstruct {file_doc_name(header)} {{}};\n}}\n" + text[m.end():]


def mask_brackets(text: str) -> str:
    """@p text with each "] " in a comment written "]" + SPACE; the code is left as it is."""
    out, in_block = [], False
    for line in text.splitlines(keepends=True):
        if in_block or line.lstrip().startswith("/*"):
            in_block = "*/" not in line
            line = mask_comment(line)
        elif "//" in line:
            code, _, note = line.partition("//")
            line = code + "//" + mask_comment(note)
        out.append(line)
    return "".join(out)


CODE_WORD = re.compile(r"@[pc] ((?:[\w.]|::)*\w(?:\(\))?)")


def code_words(text: str) -> str:
    """@p text with each @c and @p word in backticks: MrDocs puts the comma or the bracket after one in its code, and drops a colon."""
    return CODE_WORD.sub(r"`\1`", text)


CODE_TABLE = re.compile(r"((?:^[ \t]*\*[ \t]*\|.*\|[ \t]*\n){2,})", re.M)


def code_tables(text: str) -> str:
    """@p text with each Markdown table of its comments in a code block, which MrDocs passes on as written: block() reads it back as a table."""
    return CODE_TABLE.sub(r" * @code\n\1 * @endcode\n", text)


FORMULA = "\ue002"  # opens a code block that is a formula, which is not highlighted as C++


def formulas_and_numbers(text: str) -> str:
    """@p text with each formula of its comments that stands indented by 4 between two blank lines in a code block, and each numbered
    list as a list of dashes, `- 1. `, which block() numbers again: MrDocs runs the lines of either into one paragraph. No line is added or removed."""
    lines = text.split("\n")
    verbatim = numbered = 0
    for i, ln in enumerate(lines):
        m = re.match(r"(\s*\*)(?: (.*)|$)", ln)
        said = (m.group(2) or "") if m else ""
        if not m or "*/" in ln:
            verbatim = numbered = 0
        elif re.search(r"@(?:end(?:code|verbatim)|f\])", said):
            verbatim = 0
        elif re.search(r"@(?:code|verbatim|f\[)", said) and not re.search(r"@f\]", said):
            verbatim = 1
        elif verbatim:
            continue
        elif re.match(r"\d+\. ", said) and int(said.split(".")[0]) == numbered + 1:
            # a list has a second item before the comment's end; a line that opens with a number of its sentence ("1. Otherwise") has none
            if numbered or any(re.match(r"\s*\* 2\. ", x) for x in lines[i:next(j for j in range(i, len(lines) + 1) if j == len(lines) or "*/" in lines[j])]):
                numbered += 1
                lines[i] = f"{m.group(1)} - {said}"
        elif not said.strip() and i + 1 < len(lines) and re.match(r"\s*\* {5,}\S", lines[i + 1]) and not re.match(r"\s*\*\s+[-|]", lines[i + 1]):
            end = next(j for j in range(i + 1, len(lines)) if not re.match(r"\s*\* {5,}\S", lines[j]))
            if re.fullmatch(r"\s*\*\s*", lines[end]):
                lines[i], lines[end] = f"{m.group(1)} @code", f"{m.group(1)} @endcode"
                lines[i + 1] = re.sub(r"\* {5}", f"*     {FORMULA}", lines[i + 1], count=1)
                verbatim = 1
        elif said and not said.startswith(" "):
            numbered = 0
    return "\n".join(lines)


def mrdocs_key(mrdocs: Path) -> str:
    """What MrDocs's XML depends on, hashed: every header as MrDocs reads it, MrDocs itself, and the code here that prepares and runs it."""
    import hashlib
    import inspect

    h = hashlib.sha256(str(mrdocs.resolve()).encode())
    for f in (mask_comment, mask_brackets, with_file_doc, code_tables, code_words, formulas_and_numbers, page_headers, run_mrdocs):
        h.update(inspect.getsource(f).encode())
    h.update(repr((sorted(SKIP_DIRS), sorted(SKIP_FILES))).encode())
    for p in sorted(INC.rglob("*.hpp")):
        h.update(p.relative_to(INC).as_posix().encode() + b"\0" + p.read_bytes())
    return h.hexdigest()[:16]


def run_mrdocs(mrdocs: Path, work: Path) -> Path:
    """Runs MrDocs on a copy of inc/damp (mask_brackets) with its bundled libc++ and returns the XML's path."""
    work.mkdir(parents=True, exist_ok=True)
    share = mrdocs.resolve().parents[1] / "share" / "mrdocs" / "headers"
    names = sorted({p.name for p in page_headers()})
    inc = work / "inc"
    for p in INC.rglob("*.hpp"):
        dst = inc / p.relative_to(INC)
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(mask_brackets(code_tables(formulas_and_numbers(code_words(with_file_doc(p.read_text(encoding="utf-8"), p.relative_to(INC / "damp").as_posix()))))), encoding="utf-8")
    tu = work / "tu.cpp"
    tu.write_text('#include "damp/control.hpp"\n')
    (work / "compile_commands.json").write_text(
        '[{"directory": "%s", "file": "%s", "arguments": ["clang++", "-std=c++20", "-I%s", "-c", "tu.cpp"]}]'
        % (work.as_posix(), tu.as_posix(), inc.as_posix())
    )
    yml = [
        f"source-root: {work.as_posix()}",
        f"input: [{(inc / 'damp').as_posix()}]",
        "recursive: true",
        "exclude: [" + ", ".join((inc / "damp" / d).as_posix() for d in sorted(SKIP_DIRS)) + "]",
        "file-patterns: [" + ", ".join(f'"{n}"' for n in names) + "]",
        "generator: xml",
        "multipage: false",
        "auto-function-metadata: false",  # a comment that says nothing stays empty, so this script can warn of it
        f"includes: [{inc.as_posix()}]",
        "use-system-stdlib: false",
        "use-system-libc: false",
        f"stdlib-includes: [{(share / 'libcxx').as_posix()}, {(share / 'clang' / 'include').as_posix()}]",
        f"libc-includes: [{(share / 'libc-stubs').as_posix()}]",
    ]
    (work / "mrdocs.yml").write_text("\n".join(yml) + "\n")
    out = work / "xml"
    run = subprocess.run([str(mrdocs), "mrdocs.yml", "compile_commands.json", f"--output={out.as_posix()}"], cwd=work, capture_output=True, text=True, encoding="utf-8", errors="replace")
    log = BUILD / "mrdocs.log"
    log.write_text(run.stdout + run.stderr, encoding="utf-8")
    if run.returncode != 0:
        sys.exit(f"gen_site: MrDocs failed (exit {run.returncode}); its log is {log.relative_to(ROOT).as_posix()}\n" + (run.stdout + run.stderr)[-2000:])
    return out / "reference.xml"


# --- The corpus ---------------------------------------------------------------------------------

@functools.cache
def law_results() -> set[str]:
    """The results a detail::law_family registers, by name: their designs deploy as Law<kRes, T> too. MrDocs reads no detail namespace."""
    return {n for h in INC.rglob("*.hpp") for n in re.findall(r"^struct law_family<design::(\w+)<", h.read_text(encoding="utf-8"), re.M)}


class Corpus:
    """MrDocs' symbols by id, the option types by kind, and the pages that exist."""

    def __init__(self, xml: Path):
        # In a code block MrDocs takes the byte 85 for a line's end, also inside a character, the Å of Åström: it is put back.
        text = re.sub(rb"([\xc2-\xef]|[\xe0-\xef][\x80-\xbf])\n", lambda m: m.group(1) + b"\x85", xml.read_bytes()).decode("utf-8")
        self.root = ET.fromstring(text.replace(SPACE, " ").replace(LBRACKET, "["))
        join_split_notes(self.root)
        for f in self.root.iter("function"):
            name_models(f)
        self.by_id: dict[str, ET.Element] = {}
        for e in self.root.iter():
            i = e.find("id")
            if i is not None and e.find("name") is not None and e.tag not in ("param", "identifier", "reference"):
                self.by_id.setdefault(i.text, e)
        self.names = {e.findtext("name") for e in self.by_id.values()}
        self.records: dict[str, list[ET.Element]] = {}  # every record by name, its primary template first
        for rec in self.root.iter("record"):
            self.records.setdefault(rec.findtext("name") or "", []).append(rec)
        for recs in self.records.values():
            recs.sort(key=lambda x: x.find("template/primary") is not None)
        self.typedefs = [t for t in self.root.iter("typedef") if self.scope(t) == "damp"]
        self.file_docs = {r.findtext("name") or "": r for r in self.root.iter("record") if self.scope(r) == FILE_DOCS}  # each header's @file comment (with_file_doc)
        self.design_fns: dict[str, list[ET.Element]] = {}  # the public design:: functions by name
        for f in self.root.iter("function"):
            if f.find("loc/defLoc") is not None and self.scope(f) == "damp::design":
                self.design_fns.setdefault(f.findtext("name") or "", []).append(f)
        self.design_calls = sorted(self.design_fns)
        self.options: dict[str, list[ET.Element]] = {}
        for rec in (x for xs in self.records.values() for x in xs):
            k = self.option_kind(rec)
            if k and self.by_id.get(rec.findtext("parent") or "", ET.Element("x")).findtext("name") != "detail":  # detail::Absent stands for a kind left out
                self.options.setdefault(k, [])
                names = [r.findtext("name") for r in self.options[k]]
                if rec.findtext("name") not in names:
                    self.options[k].append(rec)
                elif rec.find("template/primary") is None:  # the primary template, not a specialization
                    self.options[k][names.index(rec.findtext("name"))] = rec
        self.pages: dict[str, str] = {}  # symbol id -> page file
        self.type_pages: dict[str, str] = {}  # an option's or a spec's name -> its page file
        self.labels: dict[str, str] = {}  # option_table's line on each kind, whose code spans order its types
        self.runs: dict[str, list[str]] = {}  # a design -> the runtimes its result builds
        self.spec_runtimes: dict[str, dict[str, list[str]]] = {}  # a spec, or an option -> the runtimes that take it, each with the functions that do
        self.lists: dict[str, option_table.Listed] = {}  # a design -> its options
        self.law_results = law_results()
        self.rows: dict[str, str] = {}  # a function, a constant, or an alias as code spells it (mat::solve, fractional_delay) -> its row on a page (index_rows)
        self.bare_rows: dict[str, str] = {}  # the last word of one (solve) -> its row, where no other has it
        self.result_pages: dict[str, list[str]] = {}  # a design's result -> the pages of the designs that return it, the one it is named for first
        self.runtime_names: set[str] = set()  # the runtimes' and blocks' names, which prose spells as words too (Step, MPC)

    def scope(self, e: ET.Element) -> str:
        """The namespaces and records @p e is declared in: damp::design."""
        out: list[str] = []
        while (p := self.by_id.get(e.findtext("parent") or "")) is not None and p.findtext("name"):
            out.insert(0, p.findtext("name") or "")
            e = p
        return "::".join(out)

    @functools.cached_property
    def by_header(self) -> dict[str, list[ET.Element]]:
        """The public symbols at namespace scope outside design:: and detail, by the header that declares them, each in its order; a template once. Formed once: symbols_of reads it for every block."""
        out: dict[str, list[ET.Element]] = {}
        for e in self.by_id.values():
            if e.find("template/primary") is not None:
                continue
            parent = self.by_id.get(e.findtext("parent") or "", ET.Element("x"))
            if parent.tag == "namespace" and not {"detail", "design", FILE_DOCS} & set(self.scope(e).split("::")):
                out.setdefault(header_of(e), []).append(e)
        return {h: sorted(es, key=line_of) for h, es in out.items()}

    def symbols_of(self, header: str, tags: tuple[str, ...]) -> list[ET.Element]:
        """The public symbols a header of inc/damp declares outside design::, at namespace scope, in its order; a template once."""
        return [e for e in self.by_header.get(f"damp/{header}", []) if e.tag in tags]

    def members(self, rec: ET.Element, what: str) -> list[ET.Element]:
        """A record's public members of one kind, in the order the header declares them, without a detail::NamedEnds, the member that
        refuses a value without a name: a call never writes it."""
        ms = [self.by_id[i] for i in (rec.findtext(f"interface/public/{what}") or "").split() if i in self.by_id]
        ms = [self.by_id[i] for m in ms for i in ((m.findtext("members") or "").split() if m.tag == "overloads" else [m.findtext("id") or ""]) if i in self.by_id]  # each overload of a set
        return sorted((m for m in ms if m.tag != "variable" or "NamedEnds" not in type_text(m.find("type"))), key=line_of)

    @functools.cached_property
    def member_functions(self) -> set[str]:
        return {e.findtext("name") or "" for e in self.by_id.values() if e.tag == "function" and self.by_id.get(e.findtext("parent") or "", ET.Element("x")).tag == "record"}

    @functools.cached_property
    def values(self) -> set[str]:
        """The names of the fields and the parameters."""
        return {p.findtext("name") or "" for f in self.root.iter("function") for p in f.findall("params/param")} | {
            e.findtext("name") or "" for e in self.by_id.values() if e.tag == "variable" and self.by_id.get(e.findtext("parent") or "", ET.Element("x")).tag == "record"}

    def option_kind(self, rec: ET.Element) -> str | None:
        for t in self.members(rec, "typedefs"):
            if t.findtext("name") == "option_kind":
                return type_text(t.find("type")).split("::")[-1]
        return None

    def functions(self, name: str) -> list[ET.Element]:
        return sorted(self.design_fns.get(name, []), key=line_of)


def join_split_notes(root: ET.Element) -> None:
    """MrDocs ends a @note at inline math and leaves the rest of its sentence as a paragraph after it: that paragraph is put back in the note."""
    for parent in list(root.iter()):
        kids = list(parent)
        for a, b in zip(kids, kids[1:]):
            inner = a.find("blocks") if a.tag == "admonition" else None
            rest = b.find("children") if b.tag == "paragraph" else None
            if inner is None or rest is None or not len(inner) or inner[-1].tag != "paragraph" or not len(rest) or rest[0].tag != "math":
                continue
            last = inner[-1].find("children")
            if last is None or "".join(t.text or "" for t in last.iter("literal")).rstrip().endswith((".", "!", "?")):
                continue
            ET.SubElement(ET.SubElement(last, "text"), "literal").text = " "
            for n in list(rest):
                last.append(n)
            parent.remove(b)


def public_header(header: str) -> str:
    """The header a user includes for @p header (damp/matrix/core.hpp): itself, or the one its IWYU pragma names (damp/matrix/matrix.hpp)."""
    path = INC / header
    m = re.search(r'IWYU pragma: private, include "([^"]+)"', path.read_text(encoding="utf-8")) if path.exists() else None
    return m.group(1) if m else header


def record_named(name: str, c: "Corpus") -> ET.Element:
    """The record @p name a page means: the documented type, not the design::kind:: tag of the same name (InnovationDeadband)."""
    recs = c.records[name]
    return next((r for r in recs if not c.scope(r).endswith("::kind") and r.find("doc/brief") is not None), recs[0])


def header_of(e: ET.Element) -> str:
    return e.findtext("loc/defLoc/shortPath") or e.findtext(".//loc//shortPath") or ""


def line_of(e: ET.Element) -> int:
    return int(e.findtext("loc/defLoc/lineNumber") or e.findtext(".//loc//lineNumber") or 0)  # a member's location sits one level deeper


# --- Types and signatures -----------------------------------------------------------------------

def name_text(n: ET.Element | None) -> str:
    if n is None:
        return "?"
    idn = n.find("identifier")
    if idn is None:
        idn = n.find("specialization")
    if idn is None:
        return "?"
    s = idn.findtext("identifier") or ""
    pre = idn.find("prefix")
    if pre is not None:
        s = name_text(pre) + "::" + s
    args = idn.find("templateArgs")
    if args is not None:
        s += "<" + ", ".join(targ_text(a) for a in args) + ">"
    return s


def targ_text(a: ET.Element) -> str:
    t = a.find("type")
    if t is not None:
        return type_text(t)
    for path in ("value/written", "value", "written", "name"):
        v = a.findtext(path)
        if v and v.strip():
            return v.strip()
    return "?"


# An option's field that takes a braced list, or a bare number for one entry (design/detail/field.hpp): shown as the array it is.
LIST_FIELD = re.compile(r"^(?:\w+::)*ListField<(.+), (\w+)>$")


def is_list(v: ET.Element) -> bool:
    """Whether a field is written as a braced list whose length is deduced: a C array, or a ListField."""
    t = v.find("type")
    return v.find("type/array") is not None or (t is not None and "ListField<" in name_text(t.find("named/name")))


def type_text(t: ET.Element | None) -> str:
    """A type as written, with damp::type_identity_t<X> shown as X (it only stops deduction)."""
    if t is None:
        return "?"
    for c in t:
        k = c.tag
        if k == "named":
            s = name_text(c.find("name"))
            for wrapper in ("damp::type_identity_t<", "type_identity_t<"):
                if s.startswith(wrapper) and s.endswith(">"):
                    s = s[len(wrapper):-1]
            s = re.sub(r"\b(?:damp::)?detail::PatternMatrix<", "PatternMatrix<", s)  # the store a user's PatternMatrix is
            s = LIST_FIELD.sub(r"\2[\1]", s)
            return ("const " if c.find("isConst") is not None else "") + s
        if k in ("lValueReference", "rValueReference"):
            amp = "&" if k == "lValueReference" else "&&"
            return type_text(c.find("pointeeType")) + amp + ("..." if c.find("isPackExpansion") is not None else "")
        if k == "pointer":
            return type_text(c.find("pointeeType")) + "*"
        if k == "array":
            return type_text(c.find("elementType")) + "[" + (c.findtext("bounds/written") or "") + "]"
        if k == "auto":
            return "auto"
        if k in ("pointeeType", "elementType", "type"):
            return type_text(c)
    return "?"


def is_pack(p: ET.Element) -> bool:
    """Whether a function parameter is a pack, `const Opts&... opts`: the expansion on its type, not inside one of its arguments."""
    return p.find("type/*/isPackExpansion") is not None


def tparam_concept(tp: ET.Element) -> str:
    """The public concept that constrains a type parameter, `StateSpaceModel` of `StateSpaceModel Sys`; empty for none, or a detail:: one."""
    named = tp.find("constraint")
    name = name_text(named) if named is not None else ""
    return "" if "detail::" in name else name


# The concepts of a function on a linear model, whose argument a page shows as the type a caller passes: StateSpace for `const Sys& sys`.
MODEL_CONCEPTS = {"StateSpaceModel", "SISOModel"}
MODEL_SCALAR = "the model's scalar"


def name_models(f: ET.Element) -> None:
    """Marks the parameters of function @p f that are a model (`const Sys&`) or in its scalar (`typename Sys::scalar`) with what
    arg_type and bare_type show of them, as the type alone does not say what Sys is."""
    models = {tp.findtext("name") for tp in f.findall("template/params/type") if tparam_concept(tp) in MODEL_CONCEPTS}
    for p in f.findall("params/param") if models else []:
        t = re.sub(r"^const |&+$", "", type_text(p.find("type")))
        if t in models:
            p.set("shown", "StateSpace")
        elif t.endswith("::scalar") and t.removesuffix("::scalar") in models:
            p.set("shown", MODEL_SCALAR)


def tparam_text(tp: ET.Element) -> str:
    """A template parameter as declared: `size_t NQ = 1`, `typename T`, `StateSpaceModel Sys`, `typename... Opts`, `template<size_t, typename> class Method`.
    A default a user never writes, a detail:: name, is left out of a type's (`typename Spec`, the spec not given) and
    shown as computed on a value's."""
    dots = "..." if tp.find("isParameterPack") is not None else ""
    if tp.tag == "template":
        kind = "template<" + ", ".join(tparam_text(t) for t in tp.findall("params/*")) + "> class"
    else:
        kind = (tparam_concept(tp) or tp.findtext("keyKind") or "typename") if tp.tag == "type" else type_text(tp.find("type"))
    s = f"{kind}{dots} {tp.findtext('name') or ''}".strip()
    d = tp.find("default")
    if d is not None and len(d):
        value = targ_text(d[0])
        if "detail::" not in value:
            s += " = " + value
        elif tp.tag != "type":
            s += " = " + COMPUTED
    return s


COMPUTED = "/* computed */"  # a default a detail:: name computes (simulate's NY from its Output, svd's rel_tol)


def hidden_requires(req: str) -> bool:
    """Whether a function's requires-clause stays off its declaration: one that tests only the class's own constants
    (`requires kHeld`), its store (`!Store::constant`: a Law of constants has no setter), or a detail:: name, all of
    which the function's brief says in words where they matter."""
    return bool(re.fullmatch(r"[\s()!&|]*(?:k[A-Z]\w*[\s()!&|]*)+", req)) or bool(re.search(r"\bdetail::|\bStore::", req))


def tparam_default(tp: ET.Element) -> str:
    d = tp.find("default")
    return targ_text(d[0]) if d is not None and len(d) else ""


def spelled_tparams(f: ET.Element) -> list[ET.Element]:
    """The template parameters a caller spells: those in no function parameter's type and without a default, and the ones before them."""
    used = {w for p in f.findall("params/param") for e in p.find("type").iter() for w in re.findall(r"\w+", e.text or "")}
    tps = f.findall("template/params/*")
    spelled = [i for i, tp in enumerate(tps) if tp.findtext("name") not in used and not tparam_default(tp)]  # a defaulted one (simulate's NY) is not spelled
    return tps[:spelled[-1] + 1] if spelled else []


def declaration(f: ET.Element, qualified: str) -> str:
    """A function's full declaration: its template head, return type, and typed parameters, a parameter a line when long."""
    head = ""
    if f.find("template") is not None:
        head = "template<" + ", ".join(tparam_text(t) for t in f.findall("template/params/*")) + ">\n"
        req = (f.findtext("template/requires") or "").strip()
        if req and not hidden_requires(req):
            head += f"    requires{req if req.startswith('(') else ' ' + req}\n"
    returns = "" if f.findtext("funcClass") == "constructor" else ("auto" if "detail::" in type_text(f.find("returnType")) else type_text(f.find("returnType"))) + " "
    pre = ("static " if f.findtext("storageClass") == "static" else "") + ("constexpr " if f.findtext("constexpr") else "") + returns + f"{qualified}("
    ps = [param_text(p) + (f" = {COMPUTED if 'detail::' in p.findtext('default') else p.findtext('default')}" if p.findtext("default") else "") for p in f.findall("params/param")]
    end = ") const;" if f.find("isConst") is not None else ");"
    one = pre + ", ".join(ps) + end
    if len(one) <= 100:
        return head + one
    if len(pre) > 48:  # a long return type: the parameters on lines of their own, indented
        return head + pre + "\n    " + ",\n    ".join(ps) + end
    return head + pre + (",\n" + " " * len(pre)).join(ps) + end


def param_text(p: ET.Element) -> str:
    """A parameter as declared, `const Matrix<N, N, T>& A`; a reference to an array as C++ spells it, `const T (&... rows)[Ns]`;
    a type a detail:: name spells as `auto` (`auto Ts` for the plant's scalar), as declaration() shows such a return type."""
    t, n = type_text(p.find("type")), p.findtext("name") or ""
    t = re.sub(r"^(const )?(?:\w+::)*detail::.*?(&*(?:\.\.\.)?)$", r"\1auto\2", t)
    m = re.fullmatch(r"(.*)\[(\w+)\]&(\.\.\.)?", t)
    return f"{m.group(1)} (&{m.group(3) or ''} {n})[{m.group(2)}]".replace("& ", "&") if m and n else f"{t} {n}".strip()


def bare_type(p: ET.Element) -> str:
    """A parameter's type as a bare name: StateSpace for `const StateSpace<NX, NU, NY, T, NW, NV>&` or `const Sys&`, T for a model's scalar."""
    if shown := p.get("shown"):
        return "T" if shown == MODEL_SCALAR else shown
    t = type_text(p.find("type")).replace("const ", "").replace("&", "").replace("...", "")
    while re.search(r"<[^<>]*>", t):
        t = re.sub(r"<[^<>]*>", "", t)
    return t.split("::")[-1].strip()


def snake(name: str) -> str:
    """StateSpace -> state_space, FOPDT -> fopdt, LQRCost -> lqr_cost."""
    return re.sub(r"([a-z0-9])([A-Z])", r"\1_\2", re.sub(r"([A-Z]+)([A-Z][a-z])", r"\1_\2", name)).lower()


# --- Doc comments to HTML -----------------------------------------------------------------------

def esc(s: str | None) -> str:
    return html.escape(s or "", quote=True)


def inline_nodes(nodes: list[ET.Element], c: Corpus) -> str:
    out = []
    said = ""  # @ref X "text": MrDocs leaves "text" in the next node, which names the link
    for i, n in enumerate(nodes):
        k = n.tag
        if said and k == "text":
            n = ET.Element("text")
            ET.SubElement(n, "literal").text, said = said, ""
        if k == "text":
            out.append(esc(n.findtext("literal")))
        elif k == "code":
            out.append(f"<code>{inlines(n, c) or esc(n.findtext('literal'))}</code>")
        elif k == "math":
            if out and re.search(r"[\w,;:.)]$", out[-1]):  # MrDocs drops the space before math in a list item and under a @par heading
                out.append(" ")
            out.append(f"\\({esc(n.findtext('literal'))}\\)")
        elif k == "reference":
            page = c.pages.get(n.findtext("id") or "")
            txt = esc(n.findtext("literal"))
            nxt = nodes[i + 1] if i + 1 < len(nodes) else None
            if nxt is not None and nxt.tag == "text" and (m := re.match(r'\s*"([^"]+)"', nxt.findtext("literal") or "")):
                txt, said = esc(m.group(1)), (nxt.findtext("literal") or "")[m.end():]
            out.append(f'<a href="{page}"><code>{txt}</code></a>' if page else f"<code>{txt}</code>")
        elif k in ("emph", "strong"):
            tag = "em" if k == "emph" else "strong"
            out.append(f"<{tag}>{inlines(n, c)}</{tag}>")
        elif k == "link":
            out.append(f'<a href="{esc(n.findtext("href"))}">{inlines(n, c)}</a>')
        else:
            out.append(inlines(n, c) or esc(n.findtext("literal")))
    return "".join(out).strip()


def inlines(e: ET.Element | None, c: Corpus) -> str:
    if e is None:
        return ""
    ch = e.find("children")
    return inline_nodes(list(ch) if ch is not None else [], c)


def block(b: ET.Element, c: Corpus) -> str:
    k = b.tag
    if k == "paragraph":
        return f"<p>{inlines(b, c)}</p>"
    if k == "list":
        items = [blocks(li.find("blocks"), c) for li in b.findall("items/listItem")]
        number = re.compile(r"^<p>(\d+)\. ")  # formulas_and_numbers left each number in its item
        if items and all(map(number.match, items)):  # a block of math ends a list, and the next goes on from its number
            first = number.match(items[0]).group(1)
            return f"<ol class=plain{f' start={first}' if first != '1' else ''}>{''.join(f'<li>{number.sub("<p>", x)}</li>' for x in items)}</ol>"
        return f"<ul class=plain>{''.join(f'<li>{x}</li>' for x in items)}</ul>"
    if k == "math":
        return f"<p>\\[{esc(b.findtext('literal'))}\\]</p>"
    if k == "code" and (t := md_table(b)):
        return table(t[0], t[1:])
    if k == "code" and FORMULA in (b.findtext("literal") or ""):
        return f"<pre><code>{esc(textwrap.dedent((b.findtext('literal') or '').replace(FORMULA, '')).strip())}</code></pre>"
    if k == "code":
        return f"<pre><code class=hl>{esc(b.findtext('literal'))}</code></pre>"
    if k == "admonition":
        kind = b.findtext("admonish") or "note"
        return f'<div class="adm {esc(kind)}"><b>{esc(kind.capitalize())}</b>{blocks(b.find("blocks"), c)}</div>'
    if k == "heading":
        return f"<h4>{inlines(b, c)}</h4>"
    return ""


def md_table(b: ET.Element) -> list[list[str]] | None:
    """The cells of a Markdown table code_tables() put in a code block, as HTML, its head first; None for code."""
    lines = [ln.strip() for ln in (b.findtext("literal") or "").strip().splitlines()]
    if len(lines) < 3 or not re.fullmatch(r"\|(\s*:?-+:?\s*\|)+", lines[1]):
        return None
    rows = [[md_inline(x.strip()) for x in re.split(r"(?<!\\)\|", ln.strip("|"))] for ln in lines[:1] + lines[2:]]
    return [[re.sub(r"@f\$(.*?)@f\$", r"\\(\1\\)", x).replace("\\|", "|") for x in row] for row in rows]


def blocks(parent: ET.Element | list[ET.Element] | None, c: Corpus) -> str:
    if parent is None:
        return ""
    return "".join(block(b, c) for b in parent)


def brief(e: ET.Element, c: Corpus) -> str:
    return inlines(e.find("doc/brief"), c)


# A name in prose that no markup marks: a qualified name, a call track(), an identifier of words y_ref, or a type of
# several words KalmanNoise. A name that is also an acronym or a word (MPC, Poles) stays as it is written.
PLAIN_NAME = re.compile(r"\bk[A-Z]\w*\b|\b(?:[A-Za-z_]\w*::)+[A-Za-z_]\w*(?:\(\))?|\b[a-z]\w*\(\)|\b[a-z][a-z0-9]*(?:_[a-z0-9]+)*_[a-z][a-z0-9]+\b(?!\.hpp)|\b[A-Z]\w*\b")
NO_NAMES = {"a", "pre", "script", "button", "h1", "h2", "h3", "h4", "th", "b"}  # the elements whose text stays as it is


def name_page(name: str, here: str, c: Corpus, prose: bool = True, foreign: bool = False) -> str:
    """The page or the row of a name in code on the page @p here, "" for none, or for one @p here shows itself. A lower-case word
    without its namespace (notch, expm) is a design's or a function's only where no member, field, or parameter has it, as step has (a
    parameter named for a design, `observer`, is no doubt on a design's page), not where the text is about another tool's names
    (@p foreign: MATLAB®'s `kalman`), and off the reference pages (@p prose false) only with an underscore."""
    bare = re.sub(r"(?:\{\}|\(\))$", "", name).removeprefix("damp::")
    last = bare.removeprefix("design::")
    if bare != last and last in c.design_fns:
        page = page_file("design", last)
    elif last in c.type_pages:
        page = c.type_pages[last]
    elif pages := c.result_pages.get(last):
        page = here if here in pages else f"{pages[0]}#returns"
    elif re.match(r"(?!k[A-Z])[a-z]\w*$", bare):
        design = bare in c.design_fns
        ours = not foreign and bare not in c.member_functions and (bare not in c.values or design and here.startswith(("design.", "option.", "spec."))) and (prose or "_" in bare)
        page = "" if not ours else page_file("design", bare) if design else c.bare_rows.get(bare, "")
    else:
        page = c.rows.get(bare) or c.bare_rows.get(bare, "")
    return "" if page.split("#")[0] == here else page


BLOCK_TAGS = ("p", "li", "td", "summary")
OTHER_TOOLS = re.compile(r"MATLAB|SciPy|python-control|LAPACK|CMSIS|Simulink")


def link_names(body: str, here: str, c: Corpus, prose: bool) -> str:
    """@p body with the names in its code linked to their pages or rows (name_page), once in each paragraph, item, or
    cell, and, with @p prose, the names its prose spells without markup as code too. A page does not link to itself."""
    def page_of(name: str) -> str:
        page = name_page(name, here, c, prose, foreign or in_matlab)
        return "" if page in seen else page

    def code(name: str, shown: str) -> str:
        page = page_of(html.unescape(name))
        if page:
            seen.add(page)
        return f'<a href="{page}"><code>{shown}</code></a>' if page else f"<code>{shown}</code>"

    def plain(m: re.Match[str]) -> str:
        n = m.group(0)
        if re.fullmatch(r"k[A-Z]\w*", n) and n not in c.bare_rows or re.fullmatch(r"[A-Z]\w*", n) and not (n in c.names and re.search(r"[a-z0-9][A-Z]|[A-Z]{2}[a-z]", n) or n in c.type_pages and n.isupper() and n not in c.runtime_names):
            return n
        return code(n, n)

    body = re.sub(rf'<a href="{re.escape(here)}">(<code>.*?</code>)</a>', r"\1", body)
    body = body.replace(f'<a href="{here}#', '<a href="#')
    out, held, seen = [], [], set()
    foreign = in_matlab = False  # the paragraph names another tool, or the section compares with MATLAB®
    tokens = re.split(r"(<[^>]+>)", body)
    for i, t in enumerate(tokens):
        if i % 2:  # a tag
            m = re.match(r"<(/?)(\w+)", t)
            tag = m.group(2) if m else ""
            if tag in NO_NAMES and ("script" not in held or tag == "script"):
                if not m.group(1):
                    held.append(tag)
                elif tag in held:
                    held.remove(tag)
            if tag == "h2" and not m.group(1):
                in_matlab = 'id="matlab"' in t
            if tag in BLOCK_TAGS:
                seen.clear()
                end = next((j for j in range(i + 2, len(tokens), 2) if re.match(rf"</?(?:{'|'.join(BLOCK_TAGS)})\b", tokens[j])), len(tokens))
                foreign = bool(OTHER_TOOLS.search("".join(tokens[i + 1:end:2])))
        elif t and not held:
            if tokens[i - 1] == "<code>" if i else False:
                names_row = not tokens[i - 2] and i > 2 and re.match(r"<summary|<td data-l=\"(Argument|Member|Field|Value|Name|\w*Status)", tokens[i - 3])
                if not names_row and tokens[i + 1] == "</code>" and (linked := code(t, t)).startswith("<a "):
                    out[-1] = linked.split("<code>")[0] + "<code>"
                    t = t + "</code></a>"
                    tokens[i + 1] = ""
            elif prose and not (i and tokens[i - 1].startswith("<code")):
                t = "".join(s if j % 2 else PLAIN_NAME.sub(plain, s) for j, s in enumerate(re.split(r"(\\\(.*?\\\)|\\\[.*?\\\]|&\w+;|&#x?\w+;)", t)))
        out.append(t)
    return "".join(out)


def jump_in_place(body: str) -> str:
    """A design page's @p body with each link to an option or a spec the page lists sent to its entry there: an option's row under
    Options, or the row of the argument a spec fills, which site.js opens and style.css flashes. An entry's own text does not link to
    itself: its option's name is code alone, and the argument's row keeps the way to the spec's page."""
    entry: dict[str, tuple[str, int, int]] = {}  # a type's page -> its entry's id, and where the entry starts and ends
    for m in re.finditer(r'<details id="(opt-(\w+))">.*?</details>', body, re.S):
        entry[f"option.{m.group(2)}.html"] = (m.group(1), m.start(), m.end())
    for m in re.finditer(r'<tr><td data-l="Argument"><code id="(arg-\w+)">.*?</tr>', body, re.S):
        for page in re.findall(r'href="(spec\.\w+\.html)"', m.group(0).split('<td data-l="Type">')[1].split("</td>")[0]):
            entry.setdefault(page, (m.group(1), m.start(), m.end()))

    def jump(m: re.Match[str]) -> str:
        id_, start, end = entry.get(m.group(1), ("", 0, 0))
        if not id_:
            return m.group(0)
        if start <= m.start() < end:
            return m.group(2) if id_.startswith("opt-") else m.group(0)
        return f'<a href="#{id_}">{m.group(2)}</a>'

    return re.sub(r'<a href="((?:option|spec)\.\w+\.html)">(<code>.*?</code>)</a>', jump, body)


def link_docs(body: str) -> str:
    """@p body with a header's mention of a doc, docs/guide.md, "Who owns a law", linked to its page and that heading."""
    def link(m: re.Match[str]) -> str:
        page = DOC_PAGES.get(m.group(1))
        if not page:
            return m.group(0)
        title = next(t for t, _, pg in DOCS if pg == page)
        return f'<a href="{page}{"#" + gh_slug(html.unescape(m.group(2)), {}) if m.group(2) else ""}">{title}{f": {m.group(2)}" if m.group(2) else ""}</a>'

    return re.sub(r'(?<![\w/])(docs/[\w.]+\.md)(?:,? &quot;([^&]+)&quot;)?', link, body)


def sees(es: list[ET.Element], c: Corpus) -> tuple[list[str], list[str]]:
    """The @see entries of @p es, each once: the published sources, and Damp's own names, linked to their pages.

    An entry is Damp's own when it opens with a name of Damp's and quotes no title."""
    papers, own = [], []
    for s in dict.fromkeys(inlines(s, c) for e in es for s in e.findall("doc/sees/see")):
        first = re.match(r"(?:<a [^>]*>)?(?:<code>)?((?:\w+::)*)(\w+)", s)
        if "&quot;" in s or not first or not (first.group(1) or first.group(2) in c.names):
            papers.append(s)
            continue
        parts = re.split(r"(<a .*?</a>|<code>.*?</code>|\\\(.*?\\\))", s)
        parts[::2] = [re.sub(r"((?:\w+::)*)(\w+)(\([^()]*\))?", lambda m: see_name(m, c, not i and not m.start()), t) for i, t in enumerate(parts[::2])]
        own.append("".join(parts))
    return papers, own


def see_name(m: re.Match[str], c: Corpus, opens: bool) -> str:
    """A name in a See also entry, linked to its page or as code; a word of its prose as it is."""
    spelled, name = bool(m.group(1) or m.group(3)), m.group(2)
    page = c.type_pages.get(name) or (page_file("design", name) if (spelled or opens) and name in c.design_fns else "")
    if page := page or (name_page(m.group(1) + name, "", c) if spelled or opens else ""):
        return f'<a href="{page}"><code>{m.group(0)}</code></a>'
    return f"<code>{m.group(0)}</code>" if m.group(1) or opens else m.group(0)


def see_sections(es: list[ET.Element], c: Corpus, toc: list[tuple[str, str]], body: list[str]) -> None:
    for (id_, title), entries in zip((("see", "References"), ("also", "See also")), sees(es, c)):
        section(id_, title, '<ul class="plain">' + "".join(f"<li>{r}</li>" for r in entries) + "</ul>" if entries else "", toc, body)


# --- The conventions (AGENTS.md, "Reference pages") ---------------------------------------------

SECTIONS = ("Options", "Errors", "Algorithm")


def heading_text(b: ET.Element) -> str:
    return "".join(t.text or "" for t in b.iter("literal")).strip()


def split_sections(doc: ET.Element | None) -> tuple[list[ET.Element], dict[str, list[ET.Element]]]:
    """A comment's body, and the blocks under each @par this generator reads (Options, Errors, Algorithm)."""
    body: list[ET.Element] = []
    secs: dict[str, list[ET.Element]] = {}
    cur = body
    for b in list(doc) if doc is not None else []:
        if b.tag == "heading" and heading_text(b) in SECTIONS:
            cur = secs.setdefault(heading_text(b), [])
            continue
        if b.tag == "heading":
            cur = body
        if b.tag == "admonition" and "Compare with MATLAB" in "".join(t.text or "" for t in b.iter("literal")):
            secs.setdefault("MATLAB", []).append(b)
            continue
        cur.append(b)
    return body, secs


def keyed_items(blocks_: list[ET.Element], c: Corpus) -> list[tuple[list[str], str]]:
    """The items of an @par list, each split into the names its leading code spans give and the rest, as HTML."""
    out = []
    for lst in (b for b in blocks_ if b.tag == "list"):
        for li in lst.findall("items/listItem"):
            blk = li.find("blocks")
            bs = list(blk) if blk is not None else []
            if not bs or bs[0].tag != "paragraph":
                continue
            ch = bs[0].find("children")
            nodes = list(ch) if ch is not None else []
            names: list[str] = []
            i = 0
            while i < len(nodes):
                n = nodes[i]
                lit = (n.findtext("literal") or "") if n.tag == "text" else ""
                if n.tag == "code":
                    names.append("".join(t.text or "" for t in n.iter("literal")).strip())
                elif n.tag == "text" and lit.strip() in (",", "", "or", ", or"):
                    pass
                elif n.tag == "text" and lit.lstrip().startswith(":"):
                    rest = ET.Element("text")
                    ET.SubElement(rest, "literal").text = lit.lstrip()[1:]
                    nodes = [rest] + nodes[i + 1:]
                    break
                else:
                    break
                i += 1
            if names:
                html_ = "<p>" + inline_nodes(nodes, c) + "</p>" + blocks(bs[1:], c)
                out.append((names, html_))
    return out


# Types the field tables and Input arguments show under another name: a maintainer's expression,
# not something to write. A detail:: parameter type shows as what the caller writes for it.
DISPLAY_TYPES = {
    "Bounds<detail::integral_count<TQ, TE>(), T>": "Bounds<NI, T>",
    "detail::plant_noise<NX, NY, T, NW, NV>": "KalmanNoise",
    "detail::noise_braces_for<NX, NY, T, NW, NV>": "{.Q = …, .R = …}",
    "detail::poles_for<NX, NU, NY, T, NW, Opts>": "{p, …}",
    "detail::plant_scalar_t<P>": "the plant's scalar",
    "detail::lead_lag_plant_scalar_t<P>": "the plant's scalar",
    "detail::chain_plant_scalar_t<P>": "the plant's scalar",
}


def shown_type(t: ET.Element | None) -> str:
    s = type_text(t)
    return DISPLAY_TYPES.get(s, s)


def example_headers() -> list[Path]:
    """Each example's deploy header, the folder's own: <name>_controller.hpp, _estimator.hpp, or _filter.hpp."""
    return [h for d in sorted((ROOT / "examples").glob("*/*/")) for h in sorted(d.glob(f"{d.name}_*.hpp"))[:1]]


def example_uses(name: str) -> list[tuple[str, str]]:
    """The examples whose deploy header calls design::<name>, with that header's @brief."""
    out = []
    for h in example_headers():
        text = h.read_text(encoding="utf-8")
        if re.search(rf"design::{name}(?:<[^<>()]*>)?\(", text):
            m = re.search(r"@brief\s+(.*)", text)
            out.append((h.parent.relative_to(ROOT).as_posix(), m.group(1).strip() if m else ""))
    return out


# --- Pages --------------------------------------------------------------------------------------

WARNINGS: list[str] = []


def warn(message: str) -> None:
    if message not in WARNINGS:
        WARNINGS.append(message)


@functools.lru_cache(maxsize=None)
def readme() -> dict[str, str]:
    """README.md's own words for the front page: its tagline, its version, and its first sample,
    and the trademark paragraph of every page's foot."""
    text = (ROOT / "README.md").read_text(encoding="utf-8").replace("\r\n", "\n")
    top = text.split("\n## ", 1)[0]
    paras = [" ".join(p.split()) for p in re.split(r"\n\s*\n", top) if p.strip() and not p.lstrip().startswith("#")]
    version = re.search(r"^v(\d+\.\d+\.\d+)", top, re.M)
    words = [p for p in paras if not re.match(r"v\d", p)]
    sample = re.search(r"^## (Plant[^\n]*)\n.*?^```cpp\n(.*?)^```\n\n([^\n]*)", text, re.M | re.S)
    marks = re.search(r"^## Trademarks\n\n(.*?)(?:\n\n|\Z)", text, re.M | re.S)
    if not words or not version or not sample or not marks:
        sys.exit("gen_site: README.md has lost what the site shows: a tagline before the first ##, "
                 "a line starting v<version>, a ```cpp sample under ## Plant …, and a paragraph under ## Trademarks")
    after = re.match(r"[^.]*\.", sample.group(3))
    return {"tagline": words[0], "version": version.group(1), "title": sample.group(1).strip(),
            "sample": sample.group(2).rstrip(), "after": after.group(0) if after else "",
            "trademarks": " ".join(marks.group(1).split())}


def md_inline(s: str) -> str:
    """A line of README Markdown as HTML: its code spans and its links, a relative link sent to the file on GitHub."""
    out = re.sub(r"`([^`]+)`", r"<code>\1</code>", esc(s))

    def link(m: re.Match[str]) -> str:
        href = m.group(2)
        return f'<a href="{href if re.fullmatch(r"[\w.-]+\.html(?:#[\w-]*)?", href) else doc_href(href, "README.md")}">{m.group(1)}</a>'

    return re.sub(r"\[([^\]]+)\]\(([^)]+)\)", link, out)


FONTS_URL = "https://fonts.googleapis.com/css2?family=Inter+Tight:wght@600;700&family=Inter:wght@400;500;600&family=JetBrains+Mono:wght@400;600&display=swap"
MATHJAX_URL = "https://cdnjs.cloudflare.com/ajax/libs/mathjax/3.2.2/es5/tex-svg.min.js"
VENDOR_CSS, VENDOR_JS = FONTS_URL, MATHJAX_URL  # vendor() points them at the build's own copies


ARCHIVE, ONE_PAGE = "damp-docs", "damp-docs.html"  # ARCHIVE as .zip and as .tar.gz


def one_page(pages: list[tuple[str, str, str]]) -> tuple[str, list[tuple[str, str]]]:
    """@p pages (file, title, body) as one page: each an article, its ids and links kept apart by its file's name, every section open, no call builder."""
    stems = {f: "p-" + re.sub(r"[^a-z0-9]+", "-", f.removesuffix(".html").lower()) for f, _, _ in pages}

    def href(m: re.Match[str]) -> str:
        target, _, anchor = m.group(2).partition("#")
        stem = stems.get(target) if target else here
        if stem is None:
            return m.group(0)
        return f'{m.group(1)}"#{stem}--{anchor}"' if anchor else f'{m.group(1)}"#{stem}"'

    out, toc = [], []
    for f, title, body in pages:
        here = stems[f]
        body = re.sub(r'<section class="build".*?</section><script type="application/json" id="build-data">.*?</script>', "", body, flags=re.S)
        body = re.sub(r'\bid="([^"]+)"', lambda m: f'id="{here}--{m.group(1)}"', body)
        body = re.sub(r'(href=)"([^"]*)"', href, body)
        body = re.sub(r"<details(?![^>]*\bopen\b)", "<details open", body)
        out.append(f'<article class="onepage" id="{here}">{body}</article>')
        toc.append((here, title or "Damp"))
    return "\n".join(out), toc


def to_markdown(body: str) -> str:
    """A page's body as Markdown: its headings, lists, tables, and code, its links as their text alone."""
    held: list[str] = []

    def hold(m: re.Match[str]) -> str:
        held.append("\n```cpp\n" + html.unescape(re.sub(r"<[^>]+>", "", m.group(1))).strip("\n") + "\n```\n")
        return f"\n\x00{len(held) - 1}\x00\n"

    def cell(x: str) -> str:
        return " ".join(re.sub(r"</?p[^>]*>|</?[uo]l[^>]*>|</?li[^>]*>", " ", re.sub(r"\x00(\d+)\x00", "", x)).split()).replace("|", "\\|")

    def grid(m: re.Match[str]) -> str:
        rows = [[cell(x) for x in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", r, re.S)] for r in re.findall(r"<tr>(.*?)</tr>", m.group(0), re.S)]
        return "\n\n" + "\n".join("| " + " | ".join(r) + " |" + ("\n|" + " --- |" * len(r) if i == 0 else "") for i, r in enumerate(rows)) + "\n\n"

    t = re.sub(r'<section class="build".*?</script>|<button.*?</button>', "", body, flags=re.S)
    t = re.sub(r"<pre[^>]*>\s*<code[^>]*>(.*?)</code>\s*</pre>", hold, t, flags=re.S)
    t = re.sub(r"<code[^>]*>(.*?)</code>", r"`\1`", t, flags=re.S)
    t = re.sub(r"<table.*?</table>", grid, t, flags=re.S)
    t = re.sub(r"\\\((.*?)\\\)", r"$\1$", t, flags=re.S)
    t = re.sub(r"\\\[(.*?)\\\]", r"\n$$\n\1\n$$\n", t, flags=re.S)
    t = re.sub(r"<a [^>]*>\s*<b>(.*?)</b>\s*<span>(.*?)</span>\s*(?:<small>(.*?)</small>)?\s*</a>", lambda m: f"\n- {m.group(1)}: {m.group(2)}" + (f" ({m.group(3)})" if m.group(3) else "") + "\n", t, flags=re.S)
    t = re.sub(r"<summary>(.*?)</summary>", lambda m: "\n\n- " + m.group(1).replace('<span class=s>', ": ") + "\n", t, flags=re.S)
    t = re.sub(r'<span class="pick">(.*?)</span>', r" (\1)", t)
    t = re.sub(r"<h([1-4])[^>]*>(.*?)</h\1>", lambda m: f"\n\n{'#' * int(m.group(1))} {m.group(2)}\n\n", t, flags=re.S)
    t = re.sub(r"<ol[^>]*?(?: start=(\d+))?>(.*?)</ol>", lambda m: "".join(f"\n{i}. {x}" for i, x in enumerate(re.split(r"<li[^>]*>(?:\s*<p[^>]*>)?", m.group(2))[1:], int(m.group(1) or 1))) + "\n\n", t, flags=re.S)
    t = re.sub(r"<li[^>]*>(?:\s*<p[^>]*>)?", "\n- ", t)
    t = re.sub(r"<p[^>]*>|</p>|</ul>|</ol>|</div>", "\n\n", t)
    t = re.sub(r"</span>\s*<span>", ", ", t)
    t = html.unescape(re.sub(r"<[^>]+>", "", t)).replace("\u200b", "")
    t = re.sub(r"\x00(\d+)\x00", lambda m: held[int(m.group(1))], t)
    return re.sub(r"\n[ \t]*(?:\n[ \t]*)+", "\n\n", t).strip() + "\n"


def compiled(sample: str) -> bool:
    """Whether checks/llms_sample.cpp, which `make` compiles, holds @p sample, its comments and its line breaks aside: clang-format wraps the check's copy its own way."""
    words = lambda code: "".join(re.sub(r"//[^\n]*", "", code).split())  # noqa: E731
    return words(sample) in words((ROOT / "checks" / "llms_sample.cpp").read_text(encoding="utf-8"))


def write_for_assistants(bodies: dict[str, tuple[str, str]], tree: list[Topic], designs: dict[str, Design], c: Corpus) -> None:
    """Every page as Markdown, llms.txt from docs/site/llms.md, and llms-full.txt, which leaves the runtimes' functions and the methods
    to their pages. @p bodies gives each file's title and body."""
    md = {f: to_markdown(body) for f, (_, body) in bodies.items()}
    for f, text in md.items():
        (BUILD / f).with_suffix(".md").write_text(text, encoding="utf-8", newline="\n")

    def line(page: str, name: str, about: str) -> str:
        return f"- [{name}]({SITE_URL}{page.removesuffix('.html')}.md)" + (": " + re.sub(r"\\\((.*?)\\\)", r"$\1$", about) if about else "")

    def summary(page: str) -> str:
        return page_summary(bodies[page][1])

    topics = []
    for t in tree:
        topics += [f"## {t.title}", "", *(line(page, f"design::{n}" if page.startswith("design.") else n, about) for page, n, about in t.links)]
        topics += [line(page, f"design::{n}" if page.startswith("design.") else n, about) for _, ls in t.folded for page, n, about in ls] + [""]
    # The rules first, then the docs, then each page without what only a reader of the method needs. A design's
    # Options are left out and each option's Designs kept: the same notes, once, from the option's side.
    skip = re.compile(r"^## (?:Output arguments|Errors|Algorithm|References|See also|Compare with MATLAB®|Examples?|Example call|Options|Build setup)\n.*?(?=^## |\Z)", re.M | re.S)
    # Find a tool, the Guide, and Configuration are left out too, which llms.txt links: the tool rows restate the pages' ledes, and the Guide's narrative is in llms.md's rules and on the pages. So are the parts a law runs on (APART, the QP solvers).
    order = [page for _, _, page in DOCS[:START_DOCS] if page not in ("examples.html", "gallery.html", "find-a-tool.html", "guide.html", "configuration.html")] + [page_file(k, n) for k in ("design", "option", "spec") for cat, ns in CATEGORIES[k] if cat not in LEFT_OUT for n in ns if n not in MORE | APART]
    pages = "\n\n---\n\n".join(skip.sub("", md[f]).strip() for f in order) + "\n"
    head = (SITE / "llms.md").read_text(encoding="utf-8").replace("\r\n", "\n")
    if not compiled(re.search(r"```cpp\n.*?namespace damp;\n(.*?)```", head, re.S).group(1)):
        warn("the sample in docs/site/llms.md is not the one checks/llms_sample.cpp compiles")
    parts = {
        "version": readme()["version"], "github": GITHUB, "site": SITE_URL, "tokens": f"{round(len(pages) / 4, -4):,.0f}",
        "docs": "\n".join(line(page, title, summary(page)) for title, _, page in DOCS[:START_DOCS]),
        "topics": "\n".join(topics).strip(),
        "optional": "\n".join([line(GLANCE[2], GLANCE[0], summary(GLANCE[2]))] + [line(SECTION_HOME[k], SECTION_TITLES[k], INDEX_LEDES[k]) for k in ("option", "spec")] + [line(page, title, "") for title, _, page in DOCS[START_DOCS:]]),
    }
    index = re.sub(r"\{(" + "|".join(parts) + r")\}", lambda m: parts[m.group(1)], head)
    (BUILD / "llms.txt").write_text(index, encoding="utf-8", newline="\n")
    full = index.split("\n## Docs\n")[0].strip() + "\n\n---\n\n" + pages
    size = (BUILD / "llms-full.txt").write_bytes(full.encode())
    if size > 600_000:  # about 150,000 tokens, which an assistant with a context of 200,000 still takes whole
        warn(f"llms-full.txt is {size // 1000} KB, past its 600: a page kind or a section has grown for every design, or belongs with LEFT_OUT")


GALLERY_BYTES = 15_000_000  # the animations and their pictures, in every publish and every clone of gh-pages


def copy_gallery() -> None:
    """What gallery.html shows: the pictures of docs/site/gallery/, and the animations it links to, which `make` writes into
    examples/plots/. One that is not built is named and not a warning, as a fresh clone has none: site-publish refuses without it."""
    out = BUILD / "gallery"
    shutil.rmtree(out, ignore_errors=True)
    shutil.copytree(SITE / "gallery", out)
    text = (BUILD / "gallery.html").read_text(encoding="utf-8")
    for name in sorted(set(re.findall(r'(?:href|src)="gallery/([^"]+)"', text))):
        built = next((ROOT / "examples" / "plots").glob(f"*/{name}"), None)
        if built is not None:
            shutil.copyfile(built, out / name)
        elif name.endswith(".html"):
            print(f"gen_site: the gallery's {name} is not built yet: run make")
        elif not (out / name).exists():
            warn(f"gallery.html shows {name}, which is not in docs/site/gallery/")
    if (size := sum(f.stat().st_size for f in out.iterdir())) > GALLERY_BYTES:
        warn(f"the gallery is {size / 1e6:.1f} MB, past its {GALLERY_BYTES / 1e6:.0f}")


def check_links() -> None:
    """Every link from a page to another page of the site, to an anchor, or to a file of the repository resolves, and no page repeats an id: a warning for each that does not."""
    pages = {p.name: p.read_text(encoding="utf-8") for p in BUILD.glob("*.html")}
    found = {n: re.findall(r'\sid="?([^"\s>]+)', s) for n, s in pages.items()}
    ids = {n: set(f) for n, f in found.items()}
    for n, f in found.items():
        if len(f) != len(ids[n]):
            warn(f"{n} gives the id {next(i for i in f if f.count(i) > 1)} to two places")
    for name, text in pages.items():
        for href in re.findall(r'href="([^"]+)"', text):
            href = html.unescape(href)
            repo = re.match(re.escape(GITHUB) + r"/(?:blob|tree)/main/([^#]+)", href)
            if repo and not (ROOT / repo.group(1)).exists():
                warn(f"{name} links to {repo.group(1)}, which is no file of the repository")
            if re.match(r"^(https?:|mailto:|javascript:)", href) or href == "#" or href.startswith(("vendor/", "gallery/")) or href.endswith((".css", ".zip", ".tar.gz", ".js", ".svg", ".md", ".txt")):
                continue
            path, _, frag = href.partition("#")
            target = path.split("?")[0] or name
            if target not in pages:
                warn(f"{name} links to {href}, which is no page of the site")
            elif frag and frag not in ids[target]:
                warn(f"{name} links to {href}, an anchor {target} does not have")


def check_takers() -> None:
    """Every option and spec a design's page shows, a row of its Options or the type of an argument, lists that design on its own page: a warning for each that does not."""
    listed: dict[str, set[str]] = {}
    for page in sorted(BUILD.glob("design.*.html")):
        text = page.read_text(encoding="utf-8")
        types = "".join(re.findall(r'<td data-l="Type">(.*?)</td>', text, re.S) + re.findall(r'<a class="more" [^>]*>', text))
        for t in sorted(set(re.findall(r'href="((?:option|spec)\.\w+\.html)"', types))):
            if t not in listed:
                listed[t] = set(re.findall(r'href="(design\.\w+\.html)"', (BUILD / t).read_text(encoding="utf-8").partition('<h2 id="designs">')[2].partition("<h2 ")[0]))
            if page.name not in listed[t]:
                warn(f"{t} does not list design::{page.name.split('.')[1]}, which takes it")


def unique_ids(body: str) -> str:
    """@p body with each id that it repeats numbered from its second place on, f-control-1157 and f-control-1157-2: a link to it goes to the first."""
    seen: dict[str, int] = {}

    def number(m: re.Match[str]) -> str:
        seen[m.group(1)] = n = seen.get(m.group(1), 0) + 1
        return m.group(0) if n == 1 else f' id="{m.group(1)}-{n}"'

    return re.sub(r'\sid="([^"]+)"', number, body)


def nobody(t: tarfile.TarInfo) -> tarfile.TarInfo:
    """@p t without the name of the user who built the site, which a tar holds for each file."""
    t.uid = t.gid = 0
    t.uname = t.gname = ""
    t.mode = 0o644
    return t


def package(pages: list[tuple[str, str, str]]) -> None:
    """The site as damp-docs.zip and damp-docs.tar.gz, in a damp-docs/ folder: every page, the stylesheet, the script, and the vendored fonts and MathJax."""
    files = [(f, f"{ARCHIVE}/" + f.relative_to(BUILD).as_posix()) for f in sorted(BUILD.rglob("*")) if f.is_file() and f.suffix in (".html", ".css", ".js", ".svg", ".webp", ".woff2")]

    def zip_() -> None:
        with zipfile.ZipFile(BUILD / f"{ARCHIVE}.zip", "w", zipfile.ZIP_DEFLATED) as z:
            for f, name in files:
                z.write(f, name)

    def tar_() -> None:
        with tarfile.open(BUILD / f"{ARCHIVE}.tar.gz", "w:gz") as t:
            for f, name in files:
                t.add(f, name, filter=nobody)

    with concurrent.futures.ThreadPoolExecutor() as pool:  # zlib releases the GIL: the two archives build at once
        for done in [pool.submit(zip_), pool.submit(tar_)]:
            done.result()


def vendor() -> None:
    """The fonts and MathJax copied into build/vendor/ once, and the pages pointed at them, so the site reads offline. Without a network the pages keep the CDN links."""
    global VENDOR_CSS, VENDOR_JS
    import urllib.request

    out = BUILD / "vendor"
    css, js = out / "fonts.css", out / "tex-svg.min.js"
    ua = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/130.0 Safari/537.36"}  # woff2, not ttf

    def get(url: str) -> bytes:
        with urllib.request.urlopen(urllib.request.Request(url, headers=ua), timeout=30) as r:
            return r.read()

    try:
        out.mkdir(parents=True, exist_ok=True)
        if not js.exists():
            js.write_bytes(get(MATHJAX_URL))
        if not css.exists():
            sheet = get(FONTS_URL).decode()
            for i, url in enumerate(dict.fromkeys(re.findall(r"url\((https://[^)]+)\)", sheet))):
                name = f"font{i}.woff2"
                (out / name).write_bytes(get(url))
                sheet = sheet.replace(url, name)
            css.write_text(sheet, encoding="utf-8")
    except (OSError, http.client.HTTPException) as e:  # a truncated download raises IncompleteRead
        WARNINGS.append(f"fonts and MathJax not fetched ({e}): the pages load them from the web")
        return
    VENDOR_CSS, VENDOR_JS = "vendor/fonts.css", "vendor/tex-svg.min.js"


THEME = """<script>try{const q=new URLSearchParams(location.search).get("theme"),t=q!==null?q:localStorage.getItem("damp-theme");if(t)document.documentElement.dataset.theme=t}catch(e){}</script>"""


SITE_SUMMARY = "Design MIMO controllers and estimators in the same C++ that runs them on the MCU: LQR, LQG, MPC, Kalman filters, and PID, at compile time. Header-only, C++20."


def page_summary(body: str) -> str:
    """A page in a line or two, for a search result or a shared link: its lede, else its first paragraph, cut at a word."""
    m = re.search(r'<p class="lede">(.*?)</p>', body, re.S) or re.search(r"<p>(.*?)</p>", body, re.S)
    text = plain_text(re.sub(r"\\\(.*?\\\)", "", m.group(1))) if m else ""
    if len(text) > 160:
        text = text[:157].rsplit(" ", 1)[0].rstrip(",;:") + "…"
    return text or SITE_SUMMARY


def head_meta(file: str, title: str, body: str) -> str:
    """What a search engine, an assistant, and a link preview read of a page. The single-page edition repeats the others, so it stays out of the search."""
    name = f"{title} · Damp, C++ control library" if title else "Damp: compile-time control library for embedded C++"
    url, summary = SITE_URL + ("" if file == "index.html" else file), page_summary(body) if title else SITE_SUMMARY
    robots = '\n<meta name="robots" content="noindex">' if file == ONE_PAGE else f'\n<meta name="google-site-verification" content="{GOOGLE_TAG}">' if file == "index.html" else ""
    return f"""<title>{esc(name)}</title>
<meta name="description" content="{esc(summary)}">{robots}
<link rel="canonical" href="{esc(url)}">
<link rel="alternate" type="text/markdown" href="{esc(file.removesuffix(".html"))}.md">
<meta property="og:site_name" content="Damp"><meta property="og:type" content="website"><meta property="og:url" content="{esc(url)}">
<meta property="og:title" content="{esc(title or "Damp: compile-time controls for embedded C++")}"><meta property="og:description" content="{esc(summary)}">
<meta property="og:image" content="{SITE_URL}card.png"><meta name="twitter:card" content="summary_large_image">"""


def layout(file: str, title: str, crumb: str, body: str, nav: str, toc: list[tuple[str, str]], tab: str) -> str:
    """The page @p file: the top bar (tab: the page's kind, or a doc's page), the sidebar, the body, and the page's contents."""
    toc_html = "".join(f'<a href="#{a}">{esc(t)}</a>' for a, t in toc)
    guides = tuple(page for _, _, page in DOCS[:START_DOCS] if page != "examples.html")  # Examples has a tab of its own
    tabs = [(guides, guides[0], "Guide"), (("examples.html",), "examples.html", "Examples"), (("design", "runtime", "block"), "designs.html", "Topics"), (("full", "option", "spec"), FULL_LISTS[0][3], "Reference")]
    tabs_html = "".join(f'<a href="{h}"{" aria-current=page" if tab in k else ""}>{t}</a>' for k, h, t in tabs)
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
{head_meta(file, title, body)}
<link rel="stylesheet" href="{VENDOR_CSS}">
<link rel="stylesheet" href="style.css">
<link rel="icon" href="icon.svg" type="image/svg+xml">
{THEME}
</head>
<body>
<header class="top">
  <a class="logo" href="index.html"><img src="icon.svg" alt="" width="22" height="22">damp</a><span class="ver">v{esc(readme()["version"])} · C++20, header-only</span>
  <nav class="tabs" aria-label="Site">{tabs_html}<a href="{GITHUB}">GitHub</a></nav>
  <details class="dl"><summary>Download</summary><div><b>Damp</b><a href="{LATEST}">Latest release</a><a href="index.html#get">PlatformIO, CMake</a><b>These docs</b><a href="{ARCHIVE}.zip" download>Offline archive (.zip)</a><a href="{ARCHIVE}.tar.gz" download>Offline archive (.tar.gz)</a><a href="{ONE_PAGE}">Single page (read or print)</a></div></details>
  <button type="button" class="tips" aria-pressed="true">Tooltips</button>
  <div class="theme" role="group" aria-label="Theme"><button type="button" data-t="light">Light</button><button type="button" data-t="dark">Dark</button><button type="button" data-t="">Auto</button></div>
  <button type="button" class="menu" aria-controls="side" aria-expanded="false">Menu</button>
</header>
<div class="shell">
<nav class="side" id="side" aria-label="Reference">{nav}</nav>
<main>
<div class="crumb">{crumb}</div>
{body}
<footer class="foot"><p>Something wrong or unclear{" on this page" if title else ""}? <a href="{GITHUB}/issues/new{"?title=" + urllib.parse.quote(f"Docs, {title}: ") if title else ""}">Open an issue</a>, or see <a href="index.html#help">where to get help</a>.</p>{esc(readme()["trademarks"])}</footer>
</main>
<nav class="toc" aria-label="On this page">{"<b>On this page</b>" + toc_html if toc else ""}</nav>
</div>
<script src="search.js"></script>
<script src="site.js"></script>
<script>window.MathJax={{tex:{{inlineMath:[["\\\\(","\\\\)"]]}},svg:{{fontCache:"global"}}}};</script>
<script defer src="{VENDOR_JS}"></script>
</body>
</html>
"""


class Topic(NamedTuple):
    """A topic of the sidebar: its main designs and its blocks as (page, name, description), the groups folded under them
    (its runtimes, then MORE's functions) as (heading, links), and the types only its designs take, as (heading, [(page, name)])."""
    title: str
    links: list[tuple[str, str, str]]
    folded: list[tuple[str, list[tuple[str, str, str]]]]
    types: list[tuple[str, list[tuple[str, str]]]]


def in_topic(kind: str, cat: str) -> list[str]:
    """The names CATEGORIES gives the topic @p cat of @p kind, none where it lists no such topic."""
    return dict(CATEGORIES[kind]).get(cat, [])


def nav_tree(designs: dict[str, Design], takers: Takers, c: Corpus) -> list[Topic]:
    """The topics. An option or a spec that designs of one group's topics alone take is on each of those topics' pages, one that others
    take too on the page of the topic it is filed under (KalmanNoise), and one filed under no topic (ActuatorLimits) on none:
    options.html and specs.html have them all."""
    topic_of = {n: cat for cat, names in CATEGORIES["design"] for n in names}
    own: dict[str, dict[str, list[tuple[str, str]]]] = {}
    for kind in ("option", "spec"):
        for cat, names in CATEGORIES[kind]:
            for n in names:
                topics = {topic_of[d] for d in takers.get(n, {})}
                if len({GROUP_OF[t] for t in topics}) == 1:  # one group's topics alone take it (CutoffSpec: first order and biquads): on each of their pages
                    on = sorted(topics)
                else:
                    on = [cat] if cat in topics or (kind == "option" and not topics) else []  # no design takes it: a runtime does (SigmaPoints)
                for t in on:
                    own.setdefault(t, {}).setdefault(SECTION_TITLES[kind], []).append((page_file(kind, n), n))

    def functions(names: list[str]) -> list[tuple[str, str, str]]:
        return [(page_file("design", n), n, plain_text(lede_sentence(designs[n]))) for n in names]

    def runtime(n: str) -> tuple[str, str, str]:
        return (page_file("runtime", n), n, plain_text(brief(c.records[n][0], c)))

    def block(n: str) -> tuple[str, str, str]:
        return (page_file("block", n), n, ", ".join(dict.fromkeys(m for e in block_symbols(n, c) if not (m := e.findtext("name") or "").startswith("operator"))))

    tree = []
    for cat, names in CATEGORIES["design"]:
        main, more = functions([n for n in names if n not in MORE | APART]), functions([n for n in names if n in MORE])
        pages = [block(n) for n in in_topic("block", cat) if n not in APART]
        types = [runtime(n) for n in in_topic("runtime", cat) if n in CORE_TYPES]
        runtimes = [runtime(n) for n in in_topic("runtime", cat) if n not in CORE_TYPES and n not in APART]
        apart = [(h, [functions([n])[0] if n in names else runtime(n) if n in in_topic("runtime", cat) else block(n) for n in ns
                      if n in names or n in in_topic("runtime", cat) or n in in_topic("block", cat)]) for h, ns in SUBLISTS.items()]
        # Pages of blocks are what the Toolbox is for, and a detail of any topic with designs. A topic's core types lead it.
        top = types + main + pages
        if cat in TOPIC_ORDER:  # a walk of its own: its overview's order, blocks and runtimes among the designs
            by_name = {n: ln for ln in top + runtimes for _, n, _ in [ln]}
            order = TOPIC_ORDER[cat]
            if (stray := [n for n in order if n not in by_name]) or (left := [n for _, n, _ in top if n not in order]):
                sys.exit(f"gen_site: TOPIC_ORDER[{cat!r}] in tools/gen_site.py: {'names ' + ', '.join(stray) + ', not at its top level' if stray else 'leaves out ' + ', '.join(left)}")
            top, runtimes = [by_name[n] for n in order], [ln for ln in runtimes if ln[1] not in order]
        tree.append(Topic(cat, top, [("Runtimes", runtimes), *apart, ("More functions", more)], list(own.get(cat, {}).items())))
    return tree


def nav_html(current: str, tree: list[Topic]) -> str:
    """The sidebar: the search, the docs to start from, the topics, the full lists, then the release docs. The current page's topic is
    open and the page marked; a topic's name opens its page, its arrow folds it, and opening one closes the last."""
    marked = SECTION_HOME[kind] if (kind := current.split(".")[0]) in ("option", "spec") else current  # an option's page marks Options

    def link(page: str, text: str, title: str = "") -> str:
        cls = " ".join(k for k, has in (("title", page.startswith("block.")), ("on", page == marked)) if has)
        on = (f' class="{cls}"' if cls else "") + (' aria-current="page"' if page == marked else "")
        hint = PLAIN_NAMES.get(text) if page.startswith("design.") else TOPIC_HINTS.get(text) if page.startswith("topic.") else None
        plain = f" <i>{esc(hint)}</i>" if hint else ""
        return f'<a href="{page}"{on}' + (f' title="{esc(title)}"' if title else "") + f">{esc(text)}{plain}</a>"

    def docs(heading: str, entries: list[tuple[str, str, str]]) -> str:
        return f'<div class="navsec docs"><span class="navh">{heading}</span>' + "".join(link(page, t) for t, _, page in entries) + "</div>"

    out = ['<input id="q" type="search" placeholder="Search (press /)" aria-label="Search the docs" autocomplete="off"><div id="qres" hidden></div><div id="tree">',
           docs("Start here", [*DOCS[:START_DOCS], ("Get help", "", "index.html#help")]), '<div class="navsec"><a class="navh" href="designs.html">Topics</a>']
    by_title = {t.title: t for t in tree}

    def topic(t: Topic) -> tuple[str, bool]:
        folded, inside = "", topic_file(t.title) == current
        for heading, ls in t.folded:
            on = any(page == current for page, _, _ in ls)
            inside = inside or on
            folded += f'<details class="cat sub"{" open" if on else ""}><summary>{heading}</summary>{"".join(link(*ln) for ln in ls)}</details>' if ls else ""
        inside = inside or any(page == current for page, _, _ in t.links)
        return f'<details class="cat" name="topic"{" open" if inside else ""}><summary>{link(topic_file(t.title), t.title)}</summary>{"".join(link(*ln) for ln in t.links)}{folded}</details>', inside

    for group, titles in TOPIC_GROUPS:
        shown = [topic(by_title[t]) for t in titles]
        if len(shown) == 1:
            out.append(shown[0][0])  # a group of one topic shows as that topic
        else:
            is_open = " open" if any(inside for _, inside in shown) else ""
            is_open = " open" if is_open or group_file(group) == current else ""
            out.append(f'<details class="cat grp" name="group"{is_open}><summary>{link(group_file(group), group)}</summary>{"".join(html_ for html_, _ in shown)}</details>')
    lists = [GLANCE, ERRORS] + [(t, src, page) for t, _, src, page, _ in FULL_LISTS] + [("MATLAB® names", "", MATLAB_PAGE)] + [(SECTION_TITLES[k], "", SECTION_HOME[k]) for k in ("option", "spec")]
    out += ["</div>", docs("Full list", lists), docs("Releases", DOCS[START_DOCS:]), "</div>"]
    return "".join(out)


def crumb_html(kind: str, cat: str) -> str:
    if SECTION_HOME[kind] == "designs.html":
        group = GROUP_OF.get(cat, cat)
        via = f' › <a href="{group_file(group)}">{esc(group)}</a>' if group != cat else ""
        return f'<a href="designs.html">Topics</a>{via} › <a href="{topic_file(cat)}">{esc(cat)}</a>'
    return f'<a href="{SECTION_HOME[kind]}">{SECTION_TITLES[kind]}</a> › <a href="{SECTION_HOME[kind]}#{slug(cat)}">{esc(cat)}</a>'


def details(summary: str, inner: str, sub: str = "", open_: bool = False, id_: str = "") -> str:
    f = f'<span class="f">{sub}</span>' if sub else ""
    i = f' id="{id_}"' if id_ else ""
    return f'<details{i}{" open" if open_ else ""}><summary>{summary}{f}</summary><div class="body">{inner}</div></details>'


def section(id_: str, title: str, inner: str, toc: list[tuple[str, str]], body: list[str]) -> None:
    if inner:
        toc.append((id_, title))
        body.append(f'<h2 id="{id_}">{esc(title)}</h2>{inner}')


TEX_WORDS = {"alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "Delta": "Δ", "epsilon": "ε", "varepsilon": "ε", "zeta": "ζ", "eta": "η",
             "theta": "θ", "kappa": "κ", "lambda": "λ", "mu": "μ", "nu": "ν", "pi": "π", "rho": "ρ", "sigma": "σ", "Sigma": "Σ", "tau": "τ",
             "phi": "φ", "omega": "ω", "Omega": "Ω", "cdot": "·", "times": "×", "le": "≤", "ge": "≥", "leq": "≤", "geq": "≥", "approx": "≈",
             "infty": "∞", "pm": "±", "to": "→", "top": "ᵀ", "sqrt": "√", "sum": "Σ", "partial": "∂", "dot": "", "hat": "", "bar": "", "mathrm": "", "text": ""}


def plain_math(tex: str) -> str:
    """LaTeX as plain text, near enough for a tooltip: \\omega_c reads ω_c, \\frac{a}{b} a/b."""
    t = re.sub(r"\\frac\{([^{}]*)\}\{([^{}]*)\}", r"(\1)/(\2)", tex)
    t = re.sub(r"\\([A-Za-z]+)", lambda m: TEX_WORDS.get(m.group(1), m.group(1)), t)
    return re.sub(r"\\[,;:! ]|[{}]", "", t).replace("^ᵀ", "ᵀ")


def plain_text(html_: str) -> str:
    text = re.sub(r"\\\((.*?)\\\)|\\\[(.*?)\\\]", lambda m: plain_math(m.group(1) or m.group(2) or ""), html_, flags=re.S)
    return " ".join(html.unescape(re.sub(r"<[^>]+>", "", text)).split())


def capitalized(html_: str) -> str:
    """A note's first word with a capital: an `@par Options` item continues "`Name`:" in the header, and on a page it
    stands under its own heading. A word of one letter (a signal, u, x) other than the article a, or with a digit or an
    underscore, is a name, kept as it is."""
    return re.sub(r"^<p>([a-z])(?=[a-z]+(?:-[a-z]+)*[\s,.:;)]|(?<=>a) [A-Za-z<])", lambda m: "<p>" + m.group(1).upper(), html_)


class Design:
    """A design's forms, read by the conventions: their overloads, the names their call lines give, bodies, and @par sections."""

    def __init__(self, name: str, c: Corpus):
        self.name, self.c = name, c
        # An overload whose @brief starts "Refuses" exists only to fail a wrong call at compile time: not a form.
        self.fs = [f for f in c.functions(name) if not inlines(f.find("doc/brief"), c).startswith("Refuses")]
        self.parts = [split_sections(f.find("doc/document")) for f in self.fs]
        self.option_notes: dict[str, list[str]] = {}  # an option -> its notes, each labelled by its form where the forms' differ
        self.note_names: dict[str, tuple[list[str], str]] = {}  # a note as shown -> the options it names, and its text as written
        note_forms: dict[str, list[tuple[int, str]]] = {}
        for i, (_, secs) in enumerate(self.parts):
            for names, html_ in keyed_items(secs.get("Options", []), c):
                self.note_names[capitalized(html_)] = (names, html_)
                for n in names:
                    note_forms.setdefault(n, []).append((i, capitalized(html_)))
        self.said_of: dict[str, list[str]] = {}  # an option's note as shown -> every option the header says it of
        self.no_options = name in c.lists and not c.lists[name].kinds and name not in LISTS_PARTS  # its pack takes nothing yet (eso): the calls and Input arguments leave it out
        self.targs = [spelled_tparams(f) for f in self.fs]
        self.args = [self.arg_names(f) for f in self.fs]
        # A form with Ts is the twin of the form without it whose other arguments it repeats (its first may be named
        # plant where the other's is sys): the page shows the two as one, design::fn(sys, [Ts,] …).
        self.twin: dict[int, int] = {}  # the form with Ts -> its form without
        for j, a in enumerate(self.args):
            i = next((i for i, b in enumerate(self.args) if a and b and (a[0] == b[0] or {a[0], b[0]} == {"plant", "sys"}) and a[1:2] == ["Ts"] and b[1:] == a[2:] and self.targs_of(i) == self.targs_of(j)), None)
            if i is not None:
                self.twin[j] = i
                a[0] = self.args[i][0]
        self.sampled = {i: j for j, i in self.twin.items()}  # the form without Ts -> its twin
        self.typed: set[int] = set()  # the forms whose names alone do not tell them apart, StateSpace<1, 1, 1, T> from StateSpace<2, 1, 1, T>: their call lines give the types too
        for n, notes in note_forms.items():
            texts = list(dict.fromkeys(h for _, h in notes))
            names_of = {h: self.note_names[h][0] for h in texts}
            if len(texts) > 1 and len({i for i, _ in notes}) > 1:  # the forms say different things: each says which it is
                labelled = {h.replace("<p>", "<p>" + self.form_note_label(i), 1): names_of[h] for i, h in notes}
                texts, names_of = list(labelled), labelled
            self.option_notes[n] = texts
            self.said_of |= names_of
        lines = [self.call(i) for i in range(len(self.fs))]
        self.typed = {i for i, ln in enumerate(lines) if i not in self.twin and any(ln == m and j != i and j not in self.twin for j, m in enumerate(lines))}
        lines = [self.call(i) for i in range(len(self.fs)) if i not in self.twin]
        for ln in sorted({ln for ln in lines if lines.count(ln) > 1}):
            warn(f"two forms of design::{self.name} print the same call line, {ln}")

    def notes_on(self, name: str) -> str:
        """The notes on the option @p name for its own page. One the header says of several types of its kind, and that names one of
        them in its text (the disturbance models': "a CustomDisturbance's B_d is …"), opens with the names of all it is said of."""
        kin = next((ns for rs in self.c.options.values() if name in (ns := [r.findtext("name") for r in rs])), [])
        out = ""
        for h in self.option_notes.get(name, []):
            of = [n for n in self.said_of.get(h, []) if n in kin]
            out += h.replace("<p>", "<p>" + option_table.listing([f"<code>{esc(n)}</code>" for n in of]) + ": ", 1) if len(of) > 1 and any(re.search(rf"\b{n}\b", plain_text(h)) for n in of) else h
        return out

    def form_note_label(self, i: int) -> str:
        """What a note of form @p i opens with where another form says otherwise: With Ts, Without Ts, or its call."""
        return "With <code>Ts</code>: " if i in self.twin else "Without <code>Ts</code>: " if i in self.sampled else f"<code>{esc(self.call(i, ''))}</code>: "

    def form_cell(self, forms: list[int]) -> str:
        """The forms @p forms as a table names them, linked to their descriptions: With Ts or Without Ts where the design has those two
        alone, else each one's call without its options, pid(plant, Ts, rule), and one call for a form and its twin, pid(plant, [Ts,] rule)."""
        out = []
        for i in forms:
            if self.twin.get(i) in forms:
                continue
            pair = self.sampled.get(i) in forms
            if len(self.fs) == 2 and self.twin and not pair:
                label = ("With" if i in self.twin else "Without") + " <code>Ts</code>"
            else:
                label = f"<code>{esc(self.call(i, '', merged=pair).replace(', opts...', ''))}</code>"
            out.append(f'<p><a href="#{self.anchor(i)}">{label}</a></p>')
        return "".join(out)

    def arg_names(self, f: ET.Element) -> list[str]:
        """The names a form's call line gives its arguments: the header's, except where another form has the
        same names, an argument whose type differs there is named from its type (FOPDT model: fopdt)."""
        ps = f.findall("params/param")
        names = [p.findtext("name") or "" for p in ps]
        clash = [g for g in self.fs if g is not f and [p.findtext("name") or "" for p in g.findall("params/param")] == names]
        for i, p in enumerate(ps):
            if any(bare_type(g.findall("params/param")[i]) != bare_type(p) for g in clash):
                names[i] = snake(bare_type(p))
        return [n + "..." if is_pack(p) else n for n, p in zip(names, ps)]

    def targs_of(self, i: int) -> list[str]:
        return [t.findtext("name") or "" for t in self.targs[i]]

    def call(self, i: int, ns: str = "design::", merged: bool = True) -> str:
        """Form i as its call line under Description writes it, untyped: design::mpc<NP, NC>(sys, weights, opts...); a form with a twin
        writes the two, design::mpc<NP, NC>(sys, [Ts,] weights, opts...), unless not @p merged."""
        targs = "<" + ", ".join(self.targs_of(i)) + ">" if self.targs[i] else ""
        args = ", ".join(f"{arg_type(p)} {a}" if i in self.typed else a for p, a in zip(self.fs[i].findall("params/param"), self.args[i]) if not (self.no_options and is_pack(p)))
        if merged and i in self.sampled:
            args = args.replace(", ", ", [Ts,] ", 1) if len(self.args[i]) > 1 else args + "[, Ts]"
        return f"{ns}{self.name}{targs}({args})"

    def result(self, f: ET.Element) -> ET.Element | None:
        """The record form @p f returns, whose fields the page lists: the one its @return names with @ref, else its return type's."""
        ret = f.find("doc/returns/returns")
        ids = [r.findtext("id") for r in ret.iter("reference")] if ret is not None else []
        ids += [i.text for i in f.find("returnType").iter("id")]
        recs = (self.c.by_id.get(i or "") for i in ids)
        return next((r for r in recs if r is not None and r.tag == "record" and r.findtext("name") not in DATA_TYPES and self.c.members(r, "variables")), None)

    def anchor(self, i: int) -> str:
        return f"form-{self.twin.get(i, i) + 1}"


def error_rows(d: Design) -> list[tuple[str, str, str]]:
    """The Errors table: a row per status and the forms that say the same of it, each the status, the forms, and when. The forms are
    "" where the first form alone speaks of the status, or every form alike: a later overload says what it changes, so its silence
    leaves the first's to stand, and a status only it gives is its own. A twin's silence leaves its earlier twin's in the same way."""
    said: dict[str, dict[int, list[str]]] = {}  # a status -> each form that speaks of it -> what it says
    for i, (_, secs) in enumerate(d.parts):
        for names, html_ in keyed_items(secs.get("Errors", []), d.c):
            for n in names:
                said.setdefault(n.split("::")[-1], {}).setdefault(i, []).append(capitalized(html_))
    out = []
    for status, forms in said.items():
        for a, b in [(min(pair), max(pair)) for pair in d.twin.items()]:
            if a in forms and b not in forms:
                forms[b] = forms[a]
        by_text: dict[str, list[int]] = {}
        for i in sorted(forms):
            for text in dict.fromkeys(forms[i]):
                by_text.setdefault(text, []).append(i)
        rows: dict[tuple[int, ...], str] = {}
        for text, group in by_text.items():
            rows[tuple(group)] = rows.get(tuple(group), "") + text
        out += [(status, d.form_cell(list(group)) if len(rows) > 1 or 0 not in group else "", when) for group, when in rows.items()]
    return out


def result_doc(rec: ET.Element, c: Corpus) -> str:
    """A design's result under Output arguments: its whole Doxygen (an example of taps entered by hand), its fields, those
    only its runtime reads folded under one row (READ_BY_USERS), and its member functions."""
    name = rec.findtext("name") or ""
    if name in c.type_pages:
        return f"<p>See {type_link(name, c)}.</p>"
    text = blocks(split_sections(rec.find("doc/document"))[0], c)
    out = details(f"<code>{esc(name)}</code><span class=s>{stopped(brief(rec, c))}</span>", text) if text else ""
    fields = c.members(rec, "variables")
    users = READ_BY_USERS.get(name)
    shown = sorted((v for v in fields if v.findtext("name") in users), key=lambda v: users.index(v.findtext("name"))) if users else fields
    rest = [v for v in fields if v not in shown]

    def rows(vs: list[ET.Element]) -> list[list[str]]:
        return [[f'<code>{esc(v.findtext("name"))}</code>', stopped(brief(v, c))] for v in vs]
    out += table(["Member", "Meaning"], rows(shown))
    if rest:
        out += '<div class="rows">' + details(f"{len(rest)} more fields<span class=s>The data its runtime reads.</span>", table(["Member", "Meaning"], rows(rest))) + "</div>"
    if fs := [f for f in own_functions(rec, c) if brief(f, c)]:
        out += "<h4>Functions</h4>" + function_rows(fs, c)
    return out


def arg_type(p: ET.Element) -> str:
    """A parameter's type as Input arguments shows it: without const, &, and a detail:: spelling."""
    if shown := p.get("shown"):
        return shown
    t = type_text(p.find("type"))
    t = re.sub(r"^const ", "", t)
    t = re.sub(r"&+(\.\.\.)?$", r"\1", t)
    return DISPLAY_TYPES.get(t, t)


def form_label(label: str) -> str:
    """A form's label in Input arguments: With Ts, Without Ts, or the form's call."""
    if label in ("With Ts", "Without Ts"):
        return esc(label).replace("Ts", "<code>Ts</code>")
    return f"<code>{esc(label)}</code>"


OPTS_RULE = ", in any order, at most one of each kind"


def opts_text(text: str) -> str:
    """The `opts` argument's text with the rule every design shares, which the Options section states, cut to a link there."""
    return text.replace(OPTS_RULE, ', under <a href="#opt">Options</a>', 1)


def slot_types(d: Design) -> dict[str, list[str]]:
    """The spec slots whose type is a template argument, by argument name: the types each takes (the `<design>_spec`
    list, else SLOT_TYPES)."""
    out = {a: ts for (dn, a), ts in SLOT_TYPES.items() if dn == d.name}
    if SPECS.get(d.name):
        # the slot is the last argument before the options of a form whose spec follows Ts: adrc<NX>(gains, Ts, …) ends on Ts
        ends = [[a for a, p in zip(args, f.findall("params/param")) if not is_pack(p)][-1:] for f, args in zip(d.fs, d.args)]
        name = next((e[0] for e in ends if e and e[0] != "Ts"), ends[0][0])
        out[name] = [r.findtext("name") or "" for k in SPECS[d.name] for r in kind_types(k, d.c, d.c.labels)]
    return out


def type_link(name: str, c: Corpus, text: str = "") -> str:
    """A type's name in code, linked to its page when it has one."""
    page = c.type_pages.get(name)
    code = f"<code>{esc(text or name)}</code>"
    return f'<a href="{page}">{code}</a>' if page else code


def either(cells: list[str]) -> str:
    return cells[0] if len(cells) == 1 else ", ".join(cells[:-1]) + (", or " if len(cells) > 2 else " or ") + cells[-1]


def stopped(html_: str) -> str:
    """A table's text ended by a full stop: a `///<` often leaves it out, where a @param or a @brief has it."""
    return html_ if not html_ or re.search(r"[.!?:]$", plain_text(html_)) else html_ + "."


def type_cell(t: str, c: Corpus) -> str:
    """An argument's type, linked to the page of the type it names (InnovationDOBSpec<T> to spec.InnovationDOBSpec.html); words, not a type, stay out of code."""
    if t in (DISPLAY_TYPES["detail::plant_scalar_t<P>"], MODEL_SCALAR):
        return esc(t)
    if m := re.fullmatch(r"template argument, (.+?)(?:, default (.+))?", t):
        return f"template argument, <code>{esc(m.group(1))}</code>" + (f", default <code>{esc(m.group(2))}</code>" if m.group(2) else "")
    bare = t
    while re.search(r"<[^<>]*>", bare):
        bare = re.sub(r"<[^<>]*>", "", bare)
    return type_link(bare.split("::")[-1].strip(), c, t)


def option_spelling(rec: ET.Element, c: Corpus) -> str:
    """An option type as the examples write it, inside namespace damp: design::ActuatorLimits, design::InputDelay."""
    ns = c.by_id.get(rec.findtext("parent") or "", ET.Element("x")).findtext("name")
    name = rec.findtext("name") or ""
    return f"{ns}::{name}" if ns and ns != "damp" else name


# The template arguments a call has to name, as no field gives them.
NAMED_TARGS = {"InvariantSet": "<NT_max>"}
# Options that are a list whose entries have no field names of their own, as a call writes them.
LISTED = {"StartBoundary": "position, velocity, …", "EndBoundary": "position, velocity, …", "Waypoints": "p1, p2, …", "Times": "t1, t2, …"}
# The options that a design's call builder starts with, where a call without them does not compile.
BUILDER_STARTS = {"trajectory": ["VelocityLimit", "AccelerationLimit"]}


def option_call(rec: ET.Element, c: Corpus) -> str:
    """An option with a placeholder per field, its real names in declaration order: design::ActuatorLimits{.lower = {…}, .upper = {…}}."""
    fields = c.members(rec, "variables")
    spelling = option_spelling(rec, c) + NAMED_TARGS.get(rec.findtext("name") or "", "")
    if (listed := LISTED.get(rec.findtext("name") or "")) is not None:
        return f"{spelling}{{{listed}}}"
    if len(fields) == 1 and is_list(fields[0]):  # a list, its size deduced: ObserverPoles{…}
        return spelling + "{…}"
    return spelling + "{" + ", ".join(f".{v.findtext('name')} = {'{…}' if is_list(v) else '…'}" for v in fields) + "}"


def kind_types(kind: str, c: Corpus, labels: dict[str, str]) -> list[ET.Element]:
    """A kind's option types, in the order its comment in design/options.hpp names them."""
    named = re.findall(r"`(\w+)`", labels.get(kind, ""))
    recs = c.options.get(kind, [])
    return sorted(recs, key=lambda r: named.index(r.findtext("name")) if r.findtext("name") in named else len(named))


def exclusive_sets(types: dict[str, list], groups: list[list[str]]) -> list[list[str]]:
    """The sets of option kinds a call takes one type of at most, each a choice in one row: the groups that exclude each other, but one whose
    kinds are in several rows of BUILDER_ROWS (a move's Times beside its limits), then each kind of several types. @p types gives each kind's types."""
    groups = [g for g in groups if len({BUILDER_ROW.get(k, "More") for k in g}) == 1]
    grouped = {k for g in groups for k in g}
    return [[k for k in g if k in types] for g in groups] + [[k] for k in types if k not in grouped and len(types[k]) > 1]


def needs_data(kinds: dict[str, dict], needs: dict[str, list[list[str]]]) -> dict[str, dict]:
    """What each of the builder's @p kinds needs (option_table.Listed.needs): for each thing the kinds that would do, `any`, and in a
    `title` the option types to choose first, as the builder's buttons name them."""
    names = lambda one: option_table.listing([t["name"] for k in one for t in kinds[k]["types"]], "or")  # noqa: E731
    held = {k: [[n for n in one if n in kinds] for one in needs[k]] for k in kinds if k in needs}
    return {k: {"any": any_, "title": f"Needs {option_table.listing([names(one) for one in any_])}"} for k, any_ in held.items() if all(any_)}


def builder_data(d: Design, listed: option_table.Listed, labels: dict[str, str], meanings: dict[str, str]) -> dict | None:
    """What the call builder needs: the forms, the kinds of option the design takes with their types and fields, the groups, and what a kind needs."""
    c = d.c
    kinds = {}
    for k in listed.kinds:
        recs = kind_types(k, c, labels)
        if not recs:
            continue
        kinds[k] = {
            "label": recs[0].findtext("name") if len(recs) == 1 else k,
            "title": plain_text(brief(recs[0], c)) if len(recs) == 1 else (lambda s: s[:1].upper() + s[1:])(meanings.get(k, "")),
            "types": [{"name": r.findtext("name"), "call": option_call(r, c), "href": c.pages.get(r.findtext("id") or "", ""), "title": plain_text(brief(r, c))} for r in recs],
            "row": BUILDER_ROW.get(k, "More"),
        }
    if not kinds:
        return None
    spec = spec_slot(d, labels)
    own_row = spec["name"] if spec and all(spec["name"] in a for a in d.args) else None  # the spec of every form has a row of its own, and one that tells two forms apart is in their labels
    forms = []
    for i, f in enumerate(d.fs):
        ps = f.findall("params/param")
        # The form without Ts, beside its twin with Ts, takes the plant already sampled: sysd, as MATLAB names one.
        names = ["sysd" if i in d.sampled and j == 0 and a == "sys" else a for j, a in enumerate(d.args[i])]
        forms.append({
            "label": ", ".join(a for a, p in zip(names, ps) if not is_pack(p) and a != own_row),
            "head": d.call(i).split("(")[0],
            "args": ["kTs" if a == "Ts" else a for a, p in zip(names, ps) if not is_pack(p)],  # AGENTS.md: a call in the docs names its period kTs
            "pack": any(is_pack(p) for p in ps),
            "sampled": "Ts" in d.args[i],  # a delay is a model of the plant: an option of the form that samples it
            "href": "#" + d.anchor(i),
            "title": plain_text(brief(f, c)),
        })
    forms.sort(key=lambda f: not f["sampled"])  # the form with Ts first, the builder's default
    sets = exclusive_sets({k: v["types"] for k, v in kinds.items()}, listed.groups)
    return {
        "forms": forms,
        "spec": spec,
        "groups": sets,
        "apart": [g for g in listed.groups if g not in sets],  # in rows of their own, where choosing one takes the others away
        "needs": needs_data(kinds, listed.needs),
        "chips": [k for k in kinds if not any(k in g for g in sets)],
        "order": list(kinds),
        "kinds": kinds,
        "rows": list(BUILDER_ROWS),
        "on": [k for k in BUILDER_STARTS.get(d.name, []) if k in kinds],
        "sampledOnly": [k for k in kinds if d.twin and kinds[k]["label"] in ("InputDelay", "OutputDelay")],
    }


def spec_slot(d: Design, labels: dict[str, str]) -> dict | None:
    """The argument a design reads its gain or tuning from, as the builder spells it: the types its `<design>_spec`
    list takes, else the record a parameter names when it is an option type or a *Spec (InnovationDOBSpec{.bandwidth = …, …})."""
    c = d.c
    if SPECS.get(d.name):
        recs = [r for k in SPECS[d.name] for r in kind_types(k, c, labels)]
        f = d.fs[0]
        name = [a for a, p in zip(d.args[0], f.findall("params/param")) if not is_pack(p)][-1]
        return {"name": name, "types": [spelled(r, c) for r in recs]}
    for i, f in enumerate(d.fs):
        for a, p in zip(d.args[i], f.findall("params/param")):
            t = arg_type(p).split("<")[0].split("::")[-1]
            if a == "Ts" or is_pack(p) or not (t.endswith("Spec") or any(r.findtext("name") == t for rs in c.options.values() for r in rs)):
                continue
            rec = next((r for r in c.records.get(t, []) if c.members(r, "variables")), None)
            if rec is not None:
                return {"name": a, "types": [spelled(rec, c)]}
    return None


def spelled(rec: ET.Element, c: Corpus) -> dict:
    return {"name": rec.findtext("name"), "call": option_call(rec, c), "title": plain_text(brief(rec, c)), "href": c.type_pages.get(rec.findtext("name") or "", "")}


SPEC_LIST = re.compile(r"^[ \t]*using (\w+)_spec = spec_set<([^;]*)>;", re.M)
SPECS = {n: re.findall(r"kind::(\w+)", listed) for h in sorted(option_table.HEADERS.rglob("*.hpp"))
         for n, listed in SPEC_LIST.findall(h.read_text(encoding="utf-8"))}
SPECS.setdefault("mhe", SPECS["kalman"])  # design::mhe checks its noise without a list of its own


def builder_html(data: dict) -> str:
    js = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    return (
        '<section class="build" id="build" aria-label="Build the call">'
        '<div class="ctl" id="bctl"></div>'
        '<div class="out"><pre><code id="bcall" aria-live="polite"></code></pre>'
        '<div class="bfoot"><button class="copy" id="bcopy" type="button">Copy</button></div></div>'
        "</section>"
        f'<script type="application/json" id="build-data">{js}</script>'
    )


def design_page(d: Design, listed: option_table.Listed, meta: tuple[dict[str, str], dict[str, str]], cat: str) -> tuple[str, list[tuple[str, str]]]:
    c, fs, name = d.c, d.fs, d.name
    labels, meanings = meta
    q = f"design::{name}"
    header = fs[0].findtext("loc/defLoc/shortPath") or ""
    first_body = d.parts[0][0]
    lede = inlines(first_body[0], c) if first_body and first_body[0].tag == "paragraph" else brief(fs[0], c)
    first, rest = split_first_sentence(lede)  # the lede is the opening paragraph's first sentence, and the rest is the overview under it
    body = [f"<h1>{esc(q).replace('::', '::<wbr>').replace('_', '_<wbr>')}</h1>", f'<p class="lede">{first}</p>', f'<div class="meta"><span>Header <a href="{GITHUB}/blob/main/inc/{esc(header)}"><b>&lt;{esc(header)}&gt;</b></a></span><span>Category <b>{esc(cat)}</b></span></div>']
    toc: list[tuple[str, str]] = []
    section("overview", "Overview", f"<p>{rest}</p>" if rest else "", toc, body)
    shown = next((b for _, (text, _) in zip(fs, d.parts) for b in text if b.tag == "code" and not md_table(b)), None)  # the first example of any form
    section("example", "Example", blocks([shown], c) if shown is not None else "", toc, body)

    data = builder_data(d, listed, labels, meanings)
    if data:
        toc.append(("build", "Build the call"))
        body.append(builder_html(data))

    def body_of(k: int) -> list[ET.Element]:  # the first overload's opening paragraph is the lede, and the example shown is above
        return [b for b in (d.parts[k][0][1:] if k == 0 and lede != brief(fs[0], c) else d.parts[k][0]) if b is not shown]

    desc = ""
    for i, f in enumerate(fs):
        if i in d.twin:
            continue
        j = d.sampled.get(i)
        a, b = (j, i) if j is not None else (i, None)  # the form with Ts leads: a design starts from the continuous plant
        decl = declaration(fs[a], q) + ("\n\n" + declaration(fs[b], q) if b is not None else "")
        inner = f'<pre class="decl"><code class=hl>{esc(decl)}</code></pre>' + blocks(body_of(a), c)
        if b is not None:
            inner += f"<h4>Without <code>Ts</code></h4><p>{brief(fs[b], c)}</p>" + blocks(body_of(b), c)
        said = a == 0 and lede == brief(fs[a], c)  # the lede is this form's @brief already: the line shows the call alone
        desc += details(f"<code class=hl>{esc(d.call(i))};</code>" + ("" if said else f"<span class=s>{brief(fs[a], c)}</span>"), inner, id_=d.anchor(i))
    section("description", "Description", f'<button class="reset" id="expand" type="button">Expand all</button><div class="rows forms">{desc}</div>', toc, body)

    # Input arguments: the template arguments a caller spells, then every @param once by the name its
    # call lines give it, in the order the longest forms place them, with the forms that read it
    # differently; the options last.
    entries: dict[str, tuple[int, list[tuple[str, str, str]]]] = {}
    place: dict[str, int] = {}
    for i, f in enumerate(fs):
        label = "With Ts" if i in d.twin else "Without Ts" if i in d.sampled else d.call(i, "")
        tdocs = {t.findtext("name"): t for t in f.findall("doc/tparams/tParam")}
        for tp in d.targs[i]:
            n = tp.findtext("name") or ""
            if n not in tdocs:
                warn(f"design::{name}'s template argument {n} has no @tparam ({f.findtext('loc/defLoc/shortPath')}:{f.findtext('loc/defLoc/lineNumber')})")
            kind = "typename" if tp.tag == "type" else type_text(tp.find("type"))
            dflt = tparam_default(tp)
            entries.setdefault(n, (0, []))[1].append((label, f"template argument, {kind}" + (f", default {dflt}" if dflt else ""), inlines(tdocs.get(n), c)))
        docs = {p.findtext("name"): p for p in f.findall("doc/params/param")}
        for j, (p, shown) in enumerate(zip(f.findall("params/param"), d.args[i])):
            if d.no_options and is_pack(p):
                continue
            n = shown.removesuffix("...")
            place[n] = max(place.get(n, 0), j)
            entries.setdefault(n, (2 if is_pack(p) else 1, []))[1].append((label, arg_type(p), inlines(docs.get(p.findtext("name")), c)))
    rows = []
    slots = slot_types(d)
    for n in sorted(entries, key=lambda n: (entries[n][0], place.get(n, 0))):
        uses = entries[n][1]
        uses = [(lb, ty, stopped(opts_text(t) if entries[n][0] == 2 else t)) for lb, ty, t in uses]
        texts = list(dict.fromkeys(t for _, _, t in uses if t))
        types = list(dict.fromkeys(ty for _, ty, _ in uses))
        if len(texts) > 1:  # each form's text, under its label: one form's text alone would read as the rule for all
            meaning = "".join(f"<p>{', '.join(form_label(lb) for lb in dict.fromkeys(lb for lb, _, x in uses if x == t))}: {t}</p>" for t in texts)
        else:
            meaning = texts[0] if texts else ""
        rows.append([f'<code id="arg-{esc(n)}">{esc(n)}</code>', either([type_link(t, c) for t in slots[n]] if n in slots else [type_cell(t, c) for t in types]), meaning])
    req = table(["Argument", "Type", "Meaning"], rows, "fields") if rows else ""
    section("inputs", "Input arguments", req, toc, body)

    opt = "<p>Trailing options may appear in any order, with at most one option of each kind.</p>" if listed.kinds else ""
    # A note that names options of several kinds is said once, above the options, not under each of them.
    kind_of = {r.findtext("name"): k for k in listed.kinds for r in kind_types(k, c, labels)}
    shared = {h for h, (ns, _) in d.note_names.items() if len({kind_of[n] for n in ns if n in kind_of}) > 1}
    def named(h: str) -> str:
        """A note said once for the options it names, with their names first."""
        if h not in d.note_names:
            return h
        ns, raw = d.note_names[h]
        return raw.replace("<p>", "<p>" + option_table.listing([f"<code>{esc(n)}</code>" for n in ns]) + ": ", 1)
    for h in sorted(shared, key=list(d.note_names).index):
        opt += named(h)
    recs_of = {k: rs for k in listed.kinds if (rs := kind_types(k, c, labels))}

    def option_row(rec: ET.Element, said: list[str]) -> str:
        n = rec.findtext("name") or ""
        notes = [h for h in dict.fromkeys(d.option_notes.get(n, [])) if h not in shared and h not in said]
        if d.twin and n in ("InputDelay", "OutputDelay"):
            notes.insert(0, "<p>Available only with <code>Ts</code>: delays are discretized together with the continuous plant.</p>")
        inner = f"<h4>On {esc(q)}</h4>" + "".join(notes) if notes else ""
        inner += f'<a class="more" href="{c.pages.get(rec.findtext("id") or "", "#")}">Read more about {esc(n)} →</a>'
        return details(f"<code>{esc(n)}</code><span class=s>{brief(rec, c)}</span>", inner, id_=f"opt-{n}")

    # A block per row of the call builder, and one for each set that excludes its members: "pick one" is said once, in its heading.
    sets = exclusive_sets(recs_of, listed.groups)
    alone = [k for k in recs_of if not any(k in g for g in sets)]
    for row in BUILDER_ROWS:
        for ks in [g for g in sets if g and BUILDER_ROW.get(g[0], "More") == row] + [[k for k in alone if BUILDER_ROW.get(k, "More") == row]]:
            rs = [r for k in ks for r in recs_of[k]]
            pick = '<span class="pick">pick one</span>' if ks in sets and len(rs) > 1 else ""
            # A note that several options of the block share (the disturbance models') is said once, under its heading.
            counts = Counter(h for r in rs for h in dict.fromkeys(d.option_notes.get(r.findtext("name") or "", [])) if h not in shared)
            said = [h for h, k in counts.items() if k > 1]
            note = f'<div class="note">{"".join(named(h) for h in said)}</div>' if said else ""
            if rs:
                opt += f'<div class="rows g-{slug(row)}"><h3>{esc(row)}{pick}</h3>{note}' + "".join(option_row(r, said) for r in rs) + "</div>"
    # A paragraph after the list says which option of its siblings the design leaves out, and what to use: it has no row to go in.
    opt += "".join(dict.fromkeys(blocks([b for b in secs.get("Options", []) if b.tag != "list"], c) for _, secs in d.parts))
    section("opt", "Options", opt, toc, body)

    # One entry per type the forms return, its text from the first form that says it: a design whose form with Ts
    # returns another result (notch, a transfer function, or a section's coefficients) shows both.
    outs: dict[str, tuple[list[int], str, ET.Element | None]] = {}
    for i, f in enumerate(fs):
        ret, found = f.find("doc/returns/returns"), d.result(f)
        key = (found.findtext("name") or "") if found is not None else ""
        if ret is not None and key not in outs:
            outs[key] = ([], f"<p>{stopped(inlines(ret, c))}</p>", found)
        if key in outs:
            outs[key][0].append(i)
        if ret is not None and found is None and "Result" in type_text(f.find("returnType")):
            warn(f"design::{name}'s @return names no result with @ref: its page has no table of the result's fields")
    out, rec = "", None
    for forms, text, found in outs.values():
        rec = rec if rec is not None else found
        if len(outs) > 1:
            out += "<h3>" + ", ".join(dict.fromkeys(form_label("With Ts" if i in d.twin else "Without Ts" if i in d.sampled else d.call(i, "")) for i in forms)) + "</h3>"
        out += text
        if found is not None:
            fields = c.members(found, "variables")
            out += result_doc(found, c)
            if any(v.findtext("name") == "status" for v in fields) and not any("Errors" in secs for _, secs in d.parts):
                warn(f"design::{name} returns a status but has no @par Errors ({header})")
    runs = c.runs.get(name, [])
    if runs:
        law = "" if not c.law_results & set(outs) else f', or by name with <a href="{c.type_pages["Law"]}"><code>Law&lt;kRes, T&gt;</code></a>'
        out += "<p>The result runs as " + either([type_link(n, c) for n in runs]) + f"{law}.</p>"
    section("returns", "Output arguments", out, toc, body)

    status = next((bare_type(v) for v in c.members(rec, "variables") if v.findtext("name") == "status"), "DesignStatus") if rec is not None else "DesignStatus"
    errs = error_rows(d)
    by_form = any(form for _, form, _ in errs)
    section("errors", "Errors", table([status, "Form", "When"] if by_form else [status, "When"], [[f'<a href="{ERRORS[2]}#{esc(s)}"><code>{esc(s)}</code></a>' if status == "DesignStatus" else f"<code>{esc(s)}</code>", *([form] if by_form else []), when] for s, form, when in errs], "errs" if by_form else "") if errs else "", toc, body)

    algo = "".join(blocks(secs.get("Algorithm", []), c) for _, secs in d.parts)
    section("algorithm", "Algorithm", algo, toc, body)

    mat = list(dict.fromkeys(blocks(a.find("blocks"), c) for _, secs in d.parts for a in secs.get("MATLAB", [])))
    section("matlab", "Compare with MATLAB®", "".join(mat), toc, body)

    see_sections(fs, c, toc, body)

    ex = example_uses(name)
    section("examples", "Examples", '<div class="ex">' + "".join(
        f'<a href="{GITHUB}/tree/main/{esc(p)}"><b>{esc(p.split("/")[-1])}</b><p>{esc(b)}</p></a>' for p, b in ex) + "</div>" if ex else "", toc, body)
    return "\n".join(body), toc


# The calls besides the designs that take options: the sampled simulations, each a row of the Simulation page. They take the kinds
# design::detail::simulate_sampled_options lists (simulation/sampled_options.hpp).
SAMPLED_SIMULATIONS = ["simulate_sampled", "simulate_lti_siso", "simulate_multirate", "simulate_two_rate", "simulate_two_rate_lti"]


@functools.cache
def simulation_kinds() -> list[str]:
    """The kinds of option the sampled simulations take, from design::detail::simulate_sampled_options."""
    text = (INC / "damp" / "simulation" / "sampled_options.hpp").read_text(encoding="utf-8")
    m = re.search(r"simulate_sampled_options\s*=\s*option_set<([^>]*)>", text)
    return re.findall(r"kind::(\w+)", m.group(1)) if m else []


def simulations_taking(rec: ET.Element, c: Corpus) -> str:
    """The sampled simulations that take the option @p rec, linked to their rows, or "" for one they don't."""
    if c.option_kind(rec) not in simulation_kinds():
        return ""
    rows = {f.findtext("name"): fn_anchor(f) for h in BLOCKS["Simulation"] for f in c.symbols_of(h, ("function",))}
    return ", ".join(f'<a href="{page_file("block", "Simulation")}#{rows[n]}"><code>sim::{n}</code></a>' for n in SAMPLED_SIMULATIONS if n in rows)


Takers = dict[str, dict[str, str]]  # a type's name -> each design that takes it -> "" as an option, else the argument it fills


def takers_of(designs: dict[str, Design], lists: dict[str, option_table.Listed], labels: dict[str, str]) -> Takers:
    """Every design that takes each option or spec type: as a trailing option (its list), in its spec slot (its
    `<design>_spec` list or SLOT_TYPES), or as a positional argument of that type."""
    out: Takers = {}
    for d in designs.values():
        c = d.c
        for k in lists[d.name].kinds:
            for r in kind_types(k, c, labels):
                out.setdefault(r.findtext("name") or "", {})[d.name] = ""
        for a, names in slot_types(d).items():
            for n in names:
                out.setdefault(n, {}).setdefault(d.name, a)
        for i, f in enumerate(d.fs):
            for a, p in zip(d.args[i], f.findall("params/param")):
                if not is_pack(p) and a != "Ts":
                    out.setdefault(bare_type(p), {}).setdefault(d.name, a)
    return out


def taken_by(name: str, takers: Takers, prefix: str = "") -> str:
    """The designs that take the type @p name, linked to their pages."""
    by = sorted(takers.get(name, {}))
    return ", ".join(f'<a href="design.{d}.html"><code>{prefix}{d}</code></a>' for d in by)


def spec_call(rec: ET.Element, c: Corpus, takers: Takers, designs: dict[str, Design], cat: str) -> str:
    """A call that takes the spec @p rec, on the first design of CATEGORIES that does, one of the spec's own category @p cat first and a
    helper (MORE) last, in its form with Ts: constexpr auto kRes = design::notch(kTs, design::ResonanceSpec{…});. "" where the spec's own comment shows such a call."""
    name = rec.findtext("name") or ""
    by = [d for d in sorted((d for _, ds in CATEGORIES["design"] for d in ds), key=lambda d: (d in MORE, d not in in_topic("design", cat))) if takers.get(name, {}).get(d) and d in designs]
    own = "".join(x.findtext("literal") or "" for x in rec.iter("code"))
    if any(f"design::{d}" in own for d in by):
        return ""
    for d in (designs[n] for n in by):
        slots, forms = slot_types(d), []
        for i, f in enumerate(d.fs):
            args = [(a, p) for a, p in zip(d.args[i], f.findall("params/param")) if not is_pack(p)]
            its = {a for a, p in args if bare_type(p) == name or name in slots.get(a, [])}
            said = " ".join(t.text or "" for x in f.findall("doc/params/param") if x.findtext("name") in {p.findtext("name") for a, p in args if a in its} for t in x.iter("literal"))
            if its:  # the form whose @param names the type first (a rule goes with one kind of plant), then one with Ts, then one on a model
                forms.append((not re.search(rf"\b{name}\b", said), "Ts" not in d.args[i], args[0][0] not in ("sys", "plant"), i, [option_call(rec, c) if a in its else "kTs" if a == "Ts" else a for a, _ in args]))
        if forms:
            *_, i, shown = min(forms)
            return f"constexpr auto kRes = {d.call(i).split('(')[0]}({', '.join(shown)});"
    return ""


def type_page(rec: ET.Element, kind: str, c: Corpus, takers: Takers, designs: dict[str, Design], cat: str) -> tuple[str, list[tuple[str, str]]]:
    """An option's or a spec's page: what it is, its fields, and every design that takes it, with that design's note."""
    name = rec.findtext("name") or ""
    header = public_header(rec.findtext("loc/defLoc/shortPath") or "")
    fields = [f for f in c.members(rec, "variables") if name not in LISTED or brief(f, c)]  # a list's own storage has none
    k = f"<span>Kind <b>design::kind::{esc(kind)}</b></span>" if kind else ""
    body = [f"<h1>{esc(name)}</h1>", f'<p class="lede">{brief(rec, c)}</p>',
            f'<div class="meta"><span>Header <a href="{GITHUB}/blob/main/inc/{esc(header)}"><b>&lt;{esc(header)}&gt;</b></a></span>{k}<span>Category <b>{esc(cat)}</b></span></div>']
    toc: list[tuple[str, str]] = []
    section("description", "Description", blocks(rec.find("doc/document"), c), toc, body)
    # The fields, after the type as a call writes it: the call shows the namespace and the braces (a list's
    # entries without a field name, ObserverPoles{…}), the table what each field means.
    rows = [[f'<code>.{esc(f.findtext("name"))}</code>', f'<code>{esc(shown_type(f.find("type")))}</code>', stopped(brief(f, c))] for f in fields]
    spelling = f"<pre><code class=hl>{esc(option_call(rec, c))}</code></pre>"
    table_ = table(["Field", "Type", "Meaning"], rows, "fields") if fields else ""
    section("fields", "Fields" if fields else "Spelling", spelling + table_, toc, body)
    call = spec_call(rec, c, takers, designs, cat)
    section("call", "Example call", f"<pre><code class=hl>{esc(call)}</code></pre>" if call else "", toc, body)
    on = ""
    for d, arg in sorted(takers.get(name, {}).items()):
        how = f' <span class="how">its <code class=arg>{esc(arg)}</code> argument</span>' if arg else ""
        notes = designs[d].notes_on(name) if d in designs else ""
        on += f'<li><p class="who"><a href="design.{d}.html"><code>design::{esc(d)}</code></a>{how}</p>{notes}</li>'
    section("designs", "Designs", f'<ul class="plain takers">{on}</ul>' if on else "", toc, body)
    def taking(hows: list[str]) -> str:
        return "its " + option_table.listing([f"<code class=arg>{esc(h)}</code>" if h else "constructor" for h in hows]) if len(hows) > 1 else f"its <code class=arg>{esc(hows[0])}</code>" if hows[0] else "its constructor"
    run_by = "".join(f'<li><p class="who">{type_link(n, c)} <span class="how">{taking(hows)}</span></p></li>' for n, hows in sorted(c.spec_runtimes.get(name, {}).items()))
    section("runtimes", "Runtimes", f'<ul class="plain takers">{run_by}</ul>' if run_by else "", toc, body)
    section("simulations", "Simulations", f"<p>{sims}.</p>" if (sims := simulations_taking(rec, c)) else "", toc, body)
    see_sections([rec], c, toc, body)
    return "\n".join(body), toc


# --- Runtimes and blocks -------------------------------------------------------------------------

def runtime_types(c: Corpus) -> list[str]:
    """Every runtime: a public type with member functions in RUNTIME_DIRS outside a block's headers, or one CATEGORIES places from elsewhere."""
    placed = [n for _, ns in CATEGORIES["runtime"] for n in ns if n in c.records]
    in_blocks = {h for hs in BLOCKS.values() for h in hs}
    found = [n for n, recs in c.records.items()
             if any(header_of(x).split("/")[1:2] and header_of(x).split("/")[1] in RUNTIME_DIRS and c.scope(x) == "damp"
                    and header_of(x).split("/", 1)[1] not in in_blocks
                    and any(f.findtext("name") not in ("as", "valid") for f in own_functions(x, c)) for x in recs)]
    return list(dict.fromkeys(found + placed))


RESULT = re.compile(r"\b(\w*Result)\b(?:<(.*)>)?")


def built_from(rec: ET.Element, c: Corpus) -> list[tuple[str, list[str]]]:
    """The design results a runtime's constructors and deduction guides take, each its name and its template arguments, an alias
    (KalmanResult, a class's own Result) as the result it names."""
    aliases = {t.findtext("name"): type_text(t.find("type")) for t in c.members(rec, "typedefs") + [t for t in c.root.iter("typedef") if c.scope(t) == "damp::design"]}
    guides = [c.by_id[i] for i in (rec.findtext("deductionGuides") or "").split() if i in c.by_id]
    sizes = {v.findtext("name"): v.findtext("initializer") or "" for v in c.members(rec, "staticVariables")}  # a size the class fixes by name: ESKFOrientationFilter's NDX, 6
    out = []
    for p in (p for x in c.records[rec.findtext("name") or ""] for e in guides + constructors(x, c) for p in e.findall("params/param")):
        m = RESULT.search(type_text(p.find("type")))
        if m and m.group(1) in aliases:
            m = RESULT.search(aliases[m.group(1)])
        if m:
            out.append((m.group(1), [n if (n := sizes.get(a.strip(), "")).isdigit() else a.strip() for a in (m.group(2) or "").split(",")]))
    return out


def builds(takes: list[tuple[str, list[str]]], f: ET.Element, result: ET.Element) -> bool:
    """Whether a runtime that takes @p takes is built from what form @p f returns: the same result, with no size fixed to another
    value (an ESKFResult<6, 3, T> is no INSNavigator's)."""
    m = RESULT.search(type_text(f.find("returnType")))
    has = [a.strip() for a in (m.group(2) or "").split(",")] if m else []
    fixed = re.compile(r"\d+|k[A-Z]\w*")
    return any(n == result.findtext("name") and all(a == b or not fixed.fullmatch(a) or not fixed.fullmatch(b) for a, b in zip(args, has)) for n, args in takes)


def check_runs(designs: dict[str, Design], c: Corpus) -> None:
    """A warning for each design whose result a law family deploys (Law<kRes, T>) and no runtime's page lists: design::mpc under MPC."""
    for n, d in designs.items():
        if not c.runs.get(n) and any((rec := d.result(f)) is not None and rec.findtext("name") in c.law_results for f in d.fs):
            warn(f"design::{n}'s result deploys as a Law, and no runtime lists the design")


def runtimes_taking(names: set[str], runtimes: list[str], c: Corpus) -> dict[str, dict[str, list[str]]]:
    """The runtimes whose constructors or functions take each type of @p names, and which of them do, a constructor as "": RLSGains, RLS's set_gains."""
    out: dict[str, dict[str, list[str]]] = {}
    for n in runtimes:
        for x in c.records[n]:
            for f, how in [(f, "") for f in constructors(x, c)] + [(f, f.findtext("name") or "") for f in own_functions(x, c)]:
                for t in {w for p in f.findall("params/param") for w in re.findall(r"\w+", type_text(p.find("type")))} & names:  # LeadLagGains in an array of them too
                    hows = out.setdefault(t, {}).setdefault(n, [])
                    if how not in hows:
                        hows.append(how)
    return out


def options_of_runtimes(lists: dict[str, option_table.Listed], labels: dict[str, str], c: Corpus) -> dict[str, dict[str, list[str]]]:
    """The runtimes built from a model whose constructor takes each option (option_table.RUNTIMES), as runtimes_taking gives a spec's."""
    out: dict[str, dict[str, list[str]]] = {}
    for d, runtime in option_table.RUNTIMES.items():
        for r in (r for k in lists[d].kinds for r in kind_types(k, c, labels)):
            out.setdefault(r.findtext("name") or "", {})[runtime] = [""]
    return out


def constructors(rec: ET.Element, c: Corpus) -> list[ET.Element]:
    name = rec.findtext("name") or ""
    copies = {f"const {name}&", f"{name}&&"}  # the copy and the move, which every value type has

    def copy_or_move(f: ET.Element) -> bool:
        ps = f.findall("params/param")
        return len(ps) == 1 and not ps[0].findtext("name") and type_text(ps[0].find("type")) in copies

    return [f for f in c.members(rec, "functions") if f.findtext("funcClass") == "constructor" and callable_by_users(f, c) and not copy_or_move(f)
            and not plain_text(brief(f, c)).startswith("Refuses")]


# Public members a caller has no use for, which internals and other members call (alias checks). A member whose
# brief says "Not API", or that takes a detail:: type (detail::Unfilled) but an alias of the user's own (detail::chain_plant_scalar_t), is left out too (callable_by_users).
INTERNAL_MEMBERS = {"storage_first", "storage_last", "aliases"}


def callable_by_users(f: ET.Element, c: Corpus) -> bool:
    """Whether a page shows @p f: not an internal (INTERNAL_MEMBERS, "Not API" in its brief, or a detail:: parameter)."""
    return (f.findtext("name") not in INTERNAL_MEMBERS and "Not API" not in plain_text(brief(f, c))
            and not any("detail::" in re.sub(r"detail::\w+_t\b", "", type_text(p.find("type"))) for p in f.findall("params/param")))  # detail::chain_plant_scalar_t<P> is the user's own type


def one_of_each(fs: list[ET.Element]) -> list[ET.Element]:
    """@p fs with a const and a non-const twin (data(), operator()) shown once, the writable one; overloads that differ in their
    constraints alone (diag of a vector and of a matrix) each."""
    at: dict[tuple[str, tuple[str, ...], str], int] = {}
    out: list[ET.Element] = []
    for f in fs:
        key = (f.findtext("name") or "", tuple(type_text(p.find("type")) for p in f.findall("params/param")), (f.findtext("template/requires") or "").strip())
        if key not in at:
            at[key] = len(out)
            out.append(f)
        elif out[at[key]].find("isConst") is not None and f.find("isConst") is None:
            out[at[key]] = f
    return out


def inherited_with_page(f: ET.Element, rec: ET.Element, c: Corpus) -> bool:
    """Whether @p f is a member @p rec inherits from a type with a page of its own, which shows it: a Quaternion's block()."""
    parent = c.by_id.get(f.findtext("parent") or "")
    return f.findtext("parent") != rec.findtext("id") and parent is not None and (parent.findtext("name") or "") in c.type_pages


def own_functions(rec: ET.Element, c: Corpus) -> list[ET.Element]:
    """A type's public functions a caller uses: its operators but assignment, and no constructor, destructor, conversion, one that only
    refuses, an internal, or one it inherits from a type with a page of its own; each const twin once."""
    return one_of_each([f for f in c.members(rec, "functions") + c.members(rec, "staticFunctions") if f.findtext("funcClass") in (None, "normal") and not plain_text(brief(f, c)).startswith("Refuses")
                        and not re.match(r"operator=$|~", f.findtext("name") or "") and callable_by_users(f, c) and not inherited_with_page(f, rec, c)])


def inherits(rec: ET.Element, c: Corpus) -> str:
    """A line naming the public bases of @p rec that have a page, whose members it has too."""
    names = [n for b in rec.findall("bases/baseInfo") if b.findtext("access") in (None, "public") for n in re.findall(r"\w+", type_text(b.find("type")))
             if n != rec.findtext("name") and c.type_pages.get(n, "").startswith(("runtime.", "block."))]  # ColVec's base is detail::VectorEntries<Matrix<N, 1, T>, …>; an option in one's arguments is none
    links = " and ".join(f'<a href="{c.type_pages[n]}"><code>{esc(n)}</code></a>' for n in dict.fromkeys(names))
    return f"<p>It has every member of {links} too.</p>" if names else ""


def fn_anchor(f: ET.Element) -> str:
    """The id of a function's row: its name and its line, f-solve-412. Overloads made on one line, or a function listed twice, share it until unique_ids."""
    return f"f-{slug(f.findtext('name') or '') or 'f'}-{line_of(f)}"


def call_name(f: ET.Element, c: Corpus) -> str:
    """A function as a call spells it: a free function with its namespace below damp (mat::solve), and the template arguments its caller writes (block<R, C>)."""
    name = f.findtext("name") or ""
    parent = c.by_id.get(f.findtext("parent") or "")
    ns = c.scope(f).removeprefix("damp").removeprefix("::") if parent is not None and parent.tag == "namespace" else ""
    targs = [tp.findtext("name") or "" for tp in spelled_tparams(f)]
    return (f"{ns}::" if ns else "") + name + (f"<{', '.join(targs)}>" if targs else "")


def function_rows(fs: list[ET.Element], c: Corpus) -> str:
    """A row per function: its call and its @brief, opened its declaration, its text, its arguments, and what it returns."""
    out = ""

    def call_of(f: ET.Element, typed: bool) -> str:  # an unnamed parameter by its type: Matrix(const Matrix&)
        def arg(p: ET.Element) -> str:
            n = p.findtext("name") or ""
            t = type_text(p.find("type")) if not n else re.sub(r"^(?:\w+::)+", "", arg_type(p)) if typed else ""
            return " ".join(x for x in (t, n) if x) + ("..." if is_pack(p) else "")
        return f"{call_name(f, c)}({', '.join(arg(p) for p in f.findall('params/param'))})"
    plain = [call_of(f, False) for f in fs]
    for f, untyped in zip(fs, plain):
        name = f.findtext("name") or ""
        call = call_of(f, True) if plain.count(untyped) > 1 else untyped  # two rows that would read the same (BiquadCascade(result)) give their types
        body, secs = split_sections(f.find("doc/document"))
        inner = f'<pre class="decl"><code class=hl>{esc(declaration(f, name))}</code></pre>' + blocks(body, c)
        docs = [(p.findtext("name") or "", stopped(inlines(p, c))) for p in f.findall("doc/params/param")]
        inner += table(["Argument", "Meaning"], [[f"<code>{esc(n)}</code>", t] for n, t in docs]) if docs else ""
        ret = f.find("doc/returns/returns")
        inner += f"<p>Returns: {stopped(inlines(ret, c))}</p>" if ret is not None else ""
        inner += "".join(f"<h4>{t}</h4>{blocks(secs[t], c)}" for t in SECTIONS if t in secs)
        inner += "".join(block(a, c) for a in secs.get("MATLAB", []))
        for title, entries in zip(("References", "See also"), sees([f], c)):
            inner += f'<h4>{title}</h4><ul class="plain">' + "".join(f"<li>{r}</li>" for r in entries) + "</ul>" if entries else ""
        out += details(f"<code class=hl>{esc(call)};</code><span class=s>{stopped(brief(f, c))}</span>", inner, id_=fn_anchor(f))
    return f'<div class="rows forms">{out}</div>' if out else ""


def fields_table(rec: ET.Element, c: Corpus) -> str:
    rows = [[f'<code>{esc(v.findtext("name"))}</code>', type_cell(re.sub(r"^(?:\w+::)*(?:detail|Store)::.*", "auto", shown_type(v.find("type"))), c), stopped(brief(v, c))]
            for v in c.members(rec, "variables")]
    return table(["Field", "Type", "Meaning"], rows, "fields") if rows else ""


def tparams_table(rec: ET.Element, c: Corpus) -> str:
    rows = [[f"<code>{esc(t.findtext('name'))}</code>", stopped(inlines(t, c))] for t in rec.findall("doc/tparams/tParam")]
    return table(["Argument", "Meaning"], rows) if rows else ""


def other_names(name: str, c: Corpus) -> list[ET.Element]:
    """The aliases of a runtime: LQR and LQG, of StateFeedback."""
    return [t for t in c.typedefs if re.match(rf"{name}<", type_text(t.find("type")))]


def returned_types(rec: ET.Element, c: Corpus) -> list[ET.Element]:
    """The public records @p rec's functions return that have no page of their own, each once: RLS's RLSState, ModeExtractor's ResonantMode."""
    out: dict[str, ET.Element] = {}
    results = {w for fs in c.design_fns.values() for f in fs for w in re.findall(r"\w+", type_text(f.find("returnType")))}  # a design's result is on its page
    for f in own_functions(rec, c):
        for w in re.findall(r"\w+", type_text(f.find("returnType"))):
            r = c.records.get(w, [None])[0]
            if r is not None and w not in c.type_pages and w not in out and w not in results and "detail" not in c.scope(r).split("::") and brief(r, c):
                out[w] = r
    return list(out.values())


def spellings(cell: str) -> str:
    """A Member table's first cell as its spellings, each highlighted on a line of its own: `A(i, j), A(i, j) = v` is two."""
    text, parts, depth, start = html.unescape(re.sub(r"<[^>]+>", "", cell)), [], 0, 0
    for i, ch in enumerate(text):
        depth += ch in "([{<"
        depth -= ch in ")]}>" and depth > 0
        if ch == "," and depth == 0:
            parts.append(text[start:i]); start = i + 1
    parts.append(text[start:])
    return "<br>".join(f"<code class=\"hl spell\">{esc(x.strip())}</code>" for x in parts if x.strip())


def member_order(table_: list[list[str]]):
    """A sort key that puts each function in the order of the first row of a Member table that spells it (`A.t()`, `A + B`), the rest after."""
    def names(cell: str) -> set[str]:
        text = html.unescape(re.sub(r"<[^>]+>", "", cell))
        out = {m for m in re.findall(r"(\w+)\s*(?:<[^>()]*>)?\(", text) if not re.fullmatch(r"[A-Z]", m)}  # A(i, j) is the call operator
        out |= {"operator" + o for o in re.findall(r"==|!=|[-+*/]=?", text)} | ({"operator()"} if re.search(r"\b[A-Z]\(", text) else set())
        return out
    rows = [names(r[0]) for r in table_[1:]]
    return lambda f: next((i for i, ns in enumerate(rows) if (f.findtext("name") or "") in ns), len(rows))


TICKS = ["predict", "update", "control", "step"]  # a runtime's tick, in its order: they lead its Object functions


def ticks_first(fs: list[ET.Element]) -> list[ET.Element]:
    """@p fs with the tick's functions (TICKS) first, in the tick's order, each name's overloads as declared."""
    return sorted(fs, key=lambda f: TICKS.index(f.findtext("name")) if f.findtext("name") in TICKS else len(TICKS))


def shares_header(name: str, c: Corpus) -> list[str]:
    """The runtimes of the header of the runtime @p name, in the order of CATEGORIES."""
    header = header_of(c.records[name][0])
    return [n for _, ns in CATEGORIES["runtime"] for n in ns if n in c.records and header_of(c.records[n][0]) == header]


def home_of(f: ET.Element, sharing: list[str], c: Corpus) -> str:
    """The one of @p sharing, the runtimes of a header, whose page shows its free function @p f: the first that its comment names, else the next one the
    header declares, which it is a helper of (positive_sequence_ab, just above DSOGIPLL)."""
    about = " ".join(t.text or "" for t in f.iterfind("doc//literal"))
    after = [n for n in sorted(sharing, key=lambda n: line_of(c.records[n][0])) if line_of(c.records[n][0]) > line_of(f)]
    return next((n for n in sharing if re.search(rf"\b{n}\b", about)), (after or sharing)[0])


def related_functions(name: str, c: Corpus) -> list[ET.Element]:
    """The free functions of the header of the runtime @p name but its operators, none where the header has a block page."""
    header = header_of(c.records[name][0]).removeprefix("damp/")
    if any(header in hs for hs in BLOCKS.values()):
        return []
    return [f for f in c.symbols_of(header, ("function",)) if brief(f, c) and not (f.findtext("name") or "").startswith("operator")]


def block_functions(title: str, c: Corpus) -> list[ET.Element]:
    """The free functions the page of a BLOCKS entry shows, in its headers' order."""
    return one_of_each([e for e in block_symbols(title, c) if e.tag == "function" and callable_by_users(e, c)])


def constants_of(headers: list[str], c: Corpus) -> list[ET.Element]:
    """The constants of @p headers with a brief: kStandardGravity."""
    return [e for h in headers for e in c.symbols_of(h, ("variable",)) if brief(e, c)]


def constants_table(es: list[ET.Element], c: Corpus) -> str:
    return table(["Constant", "Meaning"], [[f'<code id="c-{esc(e.findtext("name"))}">{esc(spelled_name(e, c))}</code>', stopped(brief(e, c))] for e in es]) if es else ""


def index_rows(c: Corpus, runtimes: list[str], designs: dict[str, "Design"]) -> None:
    """Fills c.rows, c.bare_rows, and c.result_pages: where each function, constant, alias, and result without a page of its own is shown."""
    at: dict[str, set[str]] = {}
    last: dict[str, set[str]] = {}

    def shown(e: ET.Element, href: str) -> None:
        at.setdefault(spelled_name(e, c), set()).add(href)
        last.setdefault(e.findtext("name") or "", set()).add(href)
        c.pages.setdefault(e.findtext("id") or "", href)

    def functions(fs: list[ET.Element], page: str) -> None:
        for f in fs:  # an overload's name goes to its first row
            shown(f, f"{page}#{fn_anchor(next(g for g in fs if spelled_name(g, c) == spelled_name(f, c)))}")

    for title in BLOCKS:
        page = page_file("block", title)
        functions(block_functions(title, c), page)
        for e in constants_of(BLOCKS[title], c):
            shown(e, f"{page}#c-{e.findtext('name')}")
        for e in block_symbols(title, c):
            if e.tag != "function":
                at[spelled_name(e, c)] = {f"{page}#{e.findtext('name')}"}
        for e in block_names(title, c):
            at.setdefault(spelled_name(e, c), set()).add(f"{page}#names")
    for n in runtimes:
        page, header, sharing = page_file("runtime", n), header_of(c.records[n][0]).removeprefix("damp/"), shares_header(n, c)
        functions([f for f in related_functions(n, c) if home_of(f, sharing, c) == n], page)
        if n == sharing[0] and not any(header in hs for hs in BLOCKS.values()):
            for e in constants_of([header], c):
                shown(e, f"{page}#c-{e.findtext('name')}")
        for t in other_names(n, c):
            at[t.findtext("name") or ""] = {f"{page}#names"}
    for n, fs in matlab_functions(c).items():
        if (f := next((f for f in fs if brief(f, c)), None)) is not None:
            at.setdefault(f"matlab::{n}", set()).add(f"{MATLAB_PAGE}#{fn_anchor(f)}")
    c.rows = {n: next(iter(hs)) for n, hs in at.items() if len(hs) == 1}
    c.bare_rows = {n: next(iter(hs)) for n, hs in last.items() if len(hs) == 1}
    order = [n for _, ns in CATEGORIES["design"] for n in ns]
    for n in sorted(designs, key=order.index):
        for name in {rec.findtext("name") or "" for f in designs[n].fs if (rec := designs[n].result(f)) is not None}:
            if name not in c.type_pages:
                c.result_pages.setdefault(name, []).append(page_file("design", n))
    for t in c.root.iter("typedef"):  # KalmanResult, the ObserverResult of design::kalman
        if c.scope(t) == "damp::design" and (m := RESULT.match(type_text(t.find("type")).removeprefix("design::"))) and m.group(1) in c.result_pages:
            c.result_pages.setdefault(t.findtext("name") or "", list(c.result_pages[m.group(1)]))
    for name, pages in c.result_pages.items():
        pages.sort(key=lambda p: p != page_file("design", snake(name.removesuffix("Result"))))


def runtime_page(name: str, c: Corpus, designs: dict[str, Design], cat: str) -> tuple[str, list[tuple[str, str]]]:
    """A runtime's page: what it runs, the designs it is built from, its construction, and its object functions."""
    rec = c.records[name][0]
    header = header_of(rec)
    body = [f"<h1>{esc(name)}</h1>", f'<p class="lede">{brief(rec, c)}</p>',
            f'<div class="meta"><span>Header <a href="{GITHUB}/blob/main/inc/{esc(public_header(header))}"><b>&lt;{esc(public_header(header))}&gt;</b></a></span><span>Category <b>{esc(cat)}</b></span></div>']
    toc: list[tuple[str, str]] = []
    text, secs = split_sections(rec.find("doc/document"))
    members = next((b for b in text if b.tag == "code" and (t := md_table(b)) and t[0][0] == "Member"), None)
    by = [n for n, d in designs.items() if name in c.runs.get(n, [])]
    # An example its design's page shows already (a test signal's header gives the design and the generator the same one) is left to it.
    theirs = {"".join((b.findtext("literal") or "").split()) for n in by for text_, _ in designs[n].parts for b in text_ if b.tag == "code"}
    section("description", "Description", blocks([b for b in text if b is not members and not (b.tag == "code" and "".join((b.findtext("literal") or "").split()) in theirs)], c), toc, body)

    section("designs", "Designs", table(["Design", "What it does"], [[f'<a href="{page_file("design", n)}"><code>{esc(n)}</code></a>', lede_sentence(designs[n])] for n in by], "cat") if by else "", toc, body)

    # A primary template that only declares leaves its members to its specializations, each under its own heading.
    forms = [rec] if own_functions(rec, c) else [x for x in c.records[name] if own_functions(x, c)] or [rec]
    def titled(x: ET.Element, rows: str) -> str:
        return f"<h3><code>{esc(name)}&lt;{esc(', '.join(targ_text(a) for a in x.findall('template/args/*')))}&gt;</code></h3>{rows}" if len(forms) > 1 and rows else rows

    section("construction", "Construction", "".join(titled(x, function_rows([f for f in constructors(x, c) if brief(f, c)], c)) for x in forms), toc, body)

    table_ = md_table(members) if members is not None else None
    told = set(re.findall(r"\w+", " ".join(html.unescape(r[0]) for r in table_[1:]))) if table_ else set()
    listed = table(table_[0], [[spellings(r[0]), *(stopped(capitalized("<p>" + x).removeprefix("<p>")) for x in r[1:])] for r in table_[1:]]) if table_ else ""
    fs = [f for x in forms for f in ticks_first(own_functions(x, c))]
    used = [u.findtext("name") or "" for u in c.members(rec, "usings")]
    mute = sorted({f.findtext("name") or "" for f in fs if not brief(f, c)} | set(used) - told - {f.findtext("name") for f in fs if brief(f, c)})
    if mute := [n for n in mute if n not in told]:
        warn(f"{name}'s {', '.join(mute)}: no @brief and no row in its Member table ({header})")
    # The free functions of its header: an operator is written on the object as a member is (A + B), so it goes with them.
    block_of = next((t for t, hs in BLOCKS.items() if header.removeprefix("damp/") in hs), None)
    free = [f for f in c.symbols_of(header.removeprefix("damp/"), ("function",)) if brief(f, c)]
    ops = [f for f in free if (f.findtext("name") or "").startswith("operator")] if not block_of and len(forms) == 1 else []
    order = member_order(table_) if table_ else lambda f: 0
    rows = "".join(titled(x, function_rows(sorted([f for f in ticks_first(own_functions(x, c)) if brief(f, c)] + ops, key=order), c)) for x in forms)
    section("functions", "Object functions", inherits(rec, c) + listed + rows, toc, body)
    sharing = shares_header(name, c) or [name]
    others = [f for f in free if f not in ops]
    homes = {f.findtext("name") or "": home_of(f, sharing, c) for f in others}
    related = "" if block_of else function_rows([f for f in others if homes[f.findtext("name") or ""] == name or (f.findtext("name") or "").startswith("operator")], c)
    for home in [n for n in sharing if n != name and n in homes.values() and not block_of]:  # each is on one page of those the header has
        ns = [f'<a href="{c.bare_rows.get(n, page_file("runtime", home))}"><code>{esc(n)}</code></a>' for n, h in homes.items() if h == home and not n.startswith("operator")]
        related += f"<p>{option_table.listing(ns) if len(ns) > 1 else ns[0]} {'are' if len(ns) > 1 else 'is'} on {type_link(home, c)}'s page.</p>" if ns else ""
    if block_of and others:
        related = f'<p>The functions of its header are on <a href="{page_file("block", block_of)}#functions">{esc(block_of)}</a>.</p>'
    section("related", "Related functions", related, toc, body)
    section("fields", "Fields", fields_table(rec, c), toc, body)
    section("constants", "Constants", constants_table(constants_of([header.removeprefix("damp/")], c), c) if name == sharing[0] and not block_of else "", toc, body)
    returned = "".join(f'<h3 id="{esc(r.findtext("name"))}"><code>{esc(r.findtext("name"))}</code></h3><p>{stopped(brief(r, c))}</p>' + blocks(split_sections(r.find("doc/document"))[0], c) + fields_table(r, c)
                       for r in getattr(c, "returned", {}).get(name, []))
    section("returned", "Returned types", returned, toc, body)
    section("tparams", "Template arguments", tparams_table(rec, c), toc, body)
    section("algorithm", "Algorithm", blocks(secs.get("Algorithm", []), c), toc, body)
    section("matlab", "Compare with MATLAB®", "".join(blocks(a.find("blocks"), c) for a in secs.get("MATLAB", [])), toc, body)
    # The aliases (LQR, LQG of StateFeedback) are a lookup, not the page's subject: they sit by See also.
    section("names", "Other names", names_table(other_names(name, c), c), toc, body)
    see_sections([rec], c, toc, body)
    return "\n".join(body), toc


def block_symbols(title: str, c: Corpus) -> list[ET.Element]:
    """The concepts, the types, then the enums and the functions, of a BLOCKS entry's headers; a runtime with a page of its own is left out."""
    placed = {n for _, ns in CATEGORIES["runtime"] for n in ns}
    found = [e for tag in ("concept", "record", "enum", "function") for h in BLOCKS[title] for e in c.symbols_of(h, (tag,)) if e.findtext("name") not in placed]
    once: dict[tuple[str, str], ET.Element] = {}  # a type with a deduction guide comes twice (DiscreteModel); a function's overloads each stay
    return [e for e in found if e.tag == "function" or once.setdefault((e.tag, e.findtext("name") or ""), e) is e]


def spelled_name(e: ET.Element, c: Corpus) -> str:
    """A type as code spells it inside namespace damp: plc::TON, OnDelayTimer."""
    return "::".join(x for x in (c.scope(e).removeprefix("damp").removeprefix("::"), e.findtext("name") or "") if x)


def names_table(aliases: list[ET.Element], c: Corpus) -> str:
    """The aliases of a page's types, each with its brief, or the type it stands for."""
    return table(["Name", "What it is"], [[f"<code>{esc(spelled_name(t, c))}</code>", stopped(brief(t, c)) or f"<code>{esc(type_text(t.find('type')))}</code>"] for t in aliases]) if aliases else ""


def block_names(title: str, c: Corpus) -> list[ET.Element]:
    """The type aliases of a BLOCKS entry's headers: ResetDominantLatch, plc::REAL. One without a brief whose type is computed (transfer_function_scalar_t) is left out."""
    return [t for h in BLOCKS[title] for t in c.symbols_of(h, ("typedef",)) if brief(t, c) or not re.search(r"detail::|\?|^::|\w_t<", type_text(t.find("type")))]


def block_page(title: str, c: Corpus, cat: str) -> tuple[str, list[tuple[str, str]]]:
    """A page of small blocks: each type of its headers with its fields and functions, then the enums and the free functions."""
    heads = "".join(f'<span>Header <a href="{GITHUB}/blob/main/inc/{h}"><b>&lt;{h}&gt;</b></a></span>' for h in dict.fromkeys(public_header(f"damp/{h}") for h in BLOCKS[title]))
    symbols = block_symbols(title, c)
    body = [f'<h1 class="title">{esc(title)}</h1>', f'<p class="lede">{md_inline(block_brief(title))}</p>',
            f'<div class="meta">{heads}<span>Category <b>{esc(cat)}</b></span></div>']
    files = [r for h in BLOCKS[title] if (r := c.file_docs.get(file_doc_name(h))) is not None]
    toc: list[tuple[str, str]] = []
    section("overview", "Overview", "".join(blocks(split_sections(r.find("doc/document"))[0], c) for r in files), toc, body)
    functions = block_functions(title, c)
    if title in FUNCTIONS_FIRST:
        lead = FUNCTIONS_FIRST[title]
        triangular = lambda e: any("Triangle" in type_text(p.find("type")) for p in e.findall("params/param"))  # noqa: E731: solve(L, B) after solve(A, B)
        functions.sort(key=lambda e: (lead.index(e.findtext("name") or "") if (e.findtext("name") or "") in lead else len(lead), triangular(e)))  # stable: the rest keep the header's order
        section("functions", "Functions", function_rows(functions, c), toc, body)
    for e in symbols:
        name = e.findtext("name") or ""
        if e.tag == "record" and brief(e, c):
            text, secs = split_sections(e.find("doc/document"))
            matlab = "".join(block(a, c) for a in secs.get("MATLAB", []))
            section(name, spelled_name(e, c), f"<p>{stopped(brief(e, c))}</p>" + blocks(text, c) + matlab + fields_table(e, c) + inherits(e, c) + function_rows([f for f in constructors(e, c) + own_functions(e, c) if brief(f, c)], c), toc, body)
        elif e.tag == "concept" and brief(e, c):
            text, _ = split_sections(e.find("doc/document"))
            section(name, spelled_name(e, c), f"<p>{stopped(brief(e, c))}</p>" + blocks(text, c), toc, body)
        elif e.tag == "enum":
            consts = [c.by_id[i] for i in (e.findtext("constants") or "").split() if i in c.by_id]
            section(name, spelled_name(e, c), f"<p>{stopped(brief(e, c))}</p>" + table(["Value", "Meaning"], [[f"<code>{esc(v.findtext('name'))}</code>", stopped(brief(v, c))] for v in consts]), toc, body)
    if title not in FUNCTIONS_FIRST:
        section("functions", "Functions", function_rows(functions, c), toc, body)
    section("constants", "Constants", constants_table(constants_of(BLOCKS[title], c), c), toc, body)
    section("names", "Other names", names_table(block_names(title, c), c), toc, body)
    section("algorithm", "Algorithm", "".join(blocks(split_sections(r.find("doc/document"))[1].get("Algorithm", []), c) for r in files), toc, body)
    see_sections(files, c, toc, body)
    return "\n".join(body), toc


def matlab_functions(c: Corpus) -> dict[str, list[ET.Element]]:
    """Each name of matlab::, the functions it calls by: its own overloads, or those a using-declaration in matlab.hpp takes from another namespace."""
    taken = {n: (ns if ns.startswith("damp") else f"damp::{ns}") for ns, n in re.findall(r"^using (\w+(?:::\w+)*)::(\w+);", (INC / "damp" / "matlab.hpp").read_text(encoding="utf-8"), re.M)}
    out: dict[str, list[ET.Element]] = {}
    for f in c.root.iter("function"):
        n, sc = f.findtext("name") or "", c.scope(f)
        if f.find("loc/defLoc") is not None and (sc == "damp::matlab" or taken.get(n) == sc):
            out.setdefault(n, []).append(f)
    return out


def matlab_page(c: Corpus) -> tuple[str, list[tuple[str, str]]]:
    """The MATLAB® names, by group: each one's forms and briefs, as python-control's MATLAB compatibility page lists its."""
    fns = matlab_functions(c)
    grouped = {n for ns in MATLAB_GROUPS.values() for n in ns}
    loose = sorted(n for n in fns if n not in grouped)
    missing = sorted(n for n in grouped if n not in fns)
    if loose or missing:
        sys.exit(f"gen_site: MATLAB_GROUPS in tools/gen_site.py: {'no group for ' + ', '.join(loose) if loose else ''}{'; ' if loose and missing else ''}{'no function named ' + ', '.join(missing) if missing else ''}")
    body = ['<h1 class="title">MATLAB® names</h1>', '<p class="lede">The <code>matlab::</code> names, for Control System Toolbox habits. Include <code>damp/workbench.hpp</code>. '
            "Each calls Damp's own function, so its argument order, defaults, and result are Damp's: these are MATLAB®'s names, not drop-in MATLAB®. "
            'Where MATLAB® returns a bare gain or matrix, the name does too; a design returns its result, whose <code>success</code> and <code>status</code> say whether it worked.</p>',
            f'<div class="meta"><span>Header <a href="{GITHUB}/blob/main/inc/damp/matlab.hpp"><b>&lt;damp/matlab.hpp&gt;</b></a></span></div>']
    toc: list[tuple[str, str]] = []
    for group, names in MATLAB_GROUPS.items():
        section(slug(group), group, function_rows([f for n in names for f in fns[n] if brief(f, c)], c), toc, body)
    return "\n".join(body), toc


def file_examples(header: str) -> str:
    """The examples of a header's own comment, under its @file: each @code block, highlighted. MrDocs drops a file's comment."""
    m = re.search(r"/\*\*\s*\n\s*\*\s*@file.*?\*/", (INC / "damp" / header).read_text(encoding="utf-8").replace("\r\n", "\n"), re.S)
    codes = re.findall(r"@code\n(.*?)\n\s*\*\s*@endcode", m.group(0), re.S) if m else []
    return "".join(f'<pre><code class=hl>{esc(re.sub(r"(?m)^ \* ?", "", code))}</code></pre>' for code in codes)


def file_brief(header: str) -> str:
    """A header's own @brief, under its @file, as one line ended by a full stop: MrDocs drops a file's comment. It ends at a blank
    comment line, the next tag, or the comment's end, on its own line or on the brief's last."""
    m = re.search(r"@file[^\n]*\n\s*\*\s*@brief\s+(.*?)\s*(?:\*/|\n\s*\*\s*(?:\n|/|@))",(INC / "damp" / header).read_text(encoding="utf-8").replace("\r\n", "\n"), re.S)
    return stopped(re.sub(r"\s*\n\s*\*\s*", " ", m.group(1)).strip()) if m else ""


def block_brief(title: str) -> str:
    """What a BLOCKS entry's headers do, a brief each; a types header beside its public one (riccati_types.hpp) adds its types alone."""
    return " ".join(file_brief(h) for h in BLOCKS[title] if not (h.endswith("_types.hpp") and h.replace("_types.hpp", ".hpp") in BLOCKS[title]))


def split_first_sentence(text: str) -> tuple[str, str]:
    """@p text's first sentence, ended by a full stop outside code, math, and a link, and the rest after it."""
    depth = 0
    for m in re.finditer(r"<(?:code|a|em|strong)\b[^>]*>|</(?:code|a|em|strong)>|\\\(|\\\)|[.!?](?=\s)", text):
        t = m.group(0)
        if t.startswith("<") and not t.startswith("</") or t == "\\(":
            depth += 1
        elif t.startswith("</") or t == "\\)":
            depth -= 1
        elif depth == 0:
            return text[:m.end()], text[m.end():].strip()
    return text, ""


def lede_sentence(d: Design) -> str:
    """A design's one line on the front page and its page's lede: the first sentence of its opening paragraph."""
    first = d.parts[0][0] if d.parts else []
    return split_first_sentence(inlines(first[0], d.c) if first and first[0].tag == "paragraph" else brief(d.fs[0], d.c))[0]


def table(head: list[str], rows: list[list[str]], cls: str = "") -> str:
    th = "".join(f"<th>{h}</th>" for h in head)
    tr = "".join("<tr>" + "".join(f'<td data-l="{esc(plain_text(head[i]))}">{cell}</td>' for i, cell in enumerate(r)) + "</tr>" for r in rows)
    return f'<div class="scroll"><table class="stack {cls}"><thead><tr>{th}</tr></thead><tbody>{tr}</tbody></table></div>'


DOCS = [  # The user docs written as pages, (title, source, page); the first START_DOCS are the front page's links row. The developer docs (architecture.md, design_calls.md, AGENTS.md) stay on GitHub.
    ("Getting started", "docs/getting_started.md", "getting-started.html"),
    ("Find a tool", "docs/find_a_tool.md", "find-a-tool.html"),
    ("Guide", "docs/guide.md", "guide.html"),
    ("Examples", "examples/README.md", "examples.html"),
    ("Gallery", "docs/site/gallery.md", "gallery.html"),
    ("Configuration", "docs/configuration.md", "configuration.html"),
    ("CHANGELOG", "CHANGELOG.md", "changelog.html"),
    ("Migrating to 0.8", "docs/migrating_0.8.md", "migrating-0.8.html"),
    ("Migrating to 0.7", "docs/migrating_0.7.md", "migrating-0.7.html"),
    ("Migrating to 0.6", "docs/migrating_0.6.md", "migrating-0.6.html"),
    ("API stability", "docs/stability.md", "stability.html"),
    ("Known limitations", "docs/known_limitations.md", "known-limitations.html"),
    ("Known issues", "docs/known_issues.md", "known-issues.html"),
]
DOC_PAGES = {src: page for _, src, page in DOCS}
# The full lists, tools/gen_reference.py's two files as pages: (title, its lines there, source, page, lede).
FULL_LISTS = [
    ("Reference", "out", "REFERENCE.md", "reference.html", 'Every public name of the library, by domain. The <a href="reference-index.html">reference index</a> has the same names from A to Z.'),
    ("Reference index", "idx", "REFERENCE_INDEX.md", "reference-index.html", 'Every public name of the library, from A to Z. The <a href="reference.html">reference</a> has the same names by domain.'),
]
DOC_PAGES |= {src: page for _, _, src, page, _ in FULL_LISTS}
GLANCE = ("API at a glance", "docs/site/at_a_glance.md", "at-a-glance.html")  # glance_page: the text by hand, its tables from the headers
ERRORS = ("Errors", "docs/site/errors.md", "errors.html")  # errors_page: the text by hand, its lists from DesignStatus and checks/refusals/
START_DOCS = 6  # the sidebar's Start here; the rest are its Releases


TYPE_PAGES: dict[str, str] = {}  # an option's or a spec's name -> its page, for a doc's link to its header


def doc_href(target: str, base: str = "", text: str = "") -> str:
    """The href of a link in a doc at @p base (a path from the repo root) to @p target: a doc the site writes is its page,
    a header linked by the name of an option or a spec it holds (@p text, `OperatingPoint`) is that type's page, and
    anything else in the repo is the file on GitHub."""
    if target.startswith(SITE_URL):  # a page of this site, which GitHub's readers need the whole address of
        return target.removeprefix(SITE_URL) or "index.html"
    if "://" in target or target.startswith(("#", "mailto:")):
        return target
    path, _, anchor = target.partition("#")
    resolved = (Path(base).parent / path).as_posix() if path else base
    resolved = re.sub(r"(^|/)\./", r"\1", resolved)
    while (step := re.sub(r"(^|/)[^/]+/\.\./", r"\1", resolved, count=1)) != resolved:
        resolved = step
    resolved = re.sub(r"^(?:\.\./)+", "", resolved)  # a link that climbs above the repo root, from a doc read without its base
    if resolved.startswith("docs/site/gallery/"):  # a picture, which copy_gallery puts beside its page
        return resolved.removeprefix("docs/site/")
    page = DOC_PAGES.get(resolved) or (TYPE_PAGES.get(text.removesuffix("()")) if resolved.startswith("inc/") and not anchor else None)
    if page:
        return page + (f"#{anchor}" if anchor else "")
    return f"{GITHUB}/blob/main/{resolved}" + (f"#{anchor}" if anchor else "")


def gh_slug(text: str, seen: dict[str, int]) -> str:
    """GitHub's heading anchor: lower case, punctuation dropped, spaces to hyphens, a repeat numbered."""
    base = re.sub(r"[^\w\- ]", "", text.strip().lower()).replace(" ", "-")
    n = seen.get(base, 0)
    seen[base] = n + 1
    return base if n == 0 else f"{base}-{n}"


def full_lists(c: Corpus) -> list[tuple[str, str, tuple[str, list[tuple[str, str]]]]]:
    """The full lists as pages, (file, title, page), written from the headers as they are now: a name with a page of its own links
    there, and any other to its header on GitHub."""
    cwd = os.getcwd()
    os.chdir(ROOT)  # gen_reference reads inc/damp from the repo root
    try:
        import gen_reference
    finally:
        os.chdir(cwd)
    page_of = {(header_of(f), n): page_file("design", n) for n, fs in c.design_fns.items() for f in fs}
    page_of |= {(header_of(x), n): page for n, page in c.type_pages.items() for x in c.by_id.values() if x.tag in ("record", "enum") and x.findtext("name") == n}
    for e in reversed(list(c.by_id.values())):  # a function's or a constant's row, the first of its overloads'
        if "#" in (row := c.pages.get(e.findtext("id") or "", "")) and e.tag in ("function", "variable"):
            page_of[(header_of(e), e.findtext("name") or "")] = row
    page_of |= {(header_of(x), n): f"{pages[0]}#returns" for n, pages in c.result_pages.items() for x in c.by_id.values() if x.tag in ("record", "typedef") and x.findtext("name") == n}
    page_of |= {("damp/matlab.hpp", n.removeprefix("matlab::")): row for n, row in c.rows.items() if n.startswith("matlab::")}

    def link(m: re.Match[str]) -> str:
        page = page_of.get((m.group(1), m.group(2)))
        return f'href="{page}"><code>{m.group(2)}</code>' if page else m.group(0)

    out = []
    for title, name, src, file, lede in FULL_LISTS:
        text = "\n".join(getattr(gen_reference, name))
        first = re.search(r"^(?:> \*\*|## |\| Name)", text, re.M)  # past the file's own introduction and contents, which the page's replace
        text = re.sub(r"^> \*\*.*\n", "", text[first.start():] if first else text, flags=re.M)  # its group labels, which the contents list has no place for
        _, body, toc = doc_page(src, text)
        body = body.replace('<table class="md">', '<table class="md full">')
        body = re.sub(rf'href="{re.escape(GITHUB)}/blob/main/inc/([^"#]+)#L\d+"><code>(\w+)</code>', link, body)
        out.append((file, title, (f'<h1 class="title">{title}</h1><p class="lede">{lede}</p>' + body, toc)))
    return out


def doc_page(src: str, text: str | None = None) -> tuple[str, str, list[tuple[str, str]]]:
    """A Markdown doc, or @p text in its place, as a page: its title (its first heading), its body, and its h2 headings for the contents list."""
    from markdown_it import MarkdownIt  # pip install markdown-it-py: the docs pages only

    md = MarkdownIt("commonmark", {"html": True}).enable(["table", "strikethrough"])
    tokens = md.parse(text if text is not None else (ROOT / src).read_text(encoding="utf-8"))
    title, toc, seen = "", [], {}
    # A contents list ahead of the first h2, every link in it an anchor: the page's own list replaces it.
    first_h2 = next((i for i, t in enumerate(tokens) if t.type == "heading_open" and t.tag == "h2"), len(tokens))
    for i, t in enumerate(tokens[:first_h2]):
        if t.type == "bullet_list_open" and t.level == 0:
            end = next(j for j in range(i + 1, len(tokens)) if tokens[j].type == "bullet_list_close" and tokens[j].level == 0)
            hrefs = [c.attrGet("href") or "" for tk in tokens[i:end] if tk.type == "inline" for c in tk.children or [] if c.type == "link_open"]
            if hrefs and all(h.startswith("#") for h in hrefs):
                del tokens[i:end + 1]
            break
    skip: set[int] = set()
    for i, t in enumerate(tokens):
        if t.type == "heading_open":
            text = "".join(c.content for c in tokens[i + 1].children or [] if c.type in ("text", "code_inline"))
            t.attrSet("id", gh_slug(text, seen))
            if t.tag == "h1" and not title:
                title = text
                skip.update((i, i + 1, i + 2))
            elif t.tag == "h2":
                toc.append((t.attrGet("id"), text))
        if t.type == "inline":
            kids = t.children or []
            for k, c in enumerate(kids):
                if c.type == "link_open":
                    text = kids[k + 1].content if k + 1 < len(kids) else ""
                    c.attrSet("href", doc_href(c.attrGet("href") or "", src, text))
                elif c.type == "image":
                    c.attrSet("src", doc_href(c.attrGet("src") or "", src))
    keep = [t for i, t in enumerate(tokens) if i not in skip]

    def fence(renderer, tokens_, idx, options, env):  # noqa: ARG001: markdown-it-py's render rule
        t = tokens_[idx]
        lang = t.info.strip().split(" ")[0].lower()
        if lang == "math":
            return f"<p>\\[{esc(t.content)}\\]</p>"
        cls = " class=hl" if lang in ("", "cpp", "c++", "c", "hpp") else ""
        return f"<pre><code{cls}>{esc(t.content.rstrip())}</code></pre>"

    md.add_render_rule("fence", fence)
    md.add_render_rule("code_block", fence)
    html_ = md.renderer.render(keep, md.options, {})
    html_ = re.sub(r"\$<code>(.*?)</code>\$", r"\\(\1\\)", html_)  # GitHub's inline math, $`…`$
    html_ = html_.replace("<table>", '<div class="scroll"><table class="md">').replace("</table>", "</table></div>")
    return title or src, html_, toc




FRONT_INTRO = ("A MIMO controller usually means Python or MATLAB® for the gains, and then C written by hand for the tick, with the delays, the limits, and the anti-windup worked out twice. "
               "In Damp the design and the firmware are the same C++. Give it a model of your plant and what you want from it, and it gives you the controller or the estimator to call on every tick.")
# What the front page says of Damp under its sample, a heading and a line each: the five tenets of AGENTS.md ("Project"), and the toolchain. README.md's "How it's built" has the detail.
FRONT_POINTS = [
    ("What you design is what you flash", "LQR, LQI, LQG, MPC, and Kalman filters, for as many inputs and outputs as your plant has. The simulation on your PC calls the same object as the firmware, with the same gains and limits."),
    ("Every design is `constexpr`", "The compiler solves for the gains and keeps them as constants, and a design that fails doesn't compile. The same call also runs at startup."),
    ("Pay for what you use", "An option you leave out costs no code and no RAM. No heap, exceptions, or virtual functions, and every loop has a fixed bound."),
    ("Right on the host and on the target", "`damp::sin` is a series in the compiler, `<cmath>` on your PC, and a kernel you pick on the target. The containers are the standard library's or ETL's."),
    ("One set of options", "Limits, integral action, delays, disturbances, and filters are typed options, in any order, with the same name on every law that takes them. One that doesn't apply is a compile error that says why."),
    ("Your toolchain", "C++20 with GCC 13.3 or Clang 19 and newer, with the standard library, with ETL, or with no C++ standard headers."),
]


def landing() -> tuple[str, list[tuple[str, str]]]:
    """The front page of the library, not only of its docs: what it is, how to get it, what's in it, and where to get help."""
    r = readme()
    body = ['<h1 class="home">Damp</h1>', f'<p class="lede">{md_inline(r["tagline"])}</p>', f'<p class="intro">{FRONT_INTRO}</p>',
            f'<div class="links"><a class="main" href="{DOCS[0][2]}">Get started</a> <a href="{LATEST}">Download</a> <a href="{GITHUB}">GitHub</a></div>',
            '<p class="note">Alpha: the API can change between 0.x versions, so pin one. Boost Software License 1.0: free in commercial products, with no notice needed in a binary.</p>']
    toc: list[tuple[str, str]] = []
    sample = f'<pre><code class=hl>{esc(r["sample"])}</code></pre><p class="note">{md_inline(r["after"])}</p>'
    section("sample", r["title"], sample, toc, body)
    body.append('<div class="cards two points">' + "".join(f"<div><b>{md_inline(h)}</b><span>{md_inline(t)}</span></div>" for h, t in FRONT_POINTS) + "</div>")
    get = (f'<div class="ways"><div><h3>Download</h3><p>Version {esc(r["version"])} as a <a href="{LIBRARY}.zip">.zip</a> or a <a href="{LIBRARY}.tar.gz">.tar.gz</a>. Add its <code>inc/</code> folder to your include path. There is nothing to build or link. The <a href="{LATEST}">latest release</a> says what changed.</p></div>'
           f'<div><h3>CMake</h3><p>With <code>FetchContent</code>:</p><pre><code>FetchContent_Declare(damp\n    URL {GITHUB}/releases/download/v{esc(r["version"])}/damp-library.tar.gz)\nFetchContent_MakeAvailable(damp)\ntarget_link_libraries(your_fw\n    PRIVATE wetmelon::damp)</code></pre></div>'
           f'<div><h3>PlatformIO</h3><p>From the <a href="{PLATFORMIO}">registry</a>, in <code>platformio.ini</code>:</p><pre><code>lib_deps = wetmelon/damp@{esc(r["version"])}</code></pre></div></div>'
           f'<p>Flags, compilers, and ETL are under <a href="{DOCS[0][2]}#build-setup">Build setup</a>.</p>')
    section("get", "Get Damp", get, toc, body)
    section("topics", "What's in it", topic_cards() + INDEX_LINKS, toc, body)
    asks = [
        (DOCS[1][2], "Find the right tool", "Look up a task, or the name you know from MATLAB®. The search at the top left covers both."),
        (f"{GITHUB}/discussions/categories/q-a", "Ask a question", "How to model a plant, which design to use, or why a law behaves as it does: ask in the Q&A on GitHub Discussions."),
        (f"{GITHUB}/issues/new", "Report a bug", "Open a GitHub issue with the Damp version, the compiler and its flags, and the smallest code that shows it."),
        ("known-issues.html", "Known issues", "Compiler bugs that change results, and how to avoid them. What Damp doesn't do is under known limitations."),
    ]
    section("help", "Get help", '<div class="cards two">' + "".join(f'<a href="{h}"><b>{esc(t)}</b><span>{esc(x)}</span></a>' for h, t, x in asks) + '</div><p>Writing code with an AI assistant? Give it <a href="llms.txt">llms.txt</a>: the rules for writing Damp code, and every page as plain text.</p>', toc, body)
    return "\n".join(body), toc


INDEX_LINKS = '<p>Every design call, with its specs and its runtime, is on one page, the <a href="at-a-glance.html">API at a glance</a>. Every public name is in the <a href="reference.html">reference</a>, by domain, and in the <a href="reference-index.html">reference index</a>, from A to Z. The designs\' arguments are under <a href="options.html">options</a> and <a href="specs.html">specs</a>.</p>'


def counted(cat: str) -> str:
    """How many pages a topic has, by kind: 3 types, 7 functions, 5 runtimes."""
    types = [n for n in in_topic("runtime", cat) if n in CORE_TYPES]
    ns = [(len(types), "type"), (len(in_topic("design", cat)), "function"), (len(in_topic("runtime", cat)) - len(types), "runtime"), (len(in_topic("block", cat)), "page of blocks")]
    return ", ".join(f"{n} {what.replace('page', 'pages') if n > 1 and ' ' in what else what + 's' * (n > 1)}" for n, what in ns if n)


def cards_of(titles: list[str]) -> str:
    """The topics @p titles as a grid of cards: each one's name, its note, and its count, a link to its page."""
    return '<div class="cards">' + "".join(f'<a href="{topic_file(cat)}"><b>{esc(cat)}</b><span>{md_inline(CATEGORY_NOTES[cat])}</span><small>{counted(cat)}</small></a>' for cat in titles) + "</div>"


def topic_cards() -> str:
    """The topics by group, each group a heading, a link to its page, over its topics' cards."""
    return "".join(f'<h3 id="{slug(group)}" class="grp"><a href="{group_file(group)}">{esc(group)}</a></h3>{cards_of(titles)}' for group, titles in TOPIC_GROUPS)


def topic_intro(name: str) -> str:
    """A topic's or a group's overview on its page, under its note: the paragraphs and the tables of docs/topics/<slug>.md (Markdown
    inline), what its pages are for, which one to use, and how they fit together."""
    path = ROOT / "docs" / "topics" / f"{slug(name)}.md"

    def shown(text: str) -> str:
        if not text.startswith("|"):
            return f"<p>{md_inline(' '.join(text.split()))}</p>"
        head, _, *rows = [[md_inline(c.strip()) for c in line.strip().strip("|").split("|")] for line in text.splitlines()]
        return table(head, rows, "choose" if len(head) == 2 else "choose three")  # its first column is a sentence, not a name

    return "".join(shown(p.strip()) for p in path.read_text(encoding="utf-8").split("\n\n") if p.strip()) if path.exists() else ""


def topic_example(name: str) -> str:
    """A topic's or a group's own example, a walk across its pages that none of them shows: the lines between `// [example]` and
    `// [end]` of tests/test_topic_<name>.cpp, which the test runner compiles and checks."""
    path = ROOT / "tests" / f"test_topic_{slug(name).replace('-', '_')}.cpp"
    m = re.search(r"^[ \t]*// \[example\]\n(.*?)^[ \t]*// \[end\]", path.read_text(encoding="utf-8"), re.S | re.M) if path.exists() else None
    return f"<pre><code class=hl>{esc(textwrap.dedent(m.group(1)).strip())}</code></pre>" if m else ""


def group_page(group: str, designs: dict[str, "Design"], c: Corpus) -> tuple[str, list[tuple[str, str]]]:
    """A group's page: its note, its overview, its topics' cards, its own example if it has one, and each topic's note."""
    body = [f'<h1 class="title">{esc(group)}</h1>', f'<p class="lede">{md_inline(GROUP_NOTES[group])}</p>']
    toc: list[tuple[str, str]] = []
    section("overview", "Overview", topic_intro(group), toc, body)  # under a heading, apart from the lede
    section("topics", "Topics", cards_of(dict(TOPIC_GROUPS)[group]), toc, body)
    section("example", "Example", topic_example(group), toc, body)
    for t in dict(TOPIC_GROUPS)[group]:  # each topic's note; its example and its pages are on its own page
        inner = f"<p>{esc(CATEGORY_NOTES[t])}</p>" + f'<p class="more">Its example and every page of {esc(t)} are on <a href="{topic_file(t)}">its topic page</a>.</p>'
        section(slug(t), t, inner, toc, body)
    return "\n".join(body), toc


def topics_index() -> tuple[str, list[tuple[str, str]]]:
    body = ['<h1 class="title">Topics</h1>', '<p class="lede">The library by topic. Each has the design functions, which run at compile time or at start-up, and the runtimes and blocks that tick on the target.</p>']
    return "\n".join(body + [topic_cards(), INDEX_LINKS]), []


def topic_page(t: Topic, designs: dict[str, Design], c: Corpus) -> tuple[str, list[tuple[str, str]]]:
    """A topic's overview: a line on each of its main designs, its runtimes, its blocks, its other functions, and the types only its designs take."""
    cat, names = t.title, in_topic("design", t.title)
    body = [f'<h1 class="title">{esc(cat)}</h1>', f'<p class="lede">{esc(CATEGORY_NOTES[cat])}</p>']
    toc: list[tuple[str, str]] = []
    section("overview", "Overview", topic_intro(cat), toc, body)  # under a heading, apart from the lede

    def rows(ns: list[str]) -> list[list[str]]:
        return [[f'<a href="{page_file("design", n)}"><code>{esc(n)}</code></a>', lede_sentence(designs[n])] for n in ns]

    def listed(id_: str, title: str, head: str, rs: list[list[str]]) -> None:
        section(id_, title, table([head, "What it does"], rs, "cat") if rs else "", toc, body)

    blocks_ = [[f'<a href="{page_file("block", n)}">{esc(n)}</a>', md_inline(block_brief(n))] for n in in_topic("block", cat)]
    if not (example := topic_example(cat)):
        warn(f"{cat}: no example of its own (tests/test_topic_{slug(cat).replace('-', '_')}.cpp)")
    section("example", "Example", example, toc, body)
    listed("types", "Types", "Type", [[f'<a href="{page_file("runtime", n)}"><code>{esc(n)}</code></a>', stopped(brief(c.records[n][0], c))] for n in in_topic("runtime", cat) if n in CORE_TYPES])
    runtime_rows = {n: [f'<a href="{page_file("runtime", n)}"><code>{esc(n)}</code></a>', stopped(brief(c.records[n][0], c))] for n in in_topic("runtime", cat)}
    block_rows = dict(zip(in_topic("block", cat), blocks_))
    listed("designs", "Designs", "Design", rows([n for n in names if n not in MORE | APART]))
    listed("runtimes", "Runtimes", "Runtime", [r for n, r in runtime_rows.items() if n not in CORE_TYPES and n not in APART])
    listed("blocks", "Blocks", "Block", [r for n, r in block_rows.items() if n not in APART])
    for heading, ns in SUBLISTS.items():
        listed(slug(heading), heading, "Page", [rows([n])[0] if n in names else runtime_rows.get(n) or block_rows[n] for n in ns if n in names or n in runtime_rows or n in block_rows])
    listed("more", "More functions", "Function", rows([n for n in names if n in MORE]))
    for heading, ls in t.types:
        listed(slug(heading), heading, heading[:-1], [[f'<a href="{page}"><code>{esc(n)}</code></a>', stopped(brief(record_named(n, c), c))] for page, n in ls])
    if t.types:
        body.append(f'<p class="note">Its designs take others too, which several topics share: they are under <a href="options.html">options</a> and <a href="specs.html">specs</a>.</p>')
    return "\n".join(body), toc


def search_data(tree: list[Topic], designs: dict[str, Design], c: Corpus, option_recs: list, spec_recs: list, headings: list[tuple[str, ...]]) -> str:
    """search.js: an entry per page, per type and function of a block page, per heading of the docs, per example, and per public name without a
    page, each [its href, its name, where it is, its summary, more words that find it, the names it is known by elsewhere]. The words are a
    page's lede, and what docs/find_a_tool.md says beside its name: the task, or the name MATLAB has for it, which is a name of its own.
    Then the tasks apart, which fit a word better than the rest of the text, and the names a MATLAB® note or a qualified name of the
    table (`c2d` of a PID) gives, which fit worse than a name of its own."""
    words: dict[str, list[str]] = {}
    known: dict[str, list[str]] = {}
    also: dict[str, list[str]] = {}
    for line in (ROOT / "docs" / "find_a_tool.md").read_text(encoding="utf-8").splitlines():
        cells = [x.strip() for x in line.strip().strip("|").split("|")]
        if not line.startswith("|") or len(cells) < 2 or set(cells[0]) <= set("-: "):
            continue
        spans = [m.group(1) for x in re.findall(r"`([^`]+)`", cells[1]) if "/" not in x and (m := re.match(r"(?:\w+::)*(\w+)", x))]  # not a header, `damp/workbench.hpp`
        for i, name in enumerate(dict.fromkeys(spans)):
            words.setdefault(name, []).append(cells[0].replace("`", ""))
            if len(cells) == 2 and i == 0:  # the table of names: the row's first answer is the tool for each of them, or one of them for a name it qualifies
                for x, qualified in re.findall(r"`(\w+)`(\s+(?!or\b|and\b)\w)?", cells[0]):
                    (also if qualified else known).setdefault(name, []).append(x.lower())

    # A runtime is also known by its aliases (StateFeedback: LQR) and its initials (ExtendedKalmanFilter: EKF).
    for n in (n for _, ns in CATEGORIES["runtime"] for n in ns):
        known.setdefault(n, []).extend((t.findtext("name") or "").lower() for t in other_names(n, c))
        if len(initials := re.sub(r"[^A-Z]", "", n)) > 2 and initials != n:
            known[n].append(initials.lower())

    # A name is also known by MATLAB®'s, which its note gives: wrap_pi by wraptopi.
    for e in (e for tag in ("function", "record") for e in c.root.iter(tag)):
        for a in e.findall("doc/document/admonition"):
            text = "".join(t.text or "" for t in a.iter("literal"))
            if "Compare with MATLAB" in text:
                said = (re.findall(r"MATLAB®?['’]s\s+([A-Za-z]\w*)", text) + re.findall(r"\b([a-z]\w*)\(", text)
                        + re.findall(r"\b([A-Za-z]+\d\w*)\b", text)  # ss2tf, c2d, tf2ss
                        + [w for code in a.iter("code") for w in re.findall(r"\w+", "".join(t.text or "" for t in code.iter("literal")))])
                also.setdefault(e.findtext("name") or "", []).extend(dict.fromkeys(w.lower() for w in said if w.lower() not in {"the", "a", "its", "function", "and"}))

    out: list[list[str]] = []
    seen: set[tuple[str, str]] = set()

    def add(href: str, name: str, where: str, summary: str, more: str = "") -> None:
        out.append([href, name, where, plain_text(summary), more.strip(), " ".join(dict.fromkeys(known.get(name, []))), " ".join(words.get(name, [])), " ".join(dict.fromkeys(also.get(name, [])))])

    for group, titles in TOPIC_GROUPS:
        if len(titles) > 1:
            add(group_file(group), group, "Topic", GROUP_NOTES[group].replace("`", ""))
    for t in tree:
        add(topic_file(t.title), t.title, "Topic", CATEGORY_NOTES[t.title])
    for kind in ("option", "spec"):  # the indexes of options and specs, and each of their categories
        add(SECTION_HOME[kind], SECTION_TITLES[kind], "Full list", INDEX_LEDES[kind])
        for cat, _ in CATEGORIES[kind]:
            add(f"{SECTION_HOME[kind]}#{slug(cat)}", cat, SECTION_TITLES[kind], TYPE_NOTES[kind][cat])

    def functions(more: bool) -> None:
        for cat, names in CATEGORIES["design"]:
            for n in (n for n in names if (n in MORE) == more):
                first = designs[n].parts[0][0]
                lede = plain_text(inlines(first[0], c)) if first and first[0].tag == "paragraph" else ""
                add(page_file("design", n), n, cat, lede_sentence(designs[n]), PLAIN_NAMES.get(n, "") + " " + lede)

    # In the order that breaks a tie: what a reader is most likely after comes first.
    functions(more=False)
    for href, text, doc, *about in headings:
        add(href, text, doc, about[0] if about else "")
    for cat, names in CATEGORIES["runtime"]:
        for n in names:
            add(page_file("runtime", n), n, "Runtime", brief(c.records[n][0], c), cat)
    for kind, recs in (("option", option_recs), ("spec", spec_recs)):
        for _, r in recs:
            add(page_file(kind, r.findtext("name") or ""), r.findtext("name") or "", SECTION_TITLES[kind][:-1], brief(r, c))
    functions(more=True)
    for title in BLOCKS:
        add(page_file("block", title), title, next(c for c, ns in CATEGORIES["block"] if title in ns), block_brief(title))
    def once(page: str, name: str) -> bool:  # an overloaded name once per page, at its first row
        if (page, name) in seen:
            return False
        seen.add((page, name))
        return True

    def members(page: str, rec: ET.Element, owner: str) -> None:
        for f in own_functions(rec, c):
            if brief(f, c) and not (m := f.findtext("name") or "").startswith("operator") and once(page, f"{owner}::{m}"):
                add(f"{page}#{fn_anchor(f)}", m, owner, brief(f, c))

    # A tie goes to the earlier entry: a free function, then a member of the types every design and tick uses (transpose finds
    # Matrix's), then a member of a type on a page of blocks (FixedStepSolver's solve after mat::solve).
    for title in BLOCKS:
        for e in block_symbols(title, c):
            n = e.findtext("name") or ""
            if not n.startswith("operator") and once(page_file("block", title), n):
                add(f"{page_file('block', title)}#{fn_anchor(e) if e.tag == 'function' else n}", n, title, brief(e, c))
        for t in block_names(title, c):
            if once(page_file("block", title), n := t.findtext("name") or ""):
                add(f"{page_file('block', title)}#names", n, title, brief(t, c) or type_text(t.find("type")))
    for n in CORE_TYPES:
        members(page_file("runtime", n), c.records[n][0], n)
    for n in (n for _, ns in CATEGORIES["runtime"] for n in ns):  # the free functions and the constants a runtime's page shows
        page = page_file("runtime", n)
        for e in related_functions(n, c) + constants_of([header_of(c.records[n][0]).removeprefix("damp/")], c):
            if (row := c.pages.get(e.findtext("id") or "", "")).startswith(f"{page}#") and once(page, m := e.findtext("name") or ""):
                add(row, m, n, brief(e, c))
    for title in BLOCKS:
        for e in constants_of(BLOCKS[title], c):
            add(f"{page_file('block', title)}#c-{e.findtext('name')}", e.findtext("name") or "", title, brief(e, c))
        for e in block_symbols(title, c):
            if e.tag == "record":
                members(page_file("block", title), e, e.findtext("name") or "")
    # Then every runtime's members, and the type aliases it has, by its name (Law::Tunable, StateFeedback::State): an alias
    # MrDocs leaves without its comment (Law's, of two specializations) is told by the row of the type's table that names it.
    for n in (n for _, ns in CATEGORIES["runtime"] for n in ns if n not in CORE_TYPES):
        page = page_file("runtime", n)
        rows = [r for b in split_sections(c.records[n][0].find("doc/document"))[0] if b.tag == "code" and (t := md_table(b)) for r in t[1:]]
        for x in c.records[n]:
            members(page, x, n)
            for t in c.members(x, "typedefs"):
                alias = t.findtext("name") or ""
                about = brief(t, c) or next((" ".join(r[1:]) for r in rows if re.search(rf"::{alias}\b", html.unescape(r[0]))), "")
                if about and alias != "option_kind" and once(page, f"{n}::{alias}"):
                    add(f"{page}#description", f"{n}::{alias}", n, about)
    for h in example_headers():
        m = re.search(r"@brief\s+(.*)", h.read_text(encoding="utf-8"))
        add(f"{GITHUB}/tree/main/{h.parent.relative_to(ROOT).as_posix()}", h.parent.name, "Example", esc(m.group(1).strip()) if m else "", h.parent.parent.name)
    aliases = matlab_functions(c)
    for group, names in MATLAB_GROUPS.items():
        for n, fs in ((n, aliases.get(n, [])) for n in names):
            add(f"{MATLAB_PAGE}#{slug(group)}", f"matlab::{n}", "MATLAB® names", next((brief(f, c) for f in fs if brief(f, c)), ""))
    have = {e[1] for e in out}
    import gen_reference  # full_lists() has read it, from the repo root
    for name, _, domain, text, link in gen_reference.flat:
        if name not in have:
            out.append([f"{GITHUB}/blob/main/{link}", name, domain, re.sub(r"\$?`\$?", "", text), "", "", " ".join(words.get(name, [])), ""])
    return "window.dampSearch=" + json.dumps(out, ensure_ascii=False, separators=(",", ":")) + ";\n"


INDEX_LEDES = {
    "option": "Trailing options accepted by design functions, grouped by category. Options may appear in any order, with at most one option of each kind.",
    "spec": "Design specifications grouped by category: the positional argument after the plant (and Ts) that defines the cost, poles, gain, tuning rule, or controller parameters.",
}


def types_index(kind: str, recs: list[tuple[str, ET.Element]], c: Corpus, takers: Takers) -> tuple[str, list[tuple[str, str]]]:
    """options.html or specs.html: each type by category, what it is and the designs that take it."""
    body = [f'<h1 class="title">{SECTION_TITLES[kind]}</h1>', f'<p class="lede">{INDEX_LEDES[kind]}</p>']
    toc: list[tuple[str, str]] = []
    by_name = {r.findtext("name"): r for _, r in recs}
    for cat, names in CATEGORIES[kind]:
        rows = [[f'<a href="{page_file(kind, n)}"><code>{esc(n)}</code></a>', brief(by_name[n], c), ", ".join(x for x in (taken_by(n, takers), ", ".join(type_link(r, c) for r in sorted(c.spec_runtimes.get(n, {}))) if kind == "option" else "", simulations_taking(by_name[n], c)) if x)] for n in names]
        section(slug(cat), cat, f'<p class="catnote">{esc(TYPE_NOTES[kind][cat])}</p>' + table([SECTION_TITLES[kind][:-1], "What it is", "Taken by"], rows, "cat opts"), toc, body)
    return "\n".join(body), toc


def spec_args(d: Design) -> dict[str, list[str]]:
    """The arguments of @p d that are a spec, each with the types it takes: a cost, a rule, a noise, or a model of a type of its own. None
    for a design with a form that takes no spec, such as loop_margins, whose plant may be an FOPDT."""
    types = {n for kind in ("option", "spec") for _, ns in CATEGORIES[kind] for n in ns}
    slots, out = slot_types(d), {}
    for f, args in zip(d.fs, d.args):
        its = {a: ts for a, p in zip(args, f.findall("params/param")) if not is_pack(p) and a != "Ts" for ts in [slots.get(a) or [bare_type(p)]] if types.issuperset(ts)}
        if not its:
            return {}
        out |= its
    return out


def glance_designs(designs: dict[str, Design], c: Corpus, toc: list[tuple[str, str]]) -> str:
    """Every design call by topic, a row each: its forms, the specs it takes, or what it does where it takes none, and the runtimes of its
    result, or the result's type where no runtime takes it. A topic's other functions are a line of links under its table."""
    link = lambda n, text, title="", at="": f'<a href="{page_file("design", n)}{at}"' + (f' title="{esc(title)}"' if title else "") + f">{esc(text)}</a>"  # noqa: E731

    def row(d: Design) -> list[str]:
        about = lede_sentence(d)
        forms = [i for i in range(len(d.fs)) if i not in d.twin]
        calls = [f"<p><code>{link(d.name, d.name, plain_text(about), f'#{d.anchor(i)}' if len(forms) > 1 else '')}{esc(d.call(i, '').removeprefix(d.name))}</code></p>" for i in forms]
        specs = spec_args(d)
        named = {a for a, ts in specs.items() if len(specs) > 1 and [snake(t) for t in ts] != [a]}  # parallel, a Parallel, says so itself
        takes = "".join(f"<p>{f'<code>{esc(a)}</code>: ' if a in named else ''}{either([type_link(t, c) for t in ts])}</p>" for a, ts in specs.items())
        results = dict.fromkeys(r.findtext("name") or "" for f in d.fs if (r := d.result(f)) is not None)
        gives = [type_link(n, c) for n in c.runs.get(d.name, [])] or [f'<a href="{page_file("design", d.name)}#returns"><code>{esc(n)}</code></a>' for n in results]
        said = d.fs[0].find("doc/returns/returns")
        return ["".join(calls), takes or about, either(gives) if gives else stopped(split_first_sentence(inlines(said, c))[0]) if said is not None else ""]

    out = ""
    for cat, names in CATEGORIES["design"]:
        main = [n for n in names if n not in MORE | APART]
        others = [(h, [n for n in names if n in ns]) for h, ns in [*SUBLISTS.items(), ("More functions" if main else "Functions", MORE)]]
        if not names:
            continue
        toc.append((slug(cat), cat))
        out += f'<h3 id="{slug(cat)}" class="grp"><a href="{topic_file(cat)}">{esc(cat)}</a></h3>'
        out += table(["Call", "Spec, or what it does", "Runtime, or result"], [row(designs[n]) for n in main], "calls") if main else ""
        out += "".join(f'<p class="note">{h}: {", ".join(f"<code>{link(n, n, plain_text(lede_sentence(designs[n])))}</code>" for n in ns)}.</p>' for h, ns in others if ns)
    return out


def glance_options(takers: Takers, c: Corpus) -> str:
    """The limits, and the options that designs of several topics take, a row for each set of designs that takes them. The rest are on their topic's page."""
    topic_of = {n: cat for cat, names in CATEGORIES["design"] for n in names}
    rows = []
    for cat, names in CATEGORIES["option"]:
        sets: dict[tuple[str, ...], list[str]] = {}
        for n in names:
            by = tuple(d for d in topic_of if takers.get(n, {}).get(d) == "" and d not in MORE)
            if by and (cat == "Limits" or len({topic_of[d] for d in by}) > 1):
                sets.setdefault(by, []).append(n)
        rows += [["".join(f'<p><a href="{page_file("option", n)}" title="{esc(plain_text(brief(record_named(n, c), c)))}"><code>{esc(n)}</code></a></p>' for n in ns),
                  ", ".join(f'<a href="{page_file("design", d)}"><code>{d}</code></a>' for d in by)] for by, ns in sets.items()]
    return table(["Option", "Taken by"], rows, "cat")


def glance_page(designs: dict[str, Design], takers: Takers, c: Corpus) -> tuple[str, list[tuple[str, str]]]:
    """at-a-glance.html: docs/site/at_a_glance.md, with the tables that the headers give in place of its {designs} and {options}."""
    src = GLANCE[1]
    if (sample := re.search(r"```cpp\n(.*?)```", (ROOT / src).read_text(encoding="utf-8").replace("\r\n", "\n"), re.S)) is None or not compiled(sample.group(1)):
        warn(f"the sample in {src} is not in checks/llms_sample.cpp, which compiles it")
    title, body, heads = doc_page(src)
    first, rest = re.match(r"<p>(.*?)</p>\n?(.*)", body, re.S).groups()
    topics: list[tuple[str, str]] = []
    for name, html_ in (("designs", glance_designs(designs, c, topics)), ("options", glance_options(takers, c))):
        if rest.count(f"<p>{{{name}}}</p>") != 1:
            sys.exit(f"gen_site: {src} needs one paragraph {{{name}}}, where its table goes")
        rest = rest.replace(f"<p>{{{name}}}</p>", html_)
    toc = [e for h in heads for e in ([h, *topics] if h[0] == "design-functions" else [h])]
    return f'<h1 class="title">{esc(title)}</h1><p class="lede">{first}</p>{rest}', toc


def refusal_cases(folder: Path = ROOT / "checks" / "refusals") -> list[tuple[str, str, str, str]]:
    """The compile errors that checks/refusals/ tests, by their text: each the message, what was wrong, the code that is refused, and the code put right."""
    def variant(lines: list[str], fixed: bool) -> str:
        out, keep = [], [True]
        for x in lines:
            if m := re.match(r"\s*#if(n?)def FIXED\b", x):
                keep.append((m.group(1) == "") == fixed)
            elif re.match(r"\s*#else\b", x) and len(keep) > 1:
                keep[-1] = not keep[-1]
            elif re.match(r"\s*#endif\b", x) and len(keep) > 1:
                keep.pop()
            elif all(keep):
                out.append(x)
        return re.sub(r"\n{3,}", "\n\n", re.sub(r"\n\s*([,)])", r"\1", "\n".join(out))).strip()  # an argument left out by the #ifdef leaves its comma on a line of its own

    literal = r'"((?:[^"\\\n]|\\.)*)"'
    texts = [t.replace('\\"', '"') for h in sorted((INC / "damp").rglob("*.hpp"))  # each message whole: a case's first line has the part that its test looks for
             for m in re.finditer(rf"{literal}(?:\s*{literal})*", re.sub(r"(?m)^\s*(//|\*).*$", "", h.read_text(encoding="utf-8")))
             if len(t := "".join(re.findall(literal, m.group(0)))) > 40]
    cases = []
    for path in sorted(folder.glob("*.cpp")):
        lines = path.read_text(encoding="utf-8").replace("\r\n", "\n").split("\n")
        part = lines[0].removeprefix("// expect-error:").strip()
        message = part if re.fullmatch(r"\w+", part) else min((t for t in texts if part in t), key=len, default=part)
        head = next(i for i, x in enumerate(lines) if x.startswith("#"))
        what = " ".join(x.removeprefix("//").strip() for x in lines[1:head] if not re.match(r"// (Copyright|SPDX|only-on)", x))
        what = re.sub(r"\s*\((?:#\d+|[^()]*\.(?:hpp|md)\b(?:[^()]|\([^()]*\))*)\)", "", what).strip()  # where the check is, for who changes it
        code = [x for x in lines[head:] if not re.match(r'#include|using namespace damp;', x)]
        cases.append((message, what.rstrip(".") + "." if what else "", variant(code, False), variant(code, True)))
    return sorted(cases, key=lambda x: x[0].lower())


def errors_page(c: Corpus) -> tuple[str, list[tuple[str, str]], list[tuple[str, str, str]]]:
    """errors.html: docs/site/errors.md with every DesignStatus, the plants that the cases design on, and every refusal in place of its {statuses}, {plants}, and {refusals}; and for the search the anchor, the name, and the text of each."""
    title, body, heads = doc_page(ERRORS[1])
    statuses = [(e.findtext("name") or "", blocks_of_enum(e, c)) for e in c.root.iter("enumConstant") if (e.findtext("loc/loc/location/shortPath") or "") == "damp/design/status.hpp"]
    found, entries, seen = [], [], {}
    for message, what, wrong, right in refusal_cases():
        name = message if len(message) < 130 else re.match(r".{40,}?(?=[.:;](?:\s|$)|,\s|\s\()|.{0,120}\b", message).group(0)  # its first clause
        id_ = "refused-" + slug(" ".join(message.split()[:9]))
        seen[id_] = seen.get(id_, 0) + 1
        id_ += f"-{seen[id_]}" if seen[id_] > 1 else ""
        found.append((id_, name, message + " " + what))
        entries.append(f'<details id="{id_}"><summary>{esc(name)}</summary>{f"<p>{esc(message)}</p>" if name != message else ""}<p>{esc(what)}</p><p>Refused:</p><pre><code class=hl>{esc(wrong)}</code></pre><p>Put right:</p><pre><code class=hl>{esc(right)}</code></pre></details>')
    plants = (ROOT / "checks" / "refusals" / "plants.hpp").read_text(encoding="utf-8").replace("\r\n", "\n").split("using namespace damp;")[1].strip()
    tables = {
        "plants": f"<pre><code class=hl>{esc(plants)}</code></pre>",
        "statuses": table(["DesignStatus", "What it says"], [[f'<code id="{esc(n)}">{esc(n)}</code>', text] for n, text in statuses]),
        "refusals": "".join(entries),
    }
    for name, html_ in tables.items():
        if not html_ or body.count(f"<p>{{{name}}}</p>") != 1:
            sys.exit(f"gen_site: {ERRORS[1]} needs one paragraph {{{name}}}, and its list an entry")
        body = body.replace(f"<p>{{{name}}}</p>", html_)
    first, rest = re.match(r"<p>(.*?)</p>\n?(.*)", body, re.S).groups()
    return f'<h1 class="title">{esc(title)}</h1><p class="lede">{first}</p>{rest}', heads, [(n, n, plain_text(text)) for n, text in statuses] + found


def blocks_of_enum(e: ET.Element, c: Corpus) -> str:
    """What an enum's constant says: its brief, as the page shows it."""
    b = e.find("doc/brief")
    return stopped(inlines(b, c)) if b is not None else ""


def spec_types(c: Corpus, options: set[str], option_kinds: set[str], labels: dict[str, str]) -> list[tuple[str, ET.Element]]:
    """The spec types, each with its kind ("" for none): the types of a kind no design takes as an option (LQRCost, SIMC),
    and the record a design call's positional argument names, not an option (InnovationDOBSpec, Parallel, FOPDT)."""
    out: dict[str, tuple[str, ET.Element]] = {}
    for k in c.options:
        if k not in option_kinds:
            for r in kind_types(k, c, labels):
                if not (r.findtext("name") or "").endswith("Result"):  # a per_channel's, of its parts' kind: its design's page shows it
                    out.setdefault(r.findtext("name") or "", (k, r))
    for d in c.design_calls:
        for f in c.functions(d):
            for p in f.findall("params/param"):
                t = bare_type(p)
                if is_pack(p) or t in options or t in out or t in DATA_TYPES or t.endswith("Result"):  # another design's result (cam_profile's spline) has its page
                    continue
                rec = next((r for r in c.records.get(t, []) if r.find("template/primary") is None and c.members(r, "variables")), None)
                if rec is not None:
                    out[t] = ("", rec)
    for t in (t for ts in SLOT_TYPES.values() for t in ts if t not in out and t in c.records):  # a slot whose type is a template argument
        out[t] = ("", c.records[t][0])
    return list(out.values())


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mrdocs")
    ap.add_argument("--xml", help="reuse an existing MrDocs reference.xml instead of running MrDocs")
    ap.add_argument("--check", action="store_true", help="fail on any warning (make site-check)")
    args = ap.parse_args()
    if args.xml:
        c = Corpus(Path(args.xml))
    else:
        BUILD.mkdir(parents=True, exist_ok=True)
        mrdocs = find_mrdocs(args.mrdocs)
        cache = ROOT / "build" / "mrdocs"  # outside docs/site/build, which site-publish copies whole
        cache.mkdir(parents=True, exist_ok=True)
        cached = cache / f"{mrdocs_key(mrdocs)}.xml"  # what MrDocs reads is unchanged: its XML as it was (a docs edit runs in seconds)
        if not cached.is_file():
            with tempfile.TemporaryDirectory(prefix="mrdocs-", dir=BUILD) as work:  # one per run: two runs at once don't share it
                xml = run_mrdocs(mrdocs, Path(work))
                for old in cache.glob("*.xml"):
                    old.unlink(missing_ok=True)
                shutil.copyfile(xml, cached)
        c = Corpus(cached)
    check_category_notes()
    check_design_calls(c)
    check_blocks(c)
    topics = [cat for cat, _ in CATEGORIES["design"]]
    if loose := [t for t in topics if t not in GROUP_OF] + [t for t in GROUP_OF if t not in topics]:
        sys.exit(f"gen_site: TOPIC_GROUPS in tools/gen_site.py and CATEGORIES['design'] disagree on {', '.join(loose)}")
    lists = {d: NO_OPTIONS for d in c.design_calls} | option_table.lists()
    lists.update({m: lists[d] for m, d in FAMILIES.items()})  # a family's design calls take its list
    labels, meanings = option_table.kinds()
    c.labels, c.lists = labels, lists

    kinds = list(dict.fromkeys([*(k for d in [*DESIGNS, *option_table.RUNTIMES] for k in lists[d].kinds), *simulation_kinds()]))
    option_recs = [(k, r) for k in kinds for r in kind_types(k, c, labels)]
    spec_recs = spec_types(c, {r.findtext("name") or "" for _, r in option_recs}, set(kinds), labels)
    runtimes = runtime_types(c)
    where = check_placed({"design": c.design_calls, "runtime": runtimes, "block": list(BLOCKS), "option": [r.findtext("name") or "" for _, r in option_recs], "spec": [r.findtext("name") or "" for _, r in spec_recs]})
    for d in c.design_calls:
        for f in c.functions(d):
            c.pages[f.findtext("id") or ""] = f"design.{d}.html"
    for kind, recs in (("option", option_recs), ("spec", spec_recs)):
        for _, r in recs:
            c.pages[r.findtext("id") or ""] = c.type_pages[r.findtext("name") or ""] = page_file(kind, r.findtext("name") or "")
    TYPE_PAGES.update(c.type_pages)
    for n in runtimes:
        for rec in c.records[n]:
            c.pages[rec.findtext("id") or ""] = c.type_pages[n] = page_file("runtime", n)
    for title in BLOCKS:
        for e in block_symbols(title, c):
            if e.tag != "function":
                c.pages[e.findtext("id") or ""] = c.type_pages[e.findtext("name") or ""] = f"{page_file('block', title)}#{e.findtext('name')}"
    # A type a runtime's functions return that has no page of its own (RLS's RLSState) is shown on the first runtime that returns it.
    c.returned = {}
    for n in runtimes:
        for r in returned_types(c.records[n][0], c):
            c.returned.setdefault(n, []).append(r)
            c.pages[r.findtext("id") or ""] = c.type_pages[r.findtext("name") or ""] = f"{page_file('runtime', n)}#{r.findtext('name')}"
    c.runtime_names = set(c.type_pages) - {r.findtext("name") for _, r in option_recs + spec_recs}
    designs = {d: Design(d, c) for d in c.design_calls}
    index_rows(c, runtimes, designs)
    TYPE_PAGES.update({n: row for n, row in (c.rows | c.bare_rows).items() if n not in TYPE_PAGES})
    # The runtimes each design's result builds.
    takes = {n: built_from(c.records[n][0], c) for n in runtimes}
    placed = [n for _, ns in CATEGORIES["runtime"] for n in ns]
    for n, d in designs.items():
        own = in_topic("runtime", where[page_file("design", n)])
        runs = [m for m in placed if PLAYERS.get(n) == m or any(builds(takes[m], f, rec) for f in d.fs if (rec := d.result(f)) is not None)]
        c.runs[n] = sorted(runs, key=lambda m: m not in own)  # its own topic's first, each in CATEGORIES' order
    check_runs(designs, c)
    c.spec_runtimes = runtimes_taking({r.findtext("name") or "" for _, r in spec_recs}, runtimes, c) | options_of_runtimes(lists, labels, c)
    takers = takers_of(designs, lists, labels)
    tree = nav_tree(designs, takers, c)

    BUILD.mkdir(parents=True, exist_ok=True)
    vendor()
    for stale in [*BUILD.glob("*.html"), *BUILD.glob("*.md")]:  # a page renamed or removed since the last run
        stale.unlink()
    bodies: dict[str, tuple[str, str]] = {}  # each page's title and body, for its Markdown
    written = 0

    pages: list[tuple[str, str, str]] = []  # (file, title, body), for the one page

    def write(file: str, title: str, crumb: str, page: tuple[str, list[tuple[str, str]]], tab: str) -> None:
        nonlocal written
        body, toc = page
        if file != ONE_PAGE:
            body = link_names(link_docs(body) if tab in SECTION_HOME else body, file, c, prose=tab in SECTION_HOME)
        if tab == "design":  # an option this page lists opens here; its "Read more" goes to its own page
            body = jump_in_place(body)
        if file != ONE_PAGE:
            body = unique_ids(body)
            bodies[file] = (title, body)
        if tab != "full" and file != "gallery.html" and not file.startswith("topic."):  # the full lists are too long to print, a topic's page repeats its designs' ledes, and the single page has no folder of pictures
            pages.append((file, title, body))
        (BUILD / file).write_text(layout(file, title, crumb, body, nav_html(file, tree), toc, tab), encoding="utf-8", newline="\n")
        written += 1

    for d in designs.values():
        file = page_file("design", d.name)
        write(file, f"design::{d.name}", crumb_html("design", where[file]), design_page(d, lists[d.name], (labels, meanings), where[file]), "design")
    for kind, recs in (("option", option_recs), ("spec", spec_recs)):
        for k, r in recs:
            file = page_file(kind, r.findtext("name") or "")
            write(file, r.findtext("name") or "", crumb_html(kind, where[file]), type_page(r, k, c, takers, designs, where[file]), kind)
    for n in runtimes:
        file = page_file("runtime", n)
        write(file, n, crumb_html("runtime", where[file]), runtime_page(n, c, designs, where[file]), "runtime")
    for title in BLOCKS:
        file = page_file("block", title)
        write(file, title, crumb_html("block", where[file]), block_page(title, c, where[file]), "block")
    write("index.html", "", "", landing(), "home")
    write("designs.html", "Topics", "", topics_index(), "design")
    for group, titles in TOPIC_GROUPS:
        if len(titles) > 1:
            write(group_file(group), group, '<a href="designs.html">Topics</a>', group_page(group, designs, c), "design")
    for t in tree:
        group = GROUP_OF[t.title]
        via = f' › <a href="{group_file(group)}">{esc(group)}</a>' if group != t.title else ""
        write(topic_file(t.title), t.title, f'<a href="designs.html">Topics</a>{via}', topic_page(t, designs, c), "design")
    headings: list[tuple[str, ...]] = []  # the href, the text, where it is, and what it says where that is more than its text
    for _, src, page in DOCS:
        title, body, toc = doc_page(src)
        if page in [p for _, _, p in DOCS[:START_DOCS]]:
            headings += [(page, title, "Docs")] + [(f"{page}#{id_}", plain_text(text), title) for id_, text in re.findall(r'<h[23] id="([^"]+)">(.*?)</h', body)]
        write(page, title, '<a href="index.html">Home</a>', (f'<h1 class="title">{esc(title)}</h1>' + body, toc), page)
    glance = glance_page(designs, takers, c)
    headings += [(GLANCE[2], GLANCE[0], "Full list")] + [(f"{GLANCE[2]}#{id_}", plain_text(text), GLANCE[0]) for id_, text in re.findall(r'<h2 id="([^"]+)">(.*?)</h', glance[0])]
    write(GLANCE[2], GLANCE[0], '<a href="index.html">Home</a>', glance, "full")
    errors, toc, refusals = errors_page(c)
    headings += [(ERRORS[2], ERRORS[0], "Full list")] + [(f"{ERRORS[2]}#{id_}", name, "Compile error" if id_.startswith("refused-") else "DesignStatus", said) for id_, name, said in refusals]
    write(ERRORS[2], ERRORS[0], '<a href="index.html">Home</a>', (errors, toc), "full")
    for file, title, page in full_lists(c):
        write(file, title, '<a href="index.html">Home</a>', page, "full")
    write(MATLAB_PAGE, "MATLAB® names", '<a href="index.html">Home</a>', matlab_page(c), "full")
    write("options.html", "Options", "", types_index("option", option_recs, c, takers), "option")
    write("specs.html", "Specs", "", types_index("spec", spec_recs, c, takers), "spec")
    order = ["index.html"] + [pg for _, _, pg in DOCS] + ["designs.html"] + [group_file(g) for g, ts in TOPIC_GROUPS if len(ts) > 1] + [page_file(k, n) for cat, _ in CATEGORIES["design"] for k in ("design", "runtime", "block") for n in in_topic(k, cat)]
    for kind in ("option", "spec"):
        order += [SECTION_HOME[kind]] + [page_file(kind, n) for _, ns in CATEGORIES[kind] for n in ns]
    rank = {f: i for i, f in enumerate(order)}
    write(ONE_PAGE, "All pages", "", one_page(sorted(pages, key=lambda pg: rank.get(pg[0], len(order)))), "")
    (BUILD / "search.js").write_text(search_data(tree, designs, c, option_recs, spec_recs, headings), encoding="utf-8", newline="\n")
    for old, new in REDIRECTS.items():
        if (BUILD / old).exists() or not (BUILD / new).exists():
            sys.exit(f"gen_site: REDIRECTS: {old} is a page again, or {new} is no page")
        (BUILD / old).write_text(redirect_page(new), encoding="utf-8", newline="\n")
    (BUILD / "404.html").write_text(NOT_FOUND, encoding="utf-8", newline="\n")
    urls = "".join(f"<url><loc>{SITE_URL}{'' if f == 'index.html' else f}</loc></url>\n" for f in sorted(p.name for p in BUILD.glob("*.html")) if f not in (ONE_PAGE, "404.html") and f not in REDIRECTS)
    (BUILD / "sitemap.xml").write_text(f'<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n{urls}</urlset>\n', encoding="utf-8", newline="\n")
    for f in ("style.css", "site.js", "icon.svg", "card.png"):
        shutil.copyfile(SITE / f, BUILD / f)
    write_for_assistants(bodies, tree, designs, c)
    copy_gallery()
    package(pages)
    check_links()
    check_takers()
    for w in WARNINGS:
        print(f"gen_site: warning: {w}", file=sys.stderr)
    print(f"gen_site: {written} pages in {BUILD.relative_to(ROOT).as_posix() if BUILD.is_relative_to(ROOT) else BUILD.as_posix()}/")
    return 1 if args.check and WARNINGS else 0


if __name__ == "__main__":
    sys.exit(main())
