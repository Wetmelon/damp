Kinematics maps the joints of a machine to its tool, and back. Each machine is a design that checks its geometry, and a runtime that solves it: a geometry that cannot work is refused at compile time, not on the machine.

A serial arm of any number of joints is a table of Denavit–Hartenberg parameters: [`design::serial_arm`](design.serial_arm.html) takes your table, [`design::arm_spherical_wrist`](design.arm_spherical_wrist.html) builds a six-axis arm's, and [`design::scara_arm`](design.scara_arm.html) a SCARA's. [`SerialArm`](runtime.SerialArm.html) then gives the tool's pose, the Jacobian, and a numerical inverse, which starts from a seed that picks the branch. The parallel machines have closed forms: [`FiveBar`](runtime.FiveBar.html), [`RotaryDelta`](runtime.RotaryDelta.html), and [`LinearDelta`](runtime.LinearDelta.html), and so do gantries, CoreXY, and polar machines. [`StewartPlatform`](runtime.StewartPlatform.html) has a closed-form inverse and an iterative forward solve.

An inverse returns its values with a status, and tests false when the point is out of reach or outside the joints' limits. Test it before you command the joints.

[`design::serial_arm_pose`](design.serial_arm_pose.html) estimates an arm's joints from an IMU on each link, for a machine without joint encoders such as an excavator. The gyros carry the estimate between readings, and an encoder, a length sensor, or a position reading corrects its drift.

These headers are outside `control.hpp`: include the one you use, or `damp/motion_pack.hpp`. To plan a tool's move through an arm's inverse, see [Trajectories](topic.trajectories.html).
