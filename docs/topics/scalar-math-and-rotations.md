`damp::sin`, `damp::sqrt`, and the rest run at compile time in a design, and at run time through the math backend your profile picks: `std::` by default, or Damp's own kernels, or a target's ([Configuration](configuration.html#math-backends)). Their domain guards are the same on both paths.

The scalar functions, the rotations, and the three-phase transforms take angles in radians. An angle a tick integrates from a speed is held in turns on an integer count instead, `TurnPhase` within one turn or `MultiTurn` across many, which does not lose resolution as it grows; `sincos_turns` reads it.

A `DCM` or a `Quaternion` (Hamilton product) is an active rotation, from the body frame to its parent, and `Euler` holds angles in an intrinsic order, `EulerZYX` for yaw, pitch, and roll. `clarke_transform` takes three phases to αβ and `park_transform` αβ to dq, each with its inverse, amplitude-invariant by default.
