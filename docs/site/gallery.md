# Gallery

These examples simulate a machine with the law or the filter that its firmware would run, and play the result in 3D. Open a picture to play it in your browser: drag to turn the view, and scroll to zoom. Each example has the code that you would flash.

<div class="gallery">

- [![An excavator driven by its sticks](gallery/excavator.webp)](https://wetmelon.github.io/damp/gallery/excavator_3d.html)

  **[An excavator driven by its sticks](https://wetmelon.github.io/damp/gallery/excavator_3d.html)**

  An IMU on each link tells the filter where the arm is, and two sticks drive the cylinders, which come to rest at their ends. The blue outline is the estimate, and the red one is what the gyros alone would say. [The example](../../examples/motion/excavator/)

- [![A flight simulator on six legs](gallery/flight_simulator.webp)](https://wetmelon.github.io/damp/gallery/flight_simulator_3d.html)

  **[A flight simulator on six legs](https://wetmelon.github.io/damp/gallery/flight_simulator_3d.html)**

  The cabin leans and moves so that the pilot feels the flight, and no stick can drive it past the stroke of its legs. One LQG moves the six legs together. [The example](../../examples/motion/flight_simulator/)

- [![A CoreXY printer on springy belts](gallery/corexy.webp)](https://wetmelon.github.io/damp/gallery/corexy_3d.html)

  **[A CoreXY printer on springy belts](https://wetmelon.github.io/damp/gallery/corexy_3d.html)**

  An LQG on each axis prints a vase while the belts stretch. The same printer on plain steppers is beside it, and the color of the print says how far the nozzle was off its path. [The example](../../examples/motion/corexy/)

- [![An arm that welds round two pipes](gallery/six_axis_arm.webp)](https://wetmelon.github.io/damp/gallery/six_axis_arm_3d.html)

  **[An arm that welds round two pipes](https://wetmelon.github.io/damp/gallery/six_axis_arm_3d.html)**

  The torch keeps its speed and its angle round the seam where two pipes meet. One LQG holds the six joints, with a payload that its model does not know. [The example](../../examples/motion/six_axis_arm/)

- [![An arm on a rail](gallery/arm_on_rail.webp)](https://wetmelon.github.io/damp/gallery/arm_on_rail_3d.html)

  **[An arm on a rail](https://wetmelon.github.io/damp/gallery/arm_on_rail_3d.html)**

  An arm with a rail under it has a joint to spare. In front the rail goes evenly and the arm does the waves, and behind it the rail follows the tool and takes longer over the same bead. [The example](../../examples/motion/arm_on_rail/)

- [![A crane's swinging load](gallery/gantry_crane.webp)](https://wetmelon.github.io/damp/gallery/gantry_crane_3d.html)

  **[A crane's swinging load](https://wetmelon.github.io/damp/gallery/gantry_crane_3d.html)**

  One move four ways while the crane hoists its load: two open-loop commands, an LQR on a planned path, and an MPC that gets only the target. [The example](../../examples/motion/gantry_crane/)

- [![A pendulum swung up and balanced](gallery/swing_up.webp)](https://wetmelon.github.io/damp/gallery/swing_up_3d.html)

  **[A pendulum swung up and balanced](https://wetmelon.github.io/damp/gallery/swing_up_3d.html)**

  One nonlinear MPC swings the pendulum up, balances it, and catches it after a blow. The orange line is its plan for the next second. [The example](../../examples/control/swing_up/)

</div>

Two of them also run live: build the example and start it with `--live`, and you drive the [excavator](../../examples/motion/excavator/) or fly the [flight simulator](../../examples/motion/flight_simulator/) from your browser, with a gamepad or the keys. The [examples](../../examples/README.md) have many more without an animation.
