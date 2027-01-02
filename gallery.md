# Gallery

These examples simulate a machine with the law or the filter that its firmware would run, and play the result in 3D. Open a picture to play it in your browser: drag to turn the view, and scroll to zoom. Each example has the code that you would flash.

- 

An excavator driven by its sticks

An IMU on each link tells the filter where the arm is, and two sticks drive the cylinders, which come to rest at their ends. The blue outline is the estimate, and the red one is what the gyros alone would say. The example

- 

A flight simulator on six legs

The cabin leans and moves so that the pilot feels the flight, and no stick can drive it past the stroke of its legs. One LQG moves the six legs together. The example

- 

A CoreXY printer on springy belts

An LQG on each axis prints a vase while the belts stretch. The same printer on plain steppers is beside it, and the color of the print says how far the nozzle was off its path. The example

- 

An arm that welds round two pipes

The torch keeps its speed and its angle round the seam where two pipes meet. One LQG holds the six joints, with a payload that its model does not know. The example

- 

An arm on a rail

An arm with a rail under it has a joint to spare. In front the rail goes evenly and the arm does the waves, and behind it the rail follows the tool and takes longer over the same bead. The example

- 

A crane's swinging load

One move four ways while the crane hoists its load: two open-loop commands, an LQR on a planned path, and an MPC that gets only the target. The example

- 

A pendulum swung up and balanced

One nonlinear MPC swings the pendulum up, balances it, and catches it after a blow. The orange line is its plan for the next second. The example

Two of them also run live: build the example and start it with `--live`, and you drive the excavator or fly the flight simulator from your browser, with a gamepad or the keys. The examples have many more without an animation.
