# Flight simulator: a cabin on six legs

A cabin for one pilot stands on a Stewart platform, six legs of variable length. The pilot flies an aircraft by its sticks, and the cabin moves so that the pilot feels it. The aircraft speeds up for a quarter of a minute, and the cabin has 10 cm to do it in. Numbers match [`flight_simulator_controller.hpp`](flight_simulator_controller.hpp).

The SIL writes `plots/motion/flight_simulator_3d.html`, a 3D animation of a flight. Run it with `--live` to fly yourself, in a browser, with a gamepad or the keys: `flight_simulator_sil --live`, then open the address it prints.

Axes are x forward, y to the left, and z up, in the cabin and in the aircraft.

## What the pilot feels

A pilot does not feel a speed. What the inner ear and the seat give are turns, and the specific force: the acceleration of the head, and the push that holds it up against gravity. An accelerometer at the head reads the same. The flight model sends both, `Flight{.force, .rates}`, and the cueing turns them into a motion of the cabin. It is the classical washout of Reid and Nahon (1985), with two paths.

**Changes go through a washout.** Each of the three forces and the three rates is scaled, limited, and run through a filter that passes what is quick and lets what is steady die out:

```math
\frac{x(s)}{u(s)} = \frac{k\,s}{(s + \omega)^2 (s + p)}
```

For a force, $`k = 1`$: above $`\omega`$ the position is the acceleration integrated twice, as it is in the aircraft. For a rate, $`k = p`$, and the angle is the rate integrated once. A steady input leaves the position at 0, so the cabin always comes back to the middle. `washout` writes the filter with its position, its speed, and its acceleration as three outputs of one state-space model, sampled at 1 kHz by `discretize`. The three are then exactly each other's derivatives, and nothing is differenced.

**A steady push becomes a tilt.** A cabin tilted back by $`\theta`$ leans the pilot into the seat with $`g \sin\theta`$, which feels like a push forward. That holds for as long as the aircraft speeds up, and takes no room. It has to come slower than a pilot notices, 3° a second (`kTiltRate`). A `trajectory::JerkLimitedAxis` brings the angle there, within its angle, its rate, and its angular acceleration.

The cabin turns about the pilot's head, 0.95 m over the joints. About the joints, each turn would also push the head to the side.

## Why no stick reaches the ends of the legs

The legs are 0.9 to 1.7 m long, and no cue may ask for more. That is a property of the filters, and not of how the pilot flies. A filter whose answer to one tick's input is $`h_k`$ cannot put out more than

```math
|x| \le u_{max} \sum_k |h_k|
```

for any input within $`u_{max}`$, which is the limit in each `WashoutSpec`. It gives 99 mm forward and sideways and 69 mm up and down. With the tilt it gives 9.4° of roll and pitch, and it gives 4.2° of yaw. The SIL puts the cabin at 15,625 poses over that whole range, all six directions at their most together, and the legs go from 1.04 to 1.66 m.

## The legs

`StewartPlatform::inverse` takes the cabin's motion and gives each leg's length, speed, and acceleration in closed form. The forces that the motion takes come from Newton and Euler for the cabin as one body (`wrench`), a force $`F`$ and a moment $`M`$ about the platform's origin. The legs' Jacobian $`J`$ takes the cabin's speeds to the legs', so its transpose takes the legs' forces to the cabin's:

```math
J^\top f = \begin{bmatrix} F \\ M \end{bmatrix}
```

The firmware solves that on each tick, and adds the force for each leg's own rotor and screw.

`StewartPlatform::forward` finds the cabin from the legs' encoders, from where it was a tick ago, in four Newton steps at most.

## The law

One LQG corrects the six legs together. Its state is how far each leg is off its length, and the rate of that, and its model is the cabin at home as the legs feel it:

```math
M\,\ddot e = f_{law} + d, \qquad M = m_{leg} I + J^{-\top} M_{cabin} J^{-1}
```

The cabin is one body on six legs, so a force on one leg moves the other five, and $`M`$ says by how much. The `InputDisturbance` $`d`$ on each leg is what the model gets wrong: friction, a heavier pilot, and a seat slid forward. The filter estimates it from the encoders, and the law cancels it.

The law is designed at start-up, in `begin()`: with 18 states it is past the compilers' default limits. When it fails the rig stays on its brakes.

For a Cortex-M7, g++ 14 at `-O2` makes 230 kB of code of it, the law's design among it, and the simulator holds 5.4 kB of RAM. A tick takes 2 µs on a PC. It has not been timed on a microcontroller.

## Up and down

`start()` lifts the cabin from where the pilot climbs in, 0.45 m below home, by an S-curve planned at compile time. `stop()` gives the cue nothing more to follow, waits 4 s for it to wash out, and lowers the cabin.

## What the SIL checks

It integrates the cabin as one body with the legs' mass on it. The cabin is 30 kg heavier than the firmware's model and its mass sits elsewhere, each leg has 60 N of friction, and the encoders count in 5 µm.

- No cue takes a leg to its end, whatever the pilot does.
- Each leg stays within 1 mm of its length over the flight. It is 0.04 mm at most.
- The firmware finds the cabin from the legs to within 0.1 mm on every tick.
- No leg is asked for more than its 4 kN. The flight takes 1.2 kN at most.
- At take-off the aircraft's pilot feels 2.5 m/s² at first. The cabin's feels 0.3 m/s² of it in the first second, and 1.0 m/s² at the end, all of it from the tilt.

A share of 35 % is what 0.8 m of stroke leaves with that guarantee. Real simulators often use a half. To feel more, raise a `gain` or a `most`, and the SIL says whether the legs still have the room.

See Reid and Nahon, "Flight Simulation Motion-Base Drive Algorithms: Part 1" (UTIAS Report 296, 1985), for the washout, and Merlet, "Parallel Robots" (2006), for the platform.
