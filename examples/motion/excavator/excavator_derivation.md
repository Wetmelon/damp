# Mini excavator: an arm's pose from its IMUs, and its sticks

A 3.5 t mini excavator has no encoders in its arm and no sensors in its cylinders, as both would have to live in mud. It has an IMU on each link instead. The firmware estimates the joints from them, and uses the estimate to bring each cylinder to rest at the end of its stroke. Numbers match [`excavator_controller.hpp`](excavator_controller.hpp). The proportions are a fit for teaching, and not those of one machine.

The SIL plays a dig and writes `plots/motion/excavator_3d.html`. With `--live` it serves the same machine at `http://127.0.0.1:8766`, and you drive it with a gamepad or the keyboard.

## The machine

| Joint | Link | Range | Moved by |
| ----- | ---- | ----- | -------- |
| Swing | 0.45 m from the swing's axis to the boom's foot, 0.95 m up | All the way round | A motor, up to 0.9 rad/s |
| Boom | 2.55 m | −0.76 to 1.15 rad | A cylinder, up to 0.16 m/s |
| Dipper | 1.45 m | −2.45 to −0.45 rad | A cylinder, up to 0.22 m/s |
| Bucket | 0.82 m, to the teeth | −2.25 to 0.45 rad | A cylinder, up to 0.26 m/s |

"Dipper" is the link that many call the stick. Here a stick is always the operator's.

## From strokes to joints

The boom's cylinder, its pin on the house, and its pin on the boom make a triangle with the boom's foot. Two of its sides are fixed, $`a`$ and $`b`$, and the third is the stroke $`\lambda`$. The corner at the foot is

```math
\varphi = \arccos\frac{a^2 + b^2 - \lambda^2}{2ab}
```

and the joint is $`\varphi`$ and the two pins' fixed angles. The dipper's cylinder makes the same triangle on the other side.

The bucket turns further than one triangle can. Its cylinder pushes a rocker that is pinned to the dipper, and a link from the rocker's end turns the bucket: a four-bar. The stroke gives the rocker's angle by one triangle. The distance from the rocker's end to the bucket's pin is then known, and a second triangle, with the link and the bucket's ear, gives the joint.

`strokes_at` and `joints_at` do this in closed form, one way and the other. The firmware needs the first: the strokes from the estimated joints. The SIL's machine moves its strokes and needs the second, and the 3D scene draws the cylinders between the same pins.

## The estimate

`design::serial_arm_pose` designs the filter. Each joint's rate is the difference of its two links' gyros, and the filter integrates it. A gyro's bias of a few mrad/s then turns a joint away by some ten degrees a minute, so each joint needs something absolute:

- the swing has an encoder;
- the arm's accelerometers are levels. Each shows which way is up in its link, and the difference between two links is the joint between them.

An accelerometer also feels the arm move. When the house swings at full speed, the teeth are thrown outward at 3.5 m/s², and a level there is 20° off. So the firmware computes what each accelerometer should read on an arm at the estimate that moves as the gyros say. Where the measured $`a`$ and that expectation $`e`$ differ by an angle in the arm's plane, the link is off by that angle:

```math
\delta = \frac{a_x e_y - a_y e_x}{g^2}
```

The joint's reading is its estimate plus the $`\delta`$ of its link less the $`\delta`$ of the link before. This goes into `update_joint` with a variance that lets the joint follow it in under a second.

Two choices matter here:

- $`\delta`$ is the sine of the angle and not an `atan2`. The expected reading differentiates the gyros, so it has a few m/s² of noise, and the `atan2` of a reading that noisy is off by degrees on average. The product above is linear in each of the two readings, so its error averages to zero.
- The positions that the expectation differentiates go back from the estimate by the gyros' rates alone. Taken from the filter's last estimates, they would contain its corrections, and the loop would feed itself.

On a slope every link leans alike, the house too, so the lean drops out of each difference. The pose is then that of the arm from the tracks. To have it from the horizon, for the depth of a trench, add a `design::LinkAttitude` to the design.

## The sticks

Both sticks go through a dead zone and a soft curve. ISO and SAE are the two usual patterns, and differ in which stick moves the boom:

| Stick | ISO | SAE |
| ----- | --- | --- |
| Left, sideways | Swing | Swing |
| Left, forward and back | Dipper out and in | Boom down and up |
| Right, sideways | Bucket curls to the left, and opens to the right | The same |
| Right, forward and back | Boom down and up | Dipper out and in |

Each speed then goes through a `JerkLimitedAxis`, so that the machine does not jolt when a stick does.

## At the end of a stroke

A cylinder that runs into its end at full speed shakes the machine. So its speed may be no more than $`k = 2\ \mathrm{s^{-1}}`$ (`kCushion`) times the stroke that is left, from the estimate. The speed asked for shrinks with the distance, and the cylinder comes to rest at the end however long the stick is held.

It follows that command late, by $`T`$: the axis's 1/15 s, and the 0.05 s of the valves. The stroke that is left then obeys $`T\ddot s + \dot s + k s = 0`$, which does not pass zero when $`4kT \le 1`$. Here it is 0.93.

The estimate decides where the end is, so its error is left over there: 0.5° at the bucket is 1 to 2 mm of stroke.

## What the SIL checks

Its machine has what the firmware does not know: a bias of about 4 mrad/s in each gyro and of 0.05 m/s² in each accelerometer, noise on both, and valves that lag. The cylinders have hard ends. An operator, which is a proportional law on the true joints, digs under the tracks, curls, lifts, swings, dumps, and comes back in 23 s.

- The filter keeps each joint of the arm within 1° and the teeth within 50 mm. They are 0.65° and 26 mm at the worst. The gyros alone end 0.6 m off.
- The bucket's cylinder goes to both ends with the stick held over, and never meets one at 10 mm/s or more.
- The speeds keep the limits of speed and acceleration.
- In each pattern, each stick moves the joint that it should, that way, and nothing else.

The ground does not push back: a bucket in the live machine goes through it. Nor is there a load on the cylinders or a pump to share between them.
