# Motor pack (opt-in)

Models of electric motors, estimators of their angle and load, the currents that make a torque, and the current loops. Not pulled by
`control.hpp`: include `damp/motor_pack.hpp` for all of it, or the header you need.

```cpp
#include "damp/motor/pmsm.hpp"             // PMSMModel: surface, interior, and reluctance motors, MTPA, and field weakening
#include "damp/motor/induction_motor.hpp"  // InductionMotorModel, and its flux and torque currents
#include "damp/motor/dc_motor.hpp"         // DCMotorModel and SEPEXModel
#include "damp/motor/stepper.hpp"          // StepperModel, in its windings' coordinates
#include "damp/motor/mechanical_load.hpp"  // RigidLoad and TwoMassLoad, from the torque to the angle, and take_position
#include "damp/motor/flux_observer.hpp"    // design::flux_observer → FluxObserver: the angle and the speed without a sensor
#include "damp/motor/current_limits.hpp"   // DriveLimit, and what a battery leaves of the current
#include "damp/motor/foc.hpp"              // design::foc → FOController: the two current loops, and current_loop_pi for a single one
#include "damp/motor/commissioning.hpp"    // WindingTest, EncoderTest, and FluxTest: measure a motor on its own drive
#include "damp/motor/commutation.hpp"      // HallDecoder and six_step
#include "damp/motor/cogging.hpp"          // CoggingCalibration and its CoggingTable
#include "damp/power/modulation.hpp"       // ThreePhaseVSI: SVPWM / SPWM / DPWM → duties, in the power pack
```

A shaft's speed is in turns/s and its angle in turns, and the parameters are in SI.

Teaching demo: `examples/motor/foc/` (nameplate → FOC tick → host SIL plots), and `examples/motor/servo_drive/`, a whole drive.

The drive around these lands later.
