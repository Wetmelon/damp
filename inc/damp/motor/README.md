# Motor pack (opt-in)

Models of electric motors, the currents that make a torque, and the current loop. Not pulled by
`control.hpp`: include what you need.

```cpp
#include "damp/motor/pmsm.hpp"             // PMSMModel: surface, interior, and reluctance motors, MTPA, and field weakening
#include "damp/motor/induction_motor.hpp"  // InductionMotorModel, and its flux and torque currents
#include "damp/motor/dc_motor.hpp"         // DCMotorModel and SEPEXModel
#include "damp/motor/stepper.hpp"          // StepperModel, in its windings' coordinates
#include "damp/motor/mechanical_load.hpp"  // RigidLoad and TwoMassLoad, from the torque to the angle
#include "damp/motor/current_limits.hpp"   // DriveLimit, and what a battery leaves of the current
#include "damp/motor/foc.hpp"              // current_loop_pi (design::pid) → FOController → clamped Vdq
#include "damp/motor/commutation.hpp"      // HallDecoder and six_step
#include "damp/motor/cogging.hpp"          // CoggingCalibration and its CoggingTable
#include "damp/power/modulation.hpp"       // ThreePhaseVSI: SVPWM / SPWM / DPWM → duties, in the power pack
```

A shaft's speed is in turns/s and its angle in turns, and the parameters are in SI.

Teaching demo: `examples/motor/foc/` (nameplate → FOC tick → host SIL plots).

The estimators and the drive around these land later.
