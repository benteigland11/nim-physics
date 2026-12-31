## Engage a friction clutch between a spinning rotor and a geared load; compare heat with
## the analytic loss of relative kinetic energy.
import std/[strformat]
import drivetrain_lib

let rotorInertia = 0.2
let loadInertia = 1.2
let ratio = 6.0
var rotor = 300.0
var loadLeft = 0.0
var loadRight = 0.0
let h = 1.0 / 240.0
let capacity = 250.0
let compliance = 1.0 / rotorInertia + 2.0 * ratio * ratio / loadInertia
var heat = 0.0
var time = 0.0

while time < 0.5:
  let slip = rotor - ratio * (loadLeft + loadRight)
  let solved = solveKarnopp(slip, h * compliance, capacity)
  let nextRotor = rotor - h / rotorInertia * solved.tau
  let nextLeft = loadLeft + h / loadInertia * ratio * solved.tau
  let nextRight = loadRight + h / loadInertia * ratio * solved.tau
  heat += clutchHeatStep(h, solved.tau, (rotor + nextRotor) / 2.0,
    ratio * ((loadLeft + nextLeft) / 2.0 + (loadRight + nextRight) / 2.0))
  rotor = nextRotor
  loadLeft = nextLeft
  loadRight = nextRight
  time += h

let analytic = 300.0 * 300.0 / (2.0 * compliance)
echo &"clutch heat {heat:.6f} J, analytic {analytic:.6f} J"
echo &"final slip {rotor - ratio * (loadLeft + loadRight):.6f} rad/s"
