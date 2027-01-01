## Drawbar traction of a single track on sandy loam across a range of slip values.
import std/[math, strformat]
import track_terramechanics_lib

let soil = SoilParams[float64](kc: 5270, kPhi: 1_515_000, n: 0.7,
  c: 1720, phi: 29 * PI / 180, kShear: 0.025)
let law = shoeLawFromSoil(soil)
let length = 2.67
let width = 0.38
let load = 54_000.0
let pressure = trapezoidPressure(load, 0.0, length, width, 0.0)
let sinkage = bekkerTrackSinkage(soil, pressure, width)
let compaction = bekkerTrackCompaction(soil, pressure, width)
echo &"sinkage {sinkage * 1000:.2f} mm, compaction resistance {compaction:.1f} N"

for slip in [0.02, 0.05, 0.1, 0.2, 0.4]:
  var ring = initShoeRing(length, width, length / 40)
  let belt = 5.0
  let h = 1.0 / 240.0
  let u = -belt * slip
  for step in 0 ..< 240 * 2:
    for k in 0 ..< ring.n:
      ring.accumulateSlip(k, u, 0.0, h)
    ring.advanceBelt(belt, h, u, 0.0)
  var force = 0.0
  for k in 0 ..< ring.n:
    force += shoeStress(law, pressure, ring.jx[k], ring.jy[k]).tx * width * ring.pitch
  let reference = janosiHanamotoTraction(soil.c, soil.phi, soil.kShear, load, length * width, slip, length)
  echo &"slip {slip:.2f}: traction {force:.1f} N, reference {reference:.1f} N, drawbar {force - compaction:.1f} N"

# Continuous transport between fixed cells and implicit modal yaw damping.
var fixed = initShoeRing(length, width, length / 20)
var scratch = initFixedCellScratch(fixed)
var pressures = newSeq[float64](fixed.n)
var filtered = 0.0
var energyLoss = 0.0
var correction = 0.0
for k in 0 ..< fixed.n:
  pressures[k] = pressure
for step in 0 ..< 240:
  for k in 0 ..< fixed.n:
    fixed.accumulateSlip(k, -0.02, 0.01 * scratch.x[k], 1.0 / 240)
  let lost = fixed.advanceFixedCells(1.0, 1.0 / 240, law, pressures, scratch)
  energyLoss.addCompensatedTrackEnergy(correction, lost)
let rate = 0.2
let c = modalYawDamping(0.5, 1000.0, 1000.0, 2000.0)
var system = [[1.0 + c / 240.0 / 2000.0, 0.0, 0.0, -c * (rate - filtered)],
              [0.0, 1.0, 0.0, 0.0],
              [0.0, 0.0, 1.0, 0.0]]
let damping = solveYawSystem(system)
filtered.updateYawFilter(rate, 1.0 / 240, 0.5)
echo &"fixed-cell transport loss {energyLoss:.2f} J, yaw damping {damping[0]:.2f}, filtered rate {filtered:.5f}"
