import std/strformat
import reverb_enclosure3d_lib

var box = ShoeboxEnclosure[float64](
  bMin: reverbVec3(0.0, 0.0, 0.0),
  bMax: reverbVec3(4.0, 3.0, 2.5),
)
for f in 0 ..< 6:
  box.faces[f] = makeUniformWallMat[float64](0.20, 0.30)

let met = computeShoeboxReverbMetrics(box, 1, [343.0], [413.0], [0.0])
var tank = initDiffuseReverbTank(1, [met.gammaDecay[0]], 0.001)
injectDiffuseEnergy(tank, 0, 100.0)
var ir = newSeq[float64](2000)
for k in 0 ..< 2000:
  ir[k] = stepDiffuseTankBin(tank, 0)
let sch = computeSchroederMetrics(ir, 0.001, 0)
echo fmt"Eyring RT60={met.rt60Eyring[0]:.4f}s Schroeder T20={sch.t20:.4f}s R2={sch.r2T20:.6f}"
