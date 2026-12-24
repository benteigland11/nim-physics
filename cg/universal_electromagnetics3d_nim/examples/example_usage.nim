import std/strformat
import electromagnetics3d_lib

proc main() =
  let hPair = helmholtzPair(zeroEmVec3[float64](), emVec3(0.0, 0.0, 1.0), 0.25, 20.0)
  var bCenter = zeroEmVec3[float64]()
  for lp in hPair:
    let (b, _) = biotSavartCircularLoopAndJacobian(zeroEmVec3[float64](), lp.center, lp.axis, lp.radius, lp.current)
    bCenter = bCenter + b
  echo fmt"Helmholtz center Bz = {bCenter.z:.6e} T"

  let pair = dipolePairInteract(
    emVec3(-0.05, 0.0, 0.0), emVec3(1.5, 0.0, 0.0),
    emVec3(0.05, 0.0, 0.0), emVec3(1.5, 0.0, 0.0),
    softening = 0.005
  )
  echo fmt"Dipole snap force Fx(A) = {pair.forceOnA.x:.4f} N, U = {pair.potentialEnergy:.4f} J"

  let eddy = eddyThinSheetClosedForm(
    emVec3(0.0, 2.0, 0.0), 0.02, emVec3(25.0, 0.0, 0.0), emVec3(0.0, 1.0, 0.0), 13.72
  )
  echo fmt"Eddy thin-sheet drag = {eddy.force.x:.4f} N, lift = {eddy.force.y:.4f} N"

  var x = zeroEmVec3[float64]()
  var v = emVec3(1.0e5, 0.0, 0.0)
  for _ in 0 ..< 100:
    stepBoris(x, v, 1.75882001076e11, zeroEmVec3[float64](), emVec3(0.0, 0.0, 0.01), 1.0e-11)
  echo fmt"Boris final pos = ({x.x:.4e}, {x.y:.4e}, {x.z:.4e}) m"

main()
