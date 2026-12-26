import std/[strformat, math]
import ../src/marine_hydro3d_lib

proc main() =
  var env = initMarineEnv[float64](waterY = 0.0, rho = 1025.0, g = 9.81, depth = 40.0)
  addDirectionalJonswapSpectrum(env, hs = 1.5, tp = 7.0, gamma = 3.3, nFreq = 8, nDir = 4)
  var scratch: MarineScratch[float64]
  let hull = makeBoxHull[float64](3.0, 0.75, 1.5)
  let surf = evalWaveSurface(env, 0.0, 0.0, 0.5)
  let dPlane = marDot(surf.normal, marVec3(0.0, env.waterY + surf.eta, 0.0))
  let props = computeSubmergedProps(hull, marQuatIdentity[float64](), marVec3(0.0, -0.2, 0.0), surf.normal, dPlane, scratch)
  let fk = computeFroudeKrylovWrench(scratch.clipped, env, 0.5, marVec3(0.0, -0.2, 0.0))
  echo &"nWaves={env.nWaves} eta={surf.eta:.4f}m subVol={props.volume:.4f}m3 wpArea={props.wpArea:.4f}m2 fkY={fk.force.y:.2f}N"

main()
