## Example: Steep Wave Tracer Drift — Stokes-5 (positive Stokes drift) vs Gerstner (zero drift).
import std/[math, strutils]
import nim_physics

proc runTracer(useStokes: bool): tuple[driftVel, uStokesTheory: float64] =
  var w = initWorld[float64]()
  w.cfg.gravity = vec3(0.0, -9.81, 0.0)
  w.marineSystem = initMarineSystem[float64](waterY = 0.0, rho = 1025.0, g = 9.81, depth = 200.0)
  let H = 2.5
  let per = 7.0
  if useStokes:
    w.setStokes5Wave(height = H, period = per, dir = vec3(1.0, 0.0, 0.0))
  else:
    w.setGerstnerWave(height = H, period = per, dir = vec3(1.0, 0.0, 0.0))
  let radius = 0.25
  let vol = (4.0 / 3.0 * PI) * radius * radius * radius
  let mass = 1025.0 * vol
  let z0 = -5.0
  let xInit = if useStokes: w.marineSystem.steep.stokes5.wavelength * 0.25
              else: w.marineSystem.steep.gerstner.wavelength * 0.25
  var bd = defaultBodyDef[float64](
    sphereShape(radius), btDynamic,
    pos = vec3(xInit, z0, 0.0), rot = identityQuat[float64](), mass = mass
  )
  bd.linDamping = 0.0; bd.angDamping = 0.0
  let bh = w.createBody(bd)
  let mor = MorisonParams[float64](
    areaRef: PI * radius * radius, cdLin: 20.0, cdQuad: 0.0, cdAng: 0.0
  )
  discard w.marineSystem.attachMarineBody(
    bh, hullPartFromShape(sphereShape(radius)),
    useFroudeKrylov = false, useLongWaveDiffraction = false, morison = mor
  )
  let dt = 1.0 / 120.0
  let stepsPerPeriod = int(round(per * 120.0))
  for _ in 0 ..< 2 * stepsPerPeriod: w.step(dt)
  let xStart = w.bodyPos(bh).x
  var ySum = 0.0
  let totalSteps = 20 * stepsPerPeriod
  for _ in 0 ..< totalSteps:
    w.step(dt)
    ySum += w.bodyPos(bh).y
  let xEnd = w.bodyPos(bh).x
  let yMean = ySum / float64(totalSteps)
  let driftVel = (xEnd - xStart) / (20.0 * per)
  let omega = 2.0 * PI / per
  let k = omega * omega / 9.81
  let a = 0.5 * H
  let uTheory = omega * k * a * a * exp(2.0 * k * yMean)
  (driftVel, uTheory)

when isMainModule:
  let st = runTracer(true)
  let ge = runTracer(false)
  echo "=== Slice 60: Steep Wave Tracer Drift (H=2.5m, T=7.0s, z=-5.0m, 20 periods) ==="
  echo "Theoretical deep-water Stokes drift U_s = ", formatFloat(st.uStokesTheory, ffDecimal, 5), " m/s"
  echo "Stokes-5 tracer mean +x drift           = ", formatFloat(st.driftVel, ffDecimal, 5),
       " m/s  (ratio ", formatFloat(st.driftVel / st.uStokesTheory, ffDecimal, 3), " x U_s)"
  echo "Gerstner tracer mean +x drift           = ", formatFloat(ge.driftVel, ffDecimal, 5),
       " m/s  (|ratio| ", formatFloat(abs(ge.driftVel) / st.uStokesTheory, ffDecimal, 3), " x U_s)"
