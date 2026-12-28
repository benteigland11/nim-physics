## Example: KVLCC2 L7 model-scale 35 degree turning circle (Slice 58).
## A 6-DOF marine box hull carries an MMG hull model, one propeller and one
## slipstream rudder from universal-marine-propulsion3d-nim. Reports advance
## and tactical diameter in ship lengths for starboard and port turns.

import std/[math, strformat]
import nim_physics
import nim_physics/fields/propulsion
import cg/universal_marine_propulsion3d_nim/src/marine_propulsion3d_lib as mp

const
  L = 7.0
  B = 1.27
  Nabla = 3.27
  Rho = 1025.0
  H = 0.01

proc heading(w: PhysicsWorld[float64]; b: BodyHandle): float =
  let f = rotate(w.arena.sims[w.arena.denseIndex(b)].rot, vec3(1.0, 0.0, 0.0))
  arctan2(-f.z, f.x)

proc turn(sgn: float): tuple[ad, td: float] =
  var cfg = defaultSolverConfig[float64]()
  cfg.enableSleeping = false
  var w = initWorld[float64](cfg = cfg, initialBodyCap = 4)
  w.marineSystem = initMarineSystem[float64](waterY = 0.0, rho = Rho, g = 9.81, depth = 100.0)
  let height = 0.92
  let shape = boxShape(vec3(L / 2, height / 2, B / 2))
  let dEq = Nabla / (L * B)
  let mass = Rho * Nabla
  var bd = defaultBodyDef[float64](shape, btDynamic, pos = vec3(0.0, height / 2 - dEq, 0.0), mass = mass)
  bd.linDamping = 0.0
  bd.angDamping = 0.0
  let b = w.createBody(bd)
  let i = w.arena.denseIndex(b)
  let iz = mass * (0.25 * L) * (0.25 * L)
  w.arena.sims[i].invInertiaBody.y = 1.0 / iz
  let sf = dEq / height
  let mx = 0.022 * 0.5 * Rho * L * L * 0.46 / sf
  let my = 0.223 * 0.5 * Rho * L * L * 0.46 / sf
  let jz = 0.011 * 0.5 * Rho * L^4 * 0.46 / sf
  discard w.marineSystem.attachMarineBody(b, hullPartFromShape(shape),
    addedMass = diagonalAddedMass[float64](mx, 0.0, my, 0.0, jz, 0.0),
    hasAddedMass = true, useFroudeKrylov = false, useKirchhoffCoriolis = false)
  w.attachHullMmg(b, mp.kvlcc2L7Hull[float64](), vec3(1.0, 0.0, 0.0), vec3(0.0, 1.0, 0.0))
  let p = w.attachPropeller(b, vec3(-0.69 * L, 0.0, 0.0), vec3(1.0, 0.0, 0.0),
    0.216, 0.40, 0.220, -0.69, mp.kvlcc2L7PropellerCurve[float64]())
  let r = w.attachRudder(b, p, mp.kvlcc2L7Rudder[float64](), maxRate = 15.8 * PI / 180.0)
  w.setPropellerRps(p, 17.95)
  w.setRudderAngle(r, sgn * 35.0 * PI / 180.0)
  discard w.setBodyLinVel(b, vec3(1.179, 0.0, 0.0))
  var prev = heading(w, b)
  var psi = prev
  var pxPrev = 0.0
  var pzPrev = 0.0
  var gotAd = false
  for k in 0 ..< 60000:
    w.step(H)
    let cur = heading(w, b)
    var d = cur - prev
    while d > PI: d -= 2 * PI
    while d < -PI: d += 2 * PI
    let psiNew = psi + d
    let px = w.arena.sims[i].pos.x
    let pz = -w.arena.sims[i].pos.z
    if not gotAd and abs(psiNew) >= PI / 2 and abs(psi) < PI / 2:
      let f = (PI / 2 - abs(psi)) / (abs(psiNew) - abs(psi))
      result.ad = (pxPrev + f * (px - pxPrev)) / L
      gotAd = true
    if abs(psiNew) >= PI and abs(psi) < PI:
      let f = (PI - abs(psi)) / (abs(psiNew) - abs(psi))
      result.td = abs(pzPrev + f * (pz - pzPrev)) / L
      echo &"  t={(k + 1).float * H:.2f} s  thrust={w.propellerThrust(p):.2f} N  rudder={w.rudderAngle(r) * 180 / PI:.1f} deg  uR={w.rudderInflow(r):.3f} m/s"
      break
    prev = cur
    psi = psiNew
    pxPrev = px
    pzPrev = pz

echo "KVLCC2 L7 35 deg turning circle (MMG, 6-DOF marine body)"
let s = turn(1.0)
echo &"starboard +35 deg: AD/L = {s.ad:.4f}  TD/L = {s.td:.4f}   (3-DOF reference 2.5584 / 2.7022)"
let p = turn(-1.0)
echo &"port      -35 deg: AD/L = {p.ad:.4f}  TD/L = {p.td:.4f}   (3-DOF reference 2.4334 / 2.4605)"

proc finiteF(x: float): bool = x.classify notin {fcNan, fcInf, fcNegInf}

# --- Crash stop: approach speed, then reverse the shaft with a first-order lag ---
proc crashStop(): tuple[tStop, dist, maxJump, bollard: float; finite: bool] =
  var cfg = defaultSolverConfig[float64]()
  cfg.enableSleeping = false
  var w = initWorld[float64](cfg = cfg, initialBodyCap = 4)
  w.marineSystem = initMarineSystem[float64](waterY = 0.0, rho = Rho, g = 9.81, depth = 100.0)
  let height = 0.92
  let shape = boxShape(vec3(L / 2, height / 2, B / 2))
  let dEq = Nabla / (L * B)
  let mass = Rho * Nabla
  var bd = defaultBodyDef[float64](shape, btDynamic, pos = vec3(0.0, height / 2 - dEq, 0.0), mass = mass)
  bd.linDamping = 0.0
  bd.angDamping = 0.0
  let b = w.createBody(bd)
  let i = w.arena.denseIndex(b)
  w.arena.sims[i].invInertiaBody.y = 1.0 / (mass * (0.25 * L) * (0.25 * L))
  let sf = dEq / height
  let mx = 0.022 * 0.5 * Rho * L * L * 0.46 / sf
  let my = 0.223 * 0.5 * Rho * L * L * 0.46 / sf
  let jz = 0.011 * 0.5 * Rho * L^4 * 0.46 / sf
  discard w.marineSystem.attachMarineBody(b, hullPartFromShape(shape),
    addedMass = diagonalAddedMass[float64](mx, 0.0, my, 0.0, jz, 0.0),
    hasAddedMass = true, useFroudeKrylov = false, useKirchhoffCoriolis = false)
  w.attachHullMmg(b, mp.kvlcc2L7Hull[float64](), vec3(1.0, 0.0, 0.0), vec3(0.0, 1.0, 0.0))
  let tau = 5.0 / sqrt(320.0 / 7.0)   # 5 s full-scale shaft lag, Froude-scaled
  let p = w.attachPropeller(b, vec3(-0.69 * L, 0.0, 0.0), vec3(1.0, 0.0, 0.0),
    0.216, 0.40, 0.220, -0.69, mp.fourierCurve(mp.b4_70Coeffs[float64]()), shaftTau = tau)
  let r = w.attachRudder(b, p, mp.kvlcc2L7Rudder[float64](), maxRate = 15.8 * PI / 180.0)
  w.setPropellerRps(p, 17.95)
  discard w.setBodyLinVel(b, vec3(1.179, 0.0, 0.0))
  let hc = 0.0025
  for _ in 0 ..< 12000: w.step(hc)
  result.bollard = abs(mp.evalPropeller(mp.fourierCurve(mp.b4_70Coeffs[float64]()), 0.0, 17.95, 0.216, Rho).thrust)
  let x0 = w.arena.sims[i].pos.x
  w.setPropellerRps(p, -17.95)
  var prevT = w.propellerThrust(p)
  result.finite = true
  for k in 0 ..< 240000:
    w.step(hc)
    let th = w.propellerThrust(p)
    let ur = w.rudderInflow(r)
    let u = rotate(conj(w.arena.sims[i].rot), w.arena.states[i].linVel).x
    if not (finiteF(th) and finiteF(ur) and finiteF(u)): result.finite = false
    result.maxJump = max(result.maxJump, abs(th - prevT))
    prevT = th
    if u <= 0.0:
      result.tStop = float(k + 1) * hc
      result.dist = (w.arena.sims[i].pos.x - x0) / L
      break


echo "KVLCC2 L7 crash stop (shaft reversed +17.95 -> -17.95 rps, lagged shaft)"
let cs = crashStop()
echo &"  time to u <= 0: {cs.tStop:.2f} s   head reach: {cs.dist:.3f} L   max per-substep thrust change: {cs.maxJump:.4f} N ({cs.maxJump / cs.bollard * 100:.3f}% of bollard {cs.bollard:.3f} N)   finite={cs.finite}"
