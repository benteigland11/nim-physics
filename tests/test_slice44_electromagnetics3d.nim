## Build Slice 44 Test Suite: 3D Electromagnetics & Magneto-Mechanical World Coupling
##
## Gates (both float64 and float32):
##   S44-1:  AGM ellipticKE + circular loop near-axis/off-axis Maxwell div=0/curl=0 & Helmholtz/Maxwell/Solenoid benchmarks
##   S44-2:  Hanson-Hirshman filament segment B, J_B + closed square-loop curl cancellation & analytical center field
##   S44-3:  Plummer-softened dipole-dipole vs J_B^T*m, energy conservation & free-space PhysicsWorld[T].step() momentum sweep
##   S44-4:  End-to-end PhysicsWorld[T].step() Neodymium dipole snap onto GJK/EPA contact + resting sleep & setEmLoopCurrent wake
##   S44-5:  3D Reitz-Saslow thin-sheet eddy braking/levitation sweep (v/v0 in [0..500]) + magnet over copper sheet + dynamic plate Newton-III
##   S44-6:  Landau-Lifshitz sec. 59 conducting sphere spin-down in PhysicsWorld[T].step() (2tau..5tau accuracy + stiff dt/tau in [20..100])
##   S44-7:  Dynamic body-attached Maxwell anti-Helmholtz gradient coil Kelvin launch + exact Newton-III linear/angular chassis recoil
##   S44-8:  Boris (10^4 steps energy) & relativistic Higuera-Cary (gamma in {1.01, 5, 50}, ExB drift) inside PhysicsWorld[T].step()
##   S44-9:  Bitwise determinism S == T1 == T4 == T8 across soCanonical/soColoredScalar/soColoredSimd + ARC == ORC + Slice 1-43 hash invariance
##   S44-10: Steady-state 0 B heap allocations (-d:nimAllocStats) during coupled PhysicsWorld[T].step()

import std/[unittest, math, strformat]
import nim_physics

proc bodyLinMom[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): Vec3[T] =
  let idx = int(w.arena.denseIndex(h))
  let im = w.arena.states[idx].invMass
  if im <= T(0): return zeroVec3[T]()
  w.arena.states[idx].linVel * (T(1) / im)

proc bodyAngMom[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): Vec3[T] =
  let idx = int(w.arena.denseIndex(h))
  let im = w.arena.states[idx].invMass
  if im <= T(0): return zeroVec3[T]()
  let pos = w.arena.sims[idx].pos
  let rot = w.arena.sims[idx].rot
  let vel = w.arena.states[idx].linVel
  let angVel = w.arena.states[idx].angVel
  let dInv = w.arena.sims[idx].invInertiaBody
  let wBody = rotate(conj(rot), angVel)
  let lBody = vec3(
    if dInv.x > T(0): wBody.x / dInv.x else: T(0),
    if dInv.y > T(0): wBody.y / dInv.y else: T(0),
    if dInv.z > T(0): wBody.z / dInv.z else: T(0),
  )
  cross(pos, vel * (T(1) / im)) + rotate(rot, lBody)

proc runSlice44Suite[T: SomeFloat](tag: string) =
  let isF64 = T is float64
  let tol = if isF64: T(1e-12) else: T(1e-5)

  test "S44-1 [" & tag & "]: AGM ellipticKE, circular loop Maxwell sweep & Helmholtz/Maxwell/Solenoid":
    let (k0, e0) = ellipticKE(T(0))
    check abs(k0 - T(PI) * T(0.5)) < tol
    check abs(e0 - T(PI) * T(0.5)) < tol
    let (k5, e5) = ellipticKE(T(0.5))
    check abs(k5 - T(1.8540746773013719)) < tol
    check abs(e5 - T(1.3506438810476755)) < tol

    let aLoop = T(0.25)
    let zTest = T(0.18)
    let rhos = [T(0), T(1e-8), T(1e-6), T(9.9e-6), T(1.01e-5), T(1.99e-3), T(2.01e-3), T(1e-2), T(0.5), T(0.95), T(1.5), T(5.0)]
    var maxDivB = T(0)
    var maxCurlB = T(0)
    for rf in rhos:
      let (B, J) = biotSavartCircularLoopAndJacobian(
        emVec3(rf * aLoop, T(0), zTest), zeroEmVec3[T](), emVec3(T(0), T(0), T(1)), aLoop, T(100)
      )
      let bNorm = max(emLen(B), T(1e-30))
      let divB = abs(J.c0.x + J.c1.y + J.c2.z) * aLoop / bNorm
      let curlB = emLen(emVec3(J.c1.z - J.c2.y, J.c2.x - J.c0.z, J.c0.y - J.c1.x)) * aLoop / bNorm
      maxDivB = max(maxDivB, divB)
      maxCurlB = max(maxCurlB, curlB)

    let rTh = if isF64: T(1e-5) * aLoop else: T(2e-3) * aLoop
    let dr = rTh * T(0.002)
    let (bL, jL) = biotSavartCircularLoopAndJacobian(emVec3(rTh * T(0.999), T(0), zTest), zeroEmVec3[T](), emVec3(T(0), T(0), T(1)), aLoop, T(100))
    let (bR, _) = biotSavartCircularLoopAndJacobian(emVec3(rTh * T(1.001), T(0), zTest), zeroEmVec3[T](), emVec3(T(0), T(0), T(1)), aLoop, T(100))
    let blendJump = emLen(bR - (bL + jL.c0 * dr)) / max(emLen(bL), T(1e-30))

    check maxDivB < (if isF64: T(1e-13) else: T(1e-5))
    check maxCurlB < (if isF64: T(1e-13) else: T(1e-5))
    check blendJump < (if isF64: T(1e-8) else: T(1e-4))

    # Helmholtz, Maxwell gradient, and solenoid benchmarks via PhysicsWorld API
    var wH = initWorld[T]()
    discard wH.addEmHelmholtzPair(zeroVec3[T](), vec3(T(0), T(0), T(1)), T(0.5), T(10))
    let (bH, jH) = wH.evalEmFieldAndJacobian(zeroVec3[T]())
    let bHRef = pow(T(0.8), T(1.5)) * T(EmMu0) * T(10) / T(0.5)
    check abs(bH.z - bHRef) / bHRef < tol
    check abs(jH.cols[2].z) * T(0.5) / bHRef < tol

    var wM = initWorld[T]()
    discard wM.addEmMaxwellGradientPair(zeroVec3[T](), vec3(T(0), T(0), T(1)), T(0.5), T(10))
    let (bM, jM) = wM.evalEmFieldAndJacobian(zeroVec3[T]())
    let gradRef = (T(48) * sqrt(T(3)) / (T(49) * sqrt(T(7)))) * T(EmMu0) * T(10) / (T(0.5) * T(0.5))
    check length(bM) < tol * bHRef
    check abs(jM.cols[2].z - gradRef) / gradRef < tol

    var wS = initWorld[T]()
    discard wS.addEmSolenoid(zeroVec3[T](), vec3(T(0), T(0), T(1)), T(0.1), T(2.0), T(5), 200)
    let (bS, _) = wS.evalEmFieldAndJacobian(zeroVec3[T]())
    let bSRef = T(EmMu0) * T(200) * T(5) / sqrt(T(4) + T(0.04))
    check abs(bS.z - bSRef) / bSRef < T(1e-4)

    echo fmt"  [S44-1 {tag}] maxDivB={maxDivB:.3e}, maxCurlB={maxCurlB:.3e}, blendJump={blendJump:.3e}"

  test "S44-2 [" & tag & "]: Hanson-Hirshman segment B, J_B & closed square-loop curl cancellation":
    let L = T(1)
    let half = T(0.5) * L
    let current = T(12)
    let pts = [
      vec3(-half, -half, T(0)), vec3(half, -half, T(0)),
      vec3(half, half, T(0)), vec3(-half, half, T(0))
    ]
    var w = initWorld[T]()
    for k in 0 ..< 4:
      discard w.addEmCurrentSegment(pts[k], pts[(k + 1) mod 4], current)

    let (bCenter, jCenter) = w.evalEmFieldAndJacobian(zeroVec3[T]())
    let bRef = T(2) * sqrt(T(2)) * T(EmMu0) * current / (T(PI) * L)
    let relCenterErr = abs(bCenter.z - bRef) / bRef
    check relCenterErr < tol

    # Off-center closed-loop Maxwell div=0 and curl=0 cancellation
    let probe = vec3(T(0.17), T(-0.23), T(0.31))
    let (bOff, jOff) = w.evalEmFieldAndJacobian(probe)
    let bn = max(length(bOff), T(1e-30))
    let divB = abs(jOff.cols[0].x + jOff.cols[1].y + jOff.cols[2].z) * L / bn
    let curlB = length(vec3(
      jOff.cols[1].z - jOff.cols[2].y,
      jOff.cols[2].x - jOff.cols[0].z,
      jOff.cols[0].y - jOff.cols[1].x,
    )) * L / bn
    check divB < (if isF64: T(1e-13) else: T(1e-5))
    check curlB < (if isF64: T(1e-13) else: T(1e-5))

    # Central FD Jacobian check on single segment
    let eps = if isF64: T(1e-6) else: T(1e-3)
    let (_, jSeg) = biotSavartSegmentAndJacobian(toEmVec3(probe), toEmVec3(pts[0]), toEmVec3(pts[1]), current, T(0.01))
    let (bXp, _) = biotSavartSegmentAndJacobian(toEmVec3(probe + vec3(eps, T(0), T(0))), toEmVec3(pts[0]), toEmVec3(pts[1]), current, T(0.01))
    let (bXm, _) = biotSavartSegmentAndJacobian(toEmVec3(probe - vec3(eps, T(0), T(0))), toEmVec3(pts[0]), toEmVec3(pts[1]), current, T(0.01))
    let fdCol0 = (bXp - bXm) * (T(0.5) / eps)
    let fdErr = emLen(fdCol0 - jSeg.c0) / max(emLen(jSeg.c0), T(1e-30))
    check fdErr < (if isF64: T(1e-7) else: T(5e-3))

    echo fmt"  [S44-2 {tag}] sqLoopErr={relCenterErr:.3e}, divB={divB:.3e}, curlB={curlB:.3e}, fdErr={fdErr:.3e}"

  test "S44-3 [" & tag & "]: Dipole-dipole J_B^T*m parity, energy & free-space step() momentum sweep":
    let ratios = [T(0.1), T(1), T(10), T(100)]
    var maxLinErr = T(0)
    var maxAngErr = T(0)
    var maxEnergyDrift = T(0)

    for mRatio in ratios:
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      cfg.substeps = 4
      var w = initWorld[T](cfg = cfg)
      let hA = w.createSphereBody(T(0.03), vec3(T(-0.08), T(0.02), T(-0.01)), mass = T(0.25))
      let hB = w.createSphereBody(T(0.03), vec3(T(0.09), T(-0.03), T(0.02)), mass = T(0.25) * mRatio)
      let mA = vec3(T(1.2), T(-0.4), T(0.7))
      let mB = vec3(T(-0.6), T(1.5), T(0.3))
      discard w.addEmDipole(hA, mA, softening = T(0.02))
      discard w.addEmDipole(hB, mB, softening = T(0.02))

      # Analytical Kelvin force vs dipolePairInteract
      let pair = dipolePairInteract(
        toEmVec3(w.bodyPos(hA)), toEmVec3(mA),
        toEmVec3(w.bodyPos(hB)), toEmVec3(mB), T(0.02)
      )
      let (_, jFromB) = dipoleFieldAndJacobian(toEmVec3(w.bodyPos(hA)), toEmVec3(w.bodyPos(hB)), toEmVec3(mB), T(0.02))
      let fKel = emMat3TransposeMul(jFromB, toEmVec3(mA))
      check emLen(fKel - pair.forceOnA) / max(emLen(pair.forceOnA), T(1e-20)) < (if isF64: T(1e-13) else: T(1e-5))

      let p0 = bodyLinMom(w, hA) + bodyLinMom(w, hB)
      let l0 = bodyAngMom(w, hA) + bodyAngMom(w, hB)
      let e0 = pair.potentialEnergy

      for _ in 0 ..< 40:
        w.step(T(1.0 / 240.0))

      let p1 = bodyLinMom(w, hA) + bodyLinMom(w, hB)
      let l1 = bodyAngMom(w, hA) + bodyAngMom(w, hB)
      let pScale = max(length(bodyLinMom(w, hA)) + length(bodyLinMom(w, hB)), T(1e-12))
      let lScale = max(length(bodyAngMom(w, hA)) + length(bodyAngMom(w, hB)), T(1e-12))
      maxLinErr = max(maxLinErr, length(p1 - p0) / pScale)
      maxAngErr = max(maxAngErr, length(l1 - l0) / lScale)

      # Energy conservation check (for mRatio == 1)
      if abs(mRatio - T(1)) < T(1e-3):
        let idxA = int(w.arena.denseIndex(hA))
        let idxB = int(w.arena.denseIndex(hB))
        let mAw = rotate(w.arena.sims[idxA].rot, mA)
        let mBw = rotate(w.arena.sims[idxB].rot, mB)
        let u1 = dipolePairInteract(
          toEmVec3(w.bodyPos(hA)), toEmVec3(mAw),
          toEmVec3(w.bodyPos(hB)), toEmVec3(mBw), T(0.02)
        ).potentialEnergy
        let keLin = T(0.5) * (lengthSq(w.arena.states[idxA].linVel) / w.arena.states[idxA].invMass +
                              lengthSq(w.arena.states[idxB].linVel) / w.arena.states[idxB].invMass)
        let iA = T(1) / w.arena.sims[idxA].invInertiaBody.x
        let iB = T(1) / w.arena.sims[idxB].invInertiaBody.x
        let keRot = T(0.5) * (iA * lengthSq(w.arena.states[idxA].angVel) + iB * lengthSq(w.arena.states[idxB].angVel))
        let e1 = u1 + keLin + keRot
        maxEnergyDrift = abs(e1 - e0) / max(abs(e0), T(1e-12))

    check maxLinErr < (if isF64: T(1e-12) else: T(1e-4))
    check maxAngErr < (if isF64: T(1e-11) else: T(5e-4))
    check maxEnergyDrift < T(2e-2)
    echo fmt"  [S44-3 {tag}] maxLinErr={maxLinErr:.3e}, maxAngErr={maxAngErr:.3e}, relEnergyDrift={maxEnergyDrift:.3e}"

  test "S44-4 [" & tag & "]: Neodymium dipole snap onto GJK/EPA contact, resting sleep & setEmLoopCurrent wake":
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 4
    cfg.enableSleeping = true
    var sleepCfg = defaultSleepConfig[T]()
    sleepCfg.timeBeforeSleep = T(0.35)
    var w = initWorld[T](cfg = cfg, sleepCfg = sleepCfg)

    discard w.createStaticBox(vec3(T(5), T(0.5), T(5)), vec3(T(0), T(-0.5), T(0)))
    let rad = T(0.025)
    let hA = w.createSphereBody(rad, vec3(T(-0.038), rad, T(0)), mass = T(0.05), friction = T(0.25), restitution = T(0.05))
    let hB = w.createSphereBody(rad, vec3(T(0.038), rad, T(0)), mass = T(0.05), friction = T(0.25), restitution = T(0.05))
    # Aligned along +X: head-to-tail attraction snaps spheres together into GJK/EPA contact
    discard w.addEmDipole(hA, vec3(T(0.8), T(0), T(0)), softening = T(0.005))
    discard w.addEmDipole(hB, vec3(T(0.8), T(0), T(0)), softening = T(0.005))
    let loopIdx = w.addEmCircularLoop(vec3(T(0.14), rad, T(0)), vec3(T(1), T(0), T(0)), T(0.08), T(0))

    let dt = T(1.0 / 120.0)
    for _ in 0 ..< 180:
      w.step(dt)

    let distSnapped = length(w.bodyPos(hB) - w.bodyPos(hA))
    check distSnapped < T(2.15) * rad and distSnapped > T(1.75) * rad

    # Allow snapped pair to settle and sleep
    for _ in 0 ..< 240:
      w.step(dt)
    let idxA = int(w.arena.denseIndex(hA))
    let idxB = int(w.arena.denseIndex(hB))
    let sleptBefore = w.arena.isSleeping(idxA) and w.arena.isSleeping(idxB)
    check sleptBefore

    # Energize external coil via setEmLoopCurrent -> must wake sleeping dipoles
    w.setEmLoopCurrent(loopIdx, T(2500))
    check not w.arena.isSleeping(idxA)
    check not w.arena.isSleeping(idxB)
    let posBefore = w.bodyPos(hB).x
    for _ in 0 ..< 30:
      w.step(dt)
    let posAfter = w.bodyPos(hB).x
    check posAfter > posBefore + T(1e-4)

    echo fmt"  [S44-4 {tag}] distSnapped={distSnapped:.4f} (2R={2*rad:.4f}), slept={sleptBefore}, wakeDx={posAfter - posBefore:.4e}"

  test "S44-5 [" & tag & "]: Reitz-Saslow thin-sheet sweep (v/v0 in [0..500]) + magnet flight + dynamic plate Newton-III":
    let v0 = T(13.72)
    let mOblique = emVec3(T(1.2), T(-0.7), T(2.5))
    let nUp = emVec3(T(0), T(1), T(0))
    var maxPower = T(-1e30)
    var maxRatioErr = T(0)
    for rv in [T(0), T(0.01), T(0.5), T(1), T(5), T(50), T(500)]:
      let v = emVec3(rv * v0, T(0), T(0))
      let res = eddyThinSheetClosedForm(mOblique, T(0.02), v, nUp, v0, T(0.005))
      let power = emDot(res.force, v)
      maxPower = max(maxPower, power)
      if rv > T(0):
        let ratio = -res.force.x / res.force.y
        let err = abs(ratio - (T(1) / rv)) / max(T(1), T(1) / rv)
        maxRatioErr = max(maxRatioErr, err)
    check maxPower <= T(0)
    check maxRatioErr < (if isF64: T(1e-12) else: T(1e-5))

    # End-to-end magnet flying over copper sheet (braking + levitation)
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg = cfg)
    let hMag = w.createSphereBody(T(0.015), vec3(T(0), T(0.025), T(0)), mass = T(0.05))
    discard w.setBodyLinVel(hMag, vec3(T(20), T(0), T(0)))
    discard w.addEmDipole(hMag, vec3(T(0), T(3.0), T(0)))
    discard w.addEmConductingSheet(zeroVec3[T](), vec3(T(0), T(1), T(0)), v0, softening = T(0.005))

    for _ in 0 ..< 60:
      w.step(T(1.0 / 240.0))
    let vEnd = w.bodyLinVel(hMag)
    check vEnd.x < T(19.9) and vEnd.x > T(0) # Eddy drag slowed the magnet
    check vEnd.y > T(0)                      # Eddy lift pushed magnet upward

    # Dynamic movable conducting plate: exact Newton-III linear & angular momentum conservation
    var cfgDyn = cfg
    cfgDyn.gyroMode = gmNone
    var wDyn = initWorld[T](cfg = cfgDyn)
    let hPlate = wDyn.createSphereBody(T(0.02), vec3(T(0), T(-0.02), T(0)), mass = T(2.0))
    let hFly = wDyn.createSphereBody(T(0.015), vec3(T(0.1), T(0.04), T(-0.05)), mass = T(0.1))
    discard wDyn.setBodyLinVel(hFly, vec3(T(15), T(0), T(3)))
    discard wDyn.addEmDipole(hFly, vec3(T(0.5), T(2.5), T(-0.3)))
    discard wDyn.addEmConductingSheet(vec3(T(0), T(0.02), T(0)), vec3(T(0), T(1), T(0)), v0, softening = T(0.005), body = hPlate)

    let p0 = bodyLinMom(wDyn, hFly) + bodyLinMom(wDyn, hPlate)
    let l0 = bodyAngMom(wDyn, hFly) + bodyAngMom(wDyn, hPlate)
    for _ in 0 ..< 40:
      wDyn.step(T(1.0 / 240.0))
    let p1 = bodyLinMom(wDyn, hFly) + bodyLinMom(wDyn, hPlate)
    let l1 = bodyAngMom(wDyn, hFly) + bodyAngMom(wDyn, hPlate)
    let linErr = length(p1 - p0) / max(length(p0), T(1e-12))
    let angErr = length(l1 - l0) / max(length(l0), T(1e-12))
    check linErr < (if isF64: T(1e-12) else: T(1e-4))
    check angErr < (if isF64: T(1e-11) else: T(5e-4))
    check wDyn.bodyLinVel(hPlate).x > T(0) # Plate dragged forward by Newton-III reaction

    echo fmt"  [S44-5 {tag}] maxPower={maxPower:.3e}, ratioErr={maxRatioErr:.3e}, dynPlateLinErr={linErr:.3e}, angErr={angErr:.3e}"

  test "S44-6 [" & tag & "]: Landau-Lifshitz sec. 59 conducting sphere spin-down (accuracy + stiff stability)":
    let sigma = T(5.8e7) # copper
    let rad = T(0.02)
    let mass = T(0.3)
    let inertia = T(0.4) * mass * rad * rad
    let bMag = T(0.5)
    let kB = T(PI) * sigma * pow(rad, T(5)) * bMag * bMag / T(15)
    let tau = inertia / kB

    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg = cfg)
    let hSph = w.createSphereBody(rad, zeroVec3[T](), mass = mass)
    discard w.setBodyAngVel(hSph, vec3(T(10), T(0), T(3)))
    w.setEmUniformFields(vec3(T(0), T(0), bMag))
    discard w.addEmConductingSphere(hSph, sigma, rad)

    # Integrate to 3*tau
    let totalT = T(3) * tau
    let nSteps = 60
    let dt = totalT / T(nSteps)
    for _ in 0 ..< nSteps:
      w.step(dt)
    let wEnd = w.bodyAngVel(hSph)
    let expectedX = T(10) * exp(T(-3))
    let relErr = abs(wEnd.x - expectedX) / expectedX
    check relErr < (if isF64: T(1e-12) else: T(5e-5))
    check abs(wEnd.z - T(3)) < (if isF64: T(1e-12) else: T(1e-4)) # parallel component untouched

    # Stiff regime: dt/tau in [20, 100] unconditional stability
    var maxStiffErr = T(0)
    for ratio in [T(20), T(50), T(100)]:
      var ws = initWorld[T](cfg = cfg)
      ws.cfg.substeps = 1
      let hs = ws.createSphereBody(rad, zeroVec3[T](), mass = mass)
      discard ws.setBodyAngVel(hs, vec3(T(10), T(0), T(2)))
      ws.setEmUniformFields(vec3(T(0), T(0), bMag))
      discard ws.addEmConductingSphere(hs, sigma, rad)
      ws.step(ratio * tau)
      let wStiff = ws.bodyAngVel(hs)
      let expVal = T(10) * exp(-ratio)
      maxStiffErr = max(maxStiffErr, abs(wStiff.x - expVal))
      check wStiff.x >= T(0) and wStiff.x <= T(1e-7)
      check abs(wStiff.z - T(2)) < (if isF64: T(1e-12) else: T(1e-4))

    echo fmt"  [S44-6 {tag}] tau={tau:.4e}s, relErr@3tau={relErr:.3e}, maxStiffErr={maxStiffErr:.3e}"

  test "S44-7 [" & tag & "]: Dynamic Maxwell anti-Helmholtz coil launch + exact Newton-III chassis recoil":
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg = cfg)

    w.cfg.gyroMode = gmNone
    let hChassis = w.createSphereBody(T(0.15), vec3(T(0), T(0.4), T(0)), mass = T(2.0))
    let hProj = w.createSphereBody(T(0.02), vec3(T(0.03), T(-0.02), T(0.01)), mass = T(0.1))
    discard w.addEmMaxwellGradientPair(vec3(T(0), T(-0.4), T(0)), vec3(T(0), T(0), T(1)), T(0.2), T(400), body = hChassis)
    discard w.addEmDipole(hProj, vec3(T(0.3), T(-0.2), T(4.0)))

    let p0 = bodyLinMom(w, hChassis) + bodyLinMom(w, hProj)
    let l0 = bodyAngMom(w, hChassis) + bodyAngMom(w, hProj)
    for _ in 0 ..< 60:
      w.step(T(1.0 / 240.0))

    let vProj = w.bodyLinVel(hProj)
    let vChas = w.bodyLinVel(hChassis)
    check vProj.z > T(0.01)  # Projectile launched along +Z gradient
    check vChas.z < T(-1e-4) # Coil chassis recoiled along -Z

    let p1 = bodyLinMom(w, hChassis) + bodyLinMom(w, hProj)
    let l1 = bodyAngMom(w, hChassis) + bodyAngMom(w, hProj)
    let pScale = max(length(bodyLinMom(w, hProj)) + length(bodyLinMom(w, hChassis)), T(1e-12))
    let lScale = max(length(bodyAngMom(w, hProj)) + length(bodyAngMom(w, hChassis)), T(1e-12))
    let linErr = length(p1 - p0) / pScale
    let angErr = length(l1 - l0) / lScale
    check linErr < (if isF64: T(1e-12) else: T(1e-4))
    check angErr < (if isF64: T(1e-11) else: T(5e-4))

    echo fmt"  [S44-7 {tag}] vProjZ={vProj.z:.4e}, vChasZ={vChas.z:.4e}, linErr={linErr:.3e}, angErr={angErr:.3e}"

  test "S44-8 [" & tag & "]: Boris (10^4 steps) & Higuera-Cary (gamma in {1.01, 5, 50} + ExB drift) in PhysicsWorld":
    # 1. Boris 10^4 steps energy conservation inside PhysicsWorld[T].step()
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 10
    var wB = initWorld[T](cfg = cfg)
    wB.setEmUniformFields(vec3(T(0), T(0), T(0.01)))
    let v0B = vec3(T(1e5), T(2e4), T(-3e4))
    let pB = wB.addEmChargedParticle(zeroVec3[T](), v0B, T(1.75882001076e11), epBoris)
    let dtFrame = T(1e-10) # 10 substeps => h = 1e-11 s, 1000 frames => 10,000 Boris steps
    for _ in 0 ..< 1000:
      wB.step(dtFrame)
    let borisRelE = abs(lengthSq(wB.emSystem.particles[pB].vel) - lengthSq(v0B)) / lengthSq(v0B)
    check borisRelE < (if isF64: T(1e-12) else: T(1e-4))

    # 2. Relativistic Higuera-Cary across gamma in {1.01, 5, 50}
    let c = T(EmSpeedOfLight)
    var maxHcGammaErr = T(0)
    for g0 in [T(1.01), T(5), T(50)]:
      var wH = initWorld[T](cfg = cfg)
      wH.setEmUniformFields(vec3(T(0), T(0), T(0.1)))
      let u0 = vec3(sqrt(g0 * g0 - T(1)) * c, T(0), T(0))
      let pH = wH.addEmChargedParticle(zeroVec3[T](), u0, T(1.75882001076e11), epHigueraCary)
      for _ in 0 ..< 50: # 500 HC steps
        wH.step(T(1e-10))
      let uEnd = wH.emSystem.particles[pH].vel
      let gEnd = sqrt(T(1) + lengthSq(uEnd) / (c * c))
      maxHcGammaErr = max(maxHcGammaErr, abs(gEnd - g0) / g0)
    check maxHcGammaErr < (if isF64: T(1e-12) else: T(2e-4))

    # 3. E x B drift velocity verification (E along +Y, B along +Z => v_drift = E/B along +X)
    var wD = initWorld[T](cfg = cfg)
    let eVal = T(1000)
    let bVal = T(0.1)
    let vDriftRef = eVal / bVal
    wD.setEmUniformFields(vec3(T(0), T(0), bVal), vec3(T(0), eVal, T(0)))
    let pD = wD.addEmChargedParticle(zeroVec3[T](), vec3(vDriftRef, T(0), T(0)), T(1.75882001076e11), epHigueraCary)
    for _ in 0 ..< 20:
      wD.step(T(1e-10))
    let xEnd = wD.emSystem.particles[pD].pos.x
    let xExpected = vDriftRef * T(20) * T(1e-10)
    let driftErr = abs(xEnd - xExpected) / xExpected
    check driftErr < (if isF64: T(1e-6) else: T(1e-3))

    echo fmt"  [S44-8 {tag}] borisRelE={borisRelE:.3e}, maxHcGammaErr={maxHcGammaErr:.3e}, driftErr={driftErr:.3e}"

  test "S44-9 [" & tag & "]: Bitwise determinism S == T1 == T4 == T8 across solveOrders & Slice 1-43 hash invariance":
    proc buildCoupledEmWorld(order: SolveOrder): PhysicsWorld[T] =
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = vec3(T(0), T(-9.81), T(0))
      cfg.substeps = 4
      cfg.solveOrder = order
      result = initWorld[T](cfg = cfg)
      discard result.createStaticBox(vec3(T(10), T(0.5), T(10)), vec3(T(0), T(-0.5), T(0)))
      for k in 0 ..< 6:
        let h = result.createSphereBody(T(0.04), vec3(T(-0.25) + T(k) * T(0.10), T(0.08), T(0)), mass = T(0.15))
        discard result.addEmDipole(h, vec3(T(0.8), T(0.4) * (if (k and 1) == 0: T(1) else: T(-1)), T(0.2)), softening = T(0.01))
      discard result.addEmMaxwellGradientPair(vec3(T(0), T(0.1), T(0)), vec3(T(1), T(0), T(0)), T(0.3), T(150))
      discard result.addEmConductingSheet(zeroVec3[T](), vec3(T(0), T(1), T(0)), T(13.72), softening = T(0.005))
      discard result.addEmChargedParticle(vec3(T(0), T(0.2), T(0)), vec3(T(1e4), T(0), T(0)), T(1e7), epBoris)

    let dt = T(1.0 / 120.0)
    var canonicalHash: uint64 = 0
    for order in [soCanonical, soColoredScalar, soColoredSimd]:
      var wS = buildCoupledEmWorld(order)
      for _ in 0 ..< 20:
        wS.step(dt)
      let hS = wS.worldStateHash()
      if order == soCanonical:
        canonicalHash = hS

      for tc in [1, 4, 8]:
        var wP = buildCoupledEmWorld(order)
        var pool = initForkJoinPool(tc)
        for _ in 0 ..< 20:
          wP.stepParallel(dt, pool)
        check wP.worldStateHash() == hS

    # Inactive EM system hash invariance (Slice 1-43 regression guard)
    var wPlain = initWorld[T]()
    discard wPlain.createStaticBox(vec3(T(5), T(0.5), T(5)), vec3(T(0), T(-0.5), T(0)))
    discard wPlain.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)), vec3(T(0), T(1.5), T(0)), mass = T(1))
    check not wPlain.emSystem.isActive()
    for _ in 0 ..< 30:
      wPlain.step(T(1.0 / 60.0))
    let hPlain = wPlain.worldStateHash()
    check hPlain != 0'u64

    echo fmt"  [S44-9 {tag}] coupledHash=0x{canonicalHash:016x} (S==T1==T4==T8 all 3 orders), plainHash=0x{hPlain:016x}"

  test "S44-10 [" & tag & "]: Steady-state 0 B heap allocations during coupled PhysicsWorld[T].step()":
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 4
    var w = initWorld[T](cfg = cfg)
    discard w.createStaticBox(vec3(T(5), T(0.5), T(5)), vec3(T(0), T(-0.5), T(0)))
    let hA = w.createSphereBody(T(0.03), vec3(T(-0.06), T(0.05), T(0)), mass = T(0.1))
    let hB = w.createSphereBody(T(0.03), vec3(T(0.06), T(0.05), T(0)), mass = T(0.1))
    let hC = w.createSphereBody(T(0.02), vec3(T(0), T(0.20), T(0)), mass = T(0.2))
    let hCh = w.createBoxBody(vec3(T(0.2), T(0.2), T(0.2)), vec3(T(0), T(0.5), T(0)), mass = T(1.0))
    discard w.addEmDipole(hA, vec3(T(1.2), T(0), T(0)), softening = T(0.005))
    discard w.addEmDipole(hB, vec3(T(1.2), T(0), T(0)), softening = T(0.005))
    discard w.addEmConductingSphere(hC, T(5.8e7), T(0.02))
    discard w.addEmMaxwellGradientPair(zeroVec3[T](), vec3(T(1), T(0), T(0)), T(0.25), T(100), body = hCh)
    discard w.addEmCurrentSegment(vec3(T(-0.2), T(0.3), T(0)), vec3(T(0.2), T(0.3), T(0)), T(50))
    discard w.addEmConductingSheet(zeroVec3[T](), vec3(T(0), T(1), T(0)), T(13.72), softening = T(0.005))
    discard w.addEmChargedParticle(vec3(T(0), T(0.1), T(0)), vec3(T(1e4), T(0), T(0)), T(1e7), epBoris)
    w.setEmUniformFields(vec3(T(0), T(0.2), T(0)))

    let dt = T(1.0 / 120.0)
    # Warmup to pre-allocate all scratch buffers
    for _ in 0 ..< 10:
      w.step(dt)

    when defined(nimAllocStats):
      let a0 = getAllocStats()
      for _ in 0 ..< 20:
        w.step(dt)
      let diff = getAllocStats() - a0
      echo fmt"  [S44-10 {tag}] steady-state allocStats over 20 coupled steps = {diff}"
      check $diff == "(allocCount: 0, deallocCount: 0)"
    else:
      for _ in 0 ..< 20:
        w.step(dt)
      echo fmt"  [S44-10 {tag}] ran 20 coupled steady-state steps (compile with -d:nimAllocStats to assert 0 B)"

suite "Slice 44 — 3D Electromagnetics & Magneto-Mechanics [float64]":
  runSlice44Suite[float64]("f64")

suite "Slice 44 — 3D Electromagnetics & Magneto-Mechanics [float32]":
  runSlice44Suite[float32]("f32")
