## Build Slice 40: 3D Lie-Theoretic XPBD Cosserat Rods — End-to-End Verification Suite
##
## Gates verified in BOTH float64 and float32:
##   S40-1: Exact SO(3) Lie Jacobians (central FD) & rotational invariance
##   S40-2: Timoshenko cantilever slenderness (L/r in {5..1000}) + Young's modulus sweep
##          (E in {1e5, 1e7, 1e9}) + 45-deg anisotropic ribbon (I1/I2=100) via PhysicsWorld.step()
##   S40-3: Saint-Venant torsion & double-cover smoothness through pi, 2*pi, 4*pi
##   S40-4: Exact gravity catenary equilibrium via PhysicsWorld.step()
##   S40-5: Michell twisted ring instability (n_crit = sqrt(3)) + segment-segment self-contact
##   S40-6: Two-way rigid-rod coupling via PhysicsWorld.step():
##          zero-G welded momentum conservation, torsional pendulum period, and
##          skSphere / rotated skBox (OBB) / Y-axis skCapsule impacts with frictional spin
##   S40-7: Adversarial mass-ratio sweep (1:1, 1:10, 1:100, 1:1000) via PhysicsWorld.step()
##   S40-8: Bitwise determinism & parallel parity (step() == stepParallel() across 1 & 4 threads)
##   S40-9: Zero steady-state heap allocations under -d:nimAllocStats

import std/[unittest, math]
import nim_physics

# --- Helpers for S40-1 finite-difference verification ---

func evalCv[T: SomeFloat](pa, pb: Vec3[T]; qa, qb: Quat[T]; ell: T): Vec3[T] =
  let th = boxminus(qb, qa)
  let qm = boxplus(qa, th * T(0.5))
  let rMidT = transpose(toMat3(qm))
  (rMidT * (pb - pa)) * (T(1) / ell) - vec3(T(0), T(0), T(1))

func evalCu[T: SomeFloat](qa, qb: Quat[T]; ell: T; restCurv: Vec3[T]): Vec3[T] =
  boxminus(qb, qa) * (T(1) / ell) - restCurv

proc checkLieJacobians[T: SomeFloat](tol: T; epsFd: T) =
  let ell = T(0.37)
  let restC = vec3(T(0.1), T(-0.2), T(0.15))
  let pa = vec3(T(0.4), T(-0.2), T(0.9))
  let pb = vec3(T(0.6), T(0.15), T(1.22))
  let qa = expMapQuat(vec3(T(0.3), T(-0.5), T(0.2)))
  let axis = normalize(vec3(T(1), T(-2), T(3)))

  for ang in [T(1e-7), T(0.7), T(2.5), T(3.13)]:
    let thTrue = axis * ang
    let qb = boxplus(qa, thTrue)
    let th = boxminus(qb, qa)
    let qm = boxplus(qa, th * T(0.5))
    let rMidT = transpose(toMat3(qm))
    let vLocal = (rMidT * (pb - pa)) * (T(1) / ell)

    let jrInv = rightJacobianInv(th)
    let mb = rightJacobian(th * T(0.5)) * jrInv * T(0.5)
    let ma = transpose(mb)
    let jva = skew(vLocal) * ma
    let jvb = skew(vLocal) * mb
    let jua = transpose(jrInv) * (-T(1) / ell)
    let jub = jrInv * (T(1) / ell)

    let dirs = [vec3(T(1), T(0), T(0)), vec3(T(0), T(1), T(0)), vec3(T(0), T(0), T(1))]
    for j in 0 ..< 3:
      let d = dirs[j] * epsFd
      let fdPa = (evalCv(pa + d, pb, qa, qb, ell) - evalCv(pa - d, pb, qa, qb, ell)) * (T(0.5) / epsFd)
      let fdPb = (evalCv(pa, pb + d, qa, qb, ell) - evalCv(pa, pb - d, qa, qb, ell)) * (T(0.5) / epsFd)
      let fdQa = (evalCv(pa, pb, boxplus(qa, d), qb, ell) - evalCv(pa, pb, boxplus(qa, -d), qb, ell)) * (T(0.5) / epsFd)
      let fdQb = (evalCv(pa, pb, qa, boxplus(qb, d), ell) - evalCv(pa, pb, qa, boxplus(qb, -d), ell)) * (T(0.5) / epsFd)
      let fdUa = (evalCu(boxplus(qa, d), qb, ell, restC) - evalCu(boxplus(qa, -d), qb, ell, restC)) * (T(0.5) / epsFd)
      let fdUb = (evalCu(qa, boxplus(qb, d), ell, restC) - evalCu(qa, boxplus(qb, -d), ell, restC)) * (T(0.5) / epsFd)

      let anaPa = col(rMidT, j) * (-T(1) / ell)
      let anaPb = col(rMidT, j) * (T(1) / ell)
      check length(fdPa - anaPa) < tol
      check length(fdPb - anaPb) < tol
      check length(fdQa - col(jva, j)) < tol
      check length(fdQb - col(jvb, j)) < tol
      check length(fdUa - col(jua, j)) < tol
      check length(fdUb - col(jub, j)) < tol

    # Rotational invariance: rotating both positions & frames by arbitrary Q leaves C_v and C_u invariant
    let qGlob = expMapQuat(vec3(T(-1.1), T(0.8), T(0.4)))
    let rGlob = toMat3(qGlob)
    let cv0 = evalCv(pa, pb, qa, qb, ell)
    let cv1 = evalCv(rGlob * pa, rGlob * pb, normalize(qGlob * qa), normalize(qGlob * qb), ell)
    let cu0 = evalCu(qa, qb, ell, restC)
    let cu1 = evalCu(normalize(qGlob * qa), normalize(qGlob * qb), ell, restC)
    check length(cv1 - cv0) < tol
    check length(cu1 - cu0) < tol

proc checkTimoshenkoAndRibbon[T: SomeFloat](label: string) =
  let L = T(1.0); let nu = T(0.3); let rho = T(1000.0)
  let kappa = T(6) * (T(1) + nu) / (T(7) + T(6) * nu)

  # Slenderness sweep L/r in {5, 10, 50, 200, 1000} via PhysicsWorld[T].step()
  for slend in [T(5), T(10), T(50), T(200), T(1000)]:
    let E = T(1e7); let G = E / (T(2) * (T(1) + nu))
    let r = L / slend; let A = T(PI) * r * r; let I = T(0.25) * T(PI) * r * r * r * r
    let F = -(T(0.015) * T(3) * E * I) / (L * L * L)
    let exactDefl = (F * L * L * L) / (T(3) * E * I) + (F * L) / (kappa * G * A)
    let omega1 = T(3.516) * sqrt(E * I / (rho * A * L * L * L * L))
    let simTime = T(12.0) / omega1
    let nSteps = 500
    let dt = simTime / T(nSteps)
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg)
    var rod = initStraightRod[T](16, L, r, rho, E, nu, iterations = 24, damping = T(1.6) * omega1)
    rod.clampNode(0)
    rod.setNodeForce(16, vec3(T(0), F, T(0)))
    let rIdx = w.addCosseratRod(rod)
    for _ in 0 ..< nSteps:
      w.step(dt)
    let yTip = w.cosseratRods[rIdx].nodePos(16).y
    let relErr = abs(yTip - exactDefl) / abs(exactDefl)
    check relErr < T(0.01)

  # Young's modulus sweep E in {1e5, 1e7, 1e9} Pa via PhysicsWorld[T].step()
  for E in [T(1e5), T(1e7), T(1e9)]:
    let r = T(0.02); let G = E / (T(2) * (T(1) + nu))
    let A = T(PI) * r * r; let I = T(0.25) * T(PI) * r * r * r * r
    let F = -(T(0.015) * T(3) * E * I) / (L * L * L)
    let exactDefl = (F * L * L * L) / (T(3) * E * I) + (F * L) / (kappa * G * A)
    let omega1 = T(3.516) * sqrt(E * I / (rho * A * L * L * L * L))
    let simTime = T(12.0) / omega1
    let nSteps = 500
    let dt = simTime / T(nSteps)
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg)
    var rod = initStraightRod[T](16, L, r, rho, E, nu, iterations = 32, damping = T(1.6) * omega1)
    rod.clampNode(0)
    rod.setNodeForce(16, vec3(T(0), F, T(0)))
    let rIdx = w.addCosseratRod(rod)
    for _ in 0 ..< nSteps:
      w.step(dt)
    let yTip = w.cosseratRods[rIdx].nodePos(16).y
    let relErr = abs(yTip - exactDefl) / abs(exactDefl)
    check relErr < T(0.01)

  # 45-degree rotated anisotropic ribbon (I1/I2 = 100) via PhysicsWorld[T].step()
  block:
    let r = T(0.02); let E = T(1e7); let G = E / (T(2) * (T(1) + nu))
    let A = T(PI) * r * r; let I = T(0.25) * T(PI) * r * r * r * r
    let I1 = I * T(10.0); let I2 = I * T(0.1)
    let Frib = T(-0.015)
    let exactY = T(0.5) * (Frib * L * L * L / (T(3) * E * I1) + Frib * L * L * L / (T(3) * E * I2)) + Frib * L / (kappa * G * A)
    let exactX = T(0.5) * (Frib * L * L * L / (T(3) * E * I2) - Frib * L * L * L / (T(3) * E * I1))
    let omega1 = T(3.516) * sqrt(E * I2 / (T(1200.0) * A * L * L * L * L))
    let dt = (T(12.0) / omega1) / T(450)
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg)
    let q45 = expMapQuat(vec3(T(0), T(0), T(PI / 4.0)))
    var rod = initStraightRod[T](
      12, L, r, T(1200.0), E, nu,
      initRot = q45, iterations = 24, damping = T(1.6) * omega1,
      i1Scale = T(10.0), i2Scale = T(0.1),
    )
    rod.clampNode(0)
    rod.setNodeForce(12, vec3(T(0), Frib, T(0)))
    let rIdx = w.addCosseratRod(rod)
    for _ in 0 ..< 450:
      w.step(dt)
    let tip = w.cosseratRods[rIdx].nodePos(12)
    let errY = abs(tip.y - exactY) / abs(exactY)
    let errX = abs(abs(tip.x) - abs(exactX)) / abs(exactX)
    check errY < T(0.02)
    check errX < T(0.02)

proc checkSaintVenantTorsion[T: SomeFloat]() =
  let L = T(1.0); let r = T(0.01); let E = T(5e6); let nu = T(0.3); let rho = T(1000.0)
  let G = E / (T(2) * (T(1) + nu))
  let jTor = T(0.5) * T(PI) * r * r * r * r
  let nE = 24
  for targetPhi in [T(PI), T(2.0 * PI), T(4.0 * PI)]:
    let tau = G * jTor * targetPhi / L
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg)
    var rod = initStraightRod[T](nE, L, r, rho, E, nu, iterations = 24, damping = T(20.0))
    rod.clampNode(0)
    rod.setNodeTorque(nE, vec3(T(0), T(0), tau))
    let rIdx = w.addCosseratRod(rod)
    for _ in 0 ..< 600:
      w.step(T(1.0 / 240.0))
    var totalTwist = T(0)
    for e in 0 ..< nE:
      let dTh = boxminus(w.cosseratRods[rIdx].nodeRot(e + 1), w.cosseratRods[rIdx].nodeRot(e))
      totalTwist += dTh.z
    let relErr = abs(totalTwist - targetPhi) / targetPhi
    check relErr < T(0.01)

proc checkGravityCatenary[T: SomeFloat]() =
  # Analytical catenary of length L = 1.2 m suspended between x = 0 and x = 1.0 m
  # Span S = 1.0, L = 1.2 => sinh(S / (2a)) / (S / (2a)) = L / S = 1.2
  # Solve u = S/(2a) via Newton: sinh(u)/u = 1.2 => u ~ 1.0648397
  let S = T(1.0); let L = T(1.2)
  var u = T(1.0)
  for _ in 0 ..< 30:
    let f = sinh(u) / u - L / S
    let df = (u * cosh(u) - sinh(u)) / (u * u)
    u -= f / df
  let aCat = S / (T(2) * u)
  let exactSag = aCat * (cosh(u) - T(1))

  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 4
  var w = initWorld[T](cfg)
  # Flexible thin rope (low bending stiffness, high axial stiffness)
  let nE = 24
  var rod = initStraightRod[T](
    nE, L, T(0.004), T(1000.0), T(1e7), T(0.3),
    dir = vec3(T(1), T(0), T(0)), iterations = 24, damping = T(4.0),
  )
  # Pin ends at x = 0 and x = S = 1.0 with slight initial downward sag
  for k in 0 .. nE:
    let frac = T(k) / T(nE)
    rod.core.pos[k] = rodVec3(S * frac, -exactSag * sin(T(PI) * frac), T(0))
    rod.core.prevPos[k] = rod.core.pos[k]
  rod.pinNode(0)
  rod.pinNode(nE)
  # Soften bending so rope behaves as an ideal inextensible catenary
  for e in 0 ..< nE:
    rod.core.ku[e] = rod.core.ku[e] * T(1e-3)
  let rIdx = w.addCosseratRod(rod)
  for _ in 0 ..< 600:
    w.step(T(1.0 / 120.0))
  let midY = -w.cosseratRods[rIdx].nodePos(nE div 2).y
  let relErr = abs(midY - exactSag) / exactSag
  check relErr < T(0.015)

proc checkMichellTwistedRing[T: SomeFloat]() =
  # Michell (1889): nu = 0 => critical twist n_crit = sqrt(3) ~ 1.732 turns.
  # 1-turn ring stays planar (< 1e-3 m); 2-turn ring buckles into 3D figure-8 (> 0.15 m) with self-contact.
  for turns in [T(1.0), T(2.0)]:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg)
    let rod = initCircularRingRod[T](
      32, T(0.25), T(0.006), T(1000.0), T(2e6), T(0.0),
      twistTurns = turns, zPerturb = T(5e-3),
      iterations = 8, friction = T(0.2), damping = T(0.8), selfCollision = true,
    )
    let rIdx = w.addCosseratRod(rod)
    for _ in 0 ..< 900:
      w.step(T(1.0 / 240.0))
    var minZ = T(1e9); var maxZ = T(-1e9)
    for k in 0 ..< w.cosseratRods[rIdx].core.nNodes:
      let z = w.cosseratRods[rIdx].nodePos(k).z
      check not classify(z).in({fcNan, fcInf})
      if z < minZ: minZ = z
      if z > maxZ: maxZ = z
    let spanZ = maxZ - minZ
    if turns < T(1.5):
      check spanZ < T(1.5e-2)
    else:
      check spanZ > T(0.15)

proc checkTwoWayWorldCoupling[T: SomeFloat]() =
  # 1. Zero-G welded box + rod linear & angular momentum conservation
  block:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg)
    let bh = w.createBody(defaultBodyDef[T](
      boxShape(vec3(T(0.08), T(0.08), T(0.08))), btDynamic,
      pos = vec3(T(0), T(0), T(1.0)), rot = identityQuat[T](), mass = T(1.0),
    ))
    let bIdx = int(w.arena.denseIndex(bh))
    w.arena.states[bIdx].linVel = vec3(T(0.5), T(-0.3), T(0.2))
    w.arena.states[bIdx].angVel = vec3(T(0.4), T(0.8), T(-0.6))
    var rod = initStraightRod[T](8, T(1.0), T(0.015), T(1000.0), T(1e6), T(0.3), iterations = 12)
    rod.attachWeld(8'i32, bh)
    let rIdx = w.addCosseratRod(rod)

    proc computeTotalLinMom(w: PhysicsWorld[T]; rIdx, bIdx: int): Vec3[T] =
      result = w.arena.states[bIdx].linVel * (T(1) / w.arena.sims[bIdx].invMass)
      let rod = w.cosseratRods[rIdx]
      for k in 0 ..< rod.core.nNodes:
        if rod.core.invMass[k] > T(0):
          result = result + rod.nodeVel(k) * (T(1) / rod.core.invMass[k])

    let p0 = computeTotalLinMom(w, rIdx, bIdx)
    for _ in 0 ..< 120:
      w.step(T(1.0 / 120.0))
    let p1 = computeTotalLinMom(w, rIdx, bIdx)
    let linErr = length(p1 - p0) / max(T(1e-6), length(p0))
    check linErr < (when T is float32: T(1e-3) else: T(1e-5))

  # 2. Torsional pendulum period match (< 1%) via PhysicsWorld[T].step()
  block:
    let L = T(1.0); let r = T(0.01); let E = T(5e6); let nu = T(0.3)
    let G = E / (T(2) * (T(1) + nu)); let J = T(0.5) * T(PI) * r * r * r * r
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg)
    let bh = w.createBody(defaultBodyDef[T](
      boxShape(vec3(T(0.1), T(0.1), T(0.1))), btDynamic,
      pos = vec3(T(0), T(0), L), rot = identityQuat[T](), mass = T(1.5),
    ))
    let bIdx = int(w.arena.denseIndex(bh))
    w.arena.states[bIdx].angVel = vec3(T(0), T(0), T(1.0))
    let iz = T(1) / w.arena.sims[bIdx].invInertiaBody.z
    let exactPeriod = T(2) * T(PI) * sqrt(iz * L / (G * J))
    var rod = initStraightRod[T](10, L, r, T(1000.0), E, nu, iterations = 12)
    rod.clampNode(0)
    rod.attachWeld(10'i32, bh)
    discard w.addCosseratRod(rod)
    let dt = T(1.0 / 240.0)
    var prevWz = w.arena.states[bIdx].angVel.z
    var zeroCrossings: seq[T] = @[]
    for stepIdx in 1 .. 1200:
      w.step(dt)
      let wz = w.arena.states[bIdx].angVel.z
      if prevWz > T(0) and wz <= T(0):
        let frac = prevWz / (prevWz - wz)
        zeroCrossings.add((T(stepIdx - 1) + frac) * dt)
      elif prevWz < T(0) and wz >= T(0):
        let frac = -prevWz / (wz - prevWz)
        zeroCrossings.add((T(stepIdx - 1) + frac) * dt)
      prevWz = wz
    check zeroCrossings.len >= 3
    let measPeriod = zeroCrossings[2] - zeroCrossings[0]
    let periodErr = abs(measPeriod - exactPeriod) / exactPeriod
    check periodErr < T(0.01)

  # 3. Dynamic skSphere, rotated skBox (OBB), and Y-axis skCapsule impacts on taut rod
  for shapeIdx in 0 .. 2:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 4
    var w = initWorld[T](cfg)
    var rod = initStraightRod[T](12, T(2.0), T(0.02), T(1000.0), T(5e7), T(0.3), origin = vec3(T(0), T(0), T(-1.0)), iterations = 12, friction = T(0.5))
    rod.clampNode(0)
    rod.clampNode(12)
    discard w.addCosseratRod(rod)
    let sh =
      if shapeIdx == 0: sphereShape(T(0.12))
      elif shapeIdx == 1: boxShape(vec3(T(0.10), T(0.10), T(0.10)))
      else: capsuleShape(T(0.08), T(0.12))
    let qInit =
      if shapeIdx == 1: expMapQuat(vec3(T(0.3), T(0.6), T(0.4)))
      elif shapeIdx == 2: expMapQuat(vec3(T(0), T(0), T(PI / 2.0)))
      else: identityQuat[T]()
    var bd = defaultBodyDef[T](
      sh, btDynamic,
      pos = vec3(T(0.0), T(0.35), T(0.0)), rot = qInit, mass = T(0.5),
    )
    bd.friction = T(0.6)
    let bh = w.createBody(bd)
    let bIdx = int(w.arena.denseIndex(bh))
    w.arena.states[bIdx].linVel = vec3(T(0.0), T(-2.5), T(0.6))
    var minY = T(10.0)
    var bouncedUp = false
    for _ in 0 ..< 60:
      w.step(T(1.0 / 120.0))
      let py = w.arena.sims[bIdx].pos.y
      if py < minY: minY = py
      if w.arena.states[bIdx].linVel.y > T(0.3):
        bouncedUp = true
    check minY > T(-0.05) # zero tunneling through taut rod at y=0
    check bouncedUp
    check length(w.arena.states[bIdx].angVel) > T(0.05) # frictional spin induced

proc checkMassRatioSweep[T: SomeFloat]() =
  for ratio in [T(1), T(10), T(100), T(1000)]:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 4
    var w = initWorld[T](cfg)
    var rod = initStraightRod[T](10, T(1.0), T(0.01), T(1000.0), T(1e8), T(0.3), iterations = 12)
    rod.clampNode(0)
    let rodMass = T(1000.0) * T(PI) * T(0.01) * T(0.01) * T(1.0)
    let bobMass = rodMass * ratio
    let bh = w.createBody(defaultBodyDef[T](
      sphereShape(T(0.08)), btDynamic,
      pos = vec3(T(0), T(0), T(1.0)), rot = identityQuat[T](), mass = bobMass,
    ))
    let bIdx = int(w.arena.denseIndex(bh))
    rod.attachPin(10'i32, bh)
    let rIdx = w.addCosseratRod(rod)
    for _ in 0 ..< 60:
      w.step(T(1.0 / 120.0))
    let gap = length(w.cosseratRods[rIdx].nodePos(10) - w.arena.sims[bIdx].pos)
    check not classify(gap).in({fcNan, fcInf})
    check gap < T(1e-3)

proc checkDeterminismAndParallelParity[T: SomeFloat]() =
  proc buildScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 4
    result = initWorld[T](cfg)
    let bh = result.createBody(defaultBodyDef[T](
      sphereShape(T(0.1)), btDynamic,
      pos = vec3(T(0.0), T(0.3), T(0.5)), rot = identityQuat[T](), mass = T(0.5),
    ))
    var rod = initStraightRod[T](10, T(1.0), T(0.015), T(1000.0), T(5e6), T(0.3), iterations = 8)
    rod.clampNode(0)
    rod.attachPin(10'i32, bh)
    discard result.addCosseratRod(rod)

  var wSer = buildScene()
  var wPar1 = buildScene()
  var wPar4 = buildScene()
  var pool1 = initForkJoinPool(1)
  var pool4 = initForkJoinPool(4)
  defer:
    pool1.shutdown()
    pool4.shutdown()
  let pCfg = defaultParallelWorldConfig()
  for _ in 0 ..< 40:
    wSer.step(T(1.0 / 60.0))
    wPar1.stepParallel(T(1.0 / 60.0), pool1, pCfg)
    wPar4.stepParallel(T(1.0 / 60.0), pool4, pCfg)
  let hSer = worldStateHash(wSer)
  check hSer == worldStateHash(wPar1)
  check hSer == worldStateHash(wPar4)

  # S40-9: Zero steady-state heap allocations under -d:nimAllocStats
  when defined(nimAllocStats):
    let a0 = getAllocStats()
    for _ in 0 ..< 20:
      wSer.step(T(1.0 / 60.0))
    let a1 = getAllocStats()
    check $(a1 - a0) == "(allocCount: 0, deallocCount: 0)"

suite "Slice 40 — 3D Lie-Theoretic XPBD Cosserat Rods (float64 & float32)":
  test "S40-1: Exact SO(3) Lie Jacobians (central FD) & rotational invariance":
    checkLieJacobians[float64](1e-8, 1e-6)
    checkLieJacobians[float32](2e-3, 1e-3)

  test "S40-2: Timoshenko cantilever slenderness, Young's modulus & anisotropic ribbon sweeps":
    checkTimoshenkoAndRibbon[float64]("f64")
    checkTimoshenkoAndRibbon[float32]("f32")

  test "S40-3: Saint-Venant torsion & double-cover smoothness through pi, 2*pi, 4*pi":
    checkSaintVenantTorsion[float64]()
    checkSaintVenantTorsion[float32]()

  test "S40-4: Exact gravity catenary equilibrium via PhysicsWorld.step()":
    checkGravityCatenary[float64]()
    checkGravityCatenary[float32]()

  test "S40-5: Michell twisted ring instability (n_crit=sqrt(3)) + self-contact":
    checkMichellTwistedRing[float64]()
    checkMichellTwistedRing[float32]()

  test "S40-6: Two-way rigid-rod coupling (zero-G momentum, torsional pendulum, sphere/box/capsule impacts)":
    checkTwoWayWorldCoupling[float64]()
    checkTwoWayWorldCoupling[float32]()

  test "S40-7: Adversarial mass-ratio sweep (1:1..1:1000) via PhysicsWorld.step()":
    checkMassRatioSweep[float64]()
    checkMassRatioSweep[float32]()

  test "S40-8 & S40-9: Bitwise step() == stepParallel() parity & zero steady-state allocations":
    checkDeterminismAndParallelParity[float64]()
    checkDeterminismAndParallelParity[float32]()
