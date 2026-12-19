## Cycle 61 (Slot 1) Empirical Prototype:
## 1. Hydrodynamic Boundary Viscosity (Akinci 2012 Monaghan-Cleary Central vs Non-Central XSPH)
## 2. Akinci (2013) Versatile Surface Tension (Cohesion + Curvature) & Fluid-Solid Adhesion
## 3. Direct Rigid-Articulation 2-Way Contact (Exact Featherstone K_L)
## 4. Zero-Alloc ArtRk4Scratch[T] (20.00 -> 0.00 allocs/step, bitwise-exact vs stepArticulationRk4)
## 5. Large-Scale Morton Z-Order Cache-Locality Benchmark (N = 8,192 / 16,128 / 32,768)

import std/[math, monotimes, strformat, times]
import ../../src/nim_physics
import ../../cg/universal_bench_stats_nim/src/bench_stats_lib

# ---------------------------------------------------------------------------
# Helpers: Momentum & Angular Momentum Accounting across all 4 paradigms
# ---------------------------------------------------------------------------

proc fluidLinearMomentum[T: SomeFloat](f: PbfFluidSystem[T]): Vec3[T] =
  result = zeroVec3[T]()
  let m = f.particleMass
  for i in 0 ..< f.pos.len:
    result = result + f.vel[i] * m

proc fluidAngularMomentum[T: SomeFloat](f: PbfFluidSystem[T]): Vec3[T] =
  result = zeroVec3[T]()
  let m = f.particleMass
  for i in 0 ..< f.pos.len:
    result = result + cross(f.pos[i], f.vel[i] * m)

proc fluidKineticEnergy[T: SomeFloat](f: PbfFluidSystem[T]): T =
  result = T(0)
  let m = f.particleMass
  for i in 0 ..< f.pos.len:
    result += T(0.5) * m * lengthSq(f.vel[i])

proc rigidMomentum[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): tuple[p, l: Vec3[T], ke: T] =
  let idx = w.arena.denseIndex(h)
  let sim = w.arena.sims[idx]
  let st = w.arena.states[idx]
  if sim.invMass <= T(0):
    return (zeroVec3[T](), zeroVec3[T](), T(0))
  let m = T(1) / sim.invMass
  let p = st.linVel * m
  let rMat = toMat3(sim.rot)
  let ix = if sim.invInertiaBody.x > T(0): T(1) / sim.invInertiaBody.x else: T(0)
  let iy = if sim.invInertiaBody.y > T(0): T(1) / sim.invInertiaBody.y else: T(0)
  let iz = if sim.invInertiaBody.z > T(0): T(1) / sim.invInertiaBody.z else: T(0)
  let iLocal = mat3FromColumns(vec3(ix, T(0), T(0)), vec3(T(0), iy, T(0)), vec3(T(0), T(0), iz))
  let iWorld = rMat * iLocal * transpose(rMat)
  let lSpin = iWorld * st.angVel
  let l = cross(sim.pos, p) + lSpin
  let ke = T(0.5) * m * lengthSq(st.linVel) + T(0.5) * dot(st.angVel, lSpin)
  (p, l, ke)

proc softMomentum[T: SomeFloat](sb: SoftBody[T]): tuple[p, l: Vec3[T], ke: T] =
  var p = zeroVec3[T]()
  var l = zeroVec3[T]()
  var ke = T(0)
  for i in 0 ..< sb.localPos.len:
    if sb.invMass[i] > T(0):
      let m = T(1) / sb.invMass[i]
      let pos = sb.origin + sb.localPos[i]
      let pi = sb.vel[i] * m
      p = p + pi
      l = l + cross(pos, pi)
      ke += T(0.5) * m * lengthSq(sb.vel[i])
  (p, l, ke)

proc artMomentum[T: SomeFloat](art: var Articulation[T]): tuple[p, l: Vec3[T], ke: T] =
  art.forwardKinematics()
  var p = zeroVec3[T]()
  var l = zeroVec3[T]()
  var ke = T(0)
  for i in 0 ..< art.links.len:
    let link = art.links[i]
    let m = link.mass
    if m <= T(0): continue
    let xW = art.xWorld[i]
    let vLink = art.v[i]
    let eT = transpose(xW.E)
    let wWorld = eT * vLink.ang
    let vOriginWorld = eT * vLink.lin
    let comWorld = xW.r + eT * link.com
    let vComWorld = vOriginWorld + cross(wWorld, eT * link.com)
    let pi = vComWorld * m
    p = p + pi
    let iWorld = eT * link.inertiaCom * xW.E
    let lSpin = iWorld * wWorld
    l = l + cross(comWorld, pi) + lSpin
    ke += T(0.5) * m * lengthSq(vComWorld) + T(0.5) * dot(wWorld, lSpin)
  (p, l, ke)

proc worldPointWrenchInLink[T: SomeFloat](
  xW: SpatialTransform[T];
  worldPt: Vec3[T];
  worldForce: Vec3[T];
): SpatialVec[T] {.inline.} =
  let fLink = xW.E * worldForce
  let rLink = xW.E * (worldPt - xW.r)
  spatialVec(cross(rLink, fLink), fLink)

proc linkPointVelocityWorld[T: SomeFloat](
  xW: SpatialTransform[T];
  vLink: SpatialVec[T];
  worldPt: Vec3[T];
): Vec3[T] {.inline.} =
  let eT = transpose(xW.E)
  let wWorld = eT * vLink.ang
  let vOriginWorld = eT * vLink.lin
  vOriginWorld + cross(wWorld, worldPt - xW.r)

proc makeTestArt2[T: SomeFloat](
  linkSize: Vec3[T];
  density: T;
  startPos: Vec3[T];
  joint1Kind: ArtJointKind = ajRevolute;
): Articulation[T] =
  result = initArticulation[T](floatingBase = true)
  let vol = linkSize.x * linkSize.y * linkSize.z
  let mass = density * vol
  let halfExt = linkSize * T(0.5)
  let ib = boxInertia(mass, halfExt)
  let I3 = mat3FromColumns(vec3(ib.x, T(0), T(0)), vec3(T(0), ib.y, T(0)), vec3(T(0), T(0), ib.z))
  for k in 0 ..< 2:
    var def: ArtLinkDef[T]
    def.parent = if k == 0: -1'i32 else: 0'i32
    def.jointKind = if k == 0: ajFixed else: joint1Kind
    def.mass = mass
    def.inertiaCom = I3
    def.com = zeroVec3[T]()
    def.axis = vec3(T(0), T(0), T(1))
    def.hasCollider = true
    def.shape = boxShape(halfExt)
    def.colliderOffset = identityTransform[T]()
    def.xTree = if k == 0: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]())
                else: SpatialTransform[T](E: identity3[T](), r: vec3(linkSize.x + T(0.01), T(0), T(0)))
    discard result.addLink(def)
  result.basePos = startPos
  result.baseRot = identityQuat[T]()
  result.finalizeArticulation()

# ---------------------------------------------------------------------------
# 1. Akinci (2012) / Monaghan-Cleary Central Boundary Viscosity vs Non-Central
# ---------------------------------------------------------------------------

proc applyBoundaryViscosityPair[T: SomeFloat](
  xi, vi: Vec3[T];
  mi, rhoi: T;
  xb, vb: Vec3[T];
  psiB: T;
  kernel: FluidKernel[T];
  nuB: T;
  dt: T;
  rho0: T;
  centralMode: bool;
  wEffPair: T;
): Vec3[T] {.inline.} =
  let xib = xi - xb
  let r2 = lengthSq(xib)
  if r2 >= kernel.h2 or r2 <= T(1e-24):
    return zeroVec3[T]()
  let r = sqrt(r2)
  let vib = vi - vb
  if centralMode:
    let gradW = evalGradW(kernel, xib, r)
    let vDotX = dot(vib, xib)
    let eps2 = T(0.01) * kernel.h2
    let denom = max(rhoi + rho0, T(0.5) * rho0)
    let coeff = dt * nuB * mi * psiB * (T(2) * kernel.h / denom) / (r2 + eps2)
    var imp = gradW * (coeff * vDotX)
    if wEffPair > T(0):
      let eHat = xib * (T(1) / r)
      let vRad = dot(vib, eHat)
      let maxJ = abs(vRad) / wEffPair
      let jLen = length(imp)
      if jLen > maxJ and jLen > T(1e-24):
        imp = imp * (maxJ / jLen)
    return imp
  else:
    let w = evalW(kernel, r)
    var imp = vib * (-dt * nuB * mi * (psiB / rho0) * w)
    if wEffPair > T(0):
      let vLen = length(vib)
      let maxJ = vLen / wEffPair
      let jLen = length(imp)
      if jLen > maxJ and jLen > T(1e-24):
        imp = imp * (maxJ / jLen)
    return imp

# ---------------------------------------------------------------------------
# 2. Akinci (2013) Versatile Surface Tension (Cohesion + Curvature) & Adhesion
# ---------------------------------------------------------------------------

func evalCohesionC*[T: SomeFloat](r, h: T): T {.inline.} =
  if r >= h or r <= T(0):
    return T(0)
  let h3 = h * h * h
  let h6 = h3 * h3
  let h9 = h6 * h3
  let norm = T(32) / (T(PI) * h9)
  let d = h - r
  let d3r3 = (d * d * d) * (r * r * r)
  if T(2) * r > h:
    norm * d3r3
  else:
    norm * (T(2) * d3r3 - h6 / T(64))

func evalAdhesionA*[T: SomeFloat](r, h: T): T {.inline.} =
  if r >= h or T(2) * r <= h:
    return T(0)
  let inner = -(T(4) * r * r) / h + T(6) * r - T(2) * h
  if inner <= T(0):
    return T(0)
  let h325 = pow(h, T(3.25))
  (T(0.007) / h325) * pow(inner, T(0.25))

# ---------------------------------------------------------------------------
# 3. Direct Rigid-Articulation 2-Way Contact (Exact Featherstone K_L)
# ---------------------------------------------------------------------------

proc applyRigidArtContactImpulse*[T: SomeFloat](
  w: var PhysicsWorld[T];
  rigidHandle: BodyHandle;
  art: var Articulation[T];
  linkIdx: int;
  kLink: Mat6[T];
  contactPt: Vec3[T];
  normalOnRigid: Vec3[T];
  restitution: T;
  friction: T;
): bool =
  let dIdx = w.arena.denseIndex(rigidHandle)
  let sim = w.arena.sims[dIdx]
  let isRigidDyn = sim.kind == btDynamic and sim.invMass > T(0)
  let xW = art.xWorld[linkIdx]
  let vArt = linkPointVelocityWorld(xW, art.v[linkIdx], contactPt)
  let rRigid = contactPt - sim.pos
  let vRigid = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid)
  let vRel = vRigid - vArt
  let vn = dot(vRel, normalOnRigid)
  if vn >= T(0):
    return false

  var kRigid = T(0)
  if isRigidDyn:
    let rn = cross(rRigid, normalOnRigid)
    kRigid = sim.invMass + dot(rn, sim.invInertiaWorld * rn)

  let wN = worldPointWrenchInLink(xW, contactPt, normalOnRigid)
  let kArt = quadFormMat6(kLink, wN)
  let kTot = kRigid + kArt
  if kTot <= T(1e-24):
    return false

  let jN = -(T(1) + max(T(0), restitution)) * vn / kTot
  let impN = normalOnRigid * jN

  if isRigidDyn:
    w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + impN * sim.invMass
    w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * cross(rRigid, impN)
    w.wakeBody(rigidHandle)
  let artWrenchN = worldPointWrenchInLink(xW, contactPt, -impN)
  art.applyImpulseFullTree(linkIdx, artWrenchN)

  if friction > T(0):
    art.forwardKinematics()
    let vArt2 = linkPointVelocityWorld(art.xWorld[linkIdx], art.v[linkIdx], contactPt)
    let vRigid2 = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid)
    let vRel2 = vRigid2 - vArt2
    let vT = vRel2 - normalOnRigid * dot(vRel2, normalOnRigid)
    let vTLen = length(vT)
    if vTLen > T(1e-12):
      let tHat = vT * (T(1) / vTLen)
      var kRigidT = T(0)
      if isRigidDyn:
        let rt = cross(rRigid, tHat)
        kRigidT = sim.invMass + dot(rt, sim.invInertiaWorld * rt)
      let wT = worldPointWrenchInLink(art.xWorld[linkIdx], contactPt, tHat)
      let kArtT = quadFormMat6(kLink, wT)
      let kTotT = kRigidT + kArtT
      if kTotT > T(1e-24):
        let jT = clamp(-vTLen / kTotT, -friction * jN, friction * jN)
        let impT = tHat * jT
        if isRigidDyn:
          w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + impT * sim.invMass
          w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * cross(rRigid, impT)
        let artWrenchT = worldPointWrenchInLink(art.xWorld[linkIdx], contactPt, -impT)
        art.applyImpulseFullTree(linkIdx, artWrenchT)
  true

# ---------------------------------------------------------------------------
# 4. Zero-Alloc ArtRk4Scratch[T]
# ---------------------------------------------------------------------------

type
  ArtRk4Scratch*[T: SomeFloat] = object
    q0*, dq0*: seq[T]
    k1q*, k1v*, k2q*, k2v*, k3q*, k3v*, k4q*, k4v*: seq[T]

proc ensureRk4Scratch*[T: SomeFloat](s: var ArtRk4Scratch[T]; nQ, nV: int) =
  if s.q0.len != nQ:
    s.q0.setLen(nQ)
    s.k1q.setLen(nQ)
    s.k2q.setLen(nQ)
    s.k3q.setLen(nQ)
    s.k4q.setLen(nQ)
  if s.dq0.len != nV:
    s.dq0.setLen(nV)
    s.k1v.setLen(nV)
    s.k2v.setLen(nV)
    s.k3v.setLen(nV)
    s.k4v.setLen(nV)

func qScale[T: SomeFloat](q: Quat[T]; s: T): Quat[T] {.inline.} =
  quat(q.x * s, q.y * s, q.z * s, q.w * s)

proc evalRk4DerivInPlace[T: SomeFloat](
  art: var Articulation[T];
  gravity: Vec3[T];
  qDot: var seq[T];
  ddq: var seq[T];
  basePosDot: var Vec3[T];
  baseRotDot: var Quat[T];
  baseAcc: var SpatialVec[T];
) =
  for j in 0 ..< ddq.len: ddq[j] = T(0)
  for j in 0 ..< qDot.len: qDot[j] = T(0)
  computeAba(art, gravity, baseAcc, ddq, dtImplicit = T(0))
  if art.floatingBase:
    basePosDot = rotate(art.baseRot, art.baseVel.lin)
    baseRotDot = qScale(
      art.baseRot * quat(art.baseVel.ang.x, art.baseVel.ang.y, art.baseVel.ang.z, T(0)),
      T(0.5),
    )
  else:
    basePosDot = zeroVec3[T]()
    baseRotDot = quat(T(0), T(0), T(0), T(0))
  for i in 0 ..< art.links.len:
    if i == 0 and art.floatingBase: continue
    let link = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      qDot[art.qOffset[i]] = art.dq[art.vOffset[i]]
    of ajSpherical:
      let qOff = art.qOffset[i]
      let vOff = art.vOffset[i]
      let qi = quat(art.q[qOff], art.q[qOff + 1], art.q[qOff + 2], art.q[qOff + 3])
      let qd = qScale(
        qi * quat(art.dq[vOff], art.dq[vOff + 1], art.dq[vOff + 2], T(0)),
        T(0.5),
      )
      qDot[qOff] = qd.x
      qDot[qOff + 1] = qd.y
      qDot[qOff + 2] = qd.z
      qDot[qOff + 3] = qd.w

proc applyRk4StageInPlace[T: SomeFloat](
  art: var Articulation[T];
  q0, dq0: seq[T];
  basePos0: Vec3[T]; baseRot0: Quat[T]; baseVel0: SpatialVec[T];
  qDot, ddq: seq[T];
  basePosDot: Vec3[T]; baseRotDot: Quat[T]; baseAcc: SpatialVec[T];
  h: T;
) =
  if art.floatingBase:
    art.basePos = basePos0 + basePosDot * h
    art.baseRot = normalize(quat(
      baseRot0.x + baseRotDot.x * h,
      baseRot0.y + baseRotDot.y * h,
      baseRot0.z + baseRotDot.z * h,
      baseRot0.w + baseRotDot.w * h,
    ))
    art.baseVel = baseVel0 + baseAcc * h
  for j in 0 ..< art.nV:
    art.dq[j] = dq0[j] + ddq[j] * h
  for i in 0 ..< art.links.len:
    if i == 0 and art.floatingBase: continue
    let link = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = art.qOffset[i]
      art.q[qOff] = q0[qOff] + qDot[qOff] * h
    of ajSpherical:
      let qOff = art.qOffset[i]
      let qn = normalize(quat(
        q0[qOff] + qDot[qOff] * h,
        q0[qOff + 1] + qDot[qOff + 1] * h,
        q0[qOff + 2] + qDot[qOff + 2] * h,
        q0[qOff + 3] + qDot[qOff + 3] * h,
      ))
      art.q[qOff] = qn.x
      art.q[qOff + 1] = qn.y
      art.q[qOff + 2] = qn.z
      art.q[qOff + 3] = qn.w

proc stepArticulationRk4ZeroAlloc*[T: SomeFloat](
  art: var Articulation[T];
  gravity: Vec3[T];
  dt: T;
  scratch: var ArtRk4Scratch[T];
) =
  if dt <= T(0) or art.links.len == 0: return
  scratch.ensureRk4Scratch(art.nQ, art.nV)
  for j in 0 ..< art.nQ: scratch.q0[j] = art.q[j]
  for j in 0 ..< art.nV: scratch.dq0[j] = art.dq[j]
  let bp0 = art.basePos
  let br0 = art.baseRot
  let bv0 = art.baseVel

  var bp1, bp2, bp3, bp4: Vec3[T]
  var br1, br2, br3, br4: Quat[T]
  var ba1, ba2, ba3, ba4: SpatialVec[T]

  evalRk4DerivInPlace(art, gravity, scratch.k1q, scratch.k1v, bp1, br1, ba1)
  applyRk4StageInPlace(art, scratch.q0, scratch.dq0, bp0, br0, bv0, scratch.k1q, scratch.k1v, bp1, br1, ba1, dt * T(0.5))
  evalRk4DerivInPlace(art, gravity, scratch.k2q, scratch.k2v, bp2, br2, ba2)
  applyRk4StageInPlace(art, scratch.q0, scratch.dq0, bp0, br0, bv0, scratch.k2q, scratch.k2v, bp2, br2, ba2, dt * T(0.5))
  evalRk4DerivInPlace(art, gravity, scratch.k3q, scratch.k3v, bp3, br3, ba3)
  applyRk4StageInPlace(art, scratch.q0, scratch.dq0, bp0, br0, bv0, scratch.k3q, scratch.k3v, bp3, br3, ba3, dt)
  evalRk4DerivInPlace(art, gravity, scratch.k4q, scratch.k4v, bp4, br4, ba4)

  let dt6 = dt / T(6)
  if art.floatingBase:
    art.basePos = bp0 + (bp1 + bp2 * T(2) + bp3 * T(2) + bp4) * dt6
    art.baseRot = normalize(quat(
      br0.x + (br1.x + T(2) * br2.x + T(2) * br3.x + br4.x) * dt6,
      br0.y + (br1.y + T(2) * br2.y + T(2) * br3.y + br4.y) * dt6,
      br0.z + (br1.z + T(2) * br2.z + T(2) * br3.z + br4.z) * dt6,
      br0.w + (br1.w + T(2) * br2.w + T(2) * br3.w + br4.w) * dt6,
    ))
    art.baseVel = bv0 + (ba1 + ba2 * T(2) + ba3 * T(2) + ba4) * dt6
  for j in 0 ..< art.nV:
    art.dq[j] = scratch.dq0[j] + (scratch.k1v[j] + T(2) * scratch.k2v[j] + T(2) * scratch.k3v[j] + scratch.k4v[j]) * dt6
  for i in 0 ..< art.links.len:
    if i == 0 and art.floatingBase: continue
    let link = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = art.qOffset[i]
      art.q[qOff] = scratch.q0[qOff] +
        (scratch.k1q[qOff] + T(2) * scratch.k2q[qOff] + T(2) * scratch.k3q[qOff] + scratch.k4q[qOff]) * dt6
    of ajSpherical:
      let qOff = art.qOffset[i]
      let qn = normalize(quat(
        scratch.q0[qOff] + (scratch.k1q[qOff] + T(2) * scratch.k2q[qOff] + T(2) * scratch.k3q[qOff] + scratch.k4q[qOff]) * dt6,
        scratch.q0[qOff + 1] + (scratch.k1q[qOff + 1] + T(2) * scratch.k2q[qOff + 1] + T(2) * scratch.k3q[qOff + 1] + scratch.k4q[qOff + 1]) * dt6,
        scratch.q0[qOff + 2] + (scratch.k1q[qOff + 2] + T(2) * scratch.k2q[qOff + 2] + T(2) * scratch.k3q[qOff + 2] + scratch.k4q[qOff + 2]) * dt6,
        scratch.q0[qOff + 3] + (scratch.k1q[qOff + 3] + T(2) * scratch.k2q[qOff + 3] + T(2) * scratch.k3q[qOff + 3] + scratch.k4q[qOff + 3]) * dt6,
      ))
      art.q[qOff] = qn.x
      art.q[qOff + 1] = qn.y
      art.q[qOff + 2] = qn.z
      art.q[qOff + 3] = qn.w
  art.forwardKinematics()

# ---------------------------------------------------------------------------
# Run Experiments
# ---------------------------------------------------------------------------

proc runExp1BoundaryViscosity() =
  echo "=== EXP 1: Boundary Viscosity Conservation & Tangential Shear (float64) ==="
  for centralMode in [true, false]:
    let label = if centralMode: "Central (Akinci 2012 / Monaghan-Cleary)" else: "Non-Central (XSPH tangential drag)"
    let sp = 0.05'f64
    var cfg = defaultPbfConfig[float64](sp)
    cfg.gravity = zeroVec3[float64]()
    cfg.supportScale = 2.1'f64
    var f = initPbfFluid[float64](cfg, 128)
    f.addFluidBox(vec3(-0.10'f64, 0.0'f64, -0.10'f64), 4, 4, 4)
    for i in 0 ..< f.vel.len:
      f.vel[i] = vec3(1.5'f64, 0.0'f64, 0.2'f64)

    var wCfg = defaultSolverConfig[float64]()
    wCfg.gravity = zeroVec3[float64]()
    var w = initWorld[float64](wCfg)
    var rDef = defaultBodyDef(sphereShape(0.08'f64), btDynamic, pos = vec3(0.0'f64, -0.09'f64, 0.0'f64), mass = 2.0'f64)
    rDef.linDamping = 0.0'f64
    rDef.angDamping = 0.0'f64
    let rb = w.createBody(rDef)
    let rbPts = sampleSphereBoundary(0.08'f64, sp)
    let rbPsi = computeAkinciPsi(rbPts, f.kernel, cfg.restDensity)

    let tetMesh = boxTetMesh[float64](2, 2, 2, vec3(0.12'f64, 0.12'f64, 0.12'f64))
    var sb = initTetSoftBody[float64](tetMesh, 500.0'f64, 1e4'f64, 0.3'f64)
    sb.origin = vec3(0.10'f64, 0.02'f64, -0.06'f64)
    let sbBind = buildSoftFluidBinding(sb, f)

    var art = makeTestArt2[float64](vec3(0.10'f64, 0.10'f64, 0.10'f64), 1000.0'f64, vec3(-0.02'f64, 0.22'f64, 0.0'f64))
    art.forwardKinematics()
    var ddqDummy = newSeq[float64](art.nV)
    var baseAccDummy: SpatialVec[float64]
    art.computeAba(zeroVec3[float64](), baseAccDummy, ddqDummy, dtImplicit = 0.0'f64)
    let artPts = sampleBoxBoundary(vec3(0.05'f64, 0.05'f64, 0.05'f64), sp)
    let artPsi = computeAkinciPsi(artPts, f.kernel, cfg.restDensity)

    let (pr0, lr0, ker0) = rigidMomentum(w, rb)
    let (ps0, ls0, kes0) = softMomentum(sb)
    let (pa0, la0, kea0) = artMomentum(art)
    let p0 = fluidLinearMomentum(f) + pr0 + ps0 + pa0
    let l0 = fluidAngularMomentum(f) + lr0 + ls0 + la0
    let ke0 = fluidKineticEnergy(f) + ker0 + kes0 + kea0

    let dt = 0.004'f64
    let nuB = 2.0'f64
    let mF = f.particleMass
    let invMF = 1.0'f64 / mF

    let rbIdx = w.arena.denseIndex(rb)
    let rbSim = w.arena.sims[rbIdx]
    var dLinRb = zeroVec3[float64]()
    var dAngRb = zeroVec3[float64]()
    var artImp = newSeq[SpatialVec[float64]](art.links.len)

    for i in 0 ..< f.pos.len:
      for b in 0 ..< rbPts.len:
        let xb = rbSim.pos + rotate(rbSim.rot, rbPts[b])
        let rArm = xb - rbSim.pos
        let vb = w.arena.states[rbIdx].linVel + cross(w.arena.states[rbIdx].angVel, rArm)
        let jImp = applyBoundaryViscosityPair(
          f.pos[i], f.vel[i], mF, cfg.restDensity,
          xb, vb, rbPsi[b], f.kernel, nuB, dt, cfg.restDensity, centralMode,
          invMF + rbSim.invMass,
        )
        if lengthSq(jImp) > 0.0'f64:
          f.vel[i] = f.vel[i] + jImp * invMF
          dLinRb = dLinRb - jImp * rbSim.invMass
          dAngRb = dAngRb - rbSim.invInertiaWorld * cross(rArm, jImp)
    w.arena.states[rbIdx].linVel = w.arena.states[rbIdx].linVel + dLinRb
    w.arena.states[rbIdx].angVel = w.arena.states[rbIdx].angVel + dAngRb

    for i in 0 ..< f.pos.len:
      for s in 0 ..< sbBind.triVerts.len:
        let tv = sbBind.triVerts[s]
        let bw = sbBind.baryWeights[s]
        let xb = sb.origin + sb.localPos[tv[0]] * bw[0] + sb.localPos[tv[1]] * bw[1] + sb.localPos[tv[2]] * bw[2]
        let vb = sb.vel[tv[0]] * bw[0] + sb.vel[tv[1]] * bw[1] + sb.vel[tv[2]] * bw[2]
        let wSoft = bw[0]*bw[0]*sb.invMass[tv[0]] + bw[1]*bw[1]*sb.invMass[tv[1]] + bw[2]*bw[2]*sb.invMass[tv[2]]
        let jImp = applyBoundaryViscosityPair(
          f.pos[i], f.vel[i], mF, cfg.restDensity,
          xb, vb, sbBind.restPsi[s], f.kernel, nuB, dt, cfg.restDensity, centralMode,
          invMF + wSoft,
        )
        if lengthSq(jImp) > 0.0'f64:
          f.vel[i] = f.vel[i] + jImp * invMF
          for k in 0 ..< 3:
            let vIdx = tv[k]
            sb.vel[vIdx] = sb.vel[vIdx] - jImp * (bw[k] * sb.invMass[vIdx])

    for i in 0 ..< f.pos.len:
      for l in 0 ..< art.links.len:
        let xW = art.xWorld[l]
        let eT = transpose(xW.E)
        for b in 0 ..< artPts.len:
          let xb = xW.r + eT * artPts[b]
          let vb = linkPointVelocityWorld(xW, art.v[l], xb)
          let jImp = applyBoundaryViscosityPair(
            f.pos[i], f.vel[i], mF, cfg.restDensity,
            xb, vb, artPsi[b], f.kernel, nuB, dt, cfg.restDensity, centralMode,
            invMF + 1.0'f64 / art.links[l].mass,
          )
          if lengthSq(jImp) > 0.0'f64:
            f.vel[i] = f.vel[i] + jImp * invMF
            artImp[l] = artImp[l] + worldPointWrenchInLink(xW, xb, -jImp)
    for l in 0 ..< art.links.len:
      if lengthSq(artImp[l].lin) > 0.0'f64 or lengthSq(artImp[l].ang) > 0.0'f64:
        art.applyImpulseFullTree(l, artImp[l])

    let (pr1, lr1, ker1) = rigidMomentum(w, rb)
    let (ps1, ls1, kes1) = softMomentum(sb)
    let (pa1, la1, kea1) = artMomentum(art)
    let p1 = fluidLinearMomentum(f) + pr1 + ps1 + pa1
    let l1 = fluidAngularMomentum(f) + lr1 + ls1 + la1
    let ke1 = fluidKineticEnergy(f) + ker1 + kes1 + kea1

    echo &"  [{label}]"
    echo &"    |dP| = {length(p1 - p0):.3e}  |dL| = {length(l1 - l0):.3e}  dKE = {ke1 - ke0:.6e} (passive={ke1 <= ke0})"
    echo &"    Rigid tangential drag vx={w.arena.states[rbIdx].linVel.x:.5f}, spin wz={w.arena.states[rbIdx].angVel.z:.5f}"
    echo &"    Soft  momentum Px={ps1.x:.5f}  Art momentum Px={pa1.x:.5f}"

proc runExp2SurfaceTensionAdhesion() =
  echo "\n=== EXP 2: Akinci (2013) Surface Tension (Cohesion+Curvature) & Adhesion (float64) ==="
  let sp = 0.05'f64
  var cfg = defaultPbfConfig[float64](sp)
  cfg.gravity = zeroVec3[float64]()
  cfg.supportScale = 2.1'f64
  cfg.vorticityEps = 0.0'f64
  cfg.xsphViscosity = 0.05'f64
  cfg.substeps = 1
  cfg.iterations = 4

  for includeCurvature in [false, true]:
    var f = initPbfFluid[float64](cfg, 216)
    f.addFluidBox(vec3(-0.125'f64, -0.125'f64, -0.125'f64), 6, 6, 6)
    let n = f.pos.len
    let h = f.kernel.h
    let m = f.particleMass
    let gamma = 0.8'f64
    let dt = 0.004'f64

    proc measureCubeToSphere(f: PbfFluidSystem[float64]): tuple[maxR, meanR, ratio: float64] =
      var com = zeroVec3[float64]()
      for p in f.pos: com = com + p
      com = com * (1.0'f64 / float64(f.pos.len))
      var sumR = 0.0'f64
      var maxR = 0.0'f64
      for p in f.pos:
        let r = length(p - com)
        sumR += r
        if r > maxR: maxR = r
      let meanR = sumR / float64(f.pos.len)
      (maxR, meanR, maxR / meanR)

    let initShape = measureCubeToSphere(f)
    let p0 = fluidLinearMomentum(f)
    let l0 = fluidAngularMomentum(f)

    var normals = newSeq[Vec3[float64]](n)
    var acc = newSeq[Vec3[float64]](n)
    for step in 0 ..< 80:
      var rho = newSeq[float64](n)
      for i in 0 ..< n:
        var rSum = m * f.kernel.wZero
        for j in 0 ..< n:
          if i == j: continue
          let r = length(f.pos[i] - f.pos[j])
          if r < h:
            rSum += m * evalW(f.kernel, r)
        rho[i] = max(rSum, 0.25'f64 * cfg.restDensity)
      for i in 0 ..< n:
        var ni = zeroVec3[float64]()
        for j in 0 ..< n:
          if i == j: continue
          let diff = f.pos[i] - f.pos[j]
          let r = length(diff)
          if r < h:
            ni = ni + evalGradW(f.kernel, diff, r) * (h * m / rho[j])
        normals[i] = ni
        acc[i] = zeroVec3[float64]()
      for i in 0 ..< n:
        for j in i + 1 ..< n:
          let diff = f.pos[i] - f.pos[j]
          let r = length(diff)
          if r < h and r > 1e-12'f64:
            let kij = 2.0'f64 * cfg.restDensity / (rho[i] + rho[j])
            let fCoh = diff * (-gamma * m * evalCohesionC(r, h) / r)
            var fPair = fCoh * kij
            if includeCurvature:
              let fCurv = (normals[i] - normals[j]) * (-gamma * kij)
              fPair = fPair + fCurv
            acc[i] = acc[i] + fPair
            acc[j] = acc[j] - fPair
      for i in 0 ..< n:
        f.vel[i] = f.vel[i] + acc[i] * dt
      f.step(dt)

    let endShape = measureCubeToSphere(f)
    let p1 = fluidLinearMomentum(f)
    let l1 = fluidAngularMomentum(f)
    let modeStr = if includeCurvature: "Cohesion + Curvature" else: "Pure Cohesion C(r)"
    echo &"  [{modeStr}] maxR/meanR: {initShape.ratio:.4f} -> {endShape.ratio:.4f} (maxR {initShape.maxR:.4f} -> {endShape.maxR:.4f})"
    echo &"    |dP| = {length(p1 - p0):.3e}  |dL| = {length(l1 - l0):.3e}"

  var fAdh = initPbfFluid[float64](cfg, 64)
  fAdh.addFluidBox(vec3(-0.05'f64, 0.06'f64, -0.05'f64), 3, 3, 3)
  var wCfg = defaultSolverConfig[float64]()
  wCfg.gravity = zeroVec3[float64]()
  var w = initWorld[float64](wCfg)
  var pDef = defaultBodyDef(boxShape(vec3(0.10'f64, 0.02'f64, 0.10'f64)), btDynamic, pos = vec3(0.0'f64, 0.0'f64, 0.0'f64), mass = 2.0'f64)
  let plate = w.createBody(pDef)
  let pPts = sampleBoxBoundary(vec3(0.10'f64, 0.02'f64, 0.10'f64), sp)
  let pPsi = computeAkinciPsi(pPts, fAdh.kernel, cfg.restDensity)
  let (pr0, lr0, _) = rigidMomentum(w, plate)
  let p0 = fluidLinearMomentum(fAdh) + pr0
  let l0 = fluidAngularMomentum(fAdh) + lr0
  let dIdx = w.arena.denseIndex(plate)
  let sim = w.arena.sims[dIdx]
  let beta = 1.0'f64
  let dt = 0.004'f64
  let mF = fAdh.particleMass
  let invMF = 1.0'f64 / mF
  var dLin = zeroVec3[float64]()
  var dAng = zeroVec3[float64]()
  for i in 0 ..< fAdh.pos.len:
    for b in 0 ..< pPts.len:
      let xb = sim.pos + rotate(sim.rot, pPts[b])
      let xib = fAdh.pos[i] - xb
      let r = length(xib)
      if r > 0.5'f64 * fAdh.kernel.h and r < fAdh.kernel.h:
        let jImp = xib * (-dt * beta * mF * pPsi[b] * evalAdhesionA(r, fAdh.kernel.h) / r)
        fAdh.vel[i] = fAdh.vel[i] + jImp * invMF
        dLin = dLin - jImp * sim.invMass
        dAng = dAng - sim.invInertiaWorld * cross(xb - sim.pos, jImp)
  w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + dLin
  w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + dAng
  let (pr1, lr1, _) = rigidMomentum(w, plate)
  let p1 = fluidLinearMomentum(fAdh) + pr1
  let l1 = fluidAngularMomentum(fAdh) + lr1
  echo &"  [Fluid-Rigid Adhesion A(r)] |dP| = {length(p1 - p0):.3e}  |dL| = {length(l1 - l0):.3e}  plate vy={w.arena.states[dIdx].linVel.y:.6f}"

proc runExp3RigidArtContact() =
  echo "\n=== EXP 3: Direct Rigid-Articulation 2-Way Contact (Exact Featherstone K_L, float64) ==="
  var wCfg = defaultSolverConfig[float64]()
  wCfg.gravity = zeroVec3[float64]()
  var w = initWorld[float64](wCfg)
  var rDef = defaultBodyDef(sphereShape(0.1'f64), btDynamic, pos = vec3(0.45'f64, 0.05'f64, 0.0'f64), mass = 2.0'f64)
  rDef.linVel = vec3(-3.0'f64, 0.5'f64, 0.0'f64)
  let rb = w.createBody(rDef)

  var art = makeTestArt2[float64](vec3(0.20'f64, 0.12'f64, 0.12'f64), 1000.0'f64, vec3(0.0'f64, 0.0'f64, 0.0'f64))
  art.forwardKinematics()
  var ddqDummy = newSeq[float64](art.nV)
  var baseAccDummy: SpatialVec[float64]
  art.computeAba(zeroVec3[float64](), baseAccDummy, ddqDummy, dtImplicit = 0.0'f64)
  var kDiag: seq[Mat6[float64]]
  var kFull: seq[Mat6[float64]]
  var dvBuf: seq[SpatialVec[float64]]
  art.precomputeSpatialInvInertia(kDiag, kFull, dvBuf, computeCrossLinks = false)
  let kLink1 = kDiag[1]

  let contactPt = vec3(0.35'f64, 0.03'f64, 0.0'f64)
  let normalOnRigid = vec3(1.0'f64, 0.0'f64, 0.0'f64)
  let eTarget = 0.75'f64

  let (pr0, lr0, ker0) = rigidMomentum(w, rb)
  let (pa0, la0, kea0) = artMomentum(art)
  let vnBefore = dot(
    w.arena.states[w.arena.denseIndex(rb)].linVel + cross(w.arena.states[w.arena.denseIndex(rb)].angVel, contactPt - w.arena.sims[w.arena.denseIndex(rb)].pos) -
    linkPointVelocityWorld(art.xWorld[1], art.v[1], contactPt),
    normalOnRigid,
  )

  let hit = applyRigidArtContactImpulse(w, rb, art, 1, kLink1, contactPt, normalOnRigid, restitution = eTarget, friction = 0.3'f64)
  let (pr1, lr1, ker1) = rigidMomentum(w, rb)
  let (pa1, la1, kea1) = artMomentum(art)
  let vnAfter = dot(
    w.arena.states[w.arena.denseIndex(rb)].linVel + cross(w.arena.states[w.arena.denseIndex(rb)].angVel, contactPt - w.arena.sims[w.arena.denseIndex(rb)].pos) -
    linkPointVelocityWorld(art.xWorld[1], art.v[1], contactPt),
    normalOnRigid,
  )
  let eMeasured = -vnAfter / vnBefore
  echo &"  hit={hit}  |dP| = {length((pr1 + pa1) - (pr0 + pa0)):.3e}  |dL| = {length((lr1 + la1) - (lr0 + la0)):.3e}"
  echo &"  restitution: target={eTarget:.4f} measured={eMeasured:.6f} err={abs(eMeasured - eTarget):.3e}"
  echo &"  KE: {ker0 + kea0:.6f} -> {ker1 + kea1:.6f} (passive={(ker1 + kea1) <= (ker0 + kea0) + 1e-12})"

proc runExp4ArtRk4ZeroAlloc() =
  echo "\n=== EXP 4: Zero-Alloc ArtRk4Scratch[T] Verification (float64) ==="
  proc makeTestArt3(): Articulation[float64] =
    result = initArticulation[float64](floatingBase = true)
    let halfExt = vec3(0.10'f64, 0.05'f64, 0.05'f64)
    let ib = boxInertia(1.5'f64, halfExt)
    let I3 = mat3FromColumns(vec3(ib.x, 0.0'f64, 0.0'f64), vec3(0.0'f64, ib.y, 0.0'f64), vec3(0.0'f64, 0.0'f64, ib.z))
    for k in 0 ..< 3:
      var def: ArtLinkDef[float64]
      def.parent = int32(k - 1)
      def.jointKind = if k == 0: ajFixed elif k == 1: ajRevolute else: ajSpherical
      def.mass = 1.5'f64
      def.inertiaCom = I3
      def.com = zeroVec3[float64]()
      def.axis = vec3(0.0'f64, 0.0'f64, 1.0'f64)
      def.xTree = if k == 0: SpatialTransform[float64](E: identity3[float64](), r: zeroVec3[float64]())
                  else: SpatialTransform[float64](E: identity3[float64](), r: vec3(0.21'f64, 0.0'f64, 0.0'f64))
      discard result.addLink(def)
    result.basePos = zeroVec3[float64]()
    result.baseRot = identityQuat[float64]()
    result.finalizeArticulation()
    result.baseVel = spatialVec(vec3(0.4'f64, -0.3'f64, 0.5'f64), vec3(0.2'f64, 0.1'f64, -0.15'f64))
    result.dq[0] = 0.8'f64
    result.dq[1] = -0.5'f64
    result.dq[2] = 0.3'f64
    result.dq[3] = 0.2'f64
    result.forwardKinematics()

  var aRef = makeTestArt3()
  var aOpt = makeTestArt3()
  var scratch: ArtRk4Scratch[float64]
  let g = vec3(0.0'f64, -9.81'f64, 0.0'f64)
  let dt = 1.0'f64 / 240.0'f64

  aRef.stepArticulationRk4(g, dt)
  aOpt.stepArticulationRk4ZeroAlloc(g, dt, scratch)

  let nSteps = 100
  let allocRef = measureAllocDelta:
    for _ in 0 ..< nSteps:
      aRef.stepArticulationRk4(g, dt)
  let allocOpt = measureAllocDelta:
    for _ in 0 ..< nSteps:
      aOpt.stepArticulationRk4ZeroAlloc(g, dt, scratch)

  var maxDiff = 0.0'f64
  maxDiff = max(maxDiff, length(aRef.basePos - aOpt.basePos))
  maxDiff = max(maxDiff, abs(aRef.baseRot.x - aOpt.baseRot.x) + abs(aRef.baseRot.w - aOpt.baseRot.w))
  for j in 0 ..< aRef.nQ: maxDiff = max(maxDiff, abs(aRef.q[j] - aOpt.q[j]))
  for j in 0 ..< aRef.nV: maxDiff = max(maxDiff, abs(aRef.dq[j] - aOpt.dq[j]))

  echo &"  stepArticulationRk4:          {float64(allocRef.allocs)/float64(nSteps):.2f} allocs/step"
  echo &"  stepArticulationRk4ZeroAlloc: {float64(allocOpt.allocs)/float64(nSteps):.2f} allocs/step"
  echo &"  max state diff vs ref:        {maxDiff:.3e} (bitwiseExact={maxDiff == 0.0'f64})"

proc runExp5MortonScaleBench() =
  echo "\n=== EXP 5: Large-Scale 3D PBF Morton Z-Order Cache-Locality Benchmark (float32) ==="
  for dims in [(20, 20, 20), (32, 24, 21), (32, 32, 32)]:
    let (nx, ny, nz) = dims
    let nPart = nx * ny * nz
    let sp = 0.05'f32
    let dt = 1.0'f32 / 60.0'f32
    let warmup = 6
    let frames = 12

    proc buildFluid(mortonInterval: int): PbfFluidSystem[float32] =
      var cfg = defaultPbfConfig[float32](sp)
      cfg.supportScale = 2.1'f32
      cfg.kernelKind = fkWendlandC2
      cfg.solverMode = psmJacobi
      cfg.substeps = 1
      cfg.iterations = 4
      cfg.vorticityEps = 0.01'f32
      cfg.mortonSortInterval = mortonInterval
      result = initPbfFluid[float32](cfg, nPart)
      result.addFluidBox(zeroVec3[float32](), nx, ny, nz)
      let tank = sampleTankBoundary(
        zeroVec3[float32](),
        vec3(float32(nx + 12) * sp, float32(ny + 8) * sp, float32(nz) * sp),
        sp, layers = 1, openTop = true,
      )
      result.setStaticBoundaries(tank)
      result.reserveFluidScratch(result.pos.len, tank.len, 8)

    for mInt in [0, 8]:
      var fSer = buildFluid(mInt)
      for _ in 0 ..< warmup: fSer.step(dt)
      var tSer = newSeq[float64](frames)
      let allocSer = measureAllocDelta:
        for fr in 0 ..< frames:
          let t0 = getMonoTime()
          fSer.step(dt)
          let t1 = getMonoTime()
          tSer[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
      let sSer = computeBenchStats(tSer)

      var fPar = buildFluid(mInt)
      var pool = initForkJoinPool(8)
      for _ in 0 ..< warmup: fPar.stepParallel(dt, pool)
      var tPar = newSeq[float64](frames)
      let allocPar = measureAllocDelta:
        for fr in 0 ..< frames:
          let t0 = getMonoTime()
          fPar.stepParallel(dt, pool)
          let t1 = getMonoTime()
          tPar[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
      pool.shutdown()
      let sPar = computeBenchStats(tPar)
      let speedup = sSer.medianMs / max(sPar.medianMs, 1e-9)
      echo &"  N={nPart:5d} morton={mInt} | Ser med={sSer.medianMs:6.2f} ms (alloc={float64(allocSer.allocs)/float64(frames):.2f}) | T=8 med={sPar.medianMs:6.2f} ms ({speedup:.2f}x, alloc={float64(allocPar.allocs)/float64(frames):.2f})"

runExp1BoundaryViscosity()
runExp2SurfaceTensionAdhesion()
runExp3RigidArtContact()
runExp4ArtRk4ZeroAlloc()
runExp5MortonScaleBench()
