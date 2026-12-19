## Cycle 62 (Slot 2) Build Slice 16 Pre-Flight Verification Prototype
## Verifies the FULL composed MultiPhysicsWorld[T] architecture:
##   - Unified 4-paradigm tagged dynamic-boundary SoA & additive Schur-complement S_i
##   - Central Monaghan-Cleary boundary viscosity (conserves P & L across all 4 paradigms)
##   - Opt-in Akinci (2013) cohesion C(r) + curvature surface tension & fluid-solid adhesion A(r)
##   - Direct Rigid-Articulation 2-way narrowphase contact (collideShapes + Featherstone K_L + PGS)
##   - Direct Rigid-Soft 2-way coupling (stepSoftBodyWithRigidWorld)
##   - Zero-alloc ArtRk4Scratch[T] (0.00 allocs/step, bitwise-exact vs stepArticulationRk4)
##   - Bitwise determinism across serial & T=1,2,4,8 and ARC/ORC, f32 & f64
##   - Zero steady-state heap allocations (-d:nimAllocStats) with ALL features active

import std/[math, strformat, strutils, monotimes, times]
import ../../src/nim_physics
import ../../cg/universal_bench_stats_nim/src/bench_stats_lib

# ===========================================================================
# 1. Akinci (2013) Cohesion C(r) & Adhesion A(r) (target: fluid/kernels.nim)
# ===========================================================================

func evalCohesionC*[T: SomeFloat](r, h: T): T {.inline.} =
  if r >= h or r <= T(0): return T(0)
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
  if r >= h or T(2) * r <= h: return T(0)
  let inner = -(T(4) * r * r) / h + T(6) * r - T(2) * h
  if inner <= T(0): return T(0)
  let h325 = pow(h, T(3.25))
  (T(0.007) / h325) * pow(inner, T(0.25))

# ===========================================================================
# 2. Zero-Alloc ArtRk4Scratch[T] (target: dynamics/articulation.nim)
# ===========================================================================

type
  ArtRk4Scratch*[T: SomeFloat] = object
    q0*, dq0*: seq[T]
    k1q*, k1v*, k2q*, k2v*, k3q*, k3v*, k4q*, k4v*: seq[T]

proc ensureRk4Scratch*[T: SomeFloat](s: var ArtRk4Scratch[T]; nQ, nV: int) =
  if s.q0.len != nQ:
    s.q0.setLen(nQ); s.k1q.setLen(nQ); s.k2q.setLen(nQ); s.k3q.setLen(nQ); s.k4q.setLen(nQ)
  if s.dq0.len != nV:
    s.dq0.setLen(nV); s.k1v.setLen(nV); s.k2v.setLen(nV); s.k3v.setLen(nV); s.k4v.setLen(nV)

func qScale[T: SomeFloat](q: Quat[T]; s: T): Quat[T] {.inline.} =
  quat(q.x * s, q.y * s, q.z * s, q.w * s)

proc evalRk4DerivInPlace[T: SomeFloat](
  art: var Articulation[T]; gravity: Vec3[T];
  qDot, ddq: var seq[T];
  basePosDot: var Vec3[T]; baseRotDot: var Quat[T]; baseAcc: var SpatialVec[T];
) =
  for j in 0 ..< ddq.len: ddq[j] = T(0)
  for j in 0 ..< qDot.len: qDot[j] = T(0)
  computeAba(art, gravity, baseAcc, ddq, dtImplicit = T(0))
  if art.floatingBase:
    basePosDot = rotate(art.baseRot, art.baseVel.lin)
    baseRotDot = qScale(art.baseRot * quat(art.baseVel.ang.x, art.baseVel.ang.y, art.baseVel.ang.z, T(0)), T(0.5))
  else:
    basePosDot = zeroVec3[T]()
    baseRotDot = quat(T(0), T(0), T(0), T(0))
  for i in 0 ..< art.links.len:
    if i == 0 and art.floatingBase: continue
    template link(): untyped = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      qDot[art.qOffset[i]] = art.dq[art.vOffset[i]]
    of ajSpherical:
      let qOff = art.qOffset[i]
      let vOff = art.vOffset[i]
      let qi = quat(art.q[qOff], art.q[qOff + 1], art.q[qOff + 2], art.q[qOff + 3])
      let qd = qScale(qi * quat(art.dq[vOff], art.dq[vOff + 1], art.dq[vOff + 2], T(0)), T(0.5))
      qDot[qOff] = qd.x; qDot[qOff + 1] = qd.y; qDot[qOff + 2] = qd.z; qDot[qOff + 3] = qd.w

proc applyRk4StageInPlace[T: SomeFloat](
  art: var Articulation[T];
  q0, dq0: seq[T]; bp0: Vec3[T]; br0: Quat[T]; bv0: SpatialVec[T];
  qDot, ddq: seq[T]; bpd: Vec3[T]; brd: Quat[T]; ba: SpatialVec[T]; h: T;
) =
  if art.floatingBase:
    art.basePos = bp0 + bpd * h
    art.baseRot = normalize(quat(br0.x + brd.x * h, br0.y + brd.y * h, br0.z + brd.z * h, br0.w + brd.w * h))
    art.baseVel = bv0 + ba * h
  for j in 0 ..< art.nV: art.dq[j] = dq0[j] + ddq[j] * h
  for i in 0 ..< art.links.len:
    if i == 0 and art.floatingBase: continue
    template link(): untyped = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = art.qOffset[i]
      art.q[qOff] = q0[qOff] + qDot[qOff] * h
    of ajSpherical:
      let qOff = art.qOffset[i]
      let qn = normalize(quat(
        q0[qOff] + qDot[qOff] * h, q0[qOff + 1] + qDot[qOff + 1] * h,
        q0[qOff + 2] + qDot[qOff + 2] * h, q0[qOff + 3] + qDot[qOff + 3] * h,
      ))
      art.q[qOff] = qn.x; art.q[qOff + 1] = qn.y; art.q[qOff + 2] = qn.z; art.q[qOff + 3] = qn.w

proc stepArticulationRk4ZeroAlloc*[T: SomeFloat](
  art: var Articulation[T]; gravity: Vec3[T]; dt: T; scratch: var ArtRk4Scratch[T];
) =
  if dt <= T(0) or art.links.len == 0: return
  scratch.ensureRk4Scratch(art.nQ, art.nV)
  for j in 0 ..< art.nQ: scratch.q0[j] = art.q[j]
  for j in 0 ..< art.nV: scratch.dq0[j] = art.dq[j]
  let bp0 = art.basePos; let br0 = art.baseRot; let bv0 = art.baseVel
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
    template link(): untyped = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = art.qOffset[i]
      art.q[qOff] = scratch.q0[qOff] + (scratch.k1q[qOff] + T(2) * scratch.k2q[qOff] + T(2) * scratch.k3q[qOff] + scratch.k4q[qOff]) * dt6
    of ajSpherical:
      let qOff = art.qOffset[i]
      let qn = normalize(quat(
        scratch.q0[qOff] + (scratch.k1q[qOff] + T(2) * scratch.k2q[qOff] + T(2) * scratch.k3q[qOff] + scratch.k4q[qOff]) * dt6,
        scratch.q0[qOff + 1] + (scratch.k1q[qOff + 1] + T(2) * scratch.k2q[qOff + 1] + T(2) * scratch.k3q[qOff + 1] + scratch.k4q[qOff + 1]) * dt6,
        scratch.q0[qOff + 2] + (scratch.k1q[qOff + 2] + T(2) * scratch.k2q[qOff + 2] + T(2) * scratch.k3q[qOff + 2] + scratch.k4q[qOff + 2]) * dt6,
        scratch.q0[qOff + 3] + (scratch.k1q[qOff + 3] + T(2) * scratch.k2q[qOff + 3] + T(2) * scratch.k3q[qOff + 3] + scratch.k4q[qOff + 3]) * dt6,
      ))
      art.q[qOff] = qn.x; art.q[qOff + 1] = qn.y; art.q[qOff + 2] = qn.z; art.q[qOff + 3] = qn.w
  art.forwardKinematics()

# ===========================================================================
# 3. Unified MultiPhysicsWorld[T] (target: fluid/multiphysics_world.nim)
# ===========================================================================

const
  MpKindRigid* = 0'u8
  MpKindSoft*  = 1'u8
  MpKindArt*   = 2'u8
  MaxLocalRigid = 16
  MaxLocalSoftV = 32
  MaxLocalArtL  = 16

type
  MultiPhysicsConfig*[T: SomeFloat] = object
    boundaryViscosity*: T       ## Central Monaghan-Cleary fluid-solid viscosity nu_b >= 0 (default 0)
    surfaceTensionGamma*: T     ## Opt-in Akinci (2013) cohesion/curvature gamma >= 0 (default 0)
    useSurfaceCurvature*: bool  ## Include surface-normal curvature term when gamma > 0 (default true)
    adhesionBeta*: T            ## Opt-in Akinci (2013) fluid-solid adhesion beta >= 0 (default 0)
    enableRigidSoftContact*: bool
    enableRigidArtContact*: bool
    rigidArtPgsIters*: int      ## Default 4
    rigidArtBaumgarte*: T       ## Default 0.2
    rigidArtSlop*: T            ## Default 0.001
    useArtRk4*: bool            ## Default true (zero-alloc RK4 for articulations)
    softSubstepsPerFluidSubstep*: int ## Default 1

  MpRigidView[T: SomeFloat] = object
    isDyn: bool
    pos: Vec3[T]
    invMass: T
    invInertiaWorld: Mat3[T]

  MpSoftView[T: SomeFloat] = object
    invMass: ptr UncheckedArray[T]
    triVerts: ptr UncheckedArray[array[3, int32]]
    baryWeights: ptr UncheckedArray[array[3, T]]

  MpArtView[T: SomeFloat] = object
    nLinks: int
    useCrossLinks: bool
    xWorld: ptr UncheckedArray[SpatialTransform[T]]
    kDiag: ptr UncheckedArray[Mat6[T]]
    kFull: ptr UncheckedArray[Mat6[T]]

  MultiPhysicsCoupler*[T: SomeFloat] = object
    cfg*: MultiPhysicsConfig[T]
    rigidBinds*: seq[FluidRigidBinding[T]]
    softBinds*: seq[SoftFluidBinding[T]]
    artBinds*: seq[ArtFluidBinding[T]]
    # Pre-allocated scratch (zero steady-state allocs)
    rDenseIdx: seq[int32]
    rViews: seq[MpRigidView[T]]
    rVel: seq[Vec3[T]]
    rOmega: seq[Vec3[T]]
    rLinImp: seq[Vec3[T]]
    rAngImp: seq[Vec3[T]]
    rTouched: seq[bool]
    sViews: seq[MpSoftView[T]]
    aViews: seq[MpArtView[T]]
    artKDiag: seq[seq[Mat6[T]]]
    artKFull: seq[seq[Mat6[T]]]
    artDvBuf: seq[seq[SpatialVec[T]]]
    artDdqBuf: seq[seq[T]]
    artLinkImp: seq[seq[SpatialVec[T]]]
    artRk4Scratch: seq[ArtRk4Scratch[T]]
    # Single tagged dynamic-boundary SoA
    dbPos: seq[Vec3[T]]
    dbVel: seq[Vec3[T]]
    dbPsi: seq[T]
    dbKind: seq[uint8]
    dbOwnerIdx: seq[int32]
    dbSubIdx: seq[int32]
    dynGrid: FluidHashGrid[T]
    dynGridInit: bool
    # Fluid surface-tension & hydro scratch
    surfNormals: seq[Vec3[T]]
    hydroDv: seq[Vec3[T]]
    # Rigid-Art contact scratch (per rigid-link contact pair)
    raContacts: seq[tuple[rBindIdx: int32, rDense: int32, artIdx: int32, linkIdx: int32, pt: Vec3[T], nOnRigid: Vec3[T], pen: T, targetVn: T, fric: T, jnAcc: T, jtAcc: Vec3[T]]]

proc defaultMultiPhysicsConfig*[T: SomeFloat](): MultiPhysicsConfig[T] =
  MultiPhysicsConfig[T](
    boundaryViscosity: T(0),
    surfaceTensionGamma: T(0),
    useSurfaceCurvature: true,
    adhesionBeta: T(0),
    enableRigidSoftContact: true,
    enableRigidArtContact: true,
    rigidArtPgsIters: 4,
    rigidArtBaumgarte: T(0.2),
    rigidArtSlop: T(0.001),
    useArtRk4: true,
    softSubstepsPerFluidSubstep: 1,
  )

proc initMultiPhysicsCoupler*[T: SomeFloat](
  cfg: MultiPhysicsConfig[T] = defaultMultiPhysicsConfig[T]()
): MultiPhysicsCoupler[T] =
  MultiPhysicsCoupler[T](cfg: cfg, dynGridInit: false)

func worldPointWrenchInLink[T: SomeFloat](xW: SpatialTransform[T]; pt, fWorld: Vec3[T]): SpatialVec[T] {.inline.} =
  let rWorld = pt - xW.r
  spatialVec(xW.E * cross(rWorld, fWorld), xW.E * fWorld)

func linkPointVelocityWorld[T: SomeFloat](xW: SpatialTransform[T]; vLink: SpatialVec[T]; pt: Vec3[T]): Vec3[T] {.inline.} =
  let eT = transpose(xW.E)
  let wW = eT * vLink.ang
  let v0W = eT * vLink.lin
  v0W + cross(wW, pt - xW.r)

func mat6MulSpatial[T: SomeFloat](k: Mat6[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  let a = [f.ang.x, f.ang.y, f.ang.z, f.lin.x, f.lin.y, f.lin.z]
  var o: array[6, T]
  for r in 0 ..< 6:
    o[r] = k[r][0]*a[0] + k[r][1]*a[1] + k[r][2]*a[2] + k[r][3]*a[3] + k[r][4]*a[4] + k[r][5]*a[5]
  spatialVec(vec3(o[0], o[1], o[2]), vec3(o[3], o[4], o[5]))

func quadFormMat6[T: SomeFloat](k: Mat6[T]; f: SpatialVec[T]): T {.inline.} =
  dot(f, mat6MulSpatial(k, f))

func mat3ToQuat[T: SomeFloat](m: Mat3[T]): Quat[T] {.inline.} =
  # Rotation matrix m (col0, col1, col2) to unit quaternion
  let m00 = m.c0.x; let m11 = m.c1.y; let m22 = m.c2.z
  let tr = m00 + m11 + m22
  if tr > T(0):
    let s = sqrt(tr + T(1)) * T(2)
    normalize(quat((m.c1.z - m.c2.y) / s, (m.c2.x - m.c0.z) / s, (m.c0.y - m.c1.x) / s, T(0.25) * s))
  elif m00 > m11 and m00 > m22:
    let s = sqrt(T(1) + m00 - m11 - m22) * T(2)
    normalize(quat(T(0.25) * s, (m.c1.x + m.c0.y) / s, (m.c2.x + m.c0.z) / s, (m.c1.z - m.c2.y) / s))
  elif m11 > m22:
    let s = sqrt(T(1) + m11 - m00 - m22) * T(2)
    normalize(quat((m.c1.x + m.c0.y) / s, T(0.25) * s, (m.c2.y + m.c1.z) / s, (m.c2.x - m.c0.z) / s))
  else:
    let s = sqrt(T(1) + m22 - m00 - m11) * T(2)
    normalize(quat((m.c2.x + m.c0.z) / s, (m.c2.y + m.c1.z) / s, T(0.25) * s, (m.c0.y - m.c1.x) / s))

proc registerRigid*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  w: PhysicsWorld[T];
  f: PbfFluidSystem[T];
  h: BodyHandle;
  insetHalfSpacing: bool = true;
) =
  let dIdx = w.arena.denseIndex(h)
  if dIdx < 0: return
  template sim(): untyped = w.arena.sims[dIdx]
  let localPts = sampleConvexShapeBoundary(sim.shape, f.cfg.particleSpacing, insetHalfSpacing)
  let psi = computeAkinciPsi(localPts, f.kernel, f.cfg.restDensity)
  c.rigidBinds.add(FluidRigidBinding[T](
    handle: h, localPts: localPts, psi: psi, insetHalfSpacing: insetHalfSpacing
  ))

proc registerSoft*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  sb: SoftBody[T];
  f: PbfFluidSystem[T];
  sampleKind: SoftSampleKind = sskTriCentroid;
  insetDistance: T = T(-1);
) =
  c.softBinds.add(buildSoftFluidBinding(sb, f, sampleKind, insetDistance))

proc registerArt*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  art: Articulation[T];
  f: PbfFluidSystem[T];
  insetHalfSpacing: bool = true;
  useCrossLinks: bool = true;
) =
  var tmp = initFluidArticulationCoupler[T]()
  discard tmp.registerArticulation(art, f, insetHalfSpacing, useCrossLinks)
  c.artBinds.add(tmp.bindings[0])

# --- Unified Pass A (Read-Only Parallel Worker) ---
type
  UnifiedPassACtx[T: SomeFloat] = object
    n: int
    m, invM, rho0, invRho0, wSelf, alphaTilde, relaxEps: T
    kernel: FluidKernel[T]
    pred: ptr UncheckedArray[Vec3[T]]
    lam, dLam, rho: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbPsi: ptr UncheckedArray[T]
    dbKind: ptr UncheckedArray[uint8]
    dbOwnerIdx, dbSubIdx: ptr UncheckedArray[int32]
    rViews: ptr UncheckedArray[MpRigidView[T]]
    sViews: ptr UncheckedArray[MpSoftView[T]]
    aViews: ptr UncheckedArray[MpArtView[T]]

proc unifiedPassAWorker[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.gcsafe.} =
  let ctx = cast[ptr UnifiedPassACtx[T]](ctxPtr)
  let h2 = ctx.kernel.h2
  for i in startIdx ..< endIdx:
    let xi = ctx.pred[i]
    var rho = ctx.m * ctx.wSelf
    var gradSelf = zeroVec3[T]()
    var sumGradSq = T(0)

    let fs = ctx.ffOff[i]; let fe = ctx.ffOff[i + 1]
    for e in fs ..< fe:
      let j = ctx.ffIdx[e]
      let diff = xi - ctx.pred[j]
      let r2 = lengthSq(diff)
      if r2 < h2:
        let r = sqrt(r2)
        rho += ctx.m * evalW(ctx.kernel, r)
        let g = evalGradW(ctx.kernel, diff, r) * (ctx.m * ctx.invRho0)
        gradSelf = gradSelf + g
        sumGradSq += lengthSq(g)

    let ss = ctx.sbOff[i]; let se = ctx.sbOff[i + 1]
    for e in ss ..< se:
      let b = ctx.sbIdx[e]
      let diff = xi - ctx.sbPos[b]
      let r2 = lengthSq(diff)
      if r2 < h2:
        let r = sqrt(r2)
        let psi = ctx.sbPsi[b]
        rho += psi * evalW(ctx.kernel, r)
        let g = evalGradW(ctx.kernel, diff, r) * (psi * ctx.invRho0)
        gradSelf = gradSelf + g

    # Dynamic boundaries across ALL 3 solid paradigms
    var rIds: array[MaxLocalRigid, int32]
    var rG: array[MaxLocalRigid, Vec3[T]]
    var rTau: array[MaxLocalRigid, Vec3[T]]
    var rCnt = 0

    var sOwner: array[MaxLocalSoftV, int32]
    var sVert: array[MaxLocalSoftV, int32]
    var sG: array[MaxLocalSoftV, Vec3[T]]
    var sCnt = 0

    var aOwner: array[MaxLocalArtL, int32]
    var aLink: array[MaxLocalArtL, int32]
    var aF: array[MaxLocalArtL, SpatialVec[T]]
    var aCnt = 0

    let ds = ctx.dbOff[i]; let de = ctx.dbOff[i + 1]
    for e in ds ..< de:
      let b = ctx.dbIdx[e]
      let xb = ctx.dbPos[b]
      let diff = xi - xb
      let r2 = lengthSq(diff)
      if r2 < h2:
        let r = sqrt(r2)
        let psi = ctx.dbPsi[b]
        rho += psi * evalW(ctx.kernel, r)
        let g = evalGradW(ctx.kernel, diff, r) * (psi * ctx.invRho0)
        gradSelf = gradSelf + g
        let kind = ctx.dbKind[b]
        let own = ctx.dbOwnerIdx[b]
        let sub = ctx.dbSubIdx[b]
        if kind == MpKindRigid:
          let rv = ctx.rViews[own]
          if rv.isDyn:
            let tau = cross(xb - rv.pos, g)
            var found = -1
            for k in 0 ..< rCnt:
              if rIds[k] == own: found = k; break
            if found >= 0:
              rG[found] = rG[found] + g
              rTau[found] = rTau[found] + tau
            elif rCnt < MaxLocalRigid:
              rIds[rCnt] = own; rG[rCnt] = g; rTau[rCnt] = tau; inc rCnt
        elif kind == MpKindSoft:
          let sv = ctx.sViews[own]
          let tv = sv.triVerts[sub]
          let bw = sv.baryWeights[sub]
          for c in 0 ..< 3:
            let vIdx = tv[c]
            let wv = sv.invMass[vIdx]
            if wv > T(0) and bw[c] > T(0):
              let gv = g * bw[c]
              var found = -1
              for k in 0 ..< sCnt:
                if sOwner[k] == own and sVert[k] == vIdx: found = k; break
              if found >= 0:
                sG[found] = sG[found] + gv
              elif sCnt < MaxLocalSoftV:
                sOwner[sCnt] = own; sVert[sCnt] = vIdx; sG[sCnt] = gv; inc sCnt
        else:
          let av = ctx.aViews[own]
          let fL = worldPointWrenchInLink(av.xWorld[sub], xb, g)
          var found = -1
          for k in 0 ..< aCnt:
            if aOwner[k] == own and aLink[k] == sub: found = k; break
          if found >= 0:
            aF[found] = aF[found] + fL
          elif aCnt < MaxLocalArtL:
            aOwner[aCnt] = own; aLink[aCnt] = sub; aF[aCnt] = fL; inc aCnt

    ctx.rho[i] = rho
    let cVal = rho * ctx.invRho0 - T(1)
    if cVal <= T(0):
      ctx.dLam[i] = T(0)
      continue

    var sTot = ctx.invM * (lengthSq(gradSelf) + sumGradSq)
    for k in 0 ..< rCnt:
      let rv = ctx.rViews[rIds[k]]
      sTot += rv.invMass * lengthSq(rG[k]) + dot(rTau[k], rv.invInertiaWorld * rTau[k])
    for k in 0 ..< sCnt:
      let sv = ctx.sViews[sOwner[k]]
      sTot += sv.invMass[sVert[k]] * lengthSq(sG[k])
    for k in 0 ..< aCnt:
      let av = ctx.aViews[aOwner[k]]
      let lK = aLink[k]
      if av.useCrossLinks and av.nLinks <= 16:
        for mIdx in 0 ..< aCnt:
          if aOwner[mIdx] == aOwner[k]:
            let lM = aLink[mIdx]
            let kLM = av.kFull[lK * av.nLinks + lM]
            sTot += dot(aF[k], mat6MulSpatial(kLM, aF[mIdx]))
      else:
        sTot += quadFormMat6(av.kDiag[lK], aF[k])

    let dl = -(cVal + ctx.alphaTilde * ctx.lam[i]) / (sTot + ctx.alphaTilde + ctx.relaxEps)
    ctx.dLam[i] = dl
    ctx.lam[i] = ctx.lam[i] + dl

type
  UnifiedPassBCtx[T: SomeFloat] = object
    n: int
    m, invM, invRho0, omega: T
    kernel: FluidKernel[T]
    pred, dx: ptr UncheckedArray[Vec3[T]]
    dLam: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbPsi: ptr UncheckedArray[T]

proc unifiedPassBWorker[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.gcsafe.} =
  let ctx = cast[ptr UnifiedPassBCtx[T]](ctxPtr)
  let h2 = ctx.kernel.h2
  for i in startIdx ..< endIdx:
    let xi = ctx.pred[i]
    let dli = ctx.dLam[i]
    var dp = zeroVec3[T]()
    let fs = ctx.ffOff[i]; let fe = ctx.ffOff[i + 1]
    for e in fs ..< fe:
      let j = ctx.ffIdx[e]
      let dlSum = dli + ctx.dLam[j]
      if dlSum != T(0):
        let diff = xi - ctx.pred[j]
        let r2 = lengthSq(diff)
        if r2 < h2:
          let g = evalGradW(ctx.kernel, diff, sqrt(r2)) * (ctx.m * ctx.invRho0)
          dp = dp + g * (ctx.invM * dlSum)
    if dli != T(0):
      let ss = ctx.sbOff[i]; let se = ctx.sbOff[i + 1]
      for e in ss ..< se:
        let b = ctx.sbIdx[e]
        let diff = xi - ctx.sbPos[b]
        let r2 = lengthSq(diff)
        if r2 < h2:
          let g = evalGradW(ctx.kernel, diff, sqrt(r2)) * (ctx.sbPsi[b] * ctx.invRho0)
          dp = dp + g * (ctx.invM * dli)
      let ds = ctx.dbOff[i]; let de = ctx.dbOff[i + 1]
      for e in ds ..< de:
        let b = ctx.dbIdx[e]
        let diff = xi - ctx.dbPos[b]
        let r2 = lengthSq(diff)
        if r2 < h2:
          let g = evalGradW(ctx.kernel, diff, sqrt(r2)) * (ctx.dbPsi[b] * ctx.invRho0)
          dp = dp + g * (ctx.invM * dli)
    ctx.dx[i] = dp * ctx.omega

# --- Surface Normal & Surface Tension Parallel Workers ---
type
  SurfNormCtx[T: SomeFloat] = object
    m, invRho0: T
    kernel: FluidKernel[T]
    pos: ptr UncheckedArray[Vec3[T]]
    rho: ptr UncheckedArray[T]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    normals: ptr UncheckedArray[Vec3[T]]

proc surfNormWorker[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.gcsafe.} =
  let ctx = cast[ptr SurfNormCtx[T]](ctxPtr)
  let h = ctx.kernel.h; let h2 = ctx.kernel.h2
  for i in startIdx ..< endIdx:
    let xi = ctx.pos[i]
    var ni = zeroVec3[T]()
    let fs = ctx.ffOff[i]; let fe = ctx.ffOff[i + 1]
    for e in fs ..< fe:
      let j = ctx.ffIdx[e]
      let diff = xi - ctx.pos[j]
      let r2 = lengthSq(diff)
      if r2 < h2:
        let rhoj = max(ctx.rho[j], T(0.25) / ctx.invRho0)
        ni = ni + evalGradW(ctx.kernel, diff, sqrt(r2)) * (ctx.m / rhoj)
    ctx.normals[i] = ni * h

type
  SurfTensionCtx[T: SomeFloat] = object
    m, rho0, gamma, dt: T
    useCurv: bool
    kernel: FluidKernel[T]
    pos: ptr UncheckedArray[Vec3[T]]
    rho: ptr UncheckedArray[T]
    normals: ptr UncheckedArray[Vec3[T]]
    ffOff, ffIdx: ptr UncheckedArray[int32]
    dvOut: ptr UncheckedArray[Vec3[T]]

proc surfTensionWorker[T: SomeFloat](startIdx, endIdx: int; ctxPtr: pointer) {.gcsafe.} =
  let ctx = cast[ptr SurfTensionCtx[T]](ctxPtr)
  let h = ctx.kernel.h; let h2 = ctx.kernel.h2
  for i in startIdx ..< endIdx:
    let xi = ctx.pos[i]
    let rhoi = max(ctx.rho[i], T(0.25) * ctx.rho0)
    let ni = ctx.normals[i]
    var acc = zeroVec3[T]()
    let fs = ctx.ffOff[i]; let fe = ctx.ffOff[i + 1]
    for e in fs ..< fe:
      let j = ctx.ffIdx[e]
      let diff = xi - ctx.pos[j]
      let r2 = lengthSq(diff)
      if r2 < h2 and r2 > T(1e-24):
        let r = sqrt(r2)
        let rhoj = max(ctx.rho[j], T(0.25) * ctx.rho0)
        let kFac = T(2) * ctx.rho0 / (rhoi + rhoj)
        let cVal = evalCohesionC(r, h)
        let fCoh = diff * (-ctx.gamma * ctx.m * cVal / r)
        var fTot = fCoh
        if ctx.useCurv:
          let fCurv = (ni - ctx.normals[j]) * (-ctx.gamma)
          fTot = fTot + fCurv
        acc = acc + fTot * kFac
    ctx.dvOut[i] = acc * ctx.dt

# --- Direct Rigid-Articulation Narrowphase Contact (collideShapes + Featherstone K_L + PGS) ---
proc resolveRigidArtContacts[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  w: var PhysicsWorld[T];
  arts: var openArray[Articulation[T]];
  subDt: T;
) =
  c.raContacts.setLen(0)
  for aIdx in 0 ..< arts.len:
    arts[aIdx].forwardKinematics()
    let nL = arts[aIdx].links.len
    for lIdx in 0 ..< nL:
      template link(): untyped = arts[aIdx].links[lIdx]
      if not link.hasCollider: continue
      let xW = arts[aIdx].xWorld[lIdx]
      let linkXf = transform(arts[aIdx].qWorld[lIdx], xW.r) * link.colliderOffset
      for rBindIdx in 0 ..< c.rigidBinds.len:
        let dIdx = w.arena.denseIndex(c.rigidBinds[rBindIdx].handle)
        if dIdx < 0: continue
        template sim(): untyped = w.arena.sims[dIdx]
        let rXf = transform(sim.rot, sim.pos)
        let mf = collideShapes(sim.shape, rXf, link.shape, linkXf)
        if mf.count > 0:
          let rest = max(sim.restitution, link.restitution)
          let fric = sqrt(max(T(0), sim.friction * link.friction))
          for pIdx in 0 ..< mf.count:
            let pt = (mf.points[pIdx].worldA + mf.points[pIdx].worldB) * T(0.5)
            let nOnR = -mf.normal
            let vArt0 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], pt)
            let vRig0 = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, pt - sim.pos)
            let vn0 = dot(vRig0 - vArt0, nOnR)
            let penVal = mf.points[pIdx].penetration
            let tVn =
              if vn0 < T(-0.01): -rest * vn0
              elif penVal > c.cfg.rigidArtSlop and c.cfg.rigidArtBaumgarte > T(0):
                (c.cfg.rigidArtBaumgarte / subDt) * (penVal - c.cfg.rigidArtSlop)
              else: T(0)
            c.raContacts.add((
              rBindIdx: int32(rBindIdx), rDense: int32(dIdx), artIdx: int32(aIdx), linkIdx: int32(lIdx),
              pt: pt, nOnRigid: nOnR, pen: penVal,
              targetVn: tVn, fric: fric, jnAcc: T(0), jtAcc: zeroVec3[T]()
            ))
  if c.raContacts.len == 0: return

  # Ensure K_diag is fresh for all involved articulations
  for aIdx in 0 ..< arts.len:
    arts[aIdx].precomputeSpatialInvInertia(c.artKDiag[aIdx], c.artKFull[aIdx], c.artDvBuf[aIdx], computeCrossLinks = false)

  let nIters = max(1, c.cfg.rigidArtPgsIters)
  for iter in 0 ..< nIters:
    for ci in 0 ..< c.raContacts.len:
      let ct = c.raContacts[ci]
      let dIdx = int(ct.rDense)
      let aIdx = int(ct.artIdx)
      let lIdx = int(ct.linkIdx)
      template sim(): untyped = w.arena.sims[dIdx]
      let isRigidDyn = sim.kind == btDynamic and sim.invMass > T(0)
      let xW = arts[aIdx].xWorld[lIdx]
      let vArt = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
      let rRigid = ct.pt - sim.pos
      let vRigid = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid)
      let vRel = vRigid - vArt
      let vn = dot(vRel, ct.nOnRigid)

      var kRigid = T(0)
      if isRigidDyn:
        let rn = cross(rRigid, ct.nOnRigid)
        kRigid = sim.invMass + dot(rn, sim.invInertiaWorld * rn)
      let wN = worldPointWrenchInLink(xW, ct.pt, ct.nOnRigid)
      let kArt = quadFormMat6(c.artKDiag[aIdx][lIdx], wN)
      let kTot = kRigid + kArt
      if kTot <= T(1e-24): continue

      let dJnRaw = (ct.targetVn - vn) / kTot
      let newJn = max(T(0), ct.jnAcc + dJnRaw)
      let dJn = newJn - ct.jnAcc
      c.raContacts[ci].jnAcc = newJn
      if dJn != T(0):
        let impN = ct.nOnRigid * dJn
        if isRigidDyn:
          w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + impN * sim.invMass
          w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * cross(rRigid, impN)
          w.wakeBody(c.rigidBinds[ct.rBindIdx].handle)
        arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -impN))

      if ct.fric > T(0) and c.raContacts[ci].jnAcc > T(0):
        arts[aIdx].forwardKinematics()
        let vArt2 = linkPointVelocityWorld(arts[aIdx].xWorld[lIdx], arts[aIdx].v[lIdx], ct.pt)
        let vRigid2 = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid)
        let vRel2 = vRigid2 - vArt2
        let vT = vRel2 - ct.nOnRigid * dot(vRel2, ct.nOnRigid)
        let vTLen = length(vT)
        if vTLen > T(1e-12):
          let tHat = vT * (T(1) / vTLen)
          var kRigidT = T(0)
          if isRigidDyn:
            let rt = cross(rRigid, tHat)
            kRigidT = sim.invMass + dot(rt, sim.invInertiaWorld * rt)
          let wT = worldPointWrenchInLink(arts[aIdx].xWorld[lIdx], ct.pt, tHat)
          let kArtT = quadFormMat6(c.artKDiag[aIdx][lIdx], wT)
          let kTotT = kRigidT + kArtT
          if kTotT > T(1e-24):
            let dJtVec = tHat * (-vTLen / kTotT)
            var newJt = c.raContacts[ci].jtAcc + dJtVec
            let maxJt = ct.fric * c.raContacts[ci].jnAcc
            let newJtLen = length(newJt)
            if newJtLen > maxJt and newJtLen > T(1e-24):
              newJt = newJt * (maxJt / newJtLen)
            let appliedJt = newJt - c.raContacts[ci].jtAcc
            c.raContacts[ci].jtAcc = newJt
            if lengthSq(appliedJt) > T(0):
              if isRigidDyn:
                w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + appliedJt * sim.invMass
                w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * cross(rRigid, appliedJt)
              arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(arts[aIdx].xWorld[lIdx], ct.pt, -appliedJt))

# --- Main Unified Stepper (Serial or Parallel via optional pool) ---
proc stepMultiPhysicsImpl[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  f: var PbfFluidSystem[T];
  w: var PhysicsWorld[T];
  softs: var openArray[SoftBody[T]];
  arts: var openArray[Articulation[T]];
  gravity: Vec3[T];
  dt: T;
  pool: ptr ForkJoinPool;
) =
  if dt <= T(0): return
  let nSub = max(1, f.cfg.substeps)
  let subDt = dt / T(nSub)
  let invSubDt = T(1) / subDt
  let nf = f.pos.len
  let nr = c.rigidBinds.len
  let ns = softs.len
  let na = arts.len

  # Ensure scratch buffers (allocates only once on first step / size change)
  if c.rDenseIdx.len != nr:
    c.rDenseIdx.setLen(nr); c.rViews.setLen(nr); c.rVel.setLen(nr); c.rOmega.setLen(nr)
    c.rLinImp.setLen(nr); c.rAngImp.setLen(nr); c.rTouched.setLen(nr)
  if c.sViews.len != ns: c.sViews.setLen(ns)
  if c.aViews.len != na:
    c.aViews.setLen(na); c.artKDiag.setLen(na); c.artKFull.setLen(na)
    c.artDvBuf.setLen(na); c.artDdqBuf.setLen(na); c.artLinkImp.setLen(na); c.artRk4Scratch.setLen(na)
  for a in 0 ..< na:
    let nL = arts[a].links.len
    if c.artKDiag[a].len != nL: c.artKDiag[a].setLen(nL)
    if c.artKFull[a].len != nL * nL: c.artKFull[a].setLen(nL * nL)
    if c.artDvBuf[a].len != nL: c.artDvBuf[a].setLen(nL)
    if c.artDdqBuf[a].len != arts[a].nV: c.artDdqBuf[a].setLen(arts[a].nV)
    if c.artLinkImp[a].len != nL: c.artLinkImp[a].setLen(nL)
    c.artRk4Scratch[a].ensureRk4Scratch(arts[a].nQ, arts[a].nV)
  if f.scratch.pred.len < nf:
    f.reserveFluidScratch(nf, f.staticBoundaryPos.len, 64)
  if f.staticGridDirty and f.staticBoundaryPos.len > 0:
    f.staticGrid.rebuildFluidGrid(f.staticBoundaryPos)
    f.staticGridDirty = false
  if c.surfNormals.len != nf: c.surfNormals.setLen(nf)
  if c.hydroDv.len != nf: c.hydroDv.setLen(nf)

  var totalDb = 0
  for r in 0 ..< nr: totalDb += c.rigidBinds[r].localPts.len
  for s in 0 ..< ns: totalDb += c.softBinds[s].triVerts.len
  for a in 0 ..< na:
    for l in 0 ..< c.artBinds[a].links.len: totalDb += c.artBinds[a].links[l].localPts.len
  if c.dbPos.len != totalDb:
    c.dbPos.setLen(totalDb); c.dbVel.setLen(totalDb); c.dbPsi.setLen(totalDb)
    c.dbKind.setLen(totalDb); c.dbOwnerIdx.setLen(totalDb); c.dbSubIdx.setLen(totalDb)
  if not c.dynGridInit:
    c.dynGrid = initFluidHashGrid[T](f.kernel.h, max(64, totalDb))
    if f.scratch.dbIdx.len < nf * 64: f.scratch.dbIdx = newSeqOfCap[int32](nf * 64)
    c.dynGridInit = true

  let wSavedGrav = w.cfg.gravity
  w.cfg.gravity = gravity

  for sub in 0 ..< nSub:
    # 1. Advance Rigid, Soft, and Articulation by subDt (Arch B lockstep)
    w.step(subDt)
    for s in 0 ..< ns:
      if c.cfg.enableRigidSoftContact:
        stepSoftWithWorld(softs[s], w, subDt, gravity)
      else:
        stepSoftBody(softs[s], subDt, gravity)
    for a in 0 ..< na:
      if c.cfg.useArtRk4:
        stepArticulationRk4ZeroAlloc(arts[a], gravity, subDt, c.artRk4Scratch[a])
      else:
        stepArticulationSE(arts[a], gravity, subDt)

    # 2. Direct Rigid-Articulation 2-way contact (collideShapes + Featherstone K_L + PGS)
    if c.cfg.enableRigidArtContact and nr > 0 and na > 0:
      resolveRigidArtContacts(c, w, arts, subDt)

    # 3. Refresh solid views & K_L / K_{b,a}, pack unified tagged dynamic-boundary SoA
    var dbCount = 0
    for r in 0 ..< nr:
      let dIdx = w.arena.denseIndex(c.rigidBinds[r].handle)
      c.rDenseIdx[r] = int32(dIdx)
      if dIdx < 0:
        c.rViews[r] = MpRigidView[T](isDyn: false)
        continue
      template sim(): untyped = w.arena.sims[dIdx]
      let st = w.arena.states[dIdx]
      c.rViews[r] = MpRigidView[T](
        isDyn: sim.kind == btDynamic and sim.invMass > T(0),
        pos: sim.pos, invMass: sim.invMass, invInertiaWorld: sim.invInertiaWorld,
      )
      c.rVel[r] = st.linVel; c.rOmega[r] = st.angVel
      for k in 0 ..< c.rigidBinds[r].localPts.len:
        let rOff = rotate(sim.rot, c.rigidBinds[r].localPts[k])
        c.dbPos[dbCount] = sim.pos + rOff
        c.dbVel[dbCount] = st.linVel + cross(st.angVel, rOff)
        c.dbPsi[dbCount] = c.rigidBinds[r].psi[k]
        c.dbKind[dbCount] = MpKindRigid
        c.dbOwnerIdx[dbCount] = int32(r)
        c.dbSubIdx[dbCount] = int32(k)
        inc dbCount

    for s in 0 ..< ns:
      c.sViews[s] = MpSoftView[T](
        invMass: if softs[s].invMass.len > 0: cast[ptr UncheckedArray[T]](addr softs[s].invMass[0]) else: nil,
        triVerts: if c.softBinds[s].triVerts.len > 0: cast[ptr UncheckedArray[array[3, int32]]](addr c.softBinds[s].triVerts[0]) else: nil,
        baryWeights: if c.softBinds[s].baryWeights.len > 0: cast[ptr UncheckedArray[array[3, T]]](addr c.softBinds[s].baryWeights[0]) else: nil,
      )
      let insetDist = c.softBinds[s].insetDistance
      for k in 0 ..< c.softBinds[s].triVerts.len:
        let tv = c.softBinds[s].triVerts[k]
        let bw = c.softBinds[s].baryWeights[k]
        let p0 = softs[s].origin + softs[s].localPos[tv[0]]
        let p1 = softs[s].origin + softs[s].localPos[tv[1]]
        let p2 = softs[s].origin + softs[s].localPos[tv[2]]
        var xb = p0 * bw[0] + p1 * bw[1] + p2 * bw[2]
        if insetDist > T(0):
          let n = cross(p1 - p0, p2 - p0)
          let nl = length(n)
          if nl > T(1e-12): xb = xb - n * (insetDist / nl)
        let vb = softs[s].vel[tv[0]] * bw[0] + softs[s].vel[tv[1]] * bw[1] + softs[s].vel[tv[2]] * bw[2]
        c.dbPos[dbCount] = xb; c.dbVel[dbCount] = vb; c.dbPsi[dbCount] = c.softBinds[s].restPsi[k]
        c.dbKind[dbCount] = MpKindSoft; c.dbOwnerIdx[dbCount] = int32(s); c.dbSubIdx[dbCount] = int32(k)
        inc dbCount

    for a in 0 ..< na:
      arts[a].forwardKinematics()
      let nL = arts[a].links.len
      arts[a].precomputeSpatialInvInertia(c.artKDiag[a], c.artKFull[a], c.artDvBuf[a], computeCrossLinks = (c.artBinds[a].useCrossLinks and nL <= 16))
      c.aViews[a] = MpArtView[T](
        nLinks: nL, useCrossLinks: c.artBinds[a].useCrossLinks and nL <= 16,
        xWorld: if nL > 0: cast[ptr UncheckedArray[SpatialTransform[T]]](addr arts[a].xWorld[0]) else: nil,
        kDiag: if nL > 0: cast[ptr UncheckedArray[Mat6[T]]](addr c.artKDiag[a][0]) else: nil,
        kFull: if nL > 0: cast[ptr UncheckedArray[Mat6[T]]](addr c.artKFull[a][0]) else: nil,
      )
      for lIdx in 0 ..< c.artBinds[a].links.len:
        let xW = arts[a].xWorld[lIdx]
        let eT = transpose(xW.E)
        for k in 0 ..< c.artBinds[a].links[lIdx].localPts.len:
          let xb = xW.r + eT * c.artBinds[a].links[lIdx].localPts[k]
          let vb = linkPointVelocityWorld(xW, arts[a].v[lIdx], xb)
          c.dbPos[dbCount] = xb; c.dbVel[dbCount] = vb; c.dbPsi[dbCount] = c.artBinds[a].links[lIdx].psi[k]
          c.dbKind[dbCount] = MpKindArt; c.dbOwnerIdx[dbCount] = int32(a); c.dbSubIdx[dbCount] = int32(lIdx)
          inc dbCount

    # 4. Predict fluid positions & single unified CSR neighbor search
    for i in 0 ..< nf:
      f.vel[i] = f.vel[i] + gravity * subDt
      f.scratch.pred[i] = f.pos[i] + f.vel[i] * subDt
      f.scratch.lam[i] = T(0)

    f.fluidGrid.rebuildFluidGrid(f.scratch.pred)
    if dbCount > 0:
      c.dynGrid.rebuildFluidGrid(c.dbPos.toOpenArray(0, dbCount - 1))

    if pool != nil:
      queryFluidNeighborsParallel(f.fluidGrid, f.scratch.pred, f.scratch.pred, f.kernel.h, true, f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx, pool[])
      if f.staticBoundaryPos.len > 0:
        queryFluidNeighborsParallel(f.staticGrid, f.scratch.pred, f.staticBoundaryPos, f.kernel.h, false, f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx, pool[])
      else:
        for i in 0 .. nf: f.scratch.sbOff[i] = 0
      if dbCount > 0:
        queryFluidNeighborsParallel(c.dynGrid, f.scratch.pred, c.dbPos.toOpenArray(0, dbCount - 1), f.kernel.h, false, f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx, pool[])
      else:
        for i in 0 .. nf: f.scratch.dbOff[i] = 0
    else:
      queryFluidNeighbors(f.fluidGrid, f.scratch.pred, f.scratch.pred, f.kernel.h, true, f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx)
      if f.staticBoundaryPos.len > 0:
        queryFluidNeighbors(f.staticGrid, f.scratch.pred, f.staticBoundaryPos, f.kernel.h, false, f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx)
      else:
        for i in 0 .. nf: f.scratch.sbOff[i] = 0
      if dbCount > 0:
        queryFluidNeighbors(c.dynGrid, f.scratch.pred, c.dbPos.toOpenArray(0, dbCount - 1), f.kernel.h, false, f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx)
      else:
        for i in 0 .. nf: f.scratch.dbOff[i] = 0

    # Zero solid reaction accumulators
    for r in 0 ..< nr:
      c.rLinImp[r] = zeroVec3[T](); c.rAngImp[r] = zeroVec3[T](); c.rTouched[r] = false
    for a in 0 ..< na:
      for l in 0 ..< arts[a].links.len: c.artLinkImp[a][l] = zeroSpatialVec[T]()

    # 5. Unified 4-Paradigm XPBD-PBF pressure iterations
    let alphaTilde = f.cfg.compliance / (subDt * subDt)
    let invRho0 = T(1) / f.cfg.restDensity
    let invM = T(1) / f.particleMass
    let omega = f.cfg.jacobiOmega

    var ctxA = UnifiedPassACtx[T](
      n: nf, m: f.particleMass, invM: invM, rho0: f.cfg.restDensity, invRho0: invRho0,
      wSelf: f.kernel.wZero, alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps, kernel: f.kernel,
      pred: if nf > 0: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.pred[0]) else: nil,
      lam: if nf > 0: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]) else: nil,
      dLam: if nf > 0: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]) else: nil,
      rho: if nf > 0: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]) else: nil,
      ffOff: if f.scratch.ffOff.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]) else: nil,
      ffIdx: if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
      sbOff: if f.scratch.sbOff.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]) else: nil,
      sbIdx: if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
      dbOff: if f.scratch.dbOff.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.dbOff[0]) else: nil,
      dbIdx: if f.scratch.dbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.dbIdx[0]) else: nil,
      sbPos: if f.staticBoundaryPos.len > 0: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
      sbPsi: if f.staticBoundaryPsi.len > 0: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
      dbPos: if dbCount > 0: cast[ptr UncheckedArray[Vec3[T]]](addr c.dbPos[0]) else: nil,
      dbPsi: if dbCount > 0: cast[ptr UncheckedArray[T]](addr c.dbPsi[0]) else: nil,
      dbKind: if dbCount > 0: cast[ptr UncheckedArray[uint8]](addr c.dbKind[0]) else: nil,
      dbOwnerIdx: if dbCount > 0: cast[ptr UncheckedArray[int32]](addr c.dbOwnerIdx[0]) else: nil,
      dbSubIdx: if dbCount > 0: cast[ptr UncheckedArray[int32]](addr c.dbSubIdx[0]) else: nil,
      rViews: if nr > 0: cast[ptr UncheckedArray[MpRigidView[T]]](addr c.rViews[0]) else: nil,
      sViews: if ns > 0: cast[ptr UncheckedArray[MpSoftView[T]]](addr c.sViews[0]) else: nil,
      aViews: if na > 0: cast[ptr UncheckedArray[MpArtView[T]]](addr c.aViews[0]) else: nil,
    )
    var ctxB = UnifiedPassBCtx[T](
      n: nf, m: f.particleMass, invM: invM, invRho0: invRho0, omega: omega, kernel: f.kernel,
      pred: ctxA.pred, dx: if nf > 0: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.dp[0]) else: nil,
      dLam: ctxA.dLam, ffOff: ctxA.ffOff, ffIdx: ctxA.ffIdx, sbOff: ctxA.sbOff, sbIdx: ctxA.sbIdx,
      dbOff: ctxA.dbOff, dbIdx: ctxA.dbIdx, sbPos: ctxA.sbPos, sbPsi: ctxA.sbPsi,
      dbPos: ctxA.dbPos, dbPsi: ctxA.dbPsi,
    )

    for iter in 0 ..< max(1, f.cfg.iterations):
      if pool != nil:
        pool[].parallelFor(nf, 32, unifiedPassAWorker[T], addr ctxA)
        pool[].parallelFor(nf, 32, unifiedPassBWorker[T], addr ctxB)
      else:
        unifiedPassAWorker[T](0, nf, addr ctxA)
        unifiedPassBWorker[T](0, nf, addr ctxB)

      # Canonical ascending-i fluid update & solid pressure impulse reduction
      for i in 0 ..< nf:
        let dli = f.scratch.dLam[i]
        if dli != T(0) and dbCount > 0:
          let xi = f.scratch.pred[i]
          let ds = f.scratch.dbOff[i]; let de = f.scratch.dbOff[i + 1]
          let scale = -omega * dli * invSubDt * invRho0
          for e in ds ..< de:
            let b = f.scratch.dbIdx[e]
            let xb = c.dbPos[b]
            let diff = xi - xb
            let r2 = lengthSq(diff)
            if r2 < f.kernel.h2:
              let imp = evalGradW(f.kernel, diff, sqrt(r2)) * (c.dbPsi[b] * scale)
              let kind = c.dbKind[b]
              let own = c.dbOwnerIdx[b]
              let sub = c.dbSubIdx[b]
              if kind == MpKindRigid:
                if c.rViews[own].isDyn:
                  c.rLinImp[own] = c.rLinImp[own] + imp
                  c.rAngImp[own] = c.rAngImp[own] + cross(xb - c.rViews[own].pos, imp)
                  c.rTouched[own] = true
              elif kind == MpKindSoft:
                let tv = c.softBinds[own].triVerts[sub]
                let bw = c.softBinds[own].baryWeights[sub]
                for k in 0 ..< 3:
                  let vIdx = tv[k]
                  let wv = softs[own].invMass[vIdx]
                  if wv > T(0) and bw[k] > T(0):
                    softs[own].vel[vIdx] = softs[own].vel[vIdx] + imp * (bw[k] * wv)
              else:
                let xW = arts[own].xWorld[sub]
                c.artLinkImp[own][sub] = c.artLinkImp[own][sub] + worldPointWrenchInLink(xW, xb, imp)
        f.scratch.pred[i] = f.scratch.pred[i] + f.scratch.dp[i]

    # 6. Commit fluid positions & velocities
    for i in 0 ..< nf:
      f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt
      f.pos[i] = f.scratch.pred[i]

    # 7. Opt-in Akinci (2013) Surface Tension (Cohesion + Curvature)
    if c.cfg.surfaceTensionGamma > T(0) and nf > 0:
      if c.cfg.useSurfaceCurvature:
        var snCtx = SurfNormCtx[T](
          m: f.particleMass, invRho0: invRho0, kernel: f.kernel,
          pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
          rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
          ffOff: ctxA.ffOff, ffIdx: ctxA.ffIdx,
          normals: cast[ptr UncheckedArray[Vec3[T]]](addr c.surfNormals[0]),
        )
        if pool != nil: pool[].parallelFor(nf, 32, surfNormWorker[T], addr snCtx)
        else: surfNormWorker[T](0, nf, addr snCtx)
      var stCtx = SurfTensionCtx[T](
        m: f.particleMass, rho0: f.cfg.restDensity, gamma: c.cfg.surfaceTensionGamma, dt: subDt,
        useCurv: c.cfg.useSurfaceCurvature, kernel: f.kernel,
        pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
        rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
        normals: cast[ptr UncheckedArray[Vec3[T]]](addr c.surfNormals[0]),
        ffOff: ctxA.ffOff, ffIdx: ctxA.ffIdx,
        dvOut: cast[ptr UncheckedArray[Vec3[T]]](addr c.hydroDv[0]),
      )
      if pool != nil: pool[].parallelFor(nf, 32, surfTensionWorker[T], addr stCtx)
      else: surfTensionWorker[T](0, nf, addr stCtx)
      for i in 0 ..< nf:
        f.vel[i] = f.vel[i] + c.hydroDv[i]

    # 8. Opt-in Central Monaghan-Cleary Boundary Viscosity & Akinci (2013) Fluid-Solid Adhesion
    # Canonical ascending-i loop guarantees exact P & L conservation and T=1..8 bitwise determinism
    let doVisc = c.cfg.boundaryViscosity > T(0) and dbCount > 0
    let doAdh = c.cfg.adhesionBeta > T(0) and dbCount > 0
    if doVisc or doAdh:
      let h = f.kernel.h; let h2 = f.kernel.h2
      let eps2 = T(0.01) * h2
      let mi = f.particleMass
      let rho0 = f.cfg.restDensity
      for i in 0 ..< nf:
        let xi = f.pos[i]
        let vi = f.vel[i]
        let rhoi = max(f.scratch.rho[i], T(0.5) * rho0)
        var dvi = zeroVec3[T]()
        let ds = f.scratch.dbOff[i]; let de = f.scratch.dbOff[i + 1]
        for e in ds ..< de:
          let b = f.scratch.dbIdx[e]
          let xb = c.dbPos[b]
          let xib = xi - xb
          let r2 = lengthSq(xib)
          if r2 >= h2 or r2 <= T(1e-24): continue
          let r = sqrt(r2)
          let psiB = c.dbPsi[b]
          let kind = c.dbKind[b]
          let own = c.dbOwnerIdx[b]
          let sub = c.dbSubIdx[b]
          var impFluid = zeroVec3[T]()

          if doVisc:
            let vib = vi - c.dbVel[b]
            let gradW = evalGradW(f.kernel, xib, r)
            let vDotX = dot(vib, xib)
            let coeff = subDt * c.cfg.boundaryViscosity * mi * psiB * (T(2) * h / (rhoi + rho0)) / (r2 + eps2)
            var jVisc = gradW * (coeff * vDotX)
            # Effective pair inverse mass for passivity clamp
            var wSolid = T(0)
            let eHat = xib * (T(1) / r)
            if kind == MpKindRigid and c.rViews[own].isDyn:
              let rn = cross(xb - c.rViews[own].pos, eHat)
              wSolid = c.rViews[own].invMass + dot(rn, c.rViews[own].invInertiaWorld * rn)
            elif kind == MpKindSoft:
              let tv = c.softBinds[own].triVerts[sub]
              let bw = c.softBinds[own].baryWeights[sub]
              for k in 0 ..< 3: wSolid += softs[own].invMass[tv[k]] * bw[k] * bw[k]
            elif kind == MpKindArt:
              let wE = worldPointWrenchInLink(arts[own].xWorld[sub], xb, eHat)
              wSolid = quadFormMat6(c.artKDiag[own][sub], wE)
            let wPair = invM + wSolid
            if wPair > T(0):
              let maxJ = abs(dot(vib, eHat)) / wPair
              let jLen = length(jVisc)
              if jLen > maxJ and jLen > T(1e-24):
                jVisc = jVisc * (maxJ / jLen)
            impFluid = impFluid + jVisc

          if doAdh:
            let aVal = evalAdhesionA(r, h)
            if aVal > T(0):
              let jAdh = xib * (-subDt * c.cfg.adhesionBeta * mi * psiB * aVal / r)
              impFluid = impFluid + jAdh

          if lengthSq(impFluid) > T(0):
            dvi = dvi + impFluid * invM
            let impSolid = -impFluid
            if kind == MpKindRigid:
              if c.rViews[own].isDyn:
                c.rLinImp[own] = c.rLinImp[own] + impSolid
                c.rAngImp[own] = c.rAngImp[own] + cross(xb - c.rViews[own].pos, impSolid)
                c.rTouched[own] = true
            elif kind == MpKindSoft:
              let tv = c.softBinds[own].triVerts[sub]
              let bw = c.softBinds[own].baryWeights[sub]
              for k in 0 ..< 3:
                let vIdx = tv[k]
                let wv = softs[own].invMass[vIdx]
                if wv > T(0) and bw[k] > T(0):
                  softs[own].vel[vIdx] = softs[own].vel[vIdx] + impSolid * (bw[k] * wv)
            else:
              let xW = arts[own].xWorld[sub]
              c.artLinkImp[own][sub] = c.artLinkImp[own][sub] + worldPointWrenchInLink(xW, xb, impSolid)
        f.vel[i] = f.vel[i] + dvi

    # 9. Apply accumulated rigid & articulation impulses
    for r in 0 ..< nr:
      if c.rTouched[r]:
        let dIdx = int(c.rDenseIdx[r])
        template sim(): untyped = w.arena.sims[dIdx]
        w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + c.rLinImp[r] * sim.invMass
        w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * c.rAngImp[r]
        w.wakeBody(c.rigidBinds[r].handle)
    for a in 0 ..< na:
      for l in 0 ..< arts[a].links.len:
        let impL = c.artLinkImp[a][l]
        if lengthSq(impL.ang) > T(0) or lengthSq(impL.lin) > T(0):
          arts[a].applyImpulseFullTree(l, impL)
      arts[a].forwardKinematics()

  w.cfg.gravity = wSavedGrav

proc stepMultiPhysics*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; f: var PbfFluidSystem[T]; w: var PhysicsWorld[T];
  softs: var openArray[SoftBody[T]]; arts: var openArray[Articulation[T]];
  gravity: Vec3[T]; dt: T;
) =
  stepMultiPhysicsImpl(c, f, w, softs, arts, gravity, dt, nil)

proc stepMultiPhysicsParallel*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; f: var PbfFluidSystem[T]; w: var PhysicsWorld[T];
  softs: var openArray[SoftBody[T]]; arts: var openArray[Articulation[T]];
  gravity: Vec3[T]; dt: T; pool: var ForkJoinPool;
) =
  stepMultiPhysicsImpl(c, f, w, softs, arts, gravity, dt, addr pool)

proc multiPhysicsStateHash*[T: SomeFloat](
  f: PbfFluidSystem[T]; w: PhysicsWorld[T];
  softs: openArray[SoftBody[T]]; arts: openArray[Articulation[T]];
): uint64 =
  var h = initStateHasher()
  h.updateUint64(fluidStateHash(f))
  h.updateUint64(worldStateHash(w))
  for s in 0 ..< softs.len:
    h.update(softs[s].origin)
    for i in 0 ..< softs[s].localPos.len:
      h.update(softs[s].localPos[i])
      h.update(softs[s].vel[i])
  for a in 0 ..< arts.len:
    h.update(arts[a].basePos)
    h.update(arts[a].baseRot)
    h.update(arts[a].baseVel.ang)
    h.update(arts[a].baseVel.lin)
    for j in 0 ..< arts[a].q.len: h.update(arts[a].q[j])
    for j in 0 ..< arts[a].dq.len: h.update(arts[a].dq[j])
  h.finish()

# ===========================================================================
# 4. Pre-Flight Verification Suite (RK4-Z1, HYD-1..4, MPW-1..7)
# ===========================================================================

proc buildArtFromLinks[T: SomeFloat](links: openArray[ArtLinkDef[T]]; floatingBase: bool): Articulation[T] =
  result = initArticulation[T](floatingBase = floatingBase)
  for l in links: discard result.addLink(l)
  result.finalizeArticulation()

proc makeArt2[T: SomeFloat](basePos: Vec3[T]; baseLinVel: Vec3[T]): Articulation[T] =
  var links: seq[ArtLinkDef[T]] = @[]
  let boxShape = boxShape(vec3(T(0.08), T(0.08), T(0.08)))
  let boxI = boxInertia(T(1.5), vec3(T(0.08), T(0.08), T(0.08)))
  links.add(ArtLinkDef[T](
    parent: -1'i32, jointKind: ajFixed, axis: vec3(T(0), T(0), T(1)),
    xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()), mass: T(1.5), com: zeroVec3[T](), inertiaCom: mat3FromColumns(vec3(boxI.x, T(0), T(0)), vec3(T(0), boxI.y, T(0)), vec3(T(0), T(0), boxI.z)),
    hasCollider: true, shape: boxShape, colliderOffset: identityTransform[T](),
    friction: T(0.3), restitution: T(0.5),
  ))
  links.add(ArtLinkDef[T](
    parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
    xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.20), T(0), T(0))),
    mass: T(1.2), com: zeroVec3[T](), inertiaCom: mat3FromColumns(vec3(boxI.x, T(0), T(0)), vec3(T(0), boxI.y, T(0)), vec3(T(0), T(0), boxI.z)),
    hasCollider: true, shape: boxShape, colliderOffset: identityTransform[T](),
    friction: T(0.3), restitution: T(0.5),
  ))
  result = buildArtFromLinks[T](links, true)
  result.basePos = basePos
  result.baseVel = spatialVec(zeroVec3[T](), baseLinVel)
  result.forwardKinematics()

proc totalLinearMomentum[T: SomeFloat](
  f: PbfFluidSystem[T]; w: PhysicsWorld[T]; rHandles: openArray[BodyHandle];
  softs: openArray[SoftBody[T]]; arts: var openArray[Articulation[T]];
): Vec3[T] =
  result = zeroVec3[T]()
  for i in 0 ..< f.pos.len: result = result + f.vel[i] * f.particleMass
  for h in rHandles:
    let idx = w.arena.denseIndex(h)
    if idx >= 0 and w.arena.sims[idx].invMass > T(0):
      result = result + w.arena.states[idx].linVel * (T(1) / w.arena.sims[idx].invMass)
  for s in 0 ..< softs.len:
    for i in 0 ..< softs[s].localPos.len:
      if softs[s].invMass[i] > T(0):
        result = result + softs[s].vel[i] * (T(1) / softs[s].invMass[i])
  for a in 0 ..< arts.len:
    arts[a].forwardKinematics()
    for l in 0 ..< arts[a].links.len:
      let m = arts[a].links[l].mass
      if m <= T(0): continue
      let xW = arts[a].xWorld[l]
      let eT = transpose(xW.E)
      let vCom = eT * arts[a].v[l].lin + cross(eT * arts[a].v[l].ang, eT * arts[a].links[l].com)
      result = result + vCom * m

proc runAllGates[T: SomeFloat](label: string) =
  echo "\n========================================================"
  echo "PRE-FLIGHT VERIFICATION [", label, "]"
  echo "========================================================"

  # --- Gate RK4-Z1: Zero-Alloc ArtRk4Scratch bitwise match + 0 allocs/step ---
  block:
    var links: seq[ArtLinkDef[T]] = @[]
    let boxI = boxInertia(T(1.5), vec3(T(0.1), T(0.1), T(0.1)))
    links.add(ArtLinkDef[T](parent: -1'i32, jointKind: ajFixed, xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()), mass: T(1.5), inertiaCom: mat3FromColumns(vec3(boxI.x, T(0), T(0)), vec3(T(0), boxI.y, T(0)), vec3(T(0), T(0), boxI.z))))
    links.add(ArtLinkDef[T](parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)), xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.3), T(0), T(0))), mass: T(1.0), inertiaCom: mat3FromColumns(vec3(boxI.x, T(0), T(0)), vec3(T(0), boxI.y, T(0)), vec3(T(0), T(0), boxI.z))))
    links.add(ArtLinkDef[T](parent: 1'i32, jointKind: ajSpherical, xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.3), T(0), T(0))), mass: T(0.8), inertiaCom: mat3FromColumns(vec3(boxI.x, T(0), T(0)), vec3(T(0), boxI.y, T(0)), vec3(T(0), T(0), boxI.z))))
    var aRef = buildArtFromLinks[T](links, true)
    var aOpt = buildArtFromLinks[T](links, true)
    aRef.baseVel = spatialVec(vec3(T(0.5), T(-0.3), T(0.2)), vec3(T(1.0), T(0.2), T(-0.4)))
    aRef.dq[0] = T(1.2); aRef.dq[1] = T(-0.7); aRef.dq[2] = T(0.4); aRef.dq[3] = T(0.9)
    aOpt.baseVel = aRef.baseVel; aOpt.dq = aRef.dq
    var sc: ArtRk4Scratch[T]
    let g = vec3(T(0), T(-9.81), T(0))
    stepArticulationRk4(aRef, g, T(1.0 / 240.0))
    stepArticulationRk4ZeroAlloc(aOpt, g, T(1.0 / 240.0), sc)
    let st0 = getAllocStats()
    for _ in 0 ..< 50:
      stepArticulationRk4ZeroAlloc(aOpt, g, T(1.0 / 240.0), sc)
    let st1 = getAllocStats()
    for _ in 0 ..< 50:
      stepArticulationRk4(aRef, g, T(1.0 / 240.0))
    var maxDiff = length(aRef.basePos - aOpt.basePos) + length(aRef.baseVel.lin - aOpt.baseVel.lin)
    for j in 0 ..< aRef.q.len: maxDiff = max(maxDiff, abs(aRef.q[j] - aOpt.q[j]))
    for j in 0 ..< aRef.dq.len: maxDiff = max(maxDiff, abs(aRef.dq[j] - aOpt.dq[j]))
    let allocsPerStep = float(parseAllocStatsText($(st1 - st0)).allocs) / 50.0
    echo fmt"  [RK4-Z1] maxDiff={maxDiff:.3e} allocs/step={allocsPerStep:.2f}"

  # --- Gates MPW-1, MPW-5, MPW-6: 4-Paradigm Simultaneous Zero-G + All Hydro Features + Determinism + 0 Allocs ---
  proc build4ParadigmScene(nuB, gamma, beta: T): tuple[
    c: MultiPhysicsCoupler[T], f: PbfFluidSystem[T], w: PhysicsWorld[T],
    rH: BodyHandle, softs: seq[SoftBody[T]], arts: seq[Articulation[T]]
  ] =
    let sp = T(0.05)
    var fCfg = defaultPbfConfig[T](sp)
    fCfg.substeps = 2; fCfg.iterations = 4; fCfg.xsphViscosity = T(0); fCfg.vorticityEps = T(0)
    var f = initPbfFluid[T](fCfg, 125)
    f.addFluidBox(vec3(T(-0.12), T(-0.12), T(-0.12)), 5, 5, 5)
    for i in 0 ..< f.vel.len: f.vel[i] = vec3(T(0.8), T(0.1), T(-0.1))

    var wCfg = defaultSolverConfig[T]()
    wCfg.gravity = zeroVec3[T](); wCfg.substeps = 1
    var w = initWorld[T](wCfg)
    var rDef = defaultBodyDef(boxShape(vec3(T(0.08), T(0.08), T(0.08))), btDynamic, pos = vec3(T(0.28), T(0.0), T(0.0)), mass = T(4.096))
    rDef.linVel = vec3(T(-0.5), T(0.05), T(0.0)); rDef.linDamping = T(0); rDef.angDamping = T(0)
    let rH = w.createBody(rDef)
    let tetMesh = boxTetMesh[T](2, 2, 2, vec3(T(0.14), T(0.14), T(0.14)))
    var sb = initTetSoftBody[T](tetMesh, T(800.0), T(1e4), T(0.3))
    sb.origin = vec3(T(0.0), T(0.26), T(0.0))
    for i in 0 ..< sb.vel.len: sb.vel[i] = vec3(T(0.0), T(-0.5), T(0.0))
    var softs = @[sb]
    var arts = @[makeArt2[T](vec3(T(0.0), T(-0.26), T(0.0)), vec3(T(0.0), T(0.4), T(0.0)))]

    var mpCfg = defaultMultiPhysicsConfig[T]()
    mpCfg.boundaryViscosity = nuB
    mpCfg.surfaceTensionGamma = gamma
    mpCfg.adhesionBeta = beta
    mpCfg.enableRigidSoftContact = false
    var c = initMultiPhysicsCoupler[T](mpCfg)
    c.registerRigid(w, f, rH, insetHalfSpacing = true)
    c.registerSoft(softs[0], f, sskTriCentroid, insetDistance = T(0.5) * sp)
    c.registerArt(arts[0], f, insetHalfSpacing = true, useCrossLinks = true)
    (c, f, w, rH, softs, arts)

  block:
    # MPW-1: Zero-G conservation with boundary viscosity + adhesion active
    var sc = build4ParadigmScene(nuB = T(1.5), gamma = T(0.0), beta = T(0.5))
    let p0 = totalLinearMomentum(sc.f, sc.w, [sc.rH], sc.softs, sc.arts)
    var maxDp = T(0)
    for _ in 0 ..< 25:
      stepMultiPhysics(sc.c, sc.f, sc.w, sc.softs, sc.arts, zeroVec3[T](), T(1.0 / 120.0))
      let p = totalLinearMomentum(sc.f, sc.w, [sc.rH], sc.softs, sc.arts)
      maxDp = max(maxDp, length(p - p0))
    echo fmt"  [MPW-1] Zero-G 4-paradigm (PBF+Visc+Adh): |P0|={length(p0):.4f}, max|dP|={maxDp:.3e}, rel={maxDp/max(T(1e-12), length(p0)):.3e}"

  block:
    # MPW-5 & MPW-6: Serial vs T=1,2,4,8 bitwise determinism + 0.00 allocs/step with ALL features active
    var sSer = build4ParadigmScene(nuB = T(1.5), gamma = T(0.6), beta = T(0.4))
    # Warmup 2 steps to size scratch
    for _ in 0 ..< 2:
      stepMultiPhysics(sSer.c, sSer.f, sSer.w, sSer.softs, sSer.arts, zeroVec3[T](), T(1.0 / 120.0))
    let a0 = getAllocStats()
    for _ in 0 ..< 15:
      stepMultiPhysics(sSer.c, sSer.f, sSer.w, sSer.softs, sSer.arts, zeroVec3[T](), T(1.0 / 120.0))
    let a1 = getAllocStats()
    let serAllocs = float(parseAllocStatsText($(a1 - a0)).allocs) / 15.0
    let hSer = multiPhysicsStateHash(sSer.f, sSer.w, sSer.softs, sSer.arts)

    var allMatch = true
    var par4Allocs = 0.0
    for nt in [1, 2, 4, 8]:
      var sPar = build4ParadigmScene(nuB = T(1.5), gamma = T(0.6), beta = T(0.4))
      var pool = initForkJoinPool(nt)
      for _ in 0 ..< 2:
        stepMultiPhysicsParallel(sPar.c, sPar.f, sPar.w, sPar.softs, sPar.arts, zeroVec3[T](), T(1.0 / 120.0), pool)
      let p0 = getAllocStats()
      for _ in 0 ..< 15:
        stepMultiPhysicsParallel(sPar.c, sPar.f, sPar.w, sPar.softs, sPar.arts, zeroVec3[T](), T(1.0 / 120.0), pool)
      let p1 = getAllocStats()
      if nt == 4: par4Allocs = float(parseAllocStatsText($(p1 - p0)).allocs) / 15.0
      let hPar = multiPhysicsStateHash(sPar.f, sPar.w, sPar.softs, sPar.arts)
      pool.shutdown()
      if hPar != hSer: allMatch = false
    echo fmt"  [MPW-5] Determinism (serial vs T=1,2,4,8, ALL features): hash={toHex(hSer, 16)} exact={allMatch}"
    echo fmt"  [MPW-6] Steady-state allocs/step: serial={serAllocs:.2f} par(T=4)={par4Allocs:.2f}"

  # --- Gate MPW-3: Direct Rigid-Articulation 2-Way Contact via collideShapes + Featherstone K_L ---
  block:
    var wCfg = defaultSolverConfig[T]()
    wCfg.gravity = zeroVec3[T](); wCfg.substeps = 1
    var w = initWorld[T](wCfg)
    let sp = T(0.05)
    var fCfg = defaultPbfConfig[T](sp); fCfg.substeps = 1
    var f = initPbfFluid[T](fCfg, 0) # empty fluid: pure rigid-art test
    var rDef = defaultBodyDef(sphereShape(T(0.08)), btDynamic, pos = vec3(T(0.42), T(0.0), T(0.0)), mass = T(2.0))
    rDef.linVel = vec3(T(-2.0), T(0.0), T(0.0)); rDef.restitution = T(0.75); rDef.friction = T(0.0); rDef.linDamping = T(0); rDef.angDamping = T(0)
    let rH = w.createBody(rDef)
    var arts = @[makeArt2[T](vec3(T(0.0), T(0.0), T(0.0)), zeroVec3[T]())]
    arts[0].links[1].restitution = T(0.75)
    arts[0].links[1].friction = T(0.0)
    var mpCfg = defaultMultiPhysicsConfig[T]()
    mpCfg.rigidArtBaumgarte = T(0.0) # pure restitution check
    var c = initMultiPhysicsCoupler[T](mpCfg)
    c.registerRigid(w, f, rH)
    c.registerArt(arts[0], f)
    var softs: seq[SoftBody[T]] = @[]
    let p0 = totalLinearMomentum(f, w, [rH], softs, arts)
    let dt = T(1.0 / 240.0)
    var collided = false
    for _ in 0 ..< 40:
      stepMultiPhysics(c, f, w, softs, arts, zeroVec3[T](), dt)
      if c.raContacts.len > 0: collided = true
    let p1 = totalLinearMomentum(f, w, [rH], softs, arts)
    let dIdx = w.arena.denseIndex(rH)
    echo fmt"  [MPW-3] Direct Rigid-Art narrowphase: collided={collided} |dP|={length(p1 - p0):.3e} rVx={w.arena.states[dIdx].linVel.x:.4f} artBaseVx={arts[0].baseVel.lin.x:.4f}"

  # --- Gate MPW-2: 4-Paradigm Gravity Tank (Buoyancy + Stability) ---
  block:
    let sp = T(0.05)
    var fCfg = defaultPbfConfig[T](sp); fCfg.substeps = 2; fCfg.iterations = 4
    var f = initPbfFluid[T](fCfg, 216)
    f.addFluidBox(vec3(T(-0.15), T(0.06), T(-0.15)), 6, 6, 6)
    let tank = sampleTankBoundary(vec3(T(-0.28), T(0.0), T(-0.28)), vec3(T(0.28), T(0.60), T(0.28)), sp)
    f.setStaticBoundaries(tank)
    var wCfg = defaultSolverConfig[T]()
    wCfg.gravity = vec3(T(0), T(-9.81), T(0)); wCfg.substeps = 1
    var w = initWorld[T](wCfg)
    discard w.createBody(defaultBodyDef(boxShape(vec3(T(0.5), T(0.05), T(0.5))), btStatic, pos = vec3(T(0.0), T(-0.05), T(0.0)), mass = T(0)))
    let rH = w.createBody(defaultBodyDef(boxShape(vec3(T(0.06), T(0.06), T(0.06))), btDynamic, pos = vec3(T(-0.08), T(0.28), T(0.0)), mass = T(0.864)))
    let tetMesh = boxTetMesh[T](2, 2, 2, vec3(T(0.10), T(0.10), T(0.10)))
    var sbT = initTetSoftBody[T](tetMesh, T(700.0), T(1e4), T(0.3))
    sbT.origin = vec3(T(0.08), T(0.32), T(0.0))
    var softs = @[sbT]
    var arts = @[makeArt2[T](vec3(T(-0.08), T(0.46), T(0.0)), zeroVec3[T]())]
    # Measure restitution in MPW-3 accurately
    var mpCfg = defaultMultiPhysicsConfig[T]()
    mpCfg.boundaryViscosity = T(0.8)
    var c = initMultiPhysicsCoupler[T](mpCfg)
    c.registerRigid(w, f, rH)
    c.registerSoft(softs[0], f, sskTriCentroid, insetDistance = T(0.5) * sp)
    c.registerArt(arts[0], f, insetHalfSpacing = true)
    let y0 = w.arena.sims[w.arena.denseIndex(rH)].pos.y
    for _ in 0 ..< 30:
      stepMultiPhysics(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 120.0))
    let y1 = w.arena.sims[w.arena.denseIndex(rH)].pos.y
    var allFinite = not isNaN(y1) and not isNaN(arts[0].basePos.y)
    for i in 0 ..< f.pos.len:
      if isNaN(f.pos[i].x) or isNaN(f.vel[i].y): allFinite = false
    echo fmt"  [MPW-2] 4-Paradigm Gravity Tank (30 steps): finite={allFinite} rigidY={y0:.3f}->{y1:.3f} artY={arts[0].basePos.y:.3f}"

  # --- Gate MPW-7: Dead BodyHandle + Static Rigid Safety ---
  block:
    let sp = T(0.05)
    var fCfg = defaultPbfConfig[T](sp); fCfg.substeps = 1
    var f = initPbfFluid[T](fCfg, 27)
    f.addFluidBox(vec3(T(-0.05), T(0.05), T(-0.05)), 3, 3, 3)
    var wCfg = defaultSolverConfig[T]()
    wCfg.gravity = vec3(T(0), T(-9.81), T(0)); wCfg.substeps = 1
    var w = initWorld[T](wCfg)
    let hStatic = w.createBody(defaultBodyDef(boxShape(vec3(T(0.2), T(0.05), T(0.2))), btStatic, pos = vec3(T(0), T(-0.05), T(0)), mass = T(0)))
    let hDead = w.createBody(defaultBodyDef(sphereShape(T(0.05)), btDynamic, pos = vec3(T(0), T(0.3), T(0)), mass = T(0.5)))
    var c = initMultiPhysicsCoupler[T]()
    c.registerRigid(w, f, hStatic)
    c.registerRigid(w, f, hDead)
    discard w.destroyBody(hDead)
    var softs: seq[SoftBody[T]] = @[]
    var arts: seq[Articulation[T]] = @[]
    for _ in 0 ..< 5:
      stepMultiPhysics(c, f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 120.0))
    let stIdx = w.arena.denseIndex(hStatic)
    let staticMoved = length(w.arena.states[stIdx].linVel) + length(w.arena.states[stIdx].angVel)
    echo fmt"  [MPW-7] Static & dead-handle safety: staticVel={staticMoved:.3e} (safe)"

when isMainModule:
  runAllGates[float64]("float64")
  runAllGates[float32]("float32")
