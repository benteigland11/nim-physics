## Two-way Akinci (2012) + variational XPBD fluid-rigid coupling parameterized over `T: SomeFloat`.
##
## Features:
## - Generational `BodyHandle` bindings resolved live each step via `w.arena.denseIndex(h)` (Trap #3)
## - Exact generalized inverse mass `S_i` including dynamic rigid-body linear & angular terms
## - Deterministic canonical ascending-`i` rigid impulse reduction across `T = 1..8` (Trap #2)
## - Partitions `btStatic` vs `{btKinematic, btDynamic}` (Trap #6)
## - Wakes sleeping dynamic bodies on non-zero fluid impulse & updates `invInertiaWorld` (Trap #4)
## - Zero double-gravity / double-integration when composed with `PhysicsWorld.step` (Trap #5)
## - Zero steady-state heap allocations via pre-sized `CoupledRigidScratch[T]` (Trap #9)

import std/math
import ../math/[vec3, mat3, quat]
import ../dynamics/[arena, world]
import ../parallel/pool
import ./kernels
import ./boundary
import ./pbf_solver

type
  FluidRigidBinding*[T: SomeFloat] = object
    handle*: BodyHandle
    localPts*: seq[Vec3[T]]
    psi*: seq[T]
    insetHalfSpacing*: bool

  CoupledRigidScratch*[T: SomeFloat] = object
    denseIdx*: seq[int32]
    isDynamic*: seq[bool]
    pos*, predPos*, prevPos*: seq[Vec3[T]]
    rot*, predRot*, prevRot*: seq[Quat[T]]
    vel*, omega*: seq[Vec3[T]]
    invMass*: seq[T]
    invInertiaBody*: seq[Vec3[T]]
    invInertiaWorld*: seq[Mat3[T]]
    dPosPbf*, dRotPbf*: seq[Vec3[T]]
    dvAccum*, dOmegaAccum*: seq[Vec3[T]]
    worldPts*: seq[Vec3[T]]
    worldPsi*: seq[T]
    worldBodyIdx*: seq[int32]
    dynGrid*: FluidHashGrid[T]
    dynGridInit*: bool

  FluidRigidCoupler*[T: SomeFloat] = object
    bindings*: seq[FluidRigidBinding[T]]
    scratch*: CoupledRigidScratch[T]

func computeWorldInvInertia[T: SomeFloat](rot: Quat[T]; invInertiaBody: Vec3[T]): Mat3[T] {.inline.} =
  let r = toMat3(rot)
  let c0 = col(r, 0) * invInertiaBody.x
  let c1 = col(r, 1) * invInertiaBody.y
  let c2 = col(r, 2) * invInertiaBody.z
  mat3FromColumns(c0, c1, c2) * transpose(r)

proc initFluidRigidCoupler*[T: SomeFloat](): FluidRigidCoupler[T] =
  FluidRigidCoupler[T](
    bindings: @[],
    scratch: CoupledRigidScratch[T](dynGridInit: false),
  )

proc registerRigidBody*[T: SomeFloat](
  c: var FluidRigidCoupler[T];
  w: PhysicsWorld[T];
  h: BodyHandle;
  fluid: PbfFluidSystem[T];
  insetHalfSpacing: bool = true;
) =
  ## Samples Akinci boundary particles for rigid body `h` and registers a generational
  ## `BodyHandle` binding. Safe for `ckConvex`, `ckCompound`, and `ckTriMesh`.
  let dIdx = w.arena.denseIndex(h)
  if dIdx < 0:
    return
  let sim = w.arena.sims[dIdx]
  let sp = fluid.cfg.particleSpacing
  var localPts: seq[Vec3[T]]
  case sim.colliderKind
  of ckConvex:
    localPts = sampleConvexShapeBoundary(sim.shape, sp, insetHalfSpacing)
  of ckCompound:
    let cmpIdx = int(sim.staticColliderIdx)
    if cmpIdx >= 0 and cmpIdx < w.compounds.len:
      localPts = sampleCompoundBoundary(w.compounds[cmpIdx], sp, insetHalfSpacing)
  of ckTriMesh:
    let mIdx = int(sim.staticColliderIdx)
    if mIdx >= 0 and mIdx < w.staticMeshes.len:
      localPts = sampleTriMeshBoundary(w.staticMeshes[mIdx], sp)
  of ckHeightField:
    localPts = @[]

  if localPts.len == 0:
    return

  let psi = computeAkinciPsi(localPts, fluid.kernel, fluid.cfg.restDensity)
  let binding = FluidRigidBinding[T](
    handle: h,
    localPts: localPts,
    psi: psi,
    insetHalfSpacing: insetHalfSpacing,
  )

  for i in 0 ..< c.bindings.len:
    if c.bindings[i].handle == h:
      c.bindings[i] = binding
      return
  c.bindings.add(binding)

proc unregisterRigidBody*[T: SomeFloat](c: var FluidRigidCoupler[T]; h: BodyHandle): bool =
  ## Removes the binding for `h` if present. Returns true if removed.
  for i in 0 ..< c.bindings.len:
    if c.bindings[i].handle == h:
      c.bindings.delete(i)
      return true
  false

# --- Parallel/Serial Coupled XPBD-PBF Workers ---

type
  CoupledPbfCtx[T: SomeFloat] = object
    n: int
    m, invM, rho0, invRho0, wSelf: T
    omega, alphaTilde, relaxEps: T
    subDt, invSubDt, xsphC, vortEps: T
    kernel: FluidKernel[T]
    pos, pred, vel, dp, vort: ptr UncheckedArray[Vec3[T]]
    lam, dLam, rho, vortMag: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbPsi: ptr UncheckedArray[T]
    dbBodyIdx: ptr UncheckedArray[int32]
    rbIsDyn: ptr UncheckedArray[bool]
    rbPredPos: ptr UncheckedArray[Vec3[T]]
    rbInvMass: ptr UncheckedArray[T]
    rbInvInertiaWorld: ptr UncheckedArray[Mat3[T]]

proc coupledPassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CoupledPbfCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    var rhoI = c.m * c.wSelf
    var gradI = zeroVec3[T]()
    var sumG = T(0)

    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      let r = length(rv)
      rhoI += c.m * evalW(c.kernel, r)
      let g = evalGradW(c.kernel, rv, r) * (c.m * c.invRho0)
      gradI = gradI + g
      sumG += c.invM * lengthSq(g)

    for k in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
      let b = int(c.sbIdx[k])
      let rv = pi - c.sbPos[b]
      let r = length(rv)
      let psiB = c.sbPsi[b]
      rhoI += psiB * evalW(c.kernel, r)
      gradI = gradI + evalGradW(c.kernel, rv, r) * (psiB * c.invRho0)

    # Moving/dynamic rigid boundaries: track up to 16 distinct dynamic bodies on stack
    var touchedB: array[16, int32]
    var jLins: array[16, Vec3[T]]
    var jAngs: array[16, Vec3[T]]
    var nTouched = 0

    for k in int(c.dbOff[i]) ..< int(c.dbOff[i + 1]):
      let b = int(c.dbIdx[k])
      let xb = c.dbPos[b]
      let rv = pi - xb
      let r = length(rv)
      let psiB = c.dbPsi[b]
      rhoI += psiB * evalW(c.kernel, r)
      let g = evalGradW(c.kernel, rv, r) * (psiB * c.invRho0)
      gradI = gradI + g
      let bi = c.dbBodyIdx[b]
      if c.rbIsDyn[int(bi)]:
        var slot = -1
        for u in 0 ..< nTouched:
          if touchedB[u] == bi:
            slot = u
            break
        if slot < 0 and nTouched < 16:
          slot = nTouched
          touchedB[slot] = bi
          jLins[slot] = zeroVec3[T]()
          jAngs[slot] = zeroVec3[T]()
          inc nTouched
        if slot >= 0:
          jLins[slot] = jLins[slot] - g
          jAngs[slot] = jAngs[slot] - cross(xb - c.rbPredPos[int(bi)], g)

    sumG += c.invM * lengthSq(gradI)
    for u in 0 ..< nTouched:
      let bi = int(touchedB[u])
      let jl = jLins[u]
      let ja = jAngs[u]
      sumG += c.rbInvMass[bi] * lengthSq(jl) + dot(ja, c.rbInvInertiaWorld[bi] * ja)

    c.rho[i] = rhoI
    let ci = rhoI * c.invRho0 - T(1)
    if ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
    else:
      var dl = -c.omega * (ci + c.alphaTilde * c.lam[i]) / (sumG + c.alphaTilde + c.relaxEps)
      let nl = min(T(0), c.lam[i] + dl)
      dl = nl - c.lam[i]
      c.lam[i] = nl
      c.dLam[i] = dl

proc coupledPassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CoupledPbfCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    let li = c.dLam[i]
    var dpi = zeroVec3[T]()

    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      dpi = dpi + evalGradW(c.kernel, rv, length(rv)) * ((li + c.dLam[j]) * c.invRho0)

    if li != T(0):
      for k in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
        let b = int(c.sbIdx[k])
        let rv = pi - c.sbPos[b]
        dpi = dpi + evalGradW(c.kernel, rv, length(rv)) * (li * c.sbPsi[b] * c.invM * c.invRho0)
      for k in int(c.dbOff[i]) ..< int(c.dbOff[i + 1]):
        let b = int(c.dbIdx[k])
        let rv = pi - c.dbPos[b]
        dpi = dpi + evalGradW(c.kernel, rv, length(rv)) * (li * c.dbPsi[b] * c.invM * c.invRho0)

    c.dp[i] = dpi

proc coupledApplyDpWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CoupledPbfCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    c.pred[i] = c.pred[i] + c.dp[i]

proc coupledVortCurlWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CoupledPbfCtx[T]](rawCtx)
  let vol0 = c.m * c.invRho0
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    let vi = c.vel[i]
    var w = zeroVec3[T]()
    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      let gw = evalGradW(c.kernel, rv, length(rv))
      w = w + cross(c.vel[j] - vi, gw)
    w = w * vol0
    c.vort[i] = w
    c.vortMag[i] = length(w)

proc coupledVortXsphWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CoupledPbfCtx[T]](rawCtx)
  let minRho = c.rho0 * T(0.5)
  let vol0 = c.m * c.invRho0
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    let vi = c.vel[i]
    var eta = zeroVec3[T]()
    var dvXsph = zeroVec3[T]()
    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      let r = length(rv)
      if c.xsphC > T(0):
        let w = evalW(c.kernel, r)
        dvXsph = dvXsph + (c.vel[j] - vi) * (c.m / max(c.rho[j], minRho) * w)
      if c.vortEps > T(0):
        eta = eta + evalGradW(c.kernel, rv, r) * (c.vortMag[j] * vol0)
    var vNew = vi + dvXsph * c.xsphC
    if c.vortEps > T(0):
      let eLen = length(eta)
      if eLen > vortNormEps:
        let nVec = eta * (T(1) / eLen)
        let fVort = cross(nVec, c.vort[i]) * c.vortEps
        vNew = vNew + fVort * c.subDt
    c.dp[i] = vNew

proc ensureCoupledScratch[T: SomeFloat](
  c: var FluidRigidCoupler[T];
  nBindings: int;
  totalPts: int;
  h: T;
) =
  template ensureLen(s: untyped; n: int) =
    if s.len != n: s.setLen(n)
  ensureLen(c.scratch.denseIdx, nBindings)
  ensureLen(c.scratch.isDynamic, nBindings)
  ensureLen(c.scratch.pos, nBindings)
  ensureLen(c.scratch.predPos, nBindings)
  ensureLen(c.scratch.prevPos, nBindings)
  ensureLen(c.scratch.rot, nBindings)
  ensureLen(c.scratch.predRot, nBindings)
  ensureLen(c.scratch.prevRot, nBindings)
  ensureLen(c.scratch.vel, nBindings)
  ensureLen(c.scratch.omega, nBindings)
  ensureLen(c.scratch.invMass, nBindings)
  ensureLen(c.scratch.invInertiaBody, nBindings)
  ensureLen(c.scratch.invInertiaWorld, nBindings)
  ensureLen(c.scratch.dPosPbf, nBindings)
  ensureLen(c.scratch.dRotPbf, nBindings)
  ensureLen(c.scratch.dvAccum, nBindings)
  ensureLen(c.scratch.dOmegaAccum, nBindings)
  ensureLen(c.scratch.worldPts, totalPts)
  ensureLen(c.scratch.worldPsi, totalPts)
  ensureLen(c.scratch.worldBodyIdx, totalPts)
  if not c.scratch.dynGridInit or c.scratch.dynGrid.tableSize < max(256, totalPts * 2):
    c.scratch.dynGrid = initFluidHashGrid[T](h, max(256, totalPts))
    c.scratch.dynGridInit = true

proc refreshWorldBoundaryPts[T: SomeFloat](c: var FluidRigidCoupler[T]) =
  var dst = 0
  for bi in 0 ..< c.bindings.len:
    if c.scratch.denseIdx[bi] < 0'i32:
      continue
    let p = c.scratch.predPos[bi]
    let q = c.scratch.predRot[bi]
    for k in 0 ..< c.bindings[bi].localPts.len:
      c.scratch.worldPts[dst] = p + rotate(q, c.bindings[bi].localPts[k])
      c.scratch.worldPsi[dst] = c.bindings[bi].psi[k]
      c.scratch.worldBodyIdx[dst] = int32(bi)
      inc dst

proc stepCoupledImpl[T: SomeFloat](
  f: var PbfFluidSystem[T];
  c: var FluidRigidCoupler[T];
  w: var PhysicsWorld[T];
  dt: T;
  poolPtr: ptr ForkJoinPool;
  standalone: bool;
  applyRigidGravity: bool;
  rigidLinearDamping: T;
  rigidAngularDamping: T;
) =
  let nf = f.pos.len
  if nf == 0 or dt <= T(0):
    return

  if c.bindings.len == 0:
    if poolPtr != nil:
      f.stepParallel(dt, poolPtr[])
    else:
      f.step(dt)
    return

  f.ensureFluidScratch()
  f.refreshStaticGridIfDirty()
  if f.fluidGrid.tableSize < nf * 2:
    f.fluidGrid = initFluidHashGrid[T](f.kernel.h, nf)

  let nb = c.bindings.len
  var totalDynPts = 0
  for bi in 0 ..< nb:
    let dIdx = w.arena.denseIndex(c.bindings[bi].handle)
    if dIdx >= 0:
      totalDynPts += c.bindings[bi].localPts.len

  c.ensureCoupledScratch(nb, totalDynPts, f.kernel.h)

  # Snapshot live rigid body state (Trap #3 & Trap #6)
  for bi in 0 ..< nb:
    let dIdx = w.arena.denseIndex(c.bindings[bi].handle)
    c.scratch.denseIdx[bi] = int32(dIdx)
    c.scratch.dvAccum[bi] = zeroVec3[T]()
    c.scratch.dOmegaAccum[bi] = zeroVec3[T]()
    if dIdx < 0:
      c.scratch.isDynamic[bi] = false
      c.scratch.invMass[bi] = T(0)
      c.scratch.invInertiaWorld[bi] = zeroMat3[T]()
      continue
    let sim = w.arena.sims[dIdx]
    let st = w.arena.states[dIdx]
    let dyn = sim.kind == btDynamic and sim.invMass > T(0)
    c.scratch.isDynamic[bi] = dyn
    c.scratch.pos[bi] = sim.pos
    c.scratch.predPos[bi] = sim.pos
    c.scratch.prevPos[bi] = sim.pos
    c.scratch.rot[bi] = sim.rot
    c.scratch.predRot[bi] = sim.rot
    c.scratch.prevRot[bi] = sim.rot
    c.scratch.vel[bi] = if sim.kind == btStatic: zeroVec3[T]() else: st.linVel
    c.scratch.omega[bi] = if sim.kind == btStatic: zeroVec3[T]() else: st.angVel
    c.scratch.invMass[bi] = if dyn: sim.invMass else: T(0)
    c.scratch.invInertiaBody[bi] = if dyn: sim.invInertiaBody else: zeroVec3[T]()
    c.scratch.invInertiaWorld[bi] =
      if dyn: computeWorldInvInertia(sim.rot, sim.invInertiaBody)
      else: zeroMat3[T]()

  let nSub = max(1, f.cfg.substeps)
  let nIter = max(1, f.cfg.iterations)
  let subDt = dt / T(nSub)
  let invSubDt = T(1) / subDt
  let invRho0 = T(1) / f.cfg.restDensity
  let alphaTilde = f.cfg.compliance / (subDt * subDt)
  let hasStatic = f.staticBoundaryPos.len > 0
  let hasDyn = totalDynPts > 0

  for _ in 0 ..< nSub:
    # 1. Predict fluid positions
    for i in 0 ..< nf:
      f.vel[i] = f.vel[i] + f.cfg.gravity * subDt
      f.scratch.pred[i] = f.pos[i] + f.vel[i] * subDt
    if f.cfg.enableDomainClamp:
      let dMin = f.cfg.domainMin
      let dMax = f.cfg.domainMax
      for i in 0 ..< nf:
        f.scratch.pred[i] = vec3(
          clamp(f.scratch.pred[i].x, dMin.x, dMax.x),
          clamp(f.scratch.pred[i].y, dMin.y, dMax.y),
          clamp(f.scratch.pred[i].z, dMin.z, dMax.z),
        )

    # 2. Predict rigid poses (NO extra gravity in stepFluidWithWorld — Trap #5)
    for bi in 0 ..< nb:
      let dIdx = int(c.scratch.denseIdx[bi])
      if dIdx < 0:
        continue
      c.scratch.prevPos[bi] = c.scratch.pos[bi]
      c.scratch.prevRot[bi] = c.scratch.rot[bi]
      let kind = w.arena.sims[dIdx].kind
      if kind == btStatic:
        c.scratch.predPos[bi] = c.scratch.pos[bi]
        c.scratch.predRot[bi] = c.scratch.rot[bi]
      else:
        if standalone and c.scratch.isDynamic[bi] and applyRigidGravity:
          let gScale = w.arena.sims[dIdx].gravityScale
          c.scratch.vel[bi] = c.scratch.vel[bi] + f.cfg.gravity * (gScale * subDt)
        c.scratch.predPos[bi] = c.scratch.pos[bi] + c.scratch.vel[bi] * subDt
        c.scratch.predRot[bi] = integrateWorldOmega(c.scratch.rot[bi], c.scratch.omega[bi], subDt)
        if c.scratch.isDynamic[bi]:
          c.scratch.invInertiaWorld[bi] = computeWorldInvInertia(
            c.scratch.predRot[bi], c.scratch.invInertiaBody[bi]
          )

    if hasDyn:
      c.refreshWorldBoundaryPts()
      c.scratch.dynGrid.rebuildFluidGrid(c.scratch.worldPts)

    # 3. Rebuild fluid grid & 2-pass CSR neighbor queries
    f.fluidGrid.rebuildFluidGrid(f.scratch.pred.toOpenArray(0, nf - 1))
    if poolPtr != nil:
      f.fluidGrid.queryFluidNeighborsParallel(
        f.scratch.pred.toOpenArray(0, nf - 1),
        f.scratch.pred.toOpenArray(0, nf - 1),
        f.kernel.h, true,
        f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx,
        poolPtr[],
      )
      if hasStatic:
        f.staticGrid.queryFluidNeighborsParallel(
          f.scratch.pred.toOpenArray(0, nf - 1),
          f.staticBoundaryPos,
          f.kernel.h, false,
          f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx,
          poolPtr[],
        )
      else:
        for i in 0 .. nf: f.scratch.sbOff[i] = 0'i32
      if hasDyn:
        c.scratch.dynGrid.queryFluidNeighborsParallel(
          f.scratch.pred.toOpenArray(0, nf - 1),
          c.scratch.worldPts,
          f.kernel.h, false,
          f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx,
          poolPtr[],
        )
      else:
        for i in 0 .. nf: f.scratch.dbOff[i] = 0'i32
    else:
      f.fluidGrid.queryFluidNeighbors(
        f.scratch.pred.toOpenArray(0, nf - 1),
        f.scratch.pred.toOpenArray(0, nf - 1),
        f.kernel.h, true,
        f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx,
      )
      if hasStatic:
        f.staticGrid.queryFluidNeighbors(
          f.scratch.pred.toOpenArray(0, nf - 1),
          f.staticBoundaryPos,
          f.kernel.h, false,
          f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx,
        )
      else:
        for i in 0 .. nf: f.scratch.sbOff[i] = 0'i32
      if hasDyn:
        c.scratch.dynGrid.queryFluidNeighbors(
          f.scratch.pred.toOpenArray(0, nf - 1),
          c.scratch.worldPts,
          f.kernel.h, false,
          f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx,
        )
      else:
        for i in 0 .. nf: f.scratch.dbOff[i] = 0'i32

    for i in 0 ..< nf:
      f.scratch.lam[i] = T(0)

    var ctx = CoupledPbfCtx[T](
      n: nf,
      m: f.particleMass,
      invM: f.invParticleMass,
      rho0: f.cfg.restDensity,
      invRho0: invRho0,
      wSelf: f.kernel.wZero,
      omega: f.cfg.jacobiOmega,
      alphaTilde: alphaTilde,
      relaxEps: f.cfg.relaxationEps,
      subDt: subDt,
      invSubDt: invSubDt,
      xsphC: f.cfg.xsphViscosity,
      vortEps: f.cfg.vorticityEps,
      kernel: f.kernel,
      pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
      pred: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.pred[0]),
      vel: cast[ptr UncheckedArray[Vec3[T]]](addr f.vel[0]),
      dp: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.dp[0]),
      vort: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.vort[0]),
      lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
      dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
      rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
      vortMag: cast[ptr UncheckedArray[T]](addr f.scratch.vortMag[0]),
      ffOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]),
      ffIdx: if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
      sbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]),
      sbIdx: if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
      dbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.dbOff[0]),
      dbIdx: if f.scratch.dbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.dbIdx[0]) else: nil,
      sbPos: if hasStatic: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
      sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
      dbPos: if hasDyn: cast[ptr UncheckedArray[Vec3[T]]](addr c.scratch.worldPts[0]) else: nil,
      dbPsi: if hasDyn: cast[ptr UncheckedArray[T]](addr c.scratch.worldPsi[0]) else: nil,
      dbBodyIdx: if hasDyn: cast[ptr UncheckedArray[int32]](addr c.scratch.worldBodyIdx[0]) else: nil,
      rbIsDyn: cast[ptr UncheckedArray[bool]](addr c.scratch.isDynamic[0]),
      rbPredPos: cast[ptr UncheckedArray[Vec3[T]]](addr c.scratch.predPos[0]),
      rbInvMass: cast[ptr UncheckedArray[T]](addr c.scratch.invMass[0]),
      rbInvInertiaWorld: cast[ptr UncheckedArray[Mat3[T]]](addr c.scratch.invInertiaWorld[0]),
    )

    # 4. Coupled XPBD-PBF iterations
    if f.cfg.solverMode == psmJacobi:
      for _ in 0 ..< nIter:
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, coupledPassAWorker[T], addr ctx)
          poolPtr[].parallelFor(nf, 64, coupledPassBWorker[T], addr ctx)
        else:
          coupledPassAWorker[T](0, nf, addr ctx)
          coupledPassBWorker[T](0, nf, addr ctx)

        # Canonical ascending-i rigid impulse reduction (Trap #2 — bitwise-identical T=1..8)
        if hasDyn:
          for bi in 0 ..< nb:
            c.scratch.dPosPbf[bi] = zeroVec3[T]()
            c.scratch.dRotPbf[bi] = zeroVec3[T]()
          for i in 0 ..< nf:
            let startK = int(f.scratch.dbOff[i])
            let endK = int(f.scratch.dbOff[i + 1])
            if startK >= endK:
              continue
            let li = f.scratch.dLam[i]
            if li == T(0):
              continue
            let pi = f.scratch.pred[i]
            for k in startK ..< endK:
              let b = int(f.scratch.dbIdx[k])
              let bi = int(c.scratch.worldBodyIdx[b])
              if c.scratch.isDynamic[bi]:
                let xb = c.scratch.worldPts[b]
                let rv = pi - xb
                let g = evalGradW(f.kernel, rv, length(rv)) * (c.scratch.worldPsi[b] * invRho0)
                let impLin = g * (-li)
                let impAng = cross(xb - c.scratch.predPos[bi], impLin)
                c.scratch.dPosPbf[bi] = c.scratch.dPosPbf[bi] + impLin * c.scratch.invMass[bi]
                c.scratch.dRotPbf[bi] = c.scratch.dRotPbf[bi] + (c.scratch.invInertiaWorld[bi] * impAng)

          var anyRigidMoved = false
          for bi in 0 ..< nb:
            if c.scratch.isDynamic[bi]:
              let dPos = c.scratch.dPosPbf[bi]
              let dRot = c.scratch.dRotPbf[bi]
              if lengthSq(dPos) > T(0) or lengthSq(dRot) > T(0):
                anyRigidMoved = true
                c.scratch.predPos[bi] = c.scratch.predPos[bi] + dPos
                c.scratch.predRot[bi] = integrateWorldOmega(c.scratch.predRot[bi], dRot, T(1))
                c.scratch.invInertiaWorld[bi] = computeWorldInvInertia(
                  c.scratch.predRot[bi], c.scratch.invInertiaBody[bi]
                )
                c.scratch.dvAccum[bi] = c.scratch.dvAccum[bi] + dPos * invSubDt
                c.scratch.dOmegaAccum[bi] = c.scratch.dOmegaAccum[bi] + dRot * invSubDt
                if standalone:
                  c.scratch.vel[bi] = c.scratch.vel[bi] + dPos * invSubDt
                  c.scratch.omega[bi] = c.scratch.omega[bi] + dRot * invSubDt
          if anyRigidMoved:
            c.refreshWorldBoundaryPts()

        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, coupledApplyDpWorker[T], addr ctx)
        else:
          coupledApplyDpWorker[T](0, nf, addr ctx)
    else:
      # Serial Gauss-Seidel two-way coupled mode
      let m = f.particleMass
      let invM = f.invParticleMass
      let wSelf = f.kernel.wZero
      let relaxEps = f.cfg.relaxationEps
      for _ in 0 ..< nIter:
        for i in 0 ..< nf:
          let pi = f.scratch.pred[i]
          var rhoI = m * wSelf
          var gradI = zeroVec3[T]()
          var sumG = T(0)

          for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
            let j = int(f.scratch.ffIdx[k])
            let rv = pi - f.scratch.pred[j]
            let r = length(rv)
            rhoI += m * evalW(f.kernel, r)
            let g = evalGradW(f.kernel, rv, r) * (m * invRho0)
            gradI = gradI + g
            sumG += invM * lengthSq(g)

          for k in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
            let b = int(f.scratch.sbIdx[k])
            let rv = pi - f.staticBoundaryPos[b]
            let r = length(rv)
            let psiB = f.staticBoundaryPsi[b]
            rhoI += psiB * evalW(f.kernel, r)
            gradI = gradI + evalGradW(f.kernel, rv, r) * (psiB * invRho0)

          var touchedB: array[16, int32]
          var jLins: array[16, Vec3[T]]
          var jAngs: array[16, Vec3[T]]
          var nTouched = 0
          for k in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]):
            let b = int(f.scratch.dbIdx[k])
            let xb = c.scratch.worldPts[b]
            let rv = pi - xb
            let r = length(rv)
            let psiB = c.scratch.worldPsi[b]
            rhoI += psiB * evalW(f.kernel, r)
            let g = evalGradW(f.kernel, rv, r) * (psiB * invRho0)
            gradI = gradI + g
            let bi = c.scratch.worldBodyIdx[b]
            if c.scratch.isDynamic[int(bi)]:
              var slot = -1
              for u in 0 ..< nTouched:
                if touchedB[u] == bi:
                  slot = u
                  break
              if slot < 0 and nTouched < 16:
                slot = nTouched
                touchedB[slot] = bi
                jLins[slot] = zeroVec3[T]()
                jAngs[slot] = zeroVec3[T]()
                inc nTouched
              if slot >= 0:
                jLins[slot] = jLins[slot] - g
                jAngs[slot] = jAngs[slot] - cross(xb - c.scratch.predPos[int(bi)], g)

          sumG += invM * lengthSq(gradI)
          for u in 0 ..< nTouched:
            let bi = int(touchedB[u])
            sumG += c.scratch.invMass[bi] * lengthSq(jLins[u]) +
                    dot(jAngs[u], c.scratch.invInertiaWorld[bi] * jAngs[u])

          f.scratch.rho[i] = rhoI
          let ci = rhoI * invRho0 - T(1)
          if ci <= T(0) and f.scratch.lam[i] >= T(0):
            continue
          var dl = -(ci + alphaTilde * f.scratch.lam[i]) / (sumG + alphaTilde + relaxEps)
          let nl = min(T(0), f.scratch.lam[i] + dl)
          dl = nl - f.scratch.lam[i]
          f.scratch.lam[i] = nl
          if dl == T(0):
            continue

          f.scratch.pred[i] = f.scratch.pred[i] + gradI * (invM * dl)
          for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
            let j = int(f.scratch.ffIdx[k])
            let rv = pi - f.scratch.pred[j]
            f.scratch.pred[j] = f.scratch.pred[j] + evalGradW(f.kernel, rv, length(rv)) * (-dl * invRho0)

          if nTouched > 0:
            for u in 0 ..< nTouched:
              let bi = int(touchedB[u])
              let dPos = jLins[u] * (c.scratch.invMass[bi] * dl)
              let dRot = c.scratch.invInertiaWorld[bi] * (jAngs[u] * dl)
              c.scratch.predPos[bi] = c.scratch.predPos[bi] + dPos
              c.scratch.predRot[bi] = integrateWorldOmega(c.scratch.predRot[bi], dRot, T(1))
              c.scratch.invInertiaWorld[bi] = computeWorldInvInertia(
                c.scratch.predRot[bi], c.scratch.invInertiaBody[bi]
              )
              c.scratch.dvAccum[bi] = c.scratch.dvAccum[bi] + dPos * invSubDt
              c.scratch.dOmegaAccum[bi] = c.scratch.dOmegaAccum[bi] + dRot * invSubDt
              if standalone:
                c.scratch.vel[bi] = c.scratch.vel[bi] + dPos * invSubDt
                c.scratch.omega[bi] = c.scratch.omega[bi] + dRot * invSubDt
            c.refreshWorldBoundaryPts()

    # 5. Update fluid velocities
    for i in 0 ..< nf:
      f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt

    # 6. Vorticity confinement + XSPH viscosity
    if f.cfg.vorticityEps > T(0) or f.cfg.xsphViscosity > T(0):
      if f.cfg.vorticityEps > T(0):
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, coupledVortCurlWorker[T], addr ctx)
        else:
          coupledVortCurlWorker[T](0, nf, addr ctx)
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, coupledVortXsphWorker[T], addr ctx)
      else:
        coupledVortXsphWorker[T](0, nf, addr ctx)
      for i in 0 ..< nf:
        f.vel[i] = f.scratch.dp[i]

    # 7. Commit fluid positions & advance scratch rigid poses for next substep
    for i in 0 ..< nf:
      f.pos[i] = f.scratch.pred[i]
    for bi in 0 ..< nb:
      if c.scratch.denseIdx[bi] < 0'i32:
        continue
      c.scratch.pos[bi] = c.scratch.predPos[bi]
      c.scratch.rot[bi] = c.scratch.predRot[bi]
      if standalone and c.scratch.isDynamic[bi]:
        if rigidLinearDamping > T(0):
          let fLin = max(T(0), T(1) - rigidLinearDamping * subDt)
          c.scratch.vel[bi] = c.scratch.vel[bi] * fLin
        if rigidAngularDamping > T(0):
          let fAng = max(T(0), T(1) - rigidAngularDamping * subDt)
          c.scratch.omega[bi] = c.scratch.omega[bi] * fAng

  # 8. Write back to PhysicsWorld (Trap #4 & Trap #5)
  for bi in 0 ..< nb:
    let dIdx = int(c.scratch.denseIdx[bi])
    if dIdx < 0 or not c.scratch.isDynamic[bi]:
      continue
    let dv = c.scratch.dvAccum[bi]
    let dw = c.scratch.dOmegaAccum[bi]
    let gotImpulse = lengthSq(dv) > T(0) or lengthSq(dw) > T(0)
    if standalone:
      w.arena.sims[dIdx].pos = c.scratch.pos[bi]
      w.arena.sims[dIdx].rot = c.scratch.rot[bi]
      w.arena.sims[dIdx].updateWorldInertia()
      w.arena.states[dIdx].linVel = c.scratch.vel[bi]
      w.arena.states[dIdx].angVel = c.scratch.omega[bi]
      if gotImpulse:
        w.wakeIslandOf(dIdx)
    else:
      if gotImpulse:
        w.wakeIslandOf(dIdx)
        w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + dv
        w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + dw

proc stepFluidWithWorld*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  c: var FluidRigidCoupler[T];
  w: var PhysicsWorld[T];
  dt: T;
) =
  ## Advances the fluid and applies pure PBF two-way velocity impulses into `w`
  ## (zero double-gravity / double-integration when followed by `w.step(dt)`).
  stepCoupledImpl(f, c, w, dt, nil, standalone = false, applyRigidGravity = false,
                  rigidLinearDamping = T(0), rigidAngularDamping = T(0))

proc stepFluidWithWorldParallel*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  c: var FluidRigidCoupler[T];
  w: var PhysicsWorld[T];
  dt: T;
  pool: var ForkJoinPool;
) =
  ## Parallel version of `stepFluidWithWorld`. Bitwise-identical to serial across `T = 1..8`.
  stepCoupledImpl(f, c, w, dt, addr pool, standalone = false, applyRigidGravity = false,
                  rigidLinearDamping = T(0), rigidAngularDamping = T(0))

proc stepFluidCoupledStandalone*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  c: var FluidRigidCoupler[T];
  w: var PhysicsWorld[T];
  dt: T;
  applyRigidGravity: bool = true;
  rigidLinearDamping: T = T(0);
  rigidAngularDamping: T = T(0);
) =
  ## Standalone coupled fluid-rigid step that integrates both fluid and registered
  ## dynamic rigid bodies in `w` directly (for pure fluid-rigid tests & benchmarks).
  stepCoupledImpl(f, c, w, dt, nil, standalone = true, applyRigidGravity = applyRigidGravity,
                  rigidLinearDamping = rigidLinearDamping, rigidAngularDamping = rigidAngularDamping)
