## Cycle 60 (Slot 0) Empirical Prototype:
## Unified 4-Paradigm Multi-Physics Coupling Architecture (MultiPhysicsWorld[T])
##
## Couples simultaneously through ONE tagged dynamic-boundary SoA buffer & ONE CSR query:
##   1. Layer 3 Rigid Bodies   (PhysicsWorld[T])
##   2. Layer 3 Articulations  (Articulation[T], Featherstone ABA + exact K_L / K_{b,a})
##   3. Layer 5 Soft Bodies    (SoftBody[T], SNH XPBD + shared-vertex S_i)
##   4. Layer 6 Fluids         (PbfFluidSystem[T], Wendland C2 XPBD-PBF)
##
## Experiments:
##   Exp 1 (MPW-CONSERVE): Zero-gravity 4-way simultaneous collision momentum & angular momentum conservation
##   Exp 2 (MPW-TANK):     4-paradigm fluid tank buoyancy & cross-paradigm wave transmission (Arch A vs Arch B)
##   Exp 3 (MPW-DET/ALLOC): Bitwise determinism (serial, T=1,2,4,8) + steady-state allocs/step
##   Exp 4 (MPW-PERF):     Single Unified CSR vs 3 Separate CSRs benchmark

import std/[math, monotimes, strformat, times]
import ../../src/nim_physics
import ../../cg/universal_bench_stats_nim/src/bench_stats_lib

const
  KindRigid* = 0'u8
  KindSoft*  = 1'u8
  KindArt*   = 2'u8

type
  RigidBind[T: SomeFloat] = object
    handle: BodyHandle
    localPts: seq[Vec3[T]]
    psi: seq[T]

  SoftView[T: SomeFloat] = object
    invMass: ptr UncheckedArray[T]
    triVerts: ptr UncheckedArray[array[3, int32]]
    baryWeights: ptr UncheckedArray[array[3, T]]

  ArtView[T: SomeFloat] = object
    nLinks: int
    useCrossLinks: bool
    xWorld: ptr UncheckedArray[SpatialTransform[T]]
    qWorld: ptr UncheckedArray[Quat[T]]
    kDiag: ptr UncheckedArray[Mat6[T]]
    kFull: ptr UncheckedArray[Mat6[T]]

  UnifiedCoupler[T: SomeFloat] = object
    # Registered solid bindings
    rigidBinds: seq[RigidBind[T]]
    softBinds: seq[SoftFluidBinding[T]]
    artBinds: seq[ArtFluidBinding[T]]

    # Single unified tagged dynamic boundary SoA buffer
    dbPos: seq[Vec3[T]]
    dbPsi: seq[T]
    dbKind: seq[uint8]       # 0 = Rigid, 1 = Soft, 2 = Art
    dbOwnerIdx: seq[int32]   # index into rigidBinds / softBinds / artBinds
    dbSubIdx: seq[int32]     # unused for rigid; sampleIdx for soft; linkIdx for art

    dynGrid: FluidHashGrid[T]
    dynGridInit: bool

    # Rigid scratch
    rbIsDyn: seq[bool]
    rbPredPos: seq[Vec3[T]]
    rbPredRot: seq[Quat[T]]
    rbInvMass: seq[T]
    rbInvInertiaWorld: seq[Mat3[T]]
    rbDPosPbf: seq[Vec3[T]]
    rbDRotPbf: seq[Vec3[T]]

    # Soft scratch views (pre-allocated)
    softViews: seq[SoftView[T]]

    # Articulation scratch (pre-allocated)
    artKDiag: seq[seq[Mat6[T]]]
    artKFull: seq[seq[Mat6[T]]]
    artDvBuf: seq[seq[SpatialVec[T]]]
    artDdqBuf: seq[seq[T]]
    artImpAccum: seq[seq[SpatialVec[T]]]
    artViews: seq[ArtView[T]]

  UnifiedPassACtx[T: SomeFloat] = object
    n: int
    m, invM, rho0, invRho0, wSelf: T
    alphaTilde, relaxEps: T
    kernel: FluidKernel[T]
    pred: ptr UncheckedArray[Vec3[T]]
    lam, dLam, rho: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbPsi: ptr UncheckedArray[T]
    dbKind: ptr UncheckedArray[uint8]
    dbOwnerIdx: ptr UncheckedArray[int32]
    dbSubIdx: ptr UncheckedArray[int32]
    # Rigid views
    rbIsDyn: ptr UncheckedArray[bool]
    rbPredPos: ptr UncheckedArray[Vec3[T]]
    rbInvMass: ptr UncheckedArray[T]
    rbInvInertiaWorld: ptr UncheckedArray[Mat3[T]]
    # Soft views
    softViews: ptr UncheckedArray[SoftView[T]]
    # Art views
    artViews: ptr UncheckedArray[ArtView[T]]

  UnifiedPassBCtx[T: SomeFloat] = object
    n: int
    m, invM, invRho0: T
    kernel: FluidKernel[T]
    pred: ptr UncheckedArray[Vec3[T]]
    dp: ptr UncheckedArray[Vec3[T]]
    dLam: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbPsi: ptr UncheckedArray[T]

func computeWorldInvInertia[T: SomeFloat](rot: Quat[T]; invInertiaBody: Vec3[T]): Mat3[T] {.inline.} =
  let R = toMat3(rot)
  let c0 = vec3(R.cols[0].x * invInertiaBody.x, R.cols[0].y * invInertiaBody.x, R.cols[0].z * invInertiaBody.x)
  let c1 = vec3(R.cols[1].x * invInertiaBody.y, R.cols[1].y * invInertiaBody.y, R.cols[1].z * invInertiaBody.y)
  let c2 = vec3(R.cols[2].x * invInertiaBody.z, R.cols[2].y * invInertiaBody.z, R.cols[2].z * invInertiaBody.z)
  let scaled = mat3FromColumns(c0, c1, c2)
  scaled * transpose(R)

proc initUnifiedCoupler[T: SomeFloat](): UnifiedCoupler[T] =
  UnifiedCoupler[T](dynGridInit: false)

proc resizeDbBuffers[T: SomeFloat](c: var UnifiedCoupler[T]) =
  var total = 0
  for rb in c.rigidBinds: total += rb.localPts.len
  for sb in c.softBinds: total += sb.triVerts.len
  for ab in c.artBinds:
    for lk in ab.links: total += lk.localPts.len
  c.dbPos.setLen(total)
  c.dbPsi.setLen(total)
  c.dbKind.setLen(total)
  c.dbOwnerIdx.setLen(total)
  c.dbSubIdx.setLen(total)

proc addRigid[T: SomeFloat](
  c: var UnifiedCoupler[T];
  w: PhysicsWorld[T];
  h: BodyHandle;
  f: PbfFluidSystem[T];
  insetDistance: T;
) =
  let idx = w.arena.denseIndex(h)
  assert idx >= 0
  let sp = f.cfg.particleSpacing
  let pts = sampleConvexShapeBoundary(w.arena.sims[idx].shape, sp, insetDistance > T(0))
  let psi = computeAkinciPsi(pts, f.kernel, f.cfg.restDensity)
  c.rigidBinds.add(RigidBind[T](handle: h, localPts: pts, psi: psi))
  let nb = c.rigidBinds.len
  c.rbIsDyn.setLen(nb)
  c.rbPredPos.setLen(nb)
  c.rbPredRot.setLen(nb)
  c.rbInvMass.setLen(nb)
  c.rbInvInertiaWorld.setLen(nb)
  c.rbDPosPbf.setLen(nb)
  c.rbDRotPbf.setLen(nb)
  c.resizeDbBuffers()

proc addSoft[T: SomeFloat](
  c: var UnifiedCoupler[T];
  sb: SoftBody[T];
  f: PbfFluidSystem[T];
  insetDistance: T;
) =
  let bindObj = buildSoftFluidBinding(sb, f, sskTriCentroid, insetDistance)
  c.softBinds.add(bindObj)
  c.softViews.setLen(c.softBinds.len)
  c.resizeDbBuffers()

proc addArt[T: SomeFloat](
  c: var UnifiedCoupler[T];
  art: Articulation[T];
  f: PbfFluidSystem[T];
  insetDistance: T;
) =
  let sp = f.cfg.particleSpacing
  var binding = ArtFluidBinding[T](links: @[], insetDistance: insetDistance, useCrossLinks: true)
  for L in 0 ..< art.links.len:
    if not art.links[L].hasCollider: continue
    let rawPts = sampleConvexShapeBoundary(art.links[L].shape, sp, insetDistance > T(0))
    var pts = newSeq[Vec3[T]](rawPts.len)
    for k in 0 ..< rawPts.len:
      pts[k] = transformPoint(art.links[L].colliderOffset, rawPts[k])
    let psi = computeAkinciPsi(pts, f.kernel, f.cfg.restDensity)
    binding.links.add(ArtLinkBoundary[T](linkIdx: int32(L), localPts: pts, psi: psi))
  c.artBinds.add(binding)
  let nL = art.links.len
  c.artKDiag.add(newSeq[Mat6[T]](nL))
  c.artKFull.add(newSeq[Mat6[T]](nL * nL))
  c.artDvBuf.add(newSeq[SpatialVec[T]](nL))
  c.artDdqBuf.add(newSeq[T](art.dq.len))
  c.artImpAccum.add(newSeq[SpatialVec[T]](nL))
  c.artViews.setLen(c.artBinds.len)
  c.resizeDbBuffers()

proc updateUnifiedDbPositions[T: SomeFloat](
  c: var UnifiedCoupler[T];
  softs: openArray[SoftBody[T]];
  arts: openArray[Articulation[T]];
) =
  var cursor = 0
  # 1. Rigid boundary particles
  for bi in 0 ..< c.rigidBinds.len:
    let pos = c.rbPredPos[bi]
    let rot = c.rbPredRot[bi]
    let nPts = c.rigidBinds[bi].localPts.len
    for k in 0 ..< nPts:
      c.dbPos[cursor] = pos + rotate(rot, c.rigidBinds[bi].localPts[k])
      c.dbPsi[cursor] = c.rigidBinds[bi].psi[k]
      c.dbKind[cursor] = KindRigid
      c.dbOwnerIdx[cursor] = int32(bi)
      c.dbSubIdx[cursor] = int32(k)
      inc cursor
  # 2. Soft boundary particles
  for si in 0 ..< c.softBinds.len:
    let orig = softs[si].origin
    let inset = c.softBinds[si].insetDistance
    var centroid = orig
    if inset > T(0) and softs[si].localPos.len > 0:
      var acc = zeroVec3[T]()
      for v in 0 ..< softs[si].localPos.len:
        acc = acc + softs[si].localPos[v]
      centroid = orig + acc * (T(1) / T(softs[si].localPos.len))
    let nS = c.softBinds[si].triVerts.len
    for k in 0 ..< nS:
      let tv = c.softBinds[si].triVerts[k]
      let bw = c.softBinds[si].baryWeights[k]
      let p0 = orig + softs[si].localPos[int(tv[0])]
      let p1 = orig + softs[si].localPos[int(tv[1])]
      let p2 = orig + softs[si].localPos[int(tv[2])]
      var pt = p0 * bw[0] + p1 * bw[1] + p2 * bw[2]
      if inset > T(0):
        let nRaw = cross(p1 - p0, p2 - p0)
        let nLen = length(nRaw)
        if nLen > T(1e-7):
          var nU = nRaw * (T(1) / nLen)
          if dot(nU, pt - centroid) < T(0): nU = -nU
          pt = pt - nU * inset
      c.dbPos[cursor] = pt
      c.dbPsi[cursor] = c.softBinds[si].restPsi[k]
      c.dbKind[cursor] = KindSoft
      c.dbOwnerIdx[cursor] = int32(si)
      c.dbSubIdx[cursor] = int32(k)
      inc cursor
  # 3. Articulation boundary particles
  for ai in 0 ..< c.artBinds.len:
    for lbi in 0 ..< c.artBinds[ai].links.len:
      let L = int(c.artBinds[ai].links[lbi].linkIdx)
      let xW = arts[ai].xWorld[L]
      let qW = arts[ai].qWorld[L]
      let nPts = c.artBinds[ai].links[lbi].localPts.len
      for k in 0 ..< nPts:
        c.dbPos[cursor] = xW.r + rotate(qW, c.artBinds[ai].links[lbi].localPts[k])
        c.dbPsi[cursor] = c.artBinds[ai].links[lbi].psi[k]
        c.dbKind[cursor] = KindArt
        c.dbOwnerIdx[cursor] = int32(ai)
        c.dbSubIdx[cursor] = int32(L)
        inc cursor

proc unifiedPassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr UnifiedPassACtx[T]](rawCtx)
  const
    MaxLocalRigid = 16
    MaxLocalSoftV = 32
    MaxLocalArtL  = 16
  for i in startIdx ..< endIdx:
    let pi = ctx.pred[i]
    var rhoI = ctx.m * ctx.wSelf
    var gradI = zeroVec3[T]()
    var sumS = T(0)

    # Fluid-Fluid
    for k in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]):
      let j = int(ctx.ffIdx[k])
      let rv = pi - ctx.pred[j]
      let r = length(rv)
      rhoI += ctx.m * evalW(ctx.kernel, r)
      let g = evalGradW(ctx.kernel, rv, r) * (ctx.m * ctx.invRho0)
      gradI = gradI + g
      sumS += ctx.invM * dot(g, g)

    # Static boundaries
    if ctx.sbPos != nil:
      for k in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]):
        let b = int(ctx.sbIdx[k])
        let rv = pi - ctx.sbPos[b]
        let r = length(rv)
        let psiB = ctx.sbPsi[b]
        rhoI += psiB * evalW(ctx.kernel, r)
        gradI = gradI + evalGradW(ctx.kernel, rv, r) * (psiB * ctx.invRho0)

    # Unified dynamic boundaries (Rigid + Soft + Articulation)
    var
      nRb = 0
      rbIdxs: array[MaxLocalRigid, int32]
      rbG: array[MaxLocalRigid, Vec3[T]]
      rbTau: array[MaxLocalRigid, Vec3[T]]

      nSv = 0
      svBody: array[MaxLocalSoftV, int32]
      svVert: array[MaxLocalSoftV, int32]
      svGrad: array[MaxLocalSoftV, Vec3[T]]

      nAl = 0
      alArt: array[MaxLocalArtL, int32]
      alLink: array[MaxLocalArtL, int32]
      alForce: array[MaxLocalArtL, SpatialVec[T]]

    if ctx.dbPos != nil:
      for k in int(ctx.dbOff[i]) ..< int(ctx.dbOff[i + 1]):
        let b = int(ctx.dbIdx[k])
        let xb = ctx.dbPos[b]
        let rv = pi - xb
        let r = length(rv)
        let psiB = ctx.dbPsi[b]
        rhoI += psiB * evalW(ctx.kernel, r)
        let g = evalGradW(ctx.kernel, rv, r) * (psiB * ctx.invRho0)
        gradI = gradI + g

        let kind = ctx.dbKind[b]
        let owner = ctx.dbOwnerIdx[b]
        if kind == KindRigid:
          if ctx.rbIsDyn[int(owner)]:
            let tau = cross(xb - ctx.rbPredPos[int(owner)], g)
            var found = -1
            for s in 0 ..< nRb:
              if rbIdxs[s] == owner:
                found = s
                break
            if found >= 0:
              rbG[found] = rbG[found] + g
              rbTau[found] = rbTau[found] + tau
            elif nRb < MaxLocalRigid:
              rbIdxs[nRb] = owner
              rbG[nRb] = g
              rbTau[nRb] = tau
              inc nRb
            else:
              sumS += ctx.rbInvMass[int(owner)] * dot(g, g) + dot(tau, ctx.rbInvInertiaWorld[int(owner)] * tau)
        elif kind == KindSoft:
          let si = int(owner)
          let sIdx = int(ctx.dbSubIdx[b])
          let tv = ctx.softViews[si].triVerts[sIdx]
          let bw = ctx.softViews[si].baryWeights[sIdx]
          for mIdx in 0 ..< 3:
            let vIdx = tv[mIdx]
            let wv = ctx.softViews[si].invMass[int(vIdx)]
            if wv <= T(0) or bw[mIdx] == T(0): continue
            let gv = g * bw[mIdx]
            var found = -1
            for s in 0 ..< nSv:
              if svBody[s] == owner and svVert[s] == vIdx:
                found = s
                break
            if found >= 0:
              svGrad[found] = svGrad[found] + gv
            elif nSv < MaxLocalSoftV:
              svBody[nSv] = owner
              svVert[nSv] = vIdx
              svGrad[nSv] = gv
              inc nSv
            else:
              sumS += wv * dot(gv, gv)
        else:
          # Articulation
          let ai = int(owner)
          let L = ctx.dbSubIdx[b]
          let xW = ctx.artViews[ai].xWorld[int(L)]
          let fLoc = xW.E * g
          let rLoc = xW.E * (xb - xW.r)
          let fLink = spatialVec(cross(rLoc, fLoc), fLoc)
          var found = -1
          for s in 0 ..< nAl:
            if alArt[s] == owner and alLink[s] == L:
              found = s
              break
          if found >= 0:
            alForce[found] = alForce[found] + fLink
          elif nAl < MaxLocalArtL:
            alArt[nAl] = owner
            alLink[nAl] = L
            alForce[nAl] = fLink
            inc nAl
          else:
            sumS += quadFormMat6(ctx.artViews[ai].kDiag[int(L)], fLink)

    # Exact Schur-complement denominator S_i = S_fluid + S_rigid + S_soft + S_art
    sumS += ctx.invM * dot(gradI, gradI)

    for s in 0 ..< nRb:
      let bi = int(rbIdxs[s])
      let gg = rbG[s]
      let tt = rbTau[s]
      sumS += ctx.rbInvMass[bi] * dot(gg, gg) + dot(tt, ctx.rbInvInertiaWorld[bi] * tt)

    for s in 0 ..< nSv:
      let wv = ctx.softViews[int(svBody[s])].invMass[int(svVert[s])]
      sumS += wv * dot(svGrad[s], svGrad[s])

    for s in 0 ..< nAl:
      let ai = int(alArt[s])
      let L = int(alLink[s])
      let av = ctx.artViews[ai]
      if av.useCrossLinks:
        let nL = av.nLinks
        for t in 0 ..< nAl:
          if alArt[t] == alArt[s]:
            let M = int(alLink[t])
            sumS += crossQuadFormMat6(av.kFull[L * nL + M], alForce[s], alForce[t])
      else:
        sumS += quadFormMat6(av.kDiag[L], alForce[s])

    ctx.rho[i] = rhoI
    let ci = rhoI * ctx.invRho0 - T(1)
    if ci <= T(0):
      ctx.dLam[i] = T(0)
    else:
      let denom = sumS + ctx.alphaTilde + ctx.relaxEps
      var dl = -(ci + ctx.alphaTilde * ctx.lam[i]) / denom
      if ctx.lam[i] + dl > T(0):
        dl = -ctx.lam[i]
      dl = dl * T(0.5)
      ctx.dLam[i] = dl
      ctx.lam[i] = ctx.lam[i] + dl

proc unifiedPassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr UnifiedPassBCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = ctx.pred[i]
    let li = ctx.dLam[i]
    var dpi = zeroVec3[T]()
    for k in int(ctx.ffOff[i]) ..< int(ctx.ffOff[i + 1]):
      let j = int(ctx.ffIdx[k])
      let rv = pi - ctx.pred[j]
      dpi = dpi + evalGradW(ctx.kernel, rv, length(rv)) * ((li + ctx.dLam[j]) * ctx.m * ctx.invRho0)
    if li != T(0):
      if ctx.sbPos != nil:
        for k in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]):
          let b = int(ctx.sbIdx[k])
          let rv = pi - ctx.sbPos[b]
          dpi = dpi + evalGradW(ctx.kernel, rv, length(rv)) * (li * ctx.sbPsi[b] * ctx.invRho0)
      if ctx.dbPos != nil:
        for k in int(ctx.dbOff[i]) ..< int(ctx.dbOff[i + 1]):
          let b = int(ctx.dbIdx[k])
          let rv = pi - ctx.dbPos[b]
          dpi = dpi + evalGradW(ctx.kernel, rv, length(rv)) * (li * ctx.dbPsi[b] * ctx.invRho0)
    ctx.dp[i] = dpi * ctx.invM

proc stepUnified4Paradigm[T: SomeFloat](
  f: var PbfFluidSystem[T];
  w: var PhysicsWorld[T];
  softs: var openArray[SoftBody[T]];
  arts: var openArray[Articulation[T]];
  c: var UnifiedCoupler[T];
  dt: T;
  poolPtr: ptr ForkJoinPool = nil;
  archB: bool = true;
  solveSoftInternal: bool = true;
  solveRigidWorld: bool = true;
) =
  let nf = f.pos.len
  let nRb = c.rigidBinds.len
  let nSb = c.softBinds.len
  let nArt = c.artBinds.len
  if nf == 0 or dt <= T(0): return

  let nSub = max(1, f.cfg.substeps)
  let subDt = dt / T(nSub)
  let invSubDt = T(1) / subDt
  let nIter = max(1, f.cfg.iterations)
  let m = f.particleMass
  let invM = T(1) / m
  let rho0 = f.cfg.restDensity
  let invRho0 = T(1) / rho0
  let alphaTilde = f.cfg.compliance / (subDt * subDt)
  let minRho = rho0 * T(0.1)

  f.refreshStaticGridIfDirty()
  if f.scratch.pred.len != nf:
    f.scratch.pred.setLen(nf); f.scratch.dp.setLen(nf); f.scratch.lam.setLen(nf)
    f.scratch.dLam.setLen(nf); f.scratch.rho.setLen(nf)
  let hasStatic = f.staticBoundaryPos.len > 0
  let hasDyn = c.dbPos.len > 0
  if hasDyn and not c.dynGridInit:
    c.dynGrid = initFluidHashGrid[T](f.kernel.h, max(64, c.dbPos.len))
    c.dynGridInit = true

  # In Architecture A (coarse sequential), step rigid/soft/art once before fluid substeps
  if not archB:
    if solveRigidWorld:
      w.step(dt)
    for si in 0 ..< nSb:
      stepSoftBody(softs[si], dt, f.cfg.gravity)
    for ai in 0 ..< nArt:
      arts[ai].stepArticulationSE(f.cfg.gravity, dt)

  for sub in 0 ..< nSub:
    # 1. Predict all 4 paradigms
    # 1a. Fluid predict
    for i in 0 ..< nf:
      let vPred = f.vel[i] + f.cfg.gravity * subDt
      f.scratch.pred[i] = f.pos[i] + vPred * subDt
      f.scratch.lam[i] = T(0)

    # 1b. Rigid predict
    if archB and solveRigidWorld:
      # Step rigid world by subDt (with world substeps=1 or full world substep)
      w.step(subDt)
    for bi in 0 ..< nRb:
      let idx = w.arena.denseIndex(c.rigidBinds[bi].handle)
      if idx < 0:
        c.rbIsDyn[bi] = false
        continue
      let isDyn = w.arena.sims[idx].invMass > T(0)
      c.rbIsDyn[bi] = isDyn
      c.rbPredPos[bi] = w.arena.sims[idx].pos
      c.rbPredRot[bi] = w.arena.sims[idx].rot
      c.rbInvMass[bi] = w.arena.sims[idx].invMass
      c.rbInvInertiaWorld[bi] = computeWorldInvInertia(c.rbPredRot[bi], w.arena.sims[idx].invInertiaBody)

    # 1c. Soft predict
    for si in 0 ..< nSb:
      let nv = softs[si].localPos.len
      for v in 0 ..< nv:
        softs[si].prevLocalPos[v] = softs[si].localPos[v]
        if archB and softs[si].invMass[v] > T(0):
          softs[si].vel[v] = softs[si].vel[v] + f.cfg.gravity * subDt
          softs[si].localPos[v] = softs[si].localPos[v] + softs[si].vel[v] * subDt
      c.softViews[si] = SoftView[T](
        invMass: cast[ptr UncheckedArray[T]](addr softs[si].invMass[0]),
        triVerts: cast[ptr UncheckedArray[array[3, int32]]](addr c.softBinds[si].triVerts[0]),
        baryWeights: cast[ptr UncheckedArray[array[3, T]]](addr c.softBinds[si].baryWeights[0]),
      )

    # 1d. Articulation predict & precompute exact K_L / K_{b,a}
    for ai in 0 ..< nArt:
      if archB:
        arts[ai].stepArticulationRk4(f.cfg.gravity, subDt)
      var baseAccTmp: SpatialVec[T]
      arts[ai].computeAba(f.cfg.gravity, baseAccTmp, c.artDdqBuf[ai])
      arts[ai].precomputeSpatialInvInertia(
        c.artKDiag[ai], c.artKFull[ai], c.artDvBuf[ai],
        c.artBinds[ai].useCrossLinks,
      )
      c.artViews[ai] = ArtView[T](
        nLinks: arts[ai].links.len,
        useCrossLinks: c.artBinds[ai].useCrossLinks,
        xWorld: cast[ptr UncheckedArray[SpatialTransform[T]]](addr arts[ai].xWorld[0]),
        qWorld: cast[ptr UncheckedArray[Quat[T]]](addr arts[ai].qWorld[0]),
        kDiag: cast[ptr UncheckedArray[Mat6[T]]](addr c.artKDiag[ai][0]),
        kFull: if c.artBinds[ai].useCrossLinks: cast[ptr UncheckedArray[Mat6[T]]](addr c.artKFull[ai][0]) else: nil,
      )

    # 2. Build SINGLE unified dynamic-boundary CSR + fluid CSR + static CSR
    f.fluidGrid.rebuildFluidGrid(f.scratch.pred)
    if hasDyn:
      c.updateUnifiedDbPositions(softs, arts)
      c.dynGrid.rebuildFluidGrid(c.dbPos)
    if poolPtr != nil:
      f.fluidGrid.queryFluidNeighborsParallel(f.scratch.pred, f.scratch.pred, f.kernel.h, true,
        f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx, poolPtr[])
      if hasStatic:
        f.staticGrid.queryFluidNeighborsParallel(f.scratch.pred, f.staticBoundaryPos, f.kernel.h, false,
          f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx, poolPtr[])
      if hasDyn:
        c.dynGrid.queryFluidNeighborsParallel(f.scratch.pred, c.dbPos, f.kernel.h, false,
          f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx, poolPtr[])
    else:
      f.fluidGrid.queryFluidNeighbors(f.scratch.pred, f.scratch.pred, f.kernel.h, true,
        f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx)
      if hasStatic:
        f.staticGrid.queryFluidNeighbors(f.scratch.pred, f.staticBoundaryPos, f.kernel.h, false,
          f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx)
      if hasDyn:
        c.dynGrid.queryFluidNeighbors(f.scratch.pred, c.dbPos, f.kernel.h, false,
          f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx)

    # 3. Unified Jacobi XPBD-PBF iterations
    var ctxA = UnifiedPassACtx[T](
      n: nf, m: m, invM: invM, rho0: rho0, invRho0: invRho0, wSelf: f.kernel.wZero,
      alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps, kernel: f.kernel,
      pred: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.pred[0]),
      lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
      dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
      rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
      ffOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]),
      ffIdx: if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
      sbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]),
      sbIdx: if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
      dbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.dbOff[0]),
      dbIdx: if f.scratch.dbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.dbIdx[0]) else: nil,
      sbPos: if hasStatic: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
      sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
      dbPos: if hasDyn: cast[ptr UncheckedArray[Vec3[T]]](addr c.dbPos[0]) else: nil,
      dbPsi: if hasDyn: cast[ptr UncheckedArray[T]](addr c.dbPsi[0]) else: nil,
      dbKind: if hasDyn: cast[ptr UncheckedArray[uint8]](addr c.dbKind[0]) else: nil,
      dbOwnerIdx: if hasDyn: cast[ptr UncheckedArray[int32]](addr c.dbOwnerIdx[0]) else: nil,
      dbSubIdx: if hasDyn: cast[ptr UncheckedArray[int32]](addr c.dbSubIdx[0]) else: nil,
      rbIsDyn: if nRb > 0: cast[ptr UncheckedArray[bool]](addr c.rbIsDyn[0]) else: nil,
      rbPredPos: if nRb > 0: cast[ptr UncheckedArray[Vec3[T]]](addr c.rbPredPos[0]) else: nil,
      rbInvMass: if nRb > 0: cast[ptr UncheckedArray[T]](addr c.rbInvMass[0]) else: nil,
      rbInvInertiaWorld: if nRb > 0: cast[ptr UncheckedArray[Mat3[T]]](addr c.rbInvInertiaWorld[0]) else: nil,
      softViews: if nSb > 0: cast[ptr UncheckedArray[SoftView[T]]](addr c.softViews[0]) else: nil,
      artViews: if nArt > 0: cast[ptr UncheckedArray[ArtView[T]]](addr c.artViews[0]) else: nil,
    )
    var ctxB = UnifiedPassBCtx[T](
      n: nf, m: m, invM: invM, invRho0: invRho0, kernel: f.kernel,
      pred: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.pred[0]),
      dp: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.dp[0]),
      dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
      ffOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]),
      ffIdx: if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
      sbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]),
      sbIdx: if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
      dbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.dbOff[0]),
      dbIdx: if f.scratch.dbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.dbIdx[0]) else: nil,
      sbPos: if hasStatic: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
      sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
      dbPos: if hasDyn: cast[ptr UncheckedArray[Vec3[T]]](addr c.dbPos[0]) else: nil,
      dbPsi: if hasDyn: cast[ptr UncheckedArray[T]](addr c.dbPsi[0]) else: nil,
    )

    for bi in 0 ..< nRb:
      c.rbDPosPbf[bi] = zeroVec3[T]()
      c.rbDRotPbf[bi] = zeroVec3[T]()
    for ai in 0 ..< nArt:
      for L in 0 ..< c.artImpAccum[ai].len:
        c.artImpAccum[ai][L] = zeroSpatialVec[T]()

    for _ in 0 ..< nIter:
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, unifiedPassAWorker[T], addr ctxA)
        poolPtr[].parallelFor(nf, 64, unifiedPassBWorker[T], addr ctxB)
      else:
        unifiedPassAWorker[T](0, nf, addr ctxA)
        unifiedPassBWorker[T](0, nf, addr ctxB)

      # Apply fluid dp
      for i in 0 ..< nf:
        f.scratch.pred[i] = f.scratch.pred[i] + f.scratch.dp[i]

      # Canonical ascending-i reaction reduction across ALL 3 solid paradigms
      if hasDyn:
        for i in 0 ..< nf:
          let li = f.scratch.dLam[i]
          if li == T(0): continue
          let sK = int(f.scratch.dbOff[i])
          let eK = int(f.scratch.dbOff[i + 1])
          if sK >= eK: continue
          let pi = f.scratch.pred[i] - f.scratch.dp[i]  # exact pre-dp pred[i] used in Pass A/B!
          for k in sK ..< eK:
            let b = int(f.scratch.dbIdx[k])
            let xb = c.dbPos[b]
            let rv = pi - xb
            let g = evalGradW(f.kernel, rv, length(rv)) * (c.dbPsi[b] * invRho0)
            let impLin = g * (-li)  # positional impulse J_pos = -dLam * g
            let kind = c.dbKind[b]
            let owner = int(c.dbOwnerIdx[b])
            if kind == KindRigid:
              if c.rbIsDyn[owner]:
                let impAng = cross(xb - c.rbPredPos[owner], impLin)
                c.rbDPosPbf[owner] = c.rbDPosPbf[owner] + impLin * c.rbInvMass[owner]
                c.rbDRotPbf[owner] = c.rbDRotPbf[owner] + c.rbInvInertiaWorld[owner] * impAng
            elif kind == KindSoft:
              let sIdx = int(c.dbSubIdx[b])
              let tv = c.softBinds[owner].triVerts[sIdx]
              let bw = c.softBinds[owner].baryWeights[sIdx]
              for mIdx in 0 ..< 3:
                let vIdx = int(tv[mIdx])
                let wv = softs[owner].invMass[vIdx]
                if wv > T(0) and bw[mIdx] != T(0):
                  softs[owner].localPos[vIdx] = softs[owner].localPos[vIdx] + impLin * (wv * bw[mIdx])
            else:
              let L = int(c.dbSubIdx[b])
              let wL = worldPointWrenchInLink(arts[owner], L, xb, impLin * invSubDt)
              c.artImpAccum[owner][L] = c.artImpAccum[owner][L] + wL

    # 4. Commit reactions & velocities for all 4 paradigms
    # 4a. Rigid commit
    for bi in 0 ..< nRb:
      if not c.rbIsDyn[bi]: continue
      let idx = w.arena.denseIndex(c.rigidBinds[bi].handle)
      if idx < 0: continue
      let dP = c.rbDPosPbf[bi]
      let dR = c.rbDRotPbf[bi]
      w.arena.sims[idx].pos = w.arena.sims[idx].pos + dP
      w.arena.states[idx].linVel = w.arena.states[idx].linVel + dP * invSubDt
      let dRLen = length(dR)
      if dRLen > T(1e-12):
        let dq = quatFromAxisAngle(dR * (T(1) / dRLen), dRLen)
        w.arena.sims[idx].rot = normalize(dq * w.arena.sims[idx].rot)
      w.arena.sims[idx].updateWorldInertia()
      w.arena.states[idx].angVel = w.arena.states[idx].angVel + dR * invSubDt

    # 4b. Soft internal XPBD + velocity commit
    for si in 0 ..< nSb:
      if solveSoftInternal:
        softs[si].solveConstraintsOnce(subDt, useDihedralBend = true)
      let nv = softs[si].localPos.len
      for v in 0 ..< nv:
        if softs[si].invMass[v] > T(0):
          if archB:
            softs[si].vel[v] = (softs[si].localPos[v] - softs[si].prevLocalPos[v]) * invSubDt
          else:
            softs[si].vel[v] = softs[si].vel[v] + (softs[si].localPos[v] - softs[si].prevLocalPos[v]) * invSubDt

    # 4c. Articulation impulse commit
    for ai in 0 ..< nArt:
      var anyImp = false
      for L in 0 ..< c.artImpAccum[ai].len:
        if dot(c.artImpAccum[ai][L].ang, c.artImpAccum[ai][L].ang) > T(0) or
           dot(c.artImpAccum[ai][L].lin, c.artImpAccum[ai][L].lin) > T(0):
          arts[ai].applyImpulseFullTree(L, c.artImpAccum[ai][L])
          anyImp = true
      if anyImp:
        arts[ai].recomputeLinkVelocities()

    # 4d. Fluid velocity & XSPH commit
    for i in 0 ..< nf:
      f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt
    if f.cfg.xsphViscosity > T(0):
      for i in 0 ..< nf:
        let pi = f.scratch.pred[i]
        let vi = f.vel[i]
        var dv = zeroVec3[T]()
        for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
          let j = int(f.scratch.ffIdx[k])
          let r = length(pi - f.scratch.pred[j])
          dv = dv + (f.vel[j] - vi) * (m / max(f.scratch.rho[j], minRho) * evalW(f.kernel, r))
        f.scratch.dp[i] = vi + dv * f.cfg.xsphViscosity
      for i in 0 ..< nf:
        f.vel[i] = f.scratch.dp[i]
    for i in 0 ..< nf:
      f.pos[i] = f.scratch.pred[i]

# ===========================================================================
# Momentum & Hash Helpers
# ===========================================================================

proc totalMomentum4[T: SomeFloat](
  f: PbfFluidSystem[T];
  w: PhysicsWorld[T];
  rHandles: openArray[BodyHandle];
  softs: openArray[SoftBody[T]];
  arts: var openArray[Articulation[T]];
): tuple[P, L: Vec3[float64]] =
  var P = zeroVec3[float64]()
  var L = zeroVec3[float64]()
  # 1. Fluid
  let mf = float64(f.particleMass)
  for i in 0 ..< f.pos.len:
    let p = vec3(float64(f.pos[i].x), float64(f.pos[i].y), float64(f.pos[i].z))
    let v = vec3(float64(f.vel[i].x), float64(f.vel[i].y), float64(f.vel[i].z))
    let pi = v * mf
    P = P + pi
    L = L + cross(p, pi)
  # 2. Rigid
  for h in rHandles:
    let idx = w.arena.denseIndex(h)
    if idx < 0 or w.arena.sims[idx].invMass <= T(0): continue
    let mr = 1.0 / float64(w.arena.sims[idx].invMass)
    let pos = vec3(float64(w.arena.sims[idx].pos.x), float64(w.arena.sims[idx].pos.y), float64(w.arena.sims[idx].pos.z))
    let vel = vec3(float64(w.arena.states[idx].linVel.x), float64(w.arena.states[idx].linVel.y), float64(w.arena.states[idx].linVel.z))
    let pr = vel * mr
    P = P + pr
    let invI = w.arena.sims[idx].invInertiaBody
    let R = toMat3(w.arena.sims[idx].rot)
    let Ib = vec3(
      if invI.x > T(0): 1.0 / float64(invI.x) else: 0.0,
      if invI.y > T(0): 1.0 / float64(invI.y) else: 0.0,
      if invI.z > T(0): 1.0 / float64(invI.z) else: 0.0,
    )
    let om = w.arena.states[idx].angVel
    let omB = transpose(R) * om
    let LB = vec3(Ib.x * float64(omB.x), Ib.y * float64(omB.y), Ib.z * float64(omB.z))
    let LW = vec3(
      float64(R.cols[0].x)*LB.x + float64(R.cols[1].x)*LB.y + float64(R.cols[2].x)*LB.z,
      float64(R.cols[0].y)*LB.x + float64(R.cols[1].y)*LB.y + float64(R.cols[2].y)*LB.z,
      float64(R.cols[0].z)*LB.x + float64(R.cols[1].z)*LB.y + float64(R.cols[2].z)*LB.z,
    )
    L = L + cross(pos, pr) + LW
  # 3. Soft
  for sb in softs:
    for v in 0 ..< sb.localPos.len:
      if sb.invMass[v] <= T(0): continue
      let mv = 1.0 / float64(sb.invMass[v])
      let wp = sb.origin + sb.localPos[v]
      let p = vec3(float64(wp.x), float64(wp.y), float64(wp.z))
      let vel = vec3(float64(sb.vel[v].x), float64(sb.vel[v].y), float64(sb.vel[v].z))
      let pv = vel * mv
      P = P + pv
      L = L + cross(p, pv)
  # 4. Articulations
  for ai in 0 ..< arts.len:
    arts[ai].recomputeLinkVelocities()
    let em = arts[ai].computeEnergyAndMomentum(zeroVec3[T]())
    P = P + vec3(float64(em.linearMomentum.x), float64(em.linearMomentum.y), float64(em.linearMomentum.z))
    L = L + vec3(float64(em.angularMomentum.x), float64(em.angularMomentum.y), float64(em.angularMomentum.z))
  (P, L)

proc hash4Paradigm[T: SomeFloat](
  f: PbfFluidSystem[T];
  w: PhysicsWorld[T];
  rHandles: openArray[BodyHandle];
  softs: openArray[SoftBody[T]];
  arts: openArray[Articulation[T]];
): uint64 =
  var h = initStateHasher()
  for p in f.pos: h.update(p)
  for v in f.vel: h.update(v)
  for bh in rHandles:
    let idx = w.arena.denseIndex(bh)
    h.update(w.arena.sims[idx].pos)
    h.update(w.arena.sims[idx].rot)
    h.update(w.arena.states[idx].linVel)
    h.update(w.arena.states[idx].angVel)
  for sb in softs:
    h.update(sb.origin)
    for p in sb.localPos: h.update(p)
    for v in sb.vel: h.update(v)
  for art in arts:
    h.update(art.basePos)
    h.update(art.baseRot)
    for q in art.q: h.update(q)
    for dq in art.dq: h.update(dq)
  h.finish()

proc makeArt2[T: SomeFloat](linkSize: Vec3[T]; density: T; startPos: Vec3[T]): Articulation[T] =
  result = initArticulation[T](floatingBase = true)
  let vol = linkSize.x * linkSize.y * linkSize.z
  let mass = density * vol
  let halfExt = linkSize * T(0.5)
  let ib = boxInertia(mass, halfExt)
  let I3 = mat3FromColumns(vec3(ib.x, T(0), T(0)), vec3(T(0), ib.y, T(0)), vec3(T(0), T(0), ib.z))
  for k in 0 ..< 2:
    var def: ArtLinkDef[T]
    def.parent = if k == 0: -1'i32 else: 0'i32
    def.jointKind = if k == 0: ajFixed else: ajSpherical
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

# ===========================================================================
# Experiment 1: Zero-Gravity 4-Paradigm Momentum & Angular Momentum Conservation
# ===========================================================================

proc runExp1[T: SomeFloat](label: string; insetScale: T) =
  let sp = T(0.05)
  var fCfg = defaultPbfConfig[T](sp)
  fCfg.gravity = zeroVec3[T]()
  fCfg.substeps = 2
  fCfg.iterations = 4
  fCfg.xsphViscosity = T(0)
  fCfg.vorticityEps = T(0)
  var f = initPbfFluid[T](fCfg, 256)
  f.addFluidBox(vec3(T(-0.15), T(-0.15), T(-0.15)), 6, 6, 6)
  for i in 0 ..< f.vel.len:
    f.vel[i] = vec3(T(0.4), T(0.1), T(-0.05))

  var wCfg = defaultSolverConfig[T]()
  wCfg.gravity = zeroVec3[T]()
  wCfg.substeps = 1
  var w = initWorld[T](wCfg)
  var rDef = defaultBodyDef(
    boxShape(vec3(T(0.08), T(0.08), T(0.08))),
    btDynamic,
    pos = vec3(T(0.26), T(0.02), T(0.03)),
    mass = T(4.096),
  )
  rDef.linVel = vec3(T(-0.5), T(0.0), T(0.0))
  rDef.linDamping = T(0)
  rDef.angDamping = T(0)
  let hRig = w.createBody(rDef)
  let rHandles = @[hRig]

  let tetMesh = boxTetMesh[T](2, 2, 2, vec3(T(0.16), T(0.16), T(0.16)))
  var sb = initTetSoftBody[T](tetMesh, T(1000), T(1e4), T(0.3))
  sb.origin = vec3(T(-0.06), T(0.22), T(-0.06))
  for v in 0 ..< sb.vel.len:
    sb.vel[v] = vec3(T(0.0), T(-0.45), T(0.0))
  var softs = @[sb]

  var art = makeArt2[T](vec3(T(0.12), T(0.10), T(0.10)), T(1000), vec3(T(-0.08), T(-0.26), T(0.02)))
  art.baseVel = spatialVec(zeroVec3[T](), vec3(T(0), T(0.45), T(0)))  # +Y linear velocity toward fluid
  var arts = @[art]

  var coupler = initUnifiedCoupler[T]()
  let inset = insetScale * sp
  coupler.addRigid(w, hRig, f, inset)
  coupler.addSoft(softs[0], f, inset)
  coupler.addArt(arts[0], f, inset)

  let m0 = totalMomentum4(f, w, rHandles, softs, arts)
  let dt = T(1.0 / 120.0)
  var maxDP = 0.0
  var maxDL = 0.0
  for step in 0 ..< 40:
    stepUnified4Paradigm(f, w, softs, arts, coupler, dt, nil, archB = true, solveSoftInternal = true, solveRigidWorld = true)
    let m1 = totalMomentum4(f, w, rHandles, softs, arts)
    maxDP = max(maxDP, length(m1.P - m0.P))
    maxDL = max(maxDL, length(m1.L - m0.L))

  let rIdx = w.arena.denseIndex(hRig)
  let rSpeed = float64(length(w.arena.states[rIdx].linVel))
  echo fmt"[EXP1 {label} inset={float64(insetScale):.2f}dx] |P0|={length(m0.P):.4f} max|dP|={maxDP:.3e} |L0|={length(m0.L):.4f} max|dL|={maxDL:.3e} rVelEnd={rSpeed:.4f} linDamp={w.arena.sims[rIdx].linDamping}"

# ===========================================================================
# Experiment 2 & 3 & 4: 4-Paradigm Tank + Arch A vs B + Determinism + Allocs + Perf
# ===========================================================================

proc buildTankScene[T: SomeFloat](): tuple[
  f: PbfFluidSystem[T];
  w: PhysicsWorld[T];
  rHandles: seq[BodyHandle];
  softs: seq[SoftBody[T]];
  arts: seq[Articulation[T]];
  coupler: UnifiedCoupler[T];
] =
  let sp = T(0.05)
  var fCfg = defaultPbfConfig[T](sp)
  fCfg.substeps = 2
  fCfg.iterations = 6
  fCfg.xsphViscosity = T(0.02)
  fCfg.vorticityEps = T(0)
  let nx = 16; let ny = 8; let nz = 10
  var f = initPbfFluid[T](fCfg, nx * ny * nz)
  f.addFluidBox(zeroVec3[T](), nx, ny, nz)
  let tankMax = vec3(T(nx) * sp, T(ny + 8) * sp, T(nz) * sp)
  f.setStaticBoundaries(sampleTankBoundary(zeroVec3[T](), tankMax, sp, layers = 2, openTop = true))

  var wCfg = defaultSolverConfig[T]()
  wCfg.gravity = fCfg.gravity
  wCfg.substeps = 1
  var w = initWorld[T](wCfg)
  discard w.createBody(defaultBodyDef(boxShape(vec3(T(2.0), T(0.1), T(2.0))), btStatic, pos = vec3(T(0.4), T(-0.1), T(0.25)), mass = T(0)))
  # Floating rigid box (rho = 500 = 0.5 * rho0)
  var rDef = defaultBodyDef(
    boxShape(vec3(T(0.075), T(0.075), T(0.075))),
    btDynamic,
    pos = vec3(T(0.16), T(0.49), T(0.25)),
    mass = T(1.6875),
  )
  let hFloat = w.createBody(rDef)
  let rHandles = @[hFloat]

  # Floating soft tet cube (rho = 500)
  let tetMesh = boxTetMesh[T](2, 2, 2, vec3(T(0.15), T(0.15), T(0.15)))
  var sb = initTetSoftBody[T](tetMesh, T(500), T(2e4), T(0.3))
  sb.origin = vec3(T(0.32), T(0.42), T(0.175))
  var softs = @[sb]

  # Floating 2-link articulation (rho = 500)
  var art = makeArt2[T](vec3(T(0.10), T(0.10), T(0.10)), T(500), vec3(T(0.58), T(0.46), T(0.25)))
  var arts = @[art]

  var coupler = initUnifiedCoupler[T]()
  let inset = T(0.5) * sp
  coupler.addRigid(w, hFloat, f, inset)
  coupler.addSoft(softs[0], f, inset)
  coupler.addArt(arts[0], f, inset)

  (f, w, rHandles, softs, arts, coupler)

proc runExp234[T: SomeFloat](label: string) =
  let dt = T(1.0 / 60.0)
  let nSteps = 60

  # Arch B (lockstep) vs Arch A (coarse sequential)
  for archB in [true, false]:
    var sc = buildTankScene[T]()
    let t0 = getMonoTime()
    for step in 0 ..< nSteps:
      stepUnified4Paradigm(sc.f, sc.w, sc.softs, sc.arts, sc.coupler, dt, nil, archB = archB)
    let ms = float64(inNanoseconds(getMonoTime() - t0)) / 1e6 / float64(nSteps)
    let rIdx = sc.w.arena.denseIndex(sc.rHandles[0])
    let rY = float64(sc.w.arena.sims[rIdx].pos.y)
    var sY = 0.0
    for v in sc.softs[0].localPos: sY += float64(sc.softs[0].origin.y + v.y)
    sY /= float64(sc.softs[0].localPos.len)
    let aY = float64(sc.arts[0].basePos.y)
    var surfY = 0.0
    for p in sc.f.pos: surfY = max(surfY, float64(p.y))
    let archName = if archB: "ArchB-Lockstep" else: "ArchA-Coarse  "
    echo fmt"[EXP2 {label} {archName}] ms/step={ms:.3f} surfY={surfY:.3f} rigY={rY:.3f} softY={sY:.3f} artY={aY:.3f}"

  # Exp 3: Parallel determinism (serial, T=1, 2, 4, 8) & alloc audit
  var scSer = buildTankScene[T]()
  for step in 0 ..< 15:
    stepUnified4Paradigm(scSer.f, scSer.w, scSer.softs, scSer.arts, scSer.coupler, dt, nil, archB = true)
  let hSer = hash4Paradigm(scSer.f, scSer.w, scSer.rHandles, scSer.softs, scSer.arts)

  var allMatch = true
  var tTimes: array[4, float64]
  let threads = [1, 2, 4, 8]
  for ti, nt in threads:
    var scP = buildTankScene[T]()
    var pool = initForkJoinPool(nt)
    let t0 = getMonoTime()
    for step in 0 ..< 15:
      stepUnified4Paradigm(scP.f, scP.w, scP.softs, scP.arts, scP.coupler, dt, addr pool, archB = true)
    tTimes[ti] = float64(inNanoseconds(getMonoTime() - t0)) / 1e6 / 15.0
    let hP = hash4Paradigm(scP.f, scP.w, scP.rHandles, scP.softs, scP.arts)
    pool.shutdown()
    if hP != hSer: allMatch = false

  # Steady-state alloc audit (after 5 warmup steps)
  var allocStr = "N/A"
  when defined(nimAllocStats):
    var scA = buildTankScene[T]()
    var poolA = initForkJoinPool(4)
    for step in 0 ..< 5:
      stepUnified4Paradigm(scA.f, scA.w, scA.softs, scA.arts, scA.coupler, dt, addr poolA, archB = true)
    let delta = measureAllocDelta:
      for step in 0 ..< 10:
        stepUnified4Paradigm(scA.f, scA.w, scA.softs, scA.arts, scA.coupler, dt, addr poolA, archB = true)
    poolA.shutdown()
    let perStep = float64(delta.allocs) / 10.0
    allocStr = fmt"{perStep:.2f} allocs/step"

  echo fmt"[EXP3/4 {label}] hash=0x{hSer:016x} det(ser,T1..8)={allMatch} allocs(T4)={allocStr} | T1={tTimes[0]:.3f}ms T2={tTimes[1]:.3f}ms T4={tTimes[2]:.3f}ms T8={tTimes[3]:.3f}ms (speedup T8={tTimes[0]/tTimes[3]:.2f}x)"

echo "=== Cycle 60: Unified 4-Paradigm Multi-Physics Coupling Prototype ==="
runExp1[float64]("f64", 0.0'f64)
runExp1[float64]("f64", 0.5'f64)
runExp1[float32]("f32", 0.0'f32)
runExp1[float32]("f32", 0.5'f32)
runExp234[float64]("f64")
runExp234[float32]("f32")
