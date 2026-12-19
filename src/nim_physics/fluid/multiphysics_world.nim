## Layer 6: Unified 4-Paradigm Multi-Physics Orchestrator (Build Slice 16)
##
## Composes all four 3D physics paradigms in a single lockstep, zero-allocation,
## bitwise-deterministic (`serial == T=1,2,4,8`, `ARC == ORC`) solver:
##   1. Layer 3 Rigid Bodies (`PhysicsWorld[T]`)
##   2. Layer 3 Featherstone Articulations (`Articulation[T]`, zero-alloc RK4 + `K_L` / `K_{b,a}`)
##   3. Layer 5 XPBD Soft Bodies (`SoftBody[T]`, zero-alloc rigid-soft coupling)
##   4. Layer 6 XPBD-PBF Fluids (`PbfFluidSystem[T]`, unified tagged dynamic-boundary SoA)
##
## Additional hydrodynamic & solid-solid features:
##   - Central Monaghan-Cleary boundary viscosity (exact linear & angular momentum conservation)
##   - Opt-in Akinci (2013) cohesion `C(r)` + curvature surface tension & fluid-solid adhesion `A(r)`
##   - Direct Rigid-Articulation 2-way narrowphase contact (`collideShapes` + Featherstone `K_L` + PGS)
##
## References:
## - Macklin, Muller, Chentanez & Kim (2014), ACM TOG 33(4), Article 153
## - Akinci, Ihmsen, Akinci, Solenthaler & Teschner (2012), ACM TOG 31(4), Article 62
## - Akinci, Akinci & Teschner (2013), ACM TOG 32(6), Article 182
## - Cleary (1998), Appl. Math. Modelling 22(12), 981-993; Monaghan (2005), Rep. Prog. Phys. 68(8)
## - Featherstone (2008), Rigid Body Dynamics Algorithms

import std/math
import ../math/[vec3, mat3, quat, transform, aabb]
import ../determinism
import ../collision/[shapes, analytic]
import ../dynamics/[arena, spatial, articulation, contact_cache, world]
import ../soft/[soft_body, xpbd, coupling]
import ../parallel/pool
import ./[kernels, boundary, pbf_solver, fluid_coupling, fluid_multiphysics]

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
    enableRigidArtWarmStart*: bool     ## Default true (persistent contact warm-start cache)
    rigidArtWarmStartScale*: T         ## Default 0.95
    rigidArtRestitutionThresh*: T      ## Default 0.25 m/s (bounce guard skips warm-start)
    enableSoftArtContact*: bool        ## Default true (completes 6/6 pairwise couplings)
    softArtPgsIters*: int              ## Default 6
    softArtBaumgarte*: T               ## Default 0.2
    softArtSlop*: T                    ## Default 0.0005
    softArtPosPushFrac*: T             ## Default 0.8 (mass-weighted positional pushback)
    softArtFriction*: T                ## Default 0.5
    softArtRestitution*: T             ## Default 0.1
    useArtRk4*: bool            ## Default true (zero-alloc RK4 for articulations)
    softSubstepsPerFluidSubstep*: int ## Default 1

  RaWarmEntry*[T: SomeFloat] = object
    artIdx*, linkIdx*, rBindIdx*: int32
    featureId*: uint64
    localOnRigid*, normal*: Vec3[T]
    jn*, jt1*, jt2*: T

  RaContact[T: SomeFloat] = object
    rBindIdx, rDense, artIdx, linkIdx: int32
    featureId: uint64
    localOnRigid, pt, nOnRigid, t1, t2: Vec3[T]
    pen, targetVn, fric: T
    jnAcc, jt1Acc, jt2Acc: T

  SaContact[T: SomeFloat] = object
    softIdx, vertIdx, artIdx, linkIdx: int32
    pt, nOnSoft, t1, t2: Vec3[T]
    pen, targetVn, fric: T
    jnAcc, jt1Acc, jt2Acc: T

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
    softRigidScratch: SoftRigidScratch[T]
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
    # Rigid-Art & Soft-Art contact scratch + persistent warm-start cache (zero-alloc)
    raContacts: seq[RaContact[T]]
    raWarmPrev*, raWarmCurr*: seq[RaWarmEntry[T]]
    raWarmHits*: int
    saContacts: seq[SaContact[T]]
    softAabbs: seq[Aabb[T]]
    artKFresh: seq[bool]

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
    enableRigidArtWarmStart: true,
    rigidArtWarmStartScale: T(0.95),
    rigidArtRestitutionThresh: T(0.25),
    enableSoftArtContact: true,
    softArtPgsIters: 6,
    softArtBaumgarte: T(0.2),
    softArtSlop: T(0.0005),
    softArtPosPushFrac: T(0.8),
    softArtFriction: T(0.5),
    softArtRestitution: T(0.1),
    useArtRk4: true,
    softSubstepsPerFluidSubstep: 1,
  )

proc initMultiPhysicsCoupler*[T: SomeFloat](
  cfg: MultiPhysicsConfig[T] = defaultMultiPhysicsConfig[T]()
): MultiPhysicsCoupler[T] =
  MultiPhysicsCoupler[T](
    cfg: cfg,
    dynGridInit: false,
    raContacts: newSeqOfCap[RaContact[T]](128),
    raWarmPrev: newSeqOfCap[RaWarmEntry[T]](128),
    raWarmCurr: newSeqOfCap[RaWarmEntry[T]](128),
    saContacts: newSeqOfCap[SaContact[T]](256),
  )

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

# --- Shared Featherstone K_L Precomputation Helper (Trap 7) ---
proc ensureArtKReady[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  arts: var openArray[Articulation[T]];
  reuseFresh: bool;
) =
  let na = arts.len
  if c.artKDiag.len < na: c.artKDiag.setLen(na)
  if c.artKFull.len < na: c.artKFull.setLen(na)
  if c.artDvBuf.len < na: c.artDvBuf.setLen(na)
  if c.artDdqBuf.len < na: c.artDdqBuf.setLen(na)
  if c.artKFresh.len < na: c.artKFresh.setLen(na)
  for aIdx in 0 ..< na:
    let nL = arts[aIdx].links.len
    if c.artKDiag[aIdx].len != nL: c.artKDiag[aIdx].setLen(nL)
    if c.artKFull[aIdx].len != nL * nL: c.artKFull[aIdx].setLen(nL * nL)
    if c.artDvBuf[aIdx].len != nL: c.artDvBuf[aIdx].setLen(nL)
    if c.artDdqBuf[aIdx].len != arts[aIdx].nV: c.artDdqBuf[aIdx].setLen(arts[aIdx].nV)
    if (not reuseFresh) or (not c.artKFresh[aIdx]):
      var tmpBaseAcc: SpatialVec[T]
      arts[aIdx].computeAba(zeroVec3[T](), tmpBaseAcc, c.artDdqBuf[aIdx])
      arts[aIdx].precomputeSpatialInvInertia(
        c.artKDiag[aIdx], c.artKFull[aIdx], c.artDvBuf[aIdx],
        computeCrossLinks = false,
      )
      c.artKFresh[aIdx] = true

# --- Direct Rigid-Articulation Narrowphase Contact (AABB + Persistent Warm-Start + Featherstone K_L + PGS) ---
proc resolveRigidArtContacts*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  w: var PhysicsWorld[T];
  arts: var openArray[Articulation[T]];
  subDt: T;
  reuseArtK: bool = false;
) =
  c.raContacts.setLen(0)
  c.raWarmCurr.setLen(0)
  c.raWarmHits = 0
  let wsEnabled = c.cfg.enableRigidArtWarmStart and c.cfg.rigidArtWarmStartScale > T(0)
  let wsScale = c.cfg.rigidArtWarmStartScale
  let restThresh = c.cfg.rigidArtRestitutionThresh
  let matchRadSq = T(0.02) * T(0.02)

  for aIdx in 0 ..< arts.len:
    arts[aIdx].forwardKinematics()
    let nL = arts[aIdx].links.len
    for lIdx in 0 ..< nL:
      template link(): untyped = arts[aIdx].links[lIdx]
      if not link.hasCollider: continue
      let xW = arts[aIdx].xWorld[lIdx]
      let linkXf = transform(arts[aIdx].qWorld[lIdx], xW.r) * link.colliderOffset
      let linkAabb = computeAabb(link.shape, linkXf)
      for rBindIdx in 0 ..< c.rigidBinds.len:
        let dIdx = w.arena.denseIndex(c.rigidBinds[rBindIdx].handle)
        if dIdx < 0: continue
        template sim(): untyped = w.arena.sims[dIdx]
        let rXf = transform(sim.rot, sim.pos)
        let rAabb = computeAabb(sim.shape, rXf)
        if not overlaps(linkAabb, rAabb): continue
        let mf = collideShapes(sim.shape, rXf, link.shape, linkXf)
        if mf.count > 0:
          let rest = max(sim.restitution, link.restitution)
          let fric = sqrt(max(T(0), sim.friction * link.friction))
          let invRotR = inverse(sim.rot)
          for pIdx in 0 ..< mf.count:
            let pt = (mf.points[pIdx].worldA + mf.points[pIdx].worldB) * T(0.5)
            let nOnR = -mf.normal
            let (t1, t2) = duffOnb(nOnR)
            let vArt0 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], pt)
            let vRig0 = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, pt - sim.pos)
            let vn0 = dot(vRig0 - vArt0, nOnR)
            let penVal = mf.points[pIdx].penetration
            let isBounce = vn0 < -restThresh
            let tVn =
              if isBounce: -rest * vn0
              elif penVal > c.cfg.rigidArtSlop and c.cfg.rigidArtBaumgarte > T(0):
                (c.cfg.rigidArtBaumgarte / subDt) * (penVal - c.cfg.rigidArtSlop)
              else: T(0)
            let localR = rotate(invRotR, pt - sim.pos)
            let fid = mf.points[pIdx].featureId

            var jnInit = T(0)
            var jt1Init = T(0)
            var jt2Init = T(0)
            if wsEnabled and (not isBounce) and c.raWarmPrev.len > 0:
              var bestIdx = -1
              var bestDistSq = matchRadSq
              for p in 0 ..< c.raWarmPrev.len:
                if c.raWarmPrev[p].artIdx != int32(aIdx) or
                   c.raWarmPrev[p].linkIdx != int32(lIdx) or
                   c.raWarmPrev[p].rBindIdx != int32(rBindIdx):
                  continue
                if fid != 0'u64 and c.raWarmPrev[p].featureId == fid:
                  bestIdx = p
                  break
                let dSq = lengthSq(c.raWarmPrev[p].localOnRigid - localR)
                if dSq < bestDistSq:
                  bestDistSq = dSq
                  bestIdx = p
              if bestIdx >= 0:
                let prev = c.raWarmPrev[bestIdx]
                jnInit = max(T(0), prev.jn * wsScale)
                let (rj1, rj2) = reprojectTangentImpulse(
                  prev.normal, nOnR, prev.jt1 * wsScale, prev.jt2 * wsScale
                )
                jt1Init = rj1
                jt2Init = rj2
                let maxJt = fric * jnInit
                let jtLen = sqrt(jt1Init * jt1Init + jt2Init * jt2Init)
                if jtLen > maxJt and jtLen > T(1e-24):
                  let sc = maxJt / jtLen
                  jt1Init *= sc
                  jt2Init *= sc
                inc c.raWarmHits

            c.raContacts.add(RaContact[T](
              rBindIdx: int32(rBindIdx), rDense: int32(dIdx),
              artIdx: int32(aIdx), linkIdx: int32(lIdx),
              featureId: fid, localOnRigid: localR,
              pt: pt, nOnRigid: nOnR, t1: t1, t2: t2, pen: penVal,
              targetVn: tVn, fric: fric,
              jnAcc: jnInit, jt1Acc: jt1Init, jt2Acc: jt2Init,
            ))

  if c.raContacts.len == 0:
    swap(c.raWarmPrev, c.raWarmCurr)
    return

  ensureArtKReady(c, arts, reuseArtK)

  # Apply warm-start impulses before PGS iterations
  if c.raWarmHits > 0:
    for ci in 0 ..< c.raContacts.len:
      let ct = c.raContacts[ci]
      let imp = ct.nOnRigid * ct.jnAcc + ct.t1 * ct.jt1Acc + ct.t2 * ct.jt2Acc
      if lengthSq(imp) > T(0):
        let dIdx = int(ct.rDense)
        let aIdx = int(ct.artIdx)
        let lIdx = int(ct.linkIdx)
        template sim(): untyped = w.arena.sims[dIdx]
        if sim.kind == btDynamic and sim.invMass > T(0):
          let rRigid = ct.pt - sim.pos
          w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + imp * sim.invMass
          w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * cross(rRigid, imp)
          w.wakeBody(c.rigidBinds[ct.rBindIdx].handle)
        arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(arts[aIdx].xWorld[lIdx], ct.pt, -imp))

  let nIters = max(1, c.cfg.rigidArtPgsIters)
  for _ in 0 ..< nIters:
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
      let vn = dot(vRigid - vArt, ct.nOnRigid)

      var kRigid = T(0)
      if isRigidDyn:
        let rn = cross(rRigid, ct.nOnRigid)
        kRigid = sim.invMass + dot(rn, sim.invInertiaWorld * rn)
      let wN = worldPointWrenchInLink(xW, ct.pt, ct.nOnRigid)
      let kArt = quadFormMat6(c.artKDiag[aIdx][lIdx], wN)
      let kTot = kRigid + kArt
      if kTot <= T(1e-24): continue

      let dJnRaw = (ct.targetVn - vn) / kTot
      let newJn = max(T(0), c.raContacts[ci].jnAcc + dJnRaw)
      let dJn = newJn - c.raContacts[ci].jnAcc
      c.raContacts[ci].jnAcc = newJn
      if dJn != T(0):
        let impN = ct.nOnRigid * dJn
        if isRigidDyn:
          w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + impN * sim.invMass
          w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * cross(rRigid, impN)
          w.wakeBody(c.rigidBinds[ct.rBindIdx].handle)
        arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -impN))

      if ct.fric > T(0) and c.raContacts[ci].jnAcc > T(0):
        let vArt2 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
        let vRigid2 = w.arena.states[dIdx].linVel + cross(w.arena.states[dIdx].angVel, rRigid)
        let vRel2 = vRigid2 - vArt2
        let vt1 = dot(vRel2, ct.t1)
        let vt2 = dot(vRel2, ct.t2)

        var kRigT1 = T(0); var kRigT2 = T(0)
        if isRigidDyn:
          let rt1 = cross(rRigid, ct.t1)
          let rt2 = cross(rRigid, ct.t2)
          kRigT1 = sim.invMass + dot(rt1, sim.invInertiaWorld * rt1)
          kRigT2 = sim.invMass + dot(rt2, sim.invInertiaWorld * rt2)
        let wT1 = worldPointWrenchInLink(xW, ct.pt, ct.t1)
        let wT2 = worldPointWrenchInLink(xW, ct.pt, ct.t2)
        let kTotT1 = kRigT1 + quadFormMat6(c.artKDiag[aIdx][lIdx], wT1)
        let kTotT2 = kRigT2 + quadFormMat6(c.artKDiag[aIdx][lIdx], wT2)
        var newJt1 = c.raContacts[ci].jt1Acc + (if kTotT1 > T(1e-24): -vt1 / kTotT1 else: T(0))
        var newJt2 = c.raContacts[ci].jt2Acc + (if kTotT2 > T(1e-24): -vt2 / kTotT2 else: T(0))
        let maxJt = ct.fric * c.raContacts[ci].jnAcc
        let jtLen = sqrt(newJt1 * newJt1 + newJt2 * newJt2)
        if jtLen > maxJt and jtLen > T(1e-24):
          let sc = maxJt / jtLen
          newJt1 *= sc
          newJt2 *= sc
        let dJt1 = newJt1 - c.raContacts[ci].jt1Acc
        let dJt2 = newJt2 - c.raContacts[ci].jt2Acc
        c.raContacts[ci].jt1Acc = newJt1
        c.raContacts[ci].jt2Acc = newJt2
        let appliedJt = ct.t1 * dJt1 + ct.t2 * dJt2
        if lengthSq(appliedJt) > T(0):
          if isRigidDyn:
            w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + appliedJt * sim.invMass
            w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + sim.invInertiaWorld * cross(rRigid, appliedJt)
          arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -appliedJt))

  for ci in 0 ..< c.raContacts.len:
    let ct = c.raContacts[ci]
    c.raWarmCurr.add(RaWarmEntry[T](
      artIdx: ct.artIdx, linkIdx: ct.linkIdx, rBindIdx: ct.rBindIdx,
      featureId: ct.featureId, localOnRigid: ct.localOnRigid,
      normal: ct.nOnRigid, jn: ct.jnAcc, jt1: ct.jt1Acc, jt2: ct.jt2Acc,
    ))
  swap(c.raWarmPrev, c.raWarmCurr)

# --- Direct Soft-Articulation 2-Way Contact (AABB + testVertexVsShape + Featherstone K_L + PGS + Pushback) ---
proc resolveSoftArtContacts*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T];
  softs: var openArray[SoftBody[T]];
  arts: var openArray[Articulation[T]];
  subDt: T;
  reuseArtK: bool = false;
) =
  c.saContacts.setLen(0)
  let ns = softs.len
  let na = arts.len
  if ns == 0 or na == 0: return

  if c.softAabbs.len != ns: c.softAabbs.setLen(ns)
  for sIdx in 0 ..< ns:
    let nv = softs[sIdx].localPos.len
    if nv == 0:
      c.softAabbs[sIdx] = Aabb[T](min: zeroVec3[T](), max: zeroVec3[T]())
      continue
    let orig = softs[sIdx].origin
    let vr = softs[sIdx].vertexRadius
    var bMin = orig + softs[sIdx].localPos[0]
    var bMax = bMin
    for v in 1 ..< nv:
      let p = orig + softs[sIdx].localPos[v]
      if p.x < bMin.x: bMin.x = p.x
      if p.y < bMin.y: bMin.y = p.y
      if p.z < bMin.z: bMin.z = p.z
      if p.x > bMax.x: bMax.x = p.x
      if p.y > bMax.y: bMax.y = p.y
      if p.z > bMax.z: bMax.z = p.z
    let pad = vec3(vr, vr, vr)
    c.softAabbs[sIdx] = Aabb[T](min: bMin - pad, max: bMax + pad)

  let restThresh = c.cfg.rigidArtRestitutionThresh
  for aIdx in 0 ..< na:
    arts[aIdx].forwardKinematics()
    let nL = arts[aIdx].links.len
    for lIdx in 0 ..< nL:
      template link(): untyped = arts[aIdx].links[lIdx]
      if not link.hasCollider: continue
      let xW = arts[aIdx].xWorld[lIdx]
      let linkXf = transform(arts[aIdx].qWorld[lIdx], xW.r) * link.colliderOffset
      let linkAabb = computeAabb(link.shape, linkXf)
      let rest = max(c.cfg.softArtRestitution, link.restitution)
      let fric =
        if c.cfg.softArtFriction > T(0) and link.friction > T(0):
          sqrt(c.cfg.softArtFriction * link.friction)
        else: T(0)
      for sIdx in 0 ..< ns:
        if softs[sIdx].localPos.len == 0: continue
        if not overlaps(linkAabb, c.softAabbs[sIdx]): continue
        let vRad = softs[sIdx].vertexRadius
        let orig = softs[sIdx].origin
        for vIdx in 0 ..< softs[sIdx].localPos.len:
          let pWorld = orig + softs[sIdx].localPos[vIdx]
          let hit = testVertexVsShape(pWorld, vRad, link.shape, linkXf)
          if hit.hit:
            let nOnS = hit.normal
            let (t1, t2) = duffOnb(nOnS)
            # Apply impulse at pWorld on both vertex and link for exact linear & angular momentum conservation
            let vArt0 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], pWorld)
            let vSoft0 = softs[sIdx].vel[vIdx]
            let vn0 = dot(vSoft0 - vArt0, nOnS)
            let tVn =
              if vn0 < -restThresh: -rest * vn0
              elif hit.penetration > c.cfg.softArtSlop and c.cfg.softArtBaumgarte > T(0):
                (c.cfg.softArtBaumgarte / subDt) * (hit.penetration - c.cfg.softArtSlop)
              else: T(0)
            c.saContacts.add(SaContact[T](
              softIdx: int32(sIdx), vertIdx: int32(vIdx),
              artIdx: int32(aIdx), linkIdx: int32(lIdx),
              pt: pWorld, nOnSoft: nOnS, t1: t1, t2: t2,
              pen: hit.penetration, targetVn: tVn, fric: fric,
              jnAcc: T(0), jt1Acc: T(0), jt2Acc: T(0),
            ))

  if c.saContacts.len == 0: return

  ensureArtKReady(c, arts, reuseArtK)

  let nIters = max(1, c.cfg.softArtPgsIters)
  for _ in 0 ..< nIters:
    for ci in 0 ..< c.saContacts.len:
      let ct = c.saContacts[ci]
      let sIdx = int(ct.softIdx)
      let vIdx = int(ct.vertIdx)
      let aIdx = int(ct.artIdx)
      let lIdx = int(ct.linkIdx)
      let wSoft = softs[sIdx].invMass[vIdx]
      let xW = arts[aIdx].xWorld[lIdx]
      let vArt = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
      let vSoft = softs[sIdx].vel[vIdx]
      let vn = dot(vSoft - vArt, ct.nOnSoft)

      let wN = worldPointWrenchInLink(xW, ct.pt, ct.nOnSoft)
      let kArt = quadFormMat6(c.artKDiag[aIdx][lIdx], wN)
      let kTot = wSoft + kArt
      if kTot <= T(1e-24): continue

      let dJnRaw = (ct.targetVn - vn) / kTot
      let newJn = max(T(0), c.saContacts[ci].jnAcc + dJnRaw)
      let dJn = newJn - c.saContacts[ci].jnAcc
      c.saContacts[ci].jnAcc = newJn
      if dJn != T(0):
        let impN = ct.nOnSoft * dJn
        if wSoft > T(0):
          softs[sIdx].vel[vIdx] = softs[sIdx].vel[vIdx] + impN * wSoft
        arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -impN))

      if ct.fric > T(0) and c.saContacts[ci].jnAcc > T(0):
        let vArt2 = linkPointVelocityWorld(xW, arts[aIdx].v[lIdx], ct.pt)
        let vSoft2 = softs[sIdx].vel[vIdx]
        let vRel2 = vSoft2 - vArt2
        let vt1 = dot(vRel2, ct.t1)
        let vt2 = dot(vRel2, ct.t2)

        let wT1 = worldPointWrenchInLink(xW, ct.pt, ct.t1)
        let wT2 = worldPointWrenchInLink(xW, ct.pt, ct.t2)
        let kTotT1 = wSoft + quadFormMat6(c.artKDiag[aIdx][lIdx], wT1)
        let kTotT2 = wSoft + quadFormMat6(c.artKDiag[aIdx][lIdx], wT2)
        var newJt1 = c.saContacts[ci].jt1Acc + (if kTotT1 > T(1e-24): -vt1 / kTotT1 else: T(0))
        var newJt2 = c.saContacts[ci].jt2Acc + (if kTotT2 > T(1e-24): -vt2 / kTotT2 else: T(0))
        let maxJt = ct.fric * c.saContacts[ci].jnAcc
        let jtLen = sqrt(newJt1 * newJt1 + newJt2 * newJt2)
        if jtLen > maxJt and jtLen > T(1e-24):
          let sc = maxJt / jtLen
          newJt1 *= sc
          newJt2 *= sc
        let dJt1 = newJt1 - c.saContacts[ci].jt1Acc
        let dJt2 = newJt2 - c.saContacts[ci].jt2Acc
        c.saContacts[ci].jt1Acc = newJt1
        c.saContacts[ci].jt2Acc = newJt2
        let appliedJt = ct.t1 * dJt1 + ct.t2 * dJt2
        if lengthSq(appliedJt) > T(0):
          if wSoft > T(0):
            softs[sIdx].vel[vIdx] = softs[sIdx].vel[vIdx] + appliedJt * wSoft
          arts[aIdx].applyImpulseFullTree(lIdx, worldPointWrenchInLink(xW, ct.pt, -appliedJt))

  # Mass-weighted positional pushback (reduces gravity sag without altering velocities)
  let pushFrac = c.cfg.softArtPosPushFrac
  if pushFrac > T(0):
    let slop = c.cfg.softArtSlop
    for ci in 0 ..< c.saContacts.len:
      let ct = c.saContacts[ci]
      let excess = ct.pen - slop
      if excess <= T(0): continue
      let sIdx = int(ct.softIdx)
      let vIdx = int(ct.vertIdx)
      let wSoft = softs[sIdx].invMass[vIdx]
      if wSoft <= T(0): continue
      let aIdx = int(ct.artIdx)
      let lIdx = int(ct.linkIdx)
      let wN = worldPointWrenchInLink(arts[aIdx].xWorld[lIdx], ct.pt, ct.nOnSoft)
      let kArt = quadFormMat6(c.artKDiag[aIdx][lIdx], wN)
      let denom = wSoft + kArt
      if denom > T(1e-24):
        let dp = ct.nOnSoft * (pushFrac * (wSoft / denom) * excess)
        softs[sIdx].localPos[vIdx] = softs[sIdx].localPos[vIdx] + dp
        softs[sIdx].prevLocalPos[vIdx] = softs[sIdx].prevLocalPos[vIdx] + dp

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
  let ns = min(softs.len, c.softBinds.len)
  let na = min(arts.len, c.artBinds.len)

  # Ensure scratch buffers (allocates only once on first step / size change)
  if c.rDenseIdx.len != nr:
    c.rDenseIdx.setLen(nr); c.rViews.setLen(nr); c.rVel.setLen(nr); c.rOmega.setLen(nr)
    c.rLinImp.setLen(nr); c.rAngImp.setLen(nr); c.rTouched.setLen(nr)
  if c.sViews.len != ns: c.sViews.setLen(ns)
  if c.softAabbs.len != ns: c.softAabbs.setLen(ns)
  if c.aViews.len != na:
    c.aViews.setLen(na); c.artKDiag.setLen(na); c.artKFull.setLen(na)
    c.artDvBuf.setLen(na); c.artDdqBuf.setLen(na); c.artLinkImp.setLen(na)
    c.artRk4Scratch.setLen(na); c.artKFresh.setLen(na)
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
        stepSoftWithWorldZeroAlloc(softs[s], w, subDt, c.softRigidScratch, gravity)
      else:
        stepSoftBody(softs[s], subDt, gravity)
    for a in 0 ..< na:
      if c.cfg.useArtRk4:
        stepArticulationRk4ZeroAlloc(arts[a], gravity, subDt, c.artRk4Scratch[a])
      else:
        stepArticulationSE(arts[a], gravity, subDt)

    # 2. Direct Solid-Articulation 2-way contacts (Rigid-Art warm-start + Soft-Art, sharing fresh K_L)
    for a in 0 ..< na: c.artKFresh[a] = false
    if c.cfg.enableRigidArtContact and nr > 0 and na > 0:
      resolveRigidArtContacts(c, w, arts, subDt, reuseArtK = true)
    if c.cfg.enableSoftArtContact and ns > 0 and na > 0:
      resolveSoftArtContacts(c, softs, arts, subDt, reuseArtK = true)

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

    for iter in 0 ..< max(0, f.cfg.iterations):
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
        let nB = max(1, de - ds)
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
            var vb = c.dbVel[b]
            if kind == MpKindRigid and c.rViews[own].isDyn:
              let vCur = c.rVel[own] + c.rLinImp[own] * c.rViews[own].invMass
              let wCur = c.rOmega[own] + c.rViews[own].invInertiaWorld * c.rAngImp[own]
              vb = vCur + cross(wCur, xb - c.rViews[own].pos)
            let vib = (vi + dvi) - vb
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
              let maxJ = abs(dot(vib, eHat)) / (wPair * T(nB))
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

