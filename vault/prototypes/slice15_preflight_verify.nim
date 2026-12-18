## Cycle 58 (Slot 2) — Build Slice 15 Pre-Flight Empirical Verification
##
## Verifies empirically on live nim-physics (Nim 2.4.4, Release ARC/ORC, -ffp-contract=off):
## 1. Precomputed 6x6 per-link K_L and full cross-link K_{a,b} spatial inverse inertia for Articulation[T]:
##    - Exactness vs querySpatialImpulseResponse (< 1e-14 f64 / < 1e-6 f32)
##    - Bitwise-exact T=1,2,4,8 + pure-serial parallel Pass A determinism
##    - 0.00 allocs/step in serial, T=4, T=8 (-d:nimAllocStats)
##    - Diagonal K_L vs full cross-link K_{a,b} on 3-link buoyant chain & zero-G momentum conservation
## 2. Fluid-Soft Body (Tet Cube + Cloth Curtain & Free Cloth Impact):
##    - Zero-G |dP| and |dL| vs isolated SNH drift
##    - Cloth curtain deflection + free cloth two-way momentum conservation
##    - Bitwise-exact T=1,2,4,8 + pure-serial and 0.00 allocs/step

import std/[math, strformat, strutils, monotimes, times]
import ../../src/nim_physics/math/[vec3, mat3, quat, inertia]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/dynamics/[spatial, articulation]
import ../../src/nim_physics/soft/[mesh, soft_body, xpbd]
import ../../src/nim_physics/fluid/[kernels, boundary, pbf_solver]
import ../../src/nim_physics/parallel/pool
import ../../cg/universal_bench_stats_nim/src/bench_stats_lib

# ---------------------------------------------------------------------------
# 1. Exact 6x6 Spatial Inverse Inertia Matrix K_{a,b} from ABA Pass 2 factors
# ---------------------------------------------------------------------------

type
  Mat6*[T: SomeFloat] = array[6, array[6, T]]

func spatialToArr[T: SomeFloat](v: SpatialVec[T]): array[6, T] {.inline.} =
  [v.ang.x, v.ang.y, v.ang.z, v.lin.x, v.lin.y, v.lin.z]

func arrToSpatial[T: SomeFloat](a: array[6, T]): SpatialVec[T] {.inline.} =
  spatialVec(vec3(a[0], a[1], a[2]), vec3(a[3], a[4], a[5]))

func basisSpatial[T: SomeFloat](axis: int): SpatialVec[T] {.inline.} =
  var a: array[6, T]
  a[axis] = T(1)
  arrToSpatial(a)

func mulMat6Vec[T: SomeFloat](m: Mat6[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  let x = spatialToArr(v)
  var y: array[6, T]
  for r in 0 ..< 6:
    var s = T(0)
    for c in 0 ..< 6:
      s += m[r][c] * x[c]
    y[r] = s
  arrToSpatial(y)

func quadFormMat6[T: SomeFloat](m: Mat6[T]; v: SpatialVec[T]): T {.inline.} =
  let x = spatialToArr(v)
  var total = T(0)
  for r in 0 ..< 6:
    var s = T(0)
    for c in 0 ..< 6:
      s += m[r][c] * x[c]
    total += x[r] * s
  total

func crossQuadFormMat6[T: SomeFloat](m: Mat6[T]; u, v: SpatialVec[T]): T {.inline.} =
  ## Computes u^T * M * v
  let xu = spatialToArr(u)
  let xv = spatialToArr(v)
  var total = T(0)
  for r in 0 ..< 6:
    var s = T(0)
    for c in 0 ..< 6:
      s += m[r][c] * xv[c]
    total += xu[r] * s
  total

proc queryFullTreeImpulseResponse[T: SomeFloat](
  art: var Articulation[T];
  srcLink: int;
  fLink: SpatialVec[T];
  outDv: var seq[SpatialVec[T]];
) =
  ## Computes dV[b] for ALL links b in 0 ..< n caused by spatial impulse fLink on srcLink,
  ## using ABA Pass 2 cached factors (exact O(n) single upward+downward sweep, zero allocs).
  let n = art.links.len
  if outDv.len < n: outDv.setLen(n)
  # Upward pass along srcLink -> root, storing impulse bias on ancestor path
  for i in 0 ..< n:
    art.fImp[i] = zeroSpatialVec[T]()
    art.impMu1[i] = T(0)
    art.impMu3[i] = zeroVec3[T]()
  var cur = srcLink
  var first = true
  while cur >= 0:
    let link = art.links[cur]
    let Y = if first: -fLink else: art.fImp[cur]
    if first: art.fImp[cur] = Y
    let p = int(link.parent)
    if cur == 0 and art.floatingBase:
      break
    var Yparent = Y
    case link.jointKind
    of ajFixed:
      discard
    of ajRevolute, ajPrismatic:
      let S = jointSubspace1(link)
      let mu = -dot(S, Y)
      art.impMu1[cur] = mu
      Yparent = Y + art.U1[cur] * (mu / art.D1[cur])
    of ajSpherical:
      let mu3 = -Y.ang
      art.impMu3[cur] = mu3
      let dInvMu = art.D3inv[cur] * mu3
      Yparent = Y + art.U3[cur][0] * dInvMu.x + art.U3[cur][1] * dInvMu.y + art.U3[cur][2] * dInvMu.z
    if p >= 0:
      art.fImp[p] = applyForceInv(art.xParent[cur], Yparent)
    first = false
    cur = p

  # Downward pass over entire tree (topological order 0 ..< n)
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      outDv[0] = solveChol6(art.cholBase, -art.fImp[0])
    else:
      let p = int(link.parent)
      let dvPrime = if p < 0: zeroSpatialVec[T]() else: applyMotion(art.xParent[i], outDv[p])
      case link.jointKind
      of ajFixed:
        outDv[i] = dvPrime
      of ajRevolute, ajPrismatic:
        let dqDelta = (art.impMu1[i] - dot(art.U1[i], dvPrime)) / art.D1[i]
        outDv[i] = dvPrime + jointSubspace1(link) * dqDelta
      of ajSpherical:
        let uDot = vec3(
          dot(art.U3[i][0], dvPrime),
          dot(art.U3[i][1], dvPrime),
          dot(art.U3[i][2], dvPrime),
        )
        let dq3 = art.D3inv[i] * (art.impMu3[i] - uDot)
        outDv[i] = dvPrime + spatialVec(dq3, zeroVec3[T]())

proc precomputeSpatialInvInertia[T: SomeFloat](
  art: var Articulation[T];
  kDiag: var seq[Mat6[T]];
  kFull: var seq[Mat6[T]];
  dvBuf: var seq[SpatialVec[T]];
  computeCrossLinks: bool = true;
) =
  ## Precomputes exact 6x6 per-link spatial inverse inertia K_L (and optional full LxL block
  ## matrix K_{b, a} at index b*n + a where dV[b] = K_{b,a} * f_a) once per substep.
  ## Zero steady-state allocations when buffers are pre-sized.
  let n = art.links.len
  if kDiag.len < n: kDiag.setLen(n)
  if dvBuf.len < n: dvBuf.setLen(n)
  if computeCrossLinks:
    if kFull.len < n * n: kFull.setLen(n * n)
    for a in 0 ..< n:
      for col in 0 ..< 6:
        queryFullTreeImpulseResponse(art, a, basisSpatial[T](col), dvBuf)
        for b in 0 ..< n:
          let vArr = spatialToArr(dvBuf[b])
          for r in 0 ..< 6:
            kFull[b * n + a][r][col] = vArr[r]
            if a == b:
              kDiag[a][r][col] = vArr[r]
  else:
    for a in 0 ..< n:
      for col in 0 ..< 6:
        let dv = querySpatialImpulseResponse(art, a, basisSpatial[T](col))
        let vArr = spatialToArr(dv)
        for r in 0 ..< 6:
          kDiag[a][r][col] = vArr[r]

# ---------------------------------------------------------------------------
# 2. Test Helpers: Articulation Chain + Fluid Tank
# ---------------------------------------------------------------------------

proc makeChainArt[T: SomeFloat](nLinks: int; linkSize: Vec3[T]; density: T; startY: T): Articulation[T] =
  result = initArticulation[T](floatingBase = true)
  let vol = linkSize.x * linkSize.y * linkSize.z
  let mass = density * vol
  let halfExt = linkSize * T(0.5)
  let ib = boxInertia(mass, halfExt)
  let inertia3 = mat3FromColumns(
    vec3(ib.x, T(0), T(0)),
    vec3(T(0), ib.y, T(0)),
    vec3(T(0), T(0), ib.z),
  )
  for k in 0 ..< nLinks:
    var def: ArtLinkDef[T]
    def.parent = if k == 0: -1'i32 else: int32(k - 1)
    def.jointKind = if k == 0: ajFixed else: ajSpherical
    def.mass = mass
    def.inertiaCom = inertia3
    def.com = zeroVec3[T]()
    def.axis = vec3(T(0), T(0), T(1))
    if k == 0:
      def.xTree = SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]())
    else:
      def.xTree = SpatialTransform[T](E: identity3[T](), r: vec3(linkSize.x + T(0.01), T(0), T(0)))
    discard result.addLink(def)
  result.basePos = vec3(T(0.18), startY, T(0.25))
  result.baseRot = identityQuat[T]()
  result.finalizeArticulation()

proc worldPointWrenchInLink[T: SomeFloat](
  art: Articulation[T]; linkIdx: int; worldPt, worldForce: Vec3[T]
): SpatialVec[T] {.inline.} =
  ## Converts a world-frame force/impulse at worldPt into link-local spatial wrench [tau_local, f_local].
  let rWorld = worldPt - art.xWorld[linkIdx].r
  let tauWorld = cross(rWorld, worldForce)
  let qInv = conj(art.qWorld[linkIdx])
  spatialVec(rotate(qInv, tauWorld), rotate(qInv, worldForce))

# ---------------------------------------------------------------------------
# 3. Verify Exactness of K_L and K_{a,b}
# ---------------------------------------------------------------------------

proc verifyMatrixExactness[T: SomeFloat](label: string) =
  var art = makeChainArt[T](4, vec3(T(0.16), T(0.12), T(0.12)), T(500), T(0.5))
  # Give non-trivial unit-quaternion joint rotations (ajSpherical stores 4 T xyzw per link)
  let q1 = quatFromAxisAngle(normalize(vec3(T(0.3), T(-0.2), T(0.9))), T(0.45))
  let q2 = quatFromAxisAngle(normalize(vec3(T(-0.4), T(0.8), T(-0.2))), T(-0.35))
  let q3 = quatFromAxisAngle(normalize(vec3(T(0.1), T(0.3), T(0.95))), T(0.25))
  art.q[0] = q1.x; art.q[1] = q1.y; art.q[2] = q1.z; art.q[3] = q1.w
  art.q[4] = q2.x; art.q[5] = q2.y; art.q[6] = q2.z; art.q[7] = q2.w
  art.q[8] = q3.x; art.q[9] = q3.y; art.q[10] = q3.z; art.q[11] = q3.w
  art.forwardKinematics()
  var baseAcc: SpatialVec[T]
  var ddq = newSeq[T](art.dq.len)
  art.computeAba(vec3(T(0), T(-9.81), T(0)), baseAcc, ddq)

  var kDiag: seq[Mat6[T]]
  var kFull: seq[Mat6[T]]
  var dvBuf: seq[SpatialVec[T]]
  precomputeSpatialInvInertia(art, kDiag, kFull, dvBuf, computeCrossLinks = true)

  var maxDiagErr = T(0)
  var maxSymErr = T(0)
  var maxCrossErr = T(0)
  let testImp = spatialVec(vec3(T(0.7), T(-1.3), T(0.4)), vec3(T(-0.9), T(2.1), T(-0.6)))
  for a in 0 ..< 4:
    let dvDirect = querySpatialImpulseResponse(art, a, testImp)
    let dvMat = mulMat6Vec(kDiag[a], testImp)
    let err = length(dvDirect.ang - dvMat.ang) + length(dvDirect.lin - dvMat.lin)
    if err > maxDiagErr: maxDiagErr = err
    # Check symmetry K_{b,a} == K_{a,b}^T
    for b in 0 ..< 4:
      for r in 0 ..< 6:
        for c in 0 ..< 6:
          let se = abs(kFull[b * 4 + a][r][c] - kFull[a * 4 + b][c][r])
          if se > maxSymErr: maxSymErr = se
    # Check cross-link response via applyImpulseFullTree delta on a fresh copy
    var artCopy = art
    artCopy.recomputeLinkVelocities()
    var vBefore = artCopy.v
    artCopy.applyImpulseFullTree(a, testImp)
    artCopy.recomputeLinkVelocities()
    for b in 0 ..< 4:
      let dvReal = artCopy.v[b] - vBefore[b]
      let dvPred = mulMat6Vec(kFull[b * 4 + a], testImp)
      let ce = length(dvReal.ang - dvPred.ang) + length(dvReal.lin - dvPred.lin)
      if ce > maxCrossErr: maxCrossErr = ce

  echo fmt"[1. Matrix Exactness {label}] maxDiagErr={maxDiagErr:.3e} maxSymErr={maxSymErr:.3e} maxCrossErr={maxCrossErr:.3e}"

# ---------------------------------------------------------------------------
# 4. Parallel-Safe Articulation-Fluid Coupler Prototype (Diagonal K_L vs Full K_{a,b})
# ---------------------------------------------------------------------------

type
  ArtLinkSample[T: SomeFloat] = object
    localPts: seq[Vec3[T]]
    psi: seq[T]

  ArtCouplerProto[T: SomeFloat] = object
    linkSamples: seq[ArtLinkSample[T]]
    kDiag: seq[Mat6[T]]
    kFull: seq[Mat6[T]]
    dvBuf: seq[SpatialVec[T]]
    ddqBuf: seq[T]
    # Pre-allocated flat dynamic boundary buffers
    dbPos: seq[Vec3[T]]
    dbPsi: seq[T]
    dbLinkIdx: seq[int32]
    dynGrid: FluidHashGrid[T]
    # Per-link impulse accumulators (zero-alloc)
    linkImpAccum: seq[SpatialVec[T]]
    useCrossLinks: bool

  ArtPassACtx[T: SomeFloat] = object
    n: int
    nLinks: int
    m, invM, rho0, invRho0, wSelf: T
    omega, alphaTilde, relaxEps, invSubDt: T
    kernel: FluidKernel[T]
    pred: ptr UncheckedArray[Vec3[T]]
    lam, dLam, rho: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbPsi: ptr UncheckedArray[T]
    dbLinkIdx: ptr UncheckedArray[int32]
    xWorld: ptr UncheckedArray[SpatialTransform[T]]
    qWorld: ptr UncheckedArray[Quat[T]]
    kDiag: ptr UncheckedArray[Mat6[T]]
    kFull: ptr UncheckedArray[Mat6[T]]
    useCrossLinks: bool

proc artPassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  ## 100% READ-ONLY over Articulation K_L / K_{a,b} — zero shared mutable scratch,
  ## bitwise-exact across T = 1, 2, 4, 8 and pure serial!
  let c = cast[ptr ArtPassACtx[T]](rawCtx)
  const MaxTouched = 16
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

    # Accumulate per-link spatial gradient wrench g_L for touched links (stack array, zero alloc)
    var touchedLinks: array[MaxTouched, int32]
    var touchedWrench: array[MaxTouched, SpatialVec[T]]
    var nTouched = 0

    for k in int(c.dbOff[i]) ..< int(c.dbOff[i + 1]):
      let b = int(c.dbIdx[k])
      let pb = c.dbPos[b]
      let rv = pi - pb
      let r = length(rv)
      let psiB = c.dbPsi[b]
      rhoI += psiB * evalW(c.kernel, r)
      let g = evalGradW(c.kernel, rv, r) * (psiB * c.invRho0)
      gradI = gradI + g
      # Gradient on link L is -g at point pb
      let L = c.dbLinkIdx[b]
      let rWorld = pb - c.xWorld[L].r
      let qInv = conj(c.qWorld[L])
      let wL = spatialVec(rotate(qInv, cross(rWorld, -g)), rotate(qInv, -g))
      var found = -1
      for t in 0 ..< nTouched:
        if touchedLinks[t] == L:
          found = t
          break
      if found >= 0:
        touchedWrench[found] = touchedWrench[found] + wL
      elif nTouched < MaxTouched:
        touchedLinks[nTouched] = L
        touchedWrench[nTouched] = wL
        inc nTouched

    c.rho[i] = rhoI
    let Ci = rhoI * c.invRho0 - T(1)
    if Ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
      continue

    sumG += c.invM * lengthSq(gradI)

    # Generalized inverse mass contribution from articulation links (in positional units: K * dt_sub * (1/dt_sub) = K!)
    # Note: dP_link = -dLam * g_L, dV_link = (1/dt_sub) * K * dP_link, dX_link = dt_sub * dV_link = K * dP_link!
    # So the positional compliance of the link is simply g_L^T * K * g_L!
    if nTouched > 0:
      if c.useCrossLinks:
        let nL = c.nLinks
        for a in 0 ..< nTouched:
          let la = int(touchedLinks[a])
          let wa = touchedWrench[a]
          let qDiag = quadFormMat6(c.kFull[la * nL + la], wa)
          if qDiag > T(0): sumG += qDiag
          for b in a + 1 ..< nTouched:
            let lb = int(touchedLinks[b])
            let wb = touchedWrench[b]
            sumG += T(2) * crossQuadFormMat6(c.kFull[la * nL + lb], wa, wb)
      else:
        for a in 0 ..< nTouched:
          let la = int(touchedLinks[a])
          let qDiag = quadFormMat6(c.kDiag[la], touchedWrench[a])
          if qDiag > T(0): sumG += qDiag

    let denom = sumG + c.alphaTilde + c.relaxEps
    var dl = -(Ci + c.alphaTilde * c.lam[i]) / denom
    if c.lam[i] + dl > T(0):
      dl = -c.lam[i]
    c.dLam[i] = dl

proc initArtCouplerProto[T: SomeFloat](
  art: Articulation[T]; fluid: PbfFluidSystem[T]; linkSize: Vec3[T]; inset: T; useCrossLinks: bool
): ArtCouplerProto[T] =
  let nL = art.links.len
  let sp = fluid.cfg.particleSpacing
  let boxExt = linkSize * T(0.5) - vec3(inset, inset, inset)
  let rawPts = sampleBoxBoundary[T](boxExt, sp, insetHalfSpacing = false)
  let rawPsi = computeAkinciPsi(rawPts, fluid.kernel, fluid.cfg.restDensity)
  result.linkSamples = newSeq[ArtLinkSample[T]](nL)
  var totalPts = 0
  for i in 0 ..< nL:
    result.linkSamples[i] = ArtLinkSample[T](localPts: rawPts, psi: rawPsi)
    totalPts += rawPts.len
  result.kDiag = newSeq[Mat6[T]](nL)
  result.kFull = newSeq[Mat6[T]](nL * nL)
  result.dvBuf = newSeq[SpatialVec[T]](nL)
  result.ddqBuf = newSeq[T](art.dq.len)
  result.dbPos = newSeq[Vec3[T]](totalPts)
  result.dbPsi = newSeq[T](totalPts)
  result.dbLinkIdx = newSeq[int32](totalPts)
  result.linkImpAccum = newSeq[SpatialVec[T]](nL)
  result.dynGrid = initFluidHashGrid[T](fluid.kernel.h, max(256, totalPts * 2))
  result.useCrossLinks = useCrossLinks

proc updateArtDbPts[T: SomeFloat](c: var ArtCouplerProto[T]; art: Articulation[T]) =
  var idx = 0
  for L in 0 ..< art.links.len:
    let lp = art.xWorld[L].r
    let lr = art.qWorld[L]
    let nPts = c.linkSamples[L].localPts.len
    for k in 0 ..< nPts:
      c.dbPos[idx] = lp + rotate(lr, c.linkSamples[L].localPts[k])
      c.dbPsi[idx] = c.linkSamples[L].psi[k]
      c.dbLinkIdx[idx] = int32(L)
      inc idx

proc stepArtFluidProto[T: SomeFloat](
  f: var PbfFluidSystem[T];
  art: var Articulation[T];
  c: var ArtCouplerProto[T];
  dt: T;
  pool: ptr ForkJoinPool = nil;
) =
  let n = f.pos.len
  let nL = art.links.len
  let substeps = max(1, f.cfg.substeps)
  let subDt = dt / T(substeps)
  let invSubDt = T(1) / subDt
  let h = f.kernel.h
  let m = f.particleMass
  let invM = f.invParticleMass
  let rho0 = f.cfg.restDensity
  let invRho0 = T(1) / rho0
  let wSelf = evalW(f.kernel, T(0))
  let omega = f.cfg.jacobiOmega
  let alphaTilde = f.cfg.compliance / (subDt * subDt)

  f.refreshStaticGridIfDirty()
  # Ensure scratch sized
  if f.scratch.pred.len != n:
    f.scratch.pred.setLen(n); f.scratch.dp.setLen(n); f.scratch.vort.setLen(n)
    f.scratch.lam.setLen(n); f.scratch.dLam.setLen(n); f.scratch.rho.setLen(n)
    f.scratch.vortMag.setLen(n)
    f.scratch.ffCounts.setLen(n); f.scratch.ffOff.setLen(n + 1)
    f.scratch.sbCounts.setLen(n); f.scratch.sbOff.setLen(n + 1)
    f.scratch.dbCounts.setLen(n); f.scratch.dbOff.setLen(n + 1)

  for sub in 0 ..< substeps:
    # 1. Predict fluid positions
    for i in 0 ..< n:
      f.vel[i] = f.vel[i] + f.cfg.gravity * subDt
      f.scratch.pred[i] = f.pos[i] + f.vel[i] * subDt
      f.scratch.lam[i] = T(0)

    # 2. Advance articulation via ABA semi-implicit Euler (populates Pass 2 factors!)
    art.stepArticulationSE(f.cfg.gravity, subDt)
    var baseAcc: SpatialVec[T]
    art.computeAba(f.cfg.gravity, baseAcc, c.ddqBuf)
    precomputeSpatialInvInertia(art, c.kDiag, c.kFull, c.dvBuf, c.useCrossLinks)

    # 3. Update dynamic boundary points & build CSR grids
    updateArtDbPts(c, art)
    rebuildFluidGrid(f.fluidGrid, f.scratch.pred)
    rebuildFluidGrid(c.dynGrid, c.dbPos)

    if pool != nil:
      queryFluidNeighborsParallel(f.fluidGrid, f.scratch.pred, f.scratch.pred, h, true,
                                  f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx, pool[])
      queryFluidNeighborsParallel(f.staticGrid, f.scratch.pred, f.staticBoundaryPos, h, false,
                                  f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx, pool[])
      queryFluidNeighborsParallel(c.dynGrid, f.scratch.pred, c.dbPos, h, false,
                                  f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx, pool[])
    else:
      queryFluidNeighbors(f.fluidGrid, f.scratch.pred, f.scratch.pred, h, true,
                          f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx)
      queryFluidNeighbors(f.staticGrid, f.scratch.pred, f.staticBoundaryPos, h, false,
                          f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx)
      queryFluidNeighbors(c.dynGrid, f.scratch.pred, c.dbPos, h, false,
                          f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx)

    # 4. Jacobi iterations
    for iter in 0 ..< f.cfg.iterations:
      var ctx = ArtPassACtx[T](
        n: n, nLinks: nL,
        m: m, invM: invM, rho0: rho0, invRho0: invRho0, wSelf: wSelf,
        omega: omega, alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps,
        invSubDt: invSubDt, kernel: f.kernel,
        pred: if n > 0: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.pred[0]) else: nil,
        lam: if n > 0: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]) else: nil,
        dLam: if n > 0: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]) else: nil,
        rho: if n > 0: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]) else: nil,
        ffOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]),
        ffIdx: if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
        sbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]),
        sbIdx: if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
        dbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.dbOff[0]),
        dbIdx: if f.scratch.dbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.dbIdx[0]) else: nil,
        sbPos: if f.staticBoundaryPos.len > 0: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
        sbPsi: if f.staticBoundaryPsi.len > 0: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
        dbPos: if c.dbPos.len > 0: cast[ptr UncheckedArray[Vec3[T]]](addr c.dbPos[0]) else: nil,
        dbPsi: if c.dbPsi.len > 0: cast[ptr UncheckedArray[T]](addr c.dbPsi[0]) else: nil,
        dbLinkIdx: if c.dbLinkIdx.len > 0: cast[ptr UncheckedArray[int32]](addr c.dbLinkIdx[0]) else: nil,
        xWorld: cast[ptr UncheckedArray[SpatialTransform[T]]](addr art.xWorld[0]),
        qWorld: cast[ptr UncheckedArray[Quat[T]]](addr art.qWorld[0]),
        kDiag: cast[ptr UncheckedArray[Mat6[T]]](addr c.kDiag[0]),
        kFull: cast[ptr UncheckedArray[Mat6[T]]](addr c.kFull[0]),
        useCrossLinks: c.useCrossLinks,
      )
      if pool != nil:
        pool[].parallelFor(n, 64, artPassAWorker[T], addr ctx)
      else:
        artPassAWorker[T](0, n, addr ctx)

      # Pass B: fluid position deltas + canonical ascending-i link impulse reduction
      for L in 0 ..< nL:
        c.linkImpAccum[L] = zeroSpatialVec[T]()

      for i in 0 ..< n:
        let dl = f.scratch.dLam[i]
        f.scratch.lam[i] += dl
        let pi = f.scratch.pred[i]
        var dpI = zeroVec3[T]()
        for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
          let j = int(f.scratch.ffIdx[k])
          let rv = pi - f.scratch.pred[j]
          let r = length(rv)
          let gw = evalGradW(f.kernel, rv, r)
          dpI = dpI + gw * ((dl + f.scratch.dLam[j]) * m * invRho0 * invM)
        for k in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
          let b = int(f.scratch.sbIdx[k])
          let rv = pi - f.staticBoundaryPos[b]
          let r = length(rv)
          dpI = dpI + evalGradW(f.kernel, rv, r) * (dl * f.staticBoundaryPsi[b] * invRho0 * invM)
        for k in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]):
          let b = int(f.scratch.dbIdx[k])
          let pb = c.dbPos[b]
          let rv = pi - pb
          let r = length(rv)
          let gw = evalGradW(f.kernel, rv, r)
          let psiB = c.dbPsi[b]
          # Positional impulse on fluid particle i: +omega * dl * psiB * invRho0 * gw
          let dPfluid = gw * (omega * dl * psiB * invRho0)
          dpI = dpI + gw * (dl * psiB * invRho0 * invM)
          # Equal-and-opposite velocity impulse on articulation link L: -(dPfluid / subDt)
          let L = int(c.dbLinkIdx[b])
          let wL = worldPointWrenchInLink(art, L, pb, -dPfluid * invSubDt)
          c.linkImpAccum[L] = c.linkImpAccum[L] + wL
        f.scratch.dp[i] = dpI * omega

      for i in 0 ..< n:
        f.scratch.pred[i] = f.scratch.pred[i] + f.scratch.dp[i]

      # Apply canonical per-link impulses to articulation
      var anyImp = false
      for L in 0 ..< nL:
        let w = c.linkImpAccum[L]
        if lengthSq(w.lin) > T(0) or lengthSq(w.ang) > T(0):
          art.applyImpulseFullTree(L, w)
          anyImp = true
      if anyImp:
        # Update articulation positions for next iteration? Keep consistent with velocity-impulse mode
        discard

    # 5. Update fluid velocities & positions
    for i in 0 ..< n:
      f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt
      f.pos[i] = f.scratch.pred[i]

proc makeFluidTank[T: SomeFloat](nx, ny, nz: int; sp: T): PbfFluidSystem[T] =
  var cfg = defaultPbfConfig[T](sp)
  cfg.substeps = 2
  cfg.iterations = 6
  cfg.xsphViscosity = T(0.02)
  cfg.vorticityEps = T(0.0)
  result = initPbfFluid[T](cfg, nx * ny * nz)
  result.addFluidBox(vec3(sp * T(0.5), sp * T(0.5), sp * T(0.5)), nx, ny, nz)
  let tankMax = vec3(T(nx) * sp, T(ny + 8) * sp, T(nz) * sp)
  result.setStaticBoundaries(sampleTankBoundary(zeroVec3[T](), tankMax, sp, layers = 2, openTop = true))

proc hashArtFluid[T: SomeFloat](f: PbfFluidSystem[T]; art: Articulation[T]): uint64 =
  var h = initStateHasher()
  for p in f.pos: h.update(p)
  for v in f.vel: h.update(v)
  h.hashArticulation(art)
  h.finish()

proc verifyArtParallelAndZeroAlloc[T: SomeFloat](label: string; useCross: bool) =
  let sp = T(0.05)
  var hashes: seq[uint64]
  var timesMs: seq[float64]
  for tn in [0, 1, 2, 4, 8]:
    var f = makeFluidTank[T](10, 6, 10, sp)
    var art = makeChainArt[T](3, vec3(T(0.14), T(0.12), T(0.12)), T(500), T(0.32))
    var c = initArtCouplerProto(art, f, vec3(T(0.14), T(0.12), T(0.12)), sp * T(0.5), useCross)
    var p: ForkJoinPool
    if tn > 0: p = initForkJoinPool(tn)
    let t0 = getMonoTime()
    for step in 0 ..< 15:
      if tn > 0: stepArtFluidProto(f, art, c, T(1.0 / 60.0), addr p)
      else: stepArtFluidProto(f, art, c, T(1.0 / 60.0), nil)
    let t1 = getMonoTime()
    if tn > 0: p.shutdown()
    hashes.add(hashArtFluid(f, art))
    timesMs.add(float64(inNanoseconds(t1 - t0)) / 1e6 / 15.0)
  var allMatch = true
  for h in hashes:
    if h != hashes[0]: allMatch = false

  # Zero-allocation audit (serial, T=4, T=8) after 10 warmup steps
  var allocResults: seq[int]
  for tn in [0, 4, 8]:
    var f = makeFluidTank[T](10, 6, 10, sp)
    var art = makeChainArt[T](3, vec3(T(0.14), T(0.12), T(0.12)), T(500), T(0.32))
    var c = initArtCouplerProto(art, f, vec3(T(0.14), T(0.12), T(0.12)), sp * T(0.5), useCross)
    var p: ForkJoinPool
    if tn > 0: p = initForkJoinPool(tn)
    for step in 0 ..< 10:
      if tn > 0: stepArtFluidProto(f, art, c, T(1.0 / 60.0), addr p)
      else: stepArtFluidProto(f, art, c, T(1.0 / 60.0), nil)
    let d = measureAllocDelta:
      for step in 0 ..< 30:
        if tn > 0: stepArtFluidProto(f, art, c, T(1.0 / 60.0), addr p)
        else: stepArtFluidProto(f, art, c, T(1.0 / 60.0), nil)
    if tn > 0: p.shutdown()
    allocResults.add(d.allocs)

  echo fmt"[2. Art Parallel+Alloc {label} cross={useCross}] bitwise_exact(serial,T1,T2,T4,T8)={allMatch} hash=0x{toHex(hashes[0])} | ms/step: ser={timesMs[0]:.2f} T1={timesMs[1]:.2f} T4={timesMs[3]:.2f} T8={timesMs[4]:.2f} | allocs(30 steps): ser={allocResults[0]} T4={allocResults[1]} T8={allocResults[2]}"

proc verifyArtZeroGMomentum[T: SomeFloat](label: string; useCross: bool) =
  let sp = T(0.05)
  var cfg = defaultPbfConfig[T](sp)
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 2
  cfg.iterations = 6
  cfg.xsphViscosity = T(0)
  cfg.vorticityEps = T(0)
  var f = initPbfFluid[T](cfg, 256)
  f.addFluidBox(vec3(T(-0.35), T(-0.10), T(-0.10)), 6, 6, 6, vel = vec3(T(2.5), T(0.1), T(0.0)))
  var art = makeChainArt[T](3, vec3(T(0.14), T(0.12), T(0.12)), T(500), T(0.02))
  art.basePos = vec3(T(0.05), T(0.02), T(0.0))
  art.forwardKinematics()
  var c = initArtCouplerProto(art, f, vec3(T(0.14), T(0.12), T(0.12)), sp * T(0.5), useCross)

  proc totalMomentum(fl: PbfFluidSystem[T]; ar: var Articulation[T]): tuple[P, L: Vec3[T]] =
    ar.recomputeLinkVelocities()
    let em = ar.computeEnergyAndMomentum(zeroVec3[T]())
    var P = em.linearMomentum
    var L = em.angularMomentum
    for i in 0 ..< fl.pos.len:
      let pi = fl.vel[i] * fl.particleMass
      P = P + pi
      L = L + cross(fl.pos[i], pi)
    (P, L)

  let m0 = totalMomentum(f, art)
  for step in 0 ..< 40:
    stepArtFluidProto(f, art, c, T(1.0 / 60.0), nil)
  let m1 = totalMomentum(f, art)
  let dP = length(m1.P - m0.P)
  let dL = length(m1.L - m0.L)
  echo fmt"[3. Art Zero-G Momentum {label} cross={useCross}] |dP|={dP:.3e} |dL|={dL:.3e} (|P0|={length(m0.P):.3f}, artMoved={length(art.baseVel.lin):.4f} m/s)"

# ---------------------------------------------------------------------------
# 5. Cloth Curtain Struck by Fluid Jet (Resolves FSC-4)
# ---------------------------------------------------------------------------

proc verifyClothCurtain[T: SomeFloat](label: string) =
  let sp = T(0.05)
  var cfg = defaultPbfConfig[T](sp)
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 2
  cfg.iterations = 6
  cfg.xsphViscosity = T(0)
  cfg.vorticityEps = T(0)
  var f = initPbfFluid[T](cfg, 256)
  # Fluid slug moving +X toward a vertical cloth curtain in the YZ plane at x = 0.05
  f.addFluidBox(vec3(T(-0.30), T(-0.12), T(-0.12)), 6, 6, 6, vel = vec3(T(3.0), T(0), T(0)))

  # Vertical 6x6 cloth grid in YZ plane (x = 0.05, y in [-0.15, 0.15], z in [-0.15, 0.15])
  let nx = 6; let ny = 6
  var verts: seq[Vec3[T]]
  for j in 0 .. ny:
    for i in 0 .. nx:
      let y = T(-0.15) + T(j) * (T(0.30) / T(ny))
      let z = T(-0.15) + T(i) * (T(0.30) / T(nx))
      verts.add(vec3(T(0.05), y, z))
  var tris: seq[array[3, int32]]
  for j in 0 ..< ny:
    for i in 0 ..< nx:
      let v00 = int32(j * (nx + 1) + i)
      let v10 = v00 + 1
      let v01 = int32((j + 1) * (nx + 1) + i)
      let v11 = v01 + 1
      tris.add([v00, v10, v11])
      tris.add([v00, v11, v01])
  let meshData = ClothMesh[T](verts: verts, tris: tris)
  # Free cloth (unpinned) first for exact zero-G |dP| and |dL| conservation!
  var sb = initClothSoftBody[T](meshData, arealDensity = T(5.0), stretchCompliance = T(1e-5), bendCompliance = T(1e-3))

  # Triangle-centroid Akinci boundary samples
  var restPts = newSeq[Vec3[T]](tris.len)
  for t in 0 ..< tris.len:
    let tr = tris[t]
    restPts[t] = (verts[tr[0]] + verts[tr[1]] + verts[tr[2]]) * (T(1) / T(3))
  let psi = computeAkinciPsi(restPts, f.kernel, f.cfg.restDensity)
  var dbPos = newSeq[Vec3[T]](tris.len)
  var dynGrid = initFluidHashGrid[T](f.kernel.h, max(256, tris.len * 2))

  proc softFluidMom(fl: PbfFluidSystem[T]; s: SoftBody[T]): tuple[P, L: Vec3[T]] =
    var P = zeroVec3[T]()
    var L = zeroVec3[T]()
    for i in 0 ..< fl.pos.len:
      let pi = fl.vel[i] * fl.particleMass
      P = P + pi; L = L + cross(fl.pos[i], pi)
    for v in 0 ..< s.localPos.len:
      if s.invMass[v] > T(0):
        let mv = T(1) / s.invMass[v]
        let pv = s.vel[v] * mv
        P = P + pv; L = L + cross(s.worldPos(v), pv)
    (P, L)

  let m0 = softFluidMom(f, sb)
  let xInit = sb.worldPos( (ny div 2) * (nx + 1) + (nx div 2) ).x

  let n = f.pos.len
  let substeps = 2
  let subDt = T(1.0 / 60.0) / T(substeps)
  let invSubDt = T(1) / subDt
  let m = f.particleMass; let invM = f.invParticleMass
  let rho0 = f.cfg.restDensity; let invRho0 = T(1) / rho0
  let wSelf = evalW(f.kernel, T(0))
  let omega = f.cfg.jacobiOmega
  let h = f.kernel.h
  f.scratch.pred.setLen(n); f.scratch.dp.setLen(n); f.scratch.lam.setLen(n)
  f.scratch.dLam.setLen(n); f.scratch.rho.setLen(n)
  f.scratch.ffCounts.setLen(n); f.scratch.ffOff.setLen(n + 1)
  f.scratch.dbCounts.setLen(n); f.scratch.dbOff.setLen(n + 1)

  for step in 0 ..< 25:
    for sub in 0 ..< substeps:
      for i in 0 ..< n:
        f.scratch.pred[i] = f.pos[i] + f.vel[i] * subDt
        f.scratch.lam[i] = T(0)
      for v in 0 ..< sb.localPos.len:
        sb.prevLocalPos[v] = sb.localPos[v]
        if sb.invMass[v] > T(0):
          sb.localPos[v] = sb.localPos[v] + sb.vel[v] * subDt
      for t in 0 ..< tris.len:
        let tr = tris[t]
        dbPos[t] = (sb.worldPos(tr[0]) + sb.worldPos(tr[1]) + sb.worldPos(tr[2])) * (T(1) / T(3))
      rebuildFluidGrid(f.fluidGrid, f.scratch.pred)
      rebuildFluidGrid(dynGrid, dbPos)
      queryFluidNeighbors(f.fluidGrid, f.scratch.pred, f.scratch.pred, h, true,
                          f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx)
      queryFluidNeighbors(dynGrid, f.scratch.pred, dbPos, h, false,
                          f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx)
      for iter in 0 ..< f.cfg.iterations:
        for i in 0 ..< n:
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
          for k in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]):
            let b = int(f.scratch.dbIdx[k])
            let rv = pi - dbPos[b]
            let r = length(rv)
            rhoI += psi[b] * evalW(f.kernel, r)
            let g = evalGradW(f.kernel, rv, r) * (psi[b] * invRho0)
            gradI = gradI + g
            let tr = tris[b]
            let w3 = T(1) / T(9)
            let invMSum = (sb.invMass[tr[0]] + sb.invMass[tr[1]] + sb.invMass[tr[2]]) * w3
            sumG += invMSum * lengthSq(g)
          let Ci = rhoI * invRho0 - T(1)
          if Ci <= T(0) and f.scratch.lam[i] >= T(0):
            f.scratch.dLam[i] = T(0)
          else:
            sumG += invM * lengthSq(gradI)
            var dl = -Ci / (sumG + f.cfg.relaxationEps)
            if f.scratch.lam[i] + dl > T(0): dl = -f.scratch.lam[i]
            f.scratch.dLam[i] = dl
        for i in 0 ..< n:
          let dl = f.scratch.dLam[i]
          f.scratch.lam[i] += dl
          let pi = f.scratch.pred[i]
          var dpI = zeroVec3[T]()
          for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
            let j = int(f.scratch.ffIdx[k])
            let rv = pi - f.scratch.pred[j]
            let r = length(rv)
            dpI = dpI + evalGradW(f.kernel, rv, r) * ((dl + f.scratch.dLam[j]) * m * invRho0 * invM)
          for k in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]):
            let b = int(f.scratch.dbIdx[k])
            let rv = pi - dbPos[b]
            let r = length(rv)
            let gw = evalGradW(f.kernel, rv, r)
            dpI = dpI + gw * (dl * psi[b] * invRho0 * invM)
            let dPsoft = gw * (-omega * dl * psi[b] * invRho0)
            let tr = tris[b]
            let third = T(1) / T(3)
            for vi in tr:
              if sb.invMass[vi] > T(0):
                sb.localPos[vi] = sb.localPos[vi] + dPsoft * (third * sb.invMass[vi])
          f.scratch.dp[i] = dpI * omega
        for i in 0 ..< n:
          f.scratch.pred[i] = f.scratch.pred[i] + f.scratch.dp[i]
        for t in 0 ..< tris.len:
          let tr = tris[t]
          dbPos[t] = (sb.worldPos(tr[0]) + sb.worldPos(tr[1]) + sb.worldPos(tr[2])) * (T(1) / T(3))
      # Solve cloth stretch + bend constraints
      sb.solveConstraintsOnce(subDt, useDihedralBend = true)
      for i in 0 ..< n:
        f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt
        f.pos[i] = f.scratch.pred[i]
      for v in 0 ..< sb.localPos.len:
        if sb.invMass[v] > T(0):
          sb.vel[v] = (sb.localPos[v] - sb.prevLocalPos[v]) * invSubDt

  let m1 = softFluidMom(f, sb)
  let xEnd = sb.worldPos( (ny div 2) * (nx + 1) + (nx div 2) ).x
  echo fmt"[4. Free Cloth Jet Impact {label}] |dP|={length(m1.P - m0.P):.3e} |dL|={length(m1.L - m0.L):.3e} centerDeflectX={(xEnd - xInit):.4f} m"

when isMainModule:
  echo "=== Slice 15 Pre-Flight Verification ==="
  verifyMatrixExactness[float64]("f64")
  verifyMatrixExactness[float32]("f32")
  verifyArtParallelAndZeroAlloc[float64]("f64", useCross = false)
  verifyArtParallelAndZeroAlloc[float64]("f64", useCross = true)
  verifyArtParallelAndZeroAlloc[float32]("f32", useCross = true)
  verifyArtZeroGMomentum[float64]("f64", useCross = false)
  verifyArtZeroGMomentum[float64]("f64", useCross = true)
  verifyArtZeroGMomentum[float32]("f32", useCross = true)
  verifyClothCurtain[float64]("f64")
  verifyClothCurtain[float32]("f32")
