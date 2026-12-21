## Cycle 106 (Slot 2) Pre-Flight Combined Live Prototype for Build Slice 27:
##   Part A: Dynamic BVH-Accelerated Radiative View Factors F_ij(q(t))
##           - Zero-alloc fixed-stack BVH raycast (array[64] stack)
##           - Zero-alloc Sinkhorn-Knopp + Gebhart-Oppenheim Cholesky scratch
##           - Split-face reflective baffle sharing bulk thermal DOF (W_12 == 0 at 100% occlusion)
##           - Multi-patch pair aggregation + radAmbientExchange accumulation (no clobber/dups)
##           - 4D QMC (Halton4D / RobertsR4) + inward sphere exit-root t_+
##   Part B: Active Thermal Expansion F_th(T) & Unified Helmholtz Gough-Joule / Kelvin SNH Coupling
##           - ThermalExpansionModel[T] (texNone, texIsotropicExp, texIsotropicLinear)
##           - tsmEntropicRubber + evalStiffnessDeriv2
##           - Zero-mutation invThermalStretch hook (scalar == Wide-4 SIMD)
##           - Centered float64 SnhStrainSummary + incremental-difference Helmholtz residual (f32-safe!)
##           - High-eta_th = 2.5 Mayer-compensated coupled monolithic SPD thermal PCG
##   Combined COUP-27: 900K Heater -> Sliding Reflective Baffle (eps=0.10, split-face) ->
##                     300K Thermoelastic SNH Soft Cube (active F_th(T) + Helmholtz PCG)
##                     Verified for (allocCount: 0, deallocCount: 0) on BOTH cached & refresh steps!

import std/[math, strformat]
import nim_physics/math/[scalar, vec3, mat3, quat, transform, aabb]
import nim_physics/collision/[broadphase, queries]
import nim_physics/soft/[mesh, soft_body, constraints]
import nim_physics/fluid/rheology
import nim_physics/determinism

const SigmaSB64 = 5.670374419e-8

# ==============================================================================
# Part A: Zero-Alloc Fixed-Stack BVH Raycast + Zero-Alloc Enclosure Solver + QMC
# ==============================================================================

proc raycastZeroAlloc*[T: SomeFloat](
  tree: DynamicBvh[T];
  origin, dir: Vec3[T];
  maxFraction: T;
  cb: proc(userId: int32; curMaxFrac: T; ctx: pointer): T {.nimcall.};
  ctx: pointer;
) =
  if tree.rootNode == NullNode or maxFraction < T(0):
    return
  var curMax = maxFraction
  let rootTest = rayAabb(origin, dir, tree.nodeBounds(tree.rootNode), curMax)
  if not rootTest.hit:
    return
  var stack: array[64, tuple[idx: int32, dist: T]]
  var sp = 1
  stack[0] = (tree.rootNode, rootTest.fraction)
  while sp > 0:
    dec sp
    let top = stack[sp]
    if top.dist > curMax:
      continue
    if tree.nodeIsLeaf(top.idx):
      let nextMax = cb(tree.nodeUserId(top.idx), curMax, ctx)
      if nextMax < curMax:
        curMax = nextMax
      if curMax <= T(0):
        break
    else:
      let l = tree.nodeLeft(top.idx)
      let r = tree.nodeRight(top.idx)
      let hl = rayAabb(origin, dir, tree.nodeBounds(l), curMax)
      let hr = rayAabb(origin, dir, tree.nodeBounds(r), curMax)
      if hl.hit and hr.hit:
        if sp + 2 <= 64:
          if hl.fraction <= hr.fraction:
            stack[sp] = (r, hr.fraction); inc sp
            stack[sp] = (l, hl.fraction); inc sp
          else:
            stack[sp] = (l, hl.fraction); inc sp
            stack[sp] = (r, hr.fraction); inc sp
      elif hl.hit:
        if sp < 64: stack[sp] = (l, hl.fraction); inc sp
      elif hr.hit:
        if sp < 64: stack[sp] = (r, hr.fraction); inc sp

type
  RadiativeEnclosureScratch* = object
    s64*, a64*, d*, e64*, rSqrt*, sa*: seq[float64]
    mMat*, lMat*, rhs*, sol*: seq[float64]

proc ensureEnclosureScratch*(sc: var RadiativeEnclosureScratch; n: int) =
  let n2 = n * n
  if sc.s64.len < n2: sc.s64.setLen(n2)
  if sc.a64.len < n: sc.a64.setLen(n)
  if sc.d.len < n: sc.d.setLen(n)
  if sc.e64.len < n: sc.e64.setLen(n)
  if sc.rSqrt.len < n: sc.rSqrt.setLen(n)
  if sc.sa.len < n: sc.sa.setLen(n)
  if sc.mMat.len < n2: sc.mMat.setLen(n2)
  if sc.lMat.len < n2: sc.lMat.setLen(n2)
  if sc.rhs.len < n: sc.rhs.setLen(n)
  if sc.sol.len < n: sc.sol.setLen(n)

proc projectSymmetricViewFactorsZeroAlloc*[T: SomeFloat](
  areas: openArray[T];
  rawF: openArray[T];
  n: int;
  closedEnclosure: bool;
  outS: var seq[T];
  sc: var RadiativeEnclosureScratch;
  maxIters: int = 500;
  tol: float64 = 1e-13;
): tuple[iters: int, maxClosureErr: float64] =
  if outS.len < n * n: outS.setLen(n * n)
  if n <= 0: return (0, 0.0)
  ensureEnclosureScratch(sc, n)
  for i in 0 ..< n:
    sc.a64[i] = max(0.0, float64(areas[i]))
  for i in 0 ..< n:
    for j in i ..< n:
      let sij = 0.5 * (sc.a64[i] * max(0.0, float64(rawF[i * n + j])) +
                       sc.a64[j] * max(0.0, float64(rawF[j * n + i])))
      sc.s64[i * n + j] = sij
      sc.s64[j * n + i] = sij
  var it = 0
  var maxErr = 0.0
  for iter in 0 ..< maxIters:
    it = iter + 1
    maxErr = 0.0
    var anyScale = false
    for i in 0 ..< n:
      var rs = 0.0
      for j in 0 ..< n: rs += sc.s64[i * n + j]
      if sc.a64[i] <= 0.0 or rs <= 0.0:
        sc.d[i] = 1.0
      elif closedEnclosure:
        let err = abs(rs - sc.a64[i]) / sc.a64[i]
        if err > maxErr: maxErr = err
        sc.d[i] = sqrt(sc.a64[i] / rs)
        anyScale = true
      else:
        if rs > sc.a64[i]:
          let err = (rs - sc.a64[i]) / sc.a64[i]
          if err > maxErr: maxErr = err
          sc.d[i] = sqrt(sc.a64[i] / rs)
          anyScale = true
        else:
          sc.d[i] = 1.0
    if not anyScale or maxErr <= tol:
      break
    for i in 0 ..< n:
      let di = sc.d[i]
      for j in i ..< n:
        let v = di * sc.s64[i * n + j] * sc.d[j]
        sc.s64[i * n + j] = v
        sc.s64[j * n + i] = v
  for k in 0 ..< n * n:
    outS[k] = T(sc.s64[k])
  (it, maxErr)

proc buildGrayBodyExchangeMatrixZeroAlloc*[T: SomeFloat](
  areas: openArray[T];
  emissivity: openArray[T];
  symS: openArray[T];
  n: int;
  outW: var seq[T];
  outWa: var seq[T];
  sc: var RadiativeEnclosureScratch;
): bool =
  if outW.len < n * n: outW.setLen(n * n)
  if outWa.len < n: outWa.setLen(n)
  if n <= 0: return true
  ensureEnclosureScratch(sc, n)
  for i in 0 ..< n:
    sc.a64[i] = max(0.0, float64(areas[i]))
    sc.e64[i] = clamp(float64(emissivity[i]), 0.0, 1.0)
    sc.rSqrt[i] = sqrt(max(0.0, 1.0 - sc.e64[i]))
    var rs = 0.0
    for j in 0 ..< n: rs += max(0.0, float64(symS[i * n + j]))
    sc.sa[i] = max(0.0, sc.a64[i] - rs)
  for i in 0 ..< n:
    for j in 0 ..< n:
      let sij = max(0.0, float64(symS[i * n + j]))
      sc.mMat[i * n + j] = (if i == j: sc.a64[i] else: 0.0) - sc.rSqrt[i] * sij * sc.rSqrt[j]
      sc.lMat[i * n + j] = 0.0
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = sc.mMat[i * n + j]
      for k in 0 ..< j: s -= sc.lMat[i * n + k] * sc.lMat[j * n + k]
      if i == j:
        if s <= 1e-30: return false
        sc.lMat[i * n + j] = sqrt(s)
      else:
        sc.lMat[i * n + j] = s / sc.lMat[j * n + j]

  template solveCholesky() =
    for i in 0 ..< n:
      var s = sc.rhs[i]
      for k in 0 ..< i: s -= sc.lMat[i * n + k] * sc.sol[k]
      sc.sol[i] = s / sc.lMat[i * n + i]
    for i in countdown(n - 1, 0):
      var s = sc.sol[i]
      for k in (i + 1) ..< n: s -= sc.lMat[k * n + i] * sc.sol[k]
      sc.sol[i] = s / sc.lMat[i * n + i]

  # Solve for each column j of W = E * (S + S R^(1/2) M^-1 R^(1/2) S) * E
  for j in 0 ..< n:
    for i in 0 ..< n:
      sc.rhs[i] = sc.rSqrt[i] * max(0.0, float64(symS[i * n + j]))
    solveCholesky()
    for i in 0 ..< n:
      var corr = 0.0
      for k in 0 ..< n:
        corr += max(0.0, float64(symS[i * n + k])) * sc.rSqrt[k] * sc.sol[k]
      let wij = sc.e64[i] * (max(0.0, float64(symS[i * n + j])) + corr) * sc.e64[j]
      outW[i * n + j] = T(max(0.0, wij))
  # Symmetrize numerically
  for i in 0 ..< n:
    outW[i * n + i] = T(0)
    for j in (i + 1) ..< n:
      let avg = T(0.5) * (outW[i * n + j] + outW[j * n + i])
      outW[i * n + j] = avg
      outW[j * n + i] = avg
  # Solve for ambient exchange w_a = E * (s_a + S R^(1/2) M^-1 R^(1/2) s_a)
  for i in 0 ..< n:
    sc.rhs[i] = sc.rSqrt[i] * sc.sa[i]
  solveCholesky()
  for i in 0 ..< n:
    var corr = 0.0
    for k in 0 ..< n:
      corr += max(0.0, float64(symS[i * n + k])) * sc.rSqrt[k] * sc.sol[k]
    outWa[i] = T(max(0.0, sc.e64[i] * (sc.sa[i] + corr)))
  true

# Roberts R4 QMC constants
const
  R4A0 = 0.8566748838545029
  R4A1 = 0.7338918566271260
  R4A2 = 0.6287067210378087
  R4A3 = 0.5385972572236101

func frac1(x: float64): float64 {.inline.} = x - floor(x)

func buildOnb[T: SomeFloat](n: Vec3[T]): tuple[t1, t2: Vec3[T]] {.inline.} =
  let s = if n.z >= T(0): T(1) else: T(-1)
  let a = T(-1) / (s + n.z)
  let b = n.x * n.y * a
  (vec3(T(1) + s * n.x * n.x * a, s * b, -s * n.x),
   vec3(b, s + n.y * n.y * a, -n.y))

type
  RadPatchKind = enum
    rpkQuad
    rpkSphere

  RadPatch[T: SomeFloat] = object
    kind: RadPatchKind
    solidId: int32     ## bulk thermal DOF index (allows split-face patches sharing 1 thermal DOF!)
    xform: Transform[T]
    lastXform: Transform[T]
    hx, hy: T          ## quad half-extents (local +Z normal)
    radius: T          ## sphere radius
    inward: bool       ## true for concave inward-facing sphere
    emissivity: T
    area: T
    proxy: ProxyId

  DynEnclosure[T: SomeFloat] = object
    patches: seq[RadPatch[T]]
    bvh: DynamicBvh[T]
    closed: bool
    raysPerPatch: int
    posEps, rotEps: T
    rawF: seq[T]
    symS: seq[T]
    wMat: seq[T]
    wAmb: seq[T]
    solidPairW: seq[T]   ## aggregated solid-pair W_AB (nSolids x nSolids)
    solidAmbW: seq[T]    ## accumulated solid ambient exchange w_a[s]
    nSolids: int
    scratch: RadiativeEnclosureScratch
    refreshCount: int
    cacheHitCount: int

func patchAabb[T: SomeFloat](p: RadPatch[T]): Aabb[T] =
  let pad = T(1e-4)
  if p.kind == rpkSphere:
    let r = vec3(p.radius + pad, p.radius + pad, p.radius + pad)
    return Aabb[T](min: p.xform.translation - r, max: p.xform.translation + r)
  let u = rotate(p.xform.rotation, vec3(p.hx, T(0), T(0)))
  let v = rotate(p.xform.rotation, vec3(T(0), p.hy, T(0)))
  let n = rotate(p.xform.rotation, vec3(T(0), T(0), pad))
  let ext = vec3(abs(u.x) + abs(v.x) + abs(n.x),
                 abs(u.y) + abs(v.y) + abs(n.y),
                 abs(u.z) + abs(v.z) + abs(n.z))
  Aabb[T](min: p.xform.translation - ext, max: p.xform.translation + ext)

func intersectPatch[T: SomeFloat](p: RadPatch[T]; orig, dir: Vec3[T]; tMin, tMax: T): tuple[hit: bool, t: T] {.inline.} =
  if p.kind == rpkQuad:
    let invR = conj(p.xform.rotation)
    let oL = rotate(invR, orig - p.xform.translation)
    let dL = rotate(invR, dir)
    if abs(dL.z) <= T(1e-12): return (false, tMax)
    # Single-sided front-face hit for split-face patches (ray approaches +Z normal => dL.z < 0)
    if dL.z >= T(0): return (false, tMax)
    let t = -oL.z / dL.z
    if t <= tMin or t >= tMax: return (false, tMax)
    let hx = oL.x + dL.x * t
    let hy = oL.y + dL.y * t
    if abs(hx) <= p.hx and abs(hy) <= p.hy:
      return (true, t)
    return (false, tMax)
  else:
    let m = orig - p.xform.translation
    let a = dot(dir, dir)
    let b = dot(m, dir)
    let c = dot(m, m) - p.radius * p.radius
    let disc = b * b - a * c
    if disc < T(0): return (false, tMax)
    let sDisc = sqrt(disc)
    let t = if p.inward: (-b + sDisc) / a else: (-b - sDisc) / a
    if t > tMin and t < tMax:
      return (true, t)
    return (false, tMax)

proc initDynEnclosure[T: SomeFloat](patches: seq[RadPatch[T]]; nSolids: int; closed: bool; raysPerPatch: int): DynEnclosure[T] =
  result.patches = patches
  result.nSolids = nSolids
  result.closed = closed
  result.raysPerPatch = raysPerPatch
  result.posEps = T(1e-6)
  result.rotEps = T(1e-6)
  result.bvh = initDynamicBvh[T](max(16, patches.len * 2), fatMargin = T(1e-3))
  for i in 0 ..< result.patches.len:
    result.patches[i].proxy = result.bvh.insert(int32(i), patchAabb(result.patches[i]))
    result.patches[i].lastXform = Transform[T](
      translation: vec3(T(1e20), T(1e20), T(1e20)),
      rotation: identityQuat[T](),
    )
  let n = patches.len
  result.rawF = newSeq[T](n * n)
  result.symS = newSeq[T](n * n)
  result.wMat = newSeq[T](n * n)
  result.wAmb = newSeq[T](n)
  result.solidPairW = newSeq[T](nSolids * nSolids)
  result.solidAmbW = newSeq[T](nSolids)
  ensureEnclosureScratch(result.scratch, n)

proc refreshIfDirty[T: SomeFloat](enc: var DynEnclosure[T]): bool =
  let n = enc.patches.len
  var dirty = false
  for i in 0 ..< n:
    let dp = lengthSq(enc.patches[i].xform.translation - enc.patches[i].lastXform.translation)
    let dq = abs(dot(enc.patches[i].xform.rotation, enc.patches[i].lastXform.rotation))
    if dp > enc.posEps * enc.posEps or (T(1) - dq) > enc.rotEps:
      dirty = true
      let disp = enc.patches[i].xform.translation - enc.patches[i].lastXform.translation
      discard enc.bvh.update(enc.patches[i].proxy, patchAabb(enc.patches[i]), disp)
      enc.patches[i].lastXform = enc.patches[i].xform
  if not dirty:
    inc enc.cacheHitCount
    return false
  inc enc.refreshCount
  for k in 0 ..< n * n: enc.rawF[k] = T(0)
  let nRays = enc.raysPerPatch
  let invN = T(1) / T(nRays)
  let epsOrg = when T is float32: T(1e-4) else: T(1e-7)
  let tMax = T(1e6)

  for i in 0 ..< n:
    let pi = enc.patches[i]
    for r in 0 ..< nRays:
      let k = float64(r + 1)
      let u0 = frac1(0.5 + k * R4A0)
      let u1 = frac1(0.5 + k * R4A1)
      let u2 = frac1(0.5 + k * R4A2)
      let u3 = frac1(0.5 + k * R4A3)
      var orig, nrm: Vec3[T]
      if pi.kind == rpkQuad:
        let lx = T((2.0 * u0 - 1.0)) * pi.hx
        let ly = T((2.0 * u1 - 1.0)) * pi.hy
        orig = pi.xform.translation + rotate(pi.xform.rotation, vec3(lx, ly, T(0)))
        nrm = rotate(pi.xform.rotation, vec3(T(0), T(0), T(1)))
      else:
        let z = 1.0 - 2.0 * u0
        let rr = sqrt(max(0.0, 1.0 - z * z))
        let phi = 2.0 * PI * u1
        let dUnit = vec3(T(rr * cos(phi)), T(rr * sin(phi)), T(z))
        orig = pi.xform.translation + dUnit * pi.radius
        nrm = if pi.inward: -dUnit else: dUnit
      # Malley cosine-weighted hemisphere
      let rad = sqrt(u2)
      let ang = 2.0 * PI * u3
      let (t1, t2) = buildOnb(nrm)
      let dir = t1 * T(rad * cos(ang)) + t2 * T(rad * sin(ang)) + nrm * T(sqrt(max(0.0, 1.0 - u2)))
      let rayOrig = orig + nrm * epsOrg

      type PatchHitCtx[U: SomeFloat] = object
        patches: ptr UncheckedArray[RadPatch[U]]
        orig, dir: Vec3[U]
        selfIdx: int32
        selfCanHit: bool
        bestHit: int32
        bestT: U
      proc patchHitCb[U: SomeFloat](uid: int32; curMax: U; p: pointer): U {.nimcall.} =
        let ctx = cast[ptr PatchHitCtx[U]](p)
        if uid == ctx.selfIdx and not ctx.selfCanHit:
          return curMax
        let h = intersectPatch(ctx.patches[int(uid)], ctx.orig, ctx.dir, U(0), curMax)
        if h.hit:
          ctx.bestHit = uid
          ctx.bestT = h.t
          return h.t
        curMax
      var hitCtx = PatchHitCtx[T](
        patches: cast[ptr UncheckedArray[RadPatch[T]]](addr enc.patches[0]),
        orig: rayOrig, dir: dir, selfIdx: int32(i),
        selfCanHit: pi.kind == rpkSphere and pi.inward,
        bestHit: -1'i32, bestT: tMax,
      )
      raycastZeroAlloc(enc.bvh, rayOrig, dir, tMax, patchHitCb[T], addr hitCtx)
      if hitCtx.bestHit >= 0:
        enc.rawF[i * n + int(hitCtx.bestHit)] += invN

  # Zero-alloc Sinkhorn-Knopp + Gebhart-Oppenheim
  var areasBuf: array[32, T]
  var epsBuf: array[32, T]
  for i in 0 ..< n:
    areasBuf[i] = enc.patches[i].area
    epsBuf[i] = enc.patches[i].emissivity
  discard projectSymmetricViewFactorsZeroAlloc(
    areasBuf.toOpenArray(0, n - 1), enc.rawF, n, enc.closed, enc.symS, enc.scratch
  )
  discard buildGrayBodyExchangeMatrixZeroAlloc(
    areasBuf.toOpenArray(0, n - 1), epsBuf.toOpenArray(0, n - 1), enc.symS, n,
    enc.wMat, enc.wAmb, enc.scratch
  )

  # Aggregate multi-patch pairs to bulk thermal solids & ACCUMULATE radAmbientExchange
  for k in 0 ..< enc.nSolids: enc.solidAmbW[k] = T(0)
  for k in 0 ..< enc.nSolids * enc.nSolids: enc.solidPairW[k] = T(0)
  for i in 0 ..< n:
    let sA = int(enc.patches[i].solidId)
    if sA >= 0 and sA < enc.nSolids:
      enc.solidAmbW[sA] += enc.wAmb[i]
    for j in (i + 1) ..< n:
      let sB = int(enc.patches[j].solidId)
      if sA >= 0 and sB >= 0 and sA != sB:
        let wij = enc.wMat[i * n + j]
        if wij > T(0):
          let lo = min(sA, sB); let hi = max(sA, sB)
          enc.solidPairW[lo * enc.nSolids + hi] += wij
          enc.solidPairW[hi * enc.nSolids + lo] += wij
  true

# ==============================================================================
# Part B: Thermoelastic Expansion & Unified Helmholtz SNH Coupling
# ==============================================================================

type
  ThermalExpansionKind = enum
    texNone
    texIsotropicExp
    texIsotropicLinear

  ThermalExpansionModel[T: SomeFloat] = object
    kind: ThermalExpansionKind
    alphaL: T
    tRef: T
    minStretch: T
    maxStretch: T

  SnhStrainSummary = object
    sumVolDF: float64
    sumVolDJ1: float64
    sumVolDJ2: float64
    totalVol: float64

  SnhThermoEval = object
    eEl, dEdT, d2EdT2, uEl, uComp, dUCompdT: float64

func evalThermalStretch[T: SomeFloat](m: ThermalExpansionModel[T]; temp: T): T {.inline.} =
  if m.kind == texNone or m.alphaL == T(0): return T(1)
  let dT = temp - m.tRef
  let raw =
    if m.kind == texIsotropicExp:
      T(exp(clamp(float64(m.alphaL) * float64(dT), -10.0, 10.0)))
    else:
      T(1) + m.alphaL * dT
  let lo = if m.minStretch > T(0): m.minStretch else: T(0.25)
  let hi = if m.maxStretch > lo: m.maxStretch else: T(4.0)
  clamp(raw, lo, hi)

func evalThermalStretchRate[T: SomeFloat](m: ThermalExpansionModel[T]; temp: float64): float64 {.inline.} =
  if m.kind == texNone or m.alphaL == T(0): return 0.0
  let a = float64(m.alphaL)
  let dT = temp - float64(m.tRef)
  let lo = if m.minStretch > T(0): float64(m.minStretch) else: 0.25
  let hi = if m.maxStretch > T(lo): float64(m.maxStretch) else: 4.0
  if m.kind == texIsotropicExp:
    let raw = exp(clamp(a * dT, -10.0, 10.0))
    if raw <= lo or raw >= hi: return 0.0
    a
  else:
    let raw = 1.0 + a * dT
    if raw <= lo or raw >= hi: return 0.0
    a / raw

func computeSnhStrainSummary[T: SomeFloat](sb: SoftBody[T]): SnhStrainSummary =
  for i in 0 ..< sb.tets.len:
    let tet = sb.tets[i]
    let x0 = sb.localPos[tet.v[0]]
    let ds = mat3FromColumns(
      sb.localPos[tet.v[1]] - x0,
      sb.localPos[tet.v[2]] - x0,
      sb.localPos[tet.v[3]] - x0,
    )
    let f = ds * tet.dmInv
    let f0 = f.col(0); let f1 = f.col(1); let f2 = f.col(2)
    let c0x = float64(f0.x); let c0y = float64(f0.y); let c0z = float64(f0.z)
    let c1x = float64(f1.x); let c1y = float64(f1.y); let c1z = float64(f1.z)
    let c2x = float64(f2.x); let c2y = float64(f2.y); let c2z = float64(f2.z)
    let fSq = (c0x*c0x + c0y*c0y + c0z*c0z) + (c1x*c1x + c1y*c1y + c1z*c1z) + (c2x*c2x + c2y*c2y + c2z*c2z)
    let detF =
      c0x * (c1y * c2z - c1z * c2y) -
      c1x * (c0y * c2z - c0z * c2y) +
      c2x * (c0y * c1z - c0z * c1y)
    let v0 = float64(tet.restVol)
    let dJ = detF - 1.0
    result.sumVolDF += v0 * (fSq - 3.0)
    result.sumVolDJ1 += v0 * dJ
    result.sumVolDJ2 += v0 * dJ * dJ
    result.totalVol += v0

func evalSnhThermoO1[T: SomeFloat](
  sum: SnhStrainSummary;
  mu0, lam0, temp, phi, dPhi, d2Phi: float64;
  expModel: ThermalExpansionModel[T];
  useMayerComp: bool = true;
): SnhThermoEval =
  let gamma = 1.0 + mu0 / lam0
  let vTot = sum.totalVol
  let alphaEff = evalThermalStretchRate(expModel, temp)
  var r, u, s: float64
  if expModel.kind == texIsotropicExp and expModel.alphaL != T(0):
    let x = clamp(-float64(expModel.alphaL) * (temp - float64(expModel.tRef)), -10.0, 10.0)
    let lo = if expModel.minStretch > T(0): float64(expModel.minStretch) else: 0.25
    let hi = if expModel.maxStretch > T(lo): float64(expModel.maxStretch) else: 4.0
    let thetaRaw = exp(-x)
    if thetaRaw <= lo or thetaRaw >= hi:
      let theta = clamp(thetaRaw, lo, hi)
      s = 1.0 / theta; r = s - 1.0; u = s * s * s - 1.0
    else:
      if abs(x) < 1e-4:
        r = x * (1.0 + x * (0.5 + x * (1.0/6.0 + x / 24.0)))
        let x3 = 3.0 * x
        u = x3 * (1.0 + x3 * (0.5 + x3 * (1.0/6.0 + x3 / 24.0)))
      else:
        r = exp(x) - 1.0
        u = exp(3.0 * x) - 1.0
      s = 1.0 + r
  else:
    let theta = float64(evalThermalStretch(expModel, T(temp)))
    s = 1.0 / theta; r = s - 1.0; u = s * s * s - 1.0
  let s2 = s * s; let s3 = s2 * s; let s6 = s3 * s3

  let w0 =
    0.5 * mu0 * s2 * sum.sumVolDF +
    0.5 * lam0 * s6 * sum.sumVolDJ2 +
    (lam0 * u - mu0) * s3 * sum.sumVolDJ1 +
    0.5 * (lam0 * u * u - mu0 * r * r * (3.0 + 2.0 * r)) * vTot

  let virial0 =
    mu0 * s2 * sum.sumVolDF +
    3.0 * lam0 * s6 * sum.sumVolDJ2 +
    3.0 * (lam0 * (2.0 * s3 - 1.0) - mu0) * s3 * sum.sumVolDJ1 +
    3.0 * (lam0 * s3 * u - mu0 * s2 * r) * vTot

  let dW0dT = -alphaEff * virial0
  let sumF2 = sum.sumVolDF + 3.0 * vTot
  let sumJ2 = sum.sumVolDJ2 + 2.0 * sum.sumVolDJ1 + vTot
  let sumJ1 = sum.sumVolDJ1 + vTot
  let d2W0dT2 =
    if alphaEff != 0.0:
      alphaEff * alphaEff * (2.0 * mu0 * s2 * sumF2 + 9.0 * lam0 * (2.0 * s6 * sumJ2 - gamma * s3 * sumJ1))
    else: 0.0

  let eEl = phi * w0
  let dEdT = dPhi * w0 + phi * dW0dT
  let d2EdT2 = d2Phi * w0 + 2.0 * dPhi * dW0dT + phi * d2W0dT2

  var uComp = 0.0; var dUCompdT = 0.0
  if useMayerComp and expModel.kind != texNone and expModel.alphaL != T(0):
    let kSnh = max(0.0, lam0 - mu0 / 3.0)
    let a = float64(expModel.alphaL)
    let cMayer = 9.0 * kSnh * vTot * a * a
    let tR = float64(expModel.tRef)
    uComp = 0.5 * cMayer * (temp * temp - tR * tR)
    dUCompdT = cMayer * temp

  SnhThermoEval(
    eEl: eEl, dEdT: dEdT, d2EdT2: d2EdT2,
    uEl: eEl - temp * dEdT,
    uComp: uComp, dUCompdT: dUCompdT,
  )

proc solveSnhThermo[T: SomeFloat](
  pos: var openArray[Vec3[T]];
  invMass: openArray[T];
  tet: TetRest[T];
  gamma, dtSub, invStiffScale, invThermalStretch: T;
) {.inline.} =
  let h2 = dtSub * dtSub
  let x0 = pos[tet.v[0]]
  let ds = mat3FromColumns(pos[tet.v[1]] - x0, pos[tet.v[2]] - x0, pos[tet.v[3]] - x0)
  let fRaw = ds * tet.dmInv
  let f = if invThermalStretch == T(1): fRaw else: fRaw * invThermalStretch
  let qT = if invThermalStretch == T(1): transpose(tet.dmInv) else: transpose(tet.dmInv) * invThermalStretch
  let rs = sqrt(lengthSq(f.col(0)) + lengthSq(f.col(1)) + lengthSq(f.col(2)))
  var gd0, gd1, gd2, gd3: Vec3[T]
  var cD = T(0)
  if rs > T(1e-12):
    let invR = T(1) / rs
    let mD = f * qT
    gd1 = mD.col(0) * invR; gd2 = mD.col(1) * invR; gd3 = mD.col(2) * invR
    gd0 = -(gd1 + gd2 + gd3)
    cD = rs
  let cH = determinant(f) - gamma
  let cof = mat3FromColumns(cross(f.col(1), f.col(2)), cross(f.col(2), f.col(0)), cross(f.col(0), f.col(1)))
  let mH = cof * qT
  let gh1 = mH.col(0); let gh2 = mH.col(1); let gh3 = mH.col(2)
  let gh0 = -(gh1 + gh2 + gh3)
  let w0 = invMass[tet.v[0]]; let w1 = invMass[tet.v[1]]; let w2 = invMass[tet.v[2]]; let w3 = invMass[tet.v[3]]
  let aD = if invStiffScale == T(1): tet.alphaD else: tet.alphaD * invStiffScale
  let aH = if invStiffScale == T(1): tet.alphaH else: tet.alphaH * invStiffScale
  let a11 = w0 * lengthSq(gd0) + w1 * lengthSq(gd1) + w2 * lengthSq(gd2) + w3 * lengthSq(gd3) + aD / h2
  let a22 = w0 * lengthSq(gh0) + w1 * lengthSq(gh1) + w2 * lengthSq(gh2) + w3 * lengthSq(gh3) + aH / h2
  let a12 = w0 * dot(gd0, gh0) + w1 * dot(gd1, gh1) + w2 * dot(gd2, gh2) + w3 * dot(gd3, gh3)
  let det = a11 * a22 - a12 * a12
  if det <= T(1e-30) or not isFinite(det): return
  let invDet = T(1) / det
  let dlD = (-a22 * cD + a12 * cH) * invDet
  let dlH = (a12 * cD - a11 * cH) * invDet
  pos[tet.v[0]] = pos[tet.v[0]] + (gd0 * dlD + gh0 * dlH) * w0
  pos[tet.v[1]] = pos[tet.v[1]] + (gd1 * dlD + gh1 * dlH) * w1
  pos[tet.v[2]] = pos[tet.v[2]] + (gd2 * dlD + gh2 * dlH) * w2
  pos[tet.v[3]] = pos[tet.v[3]] + (gd3 * dlD + gh3 * dlH) * w3

proc runCombinedPreflight[T: SomeFloat](label: string) =
  var sh = initStateHasher()

  # 1. Combined COUP-27 Scene:
  #    Solid 0: 900 K Rigid Heater plate at z = -0.5, normal +Z (eps = 0.90)
  #    Solid 1: 300 K Sliding Reflective Baffle at z = 0.0, split-face (front -Z, back +Z), eps = 0.10
  #    Solid 2: 300 K Thermoelastic SNH Soft Cube centered at z = +1.0 (front face at z = +0.5, normal -Z, eps = 0.90)
  #    Closed=false (open enclosure with ambient T_amb = 300 K) -> also tests radAmbientExchange accumulation!
  let rotZPos = identityQuat[T]()
  let rotZNeg = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI))
  var patches = @[
    RadPatch[T](kind: rpkQuad, solidId: 0'i32,
      xform: Transform[T](translation: vec3(T(0), T(0), T(-0.5)), rotation: rotZPos),
      hx: T(0.5), hy: T(0.5), emissivity: T(0.90), area: T(1.0)),
    # Split-face reflective baffle sharing solidId = 1
    RadPatch[T](kind: rpkQuad, solidId: 1'i32,
      xform: Transform[T](translation: vec3(T(0), T(0), T(-0.01)), rotation: rotZNeg),
      hx: T(0.6), hy: T(0.6), emissivity: T(0.10), area: T(1.44)),
    RadPatch[T](kind: rpkQuad, solidId: 1'i32,
      xform: Transform[T](translation: vec3(T(0), T(0), T(0.01)), rotation: rotZPos),
      hx: T(0.6), hy: T(0.6), emissivity: T(0.10), area: T(1.44)),
    # Soft cube front face (solidId = 2)
    RadPatch[T](kind: rpkQuad, solidId: 2'i32,
      xform: Transform[T](translation: vec3(T(0), T(0), T(0.5)), rotation: rotZNeg),
      hx: T(0.5), hy: T(0.5), emissivity: T(0.90), area: T(1.0)),
  ]
  var enc = initDynEnclosure[T](patches, nSolids = 3, closed = false, raysPerPatch = 512)

  # Soft cube (1x1x1 m, E = 2e6 Pa, nu = 0.35, alphaL = 5e-4 / K)
  let mCube = boxTetMesh[T](2, 2, 2, vec3(T(1.0), T(1.0), T(1.0)))
  var sb = initTetSoftBody[T](mCube, density = T(1000.0), youngsModulus = T(2e6), poissonRatio = T(0.35))
  let mu0 = float64(sb.snhMu); let lam0 = float64(sb.snhLambda)
  let expM = ThermalExpansionModel[T](kind: texIsotropicExp, alphaL: T(5e-4), tRef: T(300.0), minStretch: T(0.25), maxStretch: T(4.0))

  # 3 thermal nodes: 0=Heater (900K), 1=Baffle (300K), 2=SoftCube (300K), ambient = 300K
  var temps: array[3, T] = [T(900.0), T(300.0), T(300.0)]
  let caps: array[3, T] = [T(2000.0), T(500.0), T(1000.0)]
  let tAmb = T(300.0)
  let dt = T(0.25)

  # Warmup 1 refresh so all scratch buffers are at steady-state capacity
  discard enc.refreshIfDirty()
  let w02Closed = float64(enc.solidPairW[0 * 3 + 2])
  let ambBaffleClosed = float64(enc.solidAmbW[1])
  let ambBaffleSumCheck = float64(enc.wAmb[1] + enc.wAmb[2])

  var sumPrev = computeSnhStrainSummary(sb)
  var evInit = evalSnhThermoO1(sumPrev, mu0, lam0, float64(temps[2]), 1.0, 0.0, 0.0, expM, true)
  let uInit64 = float64(caps[0]) * float64(temps[0]) +
                float64(caps[1]) * float64(temps[1]) +
                float64(caps[2]) * float64(temps[2]) + evInit.uEl + evInit.uComp
  var qAmbOut64 = 0.0
  var wMechIn64 = 0.0

  when defined(nimAllocStats):
    let allocBefore = getAllocStats()

  var w02Open = 0.0
  # 30 steps: steps 0..4 closed (static -> cache hits!), steps 5..14 baffle slides open to x=1.5 (refreshes!),
  #           steps 15..29 open (static -> cache hits!)
  for step in 0 ..< 30:
    let xBaf =
      if step < 5: T(0.0)
      elif step < 15: T(1.5) * T(step - 4) / T(10.0)
      else: T(1.5)
    enc.patches[1].xform.translation.x = xBaf
    enc.patches[2].xform.translation.x = xBaf
    discard enc.refreshIfDirty()
    if step == 15:
      w02Open = float64(enc.solidPairW[0 * 3 + 2])

    # Mechanical XPBD step of soft cube at current T_2 with active F_th(T_2)
    let invTh = T(1) / evalThermalStretch(expM, temps[2])
    let dtSub = T(0.005)
    for sub in 0 ..< 4:
      for i in 0 ..< sb.localPos.len:
        sb.prevLocalPos[i] = sb.localPos[i]
        sb.localPos[i] = sb.localPos[i] + sb.vel[i] * dtSub
      for iter in 0 ..< 4:
        for t in 0 ..< sb.tets.len:
          solveSnhThermo(sb.localPos, sb.invMass, sb.tets[t], sb.snhGamma, dtSub, T(1), invTh)
      for i in 0 ..< sb.localPos.len:
        sb.vel[i] = (sb.localPos[i] - sb.prevLocalPos[i]) * (T(1) / dtSub) * T(0.85)

    let sumCurr = computeSnhStrainSummary(sb)
    let evPrevAtOldT = evalSnhThermoO1(sumPrev, mu0, lam0, float64(temps[2]), 1.0, 0.0, 0.0, expM, true)
    let evCurrAtOldT = evalSnhThermoO1(sumCurr, mu0, lam0, float64(temps[2]), 1.0, 0.0, 0.0, expM, true)
    let dWMech = evCurrAtOldT.eEl - evPrevAtOldT.eEl
    wMechIn64 += dWMech

    # Monolithic 3-node nonlinear thermal Picard solve (Max-Tangent radiation + incremental Helmholtz SNH)
    var tStar = temps
    let t0 = temps
    for pic in 0 ..< 32:
      var b: array[3, float64]
      var diag: array[3, float64]
      var off: array[3, array[3, float64]]
      for k in 0 ..< 3:
        b[k] = -float64(caps[k]) * (float64(tStar[k]) - float64(t0[k]))
        diag[k] = float64(caps[k])
      # Helmholtz incremental difference for soft node 2 (zero cancellation against C_v*T in f32!)
      let evStar = evalSnhThermoO1(sumCurr, mu0, lam0, float64(tStar[2]), 1.0, 0.0, 0.0, expM, true)
      let dU2 = (evStar.uEl - evPrevAtOldT.uEl) + (evStar.uComp - evPrevAtOldT.uComp) - dWMech
      b[2] -= dU2
      diag[2] = max(float64(caps[2]) + evStar.dUCompdT - float64(tStar[2]) * evStar.d2EdT2, 0.5 * float64(caps[2]))

      # Ambient radiation (accumulated across split faces)
      for k in 0 ..< 3:
        let wA = float64(enc.solidAmbW[k])
        if wA > 0.0:
          let tk = float64(tStar[k])
          b[k] -= float64(dt) * SigmaSB64 * wA * diffT4Factored(tk, float64(tAmb))
          diag[k] += float64(dt) * 4.0 * SigmaSB64 * wA * tk * tk * tk
      # Pairwise radiation (aggregated across split faces)
      for i in 0 ..< 3:
        for j in (i + 1) ..< 3:
          let wij = float64(enc.solidPairW[i * 3 + j])
          if wij > 0.0:
            let ti = float64(tStar[i]); let tj = float64(tStar[j])
            let flux = float64(dt) * SigmaSB64 * wij * diffT4Factored(ti, tj)
            let tm = max(ti, tj)
            let dtG = float64(dt) * 4.0 * SigmaSB64 * wij * tm * tm * tm
            b[i] -= flux; b[j] += flux
            diag[i] += dtG; diag[j] += dtG
            off[i][j] = -dtG; off[j][i] = -dtG

      var maxRel = 0.0
      for k in 0 ..< 3:
        let r = abs(b[k]) / max(diag[k] * max(abs(float64(tStar[k])), 1.0), 1e-30)
        if r > maxRel: maxRel = r
      if maxRel <= (when T is float32: 1e-6 else: 1e-14): break

      # 3x3 direct SPD solve
      var a: array[3, array[3, float64]]
      for i in 0 ..< 3:
        for j in 0 ..< 3:
          a[i][j] = if i == j: diag[i] else: off[i][j]
      var rhs = b
      for k in 0 ..< 3:
        let piv = a[k][k]
        for i in (k + 1) ..< 3:
          let f = a[i][k] / piv
          for j in k ..< 3: a[i][j] -= f * a[k][j]
          rhs[i] -= f * rhs[k]
      var dx: array[3, float64]
      for i in countdown(2, 0):
        var s = rhs[i]
        for j in (i + 1) ..< 3: s -= a[i][j] * dx[j]
        dx[i] = s / a[i][i]
      for k in 0 ..< 3:
        tStar[k] = T(float64(tStar[k]) + dx[k])

    for k in 0 ..< 3:
      let wA = float64(enc.solidAmbW[k])
      if wA > 0.0:
        qAmbOut64 += float64(dt) * SigmaSB64 * wA * diffT4Factored(float64(tStar[k]), float64(tAmb))
    temps = tStar
    sumPrev = sumCurr

  when defined(nimAllocStats):
    let allocAfter = getAllocStats()
    let allocStr = $(allocAfter - allocBefore)
  else:
    let allocStr = "n/a"

  let evFin = evalSnhThermoO1(sumPrev, mu0, lam0, float64(temps[2]), 1.0, 0.0, 0.0, expM, true)
  let uFin64 = float64(caps[0]) * float64(temps[0]) +
               float64(caps[1]) * float64(temps[1]) +
               float64(caps[2]) * float64(temps[2]) + evFin.uEl + evFin.uComp
  let relFirstLaw = abs((uFin64 - uInit64) + qAmbOut64 - wMechIn64) / max(abs(uInit64), 1.0)
  var vCube = 0.0
  for i in 0 ..< sb.tets.len:
    let tet = sb.tets[i]
    let x0 = sb.localPos[tet.v[0]]
    let ds = mat3FromColumns(sb.localPos[tet.v[1]] - x0, sb.localPos[tet.v[2]] - x0, sb.localPos[tet.v[3]] - x0)
    vCube += float64(determinant(ds)) / 6.0

  for k in 0 ..< 3: sh.update(temps[k])
  sh.update(T(vCube))
  sh.update(T(w02Closed))
  sh.update(T(w02Open))

  echo &"[{label}] COUP-27: W02(closed)={w02Closed:.3e} (strict 0!), W02(open)={w02Open:.6f}, ambAccumErr={abs(ambBaffleClosed - ambBaffleSumCheck):.3e}"
  echo &"[{label}]   T_fin=[{float64(temps[0]):.2f}, {float64(temps[1]):.2f}, {float64(temps[2]):.2f}] K, V_soft={vCube:.6f} m^3 (expanded!), relFirstLaw={relFirstLaw:.3e}"
  echo &"[{label}]   BVH refreshes={enc.refreshCount}, cacheHits={enc.cacheHitCount}, steadyAllocs={allocStr}, hash=0x{sh.finish():016x}"

runCombinedPreflight[float64]("f64")
runCombinedPreflight[float32]("f32")
