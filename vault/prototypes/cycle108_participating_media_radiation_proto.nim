## Cycle 108 (Slot 0) Empirical Prototype:
## Participating-Media Fluid Radiation:
##   - Beer-Lambert Ray Transmittance (-expm1) & 3D Amanatides-Woo DDA Heterogeneous Extinction
##   - Symmetrized Hottel-Gebhart Surface-Gas-Surface Total Exchange Matrix (Zero Singularity at eps=1)
##   - Parallel-Plate Analytical E3(tau_L) & Radiative Equilibrium (1-Zone vs Multi-Zone P1/Rosseland)
##   - 3D 4D-QMC (Roberts R4) + Fixed-Stack BVH Cube, Concentric Spheres & Baffle+Voxel-Fluid Enclosure
##   - Monolithic SPD Thermal PCG with Symmetric Max-Tangent Majorant, Multi-Scale C_g/C_w = 1e-4,
##     First-Law Conservation, Second-Law S_gen >= 0, (0,0) Steady-State Allocs & Bitwise Determinism.

import std/[math, strformat, monotimes, times]

when defined(useF32):
  type FloatT = float32
  const PrecisionName = "float32"
else:
  type FloatT = float64
  const PrecisionName = "float64"

const
  SigmaSB = 5.670374419e-8'f64
  R4Alpha0 = 0.8566748838545029'f64
  R4Alpha1 = 0.7338918566271260'f64
  R4Alpha2 = 0.6287067210378087'f64
  R4Alpha3 = 0.5385972572236101'f64

# ---------------------------------------------------------------------------
# Canonical FNV-1a 64-bit State Hash
# ---------------------------------------------------------------------------
var gHash: uint64 = 14695981039346656037'u64

proc hashByte(b: uint8) {.inline.} =
  gHash = (gHash xor uint64(b)) * 1099511628211'u64

proc hashF64(x: float64) {.inline.} =
  let v = if x == 0.0: 0.0 else: x
  let bits = cast[uint64](v)
  for k in 0 ..< 8:
    hashByte(uint8((bits shr (k * 8)) and 0xff'u64))

proc hashT(x: FloatT) {.inline.} =
  when FloatT is float32:
    let v = if x == 0.0'f32: 0.0'f32 else: x
    let bits = cast[uint32](v)
    for k in 0 ..< 4:
      hashByte(uint8((bits shr (k * 8)) and 0xff'u32))
  else:
    hashF64(x)

# ---------------------------------------------------------------------------
# Precision-safe absorptance: 1 - exp(-tau) without cancellation at small tau
# ---------------------------------------------------------------------------
func cExpm1(x: cdouble): cdouble {.importc: "expm1", header: "<math.h>".}

func absorptanceSafe[T: SomeFloat](tau: T): T {.inline.} =
  ## Pure-Nim, zero-FFI precision-safe 1 - exp(-tau) without cancellation at small tau.
  ## Uses 12-term Horner Taylor series for tau < 0.25 (truncation error < 2.4e-18 < f64 eps)
  ## and 1 - exp(-tau) for tau >= 0.25. Exact to <= 1 ULP across f32 & f64.
  if tau <= T(0): return T(0)
  let x = float64(tau)
  if x < 0.25:
    # -sum_{k=1}^{12} (-x)^k / k! = x * (1 - x/2 * (1 - x/3 * (...)))
    let res = x * (1.0 - x * (0.5 - x * (1.0/6.0 - x * (1.0/24.0 -
              x * (1.0/120.0 - x * (1.0/720.0 - x * (1.0/5040.0 -
              x * (1.0/40320.0 - x * (1.0/362880.0 - x * (1.0/3628800.0 -
              x * (1.0/39916800.0 - x * (1.0/479001600.0))))))))))))
    return T(res)
  T(1.0 - exp(-x))

func diffT4Factored[T: SomeFloat](a, b: T): T {.inline.} =
  let d = a - b
  let s = a + b
  d * s * (a * a + b * b)

# ---------------------------------------------------------------------------
# High-precision Exponential Integral E_3(tau) = int_0^1 mu * exp(-tau / mu) dmu
# 256-panel composite 4-point Gauss-Legendre on [0, 1] (error < 1e-15 for all tau >= 0)
# ---------------------------------------------------------------------------
func evalE3(tau: float64): float64 =
  if tau <= 0.0: return 0.5
  const
    xg = [0.069431844202973712'f64, 0.330009478207571867'f64,
          0.669990521792428133'f64, 0.930568155797026288'f64]
    wg = [0.173927422568726929'f64, 0.326072577431273071'f64,
          0.326072577431273071'f64, 0.173927422568726929'f64]
    nPanels = 256
    h = 1.0 / float64(nPanels)
  var acc = 0.0
  for p in 0 ..< nPanels:
    let a = float64(p) * h
    for q in 0 ..< 4:
      let mu = a + h * xg[q]
      let arg = tau / mu
      if arg < 700.0:
        acc += wg[q] * mu * exp(-arg)
  acc * h

# ---------------------------------------------------------------------------
# Symmetrized Hottel-Gebhart Participating-Media Total Exchange Matrix
# Exact for all eps_i in [0, 1] (including eps_i = 1, rho_i = 0) via SPD Cholesky
# ---------------------------------------------------------------------------
type
  HottelScratch = object
    n, m: int
    a64, e64, rSqrt, sa64: seq[float64]
    mMat, lMat, rhs, sol: seq[float64]
    kMat: seq[float64]

proc ensureHottelScratch(sc: var HottelScratch; n, m: int) =
  if sc.n >= n and sc.m >= m: return
  let nn = max(sc.n, n)
  let mm = max(sc.m, m)
  sc.n = nn; sc.m = mm
  sc.a64.setLen(nn); sc.e64.setLen(nn); sc.rSqrt.setLen(nn); sc.sa64.setLen(nn)
  sc.mMat.setLen(nn * nn); sc.lMat.setLen(nn * nn)
  sc.rhs.setLen(nn); sc.sol.setLen(nn)
  sc.kMat.setLen(nn * nn)

proc buildHottelGebhartZeroAlloc[T: SomeFloat](
  areas: openArray[T];
  emissivity: openArray[T];
  sTau: openArray[T];   # n x n symmetric transmitted surface-surface exchange area (A_i F_ij tau_ij)
  sSg: openArray[T];    # n x m surface-to-gas direct absorption area (A_i alpha_{i,m})
  sAmb: openArray[T];   # n surface-to-ambient transmitted area (A_i F_{i,a} tau_{i,a})
  n, m: int;
  outSS: var seq[T];    # n x n symmetric total surface-surface exchange area
  outSG: var seq[T];    # n x m total surface-gas exchange area
  outGG: var seq[T];    # m x m symmetric wall-reflected gas-gas exchange area
  outSA: var seq[T];    # n total surface-ambient exchange area
  outGA: var seq[T];    # m total wall-reflected gas-ambient exchange area
  sc: var HottelScratch;
): bool =
  if outSS.len < n * n: outSS.setLen(n * n)
  if outSG.len < n * max(1, m): outSG.setLen(n * max(1, m))
  if outGG.len < max(1, m) * max(1, m): outGG.setLen(max(1, m) * max(1, m))
  if outSA.len < n: outSA.setLen(n)
  if outGA.len < max(1, m): outGA.setLen(max(1, m))
  if n <= 0: return true
  ensureHottelScratch(sc, n, m)

  for i in 0 ..< n:
    sc.a64[i] = max(0.0, float64(areas[i]))
    sc.e64[i] = clamp(float64(emissivity[i]), 0.0, 1.0)
    sc.rSqrt[i] = sqrt(max(0.0, 1.0 - sc.e64[i]))
    sc.sa64[i] = if i < sAmb.len: max(0.0, float64(sAmb[i])) else: 0.0

  # Assemble SPD M = A - R * S_tau * R and Cholesky factor L
  for i in 0 ..< n:
    for j in 0 ..< n:
      let sij = max(0.0, float64(sTau[i * n + j]))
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

  template solveChol() =
    for i in 0 ..< n:
      var s = sc.rhs[i]
      for k in 0 ..< i: s -= sc.lMat[i * n + k] * sc.sol[k]
      sc.sol[i] = s / sc.lMat[i * n + i]
    for i in countdown(n - 1, 0):
      var s = sc.sol[i]
      for k in (i + 1) ..< n: s -= sc.lMat[k * n + i] * sc.sol[k]
      sc.sol[i] = s / sc.lMat[i * n + i]

  # 1. Surface-Surface: K = S_tau + S_tau * R * M^{-1} * R * S_tau, SS = diag(eps) * K * diag(eps)
  for j in 0 ..< n:
    for i in 0 ..< n:
      sc.rhs[i] = sc.rSqrt[i] * max(0.0, float64(sTau[i * n + j]))
    solveChol()
    for i in 0 ..< n:
      var acc = max(0.0, float64(sTau[i * n + j]))
      for k in 0 ..< n:
        acc += max(0.0, float64(sTau[i * n + k])) * sc.rSqrt[k] * sc.sol[k]
      sc.kMat[i * n + j] = acc

  for i in 0 ..< n:
    for j in i ..< n:
      let sym = 0.5 * (sc.kMat[i * n + j] + sc.kMat[j * n + i])
      let w = max(0.0, sc.e64[i] * sym * sc.e64[j])
      outSS[i * n + j] = T(w)
      outSS[j * n + i] = T(w)

  # 2. Surface-Gas & Wall-Reflected Gas-Gas
  for g in 0 ..< m:
    for i in 0 ..< n:
      sc.rhs[i] = sc.rSqrt[i] * max(0.0, float64(sSg[i * m + g]))
    solveChol()
    for i in 0 ..< n:
      var acc = max(0.0, float64(sSg[i * m + g]))
      for k in 0 ..< n:
        acc += max(0.0, float64(sTau[i * n + k])) * sc.rSqrt[k] * sc.sol[k]
      outSG[i * m + g] = T(max(0.0, sc.e64[i] * acc))
    for g2 in 0 ..< m:
      var acc = 0.0
      for k in 0 ..< n:
        acc += max(0.0, float64(sSg[k * m + g2])) * sc.rSqrt[k] * sc.sol[k]
      outGG[g2 * m + g] = T(max(0.0, acc))

  for g1 in 0 ..< m:
    for g2 in (g1 + 1) ..< m:
      let sym = T(0.5) * (outGG[g1 * m + g2] + outGG[g2 * m + g1])
      outGG[g1 * m + g2] = sym
      outGG[g2 * m + g1] = sym

  # 3. Surface-Ambient & Wall-Reflected Gas-Ambient
  for i in 0 ..< n:
    sc.rhs[i] = sc.rSqrt[i] * sc.sa64[i]
  solveChol()
  for i in 0 ..< n:
    var acc = sc.sa64[i]
    for k in 0 ..< n:
      acc += max(0.0, float64(sTau[i * n + k])) * sc.rSqrt[k] * sc.sol[k]
    outSA[i] = T(max(0.0, sc.e64[i] * acc))
  for g in 0 ..< m:
    var acc = 0.0
    for k in 0 ..< n:
      acc += max(0.0, float64(sSg[k * m + g])) * sc.rSqrt[k] * sc.sol[k]
    outGA[g] = T(max(0.0, acc))

  true

# ---------------------------------------------------------------------------
# Symmetrization & Exact Closure Projection for Participating Media
# ---------------------------------------------------------------------------
proc projectParticipatingClosure[T: SomeFloat](
  areas: openArray[T];
  rawSTau: openArray[T];
  rawSSg: openArray[T];
  rawSAmb: openArray[T];
  n, m: int;
  closedEnclosure: bool;
  outSTau: var seq[T];
  outSSg: var seq[T];
  outSAmb: var seq[T];
) =
  if outSTau.len < n * n: outSTau.setLen(n * n)
  if outSSg.len < n * max(1, m): outSSg.setLen(n * max(1, m))
  if outSAmb.len < n: outSAmb.setLen(n)

  for i in 0 ..< n:
    for j in i ..< n:
      let sym = 0.5 * (max(0.0, float64(rawSTau[i * n + j])) + max(0.0, float64(rawSTau[j * n + i])))
      outSTau[i * n + j] = T(sym)
      outSTau[j * n + i] = T(sym)

  var totalRawRem = 0.0
  for i in 0 ..< n:
    for g in 0 ..< m: totalRawRem += max(0.0, float64(rawSSg[i * m + g]))
    if not closedEnclosure and i < rawSAmb.len:
      totalRawRem += max(0.0, float64(rawSAmb[i]))

  if closedEnclosure and totalRawRem <= 1e-30:
    # Pure vacuum closed enclosure (kappa_a == 0): exact Sinkhorn-Knopp to row sums == A_i
    var s64 = newSeq[float64](n * n)
    var d = newSeq[float64](n)
    for k in 0 ..< n * n: s64[k] = float64(outSTau[k])
    for iter in 0 ..< 300:
      var maxErr = 0.0
      for i in 0 ..< n:
        var rs = 0.0
        for j in 0 ..< n: rs += s64[i * n + j]
        let ai = float64(areas[i])
        if rs > 1e-30:
          d[i] = sqrt(ai / rs)
          maxErr = max(maxErr, abs(rs - ai) / max(ai, 1e-30))
        else:
          d[i] = 1.0
      for i in 0 ..< n:
        for j in i ..< n:
          let v = d[i] * s64[i * n + j] * d[j]
          s64[i * n + j] = v; s64[j * n + i] = v
      if maxErr <= 1e-13: break
    for k in 0 ..< n * n: outSTau[k] = T(s64[k])
  else:
    for iter in 0 ..< 50:
      var violated = false
      for i in 0 ..< n:
        var rs = 0.0
        for j in 0 ..< n: rs += float64(outSTau[i * n + j])
        let ai = float64(areas[i])
        if rs > ai * (1.0 + 1e-13) and rs > 0.0:
          violated = true
          let sc = sqrt(ai / rs)
          for j in 0 ..< n:
            outSTau[i * n + j] = T(float64(outSTau[i * n + j]) * sc)
            outSTau[j * n + i] = T(float64(outSTau[j * n + i]) * sc)
      if not violated: break

  for i in 0 ..< n:
    var rsTau = 0.0
    for j in 0 ..< n: rsTau += float64(outSTau[i * n + j])
    let rem = max(0.0, float64(areas[i]) - rsTau)
    var rawRem = 0.0
    for g in 0 ..< m: rawRem += max(0.0, float64(rawSSg[i * m + g]))
    let rawA = if closedEnclosure or i >= rawSAmb.len: 0.0 else: max(0.0, float64(rawSAmb[i]))
    rawRem += rawA
    if rawRem > 1e-30:
      let sc = rem / rawRem
      for g in 0 ..< m:
        outSSg[i * m + g] = T(max(0.0, float64(rawSSg[i * m + g])) * sc)
      outSAmb[i] = T(rawA * sc)
    else:
      for g in 0 ..< m: outSSg[i * m + g] = T(0)
      outSAmb[i] = if closedEnclosure: T(0) else: T(rem)

# ---------------------------------------------------------------------------
# Minimal 3D Math, Duff ONB, Fixed-Stack BVH & 3D DDA Voxel Grid for Test C
# ---------------------------------------------------------------------------
type
  V3 = object
    x, y, z: FloatT

func v3(x, y, z: FloatT): V3 {.inline.} = V3(x: x, y: y, z: z)
func `+`(a, b: V3): V3 {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`(a, b: V3): V3 {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `*`(a: V3; s: FloatT): V3 {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot(a, b: V3): FloatT {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func norm(a: V3): V3 {.inline.} =
  let l = sqrt(dot(a, a))
  if l > FloatT(0): a * (FloatT(1) / l) else: v3(FloatT(0), FloatT(0), FloatT(1))

func duffOnb(n: V3): tuple[b1, b2: V3] {.inline.} =
  let s = if n.z >= FloatT(0): FloatT(1) else: FloatT(-1)
  let a = FloatT(-1) / (s + n.z)
  let b = n.x * n.y * a
  (v3(FloatT(1) + s * n.x * n.x * a, s * b, -s * n.x),
   v3(b, s + n.y * n.y * a, -n.y))

type
  Aabb = object
    mn, mx: V3

func mergeAabb(a, b: Aabb): Aabb {.inline.} =
  Aabb(
    mn: v3(min(a.mn.x, b.mn.x), min(a.mn.y, b.mn.y), min(a.mn.z, b.mn.z)),
    mx: v3(max(a.mx.x, b.mx.x), max(a.mx.y, b.mx.y), max(a.mx.z, b.mx.z)),
  )

func intersectAabb(b: Aabb; orig, invDir: V3; tMax: FloatT): tuple[hit: bool, tNear: FloatT] {.inline.} =
  let tx1 = (b.mn.x - orig.x) * invDir.x
  let tx2 = (b.mx.x - orig.x) * invDir.x
  var tmin = min(tx1, tx2)
  var tmax = max(tx1, tx2)
  let ty1 = (b.mn.y - orig.y) * invDir.y
  let ty2 = (b.mx.y - orig.y) * invDir.y
  tmin = max(tmin, min(ty1, ty2))
  tmax = min(tmax, max(ty1, ty2))
  let tz1 = (b.mn.z - orig.z) * invDir.z
  let tz2 = (b.mx.z - orig.z) * invDir.z
  tmin = max(tmin, min(tz1, tz2))
  tmax = min(tmax, max(tz1, tz2))
  (tmax >= max(FloatT(0), tmin) and tmin <= tMax, max(FloatT(0), tmin))

type
  PatchKind = enum pkQuad, pkSphere
  Patch = object
    kind: PatchKind
    center, normal, uAxis, vAxis: V3
    hx, hy, radius, area, eps: FloatT
    inward: bool

func patchAabb(p: Patch): Aabb =
  case p.kind
  of pkQuad:
    let ex = abs(p.uAxis.x) * p.hx + abs(p.vAxis.x) * p.hy + FloatT(1e-4)
    let ey = abs(p.uAxis.y) * p.hx + abs(p.vAxis.y) * p.hy + FloatT(1e-4)
    let ez = abs(p.uAxis.z) * p.hx + abs(p.vAxis.z) * p.hy + FloatT(1e-4)
    Aabb(mn: p.center - v3(ex, ey, ez), mx: p.center + v3(ex, ey, ez))
  of pkSphere:
    let r = p.radius + FloatT(1e-4)
    Aabb(mn: p.center - v3(r, r, r), mx: p.center + v3(r, r, r))

func intersectPatch(p: Patch; orig, dir: V3; tMax: FloatT): tuple[hit: bool, t: FloatT] {.inline.} =
  case p.kind
  of pkQuad:
    let dn = dot(dir, p.normal)
    if dn >= FloatT(-1e-9): return (false, tMax)
    let t = dot(p.center - orig, p.normal) / dn
    if t <= FloatT(0) or t >= tMax: return (false, tMax)
    let rel = (orig + dir * t) - p.center
    if abs(dot(rel, p.uAxis)) <= p.hx and abs(dot(rel, p.vAxis)) <= p.hy:
      return (true, t)
    return (false, tMax)
  of pkSphere:
    let oc = orig - p.center
    let b = dot(oc, dir)
    let c = dot(oc, oc) - p.radius * p.radius
    let disc = b * b - c
    if disc < FloatT(0): return (false, tMax)
    let sd = sqrt(disc)
    if p.inward:
      let t = -b + sd
      if t > FloatT(0) and t < tMax: return (true, t)
    else:
      let t = -b - sd
      if t > FloatT(0) and t < tMax: return (true, t)
    return (false, tMax)

type
  BvhNode = object
    box: Aabb
    left, right, patchIdx: int32

  SimpleBvh = object
    nodes: seq[BvhNode]
    root: int32

proc buildBvhRec(bvh: var SimpleBvh; patches: openArray[Patch]; idxs: var seq[int32]; lo, hi: int): int32 =
  var box = patchAabb(patches[idxs[lo]])
  for k in (lo + 1) ..< hi:
    box = mergeAabb(box, patchAabb(patches[idxs[k]]))
  let nid = int32(bvh.nodes.len)
  if hi - lo == 1:
    bvh.nodes.add(BvhNode(box: box, left: -1, right: -1, patchIdx: idxs[lo]))
    return nid
  let ext = box.mx - box.mn
  let axis = if ext.x >= ext.y and ext.x >= ext.z: 0 elif ext.y >= ext.z: 1 else: 2
  let mid = (lo + hi) div 2
  for i in (lo + 1) ..< hi:
    let key = idxs[i]
    let kv = case axis
      of 0: patches[key].center.x
      of 1: patches[key].center.y
      else: patches[key].center.z
    var j = i - 1
    while j >= lo:
      let cv = case axis
        of 0: patches[idxs[j]].center.x
        of 1: patches[idxs[j]].center.y
        else: patches[idxs[j]].center.z
      if cv <= kv: break
      idxs[j + 1] = idxs[j]
      dec j
    idxs[j + 1] = key
  bvh.nodes.add(BvhNode(box: box, left: -1, right: -1, patchIdx: -1))
  let l = buildBvhRec(bvh, patches, idxs, lo, mid)
  let r = buildBvhRec(bvh, patches, idxs, mid, hi)
  bvh.nodes[nid].left = l
  bvh.nodes[nid].right = r
  nid

proc buildBvh(patches: openArray[Patch]): SimpleBvh =
  var idxs = newSeq[int32](patches.len)
  for i in 0 ..< patches.len: idxs[i] = int32(i)
  result.root = buildBvhRec(result, patches, idxs, 0, patches.len)

proc raycastBvh(bvh: SimpleBvh; patches: openArray[Patch]; orig, dir: V3; selfIdx: int32; selfCanHit: bool; tMax: FloatT): tuple[hitIdx: int32, hitT: FloatT] {.inline.} =
  var stack: array[64, int32]
  var sp = 0
  stack[sp] = bvh.root; inc sp
  let invDir = v3(
    if abs(dir.x) > FloatT(1e-12): FloatT(1) / dir.x else: FloatT(1e12),
    if abs(dir.y) > FloatT(1e-12): FloatT(1) / dir.y else: FloatT(1e12),
    if abs(dir.z) > FloatT(1e-12): FloatT(1) / dir.z else: FloatT(1e12),
  )
  var bestIdx = -1'i32
  var bestT = tMax
  while sp > 0:
    dec sp
    let nid = stack[sp]
    let nd = bvh.nodes[nid]
    if nd.patchIdx >= 0:
      if nd.patchIdx != selfIdx or selfCanHit:
        let h = intersectPatch(patches[nd.patchIdx], orig, dir, bestT)
        if h.hit:
          bestIdx = nd.patchIdx
          bestT = h.t
    else:
      let hl = intersectAabb(bvh.nodes[nd.left].box, orig, invDir, bestT)
      let hr = intersectAabb(bvh.nodes[nd.right].box, orig, invDir, bestT)
      if hl.hit and hr.hit:
        if hl.tNear < hr.tNear:
          stack[sp] = nd.right; inc sp
          stack[sp] = nd.left; inc sp
        else:
          stack[sp] = nd.left; inc sp
          stack[sp] = nd.right; inc sp
      elif hl.hit:
        stack[sp] = nd.left; inc sp
      elif hr.hit:
        stack[sp] = nd.right; inc sp
  (bestIdx, bestT)

# ---------------------------------------------------------------------------
# 3D Amanatides-Woo DDA Voxel Ray March for Heterogeneous kappa_a(x,y,z)
# Exact segment telescoping: sum_k deltaAlpha_k + exp(-tau_total) == 1
# ---------------------------------------------------------------------------
type
  VoxelMediaGrid = object
    nx, ny, nz: int
    bMin, bMax, cellSize, invCell: V3
    kappa: seq[FloatT]
    zoneId: seq[int32]

proc marchDdaBeerLambert(
  grid: VoxelMediaGrid;
  orig, dir: V3;
  tEnd: FloatT;
  zoneAbsOut: var openArray[FloatT];
  mZones: int;
  rayWeight: FloatT;
): tuple[tauTotal: FloatT, trans: FloatT, alphaSum: FloatT] {.inline.} =
  let invDir = v3(
    if abs(dir.x) > FloatT(1e-12): FloatT(1) / dir.x else: FloatT(1e12),
    if abs(dir.y) > FloatT(1e-12): FloatT(1) / dir.y else: FloatT(1e12),
    if abs(dir.z) > FloatT(1e-12): FloatT(1) / dir.z else: FloatT(1e12),
  )
  let tx1 = (grid.bMin.x - orig.x) * invDir.x
  let tx2 = (grid.bMax.x - orig.x) * invDir.x
  var t0 = max(FloatT(0), min(tx1, tx2))
  var t1 = min(tEnd, max(tx1, tx2))
  let ty1 = (grid.bMin.y - orig.y) * invDir.y
  let ty2 = (grid.bMax.y - orig.y) * invDir.y
  t0 = max(t0, min(ty1, ty2))
  t1 = min(t1, max(ty1, ty2))
  let tz1 = (grid.bMin.z - orig.z) * invDir.z
  let tz2 = (grid.bMax.z - orig.z) * invDir.z
  t0 = max(t0, min(tz1, tz2))
  t1 = min(t1, max(tz1, tz2))
  if t1 <= t0:
    return (FloatT(0), FloatT(1), FloatT(0))

  let p0 = orig + dir * t0
  var ix = clamp(int(floor((p0.x - grid.bMin.x) * grid.invCell.x)), 0, grid.nx - 1)
  var iy = clamp(int(floor((p0.y - grid.bMin.y) * grid.invCell.y)), 0, grid.ny - 1)
  var iz = clamp(int(floor((p0.z - grid.bMin.z) * grid.invCell.z)), 0, grid.nz - 1)

  let stepX = if dir.x >= FloatT(0): 1 else: -1
  let stepY = if dir.y >= FloatT(0): 1 else: -1
  let stepZ = if dir.z >= FloatT(0): 1 else: -1

  let nextBx = grid.bMin.x + FloatT(ix + (if stepX > 0: 1 else: 0)) * grid.cellSize.x
  let nextBy = grid.bMin.y + FloatT(iy + (if stepY > 0: 1 else: 0)) * grid.cellSize.y
  let nextBz = grid.bMin.z + FloatT(iz + (if stepZ > 0: 1 else: 0)) * grid.cellSize.z

  var tMaxX = if abs(dir.x) > FloatT(1e-12): t0 + (nextBx - p0.x) * invDir.x else: FloatT(1e30)
  var tMaxY = if abs(dir.y) > FloatT(1e-12): t0 + (nextBy - p0.y) * invDir.y else: FloatT(1e30)
  var tMaxZ = if abs(dir.z) > FloatT(1e-12): t0 + (nextBz - p0.z) * invDir.z else: FloatT(1e30)

  let tDeltaX = if abs(dir.x) > FloatT(1e-12): grid.cellSize.x * abs(invDir.x) else: FloatT(1e30)
  let tDeltaY = if abs(dir.y) > FloatT(1e-12): grid.cellSize.y * abs(invDir.y) else: FloatT(1e30)
  let tDeltaZ = if abs(dir.z) > FloatT(1e-12): grid.cellSize.z * abs(invDir.z) else: FloatT(1e30)

  var tCur = t0
  var tauCum = FloatT(0)
  var alphaSum = FloatT(0)

  while tCur < t1:
    let tNext = min(t1, min(tMaxX, min(tMaxY, tMaxZ)))
    let ds = tNext - tCur
    if ds > FloatT(0):
      let cIdx = (iz * grid.ny + iy) * grid.nx + ix
      let kap = grid.kappa[cIdx]
      if kap > FloatT(0):
        let dTau = kap * ds
        let segAbs = exp(-tauCum) * absorptanceSafe(dTau)
        let zid = int(grid.zoneId[cIdx])
        if zid >= 0 and zid < mZones:
          zoneAbsOut[zid] += rayWeight * segAbs
        alphaSum += segAbs
        tauCum += dTau
    tCur = tNext
    if tCur >= t1: break
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      ix += stepX
      tMaxX += tDeltaX
      if ix < 0 or ix >= grid.nx: break
    elif tMaxY <= tMaxZ:
      iy += stepY
      tMaxY += tDeltaY
      if iy < 0 or iy >= grid.ny: break
    else:
      iz += stepZ
      tMaxZ += tDeltaZ
      if iz < 0 or iz >= grid.nz: break

  (tauCum, exp(-tauCum), alphaSum)

# ---------------------------------------------------------------------------
# SplitMix64 & Roberts R4 Helpers
# ---------------------------------------------------------------------------
func splitMix64(state: var uint64): uint64 {.inline.} =
  state += 0x9e3779b97f4a7c15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func u64ToUnit(x: uint64): float64 {.inline.} =
  float64(x shr 11) * (1.0 / 9007199254740992.0)

func frac1(x: float64): float64 {.inline.} = x - floor(x)

# ---------------------------------------------------------------------------
# Monolithic SPD Thermal PCG Solver (Walls + Participating Fluid Zones + Ambient)
# ---------------------------------------------------------------------------
type
  RadEdge = object
    u, v: int32
    wRad: FloatT

  ThermalPcgScratch = object
    tStar, b, diag, dtVec, r, z, p, ap: seq[FloatT]
    edgeDtG: seq[FloatT]

proc ensurePcgScratch(sc: var ThermalPcgScratch; nDofs, nEdges: int) =
  if sc.tStar.len < nDofs:
    sc.tStar.setLen(nDofs); sc.b.setLen(nDofs); sc.diag.setLen(nDofs)
    sc.dtVec.setLen(nDofs); sc.r.setLen(nDofs); sc.z.setLen(nDofs)
    sc.p.setLen(nDofs); sc.ap.setLen(nDofs)
  if sc.edgeDtG.len < nEdges:
    sc.edgeDtG.setLen(nEdges)

proc solveMonolithicRadPcgZeroAlloc(
  temps: var openArray[FloatT];
  caps: openArray[FloatT];
  wAmb: openArray[FloatT];
  tAmb: FloatT;
  edges: openArray[RadEdge];
  dt: FloatT;
  maxPicard: int;
  maxPcgIters: int;
  sc: var ThermalPcgScratch;
): tuple[picardIters: int, totalPcgIters: int, sGen: float64] =
  let n = temps.len
  let ne = edges.len
  let sigma = FloatT(SigmaSB)
  let rTol = when FloatT is float32: FloatT(1e-6) else: FloatT(1e-12)
  let picTol = when FloatT is float32: FloatT(1e-5) else: FloatT(1e-11)

  for i in 0 ..< n: sc.tStar[i] = temps[i]
  var totalPcg = 0
  var picUsed = 0

  for pic in 0 ..< maxPicard:
    inc picUsed
    for i in 0 ..< n:
      if caps[i] > FloatT(0):
        let ti = sc.tStar[i]
        var d = caps[i]
        var bi = -caps[i] * (ti - temps[i])
        if wAmb[i] > FloatT(0):
          let flux = dt * sigma * wAmb[i] * diffT4Factored(ti, tAmb)
          let tMax = max(ti, tAmb)
          d += dt * FloatT(4) * sigma * wAmb[i] * tMax * tMax * tMax
          bi -= flux
        sc.diag[i] = d
        sc.b[i] = bi
      else:
        sc.diag[i] = FloatT(1)
        sc.b[i] = FloatT(0)

    for ei in 0 ..< ne:
      let e = edges[ei]
      let u = int(e.u); let v = int(e.v)
      let tu = sc.tStar[u]; let tv = sc.tStar[v]
      let flux = dt * sigma * e.wRad * diffT4Factored(tu, tv)
      let tMax = max(tu, tv)
      let dtGr = dt * FloatT(4) * sigma * e.wRad * tMax * tMax * tMax
      sc.edgeDtG[ei] = dtGr
      if caps[u] > FloatT(0) and caps[v] > FloatT(0):
        sc.diag[u] += dtGr; sc.diag[v] += dtGr
        sc.b[u] -= flux; sc.b[v] += flux
      elif caps[u] > FloatT(0):
        sc.diag[u] += dtGr; sc.b[u] -= flux
      elif caps[v] > FloatT(0):
        sc.diag[v] += dtGr; sc.b[v] += flux

    var bNorm2 = FloatT(0)
    var rz = FloatT(0)
    for i in 0 ..< n:
      sc.dtVec[i] = FloatT(0)
      sc.r[i] = sc.b[i]
      bNorm2 += sc.b[i] * sc.b[i]
      let zi = if sc.diag[i] > FloatT(0): sc.r[i] / sc.diag[i] else: FloatT(0)
      sc.z[i] = zi
      sc.p[i] = zi
      rz += sc.r[i] * zi

    let tol2 = rTol * rTol * max(bNorm2, FloatT(1e-30))
    if bNorm2 > tol2:
      for it in 0 ..< maxPcgIters:
        inc totalPcg
        for i in 0 ..< n: sc.ap[i] = sc.diag[i] * sc.p[i]
        for ei in 0 ..< ne:
          let e = edges[ei]
          let u = int(e.u); let v = int(e.v)
          if caps[u] > FloatT(0) and caps[v] > FloatT(0):
            let dtGr = sc.edgeDtG[ei]
            sc.ap[u] -= dtGr * sc.p[v]
            sc.ap[v] -= dtGr * sc.p[u]
        var pAp = FloatT(0)
        for i in 0 ..< n: pAp += sc.p[i] * sc.ap[i]
        if pAp <= FloatT(1e-30): break
        let alpha = rz / pAp
        var r2 = FloatT(0)
        var rzNew = FloatT(0)
        for i in 0 ..< n:
          sc.dtVec[i] += alpha * sc.p[i]
          sc.r[i] -= alpha * sc.ap[i]
          r2 += sc.r[i] * sc.r[i]
          let zi = if sc.diag[i] > FloatT(0): sc.r[i] / sc.diag[i] else: FloatT(0)
          sc.z[i] = zi
          rzNew += sc.r[i] * zi
        if r2 <= tol2: break
        let beta = rzNew / rz
        rz = rzNew
        for i in 0 ..< n:
          sc.p[i] = sc.z[i] + beta * sc.p[i]

    var maxStep = FloatT(0)
    for i in 0 ..< n:
      if caps[i] > FloatT(0):
        let nextT = max(FloatT(1), sc.tStar[i] + sc.dtVec[i])
        maxStep = max(maxStep, abs(nextT - sc.tStar[i]))
        sc.tStar[i] = nextT
    if maxStep <= picTol:
      break

  var sGen = 0.0
  for ei in 0 ..< ne:
    let e = edges[ei]
    let tu = float64(sc.tStar[e.u]); let tv = float64(sc.tStar[e.v])
    let q = float64(dt) * SigmaSB * float64(e.wRad) * diffT4Factored(tu, tv)
    sGen += q * (1.0 / tv - 1.0 / tu)
  for i in 0 ..< n:
    if wAmb[i] > FloatT(0):
      let ti = float64(sc.tStar[i]); let ta = float64(tAmb)
      let q = float64(dt) * SigmaSB * float64(wAmb[i]) * diffT4Factored(ti, ta)
      sGen += q * (1.0 / ta - 1.0 / ti)

  for i in 0 ..< n:
    if caps[i] > FloatT(0): temps[i] = sc.tStar[i]
  (picUsed, totalPcg, sGen)

# ===========================================================================
# TEST A: Parallel Gray Plates + Isothermal Gray Medium & Radiative Equilibrium
# ===========================================================================
proc runTestA() =
  echo fmt"=== TEST A: Parallel Gray Plates + Participating Gray Medium ({PrecisionName}) ==="
  let taus = [0.0'f64, 1e-4, 0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0]
  let eps1 = 0.8'f64; let eps2 = 0.8'f64
  let t1 = 1000.0'f64; let t2 = 500.0'f64
  let eb1 = SigmaSB * pow(t1, 4.0); let eb2 = SigmaSB * pow(t2, 4.0)
  var sc: HottelScratch
  var outSS, outSG, outGG, outSA, outGA: seq[FloatT]

  echo "  tau_L    | 2*E3(tau)  | Psi_1Zone  | Psi_P1_Ana | Psi_P1_20z | RelErr(20z vs P1) | RowCloseErr"
  for tauL in taus:
    let tauH = 2.0 * evalE3(tauL)
    let alphaG = 1.0 - tauH
    let areas = [FloatT(1), FloatT(1)]
    let eps = [FloatT(eps1), FloatT(eps2)]
    let sTau = [FloatT(0), FloatT(tauH), FloatT(tauH), FloatT(0)]
    let sSg = [FloatT(alphaG), FloatT(alphaG)]
    let sAmb = [FloatT(0), FloatT(0)]
    doAssert buildHottelGebhartZeroAlloc(areas, eps, sTau, sSg, sAmb, 2, 1, outSS, outSG, outGG, outSA, outGA, sc)

    let rowSum0 = float64(outSS[0]) + float64(outSS[1]) + float64(outSG[0]) + float64(outSA[0])
    let rowClosureErr = abs(rowSum0 - eps1 * 1.0)

    let sg0 = float64(outSG[0]); let sg1 = float64(outSG[1])
    let egEq = if sg0 + sg1 > 1e-30: (sg0 * eb1 + sg1 * eb2) / (sg0 + sg1) else: 0.5 * (eb1 + eb2)
    let q1 = float64(outSS[1]) * (eb1 - eb2) + sg0 * (eb1 - egEq)
    let psi1Zone = q1 / (eb1 - eb2)

    let psiP1Ana = 1.0 / (1.0 / eps1 + 1.0 / eps2 - 1.0 + 0.75 * tauL)

    const M = 20
    var psiP1Num = psiP1Ana
    if tauL > 0.0:
      let dTau = tauL / float64(M)
      var temps = newSeq[FloatT](M + 2)
      var caps = newSeq[FloatT](M + 2)
      var wAmb = newSeq[FloatT](M + 2)
      temps[0] = FloatT(t1); temps[M + 1] = FloatT(t2)
      caps[0] = FloatT(0); caps[M + 1] = FloatT(0)
      for k in 1 .. M:
        temps[k] = FloatT(0.5 * (t1 + t2))
        caps[k] = FloatT(1e-3)
      var edges: seq[RadEdge]
      edges.add(RadEdge(u: 0, v: 1, wRad: FloatT(1.0 / ((1.0 / eps1 - 0.5) + 0.375 * dTau))))
      for k in 1 ..< M:
        edges.add(RadEdge(u: int32(k), v: int32(k + 1), wRad: FloatT(1.0 / (0.75 * dTau))))
      edges.add(RadEdge(u: int32(M), v: int32(M + 1), wRad: FloatT(1.0 / ((1.0 / eps2 - 0.5) + 0.375 * dTau))))
      var psc: ThermalPcgScratch
      ensurePcgScratch(psc, M + 2, edges.len)
      discard solveMonolithicRadPcgZeroAlloc(temps, caps, wAmb, FloatT(300), edges, FloatT(1e4), 60, 100, psc)
      let qWall0 = float64(edges[0].wRad) * SigmaSB * diffT4Factored(float64(temps[0]), float64(temps[1]))
      psiP1Num = qWall0 / (eb1 - eb2)

    let relErrP1 = abs(psiP1Num - psiP1Ana) / psiP1Ana
    echo fmt"  {tauL:8.4f} | {tauH:10.6f} | {psi1Zone:10.6f} | {psiP1Ana:10.6f} | {psiP1Num:10.6f} | {relErrP1:17.3e} | {rowClosureErr:10.3e}"
    hashF64(psi1Zone); hashF64(psiP1Num)

  # Asymmetric emissivity radiative equilibrium check (eps1=0.9, eps2=0.3, optically thin tau_L=1e-4)
  let tauThin = 1e-4'f64
  let tauHThin = 2.0 * evalE3(tauThin)
  let aThin = 1.0 - tauHThin
  doAssert buildHottelGebhartZeroAlloc(
    [FloatT(1), FloatT(1)], [FloatT(0.9), FloatT(0.3)],
    [FloatT(0), FloatT(tauHThin), FloatT(tauHThin), FloatT(0)],
    [FloatT(aThin), FloatT(aThin)], [FloatT(0), FloatT(0)],
    2, 1, outSS, outSG, outGG, outSA, outGA, sc
  )
  let tg4Num = (float64(outSG[0]) * pow(t1, 4.0) + float64(outSG[1]) * pow(t2, 4.0)) /
               (float64(outSG[0]) + float64(outSG[1]))
  # Exact gray-plate optically-thin radiative equilibrium with inter-wall reflections:
  # T_g^4 = [eps1*(2-eps2)*T1^4 + eps2*(2-eps1)*T2^4] / [eps1*(2-eps2) + eps2*(2-eps1)]
  let w1Exact = 0.9 * (2.0 - 0.3); let w2Exact = 0.3 * (2.0 - 0.9)
  let tg4Exact = (w1Exact * pow(t1, 4.0) + w2Exact * pow(t2, 4.0)) / (w1Exact + w2Exact)
  let tg4Naive = (0.9 * pow(t1, 4.0) + 0.3 * pow(t2, 4.0)) / (0.9 + 0.3)
  let tgNum = pow(tg4Num, 0.25); let tgExact = pow(tg4Exact, 0.25); let tgNaive = pow(tg4Naive, 0.25)
  echo fmt"  Asym OptThin (eps=0.9,0.3, tau=1e-4): T_g={tgNum:.6f} K vs exactGray={tgExact:.6f} K (relErr={abs(tgNum - tgExact)/tgExact:.3e}; noRefl={tgNaive:.3f} K)"
  hashF64(tgNum)

# ===========================================================================
# TEST B: expm1 Cancellation Trap at Tiny Optical Depths
# ===========================================================================
proc runTestB() =
  echo fmt"=== TEST B: Beer-Lambert Cancellation Trap ({PrecisionName}) ==="
  let taus = [1e-2'f64, 1e-4, 1e-6, 1e-8]
  for tau64 in taus:
    let exact = -float64(cExpm1(cdouble(-tau64)))
    let tauT = FloatT(tau64)
    let naive = FloatT(1) - exp(-tauT)
    let safe = absorptanceSafe(tauT)
    let errNaive = abs(float64(naive) - exact) / exact
    let errSafe = abs(float64(safe) - exact) / exact
    echo fmt"  tau={tau64:8.1e} | exact={exact:13.6e} | naiveErr={errNaive:9.2e} | safeErr={errSafe:9.2e}"
    hashT(safe)

# ===========================================================================
# TEST C: 3D 4D-QMC BVH Ray Beer-Lambert Integration
# ===========================================================================
proc makeUnitCubePatches(eps: FloatT): seq[Patch] =
  let h = FloatT(0.5)
  result = @[
    Patch(kind: pkQuad, center: v3(0, 0, -h), normal: v3(0, 0, 1), uAxis: v3(1, 0, 0), vAxis: v3(0, 1, 0), hx: h, hy: h, area: 1, eps: eps),
    Patch(kind: pkQuad, center: v3(0, 0, h),  normal: v3(0, 0, -1), uAxis: v3(1, 0, 0), vAxis: v3(0, -1, 0), hx: h, hy: h, area: 1, eps: eps),
    Patch(kind: pkQuad, center: v3(-h, 0, 0), normal: v3(1, 0, 0), uAxis: v3(0, 1, 0), vAxis: v3(0, 0, 1), hx: h, hy: h, area: 1, eps: eps),
    Patch(kind: pkQuad, center: v3(h, 0, 0),  normal: v3(-1, 0, 0), uAxis: v3(0, -1, 0), vAxis: v3(0, 0, 1), hx: h, hy: h, area: 1, eps: eps),
    Patch(kind: pkQuad, center: v3(0, -h, 0), normal: v3(0, 1, 0), uAxis: v3(0, 0, 1), vAxis: v3(1, 0, 0), hx: h, hy: h, area: 1, eps: eps),
    Patch(kind: pkQuad, center: v3(0, h, 0),  normal: v3(0, -1, 0), uAxis: v3(0, 0, -1), vAxis: v3(1, 0, 0), hx: h, hy: h, area: 1, eps: eps),
  ]

proc traceParticipatingUniform(
  patches: openArray[Patch];
  bvh: SimpleBvh;
  kappa: FloatT;
  nRays: int;
  rawSTau: var seq[FloatT];
  rawSSg: var seq[FloatT];
  rawSAmb: var seq[FloatT];
) =
  let n = patches.len
  rawSTau.setLen(n * n); rawSSg.setLen(n); rawSAmb.setLen(n)
  for k in 0 ..< n * n: rawSTau[k] = FloatT(0)
  for k in 0 ..< n: rawSSg[k] = FloatT(0); rawSAmb[k] = FloatT(0)
  let invN = FloatT(1) / FloatT(nRays)
  let epsOrg = when FloatT is float32: FloatT(1e-4) else: FloatT(1e-7)

  for i in 0 ..< n:
    let pi = patches[i]
    let selfCanHit = pi.kind == pkSphere and pi.inward
    var seed = uint64(i + 1) * 0x517cc1b727220a95'u64
    let sh0 = u64ToUnit(splitMix64(seed))
    let sh1 = u64ToUnit(splitMix64(seed))
    let sh2 = u64ToUnit(splitMix64(seed))
    let sh3 = u64ToUnit(splitMix64(seed))
    let wRay = pi.area * invN
    for r in 0 ..< nRays:
      let kf = float64(r + 1)
      let u0 = frac1(sh0 + kf * R4Alpha0)
      let u1 = frac1(sh1 + kf * R4Alpha1)
      let u2 = frac1(sh2 + kf * R4Alpha2)
      let u3 = frac1(sh3 + kf * R4Alpha3)
      var orig, nrm: V3
      case pi.kind
      of pkQuad:
        let lx = FloatT((2.0 * u0 - 1.0) * float64(pi.hx))
        let ly = FloatT((2.0 * u1 - 1.0) * float64(pi.hy))
        orig = pi.center + pi.uAxis * lx + pi.vAxis * ly
        nrm = pi.normal
      of pkSphere:
        let z = 1.0 - 2.0 * u0
        let rr = sqrt(max(0.0, 1.0 - z * z))
        let phi = 2.0 * PI * u1
        let dUnit = v3(FloatT(rr * cos(phi)), FloatT(rr * sin(phi)), FloatT(z))
        orig = pi.center + dUnit * pi.radius
        nrm = if pi.inward: dUnit * FloatT(-1) else: dUnit
      let rad = sqrt(max(0.0, u2))
      let ang = 2.0 * PI * u3
      let (t1, t2) = duffOnb(nrm)
      let dir = norm(t1 * FloatT(rad * cos(ang)) + t2 * FloatT(rad * sin(ang)) + nrm * FloatT(sqrt(max(0.0, 1.0 - u2))))
      let rayOrig = orig + nrm * epsOrg
      let hit = raycastBvh(bvh, patches, rayOrig, dir, int32(i), selfCanHit, FloatT(1e6))
      if hit.hitIdx >= 0:
        let tau = kappa * hit.hitT
        let trans = exp(-tau)
        let alpha = absorptanceSafe(tau)
        rawSTau[i * n + int(hit.hitIdx)] += wRay * trans
        rawSSg[i] += wRay * alpha
      else:
        rawSAmb[i] += wRay

proc runTestC() =
  echo fmt"=== TEST C: 3D 4D-QMC BVH Ray Beer-Lambert Integration ({PrecisionName}) ==="
  const nRays = 4096

  let cubePatches = makeUnitCubePatches(FloatT(0.8))
  let cubeBvh = buildBvh(cubePatches)
  var rawSTau, rawSSg, rawSAmb, symSTau, symSSg, symSAmb: seq[FloatT]
  var areas = newSeq[FloatT](6)
  for i in 0 ..< 6: areas[i] = cubePatches[i].area

  for kap64 in [0.0'f64, 0.1, 1.0, 5.0]:
    traceParticipatingUniform(cubePatches, cubeBvh, FloatT(kap64), nRays, rawSTau, rawSSg, rawSAmb)
    projectParticipatingClosure(areas, rawSTau, rawSSg, rawSAmb, 6, 1, true, symSTau, symSSg, symSAmb)
    var maxRecip = 0.0
    var maxClose = 0.0
    var avgAlpha = 0.0
    for i in 0 ..< 6:
      var rs = float64(symSSg[i])
      avgAlpha += float64(symSSg[i]) / 6.0
      for j in 0 ..< 6:
        maxRecip = max(maxRecip, abs(float64(symSTau[i * 6 + j]) - float64(symSTau[j * 6 + i])))
        rs += float64(symSTau[i * 6 + j])
      maxClose = max(maxClose, abs(rs - float64(areas[i])))
    let lmEff = if kap64 > 0.0 and avgAlpha < 1.0: -ln(1.0 - avgAlpha) / kap64 else: 0.0
    echo fmt"  C1 Cube kap={kap64:4.1f} | avgAlpha={avgAlpha:8.5f} | L_m_eff={lmEff:7.4f} (3.6V/A=0.6000, 4V/A=0.6667) | recip={maxRecip:.2e} | close={maxClose:.2e}"
    hashF64(avgAlpha)

  let r1 = FloatT(0.5); let r2 = FloatT(1.0)
  let sphPatches = @[
    Patch(kind: pkSphere, center: v3(0, 0, 0), radius: r1, area: FloatT(4.0 * PI) * r1 * r1, eps: FloatT(0.9), inward: false),
    Patch(kind: pkSphere, center: v3(0, 0, 0), radius: r2, area: FloatT(4.0 * PI) * r2 * r2, eps: FloatT(0.8), inward: true),
  ]
  let sphBvh = buildBvh(sphPatches)
  let sphAreas = [sphPatches[0].area, sphPatches[1].area]
  traceParticipatingUniform(sphPatches, sphBvh, FloatT(1.0), nRays, rawSTau, rawSSg, rawSAmb)
  projectParticipatingClosure(sphAreas, rawSTau, rawSSg, rawSAmb, 2, 1, true, symSTau, symSSg, symSAmb)
  let f12Tau = float64(symSTau[1]) / float64(sphAreas[0])
  let f21Tau = float64(symSTau[2]) / float64(sphAreas[1])
  let sphRecip = abs(float64(symSTau[1]) - float64(symSTau[2]))
  let sphClose0 = abs(float64(symSTau[0]) + float64(symSTau[1]) + float64(symSSg[0]) - float64(sphAreas[0]))
  let sphClose1 = abs(float64(symSTau[2]) + float64(symSTau[3]) + float64(symSSg[1]) - float64(sphAreas[1]))
  echo fmt"  C2 Spheres (R1=0.5,R2=1.0,kap=1.0): F12*tau={f12Tau:.5f}, F21*tau={f21Tau:.5f} (ratio={f12Tau/f21Tau:.5f} vs 4.00000), recip={sphRecip:.2e}, close={max(sphClose0,sphClose1):.2e}"
  hashF64(f12Tau)

  var bafPatches = makeUnitCubePatches(FloatT(0.8))
  bafPatches.add(Patch(kind: pkQuad, center: v3(0, 0, 0), normal: v3(0, 0, -1), uAxis: v3(1, 0, 0), vAxis: v3(0, -1, 0), hx: FloatT(0.35), hy: FloatT(0.35), area: FloatT(0.49), eps: FloatT(0.1)))
  bafPatches.add(Patch(kind: pkQuad, center: v3(0, 0, 0), normal: v3(0, 0, 1), uAxis: v3(1, 0, 0), vAxis: v3(0, 1, 0), hx: FloatT(0.35), hy: FloatT(0.35), area: FloatT(0.49), eps: FloatT(0.1)))
  let bafBvh = buildBvh(bafPatches)
  let nb = bafPatches.len
  const mZones = 2
  var grid = VoxelMediaGrid(
    nx: 4, ny: 4, nz: 4,
    bMin: v3(FloatT(-0.5), FloatT(-0.5), FloatT(-0.5)),
    bMax: v3(FloatT(0.5), FloatT(0.5), FloatT(0.5)),
    cellSize: v3(FloatT(0.25), FloatT(0.25), FloatT(0.25)),
    invCell: v3(FloatT(4), FloatT(4), FloatT(4)),
    kappa: newSeq[FloatT](64),
    zoneId: newSeq[int32](64),
  )
  for iz in 0 ..< 4:
    for iy in 0 ..< 4:
      for ix in 0 ..< 4:
        let idx = (iz * 4 + iy) * 4 + ix
        if iz < 2:
          grid.kappa[idx] = FloatT(2.5)
          grid.zoneId[idx] = 0
        else:
          grid.kappa[idx] = FloatT(0.4)
          grid.zoneId[idx] = 1

  var rawST = newSeq[FloatT](nb * nb)
  var rawSG = newSeq[FloatT](nb * mZones)
  var rawSA = newSeq[FloatT](nb)
  var bAreas = newSeq[FloatT](nb)
  for i in 0 ..< nb: bAreas[i] = bafPatches[i].area

  var maxTeleErr = 0.0
  let t0 = getMonoTime()
  let invN = FloatT(1) / FloatT(nRays)
  let epsOrg = when FloatT is float32: FloatT(1e-4) else: FloatT(1e-7)
  for i in 0 ..< nb:
    let pi = bafPatches[i]
    var seed = uint64(i + 1) * 0x517cc1b727220a95'u64
    let sh0 = u64ToUnit(splitMix64(seed))
    let sh1 = u64ToUnit(splitMix64(seed))
    let sh2 = u64ToUnit(splitMix64(seed))
    let sh3 = u64ToUnit(splitMix64(seed))
    let wRay = pi.area * invN
    var rowZoneBuf: array[2, FloatT]
    for r in 0 ..< nRays:
      let kf = float64(r + 1)
      let u0 = frac1(sh0 + kf * R4Alpha0)
      let u1 = frac1(sh1 + kf * R4Alpha1)
      let u2 = frac1(sh2 + kf * R4Alpha2)
      let u3 = frac1(sh3 + kf * R4Alpha3)
      let lx = FloatT((2.0 * u0 - 1.0) * float64(pi.hx))
      let ly = FloatT((2.0 * u1 - 1.0) * float64(pi.hy))
      let orig = pi.center + pi.uAxis * lx + pi.vAxis * ly
      let nrm = pi.normal
      let rad = sqrt(max(0.0, u2))
      let ang = 2.0 * PI * u3
      let (t1, t2) = duffOnb(nrm)
      let dir = norm(t1 * FloatT(rad * cos(ang)) + t2 * FloatT(rad * sin(ang)) + nrm * FloatT(sqrt(max(0.0, 1.0 - u2))))
      let rayOrig = orig + nrm * epsOrg
      let hit = raycastBvh(bafBvh, bafPatches, rayOrig, dir, int32(i), false, FloatT(1e6))
      if hit.hitIdx >= 0:
        rowZoneBuf[0] = FloatT(0); rowZoneBuf[1] = FloatT(0)
        let res = marchDdaBeerLambert(grid, rayOrig, dir, hit.hitT, rowZoneBuf, mZones, wRay)
        maxTeleErr = max(maxTeleErr, abs(float64(res.alphaSum) + float64(res.trans) - 1.0))
        rawST[i * nb + int(hit.hitIdx)] += wRay * res.trans
        rawSG[i * mZones + 0] += rowZoneBuf[0]
        rawSG[i * mZones + 1] += rowZoneBuf[1]
      else:
        rawSA[i] += wRay
  let elapsedUs = inMicroseconds(getMonoTime() - t0)
  let totalRays = nb * nRays
  let mRaysPerSec = float64(totalRays) / max(1.0, float64(elapsedUs))

  var projST, projSG, projSA: seq[FloatT]
  projectParticipatingClosure(bAreas, rawST, rawSG, rawSA, nb, mZones, true, projST, projSG, projSA)
  var bRecip = 0.0; var bClose = 0.0
  for i in 0 ..< nb:
    var rs = float64(projSG[i * 2 + 0]) + float64(projSG[i * 2 + 1])
    for j in 0 ..< nb:
      bRecip = max(bRecip, abs(float64(projST[i * nb + j]) - float64(projST[j * nb + i])))
      rs += float64(projST[i * nb + j])
    bClose = max(bClose, abs(rs - float64(bAreas[i])))

  echo fmt"  C3 Baffle+4x4x4 DDA ({totalRays} rays): teleErr={maxTeleErr:.2e} | recip={bRecip:.2e} | close={bClose:.2e} | {mRaysPerSec:.2f} Mrays/s"
  echo fmt"     Bottom wall (z=-0.5) -> Zone0(dense)={projSG[0]:.4f}, Zone1(light)={projSG[1]:.4f}; Top wall (z=+0.5) -> Zone0={projSG[2]:.4f}, Zone1={projSG[3]:.4f}"
  hashT(projSG[0]); hashT(projSG[1]); hashT(projSG[2]); hashT(projSG[3])

# ===========================================================================
# TEST D: Coupled Transient Inside Monolithic SPD Thermal PCG
# ===========================================================================
proc runTestD() =
  echo fmt"=== TEST D: Monolithic SPD Thermal PCG (Walls + Multi-Scale Fluid Zones) ({PrecisionName}) ==="
  let cubePatches = makeUnitCubePatches(FloatT(0.85))
  let cubeBvh = buildBvh(cubePatches)
  var rawST, rawSG, rawSA, symST, symSG, symSA: seq[FloatT]
  var areas = newSeq[FloatT](6)
  var eps = newSeq[FloatT](6)
  for i in 0 ..< 6: areas[i] = cubePatches[i].area; eps[i] = cubePatches[i].eps

  const mZones = 2
  var grid = VoxelMediaGrid(
    nx: 4, ny: 4, nz: 4,
    bMin: v3(FloatT(-0.5), FloatT(-0.5), FloatT(-0.5)),
    bMax: v3(FloatT(0.5), FloatT(0.5), FloatT(0.5)),
    cellSize: v3(FloatT(0.25), FloatT(0.25), FloatT(0.25)),
    invCell: v3(FloatT(4), FloatT(4), FloatT(4)),
    kappa: newSeq[FloatT](64),
    zoneId: newSeq[int32](64),
  )
  for iz in 0 ..< 4:
    for iy in 0 ..< 4:
      for ix in 0 ..< 4:
        let idx = (iz * 4 + iy) * 4 + ix
        grid.kappa[idx] = if iz < 2: FloatT(2.0) else: FloatT(0.5)
        grid.zoneId[idx] = if iz < 2: 0'i32 else: 1'i32

  rawST.setLen(36); rawSG.setLen(12); rawSA.setLen(6)
  const nRays = 2048
  let invN = FloatT(1) / FloatT(nRays)
  let epsOrg = when FloatT is float32: FloatT(1e-4) else: FloatT(1e-7)
  for i in 0 ..< 6:
    let pi = cubePatches[i]
    var seed = uint64(i + 1) * 0x517cc1b727220a95'u64
    let sh0 = u64ToUnit(splitMix64(seed)); let sh1 = u64ToUnit(splitMix64(seed))
    let sh2 = u64ToUnit(splitMix64(seed)); let sh3 = u64ToUnit(splitMix64(seed))
    let wRay = pi.area * invN
    var zb: array[2, FloatT]
    for r in 0 ..< nRays:
      let kf = float64(r + 1)
      let u0 = frac1(sh0 + kf * R4Alpha0); let u1 = frac1(sh1 + kf * R4Alpha1)
      let u2 = frac1(sh2 + kf * R4Alpha2); let u3 = frac1(sh3 + kf * R4Alpha3)
      let lx = FloatT((2.0 * u0 - 1.0) * float64(pi.hx))
      let ly = FloatT((2.0 * u1 - 1.0) * float64(pi.hy))
      let orig = pi.center + pi.uAxis * lx + pi.vAxis * ly
      let nrm = pi.normal
      let rad = sqrt(max(0.0, u2)); let ang = 2.0 * PI * u3
      let (t1, t2) = duffOnb(nrm)
      let dir = norm(t1 * FloatT(rad * cos(ang)) + t2 * FloatT(rad * sin(ang)) + nrm * FloatT(sqrt(max(0.0, 1.0 - u2))))
      let rayOrig = orig + nrm * epsOrg
      let hit = raycastBvh(cubeBvh, cubePatches, rayOrig, dir, int32(i), false, FloatT(1e6))
      if hit.hitIdx >= 0:
        zb[0] = FloatT(0); zb[1] = FloatT(0)
        let res = marchDdaBeerLambert(grid, rayOrig, dir, hit.hitT, zb, mZones, wRay)
        rawST[i * 6 + int(hit.hitIdx)] += wRay * res.trans
        rawSG[i * 2 + 0] += zb[0]; rawSG[i * 2 + 1] += zb[1]

  projectParticipatingClosure(areas, rawST, rawSG, rawSA, 6, 2, true, symST, symSG, symSA)

  var hSc: HottelScratch
  var outSS, outSG, outGG, outSA, outGA: seq[FloatT]
  doAssert buildHottelGebhartZeroAlloc(areas, eps, symST, symSG, symSA, 6, 2, outSS, outSG, outGG, outSA, outGA, hSc)

  var edges: seq[RadEdge]
  for i in 0 ..< 6:
    for j in (i + 1) ..< 6:
      if outSS[i * 6 + j] > FloatT(0):
        edges.add(RadEdge(u: int32(i), v: int32(j), wRad: outSS[i * 6 + j]))
  for i in 0 ..< 6:
    for g in 0 ..< 2:
      if outSG[i * 2 + g] > FloatT(0):
        edges.add(RadEdge(u: int32(i), v: int32(6 + g), wRad: outSG[i * 2 + g]))
  let wGGTotal = outGG[1] + FloatT(4.0 / (3.0 * 1.25 * 0.5))
  edges.add(RadEdge(u: 6, v: 7, wRad: wGGTotal))

  var temps = [FloatT(1200), FloatT(400), FloatT(700), FloatT(700), FloatT(700), FloatT(700), FloatT(350), FloatT(350)]
  let caps  = [FloatT(5000), FloatT(5000), FloatT(2000), FloatT(2000), FloatT(2000), FloatT(2000), FloatT(0.5), FloatT(0.5)]
  let wAmb  = [FloatT(0), FloatT(0), FloatT(0), FloatT(0), FloatT(0), FloatT(0), FloatT(0), FloatT(0)]

  var e0 = 0.0
  for i in 0 ..< 8: e0 += float64(caps[i]) * float64(temps[i])

  var pSc: ThermalPcgScratch
  ensurePcgScratch(pSc, 8, edges.len)

  var totPic = 0; var totPcg = 0; var minSGen = 1e30; var totSGen = 0.0
  let r0 = solveMonolithicRadPcgZeroAlloc(temps, caps, wAmb, FloatT(300), edges, FloatT(0.5), 48, 80, pSc)
  totPic += r0.picardIters; totPcg += r0.totalPcgIters; minSGen = min(minSGen, r0.sGen); totSGen += r0.sGen

  when defined(nimAllocStats):
    let stBefore = getAllocStats()
  let ts0 = getMonoTime()
  const nSteps = 100
  for step in 0 ..< nSteps:
    let r = solveMonolithicRadPcgZeroAlloc(temps, caps, wAmb, FloatT(300), edges, FloatT(0.5), 48, 80, pSc)
    totPic += r.picardIters
    totPcg += r.totalPcgIters
    minSGen = min(minSGen, r.sGen)
    totSGen += r.sGen
  let stepUs = float64(inMicroseconds(getMonoTime() - ts0)) / float64(nSteps)
  when defined(nimAllocStats):
    let stAfter = getAllocStats()
    let dStats = $(stAfter - stBefore)
    echo fmt"  AllocStats (100 steady-state steps): {dStats}"

  var e1 = 0.0
  for i in 0 ..< 8: e1 += float64(caps[i]) * float64(temps[i])
  let relFirstLaw = abs(e1 - e0) / abs(e0)
  echo fmt"  Closed 101 steps (C_g/C_w=1e-4): T_w0={temps[0]:.2f} K, T_w1={temps[1]:.2f} K, T_g0={temps[6]:.2f} K, T_g1={temps[7]:.2f} K"
  echo fmt"  relFirstLaw={relFirstLaw:.3e} | minSGen={minSGen:.3e} | totSGen={totSGen:.3e} | avgPic={float64(totPic)/101.0:.2f} | avgPcg={float64(totPcg)/101.0:.2f} | {stepUs:.2f} us/step"
  for i in 0 ..< 8: hashT(temps[i])

when isMainModule:
  runTestA()
  runTestB()
  runTestC()
  runTestD()
  echo fmt"=== DETERMINISM HASH ({PrecisionName}): 0x{gHash:016x} ==="
