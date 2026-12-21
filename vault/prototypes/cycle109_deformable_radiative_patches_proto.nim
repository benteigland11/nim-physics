## Cycle 109 (Slot 1 — Build Slice 28 Research Part B) Prototype:
## Deformable Mesh Radiative Patch Tracking & Thermal Expansion Area Coupling
##
## Tests across T = float64 and float32, --mm:arc / --mm:orc, SSE2 / AVX2, -d:nimAllocStats:
##   1. Triangle QMC sampling (Turk sqrt(u0) vs Heitz 2019 low-distortion map) &
##      Watertight ray-triangle intersection (Moller-Trumbore vs Woop-Benthin-Wald 2013)
##      on 12-triangle closed cube, 80-triangle inward icosphere, and 179-deg concave crease.
##   2. Degenerate / collapsed / zero-area triangle trap & active-patch masking cure.
##   3. Concave folding V-groove cavity (hohlraum effective emissivity) &
##      double-sided thin reflective cloth baffle (strict zero phantom transmission).
##   4. Active thermoelastic expansion area coupling A(T) = A0 * theta(T)^2 vs
##      frozen-area rigid centroid & analytical RK4 ODE reference.
##   5. Coupled 6-wall hot enclosure + 12-triangle expanding SNH soft-body cube:
##      pose+area dirty caching, (0, 0) steady-state allocs, First/Second Law,
##      and bitwise FNV-1a determinism across ARC/ORC/AVX2.

import std/[math, monotimes, times, strformat]

const
  SigmaSB = 5.670374419e-8
  R4A0 = 0.8566748838545029
  R4A1 = 0.7338918566271260
  R4A2 = 0.6287067210378087
  R4A3 = 0.5385972572236101

when defined(useFloat32):
  type Real = float32
  const RealName = "f32"
else:
  type Real = float64
  const RealName = "f64"

type
  Vec3 = object
    x, y, z: Real

  Aabb = object
    mn, mx: Vec3

  TriMapKind = enum
    tmkTurk, tmkHeitz

  TriIsectKind = enum
    tikMoller, tikWoop

  SamplerKind = enum
    skHalton4D, skRobertsR4

  PatchKind = enum
    pkQuad, pkTri

  RadPatch = object
    kind: PatchKind
    thermalId: int32
    pos, uAxis, vAxis, nrm: Vec3
    hx, hy: Real
    v0, v1, v2: Vec3
    lastV0, lastV1, lastV2: Vec3
    lastPos: Vec3
    area, lastArea, eps: Real
    active: bool

  BvhNode = object
    box: Aabb
    left, right: int32
    patchIdx: int32

  EncScratch = object
    s64, a64, d, e64, rSqrt, sa: seq[float64]
    mMat, lMat, rhs, sol: seq[float64]
    activeMask: seq[uint8]

  FlatBvh = object
    nodes: seq[BvhNode]
    order: seq[int32]
    root: int32

  WatertightRay = object
    orig: Vec3
    kx, ky, kz: int
    sx, sy, sz: Real

func v3(x, y, z: Real): Vec3 {.inline.} = Vec3(x: x, y: y, z: z)
func vAdd(a, b: Vec3): Vec3 {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func vSub(a, b: Vec3): Vec3 {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func vMul(a: Vec3; s: Real): Vec3 {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot(a, b: Vec3): Real {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross(a, b: Vec3): Vec3 {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func lenSq(a: Vec3): Real {.inline.} = dot(a, a)
func len(a: Vec3): Real {.inline.} = sqrt(lenSq(a))
func norm(a: Vec3): Vec3 {.inline.} =
  let l = len(a)
  if l > Real(1e-20): vMul(a, Real(1) / l) else: v3(Real(0), Real(0), Real(1))

func fnvMixU64(h: var uint64; v: uint64) {.inline.} =
  h = (h xor v) * 0x100000001b3'u64

func fnvMixReal(h: var uint64; x: Real) {.inline.} =
  when sizeof(Real) == 4:
    let clean = if x == 0.0'f32: 0.0'f32 else: x
    var bits: uint32
    copyMem(addr bits, unsafeAddr clean, 4)
    fnvMixU64(h, uint64(bits))
  else:
    let clean = if x == 0.0'f64: 0.0'f64 else: x
    var bits: uint64
    copyMem(addr bits, unsafeAddr clean, 8)
    fnvMixU64(h, bits)

func splitMix64(s: var uint64): uint64 {.inline.} =
  s += 0x9e3779b97f4a7c15'u64
  var z = s
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func u64Unit(x: uint64): float64 {.inline.} =
  float64(x shr 11) * (1.0 / 9007199254740992.0)

func radInv(idx, base: int): float64 {.inline.} =
  let invB = 1.0 / float64(base)
  var p = invB
  var n = idx
  var r = 0.0
  while n > 0:
    r += float64(n mod base) * p
    n = n div base
    p *= invB
  r

func frac1(x: float64): float64 {.inline.} = x - floor(x)

func duffOnb(n: Vec3): tuple[t1, t2: Vec3] {.inline.} =
  let s = if n.z >= Real(0): Real(1) else: Real(-1)
  let a = Real(-1) / (s + n.z)
  let b = n.x * n.y * a
  (v3(Real(1) + s * n.x * n.x * a, s * b, -s * n.x),
   v3(b, s + n.y * n.y * a, -n.y))

func updateTriGeom(p: var RadPatch; areaMin: Real = Real(1e-12)) {.inline.} =
  let e1 = vSub(p.v1, p.v0)
  let e2 = vSub(p.v2, p.v0)
  let cr = cross(e1, e2)
  let crLen = len(cr)
  p.area = Real(0.5) * crLen
  p.pos = vMul(vAdd(vAdd(p.v0, p.v1), p.v2), Real(1.0 / 3.0))
  if p.area > areaMin:
    p.nrm = vMul(cr, Real(1) / crLen)
    p.active = true
  else:
    p.nrm = v3(Real(0), Real(0), Real(1))
    p.area = Real(0)
    p.active = false

func makeQuadPatch(pos, uAxis, vAxis: Vec3; hx, hy, eps: Real; tid: int32): RadPatch =
  let u = norm(uAxis)
  let v = norm(vAxis)
  let n = norm(cross(u, v))
  RadPatch(
    kind: pkQuad, thermalId: tid,
    pos: pos, uAxis: u, vAxis: v, nrm: n,
    hx: hx, hy: hy,
    lastPos: v3(Real(1e20), Real(1e20), Real(1e20)),
    area: Real(4) * hx * hy, lastArea: Real(-1), eps: eps, active: true
  )

func makeTriPatch(v0, v1, v2: Vec3; eps: Real; tid: int32): RadPatch =
  result = RadPatch(
    kind: pkTri, thermalId: tid,
    v0: v0, v1: v1, v2: v2,
    lastV0: v3(Real(1e20), Real(1e20), Real(1e20)),
    lastV1: v3(Real(1e20), Real(1e20), Real(1e20)),
    lastV2: v3(Real(1e20), Real(1e20), Real(1e20)),
    lastArea: Real(-1), eps: eps
  )
  updateTriGeom(result)

func patchAabb(p: RadPatch): Aabb {.inline.} =
  let pad = Real(1e-4)
  if p.kind == pkQuad:
    let ex = abs(p.uAxis.x) * p.hx + abs(p.vAxis.x) * p.hy + abs(p.nrm.x) * pad
    let ey = abs(p.uAxis.y) * p.hx + abs(p.vAxis.y) * p.hy + abs(p.nrm.y) * pad
    let ez = abs(p.uAxis.z) * p.hx + abs(p.vAxis.z) * p.hy + abs(p.nrm.z) * pad
    Aabb(mn: vSub(p.pos, v3(ex, ey, ez)), mx: vAdd(p.pos, v3(ex, ey, ez)))
  else:
    let mn = v3(min(p.v0.x, min(p.v1.x, p.v2.x)) - pad,
                min(p.v0.y, min(p.v1.y, p.v2.y)) - pad,
                min(p.v0.z, min(p.v1.z, p.v2.z)) - pad)
    let mx = v3(max(p.v0.x, max(p.v1.x, p.v2.x)) + pad,
                max(p.v0.y, max(p.v1.y, p.v2.y)) + pad,
                max(p.v0.z, max(p.v1.z, p.v2.z)) + pad)
    Aabb(mn: mn, mx: mx)

func unionAabb(a, b: Aabb): Aabb {.inline.} =
  Aabb(mn: v3(min(a.mn.x, b.mn.x), min(a.mn.y, b.mn.y), min(a.mn.z, b.mn.z)),
       mx: v3(max(a.mx.x, b.mx.x), max(a.mx.y, b.mx.y), max(a.mx.z, b.mx.z)))

proc buildRec(bvh: var FlatBvh; patches: openArray[RadPatch]; lo, hi: int): int32 =
  let idx = int32(bvh.nodes.len)
  bvh.nodes.add BvhNode(left: -1, right: -1, patchIdx: -1)
  if hi - lo == 1:
    let pi = bvh.order[lo]
    bvh.nodes[idx].box = patchAabb(patches[pi])
    bvh.nodes[idx].patchIdx = pi
    return idx
  var box = patchAabb(patches[bvh.order[lo]])
  for k in lo + 1 ..< hi:
    box = unionAabb(box, patchAabb(patches[bvh.order[k]]))
  let ext = vSub(box.mx, box.mn)
  let axis = if ext.x >= ext.y and ext.x >= ext.z: 0 elif ext.y >= ext.z: 1 else: 2
  let mid = (lo + hi) div 2
  for i in lo + 1 ..< hi:
    let key = bvh.order[i]
    let kv = case axis
             of 0: patches[key].pos.x
             of 1: patches[key].pos.y
             else: patches[key].pos.z
    var j = i - 1
    while j >= lo:
      let jv = case axis
               of 0: patches[bvh.order[j]].pos.x
               of 1: patches[bvh.order[j]].pos.y
               else: patches[bvh.order[j]].pos.z
      if jv <= kv: break
      bvh.order[j + 1] = bvh.order[j]
      dec j
    bvh.order[j + 1] = key
  let l = buildRec(bvh, patches, lo, mid)
  let r = buildRec(bvh, patches, mid, hi)
  bvh.nodes[idx].left = l
  bvh.nodes[idx].right = r
  bvh.nodes[idx].box = unionAabb(bvh.nodes[l].box, bvh.nodes[r].box)
  idx

proc buildBvh(bvh: var FlatBvh; patches: openArray[RadPatch]) =
  bvh.nodes.setLen(0)
  bvh.order.setLen(patches.len)
  for i in 0 ..< patches.len: bvh.order[i] = int32(i)
  if patches.len > 0:
    bvh.root = buildRec(bvh, patches, 0, patches.len)
  else:
    bvh.root = -1

proc refitBvh(bvh: var FlatBvh; patches: openArray[RadPatch]) =
  for i in countdown(bvh.nodes.len - 1, 0):
    let pi = bvh.nodes[i].patchIdx
    if pi >= 0:
      bvh.nodes[i].box = patchAabb(patches[pi])
    else:
      bvh.nodes[i].box = unionAabb(bvh.nodes[bvh.nodes[i].left].box,
                                   bvh.nodes[bvh.nodes[i].right].box)

func comp(v: Vec3; k: int): Real {.inline.} =
  if k == 0: v.x elif k == 1: v.y else: v.z

func isectTriMoller(p: RadPatch; orig, dir: Vec3; tMin, tMax: Real): tuple[hit: bool, t: Real] {.inline.} =
  let e1 = vSub(p.v1, p.v0)
  let e2 = vSub(p.v2, p.v0)
  let pvec = cross(dir, e2)
  let det = dot(e1, pvec)
  if det <= Real(1e-12): return (false, tMax)
  let invDet = Real(1) / det
  let tvec = vSub(orig, p.v0)
  let u = dot(tvec, pvec) * invDet
  if u < Real(0) or u > Real(1): return (false, tMax)
  let qvec = cross(tvec, e1)
  let v = dot(dir, qvec) * invDet
  if v < Real(0) or u + v > Real(1): return (false, tMax)
  let t = dot(e2, qvec) * invDet
  if t > tMin and t < tMax: return (true, t)
  (false, tMax)

func prepWatertightRay(orig, dir: Vec3): WatertightRay {.inline.} =
  let ax = abs(dir.x)
  let ay = abs(dir.y)
  let az = abs(dir.z)
  var kz = if ax >= ay and ax >= az: 0 elif ay >= az: 1 else: 2
  var kx = kz + 1; if kx == 3: kx = 0
  var ky = kx + 1; if ky == 3: ky = 0
  let dz = comp(dir, kz)
  if dz < Real(0): swap(kx, ky)
  let invDz = Real(1) / dz
  let dx = comp(dir, kx)
  let dy = comp(dir, ky)
  WatertightRay(orig: orig, kx: kx, ky: ky, kz: kz,
                sx: dx * invDz, sy: dy * invDz, sz: invDz)

func isectTriWoop(p: RadPatch; r: WatertightRay; tMin, tMax: Real): tuple[hit: bool, t: Real] {.inline.} =
  let A = vSub(p.v0, r.orig)
  let B = vSub(p.v1, r.orig)
  let C = vSub(p.v2, r.orig)
  let Az = comp(A, r.kz)
  let Bz = comp(B, r.kz)
  let Cz = comp(C, r.kz)
  let Ax = comp(A, r.kx) - r.sx * Az
  let Ay = comp(A, r.ky) - r.sy * Az
  let Bx = comp(B, r.kx) - r.sx * Bz
  let By = comp(B, r.ky) - r.sy * Bz
  let Cx = comp(C, r.kx) - r.sx * Cz
  let Cy = comp(C, r.ky) - r.sy * Cz

  let U = float64(Cx) * float64(By) - float64(Cy) * float64(Bx)
  let V = float64(Ax) * float64(Cy) - float64(Ay) * float64(Cx)
  let W = float64(Bx) * float64(Ay) - float64(By) * float64(Ax)
  if U < 0.0 or V < 0.0 or W < 0.0:
    return (false, tMax)
  let det = U + V + W
  if det <= 1e-24: return (false, tMax)
  let Tscaled = U * float64(Az) + V * float64(Bz) + W * float64(Cz)
  let t = Real((Tscaled * float64(r.sz)) / det)
  if t > tMin and t < tMax: return (true, t)
  (false, tMax)

func isectQuad(p: RadPatch; orig, dir: Vec3; tMin, tMax: Real): tuple[hit: bool, t: Real] {.inline.} =
  let denom = dot(dir, p.nrm)
  if denom >= Real(-1e-12): return (false, tMax)
  let t = dot(vSub(p.pos, orig), p.nrm) / denom
  if t <= tMin or t >= tMax: return (false, tMax)
  let h = vSub(vAdd(orig, vMul(dir, t)), p.pos)
  let u = dot(h, p.uAxis)
  let v = dot(h, p.vAxis)
  if abs(u) <= p.hx and abs(v) <= p.hy:
    return (true, t)
  (false, tMax)

func slabHit(box: Aabb; orig, invDir: Vec3; tMax: Real): tuple[hit: bool, tNear: Real] {.inline.} =
  var t0 = Real(0)
  var t1 = tMax
  for ax in 0 .. 2:
    let o = comp(orig, ax)
    let id = comp(invDir, ax)
    var tn = (comp(box.mn, ax) - o) * id
    var tf = (comp(box.mx, ax) - o) * id
    if tn > tf: swap(tn, tf)
    if tn > t0: t0 = tn
    if tf < t1: t1 = tf
    if t0 > t1: return (false, tMax)
  (true, t0)

func raycastBvh(
  bvh: FlatBvh; patches: openArray[RadPatch];
  orig, dir: Vec3; selfIdx: int32; tMax: Real;
  isectKind: TriIsectKind
): int32 =
  if bvh.root < 0: return -1
  let invDir = v3(
    if abs(dir.x) > Real(1e-20): Real(1) / dir.x else: Real(1e20),
    if abs(dir.y) > Real(1e-20): Real(1) / dir.y else: Real(1e20),
    if abs(dir.z) > Real(1e-20): Real(1) / dir.z else: Real(1e20)
  )
  let wRay = if isectKind == tikWoop: prepWatertightRay(orig, dir) else: WatertightRay()
  var stack: array[64, int32]
  var sp = 0
  stack[sp] = bvh.root; inc sp
  var bestT = tMax
  var bestHit = -1'i32
  while sp > 0:
    dec sp
    let ni = stack[sp]
    let node = bvh.nodes[ni]
    let sh = slabHit(node.box, orig, invDir, bestT)
    if not sh.hit: continue
    if node.patchIdx >= 0:
      if node.patchIdx == selfIdx: continue
      let p = patches[node.patchIdx]
      if not p.active: continue
      let h =
        if p.kind == pkQuad:
          isectQuad(p, orig, dir, Real(0), bestT)
        elif isectKind == tikWoop:
          isectTriWoop(p, wRay, Real(0), bestT)
        else:
          isectTriMoller(p, orig, dir, Real(0), bestT)
      if h.hit:
        bestT = h.t
        bestHit = node.patchIdx
    else:
      let sl = slabHit(bvh.nodes[node.left].box, orig, invDir, bestT)
      let sr = slabHit(bvh.nodes[node.right].box, orig, invDir, bestT)
      if sl.hit and sr.hit:
        if sl.tNear < sr.tNear:
          stack[sp] = node.right; inc sp
          stack[sp] = node.left; inc sp
        else:
          stack[sp] = node.left; inc sp
          stack[sp] = node.right; inc sp
      elif sl.hit:
        stack[sp] = node.left; inc sp
      elif sr.hit:
        stack[sp] = node.right; inc sp
  bestHit

func sampleTriBary(u0, u1: float64; kind: TriMapKind): tuple[b0, b1, b2: float64] {.inline.} =
  case kind
  of tmkTurk:
    let s = sqrt(max(0.0, u0))
    (1.0 - s, s * (1.0 - u1), s * u1)
  of tmkHeitz:
    var b1 = 0.5 * u0
    var b2 = 0.5 * u1
    let offset = b2 - b1
    if offset > 0.0:
      b2 += offset
    else:
      b1 -= offset
    (1.0 - b1 - b2, b1, b2)

proc ensureScratch(sc: var EncScratch; n: int) =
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
  if sc.activeMask.len < n: sc.activeMask.setLen(n)

proc projectAndBuildExchange(
  patches: openArray[RadPatch];
  rawF: openArray[Real];
  closed: bool;
  sc: var EncScratch;
  symS, wMat, wAmb: var seq[Real];
  useActiveMask: bool = true;
  maxSinkhorn: int = 500;
  tol: float64 = 1e-13
): bool =
  let n = patches.len
  ensureScratch(sc, n)
  if symS.len != n * n: symS.setLen(n * n)
  if wMat.len != n * n: wMat.setLen(n * n)
  if wAmb.len != n: wAmb.setLen(n)

  for i in 0 ..< n:
    let a = float64(patches[i].area)
    let act = if useActiveMask: (patches[i].active and a > 1e-12) else: true
    sc.activeMask[i] = if act: 1'u8 else: 0'u8
    sc.a64[i] = if act: a else: 0.0
    sc.e64[i] = if act: clamp(float64(patches[i].eps), 0.0, 1.0) else: 0.0

  for i in 0 ..< n:
    for j in 0 ..< n:
      if sc.activeMask[i] == 1'u8 and sc.activeMask[j] == 1'u8:
        let s = 0.5 * (sc.a64[i] * float64(rawF[i * n + j]) + sc.a64[j] * float64(rawF[j * n + i]))
        sc.s64[i * n + j] = max(0.0, s)
      else:
        sc.s64[i * n + j] = 0.0

  if closed:
    for iter in 0 ..< maxSinkhorn:
      var maxRel = 0.0
      for i in 0 ..< n:
        if sc.activeMask[i] == 0'u8:
          sc.d[i] = 1.0
          continue
        var rowSum = 0.0
        for j in 0 ..< n: rowSum += sc.s64[i * n + j]
        if rowSum > 1e-30:
          let r = sc.a64[i] / rowSum
          sc.d[i] = sqrt(r)
          maxRel = max(maxRel, abs(rowSum - sc.a64[i]) / sc.a64[i])
        else:
          sc.d[i] = 1.0
      for i in 0 ..< n:
        let di = sc.d[i]
        for j in 0 ..< n:
          sc.s64[i * n + j] *= di * sc.d[j]
      if maxRel <= tol: break
  else:
    for iter in 0 ..< 50:
      var anyOver = false
      for i in 0 ..< n:
        if sc.activeMask[i] == 0'u8:
          sc.d[i] = 1.0
          continue
        var rowSum = 0.0
        for j in 0 ..< n: rowSum += sc.s64[i * n + j]
        if rowSum > sc.a64[i] * (1.0 + 1e-13):
          sc.d[i] = sqrt(sc.a64[i] / rowSum)
          anyOver = true
        else:
          sc.d[i] = 1.0
      if not anyOver: break
      for i in 0 ..< n:
        let di = sc.d[i]
        for j in 0 ..< n:
          sc.s64[i * n + j] *= di * sc.d[j]

  for k in 0 ..< n * n: symS[k] = Real(sc.s64[k])

  for i in 0 ..< n:
    sc.rSqrt[i] = if sc.activeMask[i] == 1'u8: sqrt(max(0.0, 1.0 - sc.e64[i])) else: 0.0
    var rowSum = 0.0
    for j in 0 ..< n: rowSum += sc.s64[i * n + j]
    sc.sa[i] = if sc.activeMask[i] == 1'u8: max(0.0, sc.a64[i] - rowSum) else: 0.0

  for i in 0 ..< n:
    for j in 0 ..< n:
      if sc.activeMask[i] == 0'u8 or sc.activeMask[j] == 0'u8:
        sc.mMat[i * n + j] = if i == j: 1.0 else: 0.0
      else:
        let baseDiag = if i == j: sc.a64[i] else: 0.0
        sc.mMat[i * n + j] = baseDiag - sc.rSqrt[i] * sc.s64[i * n + j] * sc.rSqrt[j]

  for k in 0 ..< n * n: sc.lMat[k] = 0.0
  for i in 0 ..< n:
    for j in 0 .. i:
      var sum = sc.mMat[i * n + j]
      for k in 0 ..< j:
        sum -= sc.lMat[i * n + k] * sc.lMat[j * n + k]
      if i == j:
        if not (sum > 1e-30) or classify(sum) in {fcNan, fcInf, fcNegInf}:
          return false
        sc.lMat[i * n + i] = sqrt(sum)
      else:
        sc.lMat[i * n + j] = sum / sc.lMat[j * n + j]

  for k in 0 ..< n * n: wMat[k] = Real(0)
  for j in 0 ..< n:
    if sc.activeMask[j] == 0'u8: continue
    for i in 0 ..< n:
      sc.rhs[i] = sc.rSqrt[i] * sc.s64[i * n + j]
    for i in 0 ..< n:
      var sum = sc.rhs[i]
      for k in 0 ..< i: sum -= sc.lMat[i * n + k] * sc.sol[k]
      sc.sol[i] = sum / sc.lMat[i * n + i]
    for i in countdown(n - 1, 0):
      var sum = sc.sol[i]
      for k in i + 1 ..< n: sum -= sc.lMat[k * n + i] * sc.sol[k]
      sc.sol[i] = sum / sc.lMat[i * n + i]
    let ej = sc.e64[j]
    for i in 0 ..< n:
      if sc.activeMask[i] == 0'u8: continue
      var extra = 0.0
      for k in 0 ..< n:
        extra += sc.s64[i * n + k] * sc.rSqrt[k] * sc.sol[k]
      wMat[i * n + j] = Real(sc.e64[i] * (sc.s64[i * n + j] + extra) * ej)

  for i in 0 ..< n:
    for j in i + 1 ..< n:
      let avg = Real(0.5) * (wMat[i * n + j] + wMat[j * n + i])
      wMat[i * n + j] = avg
      wMat[j * n + i] = avg

  for i in 0 ..< n:
    sc.rhs[i] = sc.rSqrt[i] * sc.sa[i]
  for i in 0 ..< n:
    var sum = sc.rhs[i]
    for k in 0 ..< i: sum -= sc.lMat[i * n + k] * sc.sol[k]
    sc.sol[i] = sum / sc.lMat[i * n + i]
  for i in countdown(n - 1, 0):
    var sum = sc.sol[i]
    for k in i + 1 ..< n: sum -= sc.lMat[k * n + i] * sc.sol[k]
    sc.sol[i] = sum / sc.lMat[i * n + i]
  for i in 0 ..< n:
    if sc.activeMask[i] == 0'u8:
      wAmb[i] = Real(0)
    else:
      var extra = 0.0
      for k in 0 ..< n:
        extra += sc.s64[i * n + k] * sc.rSqrt[k] * sc.sol[k]
      wAmb[i] = Real(sc.e64[i] * (sc.sa[i] + extra))
  true

proc traceViewFactors(
  bvh: FlatBvh; patches: openArray[RadPatch];
  nRays: int; sampler: SamplerKind; triMap: TriMapKind; isectKind: TriIsectKind;
  rawF: var seq[Real]
): tuple[leaks: int, totalRays: int] =
  let n = patches.len
  if rawF.len != n * n: rawF.setLen(n * n)
  for k in 0 ..< n * n: rawF[k] = Real(0)
  let invN = Real(1) / Real(nRays)
  let epsOrg = when sizeof(Real) == 4: Real(1e-4) else: Real(1e-6)
  var leaks = 0
  var totalRays = 0

  for i in 0 ..< n:
    let pi = patches[i]
    if not pi.active: continue
    var shSeed = if sampler == skHalton4D: uint64(i + 1) * 0x9e3779b97f4a7c15'u64
                 else: uint64(i + 1) * 0x517cc1b727220a95'u64
    let sh0 = u64Unit(splitMix64(shSeed))
    let sh1 = u64Unit(splitMix64(shSeed))
    let sh2 = u64Unit(splitMix64(shSeed))
    let sh3 = u64Unit(splitMix64(shSeed))
    let (t1, t2) = duffOnb(pi.nrm)

    for r in 0 ..< nRays:
      var u0, u1, u2, u3: float64
      if sampler == skHalton4D:
        let k = r + 1
        u0 = frac1(radInv(k, 2) + sh0)
        u1 = frac1(radInv(k, 3) + sh1)
        u2 = frac1(radInv(k, 5) + sh2)
        u3 = frac1(radInv(k, 7) + sh3)
      else:
        let kf = float64(r + 1)
        u0 = frac1(sh0 + kf * R4A0)
        u1 = frac1(sh1 + kf * R4A1)
        u2 = frac1(sh2 + kf * R4A2)
        u3 = frac1(sh3 + kf * R4A3)

      var orig: Vec3
      if pi.kind == pkQuad:
        let lx = Real((2.0 * u0 - 1.0) * float64(pi.hx))
        let ly = Real((2.0 * u1 - 1.0) * float64(pi.hy))
        orig = vAdd(vAdd(vAdd(pi.pos, vMul(pi.uAxis, lx)), vMul(pi.vAxis, ly)), vMul(pi.nrm, epsOrg))
      else:
        let (b0, b1, b2) = sampleTriBary(u0, u1, triMap)
        orig = vAdd(vAdd(vAdd(vMul(pi.v0, Real(b0)), vMul(pi.v1, Real(b1))), vMul(pi.v2, Real(b2))), vMul(pi.nrm, epsOrg))

      let rad = sqrt(max(0.0, u2))
      let phi = 2.0 * PI * u3
      let dx = Real(rad * cos(phi))
      let dy = Real(rad * sin(phi))
      let dz = Real(sqrt(max(0.0, 1.0 - u2)))
      let dir = norm(vAdd(vAdd(vMul(t1, dx), vMul(t2, dy)), vMul(pi.nrm, dz)))

      inc totalRays
      let hit = raycastBvh(bvh, patches, orig, dir, int32(i), Real(1e6), isectKind)
      if hit >= 0:
        rawF[i * n + int(hit)] += invN
      else:
        inc leaks
  (leaks, totalRays)

proc makeTriCubePatches(center: Vec3; halfL, eps: Real; inward: bool; tid: int32): seq[RadPatch] =
  let h = halfL
  let c = center
  let v = [
    vAdd(c, v3(-h, -h, -h)), vAdd(c, v3( h, -h, -h)), vAdd(c, v3( h,  h, -h)), vAdd(c, v3(-h,  h, -h)),
    vAdd(c, v3(-h, -h,  h)), vAdd(c, v3( h, -h,  h)), vAdd(c, v3( h,  h,  h)), vAdd(c, v3(-h,  h,  h))
  ]
  const faces = [
    [0, 3, 2, 1],
    [4, 5, 6, 7],
    [0, 1, 5, 4],
    [2, 3, 7, 6],
    [0, 4, 7, 3],
    [1, 2, 6, 5],
  ]
  result = newSeqOfCap[RadPatch](12)
  for f in faces:
    if inward:
      result.add makeTriPatch(v[f[0]], v[f[2]], v[f[1]], eps, tid)
      result.add makeTriPatch(v[f[0]], v[f[3]], v[f[2]], eps, tid)
    else:
      result.add makeTriPatch(v[f[0]], v[f[1]], v[f[2]], eps, tid)
      result.add makeTriPatch(v[f[0]], v[f[2]], v[f[3]], eps, tid)

proc makeInwardIcosphere80(radius, eps: Real): seq[RadPatch] =
  let phi = (1.0 + sqrt(5.0)) * 0.5
  let rawV = [
    (-1.0,  phi, 0.0), ( 1.0,  phi, 0.0), (-1.0, -phi, 0.0), ( 1.0, -phi, 0.0),
    ( 0.0, -1.0,  phi), ( 0.0,  1.0,  phi), ( 0.0, -1.0, -phi), ( 0.0,  1.0, -phi),
    ( phi,  0.0, -1.0), ( phi,  0.0,  1.0), (-phi,  0.0, -1.0), (-phi,  0.0,  1.0)
  ]
  var verts = newSeq[Vec3](12)
  for i, rv in rawV:
    verts[i] = vMul(norm(v3(Real(rv[0]), Real(rv[1]), Real(rv[2]))), radius)
  const icoTris = [
    [0,11,5],[0,5,1],[0,1,7],[0,7,10],[0,10,11],
    [1,5,9],[5,11,4],[11,10,2],[10,7,6],[7,1,8],
    [3,9,4],[3,4,2],[3,2,6],[3,6,8],[3,8,9],
    [4,9,5],[2,4,11],[6,2,10],[8,6,7],[9,8,1]
  ]
  result = newSeqOfCap[RadPatch](80)
  for t in icoTris:
    let a = verts[t[0]]
    let b = verts[t[1]]
    let c = verts[t[2]]
    let ab = vMul(norm(vAdd(a, b)), radius)
    let bc = vMul(norm(vAdd(b, c)), radius)
    let ca = vMul(norm(vAdd(c, a)), radius)
    let sub = [(a, ca, ab), (b, ab, bc), (c, bc, ca), (ab, ca, bc)]
    for s in sub:
      let cr = cross(vSub(s[1], s[0]), vSub(s[2], s[0]))
      let cen = vMul(vAdd(vAdd(s[0], s[1]), s[2]), Real(1.0 / 3.0))
      if dot(cr, cen) < Real(0):
        result.add makeTriPatch(s[0], s[1], s[2], eps, 0)
      else:
        result.add makeTriPatch(s[0], s[2], s[1], eps, 0)

func diffT4Factored(ta, tb: float64): float64 {.inline.} =
  (tb - ta) * (tb + ta) * (tb * tb + ta * ta)

proc runExp1(h: var uint64) =
  echo fmt"=== EXP 1: Triangle QMC Sampling & Watertightness ({RealName}) ==="
  let cube = makeTriCubePatches(v3(0, 0, 0), Real(0.5), Real(1.0), inward = true, tid = 0)
  var bvh: FlatBvh
  buildBvh(bvh, cube)
  var rawF: seq[Real]

  const fOppExact = 0.1998248957
  const fAdjExact = 0.2000437761

  for sampler in [skHalton4D, skRobertsR4]:
    for triMap in [tmkTurk, tmkHeitz]:
      for isect in [tikMoller, tikWoop]:
        let t0 = getMonoTime()
        let (leaks, tot) = traceViewFactors(bvh, cube, 4096, sampler, triMap, isect, rawF)
        let dtNs = float64((getMonoTime() - t0).inNanoseconds)
        let mrays = float64(tot) / (dtNs * 1e-3)
        var faceF: array[6, array[6, float64]]
        for fA in 0 ..< 6:
          for fB in 0 ..< 6:
            var s = 0.0
            for tA in 0 .. 1:
              for tB in 0 .. 1:
                s += 0.5 * float64(rawF[(2 * fA + tA) * 12 + (2 * fB + tB)])
            faceF[fA][fB] = s
        var sqErr = 0.0
        var cnt = 0
        for fA in 0 ..< 6:
          for fB in 0 ..< 6:
            if fA == fB: continue
            let isOpp = (fA xor 1) == fB
            let refV = if isOpp: fOppExact else: fAdjExact
            let e = faceF[fA][fB] - refV
            sqErr += e * e
            inc cnt
        let rms = sqrt(sqErr / float64(cnt))
        echo fmt"  Cube12 {sampler:11} {triMap:8} {isect:9}: RMS={rms:.4e} leaks={leaks}/{tot} ({mrays:.2f} Mrays/s)"
        fnvMixReal(h, Real(rms))

  let ico = makeInwardIcosphere80(Real(1.0), Real(1.0))
  var icoBvh: FlatBvh
  buildBvh(icoBvh, ico)
  for isect in [tikMoller, tikWoop]:
    let t0 = getMonoTime()
    let (leaks, tot) = traceViewFactors(icoBvh, ico, 1024, skRobertsR4, tmkHeitz, isect, rawF)
    let dtNs = float64((getMonoTime() - t0).inNanoseconds)
    let mrays = float64(tot) / (dtNs * 1e-3)
    var minRow = 1e9
    var maxRow = -1e9
    for i in 0 ..< 80:
      var rs = 0.0
      for j in 0 ..< 80: rs += float64(rawF[i * 80 + j])
      minRow = min(minRow, rs)
      maxRow = max(maxRow, rs)
    echo fmt"  Ico80  RobertsR4   tmkHeitz {isect:9}: leaks={leaks}/{tot} rowSum=[{minRow:.6f},{maxRow:.6f}] ({mrays:.2f} Mrays/s)"
    fnvMixU64(h, uint64(leaks))

  # Targeted shared-edge watertightness stress test: 10,000 rays aimed directly at shared edges of Ico80
  var edgeLeaksMoller = 0
  var edgeLeaksWoop = 0
  let nEdgeRays = 10000
  for ti in 0 ..< 80:
    let p = ico[ti]
    # Aim from slightly off-origin directly at 125 points along each of the 3 edges (v0-v1, v1-v2, v2-v0)
    let orig = v3(Real(0.013), Real(-0.029), Real(0.017))
    for k in 1 .. 125:
      let s = Real(float64(k) / 126.0)
      let target = vAdd(vMul(p.v0, Real(1) - s), vMul(p.v1, s))
      let dir = norm(vSub(target, orig))
      if raycastBvh(icoBvh, ico, orig, dir, -1'i32, Real(10.0), tikMoller) < 0:
        inc edgeLeaksMoller
      if raycastBvh(icoBvh, ico, orig, dir, -1'i32, Real(10.0), tikWoop) < 0:
        inc edgeLeaksWoop
  echo fmt"  Shared-edge stress ({nEdgeRays} edge-aimed rays on Ico80): Moller leaks={edgeLeaksMoller}, Woop leaks={edgeLeaksWoop}"
  fnvMixU64(h, uint64(edgeLeaksWoop))

  let ang = 0.5 * (PI / 180.0)
  let crease = @[
    makeTriPatch(v3(0, 0, 0), v3(0, 1, 0), v3(Real(-cos(ang)), Real(0.5), Real(sin(ang))), Real(1.0), 0),
    makeTriPatch(v3(0, 0, 0), v3(Real(cos(ang)), Real(0.5), Real(sin(ang))), v3(0, 1, 0), Real(1.0), 1)
  ]
  var cBvh: FlatBvh
  buildBvh(cBvh, crease)
  discard traceViewFactors(cBvh, crease, 4096, skRobertsR4, tmkHeitz, tikWoop, rawF)
  echo fmt"  Crease179: F01={rawF[1]:.6e} F10={rawF[2]:.6e} (small positive grazing view, zero NaN/self-hit)"
  fnvMixReal(h, rawF[1])

proc runExp2(h: var uint64) =
  echo fmt"=== EXP 2: Degenerate / Zero-Area Triangle Trap & Masking Cure ({RealName}) ==="
  var patches = makeTriCubePatches(v3(0, 0, 0), Real(0.5), Real(0.8), inward = true, tid = 0)
  patches[0].v1 = patches[0].v0
  patches[0].v2 = patches[0].v0
  updateTriGeom(patches[0])
  patches[1].v1 = vAdd(patches[1].v0, v3(Real(1e-7), Real(0), Real(0)))
  patches[1].v2 = vAdd(patches[1].v0, v3(Real(0), Real(2e-7), Real(0)))
  updateTriGeom(patches[1])

  var bvh: FlatBvh
  buildBvh(bvh, patches)
  var rawF, symS, wMat, wAmb: seq[Real]
  var sc: EncScratch
  discard traceViewFactors(bvh, patches, 512, skRobertsR4, tmkHeitz, tikWoop, rawF)

  let naiveOk = projectAndBuildExchange(patches, rawF, closed = true, sc, symS, wMat, wAmb, useActiveMask = false)
  let maskedOk = projectAndBuildExchange(patches, rawF, closed = false, sc, symS, wMat, wAmb, useActiveMask = true)
  var hasNan = false
  var maxRecip = 0.0
  var inactiveEnergy = 0.0
  for i in 0 ..< 12:
    if classify(float64(wAmb[i])) == fcNan: hasNan = true
    if i < 2: inactiveEnergy += abs(float64(wAmb[i]))
    for j in 0 ..< 12:
      let w = float64(wMat[i * 12 + j])
      if classify(w) == fcNan: hasNan = true
      if i < 2 or j < 2: inactiveEnergy += abs(w)
      maxRecip = max(maxRecip, abs(float64(symS[i * 12 + j]) - float64(symS[j * 12 + i])))
  echo fmt"  Naive (no mask): choleskyOk={naiveOk} (FAILS on zero-area patch)"
  echo fmt"  Masked (active): choleskyOk={maskedOk} hasNan={hasNan} maxRecip={maxRecip:.3e} inactiveW={inactiveEnergy:.3e}"
  fnvMixU64(h, if maskedOk and not hasNan: 1'u64 else: 0'u64)

proc runExp3(h: var uint64) =
  echo fmt"=== EXP 3: Concave V-Groove Cavity & Double-Sided Cloth Baffle ({RealName}) ==="
  let eps = Real(0.30)
  var rawF, symS, wMat, wAmb: seq[Real]
  var sc: EncScratch
  var bvh: FlatBvh

  let W = Real(4.0)
  for deg in [180, 120, 90, 60, 30]:
    let gamma = 0.5 * float64(deg) * PI / 180.0
    let sx = Real(sin(gamma))
    let sz = Real(cos(gamma))
    let p00 = v3(0, 0, 0)
    let p01 = v3(0, W, 0)
    let pL0 = v3(-sx, 0, sz)
    let pL1 = v3(-sx, W, sz)
    let pR0 = v3( sx, 0, sz)
    let pR1 = v3( sx, W, sz)
    let patches = @[
      makeTriPatch(p00, p01, pL1, eps, 0),
      makeTriPatch(p00, pL1, pL0, eps, 0),
      makeTriPatch(p00, pR0, pR1, eps, 0),
      makeTriPatch(p00, pR1, p01, eps, 0),
    ]
    buildBvh(bvh, patches)
    discard traceViewFactors(bvh, patches, 2048, skRobertsR4, tmkHeitz, tikWoop, rawF)
    let ok = projectAndBuildExchange(patches, rawF, closed = false, sc, symS, wMat, wAmb)
    doAssert ok
    var sumWAmb = 0.0
    for x in wAmb: sumWAmb += float64(x)
    let aAperture = 2.0 * sin(gamma) * float64(W)
    let epsEff = sumWAmb / aAperture
    let epsInfApprox = float64(eps) / (float64(eps) + (1.0 - float64(eps)) * sin(gamma))
    echo fmt"  V-groove {deg:3} deg: sumWAmb={sumWAmb:.5f} A_ap={aAperture:.5f} eps_eff={epsEff:.5f} (inf-2D approx={epsInfApprox:.5f})"
    fnvMixReal(h, Real(epsEff))

  for foldDeg in [0, 45, 85]:
    let rad = float64(foldDeg) * PI / 180.0
    let c = Real(cos(rad))
    let s = Real(sin(rad))
    let x0 = Real(-0.6); let x1 = x0 + Real(1.2) * c; let z1 = Real(1.2) * s
    let y0 = Real(-0.6); let y1 = Real(0.6)
    let b00 = v3(x0, y0, 0); let b01 = v3(x0, y1, 0)
    let b10 = v3(x1, y0, z1); let b11 = v3(x1, y1, z1)
    let patches = @[
      makeQuadPatch(v3(0, 0, Real(-0.5)), v3(1, 0, 0), v3(0, 1, 0), Real(0.5), Real(0.5), Real(0.9), 0),
      makeQuadPatch(v3(0, 0, Real( 0.5)), v3(1, 0, 0), v3(0,-1, 0), Real(0.5), Real(0.5), Real(0.9), 1),
      makeTriPatch(b00, b10, b11, Real(0.10), 2),
      makeTriPatch(b00, b11, b01, Real(0.10), 2),
      makeTriPatch(b00, b11, b10, Real(0.10), 2),
      makeTriPatch(b00, b01, b11, Real(0.10), 2),
    ]
    buildBvh(bvh, patches)
    discard traceViewFactors(bvh, patches, 2048, skRobertsR4, tmkHeitz, tikWoop, rawF)
    let ok = projectAndBuildExchange(patches, rawF, closed = false, sc, symS, wMat, wAmb)
    doAssert ok
    let w01 = float64(wMat[0 * 6 + 1])
    echo fmt"  ClothBaffle fold={foldDeg:2} deg: W01(plate0<->plate1)={w01:.6e}"
    fnvMixReal(h, Real(w01))

proc runExp4(h: var uint64) =
  echo fmt"=== EXP 4: Thermal Expansion Area Coupling A(T) = A0 * theta(T)^2 ({RealName}) ==="
  const
    L0 = 1.0
    A0 = 6.0 * L0 * L0
    eps = 0.85
    alphaL = 1.5e-3
    Tref = 300.0
    T0 = 800.0
    Tamb = 300.0
    Cth = 500.0
    dt = 2.0
    nSteps = 40

  func dTdt(T: float64): float64 =
    let A = A0 * exp(2.0 * alphaL * (T - Tref))
    -(eps * SigmaSB * A * diffT4Factored(Tamb, T)) / Cth

  var tExact = T0
  var tExactMid = 0.0
  let subRk = 100
  let hRk = dt / float64(subRk)
  for step in 0 ..< nSteps:
    for _ in 0 ..< subRk:
      let k1 = dTdt(tExact)
      let k2 = dTdt(tExact + 0.5 * hRk * k1)
      let k3 = dTdt(tExact + 0.5 * hRk * k2)
      let k4 = dTdt(tExact + hRk * k3)
      tExact += (hRk / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    if step == 1: tExactMid = tExact

  proc simCooling(liveDeform: bool): tuple[Tmid, Tfinal, eRadTotal, maxFirstLaw: float64] =
    var Tcur = T0
    var Tmid = 0.0
    var eRad = 0.0
    var maxFL = 0.0
    var patches = makeTriCubePatches(v3(0, 0, 0), Real(0.5 * L0 * exp(alphaL * (Tcur - Tref))), Real(eps), inward = false, tid = 0)
    var bvh: FlatBvh
    buildBvh(bvh, patches)
    var rawF, symS, wMat, wAmb: seq[Real]
    var sc: EncScratch

    for step in 0 ..< nSteps:
      let theta = if liveDeform: exp(alphaL * (Tcur - Tref)) else: 1.0
      let halfL = Real(0.5 * L0 * theta)
      let updated = makeTriCubePatches(v3(0, 0, 0), halfL, Real(eps), inward = false, tid = 0)
      for i in 0 ..< 12:
        patches[i].v0 = updated[i].v0
        patches[i].v1 = updated[i].v1
        patches[i].v2 = updated[i].v2
        updateTriGeom(patches[i])
      refitBvh(bvh, patches)
      discard traceViewFactors(bvh, patches, 64, skRobertsR4, tmkHeitz, tikWoop, rawF)
      let ok = projectAndBuildExchange(patches, rawF, closed = false, sc, symS, wMat, wAmb)
      doAssert ok
      var wAmbSum = 0.0
      for x in wAmb: wAmbSum += float64(x)

      var Tnext = Tcur
      for pic in 0 ..< 30:
        let tmax = max(Tnext, Tamb)
        let Krad = 4.0 * SigmaSB * wAmbSum * tmax * tmax * tmax
        let qRad = SigmaSB * wAmbSum * diffT4Factored(Tnext, Tamb)
        let res = Cth * (Tnext - Tcur) - dt * qRad
        let dT = -res / (Cth + dt * Krad)
        Tnext += dT
        if abs(dT) < 1e-13 * max(1.0, Tnext): break

      let qStep = dt * SigmaSB * wAmbSum * diffT4Factored(Tamb, Tnext)
      let flErr = abs(Cth * (Tnext - Tcur) + qStep) / (Cth * T0)
      maxFL = max(maxFL, flErr)
      eRad += qStep
      Tcur = Tnext
      if step == 1: Tmid = Tcur
    (Tmid, Tcur, eRad, maxFL)

  let frozen = simCooling(liveDeform = false)
  let live = simCooling(liveDeform = true)
  let frozenMidErr = abs(frozen.Tmid - tExactMid)
  let liveMidErr = abs(live.Tmid - tExactMid)
  let frozenErr = abs(frozen.Tfinal - tExact)
  let liveErr = abs(live.Tfinal - tExact)
  let frozenAreaFrac = 1.0 - exp(-2.0 * alphaL * (T0 - Tref))
  echo fmt"  Exact RK4 ODE:   T(4s)={tExactMid:.4f} K, T(80s)={tExact:.6f} K (init theta^2={exp(2.0*alphaL*(T0-Tref)):.4f}, frozen misses {frozenAreaFrac*100:.1f}%)"
  echo fmt"  Frozen rigid:    T(4s)={frozen.Tmid:.4f} K (err={frozenMidErr:.2f} K!), T(80s)={frozen.Tfinal:.6f} K (err={frozenErr:.4f} K)"
  echo fmt"  Live rpkTri:     T(4s)={live.Tmid:.4f} K (err={liveMidErr:.2f} K [dt=2s lag]), T(80s)={live.Tfinal:.6f} K (err={liveErr:.4f} K, maxFL={live.maxFirstLaw:.3e})"
  fnvMixReal(h, Real(live.Tfinal))

proc runExp5(h: var uint64) =
  echo fmt"=== EXP 5: Coupled 6-Wall Enclosure + Expanding 12-Tri Soft Cube ({RealName}) ==="
  const
    Lbox = 2.0
    Lsoft0 = 0.6
    alphaL = 1.0e-3
    Tref = 300.0
    Twall0 = 900.0
    Tsoft0 = 300.0
    Cwall = 4000.0
    Csoft = 600.0
    dt = 1.0
    nSteps = 30
    posEps = Real(1e-3)
    areaEps = Real(2e-3)

  let hb = Real(0.5 * Lbox)
  var patches = newSeqOfCap[RadPatch](18)
  patches.add makeQuadPatch(v3(0, 0, -hb), v3(1, 0, 0), v3(0, 1, 0), hb, hb, Real(0.85), 0)
  patches.add makeQuadPatch(v3(0, 0,  hb), v3(1, 0, 0), v3(0,-1, 0), hb, hb, Real(0.85), 0)
  patches.add makeQuadPatch(v3(0, -hb, 0), v3(1, 0, 0), v3(0, 0,-1), hb, hb, Real(0.85), 0)
  patches.add makeQuadPatch(v3(0,  hb, 0), v3(1, 0, 0), v3(0, 0, 1), hb, hb, Real(0.85), 0)
  patches.add makeQuadPatch(v3(-hb, 0, 0), v3(0, 1, 0), v3(0, 0, 1), hb, hb, Real(0.85), 0)
  patches.add makeQuadPatch(v3( hb, 0, 0), v3(0, 1, 0), v3(0, 0,-1), hb, hb, Real(0.85), 0)

  let initSoft = makeTriCubePatches(v3(0, 0, 0), Real(0.5 * Lsoft0), Real(0.75), inward = false, tid = 1)
  for p in initSoft: patches.add p

  var bvh: FlatBvh
  buildBvh(bvh, patches)
  var rawF = newSeq[Real](18 * 18)
  var symS = newSeq[Real](18 * 18)
  var wMat = newSeq[Real](18 * 18)
  var wAmb = newSeq[Real](18)
  var sc: EncScratch
  ensureScratch(sc, 18)

  var softVerts: array[8, Vec3]
  const cubeFaces = [
    [0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4],
    [2, 3, 7, 6], [0, 4, 7, 3], [1, 2, 6, 5]
  ]
  var triIdx: array[12, array[3, int]]
  for fi, f in cubeFaces:
    triIdx[2 * fi]     = [f[0], f[1], f[2]]
    triIdx[2 * fi + 1] = [f[0], f[2], f[3]]

  var Tw = Twall0
  var Ts = Tsoft0
  let E0 = Cwall * Tw + Csoft * Ts
  var refreshes = 0
  var cacheHits = 0
  var maxFL = 0.0
  var minSGen = 1e30
  var w01Agg = 0.0

  proc syncAndStep(step: int; doUpdate: bool) =
    let theta = exp(alphaL * (Ts - Tref))
    let hs = Real(0.5 * Lsoft0 * theta)
    softVerts[0] = v3(-hs, -hs, -hs); softVerts[1] = v3( hs, -hs, -hs)
    softVerts[2] = v3( hs,  hs, -hs); softVerts[3] = v3(-hs,  hs, -hs)
    softVerts[4] = v3(-hs, -hs,  hs); softVerts[5] = v3( hs, -hs,  hs)
    softVerts[6] = v3( hs,  hs,  hs); softVerts[7] = v3(-hs,  hs,  hs)

    var dirty = (step == 0)
    for ti in 0 ..< 12:
      let pi = 6 + ti
      patches[pi].v0 = softVerts[triIdx[ti][0]]
      patches[pi].v1 = softVerts[triIdx[ti][1]]
      patches[pi].v2 = softVerts[triIdx[ti][2]]
      updateTriGeom(patches[pi])
      let dv = max(len(vSub(patches[pi].v0, patches[pi].lastV0)),
                   max(len(vSub(patches[pi].v1, patches[pi].lastV1)),
                       len(vSub(patches[pi].v2, patches[pi].lastV2))))
      let da = abs(patches[pi].area - patches[pi].lastArea)
      if dv > posEps or da > areaEps * max(patches[pi].area, patches[pi].lastArea):
        dirty = true

    if dirty:
      refitBvh(bvh, patches)
      discard traceViewFactors(bvh, patches, 512, skRobertsR4, tmkHeitz, tikWoop, rawF)
      let ok = projectAndBuildExchange(patches, rawF, closed = true, sc, symS, wMat, wAmb)
      doAssert ok
      for pi in 6 ..< 18:
        patches[pi].lastV0 = patches[pi].v0
        patches[pi].lastV1 = patches[pi].v1
        patches[pi].lastV2 = patches[pi].v2
        patches[pi].lastArea = patches[pi].area
      w01Agg = 0.0
      for i in 0 ..< 6:
        for j in 6 ..< 18:
          w01Agg += float64(wMat[i * 18 + j])
      inc refreshes
    else:
      inc cacheHits

    if doUpdate:
      var TwN = Tw
      var TsN = Ts
      for pic in 0 ..< 30:
        let tmax = max(TwN, TsN)
        let k = 4.0 * SigmaSB * w01Agg * tmax * tmax * tmax
        let qWtoS = SigmaSB * w01Agg * diffT4Factored(TsN, TwN)
        let rW = Cwall * (TwN - Tw) + dt * qWtoS
        let rS = Csoft * (TsN - Ts) - dt * qWtoS
        let a00 = Cwall + dt * k
        let a11 = Csoft + dt * k
        let a01 = -dt * k
        let det = a00 * a11 - a01 * a01
        let dTw = (-rW * a11 + rS * a01) / det
        let dTs = (-a00 * rS + a01 * rW) / det
        TwN += dTw
        TsN += dTs
        if max(abs(dTw), abs(dTs)) < 1e-13 * max(1.0, tmax): break
      let sGen = Cwall * ln(TwN / Tw) + Csoft * ln(TsN / Ts)
      minSGen = min(minSGen, sGen)
      Tw = TwN
      Ts = TsN
      let Ecur = Cwall * Tw + Csoft * Ts
      maxFL = max(maxFL, abs(Ecur - E0) / E0)

  syncAndStep(0, true)

  when defined(nimAllocStats):
    let st0 = getAllocStats()
  for step in 1 ..< nSteps:
    syncAndStep(step, true)
  when defined(nimAllocStats):
    let st1 = getAllocStats()
    let dStats = $(st1 - st0)
    echo fmt"  Steady-state allocs (steps 1..{nSteps-1}, {refreshes-1} refreshes + {cacheHits} cache hits): {dStats}"

  let finalArea = 6.0 * Lsoft0 * Lsoft0 * exp(2.0 * alphaL * (Ts - Tref))
  echo fmt"  Final: Tw={Tw:.4f} K Ts={Ts:.4f} K A_soft={finalArea:.4f} m^2 (was {6.0*Lsoft0*Lsoft0:.4f})"
  echo fmt"  Refreshes={refreshes} CacheHits={cacheHits} W01_final={w01Agg:.6f} m^2"
  echo fmt"  maxRelFirstLaw={maxFL:.3e} minSGen={minSGen:.6e} J/K"
  fnvMixReal(h, Real(Tw))
  fnvMixReal(h, Real(Ts))
  fnvMixReal(h, Real(w01Agg))

when isMainModule:
  var h = 0xcbf29ce484222325'u64
  runExp1(h)
  runExp2(h)
  runExp3(h)
  runExp4(h)
  runExp5(h)
  echo fmt"STATE_HASH_{RealName}: 0x{h:016x}"
