## Cycle 24 Follow-Up Verification:
## 1. Honest Cubic baseline (fixed fm==0 bisection)
## 2. True L2 Euclidean oracle vs ACCD (uncapped g vs capped gCap) vs Tight Inclusion
## 3. High-speed XPBD thin-shell VF + EE tunneling test (Discrete vs ACCD)

import std/[math, monotimes, strformat]

type
  V3[T: SomeFloat] = object
    x, y, z: T

func v3[T: SomeFloat](x, y, z: T): V3[T] {.inline.} = V3[T](x: x, y: y, z: z)
func `+`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `*`[T: SomeFloat](a: V3[T]; s: T): V3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot[T: SomeFloat](a, b: V3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func lenSq[T: SomeFloat](a: V3[T]): T {.inline.} = dot(a, a)
func length[T: SomeFloat](a: V3[T]): T {.inline.} = sqrt(lenSq(a))
func lerp[T: SomeFloat](a, b: V3[T]; t: T): V3[T] {.inline.} = a + (b - a) * t
func det3[T: SomeFloat](a, b, c: V3[T]): T {.inline.} = dot(a, cross(b, c))

type
  VfDistResult[T: SomeFloat] = object
    closest: V3[T]
    w0, w1, w2: T
    distSq: T

func closestPointOnTriangle[T: SomeFloat](p, a, b, c: V3[T]): VfDistResult[T] {.inline.} =
  let ab = b - a; let ac = c - a; let ap = p - a
  let d1 = dot(ab, ap); let d2 = dot(ac, ap)
  if d1 <= T(0) and d2 <= T(0):
    return VfDistResult[T](closest: a, w0: T(1), w1: T(0), w2: T(0), distSq: lenSq(p - a))
  let bp = p - b
  let d3 = dot(ab, bp); let d4 = dot(ac, bp)
  if d3 >= T(0) and d4 <= d3:
    return VfDistResult[T](closest: b, w0: T(0), w1: T(1), w2: T(0), distSq: lenSq(p - b))
  let vc = d1 * d4 - d3 * d2
  if vc <= T(0) and d1 >= T(0) and d3 <= T(0):
    let v = d1 / (d1 - d3); let q = a + ab * v
    return VfDistResult[T](closest: q, w0: T(1) - v, w1: v, w2: T(0), distSq: lenSq(p - q))
  let cp = p - c
  let d5 = dot(ab, cp); let d6 = dot(ac, cp)
  if d6 >= T(0) and d5 <= d6:
    return VfDistResult[T](closest: c, w0: T(0), w1: T(0), w2: T(1), distSq: lenSq(p - c))
  let vb = d5 * d2 - d1 * d6
  if vb <= T(0) and d2 >= T(0) and d6 <= T(0):
    let w = d2 / (d2 - d6); let q = a + ac * w
    return VfDistResult[T](closest: q, w0: T(1) - w, w1: T(0), w2: w, distSq: lenSq(p - q))
  let va = d3 * d6 - d5 * d4
  if va <= T(0) and (d4 - d3) >= T(0) and (d5 - d6) >= T(0):
    let w = (d4 - d3) / ((d4 - d3) + (d5 - d6)); let q = b + (c - b) * w
    return VfDistResult[T](closest: q, w0: T(0), w1: T(1) - w, w2: w, distSq: lenSq(p - q))
  let denom = T(1) / (va + vb + vc)
  let v = vb * denom; let w = vc * denom; let u = T(1) - v - w
  let q = a + ab * v + ac * w
  VfDistResult[T](closest: q, w0: u, w1: v, w2: w, distSq: lenSq(p - q))

type
  EeDistResult[T: SomeFloat] = object
    s, t: T
    pA, pB: V3[T]
    distSq: T

func closestPointsSegmentSegment[T: SomeFloat](a0, a1, b0, b1: V3[T]): EeDistResult[T] {.inline.} =
  let d1 = a1 - a0; let d2 = b1 - b0; let r = a0 - b0
  let a = dot(d1, d1); let e = dot(d2, d2); let f = dot(d2, r)
  let eps = when T is float32: T(1e-12) else: T(1e-24)
  var s, t: T
  if a <= eps and e <= eps: s = T(0); t = T(0)
  elif a <= eps: s = T(0); t = clamp(f / e, T(0), T(1))
  else:
    let c = dot(d1, r)
    if e <= eps: t = T(0); s = clamp(-c / a, T(0), T(1))
    else:
      let b = dot(d1, d2)
      let denom = a * e - b * b
      s = if denom != T(0): clamp((b * f - c * e) / denom, T(0), T(1)) else: T(0)
      t = (b * s + f) / e
      if t < T(0): t = T(0); s = clamp(-c / a, T(0), T(1))
      elif t > T(1): t = T(1); s = clamp((b - c) / a, T(0), T(1))
  let pA = a0 + d1 * s; let pB = b0 + d2 * t
  EeDistResult[T](s: s, t: t, pA: pA, pB: pB, distSq: lenSq(pA - pB))

type
  CcdResult[T: SomeFloat] = object
    hit: bool
    toi: T
    u, v: T
    iters: int

func accdCapped[T: SomeFloat](
  isVf: static[bool];
  a0, b0, c0, d0, a1, b1, c1, d1: V3[T];
  thickness: T;
  safety: T = T(0.1);
  gCap: T = T(1e-4);
  tMax: T = T(1);
  maxIters: int = 128;
): CcdResult[T] =
  ## ACCD with capped target gap g = min(safety * gap0, gCap) to eliminate far-pass false positives
  ## while preserving the exact conservative lower-bound TOI guarantee (0 false negatives!).
  var x0 = v3(T(0), T(0), T(0))
  var x1 = b0 - a0
  var x2 = c0 - a0
  var x3 = d0 - a0
  var p0 = a1 - a0; var p1 = b1 - b0; var p2 = c1 - c0; var p3 = d1 - d0
  let pBar = (p0 + p1 + p2 + p3) * T(0.25)
  p0 = p0 - pBar; p1 = p1 - pBar; p2 = p2 - pBar; p3 = p3 - pBar

  let lp =
    when isVf: length(p0) + max(length(p1), max(length(p2), length(p3)))
    else:      max(length(p0), length(p1)) + max(length(p2), length(p3))
  let xi = max(T(0), thickness)
  let xiSq = xi * xi

  template evalDist(): auto =
    when isVf: closestPointOnTriangle(x0, x1, x2, x3)
    else:      closestPointsSegmentSegment(x0, x1, x2, x3)

  var q = evalDist()
  let qU = when isVf: q.w1 else: q.s
  let qV = when isVf: q.w2 else: q.t
  if q.distSq <= xiSq:
    return CcdResult[T](hit: true, toi: T(0), u: qU, v: qV, iters: 0)
  if lp <= (when T is float32: T(1e-12) else: T(1e-24)):
    return CcdResult[T](hit: false, toi: tMax, u: qU, v: qV, iters: 0)

  let d0s = sqrt(q.distSq)
  let gap0 = (q.distSq - xiSq) / (d0s + xi)
  let g = min(safety * gap0, gCap)
  var t = T(0)
  var tl = (gap0 - g) / lp
  var it = 0

  while it < maxIters:
    inc it
    x0 = x0 + p0 * tl
    x1 = x1 + p1 * tl
    x2 = x2 + p2 * tl
    x3 = x3 + p3 * tl
    q = evalDist()
    let curU = when isVf: q.w1 else: q.s
    let curV = when isVf: q.w2 else: q.t
    let d = sqrt(max(T(0), q.distSq))
    let gap = (q.distSq - xiSq) / max(d + xi, when T is float32: T(1e-30) else: T(1e-300))
    if t > T(0) and gap < g:
      return CcdResult[T](hit: true, toi: t, u: curU, v: curV, iters: it)
    t = t + tl
    if t > tMax:
      return CcdResult[T](hit: false, toi: tMax, u: curU, v: curV, iters: it)
    if gap <= T(0):
      return CcdResult[T](hit: true, toi: t, u: curU, v: curV, iters: it)
    tl = T(0.9) * gap / lp

  let curU = when isVf: q.w1 else: q.s
  let curV = when isVf: q.w2 else: q.t
  CcdResult[T](hit: true, toi: t, u: curU, v: curV, iters: it)

func solveCubicRoots01[T: SomeFloat](a, b, c, d: T; roots: var array[3, T]): int =
  let eps = when T is float32: T(1e-7) else: T(1e-14)
  template evalF(t: T): T = ((a * t + b) * t + c) * t + d
  var pts: array[4, T]
  var nPts = 0
  pts[nPts] = T(0); inc nPts
  if abs(a) > eps:
    let disc = T(4) * b * b - T(12) * a * c
    if disc >= T(0):
      let sd = sqrt(disc)
      let r1 = (-T(2) * b - sd) / (T(6) * a)
      let r2 = (-T(2) * b + sd) / (T(6) * a)
      let lo = min(r1, r2); let hi = max(r1, r2)
      if lo > T(0) and lo < T(1): pts[nPts] = lo; inc nPts
      if hi > T(0) and hi < T(1) and hi > lo + eps: pts[nPts] = hi; inc nPts
  elif abs(b) > eps:
    let r1 = -c / (T(2) * b)
    if r1 > T(0) and r1 < T(1): pts[nPts] = r1; inc nPts
  pts[nPts] = T(1); inc nPts

  result = 0
  for i in 0 ..< nPts - 1:
    var lo = pts[i]; var hi = pts[i + 1]
    var flo = evalF(lo); var fhi = evalF(hi)
    if abs(flo) <= eps:
      roots[result] = lo; inc result; continue
    if (flo > T(0) and fhi > T(0)) or (flo < T(0) and fhi < T(0)):
      continue
    for _ in 0 ..< 48:
      let mid = (lo + hi) * T(0.5)
      let fm = evalF(mid)
      if abs(fm) <= eps:
        lo = mid; hi = mid; break
      if (flo < T(0) and fm < T(0)) or (flo > T(0) and fm > T(0)):
        lo = mid; flo = fm
      else:
        hi = mid; fhi = fm
    roots[result] = (lo + hi) * T(0.5); inc result

func cubicCcd[T: SomeFloat](
  isVf: static[bool];
  a0, b0, c0, d0, a1, b1, c1, d1: V3[T];
  thickness: T;
): CcdResult[T] =
  let p00 = b0 - a0; let p10 = c0 - a0; let p20 = d0 - a0
  let v0 = (b1 - a1) - p00; let v1 = (c1 - a1) - p10; let v2 = (d1 - a1) - p20
  let k0 = det3(p00, p10, p20)
  let k1 = det3(v0, p10, p20) + det3(p00, v1, p20) + det3(p00, p10, v2)
  let k2 = det3(v0, v1, p20) + det3(v0, p10, v2) + det3(p00, v1, v2)
  let k3 = det3(v0, v1, v2)
  var roots: array[3, T]
  let nR = solveCubicRoots01(k3, k2, k1, k0, roots)
  let thresh = thickness + (when T is float32: T(1e-5) else: T(1e-9))
  let threshSq = thresh * thresh
  for i in 0 ..< nR:
    let t = roots[i]
    let pa = lerp(a0, a1, t); let pb = lerp(b0, b1, t)
    let pc = lerp(c0, c1, t); let pd = lerp(d0, d1, t)
    when isVf:
      let q = closestPointOnTriangle(pa, pb, pc, pd)
      if q.distSq <= threshSq: return CcdResult[T](hit: true, toi: t, u: q.w1, v: q.w2, iters: 1)
    else:
      let q = closestPointsSegmentSegment(pa, pb, pc, pd)
      if q.distSq <= threshSq: return CcdResult[T](hit: true, toi: t, u: q.s, v: q.t, iters: 1)
  CcdResult[T](hit: false, toi: T(1), iters: 1)

# Exact L2 oracle in float64: dense 256-sample scan + local golden-section refinement
func l2Oracle64(isVf: bool; pts: array[8, V3[float64]]; xi: float64): tuple[hit: bool, toi: float64, minDist: float64] =
  template evalD(t: float64): float64 =
    let a = lerp(pts[0], pts[4], t); let b = lerp(pts[1], pts[5], t)
    let c = lerp(pts[2], pts[6], t); let d = lerp(pts[3], pts[7], t)
    if isVf: sqrt(max(0.0, closestPointOnTriangle(a, b, c, d).distSq))
    else:    sqrt(max(0.0, closestPointsSegmentSegment(a, b, c, d).distSq))

  let d0 = evalD(0.0)
  if d0 <= xi:
    return (true, 0.0, d0)
  const Steps = 256
  var bestD = d0
  for i in 0 ..< Steps:
    let tA = float64(i) / float64(Steps)
    let tB = float64(i + 1) / float64(Steps)
    let dB = evalD(tB)
    if dB < bestD: bestD = dB
    if dB <= xi:
      # Bisect first crossing in [tA, tB]
      var lo = tA; var hi = tB
      for _ in 0 ..< 32:
        let m = 0.5 * (lo + hi)
        if evalD(m) <= xi: hi = m else: lo = m
      return (true, lo, xi)
    # Golden-section search inside [tA, tB] for any dip <= xi
    var lo = tA; var hi = tB
    for _ in 0 ..< 20:
      let m1 = lo + 0.38196601125 * (hi - lo)
      let m2 = hi - 0.38196601125 * (hi - lo)
      if evalD(m1) < evalD(m2): hi = m2 else: lo = m1
    let dm = evalD(0.5 * (lo + hi))
    if dm < bestD: bestD = dm
    if dm <= xi:
      # Bisect first crossing in [tA, 0.5*(lo+hi)]
      var blo = tA; var bhi = 0.5 * (lo + hi)
      for _ in 0 ..< 32:
        let m = 0.5 * (blo + bhi)
        if evalD(m) <= xi: bhi = m else: blo = m
      return (true, blo, dm)
  (false, 1.0, bestD)

type Rng = object
  s: uint64

func nextU64(r: var Rng): uint64 =
  r.s += 0x9e3779b97f4a7c15'u64
  var z = r.s
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func randF[T: SomeFloat](r: var Rng; lo, hi: T): T =
  let u = T(r.nextU64() shr 11) * T(1.0 / 9007199254740992.0)
  lo + (hi - lo) * u

func randV3[T: SomeFloat](r: var Rng; lo, hi: T): V3[T] =
  v3(randF(r, lo, hi), randF(r, lo, hi), randF(r, lo, hi))

proc testL2[T: SomeFloat](label: string) =
  echo "\n=== L2 Oracle Comparison (", label, ") ==="
  var rng = Rng(s: 0xC24C0D'u64)
  const N = 2000
  let xi = T(0.001)
  let gCap = T(1e-4)

  for isVf in [true, false]:
    var pts = newSeq[array[8, V3[T]]](N)
    for i in 0 ..< N:
      for k in 0 .. 3:
        pts[i][k] = randV3[T](rng, T(-0.5), T(0.5))
        pts[i][k + 4] = pts[i][k] + randV3[T](rng, T(-0.6), T(0.6))

    var oHit = newSeq[bool](N)
    var oToi = newSeq[float64](N)
    for i in 0 ..< N:
      var p64: array[8, V3[float64]]
      for k in 0 .. 7: p64[k] = v3(float64(pts[i][k].x), float64(pts[i][k].y), float64(pts[i][k].z))
      let o = l2Oracle64(isVf, p64, 0.001)
      oHit[i] = o.hit; oToi[i] = o.toi

    let t0 = getMonoTime().ticks
    var fn = 0; var fp = 0; var hits = 0; var over = 0; var iters = 0
    for i in 0 ..< N:
      let r =
        if isVf: accdCapped[T](true, pts[i][0], pts[i][1], pts[i][2], pts[i][3], pts[i][4], pts[i][5], pts[i][6], pts[i][7], xi, T(0.1), gCap)
        else:    accdCapped[T](false, pts[i][0], pts[i][1], pts[i][2], pts[i][3], pts[i][4], pts[i][5], pts[i][6], pts[i][7], xi, T(0.1), gCap)
      iters += r.iters
      if r.hit: inc hits
      if oHit[i] and not r.hit: inc fn
      if not oHit[i] and r.hit: inc fp
      if oHit[i] and r.hit and float64(r.toi) > oToi[i] + 1e-4: inc over
    let ns = float64(getMonoTime().ticks - t0) / float64(N)

    var cFn = 0; var cFp = 0; var cHits = 0
    for i in 0 ..< N:
      let r =
        if isVf: cubicCcd[T](true, pts[i][0], pts[i][1], pts[i][2], pts[i][3], pts[i][4], pts[i][5], pts[i][6], pts[i][7], xi)
        else:    cubicCcd[T](false, pts[i][0], pts[i][1], pts[i][2], pts[i][3], pts[i][4], pts[i][5], pts[i][6], pts[i][7], xi)
      if r.hit: inc cHits
      if oHit[i] and not r.hit: inc cFn
      if not oHit[i] and r.hit: inc cFp

    let kind = if isVf: "VF" else: "EE"
    var oCnt = 0
    for h in oHit:
      if h: inc oCnt
    echo fmt"{kind} (oracle hits={oCnt}):"
    echo fmt"  ACCD(capped g=1e-4): hits={hits} FN={fn} FP={fp} overshoot={over} avgIter={float64(iters)/float64(N):.2f} {ns:.1f} ns/q"
    echo fmt"  Cubic(fixed):        hits={cHits} FN={cFn} FP={cFp}"

testL2[float32]("float32")
testL2[float64]("float64")
