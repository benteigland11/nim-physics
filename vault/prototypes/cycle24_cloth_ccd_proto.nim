## Cycle 24 Research Prototype: Swept Thin-Shell / Cloth CCD
## Compares Additive CCD (Li et al. 2021 C-IPC), Tight Inclusion (Wang et al. 2021),
## and Cubic Coplanarity (Provot 1997 / Bridson 2002) across float32 and float64.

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

# ============================================================================
# 1. Exact Primitive Distance Kernels (Ericson 2005 §5.1.5 & §5.1.9, 0-alloc)
# ============================================================================

type
  VfDistResult[T: SomeFloat] = object
    closest: V3[T]
    w0, w1, w2: T
    distSq: T

func closestPointOnTriangle[T: SomeFloat](p, a, b, c: V3[T]): VfDistResult[T] {.inline.} =
  ## Ericson (2005) Real-Time Collision Detection §5.1.5 Voronoi-region method.
  let ab = b - a
  let ac = c - a
  let ap = p - a
  let d1 = dot(ab, ap)
  let d2 = dot(ac, ap)
  if d1 <= T(0) and d2 <= T(0):
    return VfDistResult[T](closest: a, w0: T(1), w1: T(0), w2: T(0), distSq: lenSq(p - a))

  let bp = p - b
  let d3 = dot(ab, bp)
  let d4 = dot(ac, bp)
  if d3 >= T(0) and d4 <= d3:
    return VfDistResult[T](closest: b, w0: T(0), w1: T(1), w2: T(0), distSq: lenSq(p - b))

  let vc = d1 * d4 - d3 * d2
  if vc <= T(0) and d1 >= T(0) and d3 <= T(0):
    let v = d1 / (d1 - d3)
    let q = a + ab * v
    return VfDistResult[T](closest: q, w0: T(1) - v, w1: v, w2: T(0), distSq: lenSq(p - q))

  let cp = p - c
  let d5 = dot(ab, cp)
  let d6 = dot(ac, cp)
  if d6 >= T(0) and d5 <= d6:
    return VfDistResult[T](closest: c, w0: T(0), w1: T(0), w2: T(1), distSq: lenSq(p - c))

  let vb = d5 * d2 - d1 * d6
  if vb <= T(0) and d2 >= T(0) and d6 <= T(0):
    let w = d2 / (d2 - d6)
    let q = a + ac * w
    return VfDistResult[T](closest: q, w0: T(1) - w, w1: T(0), w2: w, distSq: lenSq(p - q))

  let va = d3 * d6 - d5 * d4
  if va <= T(0) and (d4 - d3) >= T(0) and (d5 - d6) >= T(0):
    let w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
    let q = b + (c - b) * w
    return VfDistResult[T](closest: q, w0: T(0), w1: T(1) - w, w2: w, distSq: lenSq(p - q))

  let denom = T(1) / (va + vb + vc)
  let v = vb * denom
  let w = vc * denom
  let u = T(1) - v - w
  let q = a + ab * v + ac * w
  VfDistResult[T](closest: q, w0: u, w1: v, w2: w, distSq: lenSq(p - q))

type
  EeDistResult[T: SomeFloat] = object
    s, t: T
    pA, pB: V3[T]
    distSq: T

func closestPointsSegmentSegment[T: SomeFloat](a0, a1, b0, b1: V3[T]): EeDistResult[T] {.inline.} =
  ## Ericson (2005) §5.1.9 clamped segment-segment closest points.
  let d1 = a1 - a0
  let d2 = b1 - b0
  let r = a0 - b0
  let a = dot(d1, d1)
  let e = dot(d2, d2)
  let f = dot(d2, r)
  let eps = when T is float32: T(1e-12) else: T(1e-24)
  var s, t: T
  if a <= eps and e <= eps:
    s = T(0); t = T(0)
  elif a <= eps:
    s = T(0); t = clamp(f / e, T(0), T(1))
  else:
    let c = dot(d1, r)
    if e <= eps:
      t = T(0); s = clamp(-c / a, T(0), T(1))
    else:
      let b = dot(d1, d2)
      let denom = a * e - b * b
      if denom != T(0):
        s = clamp((b * f - c * e) / denom, T(0), T(1))
      else:
        s = T(0)
      t = (b * s + f) / e
      if t < T(0):
        t = T(0)
        s = clamp(-c / a, T(0), T(1))
      elif t > T(1):
        t = T(1)
        s = clamp((b - c) / a, T(0), T(1))
  let pA = a0 + d1 * s
  let pB = b0 + d2 * t
  EeDistResult[T](s: s, t: t, pA: pA, pB: pB, distSq: lenSq(pA - pB))

# ============================================================================
# 2. Additive CCD (Li et al. 2021 C-IPC, Algorithm 1) — 0-alloc, T: SomeFloat
# ============================================================================

type
  CcdResult[T: SomeFloat] = object
    hit: bool
    toi: T
    u, v: T # VF: (w1, w2) so w0 = 1-u-v; EE: (s, t)
    distAtToi: T
    iters: int

func accdVertexFace[T: SomeFloat](
  v0, f00, f10, f20: V3[T];
  v1, f01, f11, f21: V3[T];
  thickness: T = T(0);
  safety: T = T(0.1);
  tMax: T = T(1);
  maxIters: int = 128;
): CcdResult[T] =
  ## Stencil-local Additive CCD for Vertex-Face (Li et al. 2021, Alg 1).
  var x0 = v3(T(0), T(0), T(0))
  var x1 = f00 - v0
  var x2 = f10 - v0
  var x3 = f20 - v0
  var p0 = v1 - v0
  var p1 = f01 - f00
  var p2 = f11 - f10
  var p3 = f21 - f20

  let pBar = (p0 + p1 + p2 + p3) * T(0.25)
  p0 = p0 - pBar
  p1 = p1 - pBar
  p2 = p2 - pBar
  p3 = p3 - pBar

  let lp = length(p0) + max(length(p1), max(length(p2), length(p3)))
  let xi = max(T(0), thickness)
  let xiSq = xi * xi

  var q = closestPointOnTriangle(x0, x1, x2, x3)
  if q.distSq <= xiSq:
    return CcdResult[T](hit: true, toi: T(0), u: q.w1, v: q.w2, distAtToi: sqrt(max(T(0), q.distSq)), iters: 0)
  if lp <= (when T is float32: T(1e-12) else: T(1e-24)):
    return CcdResult[T](hit: false, toi: tMax, u: q.w1, v: q.w2, distAtToi: sqrt(q.distSq), iters: 0)

  let d0 = sqrt(q.distSq)
  let gap0 = (q.distSq - xiSq) / (d0 + xi)
  let g = safety * gap0
  var t = T(0)
  var tl = (T(1) - safety) * gap0 / lp
  var it = 0

  while it < maxIters:
    inc it
    x0 = x0 + p0 * tl
    x1 = x1 + p1 * tl
    x2 = x2 + p2 * tl
    x3 = x3 + p3 * tl
    q = closestPointOnTriangle(x0, x1, x2, x3)
    let d = sqrt(max(T(0), q.distSq))
    let gap = (q.distSq - xiSq) / max(d + xi, when T is float32: T(1e-30) else: T(1e-300))
    if t > T(0) and gap < g:
      return CcdResult[T](hit: true, toi: t, u: q.w1, v: q.w2, distAtToi: d, iters: it)
    t = t + tl
    if t > tMax:
      return CcdResult[T](hit: false, toi: tMax, u: q.w1, v: q.w2, distAtToi: d, iters: it)
    if gap <= T(0):
      return CcdResult[T](hit: true, toi: t, u: q.w1, v: q.w2, distAtToi: d, iters: it)
    tl = T(0.9) * gap / lp

  CcdResult[T](hit: true, toi: t, u: q.w1, v: q.w2, distAtToi: sqrt(max(T(0), q.distSq)), iters: it)

func accdEdgeEdge[T: SomeFloat](
  a00, a10, b00, b10: V3[T];
  a01, a11, b01, b11: V3[T];
  thickness: T = T(0);
  safety: T = T(0.1);
  tMax: T = T(1);
  maxIters: int = 128;
): CcdResult[T] =
  var x0 = v3(T(0), T(0), T(0))
  var x1 = a10 - a00
  var x2 = b00 - a00
  var x3 = b10 - a00
  var p0 = a01 - a00
  var p1 = a11 - a10
  var p2 = b01 - b00
  var p3 = b11 - b10

  let pBar = (p0 + p1 + p2 + p3) * T(0.25)
  p0 = p0 - pBar
  p1 = p1 - pBar
  p2 = p2 - pBar
  p3 = p3 - pBar

  let lp = max(length(p0), length(p1)) + max(length(p2), length(p3))
  let xi = max(T(0), thickness)
  let xiSq = xi * xi

  var q = closestPointsSegmentSegment(x0, x1, x2, x3)
  if q.distSq <= xiSq:
    return CcdResult[T](hit: true, toi: T(0), u: q.s, v: q.t, distAtToi: sqrt(max(T(0), q.distSq)), iters: 0)
  if lp <= (when T is float32: T(1e-12) else: T(1e-24)):
    return CcdResult[T](hit: false, toi: tMax, u: q.s, v: q.t, distAtToi: sqrt(q.distSq), iters: 0)

  let d0 = sqrt(q.distSq)
  let gap0 = (q.distSq - xiSq) / (d0 + xi)
  let g = safety * gap0
  var t = T(0)
  var tl = (T(1) - safety) * gap0 / lp
  var it = 0

  while it < maxIters:
    inc it
    x0 = x0 + p0 * tl
    x1 = x1 + p1 * tl
    x2 = x2 + p2 * tl
    x3 = x3 + p3 * tl
    q = closestPointsSegmentSegment(x0, x1, x2, x3)
    let d = sqrt(max(T(0), q.distSq))
    let gap = (q.distSq - xiSq) / max(d + xi, when T is float32: T(1e-30) else: T(1e-300))
    if t > T(0) and gap < g:
      return CcdResult[T](hit: true, toi: t, u: q.s, v: q.t, distAtToi: d, iters: it)
    t = t + tl
    if t > tMax:
      return CcdResult[T](hit: false, toi: tMax, u: q.s, v: q.t, distAtToi: d, iters: it)
    if gap <= T(0):
      return CcdResult[T](hit: true, toi: t, u: q.s, v: q.t, distAtToi: d, iters: it)
    tl = T(0.9) * gap / lp

  CcdResult[T](hit: true, toi: t, u: q.s, v: q.t, distAtToi: sqrt(max(T(0), q.distSq)), iters: it)

# ============================================================================
# 3. Tight Inclusion (Wang et al. 2021) — Fixed-stack 0-alloc Min-Heap
# ============================================================================

type
  TiBox[T: SomeFloat] = object
    t0, t1: T
    u0, u1: T
    v0, v1: T

func evalVfCorner[T: SomeFloat](
  v0, f00, f10, f20, v1, f01, f11, f21: V3[T];
  t, u, v: T
): V3[T] {.inline.} =
  let vt = lerp(v0, v1, t)
  let a = lerp(f00, f01, t)
  let b = lerp(f10, f11, t)
  let c = lerp(f20, f21, t)
  let ft = a + (b - a) * u + (c - a) * v
  vt - ft

func evalEeCorner[T: SomeFloat](
  a00, a10, b00, b10, a01, a11, b01, b11: V3[T];
  t, u, v: T
): V3[T] {.inline.} =
  let a0 = lerp(a00, a01, t)
  let a1 = lerp(a10, a11, t)
  let b0 = lerp(b00, b01, t)
  let b1 = lerp(b10, b11, t)
  (a0 + (a1 - a0) * u) - (b0 + (b1 - b0) * v)

func tiBoxOverlapsOrigin[T: SomeFloat](
  isVf: static[bool];
  p00, p10, p20, p30, p01, p11, p21, p31: V3[T];
  b: TiBox[T];
  err: V3[T];
  ms: T;
  boxInside: var bool;
  codomainSpan: var V3[T];
): bool {.inline.} =
  var minV = v3(high(T), high(T), high(T))
  var maxV = v3(-high(T), -high(T), -high(T))
  let ts = [b.t0, b.t1]
  let us = [b.u0, b.u1]
  let vs = [b.v0, b.v1]
  for ti in 0 .. 1:
    for ui in 0 .. 1:
      for vi in 0 .. 1:
        let val =
          when isVf:
            evalVfCorner(p00, p10, p20, p30, p01, p11, p21, p31, ts[ti], us[ui], vs[vi])
          else:
            evalEeCorner(p00, p10, p20, p30, p01, p11, p21, p31, ts[ti], us[ui], vs[vi])
        if val.x < minV.x: minV.x = val.x
        if val.y < minV.y: minV.y = val.y
        if val.z < minV.z: minV.z = val.z
        if val.x > maxV.x: maxV.x = val.x
        if val.y > maxV.y: maxV.y = val.y
        if val.z > maxV.z: maxV.z = val.z
  codomainSpan = maxV - minV
  let ex = err.x + ms
  let ey = err.y + ms
  let ez = err.z + ms
  if minV.x > ex or maxV.x < -ex or minV.y > ey or maxV.y < -ey or minV.z > ez or maxV.z < -ez:
    boxInside = false
    return false
  boxInside = (minV.x >= -ex and maxV.x <= ex and
               minV.y >= -ey and maxV.y <= ey and
               minV.z >= -ez and maxV.z <= ez)
  true

func tiNumericalError[T: SomeFloat](
  isVf: static[bool];
  pts: array[8, V3[T]];
  hasMs: bool;
): V3[T] {.inline.} =
  let filter =
    when T is float64:
      when isVf: (if hasMs: T(7.549516567451064e-15) else: T(6.661338147750939e-15))
      else:      (if hasMs: T(7.105427357601002e-15) else: T(6.217248937900877e-15))
    else:
      when isVf: (if hasMs: T(4.053116e-06) else: T(3.576279e-06))
      else:      (if hasMs: T(3.814698e-06) else: T(3.337861e-06))
  var mx = v3(T(1), T(1), T(1))
  for i in 0 .. 7:
    mx.x = max(mx.x, abs(pts[i].x))
    mx.y = max(mx.y, abs(pts[i].y))
    mx.z = max(mx.z, abs(pts[i].z))
  v3(filter * mx.x * mx.x * mx.x, filter * mx.y * mx.y * mx.y, filter * mx.z * mx.z * mx.z)

func tiCcd[T: SomeFloat](
  isVf: static[bool];
  a0, b0, c0, d0: V3[T];
  a1, b1, c1, d1: V3[T];
  ms: T = T(0);
  tol: T = T(1e-6);
  tMax: T = T(1);
  maxIters: int = 256;
): CcdResult[T] =
  let org = a0
  let p00 = a0 - org; let p10 = b0 - org; let p20 = c0 - org; let p30 = d0 - org
  let p01 = a1 - org; let p11 = b1 - org; let p21 = c1 - org; let p31 = d1 - org
  let err = tiNumericalError[T](isVf, [p00, p10, p20, p30, p01, p11, p21, p31], ms > T(0))

  const Cap = 512
  var heap: array[Cap, TiBox[T]]
  var hLen = 0

  template pushBox(bx: TiBox[T]) =
    if hLen < Cap:
      var idx = hLen
      heap[idx] = bx
      inc hLen
      while idx > 0:
        let par = (idx - 1) shr 1
        if heap[idx].t0 < heap[par].t0:
          swap(heap[idx], heap[par])
          idx = par
        else:
          break

  template popBox(): TiBox[T] =
    let top = heap[0]
    dec hLen
    if hLen > 0:
      heap[0] = heap[hLen]
      var idx = 0
      while true:
        let l = (idx shl 1) + 1
        let r = l + 1
        var sm = idx
        if l < hLen and heap[l].t0 < heap[sm].t0: sm = l
        if r < hLen and heap[r].t0 < heap[sm].t0: sm = r
        if sm != idx:
          swap(heap[idx], heap[sm])
          idx = sm
        else:
          break
    top

  let root = TiBox[T](t0: T(0), t1: tMax, u0: T(0), u1: T(1), v0: T(0), v1: T(1))
  var inside = false
  var span: V3[T]
  if not tiBoxOverlapsOrigin[T](isVf, p00, p10, p20, p30, p01, p11, p21, p31, root, err, ms, inside, span):
    return CcdResult[T](hit: false, toi: tMax, iters: 1)
  pushBox(root)

  var it = 0
  while hLen > 0 and it < maxIters:
    inc it
    let cur = popBox()
    let dt = cur.t1 - cur.t0
    let du = cur.u1 - cur.u0
    let dv = cur.v1 - cur.v0
    if not tiBoxOverlapsOrigin[T](isVf, p00, p10, p20, p30, p01, p11, p21, p31, cur, err, ms, inside, span):
      continue
    if inside or (span.x <= tol and span.y <= tol and span.z <= tol) or (dt <= tol and du <= tol and dv <= tol):
      return CcdResult[T](hit: true, toi: cur.t0, u: (cur.u0 + cur.u1) * T(0.5), v: (cur.v0 + cur.v1) * T(0.5), iters: it)
    if hLen + 2 > Cap:
      return CcdResult[T](hit: true, toi: cur.t0, u: (cur.u0 + cur.u1) * T(0.5), v: (cur.v0 + cur.v1) * T(0.5), iters: it)
    var cA = cur
    var cB = cur
    if dt >= du and dt >= dv:
      let mid = (cur.t0 + cur.t1) * T(0.5)
      cA.t1 = mid; cB.t0 = mid
    elif du >= dv:
      let mid = (cur.u0 + cur.u1) * T(0.5)
      cA.u1 = mid; cB.u0 = mid
    else:
      let mid = (cur.v0 + cur.v1) * T(0.5)
      cA.v1 = mid; cB.v0 = mid
    when isVf:
      if cA.u0 + cA.v0 <= T(1): pushBox(cA)
      if cB.u0 + cB.v0 <= T(1): pushBox(cB)
    else:
      pushBox(cA)
      pushBox(cB)

  if hLen > 0:
    return CcdResult[T](hit: true, toi: heap[0].t0, u: (heap[0].u0 + heap[0].u1) * T(0.5), v: (heap[0].v0 + heap[0].v1) * T(0.5), iters: it)
  CcdResult[T](hit: false, toi: tMax, iters: it)

# ============================================================================
# 4. Naive Cubic Coplanarity Solver (Provot 1997 / Bridson 2002 baseline)
# ============================================================================

func det3[T: SomeFloat](a, b, c: V3[T]): T {.inline.} = dot(a, cross(b, c))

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
      let lo = min(r1, r2)
      let hi = max(r1, r2)
      if lo > T(0) and lo < T(1): pts[nPts] = lo; inc nPts
      if hi > T(0) and hi < T(1) and hi > lo + eps: pts[nPts] = hi; inc nPts
  elif abs(b) > eps:
    let r1 = -c / (T(2) * b)
    if r1 > T(0) and r1 < T(1): pts[nPts] = r1; inc nPts
  pts[nPts] = T(1); inc nPts

  result = 0
  for i in 0 ..< nPts - 1:
    var lo = pts[i]
    var hi = pts[i + 1]
    var flo = evalF(lo)
    var fhi = evalF(hi)
    if abs(flo) <= eps:
      roots[result] = lo; inc result; continue
    if (flo > T(0) and fhi > T(0)) or (flo < T(0) and fhi < T(0)):
      continue
    for _ in 0 ..< 48:
      let mid = (lo + hi) * T(0.5)
      let fm = evalF(mid)
      if (flo <= T(0) and fm <= T(0)) or (flo >= T(0) and fm >= T(0)):
        lo = mid; flo = fm
      else:
        hi = mid; fhi = fm
    roots[result] = (lo + hi) * T(0.5); inc result

func cubicCcd[T: SomeFloat](
  isVf: static[bool];
  a0, b0, c0, d0: V3[T];
  a1, b1, c1, d1: V3[T];
  thickness: T = T(0);
): CcdResult[T] =
  let p00 = b0 - a0; let p10 = c0 - a0; let p20 = d0 - a0
  let v0 = (b1 - a1) - p00
  let v1 = (c1 - a1) - p10
  let v2 = (d1 - a1) - p20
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
    let pa = lerp(a0, a1, t)
    let pb = lerp(b0, b1, t)
    let pc = lerp(c0, c1, t)
    let pd = lerp(d0, d1, t)
    when isVf:
      let q = closestPointOnTriangle(pa, pb, pc, pd)
      if q.distSq <= threshSq:
        return CcdResult[T](hit: true, toi: t, u: q.w1, v: q.w2, distAtToi: sqrt(q.distSq), iters: 1)
    else:
      let q = closestPointsSegmentSegment(pa, pb, pc, pd)
      if q.distSq <= threshSq:
        return CcdResult[T](hit: true, toi: t, u: q.s, v: q.t, distAtToi: sqrt(q.distSq), iters: 1)
  CcdResult[T](hit: false, toi: T(1), iters: 1)

# ============================================================================
# 5. Deterministic PRNG & Test Suite
# ============================================================================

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

proc runSuite[T: SomeFloat](label: string) =
  echo "\n========================================================"
  echo "Precision: ", label
  echo "========================================================"

  block:
    let f0 = v3(T(-0.05), T(-0.05), T(0))
    let f1 = v3(T( 0.05), T(-0.05), T(0))
    let f2 = v3(T( 0.00), T( 0.05), T(0))
    let v0 = v3(T(0), T(0), T( 0.4166667))
    let v1 = v3(T(0), T(0), T(-0.4166667))
    let rAccd0 = accdVertexFace(v0, f0, f1, f2, v1, f0, f1, f2, T(0))
    let rAccdT = accdVertexFace(v0, f0, f1, f2, v1, f0, f1, f2, T(0.002))
    let rTi0   = tiCcd[T](true, v0, f0, f1, f2, v1, f0, f1, f2, T(0))
    let rCub0  = cubicCcd[T](true, v0, f0, f1, f2, v1, f0, f1, f2, T(0))
    echo fmt"T1 VF High-Speed (exact=0.500000, xi=2mm exact=0.497600):"
    echo fmt"  ACCD(xi=0):   hit={rAccd0.hit} toi={float64(rAccd0.toi):.6f} iters={rAccd0.iters}"
    echo fmt"  ACCD(xi=2mm): hit={rAccdT.hit} toi={float64(rAccdT.toi):.6f} iters={rAccdT.iters}"
    echo fmt"  TI(ms=0):     hit={rTi0.hit} toi={float64(rTi0.toi):.6f} iters={rTi0.iters}"
    echo fmt"  Cubic(xi=0):  hit={rCub0.hit} toi={float64(rCub0.toi):.6f}"

  block:
    let a00 = v3(T(-0.5), T(0), T(0.37))
    let a10 = v3(T( 0.5), T(0), T(0.37))
    let a01 = v3(T(-0.5), T(0), T(-0.63))
    let a11 = v3(T( 0.5), T(0), T(-0.63))
    let b0  = v3(T(0), T(-0.5), T(0))
    let b1  = v3(T(0), T( 0.5), T(0))
    let rAccd = accdEdgeEdge(a00, a10, b0, b1, a01, a11, b0, b1, T(0))
    let rTi   = tiCcd[T](false, a00, a10, b0, b1, a01, a11, b0, b1, T(0))
    let rCub  = cubicCcd[T](false, a00, a10, b0, b1, a01, a11, b0, b1, T(0))
    echo fmt"T2 EE Scissor (exact=0.370000):"
    echo fmt"  ACCD:  hit={rAccd.hit} toi={float64(rAccd.toi):.6f} iters={rAccd.iters}"
    echo fmt"  TI:    hit={rTi.hit} toi={float64(rTi.toi):.6f} iters={rTi.iters}"
    echo fmt"  Cubic: hit={rCub.hit} toi={float64(rCub.toi):.6f}"

  block:
    let f0 = v3(T(0), T(0), T(0))
    let f1 = v3(T(1), T(0), T(0))
    let f2 = v3(T(0), T(1), T(0))
    let v0 = v3(T(-0.5), T(0.25), T(0))
    let v1 = v3(T( 0.5), T(0.25), T(0))
    let rAccd = accdVertexFace(v0, f0, f1, f2, v1, f0, f1, f2, T(0))
    let rTi   = tiCcd[T](true, v0, f0, f1, f2, v1, f0, f1, f2, T(0))
    let rCub  = cubicCcd[T](true, v0, f0, f1, f2, v1, f0, f1, f2, T(0))
    echo fmt"T3 Coplanar VF Slide (exact=0.500000, det===0):"
    echo fmt"  ACCD:  hit={rAccd.hit} toi={float64(rAccd.toi):.6f} iters={rAccd.iters}"
    echo fmt"  TI:    hit={rTi.hit} toi={float64(rTi.toi):.6f} iters={rTi.iters}"
    echo fmt"  Cubic: hit={rCub.hit} toi={float64(rCub.toi):.6f}  <-- EXPECTED FALSE NEGATIVE"

  block:
    let big = v3(T(1e5), T(-1e5), T(1e5))
    let f0 = big + v3(T(-0.05), T(-0.05), T(0))
    let f1 = big + v3(T( 0.05), T(-0.05), T(0))
    let f2 = big + v3(T( 0.00), T( 0.05), T(0))
    let v0 = big + v3(T(0), T(0), T( 0.5))
    let v1 = big + v3(T(0), T(0), T(-0.5))
    let rAccd = accdVertexFace(v0, f0, f1, f2, v1, f0, f1, f2, T(0.002))
    let rTi   = tiCcd[T](true, v0, f0, f1, f2, v1, f0, f1, f2, T(0.002))
    echo fmt"T4 Large Coords (1e5 m, exact xi=2mm -> 0.498000):"
    echo fmt"  ACCD: hit={rAccd.hit} toi={float64(rAccd.toi):.6f} iters={rAccd.iters}"
    echo fmt"  TI:   hit={rTi.hit} toi={float64(rTi.toi):.6f} iters={rTi.iters}"

  block:
    var rng = Rng(s: 0xC24C0D'u64)
    const N = 2000
    let xi = T(0.001)

    for isVf in [true, false]:
      var vfPts = newSeq[array[8, V3[T]]](N)
      for i in 0 ..< N:
        for k in 0 .. 3:
          vfPts[i][k] = randV3[T](rng, T(-0.5), T(0.5))
          vfPts[i][k + 4] = vfPts[i][k] + randV3[T](rng, T(-0.6), T(0.6))

      # Ground-truth oracle: float64 Tight Inclusion with ms = 0.001
      var oracleHit = newSeq[bool](N)
      var oracleToi = newSeq[float64](N)
      for i in 0 ..< N:
        template to64(p: V3[T]): V3[float64] = v3(float64(p.x), float64(p.y), float64(p.z))
        let o =
          if isVf:
            tiCcd[float64](true, to64(vfPts[i][0]), to64(vfPts[i][1]), to64(vfPts[i][2]), to64(vfPts[i][3]),
                           to64(vfPts[i][4]), to64(vfPts[i][5]), to64(vfPts[i][6]), to64(vfPts[i][7]),
                           0.001, 1e-6, 1.0, 512)
          else:
            tiCcd[float64](false, to64(vfPts[i][0]), to64(vfPts[i][1]), to64(vfPts[i][2]), to64(vfPts[i][3]),
                           to64(vfPts[i][4]), to64(vfPts[i][5]), to64(vfPts[i][6]), to64(vfPts[i][7]),
                           0.001, 1e-6, 1.0, 512)
        oracleHit[i] = o.hit
        oracleToi[i] = o.toi

      when defined(nimAllocStats):
        let aBeforeAccd = getAllocStats()
      let t0Accd = getMonoTime().ticks
      var accdFn = 0; var accdFp = 0; var accdHit = 0; var accdIters = 0; var accdOvershoot = 0
      for i in 0 ..< N:
        let r =
          if isVf: accdVertexFace(vfPts[i][0], vfPts[i][1], vfPts[i][2], vfPts[i][3], vfPts[i][4], vfPts[i][5], vfPts[i][6], vfPts[i][7], xi)
          else:    accdEdgeEdge(vfPts[i][0], vfPts[i][1], vfPts[i][2], vfPts[i][3], vfPts[i][4], vfPts[i][5], vfPts[i][6], vfPts[i][7], xi)
        accdIters += r.iters
        if r.hit: inc accdHit
        if oracleHit[i] and not r.hit: inc accdFn
        if not oracleHit[i] and r.hit: inc accdFp
        if oracleHit[i] and r.hit and float64(r.toi) > oracleToi[i] + 1e-3: inc accdOvershoot
      let nsAccd = float64(getMonoTime().ticks - t0Accd) / float64(N)
      when defined(nimAllocStats):
        let aAfterAccd = getAllocStats()
        let allocsAccd = $(aAfterAccd - aBeforeAccd)
      else:
        let allocsAccd = "n/a"

      when defined(nimAllocStats):
        let aBeforeTi = getAllocStats()
      let t0Ti = getMonoTime().ticks
      var tiFn = 0; var tiFp = 0; var tiHit = 0; var tiIters = 0
      for i in 0 ..< N:
        let r =
          if isVf: tiCcd[T](true, vfPts[i][0], vfPts[i][1], vfPts[i][2], vfPts[i][3], vfPts[i][4], vfPts[i][5], vfPts[i][6], vfPts[i][7], xi)
          else:    tiCcd[T](false, vfPts[i][0], vfPts[i][1], vfPts[i][2], vfPts[i][3], vfPts[i][4], vfPts[i][5], vfPts[i][6], vfPts[i][7], xi)
        tiIters += r.iters
        if r.hit: inc tiHit
        if oracleHit[i] and not r.hit: inc tiFn
        if not oracleHit[i] and r.hit: inc tiFp
      let nsTi = float64(getMonoTime().ticks - t0Ti) / float64(N)
      when defined(nimAllocStats):
        let aAfterTi = getAllocStats()
        let allocsTi = $(aAfterTi - aBeforeTi)
      else:
        let allocsTi = "n/a"

      let t0Cub = getMonoTime().ticks
      var cubFn = 0; var cubFp = 0; var cubHit = 0
      for i in 0 ..< N:
        let r =
          if isVf: cubicCcd[T](true, vfPts[i][0], vfPts[i][1], vfPts[i][2], vfPts[i][3], vfPts[i][4], vfPts[i][5], vfPts[i][6], vfPts[i][7], xi)
          else:    cubicCcd[T](false, vfPts[i][0], vfPts[i][1], vfPts[i][2], vfPts[i][3], vfPts[i][4], vfPts[i][5], vfPts[i][6], vfPts[i][7], xi)
        if r.hit: inc cubHit
        if oracleHit[i] and not r.hit: inc cubFn
        if not oracleHit[i] and r.hit: inc cubFp
      let nsCub = float64(getMonoTime().ticks - t0Cub) / float64(N)

      let kind = if isVf: "VF" else: "EE"
      echo fmt"T5 Random {N} {kind} (xi=1mm):"
      echo fmt"  ACCD:  hits={accdHit} FN={accdFn} FP={accdFp} overshoot={accdOvershoot} avgIter={float64(accdIters)/float64(N):.2f} {nsAccd:.1f} ns/q allocs={allocsAccd}"
      echo fmt"  TI:    hits={tiHit} FN={tiFn} FP={tiFp} avgIter={float64(tiIters)/float64(N):.2f} {nsTi:.1f} ns/q allocs={allocsTi}"
      echo fmt"  Cubic: hits={cubHit} FN={cubFn} FP={cubFp} {nsCub:.1f} ns/q"

runSuite[float32]("float32")
runSuite[float64]("float64")
