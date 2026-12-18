## Zero-allocation Swept Thin-Shell Continuous Collision Detection (VF & EE)
## parameterized over `T: SomeFloat`.
##
## Implements:
## - Ericson (2005) §5.1.5 Voronoi-region `closestPointOnTriangle`
## - Ericson (2005) §5.1.9 clamped `closestPointsSegmentSegment`
## - Capped-gap Additive CCD (Li et al. 2021 C-IPC): `accdVertexFace`, `accdEdgeEdge`
## - Fixed-stack Tight Inclusion (Wang et al. 2021): `tiVertexFace`, `tiEdgeEdge`

import std/math

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  ClosestTriResult*[T: SomeFloat] = object
    point*: Vec3[T]
    bary*: array[3, T]
    distSq*: T

  ClosestSegResult*[T: SomeFloat] = object
    pointA*, pointB*: Vec3[T]
    s*, t*, distSq*: T

  CcdHit*[T: SomeFloat] = object
    hit*: bool
    toi*: T
    iters*: int
    normal*: Vec3[T]
    bary*: array[3, T]
    s*, t*: T

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func zeroVec3*[T: SomeFloat](): Vec3[T] {.inline.} =
  vec3(T(0), T(0), T(0))

func `+`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.x + b.x, a.y + b.y, a.z + b.z)

func `-`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.x - b.x, a.y - b.y, a.z - b.z)

func `*`*[T: SomeFloat](a: Vec3[T]; s: T): Vec3[T] {.inline.} =
  vec3(a.x * s, a.y * s, a.z * s)

func dot*[T: SomeFloat](a, b: Vec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func cross*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(
    a.y * b.z - a.z * b.y,
    a.z * b.x - a.x * b.z,
    a.x * b.y - a.y * b.x,
  )

func lengthSq*[T: SomeFloat](a: Vec3[T]): T {.inline.} =
  dot(a, a)

func length*[T: SomeFloat](a: Vec3[T]): T {.inline.} =
  sqrt(max(T(0), lengthSq(a)))

func lerpVec3[T: SomeFloat](a, b: Vec3[T]; t: T): Vec3[T] {.inline.} =
  a + (b - a) * t

func safeUnitNormal[T: SomeFloat](v, fallbackA, fallbackB: Vec3[T]): Vec3[T] {.inline.} =
  let epsSq = when T is float32: T(1e-18) else: T(1e-30)
  let lsq = lengthSq(v)
  if lsq > epsSq:
    return v * (T(1) / sqrt(lsq))
  let fb = cross(fallbackA, fallbackB)
  let fbSq = lengthSq(fb)
  if fbSq > epsSq:
    return fb * (T(1) / sqrt(fbSq))
  vec3(T(0), T(1), T(0))

func closestPointOnTriangle*[T: SomeFloat](p, a, b, c: Vec3[T]): ClosestTriResult[T] {.inline.} =
  ## Ericson (2005) Real-Time Collision Detection §5.1.5 Voronoi-region closest point.
  let ab = b - a
  let ac = c - a
  let ap = p - a
  let d1 = dot(ab, ap)
  let d2 = dot(ac, ap)
  if d1 <= T(0) and d2 <= T(0):
    return ClosestTriResult[T](point: a, bary: [T(1), T(0), T(0)], distSq: lengthSq(p - a))

  let bp = p - b
  let d3 = dot(ab, bp)
  let d4 = dot(ac, bp)
  if d3 >= T(0) and d4 <= d3:
    return ClosestTriResult[T](point: b, bary: [T(0), T(1), T(0)], distSq: lengthSq(p - b))

  let vc = d1 * d4 - d3 * d2
  if vc <= T(0) and d1 >= T(0) and d3 <= T(0):
    let v = d1 / (d1 - d3)
    let q = a + ab * v
    return ClosestTriResult[T](point: q, bary: [T(1) - v, v, T(0)], distSq: lengthSq(p - q))

  let cp = p - c
  let d5 = dot(ab, cp)
  let d6 = dot(ac, cp)
  if d6 >= T(0) and d5 <= d6:
    return ClosestTriResult[T](point: c, bary: [T(0), T(0), T(1)], distSq: lengthSq(p - c))

  let vb = d5 * d2 - d1 * d6
  if vb <= T(0) and d2 >= T(0) and d6 <= T(0):
    let w = d2 / (d2 - d6)
    let q = a + ac * w
    return ClosestTriResult[T](point: q, bary: [T(1) - w, T(0), w], distSq: lengthSq(p - q))

  let va = d3 * d6 - d5 * d4
  if va <= T(0) and (d4 - d3) >= T(0) and (d5 - d6) >= T(0):
    let w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
    let q = b + (c - b) * w
    return ClosestTriResult[T](point: q, bary: [T(0), T(1) - w, w], distSq: lengthSq(p - q))

  let denom = T(1) / (va + vb + vc)
  let v = vb * denom
  let w = vc * denom
  let u = T(1) - v - w
  let q = a + ab * v + ac * w
  ClosestTriResult[T](point: q, bary: [u, v, w], distSq: lengthSq(p - q))

func closestPointsSegmentSegment*[T: SomeFloat](a0, a1, b0, b1: Vec3[T]): ClosestSegResult[T] {.inline.} =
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
      s = if denom != T(0): clamp((b * f - c * e) / denom, T(0), T(1)) else: T(0)
      t = (b * s + f) / e
      if t < T(0):
        t = T(0); s = clamp(-c / a, T(0), T(1))
      elif t > T(1):
        t = T(1); s = clamp((b - c) / a, T(0), T(1))
  let pA = a0 + d1 * s
  let pB = b0 + d2 * t
  ClosestSegResult[T](pointA: pA, pointB: pB, s: s, t: t, distSq: lengthSq(pA - pB))

func makeHitAtToi[T: SomeFloat](
  isVf: static[bool];
  hit: bool;
  toi: T;
  iters: int;
  a0, b0, c0, d0, a1, b1, c1, d1: Vec3[T];
): CcdHit[T] {.inline.} =
  let org = a0
  let x0 = lerpVec3(zeroVec3[T](), a1 - org, toi)
  let x1 = lerpVec3(b0 - org, b1 - org, toi)
  let x2 = lerpVec3(c0 - org, c1 - org, toi)
  let x3 = lerpVec3(d0 - org, d1 - org, toi)
  when isVf:
    let q = closestPointOnTriangle(x0, x1, x2, x3)
    let n = safeUnitNormal(x0 - q.point, x2 - x1, x3 - x1)
    CcdHit[T](
      hit: hit,
      toi: toi,
      iters: iters,
      normal: n,
      bary: q.bary,
      s: q.bary[1],
      t: q.bary[2],
    )
  else:
    let q = closestPointsSegmentSegment(x0, x1, x2, x3)
    let n = safeUnitNormal(q.pointA - q.pointB, x1 - x0, x3 - x2)
    CcdHit[T](
      hit: hit,
      toi: toi,
      iters: iters,
      normal: n,
      bary: [T(0), T(0), T(0)],
      s: q.s,
      t: q.t,
    )

func accdCore[T: SomeFloat](
  isVf: static[bool];
  a0, b0, c0, d0, a1, b1, c1, d1: Vec3[T];
  thickness, gapFactor, gapCap: T;
  maxIters: int;
): CcdHit[T] =
  ## Capped-gap Additive CCD (Li et al. 2021) with local origin subtraction for
  ## large-coordinate stability and strictly conservative lower-bound TOI.
  var x0 = zeroVec3[T]()
  var x1 = b0 - a0
  var x2 = c0 - a0
  var x3 = d0 - a0
  var p0 = a1 - a0
  var p1 = b1 - b0
  var p2 = c1 - c0
  var p3 = d1 - d0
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
  if q.distSq <= xiSq:
    return makeHitAtToi[T](isVf, true, T(0), 0, a0, b0, c0, d0, a1, b1, c1, d1)
  let lpEps = when T is float32: T(1e-12) else: T(1e-24)
  if lp <= lpEps:
    return CcdHit[T](hit: false, toi: T(1), iters: 0)

  let d0s = sqrt(q.distSq)
  let gap0 = (q.distSq - xiSq) / (d0s + xi)
  let g = min(gapFactor * gap0, gapCap)
  var t = T(0)
  var tl = (gap0 - g) / lp
  var it = 0
  let denomMin = when T is float32: T(1e-30) else: T(1e-300)

  while it < maxIters:
    inc it
    x0 = x0 + p0 * tl
    x1 = x1 + p1 * tl
    x2 = x2 + p2 * tl
    x3 = x3 + p3 * tl
    q = evalDist()
    let d = sqrt(max(T(0), q.distSq))
    let gap = (q.distSq - xiSq) / max(d + xi, denomMin)
    if t > T(0) and gap < g:
      return makeHitAtToi[T](isVf, true, t, it, a0, b0, c0, d0, a1, b1, c1, d1)
    t = t + tl
    if t > T(1):
      return CcdHit[T](hit: false, toi: T(1), iters: it)
    if gap <= T(0):
      return makeHitAtToi[T](isVf, true, t, it, a0, b0, c0, d0, a1, b1, c1, d1)
    tl = T(0.9) * gap / lp

  makeHitAtToi[T](isVf, true, t, it, a0, b0, c0, d0, a1, b1, c1, d1)

func accdVertexFace*[T: SomeFloat](
  v0, a0, b0, c0, v1, a1, b1, c1: Vec3[T];
  thickness: T;
  gapFactor: T = T(0.1);
  gapCap: T = T(1e-4);
  maxIters: int = 64;
): CcdHit[T] =
  accdCore[T](true, v0, a0, b0, c0, v1, a1, b1, c1, thickness, gapFactor, gapCap, maxIters)

func accdEdgeEdge*[T: SomeFloat](
  a0, b0, c0, d0, a1, b1, c1, d1: Vec3[T];
  thickness: T;
  gapFactor: T = T(0.1);
  gapCap: T = T(1e-4);
  maxIters: int = 64;
): CcdHit[T] =
  accdCore[T](false, a0, b0, c0, d0, a1, b1, c1, d1, thickness, gapFactor, gapCap, maxIters)

# ============================================================================
# Fixed-Stack Tight Inclusion (Wang et al. 2021, zero heap allocations)
# ============================================================================

type
  TiBox[T: SomeFloat] = object
    t0, t1, u0, u1, v0, v1: T

func evalVfCorner[T: SomeFloat](
  v0, f00, f10, f20, v1, f01, f11, f21: Vec3[T];
  t, u, v: T;
): Vec3[T] {.inline.} =
  let vt = lerpVec3(v0, v1, t)
  let a = lerpVec3(f00, f01, t)
  let b = lerpVec3(f10, f11, t)
  let c = lerpVec3(f20, f21, t)
  vt - (a + (b - a) * u + (c - a) * v)

func evalEeCorner[T: SomeFloat](
  a00, a10, b00, b10, a01, a11, b01, b11: Vec3[T];
  t, u, v: T;
): Vec3[T] {.inline.} =
  let a0 = lerpVec3(a00, a01, t)
  let a1 = lerpVec3(a10, a11, t)
  let b0 = lerpVec3(b00, b01, t)
  let b1 = lerpVec3(b10, b11, t)
  (a0 + (a1 - a0) * u) - (b0 + (b1 - b0) * v)

func tiBoxOverlapsOrigin[T: SomeFloat](
  isVf: static[bool];
  p00, p10, p20, p30, p01, p11, p21, p31: Vec3[T];
  b: TiBox[T];
  err: Vec3[T];
  ms: T;
  boxInside: var bool;
  codomainSpan: var Vec3[T];
): bool {.inline.} =
  var minV = vec3(high(T), high(T), high(T))
  var maxV = vec3(-high(T), -high(T), -high(T))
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
  pts: array[8, Vec3[T]];
  hasMs: bool;
): Vec3[T] {.inline.} =
  let filter =
    when T is float64:
      when isVf: (if hasMs: T(7.549516567451064e-15) else: T(6.661338147750939e-15))
      else:      (if hasMs: T(7.105427357601002e-15) else: T(6.217248937900877e-15))
    else:
      when isVf: (if hasMs: T(4.053116e-06) else: T(3.576279e-06))
      else:      (if hasMs: T(3.814698e-06) else: T(3.337861e-06))
  var mx = vec3(T(1), T(1), T(1))
  for i in 0 .. 7:
    mx.x = max(mx.x, abs(pts[i].x))
    mx.y = max(mx.y, abs(pts[i].y))
    mx.z = max(mx.z, abs(pts[i].z))
  vec3(filter * mx.x * mx.x * mx.x, filter * mx.y * mx.y * mx.y, filter * mx.z * mx.z * mx.z)

func tiCore[T: SomeFloat](
  isVf: static[bool];
  a0, b0, c0, d0, a1, b1, c1, d1: Vec3[T];
  thickness, tol: T;
  maxIters: int;
  stackCap: static[int] = 512;
): CcdHit[T] =
  let org = a0
  let p00 = zeroVec3[T]()
  let p10 = b0 - org
  let p20 = c0 - org
  let p30 = d0 - org
  let p01 = a1 - org
  let p11 = b1 - org
  let p21 = c1 - org
  let p31 = d1 - org
  let ms = max(T(0), thickness)
  let err = tiNumericalError[T](isVf, [p00, p10, p20, p30, p01, p11, p21, p31], ms > T(0))

  var heap: array[stackCap, TiBox[T]]
  var hLen = 0

  template pushBox(bx: TiBox[T]) =
    if hLen < stackCap:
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

  let root = TiBox[T](t0: T(0), t1: T(1), u0: T(0), u1: T(1), v0: T(0), v1: T(1))
  var inside = false
  var span: Vec3[T]
  if not tiBoxOverlapsOrigin[T](isVf, p00, p10, p20, p30, p01, p11, p21, p31, root, err, ms, inside, span):
    return CcdHit[T](hit: false, toi: T(1), iters: 1)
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
      return makeHitAtToi[T](isVf, true, cur.t0, it, a0, b0, c0, d0, a1, b1, c1, d1)
    if hLen + 2 > stackCap:
      return makeHitAtToi[T](isVf, true, cur.t0, it, a0, b0, c0, d0, a1, b1, c1, d1)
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
    return makeHitAtToi[T](isVf, true, heap[0].t0, it, a0, b0, c0, d0, a1, b1, c1, d1)
  CcdHit[T](hit: false, toi: T(1), iters: it)

func tiVertexFace*[T: SomeFloat](
  v0, a0, b0, c0, v1, a1, b1, c1: Vec3[T];
  thickness: T = T(0);
  tol: T = T(1e-6);
  maxIters: int = 256;
  stackCap: static[int] = 512;
): CcdHit[T] =
  tiCore[T](true, v0, a0, b0, c0, v1, a1, b1, c1, thickness, tol, maxIters, stackCap)

func tiEdgeEdge*[T: SomeFloat](
  a0, b0, c0, d0, a1, b1, c1, d1: Vec3[T];
  thickness: T = T(0);
  tol: T = T(1e-6);
  maxIters: int = 256;
  stackCap: static[int] = 512;
): CcdHit[T] =
  tiCore[T](false, a0, b0, c0, d0, a1, b1, c1, d1, thickness, tol, maxIters, stackCap)
