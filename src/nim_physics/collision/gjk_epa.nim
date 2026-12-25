## 3D GJK closest-points and float64-promoted EPA penetration depth
## parameterized over `T: SomeFloat`.
##
## Key numerical guarantees (Vault Notes 003 & 011):
## - Exact Voronoi-region simplex closest-point subalgorithm (1..4 vertices)
##   with witness-point barycentric tracking.
## - Strict monotonicity guard in GJK to prevent float32 oscillation.
## - EPA internal polytope promoted to float64 with centroid-outward initial
##   tetrahedron orientation and strict CCW horizon winding (no normal flipping).
## - Two-stage Jolt-style convex-margin query with local-origin shifting at
##   `xfA.translation` for full precision even at 10,000+ m world offsets.

import std/math
import ../math/[scalar, vec3, transform]
import ./shapes

type
  SupportFn*[T: SomeFloat] = proc (dir: Vec3[T]): Vec3[T] {.closure.}
  SupportCtxFn[T: SomeFloat] = proc (dir: Vec3[T]; ctx: pointer): Vec3[T] {.nimcall, gcsafe.}
  ShapeSupportCtx[T: SomeFloat] = object
    shape: ptr ConvexShape[T]
    xf: Transform[T]
    origin: Vec3[T]

  GjkSimplexVertex*[T: SomeFloat] = object
    p*, pA*, pB*: Vec3[T]

  GjkResult*[T: SomeFloat] = object
    intersecting*: bool
    distance*: T
    pointA*, pointB*, normal*: Vec3[T]
    simplex*: array[4, GjkSimplexVertex[T]]
    simplexCount*: int
    iterations*: int

  EpaStatus* = enum
    esConverged
    esMaxIterations
    esDegenerate

  EpaResult*[T: SomeFloat] = object
    status*: EpaStatus
    normal*: Vec3[T] ## Unit vector from A to B (translating B by +normal*depth separates)
    depth*: T
    pointA*, pointB*: Vec3[T]
    iterations*: int

func toVec64[T: SomeFloat](v: Vec3[T]): Vec3[float64] {.inline.} =
  vec3(float64(v.x), float64(v.y), float64(v.z))

func fromVec64[T: SomeFloat](v: Vec3[float64]): Vec3[T] {.inline.} =
  vec3(T(v.x), T(v.y), T(v.z))

proc closureSupportShim[T: SomeFloat](dir: Vec3[T]; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
  let fn = cast[ptr SupportFn[T]](ctx)
  fn[](dir)

proc shapeCoreSupportShim[T: SomeFloat](dir: Vec3[T]; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
  let c = cast[ptr ShapeSupportCtx[T]](ctx)
  supportCoreWorld(c[].shape[], c[].xf, dir, c[].origin)

proc shapeOuterSupportShim[T: SomeFloat](dir: Vec3[T]; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
  let c = cast[ptr ShapeSupportCtx[T]](ctx)
  supportWorld(c[].shape[], c[].xf, dir, c[].origin)

proc queryMinkowskiCtx[T: SomeFloat](
  suppA: SupportCtxFn[T]; ctxA: pointer;
  suppB: SupportCtxFn[T]; ctxB: pointer;
  dir: Vec3[T];
): GjkSimplexVertex[T] {.inline.} =
  let pA = suppA(dir, ctxA)
  let pB = suppB(-dir, ctxB)
  GjkSimplexVertex[T](p: pA - pB, pA: pA, pB: pB)

func closestOnSegment[T: SomeFloat](
  a, b: GjkSimplexVertex[T];
): tuple[v: Vec3[T], verts: array[4, GjkSimplexVertex[T]], weights: array[4, T], count: int] =
  let ab = b.p - a.p
  let abSq = dot(ab, ab)
  if abSq <= eps[T]() * eps[T]():
    result.v = a.p
    result.verts[0] = a
    result.weights[0] = T(1)
    result.count = 1
    return
  let t = dot(-a.p, ab) / abSq
  if t <= T(0):
    result.v = a.p
    result.verts[0] = a
    result.weights[0] = T(1)
    result.count = 1
  elif t >= T(1):
    result.v = b.p
    result.verts[0] = b
    result.weights[0] = T(1)
    result.count = 1
  else:
    result.v = a.p + ab * t
    result.verts[0] = a
    result.verts[1] = b
    result.weights[0] = T(1) - t
    result.weights[1] = t
    result.count = 2

func closestOnTriangle[T: SomeFloat](
  a, b, c: GjkSimplexVertex[T];
): tuple[v: Vec3[T], verts: array[4, GjkSimplexVertex[T]], weights: array[4, T], count: int] =
  ## Ericson RTCD §5.1.5 exact Voronoi closest point on triangle (a, b, c) to origin.
  let ab = b.p - a.p
  let ac = c.p - a.p
  let ao = -a.p

  let d1 = dot(ab, ao)
  let d2 = dot(ac, ao)
  if d1 <= T(0) and d2 <= T(0):
    result.v = a.p
    result.verts[0] = a
    result.weights[0] = T(1)
    result.count = 1
    return

  let bo = -b.p
  let d3 = dot(ab, bo)
  let d4 = dot(ac, bo)
  if d3 >= T(0) and d4 <= d3:
    result.v = b.p
    result.verts[0] = b
    result.weights[0] = T(1)
    result.count = 1
    return

  let vc = d1 * d4 - d3 * d2
  if vc <= T(0) and d1 >= T(0) and d3 <= T(0):
    let denom = d1 - d3
    let v = if abs(denom) > T(0): d1 / denom else: T(0)
    result.v = a.p + ab * v
    result.verts[0] = a
    result.verts[1] = b
    result.weights[0] = T(1) - v
    result.weights[1] = v
    result.count = 2
    return

  let co = -c.p
  let d5 = dot(ab, co)
  let d6 = dot(ac, co)
  if d6 >= T(0) and d5 <= d6:
    result.v = c.p
    result.verts[0] = c
    result.weights[0] = T(1)
    result.count = 1
    return

  let vb = d5 * d2 - d1 * d6
  if vb <= T(0) and d2 >= T(0) and d6 <= T(0):
    let denom = d2 - d6
    let w = if abs(denom) > T(0): d2 / denom else: T(0)
    result.v = a.p + ac * w
    result.verts[0] = a
    result.verts[1] = c
    result.weights[0] = T(1) - w
    result.weights[1] = w
    result.count = 2
    return

  let va = d3 * d6 - d5 * d4
  if va <= T(0) and (d4 - d3) >= T(0) and (d5 - d6) >= T(0):
    let denom = (d4 - d3) + (d5 - d6)
    let w = if abs(denom) > T(0): (d4 - d3) / denom else: T(0)
    result.v = b.p + (c.p - b.p) * w
    result.verts[0] = b
    result.verts[1] = c
    result.weights[0] = T(1) - w
    result.weights[1] = w
    result.count = 2
    return

  let denomSum = va + vb + vc
  if abs(denomSum) <= eps[T]() * eps[T]():
    # Degenerate triangle: fall back to closest of the 3 edges.
    let e0 = closestOnSegment(a, b)
    let e1 = closestOnSegment(b, c)
    let e2 = closestOnSegment(c, a)
    let d0 = lengthSq(e0.v)
    let d1s = lengthSq(e1.v)
    let d2s = lengthSq(e2.v)
    if d0 <= d1s and d0 <= d2s: return e0
    elif d1s <= d2s: return e1
    else: return e2

  let invDenom = T(1) / denomSum
  let v = vb * invDenom
  let w = vc * invDenom
  let u = T(1) - v - w
  result.v = a.p * u + b.p * v + c.p * w
  result.verts[0] = a
  result.verts[1] = b
  result.verts[2] = c
  result.weights[0] = u
  result.weights[1] = v
  result.weights[2] = w
  result.count = 3

func pointOutsidePlane[T: SomeFloat](a, b, c, opp: Vec3[T]): int {.inline.} =
  ## Returns 1 if origin is strictly outside plane (a,b,c) relative to `opp`,
  ## -1 if inside/on, 0 if tetrahedron is degenerate (coplanar).
  ## Scale-aware signed-volume degeneracy test prevents coplanar 4-simplices
  ## on box faces from falsely reporting origin containment.
  let n = cross(b - a, c - a)
  let nLenSq = dot(n, n)
  let signO = dot(-a, n)
  let signD = dot(opp - a, n)
  let scale = max(T(1), max(lengthSq(opp - a), lengthSq(-a)))
  let coplanarTolSq = nLenSq * scale * (eps[T]() * eps[T]() * T(16))
  if signD * signD <= coplanarTolSq:
    return 0
  if signO * signD < T(0): 1 else: -1

func closestOnTetrahedron[T: SomeFloat](
  a, b, c, d: GjkSimplexVertex[T];
): tuple[inside: bool, v: Vec3[T], verts: array[4, GjkSimplexVertex[T]], weights: array[4, T], count: int] =
  let faces: array[4, tuple[i, j, k, l: GjkSimplexVertex[T]]] = [
    (a, b, c, d),
    (a, c, d, b),
    (a, d, b, c),
    (b, d, c, a),
  ]

  var anyOutside = false
  var anyDegenerate = false
  var bestSq = T(Inf)
  var bestV = zeroVec3[T]()
  var bestVerts: array[4, GjkSimplexVertex[T]]
  var bestWeights: array[4, T]
  var bestCount = 0

  for f in faces:
    let side = pointOutsidePlane(f.i.p, f.j.p, f.k.p, f.l.p)
    if side == 0:
      anyDegenerate = true
    if side >= 0:
      if side == 1:
        anyOutside = true
      let tri = closestOnTriangle(f.i, f.j, f.k)
      let sq = lengthSq(tri.v)
      if sq < bestSq:
        bestSq = sq
        bestV = tri.v
        bestVerts = tri.verts
        bestWeights = tri.weights
        bestCount = tri.count

  if not anyOutside and not anyDegenerate:
    result.inside = true
    result.v = zeroVec3[T]()
    result.verts = [a, b, c, d]
    result.weights = [T(0.25), T(0.25), T(0.25), T(0.25)]
    result.count = 4
    return

  result.inside = false
  result.v = bestV
  result.verts = bestVerts
  result.weights = bestWeights
  result.count = bestCount

proc gjkClosestPointsCtx[T: SomeFloat](
  suppA: SupportCtxFn[T]; ctxA: pointer;
  suppB: SupportCtxFn[T]; ctxB: pointer;
  initDir: Vec3[T] = zeroVec3[T]();
  relTol: T = T(0);
  absTol: T = T(0);
  maxIter: int = 64;
): GjkResult[T] =
  ## Runs 3D GJK on Minkowski difference `A - B`.
  ## Returns exact witness points `pointA, pointB`, `distance`, and unit
  ## `normal` pointing from A to B when separated, or `intersecting = true`
  ## with an origin-containing simplex ready for `epaPenetration`.
  let rTol = if relTol > T(0): relTol else: sqrt(eps[T]()) * T(10)
  let aTol = if absTol > T(0): absTol else: sqrt(eps[T]())
  let aTolSq = aTol * aTol
  let rTolSq = rTol * rTol

  var dir = if lengthSq(initDir) > T(0): initDir else: vec3(T(1), T(0), T(0))
  var simplex: array[4, GjkSimplexVertex[T]]
  var weights: array[4, T]
  simplex[0] = queryMinkowskiCtx(suppA, ctxA, suppB, ctxB, dir)
  weights[0] = T(1)
  var count = 1
  var v = simplex[0].p
  var vLenSq = lengthSq(v)

  if vLenSq <= aTolSq:
    return GjkResult[T](
      intersecting: true,
      distance: T(0),
      pointA: simplex[0].pA,
      pointB: simplex[0].pB,
      normal: zeroVec3[T](),
      simplex: simplex,
      simplexCount: 1,
      iterations: 1,
    )

  var iter = 0
  while iter < maxIter:
    inc iter
    let searchDir = -v
    let w = queryMinkowskiCtx(suppA, ctxA, suppB, ctxB, searchDir)

    # Duplicate vertex guard
    var dup = false
    for i in 0 ..< count:
      if lengthSq(w.p - simplex[i].p) <= aTolSq * T(0.01):
        dup = true
        break

    # Van den Bergen convergence check: v.v - v.w <= relTol^2 * v.v
    let vw = dot(v, w.p)
    if dup or (vLenSq - vw <= rTolSq * vLenSq):
      break

    simplex[count] = w
    inc count

    var inside = false
    var nextV = v
    var nextVerts = simplex
    var nextWeights = weights
    var nextCount = count

    case count
    of 2:
      let r = closestOnSegment(simplex[0], simplex[1])
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
    of 3:
      let r = closestOnTriangle(simplex[0], simplex[1], simplex[2])
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
    of 4:
      let r = closestOnTetrahedron(simplex[0], simplex[1], simplex[2], simplex[3])
      inside = r.inside
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
    else:
      discard

    let nextLenSq = lengthSq(nextV)
    if inside or nextLenSq <= aTolSq:
      return GjkResult[T](
        intersecting: true,
        distance: T(0),
        pointA: nextVerts[0].pA,
        pointB: nextVerts[0].pB,
        normal: zeroVec3[T](),
        simplex: nextVerts,
        simplexCount: nextCount,
        iterations: iter,
      )

    # Strict monotonicity guard: reject stalling / numerical oscillation.
    if nextLenSq >= vLenSq * (T(1) - eps[T]() * T(4)):
      break

    v = nextV
    vLenSq = nextLenSq
    simplex = nextVerts
    weights = nextWeights
    count = nextCount

  var pA = zeroVec3[T]()
  var pB = zeroVec3[T]()
  for i in 0 ..< count:
    pA = pA + simplex[i].pA * weights[i]
    pB = pB + simplex[i].pB * weights[i]

  let diff = pB - pA # points from A to B
  let dist = length(diff)
  let (n, ok) = tryNormalize(diff)
  let normal = if ok: n else: normalizeSafe(-v)

  GjkResult[T](
    intersecting: false,
    distance: dist,
    pointA: pA,
    pointB: pB,
    normal: normal,
    simplex: simplex,
    simplexCount: count,
    iterations: iter,
  )

const
  MaxEpaVerts* = 72     ## 4 initial + up to 64 iterations = 68 <= 72
  MaxEpaFaces* = 256    ## order-preserving compaction when fLen + hLen > 256
  MaxEpaHorizon* = 128

type
  EpaVert = object
    p, pA, pB: Vec3[float64]

  EpaFace = object
    a, b, c: int16
    normal: Vec3[float64]
    dist: float64
    alive: bool

func makeFaceCCW(verts: array[MaxEpaVerts, EpaVert]; a, b, c: int16): tuple[face: EpaFace, ok: bool] =
  ## Constructs an EPA face with strict CCW winding (a, b, c) and outward normal
  ## `normalize((vb - va) x (vc - va))`, WITHOUT flipping normals.
  let va = verts[int(a)].p
  let vb = verts[int(b)].p
  let vc = verts[int(c)].p
  let rawN = cross(vb - va, vc - va)
  let (n, ok) = tryNormalize(rawN)
  if not ok:
    return (EpaFace(alive: false), false)
  let d = dot(n, va)
  (EpaFace(a: a, b: b, c: c, normal: n, dist: d, alive: true), true)

func makeFaceOutward(verts: array[MaxEpaVerts, EpaVert]; a, b, c: int16; centroid: Vec3[float64]): tuple[face: EpaFace, ok: bool] =
  ## Orients initial tetrahedron face (a, b, c) outward relative to interior `centroid`.
  var i0 = a
  var i1 = b
  var i2 = c
  let va = verts[int(i0)].p
  var rawN = cross(verts[int(i1)].p - va, verts[int(i2)].p - va)
  if dot(rawN, va - centroid) < 0.0:
    swap(i1, i2)
    rawN = -rawN
  let (n, ok) = tryNormalize(rawN)
  if not ok:
    return (EpaFace(alive: false), false)
  let d = dot(n, va)
  (EpaFace(a: i0, b: i1, c: i2, normal: n, dist: d, alive: true), true)

func barycentricOnTriangle64(p, a, b, c: Vec3[float64]): tuple[u, v, w: float64] =
  let v0 = b - a
  let v1 = c - a
  let v2 = p - a
  let d00 = dot(v0, v0)
  let d01 = dot(v0, v1)
  let d11 = dot(v1, v1)
  let d20 = dot(v2, v0)
  let d21 = dot(v2, v1)
  let denom = d00 * d11 - d01 * d01
  if abs(denom) <= 1e-24:
    return (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0)
  let inv = 1.0 / denom
  let v = clamp((d11 * d20 - d01 * d21) * inv, 0.0, 1.0)
  let w = clamp((d00 * d21 - d01 * d20) * inv, 0.0, 1.0)
  let u = clamp(1.0 - v - w, 0.0, 1.0)
  let s = u + v + w
  if s > 0.0: (u / s, v / s, w / s) else: (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0)


proc gjkClosestPoints*[T: SomeFloat](
  suppA, suppB: SupportFn[T];
  initDir: Vec3[T] = zeroVec3[T]();
  relTol: T = T(0);
  absTol: T = T(0);
  maxIter: int = 64;
): GjkResult[T] =
  var fA = suppA
  var fB = suppB
  gjkClosestPointsCtx(closureSupportShim[T], addr fA, closureSupportShim[T], addr fB, initDir, relTol, absTol, maxIter)

proc queryMinkowski64Ctx[T: SomeFloat](
  suppA: SupportCtxFn[T]; ctxA: pointer;
  suppB: SupportCtxFn[T]; ctxB: pointer;
  dir64: Vec3[float64];
): EpaVert {.inline.} =
  let dT = fromVec64[T](dir64)
  let v = queryMinkowskiCtx(suppA, ctxA, suppB, ctxB, dT)
  EpaVert(p: toVec64(v.p), pA: toVec64(v.pA), pB: toVec64(v.pB))

proc epaPenetrationCtx[T: SomeFloat](
  suppA: SupportCtxFn[T]; ctxA: pointer;
  suppB: SupportCtxFn[T]; ctxB: pointer;
  gjk: GjkResult[T];
  tol: T = T(0);
  maxIter: int = 64;
): EpaResult[T] =
  ## Runs zero-allocation stack-buffered float64-promoted EPA starting from
  ## GJK's origin-containing simplex (~15.6 KB stack frame, 0 heap allocs).
  let tol64 =
    if tol > T(0): float64(tol)
    elif sizeof(T) == 4: 1e-5
    else: 1e-10

  var verts: array[MaxEpaVerts, EpaVert]
  var vLen = 0
  for i in 0 ..< min(gjk.simplexCount, MaxEpaVerts):
    let sv = gjk.simplex[i]
    verts[vLen] = EpaVert(p: toVec64(sv.p), pA: toVec64(sv.pA), pB: toVec64(sv.pB))
    inc vLen

  let cardinalAxes = [
    vec3(1.0, 0.0, 0.0), vec3(-1.0, 0.0, 0.0),
    vec3(0.0, 1.0, 0.0), vec3(0.0, -1.0, 0.0),
    vec3(0.0, 0.0, 1.0), vec3(0.0, 0.0, -1.0),
  ]

  if vLen == 0:
    verts[vLen] = queryMinkowski64Ctx(suppA, ctxA, suppB, ctxB, cardinalAxes[0])
    inc vLen

  if vLen == 1:
    for ax in cardinalAxes:
      let cand = queryMinkowski64Ctx(suppA, ctxA, suppB, ctxB, ax)
      if lengthSq(cand.p - verts[0].p) > 1e-18:
        verts[vLen] = cand
        inc vLen
        break
    if vLen < 2:
      return EpaResult[T](status: esDegenerate, normal: vec3(T(1), T(0), T(0)), depth: T(0))

  if vLen == 2:
    let e = verts[1].p - verts[0].p
    var bestV: EpaVert
    var bestAreaSq = -1.0
    for ax in cardinalAxes:
      let dir = cross(e, ax)
      if lengthSq(dir) <= 1e-18: continue
      for sgn in [1.0, -1.0]:
        let cand = queryMinkowski64Ctx(suppA, ctxA, suppB, ctxB, dir * sgn)
        let areaSq = lengthSq(cross(e, cand.p - verts[0].p))
        if areaSq > bestAreaSq:
          bestAreaSq = areaSq
          bestV = cand
    if bestAreaSq <= 1e-24:
      return EpaResult[T](status: esDegenerate, normal: vec3(T(1), T(0), T(0)), depth: T(0))
    verts[vLen] = bestV
    inc vLen

  if vLen == 3:
    let n = cross(verts[1].p - verts[0].p, verts[2].p - verts[0].p)
    let (nUnit, nOk) = tryNormalize(n)
    if not nOk:
      return EpaResult[T](status: esDegenerate, normal: vec3(T(1), T(0), T(0)), depth: T(0))
    let cPos = queryMinkowski64Ctx(suppA, ctxA, suppB, ctxB, nUnit)
    let cNeg = queryMinkowski64Ctx(suppA, ctxA, suppB, ctxB, -nUnit)
    let hPos = abs(dot(cPos.p - verts[0].p, nUnit))
    let hNeg = abs(dot(cNeg.p - verts[0].p, nUnit))
    if max(hPos, hNeg) <= 1e-14:
      return EpaResult[T](status: esDegenerate, normal: fromVec64[T](nUnit), depth: T(0))
    verts[vLen] = if hPos >= hNeg: cPos else: cNeg
    inc vLen

  let centroid = (verts[0].p + verts[1].p + verts[2].p + verts[3].p) * 0.25
  var faces: array[MaxEpaFaces, EpaFace]
  var fLen = 0
  let initTris = [(0'i16, 1'i16, 2'i16), (0'i16, 2'i16, 3'i16), (0'i16, 3'i16, 1'i16), (1'i16, 3'i16, 2'i16)]
  for t in initTris:
    let (f, ok) = makeFaceOutward(verts, t[0], t[1], t[2], centroid)
    if not ok:
      return EpaResult[T](status: esDegenerate, normal: vec3(T(1), T(0), T(0)), depth: T(0))
    faces[fLen] = f
    inc fLen

  var bestFace: EpaFace
  var hasBest = false
  var iter = 0
  var status = esMaxIterations
  var horizon: array[MaxEpaHorizon, tuple[u, v: int16]]

  while iter < maxIter:
    inc iter
    var bestIdx = -1
    var bestDist = 1e300
    for i in 0 ..< fLen:
      if faces[i].alive and faces[i].dist < bestDist:
        bestDist = faces[i].dist
        bestIdx = i

    if bestIdx < 0:
      status = esDegenerate
      hasBest = false
      break

    bestFace = faces[bestIdx]
    hasBest = true
    let w = queryMinkowski64Ctx(suppA, ctxA, suppB, ctxB, bestFace.normal)
    let wDist = dot(w.p, bestFace.normal)

    if wDist - bestFace.dist <= tol64:
      status = esConverged
      break

    if vLen >= MaxEpaVerts:
      status = esMaxIterations
      break

    let wIdx = int16(vLen)
    verts[vLen] = w
    inc vLen

    # Collect CCW horizon edges of all faces visible from w (swap-remove matching seq.del).
    var hLen = 0
    var horizonOverflow = false
    for i in 0 ..< fLen:
      if not faces[i].alive: continue
      let f = faces[i]
      let vis = (i == bestIdx) or (dot(f.normal, w.p - verts[int(f.a)].p) > 1e-12)
      if vis:
        faces[i].alive = false
        let edges = [(f.a, f.b), (f.b, f.c), (f.c, f.a)]
        for e in edges:
          var matched = -1
          for hIdx in 0 ..< hLen:
            if horizon[hIdx].u == e[1] and horizon[hIdx].v == e[0]:
              matched = hIdx
              break
          if matched >= 0:
            horizon[matched] = horizon[hLen - 1]
            dec hLen
          else:
            if hLen >= MaxEpaHorizon:
              horizonOverflow = true
              break
            horizon[hLen] = (e[0], e[1])
            inc hLen
        if horizonOverflow:
          break

    if horizonOverflow:
      status = esMaxIterations
      break

    if hLen < 3:
      status = esConverged
      break

    if fLen + hLen > MaxEpaFaces:
      # Order-preserving dead-face compaction
      var writeIdx = 0
      for i in 0 ..< fLen:
        if faces[i].alive:
          if writeIdx != i:
            faces[writeIdx] = faces[i]
          inc writeIdx
      fLen = writeIdx
      if fLen + hLen > MaxEpaFaces:
        status = esMaxIterations
        break

    var added = 0
    for hIdx in 0 ..< hLen:
      let e = horizon[hIdx]
      let (nf, ok) = makeFaceCCW(verts, e.u, e.v, wIdx)
      if ok:
        faces[fLen] = nf
        inc fLen
        inc added

    if added == 0:
      status = esConverged
      break

  if not hasBest:
    return EpaResult[T](status: esDegenerate, normal: vec3(T(1), T(0), T(0)), depth: T(0), iterations: iter)

  let proj = bestFace.normal * bestFace.dist
  let (bu, bv, bw) = barycentricOnTriangle64(proj, verts[int(bestFace.a)].p, verts[int(bestFace.b)].p, verts[int(bestFace.c)].p)
  let pA64 = verts[int(bestFace.a)].pA * bu + verts[int(bestFace.b)].pA * bv + verts[int(bestFace.c)].pA * bw
  let pB64 = verts[int(bestFace.a)].pB * bu + verts[int(bestFace.b)].pB * bv + verts[int(bestFace.c)].pB * bw

  EpaResult[T](
    status: status,
    normal: fromVec64[T](bestFace.normal),
    depth: max(T(0), T(bestFace.dist)),
    pointA: fromVec64[T](pA64),
    pointB: fromVec64[T](pB64),
    iterations: iter,
  )


proc epaPenetration*[T: SomeFloat](
  suppA, suppB: SupportFn[T];
  gjk: GjkResult[T];
  tol: T = T(0);
  maxIter: int = 64;
): EpaResult[T] =
  var fA = suppA
  var fB = suppB
  epaPenetrationCtx(closureSupportShim[T], addr fA, closureSupportShim[T], addr fB, gjk, tol, maxIter)

proc gjkEpaConvexMargin*[T: SomeFloat](
  shapeA: ConvexShape[T];
  xfA: Transform[T];
  shapeB: ConvexShape[T];
  xfB: Transform[T];
  maxIter: int = 64;
): tuple[
  hit: bool,
  usedEpa: bool,
  normal: Vec3[T],
  depth: T,
  pointA: Vec3[T],
  pointB: Vec3[T],
  status: EpaStatus,
] =
  ## Jolt-style two-stage convex-margin collision query with automatic
  ## local-origin shifting at `xfA.translation`.
  let origin = xfA.translation
  let relPos = xfB.translation - xfA.translation
  let initDir = if lengthSq(relPos) > eps[T]() * eps[T](): -relPos else: vec3(T(1), T(0), T(0))

  let rA = shapeA.convexRadius
  let rB = shapeB.convexRadius
  let rSum = rA + rB

  var ctxA = ShapeSupportCtx[T](shape: unsafeAddr shapeA, xf: xfA, origin: origin)
  var ctxB = ShapeSupportCtx[T](shape: unsafeAddr shapeB, xf: xfB, origin: origin)

  if rSum > T(0):
    let gjkCore = gjkClosestPointsCtx(
      shapeCoreSupportShim[T], addr ctxA,
      shapeCoreSupportShim[T], addr ctxB,
      initDir, maxIter = maxIter,
    )
    if not gjkCore.intersecting:
      if gjkCore.distance > rSum:
        return (false, false, gjkCore.normal, T(0), gjkCore.pointA + origin, gjkCore.pointB + origin, esConverged)
      # Colliding strictly within the convex margin: no EPA needed!
      let depth = rSum - gjkCore.distance
      let pA = gjkCore.pointA + gjkCore.normal * rA + origin
      let pB = gjkCore.pointB - gjkCore.normal * rB + origin
      return (true, false, gjkCore.normal, depth, pA, pB, esConverged)

  # Stage 2: Deep penetration (or zero convex margin) -> run GJK + float64 EPA on outer shapes.
  let gjk = gjkClosestPointsCtx(
    shapeOuterSupportShim[T], addr ctxA,
    shapeOuterSupportShim[T], addr ctxB,
    initDir, maxIter = maxIter,
  )
  if not gjk.intersecting:
    return (false, false, gjk.normal, T(0), gjk.pointA + origin, gjk.pointB + origin, esConverged)

  let epa = epaPenetrationCtx(
    shapeOuterSupportShim[T], addr ctxA,
    shapeOuterSupportShim[T], addr ctxB,
    gjk, maxIter = maxIter,
  )
  (true, true, epa.normal, epa.depth, epa.pointA + origin, epa.pointB + origin, epa.status)

proc gjkClosestShapes*[T: SomeFloat](
  sA: ConvexShape[T];
  xfA: Transform[T];
  sB: ConvexShape[T];
  xfB: Transform[T];
  initDir: Vec3[T] = zeroVec3[T]();
  relTol: T = T(0);
  absTol: T = T(0);
  maxIter: int = 64;
): GjkResult[T] =
  ## Zero-closure 3D GJK on Minkowski difference A - B directly over ConvexShape[T].
  let rTol = if relTol > T(0): relTol else: sqrt(eps[T]()) * T(10)
  let aTol = if absTol > T(0): absTol else: sqrt(eps[T]())
  let aTolSq = aTol * aTol
  let rTolSq = rTol * rTol

  template queryShapes(d: Vec3[T]): GjkSimplexVertex[T] =
    let pA = supportWorld(sA, xfA, d)
    let pB = supportWorld(sB, xfB, -d)
    GjkSimplexVertex[T](p: pA - pB, pA: pA, pB: pB)

  var dir = if lengthSq(initDir) > T(0): initDir else: vec3(T(1), T(0), T(0))
  var simplex: array[4, GjkSimplexVertex[T]]
  var weights: array[4, T]
  simplex[0] = queryShapes(dir)
  weights[0] = T(1)
  var count = 1
  var v = simplex[0].p
  var vLenSq = lengthSq(v)

  if vLenSq <= aTolSq:
    return GjkResult[T](
      intersecting: true,
      distance: T(0),
      pointA: simplex[0].pA,
      pointB: simplex[0].pB,
      normal: zeroVec3[T](),
      simplex: simplex,
      simplexCount: 1,
      iterations: 1,
    )

  var iter = 0
  while iter < maxIter:
    inc iter
    let searchDir = -v
    let w = queryShapes(searchDir)

    var dup = false
    for i in 0 ..< count:
      if lengthSq(w.p - simplex[i].p) <= aTolSq * T(0.01):
        dup = true
        break

    let vw = dot(v, w.p)
    if dup or (vLenSq - vw <= rTolSq * vLenSq):
      break

    simplex[count] = w
    inc count

    var inside = false
    var nextV = v
    var nextVerts = simplex
    var nextWeights = weights
    var nextCount = count

    case count
    of 2:
      let r = closestOnSegment(simplex[0], simplex[1])
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
    of 3:
      let r = closestOnTriangle(simplex[0], simplex[1], simplex[2])
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
    of 4:
      let r = closestOnTetrahedron(simplex[0], simplex[1], simplex[2], simplex[3])
      inside = r.inside
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
    else:
      discard

    let nextLenSq = lengthSq(nextV)
    if inside or nextLenSq <= aTolSq:
      return GjkResult[T](
        intersecting: true,
        distance: T(0),
        pointA: nextVerts[0].pA,
        pointB: nextVerts[0].pB,
        normal: zeroVec3[T](),
        simplex: nextVerts,
        simplexCount: nextCount,
        iterations: iter,
      )

    if nextLenSq >= vLenSq * (T(1) - eps[T]() * T(4)):
      break

    v = nextV
    vLenSq = nextLenSq
    simplex = nextVerts
    weights = nextWeights
    count = nextCount

  var pA = zeroVec3[T]()
  var pB = zeroVec3[T]()
  for i in 0 ..< count:
    pA = pA + simplex[i].pA * weights[i]
    pB = pB + simplex[i].pB * weights[i]

  let diff = pB - pA
  let dist = length(diff)
  let (n, ok) = tryNormalize(diff)
  let normal = if ok: n else: normalizeSafe(-v)

  GjkResult[T](
    intersecting: false,
    distance: dist,
    pointA: pA,
    pointB: pB,
    normal: normal,
    simplex: simplex,
    simplexCount: count,
    iterations: iter,
  )
