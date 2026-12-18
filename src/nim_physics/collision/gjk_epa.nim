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

proc queryMinkowski[T: SomeFloat](
  suppA, suppB: SupportFn[T];
  dir: Vec3[T];
): GjkSimplexVertex[T] {.inline.} =
  let pA = suppA(dir)
  let pB = suppB(-dir)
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
  let n = cross(b - a, c - a)
  let signO = dot(-a, n)
  let signD = dot(opp - a, n)
  if abs(signD) <= eps[T]() * eps[T]():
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
  var bestSq = T(1e30)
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

proc gjkClosestPoints*[T: SomeFloat](
  suppA, suppB: SupportFn[T];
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
  simplex[0] = queryMinkowski(suppA, suppB, dir)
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
    let w = queryMinkowski(suppA, suppB, searchDir)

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

type
  EpaVert = object
    p, pA, pB: Vec3[float64]

  EpaFace = object
    a, b, c: int
    normal: Vec3[float64]
    dist: float64
    alive: bool

func makeFaceCCW(verts: seq[EpaVert]; a, b, c: int): tuple[face: EpaFace, ok: bool] =
  ## Constructs an EPA face with strict CCW winding (a, b, c) and outward normal
  ## `normalize((vb - va) x (vc - va))`, WITHOUT flipping normals.
  let va = verts[a].p
  let vb = verts[b].p
  let vc = verts[c].p
  let rawN = cross(vb - va, vc - va)
  let (n, ok) = tryNormalize(rawN)
  if not ok:
    return (EpaFace(alive: false), false)
  let d = dot(n, va)
  (EpaFace(a: a, b: b, c: c, normal: n, dist: d, alive: true), true)

func makeFaceOutward(verts: seq[EpaVert]; a, b, c: int; centroid: Vec3[float64]): tuple[face: EpaFace, ok: bool] =
  ## Orients initial tetrahedron face (a, b, c) outward relative to interior `centroid`.
  var i0 = a
  var i1 = b
  var i2 = c
  let va = verts[i0].p
  var rawN = cross(verts[i1].p - va, verts[i2].p - va)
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

proc queryMinkowski64[T: SomeFloat](
  suppA, suppB: SupportFn[T];
  dir64: Vec3[float64];
): EpaVert {.inline.} =
  let dT = fromVec64[T](dir64)
  let v = queryMinkowski(suppA, suppB, dT)
  EpaVert(p: toVec64(v.p), pA: toVec64(v.pA), pB: toVec64(v.pB))

proc epaPenetration*[T: SomeFloat](
  suppA, suppB: SupportFn[T];
  gjk: GjkResult[T];
  tol: T = T(0);
  maxIter: int = 64;
): EpaResult[T] =
  ## Runs float64-promoted EPA starting from GJK's origin-containing simplex.
  let tol64 =
    if tol > T(0): float64(tol)
    elif sizeof(T) == 4: 1e-5
    else: 1e-10

  var verts = newSeqOfCap[EpaVert](64)
  for i in 0 ..< gjk.simplexCount:
    let sv = gjk.simplex[i]
    verts.add(EpaVert(p: toVec64(sv.p), pA: toVec64(sv.pA), pB: toVec64(sv.pB)))

  # Inflate 0/1/2/3-point simplex to a non-degenerate 4-point tetrahedron.
  let cardinalAxes = [
    vec3(1.0, 0.0, 0.0), vec3(-1.0, 0.0, 0.0),
    vec3(0.0, 1.0, 0.0), vec3(0.0, -1.0, 0.0),
    vec3(0.0, 0.0, 1.0), vec3(0.0, 0.0, -1.0),
  ]

  if verts.len == 0:
    verts.add(queryMinkowski64(suppA, suppB, cardinalAxes[0]))

  if verts.len == 1:
    for ax in cardinalAxes:
      let cand = queryMinkowski64(suppA, suppB, ax)
      if lengthSq(cand.p - verts[0].p) > 1e-18:
        verts.add(cand)
        break
    if verts.len < 2:
      return EpaResult[T](status: esDegenerate, normal: vec3(T(1), T(0), T(0)), depth: T(0))

  if verts.len == 2:
    let e = verts[1].p - verts[0].p
    var bestV: EpaVert
    var bestAreaSq = -1.0
    for ax in cardinalAxes:
      let dir = cross(e, ax)
      if lengthSq(dir) <= 1e-18: continue
      for sgn in [1.0, -1.0]:
        let cand = queryMinkowski64(suppA, suppB, dir * sgn)
        let areaSq = lengthSq(cross(e, cand.p - verts[0].p))
        if areaSq > bestAreaSq:
          bestAreaSq = areaSq
          bestV = cand
    if bestAreaSq <= 1e-24:
      return EpaResult[T](status: esDegenerate, normal: vec3(T(1), T(0), T(0)), depth: T(0))
    verts.add(bestV)

  if verts.len == 3:
    let n = cross(verts[1].p - verts[0].p, verts[2].p - verts[0].p)
    let (nUnit, nOk) = tryNormalize(n)
    if not nOk:
      return EpaResult[T](status: esDegenerate, normal: vec3(T(1), T(0), T(0)), depth: T(0))
    let cPos = queryMinkowski64(suppA, suppB, nUnit)
    let cNeg = queryMinkowski64(suppA, suppB, -nUnit)
    let hPos = abs(dot(cPos.p - verts[0].p, nUnit))
    let hNeg = abs(dot(cNeg.p - verts[0].p, nUnit))
    if max(hPos, hNeg) <= 1e-14:
      return EpaResult[T](status: esDegenerate, normal: fromVec64[T](nUnit), depth: T(0))
    verts.add(if hPos >= hNeg: cPos else: cNeg)

  let centroid = (verts[0].p + verts[1].p + verts[2].p + verts[3].p) * 0.25
  var faces = newSeqOfCap[EpaFace](128)
  let initTris = [(0, 1, 2), (0, 2, 3), (0, 3, 1), (1, 3, 2)]
  for t in initTris:
    let (f, ok) = makeFaceOutward(verts, t[0], t[1], t[2], centroid)
    if not ok:
      return EpaResult[T](status: esDegenerate, normal: vec3(T(1), T(0), T(0)), depth: T(0))
    faces.add(f)

  var bestIdx = 0
  var iter = 0
  var status = esMaxIterations

  var horizon = newSeqOfCap[tuple[u, v: int]](64)

  while iter < maxIter:
    inc iter
    bestIdx = -1
    var bestDist = 1e300
    for i in 0 ..< faces.len:
      if faces[i].alive and faces[i].dist < bestDist:
        bestDist = faces[i].dist
        bestIdx = i

    if bestIdx < 0:
      status = esDegenerate
      break

    let bf = faces[bestIdx]
    let w = queryMinkowski64(suppA, suppB, bf.normal)
    let wDist = dot(w.p, bf.normal)

    if wDist - bf.dist <= tol64:
      status = esConverged
      break

    let wIdx = verts.len
    verts.add(w)

    # Collect CCW horizon edges of all faces visible from w.
    horizon.setLen(0)
    for i in 0 ..< faces.len:
      if not faces[i].alive: continue
      let f = faces[i]
      let vis = (i == bestIdx) or (dot(f.normal, w.p - verts[f.a].p) > 1e-12)
      if vis:
        faces[i].alive = false
        let edges = [(f.a, f.b), (f.b, f.c), (f.c, f.a)]
        for e in edges:
          var matched = -1
          for hIdx in 0 ..< horizon.len:
            if horizon[hIdx].u == e[1] and horizon[hIdx].v == e[0]:
              matched = hIdx
              break
          if matched >= 0:
            horizon.del(matched)
          else:
            horizon.add((e[0], e[1]))

    if horizon.len < 3:
      # Restore best face and converge cleanly if polytope cannot expand further.
      faces[bestIdx].alive = true
      status = esConverged
      break

    var added = 0
    for e in horizon:
      let (nf, ok) = makeFaceCCW(verts, e.u, e.v, wIdx)
      if ok:
        faces.add(nf)
        inc added

    if added == 0:
      faces[bestIdx].alive = true
      status = esConverged
      break

  if bestIdx < 0:
    return EpaResult[T](status: esDegenerate, normal: vec3(T(1), T(0), T(0)), depth: T(0), iterations: iter)

  let bf = faces[bestIdx]
  let proj = bf.normal * bf.dist
  let (bu, bv, bw) = barycentricOnTriangle64(proj, verts[bf.a].p, verts[bf.b].p, verts[bf.c].p)
  let pA64 = verts[bf.a].pA * bu + verts[bf.b].pA * bv + verts[bf.c].pA * bw
  let pB64 = verts[bf.a].pB * bu + verts[bf.b].pB * bv + verts[bf.c].pB * bw

  EpaResult[T](
    status: status,
    normal: fromVec64[T](bf.normal),
    depth: max(T(0), T(bf.dist)),
    pointA: fromVec64[T](pA64),
    pointB: fromVec64[T](pB64),
    iterations: iter,
  )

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

  if rSum > T(0):
    let coreA: SupportFn[T] = proc (d: Vec3[T]): Vec3[T] =
      supportCoreWorld(shapeA, xfA, d, origin)
    let coreB: SupportFn[T] = proc (d: Vec3[T]): Vec3[T] =
      supportCoreWorld(shapeB, xfB, d, origin)

    let gjkCore = gjkClosestPoints(coreA, coreB, initDir, maxIter = maxIter)
    if not gjkCore.intersecting:
      if gjkCore.distance > rSum:
        return (false, false, gjkCore.normal, T(0), gjkCore.pointA + origin, gjkCore.pointB + origin, esConverged)
      # Colliding strictly within the convex margin: no EPA needed!
      let depth = rSum - gjkCore.distance
      let pA = gjkCore.pointA + gjkCore.normal * rA + origin
      let pB = gjkCore.pointB - gjkCore.normal * rB + origin
      return (true, false, gjkCore.normal, depth, pA, pB, esConverged)

  # Stage 2: Deep penetration (or zero convex margin) -> run GJK + float64 EPA on outer shapes.
  let outerA: SupportFn[T] = proc (d: Vec3[T]): Vec3[T] =
    supportWorld(shapeA, xfA, d, origin)
  let outerB: SupportFn[T] = proc (d: Vec3[T]): Vec3[T] =
    supportWorld(shapeB, xfB, d, origin)

  let gjk = gjkClosestPoints(outerA, outerB, initDir, maxIter = maxIter)
  if not gjk.intersecting:
    return (false, false, gjk.normal, T(0), gjk.pointA + origin, gjk.pointB + origin, esConverged)

  let epa = epaPenetration(outerA, outerB, gjk, maxIter = maxIter)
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
