## Watertight ray-AABB, ordered BVH raycast & AABB sweep, analytic shape raycasts,
## and van den Bergen (2004) GJK-Raycast linear-cast CCD parameterized over `T: SomeFloat`.
##
## References:
## - Ize, T. (2013). "Robust BVH Ray Traversal." JCGT 2(2).
## - van den Bergen, G. (2004). "Ray Casting against General Convex Objects
##   with Application to Continuous Collision Detection."

import std/math
import ../math/[scalar, vec3, quat, transform, aabb]
import ./shapes
import ./broadphase

type
  RayHit*[T: SomeFloat] = object
    hit*: bool
    fraction*: T
    point*: Vec3[T]
    normal*: Vec3[T]

  SweepHit*[T: SomeFloat] = object
    hit*: bool
    fraction*: T
    point*: Vec3[T]
    normal*: Vec3[T]
    iterations*: int

func izePadding[T: SomeFloat](): T {.inline.} =
  ## Ize (2013) watertight upper-bound multiplier: `1 + 2 * gamma_3`,
  ## where `gamma_3 = (3*u) / (1 - 3*u)` and `u = eps / 2`.
  when sizeof(T) == 4:
    const u = 5.960464477539063e-8'f32
    const g3 = (3.0'f32 * u) / (1.0'f32 - 3.0'f32 * u)
    1.0'f32 + 2.0'f32 * g3
  else:
    const u = 1.1102230246251565e-16'f64
    const g3 = (3.0'f64 * u) / (1.0'f64 - 3.0'f64 * u)
    1.0'f64 + 2.0'f64 * g3

func rayAabb*[T: SomeFloat](
  origin, dir: Vec3[T];
  b: Aabb[T];
  maxFraction: T = T(1);
): tuple[hit: bool, fraction: T] {.inline.} =
  ## IEEE-754 safe + Ize (2013) watertight slab ray-AABB intersection test
  ## over `t in [0, maxFraction]`.
  var tmin = T(0)
  var tmax = maxFraction
  let pad = izePadding[T]()

  template slab(o, d, bmin, bmax: T) =
    if d == T(0):
      if o < bmin or o > bmax:
        return (false, maxFraction)
    else:
      let invD = T(1) / d
      var t0 = (bmin - o) * invD
      var t1 = (bmax - o) * invD
      if t0 > t1:
        swap(t0, t1)
      # Ize (2013): inflate upper bound by 1 + 2*gamma_3 when positive
      if t1 > T(0):
        t1 = t1 * pad
      else:
        t1 = t1 / pad
      if t0 > tmin: tmin = t0
      if t1 < tmax: tmax = t1
      if tmin > tmax:
        return (false, maxFraction)

  slab(origin.x, dir.x, b.min.x, b.max.x)
  slab(origin.y, dir.y, b.min.y, b.max.y)
  slab(origin.z, dir.z, b.min.z, b.max.z)

  if tmin <= tmax and tmax >= T(0) and tmin <= maxFraction:
    (true, max(T(0), tmin))
  else:
    (false, maxFraction)

proc raycast*[T: SomeFloat](
  tree: DynamicBvh[T];
  origin, dir: Vec3[T];
  maxFraction: T;
  cb: proc(userId: int32; curMaxFrac: T): T;
) =
  ## Ordered closest-first BVH raycast with dynamic `maxFraction` pruning.
  ## Callback `cb(userId, curMaxFrac)` returns the updated `maxFraction`
  ## (clamped to `[0, curMaxFrac]`; return `0` to terminate immediately).
  if tree.rootNode == NullNode or maxFraction < T(0):
    return

  var curMax = maxFraction
  let rootTest = rayAabb(origin, dir, tree.nodeBounds(tree.rootNode), curMax)
  if not rootTest.hit:
    return

  var stack: array[64, tuple[idx: int32, dist: T]]
  var sp = 1
  stack[0] = (tree.rootNode, rootTest.fraction)
  var overflow: seq[tuple[idx: int32, dist: T]]
  template pushNode(nodeIdx: int32; distVal: T) =
    if sp < 64:
      stack[sp] = (nodeIdx, distVal)
      inc sp
    else:
      overflow.add((nodeIdx, distVal))
  while sp > 0 or overflow.len > 0:
    let top =
      if overflow.len > 0:
        overflow.pop()
      else:
        dec sp
        stack[sp]
    if top.dist > curMax:
      continue
    if tree.nodeIsLeaf(top.idx):
      let nextMax = cb(tree.nodeUserId(top.idx), curMax)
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
        # Push farther child first so closer child pops first
        if hl.fraction <= hr.fraction:
          pushNode(r, hr.fraction)
          pushNode(l, hl.fraction)
        else:
          pushNode(l, hl.fraction)
          pushNode(r, hr.fraction)
      elif hl.hit:
        pushNode(l, hl.fraction)
      elif hr.hit:
        pushNode(r, hr.fraction)

proc raycastNoAlloc*[T: SomeFloat](
  tree: DynamicBvh[T];
  origin, dir: Vec3[T];
  maxFraction: T;
  cb: proc(userId: int32; curMaxFrac: T; ctx: pointer): T {.nimcall, gcsafe.};
  ctx: pointer;
) =
  ## Zero-allocation ordered closest-first BVH raycast using a {.nimcall.} callback + ctx pointer.
  ## Uses a stack-resident 64-entry traversal stack with heap overflow only if depth > 64.
  if tree.rootNode == NullNode or maxFraction < T(0):
    return

  var curMax = maxFraction
  let rootTest = rayAabb(origin, dir, tree.nodeBounds(tree.rootNode), curMax)
  if not rootTest.hit:
    return

  var stack: array[64, tuple[idx: int32, dist: T]]
  var sp = 1
  stack[0] = (tree.rootNode, rootTest.fraction)
  var overflow: seq[tuple[idx: int32, dist: T]]
  template pushNode(nodeIdx: int32; distVal: T) =
    if sp < 64:
      stack[sp] = (nodeIdx, distVal)
      inc sp
    else:
      overflow.add((nodeIdx, distVal))
  while sp > 0 or overflow.len > 0:
    let top =
      if overflow.len > 0:
        overflow.pop()
      else:
        dec sp
        stack[sp]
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
        if hl.fraction <= hr.fraction:
          pushNode(r, hr.fraction)
          pushNode(l, hl.fraction)
        else:
          pushNode(l, hl.fraction)
          pushNode(r, hr.fraction)
      elif hl.hit:
        pushNode(l, hl.fraction)
      elif hr.hit:
        pushNode(r, hr.fraction)

proc sweepAabb*[T: SomeFloat](
  tree: DynamicBvh[T];
  bounds: Aabb[T];
  disp: Vec3[T];
  maxFraction: T;
  cb: proc(userId: int32; curMaxFrac: T): T;
) =
  ## Minkowski-inflated closest-first AABB sweep against `tree`.
  ## Sweeps `bounds` along `disp * t` for `t in [0, maxFraction]`.
  if tree.rootNode == NullNode or maxFraction < T(0):
    return

  let halfExt = (bounds.max - bounds.min) * T(0.5)
  let center = (bounds.min + bounds.max) * T(0.5)

  template inflate(b: Aabb[T]): Aabb[T] =
    Aabb[T](min: b.min - halfExt, max: b.max + halfExt)

  var curMax = maxFraction
  let rootTest = rayAabb(center, disp, inflate(tree.nodeBounds(tree.rootNode)), curMax)
  if not rootTest.hit:
    return

  var stack: array[64, tuple[idx: int32, dist: T]]
  var sp = 1
  stack[0] = (tree.rootNode, rootTest.fraction)
  var overflow: seq[tuple[idx: int32, dist: T]]
  template pushNode(nodeIdx: int32; distVal: T) =
    if sp < 64:
      stack[sp] = (nodeIdx, distVal)
      inc sp
    else:
      overflow.add((nodeIdx, distVal))
  while sp > 0 or overflow.len > 0:
    let top =
      if overflow.len > 0:
        overflow.pop()
      else:
        dec sp
        stack[sp]
    if top.dist > curMax:
      continue
    if tree.nodeIsLeaf(top.idx):
      let nextMax = cb(tree.nodeUserId(top.idx), curMax)
      if nextMax < curMax:
        curMax = nextMax
      if curMax <= T(0):
        break
    else:
      let l = tree.nodeLeft(top.idx)
      let r = tree.nodeRight(top.idx)
      let hl = rayAabb(center, disp, inflate(tree.nodeBounds(l)), curMax)
      let hr = rayAabb(center, disp, inflate(tree.nodeBounds(r)), curMax)
      if hl.hit and hr.hit:
        if hl.fraction <= hr.fraction:
          pushNode(r, hr.fraction)
          pushNode(l, hl.fraction)
        else:
          pushNode(l, hl.fraction)
          pushNode(r, hr.fraction)
      elif hl.hit:
        pushNode(l, hl.fraction)
      elif hr.hit:
        pushNode(r, hr.fraction)

func raycastSphere*[T: SomeFloat](
  origin, dir: Vec3[T];
  center: Vec3[T];
  radius: T;
  maxFraction: T = T(1);
): RayHit[T] =
  ## Analytic ray-sphere intersection for `p(t) = origin + dir * t`, `t in [0, maxFraction]`.
  let m = origin - center
  let c = dot(m, m) - radius * radius
  if c <= T(0):
    let (n, ok) = tryNormalize(m)
    let normal = if ok: n else: vec3(T(0), T(1), T(0))
    return RayHit[T](hit: true, fraction: T(0), point: origin, normal: normal)

  let a = dot(dir, dir)
  if a <= eps[T]() * eps[T]():
    return RayHit[T](hit: false)

  let b = dot(m, dir)
  if b > T(0):
    return RayHit[T](hit: false)

  let disc = b * b - a * c
  if disc < T(0):
    return RayHit[T](hit: false)

  let t = (-b - sqrt(disc)) / a
  if t < T(0) or t > maxFraction:
    return RayHit[T](hit: false)

  let pt = origin + dir * t
  let (n, ok) = tryNormalize(pt - center)
  RayHit[T](hit: true, fraction: t, point: pt, normal: if ok: n else: vec3(T(0), T(1), T(0)))

func raycastSphereSurface*[T: SomeFloat](
  origin, dir: Vec3[T];
  center: Vec3[T];
  radius: T;
  maxFraction: T = T(1);
  inwardFacing: bool = false;
): RayHit[T] =
  ## Analytic ray-sphere surface intersection supporting both exterior (inwardFacing = false)
  ## and concave inner enclosure walls (inwardFacing = true, using exit root t_+).
  if not inwardFacing:
    return raycastSphere(origin, dir, center, radius, maxFraction)
  let a = dot(dir, dir)
  if a <= eps[T]() * eps[T]():
    return RayHit[T](hit: false)
  let m = origin - center
  let b = dot(m, dir)
  let c = dot(m, m) - radius * radius
  let disc = b * b - a * c
  if disc < T(0):
    return RayHit[T](hit: false)
  let t = (-b + sqrt(disc)) / a
  if t <= T(0) or t > maxFraction:
    return RayHit[T](hit: false)
  let pt = origin + dir * t
  let (n, ok) = tryNormalize(center - pt)
  RayHit[T](hit: true, fraction: t, point: pt, normal: if ok: n else: vec3(T(0), T(1), T(0)))

func raycastBox*[T: SomeFloat](
  origin, dir: Vec3[T];
  xf: Transform[T];
  halfExtents: Vec3[T];
  maxFraction: T = T(1);
): RayHit[T] =
  ## Analytic ray-OBB intersection in box-local coordinates.
  let invRot = conj(xf.rotation)
  let oLoc = rotate(invRot, origin - xf.translation)
  let dLoc = rotate(invRot, dir)

  var tmin = T(0)
  var tmax = maxFraction
  var hitAxis = -1
  var hitSign = T(0)

  let mins = [-halfExtents.x, -halfExtents.y, -halfExtents.z]
  let maxs = [halfExtents.x, halfExtents.y, halfExtents.z]
  let os = [oLoc.x, oLoc.y, oLoc.z]
  let ds = [dLoc.x, dLoc.y, dLoc.z]

  for axis in 0 ..< 3:
    if ds[axis] == T(0):
      if os[axis] < mins[axis] or os[axis] > maxs[axis]:
        return RayHit[T](hit: false)
    else:
      let invD = T(1) / ds[axis]
      var t0 = (mins[axis] - os[axis]) * invD
      var t1 = (maxs[axis] - os[axis]) * invD
      var s = T(-1)
      if t0 > t1:
        swap(t0, t1)
        s = T(1)
      if t0 > tmin:
        tmin = t0
        hitAxis = axis
        hitSign = s
      if t1 < tmax:
        tmax = t1
      if tmin > tmax:
        return RayHit[T](hit: false)

  if tmin < T(0) or tmin > maxFraction:
    return RayHit[T](hit: false)

  let localNormal =
    case hitAxis
    of 0: vec3(hitSign, T(0), T(0))
    of 1: vec3(T(0), hitSign, T(0))
    of 2: vec3(T(0), T(0), hitSign)
    else:
      # Started inside box: pick nearest face normal
      let dx = halfExtents.x - abs(oLoc.x)
      let dy = halfExtents.y - abs(oLoc.y)
      let dz = halfExtents.z - abs(oLoc.z)
      if dx <= dy and dx <= dz:
        vec3(if oLoc.x >= T(0): T(1) else: T(-1), T(0), T(0))
      elif dy <= dz:
        vec3(T(0), if oLoc.y >= T(0): T(1) else: T(-1), T(0))
      else:
        vec3(T(0), T(0), if oLoc.z >= T(0): T(1) else: T(-1))

  let pt = origin + dir * tmin
  let wn = normalize(rotate(xf.rotation, localNormal))
  RayHit[T](hit: true, fraction: tmin, point: pt, normal: wn)

func raycastCapsule*[T: SomeFloat](
  origin, dir: Vec3[T];
  xf: Transform[T];
  halfHeight, radius: T;
  maxFraction: T = T(1);
): RayHit[T] =
  ## Analytic ray-capsule intersection in capsule-local Y-axis coordinates.
  let invRot = conj(xf.rotation)
  let o = rotate(invRot, origin - xf.translation)
  let d = rotate(invRot, dir)

  # Check if ray starts inside capsule
  let clampedY = clamp(o.y, -halfHeight, halfHeight)
  let startDiff = vec3(o.x, o.y - clampedY, o.z)
  if lengthSq(startDiff) <= radius * radius:
    let (nLoc, ok) = tryNormalize(startDiff)
    let wn = normalize(rotate(xf.rotation, if ok: nLoc else: vec3(T(0), T(1), T(0))))
    return RayHit[T](hit: true, fraction: T(0), point: origin, normal: wn)

  var bestT = maxFraction + T(1)
  var bestNLoc = vec3(T(0), T(1), T(0))
  var found = false

  # 1. Infinite cylinder x^2 + z^2 = r^2 clipped to y in [-halfHeight, halfHeight]
  let a = d.x * d.x + d.z * d.z
  if a > eps[T]() * eps[T]():
    let b = o.x * d.x + o.z * d.z
    let c = o.x * o.x + o.z * o.z - radius * radius
    let disc = b * b - a * c
    if disc >= T(0):
      let t = (-b - sqrt(disc)) / a
      if t >= T(0) and t <= maxFraction and t < bestT:
        let hy = o.y + d.y * t
        if hy >= -halfHeight and hy <= halfHeight:
          bestT = t
          let hx = o.x + d.x * t
          let hz = o.z + d.z * t
          let (n, ok) = tryNormalize(vec3(hx, T(0), hz))
          bestNLoc = if ok: n else: vec3(T(1), T(0), T(0))
          found = true

  # 2. Top & bottom hemisphere caps
  for capY in [-halfHeight, halfHeight]:
    let capHit = raycastSphere(o, d, vec3(T(0), capY, T(0)), radius, maxFraction)
    if capHit.hit and capHit.fraction < bestT:
      bestT = capHit.fraction
      bestNLoc = capHit.normal
      found = true

  if not found:
    return RayHit[T](hit: false)

  RayHit[T](
    hit: true,
    fraction: bestT,
    point: origin + dir * bestT,
    normal: normalize(rotate(xf.rotation, bestNLoc)),
  )

# --- van den Bergen (2004) GJK-Raycast (Conservative Advancement on CSO) ---

func closestPointOnSimplexOrigin[T: SomeFloat](
  verts: var array[4, Vec3[T]];
  count: var int;
): Vec3[T] =
  ## Computes closest point to the origin on the current 1..4-vertex simplex
  ## and reduces the simplex to the minimal supporting feature.
  if count == 1:
    return verts[0]

  if count == 2:
    let a = verts[1]
    let b = verts[0]
    let ab = b - a
    let denom = dot(ab, ab)
    if denom <= eps[T]() * eps[T]():
      verts[0] = a
      count = 1
      return a
    let t = clamp(-dot(a, ab) / denom, T(0), T(1))
    if t <= T(0):
      verts[0] = a
      count = 1
      return a
    elif t >= T(1):
      count = 1
      return b
    return a + ab * t

  if count == 3:
    let a = verts[2]
    let b = verts[1]
    let c = verts[0]
    let ab = b - a
    let ac = c - a
    let ap = -a

    let d1 = dot(ab, ap)
    let d2 = dot(ac, ap)
    if d1 <= T(0) and d2 <= T(0):
      verts[0] = a
      count = 1
      return a

    let bp = -b
    let d3 = dot(ab, bp)
    let d4 = dot(ac, bp)
    if d3 >= T(0) and d4 <= d3:
      verts[0] = b
      count = 1
      return b

    let vc = d1 * d4 - d3 * d2
    if vc <= T(0) and d1 >= T(0) and d3 <= T(0):
      let v = d1 / (d1 - d3)
      verts[0] = b
      verts[1] = a
      count = 2
      return a + ab * v

    let cp = -c
    let d5 = dot(ab, cp)
    let d6 = dot(ac, cp)
    if d6 >= T(0) and d5 <= d6:
      verts[0] = c
      count = 1
      return c

    let vb = d5 * d2 - d1 * d6
    if vb <= T(0) and d2 >= T(0) and d6 <= T(0):
      let w = d2 / (d2 - d6)
      verts[0] = c
      verts[1] = a
      count = 2
      return a + ac * w

    let va = d3 * d6 - d5 * d4
    if va <= T(0) and (d4 - d3) >= T(0) and (d5 - d6) >= T(0):
      let w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
      verts[0] = c
      verts[1] = b
      count = 2
      return b + (c - b) * w

    let denom = T(1) / (va + vb + vc)
    let v = vb * denom
    let w = vc * denom
    return a + ab * v + ac * w

  # count == 4: tetrahedron — test 4 faces and keep the closest outside face
  let a = verts[3]
  let b = verts[2]
  let c = verts[1]
  let d = verts[0]

  template pointOutsidePlane(p, q, r, s: Vec3[T]): bool =
    let n = cross(q - p, r - p)
    let signP = dot(-p, n)
    let signS = dot(s - p, n)
    signP * signS < T(0)

  var bestDistSq = T(Inf)
  var bestPt = zeroVec3[T]()
  var bestVerts: array[4, Vec3[T]]
  var bestCount = 4
  var anyOutside = false

  let faces = [
    (a, b, c, d),
    (a, c, d, b),
    (a, d, b, c),
    (b, d, c, a),
  ]
  for f in faces:
    if pointOutsidePlane(f[0], f[1], f[2], f[3]):
      anyOutside = true
      var fv: array[4, Vec3[T]]
      fv[0] = f[2]
      fv[1] = f[1]
      fv[2] = f[0]
      var fc = 3
      let pt = closestPointOnSimplexOrigin(fv, fc)
      let d2 = lengthSq(pt)
      if d2 < bestDistSq:
        bestDistSq = d2
        bestPt = pt
        bestVerts = fv
        bestCount = fc

  if not anyOutside:
    return zeroVec3[T]()

  verts = bestVerts
  count = bestCount
  bestPt

func castShape*[T: SomeFloat](
  a: ConvexShape[T]; xfA: Transform[T]; dispA: Vec3[T];
  b: ConvexShape[T]; xfB: Transform[T]; dispB: Vec3[T];
  distTol: T = T(1e-4);
  maxIterations: int = 64;
): SweepHit[T] =
  ## Linear-cast (sweep) of shape `a` moving by `dispA` against shape `b`
  ## moving by `dispB` over `t in [0, 1]`.
  ## Uses an exact analytic sphere-sphere fast-path and falls back to
  ## local-origin van den Bergen (2004) GJK-Raycast.
  let relDisp = dispA - dispB

  # Analytic sphere-sphere fast-path (avoids curved-surface GJK creep)
  if a.kind == skSphere and b.kind == skSphere:
    let rSum = a.radius + b.radius
    let hit = raycastSphere(xfA.translation, relDisp, xfB.translation, rSum, T(1))
    if not hit.hit:
      return SweepHit[T](hit: false, iterations: 1)
    let pA = xfA.translation + dispA * hit.fraction
    let pB = xfB.translation + dispB * hit.fraction
    let (n, ok) = tryNormalize(pA - pB)
    let normal = if ok: n else: hit.normal
    let contactPt = pB + normal * b.radius
    return SweepHit[T](
      hit: true,
      fraction: hit.fraction,
      point: contactPt,
      normal: normal,
      iterations: 1,
    )

  # Local-origin shift (keeps coordinates near 0 for f32 precision)
  let origin = xfA.translation
  let xfALoc = transform(xfA.rotation, zeroVec3[T]())
  let xfBLoc = transform(xfB.rotation, xfB.translation - origin)

  # Minkowski difference C = B - A; ray r(t) = relDisp * t starts at 0.
  # C contains r(t) iff A(t) intersects B(t).
  template supportCso(d: Vec3[T]): Vec3[T] =
    supportWorld(b, xfBLoc, d) - supportWorld(a, xfALoc, -d)

  var lambda = T(0)
  var x = zeroVec3[T]()
  var normal = zeroVec3[T]()
  var simplex: array[4, Vec3[T]]
  var count = 0

  var v = supportCso(vec3(T(1), T(0), T(0)))
  let tolSq = max(distTol * distTol, eps[T]() * eps[T]())

  for iter in 1 .. maxIterations:
    let vLenSq = lengthSq(v)
    if vLenSq <= tolSq:
      let (n, ok) = tryNormalize(normal)
      let hitN = if ok: n else:
        let (rn, rok) = tryNormalize(-relDisp)
        if rok: rn else: vec3(T(0), T(1), T(0))
      # Estimate world contact point on B at TOI
      let bAtT = transform(xfB.rotation, xfB.translation + dispB * lambda)
      let pt = supportWorld(b, bAtT, hitN)
      return SweepHit[T](
        hit: true,
        fraction: clamp(lambda, T(0), T(1)),
        point: pt,
        normal: hitN,
        iterations: iter,
      )

    let p = supportCso(-v)
    let w = p - x
    let vw = dot(v, w)
    if vw > T(0):
      let vr = dot(v, relDisp)
      if vr <= T(0):
        return SweepHit[T](hit: false, iterations: iter)
      let deltaLambda = vw / vr
      lambda = lambda + deltaLambda
      if lambda > T(1):
        return SweepHit[T](hit: false, iterations: iter)
      x = relDisp * lambda
      normal = -v
      # Shift simplex vertices to new ray origin x
      for k in 0 ..< count:
        simplex[k] = simplex[k] - relDisp * deltaLambda
      let wNew = p - x
      if count < 4:
        simplex[count] = wNew
        inc count
      else:
        simplex[0] = wNew
        count = 1
    else:
      # Check if w is already close to simplex
      var dup = false
      for k in 0 ..< count:
        if lengthSq(simplex[k] - w) <= eps[T]() * eps[T]():
          dup = true
          break
      if dup:
        break
      if count < 4:
        simplex[count] = w
        inc count
      else:
        simplex[0] = w
        count = 1

    v = closestPointOnSimplexOrigin(simplex, count)

  if lengthSq(v) <= tolSq * T(16):
    let (n, ok) = tryNormalize(normal)
    let hitN = if ok: n else: vec3(T(0), T(1), T(0))
    let bAtT = transform(xfB.rotation, xfB.translation + dispB * clamp(lambda, T(0), T(1)))
    let pt = supportWorld(b, bAtT, hitN)
    return SweepHit[T](
      hit: true,
      fraction: clamp(lambda, T(0), T(1)),
      point: pt,
      normal: hitN,
      iterations: maxIterations,
    )

  SweepHit[T](hit: false, iterations: maxIterations)


func raycastShape*[T: SomeFloat](
  origin, dir: Vec3[T];
  shape: ConvexShape[T];
  xf: Transform[T];
  maxFraction: T = T(1);
): RayHit[T] =
  ## Dispatches raycast to exact analytic fast-paths (sphere, box, capsule) or
  ## GJK-Raycast fallback for general convex hulls.
  case shape.kind
  of skSphere:
    raycastSphere(origin, dir, xf.translation, shape.radius, maxFraction)
  of skBox:
    raycastBox(origin, dir, xf, shape.halfExtents, maxFraction)
  of skCapsule:
    raycastCapsule(origin, dir, xf, shape.halfHeight, shape.capsuleRadius, maxFraction)
  of skConvexHull:
    let ptShape = sphereShape(T(0))
    let sw = castShape(ptShape, transform(identityQuat[T](), origin), dir * maxFraction,
                       shape, xf, zeroVec3[T]())
    if sw.hit:
      let f = sw.fraction * maxFraction
      RayHit[T](hit: true, fraction: f, point: origin + dir * f, normal: sw.normal)
    else:
      RayHit[T](hit: false)
