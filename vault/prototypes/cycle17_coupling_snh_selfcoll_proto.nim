## Cycle 17 Prototype:
##   A. Stable Neo-Hookean Coupled 2x2 Block XPBD vs Sequential GS (rest stability, inversion, low-nu collapse)
##   B. Soft-Rigid Narrowphase (Sphere/Box/Capsule/Hull) & Two-Way Coupling against Layer 3 PhysicsWorld (TGS_Soft)
##   C. Soft Self-Collision Broadphase: DynamicBvh vs Deterministic Spatial Hash Grid
##
## Build & run:
##   nim c -r -d:release --mm:arc --path:src vault/prototypes/cycle17_coupling_snh_selfcoll_proto.nim

import std/[math, algorithm, strformat, times, tables]
import nim_physics/math/[scalar, vec3, mat3, quat, transform, aabb]
import nim_physics/determinism
import nim_physics/collision/[shapes, broadphase, gjk_epa]
import nim_physics/dynamics/[arena, solver, world]

# ==============================================================================
# Shared Tet Mesh & SNH Solver (Sequential vs Coupled 2x2)
# ==============================================================================

type
  TetRest[T: SomeFloat] = object
    v: array[4, int32]
    q: Mat3[T]       # Dm^-1
    restVol: T
    alphaD: T        # 1 / (mu * V0)
    alphaH: T        # 1 / (lambda * V0)

  SoftBody[T: SomeFloat] = object
    x, xPrev, vel: seq[Vec3[T]]
    w: seq[T]        # inverse mass
    tets: seq[TetRest[T]]
    gamma: T
    radius: T        # vertex collision radius

proc vid(i, j, k, nx, ny: int): int32 =
  int32(i + (nx + 1) * (j + (ny + 1) * k))

func signedSixVol[T](a, b, c, d: Vec3[T]): T =
  dot(b - a, cross(c - a, d - a))

func lame(E, nu: float64): (float64, float64) =
  (E / (2.0 * (1.0 + nu)), E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)))

proc buildSoftBox[T: SomeFloat](
  nx, ny, nz: int;
  size: Vec3[T];
  origin: Vec3[T];
  density, E, nu: T;
  radius: T = T(0);
): SoftBody[T] =
  var verts: seq[Vec3[T]] = @[]
  var tets: seq[array[4, int32]] = @[]
  for k in 0 .. nz:
    for j in 0 .. ny:
      for i in 0 .. nx:
        verts.add origin + vec3(size.x * T(i) / T(nx), size.y * T(j) / T(ny), size.z * T(k) / T(nz))
  for k in 0 ..< nz:
    for j in 0 ..< ny:
      for i in 0 ..< nx:
        let
          c000 = vid(i, j, k, nx, ny)
          c100 = vid(i+1, j, k, nx, ny)
          c010 = vid(i, j+1, k, nx, ny)
          c110 = vid(i+1, j+1, k, nx, ny)
          c001 = vid(i, j, k+1, nx, ny)
          c101 = vid(i+1, j, k+1, nx, ny)
          c011 = vid(i, j+1, k+1, nx, ny)
          c111 = vid(i+1, j+1, k+1, nx, ny)
        if ((i + j + k) and 1) == 0:
          tets.add [c000, c100, c010, c001]
          tets.add [c110, c100, c111, c010]
          tets.add [c101, c100, c001, c111]
          tets.add [c011, c010, c111, c001]
          tets.add [c100, c010, c111, c001]
        else:
          tets.add [c100, c110, c000, c101]
          tets.add [c010, c000, c110, c011]
          tets.add [c001, c000, c101, c011]
          tets.add [c111, c110, c011, c101]
          tets.add [c000, c110, c011, c101]
  for t in mitems(tets):
    if signedSixVol(verts[t[0]], verts[t[1]], verts[t[2]], verts[t[3]]) < T(0):
      swap(t[2], t[3])

  result.x = verts
  result.xPrev = verts
  result.vel = newSeq[Vec3[T]](verts.len)
  result.w = newSeq[T](verts.len)
  result.radius = radius
  let (mu, lam) = lame(float64(E), float64(nu))
  result.gamma = T(1.0 + mu / lam)

  for t in tets:
    let x0 = verts[t[0]]
    let dm = mat3FromColumns(verts[t[1]] - x0, verts[t[2]] - x0, verts[t[3]] - x0)
    let vol = determinant(dm) / T(6)
    var r: TetRest[T]
    r.v = t
    for k in 0 .. 3:
      result.w[t[k]] += vol * density / T(4)
    r.q = inverse(dm)
    r.restVol = vol
    r.alphaD = T(1.0) / (T(mu) * vol)
    r.alphaH = T(1.0) / (T(lam) * vol)
    result.tets.add r
  for i in 0 ..< result.w.len:
    if result.w[i] > T(0):
      result.w[i] = T(1) / result.w[i]

func deformGrad[T](s: SoftBody[T]; t: TetRest[T]): Mat3[T] {.inline.} =
  let x0 = s.x[t.v[0]]
  mat3FromColumns(s.x[t.v[1]] - x0, s.x[t.v[2]] - x0, s.x[t.v[3]] - x0) * t.q

proc projectTet[T](s: var SoftBody[T]; t: TetRest[T]; c: T; g1, g2, g3: Vec3[T]; alphaTilde: T) {.inline.} =
  let g0 = -(g1 + g2 + g3)
  let wsum = s.w[t.v[0]] * lengthSq(g0) + s.w[t.v[1]] * lengthSq(g1) +
             s.w[t.v[2]] * lengthSq(g2) + s.w[t.v[3]] * lengthSq(g3)
  let denom = wsum + alphaTilde
  if denom <= T(0) or not isFinite(denom): return
  let dl = -c / denom
  s.x[t.v[0]] = s.x[t.v[0]] + g0 * (s.w[t.v[0]] * dl)
  s.x[t.v[1]] = s.x[t.v[1]] + g1 * (s.w[t.v[1]] * dl)
  s.x[t.v[2]] = s.x[t.v[2]] + g2 * (s.w[t.v[2]] * dl)
  s.x[t.v[3]] = s.x[t.v[3]] + g3 * (s.w[t.v[3]] * dl)

proc solveSnhSequential[T](s: var SoftBody[T]; t: TetRest[T]; h: T) =
  let h2 = h * h
  # Deviatoric
  block:
    let f = s.deformGrad(t)
    let rs = sqrt(lengthSq(f.col(0)) + lengthSq(f.col(1)) + lengthSq(f.col(2)))
    if rs > T(1e-12):
      let fq = f * transpose(t.q)
      let invR = T(1) / rs
      s.projectTet(t, rs, fq.col(0) * invR, fq.col(1) * invR, fq.col(2) * invR, t.alphaD / h2)
  # Hydrostatic
  block:
    let f = s.deformGrad(t)
    let cH = determinant(f) - s.gamma
    let cof = mat3FromColumns(
      cross(f.col(1), f.col(2)),
      cross(f.col(2), f.col(0)),
      cross(f.col(0), f.col(1)),
    )
    let m = cof * transpose(t.q)
    s.projectTet(t, cH, m.col(0), m.col(1), m.col(2), t.alphaH / h2)

## Macklin & Mueller (2021) MIG '21 §3.2: Coupled 2x2 Block XPBD for Stable Neo-Hookean.
## Solves [G M^-1 G^T + diag(aD/h^2, aH/h^2)] [dL_D; dL_H] = -[C_D; C_H] simultaneously.
proc solveSnhCoupled[T](s: var SoftBody[T]; t: TetRest[T]; h: T) =
  let h2 = h * h
  let f = s.deformGrad(t)
  let rs = sqrt(lengthSq(f.col(0)) + lengthSq(f.col(1)) + lengthSq(f.col(2)))
  let qT = transpose(t.q)

  # Deviatoric gradient & residual
  var gd1, gd2, gd3, gd0: Vec3[T]
  var cD: T = T(0)
  if rs > T(1e-12):
    let invR = T(1) / rs
    let mD = f * qT
    gd1 = mD.col(0) * invR
    gd2 = mD.col(1) * invR
    gd3 = mD.col(2) * invR
    gd0 = -(gd1 + gd2 + gd3)
    cD = rs

  # Hydrostatic gradient & residual
  let cH = determinant(f) - s.gamma
  let cof = mat3FromColumns(
    cross(f.col(1), f.col(2)),
    cross(f.col(2), f.col(0)),
    cross(f.col(0), f.col(1)),
  )
  let mH = cof * qT
  let gh1 = mH.col(0)
  let gh2 = mH.col(1)
  let gh3 = mH.col(2)
  let gh0 = -(gh1 + gh2 + gh3)

  let w0 = s.w[t.v[0]]
  let w1 = s.w[t.v[1]]
  let w2 = s.w[t.v[2]]
  let w3 = s.w[t.v[3]]

  let a11 = w0 * lengthSq(gd0) + w1 * lengthSq(gd1) + w2 * lengthSq(gd2) + w3 * lengthSq(gd3) + t.alphaD / h2
  let a22 = w0 * lengthSq(gh0) + w1 * lengthSq(gh1) + w2 * lengthSq(gh2) + w3 * lengthSq(gh3) + t.alphaH / h2
  let a12 = w0 * dot(gd0, gh0) + w1 * dot(gd1, gh1) + w2 * dot(gd2, gh2) + w3 * dot(gd3, gh3)

  let det = a11 * a22 - a12 * a12
  if det <= T(1e-30) or not isFinite(det): return
  let invDet = T(1) / det
  let dlD = (-a22 * cD + a12 * cH) * invDet
  let dlH = (a12 * cD - a11 * cH) * invDet

  s.x[t.v[0]] = s.x[t.v[0]] + (gd0 * dlD + gh0 * dlH) * w0
  s.x[t.v[1]] = s.x[t.v[1]] + (gd1 * dlD + gh1 * dlH) * w1
  s.x[t.v[2]] = s.x[t.v[2]] + (gd2 * dlD + gh2 * dlH) * w2
  s.x[t.v[3]] = s.x[t.v[3]] + (gd3 * dlD + gh3 * dlH) * w3

func totalVolume[T](s: SoftBody[T]): T =
  result = T(0)
  for t in s.tets:
    result += signedSixVol(s.x[t.v[0]], s.x[t.v[1]], s.x[t.v[2]], s.x[t.v[3]]) / T(6)

# ==============================================================================
# Section A: SNH Coupled 2x2 vs Sequential GS Experiments
# ==============================================================================

proc runSectionA[T: SomeFloat](label: string) =
  echo &"\n=== SECTION A ({label}): SNH Coupled 2x2 vs Sequential GS ==="
  let dt = T(1.0 / 60.0)
  let S = 10
  let h = dt / T(S)

  # A1: Unloaded 1m cube rest stability (1.0 s = 60 frames)
  for coupled in [false, true]:
    var sb = buildSoftBox[T](2, 2, 2, vec3(T(1), T(1), T(1)), zeroVec3[T](), T(1000), T(1e5), T(0.3))
    let xInit = sb.x
    let v0 = sb.totalVolume()
    for frame in 0 ..< 60:
      for sub in 0 ..< S:
        for i in 0 ..< sb.x.len:
          sb.xPrev[i] = sb.x[i]
          sb.x[i] = sb.x[i] + sb.vel[i] * h
        for t in sb.tets:
          if coupled: sb.solveSnhCoupled(t, h)
          else: sb.solveSnhSequential(t, h)
        for i in 0 ..< sb.x.len:
          sb.vel[i] = (sb.x[i] - sb.xPrev[i]) * (T(1) / h)
    var maxDrift = T(0)
    for i in 0 ..< sb.x.len:
      maxDrift = max(maxDrift, length(sb.x[i] - xInit[i]))
    let modeStr = if coupled: "Coupled2x2" else: "Sequential"
    echo &"  A1 Rest ({modeStr:10s}): maxDrift={float64(maxDrift):.3e} m, volRatio={float64(sb.totalVolume()/v0):.8f}"

  # A2: Single-tet inversion recovery from -2 * 6V0
  for coupled in [false, true]:
    var sb: SoftBody[T]
    let p0 = vec3(T(0), T(0), T(0))
    let p1 = vec3(T(1), T(0), T(0))
    let p2 = vec3(T(0), T(1), T(0))
    let p3 = vec3(T(0), T(0), T(1))
    sb.x = @[p0, p1, p2, p3]
    sb.xPrev = sb.x
    sb.vel = newSeq[Vec3[T]](4)
    let dm = mat3FromColumns(p1 - p0, p2 - p0, p3 - p0)
    let vol = determinant(dm) / T(6)
    sb.w = @[T(4)/(vol*T(1000)), T(4)/(vol*T(1000)), T(4)/(vol*T(1000)), T(4)/(vol*T(1000))]
    let (mu, lam) = lame(1e5, 0.3)
    sb.gamma = T(1.0 + mu / lam)
    sb.tets = @[TetRest[T](v: [0'i32, 1, 2, 3], q: inverse(dm), restVol: vol,
      alphaD: T(1)/(T(mu)*vol), alphaH: T(1)/(T(lam)*vol))]
    # Invert vertex 3 to z = -2.0 -> 6V = -2 * 6V0
    sb.x[3] = vec3(T(0), T(0), T(-2))
    sb.xPrev[3] = sb.x[3]
    var recoveredAt = -1
    for step in 1 .. 600:
      for i in 0 ..< 4:
        sb.xPrev[i] = sb.x[i]
        sb.x[i] = sb.x[i] + sb.vel[i] * h
      if coupled: sb.solveSnhCoupled(sb.tets[0], h)
      else: sb.solveSnhSequential(sb.tets[0], h)
      for i in 0 ..< 4:
        sb.vel[i] = (sb.x[i] - sb.xPrev[i]) * (T(1) / h) * T(0.99)
      if recoveredAt < 0 and sb.totalVolume() > T(0.5) * vol:
        recoveredAt = step
    let modeStr = if coupled: "Coupled2x2" else: "Sequential"
    echo &"  A2 InvRec ({modeStr:10s}): recoveredAtSubstep={recoveredAt}, finalVolRatio={float64(sb.totalVolume()/vol):.4f}"

  # A3: Low-nu gravity compression on frictionless floor (y = 0) for 2.0 s
  for nuVal in [0.10, 0.20, 0.25, 0.30, 0.45]:
    for coupled in [false, true]:
      var sb = buildSoftBox[T](2, 2, 2, vec3(T(1), T(1), T(1)), vec3(T(0), T(0.05), T(0)), T(1000), T(1e5), T(nuVal))
      let v0 = sb.totalVolume()
      let g = vec3(T(0), T(-9.81), T(0))
      for frame in 0 ..< 120:
        for sub in 0 ..< S:
          for i in 0 ..< sb.x.len:
            sb.xPrev[i] = sb.x[i]
            sb.vel[i] = sb.vel[i] + g * h
            sb.x[i] = sb.x[i] + sb.vel[i] * h
          for t in sb.tets:
            if coupled: sb.solveSnhCoupled(t, h)
            else: sb.solveSnhSequential(t, h)
          # Frictionless floor y >= 0
          for i in 0 ..< sb.x.len:
            if sb.x[i].y < T(0):
              sb.x[i].y = T(0)
          for i in 0 ..< sb.x.len:
            sb.vel[i] = (sb.x[i] - sb.xPrev[i]) * (T(1) / h) * T(0.995)
      var minX = T(1e9); var maxX = T(-1e9); var maxY = T(-1e9)
      for p in sb.x:
        minX = min(minX, p.x); maxX = max(maxX, p.x); maxY = max(maxY, p.y)
      let modeStr = if coupled: "Coupled2x2" else: "Sequential"
      echo &"  A3 Floor nu={nuVal:.2f} ({modeStr:10s}): widthX={float64(maxX-minX):.4f}, heightY={float64(maxY):.4f}, volRatio={float64(sb.totalVolume()/v0):.4f}"

# ==============================================================================
# Section B: Soft-Rigid Narrowphase & Two-Way Coupling with PhysicsWorld
# ==============================================================================

type
  PointShapeHit[T: SomeFloat] = object
    hit: bool
    normal: Vec3[T]   # unit normal pointing OUT of rigid shape (towards soft vertex)
    penetration: T    # > 0 when penetrating (including vertex radius)
    contactPoint: Vec3[T] # on rigid surface in world space

func collidePointShape[T: SomeFloat](
  pWorld: Vec3[T];
  vRadius: T;
  shape: ConvexShape[T];
  xf: Transform[T];
): PointShapeHit[T] =
  let invXf = inverse(xf)
  let pLoc = transformPoint(invXf, pWorld)
  case shape.kind
  of skSphere:
    let dist = length(pLoc)
    let sumR = shape.radius + vRadius
    if dist < sumR:
      let nLoc = if dist > eps[T](): pLoc * (T(1) / dist) else: vec3(T(0), T(1), T(0))
      result.hit = true
      result.penetration = sumR - dist
      result.normal = rotate(xf.rotation, nLoc)
      result.contactPoint = transformPoint(xf, nLoc * shape.radius)
  of skBox:
    let he = shape.halfExtents
    let clamped = vec3(
      clamp(pLoc.x, -he.x, he.x),
      clamp(pLoc.y, -he.y, he.y),
      clamp(pLoc.z, -he.z, he.z),
    )
    let diff = pLoc - clamped
    let distSq = lengthSq(diff)
    if distSq > T(0):
      # Outside box
      let dist = sqrt(distSq)
      if dist < vRadius:
        let nLoc = diff * (T(1) / dist)
        result.hit = true
        result.penetration = vRadius - dist
        result.normal = rotate(xf.rotation, nLoc)
        result.contactPoint = transformPoint(xf, clamped)
    else:
      # Inside box: push out along minimum penetration face axis
      let dx = he.x - abs(pLoc.x)
      let dy = he.y - abs(pLoc.y)
      let dz = he.z - abs(pLoc.z)
      var nLoc: Vec3[T]
      var cLoc = pLoc
      var depth: T
      if dx <= dy and dx <= dz:
        let s = if pLoc.x >= T(0): T(1) else: T(-1)
        nLoc = vec3(s, T(0), T(0))
        cLoc.x = s * he.x
        depth = dx
      elif dy <= dz:
        let s = if pLoc.y >= T(0): T(1) else: T(-1)
        nLoc = vec3(T(0), s, T(0))
        cLoc.y = s * he.y
        depth = dy
      else:
        let s = if pLoc.z >= T(0): T(1) else: T(-1)
        nLoc = vec3(T(0), T(0), s)
        cLoc.z = s * he.z
        depth = dz
      result.hit = true
      result.penetration = depth + vRadius
      result.normal = rotate(xf.rotation, nLoc)
      result.contactPoint = transformPoint(xf, cLoc)
  of skCapsule:
    # Capsule segment along local Y from -halfHeight to +halfHeight
    let cy = clamp(pLoc.y, -shape.halfHeight, shape.halfHeight)
    let closestAxis = vec3(T(0), cy, T(0))
    let diff = pLoc - closestAxis
    let dist = length(diff)
    let sumR = shape.capsuleRadius + vRadius
    if dist < sumR:
      let nLoc = if dist > eps[T](): diff * (T(1) / dist) else: vec3(T(1), T(0), T(0))
      result.hit = true
      result.penetration = sumR - dist
      result.normal = rotate(xf.rotation, nLoc)
      result.contactPoint = transformPoint(xf, closestAxis + nLoc * shape.capsuleRadius)
  of skConvexHull:
    # Fallback via Layer 2 GJK for exterior; for prototype skip interior hull
    let suppA: SupportFn[T] = proc(d: Vec3[T]): Vec3[T] = supportLocal(shape, d)
    let suppB: SupportFn[T] = proc(d: Vec3[T]): Vec3[T] = pLoc
    let gjk = gjkClosestPoints(suppA, suppB)
    if not gjk.intersecting and gjk.distance < vRadius:
      let diff = pLoc - gjk.pointA
      let dist = length(diff)
      if dist > eps[T]():
        let nLoc = diff * (T(1) / dist)
        result.hit = true
        result.penetration = vRadius - dist
        result.normal = rotate(xf.rotation, nLoc)
        result.contactPoint = transformPoint(xf, gjk.pointA)

type
  CoupledRigid[T: SomeFloat] = object
    denseIdx: int32
    pos: Vec3[T]
    rot: Quat[T]
    linVel: Vec3[T]
    angVel: Vec3[T]
    dLinVel: Vec3[T]
    dAngVel: Vec3[T]
    invMass: T
    invInertiaWorld: Mat3[T]
    friction: T
    restitution: T
    shape: ConvexShape[T]
    isDynamic: bool

proc computeSoftAabb[T](s: SoftBody[T]; pad: T): Aabb[T] =
  var mn = vec3(T(1e30), T(1e30), T(1e30))
  var mx = vec3(T(-1e30), T(-1e30), T(-1e30))
  for p in s.x:
    mn = vec3(min(mn.x, p.x), min(mn.y, p.y), min(mn.z, p.z))
    mx = vec3(max(mx.x, p.x), max(mx.y, p.y), max(mx.z, p.z))
  let r = s.radius + pad
  Aabb[T](min: mn - vec3(r, r, r), max: mx + vec3(r, r, r))

proc stepSoftCoupled[T: SomeFloat](
  sb: var SoftBody[T];
  w: var PhysicsWorld[T];
  dt: T;
  substeps: int;
  gravity: Vec3[T];
  softFriction: T;
  softRestitution: T;
  damping: T = T(0.0);
) =
  let h = dt / T(substeps)
  # 1. Broadphase query against world BVH
  let sbAabb = computeSoftAabb(sb, T(0.25))
  var candIds: seq[int32] = @[]
  w.bvh.queryAabb(sbAabb, candIds)
  candIds.sort()

  # Snapshot colliding rigid bodies
  var rigids: seq[CoupledRigid[T]] = @[]
  for idx in candIds:
    let sim = w.arena.sims[idx]
    let st = w.arena.states[idx]
    rigids.add CoupledRigid[T](
      denseIdx: idx,
      pos: sim.pos,
      rot: sim.rot,
      linVel: st.linVel,
      angVel: st.angVel,
      dLinVel: zeroVec3[T](),
      dAngVel: zeroVec3[T](),
      invMass: if sim.kind == btDynamic: sim.invMass else: T(0),
      invInertiaWorld: if sim.kind == btDynamic: sim.invInertiaWorld else: zeroMat3[T](),
      friction: sqrt(max(T(0), softFriction * sim.friction)),
      restitution: max(softRestitution, sim.restitution),
      shape: sim.shape,
      isDynamic: sim.kind == btDynamic,
    )

  # Track contact hits per substep so velocity-level restitution/friction runs cleanly
  type VertexHit = object
    vIdx: int32
    rIdx: int32
    normal: Vec3[T]
    pen: T
    rArm: Vec3[T]
    vRelPre: Vec3[T]

  var hits: seq[VertexHit] = @[]

  for sub in 0 ..< substeps:
    hits.setLen(0)
    # Predict soft positions
    for i in 0 ..< sb.x.len:
      sb.xPrev[i] = sb.x[i]
      if sb.w[i] > T(0):
        sb.vel[i] = sb.vel[i] + gravity * h
        sb.x[i] = sb.x[i] + sb.vel[i] * h

    # Solve internal SNH constraints (Coupled 2x2)
    for t in sb.tets:
      sb.solveSnhCoupled(t, h)

    # First-order BDF velocity before geometric depenetration
    for i in 0 ..< sb.x.len:
      if sb.w[i] > T(0):
        sb.vel[i] = (sb.x[i] - sb.xPrev[i]) * (T(1) / h)

    # Soft-rigid narrowphase + position depenetration + velocity impulse (Mueller 2020 / Jolt)
    let frac = T(sub + 1) / T(substeps)
    for ri in 0 ..< rigids.len:
      let rPos = rigids[ri].pos + rigids[ri].linVel * (dt * frac)
      let xf = transform(rigids[ri].rot, rPos)
      for vi in 0 ..< sb.x.len:
        if sb.w[vi] <= T(0): continue
        let hit = collidePointShape(sb.x[vi], sb.radius, rigids[ri].shape, xf)
        if hit.hit:
          let rArm = hit.contactPoint - rPos
          let vR = rigids[ri].linVel + cross(rigids[ri].angVel, rArm)
          let vRel = sb.vel[vi] - vR
          # Depenetrate soft vertex out of rigid body
          sb.x[vi] = sb.x[vi] + hit.normal * hit.penetration
          hits.add VertexHit(
            vIdx: int32(vi),
            rIdx: int32(ri),
            normal: hit.normal,
            pen: hit.penetration,
            rArm: rArm,
            vRelPre: vRel,
          )

    # Velocity-level normal restitution + isotropic Coulomb friction impulse
    for ch in hits:
      let vi = ch.vIdx
      let ri = ch.rIdx
      let n = ch.normal
      let rArm = ch.rArm
      let ws = sb.w[vi]
      let wr = rigids[ri].invMass
      let rxn = cross(rArm, n)
      let wrGen = wr + dot(rxn, rigids[ri].invInertiaWorld * rxn)
      let wTot = ws + wrGen
      if wTot <= T(0): continue

      # Current relative velocity
      let vR = rigids[ri].linVel + cross(rigids[ri].angVel, rArm)
      let vRel = sb.vel[vi] - vR
      let vn = dot(vRel, n)

      var jn = T(0)
      if vn < T(0):
        let restThresh = T(2) * length(gravity) * h
        let e = if -vn > restThresh: rigids[ri].restitution else: T(0)
        jn = -(T(1) + e) * vn / wTot

      # Tangential isotropic Coulomb friction bounded by mu * (jn + geometric normal impulse)
      let vt = vRel - n * vn
      let vtLen = length(vt)
      var pt = zeroVec3[T]()
      if vtLen > eps[T]():
        # Effective normal impulse for friction cone: max(jn, geometric depenetration impulse)
        let jnGeom = (ch.pen / h) / wTot
        let jnEff = max(jn, jnGeom)
        let jtMax = rigids[ri].friction * jnEff
        let jtStop = vtLen / wTot
        let jt = min(jtMax, jtStop)
        pt = vt * (-jt / vtLen)

      let pTot = n * jn + pt
      sb.vel[vi] = sb.vel[vi] + pTot * ws
      if rigids[ri].isDynamic:
        let dvR = pTot * (-wr)
        let dwR = rigids[ri].invInertiaWorld * cross(rArm, pTot * T(-1))
        rigids[ri].linVel = rigids[ri].linVel + dvR
        rigids[ri].angVel = rigids[ri].angVel + dwR
        rigids[ri].dLinVel = rigids[ri].dLinVel + dvR
        rigids[ri].dAngVel = rigids[ri].dAngVel + dwR

    if damping > T(0):
      let dampFactor = max(T(0), T(1) - damping * h)
      for i in 0 ..< sb.vel.len:
        sb.vel[i] = sb.vel[i] * dampFactor

  # Write back accumulated impulses to PhysicsWorld rigid bodies & wake them
  for r in rigids:
    if r.isDynamic and (lengthSq(r.dLinVel) > T(0) or lengthSq(r.dAngVel) > T(0)):
      w.arena.states[r.denseIdx].linVel = w.arena.states[r.denseIdx].linVel + r.dLinVel
      w.arena.states[r.denseIdx].angVel = w.arena.states[r.denseIdx].angVel + r.dAngVel
      w.wakeBody(w.arena.sims[r.denseIdx].handle)

proc runSectionB[T: SomeFloat](label: string) =
  echo &"\n=== SECTION B ({label}): Soft-Rigid Narrowphase & Two-Way Coupling ==="
  let dt = T(1.0 / 60.0)

  # B1: Free-space 3D off-center collision (soft cube vs dynamic rigid box, zero gravity)
  # Measure exact linear & angular momentum conservation
  block:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    var w = initWorld[T](cfg)
    var rDef = BodyDef[T](
      kind: btDynamic,
      pos: vec3(T(1.55), T(0.3), T(0.2)),
      rot: identityQuat[T](),
      linVel: vec3(T(-1.5), T(0), T(0)),
      angVel: zeroVec3[T](),
      mass: T(2.0),
      shape: boxShape(vec3(T(0.5), T(0.5), T(0.5))),
      friction: T(0.4),
      restitution: T(0.5),
      gravityScale: T(0),
    )
    let rH = w.createBody(rDef)
    var sb = buildSoftBox[T](2, 2, 2, vec3(T(1), T(1), T(1)), vec3(T(0), T(0), T(0)), T(1.0), T(2e3), T(0.3), T(0.02))
    for i in 0 ..< sb.vel.len:
      sb.vel[i] = vec3(T(2.0), T(0), T(0))

    proc totalMom(sb: SoftBody[T]; w: PhysicsWorld[T]; rH: BodyHandle): (Vec3[T], Vec3[T]) =
      var P = zeroVec3[T]()
      var L = zeroVec3[T]()
      for i in 0 ..< sb.x.len:
        if sb.w[i] > T(0):
          let m = T(1) / sb.w[i]
          let pi = sb.vel[i] * m
          P = P + pi
          L = L + cross(sb.x[i], pi)
      let dIdx = int(w.arena.denseIndex(rH))
      let sim = w.arena.sims[dIdx]
      let st = w.arena.states[dIdx]
      let mr = T(1) / sim.invMass
      let pr = st.linVel * mr
      P = P + pr
      # World inertia tensor I_w = R * diag(I_body) * R^T
      let ib = vec3(T(1)/sim.invInertiaBody.x, T(1)/sim.invInertiaBody.y, T(1)/sim.invInertiaBody.z)
      let rm = toMat3(sim.rot)
      let iw = rm * mat3FromColumns(vec3(ib.x, T(0), T(0)), vec3(T(0), ib.y, T(0)), vec3(T(0), T(0), ib.z)) * transpose(rm)
      L = L + cross(sim.pos, pr) + iw * st.angVel
      (P, L)

    let (p0, l0) = totalMom(sb, w, rH)
    for frame in 0 ..< 15:
      stepSoftCoupled(sb, w, dt, 10, zeroVec3[T](), T(0.4), T(0.5))
      w.step(dt)
    let (p1, l1) = totalMom(sb, w, rH)
    let dIdx = int(w.arena.denseIndex(rH))
    let rAngVel = length(w.arena.states[dIdx].angVel)
    echo &"  B1 Free3D Momentum: |dP|={float64(length(p1-p0)):.3e}, |dL|={float64(length(l1-l0)):.3e}, rigid|w|={float64(rAngVel):.4f} rad/s"

  # B2: Dynamic rigid box dropped onto a soft cushion on a static floor (mass ratios)
  for rigidMass in [1.0, 5.0]:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    var w = initWorld[T](cfg)
    discard w.createBody(BodyDef[T](
      kind: btStatic,
      pos: vec3(T(0), T(-0.5), T(0)),
      rot: identityQuat[T](),
      shape: boxShape(vec3(T(10), T(0.5), T(10))),
      friction: T(0.6),
      restitution: T(0.0),
    ))
    let rH = w.createBody(BodyDef[T](
      kind: btDynamic,
      pos: vec3(T(0.5), T(1.55), T(0.5)),
      rot: identityQuat[T](),
      mass: T(rigidMass),
      shape: boxShape(vec3(T(0.35), T(0.35), T(0.35))),
      friction: T(0.5),
      restitution: T(0.1),
      gravityScale: T(1),
    ))
    var sb = buildSoftBox[T](2, 2, 2, vec3(T(1), T(1), T(1)), vec3(T(0), T(0.02), T(0)), T(1.0), T(5e3), T(0.35), T(0.02))
    var maxPen = T(0)
    var finiteOk = true
    for frame in 0 ..< 120:
      stepSoftCoupled(sb, w, dt, 10, cfg.gravity, T(0.5), T(0.1), T(1.0))
      w.step(dt)
      for p in sb.x:
        if not isFinite(p.x) or not isFinite(p.y) or not isFinite(p.z): finiteOk = false
        if p.y < T(0): maxPen = max(maxPen, -p.y)
    let dIdx = int(w.arena.denseIndex(rH))
    let rPos = w.arena.sims[dIdx].pos
    let rVel = length(w.arena.states[dIdx].linVel)
    echo &"  B2 RigidOnSoft (mR={rigidMass:.0f}kg, mS=1kg): finite={finiteOk}, rigidY={float64(rPos.y):.4f}, rigid|v|={float64(rVel):.4f}, maxFloorPen={float64(maxPen):.4f}"

  # B3: Inclined rigid ramp friction test (20 deg, tan(20)=0.3640)
  for mu in [0.5, 0.2]:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    var w = initWorld[T](cfg)
    let angle = T(20.0 * PI / 180.0)
    let rampRot = quatFromAxisAngle(vec3(T(0), T(0), T(1)), -angle)
    discard w.createBody(BodyDef[T](
      kind: btStatic,
      pos: vec3(T(0), T(-0.5), T(0)),
      rot: rampRot,
      shape: boxShape(vec3(T(10), T(0.5), T(10))),
      friction: T(mu),
      restitution: T(0.0),
    ))
    var sb = buildSoftBox[T](2, 2, 2, vec3(T(0.6), T(0.6), T(0.6)), vec3(T(-0.3), T(0.25), T(-0.3)), T(100.0), T(5e4), T(0.35), T(0.01))
    # Rotate soft box to match ramp so it sits flat
    for i in 0 ..< sb.x.len:
      sb.x[i] = rotate(rampRot, sb.x[i]) + vec3(T(0), T(0.02), T(0))
      sb.xPrev[i] = sb.x[i]
    let xStart = sb.x[0]
    for frame in 0 ..< 90:
      stepSoftCoupled(sb, w, dt, 10, cfg.gravity, T(mu), T(0.0), T(0.5))
      w.step(dt)
    let slideDist = length(sb.x[0] - xStart)
    echo &"  B3 Ramp 20deg (mu={mu:.1f}, tan20=0.364): slideDist={float64(slideDist):.4f} m"

  # B4: Bitwise determinism check
  var hashes: array[2, uint64]
  for run in 0 .. 1:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    var w = initWorld[T](cfg)
    discard w.createBody(BodyDef[T](
      kind: btStatic, pos: vec3(T(0), T(-0.5), T(0)), rot: identityQuat[T](),
      shape: boxShape(vec3(T(10), T(0.5), T(10))), friction: T(0.5), restitution: T(0.0),
    ))
    discard w.createBody(BodyDef[T](
      kind: btDynamic, pos: vec3(T(0.5), T(1.5), T(0.5)), rot: identityQuat[T](),
      mass: T(2.0), shape: sphereShape(T(0.35)), friction: T(0.4), restitution: T(0.3), gravityScale: T(1),
    ))
    var sb = buildSoftBox[T](2, 2, 2, vec3(T(1), T(1), T(1)), vec3(T(0), T(0.02), T(0)), T(1.0), T(5e3), T(0.35), T(0.02))
    for frame in 0 ..< 30:
      stepSoftCoupled(sb, w, dt, 8, cfg.gravity, T(0.4), T(0.3), T(0.5))
      w.step(dt)
    var sh = initStateHasher()
    for p in sb.x:
      sh.update(p)
    hashes[run] = sh.finish()
  echo &"  B4 Determinism: run0=0x{hashes[0]:016x}, run1=0x{hashes[1]:016x}, match={hashes[0] == hashes[1]}"

# ==============================================================================
# Section C: Self-Collision Broadphase (DynamicBvh vs Deterministic Spatial Hash)
# ==============================================================================

type
  SpatialHashGrid = object
    cellSize: float64
    invCellSize: float64
    tableSize: int
    cellStarts: seq[int32]
    entries: seq[int32]
    cellHashes: seq[int32]

proc hashCoord(ix, iy, iz, tableSize: int): int {.inline.} =
  let h = (ix * 92837111) xor (iy * 689287499) xor (iz * 283923481)
  let m = h mod tableSize
  if m < 0: m + tableSize else: m

proc querySpatialHashPairs(pts: seq[Vec3[float64]]; radius: float64; outPairs: var seq[BodyPair]) =
  let n = pts.len
  let cellSize = 2.0 * radius
  let invC = 1.0 / cellSize
  let tableSize = max(64, 2 * n)
  var counts = newSeq[int32](tableSize + 1)
  var cellIdx = newSeq[int32](n)
  for i in 0 ..< n:
    let ix = int(floor(pts[i].x * invC))
    let iy = int(floor(pts[i].y * invC))
    let iz = int(floor(pts[i].z * invC))
    let h = hashCoord(ix, iy, iz, tableSize)
    cellIdx[i] = int32(h)
    inc counts[h]
  # Prefix sum
  var sum = 0'i32
  for h in 0 ..< tableSize:
    let c = counts[h]
    counts[h] = sum
    sum += c
  counts[tableSize] = sum
  var writePos = counts
  var entries = newSeq[int32](n)
  for i in 0 ..< n:
    let h = int(cellIdx[i])
    entries[writePos[h]] = int32(i)
    inc writePos[h]

  outPairs.setLen(0)
  let r2 = (2.0 * radius) * (2.0 * radius)
  var seen = initTable[int64, bool](n * 4)
  for i in 0 ..< n:
    let ix = int(floor(pts[i].x * invC))
    let iy = int(floor(pts[i].y * invC))
    let iz = int(floor(pts[i].z * invC))
    for dx in -1 .. 1:
      for dy in -1 .. 1:
        for dz in -1 .. 1:
          let h = hashCoord(ix + dx, iy + dy, iz + dz, tableSize)
          for k in counts[h] ..< counts[h + 1]:
            let j = int(entries[k])
            if j <= i: continue
            let key = (int64(i) shl 32) or int64(j)
            if not seen.hasKey(key):
              seen[key] = true
              if lengthSq(pts[i] - pts[j]) <= r2:
                outPairs.add BodyPair(a: int32(i), b: int32(j))
  outPairs.sort(proc(x, y: BodyPair): int =
    if x.a != y.a: cmp(x.a, y.a) else: cmp(x.b, y.b)
  )

proc runSectionC() =
  echo "\n=== SECTION C: Self-Collision Broadphase (DynamicBvh vs Spatial Hash) ==="
  for side in [16, 32, 64]:
    let n = side * side
    let spacing = 0.05
    let radius = 0.028 # slightly > half-spacing so neighbors & folds overlap
    var pts = newSeq[Vec3[float64]](n)
    # Folded cloth sheet (S-wave fold so non-adjacent vertices collide!)
    for j in 0 ..< side:
      for i in 0 ..< side:
        let u = float64(i) * spacing
        let v = float64(j) * spacing
        let x = u
        let y = 0.04 * sin(v * 8.0)
        let z = if j < side div 2: v else: (float64(side - 1 - j) * spacing) + 0.02
        pts[j * side + i] = vec3(x, y, z)

    # 1. DynamicBvh full build + queryPairs
    let t0 = cpuTime()
    var bvh = initDynamicBvh[float64](n * 2, fatMargin = 0.0)
    var proxies = newSeq[ProxyId](n)
    let rVec = vec3(radius, radius, radius)
    for i in 0 ..< n:
      proxies[i] = bvh.insert(int32(i), Aabb[float64](min: pts[i] - rVec, max: pts[i] + rVec))
    var bvhPairs: seq[BodyPair] = @[]
    bvh.queryPairs(bvhPairs)
    # Filter exact sphere overlap & sort
    var bvhExact: seq[BodyPair] = @[]
    let r2 = (2.0 * radius) * (2.0 * radius)
    for p in bvhPairs:
      if lengthSq(pts[p.a] - pts[p.b]) <= r2:
        bvhExact.add p
    bvhExact.sort(proc(x, y: BodyPair): int =
      if x.a != y.a: cmp(x.a, y.a) else: cmp(x.b, y.b)
    )
    let bvhRebuildMs = (cpuTime() - t0) * 1000.0

    # 2. DynamicBvh incremental update (small deformation) + queryPairs
    for i in 0 ..< n:
      pts[i].y += 0.002 * sin(float64(i))
    let t1 = cpuTime()
    for i in 0 ..< n:
      let ab = Aabb[float64](min: pts[i] - rVec, max: pts[i] + rVec)
      discard bvh.update(proxies[i], ab, zeroVec3[float64]())
    bvhPairs.setLen(0)
    bvh.queryPairs(bvhPairs)
    bvhExact.setLen(0)
    for p in bvhPairs:
      if lengthSq(pts[p.a] - pts[p.b]) <= r2:
        bvhExact.add p
    bvhExact.sort(proc(x, y: BodyPair): int =
      if x.a != y.a: cmp(x.a, y.a) else: cmp(x.b, y.b)
    )
    let bvhUpdateMs = (cpuTime() - t1) * 1000.0

    # 3. Spatial Hash Grid
    let t2 = cpuTime()
    var shPairs: seq[BodyPair] = @[]
    querySpatialHashPairs(pts, radius, shPairs)
    let shMs = (cpuTime() - t2) * 1000.0

    # Check exact agreement between DynamicBvh and Spatial Hash
    let exactMatch = (bvhExact == shPairs)
    echo &"  N={n:4d} ({side}x{side}): BVH_rebuild={bvhRebuildMs:6.2f}ms, BVH_update={bvhUpdateMs:6.2f}ms (cands={bvhPairs.len}), SpatialHash={shMs:6.2f}ms, exactPairs={shPairs.len}, match={exactMatch}"

when isMainModule:
  runSectionA[float64]("float64")
  runSectionA[float32]("float32")
  runSectionB[float64]("float64")
  runSectionB[float32]("float32")
  runSectionC()
