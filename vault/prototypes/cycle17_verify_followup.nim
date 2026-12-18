## Cycle 17 Follow-Up Verification:
##   1. Verify exact |dL| conservation when rArm = x_i - x_R and rigid pose is updated per substep
##   2. Verify Mueller (2020) §3.5 positional Coulomb static/dynamic friction on 20 deg ramp
##   3. Fair apples-to-apples Spatial Hash (zero Table alloc) vs DynamicBvh at N=256..4096
##   4. Verify SNH Psi(0) - Psi(I) = (lambda - mu)/2 barrier across nu = 0.15, 0.24, 0.26, 0.30

import std/[math, algorithm, strformat, times]
import nim_physics/math/[scalar, vec3, mat3, quat, transform, aabb]
import nim_physics/collision/[shapes, broadphase]
import nim_physics/dynamics/[arena, solver, world]

# --- 1 & 2: Minimal soft box + positional friction + exact substep rigid-soft coupling ---
type
  TetRest[T: SomeFloat] = object
    v: array[4, int32]
    q: Mat3[T]
    restVol, alphaD, alphaH: T

  SoftBody[T: SomeFloat] = object
    x, xPrev, vel: seq[Vec3[T]]
    w: seq[T]
    tets: seq[TetRest[T]]
    gamma, radius: T

proc vid(i, j, k, nx, ny: int): int32 = int32(i + (nx + 1) * (j + (ny + 1) * k))
func signedSixVol[T](a, b, c, d: Vec3[T]): T = dot(b - a, cross(c - a, d - a))
func lame(E, nu: float64): (float64, float64) =
  (E / (2.0 * (1.0 + nu)), E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)))

proc buildSoftBox[T: SomeFloat](nx, ny, nz: int; size, origin: Vec3[T]; density, E, nu: T; radius = T(0)): SoftBody[T] =
  var verts: seq[Vec3[T]] = @[]
  var tets: seq[array[4, int32]] = @[]
  for k in 0 .. nz:
    for j in 0 .. ny:
      for i in 0 .. nx:
        verts.add origin + vec3(size.x * T(i) / T(nx), size.y * T(j) / T(ny), size.z * T(k) / T(nz))
  for k in 0 ..< nz:
    for j in 0 ..< ny:
      for i in 0 ..< nx:
        let c000 = vid(i,j,k,nx,ny)
        let c100 = vid(i+1,j,k,nx,ny)
        let c010 = vid(i,j+1,k,nx,ny)
        let c110 = vid(i+1,j+1,k,nx,ny)
        let c001 = vid(i,j,k+1,nx,ny)
        let c101 = vid(i+1,j,k+1,nx,ny)
        let c011 = vid(i,j+1,k+1,nx,ny)
        let c111 = vid(i+1,j+1,k+1,nx,ny)
        if ((i + j + k) and 1) == 0:
          tets.add [c000,c100,c010,c001]; tets.add [c110,c100,c111,c010]; tets.add [c101,c100,c001,c111]; tets.add [c011,c010,c111,c001]; tets.add [c100,c010,c111,c001]
        else:
          tets.add [c100,c110,c000,c101]; tets.add [c010,c000,c110,c011]; tets.add [c001,c000,c101,c011]; tets.add [c111,c110,c011,c101]; tets.add [c000,c110,c011,c101]
  for t in mitems(tets):
    if signedSixVol(verts[t[0]], verts[t[1]], verts[t[2]], verts[t[3]]) < T(0): swap(t[2], t[3])
  result.x = verts; result.xPrev = verts; result.vel = newSeq[Vec3[T]](verts.len); result.w = newSeq[T](verts.len); result.radius = radius
  let (mu, lam) = lame(float64(E), float64(nu))
  result.gamma = T(1.0 + mu / lam)
  for t in tets:
    let x0 = verts[t[0]]
    let dm = mat3FromColumns(verts[t[1]] - x0, verts[t[2]] - x0, verts[t[3]] - x0)
    let vol = determinant(dm) / T(6)
    var r = TetRest[T](v: t, q: inverse(dm), restVol: vol, alphaD: T(1)/(T(mu)*vol), alphaH: T(1)/(T(lam)*vol))
    for k in 0 .. 3: result.w[t[k]] += vol * density / T(4)
    result.tets.add r
  for i in 0 ..< result.w.len:
    if result.w[i] > T(0): result.w[i] = T(1) / result.w[i]

proc solveSnhCoupled[T](s: var SoftBody[T]; t: TetRest[T]; h: T) =
  let h2 = h * h
  let x0 = s.x[t.v[0]]
  let f = mat3FromColumns(s.x[t.v[1]] - x0, s.x[t.v[2]] - x0, s.x[t.v[3]] - x0) * t.q
  let rs = sqrt(lengthSq(f.col(0)) + lengthSq(f.col(1)) + lengthSq(f.col(2)))
  let qT = transpose(t.q)
  var gd1, gd2, gd3, gd0: Vec3[T]
  var cD = T(0)
  if rs > T(1e-12):
    let invR = T(1) / rs
    let mD = f * qT
    gd1 = mD.col(0) * invR; gd2 = mD.col(1) * invR; gd3 = mD.col(2) * invR; gd0 = -(gd1 + gd2 + gd3)
    cD = rs
  let cH = determinant(f) - s.gamma
  let cof = mat3FromColumns(cross(f.col(1), f.col(2)), cross(f.col(2), f.col(0)), cross(f.col(0), f.col(1)))
  let mH = cof * qT
  let gh1 = mH.col(0); let gh2 = mH.col(1); let gh3 = mH.col(2); let gh0 = -(gh1 + gh2 + gh3)
  let w0 = s.w[t.v[0]]; let w1 = s.w[t.v[1]]; let w2 = s.w[t.v[2]]; let w3 = s.w[t.v[3]]
  let a11 = w0*lengthSq(gd0) + w1*lengthSq(gd1) + w2*lengthSq(gd2) + w3*lengthSq(gd3) + t.alphaD / h2
  let a22 = w0*lengthSq(gh0) + w1*lengthSq(gh1) + w2*lengthSq(gh2) + w3*lengthSq(gh3) + t.alphaH / h2
  let a12 = w0*dot(gd0, gh0) + w1*dot(gd1, gh1) + w2*dot(gd2, gh2) + w3*dot(gd3, gh3)
  let det = a11 * a22 - a12 * a12
  if det <= T(1e-30) or not isFinite(det): return
  let invDet = T(1) / det
  let dlD = (-a22 * cD + a12 * cH) * invDet
  let dlH = (a12 * cD - a11 * cH) * invDet
  s.x[t.v[0]] = s.x[t.v[0]] + (gd0 * dlD + gh0 * dlH) * w0
  s.x[t.v[1]] = s.x[t.v[1]] + (gd1 * dlD + gh1 * dlH) * w1
  s.x[t.v[2]] = s.x[t.v[2]] + (gd2 * dlD + gh2 * dlH) * w2
  s.x[t.v[3]] = s.x[t.v[3]] + (gd3 * dlD + gh3 * dlH) * w3

type Hit[T] = object
  hit: bool
  normal: Vec3[T]
  pen: T

func collidePointBox[T](pWorld: Vec3[T]; vRadius: T; he: Vec3[T]; xf: Transform[T]): Hit[T] =
  let pLoc = transformPoint(inverse(xf), pWorld)
  let clamped = vec3(clamp(pLoc.x, -he.x, he.x), clamp(pLoc.y, -he.y, he.y), clamp(pLoc.z, -he.z, he.z))
  let diff = pLoc - clamped
  let d2 = lengthSq(diff)
  if d2 > T(0):
    let d = sqrt(d2)
    if d < vRadius:
      return Hit[T](hit: true, normal: rotate(xf.rotation, diff * (T(1)/d)), pen: vRadius - d)
  else:
    let dx = he.x - abs(pLoc.x); let dy = he.y - abs(pLoc.y); let dz = he.z - abs(pLoc.z)
    var nLoc: Vec3[T]; var depth: T
    if dx <= dy and dx <= dz:
      nLoc = vec3(if pLoc.x >= T(0): T(1) else: T(-1), T(0), T(0)); depth = dx
    elif dy <= dz:
      nLoc = vec3(T(0), if pLoc.y >= T(0): T(1) else: T(-1), T(0)); depth = dy
    else:
      nLoc = vec3(T(0), T(0), if pLoc.z >= T(0): T(1) else: T(-1)); depth = dz
    return Hit[T](hit: true, normal: rotate(xf.rotation, nLoc), pen: depth + vRadius)

# Test 1: Exact angular momentum conservation when lever arm uses exact x_i - x_R
echo "=== TEST 1: Exact |dP| and |dL| with rArm = x_i - x_R (substep-synchronized rigid pose) ==="
block:
  var sb = buildSoftBox[float64](2, 2, 2, vec3(1.0, 1.0, 1.0), vec3(0.0, 0.0, 0.0), 1.0, 2e3, 0.3, 0.02)
  for i in 0 ..< sb.vel.len: sb.vel[i] = vec3(2.0, 0.0, 0.0)
  var rPos = vec3(1.55, 0.3, 0.2)
  var rRot = identityQuat[float64]()
  var rVel = vec3(-1.5, 0.0, 0.0)
  var rAng = zeroVec3[float64]()
  let rMass = 2.0
  let rInvM = 1.0 / rMass
  let he = vec3(0.5, 0.5, 0.5)
  let ib = rMass * (1.0 + 1.0) / 12.0 # cube of side 1.0 -> I = m/6 * I3
  let invIb = 1.0 / ib

  proc mom(): (Vec3[float64], Vec3[float64]) =
    var P = rVel * rMass
    var L = cross(rPos, rVel * rMass) + rAng * ib
    for i in 0 ..< sb.x.len:
      let m = 1.0 / sb.w[i]
      P = P + sb.vel[i] * m
      L = L + cross(sb.x[i], sb.vel[i] * m)
    (P, L)

  let (p0, l0) = mom()
  let dt = 1.0 / 60.0
  let S = 10
  let h = dt / float64(S)
  for frame in 0 ..< 15:
    for sub in 0 ..< S:
      # Predict both soft and rigid synchronously
      rPos = rPos + rVel * h
      let wLen = length(rAng)
      if wLen > 1e-12:
        rRot = normalize(quatFromAxisAngle(rAng * (1.0 / wLen), wLen * h) * rRot)
      for i in 0 ..< sb.x.len:
        sb.xPrev[i] = sb.x[i]
        sb.x[i] = sb.x[i] + sb.vel[i] * h
      for t in sb.tets: sb.solveSnhCoupled(t, h)
      for i in 0 ..< sb.x.len:
        sb.vel[i] = (sb.x[i] - sb.xPrev[i]) / h
      # Velocity-level impulse at exact current vertex x_i with rArm = x_i - rPos
      let xf = transform(rRot, rPos)
      for i in 0 ..< sb.x.len:
        let hit = collidePointBox(sb.x[i], sb.radius, he, xf)
        if hit.hit:
          let rArm = sb.x[i] - rPos
          let n = hit.normal
          let vR = rVel + cross(rAng, rArm)
          let vRel = sb.vel[i] - vR
          let vn = dot(vRel, n)
          if vn < 0.0:
            let rxn = cross(rArm, n)
            let wTot = sb.w[i] + rInvM + dot(rxn, rxn) * invIb
            let jn = -(1.0 + 0.5) * vn / wTot
            let pTot = n * jn
            sb.vel[i] = sb.vel[i] + pTot * sb.w[i]
            rVel = rVel - pTot * rInvM
            rAng = rAng - cross(rArm, pTot) * invIb
  let (p1, l1) = mom()
  echo &"  Substep-sync exact rArm=x_i-rPos: |dP|={length(p1-p0):.3e}, |dL|={length(l1-l0):.3e}, rigid|w|={length(rAng):.4f}"

# Test 2: Mueller (2020) §3.5 Positional Coulomb Static/Dynamic Friction on 20 deg ramp
echo "\n=== TEST 2: Mueller (2020) §3.5 Positional Coulomb Friction on 20 deg Ramp (tan20=0.364) ==="
for mu in [0.5, 0.2]:
  let angle = 20.0 * PI / 180.0
  let rampRot = quatFromAxisAngle(vec3(0.0, 0.0, 1.0), -angle)
  let rampXf = transform(rampRot, vec3(0.0, -0.5, 0.0))
  let rampHe = vec3(10.0, 0.5, 10.0)
  var sb = buildSoftBox[float64](2, 2, 2, vec3(0.6, 0.6, 0.6), vec3(-0.3, 0.0, -0.3), 100.0, 5e4, 0.35, 0.01)
  for i in 0 ..< sb.x.len:
    sb.x[i] = rotate(rampRot, sb.x[i]) + vec3(0.0, 0.02, 0.0)
    sb.xPrev[i] = sb.x[i]
  let xStart = sb.x[0]
  let dt = 1.0 / 60.0; let S = 10; let h = dt / float64(S)
  let g = vec3(0.0, -9.81, 0.0)
  for frame in 0 ..< 90:
    for sub in 0 ..< S:
      for i in 0 ..< sb.x.len:
        sb.xPrev[i] = sb.x[i]
        sb.vel[i] = sb.vel[i] + g * h
        sb.x[i] = sb.x[i] + sb.vel[i] * h
      for t in sb.tets: sb.solveSnhCoupled(t, h)
      # Positional contact + Mueller 2020 §3.5 positional Coulomb friction
      for i in 0 ..< sb.x.len:
        let hit = collidePointBox(sb.x[i], sb.radius, rampHe, rampXf)
        if hit.hit:
          let n = hit.normal
          sb.x[i] = sb.x[i] + n * hit.pen
          let dx = sb.x[i] - sb.xPrev[i]
          let dxT = dx - n * dot(dx, n)
          let dxTLen = length(dxT)
          if dxTLen > 1e-12:
            if dxTLen < mu * hit.pen:
              # Static friction: cancel tangential displacement completely
              sb.x[i] = sb.x[i] - dxT
            else:
              # Dynamic friction: reduce tangential displacement by mu * pen
              sb.x[i] = sb.x[i] - dxT * min(1.0, (mu * hit.pen) / dxTLen)
      for i in 0 ..< sb.x.len:
        sb.vel[i] = (sb.x[i] - sb.xPrev[i]) / h
  echo &"  Ramp 20deg (mu={mu:.1f}, positional Coulomb): slideDist={length(sb.x[0] - xStart):.5f} m"

# Test 3: Zero-Table flat spatial hash (sorted cell-pair or stamp-dedup) vs DynamicBvh
echo "\n=== TEST 3: Fair Zero-Table Spatial Hash (timestamp-dedup) vs DynamicBvh ==="
proc querySpatialHashFast(pts: seq[Vec3[float64]]; radius: float64; outPairs: var seq[BodyPair]) =
  let n = pts.len
  let cellSize = 2.0 * radius
  let invC = 1.0 / cellSize
  let tableSize = max(64, 2 * n)
  var counts = newSeq[int32](tableSize + 1)
  var cellIdx = newSeq[int32](n)
  template hCoord(ix, iy, iz: int): int =
    let h = (ix * 92837111) xor (iy * 689287499) xor (iz * 283923481)
    let m = h mod tableSize
    if m < 0: m + tableSize else: m
  for i in 0 ..< n:
    let h = hCoord(int(floor(pts[i].x * invC)), int(floor(pts[i].y * invC)), int(floor(pts[i].z * invC)))
    cellIdx[i] = int32(h)
    inc counts[h]
  var sum = 0'i32
  for h in 0 ..< tableSize:
    let c = counts[h]; counts[h] = sum; sum += c
  counts[tableSize] = sum
  var writePos = counts
  var entries = newSeq[int32](n)
  for i in 0 ..< n:
    let h = int(cellIdx[i])
    entries[writePos[h]] = int32(i)
    inc writePos[h]
  outPairs.setLen(0)
  let r2 = (2.0 * radius) * (2.0 * radius)
  # O(N) timestamp dedup array (zero hash table allocations!)
  var stamp = newSeq[int32](n)
  for i in 0 ..< n:
    let curStamp = int32(i + 1)
    let ix = int(floor(pts[i].x * invC))
    let iy = int(floor(pts[i].y * invC))
    let iz = int(floor(pts[i].z * invC))
    for dx in -1 .. 1:
      for dy in -1 .. 1:
        for dz in -1 .. 1:
          let h = hCoord(ix + dx, iy + dy, iz + dz)
          for k in counts[h] ..< counts[h + 1]:
            let j = int(entries[k])
            if j <= i or stamp[j] == curStamp: continue
            stamp[j] = curStamp
            if lengthSq(pts[i] - pts[j]) <= r2:
              outPairs.add BodyPair(a: int32(i), b: int32(j))
  outPairs.sort(proc(x, y: BodyPair): int =
    if x.a != y.a: cmp(x.a, y.a) else: cmp(x.b, y.b)
  )

for side in [16, 32, 64]:
  let n = side * side
  let spacing = 0.05; let radius = 0.028
  var pts = newSeq[Vec3[float64]](n)
  for j in 0 ..< side:
    for i in 0 ..< side:
      let u = float64(i) * spacing; let v = float64(j) * spacing
      pts[j * side + i] = vec3(u, 0.04 * sin(v * 8.0), if j < side div 2: v else: float64(side - 1 - j) * spacing + 0.02)
  let t0 = cpuTime()
  var bvh = initDynamicBvh[float64](n * 2, fatMargin = 0.0)
  let rVec = vec3(radius, radius, radius)
  for i in 0 ..< n: discard bvh.insert(int32(i), Aabb[float64](min: pts[i] - rVec, max: pts[i] + rVec))
  var bvhPairs: seq[BodyPair] = @[]
  bvh.queryPairs(bvhPairs)
  var bvhExact: seq[BodyPair] = @[]
  let r2 = (2.0 * radius) * (2.0 * radius)
  for p in bvhPairs:
    if lengthSq(pts[p.a] - pts[p.b]) <= r2: bvhExact.add p
  bvhExact.sort(proc(x, y: BodyPair): int = (if x.a != y.a: cmp(x.a, y.a) else: cmp(x.b, y.b)))
  let bvhMs = (cpuTime() - t0) * 1000.0

  let t1 = cpuTime()
  var shPairs: seq[BodyPair] = @[]
  querySpatialHashFast(pts, radius, shPairs)
  let shMs = (cpuTime() - t1) * 1000.0
  echo &"  N={n:4d}: DynamicBvh={bvhMs:5.2f}ms, FlatSpatialHash={shMs:5.2f}ms, speedup={bvhMs/shMs:.2f}x, exactPairs={shPairs.len}, match={bvhExact == shPairs}"

# Test 4: Verify SNH Psi(0) - Psi(I) = (lambda - mu)/2 theorem
echo "\n=== TEST 4: SNH Energy at F=0 vs F=I (Psi(0) - Psi(I) = (lambda - mu)/2) ==="
for nu in [0.10, 0.20, 0.25, 0.30, 0.45]:
  let (mu, lam) = lame(1e5, nu)
  let gamma = 1.0 + mu / lam
  let psiI = 0.5 * lam * (1.0 - gamma) * (1.0 - gamma)
  let psi0 = 0.5 * mu * (0.0 - 3.0) + 0.5 * lam * (0.0 - gamma) * (0.0 - gamma)
  echo &"  nu={nu:.2f}: lambda/mu={lam/mu:.4f}, Psi(0)-Psi(I)={psi0-psiI:+.2f} J/m^3, (lam-mu)/2={(lam-mu)/2.0:+.2f} J/m^3"
