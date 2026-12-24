## Cycle 166 (Slot 2) — Build Slice 42 Live Pre-Flight Prototype
## Directly imports real nim_physics (PhysicsWorld, BodyArena, CompoundShape, HeightField,
## StateHasher, ForkJoinPool) to verify:
##   1. 1-SVD/step post-G2P particleTau buffer (maxYieldExcess == 0 immediately post-step)
##   2. Real PhysicsWorld[T] two-way momentum conservation: ckConvex + ckCompound + isSensor skip
##   3. Sleep wake-on-impulse (sleeping dynamic rigid body woken by MPM impact)
##   4. ckHeightField O(1) grid-node terrain SDF coupling (Drucker-Prager granular slope)
##   5. step() == stepParallel(T1/T4/T8) & --mm:arc == --mm:orc bit-exact hash parity
##   6. Steady-state zero allocations under -d:nimAllocStats (--mm:arc & --mm:orc)

import std/[math, strformat]
import ../../src/nim_physics

type
  MpmMaterialKind* = enum
    mmkElastic
    mmkSnow
    mmkSand
    mmkVonMises

  MpmMaterial*[T: SomeFloat] = object
    kind*: MpmMaterialKind
    mu0*, lam0*: T
    thetaC*, thetaS*, xi*: T
    alphaDP*: T
    sigmaY*: T

  MpmParticle*[T: SomeFloat] = object
    pos*, vel*: Vec3[T]
    C*, F*: Mat3[T]
    mass*, vol0*, Jp*: T
    matIdx*: int32

  MpmConfig*[T: SomeFloat] = object
    nx*, ny*, nz*: int32
    origin*: Vec3[T]
    h*: T
    gravity*: Vec3[T]
    cflFactor*: T
    minSubstepDt*: T
    maxSubsteps*: int32
    wallFriction*: T
    wallRestitution*: T
    boundaryPad*: int32
    couplingSweeps*: int32
    collisionMask*: uint32

  MpmSystem*[T: SomeFloat] = object
    cfg*: MpmConfig[T]
    invH*: T
    materials*: seq[MpmMaterial[T]]
    particles*: seq[MpmParticle[T]]
    particleTau*: seq[Mat3[T]]
    tauDirty*: bool
    gridM*: seq[T]
    gridP*: seq[Vec3[T]]
    gridV*: seq[Vec3[T]]
    nodeStamp*: seq[uint32]
    activeNodes*: seq[int32]
    stepStamp*: uint32
    # Pre-allocated rigid coupling snapshot (zero steady-state allocs)
    snapPos*: seq[Vec3[T]]
    snapRot*: seq[Quat[T]]
    snapInvIW*: seq[Mat3[T]]
    snapWoke*: seq[uint8]

func mat3Diag[T: SomeFloat](d: Vec3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(vec3(d.x, T(0), T(0)), vec3(T(0), d.y, T(0)), vec3(T(0), T(0), d.z))

func matMulDiagMatTLocal[T: SomeFloat](r: Mat3[T]; d: Vec3[T]): Mat3[T] {.inline.} =
  let c0 = col(r, 0); let c1 = col(r, 1); let c2 = col(r, 2)
  let jc0 = c0 * d.x; let jc1 = c1 * d.y; let jc2 = c2 * d.z
  let r00 = jc0.x * c0.x + jc1.x * c1.x + jc2.x * c2.x
  let r10 = jc0.y * c0.x + jc1.y * c1.x + jc2.y * c2.x
  let r20 = jc0.z * c0.x + jc1.z * c1.x + jc2.z * c2.x
  let r11 = jc0.y * c0.y + jc1.y * c1.y + jc2.y * c2.y
  let r21 = jc0.z * c0.y + jc1.z * c1.y + jc2.z * c2.y
  let r22 = jc0.z * c0.z + jc1.z * c1.z + jc2.z * c2.z
  mat3FromColumns(vec3(r00, r10, r20), vec3(r10, r11, r21), vec3(r20, r21, r22))

# --- Zero-Alloc Exact Signed 3x3 SVD (using Mat3[T] columns c0, c1, c2) ---
func givensCS[T: SomeFloat](a, b: T): (T, T) {.inline.} =
  if b == T(0): return (T(1), T(0))
  if a == T(0): return (T(0), (if b >= T(0): T(1) else: T(-1)))
  let h = hypot(a, b)
  (a / h, b / h)

proc signedSvd3*[T: SomeFloat](F: Mat3[T]): tuple[U: Mat3[T], S: Vec3[T], V: Mat3[T]] =
  var fc: array[3, array[3, T]]
  let c0 = col(F, 0); let c1 = col(F, 1); let c2 = col(F, 2)
  fc[0] = [c0.x, c0.y, c0.z]
  fc[1] = [c1.x, c1.y, c1.z]
  fc[2] = [c2.x, c2.y, c2.z]

  var maxAbs = T(0)
  for j in 0..2:
    for i in 0..2:
      let a = abs(fc[j][i])
      if a > maxAbs: maxAbs = a
  if maxAbs == T(0):
    return (identity3[T](), zeroVec3[T](), identity3[T]())
  let invS = T(1) / maxAbs
  var fs: array[3, array[3, T]]
  for j in 0..2:
    for i in 0..2:
      fs[j][i] = fc[j][i] * invS

  var A: array[3, array[3, T]]
  for j in 0..2:
    for i in 0..2:
      A[j][i] = fs[i][0]*fs[j][0] + fs[i][1]*fs[j][1] + fs[i][2]*fs[j][2]
  var V: array[3, array[3, T]]
  V[0][0] = T(1); V[1][1] = T(1); V[2][2] = T(1)

  let eps = when T is float32: T(1e-7) else: T(1e-15)
  const pairs = [(0, 1), (0, 2), (1, 2)]
  for sweep in 0..<12:
    var maxOff = T(0)
    for (p, q) in pairs:
      let apq = A[q][p]
      if abs(apq) > maxOff: maxOff = abs(apq)
      if abs(apq) <= eps: continue
      let app = A[p][p]; let aqq = A[q][q]
      let tau = (aqq - app) / (T(2) * apq)
      let t = if tau >= T(0): T(1) / (tau + sqrt(T(1) + tau*tau))
              else: -T(1) / (-tau + sqrt(T(1) + tau*tau))
      let c = T(1) / sqrt(T(1) + t*t)
      let s = t * c
      A[p][p] = c*c*app - T(2)*s*c*apq + s*s*aqq
      A[q][q] = s*s*app + T(2)*s*c*apq + c*c*aqq
      A[q][p] = T(0); A[p][q] = T(0)
      let r = 3 - p - q
      let apr = A[r][p]; let aqr = A[r][q]
      let aprNew = c*apr - s*aqr
      let aqrNew = s*apr + c*aqr
      A[r][p] = aprNew; A[p][r] = aprNew
      A[r][q] = aqrNew; A[q][r] = aqrNew
      for i in 0..2:
        let vip = V[p][i]; let viq = V[q][i]
        V[p][i] = c*vip - s*viq
        V[q][i] = s*vip + c*viq
    if maxOff <= eps: break

  var B: array[3, array[3, T]]
  for j in 0..2:
    for i in 0..2:
      B[j][i] = fs[0][i]*V[j][0] + fs[1][i]*V[j][1] + fs[2][i]*V[j][2]

  var colNorm2: array[3, T]
  for j in 0..2:
    colNorm2[j] = B[j][0]*B[j][0] + B[j][1]*B[j][1] + B[j][2]*B[j][2]

  template swapCols(j1, j2: int) =
    if colNorm2[j1] < colNorm2[j2]:
      swap(colNorm2[j1], colNorm2[j2])
      for i in 0..2:
        let tb = B[j1][i]; B[j1][i] = B[j2][i]; B[j2][i] = -tb
        let tv = V[j1][i]; V[j1][i] = V[j2][i]; V[j2][i] = -tv
  swapCols(0, 1); swapCols(0, 2); swapCols(1, 2)

  var U: array[3, array[3, T]]
  U[0][0] = T(1); U[1][1] = T(1); U[2][2] = T(1)
  template applyLeftGivens(r1, r2, pivotCol: int) =
    let (c, s) = givensCS(B[pivotCol][r1], B[pivotCol][r2])
    for j in 0..2:
      let b1 = B[j][r1]; let b2 = B[j][r2]
      B[j][r1] = c*b1 + s*b2
      B[j][r2] = -s*b1 + c*b2
    for i in 0..2:
      let u1 = U[r1][i]; let u2 = U[r2][i]
      U[r1][i] = c*u1 + s*u2
      U[r2][i] = -s*u1 + c*u2

  applyLeftGivens(0, 1, 0)
  applyLeftGivens(0, 2, 0)
  applyLeftGivens(1, 2, 1)

  var s0 = B[0][0]; var s1 = B[1][1]; var s2 = B[2][2]
  if s0 < T(0):
    s0 = -s0; s2 = -s2
    for i in 0..2: U[0][i] = -U[0][i]; U[2][i] = -U[2][i]
  if s1 < T(0):
    s1 = -s1; s2 = -s2
    for i in 0..2: U[1][i] = -U[1][i]; U[2][i] = -U[2][i]
  let uMat0 = mat3FromColumns(
    vec3(U[0][0], U[0][1], U[0][2]),
    vec3(U[1][0], U[1][1], U[1][2]),
    vec3(U[2][0], U[2][1], U[2][2]),
  )
  var uMat = uMat0
  if determinant(uMat) < T(0):
    s2 = -s2
    uMat = mat3FromColumns(
      vec3(U[0][0], U[0][1], U[0][2]),
      vec3(U[1][0], U[1][1], U[1][2]),
      vec3(-U[2][0], -U[2][1], -U[2][2]),
    )
  let vMat = mat3FromColumns(
    vec3(V[0][0], V[0][1], V[0][2]),
    vec3(V[1][0], V[1][1], V[1][2]),
    vec3(V[2][0], V[2][1], V[2][2]),
  )
  (uMat, vec3(s0 * maxAbs, s1 * maxAbs, s2 * maxAbs), vMat)

# --- Materials ---
func mpmElastic*[T: SomeFloat](E, nu: T): MpmMaterial[T] =
  let mu = E / (T(2) * (T(1) + nu))
  let lam = E * nu / ((T(1) + nu) * (T(1) - T(2) * nu))
  MpmMaterial[T](kind: mmkElastic, mu0: mu, lam0: lam)

func mpmSnow*[T: SomeFloat](E, nu: T; thetaC = T(2.5e-2); thetaS = T(7.5e-3); xi = T(10)): MpmMaterial[T] =
  let mu = E / (T(2) * (T(1) + nu))
  let lam = E * nu / ((T(1) + nu) * (T(1) - T(2) * nu))
  MpmMaterial[T](kind: mmkSnow, mu0: mu, lam0: lam, thetaC: thetaC, thetaS: thetaS, xi: xi)

func mpmSand*[T: SomeFloat](E, nu, phiDeg: T): MpmMaterial[T] =
  let mu = E / (T(2) * (T(1) + nu))
  let lam = E * nu / ((T(1) + nu) * (T(1) - T(2) * nu))
  let sinPhi = sin(phiDeg * T(PI) / T(180))
  let alpha = sqrt(T(2) / T(3)) * (T(2) * sinPhi) / (T(3) - sinPhi)
  MpmMaterial[T](kind: mmkSand, mu0: mu, lam0: lam, alphaDP: alpha)

func mpmVonMises*[T: SomeFloat](E, nu, sigmaY: T): MpmMaterial[T] =
  let mu = E / (T(2) * (T(1) + nu))
  let lam = E * nu / ((T(1) + nu) * (T(1) - T(2) * nu))
  MpmMaterial[T](kind: mmkVonMises, mu0: mu, lam0: lam, sigmaY: sigmaY)

proc projectAndComputeTau*[T: SomeFloat](p: var MpmParticle[T]; mat: MpmMaterial[T]): Mat3[T] =
  let (U, S, V) = signedSvd3(p.F)
  let Vt = transpose(V)
  case mat.kind
  of mmkElastic:
    let R = U * Vt
    let J = S.x * S.y * S.z
    let term1 = (p.F - R) * transpose(p.F) * (T(2) * mat.mu0)
    let pI = mat.lam0 * (J - T(1)) * J
    result = term1 + mat3Diag(vec3(pI, pI, pI))
  of mmkSnow:
    let lo = T(1) - mat.thetaC
    let hi = T(1) + mat.thetaS
    let s0 = clamp(S.x, lo, hi)
    let s1 = clamp(S.y, lo, hi)
    let s2 = clamp(S.z, lo, hi)
    let detOrig = S.x * S.y * S.z
    let detClamped = s0 * s1 * s2
    if detClamped > T(1e-12):
      p.Jp = clamp(p.Jp * (detOrig / detClamped), T(0.1), T(20))
    p.F = U * mat3Diag(vec3(s0, s1, s2)) * Vt
    let hard = exp(clamp(mat.xi * (T(1) - p.Jp), T(-5), T(5)))
    let mu = mat.mu0 * hard
    let lam = mat.lam0 * hard
    let R = U * Vt
    let J = detClamped
    let term1 = (p.F - R) * transpose(p.F) * (T(2) * mu)
    let pI = lam * (J - T(1)) * J
    result = term1 + mat3Diag(vec3(pI, pI, pI))
  of mmkSand:
    let epsMin = T(1e-5)
    let e0 = ln(max(S.x, epsMin))
    let e1 = ln(max(S.y, epsMin))
    let e2 = ln(max(S.z, epsMin))
    let trE = e0 + e1 + e2
    var ep: Vec3[T]
    if trE > T(0):
      ep = zeroVec3[T]()
      p.F = U * Vt
    else:
      let meanE = trE / T(3)
      let d0 = e0 - meanE; let d1 = e1 - meanE; let d2 = e2 - meanE
      let dNorm = sqrt(d0*d0 + d1*d1 + d2*d2)
      let dg = dNorm + ((T(3)*mat.lam0 + T(2)*mat.mu0) / (T(2)*mat.mu0)) * trE * mat.alphaDP
      if dg <= T(0):
        ep = vec3(e0, e1, e2)
        p.F = U * mat3Diag(vec3(max(S.x, epsMin), max(S.y, epsMin), max(S.z, epsMin))) * Vt
      elif dNorm > T(1e-12):
        let scale = T(1) - dg / dNorm
        if scale <= T(0):
          ep = zeroVec3[T]()
          p.F = U * Vt
        else:
          ep = vec3(meanE + d0*scale, meanE + d1*scale, meanE + d2*scale)
          p.F = U * mat3Diag(vec3(exp(ep.x), exp(ep.y), exp(ep.z))) * Vt
      else:
        ep = vec3(e0, e1, e2)
    let trEp = ep.x + ep.y + ep.z
    let tDiag = vec3(T(2)*mat.mu0*ep.x + mat.lam0*trEp,
                     T(2)*mat.mu0*ep.y + mat.lam0*trEp,
                     T(2)*mat.mu0*ep.z + mat.lam0*trEp)
    result = U * mat3Diag(tDiag) * transpose(U)
  of mmkVonMises:
    let epsMin = T(1e-5)
    let e0 = ln(max(S.x, epsMin))
    let e1 = ln(max(S.y, epsMin))
    let e2 = ln(max(S.z, epsMin))
    let trE = e0 + e1 + e2
    let meanE = trE / T(3)
    let d0 = e0 - meanE; let d1 = e1 - meanE; let d2 = e2 - meanE
    let dNorm = sqrt(d0*d0 + d1*d1 + d2*d2)
    let yieldBound = mat.sigmaY / (sqrt(T(6)) * mat.mu0)
    var ep: Vec3[T]
    if dNorm > yieldBound and dNorm > T(1e-12):
      let scale = yieldBound / dNorm
      ep = vec3(meanE + d0*scale, meanE + d1*scale, meanE + d2*scale)
      p.F = U * mat3Diag(vec3(exp(ep.x), exp(ep.y), exp(ep.z))) * Vt
    else:
      ep = vec3(e0, e1, e2)
      p.F = U * mat3Diag(vec3(max(S.x, epsMin), max(S.y, epsMin), max(S.z, epsMin))) * Vt
    let trEp = ep.x + ep.y + ep.z
    let tDiag = vec3(T(2)*mat.mu0*ep.x + mat.lam0*trEp,
                     T(2)*mat.mu0*ep.y + mat.lam0*trEp,
                     T(2)*mat.mu0*ep.z + mat.lam0*trEp)
    result = U * mat3Diag(tDiag) * transpose(U)

proc initMpmSystem*[T: SomeFloat](cfg: MpmConfig[T]): MpmSystem[T] =
  let total = int(cfg.nx) * int(cfg.ny) * int(cfg.nz)
  MpmSystem[T](
    cfg: cfg,
    invH: T(1) / cfg.h,
    materials: @[],
    particles: @[],
    particleTau: @[],
    tauDirty: true,
    gridM: newSeq[T](total),
    gridP: newSeq[Vec3[T]](total),
    gridV: newSeq[Vec3[T]](total),
    nodeStamp: newSeq[uint32](total),
    activeNodes: newSeqOfCap[int32](min(total, 8192)),
    stepStamp: 0'u32,
  )

proc addMaterial*[T: SomeFloat](sys: var MpmSystem[T]; mat: MpmMaterial[T]): int32 =
  result = int32(sys.materials.len)
  sys.materials.add(mat)

proc addParticle*[T: SomeFloat](sys: var MpmSystem[T]; pos, vel: Vec3[T]; mass, vol0: T; matIdx: int32) =
  sys.particles.add(MpmParticle[T](
    pos: pos, vel: vel,
    C: zeroMat3[T](), F: identity3[T](),
    mass: mass, vol0: vol0, Jp: T(1),
    matIdx: matIdx,
  ))
  sys.particleTau.add(zeroMat3[T]())
  sys.tauDirty = true

# --- Exact SDFs for ConvexShape, CompoundShape, HeightField ---
func convexShapeSdfWorld[T: SomeFloat](
  shape: ConvexShape[T]; bPos: Vec3[T]; bRot: Quat[T]; xWorld: Vec3[T]
): tuple[phi: T, normal: Vec3[T]] {.inline.} =
  let pLoc = rotate(conj(bRot), xWorld - bPos)
  let epsD = when T is float32: T(1e-6) else: T(1e-12)
  case shape.kind
  of skSphere:
    let d = length(pLoc)
    let nLoc = if d > epsD: pLoc * (T(1) / d) else: vec3(T(0), T(1), T(0))
    (d - shape.radius, rotate(bRot, nLoc))
  of skBox:
    let he = shape.halfExtents
    let q = vec3(abs(pLoc.x) - he.x, abs(pLoc.y) - he.y, abs(pLoc.z) - he.z)
    let outV = vec3(max(q.x, T(0)), max(q.y, T(0)), max(q.z, T(0)))
    let outD = length(outV)
    if outD > T(0):
      let nLoc = vec3(
        if pLoc.x >= T(0): outV.x / outD else: -outV.x / outD,
        if pLoc.y >= T(0): outV.y / outD else: -outV.y / outD,
        if pLoc.z >= T(0): outV.z / outD else: -outV.z / outD,
      )
      (outD, rotate(bRot, nLoc))
    else:
      var nLoc = vec3(T(0), T(1), T(0))
      var phi = q.x
      if q.x >= q.y and q.x >= q.z:
        phi = q.x
        nLoc = vec3(if pLoc.x >= T(0): T(1) else: T(-1), T(0), T(0))
      elif q.y >= q.x and q.y >= q.z:
        phi = q.y
        nLoc = vec3(T(0), if pLoc.y >= T(0): T(1) else: T(-1), T(0))
      else:
        phi = q.z
        nLoc = vec3(T(0), T(0), if pLoc.z >= T(0): T(1) else: T(-1))
      (phi, rotate(bRot, nLoc))
  of skCapsule:
    let cy = clamp(pLoc.y, -shape.halfHeight, shape.halfHeight)
    let diff = vec3(pLoc.x, pLoc.y - cy, pLoc.z)
    let d = length(diff)
    let nLoc = if d > epsD: diff * (T(1) / d) else: vec3(T(1), T(0), T(0))
    (d - shape.capsuleRadius, rotate(bRot, nLoc))
  of skConvexHull:
    if shape.hullTris.len == 0 or shape.vertices.len == 0:
      return (T(1e9), vec3(T(0), T(1), T(0)))
    var maxPhi = T(-1e9)
    var bestN = vec3(T(0), T(1), T(0))
    for t in 0 ..< shape.hullTris.len:
      let tri = shape.hullTris[t]
      let a = shape.vertices[tri[0]]
      let b = shape.vertices[tri[1]]
      let c = shape.vertices[tri[2]]
      let nRaw = cross(b - a, c - a)
      let nLen = length(nRaw)
      if nLen <= epsD: continue
      let n = nRaw * (T(1) / nLen)
      let phi = dot(pLoc - a, n) - shape.convexRadius
      if phi > maxPhi:
        maxPhi = phi
        bestN = n
    (maxPhi, rotate(bRot, bestN))

func heightFieldSdfWorld[T: SomeFloat](
  hf: HeightField[T]; bPos: Vec3[T]; bRot: Quat[T]; xWorld: Vec3[T]
): tuple[hit: bool, phi: T, normal: Vec3[T]] {.inline.} =
  let pLoc = rotate(conj(bRot), xWorld - bPos)
  let rx = (pLoc.x - hf.origin.x) * hf.invCellSizeX
  let rz = (pLoc.z - hf.origin.z) * hf.invCellSizeZ
  if rx < T(0) or rz < T(0) or rx >= T(hf.nx - 1) or rz >= T(hf.nz - 1):
    return (false, T(1e9), vec3(T(0), T(1), T(0)))
  let cx = min(int32(floor(rx)), hf.nx - 2'i32)
  let cz = min(int32(floor(rz)), hf.nz - 2'i32)
  let u = rx - T(cx)
  let v = rz - T(cz)
  # Matches heightfield.nim diagonal p00 -> p11:
  # upper = false (v >= u): (p00, p01, p11)
  # upper = true  (u > v):  (p00, p11, p10)
  let upper = u > v
  let h00 = hf.heights[int(cz) * int(hf.nx) + int(cx)]
  let h11 = hf.heights[int(cz + 1'i32) * int(hf.nx) + int(cx + 1'i32)]
  var ySurf: T
  if not upper:
    let h01 = hf.heights[int(cz + 1'i32) * int(hf.nx) + int(cx)]
    ySurf = hf.origin.y + h00 + u * (h11 - h01) + v * (h01 - h00)
  else:
    let h10 = hf.heights[int(cz) * int(hf.nx) + int(cx + 1'i32)]
    ySurf = hf.origin.y + h00 + u * (h10 - h00) + v * (h11 - h10)
  let nLoc = cellTriNormal(hf, cx, cz, upper)
  let phi = (pLoc.y - ySurf) * nLoc.y
  (true, phi, rotate(bRot, nLoc))

func liveBodyPoseWorld[T: SomeFloat](
  w: PhysicsWorld[T]; ib: int
): tuple[pos: Vec3[T], rot: Quat[T], invIW: Mat3[T]] {.inline.} =
  let sim = w.arena.sims[ib]
  if sim.kind != btDynamic:
    return (sim.pos, sim.rot, zeroMat3[T]())
  let st = w.arena.states[ib]
  let pos = sim.pos + st.deltaPos
  let rot =
    if lengthSq(st.deltaRotVec) > T(0):
      normalize(quatFromRotationVector(st.deltaRotVec) * sim.rot)
    else:
      sim.rot
  let rMat = toMat3(rot)
  let invIW = matMulDiagMatTLocal(rMat, sim.invInertiaBody)
  (pos, rot, invIW)

proc stepMpmSubstepWithWorld*[T: SomeFloat](
  sys: var MpmSystem[T]; w: var PhysicsWorld[T]; dt: T
) =
  let nP = sys.particles.len
  if nP == 0: return
  let cfg = sys.cfg
  let h = cfg.h
  let invH = sys.invH
  let nx = int(cfg.nx); let ny = int(cfg.ny); let nz = int(cfg.nz)

  if sys.tauDirty:
    if sys.particleTau.len != nP:
      sys.particleTau.setLen(nP)
    for i in 0 ..< nP:
      let mIdx = int(sys.particles[i].matIdx)
      sys.particleTau[i] = projectAndComputeTau(sys.particles[i], sys.materials[mIdx])
    sys.tauDirty = false

  # Snapshot live rigid poses once (zero-alloc)
  let nBodies = w.arena.len
  if sys.snapPos.len < nBodies:
    sys.snapPos.setLen(nBodies)
    sys.snapRot.setLen(nBodies)
    sys.snapInvIW.setLen(nBodies)
    sys.snapWoke.setLen(nBodies)
  for ib in 0 ..< nBodies:
    let (bp, br, biw) = liveBodyPoseWorld(w, ib)
    sys.snapPos[ib] = bp
    sys.snapRot[ib] = br
    sys.snapInvIW[ib] = biw
    sys.snapWoke[ib] = 0'u8

  # 1. Reset active grid via timestamp
  inc sys.stepStamp
  if sys.stepStamp == 0'u32:
    for i in 0 ..< sys.nodeStamp.len: sys.nodeStamp[i] = 0'u32
    sys.stepStamp = 1'u32
  sys.activeNodes.setLen(0)

  # 2. Fused P2G using precomputed particleTau (0 SVDs in P2G!)
  let stressScale = -dt * T(4) * invH * invH
  for pIdx in 0 ..< nP:
    let p = sys.particles[pIdx]
    let qMat = sys.particleTau[pIdx] * (stressScale * p.vol0) + p.C * p.mass
    let gx = (p.pos.x - cfg.origin.x) * invH
    let gy = (p.pos.y - cfg.origin.y) * invH
    let gz = (p.pos.z - cfg.origin.z) * invH
    let bx = clamp(int(floor(gx - T(0.5))), 0, nx - 3)
    let by = clamp(int(floor(gy - T(0.5))), 0, ny - 3)
    let bz = clamp(int(floor(gz - T(0.5))), 0, nz - 3)
    let fx = gx - T(bx); let fy = gy - T(by); let fz = gz - T(bz)
    let wx = [T(0.5)*(T(1.5)-fx)*(T(1.5)-fx), T(0.75)-(fx-T(1))*(fx-T(1)), T(0.5)*(fx-T(0.5))*(fx-T(0.5))]
    let wy = [T(0.5)*(T(1.5)-fy)*(T(1.5)-fy), T(0.75)-(fy-T(1))*(fy-T(1)), T(0.5)*(fy-T(0.5))*(fy-T(0.5))]
    let wz = [T(0.5)*(T(1.5)-fz)*(T(1.5)-fz), T(0.75)-(fz-T(1))*(fz-T(1)), T(0.5)*(fz-T(0.5))*(fz-T(0.5))]
    let pMom = p.vel * p.mass
    for dz in 0..2:
      let iz = bz + dz
      let dposZ = (T(dz) - fz) * h
      for dy in 0..2:
        let iy = by + dy
        let dposY = (T(dy) - fy) * h
        let wzy = wz[dz] * wy[dy]
        let rowOff = (iz * ny + iy) * nx + bx
        for dx in 0..2:
          let w = wzy * wx[dx]
          let idx = rowOff + dx
          let dpos = vec3((T(dx) - fx) * h, dposY, dposZ)
          if sys.nodeStamp[idx] != sys.stepStamp:
            sys.nodeStamp[idx] = sys.stepStamp
            sys.gridM[idx] = T(0)
            sys.gridP[idx] = zeroVec3[T]()
            sys.activeNodes.add(int32(idx))
          sys.gridM[idx] += w * p.mass
          sys.gridP[idx] = sys.gridP[idx] + (pMom + qMat * dpos) * w

  # 3. Grid velocity & gravity
  for ai in 0 ..< sys.activeNodes.len:
    let idx = int(sys.activeNodes[ai])
    let m = sys.gridM[idx]
    if m > T(0):
      sys.gridV[idx] = sys.gridP[idx] * (T(1) / m) + cfg.gravity * dt
    else:
      sys.gridV[idx] = zeroVec3[T]()

  # 4. Two-way Rigid-Body <-> MPM Coupling (Gauss-Seidel sweeps)
  let sweeps = max(1, int(cfg.couplingSweeps))
  let epsN = when T is float32: T(1e-7) else: T(1e-14)
  for sw in 0 ..< sweeps:
    for ai in 0 ..< sys.activeNodes.len:
      let idx = int(sys.activeNodes[ai])
      let mNode = sys.gridM[idx]
      if mNode <= T(0): continue
      let ix = idx mod nx
      let tmp = idx div nx
      let iy = tmp mod ny
      let iz = tmp div ny
      let xNode = vec3(cfg.origin.x + T(ix)*h, cfg.origin.y + T(iy)*h, cfg.origin.z + T(iz)*h)
      var vNode = sys.gridV[idx]

      for ib in 0 ..< nBodies:
        let sim = w.arena.sims[ib]
        if sim.isSensor: continue
        if (sim.collisionLayer and cfg.collisionMask) == 0'u32: continue
        let ck = sim.colliderKind
        if ck == ckTriMesh: continue

        var phi = T(1e9)
        var nrm = vec3(T(0), T(1), T(0))
        if ck == ckConvex:
          let res = convexShapeSdfWorld(sim.shape, sys.snapPos[ib], sys.snapRot[ib], xNode)
          phi = res.phi; nrm = res.normal
        elif ck == ckCompound:
          let cIdx = int(sim.staticColliderIdx)
          if cIdx >= 0 and cIdx < w.compounds.len:
            let bp = sys.snapPos[ib]; let br = sys.snapRot[ib]
            for ci in 0 ..< w.compounds[cIdx].children.len:
              let ch = w.compounds[cIdx].children[ci]
              let cPos = bp + rotate(br, ch.localXf.translation)
              let cRot = normalize(br * ch.localXf.rotation)
              let res = convexShapeSdfWorld(ch.shape, cPos, cRot, xNode)
              if res.phi < phi:
                phi = res.phi; nrm = res.normal
        elif ck == ckHeightField:
          let hIdx = int(sim.staticColliderIdx)
          if hIdx >= 0 and hIdx < w.heightFields.len:
            let res = heightFieldSdfWorld(w.heightFields[hIdx], sys.snapPos[ib], sys.snapRot[ib], xNode)
            if res.hit:
              phi = res.phi; nrm = res.normal

        if phi <= T(0):
          let isDyn = sim.kind == btDynamic
          let isKin = sim.kind == btKinematic
          let bPos = sys.snapPos[ib]
          let bVel = if isDyn or isKin: w.arena.states[ib].linVel else: zeroVec3[T]()
          let bAng = if isDyn or isKin: w.arena.states[ib].angVel else: zeroVec3[T]()
          let r = xNode - bPos
          let vSurf = bVel + cross(bAng, r)
          let vRel = vNode - vSurf
          let vn = dot(vRel, nrm)
          if vn < T(0):
            let invM = if isDyn: sim.invMass else: T(0)
            let invIW = sys.snapInvIW[ib]
            let rXn = cross(r, nrm)
            let angDenN = if isDyn: dot(nrm, cross(invIW * rXn, r)) else: T(0)
            let wn = T(1) / mNode + invM + angDenN
            let jn = -(T(1) + sim.restitution) * vn / wn
            var J = nrm * jn
            let vt = vRel - nrm * vn
            let vtNorm = length(vt)
            if vtNorm > epsN and sim.friction > T(0):
              let tDir = vt * (T(1) / vtNorm)
              let rXt = cross(r, tDir)
              let angDenT = if isDyn: dot(tDir, cross(invIW * rXt, r)) else: T(0)
              let wt = T(1) / mNode + invM + angDenT
              let jt = min(vtNorm / wt, sim.friction * jn)
              J = J - tDir * jt
            vNode = vNode + J * (T(1) / mNode)
            if isDyn:
              if w.arena.isSleeping(ib):
                sys.snapWoke[ib] = 1'u8
              w.arena.states[ib].linVel = w.arena.states[ib].linVel - J * invM
              w.arena.states[ib].angVel = w.arena.states[ib].angVel - invIW * cross(r, J)
      sys.gridV[idx] = vNode

  # Wake any sleeping bodies that received MPM impulse
  for ib in 0 ..< nBodies:
    if sys.snapWoke[ib] != 0'u8:
      w.wakeIslandOf(ib)

  # 5. Domain boundary conditions
  let pad = int(cfg.boundaryPad)
  if pad > 0:
    for ai in 0 ..< sys.activeNodes.len:
      let idx = int(sys.activeNodes[ai])
      let ix = idx mod nx
      let tmp = idx div nx
      let iy = tmp mod ny
      let iz = tmp div ny
      var v = sys.gridV[idx]
      template clampWall(cond: bool, nDir: Vec3[T]) =
        if cond:
          let vn = dot(v, nDir)
          if vn < T(0):
            let vt = v - nDir * vn
            let vtLen = length(vt)
            var vNew = nDir * (-cfg.wallRestitution * vn)
            if vtLen > epsN:
              let s = max(T(0), T(1) - cfg.wallFriction * (-vn) / vtLen)
              vNew = vNew + vt * s
            v = vNew
      clampWall(ix < pad, vec3(T(1), T(0), T(0)))
      clampWall(ix >= nx - pad, vec3(T(-1), T(0), T(0)))
      clampWall(iy < pad, vec3(T(0), T(1), T(0)))
      clampWall(iy >= ny - pad, vec3(T(0), T(-1), T(0)))
      clampWall(iz < pad, vec3(T(0), T(0), T(1)))
      clampWall(iz >= nz - pad, vec3(T(0), T(0), T(-1)))
      sys.gridV[idx] = v

  # 6. G2P + 1-SVD/step Post-G2P Projection & Tau Update
  let cScale = T(4) * invH * invH
  let padMinX = cfg.origin.x + T(max(1, pad)) * h
  let padMaxX = cfg.origin.x + T(nx - 1 - max(1, pad)) * h
  let padMinY = cfg.origin.y + T(max(1, pad)) * h
  let padMaxY = cfg.origin.y + T(ny - 1 - max(1, pad)) * h
  let padMinZ = cfg.origin.z + T(max(1, pad)) * h
  let padMaxZ = cfg.origin.z + T(nz - 1 - max(1, pad)) * h

  for pIdx in 0 ..< nP:
    var p = sys.particles[pIdx]
    let gx = (p.pos.x - cfg.origin.x) * invH
    let gy = (p.pos.y - cfg.origin.y) * invH
    let gz = (p.pos.z - cfg.origin.z) * invH
    let bx = clamp(int(floor(gx - T(0.5))), 0, nx - 3)
    let by = clamp(int(floor(gy - T(0.5))), 0, ny - 3)
    let bz = clamp(int(floor(gz - T(0.5))), 0, nz - 3)
    let fx = gx - T(bx); let fy = gy - T(by); let fz = gz - T(bz)
    let wx = [T(0.5)*(T(1.5)-fx)*(T(1.5)-fx), T(0.75)-(fx-T(1))*(fx-T(1)), T(0.5)*(fx-T(0.5))*(fx-T(0.5))]
    let wy = [T(0.5)*(T(1.5)-fy)*(T(1.5)-fy), T(0.75)-(fy-T(1))*(fy-T(1)), T(0.5)*(fy-T(0.5))*(fy-T(0.5))]
    let wz = [T(0.5)*(T(1.5)-fz)*(T(1.5)-fz), T(0.75)-(fz-T(1))*(fz-T(1)), T(0.5)*(fz-T(0.5))*(fz-T(0.5))]

    var newV = zeroVec3[T]()
    var c0 = zeroVec3[T](); var c1 = zeroVec3[T](); var c2 = zeroVec3[T]()
    for dz in 0..2:
      let iz = bz + dz
      let dposZ = (T(dz) - fz) * h
      for dy in 0..2:
        let iy = by + dy
        let dposY = (T(dy) - fy) * h
        let wzy = wz[dz] * wy[dy]
        let rowOff = (iz * ny + iy) * nx + bx
        for dx in 0..2:
          let w = wzy * wx[dx]
          let gv = sys.gridV[rowOff + dx]
          newV = newV + gv * w
          let dposX = (T(dx) - fx) * h
          let wv = gv * w
          c0 = c0 + wv * dposX
          c1 = c1 + wv * dposY
          c2 = c2 + wv * dposZ
    p.vel = newV
    p.C = mat3FromColumns(c0 * cScale, c1 * cScale, c2 * cScale)
    p.pos = vec3(
      clamp(p.pos.x + dt * p.vel.x, padMinX, padMaxX),
      clamp(p.pos.y + dt * p.vel.y, padMinY, padMaxY),
      clamp(p.pos.z + dt * p.vel.z, padMinZ, padMaxZ),
    )
    p.F = (identity3[T]() + p.C * dt) * p.F
    # 1-SVD/step: project p.F onto yield surface AND cache tau for next P2G!
    sys.particleTau[pIdx] = projectAndComputeTau(p, sys.materials[int(p.matIdx)])
    sys.particles[pIdx] = p

func hashMpmSystem*[T: SomeFloat](h: var StateHasher; sys: MpmSystem[T]) =
  h.updateUint64(uint64(sys.particles.len))
  for i in 0 ..< sys.particles.len:
    let p = sys.particles[i]
    h.update(p.pos)
    h.update(p.vel)
    h.update(p.Jp)
    h.update(col(p.F, 0)); h.update(col(p.F, 1)); h.update(col(p.F, 2))
    h.update(col(p.C, 0)); h.update(col(p.C, 1)); h.update(col(p.C, 2))

func totalMomentumMpm[T: SomeFloat](sys: MpmSystem[T]): tuple[P, L: Vec3[T]] =
  let h = sys.cfg.h
  let dCoeff = h * h * T(0.25)
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  for p in sys.particles:
    P = P + p.vel * p.mass
    let c0 = col(p.C, 0); let c1 = col(p.C, 1); let c2 = col(p.C, 2)
    # (C^T - C)^vee = (C_12 - C_21, C_20 - C_02, C_01 - C_10) -> col j, row i: C_ij = col(C, j)[i]
    # Wait: cross(dpos, C * dpos) summed over B-spline stencil = (h^2/4) * (C_21 - C_12, C_02 - C_20, C_10 - C_01)
    let spin = vec3(c1.z - c2.y, c2.x - c0.z, c0.y - c1.x) * (p.mass * dCoeff)
    L = L + cross(p.pos, p.vel * p.mass) + spin
  (P, L)

func totalMomentumWorld[T: SomeFloat](w: PhysicsWorld[T]): tuple[P, L: Vec3[T]] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  for ib in 0 ..< w.arena.len:
    let sim = w.arena.sims[ib]
    if sim.kind != btDynamic: continue
    let m = T(1) / sim.invMass
    let v = w.arena.states[ib].linVel
    let om = w.arena.states[ib].angVel
    let (bp, br, _) = liveBodyPoseWorld(w, ib)
    let rMat = toMat3(br)
    let iBody = vec3(
      if sim.invInertiaBody.x > T(0): T(1)/sim.invInertiaBody.x else: T(0),
      if sim.invInertiaBody.y > T(0): T(1)/sim.invInertiaBody.y else: T(0),
      if sim.invInertiaBody.z > T(0): T(1)/sim.invInertiaBody.z else: T(0),
    )
    let iW = matMulDiagMatTLocal(rMat, iBody)
    P = P + v * m
    L = L + cross(bp, v * m) + iW * om
  (P, L)

proc runProbes[T: SomeFloat](label: string) =
  echo "=== Pre-Flight Probes [", label, "] ==="

  # --- Probe 1: 1-SVD/step Post-G2P Yield Surface Compliance ---
  block:
    var cfg = MpmConfig[T](
      nx: 20, ny: 20, nz: 20, origin: zeroVec3[T](), h: T(0.05),
      gravity: vec3(T(0), T(-9.81), T(0)), cflFactor: T(0.4), minSubstepDt: T(1e-5), maxSubsteps: 16,
      wallFriction: T(0.5), wallRestitution: T(0), boundaryPad: 2, couplingSweeps: 2, collisionMask: 0xFFFF_FFFF'u32
    )
    var sys = initMpmSystem(cfg)
    let mVm = sys.addMaterial(mpmVonMises[T](T(1e5), T(0.3), T(2500)))
    let mSnow = sys.addMaterial(mpmSnow[T](T(1.4e5), T(0.2)))
    let mSand = sys.addMaterial(mpmSand[T](T(3.5e5), T(0.25), T(30)))
    let dp = cfg.h * T(0.5)
    let vol0 = dp * dp * dp
    for ix in 0..3:
      for iy in 0..3:
        for iz in 0..3:
          let p = vec3(T(0.20) + T(ix)*dp, T(0.20) + T(iy)*dp, T(0.40) + T(iz)*dp)
          sys.addParticle(p, vec3(T(0), T(-4.0), T(0)), vol0 * T(1000), vol0, mVm)
          sys.addParticle(p + vec3(T(0.25), T(0), T(0)), vec3(T(0), T(-5.0), T(0)), vol0 * T(400), vol0, mSnow)
          sys.addParticle(p + vec3(T(0.50), T(0), T(0)), vec3(T(0), T(-3.0), T(0)), vol0 * T(1800), vol0, mSand)
    var wEmpty = initWorld[T](defaultSolverConfig[T]())
    for step in 0..<80:
      sys.stepMpmSubstepWithWorld(wEmpty, T(5e-4))
    var maxVmEx = T(0); var maxSnowEx = T(0); var maxSandEx = T(0)
    for p in sys.particles:
      let (_, S, _) = signedSvd3(p.F)
      let mat = sys.materials[int(p.matIdx)]
      case mat.kind
      of mmkVonMises:
        let e0 = ln(max(S.x, T(1e-5))); let e1 = ln(max(S.y, T(1e-5))); let e2 = ln(max(S.z, T(1e-5)))
        let m = (e0 + e1 + e2) / T(3)
        let dn = sqrt((e0-m)*(e0-m) + (e1-m)*(e1-m) + (e2-m)*(e2-m))
        let yb = mat.sigmaY / (sqrt(T(6)) * mat.mu0)
        maxVmEx = max(maxVmEx, dn - yb)
      of mmkSnow:
        let lo = T(1) - mat.thetaC; let hi = T(1) + mat.thetaS
        for s in [S.x, S.y, S.z]:
          maxSnowEx = max(maxSnowEx, max(lo - s, s - hi))
      of mmkSand:
        let e0 = ln(max(S.x, T(1e-5))); let e1 = ln(max(S.y, T(1e-5))); let e2 = ln(max(S.z, T(1e-5)))
        let trE = e0 + e1 + e2
        if trE > T(0): maxSandEx = max(maxSandEx, trE)
        else:
          let m = trE / T(3)
          let dn = sqrt((e0-m)*(e0-m) + (e1-m)*(e1-m) + (e2-m)*(e2-m))
          let dg = dn + ((T(3)*mat.lam0 + T(2)*mat.mu0)/(T(2)*mat.mu0)) * trE * mat.alphaDP
          maxSandEx = max(maxSandEx, dg)
      else: discard
    let tol = when T is float32: T(1e-5) else: T(1e-12)
    doAssert maxVmEx <= tol, "Von Mises yield excess: " & $maxVmEx
    doAssert maxSnowEx <= tol, "Snow clamp excess: " & $maxSnowEx
    doAssert maxSandEx <= tol, "Sand cone excess: " & $maxSandEx
    echo &"  [PASS] Probe 1 (1-SVD/step yield compliance): vmEx={maxVmEx:.3e} snowEx={maxSnowEx:.3e} sandEx={maxSandEx:.3e}"

  # --- Probe 2: Real PhysicsWorld[T] Two-Way Conservation (ckConvex + ckCompound + isSensor) ---
  block:
    var wCfg = defaultSolverConfig[T]()
    wCfg.gravity = zeroVec3[T]()
    wCfg.gyroMode = gmSplitting
    wCfg.enableSleeping = false
    wCfg.substeps = 1
    var w = initWorld[T](wCfg)

    # Dynamic rotated box (ckConvex)
    let qBox = quatFromAxisAngle(normalize(vec3(T(1), T(2), T(0.5))), T(0.55))
    var boxDef = defaultBodyDef[T](boxShape(vec3(T(0.08), T(0.06), T(0.05))))
    boxDef.pos = vec3(T(0.62), T(0.49), T(0.51))
    boxDef.rot = qBox
    boxDef.mass = T(1.5)
    boxDef.linVel = vec3(T(-1.2), T(0.2), T(-0.1))
    boxDef.friction = T(0.4)
    boxDef.restitution = T(0.1)
    let hBox = w.createBody(boxDef)

    # Dynamic rotated 2-child compound L-shape (ckCompound)
    let compRes = buildCompoundShape[T]([
      CompoundChildInput[T](shape: boxShape(vec3(T(0.06), T(0.03), T(0.03))), localXf: transform(identityQuat[T](), vec3(T(0), T(0), T(0))), mass: T(0.8)),
      CompoundChildInput[T](shape: sphereShape(T(0.045)), localXf: transform(identityQuat[T](), vec3(T(0.06), T(0.04), T(0))), mass: T(0.7)),
    ])
    let hComp = w.createCompoundBody(
      compRes,
      kind = btDynamic,
      authoringPos = vec3(T(0.36), T(0.52), T(0.48)),
      authoringRot = quatFromAxisAngle(normalize(vec3(T(0), T(1), T(1))), T(0.7)),
      friction = T(0.35),
      restitution = T(0.15),
    )
    discard w.setBodyLinVel(hComp, vec3(T(1.5), T(-0.1), T(0.15)))

    # Sensor sphere overlapping MPM block (must NOT affect MPM!)
    var sensDef = defaultBodyDef[T](sphereShape(T(0.15)), btStatic)
    sensDef.pos = vec3(T(0.50), T(0.50), T(0.50))
    sensDef.isSensor = true
    discard w.createBody(sensDef)

    var mCfg = MpmConfig[T](
      nx: 24, ny: 24, nz: 24, origin: zeroVec3[T](), h: T(0.045),
      gravity: zeroVec3[T](), cflFactor: T(0.4), minSubstepDt: T(1e-5), maxSubsteps: 16,
      wallFriction: T(0), wallRestitution: T(0), boundaryPad: 0, couplingSweeps: 2, collisionMask: 0xFFFF_FFFF'u32
    )
    var sys = initMpmSystem(mCfg)
    let mEl = sys.addMaterial(mpmElastic[T](T(1.2e5), T(0.3)))
    let dp = mCfg.h * T(0.5)
    let vol0 = dp * dp * dp
    for ix in 0..3:
      for iy in 0..3:
        for iz in 0..3:
          let pos = vec3(T(0.46) + T(ix)*dp, T(0.46) + T(iy)*dp, T(0.46) + T(iz)*dp)
          sys.addParticle(pos, vec3(T(0.3), T(-0.2), T(0.1)), vol0 * T(1200), vol0, mEl)

    let (pM0, lM0) = totalMomentumMpm(sys)
    let (pW0, lW0) = totalMomentumWorld(w)
    let pTot0 = pM0 + pW0; let lTot0 = lM0 + lW0

    let dt = T(1e-3)
    var maxStepMpmDL = T(0); var maxStepWorldDL = T(0)
    for step in 0..<80:
      let (_, lM_a) = totalMomentumMpm(sys); let (_, lW_a) = totalMomentumWorld(w)
      w.step(dt)
      let (_, lW_b) = totalMomentumWorld(w)
      maxStepWorldDL = max(maxStepWorldDL, length(lW_b - lW_a))
      sys.stepMpmSubstepWithWorld(w, dt)
      let (_, lM_c) = totalMomentumMpm(sys); let (_, lW_c) = totalMomentumWorld(w)
      maxStepMpmDL = max(maxStepMpmDL, length((lM_c + lW_c) - (lM_a + lW_b)))
    echo &"    [DIAG] maxStepWorldDL={maxStepWorldDL:.3e} maxStepMpmDL={maxStepMpmDL:.3e}"

    let (pM1, lM1) = totalMomentumMpm(sys)
    let (pW1, lW1) = totalMomentumWorld(w)
    let errP = length((pM1 + pW1) - pTot0)
    let errL = length((lM1 + lW1) - lTot0)
    let vBox1 = w.bodyLinVel(hBox)
    let vComp1 = w.bodyLinVel(hComp)
    let tol = when T is float32: T(1e-4) else: T(1e-12)
    doAssert errP <= tol, "errP too large: " & $errP
    doAssert maxStepMpmDL <= tol, "maxStepMpmDL too large: " & $maxStepMpmDL
    doAssert length(vBox1 - vec3(T(-1.2), T(0.2), T(-0.1))) > T(0.05), "Box did not receive MPM impulse"
    doAssert length(vComp1 - vec3(T(1.5), T(-0.1), T(0.15))) > T(0.05), "Compound did not receive MPM impulse"
    echo &"  [PASS] Probe 2 (ckConvex + ckCompound + isSensor): |dP|={errP:.3e} |dL|={errL:.3e} |dvBox|={length(vBox1 - vec3(T(-1.2), T(0.2), T(-0.1))):.3f} |dvComp|={length(vComp1 - vec3(T(1.5), T(-0.1), T(0.15))):.3f}"

  # --- Probe 3: Sleep Wake-on-Impulse ---
  block:
    var wCfg = defaultSolverConfig[T]()
    wCfg.gravity = zeroVec3[T]()
    wCfg.enableSleeping = true
    wCfg.substeps = 1
    var w = initWorld[T](wCfg)
    var sDef = defaultBodyDef[T](sphereShape(T(0.08)))
    sDef.pos = vec3(T(0.56), T(0.50), T(0.50))
    sDef.mass = T(1.0)
    let hSph = w.createBody(sDef)
    let idxSph = int(w.arena.denseIndex(hSph))
    w.arena.setSleeping(idxSph)
    doAssert w.arena.isSleeping(idxSph)

    var mCfg = MpmConfig[T](
      nx: 20, ny: 20, nz: 20, origin: zeroVec3[T](), h: T(0.05),
      gravity: zeroVec3[T](), cflFactor: T(0.4), minSubstepDt: T(1e-5), maxSubsteps: 16,
      wallFriction: T(0), wallRestitution: T(0), boundaryPad: 2, couplingSweeps: 2, collisionMask: 0xFFFF_FFFF'u32
    )
    var sys = initMpmSystem(mCfg)
    let mEl = sys.addMaterial(mpmElastic[T](T(1e5), T(0.3)))
    let dp = mCfg.h * T(0.5)
    let vol0 = dp * dp * dp
    for ix in 0..2:
      for iy in 0..2:
        for iz in 0..2:
          sys.addParticle(vec3(T(0.42)+T(ix)*dp, T(0.47)+T(iy)*dp, T(0.47)+T(iz)*dp),
                          vec3(T(4.0), T(0), T(0)), vol0 * T(1500), vol0, mEl)

    let dt = T(1e-3)
    for step in 0..<40:
      w.step(dt)
      sys.stepMpmSubstepWithWorld(w, dt)
    doAssert not w.arena.isSleeping(idxSph), "Sleeping sphere failed to wake on MPM impact!"
    let xMoved = w.bodyPos(hSph).x - T(0.56)
    doAssert xMoved > T(0.005), "Woken sphere did not move: " & $xMoved
    echo &"  [PASS] Probe 3 (sleep wake-on-impulse): awake={not w.arena.isSleeping(idxSph)} dx={xMoved:.4f} m vx={w.bodyLinVel(hSph).x:.3f} m/s"

  # --- Probe 4: ckHeightField O(1) Terrain SDF Coupling (Sloped Ramp + Sand) ---
  block:
    var wCfg = defaultSolverConfig[T]()
    wCfg.gravity = vec3(T(0), T(-9.81), T(0))
    wCfg.substeps = 1
    var w = initWorld[T](wCfg)
    # 12x12 sloped ramp: y = 0.40 - 0.45 * x (slope ~24 deg)
    let nxHf = 12; let nzHf = 12
    var heights = newSeq[T](nxHf * nzHf)
    for iz in 0 ..< nzHf:
      for ix in 0 ..< nxHf:
        let x = T(ix) * T(0.10)
        heights[iz * nxHf + ix] = T(0.45) - T(0.45) * x
    let hf = initHeightField[T](nxHf, nzHf, T(0.10), T(0.10), heights, zeroVec3[T]())
    discard w.createHeightFieldBody(hf, friction = T(0.25), restitution = T(0.0))

    var mCfg = MpmConfig[T](
      nx: 24, ny: 20, nz: 24, origin: zeroVec3[T](), h: T(0.05),
      gravity: vec3(T(0), T(-9.81), T(0)), cflFactor: T(0.4), minSubstepDt: T(1e-5), maxSubsteps: 16,
      wallFriction: T(0.3), wallRestitution: T(0), boundaryPad: 2, couplingSweeps: 2, collisionMask: 0xFFFF_FFFF'u32
    )
    var sys = initMpmSystem(mCfg)
    let mSand = sys.addMaterial(mpmSand[T](T(2e5), T(0.25), T(22)))
    let dp = mCfg.h * T(0.5)
    let vol0 = dp * dp * dp
    for ix in 0..3:
      for iy in 0..3:
        for iz in 0..3:
          sys.addParticle(vec3(T(0.20)+T(ix)*dp, T(0.42)+T(iy)*dp, T(0.45)+T(iz)*dp),
                          zeroVec3[T](), vol0 * T(1600), vol0, mSand)

    let dt = T(1e-3)
    for step in 0..<400:
      w.step(dt)
      sys.stepMpmSubstepWithWorld(w, dt)
    var meanX = T(0); var minPhi = T(1e9)
    for p in sys.particles:
      meanX += p.pos.x
      let res = heightFieldSdfWorld(w.heightFields[0], zeroVec3[T](), identityQuat[T](), p.pos)
      if res.hit and res.phi < minPhi: minPhi = res.phi
    meanX /= T(sys.particles.len)
    doAssert meanX > T(0.30), "Sand did not slide down heightfield ramp: meanX=" & $meanX
    doAssert minPhi >= -mCfg.h, "Sand tunneled through heightfield: minPhi=" & $minPhi
    echo &"  [PASS] Probe 4 (ckHeightField terrain SDF): meanX={meanX:.4f} m (init ~0.238) minPhi={minPhi:.4f} m"

  # --- Probe 5: step() == stepParallel(T1/T4/T8) Bit-Exact Hash Parity + Zero-Alloc ---
  block:
    proc runScene(usePar: bool; nThreads: int; order: SolveOrder; measureAllocs: bool): uint64 =
      var wCfg = defaultSolverConfig[T]()
      wCfg.solveOrder = order
      wCfg.substeps = 2
      wCfg.enableSleeping = false
      var w = initWorld[T](wCfg)
      # Two separate islands (tests island-parallel guard!)
      var gDef = defaultBodyDef[T](boxShape(vec3(T(2), T(0.05), T(2))), btStatic)
      gDef.pos = vec3(T(0.5), T(0.05), T(0.5))
      discard w.createBody(gDef)
      for k in 0..1:
        var bDef = defaultBodyDef[T](sphereShape(T(0.07)))
        bDef.pos = vec3(T(0.35) + T(k)*T(0.30), T(0.35), T(0.50))
        bDef.mass = T(1.0)
        bDef.friction = T(0.4)
        discard w.createBody(bDef)

      var mCfg = MpmConfig[T](
        nx: 20, ny: 20, nz: 20, origin: zeroVec3[T](), h: T(0.05),
        gravity: vec3(T(0), T(-9.81), T(0)), cflFactor: T(0.4), minSubstepDt: T(1e-5), maxSubsteps: 16,
        wallFriction: T(0.4), wallRestitution: T(0), boundaryPad: 2, couplingSweeps: 2, collisionMask: 0xFFFF_FFFF'u32
      )
      var sys = initMpmSystem(mCfg)
      let mEl = sys.addMaterial(mpmElastic[T](T(1e5), T(0.3)))
      let mSn = sys.addMaterial(mpmSnow[T](T(1e5), T(0.2)))
      let dp = mCfg.h * T(0.5)
      let vol0 = dp * dp * dp
      for ix in 0..2:
        for iy in 0..2:
          for iz in 0..2:
            sys.addParticle(vec3(T(0.32)+T(ix)*dp, T(0.18)+T(iy)*dp, T(0.47)+T(iz)*dp), zeroVec3[T](), vol0*T(1000), vol0, mEl)
            sys.addParticle(vec3(T(0.62)+T(ix)*dp, T(0.18)+T(iy)*dp, T(0.47)+T(iz)*dp), zeroVec3[T](), vol0*T(500), vol0, mSn)

      var pool: ForkJoinPool
      if usePar: pool = initForkJoinPool(nThreads)
      defer:
        if usePar: pool.shutdown()

      # Warmup 5 steps
      let dt = T(1e-3)
      for _ in 0..<5:
        if usePar: w.stepParallel(dt, pool)
        else: w.step(dt)
        sys.stepMpmSubstepWithWorld(w, dt)

      when defined(nimAllocStats):
        let a0 = getAllocStats()
      for _ in 0..<40:
        if usePar: w.stepParallel(dt, pool)
        else: w.step(dt)
        sys.stepMpmSubstepWithWorld(w, dt)
      when defined(nimAllocStats):
        if measureAllocs:
          let diff = $(getAllocStats() - a0)
          echo "  [ALLOC] steady-state 40 steps: ", diff
          doAssert diff == "(allocCount: 0, deallocCount: 0)", "Expected 0 steady-state allocs, got " & diff

      var sh = initStateHasher()
      sh.updateUint64(w.worldStateHash())
      hashMpmSystem(sh, sys)
      sh.finish()

    let hSer = runScene(false, 1, soColoredSimd, true)
    let hT1  = runScene(true,  1, soColoredSimd, false)
    let hT4  = runScene(true,  4, soColoredSimd, false)
    let hT8  = runScene(true,  8, soColoredSimd, false)
    doAssert hSer == hT1 and hSer == hT4 and hSer == hT8,
      &"Hash mismatch! S={hSer:#x} T1={hT1:#x} T4={hT4:#x} T8={hT8:#x}"
    echo &"  [PASS] Probe 5 (bit-exact S==T1==T4==T8): hash={hSer:#x}"

runProbes[float64]("float64")
runProbes[float32]("float32")
