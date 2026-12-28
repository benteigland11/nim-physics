## Layer 5: 3D MLS-MPM Elastoplasticity & Two-Way Rigid-Body Coupling
## parameterized over `T: SomeFloat`.
##
## Thin engine adapter over Cartograph widget `cg/universal_mls_mpm3d_nim`
## (`universal-mls-mpm3d-nim` v1.1.0) with zero shadow duplication.
##
## Provides:
## - `MlsMpmSystem[T]` wrapping `MpmCore[T]` + pre-allocated rigid-coupling snapshot buffers
## - Ergonomic `Vec3[T]` / `Mat3[T]` / `Quat[T]` constructors and overloads
## - Exact world-space SDFs for `ConvexShape[T]` and `HeightField[T]`
## - Deterministic FNV-1a state hashing via `determinism.nim` (`universal-fp-state-hash-nim`)

import std/math
import cg/universal_mls_mpm3d_nim/src/mls_mpm3d_lib as mpm_lib
import ../math/[vec3, mat3, quat]
import ../collision/[shapes, heightfield]
import ../determinism

export mpm_lib.MpmVec3, mpm_lib.MpmMat3, mpm_lib.MpmQuat,
       mpm_lib.MpmMaterialKind, mpm_lib.MpmMaterial, mpm_lib.MpmParticle,
       mpm_lib.MpmConfig, mpm_lib.MpmCore,
       mpm_lib.mpmVec3, mpm_lib.zeroMpmVec3, mpm_lib.mpmQuat, mpm_lib.identityMpmQuat,
       mpm_lib.mpmMat3Cols, mpm_lib.zeroMpmMat3, mpm_lib.identityMpmMat3, mpm_lib.mpmMat3Diag,
       mpm_lib.signedSvd3, mpm_lib.mpmElastic, mpm_lib.mpmSnow, mpm_lib.mpmSand, mpm_lib.mpmVonMises,
       mpm_lib.projectAndComputeTau, mpm_lib.defaultMpmConfig, mpm_lib.initMpmCore,
       mpm_lib.addMaterial, mpm_lib.addParticle,
       mpm_lib.addParticleBox, mpm_lib.addParticleSphere, mpm_lib.addParticleCylinder,
       mpm_lib.computeCflSubsteps, mpm_lib.p2gAndGridGravity,
       mpm_lib.applyDomainBoundaries, mpm_lib.g2pAndUpdateStress, mpm_lib.stepMpmCore,
       mpm_lib.totalMpmMomentum, mpm_lib.totalMpmKineticEnergy,
       mpm_lib.resetGridStamps

type
  MlsMpmSystem*[T: SomeFloat] = object
    core*: MpmCore[T]
    # Pre-allocated rigid-coupling snapshot scratch buffers (zero steady-state allocs)
    snapPos*: seq[Vec3[T]]
    snapRot*: seq[Quat[T]]
    snapInvIW*: seq[Mat3[T]]
    snapWoke*: seq[uint8]

# --- Zero-cost conversions between engine math types and widget types ---

func toMpmVec3*[T: SomeFloat](v: Vec3[T]): MpmVec3[T] {.inline.} =
  MpmVec3[T](x: v.x, y: v.y, z: v.z)

func fromMpmVec3*[T: SomeFloat](v: MpmVec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func toMpmMat3*[T: SomeFloat](m: Mat3[T]): MpmMat3[T] {.inline.} =
  mpmMat3Cols(toMpmVec3(col(m, 0)), toMpmVec3(col(m, 1)), toMpmVec3(col(m, 2)))

func fromMpmMat3*[T: SomeFloat](m: MpmMat3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(fromMpmVec3(m.c0), fromMpmVec3(m.c1), fromMpmVec3(m.c2))

# --- Engine-type SVD overload ---

func signedSvd3*[T: SomeFloat](F: Mat3[T]): tuple[U: Mat3[T], S: Vec3[T], V: Mat3[T]] {.inline.} =
  let (U, S, V) = mpm_lib.signedSvd3(toMpmMat3(F))
  (fromMpmMat3(U), fromMpmVec3(S), fromMpmMat3(V))

# --- Ergonomic system constructors & builders ---

func initMlsMpmSystem*[T: SomeFloat](cfg: MpmConfig[T]; initialBodyCap = 64): MlsMpmSystem[T] =
  MlsMpmSystem[T](
    core: initMpmCore(cfg),
    snapPos: newSeqOfCap[Vec3[T]](initialBodyCap),
    snapRot: newSeqOfCap[Quat[T]](initialBodyCap),
    snapInvIW: newSeqOfCap[Mat3[T]](initialBodyCap),
    snapWoke: newSeqOfCap[uint8](initialBodyCap),
  )

func initMlsMpmSystem*[T: SomeFloat](
  nx, ny, nz: int32;
  h: T;
  origin: Vec3[T];
  gravity: Vec3[T];
  cflFactor = T(0.4);
  minSubstepDt = T(1e-5);
  maxSubsteps = 32'i32;
  wallFriction = T(0.5);
  wallRestitution = T(0);
  boundaryPad = 2'i32;
  couplingSweeps = 2'i32;
  collisionMask = high(uint32);
  initialBodyCap = 64
): MlsMpmSystem[T] =
  let cfg = MpmConfig[T](
    nx: nx, ny: ny, nz: nz,
    origin: toMpmVec3(origin),
    h: h,
    gravity: toMpmVec3(gravity),
    cflFactor: cflFactor,
    minSubstepDt: minSubstepDt,
    maxSubsteps: maxSubsteps,
    wallFriction: wallFriction,
    wallRestitution: wallRestitution,
    boundaryPad: boundaryPad,
    couplingSweeps: couplingSweeps,
    collisionMask: collisionMask,
  )
  initMlsMpmSystem(cfg, initialBodyCap)

func addMpmMaterial*[T: SomeFloat](sys: var MlsMpmSystem[T]; mat: MpmMaterial[T]): int32 {.inline.} =
  addMaterial(sys.core, mat)

func addMpmParticle*[T: SomeFloat](
  sys: var MlsMpmSystem[T];
  pos, vel: Vec3[T];
  mass, vol0: T;
  matIdx: int32
) {.inline.} =
  addParticle(sys.core, toMpmVec3(pos), toMpmVec3(vel), mass, vol0, matIdx)

func addMpmBox*[T: SomeFloat](
  sys: var MlsMpmSystem[T];
  minCorner, maxCorner, vel: Vec3[T];
  density, spacing: T;
  matIdx: int32;
  snapCount = false
): int {.inline.} =
  ## `snapCount` (widget v1.1.0, opt-in): round a near-integer per-axis count, so
  ## exact integer multiples of `spacing` give the same count in f32 and f64.
  ## The default keeps the previous counts.
  addParticleBox(sys.core, toMpmVec3(minCorner), toMpmVec3(maxCorner), toMpmVec3(vel), density, spacing, matIdx,
                 snapCount)

func addMpmSphere*[T: SomeFloat](
  sys: var MlsMpmSystem[T];
  center: Vec3[T];
  radius: T;
  vel: Vec3[T];
  density, spacing: T;
  matIdx: int32
): int {.inline.} =
  addParticleSphere(sys.core, toMpmVec3(center), radius, toMpmVec3(vel), density, spacing, matIdx)

func addMpmCylinder*[T: SomeFloat](
  sys: var MlsMpmSystem[T];
  baseCenter: Vec3[T];
  radius, height: T;
  vel: Vec3[T];
  density, spacing: T;
  matIdx: int32
): int {.inline.} =
  addParticleCylinder(sys.core, toMpmVec3(baseCenter), radius, height, toMpmVec3(vel), density, spacing, matIdx)

func mpmParticleCount*[T: SomeFloat](sys: MlsMpmSystem[T]): int {.inline.} =
  sys.core.particles.len

func mpmMomentum*[T: SomeFloat](sys: MlsMpmSystem[T]): tuple[P, L: Vec3[T]] {.inline.} =
  let (linMom, angMom) = totalMpmMomentum(sys.core)
  (fromMpmVec3(linMom), fromMpmVec3(angMom))

func mpmKineticEnergy*[T: SomeFloat](sys: MlsMpmSystem[T]): T {.inline.} =
  totalMpmKineticEnergy(sys.core)

func hashMpmSystem*[T: SomeFloat](h: var StateHasher; sys: MlsMpmSystem[T]) =
  h.updateUint64(uint64(sys.core.particles.len))
  for i in 0 ..< sys.core.particles.len:
    let p = sys.core.particles[i]
    h.update(fromMpmVec3(p.pos))
    h.update(fromMpmVec3(p.vel))
    h.update(p.Jp)
    h.update(fromMpmVec3(p.F.c0))
    h.update(fromMpmVec3(p.F.c1))
    h.update(fromMpmVec3(p.F.c2))
    h.update(fromMpmVec3(p.C.c0))
    h.update(fromMpmVec3(p.C.c1))
    h.update(fromMpmVec3(p.C.c2))
  # Slice 65 hash-gap fix (Note 257 §3.1/§3.2): the cached plastic tau, the
  # pending re-projection flag and the grid stamp counter are state.
  h.updateUint64(uint64(sys.core.stepStamp))
  h.updateUint64(if sys.core.tauDirty: 1'u64 else: 0'u64)
  h.updateUint64(uint64(sys.core.particleTau.len))
  for t in sys.core.particleTau:
    h.update(fromMpmVec3(t.c0))
    h.update(fromMpmVec3(t.c1))
    h.update(fromMpmVec3(t.c2))

# --- Exact world-space SDFs for ConvexShape[T] and HeightField[T] ---

func convexShapeSdfWorld*[T: SomeFloat](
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

func heightFieldSdfWorld*[T: SomeFloat](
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
