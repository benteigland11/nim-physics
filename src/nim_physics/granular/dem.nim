## Layer 5: Granular Discrete Element Method (DEM) for spheres, parameterized over `T: SomeFloat`.
##
## Build Slice 64 (vault notes 253-255). Soft-sphere DEM with:
## - Hertz normal force + Tsuji delta^(1/4) damping (speed-independent restitution)
## - 3-D Mindlin tangential spring (tangent-plane rotation, Coulomb cap)
## - elastic-plastic rolling-resistance moment spring (cap mu_r R* F_n)
## - Verlet neighbor list with skin over the engine spatial hash
## - contact history in sorted (grain, partner) arrays (partner < 0 = wall)
## - static half-space planes (standalone use) and, through `PhysicsWorld`,
##   two-way coupling with rigid bodies (see `stepGranularSubstep` in world.nim)
##
## The pure contact law lives in Cartograph widget
## `cg/universal_hertz_mindlin_contact_nim` (`universal-hertz-mindlin-contact-nim` v1.0.0).
## Twisting resistance is not modelled yet (OQ-S64-8).

import std/[math, algorithm]
import ../math/[scalar, vec3, quat, mat3]
import ../soft/spatial_hash
import ../determinism
import cg/universal_hertz_mindlin_contact_nim/src/hertz_mindlin_contact_lib as hm

export hm.effectiveModulus, hm.effectiveShearModulus, hm.effectiveRadius, hm.effectiveMass,
       hm.hertzStiffness, hm.normalForce, hm.tangentialStiffness, hm.hertzImpactIntegral,
       hm.maxOverlap, hm.contactDuration, hm.demTimestep, hm.restitutionForAlpha,
       hm.alphaForRestitution

type
  GranularMaterial*[T: SomeFloat] = object
    youngs*: T            ## Young's modulus (Pa)
    poisson*: T           ## Poisson ratio
    density*: T           ## kg/m^3
    restitution*: T       ## normal coefficient of restitution in (0, 1]
    friction*: T          ## Coulomb sliding friction
    rollingFriction*: T   ## dimensionless rolling friction mu_r (0 disables)
    rollingStiffness*: T  ## N m / rad; <= 0 uses the engine heuristic k_r = k_t R*^2

  GranularConfig*[T: SomeFloat] = object
    stiffnessScale*: T    ## Young's modulus multiplier (<= 1 softens, Lommen-style scaling)
    stepsPerContact*: int ## DEM steps per head-on contact at vRef
    vRef*: T              ## reference impact speed for the time-step advisor
    skin*: T              ## Verlet skin; <= 0 uses 0.3 * max radius
    gravity*: Vec3[T]     ## used by standalone `stepGranular` and when useWorldGravity is false
    useWorldGravity*: bool
    collideWithBodies*: bool
    collisionMask*: uint32

  GranularPlane*[T: SomeFloat] = object
    point*: Vec3[T]
    normal*: Vec3[T]      ## unit normal pointing into the granular domain
    friction*: T          ## < 0 uses the grain friction

  GranularStats*[T: SomeFloat] = object
    contacts*: int
    wallContacts*: int
    neighborRebuilds*: int
    demSteps*: int
    maxOverlapRatio*: T   ## max overlap / radius seen in the last DEM step

  GranularHandle* = distinct int32

  GranularSystem*[T: SomeFloat] = object
    cfg*: GranularConfig[T]
    materials*: seq[GranularMaterial[T]]
    pairAlpha: seq[T]
    pos*, vel*, omega*: seq[Vec3[T]]
    radius*, mass*, inertia*: seq[T]
    matIdx*: seq[int32]
    force*, torque*: seq[Vec3[T]]
    planes*: seq[GranularPlane[T]]
    grid: SpatialHash3D[T]
    pairs*: seq[SpatialHashPair]
    pairStart: seq[int32]
    refPos*: seq[Vec3[T]]      ## Verlet reference positions (serialized by NPHY v2 GRAN, Slice 65)
    hKey*: seq[int64]           ## sorted contact-history keys (serialized by NPHY v2 GRAN, Slice 65)
    hSpring*, hRoll*: seq[Vec3[T]] ## contact-history springs (serialized by NPHY v2 GRAN, Slice 65)
    nKey: seq[int64]
    nSpring, nRoll: seq[Vec3[T]]
    order: seq[int32]
    orderScratch: seq[int32]
    dtDem: T
    dtDirty*: bool
    rMax*: T
    stats*: GranularStats[T]
    # rigid-coupling scratch (filled by the world adapter)
    snapPos*: seq[Vec3[T]]
    snapRot*: seq[Quat[T]]
    snapInvIW*: seq[Mat3[T]]
    bodyImpLin*, bodyImpAng*: seq[Vec3[T]]
    bodyTouched*: seq[uint8]

func initGranularConfig*[T: SomeFloat](): GranularConfig[T] =
  GranularConfig[T](stiffnessScale: T(1), stepsPerContact: 20, vRef: T(1), skin: T(0),
                    gravity: vec3(T(0), T(-9.81), T(0)), useWorldGravity: true,
                    collideWithBodies: true, collisionMask: 0xFFFF_FFFF'u32)

func initGranularMaterial*[T: SomeFloat](
  youngs, poisson, density, restitution, friction: T;
  rollingFriction: T = T(0); rollingStiffness: T = T(0)
): GranularMaterial[T] =
  GranularMaterial[T](youngs: youngs, poisson: poisson, density: density, restitution: restitution,
                      friction: friction, rollingFriction: rollingFriction,
                      rollingStiffness: rollingStiffness)

proc initGranularSystem*[T: SomeFloat](cfg: GranularConfig[T] = initGranularConfig[T]()): GranularSystem[T] =
  if not (cfg.stiffnessScale > T(0)) or cfg.stepsPerContact < 1 or not (cfg.vRef > T(0)):
    raise newException(ValueError, "GranularConfig: stiffnessScale, stepsPerContact and vRef must be > 0")
  result.cfg = cfg
  result.dtDirty = true
  result.grid = initSpatialHash3D[T](T(1))

func isFiniteF[T: SomeFloat](x: T): bool {.inline.} = scalar.isFinite(x)
func isFiniteV[T: SomeFloat](v: Vec3[T]): bool {.inline.} = vec3.isFinite(v)

var granularAlphaCache {.threadvar.}: hm.AlphaCache

func granularPairAlpha*[T](sys: GranularSystem[T]; i, j: int): T =
  ## Read-only damping coefficient of material pair (i, j).
  let nm = sys.materials.len
  if i < 0 or j < 0 or i >= nm or j >= nm or sys.pairAlpha.len != nm * nm:
    raise newException(IndexDefect, "granular material pair index out of range")
  sys.pairAlpha[i * nm + j]

proc addGranularMaterial*[T: SomeFloat](sys: var GranularSystem[T]; m: GranularMaterial[T]): int32 =
  ## Registers a material and returns its index. Raises ValueError on invalid input.
  if not (isFiniteF(m.youngs) and m.youngs > T(0)): raise newException(ValueError, "youngs must be finite and > 0")
  if not (isFiniteF(m.poisson) and m.poisson > T(-1) and m.poisson < T(0.5)): raise newException(ValueError, "poisson must be in (-1, 0.5)")
  if not (isFiniteF(m.density) and m.density > T(0)): raise newException(ValueError, "density must be finite and > 0")
  if not (isFiniteF(m.restitution) and m.restitution > T(0) and m.restitution <= T(1)): raise newException(ValueError, "restitution must be in (0, 1]")
  if not (isFiniteF(m.friction) and m.friction >= T(0)): raise newException(ValueError, "friction must be finite and >= 0")
  if not (isFiniteF(m.rollingFriction) and m.rollingFriction >= T(0)): raise newException(ValueError, "rollingFriction must be finite and >= 0")
  if not isFiniteF(m.rollingStiffness): raise newException(ValueError, "rollingStiffness must be finite")
  sys.materials.add(m)
  let nm = sys.materials.len
  var pa = newSeq[T](nm * nm)
  for i in 0 ..< nm:
    for j in 0 ..< nm:
      let e = sqrt(float(sys.materials[i].restitution) * float(sys.materials[j].restitution))
      pa[i * nm + j] = T(hm.cachedAlphaForRestitution(granularAlphaCache, min(e, 1.0)))
  sys.pairAlpha = pa
  sys.dtDirty = true
  int32(nm - 1)

proc addGrain*[T: SomeFloat](sys: var GranularSystem[T]; pos: Vec3[T]; radius: T; material: int32;
                             vel: Vec3[T] = zeroVec3[T](); omega: Vec3[T] = zeroVec3[T]()): int32 =
  ## Adds a sphere and returns its index. Raises ValueError on invalid input.
  if not (isFiniteF(radius) and radius > T(0)): raise newException(ValueError, "grain radius must be finite and > 0")
  if not (isFiniteV(pos) and isFiniteV(vel) and isFiniteV(omega)): raise newException(ValueError, "grain state must be finite")
  if material < 0 or int(material) >= sys.materials.len: raise newException(ValueError, "unknown granular material")
  let m = sys.materials[material].density * T(4) / T(3) * T(PI) * radius * radius * radius
  sys.pos.add(pos); sys.vel.add(vel); sys.omega.add(omega)
  sys.radius.add(radius); sys.mass.add(m); sys.inertia.add(T(0.4) * m * radius * radius)
  sys.matIdx.add(material)
  sys.force.add(zeroVec3[T]()); sys.torque.add(zeroVec3[T]())
  sys.refPos.add(pos)
  sys.rMax = max(sys.rMax, radius)
  sys.dtDirty = true
  sys.pairs.setLen(0)
  sys.pairStart.setLen(0)
  int32(sys.pos.len - 1)

proc sortHistoryByKey[T: SomeFloat](sys: var GranularSystem[T]) =
  ## Insertion sort of the parallel history arrays by key (few changes expected).
  for i in 1 ..< sys.hKey.len:
    if sys.hKey[i] < sys.hKey[i - 1]:
      let k = sys.hKey[i]
      let sp = sys.hSpring[i]
      let ro = sys.hRoll[i]
      var j = i - 1
      while j >= 0 and sys.hKey[j] > k:
        sys.hKey[j + 1] = sys.hKey[j]
        sys.hSpring[j + 1] = sys.hSpring[j]
        sys.hRoll[j + 1] = sys.hRoll[j]
        dec j
      sys.hKey[j + 1] = k
      sys.hSpring[j + 1] = sp
      sys.hRoll[j + 1] = ro

func historyWallIndex(key: int64): int64 {.inline.} =
  ## Wall index of a history key, or -1 for a grain-grain key.
  let b = (key and 0xFFFF_FFFF'i64) - 0x8000_0000'i64
  if b >= 0: -1'i64 else: -1'i64 - b

func withWallIndex(key: int64; w: int64): int64 {.inline.} =
  (key and not 0xFFFF_FFFF'i64) or ((-1'i64 - w) + 0x8000_0000'i64)

proc remapHistoryForDestroyedBody*[T: SomeFloat](sys: var GranularSystem[T]; dIdx, lastIdx: int) =
  ## Slice 65 (OQ-S65-3): rigid-wall history keys use `planes.len + denseIdx`.
  ## Before the arena swap-removes dense body `dIdx`, drop the history of walls on
  ## that body and rewrite the keys of the body moved from `lastIdx` to `dIdx`.
  if sys.hKey.len == 0: return
  let planeOff = int64(sys.planes.len)
  let gone = planeOff + int64(dIdx)
  let moved = planeOff + int64(lastIdx)
  var w = 0
  var changed = false
  for i in 0 ..< sys.hKey.len:
    let wi = historyWallIndex(sys.hKey[i])
    if wi == gone:
      changed = true
      continue
    var key = sys.hKey[i]
    if dIdx != lastIdx and wi == moved:
      key = withWallIndex(key, gone)
      changed = true
    sys.hKey[w] = key
    sys.hSpring[w] = sys.hSpring[i]
    sys.hRoll[w] = sys.hRoll[i]
    inc w
  if changed:
    sys.hKey.setLen(w); sys.hSpring.setLen(w); sys.hRoll.setLen(w)
    sys.sortHistoryByKey()

proc shiftBodyWallKeysForNewPlane[T: SomeFloat](sys: var GranularSystem[T]; oldPlaneCount: int) =
  ## Slice 65 (OQ-S65-3): a new plane shifts every body wall index up by one.
  let planeOff = int64(oldPlaneCount)
  var changed = false
  for i in 0 ..< sys.hKey.len:
    let wi = historyWallIndex(sys.hKey[i])
    if wi >= planeOff:
      sys.hKey[i] = withWallIndex(sys.hKey[i], wi + 1)
      changed = true
  if changed: sys.sortHistoryByKey()

proc addGranularPlane*[T: SomeFloat](sys: var GranularSystem[T]; point, normal: Vec3[T]; friction: T = T(-1)): int32 =
  ## Adds a static half-space wall (grains live on the side the normal points to).
  if not (isFiniteV(point) and isFiniteV(normal) and length(normal) > T(0)):
    raise newException(ValueError, "plane point/normal must be finite and the normal non-zero")
  let oldCount = sys.planes.len
  sys.planes.add(GranularPlane[T](point: point, normal: normalize(normal), friction: friction))
  sys.shiftBodyWallKeysForNewPlane(oldCount)
  int32(sys.planes.len - 1)

func grainCount*[T: SomeFloat](sys: GranularSystem[T]): int {.inline.} = sys.pos.len
func grainPosition*[T: SomeFloat](sys: GranularSystem[T]; i: int): Vec3[T] {.inline.} = sys.pos[i]
func grainVelocity*[T: SomeFloat](sys: GranularSystem[T]; i: int): Vec3[T] {.inline.} = sys.vel[i]
func grainOmega*[T: SomeFloat](sys: GranularSystem[T]; i: int): Vec3[T] {.inline.} = sys.omega[i]
func grainRadius*[T: SomeFloat](sys: GranularSystem[T]; i: int): T {.inline.} = sys.radius[i]
func granularContactCount*[T: SomeFloat](sys: GranularSystem[T]): int {.inline.} = sys.stats.contacts + sys.stats.wallContacts
func granularStats*[T: SomeFloat](sys: GranularSystem[T]): GranularStats[T] {.inline.} = sys.stats

func granularKineticEnergy*[T: SomeFloat](sys: GranularSystem[T]): T =
  for i in 0 ..< sys.pos.len:
    result += T(0.5) * sys.mass[i] * lengthSq(sys.vel[i]) + T(0.5) * sys.inertia[i] * lengthSq(sys.omega[i])

func granularMomentum*[T: SomeFloat](sys: GranularSystem[T]): Vec3[T] =
  result = zeroVec3[T]()
  for i in 0 ..< sys.pos.len:
    result = result + sys.vel[i] * sys.mass[i]

func granularAngularMomentum*[T: SomeFloat](sys: GranularSystem[T]): Vec3[T] =
  ## About the origin (orbital + spin).
  result = zeroVec3[T]()
  for i in 0 ..< sys.pos.len:
    result = result + cross(sys.pos[i], sys.vel[i] * sys.mass[i]) + sys.omega[i] * sys.inertia[i]

proc granularTimestep*[T: SomeFloat](sys: var GranularSystem[T]): T =
  ## Advised DEM step: min over grains of (grain-grain and grain-wall) contact time at vRef / stepsPerContact.
  if not sys.dtDirty: return sys.dtDem
  var tc = T(Inf)
  let s = sys.cfg.stiffnessScale
  for i in 0 ..< sys.pos.len:
    let mat = sys.materials[sys.matIdx[i]]
    let e = mat.youngs * s
    let r = sys.radius[i]
    let m = sys.mass[i]
    let eWall = effectiveModulus(e, mat.poisson, T(0), T(0))
    let ePair = effectiveModulus(e, mat.poisson, e, mat.poisson)
    tc = min(tc, contactDuration(eWall, r, m, sys.cfg.vRef))
    tc = min(tc, contactDuration(ePair, r * T(0.5), m * T(0.5), sys.cfg.vRef))
  sys.dtDem = if tc < T(Inf): demTimestep(tc, sys.cfg.stepsPerContact) else: T(Inf)
  sys.dtDirty = false
  sys.dtDem

func toHm[T](v: Vec3[T]): HmVec3[T] {.inline.} = hmVec3(v.x, v.y, v.z)
func fromHm[T](v: HmVec3[T]): Vec3[T] {.inline.} = vec3(v.x, v.y, v.z)

func contactKey(a, b: int32): int64 {.inline.} =
  (int64(a) shl 32) + (int64(b) + 0x8000_0000'i64)

func lookupHistory[T](sys: GranularSystem[T]; key: int64): int =
  var lo = 0
  var hi = sys.hKey.len
  while lo < hi:
    let mid = (lo + hi) shr 1
    if sys.hKey[mid] < key: lo = mid + 1 else: hi = mid
  if lo < sys.hKey.len and sys.hKey[lo] == key: lo else: -1

func skinOf[T](sys: GranularSystem[T]): T {.inline.} =
  if sys.cfg.skin > T(0): sys.cfg.skin else: T(0.3) * sys.rMax

proc rebuildNeighbors*[T: SomeFloat](sys: var GranularSystem[T]) =
  ## Rebuilds the Verlet list (all pairs within 2 rMax + skin), sorted by (a, b).
  let n = sys.pos.len
  let rq = T(2) * sys.rMax + sys.skinOf()
  sys.grid.rebuild(sys.pos, rq)
  sys.grid.queryPairs(sys.pos, rq, sys.pairs)
  sys.pairStart.setLen(n + 1)
  for i in 0 .. n: sys.pairStart[i] = 0
  for p in sys.pairs: inc sys.pairStart[int(p.a) + 1]
  for i in 0 ..< n: sys.pairStart[i + 1] += sys.pairStart[i]
  for i in 0 ..< n: sys.refPos[i] = sys.pos[i]
  inc sys.stats.neighborRebuilds

proc maybeRebuildNeighbors[T](sys: var GranularSystem[T]) =
  if sys.pairStart.len != sys.pos.len + 1:
    sys.rebuildNeighbors(); return
  let half = T(0.5) * sys.skinOf()
  let half2 = half * half
  for i in 0 ..< sys.pos.len:
    if lengthSq(sys.pos[i] - sys.refPos[i]) > half2:
      sys.rebuildNeighbors(); return

proc demStepBegin*[T: SomeFloat](sys: var GranularSystem[T]) =
  ## Starts one DEM step: refreshes the neighbor list and clears forces and new-contact buffers.
  sys.maybeRebuildNeighbors()
  for i in 0 ..< sys.pos.len:
    sys.force[i] = zeroVec3[T]()
    sys.torque[i] = zeroVec3[T]()
  sys.nKey.setLen(0); sys.nSpring.setLen(0); sys.nRoll.setLen(0)
  sys.stats.contacts = 0
  sys.stats.wallContacts = 0
  sys.stats.maxOverlapRatio = T(0)

proc contactLaw[T](sys: var GranularSystem[T]; key: int64; n: Vec3[T]; delta: T; vRel, wRel: Vec3[T];
                   eStar, gStar, rStar, mStar, alpha, mu, muR, kRoll, h: T):
                   tuple[f: Vec3[T], tq: Vec3[T], mRoll: Vec3[T]] =
  ## n points from grain a toward its partner; vRel and wRel are a minus partner at the contact.
  ## Returns the force on a, the tangential force (for torque arms) and the rolling moment on a.
  let kh = hertzStiffness(eStar, rStar)
  let vn = dot(vRel, n)
  let fn = normalForce(kh, alpha, mStar, delta, vn)
  var spring = hmVec3(T(0), T(0), T(0))
  var roll = hmVec3(T(0), T(0), T(0))
  let hi = sys.lookupHistory(key)
  if hi >= 0:
    spring = toHm(sys.hSpring[hi]); roll = toHm(sys.hRoll[hi])
  let kt = tangentialStiffness(gStar, rStar, delta)
  let ft = fromHm(mindlinTangentialStep(spring, toHm(n), toHm(vRel), h, kt, mu * fn))
  var mr = zeroVec3[T]()
  if muR > T(0):
    let kr = if kRoll > T(0): kRoll else: kt * rStar * rStar
    mr = fromHm(rollingResistanceStep(roll, toHm(n), toHm(wRel), h, kr, muR * rStar * fn))
  sys.nKey.add(key); sys.nSpring.add(fromHm(spring)); sys.nRoll.add(fromHm(roll))
  (n * (-fn) + ft, ft, mr)

proc demPairForces*[T: SomeFloat](sys: var GranularSystem[T]; h: T) =
  ## Grain-grain contacts over the Verlet list.
  let s = sys.cfg.stiffnessScale
  let nm = sys.materials.len
  for p in sys.pairs:
    let a = int(p.a); let b = int(p.b)
    let d = sys.pos[b] - sys.pos[a]
    let dist = length(d)
    let ra = sys.radius[a]; let rb = sys.radius[b]
    let delta = ra + rb - dist
    if delta <= T(0) or dist <= T(0): continue
    let n = d * (T(1) / dist)
    let ma = sys.materials[sys.matIdx[a]]; let mb = sys.materials[sys.matIdx[b]]
    let eStar = effectiveModulus(ma.youngs * s, ma.poisson, mb.youngs * s, mb.poisson)
    let gStar = effectiveShearModulus(ma.youngs * s, ma.poisson, mb.youngs * s, mb.poisson)
    let rStar = effectiveRadius(ra, rb)
    let mStar = effectiveMass(sys.mass[a], sys.mass[b])
    let alpha = sys.pairAlpha[int(sys.matIdx[a]) * nm + int(sys.matIdx[b])]
    let mu = sqrt(ma.friction * mb.friction)
    let muR = sqrt(ma.rollingFriction * mb.rollingFriction)
    let kRoll = if ma.rollingStiffness > T(0) and mb.rollingStiffness > T(0): sqrt(ma.rollingStiffness * mb.rollingStiffness) else: T(0)
    let vRel = (sys.vel[a] + cross(sys.omega[a], n * ra)) - (sys.vel[b] + cross(sys.omega[b], n * (-rb)))
    let wRel = sys.omega[a] - sys.omega[b]
    let c = sys.contactLaw(contactKey(int32(a), int32(b)), n, delta, vRel, wRel,
                           eStar, gStar, rStar, mStar, alpha, mu, muR, kRoll, h)
    sys.force[a] = sys.force[a] + c.f
    sys.force[b] = sys.force[b] - c.f
    sys.torque[a] = sys.torque[a] + cross(n * ra, c.tq) + c.mRoll
    sys.torque[b] = sys.torque[b] + cross(n * rb, c.tq) - c.mRoll
    inc sys.stats.contacts
    sys.stats.maxOverlapRatio = max(sys.stats.maxOverlapRatio, delta / min(ra, rb))

proc demWallContact*[T: SomeFloat](sys: var GranularSystem[T]; a: int; wallKey: int32; gap: T;
                                   n: Vec3[T]; vSurf, wSurf: Vec3[T]; wallFriction: T; h: T): Vec3[T] =
  ## Grain `a` against a rigid flat wall. `gap` = signed distance of the grain centre minus its radius,
  ## `n` = wall outward normal (toward the grain), `vSurf`/`wSurf` = wall velocity at the contact and wall spin.
  ## Applies force/torque to the grain and returns the force acting on the wall (zero when apart).
  if gap >= T(0): return zeroVec3[T]()
  let delta = -gap
  let r = sys.radius[a]
  let mat = sys.materials[sys.matIdx[a]]
  let s = sys.cfg.stiffnessScale
  let eStar = effectiveModulus(mat.youngs * s, mat.poisson, T(0), T(0))
  let gStar = effectiveShearModulus(mat.youngs * s, mat.poisson, T(0), T(0))
  let nm = sys.materials.len
  let alpha = sys.pairAlpha[int(sys.matIdx[a]) * nm + int(sys.matIdx[a])]
  let mu = if wallFriction < T(0): mat.friction else: sqrt(mat.friction * wallFriction)
  let nc = n * T(-1)        # from grain toward the wall
  let vRel = (sys.vel[a] + cross(sys.omega[a], nc * r)) - vSurf
  let wRel = sys.omega[a] - wSurf
  let c = sys.contactLaw(contactKey(int32(a), -1'i32 - wallKey), nc, delta, vRel, wRel,
                         eStar, gStar, r, sys.mass[a], alpha, mu, mat.rollingFriction,
                         mat.rollingStiffness, h)
  sys.force[a] = sys.force[a] + c.f
  sys.torque[a] = sys.torque[a] + cross(nc * r, c.tq) + c.mRoll
  inc sys.stats.wallContacts
  sys.stats.maxOverlapRatio = max(sys.stats.maxOverlapRatio, delta / r)
  c.f * T(-1)

proc demPlaneContacts*[T: SomeFloat](sys: var GranularSystem[T]; h: T) =
  ## Static plane walls (keys 0 ..< planes.len).
  for a in 0 ..< sys.pos.len:
    for pi in 0 ..< sys.planes.len:
      let pl = sys.planes[pi]
      let gap = dot(sys.pos[a] - pl.point, pl.normal) - sys.radius[a]
      if gap < T(0):
        discard sys.demWallContact(a, int32(pi), gap, pl.normal, zeroVec3[T](), zeroVec3[T](), pl.friction, h)

proc demStepEnd*[T: SomeFloat](sys: var GranularSystem[T]; h: T; gravity: Vec3[T]) =
  ## Symplectic Euler integration and contact-history commit (sorted by key).
  for i in 0 ..< sys.pos.len:
    sys.vel[i] = sys.vel[i] + (sys.force[i] * (T(1) / sys.mass[i]) + gravity) * h
    sys.omega[i] = sys.omega[i] + sys.torque[i] * (h / sys.inertia[i])
    sys.pos[i] = sys.pos[i] + sys.vel[i] * h
  let nc = sys.nKey.len
  sys.order.setLen(nc)
  for i in 0 ..< nc: sys.order[i] = int32(i)
  var sorted = true
  for i in 1 ..< nc:
    if sys.nKey[i] < sys.nKey[i - 1]:
      sorted = false; break
  if not sorted:
    # Stable merge sort without a closure or per-step allocation.
    if sys.orderScratch.len < nc:
      sys.orderScratch.setLen(nc)
    var width = 1
    while width < nc:
      var lo = 0
      while lo < nc:
        let mid = min(lo + width, nc)
        let hi = min(mid + width, nc)
        if mid < hi and sys.nKey[int(sys.order[mid])] < sys.nKey[int(sys.order[mid - 1])]:
          var i = lo
          var j = mid
          var k = lo
          while i < mid and j < hi:
            if sys.nKey[int(sys.order[j])] < sys.nKey[int(sys.order[i])]:
              sys.orderScratch[k] = sys.order[j]
              inc j
            else:
              sys.orderScratch[k] = sys.order[i]
              inc i
            inc k
          while i < mid:
            sys.orderScratch[k] = sys.order[i]
            inc i
            inc k
          while j < hi:
            sys.orderScratch[k] = sys.order[j]
            inc j
            inc k
          for q in lo ..< hi:
            sys.order[q] = sys.orderScratch[q]
        lo = hi
      width *= 2
  sys.hKey.setLen(nc); sys.hSpring.setLen(nc); sys.hRoll.setLen(nc)
  for i in 0 ..< nc:
    let j = int(sys.order[i])
    sys.hKey[i] = sys.nKey[j]; sys.hSpring[i] = sys.nSpring[j]; sys.hRoll[i] = sys.nRoll[j]
  inc sys.stats.demSteps

proc stepGranular*[T: SomeFloat](sys: var GranularSystem[T]; dt: T) =
  ## Standalone advance by `dt` (planes only, gravity from the config), sub-stepped at the advised DEM step.
  if sys.pos.len == 0: return
  let dtd = sys.granularTimestep()
  let nSub = max(1, int(ceil(dt / dtd)))
  let h = dt / T(nSub)
  for _ in 0 ..< nSub:
    sys.demStepBegin()
    sys.demPairForces(h)
    sys.demPlaneContacts(h)
    sys.demStepEnd(h, sys.cfg.gravity)

func hashGranularSystem*[T: SomeFloat](h: var StateHasher; sys: GranularSystem[T]) =
  h.updateUint64(uint64(sys.pos.len))
  for i in 0 ..< sys.pos.len:
    h.update(sys.pos[i]); h.update(sys.vel[i]); h.update(sys.omega[i])
  h.updateUint64(uint64(sys.hKey.len))
  for i in 0 ..< sys.hKey.len:
    h.updateUint64(cast[uint64](sys.hKey[i]))
    h.update(sys.hSpring[i]); h.update(sys.hRoll[i])
