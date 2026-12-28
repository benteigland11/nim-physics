## Thin engine adapter for 3D Orbital Mechanics, N-Body Gravitation & Spacecraft Astrodynamics.
##
## Live-imports Cartograph widget universal-orbital-nbody3d-nim (zero shadow duplication)
## and defines OrbitalSystem[T] with pre-allocated substep scratch buffers for 0 B steady-state allocs.

import std/math
import cg/universal_orbital_nbody3d_nim/src/orbital_nbody3d_lib as orb_lib
import ../math/[vec3, quat]
import ../dynamics/arena
import ../determinism

export orb_lib.OrbVec3, orb_lib.OrbitalElements, orb_lib.KeplerResult
export orb_lib.LambertResult, orb_lib.CWRendezvousResult
export orb_lib.NBodyWorkspace, orb_lib.OctNode, orb_lib.BarnesHutTree
export orb_lib.orbVec3, orb_lib.orbZero, orb_lib.`+`, orb_lib.`-`, orb_lib.`*`
export orb_lib.orbDot, orb_lib.orbCross, orb_lib.orbNormSq, orb_lib.orbNorm
export orb_lib.stumpffC2C3, orb_lib.keplerPropagate
export orb_lib.cartesianToElements, orb_lib.elementsToCartesian
export orb_lib.solveLambertIzzo
export orb_lib.propagateClohessyWiltshire, orb_lib.solveClohessyWiltshireRendezvous
export orb_lib.ensureNBodyWorkspace, orb_lib.computeDirectGravityAccel, orb_lib.totalNBodyEnergyAndL
export orb_lib.stepVerletNBody, orb_lib.stepYoshida4NBody, orb_lib.stepWisdomHolman
export orb_lib.initBarnesHutTree, orb_lib.buildBarnesHut, orb_lib.evalBarnesHutAccel
export orb_lib.zonalPotential, orb_lib.zonalGravityAccel
export orb_lib.gravityGradientTorqueBody, orb_lib.coRotatingAtmoDragAccel, orb_lib.tsiolkovskySubstep

static:
  doAssert sizeof(OrbVec3[float32]) == sizeof(Vec3[float32])
  doAssert sizeof(OrbVec3[float64]) == sizeof(Vec3[float64])
  doAssert offsetOf(OrbVec3[float32], x) == offsetOf(Vec3[float32], x)
  doAssert offsetOf(OrbVec3[float32], y) == offsetOf(Vec3[float32], y)
  doAssert offsetOf(OrbVec3[float32], z) == offsetOf(Vec3[float32], z)
  doAssert offsetOf(OrbVec3[float64], x) == offsetOf(Vec3[float64], x)
  doAssert offsetOf(OrbVec3[float64], y) == offsetOf(Vec3[float64], y)
  doAssert offsetOf(OrbVec3[float64], z) == offsetOf(Vec3[float64], z)

func toOrb*[T: SomeFloat](v: Vec3[T]): OrbVec3[T] {.inline.} =
  orbVec3(v.x, v.y, v.z)

func fromOrb*[T: SomeFloat](v: OrbVec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

type
  OrbitalCentralBody*[T: SomeFloat] = object
    pos*: Vec3[T]
    body*: BodyHandle             ## InvalidBodyHandle for fixed inertial center or live dynamic/kinematic body
    poleAxis*: Vec3[T]            ## Unit north pole vector
    omegaVec*: Vec3[T]            ## Planet spin angular velocity vector
    mu*, rEq*, j2*, j3*, j4*: T
    atmoRefRadius*, atmoRho0*, atmoScaleHeight*: T

  OrbitalThruster*[T: SomeFloat] = object
    active*: bool
    dirLocal*: Vec3[T]            ## Unit thrust direction in spacecraft body frame
    dryMass*, propellantMass*, mdot*, exhaustVel*: T
    scaleInertiaWithMass*: bool

  OrbitalSpacecraft*[T: SomeFloat] = object
    body*: BodyHandle
    enableGravityGradient*: bool
    dragAreaCd*: T                ## Effective C_D * A (m^2 or consistent length^2)
    thruster*: OrbitalThruster[T]

  OrbitalNBodyMode* = enum
    onbDirect
    onbBarnesHut

  OrbitalSystem*[T: SomeFloat] = object
    centrals*: seq[OrbitalCentralBody[T]]
    spacecraft*: seq[OrbitalSpacecraft[T]]
    nbodyBodies*: seq[BodyHandle]
    nbodyG*, nbodyEps*, nbodyTheta*: T
    nbodyMode*: OrbitalNBodyMode
    nbodyUseQuadrupole*: bool
    time*: T
    # Pre-allocated zero-alloc substep scratch buffers
    scratchPos*, scratchAcc*: seq[OrbVec3[T]]
    scratchMass*: seq[T]
    scratchDenseIdx*: seq[int32]
    bhTree*: BarnesHutTree[T]

func initOrbitalSystem*[T: SomeFloat](): OrbitalSystem[T] =
  OrbitalSystem[T](
    centrals: @[],
    spacecraft: @[],
    nbodyBodies: @[],
    nbodyG: T(1.0),
    nbodyEps: T(0.0),
    nbodyTheta: T(0.5),
    nbodyMode: onbDirect,
    nbodyUseQuadrupole: true,
    time: T(0.0),
    scratchPos: @[],
    scratchAcc: @[],
    scratchMass: @[],
    scratchDenseIdx: @[],
    bhTree: initBarnesHutTree[T](16'i32, 28'i32)
  )

func isActive*[T: SomeFloat](sys: OrbitalSystem[T]): bool {.inline.} =
  sys.centrals.len > 0 or sys.spacecraft.len > 0 or sys.nbodyBodies.len >= 2

proc addCentralBody*[T: SomeFloat](
    sys: var OrbitalSystem[T];
    mu: T;
    pos = zeroVec3[T]();
    body = InvalidBodyHandle;
    poleAxis = zeroVec3[T]();
    omegaVec = zeroVec3[T]();
    rEq = T(0);
    j2 = T(0); j3 = T(0); j4 = T(0);
    atmoRefRadius = T(0); atmoRho0 = T(0); atmoScaleHeight = T(0)
): int {.discardable.} =
  let pLen = length(poleAxis)
  let unitPole = if pLen > T(1e-12): poleAxis * (T(1) / pLen) else: vec3(T(0), T(0), T(1))
  result = sys.centrals.len
  sys.centrals.add(OrbitalCentralBody[T](
    pos: pos,
    body: body,
    poleAxis: unitPole,
    omegaVec: omegaVec,
    mu: mu,
    rEq: rEq,
    j2: j2, j3: j3, j4: j4,
    atmoRefRadius: atmoRefRadius,
    atmoRho0: atmoRho0,
    atmoScaleHeight: atmoScaleHeight
  ))

proc addSpacecraft*[T: SomeFloat](
    sys: var OrbitalSystem[T];
    body: BodyHandle;
    enableGravityGradient = false;
    dragAreaCd = T(0);
    thruster = default(OrbitalThruster[T])
): int {.discardable.} =
  result = sys.spacecraft.len
  sys.spacecraft.add(OrbitalSpacecraft[T](
    body: body,
    enableGravityGradient: enableGravityGradient,
    dragAreaCd: dragAreaCd,
    thruster: thruster
  ))

proc addNBodyMember*[T: SomeFloat](
    sys: var OrbitalSystem[T]; body: BodyHandle
): int {.discardable.} =
  result = sys.nbodyBodies.len
  sys.nbodyBodies.add(body)

proc setThruster*[T: SomeFloat](
    sys: var OrbitalSystem[T]; craftIdx: int; thruster: OrbitalThruster[T]
) =
  if craftIdx >= 0 and craftIdx < sys.spacecraft.len:
    sys.spacecraft[craftIdx].thruster = thruster

func zonalGravityAccelWorld*[T: SomeFloat](
    rRel, poleAxis: Vec3[T]; mu, rEq, j2, j3, j4: T
): Vec3[T] {.inline.} =
  ## Evaluates J2/J3/J4 zonal gravitational acceleration about an arbitrary unit poleAxis
  ## by rotating into the local +Z pole frame and delegating to orb_lib.zonalGravityAccel.
  if abs(poleAxis.x) <= T(1e-12) and abs(poleAxis.y) <= T(1e-12) and poleAxis.z > T(0):
    return fromOrb(orb_lib.zonalGravityAccel(toOrb(rRel), mu, rEq, j2, j3, j4))
  let pLen = length(poleAxis)
  let p = if pLen > T(1e-12): poleAxis * (T(1) / pLen) else: vec3(T(0), T(0), T(1))
  let refV = if abs(p.z) < T(0.9): vec3(T(0), T(0), T(1)) else: vec3(T(1), T(0), T(0))
  let e1Raw = cross(refV, p)
  let e1 = e1Raw * (T(1) / max(length(e1Raw), T(1e-30)))
  let e2 = cross(p, e1)
  let rLocal = orbVec3(dot(rRel, e1), dot(rRel, e2), dot(rRel, p))
  let aLocal = orb_lib.zonalGravityAccel(rLocal, mu, rEq, j2, j3, j4)
  e1 * aLocal.x + e2 * aLocal.y + p * aLocal.z

func hashOrbitalSystem*[T: SomeFloat](h: var StateHasher; sys: OrbitalSystem[T]) =
  ## Canonical FNV-1a state hash for active OrbitalSystem[T].
  h.updateUint64(0x4F52424954414C31'u64)
  h.update(sys.time)
  h.updateUint64(uint64(sys.centrals.len))
  for i in 0 ..< sys.centrals.len:
    let c = sys.centrals[i]
    h.update(c.pos)
    # Slice 61 hash-gap fix: central body handle and atmosphere config.
    h.updateUint64(uint64(c.body.index))
    h.updateUint64(uint64(c.body.gen))
    h.update(c.poleAxis)
    h.update(c.omegaVec)
    h.update(c.mu)
    h.update(c.rEq)
    h.update(c.j2)
    h.update(c.j3)
    h.update(c.j4)
    h.update(c.atmoRefRadius)
    h.update(c.atmoRho0)
    h.update(c.atmoScaleHeight)
  h.updateUint64(uint64(sys.spacecraft.len))
  for i in 0 ..< sys.spacecraft.len:
    let sc = sys.spacecraft[i]
    h.updateUint64(uint64(sc.body.index))
    h.updateUint64(uint64(sc.body.gen))
    h.updateUint64(if sc.enableGravityGradient: 1'u64 else: 0'u64)
    h.update(sc.dragAreaCd)
    h.updateUint64(if sc.thruster.active: 1'u64 else: 0'u64)
    h.update(sc.thruster.dirLocal)
    h.update(sc.thruster.dryMass)
    h.update(sc.thruster.propellantMass)
    h.update(sc.thruster.mdot)
    h.update(sc.thruster.exhaustVel)
    h.updateUint64(if sc.thruster.scaleInertiaWithMass: 1'u64 else: 0'u64)
  h.updateUint64(uint64(sys.nbodyBodies.len))
  h.updateUint64(uint64(ord(sys.nbodyMode)))
  h.updateUint64(if sys.nbodyUseQuadrupole: 1'u64 else: 0'u64)
  h.update(sys.nbodyG)
  h.update(sys.nbodyEps)
  h.update(sys.nbodyTheta)
  # Slice 61 hash-gap fix: n-body membership handles.
  for i in 0 ..< sys.nbodyBodies.len:
    h.updateUint64(uint64(sys.nbodyBodies[i].index))
    h.updateUint64(uint64(sys.nbodyBodies[i].gen))
