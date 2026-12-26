## Thin engine adapter for 3D Marine Hydrodynamics, Multi-Directional Waves,
## 6x6 Implicit Added Mass & Prony Cummins Radiation.
##
## Live-imports Cartograph widget universal-marine-hydro3d-nim (zero shadow duplication)
## and defines MarineSystem[T] with pre-allocated MarineScratch[T] for 0 B steady-state allocs.

import std/math
import cg/universal_marine_hydro3d_nim/src/marine_hydro3d_lib as mar_lib
import ../math/[vec3, quat]
import ../collision/shapes
import ../dynamics/arena
import ../determinism

export mar_lib.MaxHullVerts, mar_lib.MaxHullFaces, mar_lib.MaxFaceIndices
export mar_lib.MaxWaveComps, mar_lib.MaxPronyTerms
export mar_lib.MarVec3, mar_lib.MarQuat, mar_lib.HullMesh, mar_lib.SubmergedProps
export mar_lib.WaveComp, mar_lib.MarineEnv, mar_lib.WaveKinematics
export mar_lib.AddedMass6, mar_lib.PronyTerm, mar_lib.PronyState
export mar_lib.MorisonParams, mar_lib.MarineWrench, mar_lib.MarineScratch
export mar_lib.marVec3, mar_lib.marZero, mar_lib.marQuat, mar_lib.marQuatIdentity
export mar_lib.`+`, mar_lib.`-`, mar_lib.`*`, mar_lib.`/`
export mar_lib.marDot, mar_lib.marCross, mar_lib.marNormSq, mar_lib.marNorm, mar_lib.marNormalize
export mar_lib.marQuatRotate, mar_lib.marQuatRotateInv
export mar_lib.makeBoxHull, mar_lib.makeCapsuleHull, mar_lib.makeHullFromTris
export mar_lib.hullVolumeAndCentroid, mar_lib.transformHullInto
export mar_lib.clipHullBelowPlane, mar_lib.computeSubmergedProps
export mar_lib.computeAnalyticSphereSubmergedProps, mar_lib.combineSubmergedProps
export mar_lib.solveDispersionNewton, mar_lib.initMarineEnv, mar_lib.addAiryWave
export mar_lib.addPiersonMoskowitzSpectrum, mar_lib.addJonswapSpectrum, mar_lib.addDirectionalJonswapSpectrum
export mar_lib.evalWaveSurface, mar_lib.wheelerZ, mar_lib.evalWaveKinematics
export mar_lib.computeFroudeKrylovWrench, mar_lib.computeLongWaveDiffractionForce
export mar_lib.zeroAddedMass, mar_lib.diagonalAddedMass, mar_lib.sphereAddedMass
export mar_lib.kirchhoffCoriolisWrench, mar_lib.solveAddedMass6x6Cholesky
export mar_lib.stepPronyZOH, mar_lib.checkPronyPassivity, mar_lib.evalMorisonWrench

static:
  doAssert sizeof(MarVec3[float32]) == sizeof(Vec3[float32])
  doAssert sizeof(MarVec3[float64]) == sizeof(Vec3[float64])
  doAssert offsetOf(MarVec3[float32], x) == offsetOf(Vec3[float32], x)
  doAssert offsetOf(MarVec3[float32], y) == offsetOf(Vec3[float32], y)
  doAssert offsetOf(MarVec3[float32], z) == offsetOf(Vec3[float32], z)
  doAssert offsetOf(MarVec3[float64], x) == offsetOf(Vec3[float64], x)
  doAssert offsetOf(MarVec3[float64], y) == offsetOf(Vec3[float64], y)
  doAssert offsetOf(MarVec3[float64], z) == offsetOf(Vec3[float64], z)
  doAssert sizeof(MarQuat[float32]) == sizeof(Quat[float32])
  doAssert sizeof(MarQuat[float64]) == sizeof(Quat[float64])
  doAssert offsetOf(MarQuat[float32], x) == offsetOf(Quat[float32], x)
  doAssert offsetOf(MarQuat[float32], y) == offsetOf(Quat[float32], y)
  doAssert offsetOf(MarQuat[float32], z) == offsetOf(Quat[float32], z)
  doAssert offsetOf(MarQuat[float32], w) == offsetOf(Quat[float32], w)
  doAssert offsetOf(MarQuat[float64], x) == offsetOf(Quat[float64], x)
  doAssert offsetOf(MarQuat[float64], y) == offsetOf(Quat[float64], y)
  doAssert offsetOf(MarQuat[float64], z) == offsetOf(Quat[float64], z)
  doAssert offsetOf(MarQuat[float64], w) == offsetOf(Quat[float64], w)

func toMar*[T: SomeFloat](v: Vec3[T]): MarVec3[T] {.inline.} =
  marVec3(v.x, v.y, v.z)

func fromMar*[T: SomeFloat](v: MarVec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func toMarQuat*[T: SomeFloat](q: Quat[T]): MarQuat[T] {.inline.} =
  marQuat(q.x, q.y, q.z, q.w)

func fromMarQuat*[T: SomeFloat](q: MarQuat[T]): Quat[T] {.inline.} =
  quat(q.x, q.y, q.z, q.w)

type
  MarineHullKind* = enum
    mhConvexHull
    mhAnalyticSphere

  MarineHullPart*[T: SomeFloat] = object
    kind*: MarineHullKind
    localPos*: Vec3[T]
    localRot*: Quat[T]
    radius*: T
    hull*: HullMesh[T]
    totalVolume*: T

  MarineBody*[T: SomeFloat] = object
    body*: BodyHandle
    active*: bool
    parts*: seq[MarineHullPart[T]]
    addedMass*: AddedMass6[T]
    hasAddedMass*: bool
    useKirchhoffCoriolis*: bool
    useFroudeKrylov*: bool
    useLongWaveDiffraction*: bool
    morison*: MorisonParams[T]
    pronyCounts*: array[6, int]
    pronyTerms*: array[6, array[MaxPronyTerms, PronyTerm[T]]]
    pronyStates*: array[6, PronyState[T]]
    wakeTol*: T
    # Read-only per-substep telemetry
    lastSubmergedVol*: T
    lastBuoyancyForce*: Vec3[T]
    lastHydroTorque*: Vec3[T]
    lastRadiationForce*: Vec3[T]

  MarineSystem*[T: SomeFloat] = object
    env*: MarineEnv[T]
    bodies*: seq[MarineBody[T]]
    time*: T
    scratch*: MarineScratch[T]

func initMarineSystem*[T: SomeFloat](
  waterY = T(0); rho = T(1025); g = T(9.81); depth = T(1e6)
): MarineSystem[T] =
  MarineSystem[T](
    env: initMarineEnv[T](waterY = waterY, rho = rho, g = g, depth = depth),
    bodies: @[],
    time: T(0)
  )

func isActive*[T: SomeFloat](sys: MarineSystem[T]): bool {.inline.} =
  sys.bodies.len > 0

func hullPartFromShape*[T: SomeFloat](
  shape: ConvexShape[T];
  localPos = zeroVec3[T]();
  localRot = identityQuat[T]()
): MarineHullPart[T] =
  ## Builds a MarineHullPart from a ConvexShape (analytic sphere for skSphere;
  ## compact CSR convex polyhedron for skBox, skCapsule, skConvexHull).
  case shape.kind
  of skSphere:
    let r = max(T(0), shape.radius)
    MarineHullPart[T](
      kind: mhAnalyticSphere,
      localPos: localPos,
      localRot: localRot,
      radius: r,
      totalVolume: T(4.0 / 3.0 * PI) * r * r * r
    )
  of skBox:
    let h = makeBoxHull(shape.halfExtents.x, shape.halfExtents.y, shape.halfExtents.z)
    let (vol, _) = hullVolumeAndCentroid(h)
    MarineHullPart[T](
      kind: mhConvexHull,
      localPos: localPos,
      localRot: localRot,
      hull: h,
      totalVolume: max(T(0), vol)
    )
  of skCapsule:
    let h = makeCapsuleHull(shape.halfHeight, shape.capsuleRadius, 16)
    let (vol, _) = hullVolumeAndCentroid(h)
    MarineHullPart[T](
      kind: mhConvexHull,
      localPos: localPos,
      localRot: localRot,
      hull: h,
      totalVolume: max(T(0), vol)
    )
  of skConvexHull:
    var mVerts = newSeq[MarVec3[T]](shape.vertices.len)
    for i in 0 ..< shape.vertices.len:
      mVerts[i] = toMar(shape.vertices[i])
    let h = makeHullFromTris(mVerts, shape.hullTris)
    let (vol, _) = hullVolumeAndCentroid(h)
    MarineHullPart[T](
      kind: mhConvexHull,
      localPos: localPos,
      localRot: localRot,
      hull: h,
      totalVolume: max(T(0), vol)
    )

proc attachMarineBody*[T: SomeFloat](
  sys: var MarineSystem[T];
  body: BodyHandle;
  parts: openArray[MarineHullPart[T]];
  addedMass = zeroAddedMass[T]();
  hasAddedMass = false;
  useKirchhoffCoriolis = false;
  useFroudeKrylov = true;
  useLongWaveDiffraction = false;
  morison = default(MorisonParams[T]);
  wakeTol = T(1e-3)
): int {.discardable.} =
  ## Attaches a multi-part marine hull to a dynamic rigid body.
  var partSeq = newSeq[MarineHullPart[T]](parts.len)
  for i in 0 ..< parts.len:
    partSeq[i] = parts[i]
    if partSeq[i].totalVolume <= T(0):
      if partSeq[i].kind == mhAnalyticSphere:
        let r = max(T(0), partSeq[i].radius)
        partSeq[i].totalVolume = T(4.0 / 3.0 * PI) * r * r * r
      else:
        let (v, _) = hullVolumeAndCentroid(partSeq[i].hull)
        partSeq[i].totalVolume = max(T(0), v)
  result = sys.bodies.len
  sys.bodies.add(MarineBody[T](
    body: body,
    active: true,
    parts: partSeq,
    addedMass: addedMass,
    hasAddedMass: hasAddedMass,
    useKirchhoffCoriolis: useKirchhoffCoriolis,
    useFroudeKrylov: useFroudeKrylov,
    useLongWaveDiffraction: useLongWaveDiffraction,
    morison: morison,
    wakeTol: wakeTol
  ))

proc attachMarineBody*[T: SomeFloat](
  sys: var MarineSystem[T];
  body: BodyHandle;
  part: MarineHullPart[T];
  addedMass = zeroAddedMass[T]();
  hasAddedMass = false;
  useKirchhoffCoriolis = false;
  useFroudeKrylov = true;
  useLongWaveDiffraction = false;
  morison = default(MorisonParams[T]);
  wakeTol = T(1e-3)
): int {.discardable.} =
  ## Convenience overload for single-part marine hull bodies.
  attachMarineBody(
    sys, body, [part],
    addedMass = addedMass,
    hasAddedMass = hasAddedMass,
    useKirchhoffCoriolis = useKirchhoffCoriolis,
    useFroudeKrylov = useFroudeKrylov,
    useLongWaveDiffraction = useLongWaveDiffraction,
    morison = morison,
    wakeTol = wakeTol
  )

proc addPronyTerm*[T: SomeFloat](
  sys: var MarineSystem[T];
  marineIdx: int;
  dof: int;
  term: PronyTerm[T]
): bool {.discardable.} =
  ## Appends a complex-pole Prony radiation term to DoF 0..5 of marine body marineIdx.
  if marineIdx < 0 or marineIdx >= sys.bodies.len or dof < 0 or dof >= 6:
    return false
  let cnt = sys.bodies[marineIdx].pronyCounts[dof]
  if cnt >= MaxPronyTerms:
    return false
  sys.bodies[marineIdx].pronyTerms[dof][cnt] = term
  sys.bodies[marineIdx].pronyCounts[dof] = cnt + 1
  true

func hashMarineSystem*[T: SomeFloat](h: var StateHasher; sys: MarineSystem[T]) =
  ## Canonical FNV-1a state hash for active MarineSystem[T].
  h.updateUint64(0x4D4152494E453534'u64)
  h.update(sys.time)
  h.update(sys.env.waterY)
  h.update(sys.env.rho)
  h.update(sys.env.g)
  h.update(sys.env.depth)
  h.updateUint64(uint64(sys.env.nWaves))
  for i in 0 ..< sys.env.nWaves:
    let w = sys.env.waves[i]
    h.update(w.amp)
    h.update(w.omega)
    h.update(w.k)
    h.update(w.phase)
    h.update(w.dirX)
    h.update(w.dirZ)
  h.updateUint64(uint64(sys.bodies.len))
  for bi in 0 ..< sys.bodies.len:
    let mb = unsafeAddr sys.bodies[bi]
    h.updateUint64(uint64(mb[].body.index))
    h.updateUint64(uint64(mb[].body.gen))
    h.updateUint64(if mb[].active: 1'u64 else: 0'u64)
    h.update(mb[].lastSubmergedVol)
    h.update(mb[].lastBuoyancyForce)
    h.update(mb[].lastHydroTorque)
    h.update(mb[].lastRadiationForce)
    for dof in 0 ..< 6:
      let cnt = mb[].pronyCounts[dof]
      h.updateUint64(uint64(cnt))
      for m in 0 ..< cnt:
        h.update(mb[].pronyStates[dof].zr[m])
        h.update(mb[].pronyStates[dof].zi[m])
