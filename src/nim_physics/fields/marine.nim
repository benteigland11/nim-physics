## Thin engine adapter for 3D Marine Hydrodynamics, Multi-Directional Waves,
## 6x6 Implicit Added Mass & Prony Cummins Radiation.
##
## Live-imports Cartograph widget universal-marine-hydro3d-nim (zero shadow duplication)
## and defines MarineSystem[T] with pre-allocated MarineScratch[T] for 0 B steady-state allocs.

import std/math
import cg/universal_marine_hydro3d_nim/src/marine_hydro3d_lib as mar_lib
import cg/universal_steep_waves_nim/src/steep_waves_lib as steep_lib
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
export steep_lib.StokesCurrentKind, steep_lib.StokesCoeffs, steep_lib.Stokes5Wave
export steep_lib.SfInput, steep_lib.SfCurrentKind, steep_lib.SfStatus, steep_lib.StreamFnWave
export steep_lib.solveStreamFunction, steep_lib.streamFnFromSolution
export steep_lib.sfEta, steep_lib.sfEtaSlope, steep_lib.sfVel, steep_lib.sfAccel
export steep_lib.sfPressureDyn, steep_lib.sfPsi, steep_lib.sfIntegrals
export steep_lib.GerstnerWave, steep_lib.SteepValidity
export steep_lib.steepValidity, steep_lib.stokesCoefficients
export steep_lib.initStokes5FromLength, steep_lib.initStokes5FromPeriod
export steep_lib.stokesEta, steep_lib.stokesEtaSlope, steep_lib.stokesPhi
export steep_lib.stokesVel, steep_lib.stokesAccel, steep_lib.stokesPressureDyn
export steep_lib.initGerstner, steep_lib.initGerstnerFromPeriod
export steep_lib.gerstnerPos, steep_lib.gerstnerLabelVelAcc, steep_lib.gerstnerInvert
export steep_lib.gerstnerSurfaceLabel, steep_lib.gerstnerEta, steep_lib.gerstnerEtaAndSlope
export steep_lib.gerstnerPressure, steep_lib.gerstnerPressureDyn, steep_lib.gerstnerKinematics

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

  SteepWaveKind* = enum
    swNone
    swStokes5
    swGerstner
    swStreamFunction  ## Fourier stream-function wave (Slice 62, ord 3)

  SteepWave*[T: SomeFloat] = object
    kind*: SteepWaveKind
    dirX*, dirZ*: T
    phase*: T
    stokes5*: Stokes5Wave[T]
    gerstner*: GerstnerWave[T]
    streamFn*: StreamFnWave[T]

  MarineSystem*[T: SomeFloat] = object
    env*: MarineEnv[T]
    steep*: SteepWave[T]
    bodies*: seq[MarineBody[T]]
    time*: T
    scratch*: MarineScratch[T]

func initMarineSystem*[T: SomeFloat](
  waterY = T(0); rho = T(1025); g = T(9.81); depth = T(1e6)
): MarineSystem[T] =
  MarineSystem[T](
    env: initMarineEnv[T](waterY = waterY, rho = rho, g = g, depth = depth),
    steep: SteepWave[T](kind: swNone, dirX: T(1), dirZ: T(0), phase: T(0)),
    bodies: @[],
    time: T(0)
  )

func isActive*[T: SomeFloat](sys: MarineSystem[T]): bool {.inline.} =
  sys.bodies.len > 0

func hasWaves*[T: SomeFloat](sys: MarineSystem[T]): bool {.inline.} =
  sys.env.nWaves > 0 or sys.steep.kind != swNone

func isFiniteScalar[T: SomeFloat](x: T): bool {.inline.} =
  x.classify notin {fcNan, fcInf, fcNegInf}

func normalizeWaveDir[T: SomeFloat](dirX, dirZ: T): tuple[dx, dz: T] {.inline.} =
  let lenSq = dirX * dirX + dirZ * dirZ
  if lenSq <= T(1e-24):
    (T(1), T(0))
  else:
    let invL = T(1) / sqrt(lenSq)
    (dirX * invL, dirZ * invL)

proc clearSteepWave*[T: SomeFloat](sys: var MarineSystem[T]) =
  sys.steep = SteepWave[T](kind: swNone, dirX: T(1), dirZ: T(0), phase: T(0))

proc setStokes5Wave*[T: SomeFloat](
  sys: var MarineSystem[T];
  height, period: T;
  dirX: T = T(1);
  dirZ: T = T(0);
  phase: T = T(0);
  depth: T = T(-1);
  currentKind: StokesCurrentKind = scEulerian;
  uCurrent: T = T(0);
  allowOutOfRange: bool = false
) =
  ## Configures a Fenton (1985) fifth-order Stokes steep wave on MarineSystem[T].
  if not (isFiniteScalar(height) and isFiniteScalar(period) and
          isFiniteScalar(dirX) and isFiniteScalar(dirZ) and
          isFiniteScalar(phase) and isFiniteScalar(uCurrent) and
          isFiniteScalar(sys.env.g)):
    raise newException(ValueError, "setStokes5Wave: non-finite input parameter")
  let dUse = if depth > T(0): depth else: sys.env.depth
  if not isFiniteScalar(dUse) or dUse <= T(0):
    raise newException(ValueError, "setStokes5Wave: depth must be finite and > 0")
  if height < T(0) or period <= T(0) or sys.env.g <= T(0):
    raise newException(ValueError, "setStokes5Wave: height >= 0, period > 0, g > 0 required")
  let (dx, dz) = normalizeWaveDir(dirX, dirZ)
  let s5 = initStokes5FromPeriod[T](
    height = height, depth = dUse, period = period,
    currentKind = currentKind, uCurrent = uCurrent, g = sys.env.g
  )
  if not (isFiniteScalar(s5.wavelength) and isFiniteScalar(s5.k) and
          isFiniteScalar(s5.c) and isFiniteScalar(s5.bernoulliR)):
    raise newException(ValueError, "setStokes5Wave: solver produced non-finite wave")
  if not allowOutOfRange:
    let val = steepValidity(float64(s5.height), float64(s5.wavelength), float64(s5.depth))
    if not val.stokes5Ok:
      raise newException(ValueError,
        "setStokes5Wave: parameters out of Stokes-5 validity range (H/L=" &
        $val.steepness & ", Miche=" & $val.micheLimit & ", L/d=" & $val.depthRatio & ")")
  sys.steep = SteepWave[T](
    kind: swStokes5,
    dirX: dx,
    dirZ: dz,
    phase: phase,
    stokes5: s5
  )

proc setGerstnerWave*[T: SomeFloat](
  sys: var MarineSystem[T];
  height, period: T;
  dirX: T = T(1);
  dirZ: T = T(0);
  phase: T = T(0);
  allowOutOfRange: bool = false
) =
  ## Configures an exact deep-water Gerstner (1802) trochoidal wave on MarineSystem[T].
  if not (isFiniteScalar(height) and isFiniteScalar(period) and
          isFiniteScalar(dirX) and isFiniteScalar(dirZ) and
          isFiniteScalar(phase) and isFiniteScalar(sys.env.g) and
          isFiniteScalar(sys.env.waterY)):
    raise newException(ValueError, "setGerstnerWave: non-finite input parameter")
  if height < T(0) or period <= T(0) or sys.env.g <= T(0):
    raise newException(ValueError, "setGerstnerWave: height >= 0, period > 0, g > 0 required")
  let (dx, dz) = normalizeWaveDir(dirX, dirZ)
  let gw = initGerstnerFromPeriod[T](
    height = height, period = period, waterY = sys.env.waterY, g = sys.env.g
  )
  if not (isFiniteScalar(gw.wavelength) and isFiniteScalar(gw.k) and
          isFiniteScalar(gw.omega) and isFiniteScalar(gw.yBar)):
    raise newException(ValueError, "setGerstnerWave: non-finite Gerstner wave")
  if not allowOutOfRange:
    let val = steepValidity(float64(gw.height), float64(gw.wavelength), 1e6)
    if not val.gerstnerOk:
      raise newException(ValueError,
        "setGerstnerWave: parameters out of Gerstner validity range (k*rs=" &
        $val.gerstnerKrs & " >= 1.0)")
  sys.steep = SteepWave[T](
    kind: swGerstner,
    dirX: dx,
    dirZ: dz,
    phase: phase,
    gerstner: gw
  )

proc setStreamFunctionWave*[T: SomeFloat](
  sys: var MarineSystem[T];
  height, period: T;
  dirX: T = T(1);
  dirZ: T = T(0);
  phase: T = T(0);
  depth: T = T(-1);
  currentKind: SfCurrentKind = sfcEulerian;
  uCurrent: T = T(0);
  n: int = 0;
  allowOutOfRange: bool = false
) =
  ## Configures a Fourier stream-function (Fenton 1988) steady wave on MarineSystem[T]
  ## from wave height and period. Raises ValueError unless the solver returns sfOk.
  ## Unless allowOutOfRange, also raises when H > 0.85 * H_lim,
  ## H_lim = min(0.142 * tanh(k*d) * L, 0.78 * d).
  if not (isFiniteScalar(height) and isFiniteScalar(period) and
          isFiniteScalar(dirX) and isFiniteScalar(dirZ) and
          isFiniteScalar(phase) and isFiniteScalar(uCurrent) and
          isFiniteScalar(sys.env.g)):
    raise newException(ValueError, "setStreamFunctionWave: non-finite input parameter")
  let dUse = if depth > T(0): depth else: sys.env.depth
  if not isFiniteScalar(dUse) or dUse <= T(0):
    raise newException(ValueError, "setStreamFunctionWave: depth must be finite and > 0")
  if height < T(0) or period <= T(0) or sys.env.g <= T(0):
    raise newException(ValueError, "setStreamFunctionWave: height >= 0, period > 0, g > 0 required")
  let (dx, dz) = normalizeWaveDir(dirX, dirZ)
  let (sf, status) = solveStreamFunction[T](
    height = height, depth = dUse, lengthOrPeriod = period, input = sfiPeriod,
    currentKind = currentKind, uCurrent = uCurrent, n = n, g = sys.env.g
  )
  if status != sfOk:
    raise newException(ValueError, "setStreamFunctionWave: solver status " & $status)
  if not (isFiniteScalar(sf.wavelength) and isFiniteScalar(sf.k) and
          isFiniteScalar(sf.c) and isFiniteScalar(sf.bernoulliR)) or sf.k <= T(0):
    raise newException(ValueError, "setStreamFunctionWave: solver produced non-finite wave")
  if not allowOutOfRange and height > T(0):
    let kd = float64(sf.k) * float64(sf.depth)
    let hLim = min(0.142 * tanh(min(kd, 350.0)) * float64(sf.wavelength), 0.78 * float64(sf.depth))
    if float64(height) > 0.85 * hLim:
      raise newException(ValueError,
        "setStreamFunctionWave: height " & $float64(height) &
        " exceeds 0.85 * H_lim = " & $(0.85 * hLim))
  sys.steep = SteepWave[T](
    kind: swStreamFunction,
    dirX: dx,
    dirZ: dz,
    phase: phase,
    streamFn: sf
  )

func evalSeaSurface*[T: SomeFloat](
  sys: MarineSystem[T]; x, z, t: T
): tuple[eta, dEtaDx, dEtaDz: T, normal: MarVec3[T]] =
  ## Evaluates combined linear + steep-wave free surface.
  ## Bit-identical to evalWaveSurface(sys.env, x, z, t) when sys.steep.kind == swNone.
  if sys.steep.kind == swNone:
    return evalWaveSurface(sys.env, x, z, t)
  var eta = T(0)
  var gx = T(0)
  var gz = T(0)
  if sys.env.nWaves > 0:
    let lin = evalWaveSurface(sys.env, x, z, t)
    eta = lin.eta
    gx = lin.dEtaDx
    gz = lin.dEtaDz
  let dx = sys.steep.dirX
  let dz = sys.steep.dirZ
  case sys.steep.kind
  of swNone: discard
  of swStokes5:
    let w = sys.steep.stokes5
    if w.height > T(0) and w.k > T(0):
      let s = dx * x + dz * z + sys.steep.phase / w.k
      let sEta = stokesEta(w, s, t) - w.depth
      let sSlope = stokesEtaSlope(w, s, t)
      eta += sEta
      gx += sSlope * dx
      gz += sSlope * dz
  of swGerstner:
    let w = sys.steep.gerstner
    if w.height > T(0) and w.k > T(0):
      let s = dx * x + dz * z + sys.steep.phase / w.k
      let (ySurf, sSlope) = gerstnerEtaAndSlope(w, s, t)
      eta += ySurf - w.waterY
      gx += sSlope * dx
      gz += sSlope * dz
  of swStreamFunction:
    let w = sys.steep.streamFn
    if w.height > T(0) and w.k > T(0):
      let s = dx * x + dz * z + sys.steep.phase / w.k
      let sEta = sfEta(w, s, t) - w.depth
      let sSlope = sfEtaSlope(w, s, t)
      eta += sEta
      gx += sSlope * dx
      gz += sSlope * dz
  let n = marNormalize(marVec3(-gx, T(1), -gz))
  (eta, gx, gz, n)

func evalSeaKinematics*[T: SomeFloat](
  sys: MarineSystem[T]; p: MarVec3[T]; t: T; useWheeler: bool = true
): WaveKinematics[T] =
  ## Evaluates combined linear (with optional Wheeler stretching) + steep-wave (direct)
  ## kinematics: elevation, velocity, acceleration, dynamic pressure pDyn, and surface normal.
  ## Bit-identical to evalWaveKinematics(sys.env, p, t, useWheeler) when sys.steep.kind == swNone.
  if sys.steep.kind == swNone:
    return evalWaveKinematics(sys.env, p, t, useWheeler)
  var eta = T(0)
  var gx = T(0)
  var gz = T(0)
  var vel = marZero[T]()
  var acc = marZero[T]()
  var pDyn = T(0)
  if sys.env.nWaves > 0:
    let linSurf = evalWaveSurface(sys.env, p.x, p.z, t)
    let lin = evalWaveKinematics(sys.env, p, t, useWheeler)
    eta = linSurf.eta
    gx = linSurf.dEtaDx
    gz = linSurf.dEtaDz
    vel = lin.vel
    acc = lin.accel
    pDyn = lin.pDyn
  let dx = sys.steep.dirX
  let dz = sys.steep.dirZ
  let epsAir = when T is float64: T(1e-9) else: T(1e-5)
  case sys.steep.kind
  of swNone: discard
  of swStokes5:
    let w = sys.steep.stokes5
    if w.k > T(0):
      let s = dx * p.x + dz * p.z + sys.steep.phase / w.k
      let sEta = stokesEta(w, s, t) - w.depth
      let sSlope = stokesEtaSlope(w, s, t)
      eta += sEta
      gx += sSlope * dx
      gz += sSlope * dz
      if p.y <= sys.env.waterY + sEta + epsAir:
        let zBed = max(T(0), p.y - sys.env.waterY + w.depth)
        let (u, v) = stokesVel(w, s, zBed, t)
        let (ax, ay) = stokesAccel(w, s, zBed, t)
        let pd = stokesPressureDyn(w, s, zBed, t, sys.env.rho)
        vel.x += u * dx
        vel.y += v
        vel.z += u * dz
        acc.x += ax * dx
        acc.y += ay
        acc.z += ax * dz
        pDyn += pd
  of swGerstner:
    let w = sys.steep.gerstner
    if w.k > T(0):
      let s = dx * p.x + dz * p.z + sys.steep.phase / w.k
      let (ySurf, sSlope) = gerstnerEtaAndSlope(w, s, t)
      let sEta = ySurf - w.waterY
      eta += sEta
      gx += sSlope * dx
      gz += sSlope * dz
      if p.y <= sys.env.waterY + sEta + epsAir and w.height > T(0):
        let yLocal = p.y - sys.env.waterY + w.waterY
        let gk = gerstnerKinematics(w, s, yLocal, t, sys.env.rho)
        vel.x += gk.u * dx
        vel.y += gk.v
        vel.z += gk.u * dz
        acc.x += gk.ax * dx
        acc.y += gk.ay
        acc.z += gk.ax * dz
        pDyn += gk.pDyn
  of swStreamFunction:
    let w = sys.steep.streamFn
    if w.k > T(0):
      let s = dx * p.x + dz * p.z + sys.steep.phase / w.k
      let sEta = sfEta(w, s, t) - w.depth
      let sSlope = sfEtaSlope(w, s, t)
      eta += sEta
      gx += sSlope * dx
      gz += sSlope * dz
      if p.y <= sys.env.waterY + sEta + epsAir and w.height > T(0):
        let zBed = max(T(0), p.y - sys.env.waterY + w.depth)
        let (u, v) = sfVel(w, s, zBed, t)
        let (ax, ay) = sfAccel(w, s, zBed, t)
        let pd = sfPressureDyn(w, s, zBed, t, sys.env.rho)
        vel.x += u * dx
        vel.y += v
        vel.z += u * dz
        acc.x += ax * dx
        acc.y += ay
        acc.z += ax * dz
        pDyn += pd
  let n = marNormalize(marVec3(-gx, T(1), -gz))
  WaveKinematics[T](eta: eta, vel: vel, accel: acc, pDyn: pDyn, normal: n)

const
  SeaDun7W = [
    0.225,
    0.13239415278850618, 0.13239415278850618, 0.13239415278850618,
    0.12593918054482715, 0.12593918054482715, 0.12593918054482715
  ]
  SeaDun7B = [
    [1.0/3.0, 1.0/3.0, 1.0/3.0],
    [0.05971587178976989, 0.47014206410511505, 0.47014206410511505],
    [0.47014206410511505, 0.05971587178976989, 0.47014206410511505],
    [0.47014206410511505, 0.47014206410511505, 0.05971587178976989],
    [0.79742698535308732, 0.10128650732345633, 0.10128650732345633],
    [0.10128650732345633, 0.79742698535308732, 0.10128650732345633],
    [0.10128650732345633, 0.10128650732345633, 0.79742698535308732]
  ]

func computeSeaFroudeKrylovWrench*[T: SomeFloat](
  clipped: HullMesh[T];
  sys: MarineSystem[T];
  t: T;
  refP: MarVec3[T];
  skipLastFaceCap: bool = true;
  useWheeler: bool = true
): MarineWrench[T] =
  ## Integrates dynamic wave pressure -pDyn * n dA over submerged wetted faces.
  ## Bit-identical to computeFroudeKrylovWrench when sys.steep.kind == swNone.
  if sys.steep.kind == swNone:
    return computeFroudeKrylovWrench(clipped, sys.env, t, refP, skipLastFaceCap, useWheeler)
  if not sys.hasWaves() or clipped.nf == 0'u16:
    return MarineWrench[T]()
  var fTot = marZero[T]()
  var tauTot = marZero[T]()
  let nFaces = if skipLastFaceCap and clipped.nf > 0'u16: int(clipped.nf) - 1 else: int(clipped.nf)
  for fi in 0 ..< nFaces:
    let off = int(clipped.faceOff[fi])
    let fn = int(clipped.faceLen[fi])
    if fn < 3: continue
    let p0 = clipped.verts[int(clipped.indices[off])]
    for j in 1 ..< fn - 1:
      let p1 = clipped.verts[int(clipped.indices[off + j])]
      let p2 = clipped.verts[int(clipped.indices[off + j + 1])]
      let cr = marCross(p1 - p0, p2 - p0)
      let area2 = marNorm(cr)
      if area2 <= T(1e-30): continue
      let nOut = cr / area2
      let area = T(0.5) * area2
      for q in 0 ..< 7:
        let qp = p0 * T(SeaDun7B[q][0]) + p1 * T(SeaDun7B[q][1]) + p2 * T(SeaDun7B[q][2])
        let kin = evalSeaKinematics(sys, qp, t, useWheeler)
        let df = nOut * (-kin.pDyn * area * T(SeaDun7W[q]))
        fTot = fTot + df
        tauTot = tauTot + marCross(qp - refP, df)
  MarineWrench[T](force: fTot, torque: tauTot)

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
  # Only hash steep wave when active so swNone hashes remain bit-identical to Slices 54/56/58.
  if sys.steep.kind != swNone:
    h.updateUint64(0x57415645533630'u64)
    h.updateUint64(uint64(ord(sys.steep.kind)))
    h.update(sys.steep.dirX)
    h.update(sys.steep.dirZ)
    h.update(sys.steep.phase)
    case sys.steep.kind
    of swNone: discard
    of swStokes5:
      let s5 = sys.steep.stokes5
      h.update(s5.height); h.update(s5.depth); h.update(s5.wavelength); h.update(s5.period)
      h.update(s5.k); h.update(s5.c); h.updateUint64(uint64(ord(s5.currentKind)))
      h.update(s5.uCurrent); h.update(s5.bernoulliR)
    of swGerstner:
      let gw = sys.steep.gerstner
      h.update(gw.height); h.update(gw.wavelength); h.update(gw.period)
      h.update(gw.k); h.update(gw.omega); h.update(gw.waterY); h.update(gw.yBar)
    of swStreamFunction:
      let sf = sys.steep.streamFn
      h.update(sf.height); h.update(sf.depth); h.update(sf.wavelength); h.update(sf.period)
      h.update(sf.k); h.update(sf.c); h.update(sf.ubar); h.update(sf.q); h.update(sf.bernoulliR)
      h.updateUint64(uint64(sf.n))
      for e in sf.keta: h.update(e)
      for b in sf.b: h.update(b)
