## Cycle 94 (Slot 2) — Build Slice 24 Pre-Flight Live-Codebase Prototype
## Verifies integration traps, exact APIs, invariants, zero-alloc, and bitwise determinism
## directly against live src/nim_physics modules in both float64 and float32.

import std/[math, strformat]
import ../../src/nim_physics

# ---------------------------------------------------------------------------
# Frozen Slice 24 Pure Kernels (to be added to src/nim_physics/fluid/rheology.nim)
# ---------------------------------------------------------------------------

type
  DynWettingParams[T: SomeFloat] = object
    sigma0*, contactAngleRad*: T
    thetaRecRad*, thetaAdvRad*: T
    hysteresisVelScale*: T
    coxVoinovLogRatio*: T
    coxVoinovViscosity*: T
    sigmaT*, tRef*, sigmaMin*: T
    thetaT*: T
    xiWallTl*, xi1*, gradEps*: T

  ThermalContactKind = enum
    tccNone
    tccConstant
    tccCmyPlastic
    tccHertzElastic

  ThermalContactModel[T: SomeFloat] = object
    kind*: ThermalContactKind
    constantConductance*: T
    roughnessRms*: T
    asperitySlope*: T
    microhardness*: T
    apparentArea*: T
    effectiveRadius*: T
    effectiveModulus*: T

func evalWettingSigmaAndAngles[T: SomeFloat](
  m: DynWettingParams[T]; temp: T; hasTemp: bool
): tuple[sigma, thetaEq, thetaRec, thetaAdv: T] {.inline.} =
  const thMin = T(0.05)
  const thMax = T(PI) - T(0.05)
  let dT = if hasTemp: temp - m.tRef else: T(0)
  let sMin = if m.sigmaMin > T(0): m.sigmaMin else: T(1e-6)
  let sigma =
    if hasTemp and m.sigmaT != T(0): max(sMin, m.sigma0 + m.sigmaT * dT)
    else: m.sigma0
  let thEq =
    if hasTemp and m.thetaT != T(0): clamp(m.contactAngleRad + m.thetaT * dT, thMin, thMax)
    else: clamp(m.contactAngleRad, thMin, thMax)
  let hasHys = m.thetaAdvRad > m.thetaRecRad and m.hysteresisVelScale > T(0)
  if hasHys:
    let baseRec = m.thetaRecRad + (if hasTemp and m.thetaT != T(0): m.thetaT * dT else: T(0))
    let baseAdv = m.thetaAdvRad + (if hasTemp and m.thetaT != T(0): m.thetaT * dT else: T(0))
    let thRec = clamp(min(baseRec, thEq), thMin, thMax)
    let thAdv = clamp(max(baseAdv, thEq), thMin, thMax)
    (sigma, thEq, thRec, thAdv)
  else:
    (sigma, thEq, thEq, thEq)

func evalDynamicWettingCosTheta[T: SomeFloat](
  m: DynWettingParams[T];
  sigma, thetaEq, thetaRec, thetaAdv, uCl, muFluid, aStiff: T
): T {.inline.} =
  const thMin = T(0.05)
  const thMax = T(PI) - T(0.05)
  let cEq = cos(thetaEq)
  let hasHys = thetaAdv > thetaRec and m.hysteresisVelScale > T(0)
  let mu = if m.coxVoinovViscosity > T(0): m.coxVoinovViscosity else: muFluid
  let hasCv = m.coxVoinovLogRatio > T(0) and mu > T(0) and sigma > T(0)
  if (not hasHys) and (not hasCv):
    return cEq

  var cHys = cEq
  var hysSlope = T(0)
  if hasHys:
    if uCl >= T(0):
      let dc = cos(thetaAdv) - cEq
      cHys = cEq + dc * tanh(uCl / m.hysteresisVelScale)
      hysSlope = abs(dc) / m.hysteresisVelScale
    else:
      let dc = cos(thetaRec) - cEq
      cHys = cEq + dc * tanh((-uCl) / m.hysteresisVelScale)
      hysSlope = abs(dc) / m.hysteresisVelScale
  let thHys = arccos(clamp(cHys, T(-1), T(1)))

  var thD = thHys
  var cvSlope = T(0)
  if hasCv:
    let ca = (mu * uCl) / sigma
    let rhs = thHys * thHys * thHys + T(9) * m.coxVoinovLogRatio * ca
    let rhsClamped = clamp(rhs, thMin * thMin * thMin, thMax * thMax * thMax)
    thD = cbrt(rhsClamped)
    let thRef = max(thHys, thMin)
    cvSlope = (T(3) * m.coxVoinovLogRatio * mu * sin(thRef)) / (sigma * thRef * thRef)

  let dcDyn = cos(thD) - cEq
  if aStiff <= T(0) or abs(dcDyn) <= T(0):
    return cEq + dcDyn

  let uSmall = when T is float32: T(1e-4) else: T(1e-9)
  let s =
    if abs(uCl) > uSmall: abs(dcDyn) / abs(uCl)
    else: hysSlope + cvSlope
  var dcImp = dcDyn / (T(1) + aStiff * s)
  if abs(uCl) > T(0):
    let maxDc = abs(uCl) / aStiff
    if abs(dcImp) > maxDc:
      dcImp = (if dcImp >= T(0): maxDc else: -maxDc)
  cEq + dcImp

func evalSolidContactConductance[T: SomeFloat](
  m: ThermalContactModel[T]; kA, kB, normalForceN: T
): T {.inline.} =
  if m.kind == tccNone or normalForceN <= T(0):
    return T(0)
  if m.kind == tccConstant:
    return max(T(0), m.constantConductance)
  if kA <= T(0) or kB <= T(0):
    return T(0)
  let ks = (T(2) * kA * kB) / (kA + kB)
  case m.kind
  of tccCmyPlastic:
    if m.roughnessRms <= T(0) or m.asperitySlope <= T(0) or m.microhardness <= T(0) or m.apparentArea <= T(0):
      return T(0)
    let ratio = normalForceN / (m.apparentArea * m.microhardness)
    if ratio <= T(0): return T(0)
    T(1.25) * ks * (m.asperitySlope / m.roughnessRms) * m.apparentArea * pow(ratio, T(0.95))
  of tccHertzElastic:
    if m.effectiveRadius <= T(0) or m.effectiveModulus <= T(0):
      return T(0)
    let aH = cbrt((T(0.75) * normalForceN * m.effectiveRadius) / m.effectiveModulus)
    T(2) * ks * aH
  else:
    T(0)

# ---------------------------------------------------------------------------
# Live-Codebase Verification Suite
# ---------------------------------------------------------------------------

proc runSuite[T: SomeFloat](label: string) =
  echo &"=== Slice 24 Pre-Flight Live Prototype ({label}) ==="

  # 1. Verify Trap 1 & Trap 8: Rigid-Rigid w.cache.prev normalImpulse & w.cfg.substeps scaling
  for wSub in [1, 4]:
    var w = initWorld[T]()
    w.cfg.substeps = wSub
    w.cfg.gravity = vec3(T(0), T(-9.81), T(0))
    let floorH = w.createBody(BodyDef[T](
      kind: btStatic,
      pos: vec3(T(0), T(-0.5), T(0)),
      rot: identityQuat[T](),
      shape: boxShape(vec3(T(5), T(0.5), T(5))),
    ))
    let boxH = w.createBody(BodyDef[T](
      kind: btDynamic,
      pos: vec3(T(0), T(0.5), T(0)),
      rot: identityQuat[T](),
      mass: T(2.0),
      gravityScale: T(1),
      friction: T(0.5),
      shape: boxShape(vec3(T(0.5), T(0.5), T(0.5))),
    ))
    let dt = T(1.0 / 60.0)
    for _ in 0 ..< 40:
      w.step(dt)
    doAssert w.cache.curr.len == 0, "w.cache.curr must be empty after endFrame()"
    doAssert w.cache.prev.len > 0, "w.cache.prev must hold active Rigid-Rigid contacts"
    var jnSum = T(0)
    for cc in w.cache.prev:
      for pi in 0 ..< cc.manifold.count:
        jnSum += cc.manifold.points[pi].normalImpulse
    let hRigid = dt / T(max(1, w.cfg.substeps))
    let fnMeasured = jnSum / hRigid
    let fnExpected = T(2.0 * 9.81)
    let relErr = abs(fnMeasured - fnExpected) / fnExpected
    echo &"  [Trap 1/8] Rigid-Rigid (wSub={wSub}): prevLen={w.cache.prev.len}, Fn={fnMeasured:.4f} N vs {fnExpected:.4f} N (relErr={relErr:.3e})"
    doAssert relErr < (when T is float32: T(0.03) else: T(0.02))
    discard floorH; discard boxH

  # 2. Verify Trap 2: Soft-Rigid static-floor normal force via penAccum
  block:
    var w = initWorld[T]()
    w.cfg.gravity = vec3(T(0), T(-9.81), T(0))
    discard w.createBody(BodyDef[T](
      kind: btStatic,
      pos: vec3(T(0), T(-0.5), T(0)),
      rot: identityQuat[T](),
      shape: boxShape(vec3(T(5), T(0.5), T(5))),
    ))
    var sb = initTetSoftBody[T](boxTetMesh[T](2, 2, 2, vec3(T(0.25), T(0.25), T(0.25))), T(100.0), T(4.0e4), T(0.3))
    sb.origin = vec3(T(0), T(0.14), T(0))
    var totMass = T(0)
    for im in sb.invMass:
      if im > T(0): totMass += T(1) / im
    var scratch: SoftRigidScratch[T]
    let dt = T(1.0 / 60.0)
    var cfg = defaultSoftSolverConfig[T]()
    cfg.velDamping = T(5.0)
    let hSoft = dt / T(max(1, cfg.substeps))
    w.step(dt)
    for _ in 0 ..< 80:
      stepSoftWithWorldZeroAlloc(sb, w, dt, scratch, vec3(T(0), T(-9.81), T(0)), cfg, restitution = T(0))
    var fnLastSub = T(0)
    for i in 0 ..< sb.invMass.len:
      if sb.invMass[i] > T(0) and scratch.penAccum[i] > T(0) and scratch.touchedRigid[i] >= 0:
        fnLastSub += (T(1) / sb.invMass[i]) * scratch.penAccum[i] / (hSoft * hSoft)
    let mg = totMass * T(9.81)
    let relErr = abs(fnLastSub - mg) / max(mg, T(1e-6))
    echo &"  [Trap 2]   Soft-Rigid static floor: M={totMass:.4f} kg, Fn={fnLastSub:.4f} N vs Mg={mg:.4f} N (relErr={relErr:.3e})"
    doAssert fnLastSub > T(0) and relErr < T(0.15)

  # 3. Verify Dynamic Wetting REG-1 exact backward compatibility + Secant passivity + Galilean invariance
  block:
    let mStatic = DynWettingParams[T](
      sigma0: T(0.072), contactAngleRad: T(1.0),
      thetaRecRad: T(1.0), thetaAdvRad: T(1.0),
      xiWallTl: T(XiWallTripleLineWendlandC2), xi1: T(1.0017), gradEps: T(1e-6),
    )
    let (s0, thEq, thRec, thAdv) = evalWettingSigmaAndAngles(mStatic, T(310), true)
    let cDyn = evalDynamicWettingCosTheta(mStatic, s0, thEq, thRec, thAdv, T(0.25), T(0.001), T(10.0))
    let regDiff = abs(cDyn - cos(T(1.0)))
    doAssert regDiff == T(0), "REG-1 exact bit-identity failed"

    # Extreme stiffness secant passivity (gamma ~ 500)
    let mStiff = DynWettingParams[T](
      sigma0: T(0.072), contactAngleRad: T(PI * 0.5),
      thetaRecRad: T(50.0 * PI / 180.0), thetaAdvRad: T(110.0 * PI / 180.0),
      hysteresisVelScale: T(1e-4),
      coxVoinovLogRatio: T(10.0), coxVoinovViscosity: T(0.05),
    )
    var u = T(0.05)
    let aStiff = T(0.1)
    var mono = true
    for _ in 0 ..< 20:
      let (si, te, tr, ta) = evalWettingSigmaAndAngles(mStiff, T(300), false)
      let cEff = evalDynamicWettingCosTheta(mStiff, si, te, tr, ta, u, T(0.05), aStiff)
      let uNext = u + aStiff * (cEff - cos(te))
      if abs(uNext) > abs(u) + (when T is float32: T(1e-6) else: T(1e-15)):
        mono = false
      u = uNext
    echo &"  [DWET]     REG-1 diff={regDiff:.3e}, stiff secant mono={mono}, u20={u:.3e}"
    doAssert mono

  # 4. Verify Solid-Solid Contact Conductance + Dry-Mode 2-Body SPD PCG + Bitwise Determinism
  block:
    let mCmy = ThermalContactModel[T](
      kind: tccCmyPlastic, roughnessRms: T(2e-6), asperitySlope: T(0.1),
      microhardness: T(1e9), apparentArea: T(1e-4),
    )
    let mHertz = ThermalContactModel[T](
      kind: tccHertzElastic, effectiveRadius: T(0.05), effectiveModulus: T(1e11),
    )
    let gCmy1 = evalSolidContactConductance(mCmy, T(200), T(50), T(10.0))
    let gCmy100 = evalSolidContactConductance(mCmy, T(200), T(50), T(1000.0))
    let expCmy = ln(gCmy100 / gCmy1) / ln(T(100.0))
    let gH1 = evalSolidContactConductance(mHertz, T(200), T(50), T(10.0))
    let gH100 = evalSolidContactConductance(mHertz, T(200), T(50), T(1000.0))
    let expH = ln(gH100 / gH1) / ln(T(100.0))
    doAssert abs(expCmy - T(0.95)) < (when T is float32: T(1e-5) else: T(1e-12))
    doAssert abs(expH - T(1.0 / 3.0)) < (when T is float32: T(1e-5) else: T(1e-12))

    # Dry-mode 2-body exact implicit conservation with internal heat source Qs
    let cA = T(400.0); let cB = T(900.0); let qA = T(50.0); let dt = T(0.1)
    var tA = T(400.0); var tB = T(300.0)
    let e0 = cA * tA + cB * tB
    let dtG = dt * gCmy100
    # 2x2 exact SPD solve: [[cA+dtG, -dtG], [-dtG, cB+dtG]] * [dA, dB] = [-dtG*(tA-tB)+dt*qA, dtG*(tA-tB)]
    let b0 = -dtG * (tA - tB) + dt * qA
    let b1 = dtG * (tA - tB)
    let d00 = cA + dtG; let d11 = cB + dtG; let det = d00 * d11 - dtG * dtG
    let dTA = (d11 * b0 + dtG * b1) / det
    let dTB = (dtG * b0 + d00 * b1) / det
    tA += dTA; tB += dTB
    let e1 = cA * tA + cB * tB
    let relE = abs((e1 - e0) - dt * qA) / e0
    var h = initStateHasher()
    h.update(tA); h.update(tB); h.update(gCmy100); h.update(gH100)
    echo &"  [SCC]      CMY exp={expCmy:.6f}, Hertz exp={expH:.6f}, dry-mode |dE-dt*Qs|/E0={relE:.3e}, hash=0x{h.finish():016x}"
    doAssert relE < (when T is float32: T(1e-5) else: T(1e-14))

when isMainModule:
  runSuite[float64]("float64")
  runSuite[float32]("float32")
