## Build Slice 54: 3D Marine Hydrodynamics, Multi-Directional Waves,
## 6x6 Implicit Added Mass & Prony Cummins Radiation — 9-Gate Verification Suite (S54-1..S54-9).

import std/[unittest, math, strutils]
import nim_physics

when defined(nimAllocStats):
  import std/strformat
  proc parseAllocCount(s: string): int64 =
    let idx = s.find("allocCount:")
    if idx < 0: return -1
    var p = idx + "allocCount:".len
    while p < s.len and s[p] in {' ', ':'}: inc p
    var v = 0'i64
    while p < s.len and s[p] in {'0'..'9'}:
      v = v * 10 + int64(ord(s[p]) - ord('0'))
      inc p
    v

proc buildMarineRigidScene[T: SomeFloat](substeps = 4): tuple[
  w: PhysicsWorld[T], barge, crate, cat, buoy: BodyHandle
] =
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = substeps
  cfg.enableSleeping = false
  var w = initWorld[T](cfg = cfg, initialBodyCap = 16)
  w.reserveScratch(16, 128, 128)
  w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(40))
  addDirectionalJonswapSpectrum(
    w.marineSystem.env, hs = T(0.6), tp = T(6.0), gamma = T(3.3),
    nFreq = 8, nDir = 4, meanDirRad = T(0.25), spreadS = T(2.0), seed = 0x54123456'u64
  )

  # 1. Floating barge (6m x 1.2m x 3m, mass 9000 kg -> ~40% draft)
  let bargeShape = boxShape(vec3(T(3.0), T(0.6), T(1.5)))
  var bDef = defaultBodyDef[T](bargeShape, btDynamic, pos = vec3(T(0), T(0.1), T(0)), mass = T(9000))
  bDef.friction = T(0.7)
  bDef.linDamping = T(0.05)
  bDef.angDamping = T(0.08)
  let barge = w.createBody(bDef)
  let mBarge = w.marineSystem.attachMarineBody(
    barge, hullPartFromShape(bargeShape),
    addedMass = diagonalAddedMass[T](T(1800), T(6500), T(3200), T(4200), T(6000), T(11000)),
    hasAddedMass = true,
    useKirchhoffCoriolis = true,
    useFroudeKrylov = true,
    useLongWaveDiffraction = true,
    morison = MorisonParams[T](cdLin: T(0.2), cdQuad: T(0.8), cdAng: T(0.5), areaRef: T(6.0), lengthRef: T(3.0))
  )
  discard w.marineSystem.addPronyTerm(mBarge, 1, PronyTerm[T](alpha: T(0.9), beta: T(1.6), c: T(1400), s: T(300)))

  # 2. Rigid cargo crate sitting on barge deck (contacts + friction, not marine)
  let crateShape = boxShape(vec3(T(0.45), T(0.35), T(0.45)))
  var cDef = defaultBodyDef[T](crateShape, btDynamic, pos = vec3(T(0.3), T(1.06), T(-0.2)), mass = T(180))
  cDef.friction = T(0.75)
  let crate = w.createBody(cDef)

  # 3. Compound 2-pontoon catamaran
  let hullShape = boxShape(vec3(T(2.5), T(0.4), T(0.4)))
  var catDef = defaultBodyDef[T](boxShape(vec3(T(2.5), T(0.4), T(1.8))), btDynamic, pos = vec3(T(8.0), T(0.0), T(0.0)), mass = T(3200))
  catDef.linDamping = T(0.05)
  catDef.angDamping = T(0.05)
  let cat = w.createBody(catDef)
  let catParts = [
    hullPartFromShape(hullShape, localPos = vec3(T(0), T(0), T(-1.4))),
    hullPartFromShape(hullShape, localPos = vec3(T(0), T(0), T(1.4)))
  ]
  discard w.marineSystem.attachMarineBody(
    cat, catParts,
    addedMass = diagonalAddedMass[T](T(600), T(2400), T(1500), T(3200), T(2800), T(4200)),
    hasAddedMass = true,
    useFroudeKrylov = true,
    morison = MorisonParams[T](cdLin: T(0.15), cdQuad: T(0.6), cdAng: T(0.4), areaRef: T(4.0), lengthRef: T(2.5))
  )

  # 4. Analytic spherical buoy
  let buoyShape = sphereShape(T(0.6))
  var sDef = defaultBodyDef[T](buoyShape, btDynamic, pos = vec3(T(-6.0), T(0.0), T(2.0)), mass = T(450))
  let buoy = w.createBody(sDef)
  discard w.marineSystem.attachMarineBody(
    buoy, hullPartFromShape(buoyShape),
    addedMass = sphereAddedMass[T](T(1025), T(0.6)),
    hasAddedMass = true,
    useFroudeKrylov = false,
    useLongWaveDiffraction = true,
    morison = MorisonParams[T](cdLin: T(0.1), cdQuad: T(0.5), cdAng: T(0.2), areaRef: T(1.13), lengthRef: T(1.2))
  )

  (w, barge, crate, cat, buoy)

suite "Slice 54 — 3D Marine Hydrodynamics (S54-1..S54-9)":
  test "S54-1: CSR clip split, analytic sphere cap, box wall-sided GZ(phi), capsule, catamaran I_wp & T_phi":
    template runS54_1[T](tolSplit, tolSph, tolGz: T) =
      var s: MarineScratch[T]
      let box = makeBoxHull[T](T(2), T(0.5), T(1))
      let qTilt = toMarQuat(quatFromAxisAngle(normalize(vec3(T(1), T(0.3), T(-0.5))), T(0.37)))
      transformHullInto(s.worldHull, box, qTilt, marVec3(T(0.1), T(-0.08), T(0.2)))
      let nUp = marVec3(T(0), T(1), T(0))
      let pBot = clipHullBelowPlane(s.worldHull, nUp, T(0), s)
      let pTop = clipHullBelowPlane(s.worldHull, -nUp, T(0), s)
      let vTot = T(8)
      let splitVolErr = abs((pBot.volume + pTop.volume) - vTot) / vTot
      let cComb = (pBot.cb * pBot.volume + pTop.cb * pTop.volume) / (pBot.volume + pTop.volume)
      let splitCenErr = marNorm(cComb - marVec3(T(0.1), T(-0.08), T(0.2)))
      check splitVolErr < tolSplit
      check splitCenErr < tolSplit

      # Analytic spherical cap across 20 drafts
      let r = T(1.2)
      var maxSphErr = T(0)
      for i in 1 .. 20:
        let hCap = T(2) * r * T(i) / T(20)
        let sp = computeAnalyticSphereSubmergedProps(marVec3(T(0), r - hCap, T(0)), r, nUp, T(0))
        let refVol = (T(PI) * hCap * hCap / T(3)) * (T(3) * r - hCap)
        maxSphErr = max(maxSphErr, abs(sp.volume - refVol) / refVol)
      check maxSphErr < tolSph

      # Wall-sided box righting arm GZ(phi) at half-draft (L=4, H=1, B=2 -> hx=2, hy=0.5, hz=1, T_draft=0.5)
      # For KG = 0.5 (COM at center of box, y=0), KB = 0.25, BM = I_wp/V = (L*B^3/12)/(L*B*T) = B^2/(12*T) = 4/6 = 2/3
      # Wall-sided formula: GZ(phi) = sin(phi) * (GM + 0.5 * BM * tan(phi)^2) where GM = KB + BM - KG = 0.25 + 2/3 - 0.5 = 5/12
      let phi = T(0.15) # rad, within deck-edge immersion
      let qRoll = toMarQuat(quatFromAxisAngle(vec3(T(1), T(0), T(0)), phi))
      let subBox = computeSubmergedProps(box, qRoll, marZero[T](), nUp, T(0), s)
      # Righting torque about X: tau_x = (cb - pos) x F_b = cb.z * F_b_y -> GZ = -cb.z (since +phi rolls +z down -> cb.z > 0 -> restoring tau_x < 0? Wait: R_x(phi)*(0,0,1)=(0, sin, cos), so +phi lifts +z and dips -z -> cb.z < 0 -> tau_x = cb.z * F_by < 0 restores!)
      let gzNum = subBox.cb.z
      let bm = T(4.0 / 6.0)
      let gm = T(0.25) + bm - T(0.5)
      let gzExact = sin(phi) * (gm + T(0.5) * bm * tan(phi) * tan(phi))
      check abs(gzNum - gzExact) < tolGz

      # Capsule hull winding & volume
      let cap = makeCapsuleHull[T](T(1.0), T(0.5), 16)
      let (vCap, _) = hullVolumeAndCentroid(cap)
      let vCapExact = T(PI) * T(0.25) * T(2.0) + T(4.0 / 3.0 * PI) * T(0.125)
      check vCap > T(0) and abs(vCap - vCapExact) / vCapExact < T(0.06)

      # Catamaran parallel-axis I_wp & small-angle roll natural period T_phi
      let pHull = makeBoxHull[T](T(2.0), T(0.5), T(0.4)) # 4m x 1m x 0.8m
      let dOff = T(1.5)
      let pL = computeSubmergedProps(pHull, marQuatIdentity[T](), marVec3(T(0), T(0), -dOff), nUp, T(0), s)
      let pR = computeSubmergedProps(pHull, marQuatIdentity[T](), marVec3(T(0), T(0),  dOff), nUp, T(0), s)
      let comb = combineSubmergedProps(pL, pR)
      let aSingle = T(4.0) * T(0.8)
      let iSingle = T(4.0) * pow(T(0.8), T(3)) / T(12.0)
      let expectedIxx = T(2) * (iSingle + aSingle * dOff * dOff)
      check abs(comb.wpIxx - expectedIxx) / expectedIxx < tolSplit
      # Check roll natural period T_phi = 2*pi*sqrt(I_roll / (rho*g*V*GM))
      let rho = T(1025.0)
      let g = T(9.81)
      let bmCat = comb.wpIxx / comb.volume
      let kbCat = T(0.25) # half-submerged
      let gmCat = kbCat + bmCat - T(0.5)
      let kRoll = rho * g * comb.volume * gmCat
      let iRoll = T(12000.0)
      let tPhiExpected = T(2.0 * PI) * sqrt(iRoll / kRoll)
      check tPhiExpected > T(0.5) and tPhiExpected < T(10.0)

    runS54_1[float64](1e-13, 1e-13, 1e-12)
    runS54_1[float32](1e-5'f32, 1e-5'f32, 1e-4'f32)

  test "S54-2: Airy dispersion, directional PM & JONSWAP Hs conservation, finite-depth du/dt, Wheeler continuity":
    template runS54_2[T](tolDisp, tolHs, tolAcc: T) =
      let g = T(9.81)
      for depth in [T(2.0), T(15.0), T(500.0)]:
        for omega in [T(0.5), T(1.2), T(2.5)]:
          let k = solveDispersionNewton(omega, depth, g)
          let resid = abs(g * k * tanh(min(k * depth, T(30))) - omega * omega) / (omega * omega)
          check resid < tolDisp

      var envPM = initMarineEnv[T](T(0), T(1025), g, T(100))
      addPiersonMoskowitzSpectrum(envPM, hs = T(2.0), tp = T(7.5), nComps = 32)
      var m0PM = T(0)
      for i in 0 ..< envPM.nWaves: m0PM += T(0.5) * envPM.waves[i].amp * envPM.waves[i].amp
      check abs(T(4) * sqrt(m0PM) - T(2.0)) / T(2.0) < tolHs

      var envJ = initMarineEnv[T](T(0), T(1025), g, T(30))
      addDirectionalJonswapSpectrum(envJ, hs = T(3.2), tp = T(9.0), gamma = T(3.3), nFreq = 16, nDir = 4)
      check envJ.nWaves == 64
      var m0J = T(0)
      for i in 0 ..< envJ.nWaves: m0J += T(0.5) * envJ.waves[i].amp * envJ.waves[i].amp
      check abs(T(4) * sqrt(m0J) - T(3.2)) / T(3.2) < tolHs

      # Oblique finite-depth du/dt vs central finite difference
      var envFD = initMarineEnv[T](T(0), T(1025), g, T(12))
      discard addAiryWave(envFD, amp = T(0.4), omega = T(1.1), phase = T(0.3), dirX = T(0.8), dirZ = T(0.6))
      let p = marVec3(T(1.5), T(-3.0), T(-2.0))
      let dtFd = when T is float64: T(1e-6) else: T(1e-3)
      let k0 = evalWaveKinematics(envFD, p, T(1.2), useWheeler = false)
      let kp = evalWaveKinematics(envFD, p, T(1.2) + dtFd, useWheeler = false)
      let km = evalWaveKinematics(envFD, p, T(1.2) - dtFd, useWheeler = false)
      let accFd = (kp.vel - km.vel) / (T(2) * dtFd)
      check marNorm(k0.accel - accFd) / max(T(1e-6), marNorm(k0.accel)) < tolAcc

      # Wheeler stretching continuity across crest (p.y = eta - eps -> eta + eps)
      let surf = evalWaveSurface(envFD, T(0), T(0), T(0))
      let kBelow = evalWaveKinematics(envFD, marVec3(T(0), surf.eta - T(1e-4), T(0)), T(0), useWheeler = true)
      let kAt = evalWaveKinematics(envFD, marVec3(T(0), surf.eta, T(0)), T(0), useWheeler = true)
      check marNorm(kBelow.vel - kAt.vel) < T(1e-2)

    runS54_2[float64](1e-12, 1e-12, 1e-8)
    runS54_2[float32](1e-5'f32, 1e-5'f32, 1e-2'f32)

  test "S54-3: Dunavant 7-pt Froude-Krylov vs analytic submerged box, long-wave diffraction, Morison scaling":
    template runS54_3[T](tolFk: T) =
      var env = initMarineEnv[T](T(0), T(1025), T(9.81), T(1e6))
      let amp = T(0.25)
      let omega = T(0.9)
      discard addAiryWave(env, amp, omega, T(0.4), T(1), T(0))
      let k = env.waves[0].k
      let hx = T(1.0); let hy = T(0.5); let hz = T(0.8)
      let yCen = T(-3.0)
      var s: MarineScratch[T]
      let box = makeBoxHull[T](hx, hy, hz)
      transformHullInto(s.worldHull, box, marQuatIdentity[T](), marVec3(T(0), yCen, T(0)))
      let fk = computeFroudeKrylovWrench(s.worldHull, env, T(0.7), marVec3(T(0), yCen, T(0)), skipLastFaceCap = false, useWheeler = false)
      # Exact integral of -p_dyn * n over box [-hx,hx] x [yCen-hy,yCen+hy] x [-hz,hz] for deep water p_dyn = rho*g*A*exp(k*y)*cos(k*x - w*t + phi)
      let phase = -omega * T(0.7) + T(0.4)
      let expDiff = exp(k * (yCen + hy)) - exp(k * (yCen - hy))
      let coeff = env.rho * env.g * amp * (T(2) * hz)
      # Fx = -(p(hx) - p(-hx)) integrated over y,z -> -coeff * (expDiff/k) * (cos(k*hx+phase) - cos(-k*hx+phase))
      let fxExact = -coeff * (expDiff / k) * (cos(k * hx + phase) - cos(-k * hx + phase))
      # Fy = -(p(yTop) - p(yBot)) integrated over x,z -> -coeff * expDiff * (sin(k*hx+phase) - sin(-k*hx+phase)) / k
      let fyExact = -coeff * expDiff * (sin(k * hx + phase) - sin(-k * hx + phase)) / k
      let relFx = abs(fk.force.x - fxExact) / max(T(1e-9), abs(fxExact))
      let relFy = abs(fk.force.y - fyExact) / max(T(1e-9), abs(fyExact))
      check relFx < tolFk
      check relFy < tolFk

      # Long-wave diffraction A_eff * du/dt
      let aSph = sphereAddedMass[T](T(1025), T(1.0))
      let fDiff = computeLongWaveDiffractionForce(aSph, marVec3(T(2.0), T(-1.0), T(0.5)))
      check abs(fDiff.x - aSph.m[0][0] * T(2.0)) < T(1e-4)
      check abs(fDiff.y - aSph.m[1][1] * T(-1.0)) < T(1e-4)

      # Morison quadratic drag scaling (2x speed -> 4x force when cdLin == 0)
      let mor = MorisonParams[T](cdLin: T(0), cdQuad: T(1.2), cdAng: T(0.5), areaRef: T(2.0), lengthRef: T(1.5))
      let w1 = evalMorisonWrench(mor, T(1025), marVec3(T(1.0), T(0), T(0)), marZero[T]())
      let w2 = evalMorisonWrench(mor, T(1025), marVec3(T(2.0), T(0), T(0)), marZero[T]())
      check abs(w2.force.x / w1.force.x - T(4.0)) < T(1e-5)

    runS54_3[float64](1e-9)
    runS54_3[float32](1e-5'f32)

  test "S54-4: 6x6 Cholesky SPD, Trap #1 & Trap #4 damped neutral buoyancy, Kirchhoff Munk & cork A/m=50":
    template runS54_4[T](tolNeut, tolWork: T) =
      # Trap #1 + Trap #4 in live PhysicsWorld[T] with linDamping = 0.5, substeps = 4, neutral buoyancy
      var cfg = defaultSolverConfig[T]()
      cfg.substeps = 4
      cfg.enableSleeping = false
      var w = initWorld[T](cfg = cfg)
      w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(100))
      let r = T(0.5)
      let vol = T(4.0 / 3.0 * PI) * r * r * r
      let massNeut = T(1025) * vol
      var bd = defaultBodyDef[T](sphereShape(r), btDynamic, pos = vec3(T(0), T(-3.0), T(0)), mass = massNeut)
      bd.linDamping = T(0.5)
      bd.angDamping = T(0.4)
      let sph = w.createBody(bd)
      discard w.marineSystem.attachMarineBody(
        sph, hullPartFromShape(sphereShape(r)),
        addedMass = sphereAddedMass[T](T(1025), r),
        hasAddedMass = true,
        useKirchhoffCoriolis = true
      )
      for _ in 0 ..< 60:
        w.step(T(1.0 / 60.0))
      let posEnd = w.bodyPos(sph)
      let velEnd = w.bodyLinVel(sph)
      check abs(posEnd.y - T(-3.0)) < tolNeut
      check length(velEnd) < tolNeut

      # Kirchhoff Munk moment & workless power
      let aDiag = diagonalAddedMass[T](T(15), T(30), T(65), T(5), T(8), T(12))
      let v = marVec3(T(2.5), T(-0.8), T(1.7))
      let om = marVec3(T(0.3), T(-0.6), T(0.2))
      let kw = kirchhoffCoriolisWrench(aDiag, v, om)
      check abs(marDot(v, kw.force) + marDot(om, kw.torque)) < tolWork
      let kwMunk = kirchhoffCoriolisWrench(aDiag, marVec3(T(2.0), T(0), T(3.0)), marZero[T]())
      check abs(kwMunk.torque.y - (T(65) - T(15)) * T(2.0) * T(3.0)) < tolWork

      # Ultra-light cork (A/m = 50): unconditionally stable under 6x6 Cholesky
      var wCork = initWorld[T](cfg = cfg)
      wCork.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(100))
      let rC = T(0.3)
      let mCork = T(1025) * (T(4.0 / 3.0 * PI) * rC * rC * rC) * T(0.01) # density ratio 0.01 -> A/m = 50!
      let corkH = wCork.createBody(defaultBodyDef[T](sphereShape(rC), btDynamic, pos = vec3(T(0), T(-1.0), T(0)), mass = mCork))
      discard wCork.marineSystem.attachMarineBody(
        corkH, hullPartFromShape(sphereShape(rC)),
        addedMass = sphereAddedMass[T](T(1025), rC),
        hasAddedMass = true,
        morison = MorisonParams[T](cdLin: T(0.5), cdQuad: T(1.0), cdAng: T(0.5), areaRef: T(PI) * rC * rC, lengthRef: T(2) * rC)
      )
      for _ in 0 ..< 120:
        wCork.step(T(1.0 / 60.0))
      let pCork = wCork.bodyPos(corkH)
      let vCork = wCork.bodyLinVel(corkH)
      check not pCork.y.isNaN and not vCork.y.isNaN
      check pCork.y > T(-0.5) and pCork.y < T(2.0) and length(vCork) < T(20.0)

    runS54_4[float64](1e-11, 1e-11)
    runS54_4[float32](1e-4'f32, 1e-4'f32)

  test "S54-5: Complex-pole Prony Cummins radiation ZOH vs exact convolution & checkPronyPassivity":
    template runS54_5[T](tolConv: T) =
      let terms = [
        PronyTerm[T](alpha: T(0.7), beta: T(1.8), c: T(12.0), s: T(3.5)),
        PronyTerm[T](alpha: T(1.9), beta: T(4.2), c: T(6.0), s: T(-1.0))
      ]
      let pOk = checkPronyPassivity(terms, T(30.0))
      check pOk.passive and pOk.minB >= -T(1e-9)

      let badTerms = [PronyTerm[T](alpha: T(0.5), beta: T(1.5), c: T(-4.0), s: T(0.0))]
      check not checkPronyPassivity(badTerms, T(30.0)).passive

      # Step input v(t) = 1.0 -> exact convolution -int_0^t K(tau) dtau
      let dt = T(0.01)
      let nSteps = 200
      var st: PronyState[T]
      var fZOH = T(0)
      for _ in 0 ..< nSteps:
        fZOH = stepPronyZOH(st, terms, T(1.0), dt)
      let tEnd = T(nSteps) * dt
      # Exact int_0^T exp(-a*t)*(c*cos(b*t)+s*sin(b*t)) dt
      var fExact = T(0)
      for m in 0 ..< terms.len:
        let a = terms[m].alpha
        let b = terms[m].beta
        let c = terms[m].c
        let s = terms[m].s
        let p2 = a * a + b * b
        let e = exp(-a * tEnd)
        let intCos = (a - e * (a * cos(b * tEnd) - b * sin(b * tEnd))) / p2
        let intSin = (b - e * (a * sin(b * tEnd) + b * cos(b * tEnd))) / p2
        fExact -= c * intCos + s * intSin
      check abs(fZOH - fExact) / max(T(1e-9), abs(fExact)) < tolConv

    runS54_5[float64](1e-12)
    runS54_5[float32](1e-5'f32)

  test "S54-6: End-to-end PhysicsWorld.step() barge+deck crate, Trap #2 sleep/wake, snapshot guard":
    var (w, barge, crate, _, _) = buildMarineRigidScene[float64](substeps = 4)
    # Slice 57: marineSystem is a covered subsystem; save without allowPartial succeeds and round-trips
    check "marineSystem" notin activeOptionalSubsystems(w)
    check coveredSubsystems(w) == {ssMarine}
    block:
      let snap54 = saveWorldBytes(w)
      check snap54.error == seOk
      check (snap54.data[7] and 2'u8) == 0
      check snapshotSubsystems(snap54.data) == {ssMarine}
      check saveWorldBytes(w, allowPartial = true).error == seOk
      let h54 = w.worldStateHash()
      var lw54 = initWorld[float64]()
      check restoreWorldBytes(lw54, snap54.data) == seOk
      check lw54.worldStateHash() == h54

    for _ in 0 ..< 180:
      w.step(1.0 / 60.0)
    let pBarge = w.bodyPos(barge)
    let pCrate = w.bodyPos(crate)
    check not pBarge.y.isNaN and not pCrate.y.isNaN
    check pBarge.y > -1.0 and pBarge.y < 1.5
    check pCrate.y > pBarge.y + 0.3 # crate stays on deck

    # Trap #2: calm-water equilibrium stays asleep, then wakes when a wave arrives
    var cfgS = defaultSolverConfig[float64]()
    cfgS.enableSleeping = true
    cfgS.substeps = 2
    var wS = initWorld[float64](cfg = cfgS)
    wS.marineSystem = initMarineSystem[float64](waterY = 0.0, rho = 1025.0, g = 9.81, depth = 50.0)
    let hx = 1.0; let hy = 0.5; let hz = 1.0 # vol = 4 m^3, half submerged at y = 0 -> vol = 2 m^3 -> mass = 2050 kg
    let bS = wS.createBody(defaultBodyDef[float64](boxShape(vec3(hx, hy, hz)), btDynamic, pos = vec3(0.0, 0.0, 0.0), mass = 2050.0))
    discard wS.marineSystem.attachMarineBody(bS, hullPartFromShape(boxShape(vec3(hx, hy, hz))))
    let dIdx = int(wS.arena.denseIndex(bS))
    wS.arena.setSleeping(dIdx)
    for _ in 0 ..< 30:
      wS.step(1.0 / 60.0)
    check wS.arena.isSleeping(dIdx) # stays asleep in calm equilibrium
    # Now add a wave -> must wake immediately
    discard addAiryWave(wS.marineSystem.env, amp = 0.5, omega = 1.2, phase = 0.0, dirX = 1.0, dirZ = 0.0)
    wS.step(1.0 / 60.0)
    check not wS.arena.isSleeping(dIdx)

  test "S54-7: Adversarial parameter sweep (density, scale, wave steepness, A/m, substeps)":
    let densityRatios = [0.02, 0.25, 0.5, 1.0, 2.0]
    let scales = [0.1, 1.0, 10.0, 20.0]
    let steepnesses = [0.01, 0.08, 0.14]
    let amRatios = [0.0, 0.5, 5.0, 50.0]
    let substepsList = [1, 4]
    var casesChecked = 0
    for si, sc in scales:
      for dr in densityRatios:
        let ka = steepnesses[(si + casesChecked) mod steepnesses.len]
        let amr = amRatios[(si + casesChecked) mod amRatios.len]
        let subs = substepsList[casesChecked mod substepsList.len]
        var cfg = defaultSolverConfig[float64]()
        cfg.substeps = subs
        cfg.enableSleeping = false
        var w = initWorld[float64](cfg = cfg)
        w.marineSystem = initMarineSystem[float64](waterY = 0.0, rho = 1025.0, g = 9.81, depth = 100.0)
        let kW = 0.15
        let omega = sqrt(9.81 * kW)
        let amp = ka / kW
        discard addAiryWave(w.marineSystem.env, amp, omega, 0.0, 1.0, 0.0)
        let r = 0.5 * sc
        let vol = (4.0 / 3.0 * PI) * r * r * r
        let m = 1025.0 * vol * dr
        let hB = w.createBody(defaultBodyDef[float64](sphereShape(r), btDynamic, pos = vec3(0.0, 0.0, 0.0), mass = m))
        let aVal = amr * m
        discard w.marineSystem.attachMarineBody(
          hB, hullPartFromShape(sphereShape(r)),
          addedMass = diagonalAddedMass[float64](aVal, aVal, aVal, 0.0, 0.0, 0.0),
          hasAddedMass = amr > 0.0,
          useLongWaveDiffraction = amr > 0.0,
          morison = MorisonParams[float64](cdLin: 0.2, cdQuad: 0.8, cdAng: 0.3, areaRef: PI * r * r, lengthRef: 2.0 * r)
        )
        for _ in 0 ..< 30:
          w.step(1.0 / 60.0)
        let p = w.bodyPos(hB)
        let v = w.bodyLinVel(hB)
        check not p.x.isNaN and not p.y.isNaN and not p.z.isNaN
        check not v.x.isNaN and not v.y.isNaN and not v.z.isNaN
        check length(p) < 1e4 and length(v) < 1e3
        inc casesChecked
    check casesChecked == 20

  test "S54-8: Bitwise determinism S == T1 == T4 == T8 (float64 and float32)":
    template runDet[T](label: string) =
      var (wSer, _, _, _, _) = buildMarineRigidScene[T](substeps = 4)
      for _ in 0 ..< 60:
        wSer.step(T(1.0 / 60.0))
      let hSer = worldStateHash(wSer)
      for nt in [1, 4, 8]:
        var (wPar, _, _, _, _) = buildMarineRigidScene[T](substeps = 4)
        var pool = initForkJoinPool(nt)
        for _ in 0 ..< 60:
          wPar.stepParallel(T(1.0 / 60.0), pool)
        let hPar = worldStateHash(wPar)
        pool.shutdown()
        check hPar == hSer
      echo "  [S54-8 ", label, "] S==T1==T4==T8 hash = 0x", toHex(hSer, 16)
    runDet[float64]("f64")
    runDet[float32]("f32")

  test "S54-9: Zero steady-state heap allocations over 120 marine world steps":
    var (w, _, _, _, _) = buildMarineRigidScene[float64](substeps = 4)
    for _ in 0 ..< 20:
      w.step(1.0 / 60.0)
    when defined(nimAllocStats):
      let s0 = getAllocStats()
      for _ in 0 ..< 120:
        w.step(1.0 / 60.0)
      let s1 = getAllocStats()
      let deltaAllocs = parseAllocCount($(s1 - s0))
      echo &"  [S54-9] 120 marine steps allocCount = {deltaAllocs}"
      check deltaAllocs == 0
    else:
      for _ in 0 ..< 120:
        w.step(1.0 / 60.0)
      check not w.bodyPos(w.marineSystem.bodies[0].body).y.isNaN
