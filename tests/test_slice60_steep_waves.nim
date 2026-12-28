## Build Slice 60: Nonlinear Steep Waves (Stokes-5 & Gerstner) — Gates S60-1..S60-9.
##
## Tests Fenton (1985) fifth-order Stokes waves, exact deep-water Gerstner (1802)
## trochoidal waves, engine integration (evalSeaSurface / evalSeaKinematics / FK),
## NPHY v2 WAVE snapshot chunk (ssSteepWave, mask bit 4), end-to-end PhysicsWorld.step()
## (Stokes drift vs Gerstner zero-drift tracer, linear-limit floating box heave & FK),
## serial vs stepParallel T1/T4/T8 hash equality, f32 & f64, and adversarial sweeps.

import std/[unittest, math, strutils]
import nim_physics

func isFiniteVal[T: SomeFloat](x: T): bool {.inline.} =
  x.classify notin {fcNan, fcInf, fcNegInf}

func isFiniteVec[T: SomeFloat](v: Vec3[T]): bool {.inline.} =
  isFiniteVal(v.x) and isFiniteVal(v.y) and isFiniteVal(v.z)

func isFiniteMarVec[T: SomeFloat](v: MarVec3[T]): bool {.inline.} =
  isFiniteVal(v.x) and isFiniteVal(v.y) and isFiniteVal(v.z)

suite "Slice 60 — S60-1: Airy Limit Convergence":
  test "Stokes-5 eta, u, c converge to Airy at order >= 1.9 as eps halves":
    let L = 100.0
    let k = 2.0 * PI / L
    let d = 30.0
    let g = 9.81
    let cAiry = sqrt(g * tanh(k * d) / k)
    let omegaAiry = k * cAiry
    let xSample = 17.3
    let zSample = 22.0
    var prevEta, prevU, prevC = 0.0
    var minOrdEta = 99.0
    var minOrdU = 99.0
    var minOrdC = 99.0
    for eps in [0.02, 0.01, 0.005]:
      let H = 2.0 * eps / k
      let a = H * 0.5
      let w = initStokes5FromLength[float64](H, d, L, g = g)
      let etaAiry = d + a * cos(k * xSample)
      let uAiry = omegaAiry * a * (cosh(k * zSample) / sinh(k * d)) * cos(k * xSample)
      let errEta = abs(stokesEta(w, xSample, 0.0) - etaAiry)
      let (uS, _) = stokesVel(w, xSample, zSample, 0.0)
      let errU = abs(uS - uAiry)
      let errC = abs(w.c - cAiry)
      if prevEta > 0.0:
        minOrdEta = min(minOrdEta, log2(prevEta / errEta))
        minOrdU = min(minOrdU, log2(prevU / errU))
        minOrdC = min(minOrdC, log2(prevC / errC))
      prevEta = errEta
      prevU = errU
      prevC = errC
    echo "  S60-1 Airy convergence orders: eta=", formatFloat(minOrdEta, ffDecimal, 2),
         " u=", formatFloat(minOrdU, ffDecimal, 2),
         " c=", formatFloat(minOrdC, ffDecimal, 2)
    check minOrdEta >= 1.9
    check minOrdU >= 1.9
    check minOrdC >= 1.9

suite "Slice 60 — S60-2: Free-Surface Boundary Condition Residuals":
  test "kinematic & Bernoulli residuals converge at order >= 5.7 across kd in {0.8, 1.5, 3, 10}":
    let L = 100.0
    var minKinOrd = 99.0
    var minBernOrd = 99.0
    for kd in [0.8, 1.5, 3.0, 10.0]:
      let d = kd * L / (2.0 * PI)
      var prevK, prevB = 0.0
      for eps in [0.1, 0.05, 0.025]:
        let H = 2.0 * eps / (2.0 * PI / L)
        let w = initStokes5FromLength[float64](H, d, L)
        var kinMax = 0.0
        var bMin = Inf
        var bMax = -Inf
        for i in 0 ..< 256:
          let x = L * float64(i) / 256.0
          let et = stokesEta(w, x, 0.0)
          let ex = stokesEtaSlope(w, x, 0.0)
          let (u, v) = stokesVel(w, x, et, 0.0)
          kinMax = max(kinMax, abs((u - w.c) * ex - v) / w.c)
          let bb = 0.5 * ((u - w.c) * (u - w.c) + v * v) + w.g * et
          bMin = min(bMin, bb)
          bMax = max(bMax, bb)
        let bern = (bMax - bMin) / (w.g / w.k)
        if prevK > 0.0:
          minKinOrd = min(minKinOrd, log2(prevK / kinMax))
          minBernOrd = min(minBernOrd, log2(prevB / bern))
        prevK = kinMax
        prevB = bern
    echo "  S60-2 min BC residual orders: kin=", formatFloat(minKinOrd, ffDecimal, 2),
         " bern=", formatFloat(minBernOrd, ffDecimal, 2)
    check minKinOrd >= 5.7
    check minBernOrd >= 5.7

suite "Slice 60 — S60-3: Field Equations (Laplace & Bed Impermeability)":
  test "FD Laplacian of phi converges at order >= 1.8 as h halves; |w(bed)| <= 1e-12":
    let L = 100.0
    let d = 35.0
    let w = initStokes5FromLength[float64](6.0, d, L)
    # Bed impermeability across phase
    var maxWBed = 0.0
    for i in 0 ..< 64:
      let x = L * float64(i) / 64.0
      let (_, vBed) = stokesVel(w, x, 0.0, 0.37)
      maxWBed = max(maxWBed, abs(vBed))
    check maxWBed <= 1e-12

    # FD Laplacian convergence
    var prevLap = 0.0
    var minOrd = 99.0
    for h in [0.4, 0.2, 0.1]:
      var lapMax = 0.0
      for i in 0 ..< 16:
        let x = L * float64(i) / 16.0
        for jz in 1 .. 8:
          let z = d * float64(jz) / 9.0
          let p0 = stokesPhi(w, x, z, 0.2)
          let lap = (stokesPhi(w, x + h, z, 0.2) + stokesPhi(w, x - h, z, 0.2) +
                     stokesPhi(w, x, z + h, 0.2) + stokesPhi(w, x, z - h, 0.2) - 4.0 * p0) / (h * h)
          lapMax = max(lapMax, abs(lap))
      if prevLap > 0.0:
        minOrd = min(minOrd, log2(prevLap / lapMax))
      prevLap = lapMax
    echo "  S60-3 Laplace FD order=", formatFloat(minOrd, ffDecimal, 2),
         " max|w_bed|=", formatFloat(maxWBed, ffScientific, 2)
    check minOrd >= 1.8

suite "Slice 60 — S60-4: Deep-Water Dispersion":
  test "(c/sqrt(g/k) - 1)/eps^2 -> 0.5 at kd = 10 within O(eps^2)":
    let L = 100.0
    let k = 2.0 * PI / L
    let d = 10.0 / k
    let c0 = sqrt(9.81 / k)
    for eps in [0.05, 0.02, 0.01]:
      let H = 2.0 * eps / k
      let w = initStokes5FromLength[float64](H, d, L)
      let ratio = (w.c / c0 - 1.0) / (eps * eps)
      check abs(ratio - 0.5) <= 2.0 * eps * eps + 1e-6

suite "Slice 60 — S60-5: Crest Asymmetry & Wave Height":
  test "eta(crest) - eta(trough) = H to 1e-9*H and crest - d > H/2 for eps >= 0.05":
    let L = 100.0
    let d = 30.0
    for eps in [0.05, 0.10, 0.20, 0.30]:
      let H = 2.0 * eps / (2.0 * PI / L)
      let w = initStokes5FromLength[float64](H, d, L)
      let crest = stokesEta(w, 0.0, 0.0)
      let trough = stokesEta(w, L * 0.5, 0.0)
      check abs((crest - trough) - H) <= 1e-9 * H
      check (crest - d) > 0.5 * H

suite "Slice 60 — S60-6: External raschii 2.0.0 Fixture (7 rows, f64 & f32)":
  test "relative error <= 1e-10 in f64 and <= 1e-4 in f32":
    const Fixtures = [
      (5.0, 12.73, 100.0, 13.0, 0.8, 0.7, 10.6379287432633, 15.9835375870467, 10.9835375870467, 2.1628614663643, 0.654320884575728),
      (10.0, 47.75, 100.0, 13.0, 0.8, 0.7, 13.1017666543621, 53.6565313588635, 43.6565313588635, 2.00769142412304, 0.495812730480689),
      (2.0, 159.15, 100.0, 13.0, 0.8, 0.7, 12.5199279909293, 160.181581293866, 158.181581293866, 0.102314937633327, 0.0278948046235372),
      (3.0, 15.0, 80.0, 21.5, 0.65, 1.3, 10.2832519868153, 16.682651743296, 13.682651743296, 0.849815080675307, 0.447103999702648),
      (8.0, 30.0, 120.0, 47.0, 0.9, 2.4, 13.4688872044219, 34.6177602777301, 26.6177602777301, 1.79064738376147, 1.68017255780791),
      (12.0, 100.0, 150.0, 33.0, 0.75, 0.5, 15.7912971288358, 106.818990478635, 94.8189904786354, 0.641512939557171, 1.13196727555742),
      (1.5, 25.0, 50.0, 11.0, 0.5, 3.1, 8.85853924707179, 25.7862990969921, 24.2862990969921, -0.0858637225560908, -0.144782293772236)
    ]
    var maxRel64 = 0.0
    var maxRel32 = 0.0
    for row in Fixtures:
      let (H, d, L, xp, zf, t, cRef, e0Ref, ehRef, uRef, vRef) = row
      let w64 = initStokes5FromLength[float64](H, d, L)
      let (u64, v64) = stokesVel(w64, xp, d * zf, t)
      for (got, refVal) in [(w64.c, cRef), (stokesEta(w64, 0.0, 0.0), e0Ref),
                            (stokesEta(w64, L * 0.5, 0.0), ehRef), (u64, uRef), (v64, vRef)]:
        let rel = abs(got - refVal) / max(1e-6, abs(refVal))
        maxRel64 = max(maxRel64, rel)
        check rel <= 1e-10

      let w32 = initStokes5FromLength[float32](float32(H), float32(d), float32(L))
      let (u32, v32) = stokesVel(w32, float32(xp), float32(d * zf), float32(t))
      for (got, refVal) in [(float64(w32.c), cRef), (float64(stokesEta(w32, 0.0'f32, 0.0'f32)), e0Ref),
                            (float64(stokesEta(w32, float32(L * 0.5), 0.0'f32)), ehRef),
                            (float64(u32), uRef), (float64(v32), vRef)]:
        let rel = abs(got - refVal) / max(1e-6, abs(refVal))
        maxRel32 = max(maxRel32, rel)
        check rel <= 1e-4
    echo "  S60-6 max rel err vs raschii: f64=", formatFloat(maxRel64, ffScientific, 2),
         " f32=", formatFloat(maxRel32, ffScientific, 2)

suite "Slice 60 — S60-7: Gerstner Exactness":
  test "dyn BC, Jacobian, 100T orbit, mean eta, damped inversion (<=12 iters), pressure grad":
    let L = 100.0
    for krsTarget in [0.157, 0.446, 0.95]:
      let H = 2.0 * krsTarget / (2.0 * PI / L)
      let w = initGerstner[float64](H, L, 0.0)
      var dynMax = 0.0
      var jacMax = 0.0
      for i in 0 ..< 400:
        let a = L * float64(i) / 400.0
        let th = w.k * a - w.omega * 1.234
        let xa = 1.0 - w.k * w.rs * cos(th)
        let ya = -w.k * w.rs * sin(th)
        let (_, _, ax, ay) = gerstnerLabelVelAcc(w, a, 0.0, 1.234)
        dynMax = max(dynMax, abs(ax * xa + (ay + w.g) * ya) / (w.g * sqrt(xa * xa + ya * ya)))
        let rb = w.rs * exp(w.k * -3.0)
        let jDet = (1.0 - w.k * rb * cos(th)) * (1.0 + w.k * rb * cos(th)) - (w.k * rb * sin(th))^2
        jacMax = max(jacMax, abs(jDet - (1.0 - (w.k * rb)^2)))
      check dynMax <= 1e-12
      check jacMax <= 1e-12

      let (x0, y0) = gerstnerPos(w, 7.0, -2.0, 0.0)
      let (x1, y1) = gerstnerPos(w, 7.0, -2.0, 100.0 * w.period)
      check abs(x1 - x0) + abs(y1 - y0) <= 1e-9

      var meanEta = 0.0
      for i in 0 ..< 2000:
        meanEta += gerstnerEta(w, L * (float64(i) + 0.5) / 2000.0, 0.3)
      meanEta /= 2000.0
      check abs(meanEta) <= 1e-10 * H

      var invMax = 0.0
      var maxIt = 0
      for b in [-0.001, -0.5, -5.0, -40.0]:
        for i in 0 ..< 50:
          let a = L * float64(i) / 50.0
          let (x, y) = gerstnerPos(w, a, b, 2.0)
          let (aa, bb, iters) = gerstnerInvert(w, x, y, 2.0)
          invMax = max(invMax, abs(aa - a) + abs(bb - b))
          maxIt = max(maxIt, iters)
      check invMax <= 1e-9
      check maxIt <= 12

      let b0 = -3.0
      let db = 1e-6
      let rho = 1025.0
      let dpdb = (gerstnerPressure(w, b0 + db, rho) - gerstnerPressure(w, b0 - db, rho)) / (2.0 * db)
      let th = w.k * 11.0 - w.omega * 0.5
      let rb = w.rs * exp(w.k * b0)
      let xb = -w.k * rb * sin(th)
      let yb = 1.0 + w.k * rb * cos(th)
      let (_, _, ax, ay) = gerstnerLabelVelAcc(w, 11.0, b0, 0.5)
      let rhs = -rho * (ax * xb + (ay + w.g) * yb)
      check abs(dpdb - rhs) / abs(rhs) < 1e-6

suite "Slice 60 — S60-8: End-to-End step(), Stokes Drift vs Gerstner, Linear Limit, Parallel & Snapshot":
  test "Morison-dominated submerged tracer: Stokes-5 drifts at ~U_s, Gerstner has |drift| <= 15% U_s":
    proc runTracer[T: SomeFloat](useStokes: bool): tuple[driftVel, uStokesTheory: float64] =
      var w = initWorld[T]()
      w.cfg.gravity = vec3(T(0), T(-9.81), T(0))
      w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(200))
      let H = T(2.5)
      let per = T(7.0)
      if useStokes:
        w.setStokes5Wave(height = H, period = per, dir = vec3(T(1), T(0), T(0)))
      else:
        w.setGerstnerWave(height = H, period = per, dir = vec3(T(1), T(0), T(0)))
      let radius = T(0.25)
      let vol = T(4.0 / 3.0 * PI) * radius * radius * radius
      let mass = T(1025.0) * vol # neutrally buoyant
      let z0 = T(-5.0)
      # Start at quarter-wavelength so initial y equals mean orbit depth z0
      let xInit = if useStokes: w.marineSystem.steep.stokes5.wavelength * T(0.25)
                  else: w.marineSystem.steep.gerstner.wavelength * T(0.25)
      var bd = defaultBodyDef[T](
        sphereShape(radius), btDynamic,
        pos = vec3(xInit, z0, T(0)), rot = identityQuat[T](), mass = mass
      )
      bd.linDamping = T(0); bd.angDamping = T(0)
      let bh = w.createBody(bd)
      let part = hullPartFromShape(sphereShape(radius))
      # High linear drag (gamma = 3/8 * cdLin / r = 12 s^-1 >> omega = 0.9 rad/s, gamma*dt = 0.2)
      let mor = MorisonParams[T](
        areaRef: T(PI) * radius * radius,
        cdLin: T(20.0),
        cdQuad: T(0.0),
        cdAng: T(0.0)
      )
      discard w.marineSystem.attachMarineBody(
        bh, part,
        useFroudeKrylov = false,
        useLongWaveDiffraction = false,
        morison = mor
      )
      let dt = T(1.0 / 120.0)
      let nPeriods = 20
      let stepsPerPeriod = int(round(float64(per) * 120.0))
      # Warm up 2 periods so transient decays, then measure over 20 periods
      for _ in 0 ..< 2 * stepsPerPeriod:
        w.step(dt)
      let xStart = float64(w.bodyPos(bh).x)
      var ySum = 0.0
      let totalSteps = nPeriods * stepsPerPeriod
      for _ in 0 ..< totalSteps:
        w.step(dt)
        ySum += float64(w.bodyPos(bh).y)
      let xEnd = float64(w.bodyPos(bh).x)
      let yMean = ySum / float64(totalSteps)
      let driftVel = (xEnd - xStart) / (float64(nPeriods) * float64(per))
      let omega = 2.0 * PI / float64(per)
      let k = omega * omega / 9.81
      let a = 0.5 * float64(H)
      let uTheory = omega * k * a * a * exp(2.0 * k * yMean)
      (driftVel, uTheory)

    let st = runTracer[float64](true)
    let ge = runTracer[float64](false)
    let stRatio = st.driftVel / st.uStokesTheory
    let geRatio = abs(ge.driftVel) / st.uStokesTheory
    echo "  S60-8 tracer drift: U_s=", formatFloat(st.uStokesTheory, ffDecimal, 4),
         " m/s, Stokes5=", formatFloat(st.driftVel, ffDecimal, 4), " (", formatFloat(stRatio * 100.0, ffDecimal, 1), "%)",
         ", Gerstner=", formatFloat(ge.driftVel, ffDecimal, 4), " (", formatFloat(geRatio * 100.0, ffDecimal, 1), "%)"
    check abs(stRatio - 1.0) <= 0.30
    check geRatio <= 0.15

  test "floating box heave & FK wrench with Stokes-5 at eps=0.01 match linear Airy within 2%":
    proc runBox[T: SomeFloat](useStokes: bool): tuple[heaveAmp, fkPeak: float64] =
      var w = initWorld[T]()
      w.cfg.gravity = vec3(T(0), T(-9.81), T(0))
      w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(100))
      let per = T(8.0)
      let omega = T(2.0 * PI) / per
      let kLin = solveDispersionNewton(omega, T(100), T(9.81))
      let amp = T(0.01) / kLin # eps = k * a = 0.01
      if useStokes:
        w.setStokes5Wave(height = T(2) * amp, period = per, dir = vec3(T(1), T(0), T(0)))
      else:
        discard w.marineSystem.env.addAiryWave(amp, omega, T(0), T(1), T(0))
      let halfExt = vec3(T(1.0), T(0.5), T(1.0))
      let boxVol = T(8.0) * halfExt.x * halfExt.y * halfExt.z
      let mass = T(0.5) * T(1025.0) * boxVol # half-submerged equilibrium at y = 0
      var bd = defaultBodyDef[T](
        boxShape(halfExt), btDynamic,
        pos = vec3(T(0), T(0), T(0)), rot = identityQuat[T](), mass = mass
      )
      bd.linDamping = T(0.1); bd.angDamping = T(0.1)
      let bh = w.createBody(bd)
      let part = hullPartFromShape(boxShape(halfExt))
      discard w.marineSystem.attachMarineBody(bh, part, useFroudeKrylov = true)
      let dt = T(1.0 / 60.0)
      var yMin = 1e9
      var yMax = -1e9
      var fkPeak = 0.0
      for s in 0 ..< 480:
        w.step(dt)
        let y = float64(w.bodyPos(bh).y)
        if s >= 120:
          yMin = min(yMin, y)
          yMax = max(yMax, y)
        let surf = evalSeaSurface(w.marineSystem, T(0), T(0), w.marineSystem.time)
        let nP = surf.normal
        let dP = marDot(nP, marVec3(T(0), surf.eta, T(0)))
        let pos = w.bodyPos(bh)
        let rot = w.bodyRot(bh)
        let sp = computeSubmergedProps(w.marineSystem.bodies[0].parts[0].hull,
          toMarQuat(rot), toMar(pos), nP, dP, w.marineSystem.scratch)
        if sp.volume > T(0):
          let fk = computeSeaFroudeKrylovWrench(w.marineSystem.scratch.clipped, w.marineSystem,
            w.marineSystem.time, toMar(pos), skipLastFaceCap = sp.wpArea > T(0), useWheeler = true)
          fkPeak = max(fkPeak, float64(marNorm(fk.force)))
      ((yMax - yMin) * 0.5, fkPeak)

    let lin = runBox[float64](false)
    let st5 = runBox[float64](true)
    let relHeave = abs(st5.heaveAmp - lin.heaveAmp) / max(1e-9, lin.heaveAmp)
    let relFk = abs(st5.fkPeak - lin.fkPeak) / max(1e-9, lin.fkPeak)
    echo "  S60-8 box linear limit: heaveRel=", formatFloat(relHeave * 100.0, ffDecimal, 3),
         "% fkRel=", formatFloat(relFk * 100.0, ffDecimal, 3), "%"
    check relHeave <= 0.02
    check relFk <= 0.02

  test "serial vs stepParallel T1/T4/T8 hash equality, f32 & f64, and WAVE snapshot 200-step bit-identicality":
    proc makeSteepWorld[T: SomeFloat](useStokes: bool): PhysicsWorld[T] =
      var w = initWorld[T]()
      w.cfg.gravity = vec3(T(0), T(-9.81), T(0))
      w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(50))
      if useStokes:
        w.setStokes5Wave(height = T(3.0), period = T(7.0), dir = vec3(T(0.8), T(0), T(0.6)),
                         phase = T(0.35), currentKind = scMassTransport, uCurrent = T(0.2))
      else:
        w.setGerstnerWave(height = T(3.0), period = T(7.0), dir = vec3(T(0.8), T(0), T(0.6)),
                          phase = T(0.35))
      for k in 0 ..< 4:
        let bh = w.createBody(defaultBodyDef[T](
          boxShape(vec3(T(0.8), T(0.4), T(0.8))), btDynamic,
          pos = vec3(T(float(k) * 4.0), T(0.0), T(0.0)),
          rot = identityQuat[T](), mass = T(1200.0)
        ))
        discard w.marineSystem.attachMarineBody(
          bh, hullPartFromShape(boxShape(vec3(T(0.8), T(0.4), T(0.8)))),
          useFroudeKrylov = true,
          morison = MorisonParams[T](areaRef: T(1.5), cdLin: T(0.5), cdQuad: T(0.8))
        )
      w

    # Serial vs stepParallel T1/T4/T8 (both Stokes-5 and Gerstner, f64)
    for useStokes in [true, false]:
      var wSer = makeSteepWorld[float64](useStokes)
      var wP1 = makeSteepWorld[float64](useStokes)
      var wP4 = makeSteepWorld[float64](useStokes)
      var wP8 = makeSteepWorld[float64](useStokes)
      var pool1 = initForkJoinPool(1)
      var pool4 = initForkJoinPool(4)
      var pool8 = initForkJoinPool(8)
      for _ in 0 ..< 40:
        wSer.step(1.0 / 60.0)
        wP1.stepParallel(1.0 / 60.0, pool1)
        wP4.stepParallel(1.0 / 60.0, pool4)
        wP8.stepParallel(1.0 / 60.0, pool8)
      let hSer = worldStateHash(wSer)
      check worldStateHash(wP1) == hSer
      check worldStateHash(wP4) == hSer
      check worldStateHash(wP8) == hSer
      pool1.shutdown()
      pool4.shutdown()
      pool8.shutdown()

      # Snapshot round-trip + 200-step bit-identical continuation + bitwise coefficient equality
      var wOrig = makeSteepWorld[float64](useStokes)
      for _ in 0 ..< 25:
        wOrig.step(1.0 / 60.0)
      var bytes: seq[byte] = @[]
      check saveWorldBytesInto(wOrig, bytes) == seOk
      check ssSteepWave in snapshotSubsystems(bytes)
      var wRestored = initWorld[float64]()
      check restoreWorldBytes(wRestored, bytes) == seOk
      if useStokes:
        check cast[uint64](wRestored.marineSystem.steep.stokes5.co.a11) ==
              cast[uint64](wOrig.marineSystem.steep.stokes5.co.a11)
        check cast[uint64](wRestored.marineSystem.steep.stokes5.co.b55) ==
              cast[uint64](wOrig.marineSystem.steep.stokes5.co.b55)
        check cast[uint64](wRestored.marineSystem.steep.stokes5.bernoulliR) ==
              cast[uint64](wOrig.marineSystem.steep.stokes5.bernoulliR)
      else:
        check cast[uint64](wRestored.marineSystem.steep.gerstner.yBar) ==
              cast[uint64](wOrig.marineSystem.steep.gerstner.yBar)
      check worldStateHash(wRestored) == worldStateHash(wOrig)
      for _ in 0 ..< 200:
        wOrig.step(1.0 / 60.0)
        wRestored.step(1.0 / 60.0)
      check worldStateHash(wRestored) == worldStateHash(wOrig)

      # f32 smoke + snapshot round-trip
      var w32 = makeSteepWorld[float32](useStokes)
      for _ in 0 ..< 20:
        w32.step(1.0'f32 / 60.0'f32)
      var bytes32: seq[byte] = @[]
      check saveWorldBytesInto(w32, bytes32) == seOk
      var w32R = initWorld[float32]()
      check restoreWorldBytes(w32R, bytes32) == seOk
      check worldStateHash(w32R) == worldStateHash(w32)

    # Snapshot without WAVE chunk (MARN only) restores with swNone
    var wNoSteep = initWorld[float64]()
    wNoSteep.marineSystem = initMarineSystem[float64]()
    let bh0 = wNoSteep.createBody(defaultBodyDef[float64](
      sphereShape(0.5), btDynamic, pos = vec3(0.0, 0.0, 0.0), rot = identityQuat[float64](), mass = 200.0
    ))
    discard wNoSteep.marineSystem.attachMarineBody(bh0, hullPartFromShape(sphereShape(0.5)))
    var bytesNoSteep: seq[byte] = @[]
    check saveWorldBytesInto(wNoSteep, bytesNoSteep) == seOk
    check ssMarine in snapshotSubsystems(bytesNoSteep)
    check ssSteepWave notin snapshotSubsystems(bytesNoSteep)
    var wTarget = makeSteepWorld[float64](true)
    check wTarget.marineSystem.steep.kind == swStokes5
    check restoreWorldBytes(wTarget, bytesNoSteep) == seOk
    check wTarget.marineSystem.steep.kind == swNone

suite "Slice 60 — S60-9: Adversarial Sweep (No NaN/Inf, Bounds, Air, Deep, Cusp)":
  test "eps, kd, unnormalized/(0,0) dirs, H=0, T=1e4, out-of-range, air, deep, cusp-adjacent":
    var w = initWorld[float64]()
    w.marineSystem = initMarineSystem[float64](waterY = 0.0, rho = 1025.0, g = 9.81, depth = 50.0)

    # Unnormalized and (0, 0) directions
    w.setStokes5Wave(height = 2.0, period = 7.0, dir = vec3(3.0, 0.0, 4.0))
    check abs(w.marineSystem.steep.dirX - 0.6) < 1e-12
    check abs(w.marineSystem.steep.dirZ - 0.8) < 1e-12
    w.setStokes5Wave(height = 2.0, period = 7.0, dir = vec3(0.0, 0.0, 0.0))
    check w.marineSystem.steep.dirX == 1.0 and w.marineSystem.steep.dirZ == 0.0

    # H = 0 degenerate flat water
    w.setStokes5Wave(height = 0.0, period = 7.0)
    let k0 = evalSeaKinematics(w.marineSystem, marVec3(10.0, -5.0, 3.0), 1.5)
    check k0.eta == 0.0 and marNorm(k0.vel) == 0.0 and k0.pDyn == 0.0

    # T up to 1e4 s (very long period, deep water)
    w.marineSystem.env.depth = 1e9
    w.setStokes5Wave(height = 1.0, period = 1e4)
    let kLong = evalSeaKinematics(w.marineSystem, marVec3(0.0, -10.0, 0.0), 100.0)
    check isFiniteVal(kLong.eta) and isFiniteMarVec(kLong.vel) and isFiniteVal(kLong.pDyn)

    # Out-of-range raises without allowOutOfRange, succeeds & stays finite with allowOutOfRange
    w.marineSystem.env.depth = 50.0
    expect(ValueError):
      w.setStokes5Wave(height = 30.0, period = 6.0, allowOutOfRange = false)
    w.setStokes5Wave(height = 30.0, period = 6.0, allowOutOfRange = true)
    let kOor = evalSeaKinematics(w.marineSystem, marVec3(5.0, -10.0, 0.0), 0.5)
    check isFiniteVal(kOor.eta) and isFiniteMarVec(kOor.vel) and isFiniteVal(kOor.pDyn)

    expect(ValueError):
      w.setGerstnerWave(height = 30.0, period = 6.0, allowOutOfRange = false)
    w.setGerstnerWave(height = 30.0, period = 6.0, allowOutOfRange = true)
    let kOorG = evalSeaKinematics(w.marineSystem, marVec3(5.0, -10.0, 0.0), 0.5)
    check isFiniteVal(kOorG.eta) and isFiniteMarVec(kOorG.vel) and isFiniteVal(kOorG.pDyn)

    # Non-finite input ALWAYS raises even with allowOutOfRange = true
    expect(ValueError):
      w.setStokes5Wave(height = NaN, period = 6.0, allowOutOfRange = true)
    expect(ValueError):
      w.setGerstnerWave(height = Inf, period = 6.0, allowOutOfRange = true)

    # Sweep kd in [0.5, 30] and eps in [0.001, 0.95*limit]
    for kd in [0.5, 1.0, 3.0, 10.0, 30.0]:
      let L = 100.0
      let d = kd * L / (2.0 * PI)
      let lim = 0.142 * tanh(kd) * PI # eps limit = k*H/2 = pi * H/L
      for frac in [0.001 / max(lim, 0.01), 0.5, 0.95]:
        let eps = max(0.001, min(0.95 * lim, frac * lim))
        let H = 2.0 * eps / (2.0 * PI / L)
        let s5 = initStokes5FromLength[float64](H, d, L)
        w.marineSystem.env.depth = d
        w.setStokes5Wave(height = H, period = s5.period, allowOutOfRange = (kd < 0.65))
        # Air point far above crest -> velocity 0
        let kAir = evalSeaKinematics(w.marineSystem, marVec3(0.0, 50.0, 0.0), 0.0)
        check marNorm(kAir.vel) == 0.0 and marNorm(kAir.accel) == 0.0 and kAir.pDyn == 0.0
        # Deep point -> finite & decayed
        let kDeep = evalSeaKinematics(w.marineSystem, marVec3(0.0, -d * 0.95, 0.0), 0.0)
        check isFiniteMarVec(kDeep.vel) and isFiniteMarVec(kDeep.accel) and isFiniteVal(kDeep.pDyn)

    # Gerstner cusp-adjacent crest (k*rs = 0.99)
    let perG = 8.0
    let kG = (2.0 * PI / perG)^2 / 9.81
    let hCusp = 2.0 * 0.99 / kG
    w.setGerstnerWave(height = hCusp, period = perG)
    let surfCusp = evalSeaSurface(w.marineSystem, 0.0, 0.0, 0.0)
    let kAtCrest = evalSeaKinematics(w.marineSystem, marVec3(0.0, surfCusp.eta, 0.0), 0.0)
    let kAboveCrest = evalSeaKinematics(w.marineSystem, marVec3(0.0, surfCusp.eta + 10.0, 0.0), 0.0)
    check isFiniteVal(surfCusp.eta) and isFiniteMarVec(kAtCrest.vel) and isFiniteVal(kAtCrest.pDyn)
    check marNorm(kAboveCrest.vel) == 0.0 and kAboveCrest.pDyn == 0.0
