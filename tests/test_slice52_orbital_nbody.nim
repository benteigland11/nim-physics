## Build Slice 52: 3D Orbital Mechanics, N-Body Gravitation & Spacecraft Astrodynamics
##
## Covers all 8 frozen gates (S52-1 .. S52-8) across float64 and float32,
## end-to-end PhysicsWorld[T].step() coupling, adversarial sweeps, bit-exact
## S == T1 == T4 == T8 determinism, and zero steady-state allocations.

import std/[unittest, math]
import nim_physics

when defined(nimAllocStats):
  template checkZeroAllocs(body: untyped) =
    let s0 = getAllocStats()
    body
    let s1 = getAllocStats()
    check (s1 - s0) == AllocStats()
else:
  template checkZeroAllocs(body: untyped) =
    body

proc isFiniteVec[T: SomeFloat](v: OrbVec3[T]): bool =
  classify(v.x) notin {fcNan, fcInf, fcNegInf} and
  classify(v.y) notin {fcNan, fcInf, fcNegInf} and
  classify(v.z) notin {fcNan, fcInf, fcNegInf}

proc makePlummerCluster[T: SomeFloat](n: int): tuple[pos: seq[OrbVec3[T]], mass: seq[T]] =
  var seed = 0x9E3779B97F4A7C15'u64
  proc nextU(): float64 =
    seed = seed * 6364136223846793005'u64 + 1442695040888963407'u64
    float64((seed shr 11) and 0x1FFFFFFFFFFFFF'u64) / float64(1'u64 shl 53)

  result.pos = newSeq[OrbVec3[T]](n)
  result.mass = newSeq[T](n)
  let mEach = T(1.0 / float64(n))
  for i in 0 ..< n:
    let u = max(1e-4, min(0.9999, nextU()))
    let rad = 1.0 / sqrt(pow(u, -2.0 / 3.0) - 1.0)
    let clampedRad = min(rad, 8.0)
    let cosTh = 2.0 * nextU() - 1.0
    let sinTh = sqrt(max(0.0, 1.0 - cosTh * cosTh))
    let phi = 2.0 * PI * nextU()
    result.pos[i] = orbVec3(
      T(clampedRad * sinTh * cos(phi)),
      T(clampedRad * sinTh * sin(phi)),
      T(clampedRad * cosTh)
    )
    result.mass[i] = mEach

# =============================================================================
# S52-1: Universal Kepler Adversarial Sweep & Elements Round-Trip
# =============================================================================

suite "Slice 52 — S52-1: Universal Kepler Adversarial Sweep & Elements Round-Trip":
  test "13 eccentricities x 4 dt + 10,000-orbit period reduction (f64 & f32)":
    template runSweep(T: typedesc; eTol, hTol, pTol: T) =
      let mu = T(1.0)
      const Eccs = [
        0.0, 0.1, 0.5, 0.9, 0.99, 0.999, 0.9999,
        1.0, 1.0001, 1.01, 1.5, 2.5, 5.0
      ]
      const Dts = [0.001, 0.1, 1.5, 10.0]
      var nans = 0
      var maxDE = T(0)
      var maxDH = T(0)
      for eVal in Eccs:
        let e = T(eVal)
        let rp = if eVal == 0.999: T(1e-3) else: T(1.0)
        let v0Mag = sqrt(mu * (T(1) + e) / rp)
        let r0 = orbVec3(rp, T(0), T(0))
        let v0 = orbVec3(T(0), v0Mag, T(0))
        let e0 = T(0.5) * orbNormSq(v0) - mu / orbNorm(r0)
        let h0 = orbCross(r0, v0)
        let eScale = max(T(1), abs(e0))
        let hScale = max(T(1), orbNorm(h0))
        for dtVal in Dts:
          let res = keplerPropagate(r0, v0, mu, T(dtVal))
          if not isFiniteVec(res.r) or not isFiniteVec(res.v):
            inc nans
            continue
          check res.converged
          let e1 = T(0.5) * orbNormSq(res.v) - mu / orbNorm(res.r)
          let h1 = orbCross(res.r, res.v)
          maxDE = max(maxDE, abs(e1 - e0) / eScale)
          maxDH = max(maxDH, orbNorm(h1 - h0) / hScale)
      check nans == 0
      check maxDE < eTol
      check maxDH < hTol

      # 10,000-orbit period reduction check
      let eEll = T(0.6)
      let rpEll = T(1.0)
      let aEll = rpEll / (T(1) - eEll)
      let period = T(2.0 * PI) * sqrt(aEll * aEll * aEll / mu)
      let r0 = orbVec3(rpEll, T(0), T(0))
      let v0 = orbVec3(T(0), sqrt(mu * (T(1) + eEll) / rpEll), T(0))
      let res10k = keplerPropagate(r0, v0, mu, T(10000.0) * period)
      check res10k.converged
      check orbNorm(res10k.r - r0) < pTol

    runSweep(float64, 1e-11, 1e-11, 1e-9)
    runSweep(float32, 5e-4'f32, 5e-4'f32, 1e-1'f32)

  test "6-regime Classical Orbital Elements <-> Cartesian round-trip (f64 & f32)":
    template runElements(T: typedesc; tol: T) =
      let mu = T(398600.4418)
      let cases = [
        # 1. General inclined elliptic
        (orbVec3(T(6524.834), T(6862.875), T(6448.296)), orbVec3(T(4.901327), T(5.533756), T(-1.976341))),
        # 2. Equatorial elliptic
        (orbVec3(T(7000.0), T(0.0), T(0.0)), orbVec3(T(0.0), T(9.2), T(0.0))),
        # 3. Circular inclined
        (orbVec3(T(7000.0), T(0.0), T(0.0)), orbVec3(T(0.0), T(5.335), T(5.335))),
        # 4. Circular equatorial
        (orbVec3(T(7000.0), T(0.0), T(0.0)), orbVec3(T(0.0), sqrt(mu / T(7000.0)), T(0.0))),
        # 5. Hyperbolic inclined
        (orbVec3(T(7000.0), T(0.0), T(0.0)), orbVec3(T(0.0), T(10.0), T(8.0))),
        # 6. Retrograde elliptic
        (orbVec3(T(8000.0), T(1000.0), T(0.0)), orbVec3(T(-1.0), T(-7.5), T(2.0)))
      ]
      for (r0, v0) in cases:
        let el = cartesianToElements(r0, v0, mu)
        let (r1, v1) = elementsToCartesian(el, mu)
        check orbNorm(r1 - r0) / orbNorm(r0) < tol
        check orbNorm(v1 - v0) / orbNorm(v0) < tol

    runElements(float64, 1e-13)
    runElements(float32, 1e-5'f32)

# =============================================================================
# S52-2: Izzo (2015) Lambert Adversarial Sweep
# =============================================================================

suite "Slice 52 — S52-2: Izzo (2015) Lambert Adversarial Sweep":
  test "60 single-rev transfers (incl. 180 deg) + 4 multi-rev branches (f64 & f32)":
    template runLambert(T: typedesc; tol: T) =
      let mu = T(398600.4418)
      const AnglesDeg = [5.0, 30.0, 75.0, 120.0, 179.0, 180.0, 181.0, 240.0, 300.0, 355.0]
      const Tofs = [1200.0, 4500.0, 14000.0]
      var validCount = 0
      var nans = 0
      var maxRelErr = T(0)

      for angDeg in AnglesDeg:
        let rad = T(angDeg * PI / 180.0)
        let r1 = orbVec3(T(7000.0), T(0.0), T(0.0))
        let z2 = if angDeg == 180.0: T(0.0) else: T(500.0) * sin(rad)
        let r2 = orbVec3(T(8500.0) * cos(rad), T(8500.0) * sin(rad), z2)
        for pro in [true, false]:
          for tofVal in Tofs:
            let tof = T(tofVal)
            let sol = solveLambertIzzo(r1, r2, tof, mu, prograde = pro)
            if sol.valid and isFiniteVec(sol.v1) and isFiniteVec(sol.v2):
              inc validCount
              let prop = keplerPropagate(r1, sol.v1, mu, tof)
              let relErr = orbNorm(prop.r - r2) / orbNorm(r2)
              maxRelErr = max(maxRelErr, relErr)
            else:
              inc nans
      check validCount == 60
      check nans == 0
      check maxRelErr < tol

      # 4 multi-rev cases: M = 1, 2 x left/right branches
      let r1M = orbVec3(T(7000.0), T(0.0), T(0.0))
      let r2M = orbVec3(T(-6500.0), T(4200.0), T(400.0))
      var mrValid = 0
      for mRev in [1, 2]:
        let tofM = T(if mRev == 1: 15000.0 else: 28000.0)
        for lb in [true, false]:
          let sol = solveLambertIzzo(r1M, r2M, tofM, mu, prograde = true, multiRev = mRev, leftBranch = lb)
          if sol.valid and isFiniteVec(sol.v1) and isFiniteVec(sol.v2):
            inc mrValid
            let prop = keplerPropagate(r1M, sol.v1, mu, tofM)
            check orbNorm(prop.r - r2M) / orbNorm(r2M) < tol
      check mrValid == 4

    runLambert(float64, 1e-10)
    runLambert(float32, 5e-4'f32)

# =============================================================================
# S52-3: Symplectic N-Body Integrators
# =============================================================================

suite "Slice 52 — S52-3: Symplectic N-Body Integrators":
  test "Sun-Jupiter-Saturn 100 yr (WHFast vs Verlet vs Yoshida4) & zero allocs":
    # Units: AU, yr, solar masses; G = 4*pi^2
    let gConst = 4.0 * PI * PI
    let mass = @[1.0, 9.547919e-4, 2.858860e-4]
    let posInit = @[
      orbVec3(0.0, 0.0, 0.0),
      orbVec3(5.203363, 0.0, 0.0),
      orbVec3(9.537070, 0.0, 0.0)
    ]
    let velInit = @[
      orbVec3(0.0, 0.0, 0.0),
      orbVec3(0.0, sqrt(gConst * (1.0 + mass[1]) / 5.203363), 0.0),
      orbVec3(0.0, sqrt(gConst * (1.0 + mass[2]) / 9.537070), 0.0)
    ]
    let h = 0.05
    let steps = 2000  # 100 yr

    var pWH = posInit; var vWH = velInit; var wsWH: NBodyWorkspace[float64]
    ensureNBodyWorkspace(wsWH, 3)
    let e0 = totalNBodyEnergyAndL(pWH, vWH, mass, gConst, 0.0)
    # Warmup 1 step then measure zero allocs
    stepWisdomHolman(pWH, vWH, mass, gConst, h, wsWH)
    checkZeroAllocs:
      for _ in 1 ..< steps:
        stepWisdomHolman(pWH, vWH, mass, gConst, h, wsWH)
    let eWH = totalNBodyEnergyAndL(pWH, vWH, mass, gConst, 0.0)
    let dEWH = abs((eWH.energy - e0.energy) / e0.energy)
    let dLWH = orbNorm(eWH.angMom - e0.angMom)

    var pV = posInit; var vV = velInit; var wsV: NBodyWorkspace[float64]
    for _ in 0 ..< steps:
      stepVerletNBody(pV, vV, mass, gConst, 0.0, h, wsV)
    let eV = totalNBodyEnergyAndL(pV, vV, mass, gConst, 0.0)
    let dEV = abs((eV.energy - e0.energy) / e0.energy)

    check dEWH < 1e-8
    check dLWH < 1e-12
    check dEV / max(dEWH, 1e-16) > 100.0

    # float32 bounded Verlet & Yoshida4
    let g32 = float32(4.0 * PI * PI)
    let m32 = @[1.0'f32, 9.547919e-4'f32, 2.858860e-4'f32]
    var p32V = @[orbVec3(0.0'f32, 0.0'f32, 0.0'f32), orbVec3(5.203363'f32, 0.0'f32, 0.0'f32), orbVec3(9.537070'f32, 0.0'f32, 0.0'f32)]
    var v32V = @[orbVec3(0.0'f32, 0.0'f32, 0.0'f32), orbVec3(0.0'f32, sqrt(g32 * (1.0'f32 + m32[1]) / 5.203363'f32), 0.0'f32), orbVec3(0.0'f32, sqrt(g32 * (1.0'f32 + m32[2]) / 9.537070'f32), 0.0'f32)]
    var p32Y = p32V; var v32Y = v32V
    var ws32: NBodyWorkspace[float32]
    let e032 = totalNBodyEnergyAndL(p32V, v32V, m32, g32, 0.0'f32)
    for _ in 0 ..< 400:
      stepVerletNBody(p32V, v32V, m32, g32, 0.0'f32, 0.05'f32, ws32)
      stepYoshida4NBody(p32Y, v32Y, m32, g32, 0.0'f32, 0.05'f32, ws32)
    let eV32 = totalNBodyEnergyAndL(p32V, v32V, m32, g32, 0.0'f32)
    let eY32 = totalNBodyEnergyAndL(p32Y, v32Y, m32, g32, 0.0'f32)
    check abs((eV32.energy - e032.energy) / e032.energy) < 1e-4'f32
    check abs((eY32.energy - e032.energy) / e032.energy) < 1e-4'f32

  test "Lagrange L4 Trojan 100-orbit tadpole libration & 3-body Figure-8 choreography":
    # L4 Trojan in Sun-Jupiter system (100 Jupiter orbits)
    let gConst = 1.0
    let mSun = 1.0
    let mJup = 1e-3
    let mTroj = 1e-12
    let rJ = 1.0
    let vJ = sqrt(gConst * (mSun + mJup) / rJ)
    let ang = 62.0 * PI / 180.0  # +2 deg perturbation from L4 (60 deg)
    var pos = @[
      orbVec3(0.0, 0.0, 0.0),
      orbVec3(rJ, 0.0, 0.0),
      orbVec3(rJ * cos(ang), rJ * sin(ang), 0.0)
    ]
    var vel = @[
      orbVec3(0.0, 0.0, 0.0),
      orbVec3(0.0, vJ, 0.0),
      orbVec3(-vJ * sin(ang), vJ * cos(ang), 0.0)
    ]
    let mass = @[mSun, mJup, mTroj]
    var ws: NBodyWorkspace[float64]
    let period = 2.0 * PI
    let dt = period / 100.0
    var minSep = 180.0
    var maxSep = 0.0
    for _ in 0 ..< 10000:  # 100 orbits
      stepWisdomHolman(pos, vel, mass, gConst, dt, ws)
      let rJRel = pos[1] - pos[0]
      let rTRel = pos[2] - pos[0]
      let c = clamp(orbDot(rJRel, rTRel) / (orbNorm(rJRel) * orbNorm(rTRel)), -1.0, 1.0)
      let sepDeg = arccos(c) * 180.0 / PI
      minSep = min(minSep, sepDeg)
      maxSep = max(maxSep, sepDeg)
    check minSep > 57.0 and maxSep < 63.0

    # Chenciner & Montgomery (2000) 3-body Figure-8 choreography (f64 & f32)
    template runFig8(T: typedesc; eTol, lTol: T) =
      var p = @[
        orbVec3(T(0.97000436), T(-0.24308753), T(0.0)),
        orbVec3(T(-0.97000436), T(0.24308753), T(0.0)),
        orbVec3(T(0.0), T(0.0), T(0.0))
      ]
      var v = @[
        orbVec3(T(0.4662036850), T(0.4323657300), T(0.0)),
        orbVec3(T(0.4662036850), T(0.4323657300), T(0.0)),
        orbVec3(T(-0.93240737), T(-0.86473146), T(0.0))
      ]
      let m = @[T(1.0), T(1.0), T(1.0)]
      var ws8: NBodyWorkspace[T]
      let eInit = totalNBodyEnergyAndL(p, v, m, T(1.0), T(0.0))
      let nSteps = 2000
      let h8 = T(6.32591398) / T(nSteps)
      for _ in 0 ..< nSteps:
        stepYoshida4NBody(p, v, m, T(1.0), T(0.0), h8, ws8)
      let eEnd = totalNBodyEnergyAndL(p, v, m, T(1.0), T(0.0))
      check abs((eEnd.energy - eInit.energy) / eInit.energy) < eTol
      check orbNorm(eEnd.angMom - eInit.angMom) < lTol
      check orbNorm(eEnd.linMom - eInit.linMom) < lTol

    runFig8(float64, 1e-9, 1e-13)
    runFig8(float32, 1e-4'f32, 1e-5'f32)

# =============================================================================
# S52-4: 3D Barnes-Hut Octree Quadrupole Sweep
# =============================================================================

suite "Slice 52 — S52-4: 3D Barnes-Hut Octree Quadrupole Sweep":
  test "Plummer N=500 theta sweep, quadrupole > 2.5x gain, coincident guard & zero allocs (f64 & f32)":
    template runBH(T: typedesc) =
      let (pts, ms) = makePlummerCluster[T](500)
      let eps = T(0.1)
      var aDirect: seq[OrbVec3[T]]
      computeDirectGravityAccel(pts, ms, T(1.0), eps, aDirect)

      var tree = initBarnesHutTree[T](16'i32, 28'i32)
      var aMono, aQuad: seq[OrbVec3[T]]
      # Warmup build/eval
      tree.buildBarnesHut(pts, ms)
      evalBarnesHutAccel(tree, pts, ms, T(1.0), T(0.5), eps, false, aMono)
      evalBarnesHutAccel(tree, pts, ms, T(1.0), T(0.5), eps, true, aQuad)

      var denom = T(0)
      for i in 0 ..< pts.len:
        denom += orbNormSq(aDirect[i])

      var rmsMono5 = T(0)
      var rmsQuad5 = T(0)
      for thVal in [0.3, 0.5, 0.7]:
        let th = T(thVal)
        checkZeroAllocs:
          tree.buildBarnesHut(pts, ms)
          evalBarnesHutAccel(tree, pts, ms, T(1.0), th, eps, false, aMono)
          evalBarnesHutAccel(tree, pts, ms, T(1.0), th, eps, true, aQuad)
        var numM = T(0)
        var numQ = T(0)
        for i in 0 ..< pts.len:
          numM += orbNormSq(aMono[i] - aDirect[i])
          numQ += orbNormSq(aQuad[i] - aDirect[i])
        let rmsM = sqrt(numM / denom)
        let rmsQ = sqrt(numQ / denom)
        check rmsQ < rmsM
        if thVal == 0.5:
          rmsMono5 = rmsM
          rmsQuad5 = rmsQ

      check rmsQuad5 < T(5e-4)
      check rmsMono5 / rmsQuad5 > T(2.5)

      # Coincident-particle depth-cap guard (32 identical particles + 4 distant)
      var cPts: seq[OrbVec3[T]] = @[]
      var cMs: seq[T] = @[]
      for _ in 0 ..< 32:
        cPts.add(orbVec3(T(1.0), T(2.0), T(-3.0)))
        cMs.add(T(0.5))
      for k in 0 ..< 4:
        cPts.add(orbVec3(T(10.0 + float64(k)), T(0.0), T(0.0)))
        cMs.add(T(1.0))
      var cTree = initBarnesHutTree[T](4'i32, 16'i32)
      cTree.buildBarnesHut(cPts, cMs)
      var cDir, cBh: seq[OrbVec3[T]]
      computeDirectGravityAccel(cPts, cMs, T(1.0), T(0.2), cDir)
      evalBarnesHutAccel(cTree, cPts, cMs, T(1.0), T(0.5), T(0.2), true, cBh)
      for i in 0 ..< cPts.len:
        check isFiniteVec(cBh[i])
        check orbNorm(cBh[i] - cDir[i]) < (when T is float32: T(1e-4) else: T(1e-12))

    runBH(float64)
    runBH(float32)

# =============================================================================
# S52-5: Zonal Harmonics (J2 / J3 / J4)
# =============================================================================

suite "Slice 52 — S52-5: Zonal Harmonics (J2/J3/J4)":
  test "-grad U == a FD check, Sun-sync LEO & 10-orbit Molniya critical inclination (f64 & f32)":
    template runZonal(T: typedesc; fdTol: T; fdH: T) =
      let mu = T(398600.4418)
      let rEq = T(6378.137)
      let j2 = T(1.08262668e-3)
      let j3 = T(-2.53265648e-6)
      let j4 = T(-1.61962159e-6)

      # 1. Finite-difference gradient check
      let rTest = orbVec3(T(4200.0), T(3100.0), T(4800.0))
      let aExact = zonalGravityAccel(rTest, mu, rEq, j2, j3, j4)
      let ax = -(zonalPotential(rTest + orbVec3(fdH, T(0), T(0)), mu, rEq, j2, j3, j4) -
                 zonalPotential(rTest - orbVec3(fdH, T(0), T(0)), mu, rEq, j2, j3, j4)) / (T(2) * fdH)
      let ay = -(zonalPotential(rTest + orbVec3(T(0), fdH, T(0)), mu, rEq, j2, j3, j4) -
                 zonalPotential(rTest - orbVec3(T(0), fdH, T(0)), mu, rEq, j2, j3, j4)) / (T(2) * fdH)
      let az = -(zonalPotential(rTest + orbVec3(T(0), T(0), fdH), mu, rEq, j2, j3, j4) -
                 zonalPotential(rTest - orbVec3(T(0), T(0), fdH), mu, rEq, j2, j3, j4)) / (T(2) * fdH)
      check orbNorm(aExact - orbVec3(ax, ay, az)) / orbNorm(aExact) < fdTol

      # Helper: Yoshida4 single-body zonal propagator
      proc stepZonalY4(r, v: var OrbVec3[T]; dt: T; j3v, j4v: T) =
        const
          cbrt2 = 1.2599210498948731647672
          w1 = 1.0 / (2.0 - cbrt2)
          w0 = -cbrt2 * w1
          c1 = 0.5 * w1
          c2 = 0.5 * (w0 + w1)
          d1 = w1
          d2 = w0
        r = r + v * (T(c1) * dt)
        v = v + zonalGravityAccel(r, mu, rEq, j2, j3v, j4v) * (T(d1) * dt)
        r = r + v * (T(c2) * dt)
        v = v + zonalGravityAccel(r, mu, rEq, j2, j3v, j4v) * (T(d2) * dt)
        r = r + v * (T(c2) * dt)
        v = v + zonalGravityAccel(r, mu, rEq, j2, j3v, j4v) * (T(d1) * dt)
        r = r + v * (T(c1) * dt)

      # 2. 15-orbit Sun-synchronous LEO (h = 600 km, i = 97.79 deg)
      let aLeo = rEq + T(600.0)
      let elLeo0 = OrbitalElements[T](
        a: aLeo, p: aLeo, e: T(0.001),
        inc: T(97.79 * PI / 180.0), raan: T(0.5), argp: T(0.0), nu: T(0.0)
      )
      var (rL, vL) = elementsToCartesian(elLeo0, mu)
      let tOrbLeo = T(2.0 * PI) * sqrt(aLeo * aLeo * aLeo / mu)
      let nOrbsLeo = 15
      let stepsPerOrb = 200
      let dtLeo = tOrbLeo / T(stepsPerOrb)
      for _ in 0 ..< nOrbsLeo * stepsPerOrb:
        stepZonalY4(rL, vL, dtLeo, T(0), T(0))
      let elLeo1 = cartesianToElements(rL, vL, mu)
      var dRaan = elLeo1.raan - elLeo0.raan
      if dRaan < T(-PI): dRaan += T(2.0 * PI)
      if dRaan > T(PI): dRaan -= T(2.0 * PI)
      let days = T(nOrbsLeo) * tOrbLeo / T(86400.0)
      let raanDegPerDay = (dRaan * T(180.0 / PI)) / days
      check abs(raanDegPerDay - T(0.9856)) / T(0.9856) < T(0.01)

      # 3. 10-orbit Molniya critical inclination (a = 26560 km, e = 0.74)
      proc measureMolniyaDArgp(incDeg: T): T =
        let aM = T(26560.0)
        let eM = T(0.74)
        let pM = aM * (T(1) - eM * eM)
        let el0 = OrbitalElements[T](
          a: aM, p: pM, e: eM,
          inc: T(incDeg * PI / 180.0), raan: T(0.0), argp: T(1.5), nu: T(0.0)
        )
        var (rM, vM) = elementsToCartesian(el0, mu)
        let tOrbM = T(2.0 * PI) * sqrt(aM * aM * aM / mu)
        let nOrbsM = 10
        let spOrbM = 400
        let dtM = tOrbM / T(spOrbM)
        for _ in 0 ..< nOrbsM * spOrbM:
          stepZonalY4(rM, vM, dtM, T(0), T(0))
        let el1 = cartesianToElements(rM, vM, mu)
        var dW = el1.argp - el0.argp
        if dW < T(-PI): dW += T(2.0 * PI)
        if dW > T(PI): dW -= T(2.0 * PI)
        (dW * T(180.0 / PI)) / T(nOrbsM)

      let dw45 = measureMolniyaDArgp(T(45.0))
      let dwCrit = measureMolniyaDArgp(T(63.4349488))
      let dw75 = measureMolniyaDArgp(T(75.0))
      check dw45 > T(0.08)
      check abs(dwCrit) < T(0.005)
      check dw75 < T(-0.03)

    block:
      runZonal(float64, 1e-7, 1e-4)
    block:
      runZonal(float32, 5e-3'f32, 1e-1'f32)

# =============================================================================
# S52-6: Clohessy-Wiltshire LVLH 2-Impulse Rendezvous
# =============================================================================

suite "Slice 52 — S52-6: Clohessy-Wiltshire LVLH 2-Impulse Rendezvous":
  test "Quarter-orbit rendezvous linear residual, nonlinear Kepler miss & singularity guard (f64 & f32)":
    template runCW(T: typedesc; linTol, nlRelTol: T) =
      let mu = T(398600.4418)
      let r0Orb = T(7000.0)
      let n = sqrt(mu / (r0Orb * r0Orb * r0Orb))
      let tof = T(0.5 * PI) / n  # T / 4

      let dr0 = orbVec3(T(0.5), T(-1.2), T(0.3))
      let dv0 = orbVec3(T(0.0002), T(-0.0003), T(0.0001))
      let cw = solveClohessyWiltshireRendezvous(dr0, dv0, n, tof)
      check cw.valid

      let (rfLin, vfLin) = propagateClohessyWiltshire(dr0, dv0 + cw.dv1, n, tof)
      check orbNorm(rfLin) < linTol
      check orbNorm(vfLin + cw.dv2) < linTol

      # Nonlinear Kepler comparison
      let rTgt0 = orbVec3(r0Orb, T(0), T(0))
      let vTgt0 = orbVec3(T(0), n * r0Orb, T(0))
      let vChaser0 = vTgt0 + dv0 + cw.dv1 + orbCross(orbVec3(T(0), T(0), n), dr0)
      let rChaser0 = rTgt0 + dr0
      let tgtEnd = keplerPropagate(rTgt0, vTgt0, mu, tof)
      let chaserEnd = keplerPropagate(rChaser0, vChaser0, mu, tof)
      let nlMiss = orbNorm(chaserEnd.r - tgtEnd.r)
      check nlMiss / orbNorm(dr0) < nlRelTol

      # Singularity guard at n * tof == pi
      let cwSing = solveClohessyWiltshireRendezvous(dr0, dv0, n, T(PI) / n)
      check not cwSing.valid

    runCW(float64, 1e-12, 1e-3)
    runCW(float32, 1e-5'f32, 5e-3'f32)

# =============================================================================
# S52-7: End-to-End PhysicsWorld[T].step() Spacecraft & Mutual N-Body Coupling
# =============================================================================

suite "Slice 52 — S52-7: End-to-End PhysicsWorld[T].step() Coupling":
  test "1. 6-DoF rigid satellite gravity-gradient pitch libration frequency within 2% (f64 & f32)":
    template runGG(T: typedesc) =
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      cfg.substeps = 1
      var sc = defaultSleepConfig[T]()
      sc.timeBeforeSleep = T(1e9)
      var w = initWorld[T](cfg, sc)

      let mu = T(100000.0)
      let rOrb = T(100.0)
      let nMean = sqrt(mu / (rOrb * rOrb * rOrb))
      w.orbitalSystem.addCentralBody(mu = mu)

      # Elongated box: smallest inertia along local X (nadir), medium along Y, largest along Z
      let halfExt = vec3(T(4.0), T(1.5), T(0.5))
      var bdef = defaultBodyDef[T](
        boxShape(halfExt), btDynamic,
        pos = vec3(rOrb, T(0), T(0)),
        rot = quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(0.05)),
        mass = T(12.0)
      )
      bdef.linVel = vec3(T(0), nMean * rOrb, T(0))
      bdef.angVel = vec3(T(0), T(0), nMean)
      bdef.linDamping = T(0)
      bdef.angDamping = T(0)
      let satH = w.createBody(bdef)
      w.orbitalSystem.addSpacecraft(satH, enableGravityGradient = true)

      let idx = int(w.arena.denseIndex(satH))
      let invIB = w.arena.sims[idx].invInertiaBody
      let i1 = T(1) / invIB.x
      let i2 = T(1) / invIB.y
      let i3 = T(1) / invIB.z
      let omegaAnalytical = nMean * sqrt(T(3) * (i2 - i1) / i3)

      let dt = T(0.05)
      var prevPitch = T(0.05)
      var crossings: seq[T] = @[]
      for stepIdx in 1 .. 30000:
        w.step(dt)
        let pos = w.bodyPos(satH)
        let rot = w.bodyRot(satH)
        let rHat = pos * (T(1) / length(pos))
        let xBody = rotate(rot, vec3(T(1), T(0), T(0)))
        let pitch = arctan2(rHat.x * xBody.y - rHat.y * xBody.x, rHat.x * xBody.x + rHat.y * xBody.y)
        if prevPitch < T(0) and pitch >= T(0):
          let frac = -prevPitch / (pitch - prevPitch)
          crossings.add((T(stepIdx - 1) + frac) * dt)
          if crossings.len >= 4:
            break
        prevPitch = pitch

      check crossings.len >= 3
      let periodMeas = (crossings[^1] - crossings[0]) / T(crossings.len - 1)
      let omegaMeas = T(2.0 * PI) / periodMeas
      check abs(omegaMeas - omegaAnalytical) / omegaAnalytical < T(0.02)

    runGG(float64)
    runGG(float32)

  test "2. Variable-mass Tsiolkovsky finite burn (non-integer burnT/h) & dual invMass sync (f64 & f32)":
    template runBurn(T: typedesc; tol: T) =
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      cfg.substeps = 1
      var sc = defaultSleepConfig[T]()
      sc.timeBeforeSleep = T(1e9)
      var w = initWorld[T](cfg, sc)

      let dryMass = T(1000.0)
      let propMass = T(3000.0)
      let m0 = dryMass + propMass
      let mdot = T(23.7)   # burnT = 3000 / 23.7 = 126.582278... s (non-integer multiple of dt=0.1)
      let ve = T(3139.2)
      var bdef = defaultBodyDef[T](
        sphereShape(T(1.0)), btDynamic,
        pos = zeroVec3[T](), rot = identityQuat[T](), mass = m0
      )
      bdef.linDamping = T(0)
      bdef.angDamping = T(0)
      let hBody = w.createBody(bdef)
      w.orbitalSystem.addSpacecraft(
        hBody,
        enableGravityGradient = false,
        thruster = OrbitalThruster[T](
          active: true,
          dirLocal: vec3(T(1), T(0), T(0)),
          dryMass: dryMass,
          propellantMass: propMass,
          mdot: mdot,
          exhaustVel: ve,
          scaleInertiaWithMass: true
        )
      )

      let dt = T(0.1)
      for _ in 0 ..< 1400:
        w.step(dt)

      let idx = int(w.arena.denseIndex(hBody))
      let expectedDv = ve * ln(m0 / dryMass)
      let actualDv = w.arena.states[idx].linVel.x
      check abs(actualDv - expectedDv) / expectedDv < tol
      check w.orbitalSystem.spacecraft[0].thruster.propellantMass == T(0)
      check not w.orbitalSystem.spacecraft[0].thruster.active
      check w.arena.states[idx].invMass == T(1) / dryMass
      check w.arena.sims[idx].invMass == T(1) / dryMass
      when T is float64:
        check w.bodyMass(hBody) == dryMass
      else:
        check abs(w.bodyMass(hBody) - dryMass) <= T(1e-3)

    runBurn(float64, 1e-12)
    runBurn(float32, 1e-4'f32)

  test "3. Co-rotating exponential atmospheric drag monotonically decays semimajor axis (f64 & f32)":
    template runDrag(T: typedesc) =
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      cfg.substeps = 2
      var sc = defaultSleepConfig[T]()
      sc.timeBeforeSleep = T(1e9)
      var w = initWorld[T](cfg, sc)

      let mu = T(100000.0)
      let rOrb = T(100.0)
      let vCirc = sqrt(mu / rOrb)
      w.orbitalSystem.addCentralBody(
        mu = mu,
        omegaVec = vec3(T(0), T(0), T(0.01)),
        atmoRefRadius = T(95.0),
        atmoRho0 = T(1e-3),
        atmoScaleHeight = T(10.0)
      )
      var bdef = defaultBodyDef[T](
        sphereShape(T(0.5)), btDynamic,
        pos = vec3(rOrb, T(0), T(0)), rot = identityQuat[T](), mass = T(10.0)
      )
      bdef.linVel = vec3(T(0), vCirc, T(0))
      bdef.linDamping = T(0)
      bdef.angDamping = T(0)
      let hSat = w.createBody(bdef)
      w.orbitalSystem.addSpacecraft(hSat, dragAreaCd = T(2.0))

      let el0 = cartesianToElements(toOrb(w.bodyPos(hSat)), toOrb(w.bodyLinVel(hSat)), mu)
      for _ in 0 ..< 200:
        w.step(T(0.05))
      let el1 = cartesianToElements(toOrb(w.bodyPos(hSat)), toOrb(w.bodyLinVel(hSat)), mu)
      check el1.a < el0.a

    runDrag(float64)
    runDrag(float32)

  test "4. Mutual N-body Figure-8 inside PhysicsWorld[T].step() (onbDirect & onbBarnesHut, f64 & f32)":
    template runWorldFig8(T: typedesc; mode: OrbitalNBodyMode; tol: T) =
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      cfg.substeps = 2
      var sc = defaultSleepConfig[T]()
      sc.timeBeforeSleep = T(1e9)
      var w = initWorld[T](cfg, sc)
      w.orbitalSystem.nbodyG = T(1.0)
      w.orbitalSystem.nbodyEps = T(0.0)
      w.orbitalSystem.nbodyMode = mode
      w.orbitalSystem.nbodyTheta = T(0.5)
      w.orbitalSystem.nbodyUseQuadrupole = true

      let initP = [
        vec3(T(0.97000436), T(-0.24308753), T(0.0)),
        vec3(T(-0.97000436), T(0.24308753), T(0.0)),
        vec3(T(0.0), T(0.0), T(0.0))
      ]
      let initV = [
        vec3(T(0.4662036850), T(0.4323657300), T(0.0)),
        vec3(T(0.4662036850), T(0.4323657300), T(0.0)),
        vec3(T(-0.93240737), T(-0.86473146), T(0.0))
      ]
      var handles: array[3, BodyHandle]
      for i in 0 ..< 3:
        var bdef = defaultBodyDef[T](
          sphereShape(T(0.05)), btDynamic,
          pos = initP[i], rot = identityQuat[T](), mass = T(1.0)
        )
        bdef.linVel = initV[i]
        bdef.linDamping = T(0)
        bdef.angDamping = T(0)
        handles[i] = w.createBody(bdef)
        w.orbitalSystem.addNBodyMember(handles[i])

      proc snapMom(w: PhysicsWorld[T]): tuple[p, l: Vec3[T]] =
        var pTot = zeroVec3[T]()
        var lTot = zeroVec3[T]()
        for h in handles:
          let pos = w.bodyPos(h)
          let vel = w.bodyLinVel(h)
          pTot = pTot + vel
          lTot = lTot + cross(pos, vel)
        (pTot, lTot)

      let m0 = snapMom(w)
      # Warmup 2 steps then verify zero allocs
      for _ in 0 ..< 2:
        w.step(T(0.005))
      checkZeroAllocs:
        for _ in 0 ..< 400:
          w.step(T(0.005))
      let m1 = snapMom(w)
      check length(m1.p - m0.p) < tol
      check length(m1.l - m0.l) < tol

    block:
      runWorldFig8(float64, onbDirect, 1e-13)
    block:
      runWorldFig8(float64, onbBarnesHut, 1e-13)
    block:
      runWorldFig8(float32, onbDirect, 1e-5'f32)
    block:
      runWorldFig8(float32, onbBarnesHut, 1e-5'f32)

# =============================================================================
# S52-8: Bit-Exact Determinism S == T1 == T4 == T8 & Zero Steady-State Allocs
# =============================================================================

suite "Slice 52 — S52-8: Determinism S == T1 == T4 == T8 & Zero Steady-State Allocs":
  test "Active orbital world bit-exact parity across serial & 1/4/8 threads (f64 & f32)":
    template runDet(T: typedesc) =
      proc buildOrbitalWorld(): PhysicsWorld[T] =
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        cfg.substeps = 2
        var sc = defaultSleepConfig[T]()
        sc.timeBeforeSleep = T(1e9)
        result = initWorld[T](cfg, sc)
        result.orbitalSystem.addCentralBody(
          mu = T(398600.4418),
          poleAxis = vec3(T(0.0), T(0.1), T(0.9949874)),
          omegaVec = vec3(T(0.0), T(0.0), T(7.2921159e-5)),
          rEq = T(6378.137),
          j2 = T(1.08262668e-3),
          j3 = T(-2.53265648e-6),
          j4 = T(-1.61962159e-6),
          atmoRefRadius = T(6378.137),
          atmoRho0 = T(1.225e-11),
          atmoScaleHeight = T(60.0)
        )
        result.orbitalSystem.nbodyG = T(1e-3)
        result.orbitalSystem.nbodyEps = T(10.0)
        result.orbitalSystem.nbodyMode = onbBarnesHut
        result.orbitalSystem.nbodyTheta = T(0.5)
        result.orbitalSystem.nbodyUseQuadrupole = true

        for k in 0 ..< 8:
          let ang = T(float64(k) * 2.0 * PI / 8.0)
          let r = T(6900.0 + float64(k) * 80.0)
          let v = sqrt(T(398600.4418) / r)
          var bdef = defaultBodyDef[T](
            boxShape(vec3(T(2.0), T(1.0), T(0.5))), btDynamic,
            pos = vec3(r * cos(ang), r * sin(ang), T(float64(k - 4) * 50.0)),
            rot = quatFromAxisAngle(vec3(T(0), T(0), T(1)), ang + T(0.05)),
            mass = T(1200.0)
          )
          bdef.linVel = vec3(-v * sin(ang), v * cos(ang), T(0.2))
          bdef.linDamping = T(0)
          bdef.angDamping = T(0)
          let bh = result.createBody(bdef)
          result.orbitalSystem.addSpacecraft(
            bh,
            enableGravityGradient = true,
            dragAreaCd = T(2.5),
            thruster = OrbitalThruster[T](
              active: (k and 1) == 0,
              dirLocal: vec3(T(0), T(1), T(0)),
              dryMass: T(800.0),
              propellantMass: T(400.0),
              mdot: T(0.5),
              exhaustVel: T(3.0),
              scaleInertiaWithMass: true
            )
          )
          result.orbitalSystem.addNBodyMember(bh)

      let dt = T(1.0)
      var wS = buildOrbitalWorld()
      for _ in 0 ..< 5:
        wS.step(dt)
      checkZeroAllocs:
        for _ in 0 ..< 25:
          wS.step(dt)
      let hS = worldStateHash(wS)

      for tc in [1, 4, 8]:
        var wP = buildOrbitalWorld()
        var pool = initForkJoinPool(tc)
        for _ in 0 ..< 30:
          wP.stepParallel(dt, pool)
        pool.shutdown()
        let hP = worldStateHash(wP)
        check hP == hS

    block:
      runDet(float64)
    block:
      runDet(float32)
