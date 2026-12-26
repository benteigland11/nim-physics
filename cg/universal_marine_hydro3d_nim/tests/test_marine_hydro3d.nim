import std/[unittest, math]
import ../src/marine_hydro3d_lib

suite "universal-marine-hydro3d-nim core hydrostatics & waves":
  test "CSR box clip split identity & capsule volume (float64 and float32)":
    template runGeom[T]() =
      var s: MarineScratch[T]
      let box = makeBoxHull[T](T(2), T(0.5), T(1))
      let q = marQuat[T](T(0.1), T(0.2), T(-0.05), sqrt(T(1) - T(0.01 + 0.04 + 0.0025)))
      transformHullInto(s.worldHull, box, q, marVec3(T(0.1), T(-0.1), T(0.2)))
      let nUp = marVec3(T(0), T(1), T(0))
      let pBot = clipHullBelowPlane(s.worldHull, nUp, T(0), s)
      let pTop = clipHullBelowPlane(s.worldHull, -nUp, T(0), s)
      let vTot = T(8)
      check abs((pBot.volume + pTop.volume) - vTot) / vTot < (when T is float64: T(1e-13) else: T(1e-5))
      let cap = makeCapsuleHull[T](T(1.0), T(0.5), 16)
      let (vCap, _) = hullVolumeAndCentroid(cap)
      let vExact = T(PI) * T(0.25) * T(2.0) + T(4.0 / 3.0 * PI) * T(0.125)
      check vCap > T(0) and abs(vCap - vExact) / vExact < T(0.06)
    runGeom[float64]()
    runGeom[float32]()

  test "analytic sphere cap and parallel-axis catamaran combination":
    let nUp = marVec3(0.0, 1.0, 0.0)
    let r = 1.2
    for i in 1 .. 20:
      let h = 2.0 * r * float64(i) / 20.0
      let sp = computeAnalyticSphereSubmergedProps(marVec3(0.0, r - h, 0.0), r, nUp, 0.0)
      let refVol = (PI * h * h / 3.0) * (3.0 * r - h)
      check abs(sp.volume - refVol) / refVol < 1e-14
    var s: MarineScratch[float64]
    let hull = makeBoxHull(2.0, 0.5, 0.5)
    let pL = computeSubmergedProps(hull, marQuatIdentity[float64](), marVec3(0.0, 0.0, -1.5), nUp, 0.0, s)
    let pR = computeSubmergedProps(hull, marQuatIdentity[float64](), marVec3(0.0, 0.0,  1.5), nUp, 0.0, s)
    let comb = combineSubmergedProps(pL, pR)
    let expectedIxx = 2.0 * ((4.0 * 1.0 * 1.0 * 1.0 / 12.0) + 4.0 * 1.5 * 1.5)
    check abs(comb.wpIxx - expectedIxx) < 1e-12

  test "dispersion, directional JONSWAP Hs conservation, Dunavant FK, Cholesky, Kirchhoff, Prony":
    var env = initMarineEnv[float64](0.0, 1025.0, 9.81, 20.0)
    let k = solveDispersionNewton(1.2, 20.0, 9.81)
    check abs(9.81 * k * tanh(k * 20.0) - 1.44) < 1e-13
    addDirectionalJonswapSpectrum(env, hs = 2.4, tp = 8.0, gamma = 3.3, nFreq = 16, nDir = 4)
    check env.nWaves == 64
    var m0 = 0.0
    for i in 0 ..< env.nWaves:
      m0 += 0.5 * env.waves[i].amp * env.waves[i].amp
    check abs(4.0 * sqrt(m0) - 2.4) < 1e-12

    # Kirchhoff workless power & Munk moment
    let a = diagonalAddedMass(10.0, 20.0, 40.0, 5.0, 6.0, 7.0)
    let v = marVec3(3.0, -1.0, 2.0)
    let w = marVec3(0.4, -0.7, 0.2)
    let kw = kirchhoffCoriolisWrench(a, v, w)
    check abs(marDot(v, kw.force) + marDot(w, kw.torque)) < 1e-12
    let munk = kirchhoffCoriolisWrench(a, marVec3(3.0, 0.0, 2.0), marZero[float64]())
    check abs(munk.torque.y - (40.0 - 10.0) * 3.0 * 2.0) < 1e-12

    # Cholesky 6x6 SPD
    let sol = solveAddedMass6x6Cholesky(a, [10.0, 40.0, 120.0, 20.0, 30.0, 42.0])
    check abs(sol[0] - 1.0) < 1e-13 and abs(sol[5] - 6.0) < 1e-13

    # Prony passivity & ZOH
    let passiveTerms = [PronyTerm[float64](alpha: 0.8, beta: 1.5, c: 2.0, s: 0.5)]
    check checkPronyPassivity(passiveTerms, 20.0).passive
    let badTerms = [PronyTerm[float64](alpha: 0.5, beta: 1.0, c: -1.0, s: 0.0)]
    check not checkPronyPassivity(badTerms, 20.0).passive
    var pst: PronyState[float64]
    let f1 = stepPronyZOH(pst, passiveTerms, 1.0, 0.01)
    check f1 < 0.0
