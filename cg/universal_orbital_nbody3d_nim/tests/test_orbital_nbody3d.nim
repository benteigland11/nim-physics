import std/[unittest, math]
import orbital_nbody3d_lib

suite "Universal Orbital N-Body 3D Widget":
  test "Universal Kepler propagation across elliptic, parabolic, hyperbolic (f64 & f32)":
    template runKepler(T: typedesc; tol: T) =
      let mu = T(1.0)
      for e in [T(0.0), T(0.5), T(0.99), T(1.0), T(1.5)]:
        let rp = T(1.0)
        let v0Mag = sqrt(mu * (T(1) + e) / rp)
        let r0 = orbVec3(rp, T(0), T(0))
        let v0 = orbVec3(T(0), v0Mag, T(0))
        let e0 = T(0.5) * orbNormSq(v0) - mu / orbNorm(r0)
        let h0 = orbCross(r0, v0)
        let res = keplerPropagate(r0, v0, mu, T(1.25))
        check res.converged
        let e1 = T(0.5) * orbNormSq(res.v) - mu / orbNorm(res.r)
        let h1 = orbCross(res.r, res.v)
        check abs(e1 - e0) <= tol * max(T(1), abs(e0))
        check orbNorm(h1 - h0) <= tol * max(T(1), orbNorm(h0))

    runKepler(float64, 1e-12)
    runKepler(float32, 1e-4'f32)

  test "Orbital elements round-trip":
    let mu = 398600.4418
    let r0 = orbVec3(6524.834, 6862.875, 6448.296)
    let v0 = orbVec3(4.901327, 5.533756, -1.976341)
    let el = cartesianToElements(r0, v0, mu)
    let (r1, v1) = elementsToCartesian(el, mu)
    check orbNorm(r1 - r0) / orbNorm(r0) < 1e-13
    check orbNorm(v1 - v0) / orbNorm(v0) < 1e-13

  test "Izzo Lambert single-rev & multi-rev round-trip":
    let mu = 398600.4418
    let r1 = orbVec3(7000.0, 0.0, 0.0)
    let r2 = orbVec3(0.0, 42164.0, 3000.0)
    let tof = 18900.0
    let sol = solveLambertIzzo(r1, r2, tof, mu, prograde = true)
    check sol.valid
    let prop = keplerPropagate(r1, sol.v1, mu, tof)
    check orbNorm(prop.r - r2) / orbNorm(r2) < 1e-11
    check orbNorm(prop.v - sol.v2) / orbNorm(sol.v2) < 1e-11

    let solM1L = solveLambertIzzo(r1, orbVec3(-7000.0, 4000.0, 500.0), 14000.0, mu, true, 1, true)
    let solM1R = solveLambertIzzo(r1, orbVec3(-7000.0, 4000.0, 500.0), 14000.0, mu, true, 1, false)
    check solM1L.valid and solM1R.valid

  test "Clohessy-Wiltshire 2-impulse rendezvous & singularity guard":
    let n = 0.0011
    let tof = PI / (2.0 * n)
    let r0 = orbVec3(0.2, -0.5, 0.1)
    let v0 = orbVec3(0.0001, -0.0002, 0.00005)
    let cw = solveClohessyWiltshireRendezvous(r0, v0, n, tof)
    check cw.valid
    let (rf, vf) = propagateClohessyWiltshire(r0, v0 + cw.dv1, n, tof)
    check orbNorm(rf) < 1e-13
    check orbNorm(vf + cw.dv2) < 1e-13
    let cwSing = solveClohessyWiltshireRendezvous(r0, v0, n, PI / n)
    check not cwSing.valid

  test "Symplectic N-body (Verlet, Yoshida4, Wisdom-Holman) & Barnes-Hut quadrupole":
    var pos = @[orbVec3(0.0, 0.0, 0.0), orbVec3(1.0, 0.0, 0.0)]
    var vel = @[orbVec3(0.0, 0.0, 0.0), orbVec3(0.0, 1.0, 0.0)]
    let mass = @[1.0, 1e-3]
    var ws: NBodyWorkspace[float64]
    let e0 = totalNBodyEnergyAndL(pos, vel, mass, 1.0, 0.0)
    for _ in 0 ..< 20:
      stepWisdomHolman(pos, vel, mass, 1.0, 0.05, ws)
    let e1 = totalNBodyEnergyAndL(pos, vel, mass, 1.0, 0.0)
    check abs((e1.energy - e0.energy) / e0.energy) < 1e-12
    check orbNorm(e1.angMom - e0.angMom) < 1e-12

    var tree = initBarnesHutTree[float64](maxLeafBodies = 4'i32)
    var pts: seq[OrbVec3[float64]] = @[]
    var ms: seq[float64] = @[]
    for i in 0 ..< 32:
      let ang = float64(i) * 0.37
      let rad = 1.0 + float64(i mod 5) * 0.4
      pts.add(orbVec3(rad * cos(ang), rad * sin(ang), float64(i mod 3) - 1.0))
      ms.add(1.0)
    tree.buildBarnesHut(pts, ms)
    var aDirect, aBh: seq[OrbVec3[float64]]
    computeDirectGravityAccel(pts, ms, 1.0, 0.1, aDirect)
    evalBarnesHutAccel(tree, pts, ms, 1.0, 0.4, 0.1, true, aBh)
    var num = 0.0
    var den = 0.0
    for i in 0 ..< pts.len:
      num += orbNormSq(aBh[i] - aDirect[i])
      den += orbNormSq(aDirect[i])
    check sqrt(num / den) < 1e-2

  test "Zonal harmonics gradient, gravity-gradient torque, drag & Tsiolkovsky":
    let r = orbVec3(4200.0, 3100.0, 4800.0)
    let mu = 398600.4418
    let re = 6378.137
    let j2 = 1.08262668e-3
    let j3 = -2.53265648e-6
    let j4 = -1.61962159e-6
    let a = zonalGravityAccel(r, mu, re, j2, j3, j4)
    let h = 1e-4
    let ax = -(zonalPotential(r + orbVec3(h, 0.0, 0.0), mu, re, j2, j3, j4) -
               zonalPotential(r - orbVec3(h, 0.0, 0.0), mu, re, j2, j3, j4)) / (2.0 * h)
    let ay = -(zonalPotential(r + orbVec3(0.0, h, 0.0), mu, re, j2, j3, j4) -
               zonalPotential(r - orbVec3(0.0, h, 0.0), mu, re, j2, j3, j4)) / (2.0 * h)
    let az = -(zonalPotential(r + orbVec3(0.0, 0.0, h), mu, re, j2, j3, j4) -
               zonalPotential(r - orbVec3(0.0, 0.0, h), mu, re, j2, j3, j4)) / (2.0 * h)
    check orbNorm(a - orbVec3(ax, ay, az)) / orbNorm(a) < 1e-7

    let tau = gravityGradientTorqueBody(orbVec3(7000.0, 50.0, 0.0), orbVec3(10.0, 20.0, 25.0), mu)
    check abs(tau.z) > 0.0 and abs(tau.x) == 0.0 and abs(tau.y) == 0.0

    let drag = coRotatingAtmoDragAccel(
      orbVec3(6778.0, 0.0, 0.0), orbVec3(0.0, 7.67, 0.0),
      orbVec3(0.0, 0.0, 7.2921159e-5), 6378.0, 1.225e-11, 60.0, 0.02
    )
    check drag.y < 0.0

    let burn = tsiolkovskySubstep(1000.0, 3000.0, 10.0, 3000.0, 300.0)
    check burn.newPropRem == 0.0
    check burn.newMass == 1000.0
    check abs(burn.dvMag - 3000.0 * ln(4.0)) < 1e-11
