import std/[unittest, math]
import fluid_power_lib

type Rig[T] = object
  m, aA, aB, stroke, v0, c, beta, cd, rho, pS, pT, aMax, pLam, pFloor, load: T

func baseRig[T](): Rig[T] =
  Rig[T](m: T(2000), aA: T(0.0126), aB: T(0.0069), stroke: T(1), v0: T(2e-4), c: T(2e4), beta: T(1.2e9),
         cd: T(0.67), rho: T(850), pS: T(20e6), pT: T(0.2e6), aMax: T(1.2e-4), pLam: T(1e4), pFloor: T(0), load: T(50e3))

type Ledger = object
  supply, throttle, seal, load, rod, compression, floorLoss, storage: float

proc stepRig[T](r: Rig[T]; x, v, pA, pB: var T; u, h, theta: T; led: var Ledger; usePlus = false) =
  ## one step of a mass on a cylinder, with the active-set floor
  let va = valve43Areas(u, r.aMax, T(0), T(0))
  let f = chamberFlows(pA, pB, va, r.pS, r.pT, r.cd, r.rho, r.pLam)
  let volA = r.aA * x + r.v0
  let volB = r.aB * (r.stroke - x) + r.v0
  var ca = chamberCoeff(theta, h, r.beta, volA, f.qA, f.gA, r.aA, T(1))
  var cb = chamberCoeff(theta, h, r.beta, volB, f.qB, f.gB, r.aB, T(-1))
  var row = actuatorRow(theta, h, pA, pB, r.aA, r.aB, r.c, v, ca, cb)
  var vn = solveSingleMass(row, h, r.m, v, -r.load)
  for _ in 0 .. 2:
    let vb = if usePlus: vn else: vBar(theta, vn, v)
    let p = row.pressuresAt(pA, pB, vb)
    var changed = false
    if not ca.fixed and p.pA < r.pFloor: (ca = fixedCoeff(pA, r.pFloor); changed = true)
    if not cb.fixed and p.pB < r.pFloor: (cb = fixedCoeff(pB, r.pFloor); changed = true)
    if not changed: break
    row = actuatorRow(theta, h, pA, pB, r.aA, r.aB, r.c, v, ca, cb)
    vn = solveSingleMass(row, h, r.m, v, -r.load)
  let vb = if usePlus: vn else: vBar(theta, vn, v)
  let p = row.pressuresAt(pA, pB, vb)
  let pAn = max(p.pA, r.pFloor)
  let pBn = max(p.pB, r.pFloor)
  let xn = x + h * vn
  let volAn = r.aA * xn + r.v0
  let volBn = r.aB * (r.stroke - xn) + r.v0
  let se = stepEnergy(theta, h, r.beta, f, pA, pB, pAn, pBn, volA, volB, volAn, volBn, r.aA, r.aB, r.pS, r.pT, vb)
  led.supply += float(se.supply); led.throttle += float(se.throttle); led.rod += float(se.rodWork)
  led.compression += float(se.compression); led.floorLoss += float(se.floorLoss)
  led.storage += float(storageEnergy(volAn, pAn, r.beta) + storageEnergy(volBn, pBn, r.beta) - storageEnergy(volA, pA, r.beta) - storageEnergy(volB, pB, r.beta))
  led.seal += float(h * r.c * vb * vb)
  led.load += float(h * r.load * vb)
  x = xn
  v = vn
  pA = pAn
  pB = pBn

proc runAll[T: SomeFloat](label: string) =
  suite "Fluid power " & label:
    test "orifice flow: sqrt law, odd symmetry, finite slope, conductance":
      let q = orificeFlow(T(0.67), T(1e-4), T(850), T(4e6), T(1e4))
      let exact = 0.67 * 1e-4 * sqrt(2.0 * 4e6 / 850.0)
      check abs(float(q) - exact) / exact < 1e-4
      check orificeFlow(T(0.67), T(1e-4), T(850), T(-4e6), T(1e4)) == -q
      check orificeFlow(T(0.67), T(0), T(850), T(4e6), T(1e4)) == T(0)
      let g0 = orificeConductance(T(0.67), T(1e-4), T(850), T(0), T(1e4))
      check g0 > T(0) and classify(g0) == fcNormal
      for dp in [T(-3e6), T(-2e4), T(0), T(5e3), T(2e6)]:
        let hd = T(1) + abs(dp) * T(1e-4)
        let fd = (orificeFlow(T(0.67), T(1e-4), T(850), dp + hd, T(1e4)) - orificeFlow(T(0.67), T(1e-4), T(850), dp - hd, T(1e4))) / (T(2) * hd)
        let an = orificeConductance(T(0.67), T(1e-4), T(850), dp, T(1e4))
        check abs(float(fd - an)) / float(an) < (when T is float32: 5e-2 else: 1e-5)

    test "valve areas, deadband, leakage and relief ramp":
      let open = valve43Areas(T(1), T(2e-4), T(0), T(0))
      check open.pa == T(2e-4) and open.bt == T(2e-4) and open.at == T(0) and open.pb == T(0)
      let rev = valve43Areas(T(-0.5), T(2e-4), T(0), T(1e-8))
      check abs(float(rev.pb) - 1e-4 - 1e-8) < (when T is float32: 1e-10 else: 1e-15) and rev.pa == T(1e-8)
      let dead = valve43Areas(T(0.05), T(2e-4), T(0.1), T(0))
      check dead.pa == T(0) and dead.bt == T(0)
      check valve43Areas(T(3), T(2e-4), T(0), T(0)).pa == T(2e-4)
      check reliefArea(T(30e6), T(32e6), T(34e6), T(1e-4)) == T(0)
      check abs(float(reliefArea(T(33e6), T(32e6), T(34e6), T(1e-4))) - 0.5e-4) < 1e-9
      check reliefArea(T(40e6), T(32e6), T(34e6), T(1e-4)) == T(1e-4)
      check reliefArea(T(40e6), T(0), T(34e6), T(1e-4)) == T(0)

    test "steady extension speed matches the closed form (theta 0.6 at 60 Hz, 0.5 at 120/240 Hz)":
      for load in [T(0), T(50e3), T(150e3)]:
        var r = baseRig[T](); r.load = load; r.pLam = T(1)
        let vcf = steadyExtensionSpeed(r.cd, r.aMax, r.rho, r.pS, r.pT, r.aA, r.aB, r.c, load)
        var x = T(0.05); var v = T(0); var pA = (load + T(2e6) * r.aB) / r.aA; var pB = T(2e6)
        var led: Ledger
        for (hz, theta, tol) in [(60, T(0.6), 1e-5), (120, T(0.5), 1e-6), (240, T(0.5), 1e-6)]:
          x = T(0.05); v = T(0); pA = (load + T(2e6) * r.aB) / r.aA; pB = T(2e6)
          let h = T(1) / T(hz)
          for i in 0 ..< int(0.6 * float(hz)): r.stepRig(x, v, pA, pB, T(1), h, theta, led)
          check abs(float(v - vcf)) / float(vcf) < (when T is float32: 1e-4 else: tol)
      check steadyExtensionSpeed(T(0.67), T(1.2e-4), T(850), T(20e6), T(0.2e6), T(0.0126), T(0.0069), T(2e4), T(1e9)) == T(0)

    test "trapezoidal ringing: theta = 0.5 at 60 Hz misses the 150 kN steady speed (documented limit)":
      var r = baseRig[T](); r.load = T(150e3); r.pLam = T(1)
      let vcf = steadyExtensionSpeed(r.cd, r.aMax, r.rho, r.pS, r.pT, r.aA, r.aB, r.c, r.load)
      var x = T(0.05); var v = T(0); var pA = (r.load + T(2e6) * r.aB) / r.aA; var pB = T(2e6)
      var led: Ledger
      for i in 0 ..< 36: r.stepRig(x, v, pA, pB, T(1), T(1) / T(60), T(0.5), led)
      check abs(float(v - vcf)) / float(vcf) > 0.05

    test "locked-valve natural frequency within 0.5 % (theta = 0.5, omega*h <= 0.15)":
      for (beta, mass) in [(T(1.2e9), T(2000)), (T(0.3e9), T(20000)), (T(1.8e9), T(500))]:
        var r = baseRig[T](); r.beta = beta; r.m = mass; r.c = T(0)
        let fAn = lockedFrequency(beta, r.aA, r.aB, r.aA * T(0.5) + r.v0, r.aB * T(0.5) + r.v0, mass)
        let hz = ceil(2 * PI * float(fAn) / 0.15)
        let h = T(1) / T(hz)
        var x = T(0.5); var v = T(0.01); var pA = (r.load + T(2e6) * r.aB) / r.aA; var pB = T(2e6)
        var led: Ledger
        var prev = v; var cross: seq[float]; var peak0, peakEnd = 0.0
        let n = int(2.0 * hz)
        for i in 0 ..< n:
          r.stepRig(x, v, pA, pB, T(0), h, T(0.5), led)
          if prev > T(0) and v <= T(0): cross.add float(i + 1) * float(h)
          if i < n div 10: peak0 = max(peak0, abs(float(v)))
          if i >= n - n div 10: peakEnd = max(peakEnd, abs(float(v)))
          prev = v
        let fNum = float(cross.len - 1) / (cross[^1] - cross[0])
        check abs(fNum - float(fAn)) / float(fAn) < 5e-3
        check peakEnd >= 0.9 * peak0

    test "energy ledger: fluid side exact for any theta, mechanical side exact at theta = 0.5, theta > 0.5 dissipates, planted omission caught":
      for (theta, hz) in [(T(0.5), 60), (T(0.5), 240), (T(0.6), 60), (T(0.6), 240), (T(1), 60), (T(1), 240)]:
        let r = baseRig[T]()
        var x = T(0.5); var v = T(0); var pA = (r.load + T(2e6) * r.aB) / r.aA; var pB = T(2e6)
        var led: Ledger
        let h = T(1) / T(hz)
        for i in 0 ..< 5 * hz:
          let t = float(i) / float(hz)
          let u = if t < 0.5: 0.0 elif t < 2.0: 0.3 elif t < 2.2: -0.3 elif t < 4.0: 0.0 else: -0.15
          r.stepRig(x, v, pA, pB, T(u), h, theta, led)
        let fluid = led.supply - led.throttle - led.rod - led.compression - led.floorLoss - led.storage
        let mech = led.rod - led.seal - led.load - 0.5 * float(r.m) * float(v) * float(v)
        checkpoint "theta=" & $theta & " hz=" & $hz & " fluid=" & $(fluid / led.supply) & " mech=" & $(mech / led.supply)
        check abs(fluid) / led.supply < (when T is float32: 1e-4 else: 1e-12)
        if theta == T(0.5):
          check abs(mech) / led.supply < (when T is float32: 1e-4 else: 1e-12)
        else:
          check mech / led.supply > 1e-3          # numerical dissipation of the theta-method, booked as numericalLoss
        # planted: dropping the volume (compression) term must break closure by far more than the gate
        check abs(fluid + led.compression) / led.supply > 1e-4
      # planted: recovering pressures from v+ instead of vbar is unstable at 60 Hz
      var r = baseRig[T](); r.c = T(0); r.beta = T(1.2e9)
      var x = T(0.5); var v = T(0.01); var pA = (r.load + T(2e6) * r.aB) / r.aA; var pB = T(2e6)
      var led: Ledger
      var peak = 0.0
      for i in 0 ..< 120:
        r.stepRig(x, v, pA, pB, T(0), T(1) / T(60), T(0.5), led, usePlus = true)
        peak = max(peak, abs(float(v)))
      check peak > 10 * 0.01 or classify(float(v)) in {fcNan, fcInf}

    test "abrupt reversal stays finite with pressures at or above the floor":
      for mass in [T(2000), T(60000)]:
        var r = baseRig[T](); r.m = mass
        var x = T(0.5); var v = T(0); var pA = (r.load + T(2e6) * r.aB) / r.aA; var pB = T(2e6)
        var led: Ledger
        var minP = T(1e30)
        for i in 0 ..< 240 * 3:
          let t = float(i) / 240.0
          let u = if t < 0.5: 0.0 elif t < 0.8: 1.0 elif t < 0.9: -1.0 else: 0.0
          r.stepRig(x, v, pA, pB, T(u), T(1) / T(240), T(0.5), led)
          minP = min(minP, min(pA, pB))
          check classify(float(x)) notin {fcNan, fcInf}
        check minP >= T(0)
        check x > T(0) and x < T(1)

runAll[float64]("float64")
runAll[float32]("float32")
