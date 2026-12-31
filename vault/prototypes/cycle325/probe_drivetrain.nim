## NOTE: Nim is style-insensitive: `sts` and `stS` are the same identifier (a shadowing bug found in this probe).
## Cycle 325 probes for Slice 82 (drivetrain): OQ-S82-1..3 and draft S82-2/S82-3.
import std/[math, strformat]
import ../../../src/cg/universal_vehicle_tire3d_nim/src/vehicle_tire3d_lib

type Clutch[T] = object
  stuck: bool

proc karnopp[T](vStar, K, cap: T): (T, bool) =
  ## Karnopp stick-slip: stick torque vStar/K if within capacity, else capacity * sign.
  let ts = vStar / K
  if abs(ts) <= cap: (ts, true)
  else: ((if vStar > T(0): cap else: -cap), false)

# ---------- P1: two-inertia engagement on lifted wheels (analytic) ----------
proc p1[T](h: T) =
  let iE = T(0.2); let iW = T(1.2); let g = T(3.0); let f = T(4.0); let cap = T(250.0)
  let J = g * f / T(2)
  var we = T(300.0); var w = [T(0), T(0)]
  let v0 = we
  let Kc = T(1)/iE + T(2)*J*J/iW           # continuous compliance
  let tLockA = v0 / (cap * Kc)
  let heatA = v0*v0 / (T(2)*Kc)
  let ke0 = T(0.5)*iE*we*we
  var heat = T(0); var tLock = T(-1); var t = T(0)
  for n in 0 ..< 20000:
    let vS = we - J*(w[0]+w[1])
    let K = h*Kc
    let (tau, st) = karnopp(vS, K, cap)
    let weN = we - h/iE*tau
    var wN = w
    for i in 0..1: wN[i] = w[i] + h/iW*J*tau
    let vN = weN - J*(wN[0]+wN[1])
    heat += h*tau*(vS+vN)/T(2)
    we = weN; w = wN; t += h
    if st and tLock < T(0): tLock = t
    if st and n > 5 and tLock > T(0) and t > tLock + T(0.1): break
  let ke1 = T(0.5)*iE*we*we + T(0.5)*iW*(w[0]*w[0]+w[1]*w[1])
  echo &"P1 {$T} h={h:.5f}: tLock={tLock:.5f} analytic={tLockA:.5f} (diff {(tLock-tLockA)/h:.2f} steps); heat={heat:.6f} analytic={heatA:.6f} relerr={(heat-heatA)/heatA:.3e}; KE ledger resid={(ke0-ke1-heat)/ke0:.3e}; final slip={we-J*(w[0]+w[1]):.3e}"

# ---------- P2: spin compliance linearity of the real widget (OQ-S82-1) ----------
proc p2[T]() =
  var p = defaultPassengerTire[T]()
  var worst = T(0); var cases = 0
  for vx in [T(0.5), T(3), T(15), T(40)]:
    for slip in [T(-0.2), T(0), T(0.05), T(0.3)]:
      for fz in [T(1000), T(4000), T(8000)]:
        let r = T(0.32); let h = T(1)/T(240)
        let om0 = vx*(T(1)+slip)/r
        var st0 = TireTransientState[T](u: T(0.01), v: T(0))
        # three drive torques, brake off
        var oms: array[3, T]
        let taus = [T(0), T(200), T(-350)]
        for k in 0..2:
          var st = st0; var om = om0
          discard stepRelaxationAndWheelSpin(st, om, p, fz, vx, T(0), r, T(1.2), T(0), taus[k], T(0), h)
          oms[k] = om
        let c1 = (oms[1]-oms[0])/taus[1]; let c2 = (oms[2]-oms[0])/taus[2]
        let rel = abs(c1-c2)/abs(c1)
        worst = max(worst, rel); inc cases
        if c1 <= T(0) or c1 > h/T(1.2)*T(1.0000001): echo &"  P2 odd compliance c1={c1} h/I={h/T(1.2)}"
  echo &"P2 {$T}: {cases} cases, worst relative nonlinearity of d(omega)/d(tau) = {worst:.3e} (brake off)"

# ---------- P3: locked-driveline launch vs Gillespie equivalent mass + ledger (S82-3, OQ-S82-3) ----------
proc p3[T](tE: T, h: T, cap: T = T(2000)) =
  var p = defaultPassengerTire[T]()
  p.cRoll = T(0)
  let m = T(1300); let gr = T(9.81); let r = T(0.32); let iW = T(1.2); let iE = T(0.2)
  let g = T(3.0); let f = T(4.0); let J = g*f/T(2)
  let fz = m*gr/T(4)
  var v = T(5.0)
  var om = [v/r, v/r, v/r, v/r]     # 0,1 driven
  var we = J*(om[0]+om[1])
  var sts: array[4, TireTransientState[T]]
  var t = T(0); var v2 = T(-1); var v5 = T(-1)
  var worstLedger = T(0); var negHeat = 0; var minHeat = T(0); var heatTot = T(0); var unlocked = 0
  let steps = int(round(T(6)/h))
  for n in 0 ..< steps:
    # free updates (drive torque 0) and compliances from the linear probe
    var omS: array[4, T]; var c: array[4, T]; var stFree: array[4, TireTransientState[T]]
    for i in 0..3:
      var s0 = sts[i]; var o0 = om[i]
      discard stepRelaxationAndWheelSpin(s0, o0, p, fz, v, T(0), r, iW, T(0), T(0), T(0), h)
      omS[i] = o0; stFree[i] = s0
      if i < 2:
        var s1 = sts[i]; var o1 = om[i]
        discard stepRelaxationAndWheelSpin(s1, o1, p, fz, v, T(0), r, iW, T(0), T(1), T(0), h)
        c[i] = o1 - o0
    let weS = we + h*tE/iE
    let vS = weS - J*(omS[0]+omS[1])
    let K = h/iE + J*J*(c[0]+c[1])
    let (tau, st) = karnopp(vS, K, cap)
    if not st: inc unlocked
    # final wheel update with the actual drive torque (as the engine would do)
    var fxSum = T(0)
    var omN = om
    for i in 0..3:
      let drive = (if i < 2: J*tau else: T(0))
      var s = sts[i]; var o = om[i]
      let outp = stepRelaxationAndWheelSpin(s, o, p, fz, v, T(0), r, iW, T(0), drive, T(0), h)
      sts[i] = s; omN[i] = o; fxSum += outp.fx
    let weN = weS - h/iE*tau
    # midpoint-power ledger on the driveline: engine work - clutch heat = dKE_e + sum(drive impulse work)
    let weM = (we+weN)/T(2)
    var wheelDriveWork = T(0)
    for i in 0..1: wheelDriveWork += h*J*tau*(om[i]+omN[i])/T(2)
    let heat = h*tau*(weM - J*((om[0]+omN[0])/T(2) + (om[1]+omN[1])/T(2)))
    let dKEe = T(0.5)*iE*(weN*weN - we*we)
    let resid = (h*tE*weM - heat - wheelDriveWork) - dKEe
    worstLedger = max(worstLedger, abs(resid)/max(abs(dKEe), T(1e-12)))
    if heat < T(0): inc negHeat; minHeat = min(minHeat, heat)
    heatTot += heat
    we = weN; om = omN
    v += h*fxSum/m
    t += h
    when defined(trace):
      if n < 30 or n mod 120 == 0: echo &"  n={n} v={v:.4f} om0={om[0]:.4f} om2={om[2]:.4f} we={we:.3f} tau={tau:.3f} st={st} fx={fxSum:.1f} c0={c[0]:.3e}"
    if v2 < T(0) and t >= T(2): v2 = v
    if v5 < T(0) and t >= T(5): v5 = v
  let aMeas = (v5 - v2)/T(3)
  let aGill = tE*g*f/r / (m + (T(4)*iW + iE*(g*f)*(g*f))/(r*r))
  let slipNow = om[0]*r/v - T(1)
  echo &"P3 {$T} Te={tE:.0f} cap={cap:.0f} h={h:.5f}: a_meas={aMeas:.5f} a_Gillespie={aGill:.5f} relerr={(aMeas-aGill)/aGill:.3e}; slip={slipNow:.3e}; unlocked steps={unlocked}; engine ledger worst rel={worstLedger:.3e}; heat total={heatTot:.3e} negHeatSteps={negHeat} min={minHeat:.3e} weFinal={we:.1f} wheelDrivenFinal={om[0]:.2f}"

when isMainModule:
  when defined(trace):
    p3[float64](50.0, 1.0/240.0)
  else:
    for h in [1.0/60.0, 1.0/240.0]:
      p1[float64](h); p1[float32](float32(h))
    p2[float64](); p2[float32]()
    for te in [50.0, 150.0]:
      for h in [1.0/60.0, 1.0/240.0]:
        p3[float64](te, h); p3[float32](float32(te), float32(h))
    for cap in [60.0, 100.0]:
      for h in [1.0/60.0, 1.0/240.0]:
        p3[float64](150.0, h, cap); p3[float32](150'f32, float32(h), float32(cap))
