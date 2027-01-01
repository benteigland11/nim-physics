## S86-6 adversarial sweep through the real world step. Included by the sweep runner.

type SweepStats = object
  cases, bad, cavCases: int
  maxPen, maxFluid, maxMech, maxGain: float
  maxFluid60, maxFluidFine, maxMech60, maxMechFine: float

proc sweepCase[T](beta, m, amp, hz, theta: float; pool: ptr ForkJoinPool = nil): tuple[fluid, mech, residual, gain, pen, minP: float; finite, cav: bool; pump: float] =
  var r: Rig[T]
  r = makeRig[T](m, beta, theta, x0 = 0.5, substeps = 1, fLoad = 20e3)
  let dt = T(1) / T(hz)
  let l0 = r.w.hydraulicLedger(r.c)
  let x0 = float(r.w.bodyPos(r.b).x)
  var pen, minP = 0.0
  minP = Inf
  var finite = true
  var cav = false
  var symplectic = 0.0
  let n = int(round(5.0 * hz))
  for i in 0 ..< n:
    let t = float(i) / hz
    let phase = int(floor(t + 1e-9))
    let u = if phase mod 2 == 0: amp else: -amp
    let beforeV = float(r.w.bodyLinVel(r.b).x)
    let beforeX = float(r.w.bodyPos(r.b).x)
    discard r.w.setValveCommand(r.c, T(u))
    r.w.applyForce(r.b, vec3(T(-20e3), T(0), T(0)))
    r.stepRig(dt, pool)
    let st = r.w.hydraulicState(r.c)
    let x = float(r.w.bodyPos(r.b).x) - 1.0
    let v = float(r.w.bodyLinVel(r.b).x)
    if not (fin(x) and fin(v) and fin(float(st.pressureA)) and fin(float(st.pressureB))):
      finite = false
      break
    symplectic += 20e3 * ((float(r.w.bodyPos(r.b).x) - beforeX) - float(dt) * 0.5 * (beforeV + v))
    pen = max(pen, max(-x, x - 1.0))
    minP = min(minP, min(float(st.pressureA), float(st.pressureB)))
    if st.cavitatingA or st.cavitatingB: cav = true
  let l = r.w.hydraulicLedger(r.c)
  let dx = float(r.w.bodyPos(r.b).x) - x0
  let v = float(r.w.bodyLinVel(r.b).x)
  let ke = 0.5 * m * v * v
  let pump = float(l.pumpWork)
  let scale = max(abs(pump), 1.0)
  let fluid = pump - float(l.throttleLoss) - float(l.mechanicalWork) - float(l.compression) -
              float(l.floorLoss) - (float(l.fluidStorage) - float(l0.fluidStorage))
  let mech = float(l.mechanicalWork) - float(l.sealLoss) - 20e3 * dx - ke - float(l.endStopWork)
  # Book the symplectic difference between load work at the final velocity (the engine moves
  # x by h*v+) and at the mean velocity, plus the separately recorded impulse mismatch.
  # numericalGain is not accepted as a booked loss: it remains in the residual.
  let residual = mech - float(l.numericalLoss) + symplectic
  # Physical energy still present or dissipated, compared with pump work alone.
  let accounted = float(l.throttleLoss) + float(l.compression) + float(l.fluidStorage) -
                  float(l0.fluidStorage) + float(l.sealLoss) + 20e3 * dx - symplectic + ke + float(l.endStopWork)
  let gain = accounted - pump
  (fluid / scale, mech / scale, residual / scale, gain / scale, pen, minP, finite, cav, pump)

proc runSweep[T](label: string; rates: openArray[float] = [60.0, 240.0, 960.0]): SweepStats =
  for beta in [0.2e9, 1.2e9, 1.8e9]:
    for m in [200.0, 2000.0, 20000.0]:
      for amp in [0.1, 1.0]:
        for hz in rates:
          for theta in [0.5, 1.0]:
            let (fluid, mech, residual, gain, pen, minP, finite, cav, pump) = sweepCase[T](beta, m, amp, hz, theta)
            let tol = if hz < 240.0: 2e-2 else: 2e-3
            inc result.cases
            if cav: inc result.cavCases
            let lf = if fin(fluid): abs(fluid) else: Inf
            let lm = if fin(residual): abs(residual) else: Inf
            result.maxPen = max(result.maxPen, pen)
            result.maxFluid = max(result.maxFluid, lf)
            result.maxMech = max(result.maxMech, lm)
            result.maxGain = max(result.maxGain, gain)
            if hz < 240:
              result.maxFluid60 = max(result.maxFluid60, lf)
              result.maxMech60 = max(result.maxMech60, lm)
            else:
              result.maxFluidFine = max(result.maxFluidFine, lf)
              result.maxMechFine = max(result.maxMechFine, lm)
            let ok = finite and minP >= 0.0 and pen <= 0.001 and lf <= tol and lm <= tol and gain <= tol
            if not ok:
              inc result.bad
              echo &"[{label}] S86-6 case beta={beta:.1e} m={m:.0f} amp={amp:.1f} hz={hz:.0f} theta={theta:.1f}: fluid={fluid:.3e} mech={mech:.3e} residual={residual:.3e} gain={gain:.3e} pen={pen*1000:.4f}mm minP={minP:.1f} finite={finite} pump={pump:.1f}"
  echo &"[{label}] S86-6 sweep: {result.cases} cases, {result.bad} failing, cavitation in {result.cavCases}; fluid 60Hz={result.maxFluid60:.3e} fine={result.maxFluidFine:.3e}; mech residual 60Hz={result.maxMech60:.3e} fine={result.maxMechFine:.3e}; penetration={result.maxPen*1000:.5f} mm; max gain={result.maxGain:.3e}"
