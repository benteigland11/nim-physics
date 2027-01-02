## Slice 89 viability scene: a 120 s attitude slew of a small satellite bus carrying two
## flexible 8 m solar-array booms whose modal inertia dominates the bus (coupling number
## about 0.9). The Slice 88 lagged coupling diverges in this regime; Slice 89's condensed
## coupling must keep momentum, energy and the array response physical.
## Usage: satellite_array_slew [f32|f64|both] [full|quick]
import std/[math, strformat, os, monotimes, times]
import nim_physics
import ../tests/slice88_common
import ../tests/slice88_pair
import ../cg/universal_bench_stats_nim/src/bench_stats_lib

const
  SatHz* = 60
  BusMass = 300.0
  BusHalf = 0.6
  BusInertia = BusMass*(2.0*BusHalf)*(2.0*BusHalf)/6.0   # 72 kg m^2
  ArrayL = 8.0
  ArrayE = 7.0e10
  ArrayRho = 2700.0
  ArrayA = 40.0/(2700.0*8.0)                            # 40 kg per boom
  ArrayIz = 2.33e-7                                      # in-plane bending (first mode ~0.5 Hz)
  ArrayIy = 1.0e-6
  ArrayZeta = 0.005
  SlewAngle* = PI/2
  SlewTime* = 60.0
  Wc = 0.3                                               # controller bandwidth, rad/s

type
  SlewResult* = object
    steps*: int
    finite*, growth*: bool
    kappa*: float64
    momentumResidual*: float64   ## max |L - L0 - ∫τ dt| / max |∫τ dt|
    energyResidual*: float64     ## max over time |E - E0 - W + D| / total positive controller work W+
    maxTip*, maxTipQs*, tipError*: float64
    settleTime*, finalPointError*, residualTip*: float64
    maxEnergyRatio*: float64
    allocs*: int64
    hash*: uint64
    secondsPerStep*: float64

func minJerk(t: float64): tuple[th, om, al: float64] =
  if t >= SlewTime: return (SlewAngle, 0.0, 0.0)
  let s = t/SlewTime
  (SlewAngle*(10*s^3 - 15*s^4 + 6*s^5),
   SlewAngle*(30*s^2 - 60*s^3 + 30*s^4)/SlewTime,
   SlewAngle*(60*s - 180*s^2 + 120*s^3)/(SlewTime*SlewTime))

proc arrayDef[T: SomeFloat](host: BodyHandle; sign: float64): FlexBeamDef[T] =
  result = initFlexBeamDef[T](host, T(ArrayL), T(ArrayE), T(2.7e10), T(ArrayA), T(ArrayIy), T(ArrayIz),
                              T(ArrayIy + ArrayIz), T(ArrayRho), 8, 4)
  result.axisYLocal = v88[T](0, 1, 0)
  result.axisLocal = v88[T](sign, 0, 0)
  result.rootLocal = v88[T](sign*BusHalf, 0, 0)
  result.zeta = T(ArrayZeta)

proc initSat*[T: SomeFloat](lagged = false): Pair[T] =
  result.w = world88[T]()
  var d = defaultBodyDef[T](boxShape(v88[T](BusHalf, BusHalf, BusHalf)), btDynamic, mass = T(BusMass))
  d.collisionLayer = 0
  d.collisionMask = 0
  result.host = result.w.createBody(d)
  let a = arrayDef[T](result.host, 1.0)
  let b = arrayDef[T](result.host, -1.0)
  result.w.setInertia88(result.host, BusMass, BusInertia, [a, b])
  result.beams[0] = result.w.addFlexBeam(a)
  result.beams[1] = result.w.addFlexBeam(b)
  result.w.setFlexVerificationCoupling(lagged = lagged)

func qsTipPerAlpha(): float64 =
  ## Quasi-static in-plane tip deflection of a cantilever boom per unit bus angular acceleration:
  ## distributed inertial load mu*alpha*(r0 + x) -> mu*alpha*(r0 L^4/8 + 11 L^5/120)/EI.
  let mu = ArrayRho*ArrayA
  let ei = ArrayE*ArrayIz
  mu*(BusHalf*ArrayL^4/8.0 + 11.0*ArrayL^5/120.0)/ei

proc runSlew*[T: SomeFloat](workers = 0; restoreAt = -1; duration = 120.0; lagged = false;
                           count = true): SlewResult =
  var s = initSat[T](lagged)
  var pool: ForkJoinPool
  if workers > 0: pool = initForkJoinPool(workers)
  let dt = 1.0/float64(SatHz)
  let total = int(round(duration*float64(SatHz)))
  let itot = float64(1.0/s.w.arena.sims[int(s.w.arena.denseIndex(s.host))].invInertiaBody.z)
  let kp = itot*Wc*Wc
  let kd = 2.0*0.7*itot*Wc
  let e0 = s.totalEnergy()
  let l0 = s.totalMomentum().ang
  var impulse = 0.0
  var work, positive: Compensated
  var maxImpulse = 1e-30
  let cqs = qsTipPerAlpha()
  result.finite = true
  result.maxEnergyRatio = 1.0
  result.settleTime = -1.0
  var elapsed = 0.0
  var maxEnergyGap = 0.0
  for i in 0 ..< total:
    if i == restoreAt:
      let saved = s.w.saveWorldBytes()
      doAssert saved.error == seOk
      let before = s.w.worldStateHash()
      var fresh = initSat[T](lagged)
      doAssert fresh.w.restoreWorldBytes(saved.data) == seOk
      doAssert fresh.w.worldStateHash() == before
      s = move(fresh)
    let d = int(s.w.arena.denseIndex(s.host))
    let t = float64(i)*dt
    let q = s.w.arena.sims[d].rot
    let th = 2.0*arctan2(float64(q.z), float64(q.w))
    let om0 = float64(s.w.arena.states[d].angVel.z)
    let r = minJerk(t + 0.5*dt)
    let tau = itot*r.al + kp*(r.th - th) + kd*(r.om - om0)
    s.w.applyTorque(s.host, v88[T](0, 0, tau))
    let start = getMonoTime()
    when defined(nimAllocStats):
      if count and i >= 60:
        let delta = countAllocs:
          (if workers > 0: s.w.stepParallel(T(dt), pool) else: s.w.step(T(dt)))
        result.allocs += int64(delta.allocs)
      else:
        if workers > 0: s.w.stepParallel(T(dt), pool) else: s.w.step(T(dt))
    else:
      if workers > 0: s.w.stepParallel(T(dt), pool) else: s.w.step(T(dt))
    elapsed += float64((getMonoTime()-start).inNanoseconds)*1e-9
    let om1 = float64(s.w.arena.states[d].angVel.z)
    let wk = tau*0.5*(om0+om1)*dt
    work.add(wk)
    if wk > 0.0: positive.add(wk)
    impulse += tau*dt
    maxImpulse = max(maxImpulse, abs(impulse))
    let e = s.totalEnergy()
    if classify(e) in {fcNan, fcInf, fcNegInf} or e > 1e30 or classify(om1) in {fcNan, fcInf, fcNegInf}:
      result.finite = false
      result.steps = i+1
      break
    var diss = 0.0
    for b in s.beams: diss += s.w.flexLedger(b).dissipated.total
    maxEnergyGap = max(maxEnergyGap, abs(e - e0 - work.total + diss))
    if e0 > 0.0: result.maxEnergyRatio = max(result.maxEnergyRatio, e/e0)
    let l = s.totalMomentum().ang
    result.momentumResidual = max(result.momentumResidual, abs(float64(l.z) - float64(l0.z) - impulse)/maxImpulse)
    let tip = abs(float64(s.w.flexTipDeflectionLocal(s.beams[0]).y))
    let alpha = (om1 - om0)/dt
    if t < SlewTime + 5.0:
      result.maxTip = max(result.maxTip, tip)
      result.maxTipQs = max(result.maxTipQs, abs(alpha)*cqs)
    if t > duration - 30.0: result.residualTip = max(result.residualTip, tip)
    let pe = abs(2.0*arctan2(float64(s.w.arena.sims[d].rot.z), float64(s.w.arena.sims[d].rot.w)) - SlewAngle)
    if t >= SlewTime:
      if pe < 1e-3:
        if result.settleTime < 0.0: result.settleTime = t + dt
      else: result.settleTime = -1.0
    result.finalPointError = pe
    if s.w.flexModalGrowth(s.beams[0]) or s.w.flexModalGrowth(s.beams[1]): result.growth = true
    result.steps = i+1
  result.kappa = float64(s.w.flexCouplingNumber(s.host))
  # Normalised by the total positive controller work of the run.
  result.energyResidual = maxEnergyGap/max(1e-9, positive.total)
  result.tipError = if result.maxTipQs > 0.0: abs(result.maxTip - result.maxTipQs)/result.maxTipQs else: 0.0
  result.hash = s.w.worldStateHash()
  result.secondsPerStep = elapsed/float64(max(1, result.steps))
  if workers > 0: pool.shutdown()

proc reportSlew*(r: SlewResult; label: string) =
  echo &"S89 satellite {label}: steps {r.steps}; finite {r.finite}; growth {r.growth}; kappa {r.kappa:.4f}; momentum residual {r.momentumResidual:.3e}; energy residual {r.energyResidual:.3e}"
  echo &"S89 satellite {label}: tip max {r.maxTip*1000:.4f} mm vs quasi-static {r.maxTipQs*1000:.4f} mm (diff {100*r.tipError:.2f}%); settle {r.settleTime:.2f} s; final pointing error {r.finalPointError:.3e} rad; residual tip {r.residualTip*1000:.3e} mm; allocs {r.allocs}; hash {r.hash}; {1000*r.secondsPerStep:.4f} ms/step"

when isMainModule:
  let which = if paramCount() >= 1: paramStr(1) else: "both"
  let quick = paramCount() >= 2 and paramStr(2) == "quick"
  let dur = if quick: 10.0 else: 120.0
  template runAll(T: typedesc, label: string) =
    let serial = runSlew[T](duration = dur)
    reportSlew(serial, label & " serial")
    let p4 = runSlew[T](workers = 4, duration = dur)
    reportSlew(p4, label & " 4 workers")
    let p8 = runSlew[T](workers = 8, duration = dur)
    reportSlew(p8, label & " 8 workers")
    let rs = runSlew[T](restoreAt = int(dur*float64(SatHz)) div 2 + 1, duration = dur)
    reportSlew(rs, label & " restore")
    doAssert serial.hash == p4.hash and serial.hash == p8.hash and serial.hash == rs.hash, "satellite: nondeterministic hashes"
    let lag = runSlew[T](duration = dur, lagged = true, count = false)
    reportSlew(lag, label & " Slice 88 lagged control")
  if which in ["f64", "both"]: runAll(float64, "f64")
  if which in ["f32", "both"]: runAll(float32, "f32")
