## Build Slice 85 shared helpers (not a test file): an independent quasi-static
## steady-turn reference for skid-steer tracks (Note 340) and an engine case runner.
## The reference shares no code with the engine: it re-derives shoe kinematics and
## the Coulomb, Wong-Chiang and bristle shear laws from their definitions.
import std/[math]
import nim_physics

type
  RefLaw* = enum rlCoulomb, rlWongChiang, rlBristle
  RefGeom* = object
    mass*, L*, gauge*, width*, mu*, cohesion*, K*: float
  RefTrack = object
    fx, fy, mz, my: float
  RefTurn* = object
    ok*: bool
    yaw*, v*, vy*: float
    slip*: array[2, float]
    fx*: array[2, float]
    lateralMoment*: float   ## sum over tracks of sum(x * tau_y * dA), about each track centre
    ratio*: float           ## |lateralMoment| / (mu W L / 4)
    iterations*: int

const RefShoes = 80
const RefSub = 120
const G85* = 9.81

proc refTrack(law: RefLaw; g: RefGeom; ys, vb, V, vy, w: float): RefTrack =
  let p = 0.5 * g.mass * G85 / (g.width * g.L)
  let tm = g.cohesion + p * g.mu
  let area = g.width * g.L / float(RefShoes)
  let ux = V - w * ys - vb
  for q in 0 ..< RefShoes:
    let d = (float(q) + 0.5) * g.L / float(RefShoes)
    let x = if vb >= 0: 0.5 * g.L - d else: -0.5 * g.L + d
    let uy = vy + w * x
    let sp = sqrt(ux*ux + uy*uy)
    var tx, ty: float
    if sp > 0:
      if abs(vb) < 1e-9 or law == rlCoulomb:
        # Stationary shoes (stopped track) reach the saturated state for every law.
        tx = -tm * ux / sp
        ty = -tm * uy / sp
      else:
        let dt = d / abs(vb) / float(RefSub)
        var jx, jy, zx, zy: float
        for k in 0 ..< RefSub:
          let dk = (float(k) + 0.5) * d / float(RefSub)
          let xs = if vb >= 0: 0.5 * g.L - dk else: -0.5 * g.L + dk
          let uys = vy + w * xs
          let s = sqrt(ux*ux + uys*uys)
          jx += ux * dt
          jy += uys * dt
          if s > 0:
            let dec = exp(-s * dt / g.K)
            zx = zx * dec + ux / s * (1 - dec)
            zy = zy * dec + uys / s * (1 - dec)
        case law
        of rlWongChiang:
          let m = tm * (1 - exp(-sqrt(jx*jx + jy*jy) / g.K))
          tx = -m * ux / sp
          ty = -m * uy / sp
        of rlBristle:
          tx = -tm * zx
          ty = -tm * zy
        of rlCoulomb: discard
    result.fx += tx * area
    result.fy += ty * area
    result.mz += (x * ty - ys * tx) * area
    result.my += x * ty * area

proc refResidual(law: RefLaw; g: RefGeom; vL, vR: float; s: array[3, float]): (array[3, float], RefTrack, RefTrack) =
  let a = refTrack(law, g, 0.5 * g.gauge, vL, s[1], s[2], s[0])
  let b = refTrack(law, g, -0.5 * g.gauge, vR, s[1], s[2], s[0])
  let W = g.mass * G85
  result[0] = [(a.fx + b.fx) / W, (a.fy + b.fy - g.mass * s[1] * s[0]) / W,
               (a.mz + b.mz) / (W * g.L)]
  result[1] = a
  result[2] = b

proc refSteadyTurn*(law: RefLaw; g: RefGeom; vL, vR: float): RefTurn =
  ## Side 0 (left, y = +gauge/2) runs at belt speed vL, side 1 (right) at vR.
  ## Unknowns: yaw rate, forward and lateral chassis velocity; residuals: net Fx,
  ## Fy minus m*V*yaw, net yaw moment. Damped Newton with a finite-difference Jacobian.
  var s = [0.8 * (vR - vL) / g.gauge, 0.9 * 0.5 * (vL + vR), 0.0]
  var (r, _, _) = refResidual(law, g, vL, vR, s)
  var norm = sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2])
  for it in 0 ..< 60:
    result.iterations = it
    if norm < 1e-11: break
    var J: array[3, array[3, float]]
    for j in 0 .. 2:
      var sp = s
      let hstep = 1e-7 * max(1.0, abs(s[j]))
      sp[j] += hstep
      let (rp, _, _) = refResidual(law, g, vL, vR, sp)
      for i in 0 .. 2: J[i][j] = (rp[i] - r[i]) / hstep
    # Solve J dx = -r (Cramer).
    proc det3(m: array[3, array[3, float]]): float =
      m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0]) +
        m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0])
    let D = det3(J)
    if D == 0 or D != D: break
    var dx: array[3, float]
    for j in 0 .. 2:
      var m = J
      for i in 0 .. 2: m[i][j] = -r[i]
      dx[j] = det3(m) / D
    var lam = 1.0
    var accepted = false
    for ls in 0 ..< 30:
      let trial = [s[0] + lam*dx[0], s[1] + lam*dx[1], s[2] + lam*dx[2]]
      let (rt, _, _) = refResidual(law, g, vL, vR, trial)
      let nt = sqrt(rt[0]*rt[0] + rt[1]*rt[1] + rt[2]*rt[2])
      if nt < norm:
        s = trial; r = rt; norm = nt; accepted = true
        break
      lam *= 0.5
    if not accepted: break
  let (_, a, b) = refResidual(law, g, vL, vR, s)
  result.ok = norm < 1e-9
  result.yaw = s[0]
  result.v = s[1]
  result.vy = s[2]
  result.fx = [a.fx, b.fx]
  for side, vb in [vL, vR]:
    let ys = if side == 0: 0.5 * g.gauge else: -0.5 * g.gauge
    let ground = s[1] - s[0] * ys
    result.slip[side] = if abs(vb) > 1e-12: (vb - ground) / vb else: 0.0
  result.lateralMoment = a.my + b.my
  result.ratio = abs(result.lateralMoment) / (g.mu * g.mass * G85 * g.L / 4)

# ---------------------------------------------------------------- engine side

type
  EngineCase* = object
    finite*: bool
    yaw*, yawCv*, v*, vy*: float
    lateralMoment*, netMz*, compactionYaw*, couple*: float
    fx*, torque*, slip*: array[2, float]
    ratio*: float
    ledgerRel*: float
    ledgerOk*: bool
    sprocketRadius*: float
    hash*: uint64

proc engineWorld*[T: SomeFloat](g: RefGeom; firm: bool; soil: SoilParams[T]): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 1
  cfg.enableSleeping = false
  result = initWorld[T](cfg, defaultSleepConfig[T]())
  var hs = newSeq[T](15)
  discard result.createHeightFieldBody(initHeightField[T](5, 3, T(200), T(200), hs,
    origin = vec3(T(-400), T(0), T(-200))))
  let vi = result.makeCrawler(vec3(T(0), crawlerRideHeight[T](), T(0)), T(g.mass), T(g.L),
                              T(g.gauge), T(g.width), soil)
  if firm:
    result.setTrackedFirmGround(vi, T(g.mu), T(g.K))

proc runEngineCase*[T: SomeFloat](g: RefGeom; vL, vR: float; firm = true;
                                  soil = sandyLoamSoil[T](); seconds = 20.0; avgFrom = 10.0;
                                  plantedLateral = 0.0; workers = 0; legacy = false;
                                  monitorLedger = false; substeps = 1): EngineCase =
  var w = engineWorld[T](g, firm, soil)
  w.cfg.substeps = substeps
  if legacy: w.setTrackedSoilResponse(0'i32, tsrLegacyDiscrete)
  w.trackedSystem.vehicles[0].plantedLateralScale = T(plantedLateral)
  let h = T(1) / T(240)
  var pool: ForkJoinPool
  if workers > 0: pool = initForkJoinPool(workers)
  template adv() =
    if workers > 0: w.stepParallel(h, pool) else: w.step(h)
  for i in 0 ..< 240: adv()
  w.setTrackedControls(0'i32, TrackedControls[T](speedLeft: T(vL), speedRight: T(vR)))
  let total = int(seconds * 240)
  let first = int(avgFrom * 240)
  let cvFrom = total - 5 * 240
  var n, ncv = 0
  var ysum, ysum2, ycv, ycv2: float
  result.finite = true
  result.ledgerOk = true
  let v = addr w.trackedSystem.vehicles[0]
  result.sprocketRadius = float(v[].tracks[0].sprocketRadius)
  for i in 0 ..< total:
    adv()
    if monitorLedger:
      let l = v[].ledger
      let residual = abs(float64(trackedLedgerResidual(l)))
      let flow = float64(trackedLedgerEnergyFlow(l))
      let a = when T is float32: 1e-2 else: 1e-8
      let rt = when T is float32: 1e-4 else: 1e-10
      let dtol = when T is float32: 1e-4 else: 1e-6
      if not (residual <= max(a, rt * flow)) or
         not (float64(l.damperDissipation) >= -max(a, dtol * flow)) or
         not (float64(l.exitDissipation) >= -max(a, dtol * flow)):
        result.ledgerOk = false
    if i >= first:
      let r = w.trackedState(0)
      let yaw = float(r.yawRate)
      if yaw != yaw or abs(yaw) == Inf: result.finite = false
      ysum += yaw
      ysum2 += yaw * yaw
      let rot = w.bodyRot(v[].chassis)
      let fwd = rotate(rot, vec3(T(1), T(0), T(0)))
      let left = rotate(rot, vec3(T(0), T(0), T(-1)))
      result.v += float(dot(r.linearVelocity, fwd))
      result.vy += float(dot(r.linearVelocity, left))
      result.compactionYaw += float(w.trackedCompactionYawMoment(0'i32))
      for s in 0 .. 1:
        let ys = float(v[].tracks[s].side) * abs(float(v[].tracks[s].roadWheels[0].z))
        let t = r.tracks[s]
        for x in [t.fx, t.fy, t.mz, t.mzLateral, t.motorTorque]:
          if x != x or abs(x) == Inf: result.finite = false
        result.lateralMoment += float(t.mzLateral)
        result.netMz += float(t.mz)
        result.couple += -ys * float(t.fx)
        result.fx[s] += float(t.fx)
        result.torque[s] += float(t.motorTorque)
        result.slip[s] += float(t.slip)
      inc n
      if i >= cvFrom:
        ycv += yaw
        ycv2 += yaw * yaw
        inc ncv
  if workers > 0: pool.shutdown()
  let fn = float(n)
  result.yaw = ysum / fn
  result.v /= fn
  result.vy /= fn
  result.compactionYaw /= fn
  result.lateralMoment /= fn
  result.netMz /= fn
  result.couple /= fn
  for s in 0 .. 1:
    result.fx[s] /= fn
    result.torque[s] /= fn
    result.slip[s] /= fn
  let mcv = ycv / float(ncv)
  result.yawCv = sqrt(max(0.0, ycv2 / float(ncv) - mcv * mcv)) / max(abs(mcv), 1e-12)
  let mu = if firm: g.mu else: tan(float(soil.phi))
  result.ratio = abs(result.lateralMoment) / (mu * g.mass * G85 * g.L / 4)
  result.ledgerRel = float(trackedLedgerRelative(w.trackedState(0).ledger))
  result.hash = w.worldStateHash()
