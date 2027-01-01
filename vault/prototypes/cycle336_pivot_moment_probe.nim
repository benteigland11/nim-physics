## Cycle 336 probe (OQ-S84-9): decompose the free-pivot yaw moment in the real step() API.
## nim c -r -d:release --hints:off vault/prototypes/cycle336_pivot_moment_probe.nim
import std/[math, strformat]
import nim_physics

proc mkWorld[T: SomeFloat](firm: bool): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 1
  cfg.enableSleeping = false
  result = initWorld[T](cfg, defaultSleepConfig[T]())
  var hs = newSeq[T](15)
  discard result.createHeightFieldBody(initHeightField[T](5, 3, T(100), T(100), hs,
    origin = vec3(T(-200), T(0), T(-100))))
  let vi = result.makeCrawler(vec3(T(0), T(1), T(0)) * crawlerRideHeight[T](), T(11000), T(2.67), T(2.2), T(0.38),
                              sandyLoamSoil[T]())
  if firm: result.setTrackedFirmGround(vi, T(0.8))

proc probe[T: SomeFloat](firm: bool; belt: float) =
  var w = mkWorld[T](firm)
  let h = T(1) / T(240)
  for i in 0 ..< 240: w.step(h)
  w.setTrackedControls(0'i32, TrackedControls[T](speedLeft: T(-belt), speedRight: T(belt)))
  var yaw, mzTot, mzS, fxS, fyS, tq, bs, sl: array[2, float]
  var yawSum = 0.0
  var cnt = 0
  for i in 0 ..< 240 * 20:
    w.step(h)
    if i >= 240 * 10:
      let r = w.trackedState(0)
      yawSum += float(r.yawRate)
      for s in 0 .. 1:
        mzS[s] += float(r.tracks[s].mz); fxS[s] += float(r.tracks[s].fx); fyS[s] += float(r.tracks[s].fy)
        tq[s] += float(r.tracks[s].motorTorque); bs[s] += float(r.tracks[s].beltSpeed); sl[s] += float(r.tracks[s].slip)
      inc cnt
  let n = float(cnt)
  let wz = yawSum / n
  let c = w.trackedSystem.vehicles[0].tracks
  let W = 11000.0 * 9.81
  let mu = if firm: 0.8 else: tan(float(w.trackedSystem.vehicles[0].soil.phi))
  let steeds = mu * W * 2.67 / 4.0
  var net = 0.0
  var couple = 0.0
  var lat = 0.0
  for s in 0 .. 1:
    let ys = float(c[s].side) * abs(float(c[s].roadWheels[0].z))
    let m = mzS[s]/n; let fx = fxS[s]/n
    net += m
    couple += -ys * fx          # longitudinal-force couple about the chassis centre
    lat += m + ys * fx          # lateral-shear moment about each track's own centre
    echo &"  side {s} ys={ys:+.3f} belt={bs[s]/n:+.4f} m/s slip={sl[s]/n:+.4f} fx={fx:+.1f} N fy={fyS[s]/n:+.1f} N mz={m:+.1f} N m motorTorque={tq[s]/n:+.1f} N m r={float(c[s].sprocketRadius):.3f}"
  let vi = w.trackedSystem.vehicles[0]
  var qsMz, qsFx: array[2, float]
  for s in 0 .. 1:
    let q = trackedQuasiStatic(vi, s, T(wz), T(0), T(0))
    qsMz[s] = float(q.mz); qsFx[s] = float(q.fx)
  echo &"{$T} firm={firm} belt=±{belt} yaw={wz:.5f} rad/s kinematic={belt/1.1:.5f}"
  echo &"  net mz (test's 'moment')={net:+.1f} N m -> /Steeds={abs(net)/steeds:.4f}"
  echo &"  longitudinal couple={couple:+.1f} N m -> /Steeds={abs(couple)/steeds:.4f}"
  echo &"  lateral-shear moment={lat:+.1f} N m -> /Steeds={abs(lat)/steeds:.4f}   (Steeds muWL/4={steeds:.1f}, mu={mu:.3f})"
  echo &"  quasiStatic mz=[{qsMz[0]:+.1f},{qsMz[1]:+.1f}] fx=[{qsFx[0]:+.1f},{qsFx[1]:+.1f}]"

for firm in [false, true]:
  for belt in [0.3, 0.6, 1.2]:
    probe[float64](firm, belt)
probe[float32](false, 0.6)
probe[float32](true, 0.6)
