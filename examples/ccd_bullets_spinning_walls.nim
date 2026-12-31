
## Example: fast spinning bullet spheres ricocheting between
## 1 cm thin walls, plus spinning spheres sliding down beside a wall (Build Slice 81).
## Runs float32 and float64 through PhysicsWorld.step and stepParallel, and repeats
## the serial runs to verify bit-identical results.
import std/[math, strformat, strutils, os]
import nim_physics

const WallFace = 1.98

type CcdRangeReport* = object
  steps*, nonfinite*, tunneled*, wallImpacts*: int
  e0*, eFinal*, maxRatio*: float
  maxPenetration*: float
  sliderMinTravel*: float
  hash*: uint64

func fin(x: float): bool = x == x and abs(x) != Inf

proc mechEnergy*[T: SomeFloat](w: PhysicsWorld[T]): float =
  for i in 0 ..< w.arena.sims.len:
    let s = w.arena.sims[i]
    if s.kind != btDynamic: continue
    let st = w.arena.states[i]
    let m = 1.0 / float(st.invMass)
    let om = rotate(conj(s.rot), st.angVel)
    var rot = 0.0
    rot += float(om.x) * float(om.x) / float(s.invInertiaBody.x)
    rot += float(om.y) * float(om.y) / float(s.invInertiaBody.y)
    rot += float(om.z) * float(om.z) / float(s.invInertiaBody.z)
    result += 0.5 * m * float(dot(st.linVel, st.linVel)) + 0.5 * rot + m * 9.81 * float(s.pos.y)

proc buildCcdRange*[T: SomeFloat](order = soCanonical): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 4
  cfg.solveOrder = order
  result = initWorld[T](cfg = cfg, initialBodyCap = 64)
  result.reserveScratch(64, 256, 512)
  var floorDef = defaultBodyDef[T](boxShape(vec3(T(10), T(0.5), T(10))), btStatic, pos = vec3(T(0), T(-0.5), T(0)))
  floorDef.restitution = T(0.2)
  discard result.createBody(floorDef)
  for sx in [1.0, -1.0]:
    var wd = defaultBodyDef[T](boxShape(vec3(T(0.005), T(3.0), T(8.0))), btStatic,
      pos = vec3(T(sx * (WallFace + 0.005)), T(3.0), T(0)))
    wd.restitution = T(0.8); wd.friction = T(0.2)
    discard result.createBody(wd)
  for sz in [1.0, -1.0]:
    var wd = defaultBodyDef[T](boxShape(vec3(T(2.1), T(3.0), T(0.005))), btStatic,
      pos = vec3(T(0), T(3.0), T(sz * (8.0 + 0.005))))
    wd.restitution = T(0.8); wd.friction = T(0.2)
    discard result.createBody(wd)

  var roof = defaultBodyDef[T](boxShape(vec3(T(2.1), T(0.01), T(8.1))), btStatic,
    pos = vec3(T(0), T(6.0), T(0)))
  roof.restitution = T(0.8); roof.friction = T(0.2)
  discard result.createBody(roof)

  let speeds = [10.0, 30.0, 60.0]
  # 20 fast, spinning spheres launched at 10, 30 and 60 m/s.
  for k in 0 ..< 20:
    let sh = sphereShape(T(0.05))
    let z = T(k mod 4) * T(0.6) - T(0.9)
    let y = T(0.6) + T(k div 4) * T(0.5)
    let dir = if (k and 1) == 0: T(1) else: T(-1)
    var bd = defaultBodyDef[T](sh, btDynamic, pos = vec3(T(0), y, z), mass = T(0.05))
    bd.linVel = vec3(dir * T(speeds[k mod 3]), T(0.5), T(0))
    bd.angVel = vec3(T(5 * (k mod 3)), T(20), T(if (k and 1) == 0: 40 else: -40))
    bd.restitution = T(0.8); bd.friction = T(0.1); bd.ccdEnabled = true
    discard result.createBody(bd)

  # Four spinning spheres starting a few micrometres to a millimetre from the right wall.
  let gaps = [1e-5, 5e-5, 1e-4, 1e-3]
  for k in 0 ..< 4:
    var bd = defaultBodyDef[T](sphereShape(T(0.05)), btDynamic,
      pos = vec3(T(WallFace - 0.05 - gaps[k]), T(3.0), T(3.0 + float(k))), mass = T(0.05))
    bd.linVel = vec3(T(0), T(0), T(0.4))
    bd.angVel = vec3(T(0), T(0), T(30.0 * float(k + 1)))
    bd.restitution = T(0.3); bd.friction = T(0.1); bd.ccdEnabled = true
    discard result.createBody(bd)

func extent[T: SomeFloat](s: BodySim[T]; dir: Vec3[T]): float =
  float(dot(s.pos, dir)) + float(dot(supportLocal(s.shape, rotate(conj(s.rot), dir)),
                                      rotate(conj(s.rot), dir)))


proc runCcdRange*[T: SomeFloat](steps = 1800; workers = 0; order = soCanonical): CcdRangeReport =
  var w = buildCcdRange[T](order)
  var pool: ForkJoinPool
  if workers > 0: pool = initForkJoinPool(workers)
  defer:
    if workers > 0: pool.shutdown()
  let dt = T(1.0 / 60.0)
  result.e0 = mechEnergy(w)
  result.sliderMinTravel = Inf
  var sliderStart: seq[Vec3[T]]
  for i in 26 .. 29: sliderStart.add(w.arena.sims[i].pos)
  var h = 14695981039346656037'u64
  for stepIdx in 1 .. steps:
    var before: seq[T]
    before.setLen(w.arena.sims.len)
    for i in 0 ..< w.arena.sims.len: before[i] = w.arena.states[i].linVel.x
    if workers > 0: w.stepParallel(dt, pool) else: w.step(dt)
    for i in 0 ..< w.arena.sims.len:
      let s = w.arena.sims[i]
      if s.kind != btDynamic: continue
      let st = w.arena.states[i]
      var ok = true
      for x in [s.pos.x, s.pos.y, s.pos.z, s.rot.x, s.rot.y, s.rot.z, s.rot.w,
                st.linVel.x, st.linVel.y, st.linVel.z, st.angVel.x, st.angVel.y, st.angVel.z]:
        if not fin(float(x)): ok = false
      if not ok:
        inc result.nonfinite
        continue
      let px = float(s.pos.x)
      let py = float(s.pos.y)
      let pz = float(s.pos.z)
      if abs(px) > WallFace + 0.005 or abs(pz) > 8.005 or py < 0.0 or py > 5.99:
        inc result.tunneled
      let ex = max(s.extent(vec3(T(1), T(0), T(0))), s.extent(vec3(T(-1), T(0), T(0)))) - WallFace
      let ez = max(s.extent(vec3(T(0), T(0), T(1))), s.extent(vec3(T(0), T(0), T(-1)))) - 8.0
      let ey = s.extent(vec3(T(0), T(-1), T(0)))
      let ec = s.extent(vec3(T(0), T(1), T(0))) - 5.99
      result.maxPenetration = max(result.maxPenetration, max(max(ex, ec), max(ez, ey)))
      if before[i] * st.linVel.x < T(0) and abs(px) > WallFace - 0.3:
        inc result.wallImpacts
    let e = mechEnergy(w)
    if not fin(e):
      inc result.nonfinite
      break
    result.eFinal = e
    result.maxRatio = max(result.maxRatio, e / result.e0)
    h = (h xor worldStateHash(w)) * 1099511628211'u64
    result.steps = stepIdx
    if stepIdx == 30:
      for k in 0 ..< 4:
        let travel = float(sliderStart[k].y - w.arena.sims[26 + k].pos.y)
        result.sliderMinTravel = min(result.sliderMinTravel, travel)
  result.hash = h

proc checkCcdRange*(label: string; r: CcdRangeReport) =
  echo &"{label}: steps={r.steps} duration={float(r.steps) / 60.0:.1f}s nonfinite={r.nonfinite} " &
    &"E0={r.e0:.4f}J Efinal={r.eFinal:.4f}J Emax/E0={r.maxRatio:.6f} " &
    &"tunneled={r.tunneled} maxPenetration={r.maxPenetration * 1000.0:.4f}mm " &
    &"wallRebounds={r.wallImpacts} sliderDrop30={r.sliderMinTravel:.4f}m hash={r.hash.toHex}"
  doAssert r.nonfinite == 0, label & ": non-finite state"
  doAssert r.tunneled == 0, label & ": body escaped the enclosure"
  doAssert r.maxRatio <= 1.0 + 1e-3, label & ": energy increased"
  doAssert r.maxPenetration <= 0.005, label & ": penetration deeper than the 1 cm wall's half thickness"
  doAssert r.wallImpacts >= 20, label & ": too few rebounds"
  if r.steps >= 30:
    # Free fall over 0.5 s drops about 1.226 m.
    doAssert r.sliderMinTravel >= 0.5 * 0.5 * 9.81 * 0.25, label & ": sliding sphere stalled"

proc verifyCcdRange*[T: SomeFloat](steps = 1800) =
  let a = runCcdRange[T](steps)
  checkCcdRange(&"{$T} serial", a)
  let b = runCcdRange[T](steps)
  checkCcdRange(&"{$T} serial rerun", b)
  doAssert a.hash == b.hash, "serial rerun differs"
  let p = runCcdRange[T](steps, workers = 4)
  checkCcdRange(&"{$T} parallel 4", p)
  doAssert a.hash == p.hash, "parallel run differs"
  let s = runCcdRange[T](steps, order = soColoredSimd)
  checkCcdRange(&"{$T} SIMD", s)
  let sp = runCcdRange[T](steps, workers = 8, order = soColoredSimd)
  checkCcdRange(&"{$T} SIMD parallel 8", sp)
  doAssert s.hash == sp.hash, "SIMD parallel run differs"

when isMainModule:
  let steps = if paramCount() > 0: parseInt(paramStr(1)) else: 1800
  verifyCcdRange[float32](steps)
  verifyCcdRange[float64](steps)
