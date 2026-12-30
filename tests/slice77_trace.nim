## Slice 77 world-only trace helper (not auto-discovered).
## Uses only APIs present at the Slice 76 baseline, so the golden file can be
## generated before optimizing the engine.
import std/[math, os, strutils]
import nim_physics
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib
import ./slice71_world_trace
import ./slice70_free_surface_gates
import ./slice75_gates
import ./slice76_gates

type
  Raw77* = object
    data*: string
  Scene77*[T] = object
    w*: PhysicsWorld[T]
    pbf*: PbfFluidSystem[T]
    hasPbf*: bool

const
  scenes77* = ["rigid_stack", "pbf_mooring", "eulerian_two_way", "free_surface_walls",
               "hydroelastic", "periodic_eulerian"]
  modes77* = ["serial", "parallel1", "parallel4", "try"]
  dt77* = 1.0 / 120.0

proc raw*[X](r: var Raw77; x: X) =
  when X is float32:
    let u = cast[uint32](x)
    for i in 0 ..< 4: r.data.add char((u shr (8*i)) and 255'u32)
  elif X is float64:
    let u = cast[uint64](x)
    for i in 0 ..< 8: r.data.add char((u shr (8*i)) and 255'u64)
  elif X is string:
    r.raw x.len
    r.data.add x
  elif X is distinct:
    r.raw distinctBase(X)(x)
  elif X is enum or X is bool or X is char:
    r.raw int64(ord(x))
  elif X is SomeInteger:
    let u = cast[uint64](int64(x))
    for i in 0 ..< 8: r.data.add char((u shr (8*i)) and 255'u64)
  elif X is seq or X is array:
    r.raw x.len
    for e in x: r.raw e
  elif X is object or X is tuple:
    for k, v in fieldPairs(x):
      r.data.add k
      r.raw v
  else:
    {.error: "unsupported raw trace type".}

proc diagnosticText77*(d: NumericalDiagnostic): string =
  result = $d.fault & "/" & $d.phase & "/" & $d.subsystem & "/" & $d.index & "/" &
           $d.subIndex & "/" & $d.rollback
  if d.field != nil: result.add "/" & $d.field
  if d.component != nil: result.add "/" & $d.component

proc state77*[T: SomeFloat](s: Scene77[T]): string =
  var r: Raw77
  template w: untyped = s.w
  r.raw w.arena.states.len
  for i in 0 ..< w.arena.states.len:
    r.raw w.arena.states[i]
    r.raw w.arena.sims[i].pos
    r.raw w.arena.sims[i].rot
  for f in w.eulerianFluids:
    r.raw f.p
    r.raw f.u
    r.raw f.v
    r.raw f.w
    r.raw f.density
    r.raw f.temperature
    r.raw f.cellKind
    r.raw f.stats
    r.raw f.twoWay
    r.raw f.time
    if f.freeSurface.enabled:
      r.raw f.freeSurface.c
      r.raw f.freeSurface.ghost
      r.raw f.freeSurface.solid
      r.raw f.freeSurface.stats
      r.raw f.freeSurface.bodies
  for ln in w.mooringSystem.lines:
    r.raw ln
  if w.hydro.count > 0:
    # Cumulative counters restart when a snapshot is restored.
    r.raw [w.hydro.stats.patches, w.hydro.stats.rows, w.hydro.stats.fallbacks,
           w.hydro.stats.saturations]
  if s.hasPbf:
    r.raw s.pbf.pos
    r.raw s.pbf.vel
    for i in 0 ..< s.pbf.pos.len:
      if i < s.pbf.scratch.rho.len: r.raw s.pbf.scratch.rho[i]
      r.raw s.pbf.fluidPressureAt(i, T(dt77))
  r.data

proc digest77*[T: SomeFloat](s: Scene77[T]): string = sha256Hex(s.state77)

proc make77*[T: SomeFloat](name: string): Scene77[T] =
  case name
  of "rigid_stack":
    result.w = world76[T](substeps = 2)
    discard result.w.floor76()
    for i in 0 ..< 4:
      discard result.w.box76([0.2, 0.2, 0.1], 2.0,
        vec3(T(0.01 * float(i)), T(0), T(0.1 + 0.2 * float(i))), 0.0)
  of "pbf_mooring":
    result.w = makeMooring[T]().w
    ## PhysicsWorld has no embedded PBF system; the PBF solver advances beside it.
    var cfg = defaultPbfConfig[T](T(0.1))
    cfg.iterations = 3
    result.pbf = initPbfFluid[T](cfg, 64)
    result.pbf.addFluidBox(zeroVec3[T](), 3, 3, 3, vel = vec3(T(0.1), T(0), T(-0.05)))
    result.hasPbf = true
  of "eulerian_two_way":
    ## Single-phase two-way coupling, alongside the reused Slice 71 closed scene.
    var ec = defaultEulerianConfig[T](4, 5, 3, T(0.125))
    ec.fluidDensity = T(1000)
    ec.viscosity = evNone
    var base = makeFluid[T]("closed", 4, 5, 3)
    var f = initEulerianFluid[T](ec)
    for i in 0 ..< f.u.len: f.u[i] = T(0.15 * sin(float(i) * 1.7 + 0.3))
    for i in 0 ..< f.v.len: f.v[i] = T(0.12 * cos(float(i) * 1.1 + 0.2))
    for i in 0 ..< f.w.len: f.w[i] = T(0.10 * sin(float(i) * 0.9 + 1.0))
    f.resetCellsFromUser()
    let h = base.w.addEulerianFluid(f)
    let b = base.w.createSphereBody(T(0.11), vec3(T(0.25), T(0.32), T(0.13)),
      mass = T(5.0), linVel = vec3(T(0.05), T(-0.03), T(0.02)))
    base.w.setEulerianTwoWay(h, b)
    result.w = base.w
  of "free_surface_walls":
    ## Slice 75 resting walls and, in the same world, Slice 73 default walls.
    var a = make75[T](6, 4, 6, 0.125)
    discard a.cube70(v[T](0.20, 0.22, 0.30), 0.22, 0.7)
    a.pool70(0.42)
    var b = make70[T](5, 4, 5, 0.125, periodic = [true, false, false])
    discard b.sphere70(v[T](0.3, 0.25, 0.3), 0.12, 0.6, kind = btKinematic)
    b.pool70(0.35, x0 = 0.0, x1 = 0.5)
    result.w = a.w
    discard result.w.addEulerianFluid(b.w.eulerian(b.fh))
  of "hydroelastic":
    result.w = world76[T]()
    result.w.scene76()
  of "periodic_eulerian":
    result.w = makeFluid[T]("periodic", 5, 4, 3).w
  else:
    raise newException(ValueError, "unknown Slice 77 scene: " & name)

proc advance77*[T: SomeFloat](s: var Scene77[T]; mode: string; pool: var ForkJoinPool) =
  let dt = T(dt77)
  case mode
  of "serial": s.w.step(dt)
  of "parallel1", "parallel4": s.w.stepParallel(dt, pool)
  of "try":
    let d = s.w.tryStep(dt)
    doAssert d.isOk, "tryStep failed: " & diagnosticText77(d)
  else: raise newException(ValueError, "unknown mode: " & mode)
  if s.hasPbf:
    if mode in ["parallel1", "parallel4"]:
      s.pbf.stepParallel(dt, pool)
    else:
      s.pbf.step(dt)

proc row77*[T: SomeFloat](s: Scene77[T]; mode, name: string; step: string): string =
  [$T, mode, name, step, s.digest77].join("\t")

proc threads77*(mode: string): int =
  if mode == "parallel1": 1 elif mode == "parallel4": 4 else: 0

proc run77*[T: SomeFloat](name, mode: string): seq[string] =
  var s = make77[T](name)
  let n = threads77(mode)
  var pool: ForkJoinPool
  if n > 0: pool = initForkJoinPool(n)
  defer:
    if n > 0: pool.shutdown()
  for step in 1 .. 12:
    if name == "free_surface_walls" and step == 4:
      for fi in 0 ..< s.w.eulerianFluids.len:
        var fractions = s.w.eulerianFluids[fi].freeSurface.c
        for ci in countdown(fractions.high, 0):
          if s.w.eulerianFluids[fi].freeSurface.solid[ci] == 0 and
             s.w.eulerianFluids[fi].cellKind[ci] != cellSolid:
            fractions[ci] = T(0.8)
            break
        s.w.eulerianFluids[fi].setEulerianLiquidFractions(fractions)
    elif name == "pbf_mooring":
      s.w.mooringSystem.lines[1].lineType.ea *= T(if step mod 2 == 0: 1.01 else: 0.99)
    s.advance77(mode, pool)
    result.add s.row77(mode, name, $step)

proc snapshot77*[T: SomeFloat](name: string): seq[string] =
  var s = make77[T](name)
  var pool: ForkJoinPool
  for _ in 1 .. 3: s.advance77("serial", pool)
  let saved = saveWorldBytes(s.w)
  if saved.error != seOk:
    result.add [$T, "snapshot", name, "refused", $saved.error].join("\t")
    return
  let loaded = loadWorldBytes[T](saved.data)
  doAssert loaded.error == seOk, name & ": snapshot load failed: " & $loaded.error
  var restored = s
  restored.w = loaded.world
  for step in 1 .. 4:
    s.advance77("serial", pool)
    restored.advance77("serial", pool)
    doAssert s.state77 == restored.state77, name & ": snapshot continuation differs at " & $step
    result.add restored.row77("snapshot", name, $step)

proc fault77*[T: SomeFloat](name: string; fluidFault: bool; transactional: bool): string =
  var s = make77[T](name)
  var pool: ForkJoinPool
  if not fluidFault:
    var dynamic = false
    for st in s.w.arena.states:
      if st.invMass > T(0): dynamic = true
    if not dynamic:
      discard s.w.createSphereBody(T(0.02), vec3(T(-5), T(-5), T(-5)), mass = T(1))
  for _ in 1 .. 2: s.advance77("serial", pool)
  if fluidFault:
    s.w.eulerianFluids[0].u[s.w.eulerianFluids[0].u.len div 2] = T(NaN)
  else:
    var idx = -1
    for i in 0 ..< s.w.arena.states.len:
      if s.w.arena.states[i].invMass > T(0):
        idx = i
        break
    doAssert idx >= 0
    s.w.arena.sims[idx].pos.x = T(NaN)
  var status = "none"
  try:
    if transactional:
      let d = s.w.tryStep(T(dt77))
      status = diagnosticText77(d)
    else:
      s.w.step(T(dt77))
  except NumericalError as e:
    status = "raised:" & diagnosticText77(e.diagnostic)
  except CatchableError as e:
    status = "raised:" & $e.name & ":" & e.msg
  let mode = if transactional: "fault-try" else: "fault-step"
  let kind = if fluidFault: "fluid-nan" else: "body-nan"
  [$T, mode, name, kind, status & "|" & s.digest77].join("\t")

proc traces77*[T: SomeFloat](): seq[string] =
  for name in scenes77:
    for mode in modes77:
      result.add run77[T](name, mode)
    result.add snapshot77[T](name)
  for name in ["eulerian_two_way", "free_surface_walls", "periodic_eulerian", "hydroelastic"]:
    for transactional in [false, true]:
      if name != "hydroelastic":
        result.add fault77[T](name, true, transactional)
      result.add fault77[T](name, false, transactional)

proc allTraces77*(): seq[string] =
  result.add traces77[float32]()
  result.add traces77[float64]()

when isMainModule:
  let lines = allTraces77()
  if paramCount() >= 3:
    writeFile(paramStr(1), "# Slice 77 baseline world traces generated at commit " & paramStr(2) &
      "\n# command: " & paramStr(3) &
      "\n# precision\tmode\tscene\tstep\tsha256(raw bits) or fault diagnostic\n" &
      lines.join("\n") & "\n")
  else:
    for l in lines: echo l
