## Slice 71 reference trace helper (not auto-discovered).
## The golden file was produced by this helper on the unmodified baseline.
import std/[math, os, strutils]
import nim_physics
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib

type
  Bytes = object
    data: string
  Scene71*[T] = object
    w*: PhysicsWorld[T]
    fh*: EulerianHandle
    fluid*: bool
    free*: bool
    bodies*: seq[BodyHandle]
    mover*: BodyHandle
    moving*: bool
    name*: string
  Extra71* = object
    calls*: int

proc add[T: SomeFloat](b: var Bytes; x: T) =
  when T is float32:
    let u = cast[uint32](x)
    for i in 0 ..< 4: b.data.add char((u shr (8 * i)) and 255'u32)
  else:
    let u = cast[uint64](x)
    for i in 0 ..< 8: b.data.add char((u shr (8 * i)) and 255'u64)

proc addI(b: var Bytes; x: int) =
  let u = cast[uint64](int64(x))
  for i in 0 ..< 8: b.data.add char((u shr (8 * i)) and 255'u64)

proc addV[T: SomeFloat](b: var Bytes; v: Vec3[T]) =
  b.add v.x; b.add v.y; b.add v.z

proc addM[T: SomeFloat](b: var Bytes; v: MoorVec3[T]) =
  b.add v.x; b.add v.y; b.add v.z

proc v71*[T](x, y, z: float): Vec3[T] = vec3(T(x), T(y), T(z))

proc digest*[T: SomeFloat](s: Scene71[T]): tuple[hash: string, iterations: int] =
  var b: Bytes
  var it = 0
  if s.fluid:
    template f: untyped = s.w.eulerian(s.fh)
    for arr in 0 .. 5:
      case arr
      of 0:
        for x in f.p: b.add x
      of 1:
        for x in f.u: b.add x
      of 2:
        for x in f.v: b.add x
      of 3:
        for x in f.w: b.add x
      of 4:
        for x in f.density: b.add x
      else:
        for x in f.temperature: b.add x
    for k in f.cellKind: b.data.add char(k)
    if f.freeSurface.enabled:
      for x in f.freeSurface.c: b.add x
      for a in 0 .. 2:
        for x in f.freeSurface.ghost[a]: b.add x
      b.add f.freeSurface.stats.liquidVolume
      b.add f.freeSurface.stats.ledgerVolume
    it = f.stats.cgIters
    let lx = float(f.cfg.nx) * float(f.cfg.h)
    let ly = float(f.cfg.ny) * float(f.cfg.h)
    let lz = float(f.cfg.nz) * float(f.cfg.h)
    for p in [[0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [0.0, 0.37, 0.81],
              [0.63, 0.0, 1.0], [0.21, 1.0, 0.0], [0.5, 0.5, 0.5]]:
      b.addV f.sampleVelocity(v71[T](p[0] * lx, p[1] * ly, p[2] * lz))
  for body in s.bodies:
    b.addV s.w.bodyPos(body)
    b.addV s.w.bodyLinVel(body)
    b.addV s.w.bodyAngVel(body)
  for ln in s.w.mooringSystem.lines:
    for k in 0 .. ln.nSegments:
      b.addM ln.pos[k]
      b.addM ln.vel[k]
    for e in 0 ..< ln.nSegments:
      b.add ln.tensionLambda[e]
      b.add ln.segmentTension(e, T(1.0 / 120.0))
    b.addM ln.endA.tension
    b.addM ln.endB.tension
  (sha256Hex(b.data), it)

proc baseWorld[T](): PhysicsWorld[T] =
  var wc = defaultSolverConfig[T]()
  wc.gravity = vec3(T(0), T(0), T(-9.81))
  wc.substeps = 1
  var sc = defaultSleepConfig[T]()
  sc.timeBeforeSleep = T(1e9)
  initWorld[T](wc, sc)

const dt71* = 1.0 / 120.0

proc makeFluid*[T: SomeFloat](regime: string; nx, ny, nz: int): Scene71[T] =
  let h = 0.125
  result.name = regime & "_" & $nx & "x" & $ny & "x" & $nz
  result.w = baseWorld[T]()
  result.fluid = true
  var ec = defaultEulerianConfig[T](nx, ny, nz, T(h))
  ec.fluidDensity = T(1000)
  ec.viscosity = evNone
  if regime == "periodic":
    for i in 0 .. 5: ec.boundary[i] = ebPeriodic
    ec.advection = eaSemiLagrangian
  elif regime == "mixed":
    ec.boundary[0] = ebSolidWall
    ec.boundary[1] = ebOpen
    ec.boundary[2] = ebSolidWall
    ec.boundary[3] = ebSolidWall
    ec.boundary[4] = ebPeriodic
    ec.boundary[5] = ebPeriodic
    ec.wallVelocity[0] = v71[T](0, 0.3, -0.2)
    ec.wallVelocity[2] = v71[T](0.4, 0, 0.1)
    ec.wallVelocity[3] = v71[T](-0.2, 0, 0.3)
  var f = initEulerianFluid[T](ec)
  if regime == "closed":
    for c in 0 ..< f.p.len:
      if c mod 17 == 5 or (nx >= 8 and c mod 29 == 7):
        f.userCellKind[c] = cellSolid
  let amplitude = 0.0
  discard amplitude
  for i in 0 ..< f.u.len:
    f.u[i] = T(0.15 * sin(float(i) * 1.7 + 0.3))
  for i in 0 ..< f.v.len:
    f.v[i] = T(0.12 * cos(float(i) * 1.1 + 0.2))
  for i in 0 ..< f.w.len:
    f.w[i] = T(0.10 * sin(float(i) * 0.9 + 1.0))
  for i in 0 ..< f.p.len:
    f.p[i] = T(0.001 * float((i * 7) mod 11 - 5))
  f.resetCellsFromUser()
  result.fh = result.w.addEulerianFluid(f)
  let coupled = nx == 4 and ny == 5 and nz == 3 and regime == "free"
  if coupled:
    let b = result.w.createSphereBody(T(0.11), v71[T](0.25, 0.32, 0.13),
      mass = T(5.0), linVel = v71[T](0.05, -0.03, 0.02))
    result.w.setEulerianTwoWay(result.fh, b)
    result.bodies.add b
  if regime == "free":
    result.free = true
    result.w.setEulerianFreeSurface(result.fh, defaultFreeSurfaceConfig[T]())
    result.w.fillEulerianLiquid(result.fh, v71[T](0, 0, 0),
      v71[T](float(nx) * h, float(ny) * h, float(nz) * h * 0.62))
  if regime != "periodic" or nx >= 4:
    result.mover = result.w.createSphereBody(T(0.07),
      v71[T](h * 1.5, h * 1.0, h * 0.5), mass = T(1), kind = btKinematic,
      linVel = v71[T](h * 60.0, 0, 0))
    result.bodies.add result.mover
    result.moving = true

proc makeMooring*[T: SomeFloat](): Scene71[T] =
  result.name = "mooring"
  var wc = defaultSolverConfig[T]()
  wc.gravity = v71[T](0, -9.81, 0)
  wc.substeps = 1
  result.w = initWorld[T](wc)
  result.w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(3),
                                 seabedEnabled = true, useMarineEnv = false)
  let segments = [1, 4, 5]
  var count = 0
  for iso in 0 .. 1:
    for damp in 0 .. 2:
      let n = segments[count mod 3]
      var lt = defaultMoorLineType[T]()
      lt.massPerLen = T(20)
      lt.volumePerLen = T(0.012)
      lt.ea = T(2000 + 500 * count)
      lt.dampingBA = T((if damp == 0: 0.0 elif damp == 1: 30.0 else: -0.2))
      lt.addedMassMode = (if iso == 1: mamIsotropicNormal else: mamAnisotropic)
      lt.seabedMuAxial = T(0.3)
      lt.seabedMuTransverse = T(0.5)
      let z = float(count) * 2.0
      var a, b: Vec3[T]
      let span = 2.0
      case count mod 3
      of 0: # submerged, near the seabed
        a = v71[T](0, -2.95, z); b = v71[T](span, -2.9, z)
      of 1: # partially submerged
        a = v71[T](0, -1, z); b = v71[T](0.2, 1, z)
      else: # dry
        a = v71[T](0, 1, z); b = v71[T](span, 1.5, z)
      let distance = sqrt((float(a.x) - float(b.x)) ^ 2 + (float(a.y) - float(b.y)) ^ 2 +
                          (float(a.z) - float(b.z)) ^ 2)
      let length = if count mod 2 == 0: distance * 1.15 else: distance * 0.92
      let ea = moorFixed[T](a)
      var id: int32
      case count mod 4
      of 0:
        id = result.w.addMooringLine(lt, n, T(length), ea, moorFixed[T](b))
      of 1:
        id = result.w.addMooringLine(lt, n, T(length), ea, moorFree[T](b))
      of 2:
        id = result.w.addMooringLine(lt, n, T(length), moorFree[T](a), moorFree[T](b))
      else:
        let body = result.w.createSphereBody(T(0.1), b, mass = T(30))
        result.bodies.add body
        id = result.w.addMooringLine(lt, n, T(length), ea, moorBody[T](body))
      doAssert id >= 0
      # Introduce a slack/stretched mixture and one submerged segment through the surface.
      template ln: untyped = result.w.mooringSystem.lines[int(id)]
      for k in 0 .. ln.nSegments:
        if k > 0 and k < ln.nSegments:
          ln.pos[k].z += T(0.03 * float(k))
        ln.vel[k] = moorVec3(T(0.02), T(-0.01 * float(k mod 2)), T(0))
      inc count
  # A single-node line positioned exactly at the water surface gives partial submergence.
  var lt = defaultMoorLineType[T]()
  lt.ea = T(3000)
  discard result.w.addMooringLine(lt, 1, T(0.8), moorFixed[T](v71[T](0, 0, 40)),
                                  moorFree[T](v71[T](1, 0, 40)))

proc prepare*[T: SomeFloat](s: var Scene71[T]; step: int) =
  if s.fluid and s.moving:
    let p = s.w.bodyPos(s.mover)
    discard p
  if s.free and step == 2:
    # Change free-surface topology by adding a separated droplet.
    var fractions = s.w.eulerian(s.fh).freeSurface.c
    let top = fractions.high - 1
    fractions[top] = T(0.8)
    s.w.eulerian(s.fh).setEulerianLiquidFractions(fractions)
  if not s.fluid and step > 0:
    for i in 0 ..< s.w.mooringSystem.lines.len:
      s.w.mooringSystem.lines[i].lineType.ea *= T(if step mod 2 == 1: 1.25 else: 0.8)
      var d = s.w.mooringSystem.lines[i].lineType.dampingBA
      if d == T(0): d = T(5)
      elif d > T(0) and step == 3: d = T(-0.1)
      else: d *= T(0.9)
      s.w.mooringSystem.lines[i].lineType.dampingBA = d

proc advance*[T: SomeFloat](s: var Scene71[T]; step, threads: int) =
  s.prepare(step)
  discard threads

proc runScene*[T: SomeFloat](s: var Scene71[T]; threads: int; transactional = false;
                             steps = 4): seq[string] =
  var pool: ForkJoinPool
  if threads > 0: pool = initForkJoinPool(threads)
  defer:
    if threads > 0: pool.shutdown()
  for step in 0 ..< steps:
    s.prepare(step)
    if threads > 0:
      s.w.stepParallel(T(dt71), pool)
    elif transactional:
      let d = s.w.tryStep(T(dt71))
      doAssert d.isOk, s.name & ": tryStep failed: " & $d
    else:
      s.w.step(T(dt71))
    let (h, it) = s.digest()
    let mode = if threads > 0: "parallel" & $threads elif transactional: "try" else: "serial"
    result.add [$T, mode, s.name, $ (step + 1), $it, h].join("\t")

proc applyExtra*[T: SomeFloat](op: var Extra71; x: openArray[T]; y: var openArray[T]) =
  inc op.calls
  for i in 0 ..< x.len:
    if not x[i].isNaN: y[i] += T(0.125) * x[i]

proc kernelMask*(n, kind: int; seed = 0): seq[uint8] =
  result = newSeq[uint8](n)
  for c in 0 ..< n:
    case kind
    of 0: result[c] = cellFluid
    of 1:
      let q = (c * 7 + seed * 3) mod 11
      result[c] = (if q == 0: cellSolid elif q == 1 or q == 2: cellOpen
                   elif q == 3 and seed > 0: 7'u8 else: cellFluid)
    of 2: result[c] = (if c mod 3 == 0: cellSolid else: cellFluid)
    of 3: result[c] = cellSolid
    of 4: result[c] = cellOpen
    of 5: result[c] = (if c == n div 2: cellFluid else: cellSolid)
    else: discard

proc kernelTraces*[T: SomeFloat](): seq[string] =
  var scratch: CgScratch[T]
  let grids = [[1, 1, 1], [2, 3, 4], [4, 5, 3], [8, 8, 8]]
  for gi, dims in grids:
    for regime in 0 .. 2:
      var g = GridDims(nx: dims[0], ny: dims[1], nz: dims[2])
      if regime == 1:
        g.periodic = [true, true, true]
      elif regime == 2:
        g.periodic = [false, false, true]
        g.openSide = [false, true, false, false, false, false]
      let n = g.cellCount
      scratch.r.setLen(n); scratch.d.setLen(n); scratch.q.setLen(n)
      for kind in 0 .. 5:
        let mask = kernelMask(n, kind, seed = (gi + regime) mod 2)
        var rhs = newSeq[T](n)
        var x = newSeq[T](n)
        for c in 0 ..< n:
          rhs[c] = (if mask[c] == cellFluid: T(float((c * 5) mod 9 - 4)) else: T(0))
          x[c] = (if c mod 2 == 0: T(-0.0) else: T(0.01 * float(c mod 5)))
        var y = newSeq[T](n)
        var xp = x
        for c in 0 ..< n:
          if mask[c] != cellFluid: xp[c] = T(NaN)
        applyPoisson(g, mask, xp, y)
        var b: Bytes
        for value in y: b.add value
        var iterations: seq[string]
        for solver in 0 .. 2:
          var xs = x
          var r: CgResult[T]
          if solver == 0:
            r = cgSolve(g, mask, rhs, xs, T(1e-4), 100, scratch)
          elif solver == 1:
            var op = NoExtraOp()
            r = cgSolveOp(g, mask, rhs, xs, T(1e-4), 100, scratch, op)
          else:
            # Extra operator reads every cell, so keep nonfluid values finite.
            var op = Extra71()
            for c in 0 ..< n:
              if mask[c] != cellFluid: xs[c] = T(0)
            r = cgSolveOp(g, mask, rhs, xs, T(1e-4), 100, scratch, op)
          iterations.add $r.iterations
          for value in xs: b.add value
          b.add r.relResidual
        result.add [$T, "kernel", "g" & $dims[0] & "x" & $dims[1] & "x" & $dims[2] &
                    "_r" & $regime & "_m" & $kind, "0", iterations.join(","), sha256Hex(b.data)].join("\t")

type FluidCase* = tuple[regime: string, nx, ny, nz: int]

proc fluidCases*(): seq[FluidCase] =
  for r in ["closed", "periodic", "mixed", "free"]:
    result.add (regime: r, nx: 4, ny: 5, nz: 3)
  for r in ["closed", "free"]:
    result.add (regime: r, nx: 3, ny: 4, nz: 3)
    result.add (regime: r, nx: 8, ny: 8, nz: 8)

proc serialTraces*[T: SomeFloat](): seq[string] =
  for c in fluidCases():
    var s = makeFluid[T](c.regime, c.nx, c.ny, c.nz)
    result.add s.runScene(0)
  var m = makeMooring[T]()
  result.add m.runScene(0)
  result.add kernelTraces[T]()

proc parallelTraces*[T: SomeFloat](): seq[string] =
  for mode in [1, 4, -1]:
    let threads = max(0, mode)
    for r in ["closed", "free"]:
      var s = makeFluid[T](r, 4, 5, 3)
      result.add s.runScene(threads, transactional = mode < 0)
    var m = makeMooring[T]()
    result.add m.runScene(threads, transactional = mode < 0)

proc allTraces*(): seq[string] =
  result.add serialTraces[float32]()
  result.add serialTraces[float64]()
  result.add parallelTraces[float32]()
  result.add parallelTraces[float64]()

when isMainModule:
  let lines = allTraces()
  if paramCount() >= 2:
    writeFile(paramStr(1), "# Slice 71 baseline traces generated at commit " & paramStr(2) &
      "\n# precision\tmode\tscene\tstep\tcg_iterations\tsha256(raw bits)\n" & lines.join("\n") & "\n")
  else:
    for l in lines: echo l
