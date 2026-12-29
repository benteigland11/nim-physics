## Slice 71 runtime benchmark for exact Poisson, mooring and boundary-sampling kernels.
import std/[monotimes, os, strutils, math, times]
import nim_physics

proc elapsed(t: MonoTime): float = float(inNanoseconds(getMonoTime() - t)) / 1e6

proc world(): PhysicsWorld[float64] =
  var wc = defaultSolverConfig[float64]()
  wc.substeps = 1
  initWorld[float64](wc)

proc fluidBench(regime: string): float =
  var w = world()
  var ec = defaultEulerianConfig[float64](12, 12, 12, 0.1)
  ec.viscosity = evNone
  if regime == "mixed":
    ec.boundary = [ebSolidWall, ebOpen, ebSolidWall, ebSolidWall, ebSolidWall, ebOpen]
    ec.wallVelocity[0] = vec3(0.0, 0.2, 0.1)
  var f = initEulerianFluid(ec)
  if regime == "closed":
    for c in 0 ..< f.p.len:
      if c mod 23 == 4: f.userCellKind[c] = cellSolid
  for i in 0 ..< f.u.len: f.u[i] = 0.2 * sin(float(i) * 0.37)
  for i in 0 ..< f.v.len: f.v[i] = 0.2 * cos(float(i) * 0.21)
  f.resetCellsFromUser()
  let h = w.addEulerianFluid(f)
  if regime == "free":
    w.setEulerianFreeSurface(h, defaultFreeSurfaceConfig[float64]())
    w.fillEulerianLiquid(h, vec3(0.0, 0.0, 0.0), vec3(1.2, 1.2, 0.65))
  for _ in 0 ..< 2: w.step(1.0 / 120.0)
  let t = getMonoTime()
  for _ in 0 ..< 12: w.step(1.0 / 120.0)
  result = elapsed(t)

proc moorBench(): float =
  var wc = defaultSolverConfig[float64]()
  wc.substeps = 1
  var w = initWorld[float64](wc)
  w.setMooringEnvironment(waterY = 0.0, rho = 1025.0, depth = 3.0,
                          seabedEnabled = true, useMarineEnv = false)
  for i in 0 ..< 8:
    var lt = defaultMoorLineType[float64]()
    lt.ea = 5000.0
    lt.dampingBA = (if i mod 2 == 0: 20.0 else: -0.1)
    discard w.addMooringLine(lt, 20, 1.9, moorFixed(vec3(0.0, 0.0, float(i))),
                             moorFree(vec3(2.0, 0.5, float(i))))
  for _ in 0 ..< 2: w.step(1.0 / 120.0)
  let t = getMonoTime()
  for _ in 0 ..< 40: w.step(1.0 / 120.0)
  elapsed(t)

proc poissonBench(): float =
  let g = GridDims(nx: 24, ny: 24, nz: 24)
  let n = g.cellCount
  var mask = newSeq[uint8](n)
  var rhs, x = newSeq[float64](n)
  for c in 0 ..< n:
    if c mod 19 == 0: mask[c] = cellSolid
    elif c mod 31 == 0: mask[c] = cellOpen
    rhs[c] = sin(float(c))
  var s = initCgScratch[float64](g)
  discard cgSolve(g, mask, rhs, x, 1e-8, 30, s)
  let t = getMonoTime()
  for _ in 0 ..< 10:
    for c in 0 ..< n: x[c] = 0
    discard cgSolve(g, mask, rhs, x, 1e-8, 30, s)
  elapsed(t)

proc sampleBench(): float =
  let ec0 = 16
  var ec = defaultEulerianConfig[float64](ec0, ec0, ec0, 1.0 / 16.0)
  var f = initEulerianFluid(ec)
  for i in 0 ..< f.u.len: f.u[i] = sin(float(i))
  for i in 0 ..< f.w.len: f.w[i] = cos(float(i))
  var acc = 0.0
  let t = getMonoTime()
  for i in 0 ..< 400000:
    let a = float(i mod 101) / 100.0
    let p = (if i mod 3 == 0: vec3(0.01, a, 0.5)
             elif i mod 3 == 1: vec3(a, 0.99, 0.01)
             else: vec3(a, 0.5, 0.02))
    let v = f.sampleVelocity(p)
    acc += v.x + v.y + v.z
  result = elapsed(t)
  if acc.isNaN: echo acc

when isMainModule:
  let which = if paramCount() > 0: paramStr(1) else: "all"
  proc emit(name: string; value: float) =
    echo name, "\t", formatFloat(value, ffDecimal, 3)
  if which in ["all", "poisson"]:
    emit("poisson_cg", poissonBench())
    emit("world_closed", fluidBench("closed"))
    emit("world_free", fluidBench("free"))
  if which in ["all", "mooring"]:
    emit("world_mooring", moorBench())
  if which in ["all", "sampling"]:
    emit("boundary_sampling", sampleBench())
    emit("world_mixed", fluidBench("mixed"))
