## Example: unresolved CFD-DEM fluidized bed (Build Slice 80)
## 576 Hertz-Mindlin grains (d = 2 mm, 1500 kg/m^3) rest in a water column on a
## 2x40x2 MAC grid. Water is then pushed up through the bottom at twice the
## Ergun minimum fluidization velocity, and the bed expands.
import std/[math, strformat]
import nim_physics

proc meanHeight(w: PhysicsWorld[float64]; gh: GranularHandle): float64 =
  for p in w.granular(gh).pos: result += p.y
  result /= float64(w.granular(gh).pos.len)

proc main() =
  let d = 0.002
  let h = 0.004
  var wc = defaultSolverConfig[float64]()
  wc.gravity = vec3(0.0, -9.81, 0.0)
  wc.substeps = 1
  var w = initWorld[float64](wc)
  var ec = defaultEulerianConfig[float64](2, 40, 2, h)
  for s in [0, 1, 4, 5]: ec.boundary[s] = ebPeriodic   # periodic in x and z
  ec.boundary[3] = ebOpen                              # open top
  ec.fluidDensity = 1000.0
  ec.nu = 0.002 / 1000.0
  ec.applyGravity = true
  let fh = w.addEulerianFluid(initEulerianFluid(ec))

  var gc = initGranularConfig[float64]()
  gc.stiffnessScale = 0.1
  var g = initGranularSystem[float64](gc)
  let mat = g.addGranularMaterial(initGranularMaterial(1e6, 0.3, 1500.0, 0.2, 0.5, 0.1))
  for layer in 0 ..< 36:
    for k in 0 ..< 4:
      for i in 0 ..< 4:
        discard g.addGrain(vec3((float(i) + 0.5) * d, (float(layer) + 0.5) * d, (float(k) + 0.5) * d), 0.5 * d, mat)
  discard g.addGranularPlane(zeroVec3[float64](), vec3(0.0, 1.0, 0.0))
  let gh = w.addGranularSystem(g)
  var cfg = initCfdDemConfig[float64](0.002)
  cfg.closure = cdGidaspow
  let ch = w.coupleGranularFluid(gh, fh, cfg)

  let dt = 1.0 / 1000.0
  for _ in 0 ..< 100: w.step(dt)                       # let the packing settle
  let y0 = meanHeight(w, gh)
  var epsBed = 0.0
  let eps = w.voidFraction(ch)
  for j in 5 .. 7:
    for k in 0 ..< 2:
      for i in 0 ..< 2: epsBed += eps[w.eulerian(fh).dims.cellIndex(i, j, k)] / 12.0
  let umf = ergunUmf(1500.0, 1000.0, 0.002, d, 9.81, epsBed)
  let u = 2.0 * umf

  # Superficial inflow u through the bottom face (interstitial u / eps there).
  template f: untyped = w.eulerian(fh)
  let ef = f.porous[0].faceEps[1][f.dims.vIndex(0, 0, 0)]
  f.cfg.wallVelocity[2] = vec3(0.0, u / ef, 0.0)
  for _ in 0 ..< 300: w.step(dt)
  let y1 = meanHeight(w, gh)
  let st = w.cfdDemStats(ch)
  var minEps = 1.0
  for e in w.voidFraction(ch): minEps = min(minEps, e)

  echo &"settled bed: mean grain height {y0*1000:.3f} mm, interior void fraction {epsBed:.4f}"
  echo &"Ergun U_mf = {umf*1000:.4f} mm/s; inflow U = {u*1000:.4f} mm/s"
  echo &"after 0.3 s of inflow: mean grain height {y1*1000:.3f} mm (expansion x{y1/y0:.3f}), min void fraction {minEps:.4f}"
  echo &"continuity residual {st.continuityResidual:.3e} 1/s, last CG iterations {st.cgIters}"
  doAssert y1.classify notin {fcNan, fcInf} and y1 > y0, "bed should expand above U_mf"

main()
