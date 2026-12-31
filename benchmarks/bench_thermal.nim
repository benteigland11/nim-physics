## Build Slice 78 benchmark: 1,000-box pile, thermal off vs on (-d:release --mm:arc).
## Run: nim c -r -d:release --mm:arc --path:src benchmarks/bench_thermal.nim
import std/[monotimes, times, strformat, algorithm]
import nim_physics

proc build(thermal: bool): PhysicsWorld[float64] =
  var cfg = defaultSolverConfig[float64]()
  cfg.enableSleeping = false
  result = initWorld[float64](cfg = cfg, initialBodyCap = 1100)
  let floor = result.createStaticBox(vec3(30.0, 0.5, 30.0), vec3(0.0, -0.5, 0.0))
  if thermal: result.setThermal(floor, defaultThermalMaterial[float64](), 290.0)
  for i in 0 ..< 1000:
    let x = float(i mod 10) * 0.21 - 1.0
    let z = float((i div 10) mod 10) * 0.21 - 1.0
    let y = 0.1 + float(i div 100) * 0.21
    let b = result.createBoxBody(vec3(0.1, 0.1, 0.1), vec3(x, y, z), mass = 1.0)
    if thermal: result.setThermal(b, defaultThermalMaterial[float64](), 300.0 + float(i mod 13))

proc median(xs: var seq[float]): float =
  xs.sort()
  xs[xs.len div 2]

for thermal in [false, true]:
  var w = build(thermal)
  for _ in 0 ..< 60: w.step(1.0 / 60.0)
  var samples: seq[float]
  for _ in 0 ..< 120:
    let t0 = getMonoTime()
    w.step(1.0 / 60.0)
    samples.add float(inNanoseconds(getMonoTime() - t0)) * 1e-6
  let label = if thermal: "on " else: "off"
  echo &"thermal_pile (1000 boxes, f64, serial) thermal {label}: median {median(samples):.3f} ms/step"
