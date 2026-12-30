## Short Slice 77 kernel benchmark. Build with -d:s77BenchBaseline on the
## baseline after adding the sampling wrapper used by cycle307_paired.py.
import std/[os, strutils, times, monotimes, math]
import nim_physics
import nim_physics/fluid/eulerian_grid
import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib
when defined(s77BenchStats):
  import std/json
  import cg/universal_bench_stats_nim/src/bench_stats_lib

proc bits[T: SomeFloat](x: T): uint64 =
  when T is float32: uint64(cast[uint32](x))
  else: cast[uint64](x)

var sinkValue = 0'u64

proc poisson[T: SomeFloat]() =
  let g = GridDims(nx: 16, ny: 12, nz: 10, openSide: [true, false, false, false, false, false])
  let n = g.cellCount
  var mask = newSeq[uint8](n)
  var rhs = newSeq[T](n)
  var x = newSeq[T](n)
  for i in 0 ..< n: rhs[i] = T((i * 37) mod 101 - 50) / T(50)
  var s = initCgScratch[T](g)
  let tol = if T is float32: T(1e-4) else: T(1e-8)
  discard cgSolve(g, mask, rhs, x, tol, 60, s)
  let start = getMonoTime()
  for rep in 0 ..< 12:
    for i in 0 ..< n: x[i] = T(0)
    let r = cgSolve(g, mask, rhs, x, tol, 60, s)
    sinkValue = sinkValue xor uint64(r.iterations)
  let elapsed = float((getMonoTime() - start).inNanoseconds) / 1e6
  for v in x: sinkValue = sinkValue + bits(v)
  echo formatFloat(elapsed / 12.0, ffDecimal, 6), "\t", sinkValue

proc sampling[T: SomeFloat]() =
  var ec = defaultEulerianConfig[T](8, 8, 8, T(0.25))
  var f = initEulerianFluid[T](ec)
  for i in 0 ..< f.u.len: f.u[i] = T(sin(float(i) * 0.17))
  for i in 0 ..< f.v.len: f.v[i] = T(cos(float(i) * 0.13))
  for i in 0 ..< f.w.len: f.w[i] = T(sin(float(i) * 0.11 + 0.3))
  var positions: seq[array[3, T]]
  for i in 0 ..< 512:
    positions.add [T(float((i * 7) mod 89)) / T(11),
                   T(float((i * 11) mod 83)) / T(10),
                   T(float((i * 13) mod 79)) / T(10)]
  var acc = T(0)
  let start = getMonoTime()
  for rep in 0 ..< 40:
    for i, pos in positions:
      let c = i mod 3
      when defined(s77BenchBaseline):
        acc += f.sampleBaseline77(c, pos).value
      else:
        acc += f.sampleEulerianComponent(c, pos, withExtrema = false).value
  let elapsed = float((getMonoTime() - start).inNanoseconds) / 1e6
  echo formatFloat(elapsed, ffDecimal, 6), "\t", bits(acc)

let kind = paramStr(1)
let precision = paramStr(2)
if kind == "poisson":
  if precision == "float32": poisson[float32]() else: poisson[float64]()
elif kind == "sampling":
  if precision == "float32": sampling[float32]() else: sampling[float64]()
else:
  when defined(s77BenchStats):
    if kind == "stats":
      var samples: seq[float64]
      for i in 2 .. paramCount(): samples.add parseFloat(paramStr(i))
      echo $ %computeBenchStats(samples)
    else:
      quit("unknown benchmark", 2)
  else:
    quit("usage: bench_slice77_kernels poisson|sampling float32|float64", 2)
