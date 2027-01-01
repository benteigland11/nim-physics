## Build Slice 87: legacy versus default continuous track transport and yaw damping.
## nim c -d:release --mm:arc --threads:on --path:src --path:. benchmarks/bench_slice87_yaw.nim
import std/[math, strformat, monotimes, times]
import nim_physics
import cg/universal_bench_stats_nim/src/bench_stats_lib

proc run[T: SomeFloat](mode: TrackSoilResponse; belt, secs: float): float =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 1
  cfg.enableSleeping = false
  var w = initWorld[T](cfg, defaultSleepConfig[T]())
  discard w.createHeightFieldBody(initHeightField[T](5, 3, T(200), T(200), newSeq[T](15),
    origin = vec3(T(-400), T(0), T(-200))))
  let vi = w.makeCrawler(vec3(T(0), crawlerRideHeight[T](), T(0)), T(11000), T(2.67),
                         T(2.2), T(0.38), sandyLoamSoil[T]())
  w.setTrackedFirmGround(vi, T(0.8), T(0.025))
  w.setTrackedSoilResponse(vi, mode)
  let h = T(1) / T(240)
  for i in 0 ..< 240: w.step(h)
  w.setTrackedControls(vi, TrackedControls[T](speedLeft: T(-belt), speedRight: T(belt)))
  let total = int(round(secs * 240.0))
  let t0 = getMonoTime()
  for i in 0 ..< total: w.step(h)
  float((getMonoTime() - t0).inNanoseconds) / 1e6 / float(total)

var failed = false
proc timing[T: SomeFloat](belt: float) =
  for mode in [tsrLegacyDiscrete, tsrContinuousYaw]:
    discard run[T](mode, belt, 1.0)
  var vals: array[2, seq[float]]
  for rep in 0 ..< 5:
    let order = if rep mod 2 == 0: [0, 1] else: [1, 0]
    for mode in order:
      let m = if mode == 0: tsrLegacyDiscrete else: tsrContinuousYaw
      let x = run[T](m, belt, 10.0)
      vals[mode].add x
      echo &"run {$T} belt={belt} rep={rep + 1} mode={m} ms/step={x:.5f}"
  let legacy = computeBenchStats(vals[0]).medianMs
  let current = computeBenchStats(vals[1]).medianMs
  let ratio = current / legacy
  let ok = ratio <= 1.25
  if not ok: failed = true
  let verdict = if ok: "PASS" else: "FAIL"
  echo &"median {$T} belt={belt} legacy={legacy:.5f} default={current:.5f} ratio={ratio:.4f} {verdict}"

when isMainModule:
  timing[float64](0.6)
  timing[float64](0.1)
  timing[float32](0.6)
  if failed: quit(1)
