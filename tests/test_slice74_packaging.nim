## Build Slice 74 (Note 295): S74-16 functional, allocation and determinism checks.
import std/[math, strformat, unittest, os, strutils]
import nim_physics
import ../benchmarks/tendon_world
import ../benchmarks/bench_harness
import ../examples/tendon_crane

proc packaging[T: SomeFloat]() =
  let craneHard = runCrane[T](tlHard)
  let craneElastic = runCrane[T](tlElastic)
  for f in craneHard.failures: echo "  FAIL ", f
  for f in craneElastic.failures: echo "  FAIL ", f
  doAssert craneHard.failures.len == 0, "S74-16: craneHard.failures.len == 0"
  doAssert craneElastic.failures.len == 0, "S74-16: craneElastic.failures.len == 0"

  var hashes: array[2, uint64]
  for mode in 0 .. 1:
    var w = buildTendonWorld[T]()
    doAssert w.tendonCount() == 100, "S74-16: w.tendonCount() == 100"
    doAssert w.bodyCount() == 300, "S74-16: w.bodyCount() == 300"
    var elastic, hard, spheres, cylinders, winches = 0
    for t in w.tendonHandles():
      let d = w.tendonDef(t)
      if d.law == tlElastic: inc elastic
      if d.law == tlHard: inc hard
      if d.branches[0].elements[1].kind == teSphere: inc spheres
      if d.branches[0].elements[1].kind == teCylinder: inc cylinders
      if d.drive == tdWinch: inc winches
    doAssert elastic == 50 and hard == 50, "S74-16: elastic == 50 and hard == 50"
    doAssert spheres == 50 and cylinders == 50, "S74-16: spheres == 50 and cylinders == 50"
    doAssert winches == 10, "S74-16: winches == 10"

    var pool: ForkJoinPool
    if mode == 1: pool = initForkJoinPool(4)
    let dt = T(1) / T(60)
    for _ in 0 ..< 20:
      if mode == 0: w.step(dt)
      else: w.stepParallel(dt, pool)
    let allocs = measureAllocDelta:
      for _ in 0 ..< 100:
        if mode == 0: w.step(dt)
        else: w.stepParallel(dt, pool)
    if mode == 1: pool.shutdown()
    hashes[mode] = w.worldStateHash()
    echo &"  [S74-16 {$T}] mode={mode}, allocations={allocs.allocs}, hash={toHex(hashes[mode], 16)}"
    when defined(nimAllocStats):
      doAssert allocs.allocs == 0, "S74-16: allocs.allocs == 0"
    else:
      doAssert false, "S74-16: false"
    var valid = true
    for t in w.tendonHandles():
      let info = w.tendonInfo(t)
      if not info.geometryValid or classify(info.length) in {fcNan, fcInf, fcNegInf}:
        valid = false
    doAssert valid, "S74-16: valid"
  doAssert hashes[0] == hashes[1], "S74-16: hashes[0] == hashes[1]"

suite "Slice 74 tendon packaging":
  test "S74-16 float64 crane, benchmark allocations and determinism":
    packaging[float64]()
  test "S74-16 float32 crane, benchmark allocations and determinism":
    packaging[float32]()
