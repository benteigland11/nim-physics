## Slice 88: deterministic stepping, FLXB snapshot restore and zero allocations.
import std/[unittest, math, strformat]
import ./slice88_common
import ./slice88_pair
import ../cg/universal_bench_stats_nim/src/bench_stats_lib

when not defined(nimAllocStats):
  {.error: "test_slice88_determinism requires -d:nimAllocStats".}

proc save88[T: SomeFloat](w: PhysicsWorld[T]): seq[byte] =
  let s = w.saveWorldBytes()
  doAssert s.error == seOk
  s.data

proc run88[T: SomeFloat](workers: int; restore = false): seq[uint64] =
  var p = makePair[T](0.1, v88[T](0.2, 0.4, 2.0))
  var pool: ForkJoinPool
  if workers > 0: pool = initForkJoinPool(workers)
  for i in 0 ..< 240:
    if restore and i == 117:
      let saved = save88(p.w)
      var other = makePair[T](0.1, v88[T](0, 0, 0))
      doAssert other.w.restoreWorldBytes(saved) == seOk
      doAssert other.w.worldStateHash() == p.w.worldStateHash()
      p = move(other)
    if i mod 50 == 10:
      p.w.applyFlexNodeForce(p.beams[0], 8, v88[T](0, 0, 3))
    if workers > 0: p.w.stepParallel(T(1.0/60.0), pool)
    else: p.w.step(T(1.0/60.0))
    result.add p.w.worldStateHash()
  if workers > 0: pool.shutdown()

proc detTests[T: SomeFloat](label: string) =
  suite "Slice 88 determinism " & label:
    test "serial, rerun, 4 and 8 workers, and restore are bit-identical":
      let a = run88[T](0)
      check run88[T](0) == a
      check run88[T](4) == a
      check run88[T](8) == a
      check run88[T](0, true) == a
      echo &"S88 determinism {label}: final hash {a[^1]}"

    test "snapshot round trip and flexible subsystem marker":
      var p = makePair[T](0.1, v88[T](0, 0, 2))
      for _ in 0 ..< 20: p.w.step(T(1.0/60.0))
      p.w.setFlexStiffening(p.beams[1], false)
      let saved = save88(p.w)
      check ssFlex in snapshotSubsystems(saved)
      var other = world88[T]()
      check other.restoreWorldBytes(saved) == seOk
      check save88(other) == saved
      check other.flexBeamCount() == 2
      check other.flexModeFrequencies(p.beams[0]) == p.w.flexModeFrequencies(p.beams[0])
      for _ in 0 ..< 30:
        p.w.step(T(1.0/60.0))
        other.step(T(1.0/60.0))
      check other.worldStateHash() == p.w.worldStateHash()
      let plain = world88[T]()
      check ssFlex notin snapshotSubsystems(save88(plain))

    test "zero allocations during serial stepping":
      var p = makePair[T](0.1, v88[T](0, 0, 2))
      p.w.reserveScratch(32, 128, 128)
      for _ in 0 ..< 60: p.w.step(T(1.0/60.0))
      var allocs = 0
      for i in 0 ..< 240:
        let delta = countAllocs:
          p.w.applyFlexNodeForce(p.beams[i mod 2], 8, v88[T](0, 1, 0))
          p.w.step(T(1.0/60.0))
        allocs += int(delta.allocs)
      echo &"S88 allocations {label}: {allocs} over 240 steps"
      check allocs == 0

detTests[float64]("f64")
detTests[float32]("f32")

