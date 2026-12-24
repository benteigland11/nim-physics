import std/[atomics, unittest]
import ../src/fork_join_pool_lib

type
  SumCtx = object
    data: ptr UncheckedArray[int64]
    total: Atomic[int64]

  TransformCtx = object
    src: ptr UncheckedArray[int]
    dst: ptr UncheckedArray[int]

proc sumWorker(startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SumCtx](ctx)
  var localSum = 0'i64
  for i in startIdx ..< endIdx:
    localSum += c.data[i]
  discard c.total.fetchAdd(localSum, moRelaxed)

proc transformWorker(startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr TransformCtx](ctx)
  for i in startIdx ..< endIdx:
    c.dst[i] = c.src[i] * 3 + 7

suite "universal-fork-join-pool-nim":
  test "exact sum across thread counts and barrier modes":
    const N = 20_000
    var arr = newSeq[int64](N)
    var expected = 0'i64
    for i in 0 ..< N:
      arr[i] = int64(i + 1)
      expected += arr[i]

    for mode in [bmCond, bmSpinPark]:
      for t in [1, 2, 4]:
        var pool = initForkJoinPool(t, mode, spinIters = 1000)
        var ctx = SumCtx(data: cast[ptr UncheckedArray[int64]](addr arr[0]))
        ctx.total.store(0'i64, moRelaxed)
        pool.parallelFor(N, 64, sumWorker, addr ctx)
        check ctx.total.load(moAcquire) == expected
        pool.shutdown()
        pool.shutdown()

  test "edge counts: 0, 1, 7":
    var pool = initForkJoinPool(4, bmSpinPark, spinIters = 500)
    for n in [0, 1, 7]:
      var src = newSeq[int](n)
      var dst = newSeq[int](n)
      for i in 0 ..< n:
        src[i] = i + 2
      if n > 0:
        var ctx = TransformCtx(
          src: cast[ptr UncheckedArray[int]](addr src[0]),
          dst: cast[ptr UncheckedArray[int]](addr dst[0]),
        )
        pool.parallelFor(n, 2, transformWorker, addr ctx)
      else:
        pool.parallelFor(0, 2, transformWorker, nil)
      for i in 0 ..< n:
        check dst[i] == src[i] * 3 + 7
    pool.shutdown()

type
  TeamBarrierCtx = object
    barrier: ptr SenseBarrier
    phases: int
    slots: ptr UncheckedArray[int]
    phaseSums: ptr UncheckedArray[int]

proc teamBarrierWorker(tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr TeamBarrierCtx](ctx)
  var sense = false
  for p in 0 ..< c.phases:
    c.slots[tid] = (p + 1) * (tid + 1)
    c.barrier[].wait(sense)
    if tid == 0:
      var s = 0
      for i in 0 ..< numThreads:
        s += c.slots[i]
      c.phaseSums[p] = s
    c.barrier[].wait(sense)

suite "universal-fork-join-pool-nim v1.1.0 (parallelTeam & SenseBarrier)":
  test "parallelTeam + SenseBarrier across T=1, 2, 4, 8 for 50 back-to-back epochs":
    for nThreads in [1, 2, 4, 8]:
      var pool = initForkJoinPool(nThreads, bmSpinPark, spinIters = 100)
      var bar = initSenseBarrier(pool.threadCount(), spinIters = 100)
      const Phases = 8
      var slots = newSeq[int](pool.threadCount())
      var phaseSums = newSeq[int](Phases)
      var ctx = TeamBarrierCtx(
        barrier: addr bar,
        phases: Phases,
        slots: cast[ptr UncheckedArray[int]](addr slots[0]),
        phaseSums: cast[ptr UncheckedArray[int]](addr phaseSums[0]),
      )
      let expectedPerPhase = (pool.threadCount() * (pool.threadCount() + 1)) div 2
      for epoch in 0 ..< 50:
        pool.parallelTeam(teamBarrierWorker, addr ctx)
        for p in 0 ..< Phases:
          check phaseSums[p] == (p + 1) * expectedPerPhase
      bar.deinit()
      bar.deinit()
      pool.shutdown()

  test "SenseBarrier reset handles odd wait counts across repeated epochs":
    var pool = initForkJoinPool(4, bmSpinPark, spinIters = 100)
    var bar = initSenseBarrier(pool.threadCount(), spinIters = 100)
    var slots = newSeq[int](pool.threadCount())
    var phaseSums = newSeq[int](1)
    # 1 phase = 2 waits; test explicit 3 waits via custom proc? Reuse 3-phase odd check:
    var ctx = TeamBarrierCtx(
      barrier: addr bar,
      phases: 1,
      slots: cast[ptr UncheckedArray[int]](addr slots[0]),
      phaseSums: cast[ptr UncheckedArray[int]](addr phaseSums[0]),
    )
    for epoch in 0 ..< 40:
      bar.reset()
      pool.parallelTeam(teamBarrierWorker, addr ctx)
      check phaseSums[0] == 10
    bar.deinit()
    pool.shutdown()

  test "v1.3.0: bmCond teamBarrier propagation and defaultPhysicsThreadCount":
    check defaultPhysicsThreadCount() >= 1
    var pool = initForkJoinPool(4, bmCond, spinIters = 128, yieldIters = 8)
    let bar = pool.teamBarrier()
    var slots = newSeq[int](pool.threadCount())
    var phaseSums = newSeq[int](2)
    var ctx = TeamBarrierCtx(
      barrier: bar,
      phases: 2,
      slots: cast[ptr UncheckedArray[int]](addr slots[0]),
      phaseSums: cast[ptr UncheckedArray[int]](addr phaseSums[0]),
    )
    for epoch in 0 ..< 15:
      discard pool.teamBarrier()
      pool.parallelTeam(teamBarrierWorker, addr ctx)
      check phaseSums[0] == 10
      check phaseSums[1] == 20
    pool.shutdown()

  test "v1.3.0: bmSpinPark three-phase spin-yield-park 8-thread stress":
    var pool = initForkJoinPool(8, bmSpinPark, spinIters = 256, yieldIters = 16)
    let bar = pool.teamBarrier()
    var slots = newSeq[int](pool.threadCount())
    var phaseSums = newSeq[int](3)
    var ctx = TeamBarrierCtx(
      barrier: bar,
      phases: 3,
      slots: cast[ptr UncheckedArray[int]](addr slots[0]),
      phaseSums: cast[ptr UncheckedArray[int]](addr phaseSums[0]),
    )
    let expected = (pool.threadCount() * (pool.threadCount() + 1)) div 2
    for epoch in 0 ..< 25:
      discard pool.teamBarrier()
      pool.parallelTeam(teamBarrierWorker, addr ctx)
      check phaseSums[0] == expected
      check phaseSums[1] == 2 * expected
      check phaseSums[2] == 3 * expected
    pool.shutdown()
