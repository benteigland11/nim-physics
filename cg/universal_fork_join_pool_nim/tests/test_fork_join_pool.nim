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
