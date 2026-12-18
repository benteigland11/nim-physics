import fork_join_pool_lib

type
  TeamDemoCtx = object
    barrier: ptr SenseBarrier
    buf: ptr UncheckedArray[int]

proc teamDemo(tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr TeamDemoCtx](ctx)
  var sense = false
  c.buf[tid] = tid + 1
  c.barrier[].wait(sense)
  if tid == 0:
    var sum = 0
    for i in 0 ..< numThreads:
      sum += c.buf[i]
    c.buf[0] = sum
  c.barrier[].wait(sense)

proc main() =
  var pool = initForkJoinPool(4, bmSpinPark)
  var bar = initSenseBarrier(pool.threadCount())
  var buf = newSeq[int](pool.threadCount())
  var ctx = TeamDemoCtx(
    barrier: addr bar,
    buf: cast[ptr UncheckedArray[int]](addr buf[0]),
  )
  pool.parallelTeam(teamDemo, addr ctx)
  echo "Threads: ", pool.threadCount(), " Team sum: ", buf[0]
  bar.deinit()
  pool.shutdown()

main()
