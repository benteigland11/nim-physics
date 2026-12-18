## Persistent fork-join thread pool with spin-then-park barrier,
## dynamic atomic work claiming, and serial fallback when compiled with --threads:off.


type
  BarrierMode* = enum
    bmCond
    bmSpinPark

  ParallelTaskFn* = proc(startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.}

when compileOption("threads"):
  import std/[atomics, cpuinfo, locks]
  type
    PoolState = object
      numWorkers: int
      barrierMode: BarrierMode
      spinIters: int
      lock: Lock
      workCond: Cond
      doneCond: Cond
      epoch: Atomic[int]
      stopFlag: Atomic[bool]
      parkedWorkers: Atomic[int]
      doneWorkers: Atomic[int]
      nextIdx: Atomic[int]
      totalCount: int
      chunkSize: int
      taskFn: ParallelTaskFn
      taskCtx: pointer

    ForkJoinPool* = object
      state: ptr PoolState
      workers: seq[Thread[ptr PoolState]]
      numThreadsVal: int

  proc `=copy`*(dest: var ForkJoinPool; src: ForkJoinPool) {.error.}

  proc executeWork(s: ptr PoolState) {.inline, gcsafe.} =
    let total = s.totalCount
    let chunk = s.chunkSize
    let fn = s.taskFn
    let ctx = s.taskCtx
    while true:
      let startIdx = s.nextIdx.fetchAdd(chunk, moRelaxed)
      if startIdx >= total:
        break
      let endIdx = min(startIdx + chunk, total)
      fn(startIdx, endIdx, ctx)

  proc workerMain(s: ptr PoolState) {.thread, gcsafe.} =
    var seenEpoch = 0
    while true:
      var curEpoch = s.epoch.load(moAcquire)
      if curEpoch == seenEpoch:
        if s.barrierMode == bmSpinPark:
          var spins = 0
          while spins < s.spinIters:
            if s.stopFlag.load(moAcquire):
              return
            curEpoch = s.epoch.load(moAcquire)
            if curEpoch != seenEpoch:
              break
            cpuRelax()
            inc spins
        if curEpoch == seenEpoch:
          acquire(s.lock)
          discard s.parkedWorkers.fetchAdd(1, moAcquireRelease)
          while not s.stopFlag.load(moAcquire) and s.epoch.load(moAcquire) == seenEpoch:
            wait(s.workCond, s.lock)
          discard s.parkedWorkers.fetchSub(1, moAcquireRelease)
          release(s.lock)
          if s.stopFlag.load(moAcquire):
            return
          curEpoch = s.epoch.load(moAcquire)

      if s.stopFlag.load(moAcquire):
        return

      seenEpoch = curEpoch
      executeWork(s)

      let prevDone = s.doneWorkers.fetchAdd(1, moAcquireRelease)
      if prevDone + 1 == s.numWorkers:
        if s.barrierMode == bmCond:
          acquire(s.lock)
          signal(s.doneCond)
          release(s.lock)

  proc initForkJoinPool*(
    numThreads: int = 0;
    barrierMode: BarrierMode = bmSpinPark;
    spinIters: int = 10_000;
  ): ForkJoinPool =
    ## Initializes a persistent fork-join pool. numThreads <= 0 auto-detects CPU count.
    ## numThreads == 1 spawns 0 background workers and runs tasks inline on the calling thread.
    let target =
      if numThreads > 0: numThreads
      else: max(1, countProcessors())
    result.numThreadsVal = target
    let numWorkers = max(0, target - 1)
    if numWorkers == 0:
      result.state = nil
      return

    let s = createShared(PoolState)
    s.numWorkers = numWorkers
    s.barrierMode = barrierMode
    s.spinIters = max(0, spinIters)
    initLock(s.lock)
    initCond(s.workCond)
    initCond(s.doneCond)
    s.epoch.store(0, moRelaxed)
    s.stopFlag.store(false, moRelaxed)
    s.parkedWorkers.store(0, moRelaxed)
    s.doneWorkers.store(0, moRelaxed)
    s.nextIdx.store(0, moRelaxed)

    result.state = s
    result.workers = newSeq[Thread[ptr PoolState]](numWorkers)
    for i in 0 ..< numWorkers:
      createThread(result.workers[i], workerMain, s)

  proc shutdown*(pool: var ForkJoinPool) =
    ## Cleanly joins all worker threads and frees shared pool state. Safe to call twice.
    if pool.state == nil:
      return
    let s = pool.state
    acquire(s.lock)
    s.stopFlag.store(true, moRelease)
    broadcast(s.workCond)
    release(s.lock)
    for i in 0 ..< pool.workers.len:
      joinThread(pool.workers[i])
    pool.workers.setLen(0)
    deinitCond(s.workCond)
    deinitCond(s.doneCond)
    deinitLock(s.lock)
    freeShared(s)
    pool.state = nil

  func threadCount*(pool: ForkJoinPool): int {.inline.} =
    pool.numThreadsVal

  proc parallelFor*(
    pool: var ForkJoinPool;
    count: int;
    chunkSize: int;
    fn: ParallelTaskFn;
    ctx: pointer;
  ) =
    ## Executes fn(startIdx, endIdx, ctx) over 0 ..< count in dynamic chunks of chunkSize.
    if count <= 0:
      return
    let step = max(1, chunkSize)
    if pool.state == nil or count <= step:
      fn(0, count, ctx)
      return

    let s = pool.state
    s.totalCount = count
    s.chunkSize = step
    s.taskFn = fn
    s.taskCtx = ctx
    s.nextIdx.store(0, moRelaxed)
    s.doneWorkers.store(0, moRelaxed)

    # Publish epoch so spinning workers wake immediately.
    discard s.epoch.fetchAdd(1, moRelease)

    # Zero-syscall fast path when no worker is parked on workCond.
    if s.barrierMode == bmCond or s.parkedWorkers.load(moAcquire) > 0:
      acquire(s.lock)
      broadcast(s.workCond)
      release(s.lock)

    # Calling thread participates in work stealing.
    executeWork(s)

    # Wait for all workers to finish this epoch.
    if s.barrierMode == bmCond:
      acquire(s.lock)
      while s.doneWorkers.load(moAcquire) < s.numWorkers:
        wait(s.doneCond, s.lock)
      release(s.lock)
    else:
      while s.doneWorkers.load(moAcquire) < s.numWorkers:
        cpuRelax()

else:
  type
    ForkJoinPool* = object
      numThreadsVal: int

  proc initForkJoinPool*(
    numThreads: int = 0;
    barrierMode: BarrierMode = bmSpinPark;
    spinIters: int = 10_000;
  ): ForkJoinPool =
    discard barrierMode
    discard spinIters
    result.numThreadsVal = 1

  proc shutdown*(pool: var ForkJoinPool) =
    discard pool

  func threadCount*(pool: ForkJoinPool): int {.inline.} =
    pool.numThreadsVal

  proc parallelFor*(
    pool: var ForkJoinPool;
    count: int;
    chunkSize: int;
    fn: ParallelTaskFn;
    ctx: pointer;
  ) =
    discard pool
    discard chunkSize
    if count <= 0:
      return
    fn(0, count, ctx)
