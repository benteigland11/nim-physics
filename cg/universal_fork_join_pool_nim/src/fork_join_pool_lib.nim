## Persistent fork-join thread pool with cache-line-padded atomics,
## three-phase spin -> yield -> park synchronization, dynamic atomic work claiming,
## 1:1 parallelTeam dispatch, reusable SenseBarrier, and serial fallback when
## compiled with --threads:off.

type
  BarrierMode* = enum
    bmCond
    bmSpinPark

  ParallelTaskFn* = proc(startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.}
  ParallelTeamFn* = proc(tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.}
  YieldFn* = proc() {.nimcall, gcsafe.}

when compileOption("threads"):
  import std/[atomics, cpuinfo, locks]

  type
    CachePad = array[56, uint8]

    SenseBarrierState = object
      numThreads: int
      barrierMode: BarrierMode
      spinIters: int
      yieldIters: int
      yieldFn: YieldFn
      lock: Lock
      cond: Cond
      pad0: CachePad
      arrived: Atomic[int]
      pad1: CachePad
      sense: Atomic[bool]
      pad2: CachePad
      parked: Atomic[int]
      pad3: CachePad

    SenseBarrier* = object
      ## Centralized sense-reversing barrier (Mellor-Crummey & Scott 1991)
      ## with cache-line-padded atomics and three-phase spin -> yield -> park.
      state: ptr SenseBarrierState

    PoolState = object
      numWorkers: int
      barrierMode: BarrierMode
      spinIters: int
      yieldIters: int
      yieldFn: YieldFn
      lock: Lock
      workCond: Cond
      doneCond: Cond
      pad0: CachePad
      epoch: Atomic[int]
      pad1: CachePad
      stopFlag: Atomic[bool]
      pad2: CachePad
      parkedWorkers: Atomic[int]
      pad3: CachePad
      doneWorkers: Atomic[int]
      pad4: CachePad
      callerParked: Atomic[bool]
      pad5: CachePad
      nextIdx: Atomic[int]
      pad6: CachePad
      isTeamEpoch: bool
      totalCount: int
      chunkSize: int
      taskFn: ParallelTaskFn
      taskCtx: pointer
      teamFn: ParallelTeamFn
      teamCtx: pointer

    WorkerArg = object
      state: ptr PoolState
      workerId: int

    ForkJoinPool* = object
      state: ptr PoolState
      workers: seq[Thread[WorkerArg]]
      numThreadsVal: int
      teamBar: SenseBarrier

  proc `=copy`*(dest: var SenseBarrier; src: SenseBarrier) {.error.}
  proc `=copy`*(dest: var ForkJoinPool; src: ForkJoinPool) {.error.}

  proc defaultPhysicsThreadCount*(): int =
    ## Recommended default worker count for physics workloads:
    ## leaves one core for OS/scheduler jitter when >= 4 cores are present.
    let n = countProcessors()
    if n >= 4: n - 1 else: max(1, n)

  proc initSenseBarrier*(
    numThreads: int;
    spinIters: int = 256;
    yieldIters: int = 16;
    barrierMode: BarrierMode = bmSpinPark;
    yieldFn: YieldFn = nil;
  ): SenseBarrier =
    ## Creates a reusable sense-reversing barrier for `numThreads` threads.
    ## When `numThreads <= 1`, `wait` is a zero-cost no-op.
    if numThreads <= 1:
      result.state = nil
      return
    let s = createShared(SenseBarrierState)
    s.numThreads = numThreads
    s.barrierMode = barrierMode
    s.spinIters = max(0, spinIters)
    s.yieldIters = max(0, yieldIters)
    s.yieldFn = yieldFn
    initLock(s.lock)
    initCond(s.cond)
    s.arrived.store(0, moRelaxed)
    s.sense.store(false, moRelaxed)
    s.parked.store(0, moRelaxed)
    result.state = s

  proc reset*(b: var SenseBarrier) {.inline.} =
    ## Resets barrier sense and arrival count between independent parallelTeam epochs.
    if b.state == nil:
      return
    b.state.arrived.store(0, moRelaxed)
    b.state.sense.store(false, moRelaxed)
    b.state.parked.store(0, moRelaxed)

  proc deinit*(b: var SenseBarrier) =
    ## Frees barrier synchronization primitives. Safe to call twice.
    if b.state == nil:
      return
    let s = b.state
    deinitCond(s.cond)
    deinitLock(s.lock)
    freeShared(s)
    b.state = nil

  proc wait*(b: var SenseBarrier; localSense: var bool) {.inline, gcsafe.} =
    ## Blocks until all `numThreads` threads reach this barrier.
    ## Each participating thread must maintain its own `localSense` initialized to `false`.
    if b.state == nil:
      return
    let s = b.state
    localSense = not localSense
    let prev = s.arrived.fetchAdd(1, moAcquireRelease)
    if prev + 1 == s.numThreads:
      s.arrived.store(0, moRelaxed)
      s.sense.store(localSense, moSequentiallyConsistent)
      if s.barrierMode == bmCond or s.parked.load(moSequentiallyConsistent) > 0:
        acquire(s.lock)
        broadcast(s.cond)
        release(s.lock)
    else:
      if s.barrierMode == bmSpinPark:
        var spins = 0
        while spins < s.spinIters:
          if s.sense.load(moAcquire) == localSense:
            return
          cpuRelax()
          inc spins
        if s.yieldFn != nil:
          var yields = 0
          while yields < s.yieldIters:
            if s.sense.load(moAcquire) == localSense:
              return
            s.yieldFn()
            inc yields
      if s.sense.load(moAcquire) != localSense:
        acquire(s.lock)
        discard s.parked.fetchAdd(1, moSequentiallyConsistent)
        while s.sense.load(moSequentiallyConsistent) != localSense:
          wait(s.cond, s.lock)
        discard s.parked.fetchSub(1, moAcquireRelease)
        release(s.lock)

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

  proc workerMain(arg: WorkerArg) {.thread, gcsafe.} =
    let s = arg.state
    let tid = arg.workerId
    let totalThreads = s.numWorkers + 1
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
          if curEpoch == seenEpoch and s.yieldFn != nil:
            var yields = 0
            while yields < s.yieldIters:
              if s.stopFlag.load(moAcquire):
                return
              curEpoch = s.epoch.load(moAcquire)
              if curEpoch != seenEpoch:
                break
              s.yieldFn()
              inc yields
        if curEpoch == seenEpoch:
          acquire(s.lock)
          discard s.parkedWorkers.fetchAdd(1, moSequentiallyConsistent)
          while not s.stopFlag.load(moAcquire) and s.epoch.load(moSequentiallyConsistent) == seenEpoch:
            wait(s.workCond, s.lock)
          discard s.parkedWorkers.fetchSub(1, moAcquireRelease)
          release(s.lock)
          if s.stopFlag.load(moAcquire):
            return
          curEpoch = s.epoch.load(moAcquire)

      if s.stopFlag.load(moAcquire):
        return

      seenEpoch = curEpoch
      if s.isTeamEpoch:
        s.teamFn(tid, totalThreads, s.teamCtx)
      else:
        executeWork(s)

      let prevDone = s.doneWorkers.fetchAdd(1, moSequentiallyConsistent)
      if prevDone + 1 == s.numWorkers:
        if s.barrierMode == bmCond or s.callerParked.load(moSequentiallyConsistent):
          acquire(s.lock)
          signal(s.doneCond)
          release(s.lock)

  proc waitWorkersDone(s: ptr PoolState) {.inline.} =
    if s.barrierMode == bmCond:
      acquire(s.lock)
      while s.doneWorkers.load(moAcquire) < s.numWorkers:
        wait(s.doneCond, s.lock)
      release(s.lock)
    else:
      var spins = 0
      while spins < s.spinIters:
        if s.doneWorkers.load(moAcquire) >= s.numWorkers:
          return
        cpuRelax()
        inc spins
      if s.yieldFn != nil:
        var yields = 0
        while yields < s.yieldIters:
          if s.doneWorkers.load(moAcquire) >= s.numWorkers:
            return
          s.yieldFn()
          inc yields
      if s.doneWorkers.load(moAcquire) < s.numWorkers:
        acquire(s.lock)
        s.callerParked.store(true, moSequentiallyConsistent)
        while s.doneWorkers.load(moSequentiallyConsistent) < s.numWorkers:
          wait(s.doneCond, s.lock)
        s.callerParked.store(false, moRelaxed)
        release(s.lock)

  proc initForkJoinPool*(
    numThreads: int = 0;
    barrierMode: BarrierMode = bmSpinPark;
    spinIters: int = 256;
    yieldIters: int = 16;
    yieldFn: YieldFn = nil;
  ): ForkJoinPool =
    ## Initializes a persistent fork-join pool. numThreads <= 0 auto-detects CPU count.
    ## numThreads == 1 spawns 0 background workers and runs tasks inline on the calling thread.
    let target =
      if numThreads > 0: numThreads
      else: max(1, countProcessors())
    result.numThreadsVal = target
    let numWorkers = target - 1
    if numWorkers <= 0:
      result.state = nil
      return

    let s = createShared(PoolState)
    s.numWorkers = numWorkers
    s.barrierMode = barrierMode
    s.spinIters = max(0, spinIters)
    s.yieldIters = max(0, yieldIters)
    s.yieldFn = yieldFn
    initLock(s.lock)
    initCond(s.workCond)
    initCond(s.doneCond)
    s.epoch.store(0, moRelaxed)
    s.stopFlag.store(false, moRelaxed)
    s.parkedWorkers.store(0, moRelaxed)
    s.doneWorkers.store(0, moRelaxed)
    s.callerParked.store(false, moRelaxed)
    s.nextIdx.store(0, moRelaxed)
    s.isTeamEpoch = false

    result.state = s
    result.teamBar = initSenseBarrier(target, s.spinIters, s.yieldIters, barrierMode, yieldFn)
    result.workers = newSeq[Thread[WorkerArg]](numWorkers)
    for i in 0 ..< numWorkers:
      createThread(result.workers[i], workerMain, WorkerArg(state: s, workerId: i + 1))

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
    pool.teamBar.deinit()
    deinitCond(s.workCond)
    deinitCond(s.doneCond)
    deinitLock(s.lock)
    freeShared(s)
    pool.state = nil

  func threadCount*(pool: ForkJoinPool): int {.inline.} =
    pool.numThreadsVal

  proc teamBarrier*(
    pool: var ForkJoinPool;
    spinIters: int = -1;
    yieldIters: int = -1;
  ): ptr SenseBarrier {.inline.} =
    ## Returns a zero-allocation reusable SenseBarrier owned by the pool,
    ## reset and configured for the next parallelTeam epoch.
    ## Negative spinIters/yieldIters inherit the pool's configured values.
    if pool.teamBar.state != nil and pool.state != nil:
      pool.teamBar.state.barrierMode = pool.state.barrierMode
      pool.teamBar.state.spinIters =
        if spinIters < 0: pool.state.spinIters else: spinIters
      pool.teamBar.state.yieldIters =
        if yieldIters < 0: pool.state.yieldIters else: yieldIters
      pool.teamBar.state.yieldFn = pool.state.yieldFn
      pool.teamBar.reset()
    addr pool.teamBar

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
    s.isTeamEpoch = false
    s.totalCount = count
    s.chunkSize = step
    s.taskFn = fn
    s.taskCtx = ctx
    s.nextIdx.store(0, moRelaxed)
    s.doneWorkers.store(0, moRelaxed)
    s.callerParked.store(false, moRelaxed)

    # Publish epoch so spinning workers wake immediately.
    discard s.epoch.fetchAdd(1, moSequentiallyConsistent)

    # Zero-syscall fast path when no worker is parked on workCond.
    if s.barrierMode == bmCond or s.parkedWorkers.load(moSequentiallyConsistent) > 0:
      acquire(s.lock)
      broadcast(s.workCond)
      release(s.lock)

    # Calling thread participates in work stealing.
    executeWork(s)

    # Wait for all workers to finish this epoch (three-phase spin -> yield -> park).
    waitWorkersDone(s)

  proc parallelTeam*(
    pool: var ForkJoinPool;
    fn: ParallelTeamFn;
    ctx: pointer;
  ) =
    ## Executes fn(tid, totalThreads, ctx) exactly once per thread slot:
    ## caller runs tid = 0, workers run tid = 1 ..< totalThreads.
    ## Safe for internal SenseBarrier synchronization across all threads.
    if pool.state == nil:
      fn(0, 1, ctx)
      return

    let s = pool.state
    s.isTeamEpoch = true
    s.teamFn = fn
    s.teamCtx = ctx
    s.doneWorkers.store(0, moRelaxed)
    s.callerParked.store(false, moRelaxed)

    discard s.epoch.fetchAdd(1, moSequentiallyConsistent)

    if s.barrierMode == bmCond or s.parkedWorkers.load(moSequentiallyConsistent) > 0:
      acquire(s.lock)
      broadcast(s.workCond)
      release(s.lock)

    fn(0, s.numWorkers + 1, ctx)

    waitWorkersDone(s)

else:
  type
    SenseBarrier* = object
      numThreadsVal: int

    ForkJoinPool* = object
      numThreadsVal: int
      teamBar: SenseBarrier

  proc defaultPhysicsThreadCount*(): int =
    1

  proc initSenseBarrier*(
    numThreads: int;
    spinIters: int = 256;
    yieldIters: int = 16;
    barrierMode: BarrierMode = bmSpinPark;
    yieldFn: YieldFn = nil;
  ): SenseBarrier =
    discard spinIters
    discard yieldIters
    discard barrierMode
    discard yieldFn
    result.numThreadsVal = max(1, numThreads)

  proc reset*(b: var SenseBarrier) {.inline.} =
    discard b

  proc deinit*(b: var SenseBarrier) =
    discard b

  proc wait*(b: var SenseBarrier; localSense: var bool) {.inline, gcsafe.} =
    discard b
    localSense = not localSense

  proc initForkJoinPool*(
    numThreads: int = 0;
    barrierMode: BarrierMode = bmSpinPark;
    spinIters: int = 256;
    yieldIters: int = 16;
    yieldFn: YieldFn = nil;
  ): ForkJoinPool =
    discard barrierMode
    discard spinIters
    discard yieldIters
    discard yieldFn
    result.numThreadsVal = 1

  proc shutdown*(pool: var ForkJoinPool) =
    discard pool

  func threadCount*(pool: ForkJoinPool): int {.inline.} =
    pool.numThreadsVal

  proc teamBarrier*(
    pool: var ForkJoinPool;
    spinIters: int = -1;
    yieldIters: int = -1;
  ): ptr SenseBarrier {.inline.} =
    discard spinIters
    discard yieldIters
    addr pool.teamBar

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

  proc parallelTeam*(
    pool: var ForkJoinPool;
    fn: ParallelTeamFn;
    ctx: pointer;
  ) =
    discard pool
    fn(0, 1, ctx)
