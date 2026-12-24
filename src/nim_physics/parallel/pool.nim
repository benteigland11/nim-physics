## Re-export of Cartograph widget universal-fork-join-pool-nim with OS thread yield default.
import cg/universal_fork_join_pool_nim/src/fork_join_pool_lib
export fork_join_pool_lib except initForkJoinPool, initSenseBarrier

when compileOption("threads"):
  when defined(posix):
    proc schedYieldC(): cint {.importc: "sched_yield", header: "<sched.h>", gcsafe.}
    proc osYieldThread*() {.nimcall, gcsafe.} =
      discard schedYieldC()
  elif defined(windows):
    proc switchToThreadC(): int32 {.importc: "SwitchToThread", header: "<windows.h>", gcsafe.}
    proc osYieldThread*() {.nimcall, gcsafe.} =
      discard switchToThreadC()
  else:
    proc osYieldThread*() {.nimcall, gcsafe.} =
      cpuRelax()
else:
  proc osYieldThread*() {.nimcall, gcsafe.} =
    discard

proc initSenseBarrier*(
  numThreads: int;
  spinIters: int = 0;
  yieldIters: int = 48;
  barrierMode: BarrierMode = bmSpinPark;
  yieldFn: YieldFn = osYieldThread;
): SenseBarrier =
  fork_join_pool_lib.initSenseBarrier(numThreads, spinIters, yieldIters, barrierMode, yieldFn)

proc initForkJoinPool*(
  numThreads: int = 0;
  barrierMode: BarrierMode = bmSpinPark;
  spinIters: int = 0;
  yieldIters: int = 48;
  yieldFn: YieldFn = osYieldThread;
): ForkJoinPool =
  fork_join_pool_lib.initForkJoinPool(numThreads, barrierMode, spinIters, yieldIters, yieldFn)
