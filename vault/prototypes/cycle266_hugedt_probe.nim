## Cycle 266: sample stack traces while stepping the 512-box parallel scene with a huge dt.
## Usage: cycle266_hugedt_probe [dt] [serial|parallel|small]
import std/[os, strutils, posix, times, math]
import nim_physics

proc backtrace(buf: ptr pointer; size: cint): cint {.importc: "backtrace", header: "<execinfo.h>".}
proc backtraceSymbolsFd(buf: ptr pointer; size: cint; fd: cint) {.importc: "backtrace_symbols_fd", header: "<execinfo.h>".}
proc cExit(code: cint) {.importc: "_exit", header: "<unistd.h>".}

var samples = 0

proc onAlarm(sig: cint) {.noconv.} =
  var buf: array[40, pointer]
  let n = backtrace(addr buf[0], 40)
  var header = [char(45), char(45), char(10)]
  discard posix.write(2, addr header[0], 3)
  backtraceSymbolsFd(addr buf[0], n, 2)
  inc samples
  if samples >= 3: cExit(124)
  discard alarm(1)

proc main() =
  let dt = if paramCount() > 0: parseFloat(paramStr(1)) else: 1e20
  let mode = if paramCount() > 1: paramStr(2) else: "parallel"
  type R = when defined(f32): float32 else: float64
  var cfg = defaultSolverConfig[R]()
  cfg.substeps = 2
  cfg.enableSleeping = false
  var w = initWorld[R](cfg)
  discard w.createStaticBox(vec3(R(60), R(0.5), R(60)), vec3(R(0), R(-0.5), R(0)))
  let side = if mode == "small": 1 else: 16
  for i in 0 ..< side:
    for j in 0 ..< side:
      let x = R(i) * R(2) - R(15)
      let z = R(j) * R(2) - R(15)
      discard w.createBoxBody(vec3(R(0.4), R(0.4), R(0.4)), vec3(x, R(0.4), z), mass = R(2))
      discard w.createBoxBody(vec3(R(0.4), R(0.4), R(0.4)), vec3(x + R(0.05), R(1.2), z), mass = R(2))
  var pool = initForkJoinPool(4)
  for _ in 0 ..< 2:
    if mode == "parallel": w.stepParallel(R(1)/R(60), pool)
    else: w.step(R(1)/R(60))
  var tmp: array[2, pointer]
  discard backtrace(addr tmp[0], 2)
  var sa: Sigaction
  sa.sa_handler = onAlarm
  sa.sa_flags = SA_RESTART
  discard sigaction(SIGALRM, sa, nil)
  let t0 = cpuTime()
  discard alarm(1)
  if mode == "parallel": w.stepParallel(R(dt), pool)
  else: w.step(R(dt))
  discard alarm(0)
  var bad = 0
  for i in 0 ..< w.arena.len:
    let p = w.arena.sims[i].pos
    let v = w.arena.states[i].linVel
    for x in [p.x,p.y,p.z,v.x,v.y,v.z]:
      if classify(x) in {fcNaN, fcInf, fcNegInf}:
        inc bad
        break
  echo "returned dt=", dt, " mode=", mode, " cpu=", cpuTime()-t0, " nonfiniteBodies=", bad, " pairs=", w.scratch.pairs.len

main()
