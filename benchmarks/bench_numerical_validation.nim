## Slice 67 numerical validation benchmark.
## nim c -d:release --mm:arc [--d:f32] [--d:slice67Baseline] benchmarks/bench_numerical_validation.nim
## Modes: default strict vs legacy; --write-baseline=<file>; --compare=<file>; --hashes;
## --scene=<name>. --alternate=<baseline-binary> interleaves rounds with a baseline process.
import std/[strutils, os, monotimes, times, algorithm, tables, osproc, streams]
import nim_physics
import cg/universal_bench_stats_nim/src/bench_stats_lib
import ../tests/slice67_nonfinite_fixtures

const
  prec = when defined(f32): "f32" else: "f64"
  benchScenes = ["empty", "spheres1000", "contacts256", "gran64", "gran512", "mpm216",
                 "mpm1728", "euler16", "terrain257", "ocean"]
  finiteScenes = ["rigid", "joint", "art", "gran", "mpm", "euler", "rod", "ocean", "em", "aero",
                  "vehicle", "orbital", "combined", "fracture", "mesh", "heightfield", "compound",
                  "emptyGran", "contacts256", "gran64"]

var sink: int

proc ms(t: MonoTime): float = float((getMonoTime() - t).inNanoseconds) / 1e6
proc med(a: seq[float]): float =
  var b = a
  b.sort()
  b[b.len div 2]
func f(x: float; n = 5): string = formatFloat(x, ffDecimal, n)

proc timeSteps(w: var PhysicsWorld[R]; dt: R; n: int): float =
  let t = getMonoTime()
  for _ in 0 ..< n: w.step(dt)
  ms(t) / float(n)

proc timeScan[P: static bool](w: PhysicsWorld[R]; dt: R; n: int): float =
  when defined(slice67Baseline):
    return 0.0
  else:
    let t = getMonoTime()
    for _ in 0 ..< n:
      when P:
        if w.checkWorldFinite(dt, npPreStep).isOk: inc sink
      else:
        if w.checkWorldFinite(dt, npPostStep).isOk: inc sink
    ms(t) / float(n)

proc limitFor(name: string): tuple[kind: string, limit: float] =
  case name
  of "contacts256", "gran512", "mpm216", "mpm1728", "euler16", "ocean": ("e2e", 5.0)
  of "spheres1000": ("e2e", 15.0)
  of "gran64": ("scan", 10.0)
  of "terrain257": ("ms", 0.020)
  of "empty": ("ms", 0.002)
  else: ("none", 0.0)

proc printHashes() =
  for name in finiteScenes:
    var a = makeScene[R](name)
    var c = a
    var pool = initForkJoinPool(4)
    for _ in 0 ..< 12:
      a.step(dtOf[R](name))
      c.stepParallel(dtOf[R](name), pool)
    pool.shutdown()
    echo prec, "\t", name, "\t", digest(a), "\t", digest(c)
  echo prec, "\tdirectBox\t", directBox[R]()
  echo prec, "\tdirectHash\t", directHash[R]()

# Controlled baseline child: receives commands and reports one timed round.
proc serve() =
  var w = makeScene[R]("empty")
  var dt = R(1) / R(60)
  for line in stdin.lines:
    let p = line.split('\t')
    case p[0]
    of "init":
      w = makeScene[R](p[1])
      dt = dtOf[R](p[1])
      for _ in 0 ..< 10: w.step(dt)
      echo "ok"
    of "run":
      echo timeSteps(w, dt, parseInt(p[2]))
    of "hash":
      echo digest(w)
    of "quit": break
    else: echo "unknown"
    flushFile(stdout)

proc ask(p: Process; cmd: string): string =
  p.inputStream.write(cmd & "\n")
  p.inputStream.flush()
  p.outputStream.readLine().strip()

proc main() =
  var writeBase, compare, only, alternate: string
  var hashes = false
  for a in commandLineParams():
    if a == "--hashes": hashes = true
    elif a == "--serve":
      serve()
      return
    elif a.startsWith("--write-baseline="): writeBase = a[17 .. ^1]
    elif a.startsWith("--compare="): compare = a[10 .. ^1]
    elif a.startsWith("--scene="): only = a[8 .. ^1]
    elif a.startsWith("--alternate="): alternate = a[12 .. ^1]
    else:
      stderr.writeLine "unknown argument: " & a
      quit 2
  if hashes:
    printHashes()
    return

  var base = initTable[string, Table[string, string]]()
  if compare.len > 0:
    for line in lines(compare):
      if line.len == 0 or line.startsWith("#"): continue
      let p = line.split('\t')
      doAssert p.len >= 4, "invalid baseline row"
      if p[0] == prec:
        if p[1] notin base: base[p[1]] = initTable[string, string]()
        base[p[1]][p[2]] = p[3]

  var child: Process
  if alternate.len > 0:
    child = startProcess(alternate, args = ["--serve"], options = {poUsePath})

  var output = ""
  var failures = 0
  echo "prec\tscene\tref_ms\tstep_ms\tpre_ms\tpost_ms\te2e_pct\tscan_pct\tns_per_body\tref_allocs\tallocs\tscan_allocs\treps\thash_equal\tresult"
  for name in benchScenes:
    if only.len > 0 and name != only: continue
    var a = makeScene[R](name)
    var b = a
    let dt = dtOf[R](name)
    let internal = compare.len == 0 and alternate.len == 0
    when not defined(slice67Baseline):
      if internal and writeBase.len == 0: b.setNumericalPolicy(npLegacyOff)
    for _ in 0 ..< 10:
      a.step(dt)
      b.step(dt)
    if child != nil: discard ask(child, "init\t" & name)

    var reps = 1
    if name != "euler16":
      let t0 = getMonoTime()
      if child != nil:
        let x = parseFloat(ask(child, "run\t1"))
        let y = timeSteps(a, dt, 1)
        let one = max(min(x, y), 0.000001)
        while reps < 100000 and one * float(reps) < 20.0: reps *= 2
      else:
        let x = timeSteps(b, dt, 1)
        let y = timeSteps(a, dt, 1)
        let one = max(min(x, y), 0.000001)
        while reps < 100000 and one * float(reps) < 20.0: reps *= 2
      discard t0

    var scanReps = 1
    when not defined(slice67Baseline):
      while scanReps < 1_048_576:
        let t = timeScan[true](a, dt, scanReps) * float(scanReps)
        if t >= 2.0: break
        scanReps *= 4

    var st, rf, pre, post: seq[float]
    for round in 0 ..< 9:
      if child != nil:
        if round mod 2 == 0:
          rf.add parseFloat(ask(child, "run\t" & $reps))
          st.add timeSteps(a, dt, reps)
        else:
          st.add timeSteps(a, dt, reps)
          rf.add parseFloat(ask(child, "run\t" & $reps))
      elif internal or writeBase.len == 0:
        if internal and writeBase.len == 0:
          if round mod 2 == 0:
            rf.add timeSteps(b, dt, reps)
            st.add timeSteps(a, dt, reps)
          else:
            st.add timeSteps(a, dt, reps)
            rf.add timeSteps(b, dt, reps)
        else:
          st.add timeSteps(a, dt, reps)
      else:
        st.add timeSteps(a, dt, reps)
      when not defined(slice67Baseline):
        pre.add timeScan[true](a, dt, scanReps)
        post.add timeScan[false](a, dt, scanReps)

    let stepMs = med(st)
    let preMs = if pre.len > 0: med(pre) else: 0.0
    let postMs = if post.len > 0: med(post) else: 0.0
    var refMs = stepMs
    if rf.len > 0: refMs = med(rf)
    elif compare.len > 0:
      doAssert name in base, "baseline missing scene " & name
      refMs = parseFloat(base[name]["step_ms"])

    var al, rl = -1'i64
    var sl = -1'i64
    let an = if name == "euler16": 1 else: 20
    when defined(nimAllocStats):
      var c = makeScene[R](name)
      for _ in 0 ..< 10: c.step(dt)
      al = int64((measureAllocDelta:
        for _ in 0 ..< an: c.step(dt)).allocs)
      var d = makeScene[R](name)
      when not defined(slice67Baseline):
        d.setNumericalPolicy(npLegacyOff)
      for _ in 0 ..< 10: d.step(dt)
      rl = int64((measureAllocDelta:
        for _ in 0 ..< an: d.step(dt)).allocs)
      when not defined(slice67Baseline):
        sl = int64((measureAllocDelta:
          for _ in 0 ..< 20:
            if c.checkWorldFinite(dt, npPreStep).isOk: inc sink
            if c.checkWorldFinite(dt, npPostStep).isOk: inc sink).allocs)
      if compare.len > 0 and name in base and "allocs" in base[name]:
        rl = parseBiggestInt(base[name]["allocs"])

    var equal = true
    if child != nil:
      equal = ask(child, "hash") == digest(a)
    elif internal and writeBase.len == 0:
      equal = digest(a) == digest(b)

    let e2e = 100.0 * (stepMs - refMs) / refMs
    let scanPct = 100.0 * (preMs + postMs) / refMs
    let nspb = if a.arena.len > 0: (preMs + postMs) * 1e6 / float(a.arena.len) else: 0.0
    let lim = limitFor(name)
    var ok = equal
    when not defined(slice67Baseline):
      if writeBase.len == 0:
        case lim.kind
        of "e2e": ok = ok and e2e <= lim.limit
        of "scan": ok = ok and scanPct <= lim.limit
        of "ms": ok = ok and preMs + postMs <= lim.limit
        else: discard
        if name == "spheres1000": ok = ok and nspb <= 30.0
        if al >= 0: ok = ok and al == rl and sl == 0
    if not ok: inc failures
    let status = if writeBase.len > 0: "baseline" elif ok: "PASS" else: "FAIL"
    echo [prec, name, f(refMs), f(stepMs), f(preMs, 6), f(postMs, 6), f(e2e, 2), f(scanPct, 2),
          f(nspb, 2), $rl, $al, $sl, $reps, $equal, status].join("\t")
    flushFile(stdout)
    output.add prec & "\t" & name & "\tstep_ms\t" & $stepMs & "\n"
    output.add prec & "\t" & name & "\tallocs\t" & $al & "\n"

  if writeBase.len > 0:
    var mode = fmWrite
    if fileExists(writeBase):
      # Preserve the other precision's rows.
      var kept = ""
      for line in lines(writeBase):
        if line.len > 0 and not line.startsWith(prec & "\t"): kept.add line & "\n"
      writeFile(writeBase, kept)
      mode = fmAppend
    var fo = open(writeBase, mode)
    fo.write(output)
    fo.close()
  if child != nil:
    child.inputStream.write("quit\n")
    child.inputStream.flush()
    discard child.waitForExit()
    child.close()
  echo prec, " failures=", failures, " sink=", sink
  if failures > 0: quit 1

main()
