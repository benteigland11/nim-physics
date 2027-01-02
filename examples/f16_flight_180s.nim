## Two F-16s fly the DF-1 180 s viability scene through PhysicsWorld.
## Usage: f16_flight_180s [f32|f64|both] [all|default]
## DF1_OUTPUT_DIR overrides the default output directory build/df1.
import std/[os, strformat]
import ../tests/df1_scene

proc main() =
  let precision = if paramCount() >= 1: paramStr(1) else: "both"
  let extended = (paramCount() >= 2 and paramStr(2) == "all") or getEnv("DF1_EXTENDED") == "1"
  if precision notin ["f32", "f64", "both"]:
    quit("usage: f16_flight_180s [f32|f64|both] [all|default]", 2)
  let output = getEnv("DF1_OUTPUT_DIR", "build/df1")
  var failed = false

  template record(expression: untyped): Df1Result =
    let r = expression
    stdout.write df1Summary(r)
    flushFile(stdout)
    writeDf1(r, output)
    if r.failures.len > 0: failed = true
    r

  proc compare(a, b: Df1Result; what: string) =
    if df1SameTrace(a, b):
      echo what, ": identical hashes and samples"
    else:
      echo what, ": MISMATCH"
      failed = true

  var base64, base32, wind64, wind32: Df1Result
  template precisionRuns(F: typedesc; base, wind: var Df1Result) =
    base = record(runDf1Scene[F](parallel = true))
    let serial = record(runDf1Scene[F](parallel = false))
    compare(base, serial, base.name & " vs " & serial.name)
    wind = record(runDf1Scene[F](parallel = true, crosswind = true))

  if precision in ["f64", "both"]:
    precisionRuns(float64, base64, wind64)
    let rerun = record(runDf1Scene[float64](parallel = true))
    compare(base64, rerun, "f64 parallel rerun")
  if precision in ["f32", "both"]:
    precisionRuns(float32, base32, wind32)
    let rerun = record(runDf1Scene[float32](parallel = true))
    compare(base32, rerun, "f32 parallel rerun")

  if precision == "both":
    for pair in 0 .. 1:
      let d = if pair == 0: df1CrossPrecision(base64, base32) else: df1CrossPrecision(wind64, wind32)
      for j in 0 .. 1:
        let variantName = if pair == 0: "baseline" else: "crosswind"
        let letter = if j == 0: "A" else: "B"
        echo &"{variantName} f32/f64 aircraft {letter}: airspeed RMS {d[j].airspeed:.6f} m/s; altitude RMS {d[j].altitude:.6f} m"
        if not (d[j].airspeed <= 2 and d[j].altitude <= 10): failed = true

  if extended and precision in ["f64", "both"]:
    discard record(runDf1Scene[float64](parallel = true, hz = 30, substeps = 8))
    discard record(runDf1Scene[float64](parallel = true, hz = 120, substeps = 2))
    let refined = record(runDf1Scene[float64](parallel = true, hz = 60, substeps = 8))
    for j in 0 .. 1:
      let coarse = abs(base64.aircraft[j].closure.physicalResidualJ)
      let fine = abs(refined.aircraft[j].closure.physicalResidualJ)
      let letter = if j == 0: "A" else: "B"
      echo &"refinement aircraft {letter}: {coarse:.3f} J -> {fine:.3f} J"
      if not (fine < coarse or fine < 1000): failed = true
  echo "traces written to ", output
  if failed: quit(1)

when isMainModule:
  main()
