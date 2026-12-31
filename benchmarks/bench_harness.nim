## Reproducible benchmark harness wrapping Cartograph widgets
## universal-bench-stats-nim and universal-fp-state-hash-nim.

import std/[os, strutils]
import ../cg/universal_bench_stats_nim/src/bench_stats_lib
import ../cg/universal_fp_state_hash_nim/src/fp_state_hash_lib

export bench_stats_lib
export fp_state_hash_lib

type
  BenchCliOptions* = object
    scene*: string
    prec*: string
    threads*: string
    warmup*: int
    frames*: int
    csvPath*: string
    allocAudit*: bool
    validateHashes*: bool
    requireZeroAlloc*, reportOnly*, warmupGiven*, framesGiven*: bool

proc parseBenchCli*(): BenchCliOptions =
  result = BenchCliOptions(
    scene: "all",
    prec: "both",
    threads: "all",
    warmup: 20,
    frames: 100,
    csvPath: "",
    allocAudit: false,
    validateHashes: false,
  )
  for i in 1 .. paramCount():
    let arg = paramStr(i)
    if arg.startsWith("--scene="):
      result.scene = arg[8 .. ^1]
    elif arg.startsWith("--prec="):
      result.prec = arg[7 .. ^1]
    elif arg.startsWith("--threads="):
      result.threads = arg[10 .. ^1]
    elif arg.startsWith("--warmup="):
      result.warmup = parseInt(arg[9 .. ^1])
    elif arg.startsWith("--frames="):
      result.frames = parseInt(arg[9 .. ^1])
    elif arg.startsWith("--csv="):
      result.csvPath = arg[6 .. ^1]
    elif arg == "--alloc-audit":
      result.allocAudit = true
    elif arg == "--validate-hashes":
      result.validateHashes = true

func shouldRunScene*(opt: BenchCliOptions; name: string): bool =
  if opt.requireZeroAlloc or opt.reportOnly or opt.allocAudit:
    return opt.scene == "all" or name in opt.scene.split(',')
  opt.scene == "all" or opt.scene == name

func shouldRunPrec*(opt: BenchCliOptions; prec: string): bool =
  opt.prec == "both" or opt.prec == prec

func selectedThreadCounts*(opt: BenchCliOptions): seq[int] =
  if opt.threads == "all":
    return @[1, 2, 4, 8]
  @[max(1, parseInt(opt.threads))]
