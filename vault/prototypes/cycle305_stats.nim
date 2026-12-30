import std/[json, os, strutils, tables]
import ../../cg/universal_bench_stats_nim/src/bench_stats_lib

var groups = initOrderedTable[string, seq[float]]()
proc addSample(k: string; v: float) =
  if k notin groups: groups[k] = @[]
  groups[k].add v * 1000.0

let dir = currentSourcePath().parentDir / "cycle305_logs"
for (file, prefix) in [("runner.jsonl", "runner"), ("runtime_pairs.jsonl", "runtime")]:
  if fileExists(dir / file):
    for line in readFile(dir / file).splitLines:
      if line.len == 0: continue
      let j = parseJson(line)
      if prefix == "runner":
        if j.hasKey("label") and j["label"].getStr.startsWith("pair_"):
          addSample(j["label"].getStr & "/" & j["variant"].getStr, j["wall"].getFloat)
      else:
        addSample("runtime/" & j["test"].getStr & "/" & j["tag"].getStr.split("_")[0], j["wall"].getFloat)

var output = newJObject()
for k, v in groups:
  let s = computeBenchStats(v)
  output[k] = %*{"count": s.count, "median_s": s.medianMs / 1000.0,
                 "iqr_s": s.iqrMs / 1000.0, "mad_s": s.madMs / 1000.0,
                 "min_s": s.minMs / 1000.0, "max_s": s.maxMs / 1000.0}
writeFile(dir / "bench_stats.json", pretty(output))
echo pretty(output)
