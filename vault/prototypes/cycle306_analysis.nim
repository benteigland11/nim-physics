import std/[os, times, monotimes, algorithm, strutils, tables, json]
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib

proc ms(t: MonoTime): float = float((getMonoTime()-t).inNanoseconds)/1e6
proc med(x: seq[float]): float =
  var a=x
  a.sort()
  a[a.len div 2]

let root="/workspace/nim-physics"
var paths:seq[string]
for d in ["src","tests","cg"]:
  for p in walkDirRec(root/d):
    if p.endsWith(".nim") or p.endsWith(".nims"):
      paths.add p
paths.sort()
let tlib=ms
var contents:seq[string]
for p in paths: contents.add readFile(p)

var ta,th,tc,tcache,tm:seq[float]
var first:seq[SourceAnalysis]
for i,c in contents: first.add analyzeSource(c)
var cache=initTable[string,SourceAnalysis]()
for i,c in contents: cache[sha256Hex(c)]=first[i]
var mismatches=0

# Dependency metadata from the preserved? Use current build metadata if present.
var depLists:seq[seq[string]]
for p in walkFiles(root/"build/tests/*.build.json"):
  let j=parseJson(readFile(p))
  var ds:seq[string]
  for d in j["dependencies"]: ds.add d.getStr
  depLists.add ds

var totalDeps=0
for ds in depLists: totalDeps+=ds.len

for round in 0..<3:
  var t=getMonoTime()
  var digest=0
  for c in contents:
    let a=analyzeSource(c)
    digest+=ord(a.safety)
  ta.add ms(t)
  t=getMonoTime()
  for c in contents: digest+=sha256Hex(c).len
  th.add ms(t)
  t=getMonoTime()
  for i,c in contents:
    let now=readFile(paths[i])
    let a=cache[sha256Hex(now)]
    if a!=first[i]: inc mismatches
  tcache.add ms(t)
  t=getMonoTime()
  for n in 0..<1000:
    digest+=expandFilename(paths[n mod paths.len]).len
  tc.add ms(t)
  t=getMonoTime()
  var memo=initTable[string,string]()
  for n in 0..<1000:
    let p=paths[n mod paths.len]
    if p notin memo: memo[p]=expandFilename(p)
    digest+=memo[p].len
  tm.add ms(t)
  doAssert digest>0

var unique=initTable[string,int]()
for ds in depLists:
  for d in ds: unique[d]=unique.getOrDefault(d)+1

echo "source_files=",paths.len
var bytes=0
for p in paths: bytes+=getFileSize(p)
echo "source_bytes=",bytes
echo "analyze_ms=",formatFloat(med(ta),ffDecimal,3),
 " pure_sha_ms=",formatFloat(med(th),ffDecimal,3),
 " reread_hash_cached_analysis_ms=",formatFloat(med(tcache),ffDecimal,3),
 " mismatches=",mismatches
echo "canonical_1000_ms=",formatFloat(med(tc),ffDecimal,3)
echo "metadata_files=",depLists.len," dependency_entries=",totalDeps," unique_dependencies=",unique.len
