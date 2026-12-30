import std/[tables, strformat]
import parallel_test_runner_lib, parallel_test_groups

let timings = {"test_fast": 2.0, "test_slow": 40.0, "test_mid": 10.0}.toTable
let order = lptOrder(["test_fast", "test_mid", "test_new", "test_slow"], timings)
echo "LPT order: ", order
let results = @[
  RunResult(name: "test_fast", exitCode: 0, seconds: 2.1, okCount: 5),
  RunResult(name: "test_mid", exitCode: 1, seconds: 9.8, okCount: 3, failedCount: 1),
  RunResult(name: "test_slow", exitCode: 0, seconds: 41.0, okCount: 12)]
let baseline = {"test_fast": 5, "test_mid": 4, "test_slow": 12}.toTable
let v = verdict(["test_fast", "test_mid", "test_new", "test_slow"], results, baseline)
for f in v.failures: echo &"FAILED {f.name}: {f.status} {f.detail}"
echo &"passed={v.passed} totalOk={v.totalOk} makespan(2 workers)={simulateMakespan([40.0, 10.0, 2.0], 2)}"

let plan = ShardPlan(sourceSha256: sha256Hex("example source"),
  inventory: @[TestEntry(suite: "example", test: "first", seconds: 2),
               TestEntry(suite: "example", test: "second", seconds: 1)],
  shards: lptPartition([2.0, 1.0], 2))
validateShardPlan(plan)
let merged = aggregateShards(plan, [
  ShardResult(index: 0, log: "\n[Suite] example\n  [OK] first\n"),
  ShardResult(index: 1, log: "\n[Suite] example\n  [OK] second\n")])
echo "merged shards passed: ", merged.passed, ", tests: ", merged.okCount
let budget = parseTimeBudget("# schema=1\n@target_s\t10\n@limit_s\t20\n@baseline_wall_s\tnone\n")
let budgetReport = evaluateBudget(budget,
  BudgetRun(wallS: 12, eligible: true, selectedFiles: 1, budgetPresent: true),
  BudgetRules(fileFactor: 1.5, fileSlackS: 20, newFileS: 120, suiteFactor: 1.2))
echo "budget: ", budgetReport.status, " ", budgetReport.warnings

var hasher = initSha256()
hasher.updateSha256("compiled ")
hasher.updateSha256("binary")
let binaryKey = compileInputKey([(name: "binary", fields: @[hasher.finishSha256()])])
echo "binary key: ", binaryKey
echo "reuse decision: ", decideBinaryReuse(true, true, true, true, true, true, false)

let groups = parseCompileGroups(
  """{"schema":1,"groups":[{"id":"pair","members":["test_a","test_b"]}]}""",
  ["test_a", "test_b"])
echo "compile groups: ", partitionCompileGroups(groups, ["test_a", "test_b"]).len
let content = "content whose digest is independent of the selected backend"
doAssert fastSha256Hex(content) == sha256Hex(content)
let beforeDigests = digestGroups([(name: "identity", fields: @["a"])])
let afterDigests = digestGroups([(name: "identity", fields: @["b"])])
echo "changed inputs: ", explainReuse(beforeDigests, afterDigests).groups
