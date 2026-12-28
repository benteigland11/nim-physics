import std/[tables, strformat]
import parallel_test_runner_lib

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
