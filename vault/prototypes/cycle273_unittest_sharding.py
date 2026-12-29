#!/usr/bin/env python3
# Cycle 273 compile-once sharding prototype.
# Usage (from /workspace/nim-physics):
#   python3 vault/prototypes/cycle273_walltime_probe.py ...   # compiles/runs reference
#   python3 vault/prototypes/cycle273_unittest_sharding.py <test> <variant> <shards>
# Compiles the file once into its own cache unless S69_REUSE=1, in which case it
# reuses the single binary produced by cycle273_walltime_probe.py.
import sys, os, json, time, signal, hashlib, copy
from pathlib import Path
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import cycle273_walltime_probe as p

def partition(inventory, weights, n):
    names = list(inventory)
    if n < 1 or len(set(names)) != len(names):
        raise ValueError("invalid shard count or duplicate inventory entries")
    n = min(n, len(names))
    shards = [{"tests": [], "weight": 0.0} for _ in range(n)]
    order = sorted(range(len(names)), key=lambda i: (-weights.get(names[i], 0.0), i))
    for i in order:
        k = min(range(n), key=lambda j: (shards[j]["weight"], j))
        shards[k]["tests"].append(names[i]); shards[k]["weight"] += weights.get(names[i], 0.0)
    index = {name:i for i,name in enumerate(names)}
    for s in shards:
        s["tests"].sort(key=index.get)
    return shards

def add_new_tests(plan, inventory):
    plan = copy.deepcopy(plan)
    assigned = {t for s in plan for t in s["tests"]}
    unknown = assigned - set(inventory)
    if unknown:
        raise ValueError("manifest contains unknown tests: " + repr(sorted(unknown)))
    added = [t for t in inventory if t not in assigned]
    # Deterministic destination for tests added after the manifest was recorded.
    if added:
        if not plan: raise ValueError("no shards")
        plan[-1]["tests"].extend(added)
    return plan, added

def validate_plan(plan, inventory):
    flat = [t for s in plan for t in s["tests"]]
    if any(not s["tests"] for s in plan):
        return "empty shard (unittest would run every test)"
    if len(flat) != len(set(flat)):
        return "duplicate assignment"
    if set(flat) != set(inventory):
        return "incomplete or unknown assignment"
    # unittest checks exact equality before glob matching; verify() checks actual output.
    return None

def verify(plan, results, logs, reference):
    ref_tests, ref_extra = p.parse_log(reference)
    inventory = [p.key(t) for t in ref_tests]
    err = validate_plan(plan, inventory)
    if err: return False, err
    if len(results) != len(plan) or len(logs) != len(plan):
        return False, "missing shard result"
    actual = []
    for i, (s, r, log) in enumerate(zip(plan, results, logs)):
        if r["exit"] != 0 or r.get("timeout"):
            return False, f"shard {i} exited {r['exit']}"
        tests, extra = p.parse_log(log)
        if [p.key(t) for t in tests] != s["tests"]:
            return False, f"shard {i} output does not match its assignment"
        if any(t["status"] != "OK" for t in tests):
            return False, f"shard {i} has failed or skipped tests"
        if any(text.strip() for _, text in extra):
            return False, f"shard {i} has output outside tests"
        actual.extend(tests)
    by = {p.key(t):t for t in actual}
    if len(actual) != len(by) or set(by) != set(inventory):
        return False, "union differs from inventory"
    ref = {p.key(t):t for t in ref_tests}
    different = [t for t in inventory if by[t] != ref[t]]
    return (not different), ("exact" if not different else "different test output: " + repr(different))

def normalize_timing(name, data):
    import re
    if name == "test_slice57_snapshot_subsystems":
        return re.sub(rb"(?m)^(  \[S57-A float(?:32|64)\] cases=\d+, all immediate\+60-step hashes equal: (?:true|false), elapsed )[0-9.]+( s)$",
                      rb"\1<TIME>\2", data)
    return data

def main():
    name, variant, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
    workers = int(os.environ.get("S69_WORKERS","4"))
    d = p.OUT / "sharding" / (name+"_"+variant)
    d.mkdir(parents=True,exist_ok=True)
    compile_result = None
    if os.environ.get("S69_REUSE") == "1":
        binary = p.OUT/variant/name/name
    else:
        binary = d/name
        cmd=["nice","-n","10","nim","c","--hints:off","--path:src","--parallelBuild:1",
             f"--nimcache:{d/'cache'}",f"-o:{binary}",*p.FLAGS[variant],f"tests/{name}.nim"]
        compile_result,_,_=p.execute(cmd,d/"compile.log",timeout=360)
        if compile_result["exit"]: raise SystemExit("compilation failed")
    sha=hashlib.sha256(binary.read_bytes()).hexdigest()
    ref_path=Path(os.environ.get("S69_REFERENCE",str(p.ROOT/"build/test_runs/current"/(name+".log"))))
    reference=ref_path.read_bytes()
    tests,extra=p.parse_log(reference)
    if not tests:
        raise SystemExit("unsupported: no unittest entries; run this file unsharded")
    inventory=[p.key(t) for t in tests]
    weights={}
    timing=p.OUT/variant/name/"result.json"
    if timing.exists():
        rj=json.loads(timing.read_text())
        weights={t["test"]:t["seconds"] for t in rj.get("run",{}).get("per_test",[])}
    plan=partition(inventory,weights,n)
    manifest_note=[]
    # Simulate an inventory update: remove the last test from the stored manifest.
    stale=copy.deepcopy(plan)
    for s in stale:
        if inventory[-1] in s["tests"]: s["tests"].remove(inventory[-1])
    restored,added=add_new_tests(stale,inventory)
    plan=restored
    manifest_note=added
    err=validate_plan(plan,inventory)
    if err: raise SystemExit(err)

    # No test runs with a nonmatching selector; measures process/filter overhead.
    overhead=[]
    for _ in range(3):
        r=p.run_tests(binary,d,f"overhead_{len(overhead)}",args=["__cycle273_no_such_test__"],timeout=30)
        overhead.append({k:r[k] for k in ("wall","cpu","exit","ok","failed")})

    timeout=float(os.environ.get("S69_TIMEOUT","240"))
    results=[None]*len(plan)
    started=time.time()
    def run(i):
        results[i]=p.run_tests(binary,d,f"shard{i}",args=plan[i]["tests"],timeout=timeout)
    p.pool(run,range(len(plan)),workers)
    wall=time.time()-started
    logs=[(d/f"shard{i}.log").read_bytes() for i in range(len(plan))]
    raw=verify(plan,results,logs,reference)
    norm=verify(plan,results,[normalize_timing(name,l) for l in logs],normalize_timing(name,reference))

    negative={}
    bad=copy.deepcopy(plan); bad[0]["tests"]=bad[0]["tests"][1:]
    nl=logs[:]
    negative["missing test"]=verify(bad,results,nl,reference)
    bad=copy.deepcopy(plan); bad[1]["tests"].append(bad[0]["tests"][0])
    negative["duplicate test"]=verify(bad,results,nl,reference)
    negative["missing shard"]=verify(plan,results[:-1],logs[:-1],reference)
    crashed=copy.deepcopy(results); crashed[0]["exit"]=-9
    negative["crashing shard"]=verify(plan,crashed,nl,reference)

    out={"file":name,"variant":variant,"binary":str(binary),"binary_sha256":sha,
         "binary_unchanged":sha==hashlib.sha256(binary.read_bytes()).hexdigest(),
         "compile":compile_result,"reference":str(ref_path),"plan":plan,
         "newly_assigned_tests":manifest_note,"overhead":overhead,
         "wall":round(wall,3),"sum_shard_wall":round(sum(r["wall"] for r in results),3),
         "ok":sum(r["ok"] for r in results),"failed":sum(r["failed"] for r in results),
         "reference_ok":sum(t["status"]=="OK" for t in tests),
         "raw_verification":raw,"normalized_verification":norm,"negative_checks":negative,
         "shards":results}
    p.save(d/"result.json",out)
    print(json.dumps({k:v for k,v in out.items() if k not in ("shards","compile")},indent=2))
    if not norm[0]: raise SystemExit(1)

if __name__=="__main__":
    signal.signal(signal.SIGTERM,p.handle); signal.signal(signal.SIGINT,p.handle)
    main()
