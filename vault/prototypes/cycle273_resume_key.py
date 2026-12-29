#!/usr/bin/env python3
# Cycle 273: executable specification for the proposed Slice 69 resume keys.
# Proposed Nim implementation uses SHA-256 over length-prefixed canonical fields.
import hashlib, json, copy

def digest(obj):
    data=json.dumps(obj,sort_keys=True,separators=(",",":"),ensure_ascii=False).encode()
    return hashlib.sha256(data).hexdigest()

def source_key(files):
    # Content hashes, including untracked files; independent of documentation-only commits.
    return digest({"schema":"s69-source-v1","files":{p:hashlib.sha256(b).hexdigest() for p,b in sorted(files.items())}})

def compile_key(source,spec):
    return digest({"schema":"s69-compile-v1","source":source,"spec":spec})

def job_key(compiled,job):
    return digest({"schema":"s69-job-v1","compile":compiled,"job":job})

def can_reuse(record,current):
    return bool(record and record.get("key")==current and record.get("exit")==0
                and record.get("failed")==0 and not record.get("timeout")
                and record.get("coverage_ok") and record.get("log_present"))

if __name__=="__main__":
    files={"src/a.nim":b"a","tests/test_a.nim":b"b"}
    src=source_key(files)
    spec={"file":"test_a","mode":"per-file","effective_args":["c","--opt:speed"],
          "effective_c":["-O3","-ffp-contract=off"],
          "nim":{"version":"2.4.4","hash":"example"},
          "cc":{"version":"gcc 14.2.0"},"platform":"linux-amd64",
          "configs":{"config.nims":"hash1","tests/test_a.nims":"hash2"},
          "defines":[],"environment":{}}
    ck=compile_key(src,spec)
    job={"shard":0,"shard_count":2,"tests":["S::A"],"manifest_hash":"m1"}
    jk=job_key(ck,job)
    rec={"key":jk,"exit":0,"failed":0,"timeout":False,"coverage_ok":True,"log_present":True}
    checks={"unchanged":can_reuse(rec,jk)}
    changes={
      "flags":("effective_args",["c"]),
      "c flags":("effective_c",["-O1","-ffp-contract=off"]),
      "nim version":("nim",{"version":"2.4.5","hash":"example"}),
      "cc version":("cc",{"version":"gcc 15"}),
      "mode":("mode","debug"),
      "per-file config":("configs",{"config.nims":"hash1","tests/test_a.nims":"changed"}),
      "defines":("defines",["nimAllocStats"])}
    for label,(field,value) in changes.items():
        s=copy.deepcopy(spec);s[field]=value
        checks[label]=not can_reuse(rec,job_key(compile_key(src,s),job))
    for label,(field,value) in {
        "shard tests":("tests",["S::B"]),
        "shard manifest":("manifest_hash","m2"),
        "shard count":("shard_count",3)}.items():
        j=copy.deepcopy(job);j[field]=value
        checks[label]=not can_reuse(rec,job_key(ck,j))
    checks["source"]=not can_reuse(rec,job_key(compile_key(source_key({**files,"src/a.nim":b"changed"}),spec),job))
    checks["untracked source"]=source_key({**files,"src/new.nim":b"x"})!=src
    checks["legacy key rejected"]=not can_reuse({**rec,"key":"0123456789abcdef"},jk)
    checks["failed result rejected"]=not can_reuse({**rec,"failed":1},jk)
    print(json.dumps(checks,indent=2))
    if not all(checks.values()):raise SystemExit(1)
