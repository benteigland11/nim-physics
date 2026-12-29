#!/usr/bin/env python3
# Cycle 273 isolated compile/run probe. Run from /workspace/nim-physics.
# Does not modify build/test_runs/current or the main nimcache.
import os, sys, json, time, subprocess, threading, signal, hashlib, bisect, collections
from pathlib import Path

ROOT = Path("/workspace/nim-physics")
OUT = ROOT / "build/s69_exp"
OUT.mkdir(parents=True, exist_ok=True)
LOCK = threading.RLock()

FLAGS = {
 "debug": [],
 "speed": ["--opt:speed"],
 "o1": ["--passC:-O1"],
 "size": ["--opt:size"],
 "speed_noline": ["--opt:speed", "--lineTrace:off"],
 "debug_as_speedfile": ["--opt:none"],
}
ACTIVE = set()
STOP = threading.Event()

def save(path, obj):
    tmp = str(path) + ".tmp"
    Path(tmp).write_text(json.dumps(obj, indent=2))
    os.replace(tmp, path)

def parse_log(data):
    tests, rows = [], []
    suite = ""
    block = []
    for raw in data.decode("utf8", "replace").splitlines():
        line = raw.strip()
        if raw.startswith("[Suite] "):
            if block: rows.append(("preamble", "\n".join(block)))
            block = []
            suite = raw[len("[Suite] "):]
            continue
        if line.startswith(("[OK]", "[FAILED]", "[SKIPPED]")):
            status = line[1:line.index("]")]
            name = line[len(status)+2:].strip()
            tests.append({"suite": suite, "name": name, "status": status,
                          "output": block})
            block = []
        else:
            block.append(raw)
    if any(x.strip() for x in block):
        rows.append(("trailing", "\n".join(block)))
    return tests, rows

def key(t):
    return t["suite"] + "::" + t["name"]

def symbols(binary):
    try:
        txt = subprocess.check_output(["nm", "-n", "--defined-only", str(binary)], text=True, stderr=subprocess.DEVNULL)
    except Exception:
        return [], []
    a, n = [], []
    for l in txt.splitlines():
        p = l.split(None, 2)
        if len(p) == 3 and p[1] in ("t", "T", "w", "W"):
            a.append(int(p[0], 16)); n.append(p[2])
    return a, n

# Software CPU-clock sampling through perf_event_open; no perf binary is installed.
import ctypes, struct
class Attr(ctypes.Structure):
    _fields_ = [
      ("type", ctypes.c_uint32), ("size", ctypes.c_uint32), ("config", ctypes.c_uint64),
      ("sample_freq", ctypes.c_uint64), ("sample_type", ctypes.c_uint64),
      ("read_format", ctypes.c_uint64), ("flags", ctypes.c_uint64),
      ("wakeup_events", ctypes.c_uint32), ("bp_type", ctypes.c_uint32),
      ("config1", ctypes.c_uint64), ("config2", ctypes.c_uint64),
      ("rest", ctypes.c_uint64 * 8)]

libc = ctypes.CDLL(None, use_errno=True)
import mmap

def execute(cmd, log, timeout=480, profile=False, binary=None):
    """Run one command in its own process group, recording timestamps."""
    t0 = time.time()
    reader = None
    chunks = []
    events = []
    p = subprocess.Popen(cmd, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         start_new_session=True)
    with LOCK: ACTIVE.add(p)
    def read_out():
        for raw in iter(p.stdout.readline, b""):
            chunks.append(raw)
            line = raw.decode("utf8","replace").strip()
            if line.startswith(("[OK]", "[FAILED]", "[SKIPPED]", "[Suite]")):
                events.append([round(time.time()-t0, 3), line])
    reader = threading.Thread(target=read_out)
    reader.start()

    samplers = {}
    samples = collections.Counter()
    profile_error = None
    def drain():
        for tid, (fd, mm) in samplers.items():
            # perf_mmap offset: data_head at 1024, data_tail at 1032
            head = struct.unpack_from("<Q", mm, 1024)[0]
            tail = struct.unpack_from("<Q", mm, 1032)[0]
            size = mm.size() - 4096
            def get(off, n):
                st = off % size
                if st+n <= size:
                    return mm[4096+st:4096+st+n]
                return mm[4096:4096] + mm[4096+st:4096+size] + mm[4096:4096+(st+n-size)]
            while tail < head:
                typ, misc, sz = struct.unpack("<IHH", get(tail, 8))
                if sz < 8: break
                if typ == 9 and sz >= 16:
                    ip = struct.unpack("<Q", get(tail+8, 8))[0]
                    samples[ip] += 1
                tail += sz
            struct.pack_into("<Q", mm, 1032, tail)

    def add_samplers():
        nonlocal profile_error
        try: tids = os.listdir(f"/proc/{p.pid}/task")
        except FileNotFoundError: return
        for tid_s in tids:
            tid = int(tid_s)
            if tid in samplers: continue
            attr = Attr()
            attr.type = 1 # PERF_TYPE_SOFTWARE
            attr.size = ctypes.sizeof(Attr)
            attr.config = 0 # PERF_COUNT_SW_CPU_CLOCK
            attr.sample_freq = 99
            attr.sample_type = 1 # PERF_SAMPLE_IP
            # disabled=0; exclude_kernel bit 5, exclude_hv bit 6, freq bit 10
            attr.flags = (1<<5) | (1<<6) | (1<<10)
            attr.wakeup_events = 1
            fd = libc.syscall(298, ctypes.byref(attr), tid, -1, -1, 0)
            if fd < 0:
                profile_error = "perf_event_open errno " + str(ctypes.get_errno())
                continue
            try:
                mm = mmap.mmap(fd, 4096 * 17)
            except Exception as e:
                os.close(fd); profile_error = str(e); continue
            samplers[tid] = (fd, mm)

    maps = []
    timed_out = False
    status = None
    last = 0
    next_profile = t0 + .05
    while True:
        done, st, ru = os.wait4(p.pid, os.WNOHANG)
        now = time.time()
        if done:
            status = st
            break
        if now-t0 > timeout or STOP.is_set():
            timed_out = True
            try: os.killpg(p.pid, signal.SIGTERM)
            except ProcessLookupError: pass
            try:
                time.sleep(.2)
                os.killpg(p.pid, signal.SIGKILL)
            except ProcessLookupError: pass
            _, status, ru = os.wait4(p.pid, 0)
            break
        if profile and now >= next_profile:
            try:
                current_maps = []
                for ml in Path(f"/proc/{p.pid}/maps").read_text().splitlines():
                    parts = ml.split(None, 5)
                    lo, hi = [int(x,16) for x in parts[0].split("-")]
                    current_maps.append((lo,hi,int(parts[2],16),parts[1],parts[5] if len(parts)>5 else ""))
                if current_maps: maps = current_maps
            except FileNotFoundError: pass
            add_samplers()
            drain()
            next_profile = now + .2
        time.sleep(.02)
    code = os.waitstatus_to_exitcode(status)
    p.returncode = code
    reader.join(timeout=5)
    elapsed = time.time()-t0
    with LOCK: ACTIVE.discard(p)
    data = b"".join(chunks)
    Path(log).write_bytes(data)
    if profile:
        drain()
        for fd, mm in samplers.values():
            mm.close(); os.close(fd)
    res = {"wall": round(elapsed,3), "cpu": round(ru.ru_utime+ru.ru_stime,3),
           "maxrss_mb": round(ru.ru_maxrss/1024,1), "exit": code,
           "timeout": timed_out, "command": cmd}
    if profile:
        bpath = str(binary or cmd[-1])
        addrs, names = symbols(bpath)
        bm = [m for m in maps if m[4] == bpath]
        base = min((m[0]-m[2] for m in bm), default=0)
        with open(bpath,"rb") as ef:
            hdr=ef.read(18)
        if struct.unpack_from("<H",hdr,16)[0] != 3: base=0
        agg = collections.Counter()
        for ip, c in samples.items():
            m = next((m for m in maps if m[0] <= ip < m[1]),None)
            if m and m[4] == bpath:
                i = bisect.bisect_right(addrs, ip-base)-1
                agg[names[i] if i >= 0 else "unknown"] += c
            else:
                agg["external:"+(os.path.basename(m[4]) if m else "unknown")] += c
        res["profile"] = {"samples": sum(samples.values()), "threads": len(samplers),
                          "error": profile_error, "top": agg.most_common(100)}
    return res, data, events

def run_tests(binary, folder, label, args=(), timeout=480, profile=False):
    binary = str(binary)
    res, data, events = execute(["nice","-n","10","stdbuf","-oL","-eL",binary,*args],
                                Path(folder)/(label+".log"), timeout=timeout,
                                profile=profile, binary=binary)
    tests, extra = parse_log(data)
    # stdbuf replaces itself with the program, so the pid is the test binary.
    prev = 0
    times = []
    suite = ""
    for ts, line in events:
        if line.startswith("[Suite] "):
            suite = line[len("[Suite] "):]
        else:
            status = line[1:line.index("]")]
            name = line[len(status)+2:].strip()
            times.append({"test": suite+"::"+name, "seconds": round(ts-prev,3), "end": ts})
            prev = ts
    res.update(ok=sum(t["status"]=="OK" for t in tests),
               failed=sum(t["status"]=="FAILED" for t in tests),
               skipped=sum(t["status"]=="SKIPPED" for t in tests),
               per_test=times, sha256=hashlib.sha256(data).hexdigest())
    return res

def compile_one(name, variant, timeout=360):
    d = OUT / variant / name
    d.mkdir(parents=True, exist_ok=True)
    binary = d / name
    cmd = ["nice","-n","10","nim","c","--hints:off","--path:src","--parallelBuild:1",
           f"--nimcache:{d/'cache'}", f"-o:{binary}", *FLAGS[variant], f"tests/{name}.nim"]
    label = "compile_cold" if not (d/"result.json").exists() else "compile_warm"
    res, _, _ = execute(cmd, d/(label+".log"), timeout=timeout)
    return res, binary

DEADLINE = float(os.environ.get("S69_DEADLINE", str(time.time()+600)))

def job(item):
    name, variant = item[:2]
    opts = item[2] if len(item)>2 else {}
    if STOP.is_set() or time.time() > DEADLINE-15: return
    d = OUT / variant / name
    d.mkdir(parents=True, exist_ok=True)
    result = {"file":name,"variant":variant,"flags":FLAGS[variant],
              "load_start":os.getloadavg(),"started":time.time()}
    c, binary = compile_one(name, variant)
    result["cold_compile"] = c
    save(d/"result.json",result)
    if c["exit"]==0 and not STOP.is_set():
        w, _ = compile_one(name, variant)
        result["warm_compile"] = w
        save(d/"result.json",result)
        remaining = max(1, DEADLINE-time.time())
        r = run_tests(binary,d,"run",args=opts.get("args",[]),
                      timeout=min(remaining,opts.get("timeout",600)),
                      profile=opts.get("profile",False))
        result["run"] = r
        base = ROOT/"build/test_runs/current"/(name+".log")
        result["identical_to_baseline"] = (d/"run.log").read_bytes()==base.read_bytes()
    result["load_end"] = os.getloadavg()
    save(d/"result.json",result)
    print(json.dumps({k:v for k,v in {
        "file":name,"variant":variant,"cold":c["wall"],
        "warm":result.get("warm_compile",{}).get("wall"),
        "run":result.get("run",{}).get("wall"),
        "ok":result.get("run",{}).get("ok"),
        "failed":result.get("run",{}).get("failed"),
        "exit":result.get("run",{}).get("exit",c["exit"]),
        "identical":result.get("identical_to_baseline")}.items()}),flush=True)

def pool(fn, items, workers=4):
    items=list(items); idx=[0]
    def worker():
        while True:
            with LOCK:
                if idx[0]>=len(items): return
                it=items[idx[0]]; idx[0]+=1
            try: fn(it)
            except Exception:
                import traceback; traceback.print_exc()
    ts=[threading.Thread(target=worker) for _ in range(min(4,workers))]
    for t in ts:t.start()
    for t in ts:t.join()

def handle(sig, frame):
    STOP.set()
    with LOCK:
        for p in list(ACTIVE):
            try: os.killpg(p.pid,signal.SIGTERM)
            except ProcessLookupError: pass

if __name__=="__main__":
    signal.signal(signal.SIGTERM,handle); signal.signal(signal.SIGINT,handle)
    jobs=json.loads(Path(sys.argv[1]).read_text())
    pool(job,jobs,int(sys.argv[2]) if len(sys.argv)>2 else 4)
