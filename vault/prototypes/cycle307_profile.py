#!/usr/bin/env python3
# Short baseline profiles before production edits. A timeout intentionally bounds each run.
import sys, json, shutil, hashlib
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cycle281_profile_probe as pp
repo = HERE.parent.parent
pp.ROOT = Path("/workspace/s77-build/baseline")
cases = [
 ("test_slice56_mooring_cables", "Slice 56 Mooring & Subsea Cables [float64]::S56-5: steady current drag equilibrium and deflection growth"),
 ("test_slice14_pbf_fluid", "Slice 14 — Layer 6 3D XPBD-PBF Fluids (FLD-1 .. FLD-10)::FLD-9: Bitwise Determinism Across T=1,2,4,8 (Pure Fluid & Two-Way Coupled)"),
]
if len(sys.argv) > 1:
    cases = [(sys.argv[1], a) for a in sys.argv[2:]]
result = []
for t, sel in cases:
    b = Path("/workspace/s77-build") / (t + ".profile.bin")
    shutil.copy2(repo / "build/tests" / t, b)
    r = pp.run_tests(b, "/workspace/s77-build", "profile_" + t, args=[sel], timeout=10, profile=True)
    r["test"] = t
    r["selector"] = sel
    r["binary_sha256"] = hashlib.sha256(b.read_bytes()).hexdigest()
    r["baseline_commit"] = "d241107"
    result.append(r)
    print(t, {k:v for k,v in r.items() if k not in ("profile","per_test","command")}, flush=True)
    print(r.get("per_test"), flush=True)
    p = r.get("profile", {})
    print("samples", p.get("samples"), "error", p.get("error"))
    for n,c in p.get("top", [])[:30]:
        print(c, round(100*c/max(1,p["samples"]),1), n, flush=True)
out = HERE / "cycle307_logs/profiles.json"
if len(sys.argv) > 1:
    out = Path("/workspace/s77-build/extra_profiles.json")
out.write_text(json.dumps(result, indent=2) + "\n")
