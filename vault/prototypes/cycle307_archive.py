import json, os, shutil, tarfile, subprocess
from pathlib import Path
root = Path("/workspace/nim-physics")
os.chdir(root)
dst = root / "vault/prototypes/cycle307_logs/baseline"
dst.mkdir(parents=True, exist_ok=True)
cur = root / "build/test_runs/current"
for p in cur.iterdir():
    if p.is_file():
        shutil.copy2(p, dst / p.name)
for n in ["timings.tsv", "history.jsonl"]:
    shutil.copy2(root / "build/test_runs" / n, dst / ("test_runs_" + n))
with tarfile.open(dst / "job_logs.tar.gz", "w:gz") as t:
    t.add(cur / "jobs", arcname="jobs")
lines = (root / "vault/prototypes/cycle304_logs/per_test.tsv").read_text().splitlines()
rows = []
seen = set()
for l in lines[1:]:
    if not l: continue
    a = l.split("\t")
    k = (a[0], a[2])
    if k not in seen:
        seen.add(k)
        rows.append("\t".join(k))
(root / "vault/prototypes/cycle307_logs/baseline_tests.tsv").write_text("file\tsuite::test\n" + "\n".join(sorted(rows)) + "\n")
print(len(rows), len(set(tuple(l.split("\t")) for l in [])))
subprocess.run(["du","-sh",str(dst)])
