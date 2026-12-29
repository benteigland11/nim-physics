#!/usr/bin/env python3
# Compare Cycle 273 probe outputs and estimate full-suite LPT wall time.
import sys,os,json,re,glob,heapq,difflib,statistics
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parent))
import cycle273_walltime_probe as p
ROOT=p.ROOT; OUT=p.OUT

# Timing-only fields observed in the probed files. All other bytes remain significant.
RULES={
 "test_slice57_snapshot_subsystems":[
   (r"^(\s*\[S57-A float(?:32|64)\] cases=\d+, all immediate\+60-step hashes equal: (?:true|false), elapsed )[0-9.]+( s)$",r"\1<TIME>\2")],
 "test_slice65_snapshot_wave4":[
   (r"^(\s*\[S65-7 f(?:32|64)\].*\()[0-9.]+( s\) -> PASS)$",r"\1<TIME>\2"),
   (r"^(\s*\[S65-7 f(?:32|64)\] sweep wall time )[0-9.]+( s)$",r"\1<TIME>\2")],
}
def norm(name,data):
 text=data.decode("utf8")
 for pat,rep in RULES.get(name,[]):
   text=re.sub(pat,rep,text,flags=re.M)
 return text

def load_results():
 rows=[]
 for f in sorted(OUT.glob("*/*/result.json")):
   if f.parent.parent.name=="sharding":continue
   d=json.loads(f.read_text())
   if "variant" in d:rows.append(d)
 return rows

def lpt(times,workers=8):
 h=[0.0]*workers
 for t in sorted(times,reverse=True):
   heapq.heapreplace(h,h[0]+t)
 return max(h)

def baseline():
 rows=[]
 for l in (ROOT/"build/test_runs/current/results.tsv").read_text().splitlines():
   a=l.split("\t")
   if len(a)<4:continue
   try:t=float(a[2])
   except ValueError:continue
   n=a[0]
   run=(ROOT/"build/test_runs/current"/(n+".log")).stat().st_mtime-(ROOT/"build/tests"/n).stat().st_mtime
   rows.append(dict(name=n,total=t,run=max(0,run),compile=max(0,t-run),ok=int(a[3]),
                    opt=(ROOT/"tests"/(n+".nims")).exists()))
 return rows

def comparison():
 out=[]
 for d in load_results():
   n=d["file"];v=d["variant"]
   r=d.get("run")
   row=dict(file=n,variant=v,cold=d["cold_compile"]["wall"],
      warm=d.get("warm_compile",{}).get("wall"))
   if r:
     data=(OUT/v/n/"run.log").read_bytes()
     base=(ROOT/"build/test_runs/current"/(n+".log")).read_bytes()
     args=r["command"][7:]
     ts,extra=p.parse_log(data)
     bt,_=p.parse_log(base)
     bm={p.key(t):t for t in bt}
     nt,_=p.parse_log(norm(n,data).encode())
     nb,_=p.parse_log(norm(n,base).encode())
     nbm={p.key(t):t for t in nb}
     diffs=[p.key(t) for t in nt if nbm.get(p.key(t))!=t]
     row.update(run=r["wall"],cpu=r["cpu"],exit=r["exit"],ok=r["ok"],failed=r["failed"],
       timeout=r["timeout"],subset=bool(args),args=args,
       identical=data==base,normalized_identical=norm(n,data)==norm(n,base),
       normalized_test_diffs=diffs,
       raw_test_diffs=[p.key(t) for t in ts if bm.get(p.key(t))!=t])
     if diffs:
       dl=list(difflib.unified_diff(norm(n,base).splitlines(),norm(n,data).splitlines(),lineterm="",n=0))
       row["diff"]=dl[:30]
   out.append(row)
 return out

def projection():
 base=baseline()
 comp=comparison()
 measured={}
 for c in comp:
   if c["variant"]=="speed" and c.get("exit")==0 and not c.get("subset"):
     measured[c["file"]]=c
 bm={b["name"]:b for b in base}
 ratios={n:c["run"]/bm[n]["run"] for n,c in measured.items() if not bm[n]["opt"]}
 weighted=sum(measured[n]["run"] for n in ratios)/sum(bm[n]["run"] for n in ratios)
 cold={n:c["cold"]/bm[n]["compile"] for n,c in measured.items() if not bm[n]["opt"] and bm[n]["compile"]>1}
 cold_weighted=sum(measured[n]["cold"] for n in cold)/sum(bm[n]["compile"] for n in cold)
 warm=[measured[n]["warm"] for n in ratios]
 scenarios={}
 def add(label,fn):
   vals={b["name"]:fn(b) for b in base}
   total=sum(vals.values())
   scenarios[label]=dict(sum=round(total,1),lower=round(max(total/8,max(vals.values())),1),
                         lpt8=round(lpt(list(vals.values())),1),longest=round(max(vals.values()),1))
 add("Recorded baseline",lambda b:b["total"])

 def selective(b,compile_mode,extrapolate=True,run_factor=None):
   if b["opt"]:return b["total"]
   n=b["name"]
   if n in measured:
     c=measured[n]; run=c["run"]
   elif extrapolate:
     run=b["run"]*(weighted if run_factor is None else run_factor)
   else:return b["total"]
   if compile_mode=="warm":
     cc=measured[n]["warm"] if n in measured else statistics.median(warm)
   elif compile_mode=="recorded":
     # Keep the recorded incremental baseline compile cost as an optimistic estimate.
     cc=b["compile"]
   elif compile_mode=="cold":
     cc=measured[n]["cold"] if n in measured else b["compile"]*cold_weighted
   elif compile_mode=="scaled":
     ratio=c["warm"] if n in measured else statistics.median(warm)
     # Conservative incremental estimate: recorded compile cost plus extra fixed warm cost is not assumed.
     cc=max(b["compile"],ratio)
   else:raise ValueError(compile_mode)
   chosen=cc+run
   # Keep current build when predicted optimized cost is higher.
   return min(b["total"],chosen)

 add("Only measured debug files -> speed; recorded compile",lambda b:selective(b,"recorded",False))
 add("All beneficial debug files -> speed; recorded compile",lambda b:selective(b,"recorded"))
 add("All beneficial debug files -> speed; max(recorded compile, warm speed)",lambda b:selective(b,"scaled"))
 add("All beneficial debug files -> speed; immediate warm compile",lambda b:selective(b,"warm"))
 add("Cold optimized compile estimate; keep recorded baseline for files where cold optimization loses",lambda b:selective(b,"cold"))
 worst=max(ratios.values())
 add("All beneficial debug files -> speed; worst measured runtime ratio",lambda b:selective(b,"scaled",True,worst))
 add("Speed + already optimized files runtime / 2 (hypothetical)",lambda b:
     b["compile"]+b["run"]/2 if b["opt"] else selective(b,"scaled"))
 add("Speed + already optimized files runtime -25% (hypothetical)",lambda b:
     b["compile"]+b["run"]*.75 if b["opt"] else selective(b,"scaled"))
 return dict(ratios=ratios,weighted_run_ratio=weighted,cold_compile_ratios=cold,
             weighted_cold_compile_ratio=cold_weighted,scenarios=scenarios)


# Additional projections for reporting. Run through --extra.
def extra_projection():
 base=baseline()
 pr=projection()
 comp=comparison()
 measured={c["file"]:c for c in comp if c["variant"]=="speed" and c.get("exit")==0 and not c["subset"]}
 weighted=pr["weighted_run_ratio"]
 out={}
 def main(b):
   if b["opt"]:return b["total"]
   n=b["name"]
   run=measured[n]["run"] if n in measured else b["run"]*weighted
   warm=measured[n]["warm"] if n in measured else statistics.median(
       [measured[x]["warm"] for x in measured])
   cc=max(b["compile"],warm)
   return min(b["total"],cc+run)
 def put(label,vals):
   vals=list(vals)
   out[label]=dict(sum=round(sum(vals),1),lower=round(max(sum(vals)/8,max(vals)),1),
                   lpt8=round(lpt(vals),1),longest=round(max(vals),1))
 vals={b["name"]:main(b) for b in base}
 put("main",vals.values())
 selected=[b["name"] for b in base if not b["opt"] and vals[b["name"]]<b["total"]]
 out["selected_count"]=len(selected)

 # Shard the seven tests/file... split every projected file longer than 150 s
 # into ideal equal parts is unrealistic. Use measured Slice 57 test durations.
 d57=json.loads((OUT/"speed/test_slice57_snapshot_subsystems/result.json").read_text())
 t57=[t["seconds"] for t in d57["run"]["per_test"]]
 # Last test was interrupted; do not invent its duration. Use baseline-derived remainder.
 b57=next(b for b in base if b["name"]=="test_slice57_snapshot_subsystems")
 rem=max(0,b57["run"]-sum(t57))
 t57.append(rem)
 bins=[0.0]*4
 for t in sorted(t57,reverse=True):
   k=min(range(4),key=lambda i:bins[i]);bins[k]+=t
 sh=[v for n,v in vals.items() if n!=b57["name"]]
 sh += [b57["compile"]+bins[0]] + bins[1:]
 put("main + slice57 four shards",sh)

 # Add a modest compilation penalty: 1.5x and 2x recorded compile for changed files.
 for factor in [1.5,2.0]:
   vv=[]
   for b in base:
     n=b["name"]
     if b["opt"]:
       vv.append(b["total"]);continue
     run=measured[n]["run"] if n in measured else b["run"]*weighted
     vv.append(min(b["total"],b["compile"]*factor+run))
   put(f"speed; compile x{factor}",vv)

 # Measured per-file only, plus explicit assumption: unmeasured debug files gain half
 # of the measured fractional improvement.
 vv=[]
 for b in base:
   n=b["name"]
   if b["opt"]:vv.append(b["total"]);continue
   run=measured[n]["run"] if n in measured else b["run"]*(1-(1-weighted)/2)
   vv.append(min(b["total"],max(b["compile"],10)+run))
 put("unmeasured files gain only half",vv)

 # Cache DEM restitution: upper bound from sampled share.
 v=dict(vals)
 n="test_slice65_snapshot_wave4"
 v[n]-=measured[n]["run"]*.217
 put("main minus slice65 sampled restitution share (upper bound)",v.values())
 return out

if __name__=="__main__":
 result_extra=extra_projection()
 p.save(OUT/"analysis_extra.json",result_extra)
 result=dict(comparison=comparison(),projection=projection())
 p.save(OUT/"analysis.json",result)
 for c in result["comparison"]:
   print({k:v for k,v in c.items() if k not in ("args","diff","raw_test_diffs")})
   if c.get("diff"):print("\n".join(c["diff"]))
 print(json.dumps(result["projection"],indent=2))
