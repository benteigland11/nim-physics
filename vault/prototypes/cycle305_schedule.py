#!/usr/bin/env python3
# Discrete-event replay of Note 305 recorded phases under alternative shard priorities.
import csv, json, re, collections, copy
from pathlib import Path

VAULT=Path(__file__).resolve().parent.parent
REPO=VAULT.parent
OUT=VAULT/'prototypes/cycle305_logs'

def load():
    files={}
    rows=list(csv.DictReader(open(VAULT/'prototypes/cycle304_logs/phases.tsv'),delimiter=chr(9)))
    for r in rows:
        f=files.setdefault(r['file'],dict(compile=0.0,runs={},compile_job=None))
        if r['phase']=='compile':
            f['compile']+=float(r['seconds']);f['compile_job']=r['job']
        else:
            f['runs'][r['job']]=float(r['seconds'])
    return dict(sorted(files.items()))

def partition(weights,count):
    bins=[[] for _ in range(count)]
    sums=[0.0]*count
    for i in sorted(range(len(weights)),key=lambda i:(-weights[i],i)):
        b=min(range(count),key=lambda j:(sums[j],j))
        bins[b].append(i);sums[b]+=weights[i]
    return bins,sums

def additional(files):
    files=copy.deepcopy(files)
    tests=list(csv.DictReader(open(VAULT/'prototypes/cycle304_logs/per_test.tsv'),delimiter=chr(9)))
    for name in ['test_slice56_mooring_cables','test_slice71_test_throughput','test_slice69_test_budget']:
        f=files[name]
        ws=[float(t['seconds']) for t in tests if t['file']==name]
        bins,sums=partition(ws,3)
        # Preserve total per-file work, including any remainder outside named tests.
        total=sum(f['runs'].values())
        sums[-1]+=total-sum(sums)
        f['runs']={name+'__shard'+str(i):s for i,s in enumerate(sums)}
        f['compile_job']=name+'__shard0'
    return files

def simulate(files,policy='current',workers=8,estimated=True):
    manifest=json.loads((REPO/'tests/shards.json').read_text())['files']
    pending=[]
    active=[]
    now=0.0
    executed=[]
    maxbusy=0
    def shard_est(name,job):
        m=re.search(r'__shard([0-9]+)$',job)
        if estimated and m and name in manifest:
            p=manifest[name]
            idx=int(m.group(1))
            return sum(p['inventory'][i]['seconds'] for i in p['shards'][idx])
        return files[name]['runs'][job]
    for name,f in files.items():
        total=f['compile']+sum(f['runs'].values())
        job=f['compile_job']
        p=total
        if policy in ('critical','critical_both'):
            p=f['compile']+max(f['runs'].values())
        if policy=='unlock':
            p=total
        pending.append((p,job,name,True))
    while pending or active:
        pending.sort(key=lambda x:(-x[0],x[1]))
        while pending and len(active)<workers:
            p,job,name,primary=pending.pop(0)
            f=files[name]
            if primary:
                dur=f['compile']+f['runs'][job]
                active.append([now+dur,name,False,job])
                others=[j for j in sorted(f['runs']) if j!=job]
                if others:
                    active.append([now+f['compile'],name,True,job])
            else:
                active.append([now+f['runs'][job],name,False,job])
            executed.append((name,job))
            maxbusy=max(maxbusy,sum(not a[2] for a in active))
        now=min(a[0] for a in active)
        done=[a for a in active if a[0]<=now]
        active=[a for a in active if a[0]>now]
        for _,name,release,job in done:
            if release:
                f=files[name]
                total=f['compile']+sum(f['runs'].values())
                for other in sorted(f['runs']):
                    if other==job: continue
                    own=shard_est(name,other)
                    if policy=='current': p=own
                    elif policy=='refreshed': p=f['runs'][other]
                    elif policy=='file_total': p=total
                    elif policy=='critical': p=max(own,f['compile']+own)
                    elif policy=='critical_both': p=f['compile']+f['runs'][other]
                    elif policy=='unlock': p=total+own
                    else: raise ValueError(policy)
                    pending.append((p,other,name,False))
    expected=collections.Counter((n,j) for n,f in files.items() for j in f['runs'])
    assert collections.Counter(executed)==expected
    assert maxbusy<=workers
    work=sum(f['compile']+sum(f['runs'].values()) for f in files.values())
    return dict(policy=policy,files=len(files),run_jobs=len(executed),total_work_s=round(work,3),
                lower_bound_s=round(work/workers,3),simulated_end_s=round(now,3),
                scheduling_loss_s=round(now-work/workers,3),max_workers=maxbusy)

POLICIES=['current','refreshed','critical','critical_both','file_total','unlock']

if __name__=='__main__':
    files=load()
    results={'recorded_manifest':[simulate(files,p) for p in POLICIES],
             'additional_three_shards':[simulate(additional(files),p) for p in POLICIES]}
    summary=json.loads((VAULT/'prototypes/cycle304_logs/summary.json').read_text())
    rows=list(csv.DictReader(open(VAULT/'prototypes/cycle304_logs/phases.tsv'),delimiter=chr(9)))
    first=min(float(r['start_s']) for r in rows)
    last=max(float(r['start_s'])+float(r['seconds']) for r in rows)
    results['recorded']=dict(wall_s=summary['wall_s'],first_phase_s=first,last_phase_end_s=last,
                             overhead_s=summary['wall_s']-(last-first))
    (OUT/'schedule.json').write_text(json.dumps(results,indent=2))
    for k,v in results.items():
        print(k)
        for x in (v if isinstance(v,list) else [v]): print(json.dumps(x))
