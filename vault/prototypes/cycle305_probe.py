#!/usr/bin/env python3
# Cycle 305 isolated probes. Reuses the Cycle 281 perf_event_open sampler.
import sys, os, json, time, subprocess, hashlib, shutil
sys.dont_write_bytecode = True
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cycle281_profile_probe as pp

BASE = Path('/workspace/nim-physics-s77probe')
PROJ = BASE / 'proj'
OUT = HERE / 'cycle305_logs'
OUT.mkdir(exist_ok=True)
os.environ['PATH'] = '/home/box/.local/nim/bin:/home/box/.nimble/bin:/home/box/bin:/home/box/.local/bin:' + os.environ.get('PATH','')
pp.ROOT = PROJ

def record(group, r):
    r['recorded_at'] = time.strftime('%Y-%m-%dT%H:%M:%S%z')
    r['load1'] = round(os.getloadavg()[0], 2)
    with open(OUT / (group + '.jsonl'), 'a') as f:
        f.write(json.dumps(r) + '\n')
    short = {k:v for k,v in r.items() if k not in ('profile','per_test','command')}
    print(json.dumps(short), flush=True)
    if 'profile' in r:
        pr = r['profile']
        print('samples', pr['samples'], 'error', pr['error'], flush=True)
        for n,c in pr['top'][:25]:
            print(c, round(100*c/max(1,pr['samples']),1), n, flush=True)
    return r

def compile_test(test, tag, extra=(), project=PROJ, entry=None):
    d = BASE / tag
    d.mkdir(parents=True, exist_ok=True)
    binary = d / (test + '.bin')
    cmd = ['/home/box/.local/nim/bin/nim','c','--hints:off','--path:src','--parallelBuild:1',
           f'--nimcache:{d / "cache"}', f'-o:{binary}', *extra, entry or f'tests/{test}.nim']
    old = pp.ROOT
    pp.ROOT = project
    if any(x.startswith('--parallelBuild:') for x in extra):
        cmd.remove('--parallelBuild:1')
    try:
        r, data, _ = pp.execute(cmd, d/'compile.log', timeout=240)
    finally:
        pp.ROOT = old
    r.update(test=test, tag=tag, phase='compile')
    record('compile', r)
    if r['exit']:
        print(data.decode(errors='replace')[-4000:], flush=True)
    return r, binary

def run_test(test, tag, label, profile=False, args=(), binary=None, project=PROJ, group='runs'):
    binary = str(binary or BASE/tag/(test+'.bin'))
    old = pp.ROOT
    pp.ROOT = project
    cmd = ['stdbuf','-oL','-eL',binary,*args]
    try:
        r, data, events = pp.execute(cmd, BASE/(label+'.log'), timeout=360, profile=profile, binary=binary)
    finally:
        pp.ROOT = old
    tests,_ = pp.parse_log(data)
    prev=0
    per=[]
    for ts,line in events:
        if line.startswith(('[OK]','[FAILED]','[SKIPPED]')):
            per.append({'test':line,'seconds':round(ts-prev,3)})
            prev=ts
    r.update(test=test, tag=tag, label=label, phase='run',
             ok=sum(t['status']=='OK' for t in tests),
             failed=sum(t['status']=='FAILED' for t in tests),
             skipped=sum(t['status']=='SKIPPED' for t in tests),
             sha256=hashlib.sha256(data).hexdigest(), per_test=per)
    (OUT/(label+'.log')).write_bytes(data)
    return record(group,r)

if __name__ == '__main__':
    mode=sys.argv[1]
    if mode=='profile':
        for t in sys.argv[2:]:
            c,b=compile_test(t,'base_'+t)
            if c['exit']==0:
                run_test(t,'base_'+t,'profile_'+t,profile=True,group='profiles')
