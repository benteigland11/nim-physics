#!/usr/bin/env python3
# Compiler-option probes in independent caches.
import sys, shutil, subprocess, json
sys.dont_write_bytecode=True
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cycle305_probe import *

REPO=HERE.parent.parent
TESTS=['test_slice22','test_slice72_variable_mass_world']
VARIANTS={
 'base':[],
 'O1':['--passC:-O1'],
 'O2':['--passC:-O2'],
 'noline':['--lineTrace:off'],
 'ic':['--ic:on'],
}

def state(d):
 return {p.name:(p.stat().st_mtime_ns,p.stat().st_size) for p in d.glob('*')
         if p.is_file() and p.suffix in ('.c','.o')}

def one(t,v,phase,run=True):
 tag='cc_'+v+'_'+t
 d=BASE/tag
 d.mkdir(exist_ok=True)
 before=state(d/'cache')
 c,b=compile_test(t,tag,extra=VARIANTS[v]+(['--parallelBuild:4'] if phase=='seed' else []))
 after=state(d/'cache')
 info=dict(test=t,variant=v,phase=phase,compile_wall=c['wall'],compile_cpu=c['cpu'],exit=c['exit'],
           changed_c=sum(n.endswith('.c') and before.get(n)!=val for n,val in after.items()),
           changed_o=sum(n.endswith('.o') and before.get(n)!=val for n,val in after.items()))
 if c['exit']==0 and run:
  r=run_test(t,tag,'cc_'+v+'_'+t+'_'+phase,group='compiler_runs',profile=False)
  info.update(run_wall=r['wall'],run_exit=r['exit'],ok=r['ok'],failed=r['failed'],
              skipped=r['skipped'],sha256=r['sha256'])
 return record('compiler',info)

if __name__=='__main__':
 mode=sys.argv[1]
 variants=sys.argv[2:] or ['base']
 tests=os.environ.get('C305_TESTS',','.join(TESTS)).split(',')
 if mode=='cold':
  for t in tests:
   for v in variants:
    one(t,v,'cold')
 elif mode=='seed':
  for t in tests:
   for v in variants:
    d=BASE/('cc_'+v+'_'+t)
    d.mkdir(exist_ok=True)
    done=set()
    if (OUT/'compiler.jsonl').exists():
     for line in (OUT/'compiler.jsonl').read_text().splitlines():
      x=json.loads(line)
      if x['phase']=='seed' and x['exit']==0: done.add((x['test'],x['variant']))
    if (t,v) in done: continue
    if not (d/'cache').exists():
     base=BASE/('cc_base_'+t)/'cache'
     if v!='base' and base.exists():
      shutil.copytree(base,d/'cache')
    one(t,v,'seed',run=False)
 elif mode in ('edit','warm'):
  target=PROJ/'src/nim_physics/dynamics/world.nim'
  original=target.read_bytes()
  try:
   if mode=='edit':
    target.write_bytes(original+(chr(10)+'const c305CompilerProbe* = 305'+chr(10)).encode())
   order=[]
   for i,t in enumerate(tests):
    vs=variants if i%2==0 else list(reversed(variants))
    for v in vs: order.append((t,v))
   for t,v in order:
    one(t,v,mode)
  finally:
   target.write_bytes(original)
