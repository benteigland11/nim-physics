#!/usr/bin/env python3
import sys,re,collections,statistics
sys.dont_write_bytecode=True
sys.path.insert(0,__import__('os').path.dirname(__file__))
from cycle281_common import *
import cycle281_cache_probe as cp

TESTS=['test_collision','test_slice22','test_slice66_eulerian_flows','test_slice57_snapshot_subsystems']

def processing(out):
 return cp.parse_processing(out)

def local_deps(ds):
 return sorted(os.path.relpath(p,PROJ) for p in ds if str(p).startswith(str(PROJ)+'/'))

def inventory():
 a=[]
 for root in ['src','tests','cg','tools']:
  for rr,dd,ff in os.walk(PROJ/root):
   for n in ff:
    if n.endswith(('.nim','.nims')):
     a.append(str((Path(rr)/n).relative_to(PROJ)))
 return sorted(a)

def key(t,deps,flags=()):
 nim=os.path.realpath(shutil.which('nim',path=ENV['PATH']))
 widgets=set()
 for p in deps:
  if str(p).startswith(str(PROJ/'cg')+'/'):
   widgets.add(Path(p).relative_to(PROJ/'cg').parts[0])
 parts=[
  'c281-probe-1',t,json.dumps(list(flags)),nim,sha(nim),
  json.dumps({p:cp.ident(p) for p in sorted(set(deps))},sort_keys=True),
  json.dumps({w:cp.ident(PROJ/'cg'/w/'widget.json') for w in sorted(widgets)},sort_keys=True),
  json.dumps({p:cp.ident(PROJ/p) for p in ['config.nims','nim.cfg',f'tests/{t}.nims',f'tests/{t}.cfg']},sort_keys=True),
  json.dumps(inventory()),
  json.dumps({k:ENV.get(k) for k in ['NIMFLAGS','CC','CFLAGS','LDFLAGS']},sort_keys=True)
 ]
 return cp.h(cp.encode(parts))

def save_cache(t,ds,out,flags=()):
 b=ROOT/(t+'.bin')
 m=dict(schema='c281-probe-1',deps=list(ds),key=key(t,ds,flags),binary=sha(b),
        log=out.decode(errors='replace'))
 (ROOT/(t+'.cache.json')).write_text(json.dumps(m))

def check_cache(t,flags=()):
 t0=time.perf_counter()
 try:
  m=json.loads((ROOT/(t+'.cache.json')).read_text())
  hit=m.get('schema')=='c281-probe-1' and m['key']==key(t,m['deps'],flags) and m['binary']==sha(ROOT/(t+'.bin'))
 except Exception:hit=False
 return hit,round(time.perf_counter()-t0,4)

def compile_one(t,label,extra=()):
 before=snapshot(t)
 r,o=run(compile_cmd(t,extra=extra))
 after=snapshot(t)
 r.update(test=t,phase=label,
   c_changed=sum(k.endswith('.c') and before.get(k)!=v for k,v in after.items()),
   o_changed=sum(k.endswith('.o') and before.get(k)!=v for k,v in after.items()),
   binary_bytes=(ROOT/(t+'.bin')).stat().st_size if (ROOT/(t+'.bin')).exists() else 0)
 rec('main',**r);print(r,flush=True)
 if r['code']:
  print(o[-2000:].decode(errors='replace'),flush=True)
  raise RuntimeError('compile failed')
 return o

def main():
 (OUT/'main.jsonl').write_text('')
 deps={}
 for t in TESTS:
  compile_one(t,'warm_plain')
  o=compile_one(t,'warm_processing',['--hints:on','--hint:all:off','--processing:filenames','--listFullPaths:on'])
  ds=processing(o)
  saved=ROOT/('cache_'+t)/(t+'.deps')
  gd=sorted(set(os.path.normpath(l.strip()) for l in saved.read_text().splitlines() if l.strip())) if saved.exists() else None
  info=dict(test=t,phase='dependency_comparison',processing=len(ds),project=len(local_deps(ds)),
            genscript=len(gd) if gd is not None else None,
            only_processing=local_deps(set(ds)-set(gd or [])) if gd is not None else None,
            only_genscript=local_deps(set(gd or [])-set(ds)) if gd is not None else None)
  rec('main',**info);print(info,flush=True)
  (ROOT/(t+'_processing.log')).write_bytes(o)
  deps[t]=ds
  if not ds: raise RuntimeError('no dependencies captured')
  if gd is None:
   r,g=run(compile_cmd(t,tag=t+'_deps',extra=['--genScript']))
   p=ROOT/('cache_'+t+'_deps')/(t+'.deps')
   rec('main',test=t,phase='extra_genscript',deps=len(p.read_text().splitlines()) if p.exists() else 0,
       same_as_processing=(set(p.read_text().splitlines())==set(ds)) if p.exists() else False,**r)
  save_cache(t,ds,o)
 (OUT/'sample_dependencies.json').write_text(json.dumps({t:local_deps(ds) for t,ds in deps.items()},indent=2)+'\n')

 # Alternating order between plain no-op compilation and verified cache lookup.
 for rnd in range(2):
  for t in TESTS:
   order=['compile','cache'] if rnd==0 else ['cache','compile']
   for action in order:
    if action=='compile':
     compile_one(t,f'paired_compile_{rnd}')
    else:
     times=[]
     hits=[]
     for _ in range(3):
      hit,sec=check_cache(t);times.append(sec);hits.append(hit)
     print(rec('main',test=t,phase=f'paired_cache_{rnd}',seconds=statistics.median(times),
               samples=times,hits=hits),flush=True)

 for t in ['test_collision','test_slice22']:
  rec1,o1=run([ROOT/(t+'.bin')])
  hit,sec=check_cache(t)
  rec2,o2=run([ROOT/(t+'.bin')])
  print(rec('main',test=t,phase='repeat_execution',cache_hit=hit,cache_seconds=sec,
    first=rec1,second=rec2,identical=o1==o2,ok_first=o1.count(b'[OK]'),ok_second=o2.count(b'[OK]')),flush=True)

 # Real-project mutation checks; restore every file afterwards.
 changes=[
  ('src/nim_physics/dynamics/world.nim','world edit'),
  ('src/nim_physics/fluid/eulerian_free_surface.nim','included free-surface edit'),
  ('cg/universal_finite_check_nim/src/finite_check_lib.nim','widget source edit'),
  ('cg/universal_finite_check_nim/widget.json','widget metadata edit'),
  ('tests/test_collision.nim','one test edit'),
  ('tests/test_slice66_eulerian_flows.nims','test config edit'),
  ('config.nims','root config edit'),
 ]
 for rel,label in changes:
  p=PROJ/rel
  old=p.read_bytes();st=p.stat()
  try:
   if p.suffix=='.json':
    p.write_bytes(old+b' ')
   else:p.write_bytes(old + bytes([10]) + b'# cycle 281 mutation' + bytes([10]))
   os.utime(p,ns=(st.st_atime_ns,st.st_mtime_ns))
   hits={t:check_cache(t)[0] for t in TESTS}
   expected={t:rel not in local_deps(deps[t]) for t in TESTS}
   print(rec('main',phase='mutation',change=label,file=rel,hits=hits,
      dependent=[t for t in TESTS if rel in local_deps(deps[t])]),flush=True)
  finally:
   p.write_bytes(old);os.utime(p,ns=(st.st_atime_ns,st.st_mtime_ns))
 print(rec('main',phase='changed_define',hits={t:check_cache(t,['-d:c281Flag'])[0] for t in TESTS}),flush=True)
 print(rec('main',phase='restored',hits={t:check_cache(t)[0] for t in TESTS}),flush=True)

 # Actual changed-source rebuild of the debug test.
 p=PROJ/'src/nim_physics/dynamics/world.nim'
 old=p.read_bytes()
 try:
  p.write_bytes(old + bytes([10]) + b'proc c281ProbeUnused(): int = 281' + bytes([10]))
  compile_one('test_slice22','actual_world_change')
 finally:p.write_bytes(old)

if __name__=='__main__':main()
