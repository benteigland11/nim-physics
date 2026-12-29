import os, subprocess, time, json, glob
from concurrent.futures import ThreadPoolExecutor
root='/tmp/c280_probe'
os.makedirs(root,exist_ok=True)
env=dict(os.environ)
env['PATH']='/home/box/.nimble/bin:/home/box/bin:/home/box/.local/bin:'+env['PATH']
versions=[('old','17cc627'),('new','6c39b52')]
test='test_slice22'
for name,rev in versions:
 d=f'{root}/{name}'
 os.makedirs(d,exist_ok=True)
 p=subprocess.Popen(['git','archive',rev,'src','cg','config.nims',f'tests/{test}.nim'],cwd='/workspace/nim-physics',stdout=subprocess.PIPE)
 subprocess.run(['tar','-x','-C',d],stdin=p.stdout,check=True)
 if p.wait()!=0: raise RuntimeError('archive failed')

log=open(root+'/results.jsonl','w')
def rec(x):
 x['load']=os.getloadavg()
 log.write(json.dumps(x)+'\n'); log.flush()

def run(name,phase):
 d=f'{root}/{name}'
 cache=f'{root}/cache_{name}'
 out=f'{root}/{name}_{test}'
 if phase.startswith('run'):
  cmd=[out]
 else:
  cmd=['nim','c','--hints:off','--path:src','--parallelBuild:1','--nimcache:'+cache,'-o:'+out,f'tests/{test}.nim']
 t=time.monotonic()
 with open(f'{root}/{name}_{phase}.log','w') as f:
  p=subprocess.Popen(['nice','-n','10',*cmd],cwd=d,env=env,stdout=f,stderr=subprocess.STDOUT)
  _,status,u=os.wait4(p.pid,0)
  p.returncode=os.waitstatus_to_exitcode(status)
 rec(dict(version=name,phase=phase,seconds=round(time.monotonic()-t,3),user=round(u.ru_utime,3),sys=round(u.ru_stime,3),maxrss_kb=u.ru_maxrss,code=p.returncode))
 if p.returncode: raise RuntimeError(f'{name} {phase} failed {p.returncode}')

def snapshot(name):
 d={}
 cache=f'{root}/cache_{name}'
 for fn in glob.glob(cache+'/**/*',recursive=True):
  if fn.endswith(('.c','.o','.h')):
   st=os.stat(fn); d[os.path.relpath(fn,cache)]=(st.st_mtime_ns,st.st_size)
 return d

def tracked(name,phase):
 before=snapshot(name)
 run(name,phase)
 after=snapshot(name)
 rec(dict(version=name,phase=phase+'_changes',
  c_changed=sum(1 for k,v in after.items() if k.endswith('.c') and before.get(k)!=v),
  o_changed=sum(1 for k,v in after.items() if k.endswith('.o') and before.get(k)!=v)))

with ThreadPoolExecutor(2) as ex:
 list(ex.map(lambda n:run(n,'cold'),['old','new']))

for name,_ in versions:
 s=snapshot(name)
 cs={k:v for k,v in s.items() if k.endswith('.c')}
 rec(dict(version=name,phase='size',c_files=len(cs),c_bytes=sum(v[1] for v in cs.values()),binary_bytes=os.path.getsize(f'{root}/{name}_{test}')))

for i,order in enumerate([['old','new'],['new','old']]):
 for name in order:
  tracked(name,f'warm{i}')
  run(name,f'run{i}')

for name in ['old','new']:
 for label,rel in [('world','src/nim_physics/dynamics/world.nim'),('test',f'tests/{test}.nim')]:
  with open(f'{root}/{name}/{rel}','a') as f: f.write('\n# cycle 280 probe comment\n')
  tracked(name,'edit_'+label)
rec(dict(phase='done'))
