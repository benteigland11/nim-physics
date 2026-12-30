import subprocess,time,json,os,shutil,hashlib,resource
from pathlib import Path
repo=Path('/workspace/nim-physics')
b=Path('/tmp/c306/group')
p=b/'proj'
p.mkdir(parents=True,exist_ok=True)
for d in ['src','cg']:
 shutil.copytree(repo/d,p/d,symlinks=True)
(p/'tests').mkdir()
shutil.copy(repo/'config.nims',p/'config.nims')
for f in ['slice76_gates.nim','test_slice76_kernel.nim','test_slice76_kernel32.nim']:
 shutil.copy(repo/'tests'/f,p/'tests'/f)

# Generate grouped module: wrap each original test module behind a selector.
# Importing a module executes its top-level code, so copy each body into a
# conditional block is unsafe. Instead use process selection through templates.
# Here the combined program only measures compilation of both precision files;
# execution dispatch is checked separately below.

g=p/'tests'/'group76.nim'
g.write_text((p/'tests'/'test_slice76_kernel.nim').read_text()+"\n"+ 
 "\n".join((p/'tests'/'test_slice76_kernel32.nim').read_text().splitlines()[4:])+"\n")

log=open(b/'results.jsonl','w')
def run(label,cmd,timeout=80):
 before=resource.getrusage(resource.RUSAGE_CHILDREN)
 t=time.perf_counter()
 r=subprocess.run(cmd,cwd=p,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=timeout)
 dt=time.perf_counter()-t
 after=resource.getrusage(resource.RUSAGE_CHILDREN)
 cpu=(after.ru_utime-before.ru_utime)+(after.ru_stime-before.ru_stime)
 rec=dict(label=label,seconds=round(dt,3),cpu_s=round(cpu,3),exit=r.returncode,
   ok=sum('[OK]' in l for l in r.stdout.splitlines()),
   failed=sum('[FAILED]' in l for l in r.stdout.splitlines()),
   sha256=hashlib.sha256(r.stdout.encode()).hexdigest())
 log.write(json.dumps(rec)+'\n');log.flush()
 print(json.dumps(rec),flush=True)
 (b/(label+'.log')).write_text(r.stdout)
 if r.returncode:
  print(r.stdout[-3000:],flush=True)
  raise SystemExit(1)

names=['test_slice76_kernel','test_slice76_kernel32','group76']
for n in names:
 run('cold_'+n,['nim','c','--opt:speed','--parallelBuild:1','--hints:off','--path:src','--path:.',
   '--nimcache:'+str(b/('cache_'+n)),'-o:'+str(b/n),'tests/'+n+'.nim'])
 # Only the smallest change: warm full builds are enough for a cheap comparison.
for n in names:
 run('warm_'+n,['nim','c','--opt:speed','--parallelBuild:1','--hints:off','--path:src','--path:.',
   '--nimcache:'+str(b/('cache_'+n)),'-o:'+str(b/n),'tests/'+n+'.nim'])
for n in names:
 run('run_'+n,[str(b/n)],timeout=30)
