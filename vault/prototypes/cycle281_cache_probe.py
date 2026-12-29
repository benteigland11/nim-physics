#!/usr/bin/env python3
# Cycle 281: prototype verified binary cache and adversarial invalidation probe.
# All mutations occur in /tmp/c281_probe/fixture.
import sys, re, signal, stat
sys.dont_write_bytecode=True
sys.path.insert(0,__import__('os').path.dirname(__file__))
from cycle281_common import *

F=ROOT/'fixture'
META=F/'build'/'main.meta.json'
BIN=F/'build'/'main'

def write(rel,text):
 p=F/rel;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(text)

def encode(fields):
 return ''.join(f'{len(str(x).encode())}:{x};' for x in fields)

def h(s):return hashlib.sha256(s.encode()).hexdigest()

def ident(p):
 p=Path(p)
 if p.is_symlink():
  return 'link:'+os.readlink(p)+':'+(sha(p) if p.is_file() else 'absent')
 if p.is_file():return 'file:'+sha(p)
 return 'absent'

def module_inventory():
 # Negative dependency: adding a module can change or shadow import resolution.
 names=[]
 for root in ['src','tests','cg','alt']:
  for rr,dd,ff in os.walk(F/root):
   for n in ff:
    if n.endswith(('.nim','.nims')):
     p=Path(rr)/n
     names.append(str(p.relative_to(F))+('->'+os.readlink(p) if p.is_symlink() else ''))
 return sorted(names)

NIM=os.path.realpath(shutil.which('nim',path=ENV['PATH']))

def common(flags,env):
 return {
  'schema':'c281-probe-1','cwd':str(F),'flags':flags,
  'compiler':[NIM,sha(NIM),subprocess.check_output([NIM,'--version'],env=ENV,text=True)],
  'configs':{p:ident(F/p) for p in ['config.nims','nim.cfg','tests/test_main.nims']},
  'widgets':{p:ident(F/p) for p in ['cg/widget/widget.json']},
  'inventory':module_inventory(),
  'env':{k:env.get(k) for k in ['C281_COMPILE_ENV','NIMFLAGS','CC']}
 }

def fingerprint(flags,env,deps,global_mode=False):
 c=common(flags,env)
 if global_mode:
  deps=[]
  for root in ['src','tests','cg','alt']:
   deps += [str(p) for p in (F/root).rglob('*') if p.is_file() or p.is_symlink()]
 c['deps']={str(p):ident(p) for p in sorted(set(map(str,deps)))}
 return h(encode([json.dumps(c,sort_keys=True)]))

RISKY=re.compile(r'\b(staticRead|slurp|gorge|gorgeEx|staticExec)\b')

def setup():
 if F.exists():shutil.rmtree(F)
 F.mkdir(parents=True)
 (F/'build').mkdir()
 write('src/leaf.nim','when defined(c281Flag):\n  const Leaf* = 10\nelse:\n  const Leaf* = 1\n')
 write('src/middle.nim','import leaf\nexport leaf\n')
 write('src/unused.nim','const Unused* = 99\n')
 write('src/conditional.nim','const Conditional* = 100\n')
 write('tests/inc.nim','const Included = 1000\n')
 write('tests/mac.nim',"""import std/macros
macro loadModule*: untyped =
  result = parseStmt("import " & "macdep")
""")
 write('src/macdep.nim','const MacroDep* = 10000\n')
 write('src/templates.nim','template unusedTemplate*(): int = 7\n')
 write('cg/widget/widget.json','{"version":"1.0.0"}\n')
 write('cg/widget/w.nim','const Widget* = 100000\n')
 write('src/data.txt','A')
 write('tests/test_main.nim',"""import std/os
import middle, templates, mac
import ../cg/widget/w
import macro_import
include inc
when defined(c281Conditional):
  import conditional
else:
  const Conditional = 0
const RuntimeData = true
let runtime = if existsEnv("C281_FAIL"): 1 else: 0
echo "value=", Leaf+Included+MacroDep+Widget+Conditional
doAssert runtime == 0
""")
 write('tests/macro_import.nim','import mac\nloadModule()\nexport macdep\n')
 write('config.nims','switch("path", "src")\n')
 (F/'alt').mkdir()

def compiler(flags):
 return ['nim','c','--hints:on','--hint:all:off','--processing:filenames','--listFullPaths:on',
         '--path:'+str(F/'alt'),'--path:src','--parallelBuild:1',
         '--nimcache:'+str(F/'build'/'cache'),'-o:'+str(F/'build'/'main.tmp'),
         *flags,'tests/test_main.nim']

def parse_processing(out):
 deps=set()
 suffix=" [Processing]"
 for line in out.decode(errors="replace").splitlines():
  if not line.endswith(suffix) or line.startswith("Hint: (nims)"): continue
  body=line[:-len(suffix)]
  for kind in (": import: ",": include: "):
   if kind in body:
    path=body.split(kind,1)[1].strip()
    if path.startswith("/"): deps.add(os.path.normpath(path))
  if ": import: " not in body and ": include: " not in body:
   raise RuntimeError("unknown processing message: "+line)
 return sorted(deps)

def lookup(flags,env,global_mode=False):
 try:
  m=json.loads(META.read_text())
  if m.get('schema')!='c281-probe-1' or m.get('state')!='complete':return False,'metadata',None
  if not BIN.is_file() or not os.access(BIN,os.X_OK):return False,'binary missing',None
  if sha(BIN)!=m['binary']:return False,'binary corrupt',None
  if m['mode'] not in ('global','deps') or (global_mode and m['mode']!='global'):
   return False,'mode changed',None
  if h(m['compile_log'])!=m['compile_log_sha']:return False,'compiler log corrupt',None
  if fingerprint(flags,env,m['deps'],m['mode']=='global')!=m['key']:return False,'inputs changed',None
  return True,'hit',m
 except FileNotFoundError:return False,'missing',None
 except Exception:return False,'invalid metadata',None

def step(case,flags=(),env_add=None,force=False,global_mode=False,expect=None,interrupt=False):
 flags=list(flags);env=dict(ENV);env.update(env_add or {})
 t=time.monotonic()
 hit,reason,m=lookup(flags,env,global_mode)
 lookup_s=time.monotonic()-t
 if force:hit=False;reason='forced rebuild'
 code=0
 if not hit:
  META.unlink(missing_ok=True)
  if interrupt:
   # Kill only the compiler process tree started for this interruption probe.
   p=subprocess.Popen(['nice','-n','10',*compiler(flags)],cwd=F,env=env,
                      stdout=subprocess.PIPE,stderr=subprocess.STDOUT,start_new_session=True)
   time.sleep(.08)
   try:os.killpg(p.pid,signal.SIGKILL)
   except ProcessLookupError:pass
   p.communicate()
   x=dict(case=case,action='interrupted',code=p.returncode,metadata_exists=META.exists(),
          seconds=round(time.monotonic()-t,4))
   rec('cache',**x);print(x,flush=True);return x
  pre_inventory=module_inventory()
  r,out=run(compiler(flags),cwd=F,env=env)
  code=r['code']
  if code==0:
   os.replace(F/'build'/'main.tmp',BIN)
   deps=parse_processing(out)
   mode=global_mode or not deps
   for p in deps:
    if p.startswith(str(F)+'/') and RISKY.search(Path(p).read_text()):
     mode=True
   m=dict(schema='c281-probe-1',state='complete',mode='global' if mode else 'deps',
          deps=deps,key=fingerprint(flags,env,deps,mode),binary=sha(BIN),
          compile_log=out.decode(errors='replace'),compile_log_sha=h(out.decode(errors='replace')))
   tmp=META.with_suffix('.tmp');tmp.write_text(json.dumps(m));os.replace(tmp,META)
  else:
   compile_error=out.decode(errors='replace')
 output='';run_code=None
 if code==0:
  r,o=run([BIN],cwd=F,env=env);run_code=r['code'];output=o.decode(errors='replace').strip()
 else:output=compile_error
 action='hit' if hit else 'compile'
 x=dict(case=case,action=action,reason=reason,lookup_s=round(lookup_s,4),
        seconds=round(time.monotonic()-t,4),compile_code=code,run_code=run_code,
        output=output,mode=(m or {}).get('mode') if code==0 else None)
 if expect is not None:
  x['expected']=expect
  x['pass']=action==expect
 rec('cache',**x)
 print({k:v for k,v in x.items() if k not in ['output']},output[:180].replace('\n',' | '),flush=True)
 if code and action=='compile' and 'expected failure' not in case and interrupt is False:
  pass
 return x

def preserve_edit(rel,old,new):
 p=F/rel;st=p.stat();s=p.read_text()
 assert old in s,(rel,old,s)
 p.write_text(s.replace(old,new,1))
 os.utime(p,ns=(st.st_atime_ns,st.st_mtime_ns))

def append(rel,text):
 p=F/rel;p.write_text(p.read_text()+text)

def main():
 (OUT/'cache.jsonl').write_text('')
 setup()
 x=step('initial',expect='compile')
 if x['compile_code']:return
 m=json.loads(META.read_text())
 local=sorted(os.path.relpath(p,F) for p in m['deps'] if p.startswith(str(F)+'/'))
 rec('cache',case='captured dependencies',local=local,total=len(m['deps']))
 print('captured',local)
 step('unchanged',expect='hit')
 for label,rel,a,b in [
  ('transitive same-size preserved-mtime','src/leaf.nim','Leaf* = 1\n','Leaf* = 2\n'),
  ('include','tests/inc.nim','1000','2000'),
  ('macro import','src/macdep.nim','10000','20000'),
  ('widget source','cg/widget/w.nim','100000','200000'),
  ('widget version','cg/widget/widget.json','1.0.0','1.0.1'),
  ('compile-only template module','src/templates.nim','= 7','= 8'),
 ]:
  preserve_edit(rel,a,b);step(label,expect='compile');step(label+' repeat',expect='hit')
 append('src/unused.nim','# unrelated\n')
 step('unrelated module',expect='hit')
 preserve_edit('src/conditional.nim','100','200')
 step('inactive conditional module',expect='hit')
 step('changed define',flags=['-d:c281Flag'],expect='compile')
 step('conditional import enabled',flags=['-d:c281Conditional'],expect='compile')
 preserve_edit('src/conditional.nim','200','300')
 step('conditional module edited while enabled',flags=['-d:c281Conditional'],expect='compile')
 step('restore default flags',expect='compile')
 write('tests/test_main.nims','switch("define", "c281Flag")\n')
 step('per-test config added',expect='compile')
 (F/'tests/test_main.nims').unlink()
 step('per-test config removed',expect='compile')
 append('config.nims','# changed config\n')
 step('root config',expect='compile')
 # Shadowing: add a module in the importing test's directory.
 write('src/shadowprobe.nim','const Shadow* = 1\n')
 original_test=(F/'tests/test_main.nim').read_text()
 write('tests/test_main.nim','import shadowprobe\n'+original_test+'echo "shadow=", Shadow\n')
 step('shadow probe initial',expect='compile')
 write('tests/shadowprobe.nim','const Shadow* = 2\n')
 step('shadowing module added',expect='compile')
 (F/'tests/shadowprobe.nim').unlink()
 step('shadowing module removed',expect='compile')
 write('tests/test_main.nim',original_test)
 step('remove shadow probe',expect='compile')

 write('src/link_a.nim','const Linked* = 6\n')
 write('src/link_b.nim','const Linked* = 7\n')
 os.symlink('link_a.nim',F/'src/linked.nim')
 write('tests/test_main.nim','import linked\n'+original_test+'echo "linked=", Linked\n')
 step('linked module initial',expect='compile')
 (F/'src/linked.nim').unlink();os.symlink('link_b.nim',F/'src/linked.nim')
 step('change symlink target',expect='compile')
 write('src/link_b.nim','const Linked* = 8\n')
 step('edit symlink target content',expect='compile')
 (F/'src/linked.nim').unlink()
 write('tests/test_main.nim',original_test)
 step('remove linked module',expect='compile')
 step('runtime failure on reused binary',env_add={'C281_FAIL':'1'},expect='hit')
 step('runtime recovery',expect='hit')
 with open(BIN,'r+b') as f:
  f.seek(-1,os.SEEK_END);b=f.read(1);f.seek(-1,os.SEEK_END);f.write(bytes([b[0]^1]))
 step('binary bit flip',expect='compile')
 BIN.chmod(0o644);step('binary executable bit removed',expect='compile')
 META.write_text('{');step('truncated metadata',expect='compile')
 BIN.unlink();step('missing binary',expect='compile')
 step('forced rebuild',force=True,expect='compile')
 step('interrupt --rebuild',force=True,interrupt=True)
 step('after interrupted rebuild',expect='compile')
 good=(F/'src/middle.nim').read_text()
 append('src/middle.nim','this is not valid syntax !!!\n')
 step('expected failure: compile error',expect='compile')
 step('expected failure: repeated compile error',expect='compile')
 write('src/middle.nim',good)
 step('repair compile error',expect='compile')
 # Compile-time external data is absent from Nim's module dependency list.
 write('src/external_user.nim','const External* = staticRead("data.txt")\nimport std/os\nconst EnvValue* = static(getEnv("C281_COMPILE_ENV", "none"))\n')
 append('tests/test_main.nim','import external_user\n')
 # Invalid import position may fail; place import at top instead.
 s=(F/'tests/test_main.nim').read_text().replace('import external_user\n','')
 s='import external_user\n'+s+'echo "external=", External, "/", EnvValue\n'
 write('tests/test_main.nim',s)
 step('external input initial',expect='compile')
 write('src/data.txt','B')
 step('external input changed with global fallback',expect='compile')
 step('external input repeated',expect='hit')

if __name__=='__main__':
 main()
