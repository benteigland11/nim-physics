#!/usr/bin/env python3
# Survey all baseline test files using existing nimcache build manifests, read-only.
import sys,re,collections,csv
sys.dont_write_bytecode=True
sys.path.insert(0,__import__('os').path.dirname(__file__))
from cycle281_common import *

def demangle(s):
 out=[];i=0
 table={'@s':'/','@d':'..','@h':'#','@c':':','@@':'@'}
 while i<len(s):
  k=s[i:i+2]
  if k in table:out.append(table[k]);i+=2
  else:out.append(s[i]);i+=1
 return ''.join(out)

tracked=set((OUT/'tracked_files.txt').read_text().splitlines())
tests=(OUT/'manifest.txt').read_text().splitlines()
nimlib=Path('/home/box/.local/nim/lib')

STDDIRS=[nimlib]+sorted(p for p in nimlib.rglob('*') if p.is_dir())
import functools
@functools.lru_cache(maxsize=None)
def resolve(obj,root=REPO):
 name=os.path.basename(obj)
 if not name.endswith('.nim.c.o'):return None
 dec=demangle(name[2:-4]);prefix=name[:2]
 bases=[root/'tests'] if prefix=='@m' else [root,root/'src',root/'tests']+STDDIRS
 # @p chooses the shortest relative path; prefer existing paths in a stable order.
 found=[]
 for b in bases:
  p=Path(os.path.normpath(b/dec))
  if p.is_file() and p not in found:found.append(p)
 return found

# Include statements and macro-generated imports: expand a conservative textual
# closure over project modules mentioned by imported/included identifiers.
def project_rel(p):
 p=os.path.realpath(p)
 if p.startswith(str(REPO)+'/'):return p[len(str(REPO))+1:]
 return None

def expand(initial):
 seen=set(initial);todo=list(initial)
 while todo:
  f=todo.pop()
  text=(REPO/f).read_text(errors='replace')
  # Add literal includes and imports; conservative over nonliteral statements.
  for m in re.finditer(r'(?m)^[ \t]*(?:import|include|export|from)[ \t]+([^\n#]+)',text):
   line=m.group(1)
   if text[m.start():m.end()].lstrip().startswith('from '):
    line=line.split(' import ')[0]
   bracket=re.search(r'([^ ,]+)/\[([^]]+)\]',line)
   items=[]
   if bracket:
    items=[bracket.group(1).strip()+'/'+x.strip() for x in bracket.group(2).split(',')]
    line=line[:bracket.start()]+line[bracket.end():]
   items += [x.strip().split(' as ')[0].strip().strip('"') for x in line.split(',')]
   for item in items:
    if not re.fullmatch(r'[A-Za-z0-9_./-]+',item or ''):continue
    for b in [(REPO/f).parent,REPO,REPO/'src',REPO/'tests']:
     p=Path(os.path.normpath(b/(item if item.endswith('.nim') else item+'.nim')))
     rel=project_rel(p)
     if rel in tracked and p.is_file():
      if rel not in seen:seen.add(rel);todo.append(rel)
      break
 return seen

if __name__=='__main__':
 t0=time.perf_counter()
 graph={};unknown=collections.Counter();ambiguous=0
 for t in tests:
  d=json.loads((REPO/'build'/'nimcache'/t/(t+'.json')).read_text())
  deps={f'tests/{t}.nim'}
  for obj in d['link']:
   fs=resolve(obj)
   if not fs:
    unknown[os.path.basename(obj)]+=1;continue
   proj=[project_rel(p) for p in fs if project_rel(p)]
   if len(fs)>1:ambiguous+=1
   deps.update(proj)
  graph[t]=sorted(expand(deps))
 elapsed=time.perf_counter()-t0
 agg=collections.defaultdict(lambda:collections.defaultdict(float))
 for r in csv.DictReader(open('/tmp/s70/full2warm/phases.tsv'),delimiter=chr(9)):
  agg[r['file']][r['phase']]+=float(r['seconds'])
 changes=sorted(set().union(*map(set,graph.values())))
 frequency=collections.Counter(f for ds in graph.values() for f in ds)
 selected={}
 for f in ['src/nim_physics/dynamics/world.nim','src/nim_physics/dynamics/snapshot.nim',
           'src/nim_physics/fluid/eulerian_grid.nim','src/nim_physics/fluid/eulerian_free_surface.nim',
           'src/nim_physics/dynamics/world_free_surface.nim','src/nim_physics/fields/mooring.nim',
           'cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib.nim',
           'cg/universal_vof_transport3d_nim/src/vof_transport3d_lib.nim',
           'cg/universal_binary_codec_nim/src/binary_codec_lib.nim',
           'cg/universal_parallel_test_runner_nim/src/parallel_test_shards.nim',
           'tests/test_slice57_snapshot_subsystems.nim']:
  hit=[t for t in tests if f in graph[t]]
  selected[f]=dict(dependent=len(hit),total=len(tests),
    rebuild_compile_s=round(sum(agg[t]['compile'] for t in hit),3),
    reusable_compile_s=round(sum(agg[t]['compile'] for t in tests if t not in hit),3))
 validation={}
 for t in ['test_collision','test_slice66_eulerian_flows','test_slice57_snapshot_subsystems']:
  p=ROOT/('cache_'+t)/(t+'.deps')
  actual={os.path.relpath(l.strip(),PROJ) for l in p.read_text().splitlines() if l.strip().startswith(str(PROJ)+'/')}
  survey=set(graph[t])
  validation[t]=dict(compiler=len(actual),survey=len(survey),
    missing_from_survey=sorted(actual-survey),extra_in_survey=sorted(survey-actual))
 result=dict(seconds=round(elapsed,3),unknown=dict(unknown),ambiguous=ambiguous,
    selected=selected,validation=validation,
    least_common=[dict(file=f,count=c,compile_s=round(sum(agg[t]['compile'] for t in tests if f in graph[t]),3))
                  for f,c in sorted(frequency.items(),key=lambda x:(x[1],x[0])) if f.startswith(('src/','cg/'))][:20],
    graph=graph)
 (OUT/'dependency_survey.json').write_text(json.dumps(result,indent=2)+chr(10))
 print(json.dumps({k:v for k,v in result.items() if k!='graph'},indent=1))
