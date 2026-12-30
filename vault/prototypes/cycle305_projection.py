#!/usr/bin/env python3
# Combined projection; extrapolations are explicit and separate from measurements.
import sys, json, copy, re, statistics, collections
sys.dont_write_bytecode=True
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import cycle305_schedule as sch

V=sch.VAULT
O=sch.OUT
def load(name):
 p=O/(name+'.jsonl')
 return [json.loads(l) for l in p.read_text().splitlines()] if p.exists() else []

base=sch.load()
runtime=collections.defaultdict(lambda:collections.defaultdict(list))
for r in load('runtime_pairs'):
 runtime[r['test']][r['tag'].split('_')[0]].append(r['wall'])

fluid={}
for t,v in runtime.items():
 fluid[t]=statistics.median(v['opt'])/statistics.median(v['base'])

comp={}
for r in load('compiler'):
 if r['phase'] in ('edit','effective_edit') and r['exit']==0:
  comp[(r['test'],r['variant'])]=r

selftests=load('selftests')
runners=load('runner')
cold=[r['wall'] for r in runners if r.get('phase')=='build_cold'][0]

def runner_ratio():
 by={r['mode']:r for r in selftests if r['test']=='test_slice59_test_runner' and r['exit']==0}
 if 'base' in by and 'fast' in by:
  return by['fast']['wall']/by['base']['wall'],'actual Slice 59 self-test'
 g=collections.defaultdict(list)
 for r in runners:
  if r.get('label') in ('pair_small_change','pair_small_hit'):
   g[r['label'][5:]].append(r)
 ratios=[]
 for mode,rs in g.items():
  a=statistics.median(r['wall'] for r in rs if r['variant']=='base')
  b=statistics.median(r['wall'] for r in rs if r['variant']=='fast')
  ratios.append(b/a)
 # Use the less favorable small-fixture ratio.
 return max(ratios),'less favorable small-fixture ratio'

rr,rr_source=runner_ratio()

def compile_ratio(test,variants):
 b=comp.get((test,'base'))
 if not b:return 1.0,'base'
 candidates=[]
 for v in variants:
  x=comp.get((test,v))
  if x and x.get('run_exit')==0 and x.get('sha256')==b.get('sha256'):
   candidates.append((x['compile_wall']/b['compile_wall'],v))
 candidates.append((1.0,'base'))
 return min(candidates)

def scenario(name,fluid_ratios,default_comp,opt_comp,runner=1.0,shared=0.0,reserve=0.0,policy='current'):
 f=copy.deepcopy(base)
 totals=collections.defaultdict(float)
 for n,x in f.items():
  c0=x['compile'];r0=sum(x['runs'].values())
  m=re.match(r'test_slice(66|68|70|73|75)_',n)
  if m:
   k=fluid_ratios.get(n,fluid_ratios.get('default',1.0))
   x['runs']={j:s*k for j,s in x['runs'].items()}
   totals['fluid_runtime']+=r0-sum(x['runs'].values())
  if n in ['test_slice59_test_runner','test_slice69_test_budget','test_slice71_test_throughput']:
   x['runs']={j:max(0.0,s*runner-shared/len(x['runs'])) for j,s in x['runs'].items()}
   totals['runner_runtime']+=r0-sum(x['runs'].values())
  cfg=sch.REPO/'tests'/(n+'.nims')
  k=opt_comp if cfg.exists() else default_comp
  x['compile']*=k
  totals['compile']+=c0-x['compile']
 if reserve:
  f['test_slice77_new_reserve']=dict(compile=10.0,runs={'test_slice77_new_reserve':reserve-10.0},
                                     compile_job='test_slice77_new_reserve')
 sim=sch.simulate(f,policy)
 overhead=json.loads((O/'schedule.json').read_text())['recorded']['overhead_s']
 summary=json.loads((V/'prototypes/cycle304_logs/summary.json').read_text())
 original=sum(x['compile']+sum(x['runs'].values()) for x in base.values())
 proportional=summary['wall_s']*sim['total_work_s']/original
 return dict(scenario=name,savings={k:round(v,2) for k,v in totals.items()},
   reserve_s=reserve,total_work_s=sim['total_work_s'],
   replay_wall_s=round(sim['simulated_end_s']+overhead,2),
   utilization_preserving_wall_s=round(proportional,2),
   projected_wall_s=round(max(sim['simulated_end_s']+overhead,proportional),2),
   policy=policy)

if __name__=='__main__':
 t22='test_slice22';tw='test_slice72_variable_mass_world'
 d1,dv=compile_ratio(t22,['O1','O2','ic'])
 # Choose the default-file compiler option by combined compilation and execution.
 dc=dr0=0.0
 for n,x in base.items():
  if not (sch.REPO/'tests'/(n+'.nims')).exists() and not re.match(r'test_slice(66|68|70|73|75)_',n) and n not in [
    'test_slice59_test_runner','test_slice69_test_budget','test_slice71_test_throughput']:
   dc+=x['compile'];dr0+=sum(x['runs'].values())
 cb=comp[(t22,'base')];co=comp[(t22,'O1')]
 if dc*co['compile_wall']/cb['compile_wall']+dr0*co['run_wall']/cb['run_wall'] < dc+dr0:
  d1,dv=co['compile_wall']/cb['compile_wall'],'O1'
 # Optimized world tests: consider only noline, whose runtime effect is separately uncertain.
 # Do not generalize a compiler speedup to optimized tests without runtime evidence.
 w1,wv=1.0,'base'
 worst=max(fluid.values())
 central={t:v for t,v in fluid.items()}
 # Central extrapolation to unprofiled fluid files: use the geometric mean of measured ratios.
 import math
 central['default']=math.exp(sum(math.log(v) for v in fluid.values())/len(fluid))
 conservative={'default':worst}
 # Discount compiler gain: only 70 files are compile-dominated; use half the default-group gain
 # for a more conservative projection by applying the full gain only... keep explicit.
 results=[]
 results.append(scenario('baseline',{} ,1,1))
 results.append(scenario('fluid only, lowest measured saving',conservative,1,1))
 if dv=='O1':
  b=comp[(t22,'base')];o=comp[(t22,'O1')]
  default_run_ratio=min(1.0,o['run_wall']/b['run_wall'])
 else:
  default_run_ratio=1.0

 results=results[:2]
 for label,fr,dc,runr,dr,policy in [
   ('conservative combined',conservative,max(d1,1-(1-d1)/2),1-(1-rr)/2,1-(1-default_run_ratio)/2,'current'),
   ('central combined',central,d1,rr,default_run_ratio,'critical_both')]:
  saved_default={}
  # Temporarily apply default runtime changes to the baseline input.
  originals={}
  saved=0.0
  for n,x in base.items():
   cfg=sch.REPO/'tests'/(n+'.nims')
   m=re.match(r'test_slice(66|68|70|73|75)_',n)
   if not cfg.exists() and not m and n not in ['test_slice59_test_runner','test_slice69_test_budget','test_slice71_test_throughput']:
    originals[n]=dict(x['runs'])
    x['runs']={j:v*dr for j,v in x['runs'].items()}
    saved+=sum(originals[n].values())-sum(x['runs'].values())
  try:
   res=scenario(label,fr,dc,w1,runner=runr,shared=0,reserve=60,policy=policy)
  finally:
   for n,v in originals.items():base[n]['runs']=v
  res['savings']['default_runtime']=round(saved,2)
  results.append(res)

 out=dict(fluid_ratios=fluid,default_runtime_ratio=default_run_ratio,runner_ratio=rr,runner_ratio_source=rr_source,
          default_compile_ratio=d1,default_compile_variant=dv,
          optimized_compile_ratio=w1,optimized_compile_variant=wv,
          cold_runner_build_s=cold,scenarios=results)
 (O/'projection.json').write_text(json.dumps(out,indent=2))
 print(json.dumps(out,indent=2))
