#!/usr/bin/env python3
import csv, io, json, os, collections, tarfile
from pathlib import Path
OUT=Path('/workspace/nim-physics/vault/prototypes/cycle281_logs')

def read(t,label,name):
 return t.extractfile(label+'/'+name).read().decode()

def aggregate(text):
 agg=collections.defaultdict(lambda:collections.defaultdict(float))
 for r in csv.DictReader(io.StringIO(text),delimiter='\t'):
  agg[r['file']][r['phase']]+=float(r['seconds'])
  agg[r['file']]['total']+=float(r['seconds'])
 return agg

if __name__=='__main__':
 with tarfile.open(OUT/'baseline_runs.tar.gz') as t:
  summary=json.loads(read(t,'slice70_warm','summary.json'))
  warm=aggregate(read(t,'slice70_warm','phases.tsv'))
  old=aggregate(read(t,'slice69_confirmation','phases.tsv'))
  first=aggregate(read(t,'slice70_first','phases.tsv'))
 total=sum(v['total'] for v in warm.values())
 comp=sum(v['compile'] for v in warm.values())
 run=sum(v['run'] for v in warm.values())
 top10=sorted(warm,key=lambda k:-warm[k]['total'])[:10]
 rows=['file\tslice70_warm_compile_s\tslice70_warm_run_s\tslice70_warm_total_s\tslice70_warm_compile_pct\tslice70_first_compile_s\tslice70_first_run_s\tslice69_compile_s\tslice69_run_s']
 for k in sorted(warm,key=lambda k:-warm[k]['total']):
  v=warm[k]
  rows.append('\t'.join([k,f"{v['compile']:.3f}",f"{v['run']:.3f}",f"{v['total']:.3f}",f"{100*v['compile']/v['total']:.2f}",
    f"{first[k]['compile']:.3f}",f"{first[k]['run']:.3f}",
    f"{old[k]['compile']:.3f}" if k in old else '',f"{old[k]['run']:.3f}" if k in old else '']))
 (OUT/'per_file_timing.tsv').write_text('\n'.join(rows)+'\n')
 warm_sum=lambda v:sum(x['total'] for x in v.values())

 util=total/(8*summary['wall_s'])
 result=dict(total=total,compile=comp,run=run,utilization=util,
   top10=top10,
   top10_compile=sum(warm[k]['compile'] for k in top10),
   top10_run=sum(warm[k]['run'] for k in top10),
   ideal_all_binary_reuse=run/8,
   utilization_all_binary_reuse=run/8/util,
   ideal_runtime_only_to_600_pct=100*(total-4800)/run,
   ideal_runtime_only_to_550_pct=100*(total-4400)/run,
   utilization_runtime_only_to_600_pct=100*(total-600*8*util)/run)
 (OUT/'timing_summary.json').write_text(json.dumps(result,indent=2)+'\n')
 print('\n'.join(rows[:11]))
 print(json.dumps(result,indent=2))
