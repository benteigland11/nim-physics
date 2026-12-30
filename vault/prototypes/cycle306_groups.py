import os,csv,re,collections,json
os.chdir('/workspace/nim-physics')
rows=list(csv.DictReader(open('vault/prototypes/cycle304_logs/phases.tsv'),delimiter='\t'))
d=collections.defaultdict(lambda:{'compile':0.,'run':0.})
for r in rows:d[r['file']][r['phase']]+=float(r['seconds'])
def cfg(f):
 out=[]
 for e in ['.nims','.cfg','.nimcfg']:
  p='tests/'+f+e
  if os.path.exists(p):
   lines=[l.strip() for l in open(p) if l.strip() and not l.strip().startswith('#')]
   out.append((e,tuple(lines)))
 return tuple(out)
bad=r'currentSourcePath|isMainModule|instantiationInfo|getAppFilename|paramStr|paramCount|commandLineParams|\binclude\b|staticRead|\bslurp\b|\{\.\s*(push|pop|line|compile|emit|pragma)|\bmacro\b|\bexport\b'
groups=collections.defaultdict(list)
excluded=[]
runner={'test_slice59_test_runner','test_slice69_test_budget','test_slice71_test_throughput'}
for f in sorted(d):
 s=open('tests/'+f+'.nim').read()
 m=re.search(bad,s)
 if m or f in runner:
  excluded.append((f,m.group(0) if m else 'runner'))
  continue
 groups[cfg(f)].append(f)
for k,v in groups.items():
 print('CFG',k,len(v),'compile',round(sum(d[f]['compile'] for f in v),1))
print('excluded',len(excluded),excluded)

final=[]
for k in sorted(groups,key=str):
 v=groups[k]
 units=[];used=set()
 for f in v:
  if f in used:continue
  m=re.match(r'(test_slice\d+.*?)32(.*)',f)
  match=None
  if f+'32' in v: match=f+'32'
  unit=[f]
  if match:
   unit.append(match)
  else:
   # handle slice... names where 32 is not suffix
   for g in v:
    if g!=f and '32' in g and g.replace('32','')==f:
      unit=[f,g];break
  used.update(unit)
  families={unit[0].split('_')[1]}
  if units and len(units[-1])+len(unit)<=4:
    units[-1].extend(unit)
  else: units.append(unit)
 final.extend([u for u in units if len(u)>1])
final.sort()
print('FINAL',len(final),'members',sum(map(len,final)))
for g in final:print(g,round(sum(d[f]['compile'] for f in g),1))
tot=sum(d[f]['compile'] for g in final for f in g)
lead=sum(max(d[f]['compile'] for f in g) for g in final)
print('grouped baseline',round(tot,1),'largest members',round(lead,1),'difference',round(tot-lead,1))
json.dump(final,open('/tmp/c306/groups.json','w'),indent=1)
