#!/usr/bin/env python3
# Exact Poisson boundary prototype and alternating paired runs.
import sys, subprocess, shutil, difflib, re
sys.dont_write_bytecode=True
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cycle305_probe import *

REL='cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib.nim'
REPO=HERE.parent.parent

UPDATE='    inc ix\n    if ix == g.nx:\n      ix = 0\n      inc iy\n      if iy == g.ny:\n        iy = 0\n        inc iz\n\n'

def original():
 return subprocess.check_output(['git','-C',str(REPO),'show','HEAD:'+REL],text=True)

def patched():
 s=original()
 a=s.index('proc applyPoissonPrepared[')
 b=s.index('proc applyPoissonCached*')
 old=s[a:b]
 start=old.index('    else:'+chr(10)+'      let i = c mod g.nx')
 end=old.index('      y[c] = diag * x[c] - sum',start)
 newbody='''    else:
      let diag = T(int((code shr 6) and 7'u16))
      var sum = T(0)
      template addNeighbor(axis: static int; di: static int) =
        const bit = 1'u16 shl (2 * axis + di)
        if (code and bit) != 0:
          let stride = (if axis == 0: 1 elif axis == 1: sy else: sz)
          let coord = (if axis == 0: ix elif axis == 1: iy else: iz)
          let dim = (if axis == 0: g.nx elif axis == 1: g.ny else: g.nz)
          var nb: int
          if di == 0:
            nb = (if coord > 0: c - stride else: c + (dim - 1) * stride)
          else:
            nb = (if coord + 1 < dim: c + stride else: c - (dim - 1) * stride)
          sum += x[nb]
      addNeighbor(0, 0)
      addNeighbor(0, 1)
      addNeighbor(1, 0)
      addNeighbor(1, 1)
      addNeighbor(2, 0)
      addNeighbor(2, 1)
'''
 new=old[:start]+newbody+old[end:]
 # Maintain coordinates incrementally, without divisions or modulo operations.
 loop='  for c in 0 ..< n:'+chr(10)
 assert new.count(loop)==1
 new=new.replace(loop,'  var ix, iy, iz = 0'+chr(10)+loop)
 # Append coordinate update before any continuation is unnecessary: no continue statements exist.
 assert new.count('continue')==1
 body_start=new.index('  for c in 0 ..< n:')
 # Use an equivalent if/else block so every cell advances the coordinates.
 new=new.replace("      y[c] = T(0)"+chr(10)+"      continue"+chr(10), "      y[c] = T(0)"+chr(10)+"    else:"+chr(10))
 lines=new.splitlines()
 marker=lines.index('    else:')
 for j in range(marker+1,len(lines)):
   if lines[j]: lines[j]='  '+lines[j]
 new=chr(10).join(lines).rstrip()+chr(10)+UPDATE
 return s[:a]+new+s[b:]


# Second component of the runtime prototype: traceback velocity samples discard extrema.
SREL='src/nim_physics/fluid/eulerian_grid.nim'

def sampling_original():
 return subprocess.check_output(['git','-C',str(REPO),'show','HEAD:'+SREL],text=True)

def sampling_patched():
 s=sampling_original()
 a=s.index('proc sampleComp[T]')
 b=s.index('proc sampleVelGrid[T]')
 f=s[a:b]
 lines=[]
 for line in f.splitlines():
  st=line.strip()
  if st.startswith('mn = ') or st.startswith('mx = '):
   continue
  if '__unused__' in st: continue
  lines.append(line)
 f=chr(10).join(lines)+chr(10)+chr(10)
 f=f.replace('proc sampleComp[T]','proc sampleCompVelocityOnly[T]',1)
 # Keep the reference implementation available as the original function.
 out=s[:b]+f+s[b:]
 old='[f.sampleComp(uu, 0, pos, a, b), f.sampleComp(vv, 1, pos, a, b), f.sampleComp(ww, 2, pos, a, b)]'
 assert out.count(old)==1
 new=old.replace('f.sampleComp(','f.sampleCompVelocityOnly(')
 replacement='when defined(cgReferenceKernels):'+chr(10)+'    '+old+chr(10)+'  else:'+chr(10)+'    '+new
 out=out.replace('  '+old,'  '+replacement)
 return out

def apply(on):
 s=patched() if on else original()
 (PROJ/REL).write_text(s)
 (PROJ/SREL).write_text(sampling_patched() if on else sampling_original())

if __name__=='__main__':
 mode=sys.argv[1]
 tests=sys.argv[2:]
 if mode=='build':
  patch=''.join(difflib.unified_diff(original().splitlines(True),patched().splitlines(True),'a/'+REL,'b/'+REL))
  (OUT/'poisson.patch').write_text(patch)
  (OUT/'sampling.patch').write_text(''.join(difflib.unified_diff(sampling_original().splitlines(True),sampling_patched().splitlines(True),'a/'+SREL,'b/'+SREL)))
  try:
   apply(True)
   for t in tests:
    tag='opt_'+t
    d=BASE/tag
    d.mkdir(exist_ok=True)
    if not (d/'cache').exists():
     base=BASE/('base_'+t)/'cache'
     if not base.exists(): base=REPO/'build/nimcache'/t
     shutil.copytree(base,d/'cache')
    c,_=compile_test(t,tag)
    if c['exit']: raise SystemExit(1)
  finally: apply(False)
 elif mode=='pairs':
  for t in tests:
   results={'base':[], 'opt':[]}
   for i in range(int(os.environ.get('C305_PAIRS','2'))):
    reverse=os.environ.get('C305_REVERSE')=='1'
    for v in (['base','opt'] if ((i%2==0) != reverse) else ['opt','base']):
     r=run_test(t,v+'_'+t,'pair_'+t+'_'+str(i)+'_'+v,group='runtime_pairs')
     results[v].append(r)
   for v in results:
    for r in results[v]:
     print(t,v,'identical to baseline:',r['sha256']==results['base'][0]['sha256'],flush=True)
