from pathlib import Path
import subprocess,os
repo=Path('/workspace/nim-physics')
base=Path('/tmp/c306')
base.mkdir(exist_ok=True)
rel='cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib.nim'
subprocess.run(['mkdir','-p',str(base/'prev'/Path(rel).parent)],check=True)
(base/'prev'/rel).write_text((repo/rel).read_text())
subprocess.run(['patch','-s','-p1','-d',str(base/'prev'),'-i',str(repo/'vault/prototypes/cycle305_logs/poisson.patch')],check=True)
original=(repo/rel).read_text()
prev=(base/'prev'/rel).read_text()

# Generate fused successor from cycle 305 variant.
f=prev
a=f.index('proc applyPoissonPrepared[T: SomeFloat]')
b=f.index('proc applyPoissonCached*')
body=f[a:b]
body=body.replace('y: var openArray[T]; s: CgScratch[T]) {.inline.} =',
 'y: var openArray[T]; s: CgScratch[T]; fused: static bool = false; dq: var T) {.inline.} =')
# Use a template body instead: modify each y[c] assignment.
lines=[]
for l in body.splitlines():
 lines.append(l)
 if l.strip().startswith('y[c] =') and l.strip()!='y[c] = T(0)':
  ind=l[:len(l)-len(l.lstrip())]
  lines.extend([ind+'when fused:',ind+'  dq += x[c] * y[c]'])
body='\n'.join(lines)+'\n\n'
f=f[:a]+body+f[b:]

# Restore original public prepared calls by adding wrapper declarations would be messy;
# check later.

def fused_ops(s):
 s=s.replace('''    else:
      applyPoissonPrepared(g, mask, s.d, s.q, s)
    let dq = dotFluid(mask, s.d, s.q)''',
'''    else:
      dq = T(0)
      applyPoissonPrepared(g, mask, s.d, s.q, s, fused = true, dq = dq)''')
 return s

f=fused_ops(f)
old='''    else:
      applyPoissonPrepared(g, mask, s.d, s.q, s)
    applyExtra(op, s.d, s.q)
    let dq = dotFluid(mask, s.d, s.q)'''
assert old in f
f=f.replace(old,'''    else:
      dq = T(0)
      when Op is NoExtraOp:
        applyPoissonPrepared(g, mask, s.d, s.q, s, fused = true, dq = dq)
      else:
        applyPoissonPrepared(g, mask, s.d, s.q, s)
    when Op isnot NoExtraOp:
      applyExtra(op, s.d, s.q)
      dq = dotFluid(mask, s.d, s.q)''')
f=f.replace('''  while it < maxIter:
    when defined(cgReferenceKernels):''','''  while it < maxIter:
    var dq = T(0)
    when defined(cgReferenceKernels):''')
f=f.replace('''    when defined(cgReferenceKernels):
      applyPoisson(g, mask, s.d, s.q)
    else:
      dq = T(0)
      applyPoissonPrepared''','''    when defined(cgReferenceKernels):
      applyPoisson(g, mask, s.d, s.q)
      dq = dotFluid(mask, s.d, s.q)
    else:
      dq = T(0)
      applyPoissonPrepared''')
f=f.replace('''    when defined(cgReferenceKernels):
      applyPoisson(g, mask, s.d, s.q)
    else:''','''x''') if False else f

# Standalone cached call
old='''    preparePoissonStencil(g, mask, s)
    applyPoissonPrepared(g, mask, s)'''
f=f.replace('    applyPoissonPrepared(g, mask, x, y, s)','''    var unused = T(0)
    applyPoissonPrepared(g, mask, x, y, s, fused = false, dq = unused)''')

update='''    for c in 0 ..< n:
      if mask[c] == cellFluid:
        x[c] += a * s.d[c]
        s.r[c] -= a * s.q[c]
    if singular: removeFluidMean(mask, s.r)
    let rr2 = dotFluid(mask, s.r, s.r)'''
assert f.count(update)==2,f.count(update)
f=f.replace(update,'''    var rr2 = T(0)
    if not singular and not defined(cgReferenceKernels):
      for c in 0 ..< n:
        if mask[c] == cellFluid:
          x[c] += a * s.d[c]
          s.r[c] -= a * s.q[c]
          rr2 += s.r[c] * s.r[c]
    else:
      for c in 0 ..< n:
        if mask[c] == cellFluid:
          x[c] += a * s.d[c]
          s.r[c] -= a * s.q[c]
      if singular: removeFluidMean(mask, s.r)
      rr2 = dotFluid(mask, s.r, s.r)''')

# Initial residual: return early? only prepare lazily... simplest: use cached operator
# whenever the initial vector has a nonzero element is still two branches.
# Use cached operator for every initial application in optimized kernels.
init='''  applyPoisson(g, mask, x, s.q)'''
assert f.count(init)>=2
f=f.replace(init,'''  when defined(cgReferenceKernels):
    applyPoisson(g, mask, x, s.q)
  else:
    applyPoissonCached(g, mask, x, s.q, s)''')

for name,txt in [('base',original),('prev',prev),('fused',f)]:
 (base/(name+'_poisson.nim')).write_text(txt)
