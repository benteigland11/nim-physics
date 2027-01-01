
import subprocess
subprocess.check_call(['python3','/workspace/nim-physics/vault/prototypes/slice89_apply_patch.py'])
p='/tmp/np89work/src/nim_physics/flex/flex_body.nim'
t=open(p).read()
anchor='proc advanceFlex*[T: SomeFloat](b: var FlexBody[T]; f: FlexFrame[T]; h: T): tuple[force, torque: Fv[T]] ='
assert anchor in t
t=t.replace(anchor,'var flexRestart* = false  ## Slice 89 prototype: re-evaluate the start acceleration with the current frame\n\n'+anchor,1)
old="""  if not b.state.started:
    b.categoryForces(f, b.state.q)"""
new="""  if flexRestart and b.state.started:
    b.categoryForces(f, b.state.q)
    for i in 0 ..< n:
      var acc = T(0)
      for g in 0 ..< 5: acc += b.forces[g*n+i]
      b.state.qdd[i] = acc
  if not b.state.started:
    b.categoryForces(f, b.state.q)"""
assert old in t
t=t.replace(old,new,1)
open(p,'w').write(t)
print('ok2')
