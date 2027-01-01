
import re,shutil,os
src='/tmp/np89work/src'
if os.path.exists(src): shutil.rmtree(src)
shutil.copytree('/workspace/nim-physics/src', src)
p=src+'/nim_physics/dynamics/world_flex.nim'
t=open(p).read()
# residual instead of full lagged reaction
old="""    let j = b.state.pendingForce
    let l = b.state.pendingTorque
"""
new="""    var j = b.state.pendingForce
    var l = b.state.pendingTorque
    if fxCondensed and i < fxPredF.len:
      j = j - vec3(T(fxPredF[i][0]), T(fxPredF[i][1]), T(fxPredF[i][2]))
      l = l - vec3(T(fxPredT[i][0]), T(fxPredT[i][1]), T(fxPredT[i][2]))
"""
assert old in t; t=t.replace(old,new,1)
patch=open('/tmp/np89_patch.nim').read()
# insert patch before stepFlexSubstep definition (after fxAdvanceOne) and call predict at end of beginFlexSubstep
i=t.index('proc fxParallelWorker')
patch=patch.replace('var fxCondensed* = false\nvar fxPredF*, fxPredT*: seq[array[3, float64]]\n','')
t=t[:i]+patch+'\n'+t[i:]
j=t.index('type\n  FlexParallelCtx')
t=t[:j]+'var fxCondensed* = false\nvar fxPredF*, fxPredT*: seq[array[3, float64]]\n\n'+t[j:]
# forward decl needed: beginFlexSubstep calls fxPredict defined later -> add call via forward declaration
t=t.replace('proc beginFlexSubstep[T: SomeFloat](w: var PhysicsWorld[T]) =','proc fxPredictHook[T: SomeFloat](w: var PhysicsWorld[T])\nproc beginFlexSubstep[T: SomeFloat](w: var PhysicsWorld[T]) =',1)
# append call at end of beginFlexSubstep: find 'proc fxAdvanceOne' and insert before it
k=t.index('proc fxAdvanceOne')
t=t[:k]+"  if fxCondensed: w.fxPredictHook()\n\n"+t[k:]
t=t+"\nproc fxPredictHook[T: SomeFloat](w: var PhysicsWorld[T]) =\n  w.fxPredict(T(1)/T(60)/T(w.cfg.substeps))\n"
open(p,'w').write(t)
print('ok')
