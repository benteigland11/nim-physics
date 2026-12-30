import std/[math, strformat, tables]
import nim_physics
include "../../../tests/slice70_free_surface_gates.nim"
proc probe9[T](axis, dir: int; legacy = false) =
  let h=1.0/32
  var m: Metrics70
  var s=make70[T](24,16,24,h)
  let b=s.cube70(v[T](0.30,0.25,0.22),0.25,0.5,btKinematic)
  s.pool70(0.50)
  s.fl.freeSurface.config.legacySweptScaling = legacy
  var vel=[0.0,0.0,0.0]
  vel[axis]=0.2*float64(dir)
  s.w.arena.getState(b).linVel=v[T](vel[0],vel[1],vel[2])
  let steps=(if axis==0: 24 else: 18)
  for st in 0..<steps:
    s.drive70(b,m)
    let bb=s.boxBounds70(b,v[T](0.25,0.25,0.25))
    var miss=0.0
    var front=0.0; var back=0.0; var side=0.0; var adj=0.0; var far=0.0
    var nonzero=0
    for k in 0..<s.fl.cfg.nz:
      if float64(k+1)*h<=0.50-2*h+1e-9:
        for j in 0..<s.fl.cfg.ny:
          for i in 0..<s.fl.cfg.nx:
            let c=s.fl.ci70(i,j,k)
            if s.fl.cellKind[c]!=uint8(eckSolid):
              let d=1-float64(s.fl.freeSurface.c[c])
              if d<=1e-12: continue
              inc nonzero
              miss+=d
              let q=[(float64(i)+0.5)*h,(float64(j)+0.5)*h,(float64(k)+0.5)*h]
              let lo=bb.lo[axis]; let hi=bb.hi[axis]
              # distance outside body box along each axis
              var outside=0.0
              for a in 0..2: outside=max(outside, max(bb.lo[a]-q[a], q[a]-bb.hi[a]))
              if outside<=1.5*h:
                adj+=d
                if q[axis]<lo: (if dir>0: back+=d else: front+=d)
                elif q[axis]>hi: (if dir>0: front+=d else: back+=d)
                else: side+=d
              else: far+=d
    if st mod 4 == 3 or st==steps-1:
      echo &"legacy={legacy} axis={axis} dir={dir} step={st+1} miss={miss:.4f} cells={nonzero} adjBody={adj:.4f} (trailing={back:.4f} leading={front:.4f} lateral={side:.4f}) far={far:.4f} ledger={s.fl.freeSurface.ledger:.3e} displaced={s.fl.freeSurface.displaced:.4e}"
probe9[float64](0,-1)
probe9[float64](0,-1,true)
probe9[float64](1,-1)
