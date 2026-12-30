import std/[monotimes, times, math, algorithm, strutils]
import base_poisson as B
import prev_poisson as P
import fused_poisson as F

template same(a,b: untyped): bool =
  when typeof(a) is float32: cast[uint32](a) == cast[uint32](b)
  else: cast[uint64](a) == cast[uint64](b)

proc median(x: seq[float]): float =
  var y=x
  y.sort()
  y[y.len div 2]

proc run[T](name: string; nx,ny,nz: int; kind: int) =
  let n=nx*ny*nz
  var mask=newSeq[uint8](n)
  var rhs=newSeq[T](n)
  var initial=newSeq[T](n)
  for k in 0..<nz:
    for j in 0..<ny:
      for i in 0..<nx:
        let c=(k*ny+j)*nx+i
        if kind != 2 and (i+2*j+3*k) mod 11 == 0: mask[c]=1
        if kind in [0,3] and j>=ny-2: mask[c]=2
        rhs[c]=T(((c*37) mod 101)-50)/T(50)
        initial[c]=T((c*13) mod 17)/T(100)
  var gb=B.GridDims(nx:nx,ny:ny,nz:nz)
  var gp=P.GridDims(nx:nx,ny:ny,nz:nz)
  var gf=F.GridDims(nx:nx,ny:ny,nz:nz)
  if kind in [1,3]:
    gb.periodic=[true,false,true]
    gp.periodic=gb.periodic
    gf.periodic=gb.periodic
  var sb=B.initCgScratch[T](gb)
  var sp=P.initCgScratch[T](gp)
  var sf=F.initCgScratch[T](gf)
  var xb=initial
  var xp=initial
  var xf=initial
  var tb,tp,tf:seq[float]
  var mismatches=0
  var counts=0
  var iters=0
  let tol=when T is float32: T(1e-4) else: T(1e-8)
  let reps=12
  for round in 0..<6:
    let order=if round mod 2==0: [0,1,2] else: [2,1,0]
    for v in order:
      var elapsed=0.0
      for rep in 0..<reps:
        let start=getMonoTime()
        var stop:MonoTime
        case v
        of 0:
          xb=initial
          let t0=getMonoTime()
          var op=B.NoExtraOp()
          let r=B.cgSolveOp(gb,mask,rhs,xb,tol,60,sb,op)
          stop=getMonoTime()
          elapsed+=float((stop-t0).inNanoseconds)/1e6
          iters=r.iterations
        of 1:
          xp=initial
          let t0=getMonoTime()
          var op=P.NoExtraOp()
          discard P.cgSolveOp(gp,mask,rhs,xp,tol,60,sp,op)
          stop=getMonoTime()
          elapsed+=float((stop-t0).inNanoseconds)/1e6
        else:
          xf=initial
          let t0=getMonoTime()
          var op=F.NoExtraOp()
          discard F.cgSolveOp(gf,mask,rhs,xf,tol,60,sf,op)
          stop=getMonoTime()
          elapsed+=float((stop-t0).inNanoseconds)/1e6
        discard start
      if round>0:
        case v
        of 0: tb.add elapsed/float(reps)
        of 1: tp.add elapsed/float(reps)
        else: tf.add elapsed/float(reps)
    for c in 0..<n:
      counts+=2
      if not same(xb[c],xp[c]): inc mismatches
      if not same(xb[c],xf[c]): inc mismatches

  # Iteration and residual checks for plain and operator solvers.
  var x0=initial
  var x1=initial
  var x2=initial
  let r0=B.cgSolve(gb,mask,rhs,x0,tol,60,sb)
  let r1=P.cgSolve(gp,mask,rhs,x1,tol,60,sp)
  let r2=F.cgSolve(gf,mask,rhs,x2,tol,60,sf)
  doAssert r0.iterations==r1.iterations and r0.iterations==r2.iterations
  doAssert same(r0.relResidual,r1.relResidual) and same(r0.relResidual,r2.relResidual)
  for c in 0..<n:
    counts+=2
    if not same(x0[c],x1[c]): inc mismatches
    if not same(x0[c],x2[c]): inc mismatches
  echo name," ",$T," ",nx,"x",ny,"x",nz," iterations=",iters,
    " base_ms=",formatFloat(median(tb),ffDecimal,4),
    " prev_ms=",formatFloat(median(tp),ffDecimal,4),
    " fused_ms=",formatFloat(median(tf),ffDecimal,4),
    " bit_comparisons=",counts," mismatches=",mismatches
  doAssert mismatches==0

proc all[T]() =
  run[T]("open",16,12,10,0)
  run[T]("periodic-closed",16,12,10,1)
  run[T]("full-closed",12,10,8,2)
  run[T]("thin",1,5,7,3)
all[float64]()
all[float32]()
